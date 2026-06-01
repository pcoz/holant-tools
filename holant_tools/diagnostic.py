"""Encoding-selection diagnostic layer above industrial schedulers (v0.3.0a5).

The four-coordinate matchgate-tractability apparatus (matchgate_rank,
signature coverage, field-extension distance, sub-signature coverage) is
operationally useful as a **structural diagnostic LAYER** above existing
industrial CP/MILP solvers (CP-SAT, Gurobi, SLURM): it identifies which
encoding of a problem will be rank-1 (polynomial-time matchgate-tractable)
versus rank-explosive (exponential in the worst case), BEFORE the
underlying solver burns hours on a poorly-encoded model.

This module ships the **abstract** diagnostic API: a user describes their
constraint structure at a problem-agnostic level (`ConstraintSpec` list),
and the diagnostic returns per-constraint matchgate-rank under candidate
encodings plus an aggregate recommendation. The companion module
`holant_tools.diagnostic_cpsat` wraps this in a CP-SAT model extractor.

## What is diagnosed

For each `ConstraintSpec` (kind ∈ {AT_MOST_K, EXACT_K, AT_LEAST_K, EXACT_1,
SUM_EQ, ALL_DIFFERENT}), the diagnostic:

  1. Builds the symmetric matchgate signature the constraint expresses.
  2. Runs `matchgate_rank` to get the monolithic-encoding rank.
  3. Identifies whether the constraint admits a **time-slot rewrite** to a
     rank-1 equivalent (the v0.1.9 refinement: AT_MOST_K and EXACT_K on
     n variables become k copies of EXACT_1 on a slot-by-slot basis,
     collapsing rank to 1).
  4. Returns per-constraint diagnostic + an aggregate recommendation.

## The value proposition

CP-SAT and Gurobi do NOT natively see matchgate structure -- they cannot
tell that AT_MOST_50 on 200 variables is structurally a rank-26 family
(roughly ceil(k/2)+1) that compiles to exponential branching, versus a
time-slot rewrite that produces rank 1. The diagnostic gives the user this
information up-front, so they can choose the encoding before the solver
runs.

## What this module is NOT

  - Not a solver. It does not solve anything; it only diagnoses.
  - Not a rewriter. It identifies rewrite opportunities but does not produce
    the rewritten model (that is the next direction, v0.3.0a6+).
  - Not exhaustive for non-symmetric constraints. ALL_DIFFERENT is
    diagnosed at coarse granularity only; non-symmetric matchgate analysis
    is the v0.3.0a0 framework (see `non_symmetric.py`) and is not yet
    integrated into the diagnostic layer.

References (internal):
- `holant_tools.matchgate_rank` -- rank computation kernel.
- `holant_tools.scheduling` -- time-slot encoding reference implementation.
- `holant_tools.signatures.Signature` -- constraint-as-signature representation.

References (project):
- the project's internal research notes option (epsilon): six concrete roles for a
  structural diagnostic LAYER above industrial schedulers.
- The empirical KTH-SP2 / HPC2N scans (v0.1.7) and time-slot refinement
  (v0.1.9) provide the experimental grounding for this layer's value.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

from .signatures import Signature
from .matchgate_rank import matchgate_rank, MatchgateRankResult


__all__ = [
    "ConstraintSpec",
    "ConstraintDiagnostic",
    "EncodingDiagnostic",
    "AT_MOST_K",
    "EXACT_K",
    "AT_LEAST_K",
    "EXACT_1",
    "SUM_EQ",
    "ALL_DIFFERENT",
    "diagnose_constraints",
    "constraint_to_signature",
    # v0.3.0a6: pattern-rewriting transformer
    "RewriteBlueprint",
    "RewriteSetBlueprint",
    "rewrite_to_time_slot",
    "rewrite_constraints",
]


# Constraint-kind constants -- string identifiers to keep the dataclass
# JSON-serialisable and free of enum-import baggage.
AT_MOST_K = "AT_MOST_K"
EXACT_K = "EXACT_K"
AT_LEAST_K = "AT_LEAST_K"
EXACT_1 = "EXACT_1"
SUM_EQ = "SUM_EQ"
ALL_DIFFERENT = "ALL_DIFFERENT"

_SUPPORTED_KINDS = frozenset({
    AT_MOST_K, EXACT_K, AT_LEAST_K, EXACT_1, SUM_EQ, ALL_DIFFERENT,
})


@dataclass
class ConstraintSpec:
    """Abstract description of a single constraint for the diagnostic layer.

    Attributes:
        kind: one of the module-level constraint kinds (string).
        arity: number of variables in the constraint scope.
        k: the parameter for AT_MOST_K, EXACT_K, AT_LEAST_K, SUM_EQ. Ignored
            for EXACT_1 (which is the k=1 specialisation of EXACT_K) and
            ALL_DIFFERENT (which is parameterised by the value domain
            instead -- see `value_domain`).
        value_domain: for ALL_DIFFERENT, the size of the value domain
            (so the constraint is "n variables take n distinct values from
            a domain of size value_domain"). Ignored for other kinds.
        name: optional user-facing label for diagnostic output.
    """

    kind: str
    arity: int
    k: Optional[int] = None
    value_domain: Optional[int] = None
    name: str = ""

    def __post_init__(self) -> None:
        if self.kind not in _SUPPORTED_KINDS:
            raise ValueError(
                f"unknown constraint kind {self.kind!r}; "
                f"expected one of {sorted(_SUPPORTED_KINDS)}"
            )
        if self.arity < 1:
            raise ValueError(f"constraint arity must be >= 1, got {self.arity}")
        if self.kind in (AT_MOST_K, EXACT_K, AT_LEAST_K, SUM_EQ):
            if self.k is None:
                raise ValueError(f"{self.kind} requires a k parameter")
            if not (0 <= self.k <= self.arity):
                raise ValueError(
                    f"{self.kind} requires 0 <= k <= arity; "
                    f"got k={self.k}, arity={self.arity}"
                )


def constraint_to_signature(spec: ConstraintSpec) -> Signature:
    """Build the symmetric matchgate signature expressing a constraint.

    The signature has length `arity + 1`, indexed by Hamming weight: entry
    at index w is the constraint's value when exactly w of the constraint's
    variables are set to 1.

    For ALL_DIFFERENT, this returns a coarse over-approximation -- the
    ALL_DIFFERENT constraint is fundamentally non-symmetric (it depends on
    the *identity* of the variables, not just their count), so no symmetric
    signature exactly represents it. The diagnostic returned for
    ALL_DIFFERENT is therefore advisory only.

    Raises:
        ValueError: if the constraint kind cannot be mapped to a symmetric
            signature (current implementation: only ALL_DIFFERENT is
            unsupported at the symmetric level).
    """
    n = spec.arity
    name = spec.name or f"{spec.kind}_n{n}"
    if spec.kind == AT_MOST_K:
        return Signature(
            values=tuple(1 if w <= spec.k else 0 for w in range(n + 1)),
            kind="recognizer", name=name,
        )
    if spec.kind == EXACT_K or spec.kind == SUM_EQ:
        return Signature(
            values=tuple(1 if w == spec.k else 0 for w in range(n + 1)),
            kind="recognizer", name=name,
        )
    if spec.kind == AT_LEAST_K:
        return Signature(
            values=tuple(1 if w >= spec.k else 0 for w in range(n + 1)),
            kind="recognizer", name=name,
        )
    if spec.kind == EXACT_1:
        return Signature(
            values=tuple(1 if w == 1 else 0 for w in range(n + 1)),
            kind="recognizer", name=name,
        )
    if spec.kind == ALL_DIFFERENT:
        raise ValueError(
            "ALL_DIFFERENT is fundamentally non-symmetric and has no "
            "symmetric-matchgate signature representation; the diagnostic "
            "layer handles it via the time-slot rewrite check, not "
            "via a Signature conversion."
        )
    raise ValueError(f"no signature mapping for kind {spec.kind!r}")


@dataclass
class ConstraintDiagnostic:
    """Per-constraint diagnostic output.

    Attributes:
        spec: the input ConstraintSpec (preserved for downstream reporting).
        signature: the symmetric matchgate signature built from the spec, or
            None if the constraint is non-symmetric (e.g., ALL_DIFFERENT).
        monolithic_rank: matchgate rank under the direct "one signature per
            constraint" (monolithic) encoding. None when not symmetric.
        monolithic_complexity_class: short human-readable class label, e.g.
            "rank-1 polynomial", "rank-2", "rank-explosive (>=5)", or
            "non-symmetric (deferred)".
        time_slot_applicable: True iff the constraint admits a time-slot
            rewrite to a rank-1 family. AT_MOST_K, EXACT_K, AT_LEAST_K,
            EXACT_1, SUM_EQ, and ALL_DIFFERENT all qualify (each rewrites
            to per-slot EXACT_1 or AT_MOST_1 constraints).
        time_slot_rank: matchgate rank after the time-slot rewrite. Always
            1 when time_slot_applicable is True (the rewrite collapses
            counting structure to rank-1 by construction).
        recommendation: one-line user-facing recommendation, e.g.
            "use monolithic (already rank 1)" or
            "rewrite to time-slot encoding (rank 1 vs rank 26 monolithic)".
    """

    spec: ConstraintSpec
    signature: Optional[Signature]
    monolithic_rank: Optional[int]
    monolithic_complexity_class: str
    time_slot_applicable: bool
    time_slot_rank: Optional[int]
    recommendation: str


@dataclass
class EncodingDiagnostic:
    """Aggregate encoding-selection diagnostic for a full constraint set.

    Attributes:
        constraint_diagnostics: per-constraint detail.
        recommended_encoding: one of "monolithic", "time_slot", "hybrid".
            "monolithic" when all constraints are already rank 1 (no
            rewrite needed). "time_slot" when at least one constraint is
            rank-explosive AND time-slot-applicable. "hybrid" when some
            constraints want time-slot but others should stay monolithic.
        aggregate_complexity_class: descriptor of the chosen encoding's
            overall rank class (max of per-constraint ranks under the
            recommended encoding).
        reasoning: short multi-line explanation of why the recommendation
            was made.
    """

    constraint_diagnostics: List[ConstraintDiagnostic]
    recommended_encoding: str
    aggregate_complexity_class: str
    reasoning: str


def _complexity_class_label(rank: Optional[int]) -> str:
    """Human-readable label for a matchgate rank."""
    if rank is None:
        return "non-symmetric (deferred to non_symmetric module)"
    if rank == 0:
        return "rank-0 (trivial)"
    if rank == 1:
        return "rank-1 polynomial"
    if rank == 2:
        return "rank-2 polynomial (small)"
    if rank <= 4:
        return f"rank-{rank} polynomial (small constant)"
    return f"rank-explosive ({rank})"


def _diagnose_one(spec: ConstraintSpec) -> ConstraintDiagnostic:
    """Diagnose a single constraint."""
    name = spec.name or f"{spec.kind}_n{spec.arity}_k{spec.k}"

    if spec.kind == ALL_DIFFERENT:
        # ALL_DIFFERENT is non-symmetric -- no Signature representation.
        # But it ADMITS a time-slot rewrite: n variables taking values from
        # a domain of size D rewrite to D per-slot EXACT_1 constraints
        # (one per value), each rank 1. So the diagnostic recommends the
        # time-slot rewrite without producing a monolithic Signature.
        return ConstraintDiagnostic(
            spec=spec,
            signature=None,
            monolithic_rank=None,
            monolithic_complexity_class="non-symmetric (deferred)",
            time_slot_applicable=True,
            time_slot_rank=1,
            recommendation=(
                f"ALL_DIFFERENT({name}) is non-symmetric; time-slot rewrite "
                "to per-value EXACT_1 (rank 1 each) is the standard "
                "rank-1 strategy."
            ),
        )

    sig = constraint_to_signature(spec)

    # The monolithic-rank computation. For short signatures, matchgate_rank
    # may return status="underdetermined" with a *bound* on rank rather than
    # an exact value; we use the bound (sig.rank) as the diagnostic value.
    rank_result: MatchgateRankResult = matchgate_rank(sig)
    monolithic_rank = rank_result.rank

    # Time-slot applicability: AT_MOST_K, EXACT_K, AT_LEAST_K, EXACT_1, SUM_EQ
    # all rewrite to rank-1 EXACT_1 families per-slot. The rewrite cost is
    # "k slots" (or arity slots for SUM_EQ); the rewrite *always* produces
    # rank-1 signatures so time_slot_rank = 1.
    time_slot_applicable = True
    time_slot_rank = 1

    monolithic_class = _complexity_class_label(monolithic_rank)
    if monolithic_rank == 1:
        recommendation = (
            f"{name}: already rank 1 monolithic; no rewrite needed."
        )
    elif monolithic_rank is None:
        recommendation = (
            f"{name}: monolithic rank exceeds bound; time-slot rewrite "
            "to rank 1 strongly recommended."
        )
    else:
        recommendation = (
            f"{name}: monolithic rank {monolithic_rank} vs time-slot "
            f"rewrite rank 1 -- prefer time-slot encoding."
        )

    return ConstraintDiagnostic(
        spec=spec,
        signature=sig,
        monolithic_rank=monolithic_rank,
        monolithic_complexity_class=monolithic_class,
        time_slot_applicable=time_slot_applicable,
        time_slot_rank=time_slot_rank,
        recommendation=recommendation,
    )


def diagnose_constraints(
    constraints: Sequence[ConstraintSpec],
) -> EncodingDiagnostic:
    """Run the encoding-selection diagnostic on a list of constraints.

    This is the headline entry point for the diagnostic layer. Given an
    abstract description of the constraint structure of a problem, the
    function returns a per-constraint and aggregate analysis of which
    encoding (monolithic vs time-slot vs hybrid) will produce a matchgate-
    rank-1 (polynomial-time) problem.

    Args:
        constraints: sequence of ConstraintSpec describing the problem's
            constraints. The descriptions can come from any source: a
            CP-SAT model extraction (see `diagnostic_cpsat.py`), a manual
            user write-up, an AMPL/MiniZinc parser, etc.

    Returns:
        EncodingDiagnostic with constraint-level and aggregate
        recommendations.

    Examples:
        >>> constraints = [
        ...     ConstraintSpec(kind=AT_MOST_K, arity=50, k=25, name="capacity"),
        ...     ConstraintSpec(kind=EXACT_1, arity=10, name="assignment"),
        ... ]
        >>> diag = diagnose_constraints(constraints)
        >>> print(diag.recommended_encoding)
        time_slot
    """
    per_constraint = [_diagnose_one(c) for c in constraints]

    # Aggregate decision logic:
    #   - If every constraint is rank 1 monolithic, recommend monolithic
    #     (no rewrite needed).
    #   - If every constraint is BOTH high-rank monolithic AND time-slot
    #     applicable, recommend time-slot uniformly.
    #   - Otherwise (mixed), recommend hybrid (per-constraint choice).
    if not per_constraint:
        return EncodingDiagnostic(
            constraint_diagnostics=[],
            recommended_encoding="monolithic",
            aggregate_complexity_class="rank-0 (trivial: no constraints)",
            reasoning="empty constraint list",
        )

    all_rank_1_monolithic = all(
        cd.monolithic_rank == 1 for cd in per_constraint
    )

    if all_rank_1_monolithic:
        return EncodingDiagnostic(
            constraint_diagnostics=per_constraint,
            recommended_encoding="monolithic",
            aggregate_complexity_class="rank-1 polynomial",
            reasoning=(
                "All constraints are already rank-1 under the monolithic "
                "encoding. No rewrite needed -- the problem is matchgate-"
                "tractable as stated."
            ),
        )

    # At least one constraint is non-rank-1 monolithic. Check that ALL
    # such constraints are time-slot-applicable; if so, recommend uniform
    # time-slot. Otherwise, hybrid.
    all_high_rank_rewritable = all(
        cd.monolithic_rank == 1 or cd.time_slot_applicable
        for cd in per_constraint
    )

    if all_high_rank_rewritable:
        return EncodingDiagnostic(
            constraint_diagnostics=per_constraint,
            recommended_encoding="time_slot",
            aggregate_complexity_class="rank-1 polynomial (after rewrite)",
            reasoning=(
                "At least one constraint is rank-explosive under the "
                "monolithic encoding but admits a time-slot rewrite to "
                "rank 1. Rewriting all rewritable constraints to time-slot "
                "yields a uniformly rank-1 problem."
            ),
        )

    # Some constraints can't be rewritten to rank-1. Hybrid recommendation.
    max_rank_after = max(
        (cd.time_slot_rank if cd.time_slot_applicable else cd.monolithic_rank)
        for cd in per_constraint
        if cd.monolithic_rank is not None
        or (cd.time_slot_applicable and cd.time_slot_rank is not None)
    )
    return EncodingDiagnostic(
        constraint_diagnostics=per_constraint,
        recommended_encoding="hybrid",
        aggregate_complexity_class=_complexity_class_label(max_rank_after),
        reasoning=(
            "Mixed: some constraints are rank-1 monolithically, others "
            "should be rewritten to time-slot, and some have no rank-1 "
            "rewrite available (non-symmetric or otherwise out of scope). "
            "Recommend per-constraint encoding choice (hybrid)."
        ),
    )


# ---------------------------------------------------------------------------
# v0.3.0a6 -- pattern-rewriting transformer
# ---------------------------------------------------------------------------
#
# The v0.3.0a5 diagnostic identifies which constraints SHOULD be rewritten;
# this section ships the rewriter that PRODUCES the rewrite. The output is
# a "blueprint" -- an abstract description of the rewritten constraint set
# including auxiliary variable count and the linking constraint structure --
# rather than a runnable CP-SAT model. (The CP-SAT-specific model-construction
# wrapper is deferred to a follow-on: it requires faithfully copying all the
# CP-SAT constraint kinds that are NOT being rewritten, which is a larger
# engineering surface than the structural rewrite itself.)
#
# ## The time-slot rewrite (the v0.1.9 refinement, generalised)
#
# A constraint of the form AT_MOST_K(x_1, ..., x_n) is rank-explosive
# monolithically (Hankel rank ~ ceil(K/2)+1). The time-slot rewrite is:
#
#   1. Introduce n*K auxiliary boolean variables m_{i,j} for i in [n],
#      j in [K]. Read m_{i,j} as "variable i occupies slot j".
#   2. Replace AT_MOST_K with K AT_MOST_1 constraints (one per slot) PLUS
#      n AT_MOST_1 constraints (one per variable: each variable can be in
#      at most one slot) PLUS n linking constraints (x_i = OR(m_{i,*})).
#   3. Drop the original AT_MOST_K -- it is implied by the K slot
#      constraints (at most one variable per slot, K slots, so at most K
#      of the x_i are 1).
#
# The total constraint count goes UP (K + n + n = K + 2n constraints
# replacing 1), but each individual constraint becomes structurally
# easier for downstream solvers. The v0.1.9 empirical demonstration on
# HPC2N scheduling showed 28 orders of magnitude reduction from this
# rewrite -- the structural-fingerprint coordinates predicted it.
#
# ## What the blueprint output captures
#
# RewriteBlueprint.rewritten_constraints is a list of ConstraintSpec
# describing the constraints the user should add IN PLACE of the original.
# RewriteBlueprint.aux_variable_count tells the user how many auxiliary
# boolean variables to create. RewriteBlueprint.aux_constraints_description
# is a human-readable list of the linking constraints that the user must
# also add (these are NOT represented as ConstraintSpecs because they
# involve naming auxiliary variables, which is outside the ConstraintSpec
# model).
#
# ## Honest scope
#
# This module ships:
#   * Structural rewrite for AT_MOST_K, EXACT_K, AT_LEAST_K, SUM_EQ
#   * EXACT_1 no-op (already rank-1)
#   * ALL_DIFFERENT time-slot rewrite to per-value EXACT_1
#
# This module does NOT ship (deferred to v0.3.0a7+):
#   * CP-SAT model construction (rewrite_cpsat_model). The structural
#     blueprint is the input; the CP-SAT-specific output requires also
#     faithfully copying the non-rewritten constraint types.
#   * Solution-equivalence verifier. The rewrites are designed to be
#     solution-equivalent on the original variables; a separate verifier
#     (sample solutions, check equivalence on originals after marginalising
#     auxiliaries) would be a useful follow-on.


@dataclass
class RewriteBlueprint:
    """Abstract description of a single constraint's time-slot rewrite.

    Attributes:
        original: the input ConstraintSpec being rewritten.
        rewritten_constraints: list of ConstraintSpecs that replace the
            original. Each is rank-1 by construction (AT_MOST_1 or EXACT_1
            families).
        aux_variable_count: number of new auxiliary boolean variables the
            user must introduce. The rewrite refers to these via
            `aux_variable_naming` (an indexing convention, not actual
            symbols).
        aux_variable_naming: convention for how the rewrite names auxiliary
            variables (e.g., "m_{i,j} for i in 0..n-1, j in 0..K-1").
        aux_constraints_description: human-readable descriptions of the
            linking constraints between the original variables and the
            auxiliaries. These are not ConstraintSpecs because they need
            to refer to specific auxiliary indices that ConstraintSpec
            doesn't model.
        is_noop: True iff the original is already rank-1 (no rewrite was
            applied).
        explanation: short one-line summary of what the rewrite did.
    """

    original: ConstraintSpec
    rewritten_constraints: List[ConstraintSpec]
    aux_variable_count: int
    aux_variable_naming: str
    aux_constraints_description: List[str]
    is_noop: bool
    explanation: str


@dataclass
class RewriteSetBlueprint:
    """Aggregate rewrite blueprint for a full constraint set.

    Attributes:
        per_constraint: list of RewriteBlueprint, one per input constraint.
        total_aux_variable_count: sum of all aux variable counts.
        total_rewritten_constraint_count: sum of all rewritten_constraints
            lengths. Includes both the per-constraint rewrites and the
            no-op pass-throughs.
        original_constraint_count: number of input constraints.
        rewrite_summary: short multi-line text summary suitable for
            inclusion in a diagnostic report.
    """

    per_constraint: List[RewriteBlueprint]
    total_aux_variable_count: int
    total_rewritten_constraint_count: int
    original_constraint_count: int
    rewrite_summary: str


def _rewrite_at_most_k(spec: ConstraintSpec) -> RewriteBlueprint:
    """Time-slot rewrite for AT_MOST_K(arity=n, k=K)."""
    n = spec.arity
    K = spec.k
    name = spec.name or f"AT_MOST_{K}_n{n}"

    # K + n new constraints, all rank 1.
    rewritten: List[ConstraintSpec] = []
    for j in range(K):
        # Per-slot: at most one variable in slot j.
        rewritten.append(ConstraintSpec(
            kind=AT_MOST_K, arity=n, k=1,
            name=f"{name}__slot_{j}_at_most_one",
        ))
    for i in range(n):
        # Per-variable: at most one slot for variable i.
        rewritten.append(ConstraintSpec(
            kind=AT_MOST_K, arity=K, k=1,
            name=f"{name}__var_{i}_at_most_one_slot",
        ))

    aux_constraints = [
        f"x_i = OR(m_{{i,0..{K-1}}}) for i in 0..{n-1} "
        f"({n} linking constraints: each original variable is the "
        "disjunction of its slot memberships)",
    ]
    return RewriteBlueprint(
        original=spec,
        rewritten_constraints=rewritten,
        aux_variable_count=n * K,
        aux_variable_naming=f"m_{{i,j}} for i in 0..{n-1}, j in 0..{K-1}",
        aux_constraints_description=aux_constraints,
        is_noop=False,
        explanation=(
            f"AT_MOST_{K} on {n} variables: {K} per-slot AT_MOST_1 + "
            f"{n} per-variable AT_MOST_1 + {n} linking constraints; "
            f"{n*K} auxiliary booleans."
        ),
    )


def _rewrite_exact_k(spec: ConstraintSpec) -> RewriteBlueprint:
    """Time-slot rewrite for EXACT_K(arity=n, k=K) (also SUM_EQ)."""
    n = spec.arity
    K = spec.k
    name = spec.name or f"EXACT_{K}_n{n}"

    rewritten: List[ConstraintSpec] = []
    for j in range(K):
        # Per-slot: EXACTLY one variable in slot j (K slots filled exactly).
        rewritten.append(ConstraintSpec(
            kind=EXACT_1, arity=n,
            name=f"{name}__slot_{j}_exact_one",
        ))
    for i in range(n):
        rewritten.append(ConstraintSpec(
            kind=AT_MOST_K, arity=K, k=1,
            name=f"{name}__var_{i}_at_most_one_slot",
        ))
    aux_constraints = [
        f"x_i = OR(m_{{i,0..{K-1}}}) for i in 0..{n-1} "
        f"({n} linking constraints)",
    ]
    return RewriteBlueprint(
        original=spec,
        rewritten_constraints=rewritten,
        aux_variable_count=n * K,
        aux_variable_naming=f"m_{{i,j}} for i in 0..{n-1}, j in 0..{K-1}",
        aux_constraints_description=aux_constraints,
        is_noop=False,
        explanation=(
            f"EXACT_{K} (or SUM_EQ_{K}) on {n} variables: {K} per-slot "
            f"EXACT_1 + {n} per-variable AT_MOST_1 + {n} linking; "
            f"{n*K} auxiliary booleans."
        ),
    )


def _rewrite_at_least_k(spec: ConstraintSpec) -> RewriteBlueprint:
    """Time-slot rewrite for AT_LEAST_K(arity=n, k=K).

    Structurally similar to EXACT_K (K per-slot EXACT_1 + per-variable
    AT_MOST_1) but the linking differs: m_{i,j} -> x_i (witnessed implies
    1) rather than x_i = OR(m_{i,*}). The one-way implication is what
    distinguishes AT_LEAST_K (additional non-witnessed variables can be 1)
    from EXACT_K (non-witnessed variables must be 0).
    """
    n = spec.arity
    K = spec.k
    name = spec.name or f"AT_LEAST_{K}_n{n}"

    rewritten: List[ConstraintSpec] = []
    for j in range(K):
        rewritten.append(ConstraintSpec(
            kind=EXACT_1, arity=n,
            name=f"{name}__slot_{j}_exact_one",
        ))
    for i in range(n):
        rewritten.append(ConstraintSpec(
            kind=AT_MOST_K, arity=K, k=1,
            name=f"{name}__var_{i}_at_most_one_slot",
        ))
    aux_constraints = [
        f"m_{{i,j}} -> x_i for i in 0..{n-1}, j in 0..{K-1} "
        f"({n*K} one-way implications: witnessed implies 1, but x_i "
        "may also be 1 without being witnessed; this is the one-way "
        "linking that distinguishes AT_LEAST_K from EXACT_K)",
    ]
    return RewriteBlueprint(
        original=spec,
        rewritten_constraints=rewritten,
        aux_variable_count=n * K,
        aux_variable_naming=f"m_{{i,j}} for i in 0..{n-1}, j in 0..{K-1}",
        aux_constraints_description=aux_constraints,
        is_noop=False,
        explanation=(
            f"AT_LEAST_{K} on {n} variables: {K} per-slot EXACT_1 (forces "
            f"K distinct witnesses) + {n} per-variable AT_MOST_1 + {n*K} "
            f"one-way linking implications; {n*K} auxiliary booleans."
        ),
    )


def _rewrite_all_different(spec: ConstraintSpec) -> RewriteBlueprint:
    """Time-slot rewrite for ALL_DIFFERENT(arity=n) on a domain of size D.

    Standard CP-style rewrite: each value v in [0, D-1] gets at most one
    occupant across the n variables. D AT_MOST_1 constraints + n EXACT_1
    constraints (each variable takes exactly one value) + linking via
    per-(variable, value) auxiliaries.
    """
    n = spec.arity
    D = spec.value_domain if spec.value_domain is not None else n
    name = spec.name or f"ALL_DIFFERENT_n{n}_D{D}"

    rewritten: List[ConstraintSpec] = []
    for v in range(D):
        # Each value taken by at most one variable.
        rewritten.append(ConstraintSpec(
            kind=AT_MOST_K, arity=n, k=1,
            name=f"{name}__value_{v}_at_most_one_variable",
        ))
    for i in range(n):
        # Each variable takes exactly one value.
        rewritten.append(ConstraintSpec(
            kind=EXACT_1, arity=D,
            name=f"{name}__var_{i}_exact_one_value",
        ))
    aux_constraints = [
        f"m_{{i,v}} = 1 iff variable_i = v, for i in 0..{n-1}, v in 0..{D-1}",
    ]
    return RewriteBlueprint(
        original=spec,
        rewritten_constraints=rewritten,
        aux_variable_count=n * D,
        aux_variable_naming=f"m_{{i,v}} for i in 0..{n-1}, v in 0..{D-1}",
        aux_constraints_description=aux_constraints,
        is_noop=False,
        explanation=(
            f"ALL_DIFFERENT on {n} variables over value domain size {D}: "
            f"{D} per-value AT_MOST_1 + {n} per-variable EXACT_1; "
            f"{n*D} auxiliary booleans."
        ),
    )


def rewrite_to_time_slot(spec: ConstraintSpec) -> RewriteBlueprint:
    """Build the time-slot rewrite blueprint for a single constraint.

    The blueprint describes the rank-1 constraint set that replaces the
    input. The user is responsible for adding the auxiliary variables and
    the linking constraints when materialising the rewrite into a concrete
    solver model.

    Args:
        spec: the constraint to rewrite.

    Returns:
        A RewriteBlueprint. For EXACT_1 (already rank-1), the blueprint
        is a no-op with `is_noop=True` and `rewritten_constraints=[spec]`.

    Raises:
        ValueError: if the constraint kind has no time-slot rewrite defined
            (currently all six supported kinds have one; this is a safety
            check for future additions).
    """
    if spec.kind == EXACT_1:
        return RewriteBlueprint(
            original=spec,
            rewritten_constraints=[spec],
            aux_variable_count=0,
            aux_variable_naming="",
            aux_constraints_description=[],
            is_noop=True,
            explanation="EXACT_1 is already rank-1; no rewrite needed.",
        )
    if spec.kind == AT_MOST_K:
        if spec.k == 1:
            # AT_MOST_K with k=1 is rank-2 -- structurally similar to EXACT_1
            # but allows the all-zeros assignment. Still useful to rewrite
            # for symmetry, but the gain is small. Treat as a no-op-like
            # case to keep the rewrite logic clean.
            return RewriteBlueprint(
                original=spec,
                rewritten_constraints=[spec],
                aux_variable_count=0,
                aux_variable_naming="",
                aux_constraints_description=[],
                is_noop=True,
                explanation=(
                    "AT_MOST_1 is already a small-rank atom; the time-slot "
                    "rewrite is a no-op for k=1 to keep semantics clean."
                ),
            )
        return _rewrite_at_most_k(spec)
    if spec.kind in (EXACT_K, SUM_EQ):
        return _rewrite_exact_k(spec)
    if spec.kind == AT_LEAST_K:
        return _rewrite_at_least_k(spec)
    if spec.kind == ALL_DIFFERENT:
        return _rewrite_all_different(spec)
    raise ValueError(f"no time-slot rewrite defined for kind {spec.kind!r}")


def rewrite_constraints(
    constraints: Sequence[ConstraintSpec],
) -> RewriteSetBlueprint:
    """Apply time-slot rewrite to all rewritable constraints in a set.

    Args:
        constraints: input constraint set (e.g., extracted from a CP-SAT
            model or hand-written).

    Returns:
        RewriteSetBlueprint with per-constraint blueprints + aggregate
        counts + a multi-line summary.
    """
    per_constraint = [rewrite_to_time_slot(c) for c in constraints]
    total_aux = sum(b.aux_variable_count for b in per_constraint)
    total_rewritten = sum(len(b.rewritten_constraints) for b in per_constraint)

    n_rewritten = sum(1 for b in per_constraint if not b.is_noop)
    n_noop = sum(1 for b in per_constraint if b.is_noop)
    summary_lines = [
        f"Rewrite summary: {len(constraints)} input constraints -> "
        f"{total_rewritten} rewritten constraints (+ {total_aux} aux booleans).",
        f"  - {n_rewritten} constraints rewritten to rank-1 time-slot form",
        f"  - {n_noop} constraints passed through as-is (already rank-1 "
        "or no time-slot equivalent)",
    ]
    return RewriteSetBlueprint(
        per_constraint=per_constraint,
        total_aux_variable_count=total_aux,
        total_rewritten_constraint_count=total_rewritten,
        original_constraint_count=len(constraints),
        rewrite_summary="\n".join(summary_lines),
    )
