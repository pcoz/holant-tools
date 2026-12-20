"""Top-level SRP (Simultaneous Realizability Problem) solver.

Glues together the v0.2 pieces:
  1. classify_form: Cai-Lu Form of each signature (informational).
  2. realizability_subvariety: build B(sigma_i) in M for each sigma_i.
  3. intersect_subvarieties: decide whether the intersection is non-empty.

The sufficient-condition step that completes Cai-Lu Theorem 4.1.
"""

from __future__ import annotations
from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

from .signatures import Signature, Recurrence, find_recurrence
from .realizability import (
    FormClassification,
    Subvariety,
    classify_form,
    realizability_subvariety,
)
from .intersection import IntersectionResult, intersect_subvarieties


@dataclass
class SRPResult:
    """Outcome of a full SRP decision."""

    feasible: bool
    witness: Optional[dict] = None
    individual_results: List[Tuple[Signature, Optional[FormClassification]]] = field(
        default_factory=list
    )
    subvarieties: List[Subvariety] = field(default_factory=list)
    intersection: Optional[IntersectionResult] = None
    notes: str = ""

    @property
    def infeasible_signatures(self) -> List[Signature]:
        return [sig for sig, fc in self.individual_results if fc is None]


def srp_solve(
    signatures: Sequence[Signature],
    modulus: Optional[int] = None,
    chart: str = "primary",
) -> SRPResult:
    """Decide the Simultaneous Realizability Problem (Cai-Lu 2011).

    Args:
        signatures: list of symmetric signatures to be jointly realized.
        modulus: optional finite-field modulus p. If given, search for a
            common basis in F_p; otherwise search over the algebraic closure
            of Q.
        chart: which chart of M to search (v0.3.0a1):
            - "primary" (default): β = [[1, u], [1, v]]. v0.1+ behaviour.
            - "secondary": β = [[u, 1], [v, 1]]. Covers bases that primary
              misses (first column has a zero entry).
            Use `srp_solve_multi_chart` to try both automatically.

    Returns:
        SRPResult with:
            - feasible: True iff all signatures are individually realizable
              AND a common basis exists in M.
            - witness: a basis (u, v) in M realizing all signatures, in
              the requested chart's parameterisation.
            - individual_results: per-signature Form classification.
            - subvarieties: per-signature B(sigma_i).
            - intersection: low-level IntersectionResult.

    A signature that fails Theorem 2.5 (individually non-realizable) makes
    the whole SRP infeasible regardless of basis choice; we short-circuit.
    """
    individual: List[Tuple[Signature, Optional[FormClassification]]] = []
    infeasible_individually: List[Signature] = []
    for sig in signatures:
        fc = classify_form(sig)
        individual.append((sig, fc))
        if fc is None:
            infeasible_individually.append(sig)

    if infeasible_individually:
        names = [s.name or "<unnamed>" for s in infeasible_individually]
        return SRPResult(
            feasible=False,
            individual_results=individual,
            notes=f"individual realizability fails for: {names}",
        )

    subvarieties = [realizability_subvariety(sig, chart=chart) for sig in signatures]
    intersection = intersect_subvarieties(subvarieties, modulus=modulus)

    return SRPResult(
        feasible=intersection.feasible,
        witness=intersection.witness if intersection.feasible else None,
        individual_results=individual,
        subvarieties=subvarieties,
        intersection=intersection,
        notes=intersection.notes,
    )


def _holant_c_unary_subvariety(values: Tuple, chart: str = "primary") -> Subvariety:
    """Realisability subvariety of an arity-1 signature on the given chart.

    Computed directly via the chart's pullback formula, bypassing the v0.1
    `realizability_subvariety` arity-1 trivial path (which would treat any
    arity-1 signature as trivially realisable on all of M -- correct for
    arity 0 but a simplification for arity 1).

    For chart 1 (β = [[1, u], [1, v]]):
        τ_0(u, v) = σ_0 + u · σ_1
        τ_1(u, v) = σ_0 + v · σ_1
    For chart 2 (β = [[u, 1], [v, 1]]):
        τ_0(u, v) = u · σ_0 + σ_1
        τ_1(u, v) = v · σ_0 + σ_1

    The two parity branches:
      - even (τ_k = 0 for odd k):  τ_1 = 0
      - odd  (τ_k = 0 for even k): τ_0 = 0

    For the pinning signatures δ_0 = (1, 0) and δ_1 = (0, 1):

    | Sig    | Chart    | τ_0       | τ_1       | Even branch | Odd branch  |
    |--------|----------|-----------|-----------|-------------|-------------|
    | δ_0    | primary  | 1         | 1         | infeasible  | infeasible  |
    | δ_0    | secondary| U         | V         | V = 0       | U = 0       |
    | δ_1    | primary  | U         | V         | V = 0       | U = 0       |
    | δ_1    | secondary| 1         | 1         | infeasible  | infeasible  |

    So δ_0 is realisable only on chart 2; δ_1 only on chart 1. **Holant^c
    requires BOTH on the SAME basis** — which is impossible in either single
    chart. Multi-chart Holant^c is the operational primitive: try each chart
    independently and accept the result. (In practice, Holant^c on a single
    chart with non-trivial F is often infeasible, which is the expected
    Cai-Lu-Xia dichotomy behaviour for #P-hard Holant problems.)
    """
    from sympy import sympify
    from .realizability import U, V, Subvariety
    from .signatures import Signature

    if len(values) != 2:
        raise ValueError(f"unary signature must have length 2, got {len(values)}")
    from ._exact import to_exact
    sig_0, sig_1 = to_exact(values[0]), to_exact(values[1])

    if chart == "primary":
        tau_0 = sig_0 + U * sig_1
        tau_1 = sig_0 + V * sig_1
    elif chart == "secondary":
        tau_0 = U * sig_0 + sig_1
        tau_1 = V * sig_0 + sig_1
    elif chart == "identity":
        # v0.4.0a7: at β = Id, the pullback is the identity map, so
        # τ_k = σ_k. For δ_0 = (1, 0): τ = (1, 0), even branch (τ_1 = 0)
        # is vacuously satisfied. For δ_1 = (0, 1): τ = (0, 1), odd
        # branch (τ_0 = 0) is vacuously satisfied. Holant^c at identity
        # is therefore feasible whenever every σ ∈ F is also identity-
        # realisable (i.e., σ has parity-zero structure on some branch).
        tau_0 = sig_0
        tau_1 = sig_1
    else:
        raise ValueError(
            f"unknown chart {chart!r}; expected 'primary', 'secondary', "
            f"or 'identity'"
        )

    # Even branch: odd-weight tau (= tau_1) must vanish.
    # Odd branch: even-weight tau (= tau_0) must vanish.
    even_eqs = [tau_1]
    odd_eqs = [tau_0]

    # Proxy signature for the Subvariety dataclass (the actual arity-1
    # signature isn't a symmetric Signature in our dataclass sense, but the
    # proxy preserves consistency for intersect_subvarieties).
    proxy = Signature(values=(sig_0, sig_1), kind="recognizer",
                      name=f"unary({sig_0}, {sig_1})")
    return Subvariety(
        proxy, even_eqs, odd_eqs,
        tau=[tau_0, tau_1], is_trivial=False, chart=chart,
    )


def srp_solve_holant_c(
    signatures: Sequence[Signature],
    modulus: Optional[int] = None,
    chart: str = "primary",
) -> SRPResult:
    """Solve the Holant^c SRP: F augmented with the two pinning unary signatures.

    Holant^c is the Holant problem class where the unary signatures δ_0 = (1, 0)
    and δ_1 = (0, 1) are freely available (free pinning of any variable to 0
    or 1). For matchgate realisability, this requires F ∪ {δ_0, δ_1} to be
    jointly realisable on a common basis -- typically a *much stronger*
    constraint than F alone, which is why Holant^c is #P-hard for most F
    where Holant(F) might be polynomial.

    Args:
        signatures: F = list of symmetric signatures.
        modulus: optional finite-field modulus.
        chart: 'primary' or 'secondary' chart of M. Use srp_solve_holant_c_multi_chart
            to try both.

    Returns:
        SRPResult. Note that even when srp_solve(F) is feasible,
        srp_solve_holant_c(F) may be infeasible.

    Implementation: builds F's subvarieties as usual, plus the unary
    subvarieties for δ_0 and δ_1 via `_holant_c_unary_subvariety`, then
    intersects.
    """
    from .realizability import realizability_subvariety

    individual: List[Tuple[Signature, Optional[FormClassification]]] = []
    infeasible_individually: List[Signature] = []
    for sig in signatures:
        fc = classify_form(sig)
        individual.append((sig, fc))
        if fc is None:
            infeasible_individually.append(sig)
    if infeasible_individually:
        names = [s.name or "<unnamed>" for s in infeasible_individually]
        return SRPResult(
            feasible=False,
            individual_results=individual,
            notes=f"individual realizability fails for: {names}",
        )

    f_subvarieties = [realizability_subvariety(sig, chart=chart) for sig in signatures]
    delta_0 = _holant_c_unary_subvariety((1, 0), chart=chart)
    delta_1 = _holant_c_unary_subvariety((0, 1), chart=chart)
    all_subvarieties = f_subvarieties + [delta_0, delta_1]
    intersection = intersect_subvarieties(all_subvarieties, modulus=modulus)

    return SRPResult(
        feasible=intersection.feasible,
        witness=intersection.witness if intersection.feasible else None,
        individual_results=individual,
        subvarieties=all_subvarieties,
        intersection=intersection,
        notes=f"Holant^c (chart={chart}): {intersection.notes}",
    )


def srp_solve_holant_c_multi_chart(
    signatures: Sequence[Signature],
    modulus: Optional[int] = None,
) -> SRPResult:
    """Multi-chart Holant^c SRP: try all charts, return first feasible.

    See `srp_solve_holant_c` for the Holant^c semantics, and
    `srp_solve_multi_chart` for the multi-chart pattern.

    Chart order: primary → secondary → identity (v0.4.0a7). The identity
    chart is a single point (β = Id) and is the only place where both δ_0
    and δ_1 are simultaneously realisable (on different parity branches);
    a Holant^c with all-identity-realisable F therefore becomes feasible
    there even though it is provably infeasible in primary and secondary.
    """
    res_p = srp_solve_holant_c(signatures, modulus=modulus, chart="primary")
    if res_p.feasible:
        res_p.notes = f"chart=primary; {res_p.notes}"
        return res_p
    res_s = srp_solve_holant_c(signatures, modulus=modulus, chart="secondary")
    if res_s.feasible:
        res_s.notes = f"chart=secondary (primary failed); {res_s.notes}"
        return res_s
    res_i = srp_solve_holant_c(signatures, modulus=modulus, chart="identity")
    if res_i.feasible:
        res_i.notes = f"chart=identity (primary + secondary failed); {res_i.notes}"
        return res_i
    res_i.notes = (
        f"Holant^c infeasible on all three charts; primary: {res_p.notes}; "
        f"secondary: {res_s.notes}; identity: {res_i.notes}"
    )
    return res_i


def srp_solve_multi_chart(
    signatures: Sequence[Signature],
    modulus: Optional[int] = None,
) -> SRPResult:
    """Decide SRP by trying both charts of M (v0.3.0a1).

    The basis manifold M = GL_2/~ is 2-dimensional. The v0.1+ default chart
    β = [[1, u], [1, v]] (here called "primary") covers all of M except a
    measure-zero subset where the first column has a zero entry. The
    "secondary" chart β = [[u, 1], [v, 1]] covers the complementary region.

    Together, the two charts decide SRP completely (modulo a single edge
    case — the identity basis equivalence class — which is irrelevant for
    positive-dimensional realizability loci).

    This function tries primary first (backwards compatible with v0.1+);
    if infeasible, falls back to secondary; returns the first feasible
    result. If neither succeeds, the secondary result is returned (with
    its `notes` field describing the multi-chart attempt).

    Args:
        signatures: list of symmetric signatures.
        modulus: optional finite-field modulus.

    Returns:
        SRPResult. The `notes` field describes which chart succeeded
        (or that both failed).
    """
    result_primary = srp_solve(signatures, modulus=modulus, chart="primary")
    if result_primary.feasible:
        result_primary.notes = f"chart=primary; {result_primary.notes}"
        return result_primary

    result_secondary = srp_solve(signatures, modulus=modulus, chart="secondary")
    if result_secondary.feasible:
        result_secondary.notes = f"chart=secondary (primary failed); {result_secondary.notes}"
        return result_secondary

    # v0.4.0a7: third "chart" at the single identity point. The 2-chart
    # cover above misses *only* β = Id; in particular it cannot certify
    # SRP feasibility for configurations whose only realising basis is
    # identity itself.
    result_identity = srp_solve(signatures, modulus=modulus, chart="identity")
    if result_identity.feasible:
        result_identity.notes = (
            f"chart=identity (primary + secondary failed); {result_identity.notes}"
        )
        return result_identity

    result_identity.notes = (
        f"infeasible on all three charts; primary: {result_primary.notes}; "
        f"secondary: {result_secondary.notes}; identity: {result_identity.notes}"
    )
    return result_identity


# ---------------------------------------------------------------------------
# Field-extension distance: minimum field where the SRP becomes feasible
# ---------------------------------------------------------------------------
#
# v0.2's srp_solve(signatures, modulus=p) decides SRP feasibility over a
# specific field (Q-bar or F_p). The Cai-Lu sec 5.1 mod-7 phenomenon --
# infeasible over Q-bar and F_2/3/5; feasible over F_7 -- shows that the
# *minimum* prime p where SRP becomes feasible is itself a structural
# invariant of the configuration, not just a solver parameter.
#
# `field_extension_distance` promotes this from solver parameter to output
# coordinate. It iterates Q-bar (if requested) then ascending primes,
# returning the FIRST feasible field. The result distinguishes "feasible
# over Q-bar" (distance 0) from "feasible over F_p" (distance p) from
# "exceeds_max" (no feasibility in the tried fields).


_DEFAULT_PRIMES_FOR_DISTANCE = [2, 3, 5, 7, 11, 13, 17, 19, 23]


@dataclass
class FieldExtensionDistanceResult:
    """Minimum field over which the SRP becomes feasible.

    Attributes:
        distance: 0 if feasible over the algebraic closure of Q;
            the prime p if F_p is the minimum feasible finite field;
            None if no feasibility was found among the tried fields.
        min_feasible_field: human-readable label of the minimum feasible
            field ("Q-bar", "F_p"), or None.
        witness: basis (u, v) witnessing feasibility, or None.
        fields_tried: per-field trace as (label, feasible, witness_or_None).
        primes_tried: ascending list of primes that were searched.
        individual_infeasibility: signature names that fail Theorem 2.5
            (short-circuits the whole search).
        status: one of
            "feasible_in_Q_bar"
            "feasible_in_F_p"
            "exceeds_max"
            "individually_infeasible"
        notes: free-form summary.
    """

    distance: Optional[int]
    min_feasible_field: Optional[str] = None
    witness: Optional[dict] = None
    fields_tried: List[Tuple[str, bool, Optional[dict]]] = field(default_factory=list)
    primes_tried: List[int] = field(default_factory=list)
    individual_infeasibility: List[str] = field(default_factory=list)
    status: str = "computed"
    notes: str = ""

    @property
    def feasible(self) -> bool:
        """Convenience: True iff some searched field was feasible.

        Matches the `feasible: bool` field on `SRPResult`, `IntersectionResult`,
        `MinCostFlowResult`, and other sibling result types.
        """
        return self.status in ("feasible_in_Q_bar", "feasible_in_F_p")

    def __repr__(self) -> str:
        if self.status == "individually_infeasible":
            return (f"FieldExtensionDistanceResult(distance=None, "
                    f"individually_infeasible={self.individual_infeasibility})")
        if self.status == "feasible_in_Q_bar":
            return f"FieldExtensionDistanceResult(distance=0, field='Q-bar', witness={self.witness})"
        if self.status == "feasible_in_F_p":
            return (f"FieldExtensionDistanceResult(distance={self.distance}, "
                    f"field='F_{self.distance}', witness={self.witness})")
        if self.status == "exceeds_max":
            return (f"FieldExtensionDistanceResult(distance>max(tried), "
                    f"tried={[label for label, _, _ in self.fields_tried]})")
        return f"FieldExtensionDistanceResult(distance={self.distance}, status={self.status!r})"


def field_extension_distance(
    signatures: Sequence[Signature],
    primes_to_try: Optional[Sequence[int]] = None,
    include_algebraic_closure: bool = True,
) -> FieldExtensionDistanceResult:
    """Compute the field-extension distance of an SRP configuration.

    Tries the algebraic closure of Q first (unless disabled), then
    ascending primes. Returns the minimum field where the SRP is feasible.

    Args:
        signatures: list of symmetric signatures.
        primes_to_try: ascending list of primes to search F_p over.
            Defaults to [2, 3, 5, 7, 11, 13, 17, 19, 23]. Must be sorted
            ascending; the function reports the FIRST feasible field.
        include_algebraic_closure: whether to try Q-bar first. If True
            and Q-bar is feasible, distance = 0 and no primes are tried.
            If False, the search is restricted to finite fields.

    Returns:
        FieldExtensionDistanceResult.

    Example:
        Cai-Lu sec 5.1 (#_7 Pl-Rtw-Mon-3CNF):

            >>> from holant_tools import field_extension_distance, examples
            >>> result = field_extension_distance(
            ...     [examples.EQUALITY_2_REC, examples.OR_k_GEN(3)]
            ... )
            >>> result.distance
            7
            >>> result.min_feasible_field
            'F_7'
    """
    if primes_to_try is None:
        primes_to_try = list(_DEFAULT_PRIMES_FOR_DISTANCE)
    primes_to_try = list(primes_to_try)
    if any(primes_to_try[i] >= primes_to_try[i + 1] for i in range(len(primes_to_try) - 1)):
        raise ValueError(f"primes_to_try must be strictly ascending, got {primes_to_try}")

    fields_tried: List[Tuple[str, bool, Optional[dict]]] = []
    individual_failures: List[str] = []

    if include_algebraic_closure:
        result_qbar = srp_solve(signatures)
        if result_qbar.infeasible_signatures:
            individual_failures = [
                s.name or "<unnamed>" for s in result_qbar.infeasible_signatures
            ]
            return FieldExtensionDistanceResult(
                distance=None,
                fields_tried=[("Q-bar", False, None)],
                individual_infeasibility=individual_failures,
                status="individually_infeasible",
                notes=(
                    f"Short-circuit: individually non-realisable signatures "
                    f"{individual_failures} make the SRP infeasible over every "
                    f"field."
                ),
            )
        fields_tried.append(
            ("Q-bar", result_qbar.feasible, result_qbar.witness if result_qbar.feasible else None)
        )
        if result_qbar.feasible:
            return FieldExtensionDistanceResult(
                distance=0,
                min_feasible_field="Q-bar",
                witness=result_qbar.witness,
                fields_tried=fields_tried,
                status="feasible_in_Q_bar",
                notes="Feasible over the algebraic closure of Q; no field extension needed.",
            )

    primes_actually_tried: List[int] = []
    for p in primes_to_try:
        result_p = srp_solve(signatures, modulus=p)
        primes_actually_tried.append(p)
        if result_p.infeasible_signatures and not individual_failures:
            individual_failures = [
                s.name or "<unnamed>" for s in result_p.infeasible_signatures
            ]
        fields_tried.append(
            (f"F_{p}", result_p.feasible, result_p.witness if result_p.feasible else None)
        )
        if result_p.feasible:
            return FieldExtensionDistanceResult(
                distance=p,
                min_feasible_field=f"F_{p}",
                witness=result_p.witness,
                fields_tried=fields_tried,
                primes_tried=primes_actually_tried,
                status="feasible_in_F_p",
                notes=(
                    f"Minimum feasible field: F_{p}. Configuration is "
                    f"infeasible over Q-bar and over F_q for every q < {p} "
                    f"that was tried."
                ),
            )

    return FieldExtensionDistanceResult(
        distance=None,
        fields_tried=fields_tried,
        primes_tried=primes_actually_tried,
        individual_infeasibility=individual_failures,
        status="exceeds_max",
        notes=(
            f"No feasibility found among Q-bar and primes "
            f"{primes_actually_tried}. The configuration may be infeasible "
            f"on the tried chart of M (cf. NON_SYMMETRIC.md), or the true "
            f"minimum prime may be larger than max(primes_to_try)."
        ),
    )
