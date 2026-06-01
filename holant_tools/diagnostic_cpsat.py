"""CP-SAT (OR-Tools) wrapper for the holant-tools diagnostic layer (v0.3.0a5).

Companion to `holant_tools.diagnostic`. This module extracts constraint
structure from a CP-SAT `cp_model.CpModel` instance and runs the abstract
encoding-selection diagnostic on it.

## Usage

```python
from ortools.sat.python import cp_model
from holant_tools.diagnostic_cpsat import diagnose_cpsat_model

model = cp_model.CpModel()
xs = [model.NewBoolVar(f"x{i}") for i in range(50)]
model.AddLessOrEqual(sum(xs), 25)   # AT_MOST_25 capacity constraint
ys = [model.NewBoolVar(f"y{i}") for i in range(10)]
model.AddExactlyOne(ys)             # EXACT_1 assignment constraint

diag = diagnose_cpsat_model(model)
print(diag.recommended_encoding)    # -> 'time_slot'
print(diag.reasoning)
```

## Optional dependency

This module imports `ortools.sat.python.cp_model` lazily; if OR-Tools is
not installed, the import lines raise a clear `ImportError` directing the
user to `pip install ortools`. The rest of `holant-tools` is unaffected.

## Coverage

CP-SAT supports a wide constraint vocabulary; the diagnostic layer
recognises the subset that maps cleanly to symmetric matchgate signatures:

| CP-SAT constraint                | Mapped to                       |
|----------------------------------|----------------------------------|
| AddExactlyOne(vars)              | EXACT_1                          |
| AddAtMostOne(vars)               | AT_MOST_K with k=1               |
| AddAtLeastOne(vars)              | AT_LEAST_K with k=1              |
| AddAllDifferent(vars)            | ALL_DIFFERENT (advisory only)    |
| AddLessOrEqual(sum(bools), k)    | AT_MOST_K                        |
| AddGreaterOrEqual(sum(bools), k) | AT_LEAST_K                       |
| AddEquality(sum(bools), k)       | SUM_EQ (= EXACT_K)               |

Unrecognised constraints (intervals, cumulative, table, automaton, etc.)
are RECORDED in the result's `unmapped_constraints` field for transparency
and the diagnostic proceeds on the recognised subset. This is honest scope:
the diagnostic value applies to the matchgate-mappable subset of the model;
constraints outside that subset are out of scope.

## What this module is NOT

  - Not a solver. It does not call cp_model.CpSolver. It only extracts and
    diagnoses.
  - Not a rewriter. It identifies opportunities but does not produce a
    rewritten CP-SAT model. The next direction (v0.3.0a6+) is to ship a
    `rewrite_cpsat_model(model)` companion that returns a time-slotted
    equivalent.
  - Not a verifier. It does not check that the recognised constraint
    pattern is *correctly* mapped; it trusts the structural pattern
    recognised in the protobuf.

References:
- the project's internal research notes option (epsilon) -- the structural-
  diagnostic LAYER framing this implements.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from .diagnostic import (
    AT_LEAST_K, AT_MOST_K, ALL_DIFFERENT, EXACT_1, EXACT_K, SUM_EQ,
    ConstraintSpec, EncodingDiagnostic, diagnose_constraints,
)


__all__ = [
    "CPSATExtractionResult",
    "from_cpsat_model",
    "diagnose_cpsat_model",
    # v0.4.0a0: model rewriter
    "CPSATRewriteResult",
    "rewrite_cpsat_model",
    # Reason codes for CPSATRewriteResult.help_reason_code (programmatic
    # discriminators that the calling code can dispatch on without parsing
    # human-readable strings).
    "HELP_REASON_REWROTE",
    "HELP_REASON_EMPTY_MODEL",
    "HELP_REASON_ALL_ALREADY_RANK_1",
    "HELP_REASON_NO_RECOGNISED_PATTERNS",
    "HELP_REASON_REWRITES_DISABLED",
    # v0.4.0a1: solution-equivalence verifier
    "CPSATVerificationResult",
    "verify_cpsat_rewrite_equivalence",
    "VERIFY_REASON_EQUIVALENT",
    "VERIFY_REASON_TRIVIAL",
    "VERIFY_REASON_MISSING_SOLUTIONS",
    "VERIFY_REASON_SPURIOUS_SOLUTIONS",
    "VERIFY_REASON_OBJECTIVE_MISMATCH",
    "VERIFY_REASON_ENUMERATION_INCOMPLETE",
]


# Reason codes -- the "we can't help here" signal as a programmatic enum
# (strings keep the dataclass JSON-serialisable). Use these constants in
# branching code; do NOT match against human-readable strings.
HELP_REASON_REWROTE = "rewrote"
HELP_REASON_EMPTY_MODEL = "empty_model"
HELP_REASON_ALL_ALREADY_RANK_1 = "all_already_rank_1"
HELP_REASON_NO_RECOGNISED_PATTERNS = "no_recognised_patterns"
HELP_REASON_REWRITES_DISABLED = "rewrites_disabled"


@dataclass
class CPSATExtractionResult:
    """Result of extracting ConstraintSpec list from a CP-SAT model.

    Attributes:
        recognised: list of ConstraintSpec for constraints we mapped.
        unmapped_constraints: list of (constraint_index, ConstraintProto
            type identifier) tuples for constraints we could not map.
            Reported so the user knows what fraction of their model is
            covered by the diagnostic.
        num_variables: total variable count in the model (for context).
        num_constraints_total: total constraint count (for context).
    """

    recognised: List[ConstraintSpec]
    unmapped_constraints: List[Tuple[int, str]] = field(default_factory=list)
    num_variables: int = 0
    num_constraints_total: int = 0

    @property
    def coverage_ratio(self) -> float:
        """Fraction of constraints the diagnostic was able to map."""
        if self.num_constraints_total == 0:
            return 1.0
        return len(self.recognised) / self.num_constraints_total


def _require_ortools() -> Any:
    """Import ortools.sat.python.cp_model with a clear error if missing."""
    try:
        from ortools.sat.python import cp_model
    except ImportError as e:
        raise ImportError(
            "holant_tools.diagnostic_cpsat requires the OR-Tools "
            "(ortools) package. Install via: pip install ortools. "
            "Note that OR-Tools is NOT a core holant-tools dependency; "
            "it is only required for the CP-SAT integration. The abstract "
            "diagnostic API in holant_tools.diagnostic works without it."
        ) from e
    return cp_model


# Constraint oneof identifiers in the order they appear in CpModelProto's
# `constraint` oneof. Used to detect which submessage is set on a
# ConstraintProto wrapper. The ortools 9.15 wrapper removed `WhichOneof` but
# exposes `has_<field>()` snake_case methods; this helper walks them.
_CONSTRAINT_ONEOF_FIELDS: Tuple[str, ...] = (
    "exactly_one", "at_most_one", "bool_or", "bool_and", "bool_xor",
    "all_diff", "linear", "lin_max", "int_div", "int_mod", "int_prod",
    "element", "circuit", "routes", "table", "inverse", "reservoir",
    "automaton", "interval", "cumulative", "no_overlap", "no_overlap_2d",
    "dummy_constraint",
)


def _which_constraint_oneof(ct: Any) -> Optional[str]:
    """Return the name of the set oneof field on a ConstraintProto, or None.

    Wrapper compatibility: the ortools 9.15+ Python wrapper does not expose
    protobuf-style `WhichOneof`; it exposes `has_<field>()` snake_case
    methods. This helper walks the known field list and returns the first
    that reports `has_*() == True`. Falls back to the (legacy) `WhichOneof`
    API for older ortools versions.
    """
    legacy = getattr(ct, "WhichOneof", None)
    if callable(legacy):
        return legacy("constraint")
    for field_name in _CONSTRAINT_ONEOF_FIELDS:
        checker = getattr(ct, f"has_{field_name}", None)
        if callable(checker) and checker():
            return field_name
    return None


def _bool_vars_only(model_proto: Any, var_indices: List[int]) -> bool:
    """Return True iff every variable index in `var_indices` is Boolean.

    In CP-SAT, a Boolean variable has domain [0, 1]. The protobuf encodes
    this as variables_proto[idx].domain == [0, 1]. We use this check to
    confirm that a linear sum constraint is actually a sum-of-Booleans
    constraint (the only pattern that maps to a symmetric matchgate
    signature -- a sum of integer-valued variables does NOT).
    """
    for idx in var_indices:
        # Negative indices in CP-SAT refer to negation of a Boolean;
        # the corresponding underlying variable is still Boolean.
        true_idx = idx if idx >= 0 else -idx - 1
        if true_idx >= len(model_proto.variables):
            return False
        domain = list(model_proto.variables[true_idx].domain)
        # Boolean domain is exactly [0, 1] (length-2 domain list in CP-SAT
        # protobuf format: two endpoints of a single interval).
        if domain != [0, 1]:
            return False
    return True


def _extract_linear_constraint(
    ct_proto: Any, model_proto: Any,
) -> Optional[ConstraintSpec]:
    """Try to map a linear ConstraintProto to a ConstraintSpec.

    Recognises the pattern: sum of Boolean variables with coefficient 1 each,
    constrained to a single interval [lb, ub] where lb == ub (=> SUM_EQ),
    or [-inf, ub] (=> AT_MOST_K), or [lb, +inf] (=> AT_LEAST_K).

    Returns None if the constraint does not match the recognisable pattern
    (mixed coefficients, integer variables, multiple domains, etc.).
    """
    linear = ct_proto.linear
    if not list(linear.vars):
        return None
    coeffs = list(linear.coeffs)
    var_idxs = list(linear.vars)
    # Pattern: all coefficients are 1 (or -1 if the variable is negated,
    # but in the CP-SAT linear-proto these come as positive coefficients
    # on the (possibly negated) var index).
    if not all(c == 1 for c in coeffs):
        return None
    # All variables must be Boolean.
    if not _bool_vars_only(model_proto, var_idxs):
        return None
    arity = len(var_idxs)
    # Domain interpretation: list of [lb, ub] pairs forming a union of
    # intervals. We only recognise the SINGLE-INTERVAL case here.
    domain = list(linear.domain)
    if len(domain) != 2:
        # Multi-interval domain like "sum is 1 or 3" is not symmetric-
        # matchgate-recognisable; skip.
        return None
    lb, ub = domain[0], domain[1]
    INT_MAX = (1 << 62) - 1
    INT_MIN = -(1 << 62)

    if lb == ub:
        if 0 <= lb <= arity:
            return ConstraintSpec(
                kind=SUM_EQ, arity=arity, k=int(lb),
                name=f"linear_sum_eq_{lb}",
            )
        return None
    if lb <= INT_MIN + 1 and 0 <= ub <= arity:
        return ConstraintSpec(
            kind=AT_MOST_K, arity=arity, k=int(ub),
            name=f"linear_at_most_{ub}",
        )
    if ub >= INT_MAX - 1 and 0 <= lb <= arity:
        return ConstraintSpec(
            kind=AT_LEAST_K, arity=arity, k=int(lb),
            name=f"linear_at_least_{lb}",
        )
    return None


def from_cpsat_model(model: Any) -> CPSATExtractionResult:
    """Extract a ConstraintSpec list from a CP-SAT `cp_model.CpModel`.

    The function reads the model's underlying CpModelProto and pattern-
    matches each constraint against a fixed vocabulary of matchgate-
    mappable constraint kinds (see module docstring for the table).
    Unrecognised constraints are recorded in the result's
    `unmapped_constraints` field for transparency.

    Args:
        model: a `cp_model.CpModel` instance.

    Returns:
        CPSATExtractionResult with the recognised constraints, the
        unmapped-constraint list, and metadata (num_variables,
        num_constraints_total, coverage_ratio).

    Raises:
        ImportError if ortools is not installed.
    """
    cp_model = _require_ortools()
    if not isinstance(model, cp_model.CpModel):
        raise TypeError(
            f"expected cp_model.CpModel, got {type(model).__name__}"
        )
    model_proto = model.Proto()
    num_variables = len(model_proto.variables)
    num_constraints_total = len(model_proto.constraints)

    recognised: List[ConstraintSpec] = []
    unmapped: List[Tuple[int, str]] = []

    for idx, ct in enumerate(model_proto.constraints):
        ct_type = _which_constraint_oneof(ct)
        if ct_type == "exactly_one":
            arity = len(list(ct.exactly_one.literals))
            recognised.append(ConstraintSpec(
                kind=EXACT_1, arity=arity, name=f"exactly_one_{idx}",
            ))
        elif ct_type == "at_most_one":
            arity = len(list(ct.at_most_one.literals))
            recognised.append(ConstraintSpec(
                kind=AT_MOST_K, arity=arity, k=1, name=f"at_most_one_{idx}",
            ))
        elif ct_type == "bool_or":
            arity = len(list(ct.bool_or.literals))
            recognised.append(ConstraintSpec(
                kind=AT_LEAST_K, arity=arity, k=1, name=f"bool_or_{idx}",
            ))
        elif ct_type == "all_diff":
            arity = len(list(ct.all_diff.exprs))
            recognised.append(ConstraintSpec(
                kind=ALL_DIFFERENT, arity=arity, name=f"all_diff_{idx}",
            ))
        elif ct_type == "linear":
            spec = _extract_linear_constraint(ct, model_proto)
            if spec is not None:
                # Re-tag with the constraint's index for traceability.
                spec.name = f"linear_{idx}_{spec.kind.lower()}"
                if spec.k is not None:
                    spec.name += f"_k{spec.k}"
                recognised.append(spec)
            else:
                unmapped.append((idx, "linear (unrecognised pattern)"))
        else:
            unmapped.append((idx, ct_type or "unknown"))

    return CPSATExtractionResult(
        recognised=recognised,
        unmapped_constraints=unmapped,
        num_variables=num_variables,
        num_constraints_total=num_constraints_total,
    )


def diagnose_cpsat_model(model: Any) -> EncodingDiagnostic:
    """One-shot: extract constraints from a CP-SAT model and diagnose them.

    Convenience wrapper combining `from_cpsat_model` + `diagnose_constraints`
    in a single call. Use this when you only need the diagnostic result;
    use `from_cpsat_model` directly when you want to inspect the extraction
    coverage before diagnosing.

    Args:
        model: a `cp_model.CpModel` instance.

    Returns:
        EncodingDiagnostic for the recognised subset of the model.

    Raises:
        ImportError if ortools is not installed.
    """
    extraction = from_cpsat_model(model)
    return diagnose_constraints(extraction.recognised)


# ---------------------------------------------------------------------------
# v0.4.0a0 -- CP-SAT model rewriter
# ---------------------------------------------------------------------------
#
# rewrite_cpsat_model is the materialisation of the v0.3.0a6 abstract rewrite
# blueprint into a runnable CP-SAT model. It is the headline practical
# capability of the diagnostic layer:
#
#     new = rewrite_cpsat_model(model).rewritten_model
#     solver.Solve(new)   # often faster (when applicable)
#
# Crucial design point: the rewriter is HONEST about when it cannot help.
# Many models do not have the structure that benefits from time-slot rewrites
# -- for those, the rewriter returns a copy of the input model AND sets an
# explicit `helped=False` flag with a programmatic `help_reason_code`. The
# calling code can dispatch on the flag without parsing strings.
#
# When `helped == True`, the rewriter has materially changed the model and
# the calling code SHOULD solve the rewritten one. When `helped == False`,
# the rewriter has nothing to offer this particular model and the calling
# code should solve the original (or do whatever it was going to do).
#
# This is the "we can't help here" signal, wired in as a first-class field.


@dataclass
class CPSATRewriteResult:
    """Result of a CP-SAT model rewrite.

    The headline programmatic signal is `helped: bool`. When True, the
    rewriter has applied at least one time-slot rewrite and the calling
    code should solve `rewritten_model`. When False, the rewriter could not
    help this particular model; `rewritten_model` is a copy of the input
    (so the calling code can use it either way), and `help_reason_code`
    explains why.

    Attributes:
        rewritten_model: the (possibly rewritten) CP-SAT model. Always a
            valid CpModel; equivalent to the input when `helped == False`.
        diagnostic: the EncodingDiagnostic that informed the rewrite.
            Provides transparency about what the diagnostic decided.

        helped: True iff at least one constraint was rewritten to a
            time-slot equivalent. This is the "we can / cannot help"
            programmatic signal. Branch on this in calling code.
        help_reason_code: one of the module-level HELP_REASON_* constants.
            Stable enum identifier suitable for branching:
              - HELP_REASON_REWROTE: at least one rewrite was applied.
              - HELP_REASON_EMPTY_MODEL: model had no constraints.
              - HELP_REASON_ALL_ALREADY_RANK_1: every recognised constraint
                is already a rank-1 atom (EXACT_1 / AT_MOST_1). The model
                is in structurally-good form already.
              - HELP_REASON_NO_RECOGNISED_PATTERNS: the model has
                constraints but none matched the diagnostic's recognised
                pattern set (intervals, table, automaton, etc.). The
                rewriter has no view of them.
              - HELP_REASON_REWRITES_DISABLED: the caller passed
                `rewrite_kinds` with no overlap of the model's constraint
                kinds, so no rewrites were applied even though some were
                possible.
        help_reason_text: human-readable single-sentence explanation
            tailored to this specific result. Suitable for logging and
            error messages; NOT for programmatic branching (use
            help_reason_code instead).

        num_original_variables: count of variables in the input model.
            In `rewritten_model`, the original variables retain their
            indices [0, num_original_variables) for clean solution
            read-back.
        aux_variable_count: count of NEW boolean auxiliaries added by
            the rewrite. They occupy indices >= num_original_variables.
        rewrites_applied_to_indices: indices (in the ORIGINAL model's
            constraint list) of constraints that were rewritten.
        rewrites_passed_through_indices: indices of constraints copied
            into the new model unchanged.
        unmapped_constraint_indices: indices of constraints the diagnostic
            could not extract (and which were therefore copied as-is).

        notes: optional free-form notes from the rewrite process.
    """

    rewritten_model: Any
    diagnostic: EncodingDiagnostic

    helped: bool
    help_reason_code: str
    help_reason_text: str

    num_original_variables: int
    aux_variable_count: int
    rewrites_applied_to_indices: List[int]
    rewrites_passed_through_indices: List[int]
    unmapped_constraint_indices: List[int]

    notes: str = ""


def _is_already_rank_1_spec(spec: ConstraintSpec) -> bool:
    """True iff the constraint spec is already a rank-1 atom.

    These atoms do not benefit from the time-slot rewrite (the v0.3.0a6
    `rewrite_to_time_slot` returns a no-op blueprint for them). The CP-SAT
    rewriter detects them up-front to avoid wasted work.
    """
    return (
        spec.kind == EXACT_1
        or (spec.kind == AT_MOST_K and spec.k == 1)
        or (spec.kind == AT_LEAST_K and spec.k == 1)
    )


def _copy_variable(new_model: Any, old_var_proto: Any) -> Any:
    """Re-create a variable in the new model with the same domain."""
    domain = list(old_var_proto.domain)
    name = old_var_proto.name or ""
    if domain == [0, 1]:
        return new_model.NewBoolVar(name)
    # General integer variable: domain is a union of intervals encoded as
    # [lb_0, ub_0, lb_1, ub_1, ...]. Use NewIntVarFromDomain if available;
    # otherwise NewIntVar on the bounding interval (loses tightness on
    # disjoint domains -- a documented edge case).
    cp_model = _require_ortools()
    if hasattr(cp_model, "Domain") and len(domain) > 2:
        d_obj = cp_model.Domain.FromIntervals(
            [[domain[2 * i], domain[2 * i + 1]] for i in range(len(domain) // 2)]
        )
        return new_model.NewIntVarFromDomain(d_obj, name)
    return new_model.NewIntVar(domain[0], domain[-1], name)


def _apply_at_most_k_rewrite(
    new_model: Any,
    var_objs: Sequence[Any],
    K: int,
    name_prefix: str,
) -> int:
    """Materialise the AT_MOST_K time-slot rewrite into `new_model`.

    The rewrite (see `holant_tools.diagnostic._rewrite_at_most_k`):
      - n*K aux booleans m_{i,j}
      - K per-slot AT_MOST_1
      - n per-variable AT_MOST_1 over slots
      - n linking constraints x_i = OR(m_{i,*}) via AddMaxEquality

    Returns the count of aux variables added.
    """
    n = len(var_objs)
    aux = [
        [new_model.NewBoolVar(f"{name_prefix}__m_{i}_{j}") for j in range(K)]
        for i in range(n)
    ]
    # Per-slot: at most one variable per slot
    for j in range(K):
        new_model.AddAtMostOne([aux[i][j] for i in range(n)])
    # Per-variable: each variable in at most one slot
    for i in range(n):
        new_model.AddAtMostOne([aux[i][j] for j in range(K)])
    # Linking: x_i = OR(m_{i,*}) = MAX(m_{i,*})
    for i in range(n):
        new_model.AddMaxEquality(var_objs[i], [aux[i][j] for j in range(K)])
    return n * K


def _apply_exact_k_rewrite(
    new_model: Any,
    var_objs: Sequence[Any],
    K: int,
    name_prefix: str,
) -> int:
    """Materialise EXACT_K / SUM_EQ rewrite. K per-slot EXACT_1 + linking."""
    n = len(var_objs)
    aux = [
        [new_model.NewBoolVar(f"{name_prefix}__m_{i}_{j}") for j in range(K)]
        for i in range(n)
    ]
    for j in range(K):
        new_model.AddExactlyOne([aux[i][j] for i in range(n)])
    for i in range(n):
        new_model.AddAtMostOne([aux[i][j] for j in range(K)])
    for i in range(n):
        new_model.AddMaxEquality(var_objs[i], [aux[i][j] for j in range(K)])
    return n * K


def _iter_domain_values(domain: Sequence[int]) -> Iterable[int]:
    """Enumerate the integer values in a CP-SAT domain proto.

    CP-SAT represents a variable's domain as a flat list `[lo_1, hi_1,
    lo_2, hi_2, ...]` denoting the union of closed intervals
    `[lo_i, hi_i]`. This helper expands it into the explicit value list.
    """
    for i in range(0, len(domain), 2):
        lo, hi = domain[i], domain[i + 1]
        for v in range(lo, hi + 1):
            yield v


def _apply_all_different_rewrite(
    new_model: Any,
    expr_info: Sequence[Tuple[Any, int, int]],
    expr_domains: Sequence[Sequence[int]],
    name_prefix: str,
) -> int:
    """Materialise the ALL_DIFFERENT time-slot rewrite into `new_model`.

    For ALL_DIFFERENT(e_1, ..., e_n) where each e_i = c_i*x_i + b_i is a
    single-variable affine expression with value domain D_i:

      - Introduce m_{i,v} for each (i, v) with v in D_i. Each m_{i,v} is
        the indicator "e_i takes value v".
      - Per-expression EXACT_1: AddExactlyOne(m_{i,*}) for each i (each
        expression takes exactly one value from its domain).
      - Per-value AT_MOST_1: AddAtMostOne(m_{*,v}) over all expressions
        that admit v in their domain (each value is taken by at most one
        expression). Skipped when only one expression admits the value
        (vacuous).
      - Channelling: a single linear equation
            sum_{v in D_i} v * m_{i,v} == c_i * x_i + b_i
        per expression, which (combined with EXACT_1) forces e_i to
        equal the witnessed value.

    Returns the count of auxiliary booleans added.

    Args:
        expr_info: list of (var_obj, coeff, offset) tuples. For the
            plain-variable case (v0.4.0a6), `coeff=1` and `offset=0`. For
            general affine (v0.4.0a9), arbitrary integer coeff/offset.
        expr_domains: list of value domains per expression. Each domain
            is the set {c_i*v + b_i : v in domain(x_i)} (precomputed by
            the caller for clarity).

    Honest scope. Restricted to single-variable affine expressions
    inside AllDifferent (v0.4.0a9). Multi-variable expressions
    (`AddAllDifferent([x + y, z])`) are not handled; the caller's
    NotImplementedError catch falls back to pass-through. Large value
    domains create n * |D| aux booleans, so the rewrite is suited to
    small / discrete value domains (typical of scheduling, assignment,
    rostering use cases).
    """
    n = len(expr_info)
    aux: Dict[Tuple[int, int], Any] = {}
    for i in range(n):
        for v in expr_domains[i]:
            aux[(i, v)] = new_model.NewBoolVar(f"{name_prefix}__m_{i}_{v}")

    # Per-expression EXACT_1.
    for i in range(n):
        new_model.AddExactlyOne([aux[(i, v)] for v in expr_domains[i]])

    # Per-value AT_MOST_1 over the union of all expression domains.
    union_values = set()
    for dom in expr_domains:
        union_values.update(dom)
    for v in sorted(union_values):
        lits = [aux[(i, v)] for i in range(n) if v in set(expr_domains[i])]
        if len(lits) > 1:
            new_model.AddAtMostOne(lits)

    # Channelling: each c_i*x_i + b_i = sum_v(v * m_{i,v}).
    for i in range(n):
        var_obj, coeff, offset = expr_info[i]
        new_model.Add(
            sum(v * aux[(i, v)] for v in expr_domains[i])
            == coeff * var_obj + offset
        )

    return sum(len(expr_domains[i]) for i in range(n))


def _get_all_different_affine_info(ct: Any) -> List[Tuple[int, int, int]]:
    """Extract (var_idx, coeff, offset) for each expression in an
    AddAllDifferent constraint where each expression is single-variable
    affine c*x + b. Multi-variable expressions raise NotImplementedError;
    callers catch and pass through unchanged.
    """
    result: List[Tuple[int, int, int]] = []
    for expr in ct.all_diff.exprs:
        vars_list = list(expr.vars)
        coeffs_list = list(expr.coeffs)
        offset = int(expr.offset)
        if len(vars_list) == 1 and len(coeffs_list) == 1:
            result.append((vars_list[0], int(coeffs_list[0]), offset))
        else:
            raise NotImplementedError(
                "ALL_DIFFERENT with multi-variable expressions inside "
                "(more than one variable per expression) is not supported "
                "in v0.4.0a9; use single-variable affine expressions "
                "c_i*x_i + b_i."
            )
    return result


def _apply_at_least_k_rewrite(
    new_model: Any,
    var_objs: Sequence[Any],
    K: int,
    name_prefix: str,
) -> int:
    """Materialise the AT_LEAST_K time-slot rewrite into `new_model`.

    K per-slot EXACT_1 + per-variable AT_MOST_1 forces K *distinct* variables
    to be witnessed; each witnessed variable is linked to be 1 by a one-way
    implication. Crucially, the linking is m_{i,j} -> x_i (witnessed implies
    1), NOT x_i = OR(m_{i,*}). The latter is correct for AT_MOST_K and
    EXACT_K (where x_i must be 0 if not witnessed) but WRONG for AT_LEAST_K
    (which allows x_i = 1 outside the K witnesses).

    The v0.4.0a0 implementation incorrectly reused the EXACT_K rewrite
    (forcing sum == K rather than sum >= K); v0.4.0a2 fixes it. The
    v0.4.0a1 solution-equivalence verifier was the discovery.

    Returns the count of auxiliary booleans added.
    """
    n = len(var_objs)
    aux = [
        [new_model.NewBoolVar(f"{name_prefix}__m_{i}_{j}") for j in range(K)]
        for i in range(n)
    ]
    # K per-slot EXACT_1: each slot selects one of the n variables.
    for j in range(K):
        new_model.AddExactlyOne([aux[i][j] for i in range(n)])
    # Per-variable AT_MOST_1: a variable is witnessed by at most one slot
    # (ensures K distinct witnesses).
    for i in range(n):
        new_model.AddAtMostOne([aux[i][j] for j in range(K)])
    # Linking: m_{i,j} implies x_i. This is the one-way implication that
    # distinguishes AT_LEAST_K from EXACT_K. Variables NOT witnessed are
    # free to be 0 or 1.
    for i in range(n):
        for j in range(K):
            new_model.AddImplication(aux[i][j], var_objs[i])
    return n * K


def rewrite_cpsat_model(
    model: Any,
    rewrite_kinds: Optional[Sequence[str]] = None,
) -> CPSATRewriteResult:
    """Rewrite rank-explosive CP-SAT constraints to rank-1 time-slot equivalents.

    Takes a CP-SAT `cp_model.CpModel` and returns a new model where each
    rank-explosive constraint (AT_MOST_K with k>1, EXACT_K with k>1,
    AT_LEAST_K with k>1, SUM_EQ with k>1, ALL_DIFFERENT) is replaced by
    its time-slot rewrite (per-slot AT_MOST_1 + per-variable AT_MOST_1 +
    linking via AddMaxEquality). Constraints already at rank-1 atom level
    (EXACT_1, AT_MOST_1, AT_LEAST_1) and constraints outside the recognised
    pattern set (intervals, table, automaton, etc.) are copied to the new
    model unchanged.

    ## The "we can't help here" signal

    Many models do NOT benefit from this rewrite. The returned
    `CPSATRewriteResult` carries an explicit `helped: bool` plus a
    `help_reason_code` constant for branching:

    ```python
    result = rewrite_cpsat_model(model)
    if result.helped:
        solver.Solve(result.rewritten_model)   # the rewrite changed something
    else:
        # rewritten_model is equivalent to model; help_reason_code says why:
        #   HELP_REASON_EMPTY_MODEL        -> nothing to rewrite
        #   HELP_REASON_ALL_ALREADY_RANK_1 -> model already in good form
        #   HELP_REASON_NO_RECOGNISED_PATTERNS -> we can't see this model's structure
        #   HELP_REASON_REWRITES_DISABLED -> caller turned off the rewrites
        solver.Solve(model)
    ```

    ## Honest scope

    - **Solution-equivalent on original variables.** The rewrite preserves
      the set of feasible assignments to the original variables (with
      auxiliary variables marginalised). For optimisation problems, the
      objective is copied unchanged and refers only to original variables,
      so the optimal objective value is preserved.
    - **Performance is conditional.** Time-slot rewrites help when the
      monolithic encoding's branching would explode; on small or already-
      well-structured instances, the larger constraint count may slow CP-SAT
      down. The v0.1.9 HPC2N empirical scan showed 28 orders of magnitude
      reduction on suitable instances; small toy instances may show
      no benefit or a slowdown.
    - **NOT a full constraint-kind copier.** Non-rewritten constraints are
      copied at the protobuf level. This works for constraint types that
      reference variables purely by index (most CP-SAT constraints).
      Interval / cumulative / table / automaton constraints reference
      variables in more complex ways; the protobuf copy will succeed but
      we have not exhaustively tested every constraint type. If you have
      a model that includes these, verify the rewritten model solves
      equivalently before relying on it.

    Args:
        model: a `cp_model.CpModel` instance.
        rewrite_kinds: which constraint kinds to rewrite. Default: all
            rewritable kinds. Pass an empty list to disable all rewrites
            (the result will have `helped=False` and
            `help_reason_code=HELP_REASON_REWRITES_DISABLED`).

    Returns:
        CPSATRewriteResult with the (possibly rewritten) model + metadata
        + the "we can / cannot help" signal.

    Raises:
        ImportError if ortools is not installed.
    """
    cp_model = _require_ortools()
    if not isinstance(model, cp_model.CpModel):
        raise TypeError(
            f"expected cp_model.CpModel, got {type(model).__name__}"
        )
    if rewrite_kinds is None:
        rewrite_kinds_set = {AT_MOST_K, EXACT_K, AT_LEAST_K, SUM_EQ, ALL_DIFFERENT}
    else:
        rewrite_kinds_set = set(rewrite_kinds)

    old_proto = model.Proto()
    extraction = from_cpsat_model(model)
    diagnostic = diagnose_constraints(extraction.recognised)

    new_model = cp_model.CpModel()

    # Step 1: re-create all original variables, preserving indices.
    new_vars: List[Any] = []
    for old_var in old_proto.variables:
        new_vars.append(_copy_variable(new_model, old_var))
    num_original_variables = len(new_vars)

    # Step 2: walk constraints. We need to track:
    #   - which original-constraint index each `extracted` ConstraintSpec
    #     came from (so we can decide rewrite vs copy in the order we
    #     traverse the original constraints).
    # The from_cpsat_model extraction iterates constraints in order and
    # produces either a recognised spec (with name "..._{idx}_...") or an
    # entry in unmapped_constraints. Reconstruct the mapping by re-walking.
    rewrites_applied: List[int] = []
    rewrites_passed_through: List[int] = []
    unmapped_indices: List[int] = []
    aux_variable_count = 0

    for idx, ct in enumerate(old_proto.constraints):
        # Re-classify this constraint using the same logic as from_cpsat_model.
        spec = _classify_constraint_for_rewrite(ct, old_proto, idx)
        if spec is None:
            # Unrecognised -- copy as-is.
            new_ct = new_model.Proto().constraints.add()
            new_ct.copy_from(ct)
            unmapped_indices.append(idx)
            continue

        if _is_already_rank_1_spec(spec) or spec.kind not in rewrite_kinds_set:
            # Recognised but no rewrite -- copy as-is.
            new_ct = new_model.Proto().constraints.add()
            new_ct.copy_from(ct)
            rewrites_passed_through.append(idx)
            continue

        # Apply the rewrite. Extraction may raise NotImplementedError for
        # constraint shapes outside the rewriter's supported scope (e.g.,
        # ALL_DIFFERENT with affine expressions in v0.4.0a6); in those
        # cases we pass the constraint through unchanged.
        try:
            var_indices_in_constraint = _get_constraint_var_indices(ct)
        except NotImplementedError:
            new_ct = new_model.Proto().constraints.add()
            new_ct.copy_from(ct)
            rewrites_passed_through.append(idx)
            continue
        var_objs = [new_vars[abs(v) if v >= 0 else -v - 1] for v in var_indices_in_constraint]
        name_prefix = f"rw_{idx}_{spec.kind.lower()}"

        if spec.kind == AT_MOST_K:
            aux_variable_count += _apply_at_most_k_rewrite(
                new_model, var_objs, spec.k, name_prefix,
            )
        elif spec.kind in (EXACT_K, SUM_EQ):
            aux_variable_count += _apply_exact_k_rewrite(
                new_model, var_objs, spec.k, name_prefix,
            )
        elif spec.kind == AT_LEAST_K:
            aux_variable_count += _apply_at_least_k_rewrite(
                new_model, var_objs, spec.k, name_prefix,
            )
        elif spec.kind == ALL_DIFFERENT:
            # v0.4.0a6: per-(variable, value) channelling for plain
            # integer variables. v0.4.0a9: extended to single-variable
            # affine expressions c*x + b. Multi-variable affine
            # expressions still pass through unchanged.
            try:
                affine_info = _get_all_different_affine_info(ct)
            except (NotImplementedError, AttributeError):
                new_ct = new_model.Proto().constraints.add()
                new_ct.copy_from(ct)
                rewrites_passed_through.append(idx)
                continue
            try:
                expr_info = [
                    (new_vars[var_idx], coeff, offset)
                    for var_idx, coeff, offset in affine_info
                ]
                expr_domains = []
                for var_idx, coeff, offset in affine_info:
                    base_domain = list(
                        _iter_domain_values(list(old_proto.variables[var_idx].domain))
                    )
                    expr_domain = sorted({coeff * v + offset for v in base_domain})
                    expr_domains.append(expr_domain)
            except (NotImplementedError, AttributeError):
                new_ct = new_model.Proto().constraints.add()
                new_ct.copy_from(ct)
                rewrites_passed_through.append(idx)
                continue
            aux_variable_count += _apply_all_different_rewrite(
                new_model, expr_info, expr_domains, name_prefix,
            )
        else:
            new_ct = new_model.Proto().constraints.add()
            new_ct.copy_from(ct)
            rewrites_passed_through.append(idx)
            continue

        rewrites_applied.append(idx)

    # Step 3: copy the objective if present.
    if old_proto.has_objective():
        new_model.Proto().objective.copy_from(old_proto.objective)
    if old_proto.has_floating_point_objective():
        new_model.Proto().floating_point_objective.copy_from(
            old_proto.floating_point_objective
        )

    # Step 4: determine the help signal.
    helped = len(rewrites_applied) > 0
    if helped:
        reason_code = HELP_REASON_REWROTE
        reason_text = (
            f"Rewrote {len(rewrites_applied)} constraint(s) to time-slot "
            f"rank-1 form; added {aux_variable_count} auxiliary boolean(s)."
        )
    else:
        if not old_proto.constraints:
            reason_code = HELP_REASON_EMPTY_MODEL
            reason_text = "Model has no constraints -- nothing to rewrite."
        elif not extraction.recognised and unmapped_indices:
            reason_code = HELP_REASON_NO_RECOGNISED_PATTERNS
            reason_text = (
                f"No constraints matched the diagnostic's recognised pattern "
                f"set ({len(unmapped_indices)} constraint(s) of unrecognised "
                "types). The rewriter has no view of this model's structure."
            )
        elif rewrite_kinds is not None and not rewrite_kinds_set:
            reason_code = HELP_REASON_REWRITES_DISABLED
            reason_text = "Rewrites disabled by caller (`rewrite_kinds=[]`)."
        elif (
            rewrite_kinds is not None
            and extraction.recognised
            and not any(s.kind in rewrite_kinds_set for s in extraction.recognised)
        ):
            reason_code = HELP_REASON_REWRITES_DISABLED
            reason_text = (
                "None of the recognised constraint kinds are in the caller-"
                "supplied `rewrite_kinds` list."
            )
        else:
            # All recognised constraints are rank-1 atoms already.
            reason_code = HELP_REASON_ALL_ALREADY_RANK_1
            reason_text = (
                f"All {len(extraction.recognised)} recognised constraint(s) "
                "are already rank-1 atoms (EXACT_1 / AT_MOST_1 / AT_LEAST_1); "
                "the model is structurally optimal as-is for the rewriter's "
                "viewpoint."
            )

    return CPSATRewriteResult(
        rewritten_model=new_model,
        diagnostic=diagnostic,
        helped=helped,
        help_reason_code=reason_code,
        help_reason_text=reason_text,
        num_original_variables=num_original_variables,
        aux_variable_count=aux_variable_count,
        rewrites_applied_to_indices=rewrites_applied,
        rewrites_passed_through_indices=rewrites_passed_through,
        unmapped_constraint_indices=unmapped_indices,
        notes=(
            f"diagnostic: recommended_encoding={diagnostic.recommended_encoding}, "
            f"aggregate_complexity={diagnostic.aggregate_complexity_class}"
        ),
    )


def _classify_constraint_for_rewrite(
    ct: Any, old_proto: Any, idx: int,
) -> Optional[ConstraintSpec]:
    """Classify a single constraint for the rewriter.

    Mirrors the dispatch in `from_cpsat_model` but per-constraint so we
    can interleave with copying. Returns None if the constraint is not
    recognised.
    """
    ct_type = _which_constraint_oneof(ct)
    if ct_type == "exactly_one":
        return ConstraintSpec(
            kind=EXACT_1, arity=len(list(ct.exactly_one.literals)),
            name=f"exactly_one_{idx}",
        )
    if ct_type == "at_most_one":
        return ConstraintSpec(
            kind=AT_MOST_K, arity=len(list(ct.at_most_one.literals)), k=1,
            name=f"at_most_one_{idx}",
        )
    if ct_type == "bool_or":
        return ConstraintSpec(
            kind=AT_LEAST_K, arity=len(list(ct.bool_or.literals)), k=1,
            name=f"bool_or_{idx}",
        )
    if ct_type == "all_diff":
        return ConstraintSpec(
            kind=ALL_DIFFERENT, arity=len(list(ct.all_diff.exprs)),
            name=f"all_diff_{idx}",
        )
    if ct_type == "linear":
        return _extract_linear_constraint(ct, old_proto)
    return None


def _get_constraint_var_indices(ct: Any) -> List[int]:
    """Extract the variable index list from a recognisable constraint proto."""
    ct_type = _which_constraint_oneof(ct)
    if ct_type == "exactly_one":
        return list(ct.exactly_one.literals)
    if ct_type == "at_most_one":
        return list(ct.at_most_one.literals)
    if ct_type == "bool_or":
        return list(ct.bool_or.literals)
    if ct_type == "linear":
        return list(ct.linear.vars)
    if ct_type == "all_diff":
        # all_diff uses LinearExpressionProto. v0.4.0a9 supports
        # single-variable affine expressions c*x + b (extending v0.4.0a6's
        # plain-variable case). Multi-variable expressions (e.g.,
        # AddAllDifferent([x + y, z])) remain unsupported and raise here;
        # callers catch NotImplementedError and pass the constraint
        # through unchanged.
        indices: List[int] = []
        for expr in ct.all_diff.exprs:
            vars_list = list(expr.vars)
            coeffs_list = list(expr.coeffs)
            if len(vars_list) == 1 and len(coeffs_list) == 1:
                indices.append(vars_list[0])
            else:
                raise NotImplementedError(
                    "ALL_DIFFERENT with multi-variable expressions inside "
                    "(more than one variable per expression, e.g., "
                    "AddAllDifferent([x + y, z])) is not supported in "
                    "v0.4.0a9; use single-variable affine expressions "
                    "c_i*x_i + b_i."
                )
        return indices
    raise ValueError(f"unsupported constraint type {ct_type!r}")


# ---------------------------------------------------------------------------
# v0.4.0a1 -- Solution-equivalence verifier
# ---------------------------------------------------------------------------
#
# The verifier confirms that `rewrite_cpsat_model(M)` preserves the feasible
# set of `M` modulo marginalisation of the auxiliary variables. The v0.4.0a0
# release shipped the rewriter with one small equivalence test (objective
# value match on a 4-project / 2-team instance); without a general verifier,
# trust in the rewriter rests on that single test. The verifier closes that
# gap: any caller, or any new test case, can confirm equivalence on its own
# instance with one function call.
#
# Strategy. For small instances the rigorous semantics is set-equality of
# feasible solutions:
#
#     {assignments x to original vars : x feasible in M}
#       ==
#     {project_to_original(y) : y feasible in M'}
#
# We enumerate both sides via CP-SAT's enumerate_all_solutions parameter
# (with the objective stripped, since objectives narrow enumeration to
# optimal solutions only). The projection drops the auxiliary variables.
# If a caller passes check_objective=True and the original has an objective,
# we additionally re-solve both with the objective intact and compare optima.
#
# Honest scope. Enumeration is exponential in the number of feasible
# solutions. The verifier is intended for SMALL instances where rigorous
# verification is possible; for large instances, the strategy is to verify
# at small scale and rely on size-independent reasoning about the rewrite.
# `enumeration_limit` (default 10_000) bounds the work; if exceeded, the
# verifier returns VERIFY_REASON_ENUMERATION_INCOMPLETE rather than a
# misleading equivalent=True.


# Reason codes -- programmatic enum analogous to HELP_REASON_*.
VERIFY_REASON_EQUIVALENT = "equivalent"
VERIFY_REASON_TRIVIAL = "trivial_rewrite"
VERIFY_REASON_MISSING_SOLUTIONS = "missing_solutions"
VERIFY_REASON_SPURIOUS_SOLUTIONS = "spurious_solutions"
VERIFY_REASON_OBJECTIVE_MISMATCH = "objective_mismatch"
VERIFY_REASON_ENUMERATION_INCOMPLETE = "enumeration_incomplete"


@dataclass
class CPSATVerificationResult:
    """Result of a solution-equivalence check between original and rewritten.

    The headline programmatic signal is `equivalent: bool`. When True, the
    rewriter is verified to preserve the feasible set on the original
    variables for this instance (modulo auxiliary-variable marginalisation).
    When False, `reason_code` is one of:

      - VERIFY_REASON_MISSING_SOLUTIONS: some feasible solution of the
        original has no corresponding solution in the rewritten. The rewrite
        is OVER-CONSTRAINED. `missing_witnesses` lists up to 5 examples.
      - VERIFY_REASON_SPURIOUS_SOLUTIONS: the rewritten has feasible
        solutions whose projection is not feasible in the original. The
        rewrite is UNDER-CONSTRAINED. `spurious_witnesses` lists up to 5.
      - VERIFY_REASON_OBJECTIVE_MISMATCH: feasible sets match but the
        original and rewritten reach different optimal objective values
        (when `check_objective=True`).
      - VERIFY_REASON_ENUMERATION_INCOMPLETE: either model had more feasible
        solutions than `enumeration_limit`. Verifier cannot rule out a bug.

    When `equivalent == True`, the reason is either VERIFY_REASON_EQUIVALENT
    (rewrite was non-trivial; enumeration confirmed equivalence) or
    VERIFY_REASON_TRIVIAL (rewriter passed the model through unchanged, so
    equivalence holds by construction).

    Attributes:
        equivalent: True iff feasible-set equality (and objective match
            when checked) holds.
        reason_code: stable VERIFY_REASON_* constant for branching.
        reason_text: single-sentence human-readable explanation.

        n_original_solutions: count of feasible solutions enumerated for
            the original model.
        n_rewritten_projected_solutions: count of distinct projections of
            the rewritten model's feasible solutions onto the original
            variable indices.

        missing_witnesses: up to 5 assignments feasible in the original
            but not in the rewritten (when reason == MISSING_SOLUTIONS).
            Each is a tuple of ints of length num_original_variables.
        spurious_witnesses: up to 5 projected assignments feasible in the
            rewritten but not in the original (when reason == SPURIOUS).

        optimal_objective_original: optimal value of the original (None if
            not checked or model has no objective).
        optimal_objective_rewritten: optimal value of the rewritten.

        enumeration_limit: the limit that was applied during enumeration.
        enumeration_limit_hit: True iff enumeration was truncated by the
            limit on at least one side.
    """

    equivalent: bool
    reason_code: str
    reason_text: str

    n_original_solutions: int = 0
    n_rewritten_projected_solutions: int = 0

    missing_witnesses: List[Tuple[int, ...]] = field(default_factory=list)
    spurious_witnesses: List[Tuple[int, ...]] = field(default_factory=list)

    optimal_objective_original: Optional[float] = None
    optimal_objective_rewritten: Optional[float] = None

    enumeration_limit: int = 0
    enumeration_limit_hit: bool = False


def _enumerate_solutions(
    model: Any,
    project_to_indices: Sequence[int],
    limit: int,
) -> Tuple[List[Tuple[int, ...]], bool]:
    """Enumerate feasible solutions of `model`, projected onto a variable slice.

    Strips the model's objective (if any) so that CP-SAT enumerates all
    feasible solutions rather than only optimal ones. Returns the list of
    distinct projected assignments and a bool indicating whether the limit
    was reached.

    Args:
        model: a cp_model.CpModel.
        project_to_indices: iterable of variable indices to keep in each
            tuple. Order is preserved.
        limit: maximum number of distinct solutions to collect. Once reached,
            enumeration short-circuits (CP-SAT keeps going but the callback
            stops accumulating new tuples).

    Returns:
        (solutions, limit_hit): list of distinct projected solution tuples
        (deduplicated), and a flag indicating truncation.
    """
    cp_model = _require_ortools()

    # Build an enumeration-only copy of the model. Clearing the objective
    # is essential: with an objective, CP-SAT's enumerate-all-solutions
    # mode iterates only optimal solutions, which is not what we want.
    enum_model = cp_model.CpModel()
    enum_model.Proto().copy_from(model.Proto())
    enum_model.Proto().clear_objective()
    enum_model.Proto().clear_floating_point_objective()

    project_indices = list(project_to_indices)
    collected: List[Tuple[int, ...]] = []
    seen = set()
    limit_hit = False

    class _Collector(cp_model.CpSolverSolutionCallback):
        def __init__(self):
            cp_model.CpSolverSolutionCallback.__init__(self)
            self._stopped = False

        def on_solution_callback(self):
            nonlocal limit_hit
            if self._stopped:
                return
            # SolutionIntegerValue(proto_index) is the value-by-proto-index
            # lookup in ortools 9.15+. The bare-int form of Value(idx) does
            # NOT lookup by index in this version -- it treats idx as a
            # literal constant.
            tup = tuple(
                int(self.SolutionIntegerValue(idx)) for idx in project_indices
            )
            if tup not in seen:
                seen.add(tup)
                collected.append(tup)
                if len(collected) >= limit:
                    limit_hit = True
                    self._stopped = True
                    self.StopSearch()

    solver = cp_model.CpSolver()
    solver.parameters.enumerate_all_solutions = True
    # Single-threaded enumeration is more deterministic and the verifier is
    # intended for small instances anyway.
    solver.parameters.num_search_workers = 1

    collector = _Collector()
    solver.Solve(enum_model, collector)
    return collected, limit_hit


def _solve_for_objective(model: Any) -> Optional[float]:
    """Solve `model` with its objective intact; return optimal value or None.

    Returns None if the model has no objective or solver does not reach
    OPTIMAL. Used by the verifier when check_objective=True.
    """
    cp_model = _require_ortools()
    if not (
        model.Proto().has_objective()
        or model.Proto().has_floating_point_objective()
    ):
        return None
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    status = solver.Solve(model)
    if status != cp_model.OPTIMAL:
        return None
    return solver.ObjectiveValue()


def verify_cpsat_rewrite_equivalence(
    original_model: Any,
    rewrite_result: CPSATRewriteResult,
    *,
    enumeration_limit: int = 10_000,
    check_objective: bool = True,
    max_witnesses: int = 5,
) -> CPSATVerificationResult:
    """Verify that a CP-SAT rewrite preserves the feasible set on original vars.

    For small instances, enumerates all feasible solutions of both the
    original and the rewritten model, projects rewritten solutions onto the
    original variable indices, and checks set equality. When the original
    has an objective and `check_objective=True`, additionally re-solves
    both with the objective intact and compares optima.

    ## When to use this

    - As a test for `rewrite_cpsat_model` on a specific small instance.
    - As a gate before relying on `rewrite_cpsat_model` output in
      production: verify on a small instance of your problem family first.

    ## Honest scope

    - **Enumeration-based.** Cost grows with |feasible set|. The
      `enumeration_limit` (default 10_000) bounds the work; if either model
      has more feasible solutions, returns VERIFY_REASON_ENUMERATION_INCOMPLETE
      with equivalent=False rather than a misleading True.
    - **For small instances.** This is the right primitive for testing the
      rewriter at scale where rigorous verification is possible. Trust at
      production scale follows from size-independent reasoning about the
      rewrite + verification on representative small instances.
    - **helped=False is verified TRIVIALLY.** When the rewriter returned
      helped=False, the rewritten model is structurally a copy of the
      original; equivalence holds by construction and no enumeration is
      performed. The result has reason_code=VERIFY_REASON_TRIVIAL.

    Args:
        original_model: the cp_model.CpModel that was passed to
            rewrite_cpsat_model.
        rewrite_result: the CPSATRewriteResult returned by
            rewrite_cpsat_model on `original_model`.
        enumeration_limit: maximum distinct solutions to enumerate per
            model. Default 10_000.
        check_objective: if True (default), additionally re-solve both
            with the objective and confirm the optimal values match.
        max_witnesses: when equivalence fails, how many witness
            assignments to include in the result for debuggability.
            Default 5.

    Returns:
        CPSATVerificationResult with the verdict + counts + witnesses.

    Raises:
        ImportError if ortools is not installed.
        TypeError if `original_model` is not a CpModel or `rewrite_result`
            is not a CPSATRewriteResult.
    """
    cp_model = _require_ortools()
    if not isinstance(original_model, cp_model.CpModel):
        raise TypeError(
            f"expected original_model to be cp_model.CpModel, "
            f"got {type(original_model).__name__}"
        )
    if not isinstance(rewrite_result, CPSATRewriteResult):
        raise TypeError(
            f"expected rewrite_result to be CPSATRewriteResult, "
            f"got {type(rewrite_result).__name__}"
        )

    # Trivial case: rewriter passed model through unchanged.
    if not rewrite_result.helped:
        return CPSATVerificationResult(
            equivalent=True,
            reason_code=VERIFY_REASON_TRIVIAL,
            reason_text=(
                "Rewriter returned helped=False; rewritten_model is "
                "structurally a copy of the original. Equivalence holds "
                "by construction; no enumeration performed."
            ),
            enumeration_limit=enumeration_limit,
        )

    n_orig_vars = rewrite_result.num_original_variables
    project_indices = list(range(n_orig_vars))

    # Enumerate both feasible sets (objectives stripped inside the helper).
    orig_solutions, orig_limit_hit = _enumerate_solutions(
        original_model, project_indices, enumeration_limit,
    )
    rewritten_solutions, rewritten_limit_hit = _enumerate_solutions(
        rewrite_result.rewritten_model, project_indices, enumeration_limit,
    )

    limit_hit = orig_limit_hit or rewritten_limit_hit

    orig_set = set(orig_solutions)
    rewritten_set = set(rewritten_solutions)
    missing = sorted(orig_set - rewritten_set)
    spurious = sorted(rewritten_set - orig_set)

    if limit_hit:
        return CPSATVerificationResult(
            equivalent=False,
            reason_code=VERIFY_REASON_ENUMERATION_INCOMPLETE,
            reason_text=(
                f"Enumeration limit ({enumeration_limit}) reached on at "
                f"least one model; cannot rule out a discrepancy outside "
                f"the enumerated set."
            ),
            n_original_solutions=len(orig_solutions),
            n_rewritten_projected_solutions=len(rewritten_solutions),
            enumeration_limit=enumeration_limit,
            enumeration_limit_hit=True,
        )

    if missing:
        return CPSATVerificationResult(
            equivalent=False,
            reason_code=VERIFY_REASON_MISSING_SOLUTIONS,
            reason_text=(
                f"Found {len(missing)} feasible original solution(s) with "
                f"no corresponding rewritten solution; rewrite is "
                f"OVER-CONSTRAINED. First {min(len(missing), max_witnesses)} "
                f"shown in missing_witnesses."
            ),
            n_original_solutions=len(orig_solutions),
            n_rewritten_projected_solutions=len(rewritten_solutions),
            missing_witnesses=missing[:max_witnesses],
            enumeration_limit=enumeration_limit,
        )

    if spurious:
        return CPSATVerificationResult(
            equivalent=False,
            reason_code=VERIFY_REASON_SPURIOUS_SOLUTIONS,
            reason_text=(
                f"Found {len(spurious)} rewritten solution(s) whose "
                f"projection is not feasible in the original; rewrite is "
                f"UNDER-CONSTRAINED. First {min(len(spurious), max_witnesses)} "
                f"shown in spurious_witnesses."
            ),
            n_original_solutions=len(orig_solutions),
            n_rewritten_projected_solutions=len(rewritten_solutions),
            spurious_witnesses=spurious[:max_witnesses],
            enumeration_limit=enumeration_limit,
        )

    # Feasible sets agree. Optionally check objective.
    obj_orig: Optional[float] = None
    obj_new: Optional[float] = None
    if check_objective:
        obj_orig = _solve_for_objective(original_model)
        obj_new = _solve_for_objective(rewrite_result.rewritten_model)
        if obj_orig is not None and obj_new is not None and obj_orig != obj_new:
            return CPSATVerificationResult(
                equivalent=False,
                reason_code=VERIFY_REASON_OBJECTIVE_MISMATCH,
                reason_text=(
                    f"Feasible sets agree but optimal objective differs: "
                    f"original={obj_orig}, rewritten={obj_new}."
                ),
                n_original_solutions=len(orig_solutions),
                n_rewritten_projected_solutions=len(rewritten_solutions),
                optimal_objective_original=obj_orig,
                optimal_objective_rewritten=obj_new,
                enumeration_limit=enumeration_limit,
            )

    return CPSATVerificationResult(
        equivalent=True,
        reason_code=VERIFY_REASON_EQUIVALENT,
        reason_text=(
            f"Feasible sets agree ({len(orig_solutions)} distinct original "
            f"assignments)"
            + (
                f"; optimal objective preserved ({obj_orig})."
                if obj_orig is not None
                else "."
            )
        ),
        n_original_solutions=len(orig_solutions),
        n_rewritten_projected_solutions=len(rewritten_solutions),
        optimal_objective_original=obj_orig,
        optimal_objective_rewritten=obj_new,
        enumeration_limit=enumeration_limit,
    )
