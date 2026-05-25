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
- admissibility-geometry/NEXT.md option (epsilon) -- the structural-
  diagnostic LAYER framing this implements.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, List, Optional, Tuple

from .diagnostic import (
    AT_LEAST_K, AT_MOST_K, ALL_DIFFERENT, EXACT_1, EXACT_K, SUM_EQ,
    ConstraintSpec, EncodingDiagnostic, diagnose_constraints,
)


__all__ = [
    "CPSATExtractionResult",
    "from_cpsat_model",
    "diagnose_cpsat_model",
]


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
        ct_type = ct.WhichOneof("constraint")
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
