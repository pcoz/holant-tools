# Example 16 — ALL_DIFFERENT in a timetable assignment (v0.4.0a6 + v0.4.0a9)

This example showcases the **ALL_DIFFERENT CP-SAT rewriter** on a concrete scheduling problem: assigning lectures to time slots when each lecturer has a preferred starting time.

## The problem

A small department has **5 lectures** that must be scheduled. Each lecture has a **lecturer's preferred offset** — some lecturers want to start an hour late (offset +1), some want to start two hours early (offset −2), etc.

The constraint: **no two lectures may finish at the same wall-clock time.** Concretely, if `slot[i]` is the slot index assigned to lecture i and `offset[i]` is lecturer i's preferred offset, the constraint is:

    AllDifferent(slot[0] + offset[0], slot[1] + offset[1], ..., slot[4] + offset[4])

This is `AddAllDifferent` on **affine expressions** — exactly the case v0.4.0a9 extends from the v0.4.0a6 plain-variable rewriter.

## Why this benefits from a rank-1 rewrite

CP-SAT solvers handle `AddAllDifferent` natively, but the constraint is *rank-explosive* in the matchgate-Holant sense: counting feasible assignments has exponential evaluation cost on the naïve encoding. The library's rewrite produces an equivalent **rank-1 time-slot encoding**:

- For each (lecture i, wall-clock value v) pair, introduce a boolean `m_{i,v}` = "lecture i finishes at time v".
- Per-lecture EXACT_1: each lecture has exactly one finish time.
- Per-time AT_MOST_1: each time has at most one lecture.
- Channelling: `Σ_v v · m_{i,v} = slot[i] + offset[i]`.

All structural constraints are rank-1 matchgate atoms. The model size grows from `n` variables to `n + n·|D|` (where |D| is the wall-clock value range), but the resulting Holant network has bounded matchgate rank — a precondition for exact polynomial-time counting / inference / model-counting downstream.

## The workflow

```python
from ortools.sat.python import cp_model
from holant_tools import rewrite_cpsat_model, verify_cpsat_rewrite_equivalence

m = cp_model.CpModel()

# 5 lectures, each assigned a slot in {0, 1, 2, 3, 4}
slots = [m.NewIntVar(0, 4, f"slot_{i}") for i in range(5)]

# Lecturer preferred offsets
offsets = [+1, -2, 0, +2, -1]

# No two lectures may finish at the same wall-clock time
m.AddAllDifferent([slots[i] + offsets[i] for i in range(5)])

# Apply the rewriter (v0.4.0a9 handles the affine expressions)
result = rewrite_cpsat_model(m)
print(f"helped: {result.helped}, aux vars: {result.aux_variable_count}")

# Verify feasible-set equivalence on the original slot variables
verdict = verify_cpsat_rewrite_equivalence(m, result)
print(f"verifier: equivalent={verdict.equivalent}, "
      f"{verdict.n_original_solutions} valid assignments preserved")
```

## What's different from v0.4.0a6

- **v0.4.0a6** handled `AddAllDifferent([x, y, z])` — plain integer variables only. `AddAllDifferent([x + 1, y, z])` passed through unchanged with `helped=False`.
- **v0.4.0a9** handles single-variable affine expressions `c_i * x_i + b_i`. Coefficients can be any integer (including negative). The channelling equation generalises to `Σ_v v · m_{i,v} = c_i * x_i + b_i`.
- Multi-variable expressions (e.g., `AddAllDifferent([x + y, z])`) still pass through unchanged — that's a deferred extension.

## Common-domain analogues

The same affine-ALL_DIFFERENT pattern arises in many real scheduling and assignment problems:

- **Sports tournaments** — `AddAllDifferent([2*team_skill[i] + court[i]])` to keep skill-court combinations distinct.
- **Genome assembly** — distinct read start-positions with offsets (`AddAllDifferent([position[i] + bias[i]])`).
- **Cryptographic permutations** — affine permutations on a finite set (`AddAllDifferent([(a*x + b) mod p for x in domain])`).
- **Network packet scheduling** — distinct arrival deadlines after per-source latencies.

In each case the rewriter exposes the *bounded-rank* structure underlying the constraint, enabling exact polynomial-time counting / model-counting / probability-of-feasibility queries via the matchgate-Holant kernel.

## Verified

See `tests/test_holant_tools.py::test_v040a9_*` for the three regression tests covering:
- Mixed positive offsets (the timetable case): 36 valid assignments preserved.
- Negative + scaled coefficients (`-x, y+5, 2*z`): 56 valid assignments preserved.
- Multi-variable expressions: graceful pass-through.

## References

- The v0.4.0a0 `rewrite_cpsat_model` (Example 14) for the underlying rewriter.
- `docs/insights-and-techniques.md` §4 for the structural-rank analysis of time-slot encodings.
