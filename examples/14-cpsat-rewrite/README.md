# Example 14 — CP-SAT model rewrite (v0.4.0a0)

This example demonstrates the **headline practical workflow** for the `holant-tools` diagnostic layer: take an OR-Tools CP-SAT model with rank-explosive constraints, automatically rewrite them to rank-1 time-slot equivalents, and verify the optimum is preserved.

## The workflow in one block

```python
from ortools.sat.python import cp_model
from holant_tools import diagnose_cpsat_model, rewrite_cpsat_model

model = cp_model.CpModel()
# ... build your model normally ...

# 1. (Optional) Diagnose to understand what the library sees
diag = diagnose_cpsat_model(model)
print(diag.recommended_encoding)  # 'monolithic' / 'time_slot' / 'hybrid'

# 2. Rewrite (or pass through)
result = rewrite_cpsat_model(model)

# 3. Branch on the explicit "we can / cannot help" signal
if result.helped:
    solver = cp_model.CpSolver()
    solver.Solve(result.rewritten_model)
else:
    # The library can't help this model. result.help_reason_code says why:
    #   'empty_model' / 'all_already_rank_1' / 'no_recognised_patterns' /
    #   'rewrites_disabled'
    # Just solve the original.
    solver = cp_model.CpSolver()
    solver.Solve(model)
```

## The toy problem

- **8 projects** must each be assigned to **exactly one of 4 teams** (the `EXACTLY_ONE` constraints — these are already rank-1, no rewrite needed).
- **Each team can take at most 3 projects** (the rank-explosive `AT_MOST_3` constraints — these get rewritten).
- Minimize total assignment cost.

What the diagnostic reports:
- `EXACT_1` constraints: rank 1, "already polynomial" — no rewrite needed.
- `AT_MOST_3` constraints: rank ~3 (rank-explosive), recommended `time_slot` rewrite to `K=3` per-slot `AT_MOST_1` + `n=8` per-variable `AT_MOST_1` + `n=8` linking, with `n*K = 24` auxiliary booleans per team.

What the rewriter produces:
- A new CP-SAT model where the 4 `AT_MOST_3` constraints are replaced by their time-slot equivalents.
- The 8 `EXACT_1` constraints are copied unchanged (they were already optimal).
- The objective is copied (still references only the original variables).
- The original 32 boolean variables retain indices `[0, 32)`; the new aux booleans occupy indices `[32, 32 + 96)` (96 = 4 teams × 24 aux per team).

## Honest calibration — when does this actually speed things up?

**This small instance gets no measurable speedup.** Both the original and rewritten models solve in milliseconds on a laptop. Time-slot rewrites pay off when the monolithic encoding would cause deep branching — typically:

- Large `AT_MOST_K` on hundreds of variables.
- Tight capacity (k close to a small fraction of n).
- Long solve times where CP-SAT is exploring exponentially many partial assignments.

The v0.1.9 empirical scan on the HPC2N parallel-workload archive showed **28 orders of magnitude** reduction on suitable instances. The diagnostic's `recommended_encoding` field tells you up-front whether your instance is in that class.

**The headline programmatic signal**: `result.helped: bool`. When `False`, the library is explicitly telling you it can't improve this model — solve the original. When `True`, the library has materially changed the structure and the rewritten model is the one to solve.

## Running

```bash
pip install holant-tools ortools
python cpsat_rewrite_demo.py
```

Expected output (abridged):

```
Original model: 32 variables, 12 constraints.

--- Diagnostic (BEFORE rewrite) ---
  recommended_encoding: time_slot
  aggregate_complexity: rank-1 polynomial (after rewrite)
  per-constraint:
    exactly_one_0: rank=1, class=rank-1 polynomial
    ...
    linear_8_at_most_k_k3: rank=3, class=rank-3 polynomial (small constant)
    ...

--- Rewriting ---
  helped: True
  help_reason_code: 'rewrote'
  help_reason_text: Rewrote 4 constraint(s) to time-slot rank-1 form; added 96 auxiliary boolean(s).
  num_original_variables: 32
  aux_variable_count: 96
  rewrites_applied_to_indices: [8, 9, 10, 11]
  rewrites_passed_through_indices: [0, 1, 2, 3, 4, 5, 6, 7]

--- Solving both for equivalence verification ---
  [original] status=OPTIMAL, objective=<value>, solve_time=<ms>
  [rewritten] status=OPTIMAL, objective=<value>, solve_time=<ms>
OK: Optimal objective preserved (<value> in both).
```

## See also

- [`../../holant_tools/diagnostic.py`](../../holant_tools/diagnostic.py) — the abstract diagnostic and rewrite blueprint (the structural layer; no `ortools` dep).
- [`../../holant_tools/diagnostic_cpsat.py`](../../holant_tools/diagnostic_cpsat.py) — the CP-SAT extractor and rewriter (this example's main entry points).
- `examples/09-swf-parser/` — the empirical demonstration of the 28-orders-of-magnitude time-slot win on HPC2N traces.
