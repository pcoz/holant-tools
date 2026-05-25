# `holant-tools` programmer's guide

**A practical guide to using this library, written for working programmers — not complexity theorists.**

This guide answers four questions:

1. **What is `holant-tools` actually for?** (the one-line + the one-paragraph answer)
2. **When should I reach for it?** (the situations where it pays off, including non-obvious ones)
3. **What do I call, and in what order?** (the API workflows, with runnable snippets)
4. **When does it *not* help, and how do I tell?** (the honest signal)

If you only have 5 minutes, read sections 1 and 2. If you have a problem in front of you, jump to section 3 and find the workflow that matches. Section 4 is for the moment when the library says it can't help you and you want to understand why.

> **Other docs:** the [README](../README.md) is the project landing page; [`holant-tools-theory.md`](holant-tools-theory.md) covers the mathematics; [`holant-tools-applications.md`](holant-tools-applications.md) covers domain applications. This guide is the *bridge* between those — pure programmer-perspective, no theorems.

---

## 1. What `holant-tools` is actually for

**One line:** if you have a combinatorial-optimisation or constraint-counting problem, `holant-tools` tells you *whether* and *how* to encode it so that a polynomial-time matching-based algorithm gives you the exact answer instead of a heuristic.

**One paragraph:** the library decides, in polynomial time, whether your problem has matchgate structure — a specific tractable corner of computational complexity that includes (i) certain CSP families like `#_7 Pl-Rtw-Mon-3CNF` that look intractable but aren't, (ii) bipartite assignment / scheduling with capacity constraints that compile to time-slot encodings, (iii) free-fermion / matchgate quantum circuits, (iv) planar perfect-matching counts and partition functions, and (v) increasingly, ordinary OR-Tools / CP-SAT models with rank-explosive constraints that benefit from a structural rewrite. When the library says "yes, your problem has matchgate structure," you get a constructive procedure (basis + decomposition); when it says "no," you've learned something concrete about why your problem is hard.

**For the average working programmer**, the two highest-leverage uses are:

- **CP-SAT preflight.** Pass your existing `cp_model.CpModel` through `rewrite_cpsat_model`. If `result.helped == True`, solve the rewritten model — sometimes orders of magnitude faster. If `False`, the library is explicit that it can't help, and you just solve the original.
- **Exact counting of solutions.** For weighted-model-counting and probabilistic-inference queries on tractable structures, the Holant evaluator returns the exact count in polynomial time. CP-SAT and Gurobi don't natively count.

The rest of this guide is concrete recipes for these and other use cases.

---

## 2. When should I reach for `holant-tools`?

The five situations where the library pays off, ordered from **most-obvious** to **least-obvious**:

### 2.1 You have a CP-SAT / OR-Tools model and want it to solve faster

**Symptom:** you've built a `cp_model.CpModel`, the solve is slow, and you suspect the encoding is the problem.

**What to try:**

```python
from holant_tools import diagnose_cpsat_model, rewrite_cpsat_model

diag = diagnose_cpsat_model(model)
print(diag.recommended_encoding)   # 'monolithic' / 'time_slot' / 'hybrid'

result = rewrite_cpsat_model(model)
if result.helped:
    solver.Solve(result.rewritten_model)
else:
    solver.Solve(model)
```

**When this helps:** your model has `AT_MOST_K` constraints with `k > 1` over many variables (the rank-explosive pattern). The v0.1.9 HPC2N empirical scan demonstrated 28 orders of magnitude reduction on this pattern with the time-slot rewrite.

**When this doesn't help:** the rewriter is explicit. If `result.helped == False`:

- `HELP_REASON_ALL_ALREADY_RANK_1` — your model is already in good structural shape.
- `HELP_REASON_NO_RECOGNISED_PATTERNS` — your model uses constraint kinds (intervals, table, automaton) we don't see.
- `HELP_REASON_EMPTY_MODEL` — no constraints to rewrite.

See the worked example: [`examples/14-cpsat-rewrite/`](../examples/14-cpsat-rewrite/).

### 2.2 You need exact solution counts, not just optimisation

**Symptom:** you've solved the optimisation problem; now your stakeholder asks "how many other solutions are within 1% of optimal?" or "what's the marginal probability that variable X = 1 across all feasible solutions?" CP-SAT doesn't do these natively. Gurobi doesn't either.

**What to try:**

```python
from holant_tools import (
    Signature, pfaffian, holant_sum_of_pfaffians, holant_planar,
)
# Encode your constraint structure as Holant signatures (see examples/01 + 03)
# then evaluate via the appropriate Pfaffian-based call.
```

**When this helps:** your constraint structure is matchgate-tractable on a basis the SRP solver finds. The library's worked examples in [`examples/01-counting-csps/`](../examples/01-counting-csps/) and [`examples/03-perfect-matchings/`](../examples/03-perfect-matchings/) walk through specific instances.

**When this doesn't help:** if the SRP solver returns infeasible for your signatures, no polynomial-time matchgate route exists for your problem and you're stuck with #P-hardness. The library will tell you this clearly.

### 2.3 You have a scheduling / rostering / network-flow / dedup problem

**Symptom:** classic operations-research problem, you'd reach for OR-Tools or Gurobi by default.

**What to try:** the domain modules. Each takes a problem-specific input and returns the exact optimum in polynomial time when the structure is tractable:

```python
from holant_tools.scheduling import SchedulingInstance, min_cost_schedule
from holant_tools.network_flow import MinCostFlowInstance, min_cost_flow
from holant_tools.rostering import Employee, Shift, RosteringInstance, min_cost_roster
from holant_tools.mdm import Record, EntityCandidate, MDMInstance, min_cost_dedup
```

See examples [10-13] for each.

**When this helps:** your problem fits the "bounded coordinates" hypothesis — matchgate rank stays small under the right encoding. The domain modules use the time-slot encoding by default, which collapses rank to 1 for many practical scheduling structures.

**When this doesn't help:** general precedence DAGs and same-machine-exclusion pairs in *weighted* form are out of scope for the optimisation path. The diagnostic in `tropical_instance_coordinates(instance, cost_fn)` flags this.

### 2.4 You're doing constraint design — picking which constraints to include

**Symptom:** designing a new CSP or CP model for a problem domain. You can express the rules in multiple ways. Which is structurally tractable?

**What to try:** the encoding-selection diagnostic on the abstract `ConstraintSpec` API:

```python
from holant_tools import (
    ConstraintSpec, diagnose_constraints,
    AT_MOST_K, EXACT_K, EXACT_1, AT_LEAST_K, SUM_EQ, ALL_DIFFERENT,
)

# Sketch your candidate encoding
candidate_a = [
    ConstraintSpec(kind=AT_MOST_K, arity=50, k=25, name="capacity_a"),
    ConstraintSpec(kind=EXACT_1, arity=10, name="assignment_a"),
]
diag_a = diagnose_constraints(candidate_a)
print(diag_a.recommended_encoding, diag_a.aggregate_complexity_class)
```

This lets you compare encodings *before* you implement either in CP-SAT and run benchmarks. Cheap and fast.

### 2.5 (Non-obvious) You want a structural complexity coordinate for solver budgeting

**Symptom:** you're running a fleet of constraint solves at scale (cloud meta-scheduling, batch optimisation), and you want to allocate CPU budgets proportional to expected solve difficulty rather than uniformly. CP-SAT doesn't expose a structural complexity number; you'd have to learn it empirically from solve times, which is expensive and brittle.

**What to try:** the four-coordinate apparatus on each instance:

```python
from holant_tools.scheduling import tropical_instance_coordinates

coords = tropical_instance_coordinates(instance, cost_fn)
# Returns admissibility rank, sparsity, per-row tropical rank, plus
# tractability flags. Use these to bucket your fleet:
#   rank-1, all rows concave -> seconds budget
#   rank-2-3, mixed         -> minutes budget
#   rank-explosive          -> escalate to specialist
```

**When this helps:** large-scale scheduling fleets (the original motivating use case — see [`examples/09-swf-parser/`](../examples/09-swf-parser/) for the empirical context). You get a structural number BEFORE you solve.

**When this doesn't help:** small one-off problems where the overhead of computing the coordinates dominates. The library's worked examples 07–09 walk through when this pays off.

### 2.6 (Non-obvious) You want neighbourhood enumeration around a candidate solution

**Symptom:** you've got a candidate schedule from CP-SAT. Your stakeholder asks "what other schedules are equally good?" or "if machine 3 goes down, which schedules remain feasible?"

**What to try:** the counting layer applied to the restricted problem. Build the Holant network for your fixed-machine-3-down scenario; if the matchgate-rank apparatus says rank 1, you get the exact count of feasible alternatives in polynomial time.

**When this helps:** the neighbourhood structure is matchgate-tractable. Many local-perturbation neighbourhoods are.

**When this doesn't help:** the neighbourhood involves combinatorial structure (e.g., swapping pairs of jobs across machines under complex precedence). #P-hardness applies generically; the library identifies the tractable subset.

### 2.7 (Non-obvious) You want to verify a probabilistic claim about your model

**Symptom:** "the optimiser picked schedule X; my stakeholder wants to know that no other schedule is within 5% of optimal." You can't enumerate all schedules. CP-SAT can verify ONE alternative at a time (re-solve with the symmetry-breaking constraint added).

**What to try:** the counting + summation layer. If your model is matchgate-tractable, `holant_sum_of_pfaffians` returns the exact sum-weighted count of feasible alternatives under a given cost cap. Polynomial time.

**When this helps:** tractable structural fingerprint. The Holant evaluator handles this natively because counting and weighting are both in the same `(+, ×)` semiring.

**When this doesn't help:** if matchgate rank is high, the Holant evaluator can be exponentially slow. The diagnostic will tell you.

---

## 3. What do I call, and in what order?

This section is a recipe book. Pick the workflow that matches your problem.

### 3.1 Workflow: "Make my CP-SAT solve faster"

```python
from ortools.sat.python import cp_model
from holant_tools import (
    diagnose_cpsat_model, rewrite_cpsat_model,
    HELP_REASON_REWROTE, HELP_REASON_ALL_ALREADY_RANK_1,
    HELP_REASON_NO_RECOGNISED_PATTERNS,
)

model = cp_model.CpModel()
# ... build your model ...

# Step 1 (optional): peek at the diagnostic
diag = diagnose_cpsat_model(model)
print(f"recommended: {diag.recommended_encoding}")

# Step 2: rewrite
result = rewrite_cpsat_model(model)

# Step 3: dispatch on the explicit signal
if result.helped:
    print(f"Rewriting saved structure: {result.help_reason_text}")
    model_to_solve = result.rewritten_model
else:
    print(f"Library cannot help here: {result.help_reason_text}")
    if result.help_reason_code == HELP_REASON_NO_RECOGNISED_PATTERNS:
        # You may have intervals or cumulative constraints; consider lifting
        # them to AT_MOST_K equivalents manually before re-running the rewriter.
        pass
    model_to_solve = model

# Step 4: solve
solver = cp_model.CpSolver()
status = solver.Solve(model_to_solve)
```

**Key call:** `rewrite_cpsat_model`. **Key field:** `result.helped`. **When in doubt about why:** `result.help_reason_code`.

See [`examples/14-cpsat-rewrite/`](../examples/14-cpsat-rewrite/).

### 3.2 Workflow: "Count solutions to my CSP"

```python
from holant_tools import Signature, srp_solve, srp_solve_multi_chart

# Encode your constraints as symmetric Holant signatures
signatures = [
    Signature(values=(1, 0, 1), kind="recognizer", name="EQ_2"),
    Signature(values=(0, 1, 1, 1), kind="generator", name="OR_3"),
]

# Decide if a matchgate route exists (try over a finite field for #_p mod p problems)
result = srp_solve_multi_chart(signatures, modulus=7)
if result.feasible:
    print(f"Matchgate route via basis u={result.witness['u']}, v={result.witness['v']}")
    # Construct the holographic algorithm using the basis (see examples/01)
else:
    print("No matchgate route on either chart -- problem is #P-hard via this approach")
```

**Key calls:** `srp_solve` (single chart) or `srp_solve_multi_chart` (try both). **Key field:** `result.feasible`.

See [`examples/01-counting-csps/`](../examples/01-counting-csps/).

### 3.3 Workflow: "Find the minimum-cost schedule / assignment / roster"

```python
from holant_tools.scheduling import SchedulingInstance, min_cost_schedule

instance = SchedulingInstance(
    jobs=[...],
    machines=[...],
    time_slots=...,
)
def cost_fn(job, machine, slot):
    return ...

result = min_cost_schedule(instance, cost_fn)
print(f"Optimal cost: {result.total_cost}")
print(f"Assignment: {result.assignments}")
```

Same shape for `min_cost_flow`, `min_cost_roster`, `min_cost_dedup`. See examples 10–13.

**Key field on result:** `total_cost`, `assignments`, plus a `status` field that reports feasibility.

### 3.4 Workflow: "Evaluate a Holant network exactly"

```python
from holant_tools import (
    pfaffian, holant_sum_of_pfaffians, holant_planar, holant_genus_g,
    StandardSemiring, TropicalMinPlusSemiring,
)

# Build your Kasteleyn-oriented matrix M
# Then evaluate under your chosen semiring:
count = pfaffian(M, semiring=StandardSemiring)              # exact count
argmin = pfaffian(M, semiring=TropicalMinPlusSemiring)      # min weight
```

**Key call:** `pfaffian` (single matrix), `holant_sum_of_pfaffians` (genus 0 / planar via sum), `holant_genus_g` (matchgate networks on closed orientable surfaces).

See [`examples/03-perfect-matchings/`](../examples/03-perfect-matchings/) and [`examples/10-tropical-optimisation/`](../examples/10-tropical-optimisation/).

### 3.5 Workflow: "Compare candidate encodings before implementing either"

```python
from holant_tools import (
    ConstraintSpec, diagnose_constraints,
    AT_MOST_K, EXACT_K, EXACT_1, AT_LEAST_K, SUM_EQ,
)

# Sketch two candidates abstractly (no CP-SAT required)
candidate_a = [ConstraintSpec(kind=AT_MOST_K, arity=50, k=25, name="cap_a")]
candidate_b = [
    # The time-slot decomposition of the same constraint
    *[ConstraintSpec(kind=EXACT_1, arity=50, name=f"slot_{j}") for j in range(25)],
]

diag_a = diagnose_constraints(candidate_a)
diag_b = diagnose_constraints(candidate_b)
print(f"Candidate A complexity: {diag_a.aggregate_complexity_class}")
print(f"Candidate B complexity: {diag_b.aggregate_complexity_class}")
```

This lets you pick before you implement.

### 3.6 Workflow: "Bucket my solve fleet by structural complexity"

```python
from holant_tools.scheduling import tropical_instance_coordinates

instances = [...]  # your batch
buckets = {"easy": [], "moderate": [], "hard": []}
for inst in instances:
    coords = tropical_instance_coordinates(inst, cost_fn)
    if coords.admissibility_rank == 1 and coords.all_cost_rows_concave:
        buckets["easy"].append(inst)
    elif coords.admissibility_rank <= 3:
        buckets["moderate"].append(inst)
    else:
        buckets["hard"].append(inst)

# Allocate CPU budget per bucket
```

Use coordinates to budget BEFORE solving. The structural number is computed in milliseconds.

---

## 4. When does the library *not* help, and how do I tell?

This section is the honest counterpart to section 2. The library has clear, programmatic signals for every "we can't help" case.

### 4.1 The CP-SAT rewriter explicitly says it can't help

```python
result = rewrite_cpsat_model(model)
if not result.helped:
    # result.help_reason_code tells you why:
    #   HELP_REASON_EMPTY_MODEL              - no constraints
    #   HELP_REASON_ALL_ALREADY_RANK_1       - already structurally optimal
    #   HELP_REASON_NO_RECOGNISED_PATTERNS   - we don't see your constraint kinds
    #   HELP_REASON_REWRITES_DISABLED        - you turned off the rewrites
```

The reason codes are stable enums (string constants exported from `holant_tools`). Use them for branching; don't parse `help_reason_text` (that's for logging).

### 4.2 The SRP solver says no matchgate route exists

```python
result = srp_solve_multi_chart(signatures, modulus=7)
if not result.feasible:
    # No matchgate route on EITHER chart. Your problem may be:
    #   - Genuinely #P-hard with no holographic shortcut
    #   - Tractable via some non-matchgate method (e.g. bounded treewidth)
    #   - Tractable on a field we didn't search (try a different modulus)
    print(result.notes)  # diagnostic text
```

### 4.3 The Holant^c variant is always infeasible in the current 2-chart system

This is a known mathematical finding, not a bug. Calling `srp_solve_holant_c` correctly returns infeasible for any non-trivial F because the identity basis (which would make δ_0 and δ_1 simultaneously realisable) isn't in either chart. The function is shipped for API stability against future chart-system extensions.

### 4.4 The planar tropical Pfaffian is currently the same as Edmonds

The v0.3.0a4 `planar_tropical_pfaffian(weights, rotation_system=...)` API is shipped, but the implementation currently dispatches to the same Edmonds-via-NetworkX path at O(n³) that `min_weight_perfect_matching` uses. The `algorithm_used` and `complexity_class` fields on the result tell you which path was taken. The Klein 2007 O(n^{3/2}) algorithm is future work.

### 4.5 Tropical `matchgate_rank` returns `+inf` for non-concave sequences

This is a *correct* finding, not a failure. Non-concave finite tropical sequences genuinely have infinite tropical-Form-1 rank — they cannot be expressed as a tropical sum of linear functions. The diagnostic flag `all_cost_rows_concave` in `tropical_instance_coordinates` surfaces this.

### 4.6 Out-of-scope problem classes

The library doesn't help with:

- **General SAT / CNF-SAT.** Use a SAT solver. The library handles specific structured CSP families (like `#_7 Pl-Rtw-Mon-3CNF`), not arbitrary SAT.
- **Travelling Salesman, Hamiltonian cycles, vertex cover for arbitrary graphs.** No matchgate shortcut exists.
- **Generic MILP without structure.** Use Gurobi / CPLEX. The library helps when the MILP has matchgate structure under a specific encoding.
- **Theorem-proving, SMT, automated reasoning.** Different problem class entirely.

---

## 5. The "I don't know what I'm doing yet" entry point

If you're not sure your problem fits, the cheapest first call is:

```python
from holant_tools import diagnose_cpsat_model

diag = diagnose_cpsat_model(your_cpsat_model)
print(diag.recommended_encoding)
print(diag.reasoning)
for cd in diag.constraint_diagnostics:
    print(f"  {cd.spec.name}: {cd.monolithic_complexity_class}")
```

This takes milliseconds. If `recommended_encoding == "time_slot"`, you have a candidate; run `rewrite_cpsat_model`. If it says `"monolithic"` and the per-constraint diagnostics are all `rank-1 polynomial`, the library believes your model is already in good structural shape (which is itself useful information).

If you don't have a CP-SAT model, but you can describe your constraints abstractly, the same workflow works on `ConstraintSpec` lists via `diagnose_constraints` — see section 3.5.

---

## 6. Cheat sheet

| I want to … | Call this |
|---|---|
| Make my CP-SAT solve faster | `rewrite_cpsat_model(model)` then branch on `result.helped` |
| Diagnose a CP-SAT model without rewriting | `diagnose_cpsat_model(model)` |
| Diagnose an abstract constraint list | `diagnose_constraints([ConstraintSpec(...), ...])` |
| Decide if my CSP has a matchgate route | `srp_solve_multi_chart(signatures, modulus=...)` |
| Find the min-cost schedule | `min_cost_schedule(instance, cost_fn)` |
| Find the min-cost flow | `min_cost_flow(instance)` |
| Find the min-cost roster | `min_cost_roster(instance, cost_fn)` |
| Find the min-cost dedup | `min_cost_dedup(instance)` |
| Count CSP solutions exactly | Build signatures + `srp_solve` + Pfaffian-based evaluation (examples 01, 03) |
| Evaluate a Holant network | `pfaffian(M, semiring=...)`, `holant_sum_of_pfaffians`, `holant_genus_g` |
| Bucket a fleet of instances by complexity | `tropical_instance_coordinates(instance, cost_fn)` |
| See what the library thinks of my model | `diagnose_cpsat_model(model)` then read `diag.reasoning` |
| Know when the library can't help | Check `result.helped == False`, then `result.help_reason_code` |

---

## 7. References within the repo

- [`README.md`](../README.md) — project landing page, 30-second example.
- [`docs/holant-tools-theory.md`](holant-tools-theory.md) — the mathematics behind the SRP decision procedure.
- [`docs/holant-tools-applications.md`](holant-tools-applications.md) — domain-by-domain application catalogue.
- [`examples/`](../examples/) — fourteen worked examples, runnable.
- [`CHANGELOG.md`](../CHANGELOG.md) — release notes with honest scope flags for every alpha.
- [`docs/original-techniques.md`](original-techniques.md) — mathematician-oriented catalogue of original mathematical techniques (definitions, theorems, derivations). Useful if you're citing this work; not needed for day-to-day API use.

If something in this guide is wrong or unclear, that's a documentation bug — please open an issue.
