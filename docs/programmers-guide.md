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

**When this helps:** your constraint structure is matchgate-tractable on a basis the SRP solver finds. The library's worked examples in [`examples/01-counting-csps/`](../examples/01-counting-csps/) and [`examples/03-perfect-matchings/`](../examples/03-perfect-matchings/) walk through specific instances. For perfect-matching counts specifically, the v0.4.0a13-a17 Klein arc routes integer Kasteleyn matrices of size ≥ 16 through a modular-arithmetic exact Pfaffian, giving sub-second evaluation on grids that previously took minutes — see workflow 3.7.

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

### 2.8 (Non-obvious) You have a weak signal of known structured *shape*

If your target is *some member* of a large structured family (a coded /
periodic / spatially-structured pattern) rather than one fixed waveform, and the
family is planar-matching structured, the family matched filter detects whichever
member is present in a single Pfaffian — where a classical matched-filter *bank*
would need one filter per (exponentially many) member.

```python
from holant_tools import MatchgateFamilyDetector
det = MatchgateFamilyDetector.on_grid(rows, cols, amplitudes=pulse_shape)
score = det.score(observation)   # log Z(x): high when a family member is present
```

See §3.11 for the full workflow.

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

### 3.7 Workflow: "Count perfect matchings on a planar or bounded-genus graph, fast"

```python
from holant_tools import (
    kasteleyn_orient, holant_planar,
    genus_from_rotation_system, kasteleyn_orient_genus_g, holant_genus_g,
)

# --- Planar case (genus 0) ---
K = kasteleyn_orient(vertices, edges, rotation)
pm_count = abs(int(holant_planar(K)))    # fast=True is the default for integer K, n >= 16
# Returns the exact integer count of perfect matchings.

# --- Bounded-genus case (g >= 1) ---
gres = genus_from_rotation_system(rotation)        # Euler formula: chi = V - E + F = 2 - 2g
matrices = kasteleyn_orient_genus_g(
    vertices, edges, rotation, gres.genus,
)                                                  # builds 2^(2g) spin-structure-twisted matrices
gl = holant_genus_g(matrices, gres.genus)          # Galluccio-Loebl signed sum, auto-fast
pm_count = abs(int(gl))
```

**Key calls:** `holant_planar(K)` (genus 0), `holant_genus_g(matrices, g)` (closed orientable surface of genus `g`). Both have `fast=True` as the default and auto-route integer Kasteleyn matrices of size `>= 16` through `exact_planar_pfaffian` (modular Parlett-Reid + Chinese Remainder Theorem). Output is exact-integer; for `n < 16` they stay on the sympy path (scipy overhead dominates below the threshold).

**Why it pays off:** at n = 8x8 (64 vertices) the Klein arc is roughly 7-9x faster than sympy Parlett-Reid; at n = 24x24 (576 vertices) sympy is impractical (sub-second vs. minutes). Exact integer output, no precision loss.

**When this doesn't help:** non-integer (algebraic / rational with denominators) Kasteleyn weights stay on the sympy path. You can force either path by passing `fast=True` or `fast=False` explicitly.

See [`examples/18-fast-planar-pfaffian/`](../examples/18-fast-planar-pfaffian/) for the raw primitive and [`examples/19-transparent-fast-holant/`](../examples/19-transparent-fast-holant/) for the transparent integration. For the genus-g pipeline see [`examples/15-toroidal-dimer-counting/`](../examples/15-toroidal-dimer-counting/).

### 3.8 Workflow: "Classify a Boolean function's matchgate structure"

```python
from holant_tools import (
    Signature,
    basis_aware_matchgate_rank, matchgate_form_decomposition,
)

sigma = Signature(values=(1, 0, 1), kind="recognizer", name="EQ_2")

# 1. Basis-aware rank: is sigma matchgate-realisable on SOME basis?
r = basis_aware_matchgate_rank(sigma, max_rank=2)
if r.status == "rank_1":
    print(f"rank 1 on basis u={r.witness_basis['u']}, v={r.witness_basis['v']}, "
          f"branch={r.branch}")
elif r.status == "rank_2":
    print(f"rank 2 via parity-split on common basis "
          f"u={r.witness_basis['u']}, v={r.witness_basis['v']}")
    for component, branch in r.decomposition_components:
        print(f"  component on branch {branch}: {component}")

# 2. Cai-Lu Form 1/2/3 decomposition: which root-power atoms?
fd = matchgate_form_decomposition(sigma)
print(f"overall form: {fd.overall_form}  (rank={fd.rank}, hankel_rank={fd.hankel_rank})")
for xi, m, P, form in zip(fd.roots, fd.multiplicities,
                          fd.polynomial_coefficients, fd.forms):
    print(f"  root {xi} (multiplicity {m}) classified as {form}, P(k) coeffs = {P}")
```

**Key calls:** `basis_aware_matchgate_rank` (always returns rank in `{0, 1, 2}` for a single symmetric signature — the v0.4.0a4 parity-split theorem); `matchgate_form_decomposition` (closes the v0.1.5 deferred gap by extracting the explicit `(root, polynomial-in-k)` atoms).

**When to reach for this:** you have a Boolean function or a CSP relation and want to know (i) does it have any matchgate route at all (rank 1 or 2), (ii) what the explicit form is for theoretical analysis or for citing Cai-Lu Form-1/2/3 classification in a paper.

### 3.9 Workflow: "Check Holant^c feasibility with pinning"

```python
from holant_tools import srp_solve_holant_c_multi_chart, Signature

# Holant^c = Holant with free pinning (delta_0 and delta_1 always available)
sigs = [Signature(values=(1, 0, 1), name="EQ_2")]
r = srp_solve_holant_c_multi_chart(sigs, modulus=7)
print(r.feasible, r.notes)
# v0.4.0a7 identity chart: EQ_2 is feasible at the identity basis
# (under the older 2-chart-only system it returned infeasible)
```

**Key call:** `srp_solve_holant_c_multi_chart`. With the v0.4.0a7 identity-basis chart added, `F = {EQ_2}` (the canonical positive case) now correctly returns feasible — pinning δ_0 and δ_1 is simultaneously realisable on the identity chart. For F that misses both the primary, secondary, *and* identity charts, the result is still `feasible == False` and `notes` says which charts were exhausted.

**When this is the right call:** your Holant problem permits pinning literals (which is the standard Holant^c framing for #SAT and weighted-model-counting reductions).

See [`examples/17-pinning-and-identity-chart/`](../examples/17-pinning-and-identity-chart/) for the worked positive sub-family demo.

### 3.10 Workflow: "Get matchgate rank for non-symmetric signatures"

```python
from holant_tools import NonSymmetricSignature, nonsymmetric_matchgate_rank

# A non-symmetric signature: 2^n values indexed by bitstring
ns = NonSymmetricSignature(arity=4, values={
    (0, 0, 0, 0): 1, (1, 1, 0, 0): 1, (0, 0, 1, 1): 1, (1, 1, 1, 1): 1,
    # ... remaining 12 entries default to 0 ...
})

r = nonsymmetric_matchgate_rank(ns)
print(f"lower bound on matchgate rank: {r.rank_lower_bound}")
print(f"max flattening rank: {r.max_flattening_rank}")
# r.flattening_ranks maps each bipartition A | [n]\A to rank(M_A).
```

**Key call:** `nonsymmetric_matchgate_rank`. Uses Hankel-tensor flattenings across all non-trivial bipartitions of the wire positions; returns `r >= ceil(log_2(max_A rank(M_A)))` via Bravyi 2008's fermionic-Gaussian-state bond-dimension bound.

**Honest scope.** This is a **lower bound** on the non-symmetric rank, not the exact rank — exact computation would require searching the optimal fermionic-Gaussian-state representation (deferred). For symmetric signatures, `matchgate_rank` (Hankel-based, exact) and `nonsymmetric_matchgate_rank` (flattening, lower bound) measure different quantities and do not in general agree; use the former for the symmetric case.

---

### 3.11 Workflow: "Detect a member of a structured signal family"

```python
from holant_tools import MatchgateFamilyDetector

# The signal family = perfect matchings of a planar graph; each matched edge
# carries a known pulse amplitude (signed -> family members are distinguishable).
det = MatchgateFamilyDetector.on_grid(rows, cols, amplitudes=pulse_shape, beta=1.0)

# Score an observation: log Z(x), the matched-filter response summed over the
# WHOLE family in one Pfaffian. High => some member is present.
s = det.score(observation)

# For a non-dimer family, first DECIDE membership in the matchgate corner:
#   srp_solve_multi_chart(signatures)  /  hardness_candidate(signatures)
```

Use it only when the family is exponentially large, members are distinguishable,
and the structure is planar-matching (or holographically reducible — decided by
the SRP solver). For a single fixed template, a classical matched filter is
equivalent and simpler. See the `holant_tools.detection` docstring and
[`examples/20-structured-detection/`](../examples/20-structured-detection/).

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

### 4.3 The Holant^c variant: identity chart is now in scope

In v0.3.0a3 the Holant^c entry point (`srp_solve_holant_c`) ran only the primary + secondary charts and would correctly report infeasibility for any non-trivial F (the identity basis, which makes δ_0 and δ_1 simultaneously realisable, wasn't in either chart). The v0.4.0a7 release added the identity chart as a third chart, and `srp_solve_holant_c_multi_chart` now correctly returns feasible for the positive sub-family (e.g. `F = {EQ_2}`). If your F misses all three charts, you still get `feasible == False` with `notes` reporting which charts were exhausted. See workflow 3.9.

### 4.4 The planar TROPICAL Pfaffian is currently the same as Edmonds

The v0.3.0a4 `planar_tropical_pfaffian(weights, rotation_system=...)` API is shipped, but the implementation currently dispatches to the same Edmonds-via-NetworkX path at O(n³) that `min_weight_perfect_matching` uses. The `algorithm_used` and `complexity_class` fields on the result tell you which path was taken. A native tropical Klein-style algorithm is future work.

(Note: this is the *tropical* — (min, +) semiring — Pfaffian. The standard-semiring fast Pfaffian for counting is shipped via `exact_planar_pfaffian` and is auto-routed by `holant_planar` / `holant_genus_g` (v0.4.0a13-a17) — see workflow 3.7.)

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
| Count perfect matchings on a planar graph, fast | `K = kasteleyn_orient(...)`; `holant_planar(K)` (auto-fast for integer K, n ≥ 16) |
| Count perfect matchings on a bounded-genus graph | `kasteleyn_orient_genus_g(...)` + `holant_genus_g(matrices, g)` |
| Decide if a Boolean function is matchgate-realisable on some basis | `basis_aware_matchgate_rank(sigma, max_rank=2)` |
| Get the explicit Cai-Lu Form 1/2/3 decomposition | `matchgate_form_decomposition(sigma)` |
| Check Holant^c feasibility with pinning | `srp_solve_holant_c_multi_chart(sigs, modulus=...)` |
| Lower-bound the matchgate rank of a non-symmetric signature | `nonsymmetric_matchgate_rank(sig)` |
| Verify a CP-SAT rewrite is solution-equivalent to the original | `verify_cpsat_rewrite_equivalence(model, rewritten)` |
| See what the library thinks of my model | `diagnose_cpsat_model(model)` then read `diag.reasoning` |
| Know when the library can't help | Check `result.helped == False`, then `result.help_reason_code` |

---

## 7. References within the repo

- [`README.md`](../README.md) — project landing page, 30-second example.
- [`docs/holant-tools-theory.md`](holant-tools-theory.md) — the mathematics behind the SRP decision procedure.
- [`docs/holant-tools-applications.md`](holant-tools-applications.md) — domain-by-domain application catalogue.
- [`examples/`](../examples/) — fourteen worked examples, runnable.
- [`CHANGELOG.md`](../CHANGELOG.md) — release notes with honest scope flags for every alpha.
- [`docs/insights-and-techniques.md`](insights-and-techniques.md) — catalogue of original mathematical insights and techniques (definitions, theorems, derivations). Useful if you're citing this work; not needed for day-to-day API use.

---

## Appendix A. Worked examples — cross-reference

Each subfolder under [`examples/`](../examples/) is a self-contained walkthrough. For each one this appendix gives:

- **How it works** — the problem and the algorithmic strategy.
- **How it's implemented** — the key API calls and supporting infrastructure used.
- **What it demonstrates** — which library capability is the headline.
- **Wider context** — where else the pattern transfers.

### A.1 [`examples/01-counting-csps/`](../examples/01-counting-csps/) — Counting CSPs (Cai–Lu §5.1 / §5.2 / §6.1)

- **How it works.** Three canonical literature instances of counting CSPs (`#_7 Pl-Rtw-Mon-3CNF`, `#_7 Pl-k/2-Bip-VC`, `#Pl-3-NAE-SAT`) expressed as JSON signature lists; the SRP solver decides matchgate-realisability and (when feasible) returns the witness basis $(u, v)$.
- **How it's implemented.** Each example is a `[{values, kind, name}, ...]` JSON file consumed by `holant solve <file>.json [--modulus p]`. Internally: `srp_solve` (single chart) for the historical 2-chart parameterisation, with mod-$p$ specificity falling out of constraints like $(1+v)^3 = 1$.
- **Demonstrates.** The headline decision procedure: does a counting CSP admit a polynomial-time matchgate route over $\overline{\mathbf{Q}}$ or some $\mathbf{F}_p$?
- **Wider context.** Any structured counting CSP can be tested by encoding its constraints as symmetric signatures and running the same call. The mod-7 result reproducing in five lines of code is exactly the kind of "literature-claim reproducibility" that makes structured complexity theory testable.

### A.2 [`examples/02-hardness-screening/`](../examples/02-hardness-screening/) — Hardness-candidate screening

- **How it works.** Three signature families are run through `holant hardness`, which probes SRP over $\overline{\mathbf{Q}}$ plus a list of small primes. The verdicts are matchgate-realisable / hardness candidate / short-circuit.
- **How it's implemented.** Wraps `srp_solve` across a prime list (default {2, 3, 5, 7, 11, 13}) and consolidates verdicts.
- **Demonstrates.** A polynomial-time first-pass screen for "no matchgate route on the searched charts/fields" — necessary, not sufficient, for #P-hardness.
- **Wider context.** Useful when designing new CSP families for a complexity-theoretic study: it tells you whether the matchgate route is *unavailable* (so other tractability mechanisms or hardness proofs are needed) before any reduction work begins.

### A.3 [`examples/03-perfect-matchings/`](../examples/03-perfect-matchings/) — FKT + Galluccio–Loebl

- **How it works.** Two scripts: `planar_4cycle_pfaffian.py` (FKT on the 4-cycle — the simplest non-trivial planar graph with perfect matchings) and a Galluccio–Loebl genus-1 evaluator demonstration.
- **How it's implemented.** Hand-built Kasteleyn orientation → skew matrix → `pfaffian(M)` for the planar case; spin-structure enumeration + `holant_genus_g` for the genus-1 case.
- **Demonstrates.** The Pfaffian-based evaluator that follows a successful SRP decision — counting in the matchgate corner.
- **Wider context.** Statistical mechanics on planar and bounded-genus lattices reduces to exactly this kernel. Any counting problem reducible to "perfect matchings on a planar / surface-embedded graph" benefits directly.

### A.4 [`examples/04-matchgate-quantum-circuits/`](../examples/04-matchgate-quantum-circuits/) — Free-fermion / matchgate quantum simulation

- **How it works.** Three threads: (i) matchgate-identity check via an arity-4 even-parity signature built from an augmented $5 \times 5$ skew matrix (Cai–Lu Theorem 2.2); (ii) a free-fermion `FreeFermionCircuit` simulator with Pauli-string observables; (iii) a 20-qubit Trotterised transverse-field Ising chain X-X correlator.
- **How it's implemented.** `is_matchgate_unitary`, `unitary_to_majorana_rotation`, `FreeFermionCircuit`, and the Majorana-rotation primitives (`majorana_rotation_z_left`, `_xx`, `_yy`, etc.).
- **Demonstrates.** Classical simulability of matchgate quantum gates — the decision and the simulator.
- **Wider context.** Quantum-advantage circuit design (verifying a benchmark circuit is *not* in the matchgate-simulable class) and matchgate-restricted variational ansatz design (NISQ-era hybrid algorithms).

### A.5 [`examples/05-portfolio-routing/`](../examples/05-portfolio-routing/) — Try-matchgate-first routing

- **How it works.** A small portfolio router that tries the polynomial-time matchgate route first and falls back to a placeholder general solver if SRP says infeasible.
- **How it's implemented.** `srp_solve_multi_chart` returning a result with `feasible: bool`; the wrapper dispatches.
- **Demonstrates.** The architectural pattern for deploying the library inside a larger solver stack.
- **Wider context.** Compiler-style routing layers (MiniZinc's flatzinc-to-backend dispatch, SMT preprocessing) — the matchgate check is essentially free and prunes problems into a tractable subcategory before more expensive solvers run.

### A.6 [`examples/06-scheduling-assignment-counting/`](../examples/06-scheduling-assignment-counting/) — Bipartite assignment counting via FKT

- **How it works.** A 3-worker / 3-task planar-bipartite compatibility graph; the number of valid assignments is counted exactly via FKT.
- **How it's implemented.** Build the compatibility graph → Kasteleyn-orient → `pfaffian(M)` → integer count.
- **Demonstrates.** The matchgate-tractable corner of operations scheduling: bipartite assignment with capacity 1 and a planar compatibility graph.
- **Wider context.** The seed for the larger v0.1.5–9 structural-fingerprint apparatus (examples 07–09) that lifts this from "narrow corner" to "diagnostic for any scheduling encoding."

### A.7 [`examples/07-structural-fingerprint/`](../examples/07-structural-fingerprint/) — The four-coordinate apparatus

- **How it works.** Demonstrates the four-coordinate structural fingerprint (matchgate rank, genus-correction distance, field-extension distance, sub-signature coverage) on a small scheduling-primitive library.
- **How it's implemented.** `matchgate_rank`, `holant_genus_g` (genus), `field_extension_distance`, `signature_coverage` / `configuration_coverage`.
- **Demonstrates.** A quantitative measure of "how far from the matchgate base case" any signature configuration is, in four independent axes.
- **Wider context.** Diagnostic for any structured #CSP / Holant problem before solving — the rank coordinate alone determines whether a polynomial-time matchgate evaluation is available, and the four together factorise the evaluation cost.

### A.8 [`examples/08-scheduling-adapter/`](../examples/08-scheduling-adapter/) — `SchedulingInstance` → coordinates

- **How it works.** Builds a `SchedulingInstance` (jobs, machines, time slots), compiles to a Holant configuration, and computes the four instance-level coordinates.
- **How it's implemented.** `SchedulingInstance` + `compile_to_holant` + `instance_coordinates`. The compiler maps an instance to a configuration; the coordinates apparatus rates it.
- **Demonstrates.** Lift from per-signature coordinates to per-instance coordinates: a fleet of scheduling instances can be rated structurally before any solver runs.
- **Wider context.** Cloud meta-scheduling / batch-solving systems — allocate CPU budget proportional to the structural complexity number rather than learning it empirically per workload.

### A.9 [`examples/09-swf-parser/`](../examples/09-swf-parser/) — Real PWA archives + the 28-orders-of-magnitude time-slot win

- **How it works.** Parses real Parallel Workloads Archive traces (KTH-SP2, HPC2N) and applies the four-coordinate scan across (window × partition) cells. Compares the bipartite-with-capacity encoding (rank explodes with capacity) against the time-slot encoding (rank = 1 regardless of capacity).
- **How it's implemented.** `parse_swf`, `instance_from_window`, `compile_to_holant_time_slot`, plus `tropical_instance_coordinates` for the weighted variant.
- **Demonstrates.** The empirical headline of the v0.1 line: 28 orders of magnitude reduction in evaluation cost via encoding choice, verified on a real industrial workload.
- **Wider context.** The encoding-selection presolve idea applies anywhere capacity-style constraints appear (e.g., licence pools, room capacities, machine slots) — the time-slot decomposition is the structural fix.

### A.10 [`examples/10-tropical-optimisation/`](../examples/10-tropical-optimisation/) — Tropical (min, +) Holant

- **How it works.** Builds a skew weight matrix for a 5-job / 5-machine bipartite assignment, calls `pfaffian(M, semiring=TropicalMinPlusSemiring)`, and verifies the result matches the brute-force minimum cost over all 5! = 120 admissible matchings. End-to-end PWA → `min_cost_schedule` is also walked through.
- **How it's implemented.** Polymorphic Pfaffian kernel over `Semiring`; Hungarian dispatch for the bipartite case; Edmonds via NetworkX for the non-bipartite case.
- **Demonstrates.** Optimisation as a semiring choice: the same Holant network that counts under $(+, \times)$ minimises under $(\min, +)$.
- **Wider context.** Any optimisation problem with bounded matchgate rank under some encoding becomes a polynomial-time tropical Pfaffian. Counting and optimisation are the same operation in a different algebra.

### A.11 [`examples/11-network-flow/`](../examples/11-network-flow/) — Transportation problem

- **How it works.** Factory → warehouse min-cost flow with capacities and a cost matrix; the answer is returned in polynomial time when the structure is bipartite-assignment-shaped.
- **How it's implemented.** `MinCostFlowInstance` + `min_cost_flow`. Same underlying kernel as the scheduling module; different vocabulary.
- **Demonstrates.** A second domain module on the same tropical-Pfaffian kernel — vocabulary lift, not new mathematics.
- **Wider context.** Any supply-demand / transportation problem reduces to this template. The library is a thin domain layer over the kernel.

### A.12 [`examples/12-rostering/`](../examples/12-rostering/) — Weekly nurse roster

- **How it works.** Five nurses, six shifts across a week, mixed certifications (RN / LPN / BLS / ACLS), per-nurse weekly caps, per-nurse preferences, one requested day off — solved for the minimum-total-preference roster.
- **How it's implemented.** `Employee`, `Shift`, `RosteringInstance`, `min_cost_roster`. Certifications and unavailability are filtered into the compatibility graph before the tropical Pfaffian runs.
- **Demonstrates.** Workforce rostering with the tropical-Pfaffian backbone — exact, polynomial-time, no MIP timeout.
- **Wider context.** Hospital, transit-dispatch, factory-line and similar small-to-medium rostering problems within the bounded-coordinate regime. Solves go from "minutes via MIP heuristic" to "milliseconds, exact."

### A.13 [`examples/13-mdm/`](../examples/13-mdm/) — Master Data Management entity-resolution

- **How it works.** Eight customer records, four canonical entities, regulatory cap of two records per entity, similarity-driven cost. Returns the exact min-cost dedup assignment.
- **How it's implemented.** `Record`, `EntityCandidate`, `MDMInstance`, `min_cost_dedup` — cardinality caps map onto bipartite-assignment-with-capacity, which the time-slot encoding flattens to rank 1.
- **Demonstrates.** A regulatory-compliance use case where *exact* counts and assignments matter (audit trails), not heuristic approximations.
- **Wider context.** Financial-services dedup, GDPR/right-to-be-forgotten reconciliation, healthcare record reconciliation — anywhere "exact answer is auditable, approximate isn't" applies.

### A.14 [`examples/14-cpsat-rewrite/`](../examples/14-cpsat-rewrite/) — CP-SAT model rewrite (v0.4.0a0)

- **How it works.** Builds a CP-SAT model with rank-explosive `AT_MOST_K` constraints; runs `rewrite_cpsat_model` and dispatches on the explicit `helped: bool` signal.
- **How it's implemented.** `diagnose_cpsat_model` for the per-constraint diagnostic; `rewrite_cpsat_model` for the materialised rewritten model; `verify_cpsat_rewrite_equivalence` for solution-set equivalence verification.
- **Demonstrates.** The v0.4 headline practical workflow — "CP-SAT preflight": diagnose → rewrite → dispatch. The explicit "we can / cannot help" signal means there is never a question of whether the library helped on a given input.
- **Wider context.** Anyone running OR-Tools / CP-SAT solves with bounded capacity constraints can drop this into their pipeline; the rewriter helps where it can and is explicit when it can't.

### A.15 [`examples/15-toroidal-dimer-counting/`](../examples/15-toroidal-dimer-counting/) — Galluccio–Loebl on a torus (v0.4.0a3 / a5)

- **How it works.** Counts dimer tilings of a 4×4 toroidal lattice (genus 1, answer 272) and the Petersen graph on Σ₂ (genus 2, answer 6) via the signed sum of $2^{2g}$ Pfaffians indexed by spin structures. Includes a scaling table on 4×4 / 6×6 / 8×8 tori using the v0.4.0a17 Klein integration.
- **How it's implemented.** `genus_from_rotation_system`, `kasteleyn_orient_genus_g` (which internally uses `homology_generators`, `dart_chain_intersection`, `poincare_dual_cocycle_general`, `base_kasteleyn_orientation_genus_g`), `holant_genus_g` for the Galluccio–Loebl sum, `perfect_matching_count_brute_force` as cross-check.
- **Demonstrates.** The full v0.4 genus-g pipeline end-to-end on a classical stat-mech problem; also that `holant_genus_g(matrices, g)` auto-routes through the Klein arc for sub-second integer evaluation.
- **Wider context.** Any bounded-genus matchgate problem — dimer / Ising / Potts on non-planar lattices, matchgate quantum circuits with non-trivial topology. The pipeline is fully automated from a rotation system.

### A.16 [`examples/16-all-different-timetable/`](../examples/16-all-different-timetable/) — ALL_DIFFERENT rewrite (v0.4.0a6 / a9)

- **How it works.** A timetable assignment with per-lecturer offsets expressed as `AddAllDifferent([slot[i] + offset[i]])` — i.e. single-variable affine expressions, the v0.4.0a9 extension over the v0.4.0a6 plain-`AllDifferent` rewrite.
- **How it's implemented.** Same `diagnose_cpsat_model` / `rewrite_cpsat_model` API, with the rewriter now recognising the `ALL_DIFFERENT` pattern (which is rank-explosive in the standard CP-SAT encoding) and flattening it via the time-slot decomposition.
- **Demonstrates.** A common-domain CP-SAT pattern (timetabling) that benefits from the rewriter without the user having to know anything about matchgate structure.
- **Wider context.** Timetabling, sports-tournament scheduling, frequency-assignment — anywhere `AllDifferent` over a slot vector appears with affine offsets.

### A.17 [`examples/17-pinning-and-identity-chart/`](../examples/17-pinning-and-identity-chart/) — Holant^c + identity chart (v0.4.0a7)

- **How it works.** Runs `srp_solve_holant_c_multi_chart` on `F = {EQ_2}` (the canonical positive case) and demonstrates that the previous "always infeasible in primary + secondary" verdict is corrected by the new third (identity) chart.
- **How it's implemented.** Chart-system extension inside `srp_solve_holant_c_multi_chart`: the identity basis $\{e_0, e_1\}$ is searched alongside primary and secondary.
- **Demonstrates.** The positive sub-family for Holant^c: F sets that need free pinning ($\delta_0$, $\delta_1$) now correctly resolve to feasible when realisable on the identity basis.
- **Wider context.** Any reduction that pins literals — #SAT preprocessing, weighted model counting in probabilistic programming — can stay inside the holant-tools decision procedure without falling out at the pinning step.

### A.18 [`examples/18-fast-planar-pfaffian/`](../examples/18-fast-planar-pfaffian/) — Klein sparse Pfaffian (v0.4.0a15 / a16)

- **How it works.** Benchmark table from 4×4 through 24×24 planar grids comparing the v0.1.x Parlett–Reid sympy baseline against `fast_planar_pfaffian_sparse` (scipy sparse + float64 + integer rounding) and `exact_planar_pfaffian` (modular Parlett–Reid + CRT for exact integer at scale).
- **How it's implemented.** `kasteleyn_orient` + `fast_planar_pfaffian_sparse(K, vertices, edges)` for the float64-rounded path, `exact_planar_pfaffian(K)` for the CRT path. Internally: top-level Schur complement reduction from a planar separator + sparse LU + (modular) CRT recombination.
- **Demonstrates.** The raw Klein-arc primitive, plus the precision-scope contract (float64 OK to ~10^15; CRT for anything beyond that).
- **Wider context.** Anywhere a large planar Pfaffian is on the critical path — stat-mech on lattices, exact perfect-matching counts on planar graphs, matchgate quantum-circuit contraction on planar interaction graphs.

### A.19 [`examples/19-transparent-fast-holant/`](../examples/19-transparent-fast-holant/) — Transparent Klein integration (v0.4.0a17)

- **How it works.** Demonstrates that `holant_planar(K)` and `holant_genus_g(matrices, g)` now auto-route integer Kasteleyn matrices of size ≥ 16 through the fast exact-integer path. The example builds planar grids of increasing size and times the slow (`fast=False`) and fast (default) paths side-by-side; the answer is identical, the runtime drops 7–15×.
- **How it's implemented.** `kasteleyn_orient` + `holant_planar(K)` — that's the whole user-side API. The integration sits inside `holant_planar` and dispatches based on dtype and size.
- **Demonstrates.** The most important property of the v0.4.0a17 release: same API, faster runtime, exact integer output, no code changes required downstream.
- **Wider context.** Any downstream code from v0.4.0a12 or earlier picks up the speedup automatically on upgrade. The transparency is the value.

---

### A.20 [`examples/20-structured-detection/`](../examples/20-structured-detection/) — Structured-pattern matched detection

`MatchgateFamilyDetector` as a generalised matched filter ("information
filtering"): detect whether a noisy observation contains *some member* of an
exponentially-large, matchgate-structured signal family, via `log Z(x)` in one
Pfaffian. Two worked examples — `planar_array_detection.py` (weak
structured-signal detection on a planar sensor array, beating single-template
and energy detectors) and `free_fermion_detection.py` (free-fermion / dimer
structure certification via the Pfaffian log-evidence).

## Appendix B. Reading order by use case

If you have a **CP-SAT model that's solving slowly:** A.14, A.16, then §3.1 of this guide.

If you're **counting solutions or partition functions:** A.1, A.3, A.15, A.18, A.19, then §3.2 and §3.7.

If you're **doing quantum / free-fermion simulation:** A.4.

If you're **routing problems through a portfolio of solvers:** A.2, A.5.

If you're **scheduling at fleet scale and care about budget allocation:** A.6, A.7, A.8, A.9, then §3.3 and §3.6.

If you're **doing min-cost flow / rostering / MDM dedup:** A.10, A.11, A.12, A.13.

If you're **classifying a Boolean function's matchgate structure:** §3.8 plus the underlying theory in [`insights-and-techniques.md`](insights-and-techniques.md) §3.5.

If you're **doing Holant^c with pinning:** A.17 and §3.9.
