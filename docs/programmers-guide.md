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
pm_count = int(holant_planar(K))         # fast=True is the default for integer K, n >= 16
# Returns the exact integer count of perfect matchings.

# --- Bounded-genus case (g >= 1) ---
gres = genus_from_rotation_system(rotation)        # Euler formula: chi = V - E + F = 2 - 2g
matrices = kasteleyn_orient_genus_g(
    vertices, edges, rotation, gres.genus,
)                                                  # builds 2^(2g) spin-structure-twisted matrices
gl = holant_genus_g(matrices, gres.genus)          # Galluccio-Loebl signed sum, auto-fast
pm_count = int(gl)                                 # the count itself for g >= 1; see "Sign" below
```

**Weights.** Both orientation calls take `weights`, a mapping from an edge, written `(u, v)` or `(v, u)`, to its weight. An edge it does not name weighs 1. The entry of each edge is then its weight with the orientation's sign, and the result is the weighted count: the sum over perfect matchings of the product of the weights of the edges used.

```python
weights = {(u, v): 3 for (u, v) in edges}
K = kasteleyn_orient(vertices, edges, rotation, weights=weights)
weighted_count = holant_planar(K)
```

Whole-number weights keep the fast path. Fractions are exact too, on the sympy path.

**The rule for weights.** One rule holds in every call that takes weights for an exact count or total: `kasteleyn_orient`, `kasteleyn_orient_genus_g`, `iter_kasteleyn_orient_genus_g`, `perfect_matching_count_brute_force`, `pair_network_total`, `pair_network_sum_distribution`, `pair_network_short_side_total`, `pair_network_short_side_sum_distribution`, `pair_network_short_side_place_chances` and `pair_network_short_side_total_ratio`. One routine applies it, `exact_number` in `holant_tools._exact`.

- Whole numbers and fractions are taken exactly: Python and numpy integers, `fractions.Fraction`, sympy integers and rationals.
- A float is taken as the exact value it stores, whatever its kind or width: Python floats, numpy floats, sympy `Float`s. The Python float 0.1 is 3602879701896397/36028797018963968, not 1/10. An `InexactInputWarning` is raised when the stored value is not whole. Pass a fraction for a value meant exactly.
- A `decimal.Decimal` is taken as its own value: `Decimal("0.1")` is 1/10, with no warning.
- A nan or an infinity of any kind, a string, a boolean and `None` raise `ValueError`.
- The matching calls also take a sympy symbol or exact expression as a weight. The pair-network calls do not; their weights must be numbers of zero or more.
- A weight for a pair that is not an edge, and two different weights for one edge, raise `ValueError`.

The rule is for exact counting. The detector's amplitudes and the tropical (min, +) costs are floating-point by design and are outside it. To keep the fast path with fractions, multiply every weight by a common denominator and divide the result by the product of what each matching was multiplied by.

**Sign.** A Kasteleyn matrix gives the count up to one overall sign.

- `kasteleyn_orient(...)` fixes the sign by this convention: every perfect matching counts with a plus sign. `holant_planar(K)` is then the count itself, the weighted count keeps its own sign where weights are of mixed sign, and the matrix is the same on every run. The sign is read from one perfect matching, which the library finds itself (`find_perfect_matching`); no Pfaffian is evaluated, and the call takes about a tenth of a second on a 40 by 40 grid.
- `kasteleyn_orient(..., positive=False)` skips the search for a matching, a small saving, and leaves the sign as the algorithm gives it. The caller gives up two things. Only the size of the result is the count, so take `abs`, and the sign of a weighted count with weights of mixed sign is lost. And with string labels the sign can differ between two runs of Python on the same input, because the algorithm then starts each face from whichever edge a Python set yields first. The size never differs.
- `kasteleyn_orient_genus_g(...)` with one handle or more always follows the convention: `holant_genus_g` of its matrices is the (weighted) count itself, and the matrices are the same on every run.

**The list of edges.** A line named twice in `edges`, or both ways round, is one line. The list must name every line the rotation system has; one that leaves lines out raises `ValueError` saying how many and naming one.

**Flat drawings only.** `kasteleyn_orient` checks each piece by Euler's formula (points less lines plus faces is 2 on the plane) and raises `ValueError`, naming the genus, for a drawing that needs handles, such as a torus grid. `kasteleyn_orient_genus_g` raises `ValueError` when the `genus` passed is not the drawing's, for `genus=0` as for any other.

**Pieces.** `kasteleyn_orient` takes a network in two or more pieces. Each piece is oriented by itself and the Pfaffian of the whole is the product of the pieces' counts. The calls for one handle or more take one piece only and raise `ValueError` for more; evaluate each piece by itself and multiply.

**Surfaces with handles.** One handle, two and more go by one construction. For `g` handles there are `4^g` matrices, and the call takes one exact Pfaffian of each unweighted matrix to align the labels of the matrices with the signs of the sum, followed by a search of `16^g` additions. On a surface the sign convention cannot be read from one matching. `kasteleyn_orient_genus_g` returns all `4^g` matrices in a dict. `iter_kasteleyn_orient_genus_g` yields the same matrices one at a time, and `holant_genus_g` takes that iterator directly, so no more than one matrix is held:

```python
from holant_tools import iter_kasteleyn_orient_genus_g
total = holant_genus_g(
    iter_kasteleyn_orient_genus_g(vertices, edges, rotation, g, weights=weights), g)
```

The cost still grows as `4^g`: 16 evaluations for two handles, 65,536 for eight.

**What the fast path refuses.** `exact_planar_pfaffian` works in whole numbers. It raises `ValueError` for an entry that is not a whole number (1.5, 3/2), for a matrix that is not skew-symmetric, for a modulus passed in `primes` that is not prime, is repeated, or is over 3037000500 (the largest its int64 arithmetic can take), and for primes too few for the result. A `bound` passed by the caller is checked against the exact result and never used to choose the primes. `holant_planar` and `holant_genus_g` send a matrix with fractions to the sympy path, so they do not meet the first refusal.

**Key calls:** `holant_planar(K)` (genus 0), `holant_genus_g(matrices, g)` (closed orientable surface of genus `g`). Both have `fast=True` as the default and auto-route integer Kasteleyn matrices of size `>= 16` through `exact_planar_pfaffian` (modular Parlett-Reid + Chinese Remainder Theorem). The number of primes is chosen from a bound on the size of the result, computed from the matrix itself, so the output is exact whatever its size and for whole-number entries of any size. Output is exact-integer; for `n < 16` they stay on the sympy path (below that size the fixed cost of the modular routine outweighs its speed).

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

### 3.12 Workflow: "Total a network of two-valued places joined in pairs"

A set of places each take the value 0 or 1. Some pairs of places carry two weights: one for when the two are alike, one for when they differ. A place may carry two weights of its own. The weight of a pattern of values is the product of its pair weights and place weights. The total is the sum over all `2^n` patterns. This is the partition function of an Ising-type model, and the normalising constant of a pairwise model of dependent two-valued risks.

The network is given as a rotation system: a dict from each place to the list of its neighbours in anticlockwise order. The drawing matters.

```python
from fractions import Fraction
from holant_tools import (
    pair_network_route, pair_network_total, pair_network_sum_distribution,
)

# A 2 by 3 map. Rows run down the page, so "north" is the row above.
rotation = {
    (0, 0): [(0, 1), (1, 0)],          (0, 1): [(0, 2), (0, 0), (1, 1)],
    (0, 2): [(0, 1), (1, 2)],          (1, 0): [(1, 1), (0, 0)],
    (1, 1): [(1, 2), (0, 1), (1, 0)],  (1, 2): [(0, 2), (1, 1)],
}

# 1. Ask first. Which places carry a weight or an amount of their own?
route = pair_network_route(rotation, weighted_places=list(rotation))
print(route.matching_route)        # "one evaluation", "at a cost" or "not flat"
print(route)                       # the findings as sentences

# 2. The total: each pair weighs 2 when its places are alike, 1 when not.
pair_network_total(rotation, (2, 1))                        # Fraction(1122, 1)

# 3. Each place 1 with odds 1/9 against 8/9. All six places are on the outer face.
odds = {p: (Fraction(1, 9), Fraction(8, 9)) for p in rotation}
z = pair_network_total(rotation, (2, 1), place_weights=odds)

# 4. The distribution of how many places are 1.
weights = pair_network_sum_distribution(
    rotation, (2, 1), amounts={p: 1 for p in rotation}, place_weights=odds)
probability = {s: w / z for s, w in weights.items()}        # exact, sums to 1
```

**Key calls.**

- `pair_network_route(rotation, weighted_places)` evaluates nothing. It reports whether the drawing is flat, how many weighted places lie off the outer face, the handles and the number of Pfaffians that implies, how many places a sum along the short side would carry at once, and whether that sum would be cheaper. If its `applies` is True the next two calls take the network. The one case where they differ: a place you name as weighted whose weights are `(1, 1)`, or whose amount is 0, carries nothing, and the calls leave it out of their test; if it lies off the face of the others, `applies` is False and the call still succeeds. Name only the places that carry something and the two agree exactly.
- `pair_network_total(rotation, pair_weights, place_weights=None)` returns the exact total as a `Fraction`. `pair_weights` is one `(alike, different)` for every pair, or a mapping that gives one for each pair. `place_weights` maps a place to `(when 1, when 0)`.
- `pair_network_sum_distribution(rotation, pair_weights, amounts, place_weights=None)` returns a dict from each value of the sum to its exact weight. The sum of a pattern is the total of `amounts[p]` over the places that are 1. The weights add up to the total.

**How it works.** Each place becomes a small cluster of points and each pair a line between two clusters, so that the perfect matchings of the new network correspond one for one with the terms of the total (Kasteleyn, Fisher). The total is then one Pfaffian for each connected piece, evaluated exactly. Weights on single places are carried by one further place put outside the network and joined to each weighted place. The distribution is had by marking each place with a power of a variable `t`, evaluating at `t = 0, 1, ..., m`, and rebuilding the coefficients by exact interpolation.

**When this helps:** a network too wide to sum across, drawn flat, with dependence alone or with weights only on the places of one face (for a map, its outer edge).

**When this doesn't help, and what the calls then do.**

- *Weights on places that do not share a face*, such as places inside a map together with places on its edge. `pair_network_total` raises `ValueError` and says how many lie off the face. `pair_network_route` reports "at a cost" with the handles and the `4^handles` Pfaffians a route over a surface would need. The library does not build that network for you. Where the network is narrow, the sum along the short side takes it (below).
- *A drawing that is not flat.* `ValueError`; the route reports "not flat". The sum along the short side takes it where it is narrow.
- *Negative weights.* `ValueError`. The sum along the short side takes them.
- *A narrow network.* The calls work, but a sum along the short side is cheaper. `route.short_side_cheaper` says when.
- *Large amounts in small units.* The distribution takes one evaluation for each unit of the sum of the amounts (divided by their greatest common divisor), plus one.

**The sum along the short side.** A second pair of calls reaches the same total and the same distribution by another method. It puts no condition on the drawing and takes weights and amounts on every place.

```python
from holant_tools import (
    pair_network_short_side_total, pair_network_short_side_sum_distribution,
)

# The 2 by 3 map above, with odds on every place. A rotation system serves,
# and so does a plain list of pairs, since no drawing is read.
pairs = [((0, 0), (0, 1)), ((0, 1), (0, 2)), ((1, 0), (1, 1)), ((1, 1), (1, 2)),
         ((0, 0), (1, 0)), ((0, 1), (1, 1)), ((0, 2), (1, 2))]
z = pair_network_short_side_total(pairs, (2, 1), place_weights=odds)

weights = pair_network_short_side_sum_distribution(
    pairs, (2, 1), amounts={p: 1 for p in rotation}, place_weights=odds)

# The order and the limit on the width are keyword arguments.
pair_network_short_side_total(rotation, (2, 1), odds, order=sorted(rotation), max_width=24)
```

- `pair_network_short_side_total(network, pair_weights, place_weights=None, *, order=None, max_width=20)` returns the exact total as a `Fraction`. `network` is a rotation system, the same dict with the neighbours in any order, or a list of pairs. `pair_weights` and `place_weights` are as in `pair_network_total`, and any place may carry weights.
- `pair_network_short_side_sum_distribution(network, pair_weights, amounts, place_weights=None, *, order=None, max_width=20)` returns a dict from each value of the sum to its exact weight. Any place may carry an amount.

*How it works.* The places are taken one at a time. A table holds one entry for each pattern of values of the places carried: those already taken that still have a neighbour to come. Taking a place doubles the table, multiplies in its weight and the weights of its pairs with carried places, and adds together the entries that differ only in a place whose last neighbour has now been taken. The most places carried at once is the *width* of the order, and the table has `2^width` entries at its largest. For a grid taken along its short side the width is one more than the short side. The arithmetic is in whole numbers of any size, so the result is exact.

*The order.* With no `order` the library tries the order of the network as given and up to five greedy orders in each connected piece, and follows the one that visits the fewest table entries. `pair_network_route` reports that order as `short_side_order` and its width as `short_side_width`. It is not always the narrowest order that exists; pass `order=` when you know the short side.

*The limit.* The call refuses, with a `ValueError` that states the width, the size of the table and the entries the sum would visit, when the order carries more than `max_width` places. The default of 20 is a measured figure from one laptop: a 19 by 19 grid with weights on every place (width 20) took 48 seconds and 340 MB, and a 20 by 20 grid (width 21) took 148 seconds and 640 MB. Each further place of width doubles both. For the distribution, time and memory are multiplied again by the number of values the sum can take.

*Signed weights.* Weights below zero are taken by the short-side calls, because the method is sums and products alone. The total may then be zero or negative.

**The chance of each place, and a detection score.** Two more calls work along the short side. They answer two questions that the total and the distribution do not: which places are probably 1, and do the weights show that anything is there at all.

```python
import math
from holant_tools import (
    pair_network_short_side_place_chances, pair_network_short_side_total_ratio,
)

# The exact chance that each place is 1, for every place at once.
chance = pair_network_short_side_place_chances(pairs, (2, 1), place_weights=odds)
chance[(0, 1)]                       # a Fraction

# Five readings in a row. Each weight is how many times more probable the
# reading is with a signal than without; neighbours tend to agree, 9 to 1.
row = [(0, 1), (1, 2), (2, 3), (3, 4)]
readings = {0: (1, 1), 1: (Fraction(1, 2), 1), 2: (3, 1), 3: (4, 1), 4: (3, 1)}
ratio = pair_network_short_side_total_ratio(row, (9, 1), readings, None)
log_score = math.log(ratio.numerator) - math.log(ratio.denominator)
```

- `pair_network_short_side_place_chances(network, pair_weights, place_weights=None, *, order=None, max_width=20)` returns a dict from each place to the weight of all patterns with that place at 1, divided by the total. The table is carried along the order once forward and once back, and every place is read where the two meet.
- `pair_network_short_side_total_ratio(network, pair_weights, place_weights, reference_weights, *, order=None, max_width=20)` returns the total under the first set of place weights divided by the total under the second. `None` stands for no weights.

*The ratio as a detection score.* Suppose a place has prior odds `a` to `b` of being 1, and its reading has likelihood `f1` with the signal and `f0` without. Give `(a * f1 / f0, b)` in `place_weights` and `(a, b)` in `reference_weights`. The ratio is then how many times more probable the readings are if a signal that persists may be there, at whatever places, than if there is none. `MatchgateFamilyDetector` gives the same kind of evidence for the perfect matchings of a flat network; its `score` is a logarithm. Take the logarithm here as shown: the ratio of a long series can be too large for a float.

*What they cost.* The ratio costs two totals. The chances took two to four times one total on grids with short weights, and up to about ten times with weights of many digits on a long network. They also need more memory, because some of the forward tables are kept until the pass back reaches them: a 19 by 19 grid (width 20) took 128 seconds and 2.4 GB on one laptop, where its total took 46 seconds and 360 MB.

*What they do not do.* They do not choose a model of the noise, a strength of agreement or an alarm level, and the answer is no better than the model. The chances are of single places: the places taken each at its more probable value need not make a probable pattern. A total of zero is refused with a `ValueError`, since nothing can be divided by it. With weights below zero the ratios are still exact, but they are chances, or evidence, only where no weight is negative.

*What they are good for.* A condition that comes on and stays, in a series or a narrow row of series, where each reading alone says little.

**Which route to use.**

| The network | Use |
|---|---|
| Narrow (`route.short_side_width` of 20 or less), whatever the drawing and wherever the weights lie | `pair_network_short_side_total`, `pair_network_short_side_sum_distribution` |
| The same, for the chance of each place or for the evidence that a signal is there | `pair_network_short_side_place_chances`, `pair_network_short_side_total_ratio` |
| Wide and flat, with no weights on places or weights on the places of one face | `pair_network_total`, `pair_network_sum_distribution` |
| Narrow and flat with weights on one face | either; `route.short_side_cheaper` says which is cheaper by a count of steps |
| Wide, with weights on many places off one face, or with no flat drawing | neither call. `pair_network_route` gives the handles and the `4^handles` Pfaffians a route over a surface would take, which the library does not build |

`pair_network_route` takes a rotation system. Its sentences name the short-side call and say whether `max_width` would have to be raised.

See [`examples/21-pair-networks/`](../examples/21-pair-networks/) for a script that runs the three calls of the matching route, [`examples/24-sum-along-the-short-side/`](../examples/24-sum-along-the-short-side/) for the total and the distribution by the sum along the short side, [`examples/25-a-weak-signal-that-persists/`](../examples/25-a-weak-signal-that-persists/) for the chance of each place and the detection score, and [`ROADMAP.md`](../ROADMAP.md) for what is proposed beyond this.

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

`hardness_candidate(signatures)` runs the same search over the algebraic closure of Q and over a list of small primes, and its report says what kind of route was found:

```python
report = hardness_candidate(signatures)
report.is_hardness_candidate     # True where no field tried gives a route
report.realizable_over_q_bar     # True where a basis was found over the algebraic closure of Q, False where none was, None where it was not tried
report.finite_fields_only        # the primes p with a basis over F_p, where there is none over Q-bar
print(report.notes)
```

- **A basis over the algebraic closure of Q** gives the count itself by the matchgate route.
- **A basis over F_p only** gives the count modulo p and nothing more. It does not give the count, nor a total with weights that are fractions. Such a family is not marked a hardness candidate, because counting modulo p is within reach, and `finite_fields_only` lists the primes.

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
| Weighted count of perfect matchings | the same calls with `weights={(u, v): w, ...}` (example 22) |
| Find one perfect matching, or learn there is none | `find_perfect_matching(vertices, edges)` (example 22) |
| Count on a surface with handles while holding one matrix at a time | `holant_genus_g(iter_kasteleyn_orient_genus_g(vertices, edges, rotation, g), g)` (example 23) |
| Learn whether a matchgate route gives the count itself or the count modulo a prime | `report = hardness_candidate(signatures)`, then `report.realizable_over_q_bar` and `report.finite_fields_only` |
| Total of a flat network of two-valued places joined in pairs (Ising-type) | `pair_network_route(rotation, weighted)` first, then `pair_network_total(rotation, pair_weights, place_weights)` |
| Distribution of a sum over the places of such a network | `pair_network_sum_distribution(rotation, pair_weights, amounts, place_weights)` |
| Total of a narrow network of two-valued places joined in pairs, flat or not, with weights on every place | `pair_network_short_side_total(network, pair_weights, place_weights)` (example 24) |
| Distribution of a sum over the places of a narrow network, with amounts and weights on every place | `pair_network_short_side_sum_distribution(network, pair_weights, amounts, place_weights)` (example 24) |
| The chance that each place of a narrow network is 1, for every place at once | `pair_network_short_side_place_chances(network, pair_weights, place_weights)` (example 25) |
| Evidence that a signal that persists is present in noisy readings | `pair_network_short_side_total_ratio(network, pair_weights, place_weights, reference_weights)` (example 25) |
| Learn how many places the sum along the short side must carry | `pair_network_route(rotation, weighted).short_side_width`; the calls refuse above `max_width` (20 by default) |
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
- **How it's implemented.** `genus_from_rotation_system`, `kasteleyn_orient_genus_g` (which internally uses `homology_generators`, `symplectic_basis`, `dual_cocycles`, `base_kasteleyn_orientation_genus_g`), `holant_genus_g` for the Galluccio–Loebl sum, `perfect_matching_count_brute_force` as cross-check.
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
- **How it's implemented.** `kasteleyn_orient` + `fast_planar_pfaffian_sparse(K, vertices, edges)` for the float64-rounded path, `exact_planar_pfaffian(K)` for the CRT path. The two are separate routines. The float64 path uses a Schur complement reduction from a planar separator with sparse LU, and is reliable while the result fits in 53 binary places. The CRT path is dense: Parlett–Reid elimination modulo each of several primes, then Chinese Remainder reconstruction. It uses no separator and no sparse LU, and each prime costs O(n³).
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

### A.21 [`examples/21-pair-networks/`](../examples/21-pair-networks/) — Networks of two-valued places joined in pairs

- **How it works.** A 3 by 5 map of sites that are up or down, with neighbours that tend to go down together and odds on the edge sites. The script asks which route applies, takes the exact total with and without the odds, and takes the exact distribution of how many edge sites are down. Each figure is checked against a listing of all 32,768 patterns. It ends with the total of a 10 by 10 map, which has 2^100 patterns.
- **How it's implemented.** `pair_network_route`, `pair_network_total`, `pair_network_sum_distribution`.
- **Demonstrates.** The matching route of workflow 3.12, and where it stops: with odds on every site the route reports "at a cost" and the 16 Pfaffians a surface with two handles would take. Example 24 takes that case by the sum along the short side.
- **Wider context.** Ising-type models on flat lattices, and pairwise models of dependent yes/no risks on a map.

### A.22 [`examples/22-weighted-matchings/`](../examples/22-weighted-matchings/) — Weighted matchings and one matching found

- **How it works.** The tilings of a 4 by 6 board by dominoes. The script finds one tiling, counts them all (281), takes a weighted total with a flat domino weighing 3/2, repeats the count with `positive=False`, counts two boards given as one network, and shows the refusal of a board joined round. Each figure is checked against a listing of every tiling.
- **How it's implemented.** `find_perfect_matching`, `kasteleyn_orient` with `weights=` and `positive=`, `holant_planar`, `perfect_matching_count_brute_force` with `weights=`.
- **Demonstrates.** The flat part of workflow 3.7 with the arguments added in 0.8.0, and the `ValueError` that names the genus of a drawing that is not flat.
- **Wider context.** Dimer models, and weighted counts of pairings in a flat network.

### A.23 [`examples/23-surfaces-one-matrix-at-a-time/`](../examples/23-surfaces-one-matrix-at-a-time/) — A surface with handles, one matrix at a time

- **How it works.** A 4 by 4 board joined round lies on a torus. The script reads the number of handles from the drawing, counts the tilings with every matrix held at once and with one matrix at a time (272 both ways), takes a weighted total, prints the cycles round the handle with their dual cocycles, and ends with boards of 8 by 8 and 12 by 12.
- **How it's implemented.** `genus_from_rotation_system`, `iter_kasteleyn_orient_genus_g`, `kasteleyn_orient_genus_g`, `holant_genus_g`, `symplectic_basis`, `dual_cocycles`.
- **Demonstrates.** The surface part of workflow 3.7: `holant_genus_g` accepts the iterator directly, and the memory held is one matrix whatever the number of handles. The number of Pfaffians stays 4^g.
- **Wider context.** Dimer counts on lattices with periodic boundaries, and networks that are flat but for a few crossings.

### A.24 [`examples/24-sum-along-the-short-side/`](../examples/24-sum-along-the-short-side/) — The exact sum along the short side

- **How it works.** The 3 by 5 map of example 21 with odds on every site, which the matching route does not take at one evaluation. The script asks what each route would cost, takes the exact total and the exact distribution of how many sites are down, and checks each against a listing of all 32,768 patterns. It then shows that the two routes agree where both apply, totals the map joined round (which has no flat drawing) and a 6 by 200 map, and ends with square maps of growing side and the refusal of a 30 by 30 map.
- **How it's implemented.** `pair_network_short_side_total`, `pair_network_short_side_sum_distribution`, `pair_network_route`.
- **Demonstrates.** The second half of workflow 3.12: weights and amounts on every place, a network given with no flat drawing, and the limit on the width, with the `ValueError` that states the width and the size of the table.
- **Wider context.** Ising-type models with a field on narrow strips and cylinders, and pairwise models of dependent yes/no risks with odds on every risk.

### A.25 [`examples/25-a-weak-signal-that-persists/`](../examples/25-a-weak-signal-that-persists/) — A weak signal that persists

- **How it works.** A sensor gives 600 readings of noise, with a small constant excess from reading 300 on. The script takes the chance of a fault at each reading, and the detection score on the readings so far at every reading, and sets the reading at which the score passes 100 to 1 beside three rules of thumb, on one series and on twenty. It then takes a row of six sensors and finds which of them have the fault and from when.
- **How it's implemented.** `pair_network_short_side_place_chances`, `pair_network_short_side_total_ratio`, `pair_network_route`.
- **Demonstrates.** The last part of workflow 3.12: how readings become place weights, what the second set of weights is, and how an alarm level follows from the false alarms one can accept. One rule of thumb fires about as soon as the score, with false alarms the score does not give.
- **Wider context.** Detection of a change in a noisy series, and hidden two-state models in one direction and in two.

## Appendix B. Reading order by use case

If you have a **CP-SAT model that's solving slowly:** A.14, A.16, then §3.1 of this guide.

If you're **counting solutions or partition functions:** A.1, A.3, A.15, A.18, A.19, then §3.2 and §3.7. For networks of two-valued places joined in pairs: A.21, A.24, A.25, then §3.12.

If you're **doing quantum / free-fermion simulation:** A.4.

If you're **routing problems through a portfolio of solvers:** A.2, A.5.

If you're **scheduling at fleet scale and care about budget allocation:** A.6, A.7, A.8, A.9, then §3.3 and §3.6.

If you're **doing min-cost flow / rostering / MDM dedup:** A.10, A.11, A.12, A.13.

If you're **classifying a Boolean function's matchgate structure:** §3.8 plus the underlying theory in [`insights-and-techniques.md`](insights-and-techniques.md) §3.5.

If you're **doing Holant^c with pinning:** A.17 and §3.9.
