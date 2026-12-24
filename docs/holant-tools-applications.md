# Practical applications

**Where does matchgate-Holant tractability show up in practice?**

`holant-tools` decides whether a set of constraint functions admits a polynomial-time holographic-algorithm route. This document catalogs where that decision is operationally useful — across computer science, quantum computing, statistical physics, and combinatorics. For each domain we name what is *shipped now*, what is *reachable with the planned extensions*, and what is *honestly out of scope*. Concrete examples are linked into [`../examples/`](../examples/) where they exist.

**Calibration up front.** The matchgate-tractable corner of computational complexity is *narrow but precisely characterised*. Most computational problems do not admit matchgate reformulations. The applications below are not "this tool replaces your SAT solver" — they are the specific contexts where the matchgate route applies, and where having a polynomial-time decision procedure for matchgate-applicability is a meaningful preprocessing or design tool.

**See also.** [README.md](../README.md) for the 30-second introduction, [programmers-guide.md](programmers-guide.md) for a working-programmer's API tour, [holant-tools-theory.md](holant-tools-theory.md) for the extended SRP-procedure write-up, [insights-and-techniques.md](insights-and-techniques.md) for a catalogue of original mathematical insights and techniques (definitions, theorems, derivations), [examples/](../examples/) for runnable worked examples.

---

## 1. Counting Constraint Satisfaction Problems

The single most direct application. **Counting CSPs (#CSP)** and their structured subclasses are exactly where the Cai–Lu–Xia dichotomy theorems live. The Holant framework is a uniform language for these counting problems; the Cai–Lu 2011 result is precisely the polynomial-time recognition of which Holant problems admit a holographic-algorithm route.

### Worked examples — [`../examples/01-counting-csps/`](../examples/01-counting-csps/)

The canonical literature instances are walked through in detail:

- **`cai_lu_5_1_mod7_3cnf.json`** — #_7 Pl-Rtw-Mon-3CNF, Cai–Lu §5.1. SRP feasible over $\mathbf{F}_7$ with witness $(u, v) = (2, 3)$; infeasible over $\overline{\mathbf{Q}}$. The mod-7 specificity falls out of the algorithm via the constraint $(1+v)^3 = 1$.
- **`cai_lu_5_2_vertex_cover.json`** — #_7 Pl-k/2-Bip-VC for $k = 3$, Cai–Lu §5.2. Counting vertex covers of $(k, 2)$-regular bipartite planar graphs mod 7.
- **`pl_3_nae_sat.json`** — #Pl-3-NAE-SAT, Cai–Lu §6.1. Feasible over $\overline{\mathbf{Q}}$ itself with witness $(u, v) = (1, -1)$.

Each example is a JSON file of matchgate signatures; running `holant solve <file>.json` (optionally with `--modulus p`) returns the verdict and witness basis.

### Shipped now

Given a counting CSP whose constraints can be expressed as symmetric matchgate signatures (and there is a literature catalogue of these in Valiant 2008 §2 and Cai–Lu 2011), `holant-tools` answers in polynomial time: *is there a basis on which the signatures are simultaneously realizable?* If yes, the problem is in $\mathsf{NC}^2$ via Valiant's Holant Theorem + FKT. The CLI:

```bash
holant solve constraints.json
holant solve constraints.json --modulus 7   # over F_7 specifically
```

Non-symmetric arity-4 constraints (including those needed for some quantum-circuit factor graphs) are also supported via the full Grassmann–Plücker matchgate identities on both parity branches; see [holant-tools-theory.md §6](holant-tools-theory.md).

### Reachable with v0.2 extensions

A SAT/CSP **translation layer** would let a user specify constraints in standard `.cnf` or DIMACS form, with `holant-tools` doing the encoding-as-matchgate-signatures pass. For users of #SAT solvers (sharpSAT, ApproxMC, ProjMC, …), this would be a preprocessing step: detect matchgate-tractable structure before invoking general-purpose counting. See [examples/05-portfolio-routing/](../examples/05-portfolio-routing/) for the architectural pattern.

### Honestly out of scope

General #CSP without matchgate-compatible structure. Most natural Boolean #SAT instances do not have matchgate realizations; the tool will (correctly) report infeasibility. The matchgate-tractable subset is a specific algebraic corner of #CSP, not a general counting method.

---

## 2. Weighted Model Counting and probabilistic inference

**Weighted model counting (WMC)** generalises #SAT by attaching weights to literals; exact inference in many probabilistic graphical models reduces to WMC. The Holant framework subsumes WMC when the factor functions have specific structure (matchgate signatures).

### Shipped now

For WMC instances whose factor functions are matchgate signatures, `holant-tools` decides matchgate-realizability:

```python
from holant_tools import from_symmetric, srp_solve

# Suppose your factor graph has these factor types
factors = [
    from_symmetric([1, 0, 1], name="equality"),
    from_symmetric([0, 1, 1, 1], name="at-least-one"),
]
result = srp_solve(factors, modulus=7)
if result.feasible:
    # Take the polynomial-time matchgate path
    print(f"Tractable via matchgate route. Witness basis: {result.witness}")
else:
    # Fall back to general WMC (treewidth-bounded methods, sampling, etc.)
    print("No matchgate route in this chart + field; use general WMC.")
```

Most WMC instances in practice do *not* have matchgate structure, but those that do (planar matchgate-encoded graphical models, certain free-fermion-like factor graphs) get a tractability check without invoking treewidth analysis.

### Reachable

A **WMC frontend** that recognises matchgate-compatible factor graphs as a special case of the broader WMC problem. Useful as a routing layer ([examples/05-portfolio-routing/](../examples/05-portfolio-routing/)) that tries the matchgate path first and falls back to treewidth-bounded methods (Markov–Shi 2008) or sampling.

### Honestly out of scope

Graphical models without matchgate structure. Most real-world Bayesian networks, conditional random fields, and Markov random fields fall here. The Markov–Shi treewidth approach is the broader tool for these. WMC over arithmetic factor functions (not 0/1-valued) where the matchgate identity does not hold structurally is also out of scope.

### The relationship to bounded-treewidth methods

The two approaches are **complementary, not competing**. Markov–Shi 2008 gives $\exp[O(\mathrm{tw})] \cdot \mathrm{poly}(n)$-time contraction for tensor networks of treewidth $\mathrm{tw}$; for $\mathrm{tw} = O(\log n)$ this is polynomial. The matchgate route gives polynomial-time contraction for matchgate-compatible factor graphs of *any* treewidth, provided the matchgate-realizability check passes. A factor graph may be matchgate-tractable but high-treewidth (and vice versa). The routing layer in [examples/05-portfolio-routing/](../examples/05-portfolio-routing/) is the natural place to compose both: try matchgate route first, fall back to treewidth methods if it fails.

---

## 3. Matchgate quantum circuits and free-fermion simulation

The cleanest applied target outside the counting-CSP world. Valiant 2002 (and Terhal–DiVincenzo 2002 independently) showed that **matchgate quantum circuits** — quantum circuits built from a specific 2-qubit gate family — are classically simulable in polynomial time. This is the boundary case in classical-vs-quantum simulability: matchgate circuits are powerful enough to be non-trivial but restricted enough to be classically efficient.

Matchgate circuits correspond to **free-fermion quantum dynamics** under the Jordan–Wigner transformation. They are also exactly the class for which the Cai–Lu basis-manifold framework gives the polynomial-time recognition apparatus.

### Worked example — [`../examples/04-matchgate-quantum-circuits/`](../examples/04-matchgate-quantum-circuits/)

`matchgate_gate_simulability_check.py` walks through:

1. Constructing a non-symmetric arity-4 even-parity signature from an augmented $5 \times 5$ skew matrix — by Cai–Lu Theorem 2.2, the result automatically satisfies the matchgate identity. The tool confirms matchgate-realisability.
2. Perturbing the signature so the identity is violated. The tool detects the violation.

The conceptual import: **satisfying the matchgate identity = being in the classically-simulable matchgate class**. A 2-qubit quantum gate's 4-tensor is matchgate iff the corresponding arity-4 signature is matchgate-realisable.

### Shipped now

Given a candidate quantum circuit expressed as a tensor network with matchgate-signature constraints at each gate, `holant-tools` decides whether the circuit's contraction admits a polynomial-time evaluation via the holographic-algorithm route. The Galluccio–Loebl Holant evaluator extends this to circuits on bounded-genus surfaces — relevant for some structured quantum-error-correction encodings.

### Reachable

- **Matchgate-unitary recognition and Majorana-rotation extraction** are shipped via `holant_tools.is_matchgate_unitary(U)` and `holant_tools.unitary_to_majorana_rotation(U)`. Both accept a $4 \times 4$ unitary in the standard computational basis and check / extract the corresponding free-fermion (Bogoliubov) structure. A dedicated `from_2qubit_unitary(U)` shim that returns a `NonSymmetricSignature` in the Cai–Lu signature conventions (rather than the Majorana-rotation matrix) is a small follow-on and not yet shipped — but the underlying conversion machinery is.
- **A quantum-circuit-simulability frontend.** Input a circuit specification (gate list + qubit topology); output a verdict on classical simulability via the matchgate route. Useful for quantum-research teams designing circuits that should remain classically simulable (benchmarks, hybrid quantum-classical algorithms), or for verifying that a claimed quantum-advantage circuit is *not* matchgate-simulable.

### Honestly out of scope

General quantum circuits. Most quantum-advantage circuits (Grover, Shor, generic universal circuits) are *not* matchgate-simulable; the tool will correctly report this. The matchgate-simulable boundary is a specific known restriction; the tool helps articulate it precisely. Time-dependent / continuous-time quantum simulation is also out of scope.

---

## 4. Statistical mechanics: dimer models, Ising, free fermions

The historical home of the Pfaffian-of-skew-matrix construction is **statistical mechanics on planar lattices**. Kasteleyn 1961 and Temperley–Fisher 1961 showed that the partition function of the **dimer model** on a planar graph is exactly the Pfaffian of the Kasteleyn-oriented adjacency matrix. This is the FKT theorem.

For the **Ising model** on a planar lattice, the partition function equals (up to known factors) a dimer-model partition function on the auxiliary "Fisher graph," giving the celebrated Onsager solution via Pfaffian methods.

For **bounded-genus** lattices, Galluccio–Loebl extend the FKT theorem to a signed sum over $2^{2g}$ Pfaffians, indexed by spin structures on the surface — exactly what `holant_tools.holant_genus_g` implements.

### Worked examples — [`../examples/03-perfect-matchings/`](../examples/03-perfect-matchings/)

- `planar_4cycle_pfaffian.py` — FKT theorem on the 4-cycle (the simplest non-trivial planar graph with perfect matchings). Demonstrates the FKT pipeline: construct Kasteleyn orientation, build skew matrix, compute Pfaffian = matching count.
- `torus_galluccio_loebl_evaluator.py` — Galluccio–Loebl Holant evaluator on a torus (genus 1). Three parts: genus-0 sanity check, genus-1 with all spin-structures identical (the signed sum collapses), genus-1 with structurally distinct matrices (the full signed sum).

### Shipped now

For a graph on a planar surface, with the Kasteleyn-oriented matrix in hand:

```python
from holant_tools import holant_planar
count = holant_planar(M)   # = Pf(M) = PerfMatch(G)
```

For genus-$g$ surfaces (with all $2^{2g}$ Kasteleyn-oriented matrices in hand):

```python
from holant_tools import holant_genus_g, spin_structures_genus
matrices = {theta: M_theta for theta in spin_structures_genus(g)}
count = holant_genus_g(matrices, genus=g)
```

For the bounded-genus case, the partition function evaluates in $\exp[O(g)] \cdot \mathrm{poly}(n)$ time, polynomial in $n$ when $g = O(\log n)$ — the *Bounded-Genus Admissibility threshold* discussed in [holant-tools-theory.md §8](holant-tools-theory.md).

### Reachable

A **statistical-mechanics frontend** that takes a lattice + interaction specification, automatically constructs the Kasteleyn orientation (planar) or the $2^{2g}$ orientations (genus $g$), and computes the partition function. The Kasteleyn-orientation construction from a rotation-system input is **shipped** (v0.3.0a8 / v0.4.0a3): `kasteleyn_orient(vertices, edges, rotation)` for the planar case, `kasteleyn_orient_genus_g(...)` for the bounded-genus case (see workflow 3.7 in the programmer's guide and [`examples/15-toroidal-dimer-counting/`](../examples/15-toroidal-dimer-counting/)). A higher-level lattice-builder DSL on top of these primitives is a natural future addition.

### Honestly out of scope

- 3D Ising and other 3D interacting models.
- The general $q$-state Potts model for $q \ne 2$ (only the Ising case fully reduces to Pfaffians).
- 2D non-planar interacting models without bounded-genus structure.
- Conformal-field-theory limits, continuous-spin models, etc.

---

## 5. Counting perfect matchings on graphs

The originating problem of the Pfaffian-of-skew-matrix construction. Counting perfect matchings is #P-complete in general (Valiant 1979 — this is what the permanent's #P-completeness establishes); but for **planar graphs** it is in $\mathsf{P}$ via FKT, and for **bounded-genus graphs** it is in $\mathsf{P}$ via Galluccio–Loebl.

### Worked example

The same Pfaffian examples in [`../examples/03-perfect-matchings/`](../examples/03-perfect-matchings/) double as the canonical perfect-matching examples; FKT is what reduces the counting problem to the Pfaffian.

### Shipped now

`holant_tools.holant_planar(M)` computes the Pfaffian of a Kasteleyn-oriented planar matrix — the FKT planar perfect-matching count. `holant_tools.holant_genus_g(matrices, genus)` does the genus-$g$ extension. Both auto-route integer matrices of size $n \geq 16$ through the v0.4.0a13-a17 Klein arc (`exact_planar_pfaffian`, modular arithmetic + CRT) for exact-integer, sub-second evaluation on grids that previously took minutes.

Automatic Kasteleyn-orientation construction from a graph + rotation-system specification is **shipped** via `kasteleyn_orient(vertices, edges, rotation)` (planar) and `kasteleyn_orient_genus_g(...)` (bounded-genus). End-to-end pipelines on the planar case are at [`examples/19-transparent-fast-holant/`](../examples/19-transparent-fast-holant/); the toroidal genus-1 and Petersen genus-2 cases are at [`examples/15-toroidal-dimer-counting/`](../examples/15-toroidal-dimer-counting/).

### Honestly out of scope

Non-planar / unbounded-genus graphs without matchgate structure. General perfect-matching enumeration is #P-complete and tools like `sage`'s graph library use Ryser-formula-style algorithms with exponential worst-case complexity.

---

## 6. Combinatorial enumeration: domino tilings, dimer covers, planar enumerations

Many classical combinatorial-enumeration problems on planar / bounded-genus structures admit Pfaffian formulae:

- **Aztec diamond domino tilings.**
- **Plane partitions of restricted shape.**
- **Rhombus tilings of hexagonal regions.**
- **Lozenge tilings of various regions.**
- **Dimer covers of planar regions.**

All of these admit closed-form or polynomial-time enumeration via the FKT–Galluccio–Loebl apparatus.

### Shipped now

For any of these problems whose enumeration reduces to a perfect-matching count or a Pfaffian on a planar / bounded-genus graph, the Holant evaluator computes the count. The matchgate-signature framework lets a user encode the local constraints of a custom tiling problem and check whether it admits the polynomial-time route.

### Reachable

A **combinatorial-enumeration frontend** that takes a problem statement (region shape, allowed tiles) and routes to the appropriate Pfaffian evaluator. The classical literature (Kuperberg, Ciucu, Propp, …) provides many specific cases that would be natural targets for such a frontend.

### Honestly out of scope

Enumeration problems without planar / bounded-genus matchgate structure: most 3D tiling problems, most enumeration problems for general graph families, the longest-path problem, generic SAT-counting, generic permanents of dense matrices.

---

## 7. Tractable counting CSP design

A meta-application: when designing a counting problem (for a benchmark, a complexity-theoretic study, an applied counting service), the question *"does my designed problem admit a polynomial-time matchgate route?"* is decided by `holant-tools` in polynomial time. Used during the *design* phase to keep a problem class in the tractable corner.

### Pattern

1. Sketch a CSP using arity-2, -3, or low-arity matchgate-compatible signatures.
2. Run `holant solve` to verify matchgate-realisability over $\overline{\mathbf{Q}}$ and over small finite fields.
3. If not feasible, adjust the signatures (often there is a related signature that *is* matchgate-realisable while preserving the modeling intent).
4. If feasible, the design is in the polynomial-time corner; the FKT pipeline then gives an explicit algorithm.

### Worked example

The Cai–Lu §5.2 vertex-cover example in [`../examples/01-counting-csps/cai_lu_5_2_vertex_cover.json`](../examples/01-counting-csps/cai_lu_5_2_vertex_cover.json) is the historical archetype: designing a counting problem (#_7 Pl-k/2-Bip-VC) and using the matchgate framework to demonstrate it admits a polynomial-time route.

### Shipped now

The full SRP decision procedure for symmetric matchgate signatures of any arity, plus non-symmetric arity ≤ 4. Sufficient for a wide range of design experiments.

### Honestly out of scope

Predicting hardness for problems outside the matchgate corner. The tool can flag "this is a hardness candidate" via `holant hardness` ([examples/02-hardness-screening/](../examples/02-hardness-screening/)) but does not prove #P-hardness; that requires gadget-reduction proofs by domain experts.

---

## 8. Algorithm portfolios and routing layers

The "kernel of a routing layer" framing — the broadest deployment pattern for `holant-tools`. A solver portfolio that tries the cheap-structured method first and falls back to general-purpose is standard architecture (MiniZinc's flatzinc-to-backend routing, some SMT preprocessing pipelines). `holant-tools` serves as the **matchgate-tractability check** in such a pipeline:

```
input constraint system
  → check matchgate-tractability (holant-tools, polynomial-time)
    → if yes: holographic algorithm (polynomial time, exact answer)
    → if no:  fall back to general solver (Z3, MiniSAT, sharpSAT, …)
```

The matchgate check is polynomial-time per Cai–Lu 2011 Theorem 4.1, so it costs essentially nothing to ask the question. The benefit when the check returns "yes" is polynomial-time exact computation; the cost when the check returns "no" is the time to read in the signatures.

### Worked example — [`../examples/05-portfolio-routing/`](../examples/05-portfolio-routing/)

`portfolio_router.py` demonstrates the routing decision on three cases: Cai–Lu §5.1 (succeeds via $\mathbf{F}_7$), $\mathrm{EQ}_2 + \mathrm{EQ}_3$ (succeeds over $\overline{\mathbf{Q}}$), and an unrealisable case (falls back to a placeholder general solver). The pattern is small and reusable.

### Shipped now

The decision procedure itself; users can invoke `srp_solve` from inside any portfolio pipeline. The CLI subcommand `holant solve` is equally usable from shell scripts and Makefiles for the portfolio pattern.

### Reachable

- **Adapters** that wrap `holant-tools` for common solver-portfolio frameworks (CP-SAT, MiniZinc, etc.), translating their internal constraint representations to matchgate signatures where possible.
- **A `holant route`** CLI subcommand that takes a constraint specification and an optional fallback command, returning the matchgate-route answer or invoking the fallback.

### Honestly out of scope

Replacing general-purpose solvers. The vast majority of constraints in practice do not have matchgate structure; the routing layer adds value precisely on the matchgate-compatible subset.

---

## 9. Hardness screening for research programmes

A specific deployment of the routing layer. Researchers designing new counting CSP families — for hardness conjectures, dichotomy refinements, or complexity-theoretic studies — can use `holant hardness` ([examples/02-hardness-screening/](../examples/02-hardness-screening/)) to screen candidate signature families.

### Worked examples

- `matchgate_realisable_simple.json` — clear matchgate-realisable case, NOT a hardness candidate.
- `matchgate_realisable_mod7_only.json` — realisable only over $\mathbf{F}_7$ in the default prime list; demonstrates the prime-list-sensitivity of the screen.
- `individually_infeasible.json` — short-circuit case (one signature individually fails Theorem 2.5).

### Shipped now

`holant hardness` runs SRP over algebraic closure of $\mathbf{Q}$ + a list of small primes (default 2, 3, 5, 7, 11, 13). Three verdicts: matchgate-realisable, hardness candidate, or short-circuit.

### Caveats (always)

1. **Necessary, not sufficient** for hardness. A "hardness candidate" verdict means the polynomial-time matchgate route is unavailable; other tractability mechanisms (Markov–Shi bounded-treewidth, planar reductions, ad-hoc) may still apply.
2. **Chart coverage of $\mathcal{M}$.** A realising basis could exist outside the implementation's charts. The primary and secondary charts of $\mathcal{M}$ are searched via `srp_solve_multi_chart` (v0.3.0a1); for Holant^c the identity basis is added as a third chart via `srp_solve_holant_c_multi_chart` (v0.4.0a7). If your $F$ misses all the searched charts, a false-positive hardness-candidate verdict is still possible — the implementation reports which charts were exhausted in `result.notes`.
3. **Screening, not a proof.** Actual #P-hardness proofs require gadget reductions (Cai–Xia and successors); the creative mathematical content of those proofs is not automatable.

The most appropriate use is as a first-pass screen: *"worth investigating further as hardness-side"* vs *"almost certainly polynomial-time via the matchgate route."*

---

## 10. Operations scheduling (narrow case): bipartite assignment counting

A specific niche of operations scheduling sits in the matchgate-tractable corner: **counting valid worker-task assignments** when the compatibility graph is planar bipartite. The FKT theorem reduces this to a Pfaffian — polynomial-time exact counting of all valid schedules.

### Worked example — [`../examples/06-scheduling-assignment-counting/`](../examples/06-scheduling-assignment-counting/)

A small 3-worker / 3-task problem with planar bipartite compatibility:

```bash
$ python examples/06-scheduling-assignment-counting/bipartite_assignment_counting.py
Workers: ['W1', 'W2', 'W3']  Tasks: ['T1', 'T2', 'T3']
Compatibility: W1↔{T1, T2}, W2↔{T2, T3}, W3↔{T1, T3}

Brute-force: 2 valid assignments.
FKT via Pfaffian: |Pf(M)| = 2.
Verified: polynomial-time exact count of all valid schedules.
```

### The four-question test

A scheduling problem fits the matchgate-tractable corner if and only if all four questions answer "yes":

1. **Counting** (not optimisation, not single feasibility).
2. **Planar** compatibility graph (or bounded-genus with $g = O(\log n)$).
3. Constraints reducible to **matchgate signatures** (EQ, OR, NAE, exact-K, …).
4. **"Each position filled exactly once"** — perfect-matching / exact-cover style, no slack.

The example walks the test through the bipartite counting problem (passes) and two counter-examples: $K_{3,3}$ as a non-planar variant (fails Q2), and a capacity-2 variant (fails Q3 and Q4).

### Where this applies (narrow but real)

- Personnel-task one-to-one assignment counting with planar compatibility.
- Round-robin tournament 1-factorisations on planar conflict structures.
- Domino / dimer-tiling style "schedule the pieces" problems on planar boards.
- Sensitivity analysis on small assignment problems — how the count changes as compatibility edges shift.

### Where it stops applying (most real-world scheduling)

- **Optimisation objectives** (minimise makespan, maximise throughput): MILP / CP-SAT / dedicated schedulers are the right tools.
- **Capacity > 1**: a worker handling multiple tasks, a task using multiple workers. Breaks the "exactly once" structure.
- **Time windows / precedence chains**: usually break planarity of the constraint graph.
- **Non-planar compatibility** (most realistic dense compatibility): falls outside FKT.
- **Job-shop / open-shop scheduling**: NP-hard in general, doesn't fit the matchgate algebra.

For these, the standard scheduling-OR toolchain — MILP (CPLEX, Gurobi), constraint programming (OR-Tools CP-SAT, MiniZinc, Choco), SAT/SMT (Z3), metaheuristics — is the right tool. `holant-tools` does not displace any of those; it occupies a specific algebraic corner where exact counting on planar / matching structure becomes polynomial-time.

### "Interfitting" as the right intuition

The phrase *"it can't fit more than it can fit"* describes exactly the perfect-matching constraint: every position assigned exactly once, no overlap, no slack. The matchgate framework is purpose-built for these *exactly-satisfied, non-overlapping* constraints. When a scheduling problem's local rules decompose this way **and** the compatibility graph is planar, the counting collapses to a Pfaffian. The narrowness is the cost of exactness.

### Efficiency vs other counting methods

For counting bipartite perfect matchings, the FKT Pfaffian route is **exponentially faster** than the next-best exact method — provided the planarity restriction holds:

| Method | Worst-case time | Exact? | Restriction | $n = 50$ | $n = 100$ |
|---|---|---|---|---|---|
| **FKT Pfaffian (matchgate route)** | **$O(n^3)$** | Yes | Planar bipartite only | $\sim 10^5$ ops | $\sim 10^6$ ops |
| Brute-force enumeration | $O(n!)$ | Yes | None | $3 \cdot 10^{64}$ — infeasible | — |
| Ryser's permanent formula | $O(n \cdot 2^n)$ | Yes | None | $5 \cdot 10^{16}$ — slow | $10^{32}$ — infeasible |
| Bellman-Held-Karp DP | $O(2^n \cdot n)$ | Yes | None | same as Ryser | — |
| JSV approximation (Jerrum-Sinclair-Vigoda 2004) | $O(n^7 / \varepsilon^2)$ | $(1 \pm \varepsilon)$ approx | None | $\sim 10^{12}$ | $\sim 10^{14}$ |

At $n = 50$, FKT is $\sim 10^{11}\times$ faster than Ryser; at $n = 100$, $\sim 10^{26}\times$ faster. The **divide-iterate-recompile pattern** sits between these — $O(b! \cdot n^{b+3})$ where $b$ is the bridge-set size — and dominates Ryser whenever the non-planarity is sub-linear.

**Important calibration.** The exponential speedup is **for counting**. For *finding* one valid assignment, Hopcroft–Karp gives $O(E\sqrt V)$ on any bipartite graph — no exponential gap. For *optimising* (max-weight, min-cost), Hungarian / Kuhn-Munkres gives $O(n^3)$ on any bipartite graph — no exponential gap. **FKT's exponential advantage is specifically for the #-counting problem**, which is a narrower question than "scheduling" as a whole. The matchgate route does not displace Hungarian / MILP / CP-SAT; it complements them on the matchgate-tractable counting subset.

---

## Where this honestly doesn't help

To be calibrated: matchgate-Holant tractability does **not** apply to:

- **General decision problems** (P vs NP); the tool is about counting / Holant, not decision.
- **Continuous optimisation**, linear / convex / non-convex programming.
- **Most natural #SAT instances**; matchgate-compatible #SAT is a specific algebraic corner.
- **Most graphical-model inference**; bounded-treewidth methods (Markov–Shi) are the broader tool.
- **General quantum simulation** (BQP-complete); matchgate circuits are a restricted simulable class.
- **3D statistical-mechanics models**, general spin glasses, generic non-planar interacting systems.
- **Open quantum systems**, time-dependent quantum simulation.

### Travelling Salesman Problem and Hamiltonian cycles

A specific structural case worth calling out: **TSP and Hamiltonian-cycle problems sit outside the matchgate corner even on planar graphs.**

| Problem | Tractable on planar via matchgate? |
|---|---|
| Counting perfect matchings | **Yes** (FKT, $O(n^3)$) |
| Counting 2-factors (every vertex degree 2) | **Yes** (matchgate signature = exact-2 at each vertex) |
| Hamiltonian-cycle decision | **No** — NP-complete on planar (Garey-Johnson 1976) |
| Counting Hamiltonian cycles | **No** — #P-complete on planar bipartite (Liskiewicz-Ogihara-Toda 2003) |
| TSP optimisation | **No** — NP-hard on planar |
| TSP approximation (Christofides etc.) | **No** — unrelated machinery |

The structural reason: matchgate signatures encode **vertex-local constraints** ("degree exactly $k$ at this vertex", "at most one of these inputs is on", etc.). A Hamiltonian cycle is a 2-factor that is additionally a **single connected cycle** — and the "single connected" condition is a **global topological constraint** that no local signature can express. You can count 2-factors in polynomial time on planar graphs via the matchgate route; you cannot isolate the single-cycle ones polynomially, and the gap is exactly the #P-hardness of Hamiltonian counting.

Indirect connections (none make TSP polynomial):

1. **2-factors as a relaxation.** Counting 2-factors gives an upper bound on Hamiltonian-cycle counts but does not isolate them.
2. **Christofides 1.5-approximation** uses minimum-weight perfect matching on the MST's odd-degree vertices as a subroutine — but that's the *optimisation* version of matching (polynomial via Hungarian / blossom), not the counting version. `holant-tools` does not speed up Christofides.
3. **Held–Karp DP** for TSP is $O(n^2 \cdot 2^n)$; no matchgate connection.

The bottom line: matchgate methods help with **counting** problems whose constraints are **vertex-local** on **planar / bounded-genus** structures. TSP fails the "vertex-local" condition (single-cycle is global), so even on planar graphs the matchgate route does not apply.

### Network reliability — connectivity vs correlated-failure statistics

A caveat worth stating sharply, because "reliability on a planar grid" sounds like it should be in the corner and is easy to overclaim:

| quantity | tractable via matchgate/FKT on planar? |
|---|---|
| Connectivity reliability (two-terminal / all-terminal: "is the network still connected?") | **No** — #P-hard *even on planar graphs* (Provan 1986). Planarity alone is not enough. |
| The total weight of a planar **Ising**-type model of correlated failures with no weight on any single place, and pairwise failure correlations in it | **Yes** — the planar Ising partition function is FKT-tractable (Fisher's mapping → one Pfaffian). |
| The same with each place's own failure odds, where every place that has odds lies on one face of the drawing (the outer edge of the map) | **Yes, by one Pfaffian** — the odds are carried by one further place put in that face. |
| The distribution of the number (or summed size) of simultaneous failures over places on that one face | **Yes, by one Pfaffian for each value of a marker**, the distribution being rebuilt exactly from the evaluations. |
| Odds, or a share in the outage size, on places that lie off that face | **Only at a cost** — each further face needed adds a handle to the surface, and the evaluations multiply by 4 for each handle. It is in reach for a few such faces and out of reach for many. |

The totals of the first two rows and the distribution of the third are calls of the library: `pair_network_total` (with `place_weights` for the second row) and `pair_network_sum_distribution`. The pairwise correlations of the first row are tractable by the same means (a ratio of two totals) but no call of the library returns one. `pair_network_route` says beforehand which row a given network falls in, and for the fourth row how many handles and Pfaffians it would take.

So what is planar-tractable here is narrower than "correlated-failure statistics" at large. With no weight on any single place, each place fails exactly half the time, which no model of failures would assume. Each place's own odds, and the outage-size distribution, come by one Pfaffian only where the places that carry them lie on one face of the drawing. For odds on every place of a map with places inside it, the matching route costs 4 to the power of the handles added. Where the network is narrow, an exact sum along its short side takes odds on every place and is the better route; its cost doubles with each place of width. `pair_network_short_side_total` and `pair_network_short_side_sum_distribution` give that sum, up to a width the caller sets. That bounded-width sum is also the tractable route for *connectivity* reliability — a different structural parameter than planarity (a planar grid has treewidth $\sim\sqrt{n}$, so the two routes are genuinely complementary). The case that remains the matching route's own is a network too wide to sum across, with dependence alone or with odds only round its edge: there the naive *independent*-failure assumption breaks (it can underestimate the big-outage tail by many orders of magnitude) and Monte-Carlo is weakest (it reports zero for rare large outages).

### Reach — single patterns vs joint co-presence and global constraints

Where the matchgate corner is wide and where it is narrow:

- **Single structured patterns translate broadly.** A single symmetric signature is almost always individually matchgate-realizable (Cai–Lu Thm 2.5: any short value sequence satisfies *some* 2nd-order recurrence). So detecting / counting *one* structured family is broadly available across domains.
- **The binding constraint is *joint* co-presence.** When a problem needs several distinct signature types simultaneously on a common basis, realizability can fail outright or become **field-dependent** (the `#_7` family is realizable *only* over $\mathbf{F}_7$). This is where `srp_solve_multi_chart` / `hardness_candidate` earn their keep — deciding membership in the tractable corner *per field*, with an honest "no".
- **Global / high-arity aggregate constraints are usually out.** A cardinality or parity constraint over many variables is frequently not even individually realizable (the rank-explosion documented for capacity constraints in §9). These sit outside the corner regardless of planarity.

Net: broad for single-pattern problems, narrow for multi-constraint / global ones — and the SRP decision procedure tells you which, which is the matchgate-distinctive capability nothing classical offers.

### Summary

The tool is a tractability *recognition* for a specific algebraic corner. Where it applies, it gives polynomial time. Where it doesn't, it correctly says so. The honest framing is *"first-pass screen + targeted exact-computation tool for the matchgate-tractable subset"* — not "universal magic for any combinatorial problem."

---

## 9. Scheduling and the structural-fingerprint coordinates (v0.1.5–9)

This section documents the v0.1.5–9 line of work — the **four-coordinate structural-fingerprint apparatus** for measuring how-far-from-matchgate any signature configuration is, applied to HPC batch scheduling on real Parallel Workloads Archive traces.

### The four coordinates

For any Holant configuration $\{\sigma_1, \ldots, \sigma_k\}$, four computable coordinates quantify deviation from the planar-matchgate base case:

- **Matchgate rank** $r$ — minimum number of matchgate components needed to express $\sigma$ as a linear sum. Implemented via Hankel-rank decomposition: $r = \lceil H(\sigma) / 2 \rceil$.
- **Genus-correction distance** $g$ — already in v0.3-alpha via the Galluccio–Loebl evaluator (`holant_genus_g`). Cost factor $4^g$.
- **Field-extension distance** $p$ — minimum prime over which SRP becomes feasible. Reproduces the Cai–Lu mod-$p$ phenomenon as a single output coordinate.
- **Sub-signature coverage** $c$ — fraction of restrictions that are individually matchgate-realisable. Quantifies "matchgate almost everywhere with structured exceptions."

Holant evaluation cost factorises as

$$T \leq \left(\prod_v r_v\right) \cdot 4^g \cdot O(p^d) \cdot 2^{(1-c)V} \cdot \mathrm{poly}(n).$$

Polynomial whenever all four coordinates are bounded.

### Empirical findings on real PWA archives

We applied the apparatus to two real workloads from the Parallel Workloads Archive ([cs.huji.ac.il/labs/parallel/workload/](https://www.cs.huji.ac.il/labs/parallel/workload/)) plus a 200-job synthetic HPC-flavoured trace, across a systematic (window × partition) sweep:

| Archive | Jobs | System | Span | Cells | Rank pattern observed |
|---|---|---|---|---|---|
| Synthetic | 200 | 128 procs | 50 min | 84 | max rank 17 |
| KTH-SP2 (real) | 28,476 | 100 procs | 333 days | 72 | max rank 26 |
| HPC2N (real) | 202,871 | 240 procs | 1264 days | 49 partial | max rank 31 |

**The structural finding**: under the v0.1.6 *bipartite-assignment-with-capacity* compilation, per-machine matchgate rank equals $\lceil k/2 \rceil + 1$ where $k$ = capacity per machine. The rank depends *only* on the encoding's partition strategy, *not* on the workload's size or shape. Verified to the digit across three independent workloads, three different system sizes, and a 1000× range in workload size.

### The time-slot refinement (v0.1.9)

The diagnosis suggested a refinement direction: replace the single `AT_MOST_k` capacity signature with $k$ separate per-slot `AT_MOST_1` signatures. Each machine of capacity $c$ unfolds into $c$ slots. Under the **time-slot encoding** (`compile_to_holant_time_slot`):

- Per job: `EXACT_1` across all slots. Rank 1.
- Per slot: `AT_MOST_1` across all jobs. Rank 1.

**Every signature is matchgate rank 1 regardless of capacity.** Product_rank_bound = 1 for any instance.

Empirically demonstrated on real PWA archives:

| Archive | Cell | bipartite-capacity prod_rank | time-slot prod_rank | Reduction |
|---|---|---|---|---|
| KTH-SP2 | 24h P=25 cap=4 | $8.5 \times 10^{11}$ | **1** | 12 orders |
| HPC2N | 5d P=60 cap=4 | $4.2 \times 10^{28}$ | **1** | **28 orders** |

The HPC2N P=60 case moves from $\sim 10^{40}$ ops (computationally impossible) to $\sim 10^{13}$ ops (minutes on a workstation). This is the headline empirical result of the v0.1.x line.

### What this unlocks (the application list)

The time-slot encoding makes **exact polynomial-time counting** available for a class of #P-hard problems that current solvers handle only approximately or by timing out. Eight concrete application domains:

1. **Network reliability of critical infrastructure** (power grid, telecom, supply chain) under correlated failures. Bounded-treewidth + bounded-capacity grids admit polynomial exact reliability calculation. Safety-critical contexts demand exact, not sampled, answers.

2. **Probabilistic logic programming with constraint structure** (ProbLog, PRISM, ProbCog). Currently uses weighted #SAT (exponential). Bounded-coordinate sub-classes become polynomial. Exact Bayesian inference in larger graphical models than current methods reach.

3. **Industrial schedule counting / shift verification** (hospital rostering, transit dispatch, factory line-staffing). CP-SAT model counting times out past ~50 employees; sampling gives error bars only. The four-coordinate framework + time-slot gives exact counting in polynomial time for bounded-coordinate rostering instances.

4. **Exact partition functions of statistical mechanics models on real lattices** (Ising, Potts, q-state on planar / bounded-genus / bounded-treewidth lattices). Polynomial for planar Ising via FKT alone; bounded-genus + sum-of-Pfaffians + time-slot refinements push this to genuinely larger systems.

5. **Quantum supremacy verification** (matchgate / free-fermion-decomposable circuits and rank-bounded extensions). 53-qubit Sycamore-era verification took weeks on supercomputers; bounded-rank extensions become tractable for larger N. Already implemented in `FreeFermionCircuit` from v0.1.2-alpha.

6. **Formal-methods exact model counting**. SAT-based bounded model checking + exact counting is exponential in state-space encoding. Protocols with bounded constraint structure become exact-countable. Safety-critical verification.

7. **Computational biology exact sequence/tree counting**. Phylogenetic trees compatible with character data under structural constraints. MCMC currently; exact intractable past ~30 taxa. Bounded-coordinate (treewidth-bounded character matrices) becomes polynomial-time exact.

8. **Reliability / risk in finance / insurance**. Joint default probabilities under correlated structures. Currently copula models with Monte Carlo. Bounded matchgate-rank correlation structures admit exact joint probabilities in polynomial time.

### Diagnostic layer above industrial schedulers (v0.3.0a5/a6)

The framework operates as a **structural diagnostic layer** above CP-SAT, Gurobi, SLURM — not as a replacement. Six concrete roles for the diagnostic layer:

1. **Encoding-selection presolve**. Measure matchgate-rank under candidate encodings; pick the rank-1 one *before* passing to the solver. Milliseconds of preflight; hours of saved downstream solve time. The v0.1.9 bipartite-vs-time-slot comparison is exactly this kind of diagnosis. **Shipped in v0.3.0a5** via `holant_tools.diagnostic.diagnose_constraints(constraints)`. CP-SAT model extraction via `holant_tools.diagnostic_cpsat.diagnose_cpsat_model(model)` (optional `ortools` dep).

2. **Rank-explosive pattern rewriting**. Detect high-rank patterns (single `AT_MOST_50` on 200 vars) and auto-rewrite to rank-1 equivalents. Same solver, better-structured input. **Shipped in v0.3.0a6** via `rewrite_to_time_slot(spec)` and `rewrite_constraints(constraints)` (returns a structural blueprint), and **materialised in v0.4.0a0** as `rewrite_cpsat_model(model)` — takes a `cp_model.CpModel`, returns a fully-runnable rewritten model plus an explicit `helped: bool` signal and `help_reason_code` enum for "we can / cannot help" dispatch. The v0.4.0a1 `verify_cpsat_rewrite_equivalence(model, rewritten)` provides hand-buildable solution-set equivalence verification. The v0.4.0a6 / v0.4.0a9 release extended the rewriter to `ALL_DIFFERENT` constraints (including single-variable affine expressions of the form `AddAllDifferent([slot[i] + offset[i]])` — see [`examples/16-all-different-timetable/`](../examples/16-all-different-timetable/)).

3. **Coverage-driven decomposition**. High coverage = "matchgate almost everywhere with structured exceptions." Decompose: Pfaffian counter for the bulk + brute-force for the exceptions + combine. (Available via the `signature_coverage` apparatus; integration with the encoding-selection diagnostic is future work.)

4. **Counting layer that doesn't exist today** — the strongest claim. CP-SAT optimises; it doesn't count solutions in polynomial time. Sum-of-Pfaffians on rank-1 encodings does. Verification, robustness, probabilistic queries — genuinely new capability the existing stack lacks.

5. **Schedule verification + neighbourhood enumeration**. Given a candidate schedule from CP-SAT, verify it in Pfaffian time and count the size of its valid-schedule neighbourhood. CP-SAT cannot.

6. **Complexity-aware solver budgeting**. Especially valuable in **cloud / data-centre meta-scheduling**: a fleet running thousands of scheduling solves daily can allocate CPU budget proportional to the structural complexity coordinate. Avoid both wasting CPU on easy problems and timing out on hard ones.

### Honest precondition

**Bounded-coordinate structure is the requirement** — and not every #P-hard problem has it. The empirical pattern from the SWF / KTH-SP2 / HPC2N scans:

- Encoding 1 (naive): rank explodes with problem size → no benefit.
- Encoding 2 (refined, like time-slot): rank stays at 1 → 28-orders-of-magnitude benefit.

**The diagnostic layer's job is to find Encoding 2** for a given problem. When it exists, the benefit is the kind of number we observed empirically.

### See also

- [`examples/07-structural-fingerprint/`](../examples/07-structural-fingerprint/) — the four coordinates demonstrated on a scheduling primitive library.
- [`examples/08-scheduling-adapter/`](../examples/08-scheduling-adapter/) — instance-level coordinate computation via `SchedulingInstance`.
- [`examples/09-swf-parser/`](../examples/09-swf-parser/) — empirical scan on real PWA archives, with the time-slot encoding comparison.

---

## 10. Tropical optimisation: argmin via semiring choice (v0.2.0a1)

The standard scheduling view treats objective as primary and constraints as subordinate: *"find argmin over constraint-satisfying assignments."* The admissibility / Holant framing **inverts** this: the admissible set is primary, and optimisation is a derived secondary operation — a **semiring choice** over that set.

| Semiring | Operation | What the Holant computes |
|---|---|---|
| Standard $(+, \times)$ | sum over branches | counting / weighted counting — partition functions, probabilistic inference |
| Tropical $(\min, +)$ | min over branches | **argmin / minimisation** — optimisation |
| Tropical $(\max, +)$ | max over branches | argmax / maximum-weight admissible config |
| Boolean $(\vee, \wedge)$ | existence | feasibility / SAT-style |

The same network that counts admissible configurations under the standard semiring returns the cheapest admissible configuration under (min, +) — without changing the admissibility structure, only the algebra it is evaluated over.

### Worked example — [`../examples/10-tropical-optimisation/`](../examples/10-tropical-optimisation/)

`hpc_assignment_min_makespan.py` builds the skew weight matrix of a 5-job 5-machine bipartite assignment problem and calls `pfaffian(M, semiring=TropicalMinPlusSemiring)`. The result equals the minimum-cost assignment from brute-force enumeration over all 5! = 120 admissible matchings.

### Shipped (v0.2.0a1 through v0.2.0a12)

- **Semiring abstraction** (v0.2.0a1): `holant_tools.semiring.Semiring`, `StandardSemiring`, `TropicalMinPlusSemiring`.
- **Polymorphic Pfaffian kernel** (v0.2.0a1, a3, a4): `pfaffian(M, semiring=...)` polymorphic dispatch. Standard path: v0.1.x Parlett–Reid skew-LDLT (unchanged). Tropical path: Hungarian for bipartite (O(n³), v0.2.0a3) → Edmonds via NetworkX for non-bipartite (O(n³), v0.2.0a4, optional dep) → enumeration fallback. The polynomial-time tropical Pfaffian for every input.
- **Polymorphic multilinear evaluator** (v0.2.0a5): `holant_sum_of_pfaffians`, `holant_genus_g`, `holant_planar` polymorphic over semiring.
- **Tropical matchgate rank** (v0.2.0a7): `tropical_matchgate_rank(values)` for finite-valued concave-piecewise-linear sequences. Completes the four-coordinate apparatus for the weighted-signature case (modulo the field-extension distance coordinate, which has no clean tropical analogue).
- **Weighted scheduling compiler + end-to-end pipeline** (v0.2.0a6, a8, a9): `compile_to_holant_time_slot_weighted`, `min_cost_schedule`, `tropical_instance_coordinates`. Per-edge restrictions (allowed_machines, time_windows, forbidden_edges).
- **Domain modules** (v0.2.0a10, a11, a12): `network_flow` (transportation, supply-demand), `rostering` (workforce with certifications), `mdm` (entity resolution with cardinality caps).

### Honestly out of scope

- General-purpose competitive optimisation infrastructure (CP-SAT, Gurobi, CPLEX). The framework's value is **diagnostic** — identify encodings whose bounded structure unlocks exact polynomial-time evaluation; hand back to the standard solvers when bounded structure isn't available.
- Stochastic / approximate / Monte-Carlo optimisation. The Holant tropical evaluator is *exact*; randomised heuristics are an orthogonal class of techniques.

### Methodological note

The "category limit" framing this project once asserted — *"Holant counts and sums, does not minimise"* — was rhetorical, not real. The framework characterises the admissible set; the operation it performs over that set is a *semiring choice* whose bounded-coordinate condition gives polynomial-time exact answers when applicable. Counting and optimisation are sibling operations on the same structural object, not separate frameworks.

### References

- Pachter & Sturmfels (2004), *Tropical geometry of statistical models.* PNAS **101** (46) 16132–16137.
- Maclagan & Sturmfels (2015), *Introduction to Tropical Geometry.* AMS Graduate Studies in Mathematics, vol. 161.
- Kuhn (1955) / Munkres (1957), the Hungarian algorithm — the polynomial-time tropical Pfaffian for bipartite assignment, recognisable as such in hindsight.

---

## 11. v0.4 capabilities: scale, structure-classification, pinning, non-symmetric rank

The v0.4 line extended the framework along four practical axes — each removes a previous "deferred / future work" line from this document.

### 11.1 Klein arc: fast exact-integer Pfaffian for planar and bounded-genus graphs (v0.4.0a13–a17)

`exact_planar_pfaffian(K)` ships an exact Pfaffian primitive: dense Parlett–Reid elimination modulo each of several primes, in int64, plus Chinese Remainder Theorem reconstruction. It does not use sparse matrices, a separator or a Schur-complement reduction; each prime costs $O(n^3)$, and the number of primes is chosen from a bound on the result. The separator and Schur-complement reduction of Klein 2007, with scipy sparse LU, are in the separate float64 routine `fast_planar_pfaffian_sparse`, whose rounded result is reliable while it fits in 53 binary places. The exact routine's speed comes from machine integers in place of exact rationals, not from sparsity. `holant_planar(K)` and `holant_genus_g(matrices, g)` auto-route integer matrices of size $n \geq 16$ through this path (`fast=True` is the default; passable as `fast=False` for the legacy sympy Parlett–Reid). The 8×8 toroidal dimer count moves from sub-second-but-painful to genuinely instantaneous; the 24×24 planar grid is feasible where the sympy path is impractical.

**Application impact:** statistical mechanics on real bounded-genus lattices is exactly where size matters. The headline statistical-mechanics example (§4 above) now scales meaningfully. Worked example: [`examples/18-fast-planar-pfaffian/`](../examples/18-fast-planar-pfaffian/) (raw primitive) and [`examples/19-transparent-fast-holant/`](../examples/19-transparent-fast-holant/) (transparent integration).

### 11.2 Basis-aware matchgate rank + Form 1/2/3 decomposition (v0.4.0a4, v0.4.0a11)

`basis_aware_matchgate_rank(sigma, max_rank=2)` decides matchgate-realisability on *any* basis $\beta \in \mathcal{M}$ (not just standard), and for rank 2 returns the explicit parity-split decomposition: $\sigma = \sigma_1 + \sigma_2$ with each $\sigma_i$ matchgate on a common basis. The accompanying theorem (basis-aware rank is always in $\{0, 1, 2\}$ for symmetric signatures) collapses a previously open structural question into a closed-form classification.

`matchgate_form_decomposition(sigma)` closes the v0.1.5 deferred gap by extracting the explicit (root, polynomial-in-$k$) atoms from the Hankel minimal recurrence — Cai–Lu Form 1 / Form 2 / Form 3 classification per component, plus an aggregate `overall_form` label and a reconstruction check.

**Application impact:** for tractable-CSP design (§7) and for theoretical analysis of CSP families, these are the explicit handles users need to ask "what kind of matchgate is this?" rather than just "is it any matchgate?"

### 11.3 Identity-basis chart for Holant^c with pinning (v0.4.0a7)

`srp_solve_holant_c_multi_chart(F, modulus=...)` now searches three charts of $\mathcal{M}$ — primary, secondary, and identity. The identity chart is the basis on which $\delta_0$ and $\delta_1$ are simultaneously realisable, which is exactly the Holant^c (free-pinning) requirement. Previously the implementation searched only primary + secondary and would return `feasible == False` for any non-trivial $F$ in Holant^c. Now `F = \{EQ_2\}` and other identity-realisable families correctly return feasible. Worked example: [`examples/17-pinning-and-identity-chart/`](../examples/17-pinning-and-identity-chart/).

**Application impact:** weighted model counting (§2) and #SAT preprocessing (§1) commonly require pinning literals as part of the reduction. With the identity chart, those reductions stay within the holant-tools decision procedure end-to-end rather than falling out at the pinning step.

### 11.4 Non-symmetric matchgate rank via Hankel-tensor flattenings (v0.4.0a12)

`nonsymmetric_matchgate_rank(sig)` computes a lower bound on the matchgate rank of an arbitrary non-symmetric signature by enumerating bipartitions $A \mid [n] \setminus A$ of wire positions and flattening to matrices $M_A$; the bound is $r \geq \lceil \log_2(\max_A \mathrm{rank}(M_A)) \rceil$ via Bravyi's 2008 fermionic-Gaussian-state bond-dimension result. Exact non-symmetric rank requires a search over fermionic-Gaussian-state representations and remains deferred; the flattening bound is the cheap, mechanical, decision-quality lower bound.

**Application impact:** matchgate quantum circuits (§3) operate natively on non-symmetric arity-$n$ signatures (one per gate). For symmetric signatures, `matchgate_rank` gives the exact rank via Hankel; for non-symmetric, this is the first quantitative handle in the public API.

---

## Structured-pattern matched detection — "information filtering" (v0.4)

A re-pointing of the planar-Pfaffian kernel from *counting* to *detection*.
`MatchgateFamilyDetector` (`holant_tools.detection`) is a **generalised matched
filter**: a polynomial-time detector for *"does this noisy observation contain
**some member** of a structured signal family?"* The family is the perfect
matchings of a planar graph; a matched edge carries a known pulse amplitude, so
each member is a template, and the Bayes-optimal "is some member present?"
statistic is the log-evidence `log Z(x) = log Σ_m exp(β⟨x, t_m⟩)` — a weighted
planar perfect-matching sum `= |Pf|`, one Pfaffian. A classical matched-filter
**bank** would need one filter per (exponentially many) member.

### Worked examples — [`../examples/20-structured-detection/`](../examples/20-structured-detection/)

- `planar_array_detection.py` — a faint signal of known
  structured shape but unknown member on a planar sensor array (utility / seismic
  / antenna lattice). The family detector beats both a single-template matched
  filter and a shape-blind energy detector (detection AUC ≈ 0.68 → 0.87 across
  SNR, vs ≈ 0.58–0.67 for the alternatives).
- `free_fermion_detection.py` — detecting / certifying free-fermion / dimer
  (matchgate) structure in measurement data via the Pfaffian log-evidence.

### Shipped now

`MatchgateFamilyDetector(vertices, edges, rotation_system, amplitudes, beta)` and
`.on_grid(R, C, ...)`; `.score` (numeric log-domain Pfaffian), `.score_exact`
(symbolic), `.score_by_enumeration` (reference), `.template`, `.perfect_matchings`.

### When it wins (and when it doesn't)

Wins only when **all** hold: the target is *some member* of an exponentially-large
family (not one fixed waveform); members are *distinguishable* (e.g. signed /
coded amplitudes — for overlapping members a single filter already suffices); and
the family is **planar-matching structured**, or holographically reducible to it
— which you **decide** in polynomial time with `srp_solve_multi_chart` /
`hardness_candidate`.

### Honestly out of scope

A single fixed template (use a classical matched filter); small families (use a
filter bank); non-planar / dense families (use a junction tree for bounded
treewidth, or an approximate method); and any family the SRP solver reports as
*not* matchgate-reachable. The edge is purely the polynomial-time sum over an
*exponentially large* structured family.

---

## Citation

If you use `holant-tools` in a paper, presentation, or product, please cite:

> *Edward Chalk (sapientronic.ai), holant-tools: decision procedures for matchgate-Holant tractability and the structural-fingerprint coordinates. v0.6.1 (2026). https://github.com/pcoz/holant-tools, https://pypi.org/project/holant-tools/*

and the primary sources whose algorithms the tool implements:

> J.-Y. Cai, P. Lu. *Holographic Algorithms: From Art to Science.* J. Comput. Syst. Sci. 77 (1) (2011) 41–61.

> L. G. Valiant. *Holographic Algorithms.* SIAM J. Comput. 37 (5) (2008) 1565–1594.

> A. Galluccio, M. Loebl. *On the theory of Pfaffian orientations.* J. Algebraic Combin. 9 (1999) 241–268.
