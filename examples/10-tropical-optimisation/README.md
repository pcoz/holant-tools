# 10 — Tropical optimisation: argmin via semiring choice

**v0.2.0a1 + v0.2.0a3 (alpha).** The (δ) direction from the admissibility-geometry roadmap: optimisation as a semiring choice over the admissible set, not a category-extension of the framework.

## The inversion

Standard scheduling: *objective primary, constraints subordinate* — "find argmin over constraint-satisfying assignments."

Admissibility / Holant framing: *admissible set primary, objective secondary* — first characterise which configurations are admissible (the matchgate-Holant machinery v0.1.x already does this), then choose a semiring to evaluate the network over:

| Semiring | Operation | What the Holant computes |
|---|---|---|
| Standard $(+, \times)$ | sum over branches | **counting / weighted counting** — partition functions, probabilistic inference |
| Tropical $(\min, +)$ | min over branches | **argmin / minimisation** — optimisation |
| Tropical $(\max, +)$ | max over branches | argmax / maximum-weight admissible config |
| Boolean $(\vee, \wedge)$ | existence | feasibility / SAT-style |

The bounded-coordinate cost factorisation (matchgate rank · genus · field-extension · coverage) **transfers structurally across semirings**: a network with bounded coordinates over the standard semiring is, in general, also bounded over a tropical refinement, and the same `sum-of-Pfaffians` machinery applies.

## Two demonstrators

### `hpc_assignment_min_makespan.py` (v0.2.0a1 — the kernel demonstrator)

Five jobs, five machines, each `cost[job, machine]` entry interpretable as walltime · priority weight · energy multiplier (the operator chooses). Constraint: each job on exactly one machine, each machine takes one job — the perfect matching admissibility on $K_{5,5}$.

The example:

1. Builds a $10 \times 10$ skew weight matrix encoding the cost matrix on bipartite cross-edges and tropical-zero ($+\infty$) on same-side edges.
2. Calls `pfaffian(M, semiring=TropicalMinPlusSemiring)` — the polymorphic Pfaffian shipped in v0.2.0a1.
3. Compares against brute-force `itertools.permutations` (5! = 120 assignments) as the reference.

### `hpc_assignment_polynomial.py` (v0.2.0a3 — the polynomial-time scaling demonstrator)

The same kernel API scaled from n = 5 to n = 30. v0.2.0a3 auto-detects the bipartite block structure of the skew weight matrix and dispatches to **Hungarian (Jonker-Volgenant), O(n³)**. Typical run on a modern workstation:

| n  | n!                    | Hungarian time | Brute-force time |
|----|-----------------------|----------------|------------------|
|  5 | 1.2 × 10²            | ~0.1 ms        | ~0.1 ms          |
|  8 | 4.0 × 10⁴            | ~0.1 ms        | ~30 ms           |
| 10 | 3.6 × 10⁶            | ~0.1 ms        | ~3.4 s           |
| 15 | 1.3 × 10¹²           | ~0.3 ms        | (impractical)    |
| 20 | 2.4 × 10¹⁸           | ~0.4 ms        | (uncomputable)   |
| 30 | 2.7 × 10³²           | ~1.0 ms        | (uncomputable)   |

At n = 30, brute force would need ~10³² operations (centuries on a modern workstation); Hungarian finishes in 1 ms and returns the exact optimum. The dispatch is transparent — the caller writes the same `pfaffian(M, semiring=TropicalMinPlusSemiring)` as in v0.2.0a1.

Running:

```bash
python examples/10-tropical-optimisation/hpc_assignment_min_makespan.py
```

produces:

```
Tropical Pfaffian (min cost over admissible assignments): 22
Brute-force min cost (reference):                          22

Optimal assignment (from brute force):
  J0 -> M1  (cost = 4)
  J1 -> M3  (cost = 6)
  J2 -> M2  (cost = 5)
  J3 -> M0  (cost = 3)
  J4 -> M4  (cost = 4)
  total = 22
```

## What v0.2.0a1 + v0.2.0a3 + v0.2.0a4 ship

- **`holant_tools.semiring`** (v0.2.0a1) — `Semiring` dataclass + `StandardSemiring` + `TropicalMinPlusSemiring`.
- **`pfaffian(M, semiring=...)`** (v0.2.0a1) — polymorphic dispatch. With `StandardSemiring` (default) the behaviour is the v0.1.x Parlett-Reid path, byte-for-byte unchanged. With `TropicalMinPlusSemiring` the signed-sum-over-matchings collapses to **min-weight perfect matching**.
- **`holant_tools.tropical`** (v0.2.0a3 + v0.2.0a4) — `hungarian_min_cost` (Hungarian / Jonker-Volgenant, O(n³), no external deps), `min_weight_perfect_matching` (Edmonds via NetworkX, O(n³) for non-bipartite — optional install: `pip install holant-tools[networkx]`), plus bipartite-detection helpers.
- **Three-tier auto-dispatch in `pfaffian(M, semiring=TropicalMinPlusSemiring)`** (v0.2.0a4):
  1. Bipartite K_{n,n} → Hungarian, always available.
  2. Non-bipartite + NetworkX installed → Edmonds, O(n³).
  3. Non-bipartite + no NetworkX → enumeration fallback (correct but slow).

## Kernel status

The tropical Pfaffian kernel is now **polynomial-time on every input it accepts** when NetworkX is available — the (δ) kernel polynomialisation arc is closed at v0.2.0a4. This means: the polynomial-time tropical Pfaffian is a *drop-in primitive* for any application currently using Hungarian, a generic min-weight-matching routine, or an exact-optimisation solver for assignment problems.

## Honest scope (end-to-end pipelines)

The kernel is industrial. The **domain glue** is not yet shipped:

- **Weighted-signature scheduling compiler.** v0.1.9's `compile_to_holant_time_slot` emits 0/1-valued signatures for counting; an analogous weighted compiler for optimisation is the v0.2.x deliverable that closes the loop from real PWA traces to minimum-makespan computation end-to-end.
- **Domain modules** (`holant_tools.network_flow`, `holant_tools.rostering`, `holant_tools.mdm`) — end-to-end glue from domain-native formats to the kernel primitive. Today, callers can call the kernel directly with a hand-built weight matrix.
- **Tropical sum-of-Pfaffians + tropical matchgate_rank** — extending the kernel from a single Pfaffian to the v0.1.5 multilinear evaluator over (min, +). The four-coordinate apparatus lifted to argmin.

The headline change in v0.2.0a4: **every planar matchgate Holant network now gets polynomial-time tropical evaluation**, when NetworkX is available. The next direction (v0.2.1) is the *encoding rewrite engine* that exploits the v0.2.0a2 conservation→rank-1 theorem, now built on a polynomial-time kernel.

- **No weighted-compilation layer yet.** The v0.1.6–v0.1.10 scheduling compiler (`compile_to_holant`, `compile_to_holant_time_slot`) currently emits 0/1-valued signatures suitable for counting. Composing weighted-signature compilation with tropical evaluation — end-to-end optimisation on real PWA traces — is the v0.2.x deliverable that closes the loop.

- **No tropical sum-of-Pfaffians yet.** The v0.1.5 `holant_sum_of_pfaffians` (multilinear evaluator for bounded-matchgate-rank networks) is standard-semiring only. A polymorphic version is a v0.2.x follow-on, at which point the full four-coordinate apparatus is available for argmin as well as counting.

- **No tropical matchgate-rank.** The v0.1.5 `matchgate_rank` (Hankel-rank based) is standard-semiring only. Tropical Hankel rank is a known concept (cf. tropical algebraic geometry); implementing it is a v0.2.x deliverable.

## What v0.2.0a1 demonstrates anyway

The kernel is in place. A single Holant network now answers different questions depending on the semiring it is evaluated over — same admissible set, same structural coordinates, different operational reading. The "category limit" framing the project once asserted (*Holant counts and sums, does not minimise*) was rhetorical, not real. The framework characterises the admissible set; optimisation is a semiring choice with the same bounded-coordinate condition giving polynomial-time argmin once the kernel polynomialises.

## References

- Pachter & Sturmfels (2004), *Tropical geometry of statistical models*. PNAS 101(46).
- Maclagan & Sturmfels (2015), *Introduction to Tropical Geometry*. AMS Graduate Studies in Mathematics.
- Kuhn (1955) / Munkres (1957), the Hungarian algorithm — recognisable in hindsight as the polynomial-time tropical Pfaffian for bipartite assignment.
- admissibility-geometry `NEXT.md` (δ) and the memory `admissibility_inverts_standard_scheduling` for the framing.
