# 10 — Tropical optimisation: argmin via semiring choice

**v0.2.0a1 (alpha).** The (δ) direction from the admissibility-geometry roadmap: optimisation as a semiring choice over the admissible set, not a category-extension of the framework.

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

## The example: `hpc_assignment_min_makespan.py`

Five jobs, five machines, each `cost[job, machine]` entry interpretable as walltime · priority weight · energy multiplier (the operator chooses). Constraint: each job on exactly one machine, each machine takes one job — the perfect matching admissibility on $K_{5,5}$.

The example:

1. Builds a $10 \times 10$ skew weight matrix encoding the cost matrix on bipartite cross-edges and tropical-zero ($+\infty$) on same-side edges.
2. Calls `pfaffian(M, semiring=TropicalMinPlusSemiring)` — the polymorphic Pfaffian shipped in v0.2.0a1.
3. Compares against brute-force `itertools.permutations` (5! = 120 assignments) as the reference.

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

## What v0.2.0a1 ships

- **`holant_tools.semiring`** — `Semiring` dataclass + `StandardSemiring` + `TropicalMinPlusSemiring`.
- **`pfaffian(M, semiring=...)`** — polymorphic dispatch. With `StandardSemiring` (default) the behaviour is the v0.1.x Parlett-Reid path, byte-for-byte unchanged. With `TropicalMinPlusSemiring` the signed-sum-over-matchings collapses (no additive inverse → no signs) to **min-weight perfect matching**, computed via recursive enumeration over matchings.

## Honest scope

- **Smoke implementation, not yet polynomial-time.** v0.2.0a1's tropical Pfaffian enumerates matchings in $O((n-1)!!)$. Good for $n \leq 8$ish (the example's $n = 5$ → 5! = 120 matchings is trivially fast). The polynomial-time tropical Pfaffian — equivalent to the Hungarian algorithm for bipartite assignment, and to the tropical-Plücker / tropical-Grassmannian construction more generally — is the v0.2.x kernel deliverable.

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
