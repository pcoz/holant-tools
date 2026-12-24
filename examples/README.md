# Examples

Worked examples for `holant-tools`, organised by application area. Each subfolder is a self-contained walkthrough with its own README, runnable scripts, and / or signature JSON files.

## Quick reference

| # | Subfolder | Topic | Best read after |
|---|---|---|---|
| 1 | [`01-counting-csps/`](01-counting-csps/) | Counting CSPs (#_7 Pl-Rtw-Mon-3CNF, vertex cover, NAE-SAT) | top-level [README.md](../README.md) |
| 2 | [`02-hardness-screening/`](02-hardness-screening/) | Hardness-candidate screening across multiple fields | §1 |
| 3 | [`03-perfect-matchings/`](03-perfect-matchings/) | FKT theorem (planar) + Galluccio–Loebl Holant evaluator (genus-1) | §1 |
| 4 | [`04-matchgate-quantum-circuits/`](04-matchgate-quantum-circuits/) | Matchgate quantum gates, free-fermion simulator, Pauli-string observables, X-X correlator | §1, §3 |
| 5 | [`05-portfolio-routing/`](05-portfolio-routing/) | Routing layer pattern: try matchgate route first, fall back | §1, §2 |
| 6 | [`06-scheduling-assignment-counting/`](06-scheduling-assignment-counting/) | Bipartite assignment counting via FKT — the matchgate corner for scheduling | §1, §3 |
| 7 | [`07-structural-fingerprint/`](07-structural-fingerprint/) | The v0.1.5 four-coordinate apparatus: matchgate rank, sum-of-Pfaffians, field-extension distance, sub-signature coverage | §1, §6 |
| 8 | [`08-scheduling-adapter/`](08-scheduling-adapter/) | `SchedulingInstance` → Holant configuration → instance-level coordinates | §6, §7 |
| 9 | [`09-swf-parser/`](09-swf-parser/) | Parallel Workloads Archive scan: empirical results on KTH-SP2 + HPC2N; the 28-orders-of-magnitude time-slot win | §6, §7, §8 |
| 10 | [`10-tropical-optimisation/`](10-tropical-optimisation/) | Tropical (min, +) Holant kernel: polymorphic Pfaffian, Hungarian dispatch, end-to-end PWA → minimum-cost schedule (v0.2 line) | §8, §9 |
| 11 | [`11-network-flow/`](11-network-flow/) | Transportation problem domain module: factory → warehouse with cost matrix and capacities (v0.2.0a10) | §10 |
| 12 | [`12-rostering/`](12-rostering/) | Weekly nurse roster with certifications, preferences, unavailability (v0.2.0a11) | §10, §11 |
| 13 | [`13-mdm/`](13-mdm/) | Master Data Management entity-resolution / dedup with regulatory cardinality (v0.2.0a12) | §10, §11 |
| 14 | [`14-cpsat-rewrite/`](14-cpsat-rewrite/) | CP-SAT model rewrite: extract → diagnose → rewrite → solve, with explicit "we can / cannot help" signal (v0.4.0a0) | (any) |
| 15 | [`15-toroidal-dimer-counting/`](15-toroidal-dimer-counting/) | Perfect matchings on a torus and on a surface with two handles: the 4×4 toroidal grid (272) and the Petersen graph (6) | §3 |
| 16 | [`16-all-different-timetable/`](16-all-different-timetable/) | `ALL_DIFFERENT` CP-SAT rewrite on a timetable with per-lecturer offsets | §14 |
| 17 | [`17-pinning-and-identity-chart/`](17-pinning-and-identity-chart/) | Holant^c (free pinning) and the identity-basis chart | §1 |
| 18 | [`18-fast-planar-pfaffian/`](18-fast-planar-pfaffian/) | The two fast Pfaffian routines called directly, with a benchmark from 4×4 to 24×24 grids | §3 |
| 19 | [`19-transparent-fast-holant/`](19-transparent-fast-holant/) | `holant_planar` and `holant_genus_g` taking the fast exact path by themselves | §18 |
| 20 | [`20-structured-detection/`](20-structured-detection/) | `MatchgateFamilyDetector`: finding a member of a structured signal family | (any) |
| 21 | [`21-pair-networks/`](21-pair-networks/) | **New in 0.8.0.** Networks of two-valued places joined in pairs (Ising-type): `pair_network_route`, `pair_network_total`, `pair_network_sum_distribution` | §3 |
| 22 | [`22-weighted-matchings/`](22-weighted-matchings/) | **New in 0.8.0.** Domino tilings counted plainly and with weights: `find_perfect_matching`, `weights=`, `positive=`, a network in two pieces, the refusal of a drawing that is not flat | §3 |
| 23 | [`23-surfaces-one-matrix-at-a-time/`](23-surfaces-one-matrix-at-a-time/) | **New in 0.8.0.** A board joined round: `iter_kasteleyn_orient_genus_g` with `holant_genus_g`, weights on a surface, `dual_cocycles` | §15, §22 |
| 24 | [`24-sum-along-the-short-side/`](24-sum-along-the-short-side/) | The exact sum along the short side of a narrow network of two-valued places, with weights on every place: `pair_network_short_side_total`, `pair_network_short_side_sum_distribution` | §21 |
| 25 | [`25-a-weak-signal-that-persists/`](25-a-weak-signal-that-persists/) | A weak signal found in noisy readings, for one sensor and a row of six: the chance of a fault at each reading and a detection score, beside rules of thumb: `pair_network_short_side_place_chances`, `pair_network_short_side_total_ratio` | §24 |

## Reading order

If you have 5 minutes: just run the 30-second example in the top-level [README.md](../README.md) — that's Cai–Lu §5.1 in five lines.

If you have 30 minutes: walk through `01-counting-csps/` first (the canonical Cai–Lu §§5.1, 5.2, 6.1 examples) to see what the tool decides on the canonical literature instances. Then `02-hardness-screening/` to see the hardness-candidate framing.

If you have an hour: continue with `03-perfect-matchings/` (FKT + Galluccio–Loebl in code) to see the Pfaffian-based evaluation step that follows a successful SRP decision. Then `05-portfolio-routing/` to see how everything composes into a routing layer.

If you care about **scheduling specifically**: walk the **06 → 07 → 08 → 09** thread. Example 06 establishes the matchgate corner for bipartite assignment (capacity 1, planar). Example 07 introduces the four structural-fingerprint coordinates that quantify deviation from that corner. Example 08 lifts those coordinates to instance level via a `SchedulingInstance` adapter. Example 09 applies the apparatus to **real Parallel Workloads Archive traces** (KTH-SP2, HPC2N) and demonstrates the v0.1.9 time-slot encoding's 28-orders-of-magnitude reduction in evaluation cost. This thread is the headline empirical content of the package.

If you care about **quantum simulation**: example 04 covers the free-fermion / matchgate quantum-circuit simulator with full Pauli-string observables and a Trotterised transverse-field Ising chain X-X correlator demo at n = 20 qubits.

If you care about **optimisation** (not just counting): walk the **10 → 11 → 12 → 13** thread. Example 10 covers the tropical (min, +) Holant kernel and the end-to-end `min_cost_schedule` pipeline (HPC scheduling). Example 11 re-exposes the same kernel as `min_cost_flow` (transportation, supply-demand). Example 12 adds workforce-rostering vocabulary (`min_cost_roster`). Example 13 covers MDM entity resolution with regulatory cardinality caps (`min_cost_dedup`). The four domain APIs share the same Hungarian / Edmonds kernel; the v0.2 line is the optimisation arc.

If you care about **exact counts of matchings and totals of pairwise models**: walk the **03 → 22 → 15 → 23 → 21 → 24 → 25** thread. Example 03 gives the theory in code. Example 22 counts the tilings of a flat board, plainly and with weights. Examples 15 and 23 take the count to surfaces with handles. Example 21 builds the matching network for you from a network of two-valued places joined in pairs and returns its exact total and the distribution of a sum. Example 24 takes the case example 21 refuses, weights on every place of a narrow network, by an exact sum along the short side. Example 25 uses the same sum to find a weak signal in noisy readings.

If you have specific applied interests: jump to the relevant section of [holant-tools-applications.md](../docs/holant-tools-applications.md):

- counting CSPs / #SAT preprocessing → §1
- weighted model counting → §2
- matchgate quantum circuits → §3
- statistical mechanics → §4
- perfect-matching counts → §5
- combinatorial enumeration → §6
- tractable CSP design → §7
- algorithm portfolios → §8
- scheduling and the structural-fingerprint coordinates → §9 *(v0.1.9 addition)*
- tropical optimisation: argmin via semiring choice → §10 *(v0.2 line)*

## v0.3 and v0.4 lines — example coverage

- **Example 14** (`examples/14-cpsat-rewrite/`) demonstrates the v0.4.0a0 headline workflow: `rewrite_cpsat_model` on a CP-SAT model with rank-explosive `AT_MOST_K` constraints, including the explicit `helped: bool` signal for the "we can / cannot help" dispatch.
- **Example 15** (`examples/15-toroidal-dimer-counting/`) showcases the v0.4.0a3 + v0.4.0a5 full genus-g Kasteleyn / Galluccio–Loebl pipeline on dimer counting (statistical-mechanics perfect-matching counting): the 4×4 toroidal grid (g=1, 272 tilings) and the Petersen graph on Σ_2 (g=2, 6 matchings). Common-domain anchor for the genus-g machinery.
- **Example 16** (`examples/16-all-different-timetable/`) showcases the v0.4.0a6 + v0.4.0a9 `ALL_DIFFERENT` CP-SAT rewriter on a timetable assignment with per-lecturer offsets (`AddAllDifferent([slot[i] + offset[i]])` — single-variable affine expressions). Common-domain anchor for the model-level rewrite.
- **Example 17** (`examples/17-pinning-and-identity-chart/`) showcases the v0.4.0a7 identity-basis chart on Holant^c (free-pinning Holant). Demonstrates the behavioral consequence: Holant^c with F = {EQ_2} flips from "infeasible in primary + secondary" to "feasible at identity" — the positive sub-family for identity-realisable F.
- **Example 18** (`examples/18-fast-planar-pfaffian/`) showcases the `fast_planar_pfaffian_sparse` (v0.4.0a15) and `exact_planar_pfaffian` (v0.4.0a16) primitives directly — the underlying fast-Pfaffian routines. Benchmark table across 4×4 through 24×24 grids; precision-scope contract documented.
- **Example 19** (`examples/19-transparent-fast-holant/`) showcases the v0.4.0a17 transparent integration: `holant_planar(K)` and `holant_genus_g(matrices, g)` now auto-route to the fast exact-integer Pfaffian for integer Kasteleyn matrices of size ≥ 16. Same existing API, 7-19× faster, exact integer output — no code changes downstream.
- **Example 21** (`examples/21-pair-networks/`) shows the three calls for a network of two-valued places joined in pairs (an Ising-type model): `pair_network_route` to learn which route applies and at what cost, `pair_network_total` for the exact total with and without weights on the places of one face, and `pair_network_sum_distribution` for the exact distribution of how many places are 1. Every figure on a 3 by 5 map is checked against a listing of all 32,768 patterns; a 10 by 10 map, with 2^100 patterns, is totalled by one Pfaffian.
- **Example 22** (`examples/22-weighted-matchings/`) shows the calls for perfect matchings that came with 0.8.0, on the tilings of a 4 by 6 board by dominoes: `find_perfect_matching` for one tiling, `kasteleyn_orient` for the count (281), `weights=` for a weighted total, `positive=False` for the count up to sign, two boards given as one network, and the `ValueError` for a drawing that needs a handle. Every figure is checked against a listing of all the tilings.
- **Example 23** (`examples/23-surfaces-one-matrix-at-a-time/`) counts the tilings of a board joined round (a torus) with `iter_kasteleyn_orient_genus_g`, which gives `holant_genus_g` the 4^g matrices one at a time, plainly (272) and with weights, and shows `symplectic_basis` with `dual_cocycles`. It ends with boards of 8 by 8 and 12 by 12.
- **Example 24** (`examples/24-sum-along-the-short-side/`) shows `pair_network_short_side_total` and `pair_network_short_side_sum_distribution` on the 3 by 5 map of example 21 with odds on every site: the exact total and the exact distribution of how many sites are down, each checked against a listing of all 32,768 patterns. It then totals the map joined round, which has no flat drawing, and a 6 by 200 map, and ends with the refusal of a 30 by 30 map, whose table would have 2^31 entries.
- **Example 25** (`examples/25-a-weak-signal-that-persists/`) shows `pair_network_short_side_place_chances` and `pair_network_short_side_total_ratio` on 600 noisy readings with a small constant excess from reading 300 on: the chance of a fault at each reading, and the reading at which the detection score passes 100 to 1, beside three rules of thumb, on one series and on twenty. It ends with a row of six sensors, 200 readings each, and says at which sensors the fault is and from when. Every modelling choice is stated.
- **Example 02** (`examples/02-hardness-screening/`) shows the two fields a `HardnessReport` gained in 0.8.0, `realizable_over_q_bar` and `finite_fields_only`, on a family that is realisable modulo 7 only.
- The remaining v0.3 capabilities (multi-chart M coverage, Holant^c variant on the 2-chart cover, non-symmetric arity ≥ 5, planar Pfaffian API, encoding-selection diagnostic, abstract pattern-rewriting transformer) do not yet have dedicated example directories. They are usable directly via the Python API:

```python
# Encoding-selection diagnostic (the headline v0.3 practical capability)
from holant_tools import (
    ConstraintSpec, diagnose_constraints, rewrite_constraints,
    AT_MOST_K, EXACT_1,
)
constraints = [
    ConstraintSpec(kind=AT_MOST_K, arity=50, k=25, name="capacity"),
    ConstraintSpec(kind=EXACT_1, arity=10, name="assignment"),
]
diag = diagnose_constraints(constraints)
print(diag.recommended_encoding)   # 'time_slot'
print(diag.reasoning)
rewrite = rewrite_constraints(constraints)
print(rewrite.rewrite_summary)     # input/output counts + aux booleans
```

```python
# Holant^c SRP
from holant_tools import srp_solve_holant_c_multi_chart, Signature
sigs = [Signature(values=(1, 0, 1), name="EQ_2")]
r = srp_solve_holant_c_multi_chart(sigs, modulus=7)
print(r.feasible, r.notes)  # False; correctly identifies infeasibility under Holant^c
```

```python
# Multi-chart SRP
from holant_tools import srp_solve_multi_chart, Signature
sigs = [Signature(values=(1, 0, 1), name="EQ_2"), Signature(values=(0, 1, 1, 1), name="OR_3")]
r = srp_solve_multi_chart(sigs, modulus=7)
print(r.feasible, r.notes)
```

Worked example directories for the remaining v0.3 features are tracked as a future deliverable.

## JSON input format

For signatures-from-file examples, the JSON schema is:

```json
[
  {"values": [1, 0, 1],    "kind": "recognizer", "name": "EQ_2"},
  {"values": [0, 1, 1, 1], "kind": "generator",  "name": "OR_3"}
]
```

- `values`: signature entries by Hamming weight, length = arity + 1.
- `kind`: `"recognizer"` (input matchgate) or `"generator"` (output matchgate).
- `name`: optional display string.

This format covers symmetric signatures. Non-symmetric signatures (2^n-valued by bit-string) are best constructed via the Python API; see `04-matchgate-quantum-circuits/` for example.

## Related documents

- **[../README.md](../README.md)** — landing page, 30-second example, install, scope.
- **[../docs/programmers-guide.md](../docs/programmers-guide.md)** — programmer-perspective guide: when to reach for the library, what calls to make for what kinds of problems, how to tell when it can't help.
- **[../docs/insights-and-techniques.md](../docs/insights-and-techniques.md)** — catalogue of original mathematical insights and techniques (definitions, theorems, derivations). Useful for citing this work.
- **[../docs/holant-tools-theory.md](../docs/holant-tools-theory.md)** — the mathematics behind the decision procedure.
- **[../docs/holant-tools-applications.md](../docs/holant-tools-applications.md)** — where Holant problems appear in practice (CS, quantum computing, statistical mechanics, combinatorics).
- **[../CHANGELOG.md](../CHANGELOG.md)** — release notes and known limitations.
