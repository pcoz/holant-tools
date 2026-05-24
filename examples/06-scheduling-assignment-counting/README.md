# Scheduling: bipartite assignment counting

A concrete worked example of where `holant-tools` applies to **operations scheduling** — specifically, counting valid worker-task assignments when the compatibility graph is a planar bipartite graph. The FKT theorem reduces this counting problem to a Pfaffian — polynomial-time exact counting of all valid schedules.

This example establishes the **matchgate corner** for scheduling — the narrow base case (planar, capacity 1, exact perfect-matching) where the framework reduces to pure FKT. Examples [`07-structural-fingerprint/`](../07-structural-fingerprint/), [`08-scheduling-adapter/`](../08-scheduling-adapter/), and [`09-swf-parser/`](../09-swf-parser/) extend the route well *beyond* this corner via the structural-fingerprint apparatus (capacity > 1 via time-slot encoding, modular structure via field-extension distance, etc.). Read this example first to understand the base case; then the 07–09 thread for the extensions.

## Files

| File | What it shows |
|---|---|
| `bipartite_assignment_counting.py` | Four parts: (1) compute assignment count via FKT Pfaffian and verify against brute-force enumeration; (2) four-question test confirming the problem fits the *planar-matchgate corner*; (3) counter-example with non-planar compatibility ($K_{3,3}$); (4) capacity > 1 — outside the planar-matchgate corner *and* outside example 06's scope, but **now handled** by the v0.1.9 time-slot encoding (see example 07–09). |
| `divide_iterate_recompile.py` | Demonstrates a divide-and-conquer pattern for graphs that are *planar plus a few crossings*: cut at the non-planar bridge set, run FKT on each planar piece, recombine. Cost $O(b! \cdot n^{b+3})$ for bridge size $b$. |

## Running the demo

```bash
$ python examples/06-scheduling-assignment-counting/bipartite_assignment_counting.py

Part 1: counting valid worker-task assignments
Workers: ['W1', 'W2', 'W3']
Tasks:   ['T1', 'T2', 'T3']
Compatibility: W1↔{T1, T2}, W2↔{T2, T3}, W3↔{T1, T3}

Brute-force: 2 valid assignments.
FKT via Pfaffian: |Pf(M)| = 2.
Brute-force and |FKT| agree. Polynomial-time exact count verified.
```

## The four-question test (the *planar-matchgate-corner* version)

The original "is my scheduling problem in the matchgate corner?" check, as it stood in v0.1.0–4. Each "no" used to rule the problem out of the framework.

| # | Question | If "no" in v0.1.0–4 | What v0.1.5–10 does |
|---|---|---|---|
| 1 | Is the goal to **COUNT** valid schedules (not just find one, or optimise some objective)? | Use a standard solver (MILP, CP-SAT). | Still applies — the framework is for counting. Tropical Holant (v0.2+ roadmap) extends to optimisation via the $(\min, +)$ semiring. |
| 2 | Is the compatibility graph **planar** (or bounded-genus with $g = O(\log n)$)? | The FKT-style reduction does not apply. | **(Still applies.)** The genus coordinate ($4^g$ cost factor) handles bounded-genus; arbitrary topology remains out of reach. |
| 3 | Do the local constraints reduce to **matchgate signatures** — equality, OR, NAE, exact-k of {0,1}, … ? | Framework's algebra does not cover the constraint. | **The structural-fingerprint coordinates** (v0.1.5+) quantify *how far* an arbitrary constraint is from this. Matchgate rank, coverage. |
| 4 | Is the constraint "each position filled **exactly once**" — i.e., perfect matching / exact cover style, no slack? | Capacity > 1, scheduling slack, or many-to-many breaks the structure. | **Time-slot encoding** (v0.1.9) handles capacity > 1 by unfolding each capacity-$c$ machine into $c$ slots. Matchgate rank stays at 1. Precedence and exclusion compile too (v0.1.10). |

All four "yes" → the v0.1.0 planar-matchgate corner; pure FKT in $O(n^3)$.

One or more "no" but with *bounded coordinates* under some encoding → the v0.1.5–10 extended-route; cost factorisation $\prod r_v \cdot 4^g \cdot O(p^d) \cdot 2^{(1-c)V} \cdot \mathrm{poly}(n)$.

Coordinates all unbounded → out of reach; standard scheduling-OR toolchain remains the right place to look.

## When this is useful

- **Personnel-task pairing counts.** Counting how many distinct one-to-one rota assignments exist, given a planar compatibility graph.
- **Round-robin tournament 1-factorisations** with planar conflict graphs.
- **Domino / dimer-tiling style scheduling** on planar lattices (e.g., placing non-overlapping pairs on a planar board).
- **Sensitivity analysis** on small assignment problems — explore how the count changes as compatibility edges are added or removed.

For these niches at the planar-matchgate corner, `holant-tools` gives the count exactly and quickly via the bare FKT route. For the larger class of scheduling problems with **capacity constraints**, **precedence DAGs**, **exclusion pairs**, or **modular/cyclic structure**, the v0.1.5–10 extensions (structural-fingerprint coordinates, time-slot encoding, precedence/exclusion compilation) extend the route — see examples 07–09. For problems that require *optimisation* (not counting) or that fall outside the bounded-coordinate class, the standard scheduling-OR toolchain (MILP, CP-SAT) remains the right tool; `holant-tools` is a *diagnostic complement* to it, not a competitor.

## Efficiency vs other counting methods

For counting bipartite perfect matchings, the FKT Pfaffian route is **exponentially faster** than the next-best exact method — provided the planarity restriction holds:

| Method | Worst-case time | Exact? | Restriction | $n = 50$ | $n = 100$ |
|---|---|---|---|---|---|
| **FKT Pfaffian (matchgate route)** | **$O(n^3)$** | Yes | Planar bipartite only | $\sim 10^5$ ops | $\sim 10^6$ ops |
| Brute-force enumeration | $O(n!)$ | Yes | None | $3 \cdot 10^{64}$ — infeasible | — |
| Ryser's permanent formula | $O(n \cdot 2^n)$ | Yes | None | $5 \cdot 10^{16}$ — slow | $10^{32}$ — infeasible |
| Bellman-Held-Karp DP | $O(2^n \cdot n)$ | Yes | None | same as Ryser | — |
| JSV approximation (Jerrum-Sinclair-Vigoda 2004) | $O(n^7 / \varepsilon^2)$ | $(1 \pm \varepsilon)$ approx | None | $\sim 10^{12}$ | $\sim 10^{14}$ |

At $n = 50$, FKT is $\sim 10^{11}\times$ faster than Ryser. At $n = 100$, $\sim 10^{26}\times$ faster.

The **divide-iterate-recompile pattern** (next script) sits between these: $O(b! \cdot n^{b+3})$ where $b$ is the bridge-set size. It dominates Ryser whenever $b < n - \log_2 n$ — basically whenever the non-planarity is *sub-linear*. For a graph that's "planar plus a few crossings", $b = O(1)$ gives polynomial time.

### Important: this is for COUNTING, not finding or optimisation

- **Finding** one valid assignment on any bipartite graph: polynomial-time via Hopcroft-Karp ($O(E \sqrt{V})$). No exponential gap; FKT has no advantage.
- **Optimising** (max-weight, min-cost assignment) on any bipartite graph: polynomial via Hungarian / Kuhn-Munkres ($O(n^3)$). No exponential gap; FKT has no advantage.
- **The FKT exponential speedup is specifically for the #-counting problem.** Most operational scheduling is optimisation, not counting — the speedup applies to a narrower question than "scheduling" as a whole.

### Versus standard scheduling-OR (Hungarian, MILP, CP-SAT)

The two approaches **solve different problems**:

- Hungarian / MILP / CP-SAT: optimisation or feasibility on any bipartite graph.
- FKT / `holant-tools`: counting on planar bipartite (or bounded-genus matchgate) graphs.

They do not compete; they are complementary tools for adjacent questions. In a counting-oriented scheduling pipeline (sensitivity analysis, configuration-space sizing, statistical-mechanics-style partition functions), `holant-tools` gives the exponential speedup on the matchgate-tractable subset. For everything else, the standard scheduling-OR toolchain remains the right tool.

## Why "interfitting" is the right intuition

The phrase *"it can't fit more than it can fit"* describes exactly the perfect-matching constraint: every position assigned exactly once, no overlaps, no slack. The matchgate framework is purpose-built for these "exactly-satisfied, non-overlapping" constraints — equality on Boolean inputs, NAE on Boolean triples, exact-K predicates. When a scheduling problem's local constraints decompose this way *and* the compatibility graph is planar, the counting is in $\mathsf{NC}^2$ via the FKT Pfaffian.

The narrowness is exactly the cost of the exactness: looser constraints (capacity, slack, optimisation) take you out of the matchgate corner. The match is good when it's good and absent otherwise.

## More

See [`../README.md`](../README.md) for the index of all examples and [`../../docs/holant-tools-applications.md`](../../docs/holant-tools-applications.md) §9 (scheduling and the structural-fingerprint coordinates) for the broader discussion.
