# Scheduling: bipartite assignment counting

A concrete worked example of where `holant-tools` applies to **operations scheduling** — specifically, counting valid worker-task assignments when the compatibility graph is a planar bipartite graph. The FKT theorem reduces this counting problem to a Pfaffian — polynomial-time exact counting of all valid schedules.

This example also demonstrates **where the matchgate route stops applying**: most realistic scheduling problems have non-planar compatibility graphs or capacity constraints that fall outside the matchgate-tractable corner.

## Files

| File | What it shows |
|---|---|
| `bipartite_assignment_counting.py` | Four parts: (1) compute assignment count via FKT Pfaffian and verify against brute-force enumeration; (2) four-question test confirming the problem fits; (3) counter-example with non-planar compatibility (K_{3,3}); (4) counter-example with capacity > 1. |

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

## The four-question test

Whether a given scheduling problem fits the matchgate-tractable corner is decided by four yes/no questions:

| # | Question | If "no" |
|---|---|---|
| 1 | Is the goal to **COUNT** valid schedules (not just find one, or optimise some objective)? | Use a standard solver (MILP, CP-SAT, MiniZinc, dedicated schedulers). |
| 2 | Is the compatibility graph **planar** (or bounded-genus with $g = O(\log n)$)? | The FKT-style reduction does not apply. Use general matching algorithms. |
| 3 | Do the local constraints reduce to **matchgate signatures** — equality, OR, NAE, exact-K of {0,1}, … ? | The matchgate framework's algebra does not cover the constraint. |
| 4 | Is the constraint "each position filled **exactly once**" — i.e., perfect matching / exact cover style, no slack? | Capacity > 1, scheduling slack, or many-to-many breaks the structure. |

All four "yes" → the matchgate / FKT route gives polynomial-time exact counting.

Any "no" → the standard scheduling-OR toolchain is the right place to look.

## When this is useful

- **Personnel-task pairing counts.** Counting how many distinct one-to-one rota assignments exist, given a planar compatibility graph.
- **Round-robin tournament 1-factorisations** with planar conflict graphs.
- **Domino / dimer-tiling style scheduling** on planar lattices (e.g., placing non-overlapping pairs on a planar board).
- **Sensitivity analysis** on small assignment problems — explore how the count changes as compatibility edges are added or removed.

For these niches, `holant-tools` gives the count exactly and quickly. For the (much larger) class of scheduling problems with non-planar compatibility, capacity constraints, time windows, precedence chains, or optimisation objectives, the standard scheduling-OR toolchain (MILP, CP-SAT) is the right tool — `holant-tools` does not displace it.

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

See [`../README.md`](../README.md) for the index of all examples and [`../../docs/holant-tools-applications.md`](../../docs/holant-tools-applications.md) §10 (scheduling) for the broader discussion.
