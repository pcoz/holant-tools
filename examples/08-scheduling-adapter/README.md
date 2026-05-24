# Scheduling adapter: from instances to four coordinates

This example exercises `holant_tools.scheduling` — the v0.1.6 adapter
that compiles scheduling-instance descriptions to Holant configurations
and lifts the v0.1.5 four-coordinate apparatus to instance-level
analysis.

## What changed

Example 07 demonstrated the four coordinates on individual signatures.
This example takes the next step: a `SchedulingInstance` data structure
(jobs, machines, capacities) → automatically compiled to a Holant
configuration → the four coordinates measured at the **instance level**,
including aggregate statistics across all per-job and per-machine
signatures.

The pipeline:

```
SchedulingInstance  →  compile_to_holant()  →  CompiledInstance
                                                    │
                                                    ▼
                                            instance_coordinates()
                                                    │
                                                    ▼
                                            InstanceCoordinates
                                              (4 coordinates,
                                               lifted to instance level)
```

## Why this matters

This is step 2 of the empirical-validation plan sketched in
example 07's "What v0.1.5 makes empirically testable." Before this
adapter, computing the four coordinates on a scheduling instance
required hand-encoding the constraint signatures and re-checking the
variable layout by hand. The adapter automates that step:

- Build a `SchedulingInstance` from Python objects (`Job`, `Machine`,
  capacities).
- Call `instance_coordinates(instance)` and get the rank, coverage, and
  field-extension distance of the compiled Holant configuration.
- Read off the cost estimate $\prod_v r_v \cdot \text{poly}(n)$ for
  evaluating that instance's Holant via sum-of-Pfaffians.

This is the missing piece between example 06's "matchgate corner only"
demonstration and step 3 of the plan — running the analysis across
hundreds of real instances from a public workload archive.

## What this adapter covers

The full set of standard HPC-batch-scheduling primitives is now compilable
under the v0.1.10 line:

| Primitive | Bipartite-capacity | Time-slot (v0.1.9) |
|---|---|---|
| **Assignment** (each job to exactly one machine) | `EXACT_1` per job (rank 1) | `EXACT_1_S` per job (rank 1) |
| **Capacity** (machine carries at most $c$ jobs) | `AT_MOST_c` per machine (rank $\lceil c/2 \rceil + 1$) | per-slot `AT_MOST_1` (rank 1) |
| **Exclusion** (jobs $A$, $B$ cannot share a machine) | NAND per machine (v0.1.10, rank 1) | NAND per same-machine slot pair (v0.1.10, rank 1) |
| **Precedence** ($A$ must finish before $B$) | not expressible (no temporal info) | NAND per `(s_a, s_b)` with `s_b < s_a` (v0.1.10, rank 1) |

Variables under each encoding:

- Bipartite-capacity: $x_{j, m} \in \{0, 1\}$ (job $j$ on machine $m$). Total: $N \cdot M$ variables.
- Time-slot: $x_{j, s} \in \{0, 1\}$ (job $j$ in slot $s$, slots ordered by index). Total: $N \cdot S$ where $S = \sum_m c_m$.

Still on the v0.2+ roadmap:

- **Deadlines / makespan** weighted objectives (needs tropical Holant — v0.2+ roadmap (δ)).
- **3D variable layout** for explicit (job × machine × time-slot) decomposition with separate machine and time axes (the current time-slot encoding merges them as a single slot index).

## Files

| File | What it shows |
|---|---|
| `instance_fingerprint.py` | Three parts: (1) build a small HPC instance (5 jobs, 3 machines, mixed capacities) and compile to Holant — show variables, distinct signatures, compilation notes; (2) compute instance coordinates and read off the sum-of-Pfaffians cost estimate; (3) scan instance size — for $N$ jobs growing 3→9 and capacity-2 machines, verify the structural-bound hypothesis empirically on this family. |

## Run

```bash
python examples/08-scheduling-adapter/instance_fingerprint.py
```

## Reading

The headline empirical result from this example: **the bipartite-
assignment-with-capacity-$c$ scheduling family has bounded coordinates,
confirmed empirically** on a scaling scan of instance size:

- **Matchgate rank**: 1 for capacity-1 machines, 2 for capacity-$\geq 2$
  machines (the arity-4 jump from example 07, no further growth).
- **Coverage**: $\geq 0.90$ across the tested family.
- **Product rank bound**: depends on the number of capacity-$\geq 2$
  machines, **not on the number of jobs $N$**. For instances with $V_2$
  capacity-2 machines, the cost is $2^{V_2} \cdot \text{poly}(NM)$
  regardless of $N$.
- **Field-extension distance**: chart-limited (as documented in
  example 07).

This **promotes the structural-bound finding** from "established for the
primitive library" (example 07) to **"established for the family"** (this
example). The same boundedness is now confirmed at the *configuration*
level on a family of instances of growing size. The hypothesis-
validation cascade:

> primitives (example 07) → family (this example) → real workloads (step 3)

Whether real HPC workloads at public archives inherit the same
boundedness is step 3 — and is now operationally tractable via this
adapter (and the v0.1.7 SWF parser layered on top).

## Honest scope

- This adapter is **the intermediate representation** between scheduling-domain inputs and Holant configurations. It is not a SLURM / AMPL / MiniZinc parser; those would be additional layers that produce `SchedulingInstance` objects as output. The v0.1.7 `parse_swf` (Parallel Workloads Archive format) is the first such input-layer.
- Precedence and exclusion constraints are **compiled in v0.1.10** (this release line). The bipartite-capacity encoding compiles exclusion only; precedence requires the time-slot encoding (`compile_to_holant_time_slot`).
- The chart-coverage limitation in the v0.2 SRP solver causes `field_extension_distance` to report "exceeds_max" on most instances built from `EXACT_1` + `AT_MOST_k` primitives. The matchgate-rank and coverage coordinates are chart-independent and reliable.
