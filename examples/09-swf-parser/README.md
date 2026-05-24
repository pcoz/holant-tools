# SWF parser: from workload traces to instance coordinates

Step 3 of the empirical-validation plan (see example 07 / 08): a parser
from the Standard Workload Format (SWF) used by the Parallel Workloads
Archive to the v0.1.6 `SchedulingInstance` data model. Once SWF files
become Python objects, the v0.1.6 adapter and the v0.1.5 four-coordinate
apparatus measure the structural fingerprint of real workload-archive
instances.

## Pipeline

```
SWF file  →  parse_swf()  →  SWFWorkload
                                 │
                                 ▼
                  instance_from_window() or
                  instance_from_snapshot()
                                 │
                                 ▼
                       SchedulingInstance
                                 │
                                 ▼
                     instance_coordinates()  (v0.1.6)
                                 │
                                 ▼
                       four coordinates
                          (rank / coverage /
                           field-ext / [genus])
```

## What v0.1.7 adds

- **`holant_tools.swf`** module:
  - `SWFJob`, `SWFHeader`, `SWFWorkload` dataclasses for the 18-field
    SWF job records and archive metadata.
  - `parse_swf(path)` and `parse_swf_string(text)` for file / in-memory
    parsing. Robust to comment lines, missing optional fields, and
    Windows line endings.
  - `instance_from_window(workload, t_start, t_end, machine_partitions)`
    — extract a `SchedulingInstance` of jobs submitted in a time
    window, with the machine pool derived from the archive's total
    capacity.
  - `instance_from_snapshot(workload, t, machine_partitions)` —
    extract jobs ACTIVE (submitted but not completed) at a specific time.

- **`examples/09-swf-parser/`**:
  - `sample.swf` — a small synthetic SWF file (20 jobs over 6000s
    on a 64-processor system) for testing and demonstration. Hand-
    constructed; not a real trace.
  - `swf_to_instance.py` — runnable demo that parses the sample,
    extracts instances in three different ways (window + low partitions,
    window + high partitions, snapshot at peak congestion), and
    reports the four coordinates for each.

## Honest scope

- **Parser correctness against the SWF spec, not against real archives
  at scale.** The parser handles the 18-field format faithfully and is
  tested on the synthetic sample. Real archive files (often hundreds of
  thousands of jobs) should parse correctly because the format is the
  same; performance on large files has not been profiled.

- **The Parallel Workloads Archive is not bundled.** Each archive has
  its own attribution / use policy
  (https://www.cs.huji.ac.il/labs/parallel/workload/). Users download
  the files separately. The `parse_swf(path)` function takes any local
  path.

- **Extraction is job-set + machine-pool abstraction**, not full
  reconstruction of a cluster's state. A real cluster's state at time
  $t$ depends on backfill policies, reservations, priority queues —
  none of which are present in SWF. The extracted instances are
  sufficient for testing the four-coordinate hypothesis, not for
  reproducing the cluster's exact behaviour.

- **Precedence constraints from SWF field 17 are recorded** in the
  `SchedulingInstance.precedence` list, but **not yet compiled to
  Holant** — same gap as v0.1.6. They become visible to a future
  precedence-DAG compiler.

## Running the demo

```bash
python examples/09-swf-parser/swf_to_instance.py
```

Or with a real archive (after downloading e.g. SDSC SP2 from PWA):

```python
from holant_tools.swf import parse_swf, instance_from_window
from holant_tools import instance_coordinates

wl = parse_swf("SDSC-SP2.swf")
inst = instance_from_window(
    wl, t_start=86400, t_end=86400 + 3600, machine_partitions=8
)
coords = instance_coordinates(inst)
print(coords)
```

## Reading the demo output

The sample SWF has 19 jobs across a 6000-second window on a 64-processor
system. The demo extracts three instances and shows how partition
choice + window timing affect the coordinates:

- **Wide-window low-partition extraction** typically gives high-capacity
  machines that make the AT_MOST signature *trivially satisfied*
  (rank 1, vacuous). Honestly noted in the demo output.

- **High-partition extraction** (partitions ≥ job count) gives
  capacity-1 machines — the matchgate corner of example 06.

- **Realistic middle-partition extraction** (machine capacities of
  the same order as job density) gives the non-trivial rank-2
  regime where the v0.1.5 sum-of-Pfaffians evaluator is the value-add.

This is the operational instrument for step 3 of the plan: a real
archive can be scanned across many time windows and partition
choices; the empirical distribution of the four coordinates becomes
the structural-bound evidence for that workload family.

## Files

| File | What it shows |
|---|---|
| `sample.swf` | 19-job synthetic SWF file (with one precedence dependency at job 9 → 3, one at job 15 → 8) demonstrating the format. |
| `larger_sample.swf` | 200-job synthetic HPC-flavoured trace with realistic properties: long-tail job sizes (1-32 procs), varied wait times, ~5% precedence dependencies, 128-proc system. For the empirical scan demonstration. |
| `swf_to_instance.py` | Parse → extract three ways → report instance coordinates. Shows the partition-count sensitivity honestly. |
| `scan_archive.py` | Systematic window × partition sweep over any SWF file. Default: scans `larger_sample.swf` (84 cells). Reports the coordinate distribution + structural diagnosis. |

## Empirical finding from the 84-cell scan on `larger_sample.swf`

Running `python examples/09-swf-parser/scan_archive.py` on the 200-job
synthetic trace produces a substantive empirical result:

**Rank distribution across 84 cells:** {1: 22, 2: 4, 3: 27, 4: 1, 5: 13,
6: 1, 7: 2, 9: 9, 16: 2, 17: 3}. **Max rank: 17.**

**Grid pattern is the headline structural finding** — monotonic
dependence on partition count:

| Window | P=4 | P=8 | P=16 | P=32 |
|---|---|---|---|---|
| 200 | rank 1 | rank 1 | rank 4 | rank 3 |
| 500 | rank 1 | rank 9 | rank 5 | rank 3 |
| 1000 | rank 17 | rank 9 | rank 5 | rank 3 |
| 2000 | rank 17 | rank 9 | rank 5 | rank 3 |

The per-signature rank of `AT_MOST_k_n` grows as $\lceil k/2 \rceil$
where $k$ = capacity per machine. **Low partition counts** (P=4) on
large windows give large $k$, blowing rank up to 17. **High partition
counts** (P=32) give small $k$ but multiplicatively many signatures, so
the product_rank explodes to $1.85 \times 10^{15}$.

**Honest verdict.** The bipartite-assignment-with-capacity compilation
has a fundamental scaling issue: capacity per machine grows with
workload size, and so does per-signature rank. The bounded-coordinate
hypothesis **as initially stated does not hold** for this family /
encoding combination at scale.

**This is exactly what step 4 was designed to surface:** measure the
coordinates, identify which one blows up, and use that diagnosis to
refine the encoding. Three refinement directions:

1. **Time-slot encoding**: instead of one `AT_MOST_k` per machine,
   introduce per-slot unary variables. Each slot is a low-arity
   `EXACT_1` (rank 1). Capacity becomes a slot-count parameter, not a
   high-rank signature.
2. **Compositional decomposition**: identify job subsets with bounded
   coordinates; brute-force the remainder.
3. **Tropical Holant** (admissibility-geometry roadmap (δ)):
   reformulate as optimisation; some constraints that are rank-explosive
   over $(+, \times)$ may collapse under $(\min, +)$.

**Coverage stays bounded** (min 0.78, median 0.91, max 1.00) across the
scan — coverage is NOT the coordinate that blows up. The structural
failure is concentrated in matchgate rank.

**Field-extension distance** is either 0 / 2 or the configuration is
individually-infeasible — no large prime is needed when feasibility is
attainable. The mod-7 phenomenon does not show up in this family.

## How to apply to a real archive

Download an SWF file from the Parallel Workloads Archive:

- https://www.cs.huji.ac.il/labs/parallel/workload/
- Each archive's page has a "cleaned" `.swf.gz` download link
  (e.g., `KTH-SP2-1996-2.1-cln.swf.gz` is ~28k jobs, modest size).

`parse_swf` handles `.gz` transparently:

```bash
python examples/09-swf-parser/scan_archive.py path/to/KTH-SP2.swf.gz
```

The scan output is the empirical answer to step 4 for that workload
family. Whether the coordinates stay bounded or blow up — and *which*
coordinate, under *which* abstraction — is the publishable structural
finding.
