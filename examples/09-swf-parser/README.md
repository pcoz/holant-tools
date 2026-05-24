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

- **Precedence constraints from SWF field 17** are recorded in the
  `SchedulingInstance.precedence` list and **compiled to Holant in v0.1.10**
  (time-slot encoding only — precedence requires temporal ordering on
  variables, which the bipartite-capacity encoding does not provide).
  Each precedence edge contributes $\binom{S}{2}$ arity-2 NAND
  signatures, each of matchgate rank 1.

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

## Real-archive scan results: KTH-SP2, HPC2N, synthetic

We ran the scan across **three independent workloads**:

| Workload | Jobs | System size | Duration | Cells scanned |
|---|---|---|---|---|
| Synthetic `larger_sample.swf` | 200 | 128 procs | ~50 min | 84 |
| **KTH-SP2** (real PWA) | 28,476 | 100 procs | 333 days | 72 |
| **HPC2N** (real PWA, 7× KTH-SP2) | 202,871 | 240 procs | 1264 days | 49 partial |

Across all three, **one structural claim holds invariantly**:

> **Per-machine matchgate rank ≈ ⌈capacity/2⌉ + 1, determined by the
> encoding's partition strategy alone. The workload contributes nothing
> to the rank coordinate beyond what fixing the encoding determines.**

The empirical evidence:

### HPC2N (240 procs, 49 cells)

| Partitions | Capacity | Predicted rank | Observed range |
|---|---|---|---|
| P=4 | 60 | 30 | [1, 31] |
| P=8 | 30 | 15 | [1, 16] |
| P=24 | 10 | 5 | [1, 6] |
| P=60 | 4 | 2 | [1, 3] |

Where rank=1 cells appear, the AT_MOST signature was vacuous (capacity ≥ jobs); otherwise the rank saturates at the predicted ⌈cap/2⌉+1.

**Workload-independence stark on HPC2N**:
- P=60 (cap=4): rank=3 at 24h windows; rank=3 at 5-day windows. *Same*.
- P=24 (cap=10): rank=6 at 24h, rank=6 at 5-day. *Same*.
- P=8 (cap=30): rank=16 at 24h, rank=16 at 5-day. *Same*.
- P=4 (cap=60): rank=31 at 24h, rank=31 at 5-day. *Same*.

### KTH-SP2 (100 procs, 72 cells)

28,476 jobs over 333 days. 72 cells across windows of 6h / 24h / 5d
and partitions of 2 / 4 / 10 / 25.

| Window | P=2 (cap 50) | P=4 (cap 25) | P=10 (cap 10) | P=25 (cap 4) |
|---|---|---|---|---|
| 6h | rank 17–26 | rank 13 | rank 6 | rank 3 |
| 24h | rank 26 | rank 13 | rank 6 | rank 3 |
| 5d | rank 26 | rank 13 | rank 6 | rank 3 |

Predictions: ⌈50/2⌉+1=26, ⌈25/2⌉+1=13, ⌈10/2⌉+1=6, ⌈4/2⌉+1=3. *All match observed worst-case to the digit.*

Rank distribution: {1: 13, 2: 1, 3: 16, 4: 1, 6: 17, 13: 13, 17: 1, 26: 10}. Coverage min 0.77, median 0.95, max 1.00. Field-extension distance 0 or 2 only.

### Cross-archive consistency

The same encoding tested across three different system sizes (100, 128, 240 procs) and three different workload sizes (200 jobs, 28k jobs, 203k jobs):

| Archive | System | Workload | Smallest cap tested | Saturated rank |
|---|---|---|---|---|
| synthetic | 128 procs | 200 jobs | 4 | rank 3 |
| KTH-SP2 | 100 procs | 28k jobs | 4 | rank 3 |
| HPC2N | 240 procs | 203k jobs | 4 | rank 3 |

At capacity 4, all three archives give rank 3. At larger capacities, the rank scales with ⌈cap/2⌉+1 invariantly. **The 1000× difference in workload size produces no change in the rank coordinate** — it depends only on the encoding choice.

### What this confirms about the refinement directions

The real-archive data sharpens the diagnosis:

- **Time-slot encoding** (refinement direction 1) is no longer
  speculative — it is *demanded* by the structural finding. Capacity
  cannot be a single signature; it must decompose into per-slot
  variables for the rank to stay constant under scaling.

- **Tropical Holant** (refinement direction 3) might tame the
  rank-explosion if `AT_MOST_k_n` over $(\min, +)$ has bounded
  "tropical Hankel rank" (an open question). The real-archive
  numerical evidence (rank growing exactly as $\lceil k/2 \rceil$
  over $(+, \times)$) is the calibration point any tropical analysis
  needs to beat.

- **Compositional decomposition** (refinement direction 2) gets
  empirical support: coverage stays above 0.77 even on the real
  archive, meaning the "structured exception" subset is small.

## How to apply to your own archive

Download an SWF file from the Parallel Workloads Archive
(https://www.cs.huji.ac.il/labs/parallel/workload/) and:

```bash
python examples/09-swf-parser/scan_archive.py path/to/your.swf.gz
```

Adjust window sizes inside the script to match the archive's
characteristic timescale. The default windows (200–2000 s) are tuned
for the synthetic sample's faster timescale; for real-archive scans use
windows on the order of hours / days.
