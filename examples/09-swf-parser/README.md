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
| `swf_to_instance.py` | Parse → extract three ways → report instance coordinates. Shows the partition-count sensitivity honestly. |
