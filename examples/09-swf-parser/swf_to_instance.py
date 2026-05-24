"""SWF parser worked example.

Parses the bundled sample.swf, then extracts SchedulingInstances three
different ways (window + low partitions; window + matched partitions;
snapshot at peak congestion), and reports the v0.1.6 instance
coordinates for each.

The takeaway: partition choice and window timing both affect the
coordinates. The instance's structural-fingerprint depends on the
abstraction layer applied to the SWF data, not just on the trace.

Run:
    python examples/09-swf-parser/swf_to_instance.py
"""

import os

from holant_tools.swf import (
    parse_swf,
    instance_from_window,
    instance_from_snapshot,
)
from holant_tools import instance_coordinates


SAMPLE_SWF = os.path.join(os.path.dirname(__file__), "sample.swf")


def part_1_parse():
    print("=" * 78)
    print("Part 1: Parse the SWF file")
    print("=" * 78)
    print()
    wl = parse_swf(SAMPLE_SWF)
    print(f"Source: {wl.source}")
    print(f"Header:")
    print(f"  unix_start_time = {wl.header.unix_start_time}")
    print(f"  max_procs       = {wl.header.max_procs}")
    print(f"  max_jobs        = {wl.header.max_jobs}")
    print(f"  max_partitions  = {wl.header.max_partitions}")
    print(f"  max_runtime     = {wl.header.max_runtime}")
    print(f"Jobs parsed: {wl.num_jobs}")
    print()
    print("Sample jobs (first 5):")
    print(f"  {'JN':>3} {'submit':>6} {'wait':>5} {'run':>5} {'procs':>5} {'queue':>5} {'partition':>9} {'precedes':>9}")
    for j in wl.jobs[:5]:
        print(f"  {j.job_number:>3} {j.submit_time:>6} {j.wait_time:>5} "
              f"{j.run_time:>5} {j.requested_processors:>5} "
              f"{j.queue_number:>5} {j.partition_number:>9} "
              f"{j.preceding_job_number:>9}")
    print()
    deps = [(j.preceding_job_number, j.job_number) for j in wl.jobs if j.has_dependency]
    print(f"Precedence dependencies in the trace: {deps}")
    print()
    return wl


def part_2_extract_three_ways(wl):
    print("=" * 78)
    print("Part 2: Three extractions, three different structural fingerprints")
    print("=" * 78)
    print()
    print("Same workload, three abstractions:")
    print("  (A) window [0, 2000), 4 machines -> capacity-16 each (job_count <= cap, vacuous)")
    print("  (B) window [0, 2000), 8 machines -> capacity-8 each (matched to job density)")
    print("  (C) window [0, 2000), 16 machines -> capacity-4 each (tight)")
    print()

    for partitions in [4, 8, 16]:
        inst = instance_from_window(wl, t_start=0, t_end=2000, machine_partitions=partitions)
        coords = instance_coordinates(inst)
        print(f"  --- {partitions} machines (capacity each = {wl.header.max_procs // partitions}) ---")
        print(f"  {len(inst.jobs)} jobs, {len(inst.machines)} machines, {coords.num_variables} variables")
        print(f"  per-sig ranks: {coords.per_signature_rank}")
        print(f"  max_rank={coords.max_rank}, prod_rank<={coords.product_rank_bound}")
        print(f"  coverage mean={coords.configuration_coverage.mean_coverage:.4f}")
        print(f"  field-ext distance={coords.field_extension_distance} "
              f"({coords.field_extension_status})")
        if coords.compilation_notes:
            for n in coords.compilation_notes:
                print(f"    note: {n}")
        print()


def part_3_snapshot(wl):
    print("=" * 78)
    print("Part 3: Snapshot at peak congestion")
    print("=" * 78)
    print()
    print("Find the time t with the most jobs simultaneously active,")
    print("extract the instance there, and measure coordinates.")
    print()

    # Find a snapshot time with many active jobs
    snapshot_times = list(range(0, 5000, 100))
    best_t = max(snapshot_times, key=lambda t: len(wl.jobs_active_at(t)))
    print(f"Peak congestion at t = {best_t}: {len(wl.jobs_active_at(best_t))} active jobs")
    print()

    for partitions in [4, 8]:
        inst = instance_from_snapshot(wl, best_t, machine_partitions=partitions)
        coords = instance_coordinates(inst)
        print(f"  --- snapshot t={best_t}, {partitions} machines (cap each = "
              f"{wl.header.max_procs // partitions}) ---")
        print(f"  {len(inst.jobs)} jobs, {len(inst.machines)} machines, "
              f"{coords.num_variables} variables")
        print(f"  per-sig ranks: {coords.per_signature_rank}")
        print(f"  max_rank={coords.max_rank}, prod_rank<={coords.product_rank_bound}")
        print(f"  coverage mean={coords.configuration_coverage.mean_coverage:.4f}")
        print(f"  precedence edges: {len(inst.precedence)}")
        print()


def part_4_reading():
    print("=" * 78)
    print("Part 4: Reading")
    print("=" * 78)
    print()
    print("The structural fingerprint of a workload-archive instance depends on")
    print("the abstraction applied:")
    print()
    print("  - Capacity matched to job density: signatures land in the rank-2")
    print("    regime where sum-of-Pfaffians evaluation gives a non-trivial")
    print("    polynomial-time speedup over direct enumeration.")
    print()
    print("  - Capacity much higher than job density: AT_MOST_k becomes")
    print("    vacuously satisfied (1, 1, ..., 1) -- a trivial rank-1 signature.")
    print("    This is the matchgate corner BY DEFAULT but for the wrong reason")
    print("    (the constraint is not constraining anything).")
    print()
    print("  - Capacity tighter than job density: more rank-2 signatures, but")
    print("    field-extension distance may rise as the SRP intersections become")
    print("    more constrained.")
    print()
    print("Step 3 of the empirical-validation plan applies this pipeline to a")
    print("real archive (SDSC SP2, ANL Intrepid, etc.) across many time")
    print("windows and partition choices. The resulting distribution of the")
    print("four coordinates IS the structural-bound evidence for that workload")
    print("family. The v0.1.7 release ships the parser; running the full scan")
    print("is the next session's work.")
    print()


def main():
    print(__doc__)
    wl = part_1_parse()
    part_2_extract_three_ways(wl)
    part_3_snapshot(wl)
    part_4_reading()


if __name__ == "__main__":
    main()
