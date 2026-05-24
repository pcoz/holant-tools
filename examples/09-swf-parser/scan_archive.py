"""Empirical scan: distribution of structural coordinates across a SWF archive.

This is the **operational instrument for step 4** of the empirical-validation
plan. Given any SWF file (synthetic or real), runs a systematic sweep of
(time window × partition count) configurations, extracts a
SchedulingInstance from each, computes the four coordinates, and reports
the empirical distribution.

The distribution IS the structural-bound evidence: a workload family
whose coordinates stay bounded across the sweep is a candidate for the
poly-time exact-counting class. A coordinate that blows up in the sweep
is the one to refine the encoding around.

## Usage

    python examples/09-swf-parser/scan_archive.py [path-to-swf]

Default: scans `examples/09-swf-parser/larger_sample.swf` (200-job
synthetic HPC-flavoured trace).

For a real Parallel Workloads Archive download (gzipped, e.g.
`KTH-SP2-1996-2.1-cln.swf.gz`):

    python examples/09-swf-parser/scan_archive.py path/to/KTH-SP2.swf.gz

(parse_swf handles .gz transparently.)

## What the scan reports

- A grid table: rows = window sizes, columns = partition counts;
  cell shows the (max_rank, product_rank_bound, coverage_mean) at
  the FIRST window of that size.
- A coordinate-distribution summary: across ALL windows and ALL
  partition choices, how often each coordinate value appears, and
  what the worst-case (max-rank, max-prod-rank) is.
- An honest interpretation of what the distribution implies for the
  archive: is the bounded-coordinate hypothesis empirically supported,
  or does some coordinate blow up?
"""

import sys
import os
from collections import Counter
from statistics import mean, median, stdev

from holant_tools.swf import parse_swf, instance_from_window
from holant_tools import instance_coordinates


DEFAULT_SWF = os.path.join(os.path.dirname(__file__), "larger_sample.swf")


def run_scan(swf_path, window_sizes, partition_counts, max_windows_per_size=None,
             compute_field_distance=True, verbose=True):
    """Run the systematic sweep.

    Args:
        swf_path: path to the SWF file.
        window_sizes: list of window sizes (seconds).
        partition_counts: list of machine partition counts to try.
        max_windows_per_size: subsample if more windows fit.
        compute_field_distance: include field-ext distance (slow but
            most informative). Default True.
        verbose: print per-cell progress.
    """
    wl = parse_swf(swf_path)
    print(f"Loaded: {wl.source}")
    print(f"  jobs: {wl.num_jobs}")
    print(f"  max_procs (system): {wl.header.max_procs}")
    submit_times = [j.submit_time for j in wl.jobs]
    t_min = min(submit_times)
    t_max = max(submit_times)
    print(f"  submit time range: [{t_min}, {t_max}]")
    print()

    results = []
    cell_count = 0
    for window in window_sizes:
        t_starts = list(range(t_min, t_max + 1, window))
        if max_windows_per_size and len(t_starts) > max_windows_per_size:
            stride = max(1, len(t_starts) // max_windows_per_size)
            t_starts = t_starts[::stride][:max_windows_per_size]
        for t_start in t_starts:
            t_end = t_start + window
            for partitions in partition_counts:
                inst = instance_from_window(
                    wl, t_start=t_start, t_end=t_end, machine_partitions=partitions
                )
                if not inst.jobs:
                    continue
                cell_count += 1
                if verbose:
                    print(f"  cell {cell_count}: W={window} P={partitions} "
                          f"t={t_start} jobs={len(inst.jobs)} ...", end=" ", flush=True)
                import time
                t0 = time.time()
                coords = instance_coordinates(
                    inst, compute_field_distance=compute_field_distance
                )
                elapsed = time.time() - t0
                if verbose:
                    print(f"rank={coords.max_rank} prod={coords.product_rank_bound} "
                          f"dist={coords.field_extension_distance} "
                          f"({coords.field_extension_status}) {elapsed:.1f}s")
                results.append(
                    {
                        "window": window,
                        "t_start": t_start,
                        "partitions": partitions,
                        "n_jobs": len(inst.jobs),
                        "n_vars": coords.num_variables,
                        "max_rank": coords.max_rank,
                        "prod_rank": coords.product_rank_bound,
                        "coverage_mean": coords.configuration_coverage.mean_coverage,
                        "field_dist": coords.field_extension_distance,
                        "field_status": coords.field_extension_status,
                    }
                )
    return results




def print_grid_table(results, window_sizes, partition_counts):
    """Print the (window, partition) grid showing the FIRST cell per combination."""
    print("=" * 78)
    print("Grid table: (max_rank, prod_rank, coverage_mean) at FIRST window of each size")
    print("=" * 78)
    print()
    header = f"  {'window':>7} | " + " | ".join(f"P={p:>3}" for p in partition_counts)
    print(header)
    print("  " + "-" * (len(header) - 2))
    for window in window_sizes:
        cells_by_p = {}
        for r in results:
            if r["window"] == window and r["partitions"] not in cells_by_p:
                cells_by_p[r["partitions"]] = r
        row = f"  {window:>7} | "
        cells = []
        for p in partition_counts:
            if p in cells_by_p:
                c = cells_by_p[p]
                cells.append(
                    f"r={c['max_rank']},p={c['prod_rank']:>4},c={c['coverage_mean']:.2f}"
                )
            else:
                cells.append("(empty)         ".ljust(20))
        print(row + " | ".join(cells))
    print()


def print_distribution(results):
    """Print the distribution of coordinates across all sweep cells."""
    print("=" * 78)
    print(f"Coordinate distribution across all {len(results)} sweep cells")
    print("=" * 78)
    print()

    max_ranks = [r["max_rank"] for r in results]
    prod_ranks = [r["prod_rank"] for r in results]
    coverages = [r["coverage_mean"] for r in results]
    field_dists_finite = [r["field_dist"] for r in results if r["field_dist"] is not None]
    field_status_counts = Counter(r["field_status"] for r in results)

    print(f"  max_rank distribution: {dict(sorted(Counter(max_ranks).items()))}")
    print(f"    max observed:     {max(max_ranks)}")
    print(f"    median:           {median(max_ranks)}")
    print()
    print(f"  prod_rank summary:")
    print(f"    min:              {min(prod_ranks)}")
    print(f"    median:           {median(prod_ranks)}")
    print(f"    max:              {max(prod_ranks)}")
    if len(prod_ranks) > 1:
        print(f"    stdev:            {stdev(prod_ranks):.1f}")
    print()
    print(f"  coverage_mean summary:")
    print(f"    min:              {min(coverages):.4f}")
    print(f"    median:           {median(coverages):.4f}")
    print(f"    max:              {max(coverages):.4f}")
    print()
    print(f"  field-extension distance status distribution:")
    for status, count in field_status_counts.most_common():
        print(f"    {status:<30} {count} cells")
    if field_dists_finite:
        print(f"    finite distances observed: {sorted(set(field_dists_finite))}")
    print()


def interpret(results, swf_path):
    """Honest interpretation of the scan results."""
    print("=" * 78)
    print("Interpretation")
    print("=" * 78)
    print()
    max_ranks = [r["max_rank"] for r in results]
    prod_ranks = [r["prod_rank"] for r in results]
    coverages = [r["coverage_mean"] for r in results]
    worst_rank = max(max_ranks)
    worst_prod = max(prod_ranks)
    worst_coverage = min(coverages)

    print(f"Workload: {swf_path}")
    print(f"Cells scanned: {len(results)}")
    print()
    print(f"Worst-case structural fingerprint observed in the sweep:")
    print(f"  max matchgate rank:       {worst_rank}")
    print(f"  max product-rank bound:   {worst_prod}")
    print(f"  min coverage mean:        {worst_coverage:.4f}")
    print()

    # Per-partition-count rank statistics
    from collections import defaultdict
    rank_by_partition = defaultdict(list)
    for r in results:
        rank_by_partition[r["partitions"]].append(r["max_rank"])
    print(f"Per-partition rank pattern (the key structural finding):")
    for p in sorted(rank_by_partition):
        ranks = rank_by_partition[p]
        print(f"  P={p:>3}: max_rank in [{min(ranks)}, {max(ranks)}], median={sorted(ranks)[len(ranks)//2]}")
    print()

    # Verdict
    if worst_rank <= 2:
        print("Bounded-coordinate verdict: RANK STAYS <= 2 across the sweep.")
        print("  Sum-of-Pfaffians evaluation is cost factor *2 per capacity")
        print("  machine; the workload's bipartite-assignment-with-capacity")
        print("  compilation is polynomial-time exact-countable for this archive.")
    elif worst_rank <= 3:
        print("Bounded-coordinate verdict: rank STAYS <= 3 across the sweep.")
        print("  Cost factor *3 per capacity machine; polynomial when the")
        print("  number of constraining machines is bounded.")
    else:
        print(f"Coordinate-growth diagnosis:")
        print()
        print(f"  The matchgate rank of AT_MOST_k_n grows as ceil(k/2) where")
        print(f"  k = capacity-per-machine. At low partition counts, machines")
        print(f"  carry large capacity, and the per-signature rank exceeds the")
        print(f"  bounded-coordinate regime ({worst_rank} observed).")
        print()
        print(f"  This is the structural failure mode of the v0.1.7 bipartite-")
        print(f"  assignment-with-capacity encoding at large windows: capacity-")
        print(f"  per-machine grows with workload size, so does per-signature")
        print(f"  rank. The bounded-coordinate hypothesis as stated does not")
        print(f"  hold for this family/encoding combination at scale.")
        print()
        # Identify the sweet spot: find the partition count that minimises the
        # worst-case product_rank
        worst_prod_by_p = {}
        for r in results:
            p = r["partitions"]
            worst_prod_by_p[p] = max(worst_prod_by_p.get(p, 0), r["prod_rank"])
        best_p = min(worst_prod_by_p, key=lambda p: worst_prod_by_p[p])
        print(f"  Partition strategy that minimises worst-case prod_rank in the")
        print(f"  sweep: P={best_p} (worst prod_rank = {worst_prod_by_p[best_p]}).")
        print(f"  Even there, the cost is too large for the v0.1.5 evaluator")
        print(f"  to be practical at this scale.")
        print()
        print(f"  Refinement direction (v0.2+ work):")
        print(f"  1. Time-slot encoding: instead of one AT_MOST_k per machine,")
        print(f"     introduce per-slot unary variables. Each slot is then a")
        print(f"     low-arity EXACT_1 (rank 1). Capacity becomes a slot-count")
        print(f"     parameter, not a high-rank signature.")
        print(f"  2. Compositional decomposition: identify which job *subsets*")
        print(f"     have bounded coordinates; brute-force the remainder. The")
        print(f"     sub-signature coverage (coord. iv) quantifies which.")
        print(f"  3. Tropical Holant (admissibility-geometry roadmap (delta)):")
        print(f"     reformulate as optimisation; some constraints that are")
        print(f"     rank-explosive over (+, *) may collapse under (min, +).")
    print()

    print("This is the operational answer to step 4 of the empirical-validation")
    print("plan for this workload: the four coordinates were measured across")
    print("the sweep, and the coordinates that grow vs stay bounded are")
    print("identified. That is the diagnostic step 4 was designed to provide.")
    print()
    print("Apply the same script to a real Parallel Workloads Archive download")
    print("for the corresponding empirical answer for that workload family.")
    print()


def main():
    swf_path = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_SWF
    print(__doc__)
    print(f"Scanning: {swf_path}")
    print()

    # Sweep configuration
    window_sizes = [200, 500, 1000, 2000]
    partition_counts = [4, 8, 16, 32]

    results = run_scan(
        swf_path,
        window_sizes=window_sizes,
        partition_counts=partition_counts,
        max_windows_per_size=10,
    )

    if not results:
        print("No non-empty windows found. Check the SWF file's time range.")
        return

    print_grid_table(results, window_sizes, partition_counts)
    print_distribution(results)
    interpret(results, swf_path)


if __name__ == "__main__":
    main()
