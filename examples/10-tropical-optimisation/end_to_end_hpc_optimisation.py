"""End-to-end: PWA SWF trace -> SchedulingInstance -> min-cost schedule.

v0.2.0a6 demonstrator. Closes the loop on the (delta) admissibility-geometry
arc: takes a real Parallel Workloads Archive trace, extracts a scheduling
instance, defines a cost function (walltime-weighted assignment cost),
and computes the *exact* polynomial-time minimum-cost schedule via the
weighted time-slot compilation + tropical Pfaffian (Hungarian dispatch).

This is the first time the full pipeline shipped in holant-tools runs
end-to-end:

    SWF file (real archive trace)
            |
            v parse_swf
    SWFWorkload
            |
            v instance_from_window
    SchedulingInstance (jobs + machines + capacities)
            |
            v compile_to_holant_time_slot_weighted + min_cost_schedule
    MinCostScheduleResult (exact polynomial-time minimum-cost assignment)

Headline claim demonstrated:

- v0.1.9 demonstrated 28-orders-of-magnitude reduction in *evaluation* cost
  for *counting* under the time-slot encoding.
- v0.2.0a3 + v0.2.0a4 made the tropical Pfaffian polynomial-time.
- v0.2.0a5 lifted the multilinear evaluator to polymorphic semiring.
- **v0.2.0a6** (this example): the same structural advantage now applies
  to optimisation: exact polynomial-time minimum-cost assignment on real
  HPC scheduling instances.

Scope of v0.2.0a6: assignment + capacity. Precedence and exclusion
constraints in weighted form are v0.2.0a7+ (see scheduling.py docstring
for the honest scope note).
"""

import os
import sys
import time

from holant_tools import parse_swf, instance_from_window
from holant_tools.scheduling import (
    Job,
    Machine,
    min_cost_schedule,
)


def example_walltime_cost(job: Job, machine: Machine, slot_idx: int) -> float:
    """A representative HPC scheduling cost function.

    cost(job, machine, slot_idx) = walltime * (1 + 0.01 * slot_idx)

    Models a small idle-penalty for jobs assigned to later time-slots
    on the same machine: later slots cost slightly more because the
    machine sits idle waiting for them.

    The cost function is whatever the operator considers important;
    the framework consumes it without prejudice. Walltime is a natural
    base unit because it's directly available in SWF records.
    """
    base = float(getattr(job, "walltime", None) or 1.0)
    idle_penalty = 0.01 * slot_idx
    return base * (1.0 + idle_penalty)


def main() -> int:
    print("End-to-end HPC optimisation: SWF trace -> exact min-cost schedule")
    print("=" * 72)
    print()

    # Locate the bundled sample SWF (in examples/09-swf-parser/).
    here = os.path.dirname(os.path.abspath(__file__))
    swf_path = os.path.join(here, os.pardir, "09-swf-parser", "sample.swf")
    swf_path = os.path.normpath(swf_path)
    if not os.path.exists(swf_path):
        print(f"ERROR: sample SWF not found at {swf_path}")
        return 1

    print(f"Parsing SWF file: {swf_path}")
    workload = parse_swf(swf_path)
    print(f"  -> SWFWorkload with {len(workload.jobs)} jobs total")

    # Extract a window. The sample has 19 jobs over a small time range;
    # pick [0, 2000) which should give us a manageable subset.
    instance = instance_from_window(
        workload,
        t_start=0,
        t_end=2000,
        machine_partitions=4,  # 4 machines, share the SWF's total processor pool
    )
    print(f"  -> SchedulingInstance: {len(instance.jobs)} jobs, "
          f"{len(instance.machines)} machines, "
          f"total capacity {sum(m.capacity for m in instance.machines)}")
    print()

    if not instance.jobs:
        print("No jobs in this window; nothing to optimise.")
        return 0

    print("Job walltimes:")
    for j in instance.jobs:
        wt = getattr(j, "walltime", None)
        print(f"  {j.name:8s}  walltime = {wt}")
    print()

    # End-to-end: exact polynomial-time minimum-cost schedule.
    print("Running min_cost_schedule (v0.2.0a6 weighted-compile + Hungarian)...")
    t0 = time.perf_counter()
    result = min_cost_schedule(instance, example_walltime_cost)
    elapsed = time.perf_counter() - t0
    print(f"  -> elapsed: {elapsed*1000:.2f} ms")
    print()

    if not result.feasible:
        print(f"Schedule INFEASIBLE (n_jobs={result.n_jobs} > n_slots={result.n_slots}).")
        print("  Either reduce the job set or increase capacity.")
        return 0

    print(f"Minimum total cost: {result.min_cost:.2f}")
    print(f"  n_jobs = {result.n_jobs}, n_slots = {result.n_slots}")
    print()

    print("Optimal schedule:")
    print(f"  {'Job':10s} {'Machine':10s} {'Slot':>6s} {'Walltime':>10s} {'Cost':>10s}")
    for job in instance.jobs:
        if job.name in result.schedule:
            machine_name, slot_idx = result.schedule[job.name]
            machine = next(m for m in instance.machines if m.name == machine_name)
            c = example_walltime_cost(job, machine, slot_idx)
            wt = getattr(job, "walltime", None) or 1.0
            print(f"  {job.name:10s} {machine_name:10s} {slot_idx:>6d} {wt:>10.1f} {c:>10.2f}")
        else:
            print(f"  {job.name:10s} (unscheduled)")
    print()

    print("Notes:")
    print("  - The schedule is EXACT (not approximate / heuristic / sampled).")
    print("  - Complexity is polynomial in (n_jobs, n_slots): O((max(n_jobs, n_slots))^3).")
    print("  - The same cost function evaluated under the standard semiring")
    print("    would give exact COUNTING of valid schedules; under tropical")
    print("    (min, +) it gives the cheapest schedule. Same admissible set,")
    print("    different semiring choice.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
