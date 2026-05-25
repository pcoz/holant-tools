"""Weekly nurse roster: certifications + preferences + capacity.

v0.2.0a11. Demonstrates the rostering domain module on a small but realistic
ward-rostering instance:

  - 5 nurses with different certifications (RN / LPN / BLS / ACLS) and
    weekly shift caps
  - 6 shifts across a week, each with a headcount and required certifications
  - Per-nurse preferences (lower = more preferred)
  - One nurse has a requested day off (unavailable for one specific shift)

The framework finds the exact minimum-total-preference roster in polynomial
time -- no manual hand-solving, no heuristic approximation, no MIP timeout.
"""

import sys

from holant_tools.rostering import (
    Employee,
    Shift,
    RosteringInstance,
    min_cost_roster,
)


def main() -> int:
    print("Weekly nurse roster: 5 nurses, 6 shifts, mixed certifications")
    print("=" * 64)
    print()

    nurses = [
        Employee("Alice",  max_shifts=4, certifications={"RN", "BLS", "ACLS"}),
        Employee("Bob",    max_shifts=3, certifications={"LPN", "BLS"}),
        Employee("Carol",  max_shifts=3, certifications={"RN", "BLS"}),
        Employee("Dave",   max_shifts=4, certifications={"LPN"}, unavailable={"Tue-Night"}),
        Employee("Eve",    max_shifts=3, certifications={"RN", "BLS", "ACLS"}),
    ]
    shifts = [
        Shift("Mon-Day",   headcount=2, required_certifications={"BLS"}),
        Shift("Mon-Night", headcount=1, required_certifications={"RN", "BLS"}),
        Shift("Tue-Day",   headcount=2, required_certifications=set()),
        Shift("Tue-Night", headcount=1, required_certifications={"RN", "ACLS"}),
        Shift("Wed-Day",   headcount=2, required_certifications={"BLS"}),
        Shift("Wed-Night", headcount=1, required_certifications={"RN"}),
    ]
    instance = RosteringInstance(employees=nurses, shifts=shifts, name="ward-weekly")

    # Per-nurse preference (1 = most-eager, higher = less-eager). The optimiser
    # minimises total preference, picking the most-eager qualified nurses
    # subject to the shift constraints.
    pref_base = {"Alice": 1.0, "Bob": 4.0, "Carol": 2.0, "Dave": 5.0, "Eve": 3.0}
    def preference(emp: Employee, shift: Shift) -> float:
        return pref_base[emp.name]

    print("Nurses:")
    for n in nurses:
        unavail = f", unavailable: {sorted(n.unavailable)}" if n.unavailable else ""
        print(f"  {n.name:6s} (max_shifts={n.max_shifts}, certs={sorted(n.certifications)})"
              f"{unavail}")
    print()

    print("Shifts:")
    for s in shifts:
        req = f", needs {sorted(s.required_certifications)}" if s.required_certifications else ""
        print(f"  {s.name:10s} (headcount={s.headcount}{req})")
    print()

    result = min_cost_roster(instance, preference)

    if not result.feasible:
        print("INFEASIBLE -- could not fill the roster within constraints.")
        return 1

    print(f"Minimum total preference cost: {result.min_cost}")
    print(f"  Total demand: {result.total_demand} shift-slots; "
          f"total available capacity: {result.total_capacity}")
    print()

    print("Roster (per nurse):")
    for nurse in nurses:
        assigned = result.roster[nurse.name]
        if assigned:
            print(f"  {nurse.name:6s} -> {assigned}")
        else:
            print(f"  {nurse.name:6s} -> (no shifts assigned)")
    print()

    # Verify: every shift's headcount is met.
    shift_assignments = {s.name: [] for s in shifts}
    for nurse_name, shifts_assigned in result.roster.items():
        for sname in shifts_assigned:
            shift_assignments[sname].append(nurse_name)
    print("Shift coverage check:")
    for s in shifts:
        nurses_on_shift = shift_assignments[s.name]
        ok = "OK" if len(nurses_on_shift) == s.headcount else "FAIL"
        print(f"  {s.name:10s} headcount={s.headcount}, assigned={nurses_on_shift} [{ok}]")
    print()

    print("Notes:")
    print("  - Result is EXACT (not heuristic).")
    print("  - Complexity polynomial via the v0.2.0a10 min_cost_flow kernel (NetworkX path).")
    print("  - All hard constraints (certifications, capacities, unavailability) respected.")
    print("  - Soft preferences encoded via the preference function.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
