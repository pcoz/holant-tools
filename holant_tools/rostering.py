"""Rostering domain module: employees, shifts, certifications, weekly patterns.

v0.2.0a11. Second non-scheduling domain module. Re-exposes the v0.2.0a10
network_flow kernel in workforce-rostering vocabulary -- employees (each
with a per-week shift cap and a set of held certifications) get assigned
to shifts (each with a required headcount and possibly required certifications)
to minimise total preference cost.

Architecture:

  RosteringInstance(employees, shifts)
        |
        v  (build sources, sinks, edges)
  MinCostFlowInstance: employees -> supply nodes (supply = max_shifts);
                       shifts -> sink nodes (demand = headcount).
                       Edges with cost = preference_fn(employee, shift),
                       or math.inf if certifications don't match.
        |
        v  min_cost_flow (v0.2.0a10)
  flow + min cost     <-- polynomial-time exact via Hungarian
        |
        v  (decode flow to roster assignments)
  RosteringResult(roster: {employee_name: list of shift_names}, min_cost, feasible)

The kernel under the hood is the same Hungarian dispatch as v0.2.0a3.
v0.2.0a11 is engineering glue providing the workforce-rostering API.

Scope of v0.2.0a11:

- Multi-shift-per-employee: each employee has a `max_shifts` cap (number
  of shifts they can work in the rostering period).
- Required certifications: each shift has a set of required certifications;
  each employee has a set of held certifications. An employee is eligible
  for a shift iff their certifications cover the shift's requirements.
- Per-employee unavailability: optional list of shift names the employee
  cannot work (e.g., requested days off).
- Preference cost: arbitrary preference_fn(employee, shift) -> cost. Lower
  cost = more preferred match.

Not in v0.2.0a11 scope (honestly deferred):

- Same-day exclusion: "an employee cannot work two shifts on the same day"
  is a constraint on pairs of assignments. Use a single-shift-per-day
  encoding (split employees into per-day tokens) or fall back to CP-SAT.
- Shift-shift dependencies: "if X works shift A, X must also work shift B".
  Combinatorial constraint, not per-edge.
- Soft constraints with priority (e.g., "prefer same employee on consecutive
  shifts"): the framework gives exact min-cost over hard constraints;
  preference shaping is via preference_fn.

Author: Edward Chalk (sapientronic.ai), 2026-05-25.
"""

from __future__ import annotations
import math
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Set

from .network_flow import (
    FlowNode,
    FlowEdge,
    MinCostFlowInstance,
    MinCostFlowResult,
    min_cost_flow,
)


@dataclass
class Employee:
    """An employee available to work shifts.

    Attributes:
        name: unique employee identifier.
        max_shifts: max number of shifts this employee can work in the
            rostering period. Default 1.
        certifications: set of certification names this employee holds
            (e.g., {"RN", "BLS"}). Default empty.
        unavailable: set of shift names this employee cannot work
            (e.g., requested time off). Default empty.
    """

    name: str
    max_shifts: int = 1
    certifications: Set[str] = field(default_factory=set)
    unavailable: Set[str] = field(default_factory=set)


@dataclass
class Shift:
    """A shift requiring a number of qualified employees.

    Attributes:
        name: unique shift identifier (e.g., "Mon-Day", "Tue-Night").
        headcount: number of employees needed for this shift. Default 1.
        required_certifications: set of certifications every employee
            assigned to this shift must hold. Default empty.
    """

    name: str
    headcount: int = 1
    required_certifications: Set[str] = field(default_factory=set)


@dataclass
class RosteringInstance:
    """A workforce-rostering instance.

    Attributes:
        employees: list of Employee.
        shifts: list of Shift.
        name: optional display name.
    """

    employees: List[Employee]
    shifts: List[Shift]
    name: str = ""

    def __post_init__(self) -> None:
        emp_names = [e.name for e in self.employees]
        if len(set(emp_names)) != len(emp_names):
            raise ValueError("employee names must be unique")
        shift_names = [s.name for s in self.shifts]
        if len(set(shift_names)) != len(shift_names):
            raise ValueError("shift names must be unique")


@dataclass
class RosteringResult:
    """Result of solving a RosteringInstance.

    Attributes:
        min_cost: minimum total preference cost (math.inf if infeasible).
        roster: dict mapping employee_name -> list of shift_names assigned.
            Empty for employees with no shift assignments.
        feasible: True iff every shift's headcount is filled by qualified
            employees within the constraints.
        n_employees: number of employees in the instance.
        n_shifts: number of shifts in the instance.
        total_capacity: sum of max_shifts across all employees.
        total_demand: sum of headcount across all shifts.
    """

    min_cost: float
    roster: Dict[str, List[str]]
    feasible: bool
    n_employees: int
    n_shifts: int
    total_capacity: int
    total_demand: int


def _is_eligible(employee: Employee, shift: Shift) -> bool:
    """Return True iff `employee` is qualified to work `shift`."""
    if shift.name in employee.unavailable:
        return False
    return shift.required_certifications.issubset(employee.certifications)


def min_cost_roster(
    instance: RosteringInstance,
    preference_fn: Callable[[Employee, Shift], float],
) -> RosteringResult:
    """End-to-end min-cost roster.

    Compiles the rostering instance to a min-cost flow problem:
      - Employees become sources with supply = max_shifts.
      - Shifts become sinks with demand = headcount.
      - Edges are (employee -> shift) pairs where the employee is eligible
        (certifications cover the shift's requirements; shift not in
        unavailable list); cost = preference_fn(employee, shift).
      - Edges for ineligible (employee, shift) pairs are simply omitted
        (equivalent to math.inf cost).

    The min_cost_flow solver finds the cheapest assignment satisfying the
    demand. If total capacity < total demand (not enough employees), the
    result is infeasible.

    Args:
        instance: RosteringInstance.
        preference_fn: callable (employee, shift) -> float. Lower = more
            preferred match. Costs should be finite for eligible pairs.

    Returns:
        RosteringResult with min_cost, roster (per-employee shift list),
        and feasibility flag.

    Complexity: O((total_capacity + total_demand)^3) via the Hungarian
    dispatch under min_cost_flow.
    """
    total_capacity = sum(e.max_shifts for e in instance.employees)
    total_demand = sum(s.headcount for s in instance.shifts)

    if total_capacity < total_demand:
        return RosteringResult(
            min_cost=math.inf, roster={},
            feasible=False,
            n_employees=len(instance.employees),
            n_shifts=len(instance.shifts),
            total_capacity=total_capacity, total_demand=total_demand,
        )

    if total_demand == 0:
        # No demand; trivially feasible with no roster.
        return RosteringResult(
            min_cost=0.0, roster={e.name: [] for e in instance.employees},
            feasible=True,
            n_employees=len(instance.employees), n_shifts=len(instance.shifts),
            total_capacity=total_capacity, total_demand=0,
        )

    # ------------------------------------------------------------------
    # Reduction to min_cost_flow.
    #
    # Employees become sources with supply = max_shifts (number of shift
    # assignments this employee can absorb in the rostering period).
    # Shifts become sinks with demand = headcount (number of qualified
    # employees that shift needs).
    #
    # min_cost_flow requires total_supply == total_demand, so when there's
    # excess capacity (employees can take more shifts than the schedule
    # demands), we add a synthetic "idle" sink that absorbs the surplus at
    # zero cost. After solving, we strip idle flow before returning the
    # roster.
    #
    # Per-edge capacity is set to 1 for every (employee, shift) pair. This
    # is essential: without it, an employee could be assigned to the same
    # shift multiple times (the token reduction would happily route k of
    # an employee's supply tokens to k slots of a shift's demand sinks if
    # that minimised cost). Setting cap=1 also forces the polynomial-time
    # dispatch to use NetworkX's min_cost_flow (which respects per-edge
    # capacities) instead of the unconstrained token reduction.
    # ------------------------------------------------------------------
    sources = [
        FlowNode(name=e.name, supply=e.max_shifts)
        for e in instance.employees
        if e.max_shifts > 0
    ]
    sinks = [
        FlowNode(name=s.name, supply=-s.headcount)
        for s in instance.shifts
        if s.headcount > 0
    ]

    extra_supply = total_capacity - total_demand
    if extra_supply > 0:
        sinks.append(FlowNode(name="__rostering_idle__", supply=-extra_supply))

    edges: List[FlowEdge] = []
    for emp in instance.employees:
        if emp.max_shifts <= 0:
            continue
        for shift in instance.shifts:
            if shift.headcount <= 0:
                continue
            if not _is_eligible(emp, shift):
                continue
            c = float(preference_fn(emp, shift))
            if math.isfinite(c):
                # Capacity = 1: each (employee, shift) pair can carry at most
                # one unit of flow (= one assignment). This triggers the
                # capacity-constrained NetworkX path in min_cost_flow, which
                # correctly enforces per-edge capacities.
                edges.append(FlowEdge(
                    source=emp.name, target=shift.name, cost=c, capacity=1,
                ))
        # Idle absorbs unused capacity at zero cost; capacity = max_shifts
        # since an employee can park up to all their capacity on idle.
        if extra_supply > 0:
            edges.append(FlowEdge(
                source=emp.name, target="__rostering_idle__", cost=0.0,
                capacity=emp.max_shifts,
            ))

    flow_instance = MinCostFlowInstance(
        sources=sources, sinks=sinks, edges=edges,
        name=instance.name or "rostering",
    )

    flow_result = min_cost_flow(flow_instance)

    if not flow_result.feasible:
        return RosteringResult(
            min_cost=math.inf, roster={},
            feasible=False,
            n_employees=len(instance.employees),
            n_shifts=len(instance.shifts),
            total_capacity=total_capacity, total_demand=total_demand,
        )

    # Decode: per-employee list of assigned shifts (excluding the idle sink).
    roster: Dict[str, List[str]] = {e.name: [] for e in instance.employees}
    for (src, tgt), units in flow_result.flow.items():
        if tgt == "__rostering_idle__":
            continue
        for _ in range(units):
            roster[src].append(tgt)

    return RosteringResult(
        min_cost=flow_result.min_cost,
        roster=roster,
        feasible=True,
        n_employees=len(instance.employees),
        n_shifts=len(instance.shifts),
        total_capacity=total_capacity,
        total_demand=total_demand,
    )
