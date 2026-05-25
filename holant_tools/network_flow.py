"""Network-flow domain module.

v0.2.0a10. The first non-scheduling domain module that re-exposes the v0.2
kernel + scheduling primitives in network-flow vocabulary -- sources, sinks,
edges with capacities and costs -- for users who think about transportation,
assignment, supply-demand, and bipartite-matching problems in that idiom.

The architecture:

  network-flow instance (sources/sinks/edges)
        |
        v  (try bipartite reduction)
  SchedulingInstance + cost_fn  (if bipartite, no transshipment)
        |
        v  min_cost_schedule (v0.2.0a6 + v0.2.0a9 restrictions)
  flow + min cost                <-- polynomial-time exact via Hungarian
        ^
        |  (general case)
  networkx.min_cost_flow  (if transshipment / non-bipartite -- optional dep)

Scope of v0.2.0a10:

- **`MinCostFlowInstance(sources, sinks, edges)`**: a bipartite-flow
  abstraction where supplies (at sources) and demands (at sinks) must
  match via finite-cost integer flows along the edges. Capacities on
  edges are supported; transshipment (intermediate nodes) is NOT yet
  in this version -- transshipment fallback to NetworkX is a follow-on.

- **`min_cost_flow(instance)`**: end-to-end min-cost flow via the
  Hungarian-backed kernel. Each unit of supply becomes a "supply token";
  each unit of demand a "demand token"; the min-cost bipartite matching
  of tokens to tokens is the solution.

- **`max_flow_value(instance)`**: max flow over the sources-to-sinks
  bipartite graph (ignoring costs); useful for feasibility checks.

Honest scope:

- The transshipment / general-DAG flow case is deferred; for now, the
  module covers the bipartite supply-demand subset which is exactly the
  case the Hungarian kernel solves polynomially. For general min-cost
  flow on a DiGraph with intermediate nodes, use `networkx.min_cost_flow`
  directly -- our kernel doesn't give a polynomial-time advantage over
  network simplex / SSP there.

- Integer flows only (the Hungarian reduction is via tokens). Fractional
  flows aren't supported (and aren't typically what network-flow
  practitioners want anyway -- LP relaxations of integer flow problems
  are usually integral by LP theory, so we lose nothing).

Author: Edward Chalk (sapientronic.ai), 2026-05-25.
"""

from __future__ import annotations
import math
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Tuple

from .scheduling import (
    Job,
    Machine,
    SchedulingInstance,
    MinCostScheduleResult,
    min_cost_schedule,
)


# ---------------------------------------------------------------------------
# Network-flow data model
# ---------------------------------------------------------------------------


@dataclass
class FlowNode:
    """A source (supply > 0) or sink (supply < 0) node.

    Attributes:
        name: unique node identifier.
        supply: positive for sources (units of flow available to send),
            negative for sinks (units of flow demanded). Bipartite-flow
            scope of v0.2.0a10: no transshipment nodes (supply == 0).
    """

    name: str
    supply: int


@dataclass
class FlowEdge:
    """A directed edge with capacity and per-unit cost.

    Attributes:
        source: name of the source node.
        target: name of the target node.
        cost: cost per unit of flow (assignment cost). Use `math.inf` to
            mark the edge as forbidden (no flow allowed).
        capacity: maximum units of flow on this edge. Default `None`,
            meaning **unlimited** (capped only by source supply / sink demand).
            For assignment / rostering use cases where each (source, sink)
            pair should be matched at most once, set explicitly to 1.
    """

    source: str
    target: str
    cost: float
    capacity: Optional[int] = None


@dataclass
class MinCostFlowInstance:
    """A bipartite min-cost flow instance.

    Sources have positive supply, sinks have negative supply. Edges run
    from sources to sinks (this is the bipartite restriction; transshipment
    is deferred to a later release). Total supply must equal total demand
    for feasibility.

    Attributes:
        sources: list of FlowNode with supply > 0.
        sinks: list of FlowNode with supply < 0.
        edges: list of FlowEdge (source.name -> sink.name).
        name: optional display name.
    """

    sources: List[FlowNode]
    sinks: List[FlowNode]
    edges: List[FlowEdge]
    name: str = ""

    def __post_init__(self) -> None:
        for n in self.sources:
            if n.supply <= 0:
                raise ValueError(
                    f"source {n.name!r} has supply <= 0; sources require positive supply"
                )
        for n in self.sinks:
            if n.supply >= 0:
                raise ValueError(
                    f"sink {n.name!r} has supply >= 0; sinks require negative supply"
                )
        source_names = {n.name for n in self.sources}
        sink_names = {n.name for n in self.sinks}
        for e in self.edges:
            if e.source not in source_names:
                raise ValueError(f"edge source {e.source!r} not in sources")
            if e.target not in sink_names:
                raise ValueError(f"edge target {e.target!r} not in sinks")

    @property
    def total_supply(self) -> int:
        return sum(n.supply for n in self.sources)

    @property
    def total_demand(self) -> int:
        return -sum(n.supply for n in self.sinks)


@dataclass
class MinCostFlowResult:
    """Result of solving a MinCostFlowInstance.

    Attributes:
        min_cost: minimum total cost (math.inf if infeasible).
        flow: dict mapping (source_name, sink_name) -> flow value (integer).
            Only edges with positive flow appear.
        feasible: True iff a flow meeting all supplies and demands exists.
        n_sources: number of source nodes.
        n_sinks: number of sink nodes.
        total_supply: total supply across all sources.
        total_demand: total demand across all sinks.
    """

    min_cost: float
    flow: Dict[Tuple[str, str], int]
    feasible: bool
    n_sources: int
    n_sinks: int
    total_supply: int
    total_demand: int


# ---------------------------------------------------------------------------
# min_cost_flow: bipartite reduction to min_cost_schedule
# ---------------------------------------------------------------------------


def min_cost_flow(instance: MinCostFlowInstance) -> MinCostFlowResult:
    """Solve a bipartite min-cost flow instance.

    Dispatch (v0.2.0a11):

    - **Capacity-unconstrained** (every edge's capacity is ≥ min(source_supply,
      sink_demand) for the edge's endpoints): use the v0.2.0a10 token reduction
      to Hungarian via `min_cost_schedule`. Fast, no external dependencies.
    - **Capacity-constrained** (at least one edge has capacity < either its
      source's supply or its sink's demand): delegate to NetworkX's
      `min_cost_flow`. NetworkX is the optional dep from v0.2.0a4; install
      via `pip install holant-tools[networkx]`. Falls back to a clear
      ImportError if NetworkX is missing.

    The dispatch is transparent: callers don't need to know which path is
    used. The result is identical.

    Args:
        instance: MinCostFlowInstance with sources, sinks, and edges.

    Returns:
        MinCostFlowResult with the min cost, per-edge flow, and feasibility flag.
    """
    if instance.total_supply != instance.total_demand:
        return MinCostFlowResult(
            min_cost=math.inf,
            flow={},
            feasible=False,
            n_sources=len(instance.sources),
            n_sinks=len(instance.sinks),
            total_supply=instance.total_supply,
            total_demand=instance.total_demand,
        )

    if not instance.sources or not instance.sinks:
        return MinCostFlowResult(
            min_cost=0.0, flow={}, feasible=True,
            n_sources=len(instance.sources), n_sinks=len(instance.sinks),
            total_supply=0, total_demand=0,
        )

    # Determine whether capacity constraints are binding on any edge.
    src_by_name = {s.name: s for s in instance.sources}
    sink_by_name = {s.name: s for s in instance.sinks}
    capacity_constrained = False
    for e in instance.edges:
        if e.capacity is None:
            continue  # unlimited capacity -- never binding
        max_useful = min(src_by_name[e.source].supply, -sink_by_name[e.target].supply)
        if e.capacity < max_useful:
            capacity_constrained = True
            break

    if capacity_constrained:
        return _min_cost_flow_networkx(instance)
    return _min_cost_flow_token_reduction(instance)


def _min_cost_flow_token_reduction(instance: MinCostFlowInstance) -> MinCostFlowResult:
    """Token-reduction path: Hungarian via min_cost_schedule.

    The reduction (used when every edge's capacity is unlimited or weakly
    binding, so the flow on each edge is governed by source supply / sink
    demand rather than edge capacity):

      - Each unit of supply at source S becomes a "supply token" -- a job
        named "__token__S#k" in a synthetic SchedulingInstance.
      - Each sink T with demand t becomes a Machine of capacity t (so the
        scheduling-instance compiler creates t "slots" on that machine,
        each absorbing one unit of demand).
      - The cost of matching supply-token S#k to a slot on machine T is the
        cost of the underlying (S, T) edge.

    Hungarian (via `min_cost_schedule` -> `pfaffian(..., semiring=...)`)
    solves the resulting bipartite token assignment. We then decode the
    per-(supply_token, demand_slot) assignment back into per-(S, T) flow
    values by counting tokens.

    Caveat: this path does NOT enforce per-edge capacity. Callers must
    ensure capacities are not binding (the public `min_cost_flow` dispatch
    detects this and routes here only when safe; otherwise it routes to
    `_min_cost_flow_networkx`, which uses NetworkX's `min_cost_flow` and
    respects capacities).
    """
    supply_tokens: List[Tuple[str, int]] = []
    for src in instance.sources:
        for unit in range(src.supply):
            supply_tokens.append((src.name, unit))

    edge_lookup: Dict[Tuple[str, str], Tuple[float, int]] = {}
    for e in instance.edges:
        edge_lookup[(e.source, e.target)] = (e.cost, e.capacity)

    jobs = [Job(name=f"__token__{src_name}#{unit}") for (src_name, unit) in supply_tokens]
    machines = [
        Machine(name=sink.name, capacity=-sink.supply)
        for sink in instance.sinks
    ]
    sched_inst = SchedulingInstance(
        jobs=jobs, machines=machines, name=instance.name or "min_cost_flow",
    )

    job_to_src: Dict[str, str] = {}
    for (src_name, unit) in supply_tokens:
        job_to_src[f"__token__{src_name}#{unit}"] = src_name

    def cost_fn(job: Job, machine: Machine, slot_idx: int) -> float:
        src = job_to_src[job.name]
        sink = machine.name
        edge = edge_lookup.get((src, sink))
        if edge is None:
            return math.inf
        return float(edge[0])

    sched_result = min_cost_schedule(sched_inst, cost_fn)

    if not sched_result.feasible:
        return MinCostFlowResult(
            min_cost=math.inf, flow={}, feasible=False,
            n_sources=len(instance.sources), n_sinks=len(instance.sinks),
            total_supply=instance.total_supply,
            total_demand=instance.total_demand,
        )

    flow: Dict[Tuple[str, str], int] = {}
    for job_name, (sink_name, _slot) in sched_result.schedule.items():
        src = job_to_src[job_name]
        flow[(src, sink_name)] = flow.get((src, sink_name), 0) + 1

    return MinCostFlowResult(
        min_cost=sched_result.min_cost,
        flow=flow,
        feasible=True,
        n_sources=len(instance.sources),
        n_sinks=len(instance.sinks),
        total_supply=instance.total_supply,
        total_demand=instance.total_demand,
    )


def _min_cost_flow_networkx(instance: MinCostFlowInstance) -> MinCostFlowResult:
    """NetworkX path: respects edge capacities. Requires `pip install holant-tools[networkx]`."""
    try:
        import networkx as nx
    except ImportError as e:
        raise ImportError(
            "min_cost_flow with capacity-constrained edges requires networkx. "
            "Install via: pip install 'holant-tools[networkx]'. "
            "(Without capacity constraints, the token-reduction path requires no external deps.)"
        ) from e

    G = nx.DiGraph()
    for src in instance.sources:
        G.add_node(src.name, demand=-src.supply)  # NetworkX convention: demand < 0 for supply nodes
    for sink in instance.sinks:
        G.add_node(sink.name, demand=-sink.supply)  # sink.supply < 0; demand = -sink.supply > 0

    for e in instance.edges:
        if math.isfinite(e.cost):
            G.add_edge(
                e.source, e.target,
                capacity=e.capacity,
                weight=int(round(e.cost)) if isinstance(e.cost, int) or e.cost == int(e.cost)
                else e.cost,
            )

    try:
        flow_dict = nx.min_cost_flow(G)
    except nx.NetworkXUnfeasible:
        return MinCostFlowResult(
            min_cost=math.inf, flow={}, feasible=False,
            n_sources=len(instance.sources), n_sinks=len(instance.sinks),
            total_supply=instance.total_supply,
            total_demand=instance.total_demand,
        )

    flow: Dict[Tuple[str, str], int] = {}
    total_cost = 0.0
    for src, targets in flow_dict.items():
        for tgt, units in targets.items():
            if units > 0:
                flow[(src, tgt)] = units
                edge_cost = next(
                    e.cost for e in instance.edges
                    if e.source == src and e.target == tgt
                )
                total_cost += float(edge_cost) * units

    return MinCostFlowResult(
        min_cost=total_cost,
        flow=flow,
        feasible=True,
        n_sources=len(instance.sources),
        n_sinks=len(instance.sinks),
        total_supply=instance.total_supply,
        total_demand=instance.total_demand,
    )


# ---------------------------------------------------------------------------
# max_flow_value: feasibility / capacity check via unit-cost reduction
# ---------------------------------------------------------------------------


def max_flow_value(instance: MinCostFlowInstance) -> int:
    """Return the maximum total flow achievable from sources to sinks.

    Sets all edge costs to 0 internally so the Hungarian dispatch finds the
    largest matching subject to the capacity/supply/demand structure.
    Returns the number of matched (supply_token, demand_token) pairs.

    Useful for **feasibility checking** before calling min_cost_flow: if
    max_flow_value < min(total_supply, total_demand), the instance is
    structurally infeasible (no flow meeting all supplies/demands exists).

    Args:
        instance: MinCostFlowInstance.

    Returns:
        Max integer flow value (number of unit-flow paths).
    """
    # Build a zero-cost variant and solve.
    zero_edges = [FlowEdge(source=e.source, target=e.target, cost=0.0, capacity=e.capacity)
                  for e in instance.edges]
    # For max-flow, we want as many tokens matched as possible regardless of cost.
    # If supply != demand, we pad the smaller side with dummies (cost 0, no
    # contribution) so the matching can complete.
    supply = instance.total_supply
    demand = instance.total_demand
    if supply == demand:
        zero_instance = MinCostFlowInstance(
            sources=instance.sources, sinks=instance.sinks, edges=zero_edges,
            name=f"{instance.name}__max_flow",
        )
        result = min_cost_flow(zero_instance)
        if not result.feasible:
            return 0
        return sum(result.flow.values())
    # Supply != demand: pad with a dummy on the smaller side.
    if supply < demand:
        padded_sources = list(instance.sources) + [
            FlowNode(name="__padding_source__", supply=demand - supply)
        ]
        padded_edges = list(zero_edges) + [
            FlowEdge(source="__padding_source__", target=sink.name, cost=0.0,
                     capacity=demand)
            for sink in instance.sinks
        ]
        padded = MinCostFlowInstance(
            sources=padded_sources, sinks=instance.sinks, edges=padded_edges,
            name=f"{instance.name}__max_flow_pad",
        )
        result = min_cost_flow(padded)
        if not result.feasible:
            return 0
        # Count only edges from real sources.
        return sum(v for (src, sink), v in result.flow.items()
                   if src != "__padding_source__")
    # demand < supply
    padded_sinks = list(instance.sinks) + [
        FlowNode(name="__padding_sink__", supply=-(supply - demand))
    ]
    padded_edges = list(zero_edges) + [
        FlowEdge(source=src.name, target="__padding_sink__", cost=0.0, capacity=supply)
        for src in instance.sources
    ]
    padded = MinCostFlowInstance(
        sources=instance.sources, sinks=padded_sinks, edges=padded_edges,
        name=f"{instance.name}__max_flow_pad",
    )
    result = min_cost_flow(padded)
    if not result.feasible:
        return 0
    return sum(v for (src, sink), v in result.flow.items()
               if sink != "__padding_sink__")
