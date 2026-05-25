"""Transportation problem via the network_flow domain module.

v0.2.0a10. Demonstrates the first non-scheduling domain module that re-exposes
the v0.2 kernel + scheduling primitives in network-flow vocabulary.

Setup: a small classical transportation problem. Three factories produce
goods; four warehouses demand goods. Each factory-warehouse pair has a
per-unit shipping cost. Find the cheapest way to move all goods from
factories to warehouses such that every factory's supply is exhausted and
every warehouse's demand is met.

This is a textbook OR problem. Under the hood, it reduces to bipartite
min-cost assignment of supply-tokens (units of supply from each factory)
to demand-tokens (units of demand at each warehouse), which our v0.2.0a6
+ v0.2.0a9 pipeline solves in polynomial time via Hungarian.

The point: same kernel, different vocabulary. Practitioners thinking in
factories/warehouses don't need to translate to jobs/machines first.
"""

import sys

from holant_tools.network_flow import (
    FlowNode,
    FlowEdge,
    MinCostFlowInstance,
    min_cost_flow,
    max_flow_value,
)


def main() -> int:
    print("Transportation problem: 3 factories, 4 warehouses")
    print("=" * 60)
    print()

    # Supplies at factories
    sources = [
        FlowNode(name="F1", supply=10),
        FlowNode(name="F2", supply=15),
        FlowNode(name="F3", supply=20),
    ]

    # Demands at warehouses (negative supply = sink)
    sinks = [
        FlowNode(name="W1", supply=-15),
        FlowNode(name="W2", supply=-10),
        FlowNode(name="W3", supply=-12),
        FlowNode(name="W4", supply=-8),
    ]

    # Cost matrix (cost per unit shipped)
    cost_matrix = {
        ("F1", "W1"): 8, ("F1", "W2"): 6, ("F1", "W3"): 10, ("F1", "W4"): 9,
        ("F2", "W1"): 9, ("F2", "W2"): 12, ("F2", "W3"): 13, ("F2", "W4"): 7,
        ("F3", "W1"): 14, ("F3", "W2"): 9, ("F3", "W3"): 16, ("F3", "W4"): 5,
    }

    # Edges with capacities matching the largest demand (so any single edge
    # can carry an entire delivery if optimal).
    max_cap = max(-s.supply for s in sinks)
    edges = [
        FlowEdge(source=src, target=tgt, cost=c, capacity=max_cap)
        for (src, tgt), c in cost_matrix.items()
    ]

    instance = MinCostFlowInstance(
        sources=sources, sinks=sinks, edges=edges, name="3x4-transport",
    )

    print("Supplies:")
    for s in sources:
        print(f"  {s.name}: {s.supply} units")
    print(f"Total supply: {instance.total_supply}")
    print()

    print("Demands:")
    for d in sinks:
        print(f"  {d.name}: {-d.supply} units")
    print(f"Total demand: {instance.total_demand}")
    print()

    print("Cost matrix (per unit):")
    src_names = [s.name for s in sources]
    sink_names = [s.name for s in sinks]
    print("       " + "  ".join(f"{n:>4}" for n in sink_names))
    for src in src_names:
        row = "  ".join(f"{cost_matrix[(src, sink)]:>4}" for sink in sink_names)
        print(f"  {src}:  " + row)
    print()

    # Quick feasibility check
    max_flow = max_flow_value(instance)
    print(f"max_flow_value: {max_flow} (should equal total supply = {instance.total_supply})")
    print()

    # Solve
    result = min_cost_flow(instance)

    if not result.feasible:
        print("INFEASIBLE")
        return 1

    print(f"Minimum total transportation cost: {result.min_cost}")
    print()
    print("Optimal flow:")
    for (src, tgt), flow in sorted(result.flow.items()):
        unit_cost = cost_matrix[(src, tgt)]
        line_total = unit_cost * flow
        print(f"  {src} -> {tgt}: {flow} units * ${unit_cost} = ${line_total}")
    print()
    print("Notes:")
    print("  - Result is EXACT (not an approximation).")
    print("  - Same kernel as min_cost_schedule -- Hungarian under the hood.")
    print("  - Complexity polynomial in (n_factories, n_warehouses, total_supply).")
    print("  - The same MinCostFlowInstance can model: assignment, bipartite matching,")
    print("    classical transportation, simple supply-chain routing, MDM dedup with")
    print("    capacity constraints, etc.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
