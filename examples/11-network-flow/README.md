# 11 — Network flow: transportation, assignment, bipartite supply/demand

**v0.2.0a10.** The first non-scheduling domain module. Re-exposes the v0.2.0a6 + v0.2.0a9 kernel + scheduling primitives in network-flow vocabulary — sources, sinks, edges with capacities and costs — for users who think in transportation/assignment/supply-demand terms.

## What's here

- `transportation_problem.py` — 3 factories × 4 warehouses classical transportation problem. Total supply = total demand = 45 units; cost matrix produces a non-trivial optimal flow at exactly $397.

## Architecture

```
MinCostFlowInstance(sources, sinks, edges)
        │
        ▼  (supply-token / demand-token reduction)
SchedulingInstance(jobs=supply_tokens, machines=sinks_with_capacity)
        │
        ▼  min_cost_schedule  (v0.2.0a6 + v0.2.0a9 restrictions)
schedule + cost
        │
        ▼  (decode tokens back to per-edge flow)
MinCostFlowResult(min_cost, flow_per_edge, feasible)
```

The kernel under both vocabularies is the **same Hungarian dispatch** from v0.2.0a3.

## API at a glance

```python
from holant_tools.network_flow import (
    FlowNode, FlowEdge, MinCostFlowInstance, min_cost_flow, max_flow_value,
)

instance = MinCostFlowInstance(
    sources=[FlowNode("F1", supply=10), FlowNode("F2", supply=15)],
    sinks=[FlowNode("W1", supply=-12), FlowNode("W2", supply=-13)],
    edges=[
        FlowEdge("F1", "W1", cost=5),
        FlowEdge("F1", "W2", cost=8),
        FlowEdge("F2", "W1", cost=9),
        FlowEdge("F2", "W2", cost=6),
    ],
)

result = min_cost_flow(instance)
print(result.min_cost)       # exact total cost
print(result.flow)           # {("F1", "W1"): 10, ("F2", "W1"): 2, ("F2", "W2"): 13}
print(result.feasible)       # True iff total_supply == total_demand and a valid flow exists
```

## Scope (v0.2.0a10)

| Capability | Status |
|---|---|
| Bipartite supply-demand min-cost flow | ✅ via `min_cost_flow` |
| Per-edge capacities | ✅ (defaults to 1) |
| `math.inf` cost = forbidden edge | ✅ |
| Max-flow value (feasibility check) | ✅ via `max_flow_value` |
| Empty / zero-flow edge cases | ✅ |
| Mismatched supply ≠ demand → infeasible | ✅ |
| **Transshipment nodes** (intermediate flow) | ❌ deferred (use NetworkX directly) |
| **Non-bipartite directed flow on arbitrary DAG** | ❌ deferred (use NetworkX directly) |
| **Fractional flows** | ❌ N/A (LP relaxation of integer flow is integral by total-unimodularity) |

For the bipartite case (the case where the framework's Hungarian-backed structural advantage applies), this module is the domain-natural API. For transshipment / general DAG / fractional flow, use `networkx.min_cost_flow` directly — those problems don't gain from the framework's structural specialisation.

## Real-world problem families this covers

- **Transportation problem** (factories → warehouses, ports → distribution centres)
- **Assignment problem** (workers → tasks, students → projects)
- **Bipartite matching with capacities** (interview scheduling, room allocation)
- **Simple supply-chain optimisation** when the network is bipartite
- **MDM entity-resolution with cardinality constraints** (see admissibility-geometry's `notes/potential_use_cases_from_theorem_6_1.md` §3)
- **Bipartite resource allocation** with per-edge restrictions

## Honest scope vs commercial OR tools

| Tool | What it does | When `holant_tools.network_flow` is preferable |
|---|---|---|
| `scipy.optimize.linear_sum_assignment` | Square assignment, C-fast | When you need a tropical-Holant-conformant API (counting + optimisation under unified semiring choice) |
| `networkx.min_cost_flow` | General DiGraph min-cost flow | (a) bipartite-with-restrictions cases where v0.2.0a9's API is more natural, (b) when you want the framework's structural diagnostics |
| OR-Tools / Gurobi | Full CSP / MIP | When the bipartite subset suffices; we avoid the general-CSP overhead |
| Custom Hungarian implementations | The same algorithm | When you want it bundled with counting, structural diagnostics, encoding selection |

The framework's contribution isn't a new algorithm — it's that the same kernel handles counting, optimisation, structural diagnostics, and encoding-selection presolve under a unified algebraic framework.
