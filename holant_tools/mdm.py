"""Master Data Management (MDM) entity-resolution domain module.

v0.2.0a12. Third non-scheduling domain module. The natural commercial fit
for the polynomial-time exact-counting + exact-optimisation capability:
regulatory MDM where entity-resolution decisions have hard cardinality
constraints (e.g., "each person can have at most one account of type X
across all records identifying that person").

The MDM problem in our formulation:

  - A set of source records (e.g., customer database rows).
  - A set of candidate canonical entity IDs (each one a "merge target").
  - A similarity function: similarity(record, entity_candidate) -> cost
    (or math.inf if record cannot belong to entity_candidate).
  - Per-entity cardinality cap: each entity_candidate can absorb at most
    `capacity` records (typically 1 for strict dedup, > 1 for relaxed).

The output: an exact minimum-cost assignment of records to entity_candidates,
respecting the cardinality cap. This is the optimal merge under the given
similarity model.

Architecture:

  MDMInstance(records, entity_candidates)
        |
        v  (build sources, sinks, edges)
  MinCostFlowInstance: records -> supply nodes (supply = 1, each record
                                                 belongs to exactly one entity);
                       entity_candidates -> sink nodes (demand = capacity).
                       Edges with cost = similarity_fn(record, candidate),
                       or omitted if similarity is +inf (incompatible).
        |
        v  min_cost_flow (v0.2.0a10, NetworkX path for capacity-bounded edges)
  MDMResult(assignment: {record_name: entity_id}, min_cost, feasible)

The kernel is the same Hungarian / Edmonds dispatch as v0.2.0a3-a4.
v0.2.0a12 provides the MDM-natural API on top.

Honest scope:

- **Strict cardinality** is enforced exactly (regulatory use case). The
  result is the optimal assignment respecting the per-entity cap; if more
  records exist than the total cap allows, the result is infeasible
  (the user must either increase the cap or expand the candidate set).
- **Pairwise transitivity** of the dedup relation is NOT enforced. A
  record can only be merged with at most one canonical entity; we do not
  check that the resulting entity-groupings are consistent with a
  pre-supplied dedup graph. (For that, the user pre-processes the dedup
  graph to canonical-form candidates before invoking this module.)
- **No probabilistic / Bayesian similarity model.** The similarity_fn is
  a deterministic cost function. Stochastic models (probabilistic dedup
  via likelihood ratios) are encoded by the user as the cost.

Author: Edward Chalk (sapientronic.ai), 2026-05-25.
"""

from __future__ import annotations
import math
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional, Set

from .network_flow import (
    FlowNode,
    FlowEdge,
    MinCostFlowInstance,
    min_cost_flow,
)


@dataclass
class Record:
    """A source record to be resolved to a canonical entity.

    Attributes:
        name: unique record identifier (e.g., "CUST_12345").
        features: opaque dict of attribute values used by the similarity
            function. The MDM module does not interpret features; the
            user's similarity_fn does.
    """

    name: str
    features: Dict[str, Any] = field(default_factory=dict)


@dataclass
class EntityCandidate:
    """A canonical entity to which records may be assigned.

    Attributes:
        id: unique canonical entity identifier (e.g., "PERSON_001").
        capacity: maximum number of records that may resolve to this
            entity. Default 1 (strict dedup; each canonical entity has
            exactly one record). > 1 for relaxed dedup (entity groups).
    """

    id: str
    capacity: int = 1


@dataclass
class MDMInstance:
    """An entity-resolution / MDM instance.

    Attributes:
        records: list of Record.
        entity_candidates: list of EntityCandidate.
        name: optional display name.
    """

    records: List[Record]
    entity_candidates: List[EntityCandidate]
    name: str = ""

    def __post_init__(self) -> None:
        rec_names = [r.name for r in self.records]
        if len(set(rec_names)) != len(rec_names):
            raise ValueError("record names must be unique")
        ent_ids = [e.id for e in self.entity_candidates]
        if len(set(ent_ids)) != len(ent_ids):
            raise ValueError("entity_candidate ids must be unique")

    @property
    def total_capacity(self) -> int:
        return sum(c.capacity for c in self.entity_candidates)


@dataclass
class MDMResult:
    """Result of solving an MDMInstance.

    Attributes:
        min_cost: minimum total similarity cost (math.inf if infeasible).
        assignment: dict mapping record_name -> entity_id. Empty if
            infeasible.
        feasible: True iff every record is assigned to some entity
            candidate (within cardinality caps).
        entity_groups: dict mapping entity_id -> list of record_names
            resolved to that entity. Records resolving to the same entity
            form a "match group" in the dedup output.
        n_records: number of records in the instance.
        n_candidates: number of entity candidates.
        total_capacity: sum of capacities across all candidates.
    """

    min_cost: float
    assignment: Dict[str, str]
    feasible: bool
    entity_groups: Dict[str, List[str]]
    n_records: int
    n_candidates: int
    total_capacity: int


def min_cost_dedup(
    instance: MDMInstance,
    similarity_fn: Callable[[Record, EntityCandidate], float],
) -> MDMResult:
    """End-to-end min-cost entity resolution.

    Each record is assigned to exactly one entity candidate; each candidate
    absorbs at most its capacity worth of records. Total cost is the sum
    of similarity_fn over the assignments; the framework returns the
    assignment minimising this.

    Args:
        instance: MDMInstance.
        similarity_fn: callable (record, candidate) -> cost. Lower cost =
            higher similarity. Use math.inf for incompatible (record,
            candidate) pairs (e.g., schema-incompatible, blacklisted).

    Returns:
        MDMResult with min_cost, per-record assignment, per-entity groups,
        and feasibility flag.
    """
    n_records = len(instance.records)
    total_cap = instance.total_capacity

    if n_records == 0:
        return MDMResult(
            min_cost=0.0, assignment={}, feasible=True, entity_groups={},
            n_records=0, n_candidates=len(instance.entity_candidates),
            total_capacity=total_cap,
        )

    if total_cap < n_records:
        # Not enough entity-candidate capacity to absorb all records.
        return MDMResult(
            min_cost=math.inf, assignment={}, feasible=False, entity_groups={},
            n_records=n_records, n_candidates=len(instance.entity_candidates),
            total_capacity=total_cap,
        )

    # ------------------------------------------------------------------
    # Reduction to min_cost_flow.
    #
    # Each record produces exactly one unit of supply (one record = one
    # entity assignment). Each entity candidate is a sink with demand =
    # capacity (= the regulatory cap on how many records may resolve to
    # this canonical entity).
    #
    # Per-record-to-candidate edges have capacity 1 (each record contributes
    # at most one unit to any given candidate) and cost = similarity_fn.
    # Lower similarity_fn = better match (these are *distances*, not
    # similarities-as-correlation).
    #
    # If total_capacity > n_records, we add a "filler" supply source so the
    # flow can complete (min_cost_flow requires supply == demand). The
    # filler edges have cost 0 and absorb surplus capacity at the entity
    # sinks; we strip filler from the final assignment.
    # ------------------------------------------------------------------
    sources = [FlowNode(name=r.name, supply=1) for r in instance.records]
    sinks = [
        FlowNode(name=c.id, supply=-c.capacity)
        for c in instance.entity_candidates
    ]

    # Pad capacity if total > n_records (some entities won't be fully filled).
    extra = total_cap - n_records
    if extra > 0:
        # We need supply == demand for the flow. The cleanest way: cap each
        # entity at the actual count of records assigned via the matching.
        # But we want EVERY record assigned; if total capacity > records,
        # some entities will simply be under-filled.
        # We model this by adding a dummy source that supplies `extra` units
        # of "filler" at zero cost to every entity (so unused capacity is
        # absorbed by the dummy, not by real records).
        sources.append(FlowNode(name="__mdm_filler__", supply=extra))

    edges: List[FlowEdge] = []
    for record in instance.records:
        for candidate in instance.entity_candidates:
            c = float(similarity_fn(record, candidate))
            if math.isfinite(c):
                edges.append(FlowEdge(
                    source=record.name, target=candidate.id, cost=c, capacity=1,
                ))
    if extra > 0:
        for candidate in instance.entity_candidates:
            edges.append(FlowEdge(
                source="__mdm_filler__", target=candidate.id, cost=0.0,
                capacity=candidate.capacity,
            ))

    flow_instance = MinCostFlowInstance(
        sources=sources, sinks=sinks, edges=edges,
        name=instance.name or "mdm",
    )
    flow_result = min_cost_flow(flow_instance)

    if not flow_result.feasible:
        return MDMResult(
            min_cost=math.inf, assignment={}, feasible=False, entity_groups={},
            n_records=n_records, n_candidates=len(instance.entity_candidates),
            total_capacity=total_cap,
        )

    # Decode: assignment[record_name] = entity_id.
    assignment: Dict[str, str] = {}
    entity_groups: Dict[str, List[str]] = {c.id: [] for c in instance.entity_candidates}
    for (src, tgt), units in flow_result.flow.items():
        if src == "__mdm_filler__":
            continue
        if units >= 1:
            assignment[src] = tgt
            entity_groups[tgt].append(src)

    # Cost of the real assignment excludes filler contributions (filler cost is 0).
    real_cost = 0.0
    for r_name, e_id in assignment.items():
        record = next(r for r in instance.records if r.name == r_name)
        candidate = next(c for c in instance.entity_candidates if c.id == e_id)
        real_cost += float(similarity_fn(record, candidate))

    return MDMResult(
        min_cost=real_cost,
        assignment=assignment,
        feasible=True,
        entity_groups={k: v for k, v in entity_groups.items() if v},
        n_records=n_records,
        n_candidates=len(instance.entity_candidates),
        total_capacity=total_cap,
    )
