r"""Scheduling adapter: from scheduling-instance descriptions to Holant signatures.

This module is the first step of the empirical-validation project sketched
in `examples/07-structural-fingerprint/README.md`. It converts a
scheduling instance (jobs, machines, capacities, precedence constraints)
into the corresponding Holant configuration (a list of signature +
variable-list pairs), then lifts the v0.1.5 four-coordinate apparatus to
instance-level structural analysis.

## Scope (first cut)

Captures the natural HPC-batch-scheduling primitives:

- **Jobs** with a name (and optionally a processor requirement, walltime,
  priority, deadline -- not all used by every compilation).
- **Machines** with a capacity (number of jobs that can run concurrently).
- **Precedence constraints**: ordered pairs (before_job, after_job).
- **Exclusions**: unordered pairs (job_a, job_b) that cannot share a machine.

The compilation produces the standard bipartite-assignment encoding:

- Variables: x_{j, m} = "is job j assigned to machine m?"  (binary)
- For each job j: EXACT_1 on its row (x_{j, 1}, ..., x_{j, M})
  -- each job assigned to exactly one machine.
- For each machine m: AT_MOST_capacity_m on its column
  (x_{1, m}, ..., x_{N, m})  -- capacity bound per machine.
- (Precedence and exclusions deferred to a follow-up; they need an
  additional time-slot variable and the constraint hypergraph
  representation that goes with it.)

## What the adapter produces

`compile_to_holant(instance)` returns a `CompiledInstance` with:

- `signatures`: list of (Signature, variable_index_list) pairs.
- `variables`: the global ordered list of (job, machine) variable names.
- The constraint hypergraph is implicit in the variable-index lists.

`instance_coordinates(instance)` lifts the four v0.1.5 coordinates to
instance-level statistics:

- Per-signature matchgate ranks and an aggregate `max_rank`.
- Field-extension distance of the distinct-signature set.
- Sub-signature coverage (per-signature and aggregate).
- (Genus extraction is deferred -- requires constraint hypergraph
  embedding logic that is a separate research thread.)

## Honest scope

- This adapter handles the **bipartite-assignment-with-capacity** family.
  Precedence DAGs, deadlines, gang scheduling, and modular / cyclic
  structure are documented in the data model but not yet compiled to
  Holant. Adding each is a focused engineering step.

- The Cai-Lu single-chart limitation propagates through. EXACT_1 (job
  assignment) and AT_MOST_k (capacity) both have Forms with realising
  bases involving zero entries, which the v0.2 chart misses. The
  field-extension distance therefore commonly reports "exceeds_max" for
  configurations of these primitives -- a chart-coverage artefact, not
  a genuine non-realisability. The matchgate-rank and coverage
  coordinates are chart-independent and unaffected.

- This is **not** a SLURM / AMPL / MiniZinc parser. Building a parser
  for any of those is a separate engineering step that takes this
  module's `SchedulingInstance` as the intermediate representation.
"""

from __future__ import annotations
import math
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Tuple

from .signatures import Signature
from .matchgate_rank import matchgate_rank, MatchgateRankResult
from .srp_solver import field_extension_distance, FieldExtensionDistanceResult
from .coverage import signature_coverage, configuration_coverage, ConfigurationCoverageResult


# ---------------------------------------------------------------------------
# Scheduling-instance data model
# ---------------------------------------------------------------------------


@dataclass
class Job:
    """A schedulable job.

    Attributes:
        name: identifier (e.g., "J1", "compile-suite").
        processors: number of processors / resource units the job needs.
            Not all compilations use this; the bipartite-assignment-with-
            capacity encoding treats each job as consuming 1 resource
            unit on its assigned machine.
        walltime: optional walltime estimate (seconds). Informational
            unless a time-slot compilation is used.
        priority: optional priority tag (informational).
        deadline: optional deadline (seconds from t=0). Informational.
    """

    name: str
    processors: int = 1
    walltime: Optional[float] = None
    priority: Optional[int] = None
    deadline: Optional[float] = None


@dataclass
class Machine:
    """A compute resource that runs jobs.

    Attributes:
        name: identifier (e.g., "M1", "gpu-node-2").
        capacity: number of jobs that can run on this machine concurrently
            (the resource-unit budget in the bipartite-assignment-with-
            capacity encoding). For the simplest "one job per machine"
            problem, capacity = 1.
    """

    name: str
    capacity: int = 1


@dataclass
class SchedulingInstance:
    """A scheduling instance: jobs, machines, optional constraints.

    The bipartite-assignment-with-capacity compilation uses `jobs`,
    `machines`, and per-machine capacities directly. Precedence and
    exclusions are recorded but not yet compiled to Holant.

    Attributes:
        jobs: ordered list of Job objects.
        machines: ordered list of Machine objects.
        precedence: optional list of (before_job_name, after_job_name)
            pairs. Recorded; not yet compiled (needs time-slot variables).
        exclusions: optional list of (job_a_name, job_b_name) pairs that
            cannot share a machine. Recorded; not yet compiled (needs a
            dedicated NAND-style signature per pair).
        name: optional instance display name.
    """

    jobs: List[Job]
    machines: List[Machine]
    precedence: List[Tuple[str, str]] = field(default_factory=list)
    exclusions: List[Tuple[str, str]] = field(default_factory=list)
    name: str = ""

    def __post_init__(self):
        # Validate uniqueness of names
        job_names = [j.name for j in self.jobs]
        machine_names = [m.name for m in self.machines]
        if len(set(job_names)) != len(job_names):
            raise ValueError(f"duplicate job names: {job_names}")
        if len(set(machine_names)) != len(machine_names):
            raise ValueError(f"duplicate machine names: {machine_names}")

    @property
    def num_variables(self) -> int:
        """Number of (job, machine) binary variables."""
        return len(self.jobs) * len(self.machines)

    def variable_index(self, job_name: str, machine_name: str) -> int:
        """Return the canonical index of the x_{job, machine} variable."""
        job_idx = next(i for i, j in enumerate(self.jobs) if j.name == job_name)
        machine_idx = next(i for i, m in enumerate(self.machines) if m.name == machine_name)
        return job_idx * len(self.machines) + machine_idx

    def variable_name(self, idx: int) -> str:
        n_machines = len(self.machines)
        job = self.jobs[idx // n_machines]
        machine = self.machines[idx % n_machines]
        return f"x[{job.name},{machine.name}]"


@dataclass
class CompiledInstance:
    """A scheduling instance compiled to a Holant configuration.

    Attributes:
        signatures: list of (Signature, variable_index_list) pairs. Each
            entry says "this signature applies to these variable indices".
        variables: ordered list of variable names (matches indices).
        instance_name: display name from the source SchedulingInstance.
        num_variables: total number of variables.
        compilation_notes: any informational notes from the compilation
            (e.g., "capacity > 1 produced rank-2 signature for machine M3").
    """

    signatures: List[Tuple[Signature, List[int]]]
    variables: List[str]
    instance_name: str = ""
    num_variables: int = 0
    compilation_notes: List[str] = field(default_factory=list)

    @property
    def distinct_signatures(self) -> List[Signature]:
        """Distinct signature objects appearing in the compilation."""
        seen = []
        for sig, _ in self.signatures:
            if not any(s.values == sig.values for s in seen):
                seen.append(sig)
        return seen


# ---------------------------------------------------------------------------
# Compilation: scheduling instance -> Holant configuration
# ---------------------------------------------------------------------------


def _exact_1_n(n: int) -> Signature:
    """Symmetric arity-n EXACT_1 signature: weight-w value = 1 iff w == 1."""
    return Signature(
        values=tuple(1 if w == 1 else 0 for w in range(n + 1)),
        kind="recognizer",
        name=f"EXACT_1_{n}",
    )


def _at_most_k_n(k: int, n: int) -> Signature:
    """Symmetric arity-n AT_MOST_k signature: weight-w value = 1 iff w <= k."""
    return Signature(
        values=tuple(1 if w <= k else 0 for w in range(n + 1)),
        kind="recognizer",
        name=f"AT_MOST_{k}_{n}",
    )


def compile_to_holant_time_slot(instance: SchedulingInstance) -> CompiledInstance:
    """Compile a SchedulingInstance using the TIME-SLOT encoding.

    This is the v0.1.9 *structural refinement* that empirically delivered
    the 28-orders-of-magnitude reduction on HPC2N scheduling instances
    (see `examples/09-swf-parser/` for the demonstration).

    Why time-slot beats bipartite-with-capacity
    -------------------------------------------

    The naive bipartite-with-capacity encoding (`compile_to_holant`) uses
    per-machine `AT_MOST_capacity` signatures. These have **matchgate
    rank = ceil(capacity/2) + 1**, growing with capacity, so the
    product-rank bound across M machines is exponential in capacity.

    The time-slot encoding unfolds each capacity-c machine into c
    individual slots, each with capacity 1. Now every per-slot signature
    is `AT_MOST_1` (matchgate rank 1 regardless of arity) and every
    per-job signature is `EXACT_1` (matchgate rank 1 regardless of arity).
    Product-rank bound collapses to 1 -- the polynomial-time evaluation
    becomes a single Pfaffian.

    This is an instance of the (alpha') viewing-frame / structural-
    diagnostic methodology: by changing the variable encoding, the
    matchgate-rank coordinate (one of the four structural-fingerprint
    coordinates) collapses to its minimum value, making the problem fall
    into the polynomial-time corner of the framework.

    Variable layout
    ---------------

    Variables: `x[job, slot]` where `slot` indexes the global pool of
    `sum(machine.capacity for machine in machines)` slots. Slots are
    ordered: machine 0's slots first (positions 0..cap_0-1), then
    machine 1's, etc. The global slot index is the temporal position for
    precedence-constraint compilation (later slot index = later in time).

    Signatures (both matchgate rank 1):
      - Per job j: `EXACT_1` on its row of all S slots
        (each job assigned to exactly one slot). Arity = S.
      - Per slot s: `AT_MOST_1` on its column of all N job variables
        (each slot accepts at most one job). Arity = N.

    Cost factorisation
    ------------------

    From (ceil(C/2))^M * poly(NM) for the bipartite-with-capacity encoding
    to 1 * poly(N*S) for the time-slot encoding. The structural
    improvement is the rank coordinate collapsing from O(C) to O(1) at
    the price of NMC variables instead of NM. For HPC instances with
    large C, this is the win that makes the problem tractable.

    Args:
        instance: a SchedulingInstance with per-machine capacities.

    Returns:
        CompiledInstance whose distinct_signatures are at most two
        (EXACT_1_S and AT_MOST_1_N), each of rank 1.
    """
    n_jobs = len(instance.jobs)
    if n_jobs == 0:
        return CompiledInstance(
            signatures=[],
            variables=[],
            instance_name=instance.name,
            num_variables=0,
            compilation_notes=["empty instance"],
        )

    # Build the slot pool: each machine of capacity c contributes c slots
    slot_descriptors: List[Tuple[str, int]] = []
    for machine in instance.machines:
        for s_idx in range(machine.capacity):
            slot_descriptors.append((machine.name, s_idx))
    n_slots = len(slot_descriptors)
    if n_slots == 0:
        return CompiledInstance(
            signatures=[],
            variables=[],
            instance_name=instance.name,
            num_variables=0,
            compilation_notes=["no slots (all machines have capacity 0)"],
        )

    # Variables: x[job_idx, slot_idx], laid out row-major (jobs * slots).
    variables = [
        f"x[{instance.jobs[j].name},{m_name}#{s_idx}]"
        for j in range(n_jobs)
        for (m_name, s_idx) in slot_descriptors
    ]

    signatures: List[Tuple[Signature, List[int]]] = []
    notes: List[str] = []

    # Per-job EXACT_1 over the full slot pool
    exact_1_S = _exact_1_n(n_slots)
    for job_idx in range(n_jobs):
        row_indices = [job_idx * n_slots + s for s in range(n_slots)]
        signatures.append((exact_1_S, row_indices))

    # Per-slot AT_MOST_1 over the N job variables for that slot
    at_most_1_N = _at_most_k_n(1, n_jobs)
    for s_idx in range(n_slots):
        col_indices = [j_idx * n_slots + s_idx for j_idx in range(n_jobs)]
        signatures.append((at_most_1_N, col_indices))

    notes.append(
        f"time-slot encoding: {n_jobs} jobs * {n_slots} slots = "
        f"{n_jobs * n_slots} variables. Per-signature ranks all 1."
    )

    # Build name->index lookup once, reused for precedence + exclusion.
    job_index = {j.name: i for i, j in enumerate(instance.jobs)}
    # Slot ordering: temporal position = slot index 0, 1, ..., n_slots - 1.
    # Two slots on the same machine are still distinct slot indices, so the
    # ordering is total. For precedence, "A before B" means A's slot has a
    # smaller index than B's slot.

    # Arity-2 NAND signature: (1, 1, 0). Matchgate rank 1. Used for
    # both precedence and exclusion constraint pairs.
    nand_2 = _at_most_k_n(1, 2)

    # Precedence: for each (before, after) pair, forbid configurations where
    # `before` lands on a slot whose index is >= `after`'s slot. Equivalently:
    # for every pair (s_a, s_b) with s_a >= s_b, NAND on (x[before, s_a], x[after, s_b]).
    n_precedence_compiled = 0
    n_precedence_skipped = 0
    for (before_name, after_name) in instance.precedence:
        if before_name not in job_index or after_name not in job_index:
            n_precedence_skipped += 1
            continue
        b_idx = job_index[before_name]
        a_idx = job_index[after_name]
        # s_a > s_b is the forbidden region. The s_a == s_b case
        # ("both jobs at the same slot") is already forbidden by the per-slot
        # AT_MOST_1_N signature, so we skip it to avoid redundant NANDs.
        for s_a in range(n_slots):
            for s_b in range(s_a):  # s_b < s_a, strict
                idx_b = b_idx * n_slots + s_a       # `before` at later slot s_a
                idx_a = a_idx * n_slots + s_b       # `after`  at earlier slot s_b
                signatures.append((nand_2, [idx_b, idx_a]))
                n_precedence_compiled += 1
    if instance.precedence:
        if n_precedence_compiled:
            notes.append(
                f"precedence: {len(instance.precedence)} edges compiled to "
                f"{n_precedence_compiled} arity-2 NAND signatures "
                f"(matchgate rank 1)."
            )
        if n_precedence_skipped:
            notes.append(
                f"precedence: {n_precedence_skipped} edges skipped "
                "(endpoint job not in instance)."
            )

    # Exclusions: jobs A and B cannot share a machine. For each excluded pair
    # and each machine, NAND on every (s_a, s_b) slot pair within that
    # machine's slot range, excluding same-slot (already handled by the
    # per-slot AT_MOST_1).
    n_exclusion_compiled = 0
    n_exclusion_skipped = 0
    # Compute machine slot ranges: machine i covers slots [start_i, start_i + cap_i).
    machine_ranges = []
    offset = 0
    for machine in instance.machines:
        machine_ranges.append((offset, offset + machine.capacity))
        offset += machine.capacity
    for (job_a_name, job_b_name) in instance.exclusions:
        if job_a_name not in job_index or job_b_name not in job_index:
            n_exclusion_skipped += 1
            continue
        a_idx = job_index[job_a_name]
        b_idx = job_index[job_b_name]
        for (start, end) in machine_ranges:
            for s_a in range(start, end):
                for s_b in range(start, end):
                    if s_a == s_b:
                        continue  # same-slot handled by per-slot AT_MOST_1
                    if a_idx == b_idx:
                        continue  # self-exclusion is meaningless
                    idx_a = a_idx * n_slots + s_a
                    idx_b = b_idx * n_slots + s_b
                    signatures.append((nand_2, [idx_a, idx_b]))
                    n_exclusion_compiled += 1
    if instance.exclusions:
        if n_exclusion_compiled:
            notes.append(
                f"exclusions: {len(instance.exclusions)} pairs compiled to "
                f"{n_exclusion_compiled} arity-2 NAND signatures "
                f"(matchgate rank 1)."
            )
        if n_exclusion_skipped:
            notes.append(
                f"exclusions: {n_exclusion_skipped} pairs skipped "
                "(endpoint job not in instance)."
            )

    return CompiledInstance(
        signatures=signatures,
        variables=variables,
        instance_name=instance.name,
        num_variables=n_jobs * n_slots,
        compilation_notes=notes,
    )


def compile_to_holant(instance: SchedulingInstance) -> CompiledInstance:
    """Compile a SchedulingInstance to a Holant configuration.

    Standard bipartite-assignment-with-capacity encoding:
      - Variables: x[job, machine], one per (job, machine) pair.
      - Per job: EXACT_1 on the row of variables (one machine per job).
      - Per machine: AT_MOST_capacity on the column of variables.

    Args:
        instance: a SchedulingInstance.

    Returns:
        CompiledInstance with signatures + variables + compilation notes.
    """
    n_jobs = len(instance.jobs)
    n_machines = len(instance.machines)

    variables = [
        instance.variable_name(i) for i in range(n_jobs * n_machines)
    ]

    signatures: List[Tuple[Signature, List[int]]] = []
    notes: List[str] = []

    # Per-job EXACT_1: each job assigned to exactly one machine.
    exact_1_sig = _exact_1_n(n_machines)
    for job_idx, job in enumerate(instance.jobs):
        row_indices = [job_idx * n_machines + m_idx for m_idx in range(n_machines)]
        signatures.append((exact_1_sig, row_indices))

    # Per-machine AT_MOST_capacity: each machine carries at most `capacity` jobs.
    for m_idx, machine in enumerate(instance.machines):
        col_indices = [j_idx * n_machines + m_idx for j_idx in range(n_jobs)]
        cap_sig = _at_most_k_n(machine.capacity, n_jobs)
        signatures.append((cap_sig, col_indices))
        # Flag non-trivial capacity signatures (rank > 1 expected).
        if machine.capacity >= n_jobs:
            # Vacuously satisfied: every assignment satisfies the bound.
            pass
        elif machine.capacity >= 2 and n_jobs >= 4:
            notes.append(
                f"machine {machine.name!r} cap={machine.capacity} on {n_jobs} jobs: "
                f"AT_MOST_{machine.capacity}_{n_jobs} (non-trivial; rank > 1 expected)"
            )

    # Exclusions: jobs A and B cannot share a machine. NAND_2 on
    # (x[A, m], x[B, m]) per machine m. Matchgate rank 1.
    job_index = {j.name: i for i, j in enumerate(instance.jobs)}
    nand_2 = _at_most_k_n(1, 2)
    n_exclusion_compiled = 0
    n_exclusion_skipped = 0
    for (job_a_name, job_b_name) in instance.exclusions:
        if job_a_name not in job_index or job_b_name not in job_index:
            n_exclusion_skipped += 1
            continue
        a_idx = job_index[job_a_name]
        b_idx = job_index[job_b_name]
        if a_idx == b_idx:
            continue  # self-exclusion is meaningless
        for m_idx in range(n_machines):
            idx_a = a_idx * n_machines + m_idx
            idx_b = b_idx * n_machines + m_idx
            signatures.append((nand_2, [idx_a, idx_b]))
            n_exclusion_compiled += 1
    if instance.exclusions:
        if n_exclusion_compiled:
            notes.append(
                f"exclusions: {len(instance.exclusions)} pairs compiled to "
                f"{n_exclusion_compiled} arity-2 NAND signatures "
                f"(matchgate rank 1)."
            )
        if n_exclusion_skipped:
            notes.append(
                f"exclusions: {n_exclusion_skipped} pairs skipped "
                "(endpoint job not in instance)."
            )

    # Precedence is not expressible in this encoding (no temporal info on
    # which machine-slot a job uses). Flag for the user; recommend the
    # time-slot encoding.
    if instance.precedence:
        notes.append(
            f"precedence: {len(instance.precedence)} edges NOT compiled "
            "(bipartite-capacity encoding has no temporal ordering; use "
            "compile_to_holant_time_slot for precedence support)."
        )

    return CompiledInstance(
        signatures=signatures,
        variables=variables,
        instance_name=instance.name,
        num_variables=n_jobs * n_machines,
        compilation_notes=notes,
    )


# ---------------------------------------------------------------------------
# Coordinate analysis: lift the v0.1.5 four coordinates to instance level
# ---------------------------------------------------------------------------


@dataclass
class InstanceCoordinates:
    """Instance-level structural-fingerprint coordinates.

    Attributes:
        instance_name: display name from the source.
        num_variables: number of (job, machine) variables.
        num_signature_uses: total number of signature uses in the
            compilation (one per job + one per machine, in the bipartite
            encoding).
        distinct_signatures: number of structurally distinct signatures.
        per_signature_rank: dict mapping signature display name to its
            matchgate rank (coord. i).
        max_rank: max over per-signature ranks. The dominant rank factor
            in the cost formula.
        product_rank_bound: upper bound on prod_v r_v assuming each
            signature use contributes its rank; this is the
            sum-of-Pfaffians term count.
        field_extension_distance: minimum prime where the distinct-
            signature set becomes SRP-feasible (coord. iii). None if
            no feasibility found in the tried primes (often a single-
            chart artefact -- see module docstring).
        configuration_coverage: per-signature + aggregate coverage stats
            (coord. iv).
        compilation_notes: any informational notes from the compilation.
    """

    instance_name: str
    num_variables: int
    num_signature_uses: int
    distinct_signatures: int
    per_signature_rank: Dict[str, int]
    max_rank: int
    product_rank_bound: int
    field_extension_distance: Optional[int]
    field_extension_status: str
    configuration_coverage: ConfigurationCoverageResult
    compilation_notes: List[str]

    def __repr__(self) -> str:
        return (
            f"InstanceCoordinates({self.instance_name!r}: "
            f"V={self.num_variables}, distinct sigs={self.distinct_signatures}, "
            f"max_rank={self.max_rank}, "
            f"prod_rank<={self.product_rank_bound}, "
            f"distance={self.field_extension_distance}, "
            f"coverage_mean={self.configuration_coverage.mean_coverage:.3f})"
        )


def instance_coordinates(
    instance: SchedulingInstance,
    compute_field_distance: bool = True,
    encoding: str = "bipartite-capacity",
) -> InstanceCoordinates:
    """Compute the v0.1.5 four-coordinate structural fingerprint on an instance.

    Two encodings supported:

    - `"bipartite-capacity"` (default, v0.1.6): per-job EXACT_1 across
      machines + per-machine AT_MOST_k across jobs. Matchgate rank
      scales as ceil(k/2)+1 where k = capacity. Rank-explosive for
      large capacity.

    - `"time-slot"` (v0.1.9): each machine of capacity c is unfolded
      into c slots. Per-job EXACT_1 across all slots + per-slot
      AT_MOST_1 across jobs. All signatures are matchgate rank 1
      regardless of capacity. Larger Pfaffians (NMC variables vs NM),
      but product_rank stays at 1 -- the structural cost collapses from
      (ceil(k/2))^M to 1.

    Empirical demonstration (KTH-SP2 archive, see example 09):

      Cell                bipartite-capacity         time-slot
      ----                ------------------         ---------
      24h P=25 cap=4      rank 3, prod_rank=8e11    rank 1, prod_rank=1
      24h P=4  cap=25     rank 13, prod_rank=29k    rank 1, prod_rank=1
      6h  P=2  cap=50     rank 26, prod_rank=...    rank 1, prod_rank=1

    Pipeline (both encodings):
      1. Compile (compile_to_holant or compile_to_holant_time_slot).
      2. matchgate_rank per distinct signature.
      3. field_extension_distance on the distinct-signature set
         (skipped if compute_field_distance=False).
      4. signature_coverage on the distinct-signature set.

    Args:
        instance: a SchedulingInstance.
        compute_field_distance: skip the slow field-ext computation
            when False.
        encoding: "bipartite-capacity" or "time-slot".

    Returns:
        InstanceCoordinates.
    """
    if encoding == "bipartite-capacity":
        compiled = compile_to_holant(instance)
    elif encoding == "time-slot":
        compiled = compile_to_holant_time_slot(instance)
    else:
        raise ValueError(f"unknown encoding {encoding!r}; expected "
                         f"'bipartite-capacity' or 'time-slot'")

    distinct_sigs = compiled.distinct_signatures

    per_sig_rank: Dict[str, int] = {}
    for sig in distinct_sigs:
        mr = matchgate_rank(sig)
        per_sig_rank[sig.name or f"<sig_arity_{sig.arity}>"] = mr.rank

    # Product-rank bound: each signature USE (not just distinct signature)
    # contributes its rank to the product.
    product_rank_bound = 1
    for sig, _ in compiled.signatures:
        r = per_sig_rank.get(sig.name or f"<sig_arity_{sig.arity}>", 1)
        product_rank_bound *= r

    max_rank = max(per_sig_rank.values()) if per_sig_rank else 1

    # Field-extension distance on the distinct-signature set (opt-in fast-path skip)
    if compute_field_distance:
        fd = field_extension_distance(distinct_sigs)
        fd_distance = fd.distance
        fd_status = fd.status
    else:
        fd_distance = None
        fd_status = "skipped"

    # Configuration coverage on the distinct-signature set
    cov = configuration_coverage(distinct_sigs)

    return InstanceCoordinates(
        instance_name=instance.name,
        num_variables=compiled.num_variables,
        num_signature_uses=len(compiled.signatures),
        distinct_signatures=len(distinct_sigs),
        per_signature_rank=per_sig_rank,
        max_rank=max_rank,
        product_rank_bound=product_rank_bound,
        field_extension_distance=fd_distance,
        field_extension_status=fd_status,
        configuration_coverage=cov,
        compilation_notes=compiled.compilation_notes,
    )


# ---------------------------------------------------------------------------
# v0.2.0a6: weighted-signature compilation for end-to-end tropical optimisation
# ---------------------------------------------------------------------------
#
# The v0.1.6-v0.1.10 scheduling compiler emits 0/1-valued signatures, suitable
# for *counting* the number of valid schedules via Pfaffian under the standard
# semiring. v0.2.0a6 adds the *weighted* version: each (job, slot) variable
# carries a real-valued cost (e.g., walltime * priority * energy multiplier),
# and the tropical (min, +) Pfaffian kernel returns the exact minimum-cost
# schedule in polynomial time.
#
# The end-to-end pipeline:
#
#     SchedulingInstance + cost_fn
#                 |
#                 v
#     compile_to_holant_time_slot_weighted
#                 |
#                 v
#     WeightedCompiledInstance (base CompiledInstance + cost_matrix)
#                 |
#                 v
#     pfaffian(skew_weight_matrix, semiring=TropicalMinPlusSemiring)
#                 |
#                 v
#     min cost  +  schedule (via hungarian_min_cost for the assignment)
#
# Scope of v0.2.0a6: assignment + capacity constraints. The bipartite matching
# kernel (Hungarian via the v0.2.0a3 dispatch) handles these natively. Precedence
# and exclusion constraints add COMBINATORIAL forbidden-pair constraints; weighted
# compilation of those is a follow-on deliverable (v0.2.0a7+).


@dataclass
class WeightedCompiledInstance:
    """A scheduling instance compiled with per-edge costs for tropical optimisation.

    Attributes:
        base: the underlying 0/1 compilation (same structure as the
            v0.1.9 `CompiledInstance`).
        cost_matrix: cost_matrix[j][s] = cost_fn(jobs[j], machine_of_slot[s], slot_within_machine[s]).
            n_jobs x n_slots, row-major.
        slot_descriptors: list of (machine_name, slot_index_within_machine)
            for each global slot index.
        n_jobs: number of jobs (= len(base.compilation_notes.instance.jobs)).
        n_slots: number of global slots (= sum of capacities).
    """

    base: CompiledInstance
    cost_matrix: List[List[float]]
    slot_descriptors: List[Tuple[str, int]]
    n_jobs: int
    n_slots: int


def compile_to_holant_time_slot_weighted(
    instance: SchedulingInstance,
    cost_fn: Callable[[Job, Machine, int], float],
) -> WeightedCompiledInstance:
    """Time-slot compilation with per-edge costs for tropical optimisation.

    Each machine of capacity c unfolds into c individual slots. The variable
    layout x[job, global_slot] is the same as `compile_to_holant_time_slot`.

    Args:
        instance: a SchedulingInstance with per-machine capacities. Precedence
            and exclusion constraints are NOT compiled in the weighted variant
            of v0.2.0a6 -- if present, they appear in the compilation_notes
            but do not constrain the cost matrix. (Adding combinatorial
            forbidden-pair constraints to weighted matching is v0.2.0a7+.)
        cost_fn: callable (job, machine, slot_index_within_machine) -> cost.
            For assignment problems with cost depending only on (job, machine),
            ignore the slot_index argument. Cost values should be finite and
            non-negative for the Hungarian-style dispatch; use math.inf to
            mark forbidden (job, slot) combinations.

    Returns:
        WeightedCompiledInstance with the bipartite (n_jobs x n_slots) cost
        matrix and the underlying 0/1 compilation.
    """
    base = compile_to_holant_time_slot(instance)
    n_jobs = len(instance.jobs)

    slot_descriptors: List[Tuple[str, int]] = []
    for machine in instance.machines:
        for s_idx in range(machine.capacity):
            slot_descriptors.append((machine.name, s_idx))
    n_slots = len(slot_descriptors)

    # Build the n_jobs x n_slots cost matrix from cost_fn.
    machine_by_name = {m.name: m for m in instance.machines}
    cost_matrix: List[List[float]] = []
    for job in instance.jobs:
        row: List[float] = []
        for (machine_name, slot_idx) in slot_descriptors:
            machine = machine_by_name[machine_name]
            c = float(cost_fn(job, machine, slot_idx))
            row.append(c)
        cost_matrix.append(row)

    if instance.precedence or instance.exclusions:
        base.compilation_notes.append(
            "WEIGHTED: precedence/exclusion constraints recorded in base "
            "compilation but NOT enforced in the cost-matrix-based optimisation "
            "of v0.2.0a6. Use compile_to_holant_time_slot (counting) for "
            "full precedence/exclusion support. Weighted compilation with "
            "combinatorial constraints is a v0.2.0a7+ deliverable."
        )

    return WeightedCompiledInstance(
        base=base,
        cost_matrix=cost_matrix,
        slot_descriptors=slot_descriptors,
        n_jobs=n_jobs,
        n_slots=n_slots,
    )


def _wrap_cost_fn_with_restrictions(
    instance: SchedulingInstance,
    cost_fn: Callable[[Job, Machine, int], float],
    *,
    allowed_machines: Optional[Dict[str, set]] = None,
    time_windows: Optional[Dict[str, Tuple[int, int]]] = None,
    forbidden_edges: Optional[set] = None,
) -> Callable[[Job, Machine, int], float]:
    """Internal helper. Build the global-slot-index for each (machine, within-machine-slot)
    pair, then return a cost_fn that yields +inf for any forbidden (job, slot) edge."""
    if allowed_machines is None and time_windows is None and forbidden_edges is None:
        return cost_fn

    # Build the global-slot index for each (machine, slot_idx) pair so we can
    # apply time_windows (which are stated in global slot indices).
    global_slot_idx_of: Dict[Tuple[str, int], int] = {}
    g = 0
    for machine in instance.machines:
        for s_idx in range(machine.capacity):
            global_slot_idx_of[(machine.name, s_idx)] = g
            g += 1

    forbidden_edges_set: set = set(forbidden_edges) if forbidden_edges else set()

    def wrapped(job: Job, machine: Machine, slot_idx: int) -> float:
        # allowed_machines: job must be on a whitelisted machine.
        if allowed_machines is not None and job.name in allowed_machines:
            if machine.name not in allowed_machines[job.name]:
                return math.inf
        # time_windows: job's global slot must be within [earliest, latest].
        if time_windows is not None and job.name in time_windows:
            earliest, latest = time_windows[job.name]
            g_idx = global_slot_idx_of[(machine.name, slot_idx)]
            if g_idx < earliest or g_idx > latest:
                return math.inf
        # forbidden_edges: explicit blacklist.
        if (job.name, machine.name, slot_idx) in forbidden_edges_set:
            return math.inf
        return float(cost_fn(job, machine, slot_idx))

    return wrapped


@dataclass
class MinCostScheduleResult:
    """End-to-end minimum-cost schedule from a SchedulingInstance.

    Attributes:
        min_cost: the minimum total cost over all valid schedules (math.inf
            if infeasible -- e.g., n_jobs > n_slots).
        schedule: dict mapping job_name -> (machine_name, slot_index_within_machine).
            Empty dict if infeasible.
        n_jobs: number of jobs in the instance.
        n_slots: total slot capacity (sum of machine capacities).
        feasible: whether a valid schedule exists.
    """

    min_cost: float
    schedule: Dict[str, Tuple[str, int]]
    n_jobs: int
    n_slots: int
    feasible: bool


def min_cost_schedule(
    instance: SchedulingInstance,
    cost_fn: Callable[[Job, Machine, int], float],
    *,
    allowed_machines: Optional[Dict[str, set]] = None,
    time_windows: Optional[Dict[str, Tuple[int, int]]] = None,
    forbidden_edges: Optional[set] = None,
) -> MinCostScheduleResult:
    """End-to-end exact polynomial-time minimum-cost schedule.

    Closes the loop from SchedulingInstance + cost function to the
    minimum-cost schedule, via:

      1. Weighted time-slot compilation (`compile_to_holant_time_slot_weighted`).
      2. Hungarian algorithm (the v0.2.0a3 polynomial-time tropical Pfaffian
         dispatch) on the n_jobs x n_slots cost matrix, padded to square if
         needed.

    For n_jobs == n_slots: Hungarian directly on the bipartite cost matrix.
    For n_jobs < n_slots: pad with dummy jobs (cost 0 to every slot) so the
        optimum assigns real jobs to their best slots and dummies fill the rest.
    For n_jobs > n_slots: infeasible (more jobs than slot capacity); returns
        min_cost = +inf and empty schedule.

    **Per-edge feasibility restrictions** (v0.2.0a9):

    The optional restrictions below all compile to `math.inf` in the cost
    matrix, blocking the corresponding (job, machine, slot) assignments.
    Hungarian handles `math.inf` natively (forbidden edges are excluded from
    the matching). All restrictions are *per-edge*; they do NOT include
    combinatorial constraints over pairs of assignments (general precedence
    DAGs, same-machine-exclusion pairs) -- those require non-Hungarian
    methods and are out of scope for v0.2.0a9.

    Args:
        instance: SchedulingInstance.
        cost_fn: callable (job, machine, slot_idx) -> cost.
        allowed_machines: optional dict mapping `job.name -> set of machine names`.
            For jobs in the dict, the job can ONLY be assigned to a machine in
            the set; all other (job, machine, slot) tuples become forbidden.
            Jobs not in the dict have no restriction.
        time_windows: optional dict mapping `job.name -> (earliest_slot, latest_slot)`
            (inclusive, indexed by GLOBAL slot index 0..n_slots-1). For jobs in
            the dict, slots outside the window become forbidden.
        forbidden_edges: optional set of (job_name, machine_name, slot_idx_within_machine)
            tuples. Explicit per-edge forbidden assignments. Useful for blacklists,
            equipment-job incompatibility, etc.

    Returns:
        MinCostScheduleResult with min_cost, schedule, and feasibility flag.
        Returns `feasible=False` and `min_cost=math.inf` when restrictions
        over-constrain (no valid schedule exists).

    Complexity: O((n_jobs + n_slots)^3) -- restrictions modify the cost
    matrix but do not change the asymptotic Hungarian complexity.

    **Not supported in v0.2.0a9** (documented honestly):

    - **General precedence DAGs.** Constraints of the form "job A's slot ≤
      job B's slot" are combinatorial on pairs of assignments, not per-edge.
      v0.1.10's counting path handles these via NAND signatures (which
      preserve matchgate rank 1 in the standard semiring); the tropical
      analogue is research-grade because the tropical encoding of NAND has
      `+inf` entries, breaking the matchgate-rank bound.
    - **Same-machine-exclusion pairs.** "Jobs A and B cannot share a machine"
      is a constraint on the joint machine assignment. Not expressible as a
      per-edge restriction.

    For instances requiring those constraints, use `compile_to_holant_time_slot`
    (the v0.1.10 counting path) to count valid schedules, or fall back to a
    general-purpose CP/MIP solver (CP-SAT, Gurobi) -- see the diagnostic-layer
    integration pattern in `admissibility-geometry/FUTURE_DIRECTIONS.md`.
    """
    from .tropical import hungarian_min_cost

    # Build the restricted cost_fn that returns +inf for any forbidden edge.
    wrapped_cost_fn = _wrap_cost_fn_with_restrictions(
        instance, cost_fn,
        allowed_machines=allowed_machines,
        time_windows=time_windows,
        forbidden_edges=forbidden_edges,
    )

    weighted = compile_to_holant_time_slot_weighted(instance, wrapped_cost_fn)
    n_jobs = weighted.n_jobs
    n_slots = weighted.n_slots

    if n_jobs == 0:
        return MinCostScheduleResult(
            min_cost=0.0, schedule={}, n_jobs=0, n_slots=n_slots, feasible=True
        )
    if n_jobs > n_slots:
        return MinCostScheduleResult(
            min_cost=math.inf, schedule={}, n_jobs=n_jobs, n_slots=n_slots,
            feasible=False,
        )

    # Pad to square so Hungarian can run directly.
    n_pad = max(n_jobs, n_slots)
    padded = [[0.0] * n_pad for _ in range(n_pad)]
    for j in range(n_jobs):
        for s in range(n_slots):
            padded[j][s] = weighted.cost_matrix[j][s]
    # Dummy rows (j in [n_jobs, n_pad)) and dummy cols (s in [n_slots, n_pad)) all cost 0.

    min_cost, assignment = hungarian_min_cost(padded)

    schedule: Dict[str, Tuple[str, int]] = {}
    if min_cost == math.inf:
        return MinCostScheduleResult(
            min_cost=math.inf, schedule={}, n_jobs=n_jobs, n_slots=n_slots,
            feasible=False,
        )

    for j in range(n_jobs):
        slot_global_idx = assignment[j]
        if 0 <= slot_global_idx < n_slots:
            machine_name, slot_within_machine = weighted.slot_descriptors[slot_global_idx]
            schedule[instance.jobs[j].name] = (machine_name, slot_within_machine)

    return MinCostScheduleResult(
        min_cost=min_cost,
        schedule=schedule,
        n_jobs=n_jobs,
        n_slots=n_slots,
        feasible=True,
    )


# ---------------------------------------------------------------------------
# v0.2.0a8: tropical_instance_coordinates -- polymorphic 4-coordinate apparatus
# ---------------------------------------------------------------------------
#
# The v0.1.5 four-coordinate apparatus (matchgate_rank, sum_of_pfaffians,
# field_extension_distance, signature_coverage) is wrapped by
# `instance_coordinates` for a SchedulingInstance.
#
# v0.2.0a5 + v0.2.0a7 lifted those coordinates to be polymorphic over semiring
# (sum_of_pfaffians is polymorphic; matchgate_rank has tropical_matchgate_rank
# for the finite-valued case). v0.2.0a8 wraps these together with the
# cost-matrix-side analysis for a weighted SchedulingInstance.
#
# What this reports:
#
#   1. The underlying 0/1 admissibility coordinates (via the existing
#      instance_coordinates, standard semiring).
#   2. Cost-matrix structural properties: dimensions, sparsity (finite vs
#      +inf entries), per-row tropical matchgate rank.
#   3. Tractability flags: admissibility_rank_1, all_cost_rows_concave,
#      polynomial_time_optimisation.
#
# The intent: one diagnostic call that tells the user whether a weighted
# scheduling instance is structurally well-suited for tropical optimisation
# via the v0.2.0a6 min_cost_schedule pipeline.


@dataclass
class TropicalInstanceCoordinates:
    """Polymorphic four-coordinate apparatus for a weighted SchedulingInstance.

    Bundles the underlying 0/1 admissibility coordinates (standard
    semiring) with the cost-matrix-side analysis (tropical semiring).

    Attributes:
        instance_name: display name from the source SchedulingInstance.
        admissibility_coords: the standard `InstanceCoordinates` for the
            underlying 0/1 time-slot compilation.
        n_jobs: number of jobs in the instance.
        n_slots: total slot count (= sum of machine capacities).
        n_finite_cost_entries: number of finite-valued cost entries in
            the n_jobs x n_slots cost matrix (vs `math.inf` = forbidden).
        cost_sparsity: fraction of finite cost entries
            (n_finite_cost_entries / (n_jobs * n_slots)). 1.0 = fully
            connected bipartite graph; lower = some (job, slot) pairs
            forbidden.
        per_row_tropical_rank: list of length n_jobs giving the tropical
            matchgate rank of each job's cost row (treated as a tropical
            sequence indexed by global slot index). `math.inf` for
            non-concave rows or rows containing forbidden (+inf) entries.
        max_row_tropical_rank: max over per_row_tropical_rank.
        product_row_tropical_rank: product over per_row_tropical_rank.
            For tropical sum-of-Pfaffians evaluation, the number of
            Pfaffian terms is bounded by this product. `math.inf` if any
            row is non-concave / has forbidden entries.
        admissibility_rank_1: True iff the underlying 0/1 compilation is
            rank 1 (max_rank == 1 and product_rank_bound == 1). True for
            the standard time-slot encoding.
        all_cost_rows_concave: True iff every cost row is concave-piecewise-
            linear with no `math.inf` entries (i.e., every per_row_tropical_rank
            is finite).
        polynomial_time_optimisation: True iff the v0.2.0a6 `min_cost_schedule`
            pipeline runs in polynomial time on this instance. (Holds whenever
            admissibility_rank_1 -- the Hungarian path is O((max(n_jobs,
            n_slots))^3) regardless of cost-row concavity. The concavity
            flag matters for the multilinear sum-of-Pfaffians route, which
            is not the path v0.2.0a6 takes.)
    """

    instance_name: str
    admissibility_coords: InstanceCoordinates
    n_jobs: int
    n_slots: int
    n_finite_cost_entries: int
    cost_sparsity: float
    per_row_tropical_rank: List[float]
    max_row_tropical_rank: float
    product_row_tropical_rank: float
    admissibility_rank_1: bool
    all_cost_rows_concave: bool
    polynomial_time_optimisation: bool


def tropical_instance_coordinates(
    instance: SchedulingInstance,
    cost_fn: Callable[[Job, Machine, int], float],
    compute_field_distance: bool = False,
) -> TropicalInstanceCoordinates:
    """Compute the polymorphic four-coordinate diagnostic for a weighted instance.

    One call that bundles:
      - The underlying 0/1 admissibility coordinates (standard semiring,
        via `instance_coordinates(instance, encoding='time-slot')`).
      - The cost-matrix-side analysis: sparsity, per-row tropical
        matchgate rank, and aggregate tractability flags.

    Args:
        instance: a SchedulingInstance.
        cost_fn: callable (job, machine, slot_index_within_machine) -> cost.
            Same signature as `compile_to_holant_time_slot_weighted`.
        compute_field_distance: whether to compute field-extension distance
            for the underlying 0/1 compilation. False (default) skips it;
            v0.1.5 default behaviour. Field-extension distance has no
            tropical analogue (semiring not field).

    Returns:
        TropicalInstanceCoordinates with the full diagnostic.
    """
    # 1. Underlying 0/1 admissibility coords (standard semiring).
    base_coords = instance_coordinates(
        instance, encoding="time-slot",
        compute_field_distance=compute_field_distance,
    )

    # 2. Weighted compilation + cost-matrix-side analysis.
    weighted = compile_to_holant_time_slot_weighted(instance, cost_fn)
    n_jobs = weighted.n_jobs
    n_slots = weighted.n_slots

    # Sparsity: count finite cost entries.
    n_finite = 0
    for row in weighted.cost_matrix:
        for v in row:
            if not math.isinf(v):
                n_finite += 1
    total = n_jobs * n_slots
    cost_sparsity = (n_finite / total) if total > 0 else 1.0

    # Per-row tropical matchgate rank.
    from .matchgate_rank import tropical_matchgate_rank
    per_row_rank: List[float] = []
    for row in weighted.cost_matrix:
        r = tropical_matchgate_rank(row)
        per_row_rank.append(r.rank)

    if per_row_rank:
        max_row = max(per_row_rank)
        product_row: float = 1.0
        for r in per_row_rank:
            if math.isinf(r):
                product_row = math.inf
                break
            product_row *= r
    else:
        max_row = 0
        product_row = 1.0

    admissibility_rank_1 = (
        base_coords.max_rank == 1 and base_coords.product_rank_bound == 1
    )
    all_cost_rows_concave = all(not math.isinf(r) for r in per_row_rank)
    polynomial_time_optimisation = admissibility_rank_1 and total > 0

    return TropicalInstanceCoordinates(
        instance_name=instance.name,
        admissibility_coords=base_coords,
        n_jobs=n_jobs,
        n_slots=n_slots,
        n_finite_cost_entries=n_finite,
        cost_sparsity=cost_sparsity,
        per_row_tropical_rank=per_row_rank,
        max_row_tropical_rank=max_row,
        product_row_tropical_rank=product_row,
        admissibility_rank_1=admissibility_rank_1,
        all_cost_rows_concave=all_cost_rows_concave,
        polynomial_time_optimisation=polynomial_time_optimisation,
    )
