"""holant-tools: decision procedures for matchgate-Holant tractability.

This package implements a polynomial-time decision procedure for whether a set
of matchgate signatures admits a polynomial-time holographic-algorithm route
(Cai-Lu 2011's Simultaneous Realizability Problem, plus extensions). It is
designed as the analysis kernel of a tractability-routing layer that could
sit on top of general-purpose constraint solvers; the kernel itself is the
v0.1 release.

Quick start
-----------

    >>> from holant_tools import from_symmetric, srp_solve
    >>> sigs = [from_symmetric([1, 0, 1], "EQ_2"),
    ...         from_symmetric([0, 1, 1, 1], "OR_3", kind="generator")]
    >>> srp_solve(sigs, modulus=7)
    SRPResult(feasible=True, witness={u: 2, v: 3}, ...)

The above reproduces Cai-Lu 2011 sec 5.1's `#_7 Pl-Rtw-Mon-3CNF` decision:
SRP is feasible over the finite field F_7 with witness basis (u, v) = (2, 3).
The mod-7 phenomenon falls out from the algorithm; it is not configured.

Public API
----------

Constructors:
    from_symmetric(values, name="", kind="recognizer")
    from_non_symmetric(values, arity, name="", kind="recognizer")

Decision procedures:
    srp_solve(signatures, modulus=None)          # full SRP
    hardness_candidate(signatures, primes=...)   # screen for hardness candidates
    is_realizable_somewhere(sig)                 # Cai-Lu Theorem 2.5 (individual)
    classify_form(sig)                           # Cai-Lu Form 1/2/3 classification

Lower-level building blocks:
    realizability_subvariety(sig)                # symmetric
    realizability_subvariety_non_symmetric(sig)  # 2^n-valued
    intersect_subvarieties(subvarieties, modulus=None)

Holant evaluation (genus-g matchgate networks):
    holant_planar(M)                             # FKT planar Pfaffian
    holant_genus_g(matrices, genus)              # Galluccio-Loebl signed sum
    kasteleyn_orient_genus_g(verts, edges,       # Build the 2^{2g} Kasteleyn-
                             rotation, genus)    # oriented matrices from a
                                                 # rotation system (v0.4.0a3).
    iter_kasteleyn_orient_genus_g(...)           # The same, one at a time.

Networks of two-valued places joined in pairs (Ising-type models):
    pair_network_route(rotation, weighted)       # which route applies, and its cost
    pair_network_total(rotation, pair_weights,   # the exact total of a flat network,
                       place_weights=None)       # weights on places of one face
    pair_network_sum_distribution(rotation,      # the exact distribution of a sum
        pair_weights, amounts, place_weights)    # over the places
    pair_network_short_side_total(network,       # the exact total of a narrow network,
        pair_weights, place_weights=None)        # flat or not, weights on every place
    pair_network_short_side_sum_distribution(    # the exact distribution of a sum
        network, pair_weights, amounts,          # over the places of such a network
        place_weights=None)
    pair_network_short_side_place_chances(       # the exact chance that each place is 1,
        network, pair_weights,                   # for every place at once
        place_weights=None)
    pair_network_short_side_total_ratio(         # the exact ratio of the totals under two
        network, pair_weights,                   # sets of place weights: a detection
        place_weights, reference_weights)        # score for a pattern that persists

CLI: `holant solve`, `holant check`, `holant hardness`, `holant signature`.

Scope
-----

Shipped through v0.4.0a3:
- Symmetric matchgate signatures of any arity (Cai-Lu Theorem 2.5 + 4.1).
- Non-symmetric matchgate signatures of any arity (v0.3.0a0 general Plucker
  enumeration + v0.3.0a2 augmented-Pfaffian weight-1 identity for arity >= 5
  odd parity; reproduces the v0.1 hand-coded arity-4 identities exactly).
- Multi-chart M coverage via srp_solve_multi_chart (v0.3.0a1).
- Holant^c variant via srp_solve_holant_c (v0.3.0a3) -- correctly returns
  infeasible in the current 2-chart system (a real Cai-Lu-Xia finding).
- Galluccio-Loebl Holant evaluator for genus-g matchgate networks
  (holant_genus_g) plus the full genus-g Kasteleyn-orientation pipeline
  from a rotation system (v0.4.0a3): genus extraction, homology
  generators, symplectic basis (with direction-aware walk-intersection
  fallback for g >= 2), Poincare-dual cocycles via linear system over
  GF(2), spin-structure twists, and automatic base alignment via shift
  discovery. Verified end-to-end on planar C_4 (PM=2), 4x4 torus (g=1,
  PM=272), and Petersen on Sigma_2 (g=2, PM=6).
- Hardness-candidate screening across Q-bar + small finite fields.
- Tropical Holant kernel + polynomial-time Hungarian / Edmonds dispatch
  (v0.2.0a1..a7). End-to-end min-cost scheduling, network flow,
  rostering, and MDM domain modules (v0.2.0a10..a12).
- Encoding-selection diagnostic + CP-SAT model rewriter + solution-
  equivalence verifier (v0.3.0a5..a6 + v0.4.0a0..a2).

Not yet shipped:
- Higher-order augmented-Pfaffian Plucker relations for arity >= 5 odd
  (research-grade).
- Klein 2007 / Borradaile-Klein O(n^{3/2}) planar matching algorithm
  -- fills the v0.3.0a4 planar_tropical_pfaffian signpost.
- Gurobi / MiniZinc / Z3 / DIMACS translation layers (each ~1 session of
  mechanical extraction work).
- Holant* variant (requires identity-basis matchgate realisability, a
  different framework).

See `docs/holant-tools-theory.md` for the theory and `docs/holant-tools-applications.md` for where Holant
problems show up in practice.

References
----------

[CL11] J.-Y. Cai, P. Lu. *Holographic Algorithms: From Art to Science.*
       J. Comput. Syst. Sci. 77 (1) (2011) 41-61.
[Val08] L. G. Valiant. *Holographic Algorithms.* SIAM J. Comput. 37 (5)
        (2008) 1565-1594.
[GL99] A. Galluccio, M. Loebl. *On the theory of Pfaffian orientations.*
       J. Algebraic Combin. 9 (1999).
"""

__version__ = "0.10.0"

from .semiring import (
    Semiring,
    StandardSemiring,
    TropicalMinPlusSemiring,
)
from .tropical import (
    hungarian_min_cost,
    min_weight_perfect_matching,
    detect_bipartite_block_structure,
    extract_bipartite_cost_matrix,
    # v0.3.0a4: planar tropical Pfaffian API (signpost; currently dispatches to Edmonds)
    PlanarTropicalPfaffianResult,
    planar_tropical_pfaffian,
)
from ._exact import InexactInputWarning
from .signatures import (
    Signature,
    Recurrence,
    find_recurrence,
    is_realizable_somewhere,
    srp_necessary_check,
)
from .realizability import (
    Form,
    FormClassification,
    Subvariety,
    classify_form,
    realizability_subvariety,
    inverse_pullback_tau,
    U,
    V,
)
from .intersection import (
    IntersectionResult,
    intersect_subvarieties,
)
from .srp_solver import (
    SRPResult,
    srp_solve,
    # v0.3.0a1: multi-chart M coverage
    srp_solve_multi_chart,
    # v0.3.0a3: Holant^c variant (free pinning)
    srp_solve_holant_c,
    srp_solve_holant_c_multi_chart,
    FieldExtensionDistanceResult,
    field_extension_distance,
)
# v0.3.0a5: encoding-selection diagnostic layer (above industrial schedulers)
from .diagnostic import (
    ConstraintSpec,
    ConstraintDiagnostic,
    EncodingDiagnostic,
    AT_MOST_K,
    EXACT_K,
    AT_LEAST_K,
    EXACT_1,
    SUM_EQ,
    ALL_DIFFERENT,
    diagnose_constraints,
    constraint_to_signature,
    # v0.3.0a6: pattern-rewriting transformer
    RewriteBlueprint,
    RewriteSetBlueprint,
    rewrite_to_time_slot,
    rewrite_constraints,
)
# v0.4.0a0: CP-SAT model rewriter (materialises the rewrite blueprint).
# Note: this re-exports from diagnostic_cpsat, which has an optional ortools
# dependency. Importing the names doesn't trigger the ortools import; only
# *calling* rewrite_cpsat_model does. The names are always available so
# downstream code can write `from holant_tools import rewrite_cpsat_model`
# even before installing ortools.
from .diagnostic_cpsat import (
    CPSATExtractionResult,
    diagnose_cpsat_model,
    CPSATRewriteResult,
    rewrite_cpsat_model,
    HELP_REASON_REWROTE,
    HELP_REASON_EMPTY_MODEL,
    HELP_REASON_ALL_ALREADY_RANK_1,
    HELP_REASON_NO_RECOGNISED_PATTERNS,
    HELP_REASON_REWRITES_DISABLED,
    # v0.4.0a1: solution-equivalence verifier
    CPSATVerificationResult,
    verify_cpsat_rewrite_equivalence,
    VERIFY_REASON_EQUIVALENT,
    VERIFY_REASON_TRIVIAL,
    VERIFY_REASON_MISSING_SOLUTIONS,
    VERIFY_REASON_SPURIOUS_SOLUTIONS,
    VERIFY_REASON_OBJECTIVE_MISMATCH,
    VERIFY_REASON_ENUMERATION_INCOMPLETE,
)
from .holant import (
    pfaffian,
    arf_invariant,
    arf_invariant_genus_1,
    spin_structures_genus,
    holant_genus_g,
    holant_planar,
    holant_sum_of_pfaffians,
    holant_sum_of_genus_g,
)
from .matchgate_rank import (
    MatchgateRankResult,
    hankel_matrix,
    matchgate_rank,
    # v0.4.0a11: explicit Cai-Lu Form 1/2/3 decomposition
    FormDecomposition,
    matchgate_form_decomposition,
    # v0.2.0a7: tropical matchgate rank for finite-valued weighted signatures
    TropicalMatchgateRankResult,
    tropical_matchgate_rank,
    # v0.4.0a4: basis-aware matchgate rank (parity-split rank <= 2 theorem)
    BasisAwareMatchgateRankResult,
    basis_aware_matchgate_rank,
    BasisAwareMatchgateRankVerificationResult,
    verify_basis_aware_matchgate_rank_decomposition,
    VERIFY_OK,
    VERIFY_ZERO_NOT_ZERO,
    VERIFY_RANK_1_PARITY_FAILS,
    VERIFY_RANK_2_SUM_MISMATCH,
    VERIFY_RANK_2_COMPONENT_NOT_MATCHGATE,
    VERIFY_MISSING_DATA,
    VERIFY_UNDECIDED,
    # v0.4.0a4: configuration-level basis-aware matchgate rank
    ConfigurationBasisAwareMatchgateRankResult,
    configuration_basis_aware_matchgate_rank,
    ConfigurationBasisAwareMatchgateRankVerificationResult,
    verify_configuration_basis_aware_matchgate_rank_decomposition,
    VERIFY_CONFIG_OK,
    VERIFY_CONFIG_PER_SIGNATURE_FAILURE,
    VERIFY_CONFIG_BASIS_MISMATCH,
    VERIFY_CONFIG_LENGTH_MISMATCH,
    VERIFY_CONFIG_UNDECIDED,
)
from .coverage import (
    SignatureCoverageResult,
    ConfigurationCoverageResult,
    enumerate_restrictions,
    signature_coverage,
    configuration_coverage,
)
from .scheduling import (
    Job,
    Machine,
    SchedulingInstance,
    CompiledInstance,
    InstanceCoordinates,
    compile_to_holant,
    compile_to_holant_time_slot,
    instance_coordinates,
    # v0.2.0a6: weighted compilation + end-to-end min-cost schedule
    WeightedCompiledInstance,
    MinCostScheduleResult,
    compile_to_holant_time_slot_weighted,
    min_cost_schedule,
    # v0.2.0a8: polymorphic four-coordinate diagnostic for weighted instances
    TropicalInstanceCoordinates,
    tropical_instance_coordinates,
)
from .network_flow import (
    # v0.2.0a10: network_flow domain module
    FlowNode,
    FlowEdge,
    MinCostFlowInstance,
    MinCostFlowResult,
    min_cost_flow,
    max_flow_value,
)
from .rostering import (
    # v0.2.0a11: rostering domain module
    Employee,
    Shift,
    RosteringInstance,
    RosteringResult,
    min_cost_roster,
)
from .mdm import (
    # v0.2.0a12: MDM (entity resolution) domain module
    Record,
    EntityCandidate,
    MDMInstance,
    MDMResult,
    min_cost_dedup,
)
from .swf import (
    SWFJob,
    SWFHeader,
    SWFWorkload,
    parse_swf,
    parse_swf_string,
    instance_from_window,
    instance_from_snapshot,
)
from .non_symmetric import (
    NonSymmetricSignature,
    pullback_tau_non_symmetric,
    realizability_subvariety_non_symmetric,
    matchgate_identity_arity_4_even,
    matchgate_identity_arity_4_odd,
    # v0.4.0a12: non-symmetric matchgate rank via Hankel-tensor flattenings
    NonSymmetricMatchgateRankResult,
    nonsymmetric_matchgate_rank,
    # v0.3.0a0: general-arity Plücker matchgate identities (arity >= 5)
    matchgate_identities_arity_n_even,
    matchgate_identities_arity_n_odd,
    # v0.3.0a2: augmented-Pfaffian weight-1-with-complement identity
    matchgate_identity_augmented_weight_1_arity_n_odd,
    # v0.6.0: augmented-Pfaffian Plücker enumeration on M_omega
    # (|S|=2 configuration, even arity >= 6 odd-parity)
    matchgate_identities_arity_n_odd_augmented,
)
from .hardness import (
    HardnessReport,
    hardness_candidate,
)
from .kasteleyn import (
    kasteleyn_orient,
    # v0.4.0a3: full genus-g Kasteleyn pipeline
    kasteleyn_orient_genus_g,
    iter_kasteleyn_orient_genus_g,
    find_perfect_matching,
    BaseKasteleynOrientation,
    base_kasteleyn_orientation_genus_g,
    perfect_matching_count_brute_force,
)
# v0.4.0a13: Klein/Borradaile-Klein fast planar Pfaffian (Session 1 -- single-level Schur)
from .planar_pfaffian import (
    pfaffian_via_schur_complement,
    planar_separator_bfs_layers,
    fast_planar_pfaffian_top_level,
    # v0.4.0a14 (Session 2): recursive nested-dissection structure (exact, sympy)
    fast_planar_pfaffian_recursive,
    # v0.4.0a15 (Session 3): scipy.sparse + float64 fast path (real speedup)
    fast_planar_pfaffian_sparse,
    # v0.4.0a16 (Session 4): modular arithmetic + CRT (exact integer, no precision wall)
    exact_planar_pfaffian,
)
# v0.4.0a3: genus extraction + homology + symplectic basis + PD cocycles
from .pair_network import (
    PairNetworkRoute,
    pair_network_route,
    pair_network_total,
    pair_network_sum_distribution,
    pair_network_short_side_total,
    pair_network_short_side_sum_distribution,
    pair_network_short_side_place_chances,
    pair_network_short_side_total_ratio,
    SHORT_SIDE_MAX_WIDTH,
)
from .genus import (
    GenusExtractionResult,
    genus_from_rotation_system,
    HomologyGeneratorsResult,
    homology_generators,
    intersection_number_mod_2,
    intersection_matrix,
    SymplecticBasisResult,
    symplectic_basis,
    direction_aware_intersection_walks,
    dart_chain_intersection,
    poincare_dual_cocycle,
    poincare_dual_cocycle_linear_system,
    poincare_dual_cocycle_general,
    dual_cocycles,
    cycle_to_edge_set,
    edge_set_xor,
)
from .free_fermion import (
    FreeFermionCircuit,
    is_matchgate_unitary,
    unitary_to_majorana_rotation,
)
from .detection import (
    MatchgateFamilyDetector,
)
from . import examples


# ---------------------------------------------------------------------------
# Ergonomic constructors (the recommended entry points for new users)
# ---------------------------------------------------------------------------

def from_symmetric(values, name="", kind="recognizer"):
    """Construct a symmetric matchgate Signature.

    Args:
        values: iterable of n+1 field values, indexed by Hamming weight.
            For arity n, supply n+1 entries.
        name: optional display name for the signature.
        kind: "recognizer" (default) or "generator".

    Example:
        >>> sig = from_symmetric([1, 0, 1], name="EQ_2")
        >>> sig
        Signature([1, 0, 1], recognizer, arity 2, name='EQ_2')

    Equivalent to `Signature(values=tuple(values), kind=kind, name=name)`.
    """
    return Signature(values=tuple(values), kind=kind, name=name)


def from_non_symmetric(values, arity, name="", kind="recognizer"):
    """Construct a non-symmetric matchgate NonSymmetricSignature.

    Args:
        values: dict mapping bit-string tuples of length `arity` to field values.
            Missing entries default to 0.
        arity: matchgate arity (number of wires).
        name: optional display name.
        kind: "recognizer" (default) or "generator".

    Example:
        >>> # Non-symmetric arity-2: tau_{01} = 1, tau_{10} = -1, rest 0.
        >>> sig = from_non_symmetric({(0, 1): 1, (1, 0): -1}, arity=2, name="asym")
    """
    return NonSymmetricSignature(values=dict(values), arity=arity, kind=kind, name=name)


__all__ = [
    "__version__",
    # Ergonomic constructors
    "from_symmetric",
    "from_non_symmetric",
    # Dataclasses + result types
    "Signature",
    "NonSymmetricSignature",
    "Recurrence",
    "Form",
    "FormClassification",
    "Subvariety",
    "IntersectionResult",
    "InexactInputWarning",
    "SRPResult",
    "HardnessReport",
    "U",
    "V",
    # Decision procedures
    "srp_solve",
    "srp_solve_multi_chart",
    # v0.3.0a3 / v0.4.0a7: Holant^c variant (free pinning) — single and multi-chart
    "srp_solve_holant_c",
    "srp_solve_holant_c_multi_chart",
    "hardness_candidate",
    "is_realizable_somewhere",
    "classify_form",
    "find_recurrence",
    "srp_necessary_check",
    # Lower-level building blocks
    "realizability_subvariety",
    "realizability_subvariety_non_symmetric",
    "intersect_subvarieties",
    "pullback_tau_non_symmetric",
    "matchgate_identity_arity_4_even",
    "matchgate_identity_arity_4_odd",
    # v0.3.0a0 / v0.3.0a2: general-arity matchgate identities
    "matchgate_identities_arity_n_even",
    "matchgate_identities_arity_n_odd",
    "matchgate_identity_augmented_weight_1_arity_n_odd",
    # v0.6.0: augmented-Pfaffian Plücker enumeration (|S|=2 case)
    "matchgate_identities_arity_n_odd_augmented",
    "NonSymmetricMatchgateRankResult",
    "nonsymmetric_matchgate_rank",
    # v0.3.0a4: planar tropical Pfaffian API
    "PlanarTropicalPfaffianResult",
    "planar_tropical_pfaffian",
    # v0.3.0a5: encoding-selection diagnostic layer
    "ConstraintSpec",
    "ConstraintDiagnostic",
    "EncodingDiagnostic",
    "AT_MOST_K",
    "EXACT_K",
    "AT_LEAST_K",
    "EXACT_1",
    "SUM_EQ",
    "ALL_DIFFERENT",
    "diagnose_constraints",
    "constraint_to_signature",
    # v0.3.0a6: pattern-rewriting transformer
    "RewriteBlueprint",
    "RewriteSetBlueprint",
    "rewrite_to_time_slot",
    "rewrite_constraints",
    # v0.4.0a0: CP-SAT model diagnostic + rewriter
    "CPSATExtractionResult",
    "diagnose_cpsat_model",
    "CPSATRewriteResult",
    "rewrite_cpsat_model",
    "HELP_REASON_REWROTE",
    "HELP_REASON_EMPTY_MODEL",
    "HELP_REASON_ALL_ALREADY_RANK_1",
    "HELP_REASON_NO_RECOGNISED_PATTERNS",
    "HELP_REASON_REWRITES_DISABLED",
    # v0.4.0a1: solution-equivalence verifier
    "CPSATVerificationResult",
    "verify_cpsat_rewrite_equivalence",
    "VERIFY_REASON_EQUIVALENT",
    "VERIFY_REASON_TRIVIAL",
    "VERIFY_REASON_MISSING_SOLUTIONS",
    "VERIFY_REASON_SPURIOUS_SOLUTIONS",
    "VERIFY_REASON_OBJECTIVE_MISMATCH",
    "VERIFY_REASON_ENUMERATION_INCOMPLETE",
    # Holant evaluation
    "pfaffian",
    "arf_invariant",
    "arf_invariant_genus_1",
    "spin_structures_genus",
    "holant_genus_g",
    "holant_planar",
    "kasteleyn_orient",
    "pfaffian_via_schur_complement",
    "planar_separator_bfs_layers",
    "fast_planar_pfaffian_top_level",
    "fast_planar_pfaffian_recursive",
    "fast_planar_pfaffian_sparse",
    "exact_planar_pfaffian",
    # v0.4.0a3: full genus-g Kasteleyn pipeline + helpers
    "kasteleyn_orient_genus_g",
    "iter_kasteleyn_orient_genus_g",
    "find_perfect_matching",
    # Networks of two-valued places joined in pairs
    "PairNetworkRoute",
    "pair_network_route",
    "pair_network_total",
    "pair_network_sum_distribution",
    "pair_network_short_side_total",
    "pair_network_short_side_sum_distribution",
    "pair_network_short_side_place_chances",
    "pair_network_short_side_total_ratio",
    "SHORT_SIDE_MAX_WIDTH",
    "BaseKasteleynOrientation",
    "base_kasteleyn_orientation_genus_g",
    "perfect_matching_count_brute_force",
    # v0.4.0a3: genus extraction + homology + symplectic basis + PD cocycles
    "GenusExtractionResult",
    "genus_from_rotation_system",
    "HomologyGeneratorsResult",
    "homology_generators",
    "intersection_number_mod_2",
    "intersection_matrix",
    "SymplecticBasisResult",
    "symplectic_basis",
    "direction_aware_intersection_walks",
    "dart_chain_intersection",
    "poincare_dual_cocycle",
    "poincare_dual_cocycle_linear_system",
    "poincare_dual_cocycle_general",
    "dual_cocycles",
    "cycle_to_edge_set",
    "edge_set_xor",
    # v0.1.2-alpha (free-fermion / matchgate quantum simulation)
    "FreeFermionCircuit",
    "is_matchgate_unitary",
    "unitary_to_majorana_rotation",
    # v0.1.5 (structural-fingerprint coordinates against the matchgate world)
    "MatchgateRankResult",
    "hankel_matrix",
    "matchgate_rank",
    "FormDecomposition",
    "matchgate_form_decomposition",
    # v0.2.0a7 (tropical matchgate rank, concave-piecewise-linear case)
    "TropicalMatchgateRankResult",
    "tropical_matchgate_rank",
    # v0.4.0a4 (basis-aware matchgate rank; parity-split rank <= 2 theorem)
    "BasisAwareMatchgateRankResult",
    "basis_aware_matchgate_rank",
    "BasisAwareMatchgateRankVerificationResult",
    "verify_basis_aware_matchgate_rank_decomposition",
    "VERIFY_OK",
    "VERIFY_ZERO_NOT_ZERO",
    "VERIFY_RANK_1_PARITY_FAILS",
    "VERIFY_RANK_2_SUM_MISMATCH",
    "VERIFY_RANK_2_COMPONENT_NOT_MATCHGATE",
    "VERIFY_MISSING_DATA",
    "VERIFY_UNDECIDED",
    "ConfigurationBasisAwareMatchgateRankResult",
    "configuration_basis_aware_matchgate_rank",
    "ConfigurationBasisAwareMatchgateRankVerificationResult",
    "verify_configuration_basis_aware_matchgate_rank_decomposition",
    "VERIFY_CONFIG_OK",
    "VERIFY_CONFIG_PER_SIGNATURE_FAILURE",
    "VERIFY_CONFIG_BASIS_MISMATCH",
    "VERIFY_CONFIG_LENGTH_MISMATCH",
    "VERIFY_CONFIG_UNDECIDED",
    "inverse_pullback_tau",
    "holant_sum_of_pfaffians",
    "holant_sum_of_genus_g",
    "FieldExtensionDistanceResult",
    "field_extension_distance",
    "SignatureCoverageResult",
    "ConfigurationCoverageResult",
    "enumerate_restrictions",
    "signature_coverage",
    "configuration_coverage",
    # v0.1.6 (scheduling adapter: instance -> Holant configuration -> 4 coordinates)
    "Job",
    "Machine",
    "SchedulingInstance",
    "CompiledInstance",
    "InstanceCoordinates",
    "compile_to_holant",
    "compile_to_holant_time_slot",
    "instance_coordinates",
    # v0.2.0a6 (weighted compilation + end-to-end min-cost schedule)
    "WeightedCompiledInstance",
    "MinCostScheduleResult",
    "compile_to_holant_time_slot_weighted",
    "min_cost_schedule",
    # v0.2.0a8 (polymorphic four-coordinate diagnostic for weighted instances)
    "TropicalInstanceCoordinates",
    "tropical_instance_coordinates",
    # v0.2.0a10 (network_flow domain module)
    "FlowNode",
    "FlowEdge",
    "MinCostFlowInstance",
    "MinCostFlowResult",
    "min_cost_flow",
    "max_flow_value",
    # v0.2.0a11 (rostering domain module)
    "Employee",
    "Shift",
    "RosteringInstance",
    "RosteringResult",
    "min_cost_roster",
    # v0.2.0a12 (MDM domain module)
    "Record",
    "EntityCandidate",
    "MDMInstance",
    "MDMResult",
    "min_cost_dedup",
    # v0.1.7 (SWF parser: Parallel Workloads Archive traces -> SchedulingInstance)
    "SWFJob",
    "SWFHeader",
    "SWFWorkload",
    "parse_swf",
    "parse_swf_string",
    "instance_from_window",
    "instance_from_snapshot",
    # v0.2.0a1 (Tropical Holant kernel: semiring choice for argmin / optimisation)
    "Semiring",
    "StandardSemiring",
    "TropicalMinPlusSemiring",
    # v0.2.0a3 (polynomial-time tropical Pfaffian: Hungarian / Jonker-Volgenant)
    "hungarian_min_cost",
    "detect_bipartite_block_structure",
    "extract_bipartite_cost_matrix",
    # v0.2.0a4 (non-bipartite polynomial-time tropical Pfaffian: Edmonds via NetworkX)
    "min_weight_perfect_matching",
    # structured-pattern matched detection ("information filtering" via the kernel)
    "MatchgateFamilyDetector",
    # Examples module
    "examples",
]
