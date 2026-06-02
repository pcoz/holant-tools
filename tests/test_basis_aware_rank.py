"""Tests for the v0.4.0a4 basis-aware matchgate rank (parity-split rank-<=-2
theorem) and its verifier, plus the configuration-level variant.

The structural theorem says: for symmetric signatures, the basis-aware
matchgate rank is in {0, 1, 2}. For configurations, the configuration-level
basis-aware rank is also in {0, 1, 2}: 0 iff every signature is zero, 1 iff
SRP-feasible (Cai-Lu 2011), 2 otherwise (via uniform parity-split).

Tests cover:
  - rank 0/1/2 happy paths on canonical signatures.
  - verifier passes on correct decompositions.
  - verifier catches hand-crafted corruptions (sum mismatch, component not
    matchgate, basis mismatch, length mismatch).
  - configuration-level rank + verifier on SRP-feasible and -infeasible
    configurations.
"""

from sympy import sympify, simplify

from holant_tools import (
    basis_aware_matchgate_rank,
    BasisAwareMatchgateRankResult,
    verify_basis_aware_matchgate_rank_decomposition,
    configuration_basis_aware_matchgate_rank,
    ConfigurationBasisAwareMatchgateRankResult,
    verify_configuration_basis_aware_matchgate_rank_decomposition,
    VERIFY_OK,
    VERIFY_RANK_2_SUM_MISMATCH,
    VERIFY_RANK_2_COMPONENT_NOT_MATCHGATE,
    VERIFY_UNDECIDED,
    VERIFY_CONFIG_OK,
    VERIFY_CONFIG_BASIS_MISMATCH,
    VERIFY_CONFIG_PER_SIGNATURE_FAILURE,
    VERIFY_CONFIG_LENGTH_MISMATCH,
    VERIFY_CONFIG_UNDECIDED,
)
from holant_tools.signatures import Signature


# ---------------------------------------------------------------------------
# Single-signature basis-aware rank
# ---------------------------------------------------------------------------

def test_basis_aware_matchgate_rank_zero():
    r = basis_aware_matchgate_rank(Signature(values=(0, 0, 0)))
    assert r.rank == 0 and r.status == "zero"


def test_basis_aware_matchgate_rank_eq2_realisable():
    sig = Signature(values=(1, 0, 1), name="EQ_2")
    r = basis_aware_matchgate_rank(sig)
    assert r.rank == 1 and r.status == "rank_1"
    assert r.standard_basis_rank == 1
    assert r.witness_basis is not None


def test_basis_aware_matchgate_rank_or3_realisable():
    sig = Signature(values=(0, 1, 1, 1), name="OR_3", kind="generator")
    r = basis_aware_matchgate_rank(sig)
    assert r.rank == 1 and r.status == "rank_1"


def test_basis_aware_matchgate_rank_hankel_rank_3_not_realisable():
    """Cai-Lu Thm 2.5: signature with Hankel rank >= 3 isn't matchgate on any basis."""
    values = tuple(1 + 2**w + 3**w for w in range(6))
    sig = Signature(values=values, name="SUM_3_EXP")
    r = basis_aware_matchgate_rank(sig)
    assert r.rank is None
    assert r.status == "rank_gt_1_decided"
    assert r.standard_basis_rank == 2


def test_basis_aware_matchgate_rank_invalid_max_rank():
    sig = Signature(values=(1, 0, 1))
    for bad in (0, 4):
        try:
            basis_aware_matchgate_rank(sig, max_rank=bad)
            assert False, f"expected ValueError for max_rank={bad}"
        except ValueError:
            pass


def test_basis_aware_rank_high_arity_xor_terminates():
    """Regression: high-arity XOR must resolve quickly (rank 1), not hang.

    The arity-7 XOR realizability system has a V-elimination factor
    (v**6 + 21*v**4 + 35*v**2 + 7) whose roots are casus-irreducibilis
    (trigonometric). The old sympy.solve path drove mpmath into an effectively
    unbounded precision-doubling loop -- a platform-dependent hang that took
    out CI on windows / CPython 3.13. The SRP intersection now decides
    feasibility by exact Groebner-basis saturation (no evalf), so these must
    return promptly. We bound the wall time as a hard guard against any
    re-introduction of a numeric-evaluation path.
    """
    import time

    for arity in (3, 5, 7, 9):
        values = tuple(w % 2 for w in range(arity + 1))  # 1 iff odd Hamming weight
        sig = Signature(values=values, name=f"XOR_{arity}")
        start = time.time()
        r = basis_aware_matchgate_rank(sig)
        elapsed = time.time() - start
        assert r.rank == 1, f"arity-{arity} XOR: rank {r.rank}, expected 1"
        assert r.status == "rank_1"
        assert elapsed < 30, (
            f"arity-{arity} XOR took {elapsed:.1f}s -- a numeric-evaluation "
            f"(evalf) path has likely been re-introduced into the SRP solver"
        )


# ---------------------------------------------------------------------------
# Parity-split rank-2 construction
# ---------------------------------------------------------------------------

def test_basis_aware_rank_2_parity_split_construction():
    """The parity-split decomposition reconstructs sigma exactly."""
    values = tuple(1 + 2**w + 3**w for w in range(6))
    sig = Signature(values=values, name="SUM_3_EXP")
    r = basis_aware_matchgate_rank(sig, max_rank=2)
    assert r.rank == 2
    assert r.status == "rank_2"
    assert r.witness_basis == {"u": 1, "v": -1}
    assert r.decomposition_components is not None
    assert len(r.decomposition_components) == 2
    sigma_1, parity_1 = r.decomposition_components[0]
    sigma_2, parity_2 = r.decomposition_components[1]
    assert parity_1 == "even" and parity_2 == "odd"
    for w in range(len(values)):
        residual = simplify(
            sympify(sigma_1.values[w]) + sympify(sigma_2.values[w])
            - sympify(values[w])
        )
        assert residual == 0, f"reconstruction failed at w={w}"


# ---------------------------------------------------------------------------
# Single-signature verifier
# ---------------------------------------------------------------------------

def test_verify_rank_0_passes():
    sig = Signature(values=(0, 0, 0, 0))
    r = basis_aware_matchgate_rank(sig)
    v = verify_basis_aware_matchgate_rank_decomposition(sig, r)
    assert v.equivalent and v.reason_code == VERIFY_OK


def test_verify_rank_1_passes_on_eq2():
    sig = Signature(values=(1, 0, 1), name="EQ_2")
    r = basis_aware_matchgate_rank(sig)
    v = verify_basis_aware_matchgate_rank_decomposition(sig, r)
    assert v.equivalent and v.reason_code == VERIFY_OK


def test_verify_rank_2_passes_on_sum_3_exp():
    values = tuple(1 + 2**w + 3**w for w in range(6))
    sig = Signature(values=values, name="SUM_3_EXP")
    r = basis_aware_matchgate_rank(sig, max_rank=2)
    v = verify_basis_aware_matchgate_rank_decomposition(sig, r)
    assert v.equivalent, f"verifier rejected: {v.reason_text}"
    assert v.reason_code == VERIFY_OK


def test_verify_catches_rank_2_sum_mismatch_corruption():
    """Shift sigma_1 by +1 so sigma_1 + sigma_2 != sigma -> SUM_MISMATCH."""
    values = tuple(1 + 2**w + 3**w for w in range(6))
    sig = Signature(values=values, name="SUM_3_EXP")
    r = basis_aware_matchgate_rank(sig, max_rank=2)
    sigma_1, parity_1 = r.decomposition_components[0]
    sigma_2, parity_2 = r.decomposition_components[1]
    bad_sigma_1 = Signature(
        values=tuple(v + 1 for v in sigma_1.values), name="bad_sigma_1",
    )
    bad_result = BasisAwareMatchgateRankResult(
        rank=2,
        witness_basis=r.witness_basis,
        branch=None,
        decomposition_components=[(bad_sigma_1, parity_1), (sigma_2, parity_2)],
        standard_basis_rank=r.standard_basis_rank,
        status="rank_2",
        notes="corrupted",
    )
    v = verify_basis_aware_matchgate_rank_decomposition(sig, bad_result)
    assert not v.equivalent
    assert v.reason_code == VERIFY_RANK_2_SUM_MISMATCH


def test_verify_catches_rank_2_not_matchgate_corruption():
    """Replace sigma_1 with a non-matching signature; sigma_2 absorbs the
    sum but won't be matchgate on the claimed basis."""
    values = tuple(1 + 2**w + 3**w for w in range(6))
    sig = Signature(values=values, name="SUM_3_EXP")
    r = basis_aware_matchgate_rank(sig, max_rank=2)
    fake_sigma_1 = Signature(values=(1, 0, 0, 0, 0, 1), name="fake")
    compensating = Signature(
        values=tuple(
            sympify(values[w]) - sympify(fake_sigma_1.values[w]) for w in range(6)
        ),
        name="compensating",
    )
    bad_result = BasisAwareMatchgateRankResult(
        rank=2,
        witness_basis=r.witness_basis,
        branch=None,
        decomposition_components=[(fake_sigma_1, "even"), (compensating, "odd")],
        standard_basis_rank=r.standard_basis_rank,
        status="rank_2",
        notes="corrupted",
    )
    v = verify_basis_aware_matchgate_rank_decomposition(sig, bad_result)
    assert not v.equivalent
    assert v.reason_code == VERIFY_RANK_2_COMPONENT_NOT_MATCHGATE


def test_verify_skips_rank_gt_1_decided():
    """max_rank=1 on a rank>1 sig -> verifier returns UNDECIDED."""
    values = tuple(1 + 2**w + 3**w for w in range(6))
    sig = Signature(values=values, name="SUM_3_EXP")
    r = basis_aware_matchgate_rank(sig, max_rank=1)
    assert r.status == "rank_gt_1_decided"
    v = verify_basis_aware_matchgate_rank_decomposition(sig, r)
    assert v.reason_code == VERIFY_UNDECIDED


# ---------------------------------------------------------------------------
# Configuration-level basis-aware rank
# ---------------------------------------------------------------------------

def test_configuration_rank_0_all_zero():
    sigs = [Signature(values=(0, 0, 0)), Signature(values=(0, 0, 0, 0))]
    r = configuration_basis_aware_matchgate_rank(sigs)
    assert r.rank == 0 and r.status == "rank_0"
    v = verify_configuration_basis_aware_matchgate_rank_decomposition(sigs, r)
    assert v.equivalent and v.reason_code == VERIFY_CONFIG_OK


def test_configuration_rank_1_srp_feasible():
    """Cai-Lu sec 5.1 #_7 example: SRP-feasible -> configuration rank 1."""
    sig1 = Signature(values=(1, 0, 1), name="EQ_2")
    sig2 = Signature(values=(0, 1, 1, 1), name="OR_3", kind="generator")
    r = configuration_basis_aware_matchgate_rank(
        [sig1, sig2], max_rank=2, modulus=7,
    )
    assert r.rank == 1 and r.status == "rank_1"
    assert r.common_basis is not None
    assert all(per.rank == 1 for per in r.per_signature_results)
    v = verify_configuration_basis_aware_matchgate_rank_decomposition(
        [sig1, sig2], r,
    )
    assert v.equivalent and v.reason_code == VERIFY_CONFIG_OK


def test_configuration_rank_2_srp_infeasible():
    """SRP-infeasible -> rank 2 via uniform parity-split on common basis."""
    sig_A = Signature(
        values=tuple(1 + 2**w + 3**w for w in range(6)), name="SUM_3_EXP",
    )
    sig_B = Signature(values=(1, 1, 1, 1, 1, 1), name="all_ones")
    r = configuration_basis_aware_matchgate_rank(
        [sig_A, sig_B], max_rank=2,
    )
    assert r.rank == 2 and r.status == "rank_2"
    assert r.common_basis == {"u": 1, "v": -1}
    v = verify_configuration_basis_aware_matchgate_rank_decomposition(
        [sig_A, sig_B], r,
    )
    assert v.equivalent and v.reason_code == VERIFY_CONFIG_OK


def test_configuration_rank_gt_1_decided_max_rank_1():
    sig_A = Signature(
        values=tuple(1 + 2**w + 3**w for w in range(6)), name="SUM_3_EXP",
    )
    sig_B = Signature(values=(1, 1, 1, 1, 1, 1), name="all_ones")
    r = configuration_basis_aware_matchgate_rank([sig_A, sig_B], max_rank=1)
    assert r.status == "rank_gt_1_decided"
    v = verify_configuration_basis_aware_matchgate_rank_decomposition(
        [sig_A, sig_B], r,
    )
    assert v.reason_code == VERIFY_CONFIG_UNDECIDED


def test_configuration_verifier_catches_basis_mismatch():
    """Per-signature result claims a different basis from the configuration's
    common_basis -> BASIS_MISMATCH (enforces shared-basis constraint)."""
    sig_A = Signature(
        values=tuple(1 + 2**w + 3**w for w in range(6)), name="SUM_3_EXP",
    )
    sig_B = Signature(values=(1, 1, 1, 1, 1, 1), name="all_ones")
    r = configuration_basis_aware_matchgate_rank([sig_A, sig_B], max_rank=2)
    per_A = r.per_signature_results[0]
    per_B = r.per_signature_results[1]
    bad_per_B = BasisAwareMatchgateRankResult(
        rank=per_B.rank,
        witness_basis={"u": 2, "v": 3},
        branch=per_B.branch,
        decomposition_components=per_B.decomposition_components,
        standard_basis_rank=per_B.standard_basis_rank,
        status=per_B.status,
        notes="corrupted basis",
    )
    bad_result = ConfigurationBasisAwareMatchgateRankResult(
        rank=r.rank,
        common_basis=r.common_basis,
        per_signature_results=[per_A, bad_per_B],
        status=r.status,
        notes="corrupted",
    )
    v = verify_configuration_basis_aware_matchgate_rank_decomposition(
        [sig_A, sig_B], bad_result,
    )
    assert not v.equivalent
    assert v.reason_code == VERIFY_CONFIG_BASIS_MISMATCH
    assert v.failed_signature_index == 1


def test_configuration_verifier_catches_per_signature_corruption():
    """Corrupted per-signature decomposition -> PER_SIGNATURE_FAILURE."""
    sig_A = Signature(
        values=tuple(1 + 2**w + 3**w for w in range(6)), name="SUM_3_EXP",
    )
    sig_B = Signature(values=(1, 1, 1, 1, 1, 1), name="all_ones")
    r = configuration_basis_aware_matchgate_rank([sig_A, sig_B], max_rank=2)
    per_A = r.per_signature_results[0]
    sigma_1, parity_1 = per_A.decomposition_components[0]
    sigma_2, parity_2 = per_A.decomposition_components[1]
    bad_sigma_1 = Signature(
        values=tuple(v + 1 for v in sigma_1.values), name="bad",
    )
    bad_per_A = BasisAwareMatchgateRankResult(
        rank=2,
        witness_basis=per_A.witness_basis,
        branch=None,
        decomposition_components=[(bad_sigma_1, parity_1), (sigma_2, parity_2)],
        standard_basis_rank=per_A.standard_basis_rank,
        status="rank_2",
        notes="corrupted",
    )
    bad_result = ConfigurationBasisAwareMatchgateRankResult(
        rank=r.rank,
        common_basis=r.common_basis,
        per_signature_results=[bad_per_A, r.per_signature_results[1]],
        status=r.status,
        notes="corrupted",
    )
    v = verify_configuration_basis_aware_matchgate_rank_decomposition(
        [sig_A, sig_B], bad_result,
    )
    assert not v.equivalent
    assert v.reason_code == VERIFY_CONFIG_PER_SIGNATURE_FAILURE
    assert v.failed_signature_index == 0


def test_configuration_verifier_catches_length_mismatch():
    sig = Signature(values=(1, 0, 1))
    r = configuration_basis_aware_matchgate_rank([sig], max_rank=2)
    v = verify_configuration_basis_aware_matchgate_rank_decomposition(
        [sig, sig], r,
    )
    assert not v.equivalent
    assert v.reason_code == VERIFY_CONFIG_LENGTH_MISMATCH
