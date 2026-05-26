"""Tests for v0.4.0a11 Cai-Lu Form 1/2/3 explicit decomposition.

For a symmetric signature sigma of matchgate rank r with minimal recurrence
of order h = hankel_rank, the decomposition is

    sigma_k = sum_j P_j(k) * xi_j^k

where xi_j are the distinct roots of the characteristic polynomial and
P_j is a polynomial of degree (multiplicity_j - 1).
"""

from sympy import sympify, sqrt, simplify, Rational

from holant_tools import matchgate_form_decomposition
from holant_tools.signatures import Signature


def test_zero_signature():
    sig = Signature(values=(0, 0, 0, 0))
    d = matchgate_form_decomposition(sig)
    assert d.rank == 0
    assert d.overall_form == "zero"
    assert d.roots == ()
    assert d.reconstruction_check is True


def test_eq2_form_1_distinct_roots():
    sig = Signature(values=(1, 0, 1), name="EQ_2")
    d = matchgate_form_decomposition(sig)
    assert d.rank == 1
    assert d.overall_form == "Form_1"
    assert set(d.roots) == {1, -1}
    assert d.multiplicities == (1, 1)
    for coefs in d.polynomial_coefficients:
        assert coefs == (Rational(1, 2),)
    assert d.reconstruction_check is True


def test_or3_mixed_form_1_and_form_3_with_zero_root():
    sig = Signature(values=(0, 1, 1, 1), name="OR_3", kind="generator")
    d = matchgate_form_decomposition(sig)
    assert d.rank == 1
    assert d.overall_form == "mixed"
    assert set(d.roots) == {0, 1}
    assert set(d.forms) == {"Form_1", "Form_3"}
    assert d.reconstruction_check is True


def test_all_ones_form_1_single_root():
    sig = Signature(values=(1, 1, 1, 1), name="all_ones")
    d = matchgate_form_decomposition(sig)
    assert d.overall_form == "Form_1"
    assert d.roots == (1,)
    assert d.multiplicities == (1,)
    assert d.polynomial_coefficients == ((1,),)
    assert d.reconstruction_check is True


def test_powers_of_2_form_1_single_root():
    sig = Signature(values=(1, 2, 4, 8, 16), name="powers_of_2")
    d = matchgate_form_decomposition(sig)
    assert d.overall_form == "Form_1"
    assert d.roots == (2,)
    assert d.polynomial_coefficients == ((1,),)


def test_alternating_form_1_root_minus_1():
    sig = Signature(values=(1, -1, 1, -1, 1), name="alternating")
    d = matchgate_form_decomposition(sig)
    assert d.overall_form == "Form_1"
    assert d.roots == (-1,)
    assert d.polynomial_coefficients == ((1,),)


def test_fibonacci_form_1_golden_ratio_roots():
    sig = Signature(values=(1, 1, 2, 3, 5, 8), name="fibonacci")
    d = matchgate_form_decomposition(sig)
    assert d.overall_form == "Form_1"
    assert len(d.roots) == 2
    assert d.reconstruction_check is True
    phi = (1 + sqrt(5)) / 2
    psi = (1 - sqrt(5)) / 2
    assert {simplify(r) for r in d.roots} == {simplify(phi), simplify(psi)}


def test_sum_3_exp_form_1_rank_2():
    vals = tuple(1 + 2**k + 3**k for k in range(6))
    sig = Signature(values=vals, name="sum_3_exp_n5")
    d = matchgate_form_decomposition(sig)
    assert d.rank == 2
    assert d.overall_form == "Form_1"
    assert set(d.roots) == {1, 2, 3}
    assert d.multiplicities == (1, 1, 1)
    for coefs in d.polynomial_coefficients:
        assert coefs == (1,)
    assert d.reconstruction_check is True


def test_form_2_repeated_root_polynomial_in_k():
    """sigma_k = (1 + 2*k) * 1^k = 1 + 2*k. Repeated root 1, multiplicity 2,
    polynomial P(k) = 1 + 2*k."""
    sig = Signature(values=(1, 3, 5, 7, 9, 11), name="linear_in_k")
    d = matchgate_form_decomposition(sig)
    assert d.overall_form == "Form_2"
    assert d.roots == (1,)
    assert d.multiplicities == (2,)
    assert d.polynomial_coefficients == ((1, 2),)
    assert d.reconstruction_check is True


def test_form_3_degenerate_isolated_support():
    """AND_3 = (0, 0, 0, 1) has Kronecker-delta structure; reported as
    Form_3_degenerate with reconstruction_check=False."""
    sig = Signature(values=(0, 0, 0, 1), name="AND_3")
    d = matchgate_form_decomposition(sig)
    assert d.overall_form == "Form_3_degenerate"
    assert d.reconstruction_check is False
    assert "degenerate Form 3" in d.notes or "root-at-infinity" in d.notes


def test_decomposition_chains_with_matchgate_rank():
    from holant_tools import matchgate_rank
    sig = Signature(values=(1, 0, 1), name="EQ_2")
    r = matchgate_rank(sig)
    d = matchgate_form_decomposition(sig, rank_result=r)
    assert d.overall_form == "Form_1"
    assert d.rank == r.rank


def test_invalid_input_raises():
    try:
        matchgate_form_decomposition([1, 0, 1])  # type: ignore[arg-type]
        assert False, "expected TypeError"
    except TypeError as e:
        assert "Signature" in str(e)
