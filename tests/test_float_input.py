"""Floating-point input to the exact realizability code.

Before the fix, a float anywhere in a signature made both SRP solvers report
"feasible" with an empty witness for every configuration, including ones that
are infeasible with the same values given exactly: sympy returns the unit
ideal as [1.0], and Float(1.0) == Integer(1) is False.
"""
import warnings

import pytest
import sympy
from sympy import Float, Rational, S

import holant_tools as ht
from holant_tools import InexactInputWarning
from holant_tools._exact import to_exact
from holant_tools.intersection import _solve_complex
from holant_tools.realizability import U, V


def _agreement(a, b):
    return ht.from_symmetric([a, b, a], kind="recognizer", name="agreement")


def _eq(d):
    return ht.from_symmetric([int(j in (0, d)) for j in range(d + 1)],
                             kind="generator", name=f"equality{d}")


def _quiet(fn, *args):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", InexactInputWarning)
        return fn(*args)


# ----------------------------------------------------------------- to_exact
def test_to_exact_leaves_exact_values_alone():
    x = sympy.Symbol("x")
    for v in (0, 1, -3, Rational(2, 7), sympy.sqrt(2), x + 1, sympy.I):
        assert to_exact(v) == sympy.sympify(v)


def test_to_exact_gives_the_stored_rational():
    with pytest.warns(InexactInputWarning):
        assert to_exact(0.5) == Rational(1, 2)
    with pytest.warns(InexactInputWarning):
        assert to_exact(0.1) == Rational(3602879701896397, 36028797018963968)
    with pytest.warns(InexactInputWarning):
        assert to_exact(0.5 + 0.25j) == Rational(1, 2) + Rational(1, 4) * sympy.I


def test_integer_valued_floats_convert_without_warning():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert to_exact(2.0) == 2 and to_exact(2.0).is_Integer
        assert to_exact(0.0) == 0 and to_exact(-1.0) == -1


def test_non_finite_values_are_refused():
    for bad in (float("nan"), float("inf"), -float("inf")):
        with pytest.raises(ValueError):
            to_exact(bad)


# --------------------------------------------------------------- signatures
def test_signature_values_are_exact_and_zero_is_recognised():
    sig = _quiet(ht.from_symmetric, [0.0, 0.5, 0.0])
    assert not any(v.atoms(Float) for v in sig.values)
    assert sig.values == (S.Zero, Rational(1, 2), S.Zero)
    assert ht.from_symmetric([0.0, 0.0, 0.0]).is_zero()


def test_non_symmetric_signature_values_are_exact():
    sig = _quiet(ht.from_non_symmetric, {(0, 1): 0.5, (1, 0): -0.5}, 2)
    assert not any(sympy.sympify(v).atoms(Float) for v in sig.values.values())
    assert sig.values[(0, 1)] == Rational(1, 2)


def test_float_signature_warns_once_per_construction():
    with pytest.warns(InexactInputWarning, match="exact rational"):
        ht.from_symmetric([2.5, 0.4, 2.5])


# ------------------------------------------------------------------ solvers
@pytest.mark.parametrize("a,b", [(2.0, 0.5), (3.0, 0.25),
                                 (2.0137527074704766, 0.4965853037914095)])
def test_float_input_decides_as_the_same_values_given_exactly(a, b):
    """The regression: every solver gives the same answer for a float as for the
    rational number that float stores."""
    exact = [_agreement(Rational(a), Rational(b)), _eq(4)]
    floats = [_quiet(_agreement, a, b), _eq(4)]
    for solver in (ht.srp_solve_multi_chart, ht.srp_solve_holant_c_multi_chart):
        want, got = solver(exact), solver(floats)
        assert got.feasible == want.feasible
        assert got.witness == want.witness


def test_holant_c_with_float_agreement_is_infeasible():
    """Free pins on values beside {agreement, EQ4}: infeasible. Reported as
    feasible with witness {} before the fix."""
    sigs = [_quiet(_agreement, 2.0, 0.5), _eq(4)]
    r = ht.srp_solve_holant_c_multi_chart(sigs)
    assert r.feasible is False
    assert r.witness is None


def test_float_agreement_without_pins_is_feasible_with_a_witness():
    sigs = [_quiet(_agreement, 2.0137527074704766, 0.4965853037914095), _eq(4)]
    r = ht.srp_solve_multi_chart(sigs)
    assert r.feasible is True
    assert r.witness  # a concrete basis, not the empty dict


def test_solve_complex_sees_the_unit_ideal_with_float_coefficients():
    """U = V contradicts the chart constraint U != V whatever type the
    coefficients have."""
    assert _solve_complex([U - V]) == []
    assert _quiet(_solve_complex, [Float(2.0) * U - Float(2.0) * V]) == []
    assert _quiet(_solve_complex, [Float(0.3) * U - Float(0.3) * V]) == []
    assert _solve_complex([Float(1.0)]) == []


def test_finite_field_path_accepts_integer_valued_floats():
    exact = ht.srp_solve([ht.from_symmetric([1, 0, 1])], modulus=7)
    floats = ht.srp_solve([ht.from_symmetric([1.0, 0.0, 1.0])], modulus=7)
    assert floats.feasible == exact.feasible
