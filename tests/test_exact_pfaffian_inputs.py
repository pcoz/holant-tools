"""What `exact_planar_pfaffian` refuses: moduli it cannot compute with rightly,
entries that are not whole numbers, and a stated bound that is false.

Each refusal tested here used to be a wrong number returned without
warning. The tests of what is still accepted guard the other side.
"""

import numpy as np
import pytest
from sympy import Matrix, Rational, Symbol, isprime

from holant_tools import exact_planar_pfaffian, holant_planar, pfaffian
import holant_tools.planar_pfaffian as planar_pfaffian


def _dense_skew(n, low, high, seed):
    rng = np.random.default_rng(seed)
    A = rng.integers(low, high, size=(n, n))
    K = np.triu(A, 1)
    return K - K.T


def _block_rows(weights):
    n = 2 * len(weights)
    rows = [[0] * n for _ in range(n)]
    for k, w in enumerate(weights):
        rows[2 * k][2 * k + 1] = w
        rows[2 * k + 1][2 * k] = -w
    return rows


# ------------------------------------------------------- the modulus limit
def test_modulus_limit_is_the_largest_that_cannot_overflow():
    """The elimination step forms a - f*b with 0 <= a, f, b < p in int64."""
    p = planar_pfaffian._MODULUS_LIMIT
    assert p * (p - 1) <= 2 ** 63 - 1
    assert (p + 1) * p > 2 ** 63 - 1


def test_prime_over_the_limit_is_refused():
    """Two primes near 2^62 used to give a wrong number without warning."""
    K = _dense_skew(16, -9, 10, seed=5)
    big = [4611686018427387847, 4611686018427387817]
    assert all(isprime(p) for p in big)
    result = None
    with pytest.raises(ValueError, match="too large"):
        result = exact_planar_pfaffian(K, primes=big)
    assert result is None


def test_prime_just_over_the_limit_is_refused():
    p = 3037000507
    assert isprime(p) and p > planar_pfaffian._MODULUS_LIMIT
    K = _dense_skew(8, -9, 10, seed=6)
    with pytest.raises(ValueError, match="too large"):
        exact_planar_pfaffian(K, primes=[p, 1073741789])


def test_primes_up_to_the_limit_give_the_exact_result():
    """The largest primes that are allowed compute rightly."""
    primes = [3037000493, 3037000453]
    assert all(isprime(p) and p <= planar_pfaffian._MODULUS_LIMIT
               for p in primes)
    for seed in range(6):
        K = _dense_skew(16, -9, 10, seed=seed)
        expected = int(pfaffian(Matrix(K.tolist())))
        assert exact_planar_pfaffian(K, primes=primes) == expected


def test_modular_routine_refuses_a_modulus_over_the_limit():
    with pytest.raises(ValueError, match="too large"):
        planar_pfaffian._pfaffian_mod_p(
            np.zeros((2, 2), dtype=np.int64), 2 ** 40 + 15)


def test_modulus_that_is_not_prime_is_refused():
    K = _dense_skew(8, -9, 10, seed=7)
    with pytest.raises(ValueError, match="not a prime"):
        exact_planar_pfaffian(K, primes=[1000003, 1000033, 1000035])
    with pytest.raises(ValueError, match="not a prime"):
        exact_planar_pfaffian(K, primes=[1, 1000003, 1000033])


def test_prime_given_twice_is_refused():
    K = _dense_skew(8, -9, 10, seed=8)
    with pytest.raises(ValueError, match="more than once"):
        exact_planar_pfaffian(K, primes=[1000003, 1000003, 1000033])


# ------------------------------------------- entries that are not whole numbers
def test_float_matrix_with_fractions_is_refused():
    """Pf = 1.5 * 2.5 = 3.75. The routine used to truncate each entry and
    return 2."""
    K = np.zeros((4, 4))
    K[0, 1], K[1, 0] = 1.5, -1.5
    K[2, 3], K[3, 2] = 2.5, -2.5
    result = None
    with pytest.raises(ValueError, match="not a whole number"):
        result = exact_planar_pfaffian(K)
    assert result is None


def test_rational_matrix_with_fractions_is_refused():
    M = Matrix([[0, Rational(3, 2)], [Rational(-3, 2), 0]])
    with pytest.raises(ValueError, match="not a whole number"):
        exact_planar_pfaffian(M)
    assert pfaffian(M) == Rational(3, 2)


def test_nan_and_infinity_are_refused():
    for bad in (float("nan"), float("inf")):
        K = [[0, bad], [-bad, 0]]
        with pytest.raises(ValueError, match="not a whole number"):
            exact_planar_pfaffian(K)


def test_symbolic_entry_raises_type_error_as_before():
    x = Symbol("x")
    with pytest.raises(TypeError):
        exact_planar_pfaffian(Matrix([[0, x], [-x, 0]]))


def test_whole_numbers_held_as_floats_or_rationals_are_taken():
    """2.0 is a whole number; so is Rational(6, 2)."""
    assert exact_planar_pfaffian(np.array([[0, 2.0], [-2.0, 0]])) == 2
    assert exact_planar_pfaffian(Matrix([[0, Rational(6, 2)],
                                         [Rational(-6, 2), 0]])) == 3
    K = _dense_skew(16, -50, 51, seed=9)
    expected = int(pfaffian(Matrix(K.tolist())))
    assert exact_planar_pfaffian(K.astype(float)) == expected


def test_holant_planar_sends_fractions_to_the_rational_path():
    """`holant_planar` never hands a matrix with fractions to the routine."""
    n = 16
    M = Matrix.zeros(n, n)
    for k in range(0, n, 2):
        M[k, k + 1] = Rational(3, 2)
        M[k + 1, k] = Rational(-3, 2)
    assert holant_planar(M) == Rational(3, 2) ** 8


# ----------------------------------------------------- a stated bound
def test_false_bound_is_refused():
    """Pf = 10^48. With bound=1000 the routine used to return 198331668."""
    rows = _block_rows([10 ** 6] * 8)
    result = None
    with pytest.raises(ValueError, match="bound"):
        result = exact_planar_pfaffian(rows, bound=1000)
    assert result is None
    with pytest.raises(ValueError, match="bound"):
        exact_planar_pfaffian(rows, bound=10 ** 48 - 1)


def test_true_bound_gives_the_exact_result():
    rows = _block_rows([10 ** 6] * 8)
    assert exact_planar_pfaffian(rows, bound=10 ** 48) == 10 ** 48
    assert exact_planar_pfaffian(rows, bound=10 ** 60) == 10 ** 48
    neg = _block_rows([-(10 ** 6)] + [10 ** 6] * 7)
    assert exact_planar_pfaffian(neg, bound=10 ** 48) == -(10 ** 48)


def test_bound_does_not_choose_the_primes():
    """Primes too few for the matrix's own bound are refused even when the
    caller's bound would have let them through."""
    rows = _block_rows([10 ** 6] * 8)                   # 160 binary places
    with pytest.raises(ValueError, match="binary places"):
        exact_planar_pfaffian(rows, primes=[1000003, 1000033], bound=1000)
