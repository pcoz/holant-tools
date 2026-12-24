"""The exact Pfaffian must be exact at every size.

Before the fix, `exact_planar_pfaffian` rebuilt its answer from 12 fixed
primes (about 359 binary places together) and never checked that the true
Pfaffian was smaller. Above that size it returned a different whole number
with no warning, and `holant_planar` / `holant_genus_g` passed it on. It
also converted every entry to int64 before reducing it, so a whole-number
matrix with an entry of 64 binary places or more raised OverflowError.

After the fix the routine bounds |Pf(K)| from the matrix itself (Hadamard,
in exact integers), uses enough primes for that bound, and reduces each
entry modulo each prime from exact Python integers.
"""
import math
import random

import numpy as np
import pytest
from sympy import Matrix, Rational

from holant_tools import holant_genus_g, holant_planar
from holant_tools.holant import pfaffian
from holant_tools.kasteleyn import kasteleyn_orient
from holant_tools.planar_pfaffian import _DEFAULT_PRIMES, exact_planar_pfaffian


# The 12 default primes hold results of up to this many binary places.
_OLD_LIMIT_BITS = (math.prod(_DEFAULT_PRIMES) // 2).bit_length()


def _block_matrix(weights):
    """Skew matrix of separate 2x2 blocks [[0, w], [-w, 0]]. Its Pfaffian is
    the product of the weights."""
    n = 2 * len(weights)
    M = Matrix.zeros(n, n)
    for k, w in enumerate(weights):
        M[2 * k, 2 * k + 1] = w
        M[2 * k + 1, 2 * k] = -w
    return M


def _block_weights(blocks, k):
    """`blocks` weights just above 2^k, the first one negative, so that the
    product has blocks * k + 1 binary places and a minus sign."""
    weights = [2 ** k + i + 1 for i in range(blocks)]
    weights[0] = -weights[0]
    return weights


def _dense_skew(n, bits, seed):
    """Dense skew matrix with entries of up to `bits` binary places, the
    same on every run."""
    rng = random.Random(seed)
    M = Matrix.zeros(n, n)
    for i in range(n):
        for j in range(i + 1, n):
            v = rng.randrange(1, 2 ** bits) * rng.choice((1, -1))
            M[i, j] = v
            M[j, i] = -v
    return M


def _build_planar_grid(n):
    """Build an n x n planar grid: vertices, edges, rotation system."""
    verts = [(i, j) for i in range(n) for j in range(n)]
    edges = []
    for i in range(n):
        for j in range(n):
            if j < n - 1:
                edges.append(((i, j), (i, j + 1)))
            if i < n - 1:
                edges.append(((i, j), (i + 1, j)))
    rot = {}
    for i in range(n):
        for j in range(n):
            neighbours = []
            if j < n - 1: neighbours.append((i, j + 1))
            if i < n - 1: neighbours.append((i + 1, j))
            if j > 0: neighbours.append((i, j - 1))
            if i > 0: neighbours.append((i - 1, j))
            rot[(i, j)] = neighbours
    return verts, edges, rot


# ----------------------------------------------- results over the old limit
@pytest.mark.parametrize("blocks, k, places", [
    (8, 44, 353),     # under the old limit: right before and after
    (8, 45, 361),     # just over it: wrong before
    (8, 50, 401),
    (8, 60, 481),
    (32, 62, 1985),   # needs 67 primes or more
])
def test_block_matrix_of_any_size_is_exact(blocks, k, places):
    """Block matrices whose Pfaffian is known: the product of the blocks."""
    weights = _block_weights(blocks, k)
    expected = math.prod(weights)
    assert expected < 0
    assert abs(expected).bit_length() == places
    assert all(abs(w) < 2 ** 63 for w in weights)       # entries fit int64
    assert exact_planar_pfaffian(_block_matrix(weights)) == expected


def test_dense_matrix_over_the_old_limit_matches_exact_path():
    """A dense 16x16 skew matrix with 48-bit entries: every elimination step
    is exercised, and the Pfaffian has more places than 12 primes hold."""
    M = _dense_skew(16, 48, seed=20261223)
    expected = pfaffian(M)
    assert expected.is_integer
    assert abs(int(expected)).bit_length() > _OLD_LIMIT_BITS
    assert exact_planar_pfaffian(M) == int(expected)
    assert holant_planar(M, fast=False) == expected


def test_holant_planar_is_exact_over_the_old_limit():
    """`holant_planar` sends integer matrices of size >= 16 to the fast path
    and must return what the exact rational path returns."""
    for blocks, k in ((8, 50), (8, 60), (32, 62)):
        M = _block_matrix(_block_weights(blocks, k))
        expected = math.prod(_block_weights(blocks, k))
        assert holant_planar(M) == expected
        assert holant_planar(M) == holant_planar(M, fast=False)
    D = _dense_skew(16, 48, seed=7)
    assert holant_planar(D) == holant_planar(D, fast=False)


def test_holant_genus_g_is_exact_over_the_old_limit():
    """`holant_genus_g` sums four Pfaffians for genus 1. Each is over the old
    limit; the signed sum must equal the exact rational path's."""
    matrices = {
        (0, 0): _block_matrix(_block_weights(8, 50)),
        (0, 1): _block_matrix(_block_weights(8, 51)),
        (1, 0): _dense_skew(16, 48, seed=11),
        (1, 1): _dense_skew(16, 48, seed=12),
    }
    fast = holant_genus_g(matrices, 1)
    slow = holant_genus_g(matrices, 1, fast=False)
    assert fast == slow
    by_hand = Rational(
        math.prod(_block_weights(8, 50)) + math.prod(_block_weights(8, 51))
        + int(pfaffian(matrices[(1, 0)])) - int(pfaffian(matrices[(1, 1)])),
        2,
    )
    assert fast == by_hand


# ------------------------------------------------------------ large entries
@pytest.mark.parametrize("bits", [100, 3000])
def test_large_entries_match_exact_path(bits):
    """Entries far over 64 binary places go through the fast path and give
    what the exact rational path gives."""
    M = _dense_skew(16, bits, seed=bits)
    assert max(abs(int(v)) for v in M).bit_length() > 64
    expected = pfaffian(M)
    assert exact_planar_pfaffian(M) == int(expected)
    assert holant_planar(M) == expected


def test_large_entries_in_other_containers():
    """The same matrix as nested lists and as a numpy object array."""
    M = _dense_skew(8, 200, seed=3)
    expected = int(pfaffian(M))
    rows = [[int(M[i, j]) for j in range(8)] for i in range(8)]
    assert exact_planar_pfaffian(rows) == expected
    assert exact_planar_pfaffian(np.array(rows, dtype=object)) == expected


def test_one_large_entry_in_a_block_matrix():
    """The smallest case that used to raise OverflowError."""
    weights = [2 ** 50] * 8
    weights[0] = 2 ** 70
    M = _block_matrix(weights)
    assert exact_planar_pfaffian(M) == 2 ** 420
    assert holant_planar(M) == 2 ** 420


# ------------------------------------------- explicit primes that are too few
def test_explicit_primes_too_few_raises():
    """Primes passed by the caller whose product cannot hold the result: an
    error that names the binary places needed, and no number."""
    M = _block_matrix(_block_weights(8, 50))            # 401 binary places
    result = None
    with pytest.raises(ValueError, match="binary places"):
        result = exact_planar_pfaffian(M, primes=list(_DEFAULT_PRIMES))
    assert result is None
    with pytest.raises(ValueError, match="binary places"):
        exact_planar_pfaffian(M, primes=[1000003, 1000033],
                              auto_prime_count=False)


def test_explicit_primes_enough_are_used():
    """Primes passed by the caller that are enough give the right result."""
    M = _block_matrix(_block_weights(8, 50))
    primes = [1000003, 1000033, 1000037, 1000039, 1000081] + list(_DEFAULT_PRIMES)
    assert math.prod(primes).bit_length() > 402
    assert exact_planar_pfaffian(M, primes=primes) == math.prod(_block_weights(8, 50))


def test_matrix_that_is_not_skew_is_refused():
    """The bound rests on Pf(K)^2 = det(K), which holds for skew matrices
    only, so any other matrix is refused."""
    M = _block_matrix([3, 5, 7, 11])
    M[0, 1] = 4                                          # M[1, 0] is still -3
    with pytest.raises(ValueError, match="skew"):
        exact_planar_pfaffian(M)


# ------------------------------------- results that were right are unchanged
# The number of perfect matchings of the n by n planar grid, for the grids of
# tests/test_planar_pfaffian.py. These are counts, zero or more. Their sizes
# are those the routine gave before the bound was added (v0.7.4, commit
# 35b7fa5), when the sign was whatever the orientation happened to leave.
_GRID_RESULTS_BEFORE = {
    2: 2, 3: 0, 4: 36, 5: 0, 6: 6728, 7: 0, 8: 12988816, 9: 0,
    10: 258584046368, 11: 0, 12: 53060477521960000, 13: 0,
    14: 112202208776036178000000, 15: 0,
    16: 2444888770250892795802079170816,
}


@pytest.mark.parametrize("n", sorted(_GRID_RESULTS_BEFORE))
def test_grid_results_are_unchanged(n):
    """Every planar grid of the existing tests gives the same number as
    before the bound was added. The values are counts of perfect matchings:
    `kasteleyn_orient` normalises its orientation so that the Pfaffian is
    the count itself, so each is zero or more."""
    verts, edges, rot = _build_planar_grid(n)
    K = kasteleyn_orient(verts, edges, rot)
    assert exact_planar_pfaffian(K) == _GRID_RESULTS_BEFORE[n]


def test_other_ways_of_calling_are_unchanged():
    """The 6x6 grid through each argument the routine takes."""
    verts, edges, rot = _build_planar_grid(6)
    K = kasteleyn_orient(verts, edges, rot)
    custom = [1000003, 1000033, 1000037, 1000039, 1000081]
    assert exact_planar_pfaffian(K, primes=custom) == 6728
    assert exact_planar_pfaffian(K, bound=6728) == 6728
    assert exact_planar_pfaffian(K, bound=6728, auto_prime_count=False) == 6728
    assert exact_planar_pfaffian(K, auto_prime_count=False) == 6728
    K_int = np.array([[int(K[i, j]) for j in range(36)] for i in range(36)])
    assert exact_planar_pfaffian(K_int) == 6728
    assert exact_planar_pfaffian(K_int.astype(float)) == 6728
    assert exact_planar_pfaffian(K_int.tolist()) == 6728


def test_empty_matrix_is_one():
    """The Pfaffian of the 0x0 matrix is 1, as before."""
    assert exact_planar_pfaffian(Matrix.zeros(0, 0)) == 1
