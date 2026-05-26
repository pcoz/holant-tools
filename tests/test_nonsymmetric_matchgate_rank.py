"""Tests for v0.4.0a12 non-symmetric matchgate rank via Hankel-tensor flattenings.

For a non-symmetric signature tau of arity n, the matchgate rank r satisfies
    max_A rank(M_A) <= 2^r  (Bravyi 2008 bond-dimension bound)
where M_A is the flattening matrix with rows in {0,1}^|A| and columns in
{0,1}^(n-|A|). The function returns this lower bound:
    rank_lower_bound = ceil(log_2(max_flattening_rank)).
"""

import random
from sympy import Matrix, Rational, sympify

from holant_tools import (
    nonsymmetric_matchgate_rank,
    matchgate_rank,
)
from holant_tools.signatures import Signature
from holant_tools.non_symmetric import NonSymmetricSignature
from holant_tools.holant import pfaffian


def test_zero_signature():
    sig = Signature(values=(0, 0, 0))
    r = nonsymmetric_matchgate_rank(sig)
    assert r.status == "zero"
    assert r.max_flattening_rank == 0
    assert r.rank_lower_bound == 0


def test_eq2_lower_bound_matches_symmetric_rank():
    """EQ_2 = (1, 0, 1) has matchgate rank 1; flattening rank = 2 = 2^1."""
    sig = Signature(values=(1, 0, 1), name="EQ_2")
    r = nonsymmetric_matchgate_rank(sig)
    assert r.max_flattening_rank == 2
    assert r.rank_lower_bound == 1
    # Cross-check with the symmetric-rank function (exact rank).
    assert matchgate_rank(sig).rank == 1


def test_or3_lower_bound_matches_symmetric_rank():
    sig = Signature(values=(0, 1, 1, 1), name="OR_3", kind="generator")
    r = nonsymmetric_matchgate_rank(sig)
    assert r.rank_lower_bound == 1
    assert matchgate_rank(sig).rank == 1


def test_sum_3_exp_lower_bound_matches_rank_2():
    """sum_3_exp has symmetric matchgate rank 2; flattenings give max_rank 3,
    lower bound ceil(log_2(3)) = 2 = symmetric rank."""
    vals = tuple(1 + 2**w + 3**w for w in range(6))
    sig = Signature(values=vals, name="sum_3_exp_n5")
    r_ns = nonsymmetric_matchgate_rank(sig)
    r_sym = matchgate_rank(sig)
    assert r_ns.rank_lower_bound == r_sym.rank == 2


def test_all_ones_constant_signature():
    """all_ones = (1, 1, 1, 1) has rank 1; the tensor is rank-1 (it's
    the constant tensor), so all flattenings have rank 1."""
    sig = Signature(values=(1, 1, 1, 1), name="all_ones")
    r = nonsymmetric_matchgate_rank(sig)
    assert r.max_flattening_rank == 1
    assert r.rank_lower_bound == 1


def test_random_arity_3_matchgate():
    """Random 6x6 skew matrix gives a non-symmetric arity-3 matchgate.
    Bravyi 2008 bound: flattening rank <= 2^rank, so for matchgate rank 1
    (generic arity-3) flattening rank <= 2. Lower bound from flattening
    should give rank_lower_bound = 1."""
    random.seed(42)
    n = 3
    entries = {}
    for i in range(2 * n):
        for j in range(i + 1, 2 * n):
            entries[(i, j)] = Rational(random.randint(-5, 5))
    def submat_pf(positions):
        k = len(positions)
        if k % 2 != 0: return 0
        if k == 0: return 1
        M = Matrix(k, k, lambda r, c: (
            0 if r == c else
            entries[(positions[r], positions[c])] if r < c else
            -entries[(positions[c], positions[r])]
        ))
        return pfaffian(M)
    values = {}
    for x in range(8):
        b = tuple((x >> i) & 1 for i in range(n))
        positions = []
        for i in range(n):
            if b[i] == 1:
                positions.append(2 * i)
                positions.append(2 * i + 1)
        values[b] = submat_pf(tuple(positions))
    sig = NonSymmetricSignature(values=values, arity=n, name="random_arity_3")
    r = nonsymmetric_matchgate_rank(sig)
    assert r.max_flattening_rank <= 2  # Bravyi bound for rank 1
    assert r.rank_lower_bound <= 1


def test_non_symmetric_signature_input():
    """Input as NonSymmetricSignature works the same as the auto-converted
    symmetric case."""
    # EQ_2 as a non-symmetric signature (4 values).
    vals = {(0, 0): 1, (0, 1): 0, (1, 0): 0, (1, 1): 1}
    sig = NonSymmetricSignature(values=vals, arity=2, name="EQ_2_ns")
    r = nonsymmetric_matchgate_rank(sig)
    assert r.max_flattening_rank == 2
    assert r.rank_lower_bound == 1


def test_invalid_input_raises():
    try:
        nonsymmetric_matchgate_rank([1, 0, 1])  # type: ignore[arg-type]
        assert False, "expected TypeError"
    except TypeError as e:
        assert "Signature" in str(e)


def test_flattening_dict_keys_are_subsets():
    """The flattening_ranks dict is keyed by sorted tuples of positions
    (only one of A or [n]\\A is stored)."""
    sig = Signature(values=(0, 1, 1, 1), name="OR_3", kind="generator")
    r = nonsymmetric_matchgate_rank(sig)
    for A in r.flattening_ranks:
        assert isinstance(A, tuple)
        assert all(0 <= p < sig.arity for p in A)
        assert list(A) == sorted(A)
