"""Edge lists that name a line more than once or leave lines out, one rule
for weights of every kind of number, and the input of the matching finder.

Counts are checked against a listing of every perfect matching, made here
by a routine that shares no code with the library.
"""

import math
import random
import warnings
from decimal import Decimal
from fractions import Fraction

import numpy as np
import pytest
import sympy

from holant_tools import (
    base_kasteleyn_orientation_genus_g,
    find_perfect_matching,
    holant_genus_g,
    holant_planar,
    iter_kasteleyn_orient_genus_g,
    kasteleyn_orient,
    kasteleyn_orient_genus_g,
    pair_network_sum_distribution,
    pair_network_total,
    perfect_matching_count_brute_force,
)
from holant_tools._exact import InexactInputWarning


def _listing(vertices, edges, weights=None):
    weight = {}
    for u, v in edges:
        w = 1
        if weights is not None:
            w = weights.get((u, v), weights.get((v, u), 1))
        weight[frozenset((u, v))] = w

    def go(free):
        if not free:
            return 1
        v = free[0]
        total = 0
        for u in free[1:]:
            w = weight.get(frozenset((v, u)))
            if w is not None:
                total += w * go([x for x in free[1:] if x != u])
        return total

    return go(list(vertices))


def _grid(h, w, tag="g", diagonals=()):
    pos = {(tag, i, j): (j, -i) for i in range(h) for j in range(w)}
    edges = []
    for i in range(h):
        for j in range(w):
            if j + 1 < w:
                edges.append(((tag, i, j), (tag, i, j + 1)))
            if i + 1 < h:
                edges.append(((tag, i, j), (tag, i + 1, j)))
    for i, j in diagonals:
        edges.append(((tag, i, j), (tag, i + 1, j + 1)))
    rot = {p: [] for p in pos}
    for u, v in edges:
        rot[u].append(v)
        rot[v].append(u)
    for p, nb in rot.items():
        x, y = pos[p]
        nb.sort(key=lambda q: math.atan2(pos[q][1] - y, pos[q][0] - x))
    return list(pos), edges, rot


def _torus(h, w):
    rot = {(i, j): [(i, (j + 1) % w), ((i + 1) % h, j),
                    (i, (j - 1) % w), ((i - 1) % h, j)]
           for i in range(h) for j in range(w)}
    return list(rot), [(u, x) for u in rot for x in rot[u] if u < x], rot


K33_ONE_HANDLE = {0: [4, 5, 3], 1: [5, 3, 4], 2: [3, 5, 4],
                  3: [0, 2, 1], 4: [1, 2, 0], 5: [2, 0, 1]}
PETERSEN_TWO_HANDLES = {
    0: [1, 5, 4], 1: [6, 2, 0], 2: [1, 3, 7], 3: [2, 8, 4], 4: [3, 9, 0],
    5: [8, 7, 0], 6: [8, 9, 1], 7: [2, 5, 9], 8: [3, 5, 6], 9: [6, 7, 4]}


def _lines_of(rot):
    return [(u, v) for u in rot for v in rot[u] if repr(u) < repr(v)]


def _repeated(edges, rng):
    """The same lines, some named twice, some both ways round, shuffled."""
    kind = rng.randrange(4)
    if kind == 0:
        out = [(u, v) for u, v in edges] + [(v, u) for u, v in edges]
    elif kind == 1:
        out = list(edges) + rng.sample(list(edges), max(1, len(edges) // 3))
    elif kind == 2:
        out = list(edges) + [(v, u) for u, v in rng.sample(list(edges), max(1, len(edges) // 2))]
    else:
        out = list(edges) * 3
    rng.shuffle(out)
    return out


# ---------------------------------------------------------------------------
# A line named more than once
# ---------------------------------------------------------------------------

def test_every_line_both_ways_round_is_taken():
    """A 3 by 4 grid with its list built as `[(u, w) for u in g for w in
    g[u]]`, which names every line twice. It has 11 perfect matchings."""
    verts, edges, rot = _grid(3, 4)
    both = [(u, w) for u in rot for w in rot[u]]
    assert len(both) == 2 * len(edges)
    assert holant_planar(kasteleyn_orient(verts, both, rot)) == 11
    assert abs(holant_planar(kasteleyn_orient(verts, both, rot, positive=False))) == 11
    assert kasteleyn_orient(verts, both, rot) == kasteleyn_orient(verts, edges, rot)


def test_flat_lists_with_repeated_lines_give_the_count_150_trials():
    rng = random.Random(41)
    networks = []
    for h, w in ((2, 2), (2, 3), (3, 4), (4, 4), (2, 5)):
        networks.append(_grid(h, w))
        squares = [(i, j) for i in range(h - 1) for j in range(w - 1)]
        networks.append(_grid(h, w, diagonals=rng.sample(squares, min(2, len(squares)))))
    v1, e1, r1 = _grid(2, 3, "p")
    v2, e2, r2 = _grid(2, 2, "q")
    r12 = dict(r1)
    r12.update(r2)
    networks.append((v1 + v2, e1 + e2, r12))
    trials = 0
    for _ in range(150):
        verts, edges, rot = rng.choice(networks)
        count = _listing(verts, edges)
        listed = _repeated(edges, rng)
        order = verts[:]
        rng.shuffle(order)
        which = rng.randrange(3)
        if which == 0:
            got = holant_planar(kasteleyn_orient(order, listed, rot))
        elif which == 1:
            got = abs(holant_planar(kasteleyn_orient(order, listed, rot, positive=False)))
        else:
            got = holant_genus_g(kasteleyn_orient_genus_g(order, listed, rot, 0), 0)
        assert got == count
        trials += 1
    assert trials == 150


def test_surface_lists_with_repeated_lines_give_the_count_150_trials():
    rng = random.Random(42)
    surfaces = [
        (_torus(4, 4)[0], _torus(4, 4)[1], _torus(4, 4)[2], 1),
        (_torus(3, 4)[0], _torus(3, 4)[1], _torus(3, 4)[2], 1),
        (list(range(6)), _lines_of(K33_ONE_HANDLE), K33_ONE_HANDLE, 1),
        (list(range(10)), _lines_of(PETERSEN_TWO_HANDLES), PETERSEN_TWO_HANDLES, 2),
    ]
    counts = [_listing(v, e) for v, e, _, _ in surfaces]
    assert counts[0] == 272 and counts[2] == 6 and counts[3] == 6
    for trial in range(150):
        k = rng.randrange(len(surfaces))
        verts, edges, rot, g = surfaces[k]
        listed = _repeated(edges, rng)
        if trial % 2:
            got = holant_genus_g(kasteleyn_orient_genus_g(verts, listed, rot, g), g)
        else:
            got = holant_genus_g(iter_kasteleyn_orient_genus_g(verts, listed, rot, g), g)
        assert got == counts[k]
    base = base_kasteleyn_orientation_genus_g(*surfaces[0][:2], surfaces[0][2])
    again = base_kasteleyn_orientation_genus_g(
        surfaces[0][0], surfaces[0][1] + [(v, u) for u, v in surfaces[0][1]], surfaces[0][2])
    assert base.matrix == again.matrix and len(again.faces) == 16


def test_weights_with_a_repeated_line():
    verts, edges, rot = _grid(2, 3)
    weights = {e: k + 2 for k, e in enumerate(edges)}
    both = edges + [(v, u) for u, v in edges]
    K = kasteleyn_orient(verts, both, rot, weights=weights)
    assert holant_planar(K) == _listing(verts, edges, weights)


# ---------------------------------------------------------------------------
# Lines left out
# ---------------------------------------------------------------------------

def test_lines_left_out_are_refused_by_name():
    """A 4-cycle with one of its lines missing from the list. The drawing
    is flat; what is wrong is that the list and the rotation disagree."""
    rot = {0: [1, 3], 1: [2, 0], 2: [3, 1], 3: [0, 2]}
    with pytest.raises(ValueError) as info:
        kasteleyn_orient([0, 1, 2, 3], [(0, 1), (1, 2), (2, 3)], rot)
    text = str(info.value)
    assert "leaves out 1 line" in text and "not flat" not in text
    assert "(0, 3)" in text or "(3, 0)" in text
    verts, edges, grid_rot = _grid(3, 4)
    with pytest.raises(ValueError, match="leaves out 5 line"):
        kasteleyn_orient(verts, edges[:-5], grid_rot)
    with pytest.raises(ValueError, match="leaves out"):
        kasteleyn_orient(verts, edges[1:], grid_rot, positive=False)
    with pytest.raises(ValueError, match="leaves out"):
        kasteleyn_orient_genus_g(verts, edges[1:], grid_rot, 0)
    tv, te, tr = _torus(4, 4)
    for call in (
            lambda: kasteleyn_orient_genus_g(tv, te[2:], tr, 1),
            lambda: iter_kasteleyn_orient_genus_g(tv, te[2:], tr, 1),
            lambda: base_kasteleyn_orientation_genus_g(tv, te[2:], tr)):
        with pytest.raises(ValueError, match="leaves out 2 line"):
            call()


def test_a_line_the_rotation_does_not_have_is_still_refused():
    verts, edges, rot = _grid(2, 2)
    with pytest.raises(ValueError):
        kasteleyn_orient(verts, edges + [(verts[0], verts[3])], rot)


# ---------------------------------------------------------------------------
# One rule for weights of every kind of number
# ---------------------------------------------------------------------------

TENTH_BINARY = Fraction(0.1)                       # what the float 0.1 stores
TENTH_SINGLE = Fraction(float(np.float32(0.1)))    # what a 32-bit float stores

# (the weight as given, its exact value, whether a warning is due)
TAKEN = [
    (3, Fraction(3), False),
    (Fraction(2, 7), Fraction(2, 7), False),
    (sympy.Rational(2, 7), Fraction(2, 7), False),
    (sympy.Integer(4), Fraction(4), False),
    (np.int64(5), Fraction(5), False),
    (2.0, Fraction(2), False),
    (0.1, TENTH_BINARY, True),
    (np.float64(0.1), TENTH_BINARY, True),
    (np.float32(0.1), TENTH_SINGLE, True),
    (np.float32(0.5), Fraction(1, 2), True),
    (sympy.Float(0.1), TENTH_BINARY, True),
    (sympy.Float("0.1", 40), None, True),          # a wide float: its own stored value
    (Decimal("0.1"), Fraction(1, 10), False),
    (Decimal("2"), Fraction(2), False),
]
REFUSED = [
    float("nan"), float("inf"), -float("inf"),
    np.float64("nan"), np.float32("inf"),
    sympy.nan, sympy.oo, -sympy.oo, sympy.zoo,
    Decimal("NaN"), Decimal("Infinity"),
    "3", "0.1", True, False, None,
]


def _exact_of(given, exact):
    if exact is not None:
        return exact
    q = sympy.Rational(given)                       # the stored value of a sympy Float
    return Fraction(int(q.p), int(q.q))


def _as_fraction(value):
    if isinstance(value, (int, Fraction)):
        return Fraction(value)
    q = sympy.Rational(value)
    return Fraction(int(q.p), int(q.q))


_TORUS = _torus(4, 4)
_TORUS_BASE = None


def _callers():
    """name -> a function of one weight that returns the weighted figure,
    and the exact figure for a weight of exact value x."""
    verts, edges, rot = _grid(2, 2)
    e0 = edges[0]
    flat = lambda x: _listing(verts, edges, {e0: x})
    tv, te, tr = _TORUS
    t0 = te[0]
    global _TORUS_BASE
    if _TORUS_BASE is None:
        _TORUS_BASE = (_listing(tv, te, {t0: 0}), _listing(tv, te) - _listing(tv, te, {t0: 0}))
    without, with_line = _TORUS_BASE
    torus = lambda x: without + x * with_line
    pair = {"a": ["b"], "b": ["a"]}
    return {
        "kasteleyn_orient": (
            lambda w: holant_planar(kasteleyn_orient(verts, edges, rot, weights={e0: w})), flat),
        "kasteleyn_orient_genus_g, genus 0": (
            lambda w: holant_genus_g(kasteleyn_orient_genus_g(verts, edges, rot, 0, weights={e0: w}), 0), flat),
        "kasteleyn_orient_genus_g, one handle": (
            lambda w: holant_genus_g(kasteleyn_orient_genus_g(tv, te, tr, 1, weights={t0: w}), 1), torus),
        "iter_kasteleyn_orient_genus_g": (
            lambda w: holant_genus_g(iter_kasteleyn_orient_genus_g(tv, te, tr, 1, weights={t0: w}), 1), torus),
        "perfect_matching_count_brute_force": (
            lambda w: perfect_matching_count_brute_force(verts, edges, weights={e0: w}), flat),
        "pair_network_total, pair weights": (
            lambda w: pair_network_total(pair, (w, 1)), lambda x: 2 * x + 2),
        "pair_network_total, place weights": (
            lambda w: pair_network_total(pair, (2, 1), place_weights={"a": (w, 1)}), lambda x: 3 * x + 3),
        "pair_network_sum_distribution": (
            lambda w: sum(pair_network_sum_distribution(pair, (w, 1), {"a": 1}).values()), lambda x: 2 * x + 2),
    }


@pytest.mark.parametrize("name", sorted(_callers()))
def test_every_kind_of_number_is_taken_one_way(name):
    call, figure = _callers()[name]
    for given, exact, warns in TAKEN:
        x = _exact_of(given, exact)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            got = call(given)
        assert _as_fraction(got) == figure(x), (name, given)
        inexact = [w for w in caught if issubclass(w.category, InexactInputWarning)]
        assert bool(inexact) == warns, (name, given, [str(w.message)[:60] for w in caught])


@pytest.mark.parametrize("name", sorted(_callers()))
def test_what_is_not_a_finite_number_is_refused_one_way(name):
    call, _ = _callers()[name]
    for bad in REFUSED:
        with pytest.raises(ValueError):
            call(bad)


def test_a_decimal_is_its_own_value_not_the_binary_float():
    verts, edges, rot = _grid(2, 2)
    got = holant_planar(kasteleyn_orient(verts, edges, rot, weights={edges[0]: Decimal("0.1")}))
    assert _as_fraction(got) == _listing(verts, edges, {edges[0]: Fraction(1, 10)})
    assert Fraction(1, 10) != TENTH_BINARY


def test_symbols_are_still_taken_by_the_matching_calls_and_not_by_the_pair_calls():
    x = sympy.Symbol("x")
    verts, edges, rot = _grid(2, 2)
    got = holant_planar(kasteleyn_orient(verts, edges, rot, weights={edges[0]: x}))
    assert sympy.expand(got - (x + 1)) == 0
    brute = perfect_matching_count_brute_force(verts, edges, weights={edges[0]: x})
    assert sympy.expand(brute - (x + 1)) == 0
    with pytest.raises(ValueError):
        pair_network_total({"a": ["b"], "b": ["a"]}, (x, 1))


def test_the_brute_force_count_keeps_whole_numbers_whole():
    verts, edges, rot = _grid(2, 3)
    assert perfect_matching_count_brute_force(verts, edges) == 3
    whole = perfect_matching_count_brute_force(verts, edges, weights={e: 2 for e in edges})
    assert whole == 24 and isinstance(whole, int)
    part = perfect_matching_count_brute_force(verts, edges, weights={edges[0]: Fraction(1, 2)})
    assert isinstance(part, Fraction)


# ---------------------------------------------------------------------------
# The input of the matching finder
# ---------------------------------------------------------------------------

def test_matching_finder_refuses_bad_input_plainly():
    with pytest.raises(ValueError, match="not among the vertices"):
        find_perfect_matching([0, 1], [(0, 1), (1, 2)])
    with pytest.raises(ValueError, match="listed more than once"):
        find_perfect_matching([0, 1, 1, 2], [(0, 1), (1, 2)])
    with pytest.raises(ValueError, match="itself"):
        find_perfect_matching([0, 1], [(0, 1), (1, 1)])
    with pytest.raises(ValueError, match="pair"):
        find_perfect_matching([0, 1], [(0, 1, 2)])
    # a line named twice or both ways round is no fault
    assert find_perfect_matching([0, 1], [(0, 1), (1, 0), (0, 1)]) == {0: 1, 1: 0}
