"""A drawing that is not flat is refused; one perfect matching settles the
sign; and the calls that take weights refuse the same things in the same
way.

Counts are checked against a listing of every perfect matching, made here
by a routine that shares no code with the library.
"""

import itertools
import random
import threading
import time
import warnings
from fractions import Fraction

import pytest
import sympy
from sympy import Matrix, Rational

import holant_tools.kasteleyn as kasteleyn_module
import holant_tools.planar_pfaffian as planar_pfaffian
from holant_tools import (
    exact_planar_pfaffian,
    genus_from_rotation_system,
    holant_genus_g,
    holant_planar,
    iter_kasteleyn_orient_genus_g,
    kasteleyn_orient,
    kasteleyn_orient_genus_g,
    pair_network_route,
    pair_network_sum_distribution,
    pair_network_total,
    perfect_matching_count_brute_force,
    pfaffian,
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


def _torus(n):
    rot = {(i, j): [(i, (j + 1) % n), ((i + 1) % n, j),
                    (i, (j - 1) % n), ((i - 1) % n, j)]
           for i in range(n) for j in range(n)}
    verts = list(rot)
    edges = [(u, w) for u in rot for w in rot[u] if u < w]
    return verts, edges, rot


def _grid(h, w, tag="g", diagonals=None):
    """A grid, with a diagonal in the squares `diagonals` names. The
    rotation is read off the drawing."""
    import math
    pos = {(tag, i, j): (j, -i) for i in range(h) for j in range(w)}
    edges = []
    for i in range(h):
        for j in range(w):
            if j + 1 < w:
                edges.append(((tag, i, j), (tag, i, j + 1)))
            if i + 1 < h:
                edges.append(((tag, i, j), (tag, i + 1, j)))
    for i, j in diagonals or ():
        edges.append(((tag, i, j), (tag, i + 1, j + 1)))
    rot = {p: [] for p in pos}
    for u, v in edges:
        rot[u].append(v)
        rot[v].append(u)
    for p, nb in rot.items():
        x, y = pos[p]
        nb.sort(key=lambda q: math.atan2(pos[q][1] - y, pos[q][0] - x))
    return list(pos), edges, rot


# ---------------------------------------------------------------------------
# A drawing that is not flat
# ---------------------------------------------------------------------------

def test_torus_grid_is_refused_by_the_flat_call():
    """The 4 by 4 torus grid has 272 perfect matchings. The flat call used
    to orient it as if it were flat and its Pfaffian came to 256."""
    verts, edges, rot = _torus(4)
    assert _listing(verts, edges) == 272
    with pytest.raises(ValueError, match="not flat.*genus 1"):
        kasteleyn_orient(verts, edges, rot)
    with pytest.raises(ValueError, match="kasteleyn_orient_genus_g"):
        kasteleyn_orient(verts, edges, rot, positive=False)
    assert holant_genus_g(kasteleyn_orient_genus_g(verts, edges, rot, 1), 1) == 272


def test_planar_graph_drawn_with_a_crossing_is_refused():
    flat = {1: [2, 4, 3], 2: [3, 4, 1], 3: [1, 4, 2], 4: [1, 2, 3]}
    crossed = {1: [2, 3, 4], 2: [3, 4, 1], 3: [1, 4, 2], 4: [1, 2, 3]}
    verts = [1, 2, 3, 4]
    edges = [(1, 2), (2, 3), (3, 1), (1, 4), (2, 4), (3, 4)]
    assert holant_planar(kasteleyn_orient(verts, edges, flat)) == 3
    assert genus_from_rotation_system(crossed).genus == 1
    with pytest.raises(ValueError, match="not flat"):
        kasteleyn_orient(verts, edges, crossed)


def test_one_piece_that_is_not_flat_among_flat_pieces_is_refused():
    v1, e1, r1 = _grid(2, 3)
    v2, e2, r2 = _torus(4)
    rot = dict(r1)
    rot.update(r2)
    with pytest.raises(ValueError, match="not flat.*in the piece that holds"):
        kasteleyn_orient(v1 + v2, e1 + e2, rot)


def test_a_wrong_genus_raises_for_nought_as_for_any_other():
    verts, edges, rot = _torus(4)
    for wrong in (0, 2, 3):
        with pytest.raises(ValueError):
            kasteleyn_orient_genus_g(verts, edges, rot, wrong)
        with pytest.raises(ValueError):
            iter_kasteleyn_orient_genus_g(verts, edges, rot, wrong)
    with pytest.raises(ValueError, match="has genus 1"):
        kasteleyn_orient_genus_g(verts, edges, rot, 2)
    gv, ge, gr = _grid(3, 4)
    with pytest.raises(ValueError, match="has genus 0"):
        kasteleyn_orient_genus_g(gv, ge, gr, 1)
    assert holant_genus_g(kasteleyn_orient_genus_g(gv, ge, gr, 0), 0) == 11


# ---------------------------------------------------------------------------
# One perfect matching
# ---------------------------------------------------------------------------

def _check_matching(vertices, edges, mate):
    count = _listing(vertices, edges)
    if count == 0:
        assert mate is None
        return False
    assert mate is not None
    lines = {frozenset(e) for e in edges}
    assert set(mate) == set(vertices)
    for v, u in mate.items():
        assert mate[u] == v and u != v
        assert frozenset((u, v)) in lines
    return True


def test_matching_finder_on_named_graphs_that_are_not_bipartite():
    petersen = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (5, 7), (7, 9),
                (9, 6), (6, 8), (8, 5), (0, 5), (1, 6), (2, 7), (3, 8), (4, 9)]
    cases = {
        "triangle": (3, [(0, 1), (1, 2), (2, 0)]),
        "K4": (4, [(a, b) for a in range(4) for b in range(a + 1, 4)]),
        "5-cycle": (5, [(i, (i + 1) % 5) for i in range(5)]),
        "5-cycle with a tail": (6, [(i, (i + 1) % 5) for i in range(5)] + [(0, 5)]),
        "two triangles and a bridge": (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (2, 3)]),
        "two triangles, no bridge": (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)]),
        "Petersen": (10, petersen),
        "three triangles on a hub": (10, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3),
                                          (6, 7), (7, 8), (8, 6), (9, 0), (9, 3), (9, 6)]),
        "a star": (4, [(0, 1), (0, 2), (0, 3)]),
        "nothing": (0, []),
        "two points apart": (2, []),
    }
    found = 0
    for name, (n, edges) in cases.items():
        verts = list(range(n))
        mate = kasteleyn_module.find_perfect_matching(verts, edges)
        found += _check_matching(verts, edges, mate)
    assert found >= 5


def test_matching_finder_on_random_graphs_against_the_listing():
    """Sparse random graphs of 4 to 10 points. Many hold odd cycles, and
    the greedy start is often wrong, so the blossom search is exercised."""
    rng = random.Random(5)
    with_one = without = 0
    for trial in range(400):
        n = rng.choice([4, 6, 6, 8, 8, 10])
        pairs = list(itertools.combinations(range(n), 2))
        edges = rng.sample(pairs, rng.randint(n // 2, min(len(pairs), n + 3)))
        verts = list(range(n))
        rng.shuffle(verts)
        if _check_matching(verts, edges, kasteleyn_module.find_perfect_matching(verts, edges)):
            with_one += 1
        else:
            without += 1
    assert with_one > 80 and without > 80


def test_matching_finder_takes_any_labels_and_an_odd_number_of_points():
    assert kasteleyn_module.find_perfect_matching(["a", "b", "c"], [("a", "b")]) is None
    mate = kasteleyn_module.find_perfect_matching(
        ["a", ("b", 1), 3, None], [("a", ("b", 1)), (3, None), ("a", 3)])
    assert mate == {"a": ("b", 1), ("b", 1): "a", 3: None, None: 3}


def test_the_sign_from_a_matching_is_the_sign_of_the_pfaffian():
    """The orientation is normalised by the sign of one matching's term.
    That sign must be the sign of the Pfaffian of the same orientation,
    which is how it was learnt before."""
    rng = random.Random(6)
    checked = 0
    cases = [_grid(2, 3), _grid(4, 4), _grid(3, 4, diagonals=[(0, 0), (1, 2)]),
             _grid(4, 5, diagonals=[(0, 1), (2, 2), (2, 3)]), _grid(6, 6)]
    for verts, edges, rot in cases:
        for _ in range(6):
            order = verts[:]
            rng.shuffle(order)
            K = kasteleyn_orient(order, edges, rot, positive=False)
            n = len(order)
            index = {v: i for i, v in enumerate(order)}
            orient = {}
            for u, v in edges:
                i, j = index[u], index[v]
                key = (u, v) if i < j else (v, u)
                orient[key] = int(K[index[key[0]], index[key[1]]])
            negative = kasteleyn_module._orientation_is_negative(n, orient, index)
            value = pfaffian(K)
            assert value != 0
            assert negative == (value < 0)
            checked += 1
    assert checked == 30


def test_the_default_evaluates_no_pfaffian(monkeypatch):
    def forbidden(rows):
        raise AssertionError("the orientation call evaluated a Pfaffian")

    monkeypatch.setattr(kasteleyn_module, "_pfaffian_of_rows", forbidden)
    verts, edges, rot = _grid(6, 6)
    K = kasteleyn_orient(verts, edges, rot)
    monkeypatch.undo()
    assert holant_planar(K) == 6728


def test_the_default_is_quick_on_a_large_grid():
    """A 40 by 40 grid. With an exact Pfaffian inside, the call took half a
    minute; with a matching it takes a fraction of a second."""
    verts, edges, rot = _grid(40, 40)
    start = time.perf_counter()
    kasteleyn_orient(verts, edges, rot)
    assert time.perf_counter() - start < 6


def test_non_bipartite_flat_networks_give_the_count_itself():
    rng = random.Random(7)
    for h, w in ((3, 4), (4, 4), (4, 5)):
        squares = [(i, j) for i in range(h - 1) for j in range(w - 1)]
        for _ in range(4):
            verts, edges, rot = _grid(h, w, diagonals=rng.sample(squares, 4))
            order = verts[:]
            rng.shuffle(order)
            assert holant_planar(kasteleyn_orient(order, edges, rot)) == _listing(verts, edges)
            weights = {e: rng.choice([-3, -2, -1, 1, 2, 3]) for e in edges}
            K = kasteleyn_orient(order, edges, rot, weights=weights)
            assert pfaffian(K) == _listing(verts, edges, weights)


# ---------------------------------------------------------------------------
# Weights: refused in one way by every call that takes them
# ---------------------------------------------------------------------------

def _weight_takers():
    verts, edges, rot = _grid(2, 2)
    tv, te, tr = _torus(4)
    return verts, edges, [
        lambda w: kasteleyn_orient(verts, edges, rot, weights=w),
        lambda w: kasteleyn_orient_genus_g(verts, edges, rot, 0, weights=w),
        lambda w: perfect_matching_count_brute_force(verts, edges, weights=w),
    ], tv, te, [
        lambda w: kasteleyn_orient_genus_g(tv, te, tr, 1, weights=w),
        lambda w: iter_kasteleyn_orient_genus_g(tv, te, tr, 1, weights=w),
        lambda w: perfect_matching_count_brute_force(tv, te, weights=w),
    ]


def test_weights_refused_alike_by_every_call():
    verts, edges, flat_calls, tv, te, torus_calls = _weight_takers()
    for graph_edges, calls, stranger in (
            (edges, flat_calls, (("g", 0, 0), ("g", 1, 1))),
            (te, torus_calls, ((0, 0), (2, 2)))):
        e0 = graph_edges[0]
        bad = [
            ({stranger: 3}, "not an edge"),
            ({e0: 3, (e0[1], e0[0]): 5}, "two different weights"),
            ({e0: None}, "None"),
            ({e0: float("nan")}, "not a finite number"),
            ({e0: float("inf")}, "not a finite number"),
            ({"nonsense": 3}, "not a pair"),
        ]
        for call in calls:
            for weights, message in bad:
                with pytest.raises(ValueError, match=message):
                    call(weights)
            call({e0: 3, (e0[1], e0[0]): 3})          # the same weight twice is no conflict


def test_a_float_weight_is_the_exact_fraction_it_stores():
    verts, edges, rot = _grid(2, 2)
    tenth = Fraction(0.1)
    assert tenth != Fraction(1, 10)
    weights = {edges[0]: 0.1}
    expected = _listing(verts, edges, {edges[0]: tenth})
    with pytest.warns(InexactInputWarning):
        K = kasteleyn_orient(verts, edges, rot, weights=weights)
    got = holant_planar(K)
    assert got.is_Rational and Fraction(int(got.p), int(got.q)) == expected
    with pytest.warns(InexactInputWarning):
        brute = perfect_matching_count_brute_force(verts, edges, weights=weights)
    assert isinstance(brute, Fraction) and brute == expected
    with pytest.warns(InexactInputWarning):
        total = pair_network_total({"a": ["b"], "b": ["a"]}, (0.1, 0))
    assert total == 2 * tenth
    with warnings.catch_warnings():
        warnings.simplefilter("error")                # whole floats convert silently
        assert holant_planar(kasteleyn_orient(verts, edges, rot, weights={edges[0]: 2.0})) \
            == _listing(verts, edges, {edges[0]: 2})
        assert pair_network_total({"a": ["b"], "b": ["a"]}, (2.0, 1.0)) == 6


def test_rational_and_fraction_weights_pass_unchanged():
    verts, edges, rot = _grid(2, 3)
    for half in (Rational(1, 2), Fraction(1, 2)):
        weights = {e: half for e in edges}
        got = holant_planar(kasteleyn_orient(verts, edges, rot, weights=weights))
        assert got == Rational(3, 8)
        brute = perfect_matching_count_brute_force(verts, edges, weights=weights)
        assert brute == Rational(3, 8)


# ---------------------------------------------------------------------------
# The exact Pfaffian: sympy's nan, a negative bound, threads
# ---------------------------------------------------------------------------

def test_sympy_nan_and_infinity_raise_value_error():
    for bad in (sympy.nan, sympy.oo, -sympy.oo, sympy.zoo):
        with pytest.raises(ValueError, match="not a whole number"):
            exact_planar_pfaffian(Matrix([[0, bad], [-bad, 0]]))
    x = sympy.Symbol("x")
    with pytest.raises(TypeError):
        exact_planar_pfaffian(Matrix([[0, x], [-x, 0]]))


def test_a_negative_bound_is_refused():
    K = [[0, 5], [-5, 0]]
    with pytest.raises(ValueError, match="bound"):
        exact_planar_pfaffian(K, bound=-5)
    with pytest.raises(ValueError, match="bound"):
        exact_planar_pfaffian(K, bound=2.5)
    assert exact_planar_pfaffian(K, bound=5) == 5
    assert exact_planar_pfaffian([[0, -5], [5, 0]], bound=5) == -5


def test_further_primes_are_found_once_under_threads(monkeypatch):
    """Eight threads need primes beyond the first twelve at the same
    moment. The shared list must end up with each prime once. The search
    for the next prime is slowed so that the threads do overlap."""
    real = sympy.prevprime

    def slow(n):
        time.sleep(0.002)
        return real(n)

    monkeypatch.setattr(sympy, "prevprime", slow)
    monkeypatch.setattr(planar_pfaffian, "_FURTHER_PRIMES", [])
    target = 2 ** 700                                   # needs 24 primes
    barrier = threading.Barrier(8)
    results, errors = [], []

    def work():
        try:
            barrier.wait()
            results.append(tuple(planar_pfaffian._primes_for(target)))
        except Exception as exc:                        # pragma: no cover
            errors.append(exc)

    threads = [threading.Thread(target=work) for _ in range(8)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert not errors
    assert len(set(results)) == 1
    primes = results[0]
    assert len(primes) > 12 and len(set(primes)) == len(primes)
    assert list(primes) == sorted(primes, reverse=True)
    further = planar_pfaffian._FURTHER_PRIMES
    assert len(set(further)) == len(further)
    assert all(sympy.isprime(p) for p in further)


# ---------------------------------------------------------------------------
# Pair networks: many pieces, and where the route and the total can differ
# ---------------------------------------------------------------------------

def test_many_places_with_no_pairs_are_quick():
    """20,000 places alone. Finding the pieces used to rescan every place
    for every piece."""
    rotation = {i: [] for i in range(20000)}
    start = time.perf_counter()
    route = pair_network_route(rotation)
    assert time.perf_counter() - start < 5
    assert route.pieces == 20000 and route.applies


def test_where_the_route_and_the_total_differ():
    """A place named as weighted whose weights are (1, 1) carries nothing.
    The total call leaves it out; the route cannot know."""
    _, _, _ = _grid(3, 3)
    rot = {(i, j): [p for p in [(i, j + 1), (i - 1, j), (i, j - 1), (i + 1, j)]
                    if 0 <= p[0] < 3 and 0 <= p[1] < 3]
           for i in range(3) for j in range(3)}
    weights = {(1, 1): (1, 1), (0, 0): (2, 1), (2, 2): (3, 1)}
    assert not pair_network_route(rot, list(weights)).applies
    assert pair_network_total(rot, (1, 2), place_weights=weights) == 213111
    real = [p for p, w in weights.items() if w != (1, 1)]
    assert pair_network_route(rot, real).applies
    # the same for an amount of nought
    amounts = {(1, 1): 0, (0, 0): 1, (2, 2): 1}
    assert sum(pair_network_sum_distribution(rot, (1, 2), amounts).values()) \
        == pair_network_total(rot, (1, 2))
