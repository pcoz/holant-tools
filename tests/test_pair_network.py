"""Networks of two-valued places joined in pairs: the route, the exact
total, weights on single places of one face, and the distribution of a sum.

Every figure is checked against a method that shares no code with the
library. Two are written here:

  `_listing`     every pattern of values, one by one (small networks);
  `_short_side`  the places taken one at a time, the values of the
                 frontier carried (larger networks).
"""

import itertools
import math
import random
from fractions import Fraction

import pytest
from sympy import Rational

import holant_tools
from holant_tools import (
    PairNetworkRoute,
    genus_from_rotation_system,
    pair_network_route,
    pair_network_sum_distribution,
    pair_network_total,
)
from holant_tools import pair_network as pn


# ---------------------------------------------------------------------------
# Two independent methods
# ---------------------------------------------------------------------------

def _pairs_of(rotation):
    pairs, seen = [], set()
    for u in rotation:
        for v in rotation[u]:
            if (v, u) not in seen:
                seen.add((u, v))
                pairs.append((u, v))
    return pairs


def _weight_function(rotation, pair_weights):
    if isinstance(pair_weights, dict):
        table = {}
        for (u, v), w in pair_weights.items():
            table[frozenset((u, v))] = (Fraction(w[0]), Fraction(w[1]))
        return lambda u, v: table[frozenset((u, v))]
    same = (Fraction(pair_weights[0]), Fraction(pair_weights[1]))
    return lambda u, v: same


def _listing(rotation, pair_weights, place_weights=None, amounts=None):
    """{sum: weight} over every pattern of values. With no amounts the one
    entry, at 0, is the total."""
    places = list(rotation)
    pairs = _pairs_of(rotation)
    pw = _weight_function(rotation, pair_weights)
    place_weights = place_weights or {}
    amounts = amounts or {}
    out = {}
    for values in itertools.product((0, 1), repeat=len(places)):
        value = dict(zip(places, values))
        w = Fraction(1)
        for u, v in pairs:
            alike, different = pw(u, v)
            w *= alike if value[u] == value[v] else different
        s = 0
        for p in places:
            if p in place_weights:
                w *= Fraction(place_weights[p][0] if value[p] else place_weights[p][1])
            if value[p]:
                s += amounts.get(p, 0)
        if w:
            out[s] = out.get(s, 0) + w
    return out


def _short_side(rotation, pair_weights, place_weights=None, amounts=None, order=None):
    """{sum: weight} by taking the places one at a time in `order` and
    carrying the values of the places that still have a neighbour to come."""
    order = list(order or rotation)
    pw = _weight_function(rotation, pair_weights)
    place_weights = place_weights or {}
    amounts = amounts or {}
    position = {p: i for i, p in enumerate(order)}
    last = {p: max([position[p]] + [position[q] for q in rotation[p]]) for p in order}
    carried = []
    table = {(): {0: Fraction(1)}}
    for i, p in enumerate(order):
        earlier = [q for q in rotation[p] if position[q] < i]
        now = carried + [p]
        keep = [k for k, c in enumerate(now) if last[c] > i]
        new = {}
        for key, poly in table.items():
            value = dict(zip(carried, key))
            for x in (0, 1):
                w = Fraction(1)
                if p in place_weights:
                    w = Fraction(place_weights[p][x == 0])
                for q in earlier:
                    alike, different = pw(p, q)
                    w *= alike if value[q] == x else different
                if not w:
                    continue
                full = key + (x,)
                key2 = tuple(full[k] for k in keep)
                shift = amounts.get(p, 0) if x else 0
                acc = new.setdefault(key2, {})
                for s, c in poly.items():
                    acc[s + shift] = acc.get(s + shift, 0) + c * w
        table = new
        carried = [now[k] for k in keep]
    result = table.get((), {})
    return {s: w for s, w in result.items() if w}


def _total(listing):
    return sum(listing.values(), Fraction(0))


# ---------------------------------------------------------------------------
# Networks
# ---------------------------------------------------------------------------

def _drawing(position, pairs):
    """The rotation system of a straight-line drawing: each place's
    neighbours in anticlockwise order by angle."""
    rotation = {p: [] for p in position}
    for u, v in pairs:
        rotation[u].append(v)
        rotation[v].append(u)
    for p, nb in rotation.items():
        x, y = position[p]
        nb.sort(key=lambda q: math.atan2(position[q][1] - y, position[q][0] - x))
    return rotation


def _grid(h, w, label=lambda i, j: (i, j)):
    position, pairs = {}, []
    for i in range(h):
        for j in range(w):
            position[label(i, j)] = (j, -i)
            if j + 1 < w:
                pairs.append((label(i, j), label(i, j + 1)))
            if i + 1 < h:
                pairs.append((label(i, j), label(i + 1, j)))
    return _drawing(position, pairs)


def _rim(h, w):
    return [(i, j) for i in range(h) for j in range(w)
            if i in (0, h - 1) or j in (0, w - 1)]


def _braced_grid(h, w, rng):
    """A grid with one diagonal, of either slope, in some of its squares.
    Places have up to eight pairs."""
    position, pairs = {}, []
    for i in range(h):
        for j in range(w):
            position[(i, j)] = (j, -i)
            if j + 1 < w:
                pairs.append(((i, j), (i, j + 1)))
            if i + 1 < h:
                pairs.append(((i, j), (i + 1, j)))
            if i + 1 < h and j + 1 < w:
                r = rng.random()
                if r < 0.4:
                    pairs.append(((i, j), (i + 1, j + 1)))
                elif r < 0.8:
                    pairs.append(((i + 1, j), (i, j + 1)))
    return _drawing(position, pairs)


def _wheel(n):
    position = {"hub": (0, 0)}
    pairs = []
    for k in range(n):
        angle = 2 * math.pi * k / n
        position[f"r{k}"] = (math.cos(angle), math.sin(angle))
        pairs.append(("hub", f"r{k}"))
        pairs.append((f"r{k}", f"r{(k + 1) % n}"))
    return _drawing(position, pairs)


def _tree():
    position = {"a": (0, 0), "b": (1, 0), "c": (2, 1), "d": (2, -1), "e": (-1, 1),
                "f": (-1, -1), "g": (3, 1), "h": (0, 1), "i": (0, -1)}
    pairs = [("a", "b"), ("b", "c"), ("b", "d"), ("a", "e"), ("a", "f"),
             ("c", "g"), ("a", "h"), ("a", "i")]
    return _drawing(position, pairs)


def _bowtie():
    position = {"m": (0, 0), "a": (-1, 1), "b": (-1, -1), "c": (1, 1), "d": (1, -1)}
    pairs = [("m", "a"), ("m", "b"), ("a", "b"), ("m", "c"), ("m", "d"), ("c", "d")]
    return _drawing(position, pairs)


def _random_pair_weights(rotation, rng, zeros=False):
    out = {}
    for u, v in _pairs_of(rotation):
        low = 0 if zeros else 1
        out[(u, v)] = (Fraction(rng.randint(low, 9), rng.randint(1, 6)),
                       Fraction(rng.randint(low, 9), rng.randint(1, 6)))
    return out


def _random_place_weights(places, rng):
    return {p: (Fraction(rng.randint(0, 9), rng.randint(1, 5)),
                Fraction(rng.randint(1, 9), rng.randint(1, 5))) for p in places}


K33_NOT_FLAT = {0: [3, 4, 5], 1: [3, 4, 5], 2: [3, 4, 5],
                3: [0, 1, 2], 4: [0, 1, 2], 5: [0, 1, 2]}


# ---------------------------------------------------------------------------
# The exact total of a flat network (no weights on single places)
# ---------------------------------------------------------------------------

def test_the_two_checking_methods_agree_with_each_other():
    rng = random.Random(1)
    rotation = _braced_grid(3, 3, rng)
    weights = _random_pair_weights(rotation, rng)
    own = _random_place_weights(list(rotation)[:5], rng)
    amounts = {p: 1 + k % 3 for k, p in enumerate(rotation)}
    assert (_listing(rotation, weights, own, amounts)
            == _short_side(rotation, weights, own, amounts))


def test_one_pair():
    rotation = {"a": ["b"], "b": ["a"]}
    assert pair_network_total(rotation, (2, 1)) == 6
    assert pair_network_total(rotation, (2, 1), place_weights={"a": (3, 1)}) == 12
    assert isinstance(pair_network_total(rotation, (2, 1)), Fraction)


@pytest.mark.parametrize("h, w", [(1, 2), (1, 5), (2, 2), (2, 3), (3, 3), (3, 4), (2, 6)])
def test_grid_totals_equal_the_listing(h, w):
    rotation = _grid(h, w)
    assert pair_network_total(rotation, (2, 1)) == _total(_listing(rotation, (2, 1)))
    assert pair_network_total(rotation, (1, 3)) == _total(_listing(rotation, (1, 3)))


def test_known_totals_of_small_grids():
    """2 when alike, 1 when not: 82 on the 2 by 2 grid, 1122 on the 2 by 3."""
    assert pair_network_total(_grid(2, 2), (2, 1)) == 82
    assert pair_network_total(_grid(2, 3), (2, 1)) == 1122


@pytest.mark.parametrize("n", [3, 4, 5, 6, 7])
def test_wheels_place_of_many_pairs(n):
    """The hub has n pairs: a triangle for 3, a chain of triangles above."""
    rng = random.Random(n)
    rotation = _wheel(n)
    weights = _random_pair_weights(rotation, rng)
    assert pair_network_total(rotation, weights) == _total(_listing(rotation, weights))


def test_tree_and_places_of_one_pair():
    rng = random.Random(2)
    rotation = _tree()
    assert max(len(nb) for nb in rotation.values()) == 5
    weights = _random_pair_weights(rotation, rng)
    assert pair_network_total(rotation, weights) == _total(_listing(rotation, weights))


def test_braced_grids_with_fraction_weights_and_zeros():
    rng = random.Random(3)
    for trial in range(8):
        rotation = _braced_grid(3, 4 if trial % 2 else 3, rng)
        assert genus_from_rotation_system(rotation).genus == 0
        weights = _random_pair_weights(rotation, rng, zeros=trial >= 4)
        assert pair_network_total(rotation, weights) == _total(_listing(rotation, weights))


def test_weights_may_be_given_either_way_round():
    rotation = _grid(2, 3)
    rng = random.Random(4)
    weights = _random_pair_weights(rotation, rng)
    turned = {(v, u): w for (u, v), w in weights.items()}
    assert pair_network_total(rotation, turned) == pair_network_total(rotation, weights)


@pytest.mark.filterwarnings("ignore::holant_tools._exact.InexactInputWarning")
def test_floats_and_sympy_rationals_are_taken_exactly():
    rotation = _grid(2, 3)
    exact = pair_network_total(rotation, (Fraction(1, 2), Fraction(1, 4)))
    assert pair_network_total(rotation, (0.5, 0.25)) == exact
    assert pair_network_total(rotation, (Rational(1, 2), Rational(1, 4))) == exact
    assert exact == _total(_listing(rotation, (Fraction(1, 2), Fraction(1, 4))))
    tenth = pair_network_total({"a": ["b"], "b": ["a"]}, (0.1, 0))
    assert tenth == 2 * Fraction(0.1) and tenth != Fraction(1, 5)


def test_the_labels_do_not_matter():
    plain = pair_network_total(_grid(3, 3), (2, 1))
    named = pair_network_total(_grid(3, 3, label=lambda i, j: f"place {i}/{j}"), (2, 1))
    assert plain == named == 70146


@pytest.mark.parametrize("h, w", [(6, 10), (8, 8), (5, 12)])
def test_larger_grids_equal_the_sum_along_the_short_side(h, w):
    rotation = _grid(h, w)
    order = [(i, j) for i in range(h) for j in range(w)] if w <= h else \
            [(i, j) for j in range(w) for i in range(h)]
    expected = _total(_short_side(rotation, (2, 1), order=order))
    assert pair_network_total(rotation, (2, 1)) == expected
    assert expected > 2 ** (h * w)


def test_larger_braced_grid_with_random_weights_equals_the_short_side():
    rng = random.Random(5)
    rotation = _braced_grid(5, 7, rng)
    weights = _random_pair_weights(rotation, rng)
    expected = _total(_short_side(rotation, weights))
    assert pair_network_total(rotation, weights) == expected


def test_network_in_several_pieces_and_places_with_no_pairs():
    rotation = {}
    rotation.update(_grid(2, 2, label=lambda i, j: ("first", i, j)))
    rotation.update(_wheel(4))
    rotation["alone"] = []
    rotation["also alone"] = []
    rng = random.Random(6)
    weights = _random_pair_weights(rotation, rng)
    expected = _total(_listing(rotation, weights))
    assert pair_network_total(rotation, weights) == expected
    own = {"alone": (5, 2), ("first", 0, 0): (3, 1), "r1": (1, 4)}
    assert (pair_network_total(rotation, weights, own)
            == _total(_listing(rotation, weights, own)))


def test_empty_network_and_single_place():
    assert pair_network_total({}, (2, 1)) == 1
    assert pair_network_total({"a": []}, (2, 1)) == 2
    assert pair_network_total({"a": []}, {}, {"a": (3, 4)}) == 7


def test_refusals_of_the_total():
    rotation = _grid(2, 2)
    with pytest.raises(ValueError, match="zero or more"):
        pair_network_total(rotation, (2, -1))
    with pytest.raises(ValueError, match="no weights"):
        pair_network_total(rotation, {((0, 0), (0, 1)): (2, 1)})
    with pytest.raises(ValueError, match="not a pair of the network"):
        pair_network_total(rotation, {((0, 0), (1, 1)): (2, 1)})
    with pytest.raises(ValueError, match="asymmetric"):
        pair_network_total({"a": ["b"], "b": []}, (2, 1))
    with pytest.raises(TypeError):
        pair_network_total([("a", "b")], (2, 1))
    with pytest.raises(ValueError, match="not flat"):
        pair_network_total(K33_NOT_FLAT, (2, 1))
    with pytest.raises(ValueError, match="not a number"):
        pair_network_total(rotation, ("2", 1))
    with pytest.raises(ValueError, match="finite"):
        pair_network_total(rotation, (float("nan"), 1))


def test_the_drawing_matters():
    """The same four places and six pairs, drawn flat and drawn with a
    crossing. The first is taken, the second refused."""
    flat = {1: [2, 4, 3], 2: [3, 4, 1], 3: [1, 4, 2], 4: [1, 2, 3]}
    crossed = {1: [2, 3, 4], 2: [3, 4, 1], 3: [1, 4, 2], 4: [1, 2, 3]}
    assert genus_from_rotation_system(flat).genus == 0
    assert genus_from_rotation_system(crossed).genus == 1
    assert pair_network_total(flat, (2, 1)) == _total(_listing(flat, (2, 1)))
    with pytest.raises(ValueError, match="not flat"):
        pair_network_total(crossed, (2, 1))


def test_matching_network_is_flat_and_of_the_size_stated():
    """The network built for the Pfaffian: flat, an even number of points,
    and three lines at most at each point."""
    rng = random.Random(7)
    for rotation in (_grid(3, 4), _wheel(7), _tree(), _braced_grid(4, 4, rng)):
        places = list(rotation)
        piece = pn._Piece(0, places, rotation, [])
        net = piece.network
        assert genus_from_rotation_system(net.rotation).genus == 0
        assert net.points % 2 == 0
        assert max(len(nb) for nb in net.rotation.values()) <= 3
        assert net.points == pair_network_route(rotation).matching_points


# ---------------------------------------------------------------------------
# Weights on single places of one face
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("h, w", [(2, 2), (2, 3), (3, 3), (3, 4), (4, 4)])
def test_weights_on_the_rim_of_a_grid_equal_the_listing(h, w):
    rng = random.Random(10 * h + w)
    rotation = _grid(h, w)
    own = _random_place_weights(_rim(h, w), rng)
    weights = _random_pair_weights(rotation, rng)
    assert (pair_network_total(rotation, weights, own)
            == _total(_listing(rotation, weights, own)))


def test_weights_on_some_of_the_rim_only():
    rng = random.Random(11)
    rotation = _grid(3, 4)
    for k in (1, 2, 3, 5):
        own = _random_place_weights(rng.sample(_rim(3, 4), k), rng)
        assert (pair_network_total(rotation, (2, 1), own)
                == _total(_listing(rotation, (2, 1), own)))


def test_any_face_may_serve_as_the_outer_one():
    """Weights on the four places round the middle square of a 4 by 4
    grid. None is on the rim; all four lie on one face."""
    rng = random.Random(12)
    rotation = _grid(4, 4)
    middle = [(1, 1), (1, 2), (2, 1), (2, 2)]
    own = _random_place_weights(middle, rng)
    assert (pair_network_total(rotation, (2, 1), own)
            == _total(_listing(rotation, (2, 1), own)))


def test_weights_on_wheel_rim_tree_and_bowtie():
    rng = random.Random(13)
    wheel = _wheel(6)
    own = _random_place_weights([f"r{k}" for k in range(6)], rng)
    w = _random_pair_weights(wheel, rng)
    assert pair_network_total(wheel, w, own) == _total(_listing(wheel, w, own))

    tree = _tree()                       # one face: every place is on it
    own = _random_place_weights(list(tree), rng)
    w = _random_pair_weights(tree, rng)
    assert pair_network_total(tree, w, own) == _total(_listing(tree, w, own))

    bow = _bowtie()                      # "m" is met twice on the outer face
    own = _random_place_weights(list(bow), rng)
    w = _random_pair_weights(bow, rng)
    assert pair_network_total(bow, w, own) == _total(_listing(bow, w, own))


def test_a_weight_of_nought_holds_a_place_at_one_value():
    rotation = _grid(2, 3)
    own = {(0, 0): (0, 1), (1, 2): (1, 0)}       # (0,0) is 0; (1,2) is 1
    assert (pair_network_total(rotation, (2, 1), own)
            == _total(_listing(rotation, (2, 1), own)))


def test_weights_of_one_and_one_change_nothing():
    rotation = _grid(3, 3)
    plain = pair_network_total(rotation, (2, 1))
    # The middle place is on no face with the rim, but (1, 1) is no weight.
    assert pair_network_total(rotation, (2, 1), {(1, 1): (1, 1), (0, 0): (1, 1)}) == plain


@pytest.mark.parametrize("h, w", [(6, 10), (7, 7)])
def test_larger_grids_with_rim_weights_equal_the_short_side(h, w):
    rng = random.Random(100 * h + w)
    rotation = _grid(h, w)
    own = _random_place_weights(_rim(h, w), rng)
    order = [(i, j) for i in range(h) for j in range(w)] if w <= h else \
            [(i, j) for j in range(w) for i in range(h)]
    expected = _total(_short_side(rotation, (2, 1), own, order=order))
    assert pair_network_total(rotation, (2, 1), own) == expected


def test_weights_off_the_outer_face_are_refused_with_a_count():
    rotation = _grid(4, 5)
    own = {p: (2, 3) for p in rotation}
    with pytest.raises(ValueError, match="6 of 20 lie off"):
        pair_network_total(rotation, (2, 1), own)
    # (1, 1) and (3, 3) of the 4 by 4 grid share no face
    with pytest.raises(ValueError, match="1 of 2 lie off"):
        pair_network_total(_grid(4, 4), (2, 1), {(1, 1): (2, 1), (3, 3): (2, 1)})
    # (1, 1) and (0, 0) of the 3 by 3 grid share a square
    two = {(1, 1): (2, 1), (0, 0): (3, 1)}
    assert (pair_network_total(_grid(3, 3), (2, 1), two)
            == _total(_listing(_grid(3, 3), (2, 1), two)))
    # one weighted place alone is on some face, wherever it sits
    one = {(1, 1): (2, 5)}
    assert (pair_network_total(_grid(3, 3), (2, 1), one)
            == _total(_listing(_grid(3, 3), (2, 1), one)))


def test_refusals_of_place_weights():
    rotation = _grid(2, 2)
    with pytest.raises(ValueError, match="not a place"):
        pair_network_total(rotation, (2, 1), {"nowhere": (2, 1)})
    with pytest.raises(ValueError, match="zero or more"):
        pair_network_total(rotation, (2, 1), {(0, 0): (-2, 1)})
    with pytest.raises(ValueError, match="two weights"):
        pair_network_total(rotation, (2, 1), {(0, 0): 3})


# ---------------------------------------------------------------------------
# The distribution of a sum
# ---------------------------------------------------------------------------

def test_interpolation_is_exact():
    coefficients = [Fraction(3, 7), Fraction(0), Fraction(-5, 2), Fraction(11),
                    Fraction(1, 9)]
    values = [sum(c * Fraction(k) ** i for i, c in enumerate(coefficients))
              for k in range(len(coefficients))]
    assert pn._interpolate(values) == coefficients
    assert pn._interpolate([Fraction(4)]) == [Fraction(4)]


def test_distribution_of_one_pair():
    got = pair_network_sum_distribution(
        {"a": ["b"], "b": ["a"]}, (2, 1), {"a": 1, "b": 1})
    assert got == {0: 2, 1: 2, 2: 2}


@pytest.mark.parametrize("h, w", [(2, 2), (2, 3), (3, 3), (3, 4)])
def test_distribution_on_the_rim_equals_the_listing_coefficient_by_coefficient(h, w):
    rng = random.Random(20 * h + w)
    rotation = _grid(h, w)
    rim = _rim(h, w)
    own = _random_place_weights(rim[::2], rng)
    amounts = {p: rng.randint(1, 3) for p in rim}
    weights = _random_pair_weights(rotation, rng)
    got = pair_network_sum_distribution(rotation, weights, amounts, own)
    assert got == _listing(rotation, weights, own, amounts)
    assert all(isinstance(v, Fraction) and v > 0 for v in got.values())
    assert sum(got.values()) == pair_network_total(rotation, weights, own)


def test_distribution_counts_places_that_are_one():
    """Amount 1 on every rim place of the 2 by 3 grid, which is every
    place: the distribution of the number of places that are 1."""
    rotation = _grid(2, 3)
    amounts = {p: 1 for p in rotation}
    got = pair_network_sum_distribution(rotation, (2, 1), amounts)
    assert got == _listing(rotation, (2, 1), None, amounts)
    assert sorted(got) == list(range(7))
    assert got[0] == got[6] == 2 ** 7            # all alike: 7 pairs
    assert sum(got.values()) == 1122


def test_distribution_with_amounts_in_coarse_units():
    """Amounts 5, 10 and 15: only multiples of 5 can occur."""
    rng = random.Random(21)
    rotation = _wheel(5)
    amounts = {f"r{k}": 5 * (1 + k % 3) for k in range(5)}
    weights = _random_pair_weights(rotation, rng)
    got = pair_network_sum_distribution(rotation, weights, amounts)
    assert got == _listing(rotation, weights, None, amounts)
    assert all(s % 5 == 0 for s in got)


def test_distribution_over_several_pieces_and_a_place_alone():
    rng = random.Random(22)
    rotation = {}
    rotation.update(_grid(2, 2, label=lambda i, j: ("g", i, j)))
    rotation.update(_tree())
    rotation["alone"] = []
    weights = _random_pair_weights(rotation, rng)
    amounts = {("g", 0, 0): 2, ("g", 1, 1): 1, "a": 3, "g": 1, "alone": 4}
    own = {"alone": (Fraction(1, 3), 2), "c": (5, 1)}
    got = pair_network_sum_distribution(rotation, weights, amounts, own)
    assert got == _listing(rotation, weights, own, amounts)


def test_distribution_with_no_amounts_is_the_total():
    rotation = _grid(2, 3)
    assert pair_network_sum_distribution(rotation, (2, 1), {}) == {0: 1122}
    assert pair_network_sum_distribution({}, (2, 1), {}) == {0: 1}


def test_distribution_with_a_weight_of_nought():
    rotation = _grid(2, 3)
    amounts = {p: 1 for p in rotation}
    own = {(0, 0): (0, 1), (0, 1): (1, 0)}
    got = pair_network_sum_distribution(rotation, (2, 1), amounts, own)
    assert got == _listing(rotation, (2, 1), own, amounts)
    assert 0 not in got and 6 not in got


def test_larger_distribution_equals_the_short_side_and_sums_to_the_total():
    """A 4 by 8 grid: 32 places, 20 on the rim, each with odds and an
    amount. Far too many patterns to list."""
    rng = random.Random(23)
    h, w = 4, 8
    rotation = _grid(h, w)
    rim = _rim(h, w)
    own = {p: (Fraction(rng.randint(1, 4), 9), Fraction(1)) for p in rim}
    amounts = {p: rng.randint(1, 2) for p in rim}
    got = pair_network_sum_distribution(rotation, (2, 1), amounts, own)
    order = [(i, j) for j in range(w) for i in range(h)]
    expected = _short_side(rotation, (2, 1), own, amounts, order=order)
    assert got == expected                                   # every coefficient
    assert sum(got.values()) == pair_network_total(rotation, (2, 1), own)
    assert max(got) == sum(amounts.values())


def test_refusals_of_the_distribution():
    rotation = _grid(3, 3)
    with pytest.raises(ValueError, match="whole number"):
        pair_network_sum_distribution(rotation, (2, 1), {(0, 0): Fraction(1, 2)})
    with pytest.raises(ValueError, match="whole number"):
        pair_network_sum_distribution(rotation, (2, 1), {(0, 0): -1})
    with pytest.raises(ValueError, match="not a place"):
        pair_network_sum_distribution(rotation, (2, 1), {"nowhere": 1})
    with pytest.raises(ValueError, match="1 of 9 lie off"):
        pair_network_sum_distribution(rotation, (2, 1), {p: 1 for p in rotation})
    with pytest.raises(ValueError, match="1 of 2 lie off"):
        pair_network_sum_distribution(_grid(4, 4), (2, 1), {(1, 1): 1},
                                      place_weights={(3, 3): (2, 1)})


# ---------------------------------------------------------------------------
# The route
# ---------------------------------------------------------------------------

def test_route_where_the_matching_route_works():
    rotation = _grid(4, 5)
    route = pair_network_route(rotation, _rim(4, 5))
    assert isinstance(route, PairNetworkRoute)
    assert route.matching_route == "one evaluation" and route.applies
    assert route.flat and route.handles == 0 and route.evaluations == 1
    assert (route.places, route.pairs, route.pieces) == (20, 31, 1)
    assert (route.weighted_places, route.off_outer_face) == (14, 0)
    own = {p: (2, 3) for p in _rim(4, 5)}
    order = [(i, j) for i in range(4) for j in range(5)]
    assert (pair_network_total(rotation, (2, 1), own)
            == _total(_short_side(rotation, (2, 1), own, order=order)))
    assert pair_network_route(rotation).matching_route == "one evaluation"


def test_route_where_the_matching_route_works_only_at_a_cost():
    """Weights on every place. The 4 by 5 grid has 6 places inside, which
    two squares cover: 2 handles, 16 Pfaffians. The 6 by 10 has 32 inside:
    8 handles, 65,536."""
    rotation = _grid(4, 5)
    route = pair_network_route(rotation, list(rotation))
    assert route.matching_route == "at a cost" and not route.applies
    assert route.flat and route.handles_of_drawing == 0
    assert (route.off_outer_face, route.handles_for_weights) == (6, 2)
    assert (route.handles, route.evaluations) == (2, 16)
    with pytest.raises(ValueError, match="lie off"):
        pair_network_total(rotation, (2, 1), {p: (2, 3) for p in rotation})

    big = _grid(6, 10)
    route = pair_network_route(big, list(big))
    assert route.matching_route == "at a cost"
    assert (route.off_outer_face, route.handles, route.evaluations) == (32, 8, 65536)
    assert route.short_side_cheaper


def test_route_where_the_matching_route_does_not_apply():
    route = pair_network_route(K33_NOT_FLAT)
    assert route.matching_route == "not flat" and not route.applies
    assert not route.flat
    assert route.handles_of_drawing == genus_from_rotation_system(K33_NOT_FLAT).genus >= 1
    assert route.evaluations == 4 ** route.handles
    with pytest.raises(ValueError, match="not flat"):
        pair_network_total(K33_NOT_FLAT, (2, 1))
    crossed = {1: [2, 3, 4], 2: [3, 4, 1], 3: [1, 4, 2], 4: [1, 2, 3]}
    assert pair_network_route(crossed).matching_route == "not flat"


def test_route_never_says_the_matching_route_applies_when_the_total_refuses():
    """Over many networks and choices of weighted places, `applies` is
    True exactly when `pair_network_total` takes the network. Where it
    takes it, the figure equals the listing."""
    rng = random.Random(30)
    networks = [_grid(3, 3), _grid(3, 4), _wheel(6), _tree(), _bowtie(),
                _braced_grid(3, 3, rng), _braced_grid(3, 4, rng), K33_NOT_FLAT,
                {1: [2, 3, 4], 2: [3, 4, 1], 3: [1, 4, 2], 4: [1, 2, 3]}]
    both = {True: 0, False: 0}
    for rotation in networks:
        places = list(rotation)
        for trial in range(14):
            chosen = rng.sample(places, rng.randint(0, min(5, len(places))))
            own = {p: (Fraction(rng.randint(1, 5), 3), Fraction(rng.randint(1, 5), 2))
                   for p in chosen}
            route = pair_network_route(rotation, chosen)
            try:
                got = pair_network_total(rotation, (2, 1), own)
                taken = True
            except ValueError:
                taken = False
            assert route.applies == taken, (rotation, chosen, route.matching_route)
            assert (route.matching_route == "one evaluation") == taken
            both[taken] += 1
            if taken:
                assert got == _total(_listing(rotation, (2, 1), own))
    assert both[True] > 20 and both[False] > 20


def test_route_cost_of_the_short_side():
    narrow = _grid(3, 30)
    route = pair_network_route(narrow, list(narrow))
    assert route.short_side_width <= 4
    assert route.short_side_cheaper
    assert route.matching_route == "at a cost"

    path = {k: [x for x in (k - 1, k + 1) if 0 <= x < 12] for k in range(12)}
    route = pair_network_route(path)
    assert route.short_side_width <= 2 and route.applies

    middling = _grid(16, 16)
    route = pair_network_route(middling)
    assert route.applies and route.short_side_width >= 16
    assert route.short_side_cheaper

    wide = _grid(32, 32)
    route = pair_network_route(wide)
    assert route.applies and route.short_side_width >= 32
    assert not route.short_side_cheaper
    assert route.matching_steps == route.matching_points ** 3 // 3


def test_route_width_is_enough_for_the_order_it_reports():
    """The width reported can be met: some order of the places carries no
    more than that many at once."""
    for rotation in (_grid(3, 5), _wheel(6), _tree()):
        route = pair_network_route(rotation)
        best = min(pn._frontier_cost(rotation, list(order))[0]
                   for order in [list(rotation)] + [
                       pn._greedy_order(rotation, list(rotation), s) for s in rotation])
        assert best <= route.short_side_width
        assert route.short_side_states >= 2 * route.places


def test_route_for_pieces_single_places_and_nothing():
    rotation = {}
    rotation.update(_grid(2, 2, label=lambda i, j: ("g", i, j)))
    rotation.update(_wheel(4))
    rotation["alone"] = []
    route = pair_network_route(rotation, ["alone", ("g", 0, 0), "hub"])
    assert route.pieces == 3 and route.applies
    assert route.weighted_places == 3 and route.off_outer_face == 0
    empty = pair_network_route({})
    assert empty.applies and empty.places == 0 and empty.matching_points == 0
    with pytest.raises(ValueError, match="not a place"):
        pair_network_route(_grid(2, 2), ["nowhere"])


def test_route_reads_as_sentences():
    text = str(pair_network_route(_grid(4, 5), list(_grid(4, 5))))
    assert "only at a cost" in text and "16" in text
    assert "does not take this network" in text
    text = str(pair_network_route(_grid(4, 5), _rim(4, 5)))
    assert "takes this network" in text
    text = str(pair_network_route(K33_NOT_FLAT))
    assert "not flat" in text and "does not take this network" in text


def test_names_are_public():
    for name in ("pair_network_route", "pair_network_total",
                 "pair_network_sum_distribution", "PairNetworkRoute"):
        assert name in holant_tools.__all__
        assert getattr(holant_tools, name) is getattr(pn, name)
