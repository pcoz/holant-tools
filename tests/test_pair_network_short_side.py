"""Networks of two-valued places joined in pairs: the exact sum along the
short side, for the total and for the distribution of a sum.

Every figure is checked against a method that shares no code with the
library. Three are written here:

  `_listing`   every pattern of values, one by one (small networks);
  `_columns`   a grid taken a whole column at a time, with a table over
               the values of a column (long narrow grids);
  the matching route of the library, which shares nothing with the sum
  along the short side but the reading of the arguments.
"""

import itertools
import math
import random
from fractions import Fraction

import pytest
from sympy import Rational

import holant_tools
from holant_tools import (
    pair_network_route,
    pair_network_short_side_sum_distribution,
    pair_network_short_side_total,
    pair_network_sum_distribution,
    pair_network_total,
)
from holant_tools import pair_network as pn


# ---------------------------------------------------------------------------
# Independent methods
# ---------------------------------------------------------------------------

def _adjacency(network):
    if isinstance(network, dict):
        return network
    out = {}
    for u, v in network:
        out.setdefault(u, []).append(v)
        out.setdefault(v, []).append(u)
    return out


def _pairs_of(network):
    adjacency = _adjacency(network)
    pairs, seen = [], set()
    for u in adjacency:
        for v in adjacency[u]:
            if (v, u) not in seen:
                seen.add((u, v))
                pairs.append((u, v))
    return pairs


def _weight_function(pair_weights):
    if isinstance(pair_weights, dict):
        table = {frozenset(k): (Fraction(w[0]), Fraction(w[1])) for k, w in pair_weights.items()}
        return lambda u, v: table[frozenset((u, v))]
    same = (Fraction(pair_weights[0]), Fraction(pair_weights[1]))
    return lambda u, v: same


def _listing(network, pair_weights, place_weights=None, amounts=None):
    """{sum: weight} over every pattern of values. With no amounts the one
    entry, at 0, is the total."""
    adjacency = _adjacency(network)
    places = list(adjacency)
    pairs = _pairs_of(network)
    pw = _weight_function(pair_weights)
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
        out[s] = out.get(s, 0) + w
    return {s: w for s, w in sorted(out.items()) if w}


def _total(listing):
    return sum(listing.values(), Fraction(0))


def _columns(h, w, along, across, place):
    """The total of an h by w grid, a whole column at a time. `along(i, j)`
    gives the weights of the pair (i, j)-(i, j+1), `across(i, j)` those of
    (i, j)-(i+1, j), `place(i, j)` the place's own two weights (when 1,
    when 0)."""
    states = list(itertools.product((0, 1), repeat=h))

    def column(j, y):
        weight = Fraction(1)
        for i in range(h):
            weight *= place(i, j)[0] if y[i] else place(i, j)[1]
            if i + 1 < h:
                alike, different = across(i, j)
                weight *= alike if y[i] == y[i + 1] else different
        return weight

    table = {y: column(0, y) for y in states}
    for j in range(1, w):
        new = {}
        for y in states:
            here = column(j, y)
            total = Fraction(0)
            for z, carried in table.items():
                weight = carried
                for i in range(h):
                    alike, different = along(i, j - 1)
                    weight *= alike if z[i] == y[i] else different
                total += weight
            new[y] = here * total
        table = new
    return sum(table.values(), Fraction(0))


# ---------------------------------------------------------------------------
# Networks
# ---------------------------------------------------------------------------

def _drawing(position, pairs):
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
    return [("a", "b"), ("b", "c"), ("b", "d"), ("a", "e"), ("a", "f"),
            ("c", "g"), ("a", "h"), ("a", "i")]


def _every_two(n):
    """n places, every two of them joined. Not flat from five places up."""
    return [(i, j) for i in range(n) for j in range(i)]


def _joined_round(h, w):
    """An h by w grid joined round both ways: it lies on a torus and has
    no flat drawing for h, w >= 3."""
    rotation = {}
    for i in range(h):
        for j in range(w):
            rotation[(i, j)] = [(i, (j + 1) % w), ((i - 1) % h, j),
                                (i, (j - 1) % w), ((i + 1) % h, j)]
    return rotation


K33 = {0: [3, 4, 5], 1: [3, 4, 5], 2: [3, 4, 5],
       3: [0, 1, 2], 4: [0, 1, 2], 5: [0, 1, 2]}


def _random_pair_weights(network, rng, low=0):
    return {(u, v): (Fraction(rng.randint(low, 9), rng.randint(1, 6)),
                     Fraction(rng.randint(low, 9), rng.randint(1, 6)))
            for u, v in _pairs_of(network)}


def _random_place_weights(places, rng, low=0):
    return {p: (Fraction(rng.randint(low, 9), rng.randint(1, 5)),
                Fraction(rng.randint(max(low, 1) if low >= 0 else low, 9), rng.randint(1, 5)))
            for p in places}


# ---------------------------------------------------------------------------
# The total against a listing of every pattern
# ---------------------------------------------------------------------------

def test_one_pair_and_the_examples_of_the_docstrings():
    assert pair_network_short_side_total({"a": ["b"], "b": ["a"]}, (2, 1)) == 6
    assert pair_network_short_side_total([("a", "b")], (2, 1), {"a": (3, 1)}) == 12
    ring = [("a", "b"), ("b", "c"), ("c", "d"), ("d", "a")]
    own = {p: (3, 1) for p in "abcd"}
    assert pair_network_short_side_total(ring, (2, 1), place_weights=own) == 1954
    assert _total(_listing(ring, (2, 1), own)) == 1954
    assert pair_network_short_side_total(_every_two(5), (2, 1)) == 3008
    assert _total(_listing(_every_two(5), (2, 1))) == 3008
    row = [("a", "b"), ("b", "c")]
    assert pair_network_short_side_sum_distribution(
        row, (2, 1), {"a": 1, "b": 1, "c": 1}, place_weights={"b": (3, 1)}
    ) == {0: 4, 1: 7, 2: 13, 3: 12}


@pytest.mark.parametrize("h,w", [(1, 1), (1, 5), (2, 2), (2, 5), (3, 3), (3, 4), (4, 4)])
def test_grid_totals_without_place_weights_equal_the_listing(h, w):
    rotation = _grid(h, w)
    got = pair_network_short_side_total(rotation, (2, 1))
    assert isinstance(got, Fraction)
    assert got == _total(_listing(rotation, (2, 1)))


@pytest.mark.parametrize("h,w", [(2, 3), (3, 3), (3, 4), (3, 5), (4, 4)])
def test_grid_totals_with_weights_on_every_place_equal_the_listing(h, w):
    """Weights on every place, the places inside the drawing included."""
    rng = random.Random(100 * h + w)
    rotation = _grid(h, w)
    weights = _random_pair_weights(rotation, rng)
    own = _random_place_weights(rotation, rng)
    assert any(p not in _rim(h, w) for p in own) or h < 3 or w < 3
    got = pair_network_short_side_total(rotation, weights, own)
    assert got == _total(_listing(rotation, weights, own))


def test_weights_inside_the_drawing_only():
    rotation = _grid(3, 5)
    inside = [p for p in rotation if p not in _rim(3, 5)]
    own = {p: (Fraction(1, 5), Fraction(4, 5)) for p in inside}
    with pytest.raises(ValueError, match="lie off"):
        pair_network_total(rotation, (2, 1), {**own, (0, 0): (2, 3)})
    own[(0, 0)] = (2, 3)
    assert (pair_network_short_side_total(rotation, (2, 1), own)
            == _total(_listing(rotation, (2, 1), own)))


def test_wheel_tree_and_a_place_of_many_pairs():
    rng = random.Random(7)
    for network in (_wheel(5), _wheel(8), _tree()):
        weights = _random_pair_weights(network, rng)
        own = _random_place_weights(_adjacency(network), rng)
        assert (pair_network_short_side_total(network, weights, own)
                == _total(_listing(network, weights, own)))


def test_random_networks_with_and_without_place_weights():
    rng = random.Random(11)
    for trial in range(120):
        n = rng.randint(1, 8)
        rotation = {i: [] for i in range(n)}
        for i in range(n):
            for j in range(i):
                if rng.random() < 0.45:
                    rotation[i].append(j)
                    rotation[j].append(i)
        weights = _random_pair_weights(rotation, rng)
        own = _random_place_weights(rng.sample(range(n), rng.randint(0, n)), rng)
        for place_weights in (None, own):
            assert (pair_network_short_side_total(rotation, weights, place_weights)
                    == _total(_listing(rotation, weights, place_weights)))


def test_fractions_floats_decimals_and_sympy_rationals_are_taken_exactly():
    from decimal import Decimal
    from holant_tools._exact import InexactInputWarning

    rotation = _grid(2, 3)
    own = {(0, 1): (Fraction(1, 3), Fraction(2, 3))}
    exact = pair_network_short_side_total(rotation, (Fraction(1, 2), Fraction(1, 4)), own)
    assert exact == _total(_listing(rotation, (Fraction(1, 2), Fraction(1, 4)), own))
    with pytest.warns(InexactInputWarning):
        assert pair_network_short_side_total(rotation, (0.5, 0.25), own) == exact
    assert pair_network_short_side_total(rotation, (Rational(1, 2), Rational(1, 4)), own) == exact
    assert pair_network_short_side_total(rotation, (Decimal("0.5"), Decimal("0.25")), own) == exact
    with pytest.warns(InexactInputWarning):
        tenth = pair_network_short_side_total([("a", "b")], (0.1, 0))
    assert tenth == 2 * Fraction(0.1) and tenth != Fraction(1, 5)


def test_a_weight_of_nought_holds_a_place_at_one_value():
    """Weights (1, 0) hold a place at 1. The ratio of two totals is then
    the probability that the place is 1."""
    rotation = _grid(3, 3)
    odds = {p: (Fraction(1, 4), Fraction(3, 4)) for p in rotation}
    whole = pair_network_short_side_total(rotation, (3, 1), odds)
    held = dict(odds)
    held[(1, 1)] = (Fraction(1, 4), 0)
    part = pair_network_short_side_total(rotation, (3, 1), held)
    listing = _listing(rotation, (3, 1), odds, {(1, 1): 1})
    assert part == listing[1] and whole == listing[0] + listing[1]
    assert 0 < part / whole < 1


def test_weights_of_one_and_one_change_nothing():
    rotation = _grid(3, 4)
    plain = pair_network_short_side_total(rotation, (2, 1))
    assert pair_network_short_side_total(rotation, (2, 1), {p: (1, 1) for p in rotation}) == plain
    assert pair_network_short_side_total(rotation, (2, 1), {}) == plain


def test_the_labels_and_the_form_of_the_network_do_not_matter():
    grid = _grid(3, 4)
    named = _grid(3, 4, label=lambda i, j: f"site-{i}-{j}")
    as_pairs = _pairs_of(grid)
    shuffled = {p: list(reversed(nb)) for p, nb in reversed(list(grid.items()))}
    want = pair_network_short_side_total(grid, (5, 2))
    assert pair_network_short_side_total(named, (5, 2)) == want
    assert pair_network_short_side_total(as_pairs, (5, 2)) == want
    assert pair_network_short_side_total(iter(as_pairs), (5, 2)) == want
    assert pair_network_short_side_total(shuffled, (5, 2)) == want


# ---------------------------------------------------------------------------
# Against the matching route, where both routes apply
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("h,w", [(2, 6), (4, 5), (5, 5), (6, 7), (3, 12)])
def test_flat_grids_agree_exactly_with_the_matching_route(h, w):
    rng = random.Random(31 * h + w)
    rotation = _grid(h, w)
    weights = _random_pair_weights(rotation, rng)
    assert (pair_network_short_side_total(rotation, weights)
            == pair_network_total(rotation, weights))
    own = _random_place_weights(_rim(h, w), rng)
    assert (pair_network_short_side_total(rotation, weights, own)
            == pair_network_total(rotation, weights, own))


def test_wheels_agree_exactly_with_the_matching_route():
    rng = random.Random(5)
    for n in (4, 7, 11):
        rotation = _wheel(n)
        weights = _random_pair_weights(rotation, rng)
        own = _random_place_weights([f"r{k}" for k in range(n)], rng)
        assert (pair_network_short_side_total(rotation, weights, own)
                == pair_network_total(rotation, weights, own))


@pytest.mark.parametrize("h,w", [(3, 4), (3, 6)])
def test_distributions_on_flat_grids_agree_exactly_with_the_matching_route(h, w):
    rng = random.Random(17 * h + w)
    rotation = _grid(h, w)
    weights = _random_pair_weights(rotation, rng)
    own = _random_place_weights(_rim(h, w), rng)
    amounts = {p: rng.choice([1, 1, 2, 3]) for p in _rim(h, w)}
    got = pair_network_short_side_sum_distribution(rotation, weights, amounts, own)
    assert got == pair_network_sum_distribution(rotation, weights, amounts, own)
    assert list(got) == sorted(got)
    assert sum(got.values()) == pair_network_total(rotation, weights, own)


def test_a_flat_grid_too_large_to_list_agrees_with_the_matching_route():
    rotation = _grid(9, 9)
    assert (pair_network_short_side_total(rotation, (2, 1))
            == pair_network_total(rotation, (2, 1)))


# ---------------------------------------------------------------------------
# Networks that are not flat
# ---------------------------------------------------------------------------

def test_five_places_every_two_joined():
    """The complete graph on five places has no flat drawing. The matching
    route refuses it; the sum along the short side takes it."""
    rng = random.Random(55)
    pairs = _every_two(5)
    rotation = _adjacency(pairs)
    assert pair_network_route(rotation).matching_route == "not flat"
    with pytest.raises(ValueError, match="not flat"):
        pair_network_total(rotation, (2, 1))
    weights = _random_pair_weights(pairs, rng)
    own = _random_place_weights(range(5), rng)
    for network in (pairs, rotation):
        assert (pair_network_short_side_total(network, weights, own)
                == _total(_listing(pairs, weights, own)))
    amounts = {0: 1, 1: 2, 2: 1, 3: 0, 4: 3}
    assert (pair_network_short_side_sum_distribution(pairs, weights, amounts, own)
            == _listing(pairs, weights, own, amounts))


def test_three_places_joined_to_three():
    rng = random.Random(33)
    with pytest.raises(ValueError, match="not flat"):
        pair_network_total(K33, (2, 1))
    weights = _random_pair_weights(K33, rng)
    own = _random_place_weights(K33, rng)
    assert (pair_network_short_side_total(K33, weights, own)
            == _total(_listing(K33, weights, own)))


@pytest.mark.parametrize("h,w", [(3, 3), (3, 4), (4, 4)])
def test_a_grid_joined_round_both_ways(h, w):
    """A small torus. The drawing needs a handle, so the matching route
    refuses it."""
    rng = random.Random(h * w)
    rotation = _joined_round(h, w)
    assert not pair_network_route(rotation).flat
    with pytest.raises(ValueError, match="not flat"):
        pair_network_total(rotation, (2, 1))
    if h * w <= 12:
        weights = _random_pair_weights(rotation, rng)
        own = _random_place_weights(rotation, rng)
    else:
        weights, own = (3, 2), {p: (2, 1) for p in list(rotation)[::3]}
    assert (pair_network_short_side_total(rotation, weights, own)
            == _total(_listing(rotation, weights, own)))


# ---------------------------------------------------------------------------
# Pieces, single places, nothing
# ---------------------------------------------------------------------------

def test_empty_network_and_single_place():
    assert pair_network_short_side_total({}, (2, 1)) == 1
    assert pair_network_short_side_total([], (2, 1)) == 1
    assert pair_network_short_side_total({"a": []}, (2, 1)) == 2
    assert pair_network_short_side_total({"a": []}, {}, {"a": (3, 4)}) == 7
    assert pair_network_short_side_sum_distribution({}, (2, 1), {}) == {0: 1}
    assert pair_network_short_side_sum_distribution(
        {"a": []}, {}, {"a": 5}, {"a": (3, 4)}) == {0: 4, 5: 3}


def test_network_in_several_pieces_and_places_with_no_pairs():
    rng = random.Random(8)
    rotation = {}
    rotation.update(_grid(2, 3, label=lambda i, j: ("g", i, j)))
    rotation.update(_wheel(4))
    rotation.update(_adjacency([("x", "y"), ("y", "z")]))
    rotation["alone"] = []
    rotation["also alone"] = []
    weights = _random_pair_weights(rotation, rng)
    own = _random_place_weights(["alone", "hub", ("g", 1, 1), "y", "r2"], rng)
    got = pair_network_short_side_total(rotation, weights, own)
    assert got == _total(_listing(rotation, weights, own))
    pieces = [
        {p: nb for p, nb in rotation.items() if isinstance(p, tuple)},
        _wheel(4),
        _adjacency([("x", "y"), ("y", "z")]),
        {"alone": []},
        {"also alone": []},
    ]
    product = Fraction(1)
    for piece in pieces:
        product *= pair_network_short_side_total(
            piece, {k: w for k, w in weights.items() if k[0] in piece},
            {p: w for p, w in own.items() if p in piece})
    assert got == product
    # An order that goes from piece to piece and back gives the same total.
    mixed = list(rotation)
    rng.shuffle(mixed)
    assert pair_network_short_side_total(rotation, weights, own, order=mixed) == got


# ---------------------------------------------------------------------------
# The distribution of a sum
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("h,w", [(2, 3), (3, 3), (3, 4)])
def test_distribution_with_amounts_and_weights_on_every_place(h, w):
    rng = random.Random(1000 + 10 * h + w)
    rotation = _grid(h, w)
    weights = _random_pair_weights(rotation, rng)
    own = _random_place_weights(rotation, rng)
    amounts = {p: rng.choice([0, 1, 1, 2, 5]) for p in rotation}
    got = pair_network_short_side_sum_distribution(rotation, weights, amounts, own)
    want = _listing(rotation, weights, own, amounts)
    assert got == want
    assert all(isinstance(v, Fraction) for v in got.values())
    assert sum(got.values()) == pair_network_short_side_total(rotation, weights, own)


def test_distribution_counts_places_that_are_one():
    rotation = _grid(3, 4)
    odds = {p: (Fraction(1, 9), Fraction(8, 9)) for p in rotation}
    got = pair_network_short_side_sum_distribution(
        rotation, (2, 1), {p: 1 for p in rotation}, odds)
    assert got == _listing(rotation, (2, 1), odds, {p: 1 for p in rotation})
    assert set(got) == set(range(13))


def test_distribution_with_amounts_in_coarse_units():
    rotation = _grid(3, 3)
    amounts = {p: 250 * (1 + (p[0] + p[1]) % 3) for p in rotation}
    got = pair_network_short_side_sum_distribution(rotation, (3, 2), amounts)
    assert got == _listing(rotation, (3, 2), None, amounts)
    assert all(s % 250 == 0 for s in got)


def test_distribution_with_no_amounts_is_the_total():
    rotation = _grid(3, 3)
    total = pair_network_short_side_total(rotation, (2, 1))
    assert pair_network_short_side_sum_distribution(rotation, (2, 1), {}) == {0: total}
    assert pair_network_short_side_sum_distribution(
        rotation, (2, 1), {p: 0 for p in rotation}) == {0: total}


def test_distribution_leaves_out_values_of_weight_nought():
    held = {"a": (1, 0), "b": (0, 1)}
    got = pair_network_short_side_sum_distribution(
        [("a", "b"), ("b", "c")], (2, 1), {"a": 1, "b": 2, "c": 4}, held)
    assert got == _listing([("a", "b"), ("b", "c")], (2, 1), held, {"a": 1, "b": 2, "c": 4})
    assert set(got) == {1, 5}


def test_distribution_over_several_pieces_and_any_order():
    rng = random.Random(21)
    rotation = {}
    rotation.update(_grid(2, 3))
    rotation.update(_adjacency([("x", "y")]))
    rotation["alone"] = []
    weights = _random_pair_weights(rotation, rng)
    own = _random_place_weights(rotation, rng)
    amounts = {p: rng.choice([1, 2, 3]) for p in rotation}
    want = _listing(rotation, weights, own, amounts)
    assert pair_network_short_side_sum_distribution(rotation, weights, amounts, own) == want
    for _ in range(5):
        order = list(rotation)
        rng.shuffle(order)
        assert pair_network_short_side_sum_distribution(
            rotation, weights, amounts, own, order=order, max_width=9) == want


# ---------------------------------------------------------------------------
# Signed weights
# ---------------------------------------------------------------------------

def test_weights_below_nought_are_taken_and_the_matching_route_refuses_them():
    rng = random.Random(77)
    rotation = _grid(3, 3)
    with pytest.raises(ValueError, match="zero or more"):
        pair_network_total(rotation, (2, -1))
    assert (pair_network_short_side_total(rotation, (2, -1))
            == _total(_listing(rotation, (2, -1))))
    for _ in range(10):
        weights = _random_pair_weights(rotation, rng, low=-9)
        own = _random_place_weights(rotation, rng, low=-9)
        amounts = {p: rng.choice([0, 1, 2]) for p in rotation}
        assert (pair_network_short_side_total(rotation, weights, own)
                == _total(_listing(rotation, weights, own)))
        assert (pair_network_short_side_sum_distribution(rotation, weights, amounts, own)
                == _listing(rotation, weights, own, amounts))


def test_a_signed_total_may_be_nought_or_negative():
    assert pair_network_short_side_total([("a", "b")], (1, -1)) == 0
    assert pair_network_short_side_total([("a", "b")], (1, -2)) == -2
    got = pair_network_short_side_sum_distribution([("a", "b")], (1, -2), {"a": 1, "b": 1})
    assert got == {0: 1, 1: -4, 2: 1}


# ---------------------------------------------------------------------------
# The order and the width
# ---------------------------------------------------------------------------

def test_any_order_gives_the_same_total():
    rng = random.Random(3)
    rotation = _grid(3, 4)
    weights = _random_pair_weights(rotation, rng)
    own = _random_place_weights(rotation, rng)
    want = _total(_listing(rotation, weights, own))
    for _ in range(12):
        order = list(rotation)
        rng.shuffle(order)
        assert pair_network_short_side_total(
            rotation, weights, own, order=order, max_width=12) == want
    assert pair_network_short_side_total(
        rotation, weights, own, order=iter(list(rotation))) == want


def test_the_width_of_the_route_is_the_width_the_sum_works_at():
    """`pair_network_route` reports a width and an order. The call follows
    that order: it runs with `max_width` set to that width and refuses
    with one less."""
    networks = [_grid(3, 5), _grid(4, 4), _grid(2, 9), _wheel(6), _adjacency(_tree()),
                _adjacency(_every_two(5)), K33, _joined_round(3, 4)]
    mixed = {}
    mixed.update(_grid(3, 3))
    mixed.update(_wheel(5))
    mixed["alone"] = []
    networks.append(mixed)
    for rotation in networks:
        route = pair_network_route(rotation)
        order = route.short_side_order
        assert sorted(map(repr, order)) == sorted(map(repr, rotation))
        assert pn._frontier_cost(rotation, order) == (
            route.short_side_width, route.short_side_states)
        want = pair_network_short_side_total(rotation, (2, 1), order=order)
        assert pair_network_short_side_total(
            rotation, (2, 1), max_width=route.short_side_width) == want
        if route.short_side_width > 1:
            with pytest.raises(ValueError, match=f"carry {route.short_side_width} places"):
                pair_network_short_side_total(
                    rotation, (2, 1), max_width=route.short_side_width - 1)


def test_a_grid_is_taken_along_its_short_side():
    """For an h by w grid the library's order carries no more than one
    place beyond the short side, whichever way round the grid is given."""
    for h, w in ((3, 20), (20, 3), (5, 9)):
        route = pair_network_route(_grid(h, w))
        assert route.short_side_width <= min(h, w) + 1


def test_refusal_above_max_width_states_the_width_and_the_count():
    rotation = _grid(6, 6)
    route = pair_network_route(rotation)
    width, states = route.short_side_width, route.short_side_states
    with pytest.raises(ValueError) as refusal:
        pair_network_short_side_total(rotation, (2, 1), max_width=3)
    text = str(refusal.value)
    assert f"carry {width} places" in text and "max_width is 3" in text
    assert f"2^{width} = {2 ** width} entries" in text
    assert f"visit {states} entries" in text
    assert f"max_width={width}" in text
    assert (pair_network_short_side_total(rotation, (2, 1), max_width=width)
            == pair_network_total(rotation, (2, 1)))

    # An order given by the caller is judged by its own width.
    by_rows = [(i, j) for i in range(6) for j in range(6)]
    assert pn._frontier_cost(rotation, by_rows)[0] == 7
    with pytest.raises(ValueError, match="carry 7 places at once in the order given"):
        pair_network_short_side_total(rotation, (2, 1), order=by_rows, max_width=6)

    # The distribution states the further factor.
    amounts = {p: 1 for p in rotation}
    with pytest.raises(ValueError) as refusal:
        pair_network_short_side_sum_distribution(rotation, (2, 1), amounts, max_width=3)
    text = str(refusal.value)
    assert "for each of up to 37 values of the sum" in text
    assert f"visit {37 * states} entries" in text


def test_the_default_limit():
    assert pn.SHORT_SIDE_MAX_WIDTH == 20
    assert holant_tools.SHORT_SIDE_MAX_WIDTH == 20
    wide = _grid(24, 24)
    route = pair_network_route(wide)
    assert route.short_side_width > pn.SHORT_SIDE_MAX_WIDTH
    with pytest.raises(ValueError, match="max_width is 20"):
        pair_network_short_side_total(wide, (2, 1))
    with pytest.raises(ValueError, match="max_width is 20"):
        pair_network_short_side_sum_distribution(wide, (2, 1), {(0, 0): 1})


# ---------------------------------------------------------------------------
# Long narrow networks
# ---------------------------------------------------------------------------

def test_a_long_narrow_grid_with_weights_on_every_place_equals_the_sum_by_columns():
    rng = random.Random(404)
    h, w = 4, 30
    rotation = _grid(h, w)
    weights = _random_pair_weights(rotation, rng, low=1)
    own = _random_place_weights(rotation, rng, low=1)
    pw = _weight_function(weights)
    want = _columns(
        h, w,
        along=lambda i, j: pw((i, j), (i, j + 1)),
        across=lambda i, j: pw((i, j), (i + 1, j)),
        place=lambda i, j: own[(i, j)],
    )
    route = pair_network_route(rotation, list(rotation))
    assert route.matching_route == "at a cost" and route.short_side_cheaper
    assert route.short_side_width <= h + 1
    assert pair_network_short_side_total(rotation, weights, own) == want


def test_the_sum_by_columns_agrees_with_the_listing():
    rng = random.Random(9)
    rotation = _grid(3, 4)
    weights = _random_pair_weights(rotation, rng)
    own = _random_place_weights(rotation, rng)
    pw = _weight_function(weights)
    assert _columns(
        3, 4,
        along=lambda i, j: pw((i, j), (i, j + 1)),
        across=lambda i, j: pw((i, j), (i + 1, j)),
        place=lambda i, j: own[(i, j)],
    ) == _total(_listing(rotation, weights, own))


def test_a_path_of_two_hundred_places():
    """Each step of a path multiplies the table by a 2 by 2 matrix."""
    n = 200
    pairs = [(k, k + 1) for k in range(n - 1)]
    own = {k: (Fraction(2, 3), Fraction(1, 3)) for k in range(n)}
    a, b = Fraction(2, 3), Fraction(1, 3)
    one, zero = a, b
    for _ in range(n - 1):
        one, zero = a * (3 * one + zero), b * (one + 3 * zero)
    assert pair_network_short_side_total(pairs, (3, 1), own) == one + zero
    assert pair_network_route(_adjacency(pairs)).short_side_width == 2


# ---------------------------------------------------------------------------
# Refusals
# ---------------------------------------------------------------------------

def test_refusals_of_the_network():
    with pytest.raises(TypeError):
        pair_network_short_side_total(7, (2, 1))
    with pytest.raises(TypeError):
        pair_network_short_side_total("ab", (2, 1))
    with pytest.raises(ValueError, match="not a pair of places"):
        pair_network_short_side_total([("a", "b", "c")], (2, 1))
    with pytest.raises(ValueError, match="not a pair of places"):
        pair_network_short_side_total([5], (2, 1))
    with pytest.raises(ValueError, match="not a pair of places"):
        pair_network_short_side_total(["ab"], (2, 1))
    with pytest.raises(ValueError, match="paired with itself"):
        pair_network_short_side_total([("a", "a")], (2, 1))
    with pytest.raises(ValueError, match="given twice"):
        pair_network_short_side_total([("a", "b"), ("b", "a")], (2, 1))
    with pytest.raises(ValueError, match="asymmetric"):
        pair_network_short_side_total({"a": ["b"], "b": []}, (2, 1))
    with pytest.raises(ValueError, match="self-loop"):
        pair_network_short_side_total({"a": ["a"]}, (2, 1))
    with pytest.raises(ValueError, match="multi-edges"):
        pair_network_short_side_total({"a": ["b", "b"], "b": ["a", "a"]}, (2, 1))


def test_refusals_of_the_weights():
    rotation = _grid(2, 2)
    with pytest.raises(ValueError, match="no weights"):
        pair_network_short_side_total(rotation, {((0, 0), (0, 1)): (2, 1)})
    with pytest.raises(ValueError, match="not a pair of the network"):
        pair_network_short_side_total(rotation, {((0, 0), (1, 1)): (2, 1)})
    with pytest.raises(ValueError, match="given twice with different weights"):
        pair_network_short_side_total(
            [("a", "b")], {("a", "b"): (2, 1), ("b", "a"): (2, 3)})
    with pytest.raises(ValueError, match="expected two weights"):
        pair_network_short_side_total(rotation, 2)
    with pytest.raises(ValueError, match="not a number"):
        pair_network_short_side_total(rotation, ("2", 1))
    with pytest.raises(ValueError, match="not a number"):
        pair_network_short_side_total(rotation, (True, 1))
    with pytest.raises(ValueError, match="finite"):
        pair_network_short_side_total(rotation, (float("nan"), 1))
    with pytest.raises(ValueError, match="finite"):
        pair_network_short_side_total(rotation, (float("inf"), 1))
    with pytest.raises(ValueError, match="not a place of the network"):
        pair_network_short_side_total(rotation, (2, 1), {"nowhere": (1, 2)})
    with pytest.raises(ValueError, match="must be a mapping"):
        pair_network_short_side_total(rotation, (2, 1), [((0, 0), (1, 2))])
    with pytest.raises(ValueError, match="expected two weights"):
        pair_network_short_side_total(rotation, (2, 1), {(0, 0): 3})
    with pytest.raises(ValueError, match="not a place of the network"):
        pair_network_short_side_total([("a", "b")], (2, 1), {"c": (1, 2)})


def test_refusals_of_the_amounts():
    rotation = _grid(2, 2)
    with pytest.raises(ValueError, match="not a place of the network"):
        pair_network_short_side_sum_distribution(rotation, (2, 1), {"nowhere": 1})
    with pytest.raises(ValueError, match="not a whole number"):
        pair_network_short_side_sum_distribution(rotation, (2, 1), {(0, 0): Fraction(1, 2)})
    with pytest.raises(ValueError, match="not a whole number"):
        pair_network_short_side_sum_distribution(rotation, (2, 1), {(0, 0): -1})
    with pytest.raises(ValueError, match="must be a mapping"):
        pair_network_short_side_sum_distribution(rotation, (2, 1), [1, 2])


def test_refusals_of_the_order_and_of_max_width():
    rotation = _grid(2, 2)
    places = list(rotation)
    with pytest.raises(ValueError, match="left out"):
        pair_network_short_side_total(rotation, (2, 1), order=places[:3])
    with pytest.raises(ValueError, match="given twice"):
        pair_network_short_side_total(rotation, (2, 1), order=places + places[:1])
    with pytest.raises(ValueError, match="not a place of the network"):
        pair_network_short_side_total(rotation, (2, 1), order=places[:3] + ["nowhere"])
    with pytest.raises(ValueError, match="not a place of the network"):
        pair_network_short_side_total(rotation, (2, 1), order=places[:3] + [[0, 0]])
    with pytest.raises(ValueError, match="list of every place"):
        pair_network_short_side_total(rotation, (2, 1), order=5)
    for bad in (0, -1, 2.0, True, None, "20"):
        with pytest.raises(ValueError, match="max_width must be a whole number"):
            pair_network_short_side_total(rotation, (2, 1), max_width=bad)
        with pytest.raises(ValueError, match="max_width must be a whole number"):
            pair_network_short_side_sum_distribution(rotation, (2, 1), {}, max_width=bad)
    with pytest.raises(TypeError):
        pair_network_short_side_total(rotation, (2, 1), None, places)      # order is by keyword
    numpy = pytest.importorskip("numpy")
    assert (pair_network_short_side_total(rotation, (2, 1), max_width=numpy.int64(5))
            == pair_network_short_side_total(rotation, (2, 1)))


# ---------------------------------------------------------------------------
# The route names the call
# ---------------------------------------------------------------------------

def test_the_route_names_the_call_and_says_when_the_limit_must_be_raised():
    narrow = _grid(3, 5)
    text = str(pair_network_route(narrow, list(narrow)))
    assert "`pair_network_short_side_total` takes this network." in text
    assert "the sum along the short side is the cheaper of the two" in text
    assert "does not yet provide" not in text

    wide = _grid(24, 24)
    route = pair_network_route(wide, list(wide))
    text = str(route)
    assert (f"only if its `max_width` is raised from 20 to {route.short_side_width}"
            in text)
    assert "does not yet provide" not in text


def test_names_are_public():
    for name in ("pair_network_short_side_total",
                 "pair_network_short_side_sum_distribution",
                 "SHORT_SIDE_MAX_WIDTH"):
        assert name in holant_tools.__all__
        assert name in pn.__all__
        assert getattr(holant_tools, name) is getattr(pn, name)
