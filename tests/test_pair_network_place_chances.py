"""Networks of two-valued places joined in pairs: the chance of each place,
and the ratio of two totals, along the short side.

What is tested, declared before the code:

 1. Every chance equals the one read from a listing of every pattern, with
    random rational weights, on chains, grids, networks that are not flat,
    lists of pairs, networks in several pieces and random networks; with
    weights on every place, on some, and on none.
 2. Every chance equals the ratio of two totals of the existing call, the
    place being held at 1 in the first of them, on networks too large to
    list.
 3. The chances add up to the mean of the existing distribution of a sum
    with an amount of 1 on every place.
 4. With no place weights and one weight pair for all, every chance is 1/2.
 5. Any order of the places gives the same chances.
 6. The width is limited in the words of the existing calls, and the other
    refusals are those of the existing calls.
 7. A total of zero is refused with a plain error, whether every pattern
    weighs nothing or weights of both signs cancel.
 8. Weights below zero are taken: the ratios equal the listing's, and may
    lie outside 0 to 1.
 9. A float is taken as the exact value it stores, with a warning.
10. The ratio of two totals equals the division of two calls of the
    existing total, is 1 when the two sets of place weights are the same,
    follows any order, may be 0, and is refused when the second total is 0.
11. The documented logarithm of the ratio holds for a ratio too large for a
    float.
12. The ratio is the average, over the patterns, of the weight of the
    evidence for each pattern: the same statement as the detector for the
    family of matchings makes of its own score.
13. The work is about two totals, and not one for each place, by a count of
    the passes made.
14. The empty network, one place alone, and places held at 0 or at 1.

The listing here shares no code with the library.
"""

import itertools
import math
import random
from fractions import Fraction

import pytest

import holant_tools
from holant_tools import (
    pair_network_short_side_place_chances,
    pair_network_short_side_sum_distribution,
    pair_network_short_side_total,
    pair_network_short_side_total_ratio,
)
from holant_tools import pair_network as pn


# ---------------------------------------------------------------------------
# The listing, and the networks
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
    pairs, seen = [], set()
    for u, nb in _adjacency(network).items():
        for v in nb:
            if (v, u) not in seen:
                seen.add((u, v))
                pairs.append((u, v))
    return pairs


def _listing(network, pair_weights, place_weights=None):
    """(total, {place: weight of the patterns with the place at 1}), one
    pattern at a time."""
    places = list(_adjacency(network))
    pairs = _pairs_of(network)
    own = place_weights or {}
    total = Fraction(0)
    at_one = {p: Fraction(0) for p in places}
    for values in itertools.product((0, 1), repeat=len(places)):
        value = dict(zip(places, values))
        w = Fraction(1)
        for u, v in pairs:
            alike, different = (pair_weights[(u, v)] if isinstance(pair_weights, dict)
                                else pair_weights)
            w *= alike if value[u] == value[v] else different
        for p, (one, zero) in own.items():
            w *= one if value[p] else zero
        total += w
        for p in places:
            if value[p]:
                at_one[p] += w
    return total, at_one


def _listed_chances(network, pair_weights, place_weights=None):
    total, at_one = _listing(network, pair_weights, place_weights)
    return {p: w / total for p, w in at_one.items()}


def _chain(n):
    return [(k, k + 1) for k in range(n - 1)]


def _grid(h, w):
    return {(i, j): [(a, b) for a, b in ((i, j + 1), (i - 1, j), (i, j - 1), (i + 1, j))
                     if 0 <= a < h and 0 <= b < w]
            for i in range(h) for j in range(w)}


def _every_two(n):
    """Every two of n places joined: no flat drawing from five places up."""
    return [(i, j) for i in range(n) for j in range(i)]


def _joined_round(h, w):
    return {(i, j): [(i, (j + 1) % w), ((i - 1) % h, j), (i, (j - 1) % w), ((i + 1) % h, j)]
            for i in range(h) for j in range(w)}


def _pieces():
    out = dict(_grid(2, 3))
    out.update(_adjacency([("x", "y"), ("y", "z")]))
    out["alone"] = []
    return out


STAR = [("hub", k) for k in range(7)]


def _random_pairs(network, rng, low=1):
    return {pair: (Fraction(rng.randint(low, 9), rng.randint(1, 6)),
                   Fraction(rng.randint(low, 9), rng.randint(1, 6)))
            for pair in _pairs_of(network)}


def _random_places(places, rng, low=1):
    return {p: (Fraction(rng.randint(low, 9), rng.randint(1, 5)),
                Fraction(rng.randint(low, 9), rng.randint(1, 5))) for p in places}


NETWORKS = {
    "one pair": _chain(2),
    "chain": _chain(9),
    "chain as a dict": _adjacency(_chain(7)),
    "grid 2 by 5": _grid(2, 5),
    "grid 3 by 4": _grid(3, 4),
    "star": STAR,
    "every two of five": _every_two(5),
    "every two of six": _every_two(6),
    "grid joined round": _joined_round(3, 3),
    "several pieces": _pieces(),
}


# ---------------------------------------------------------------------------
# 1. Against the listing
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("name", NETWORKS)
def test_every_chance_equals_the_listing(name):
    network = NETWORKS[name]
    rng = random.Random(name)
    places = list(_adjacency(network))
    weights = _random_pairs(network, rng)
    some = rng.sample(places, (len(places) + 1) // 2)
    for own in (None, _random_places(some, rng), _random_places(places, rng)):
        got = pair_network_short_side_place_chances(network, weights, own)
        assert got == _listed_chances(network, weights, own)
        assert list(got) == places
        assert all(isinstance(c, Fraction) and 0 < c < 1 for c in got.values())


def test_random_networks_equal_the_listing():
    rng = random.Random(1912)
    for _ in range(80):
        n = rng.randint(1, 8)
        network = {i: [] for i in range(n)}
        for i in range(n):
            for j in range(i):
                if rng.random() < 0.4:
                    network[i].append(j)
                    network[j].append(i)
        weights = _random_pairs(network, rng)
        own = _random_places(rng.sample(range(n), rng.randint(0, n)), rng)
        assert (pair_network_short_side_place_chances(network, weights, own)
                == _listed_chances(network, weights, own))


def test_the_example_of_the_docstring():
    row = [("a", "b"), ("b", "c")]
    got = pair_network_short_side_place_chances(row, (2, 1), {"b": (3, 1)})
    assert got == {"a": Fraction(7, 12), "b": Fraction(3, 4), "c": Fraction(7, 12)}
    assert got == _listed_chances(row, (2, 1), {"b": (3, 1)})


# ---------------------------------------------------------------------------
# 2 and 3. Against the existing calls
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("network", [_grid(4, 9), _grid(12, 3), _chain(40), _joined_round(3, 7)])
def test_every_chance_equals_two_totals_with_the_place_held_at_one(network):
    rng = random.Random(len(network))
    weights = _random_pairs(network, rng)
    own = _random_places(_adjacency(network), rng)
    total = pair_network_short_side_total(network, weights, own)
    got = pair_network_short_side_place_chances(network, weights, own)
    for p in _adjacency(network):
        held = dict(own)
        held[p] = (own[p][0], 0)
        assert got[p] == pair_network_short_side_total(network, weights, held) / total


@pytest.mark.parametrize("network", [_grid(3, 5), _grid(4, 12), _every_two(6), _pieces()])
def test_the_chances_add_up_to_the_mean_of_the_distribution(network):
    rng = random.Random(6)
    weights = _random_pairs(network, rng)
    places = list(_adjacency(network))
    own = _random_places(places[::2], rng)
    chances = pair_network_short_side_place_chances(network, weights, own)
    spread = pair_network_short_side_sum_distribution(
        network, weights, {p: 1 for p in places}, own)
    assert sum(chances.values()) == (sum(k * w for k, w in spread.items())
                                     / sum(spread.values()))


# ---------------------------------------------------------------------------
# 4 and 5. One half; any order
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("network", [_chain(30), _grid(5, 8), _every_two(7), _pieces()])
def test_one_half_everywhere_with_no_place_weights(network):
    got = pair_network_short_side_place_chances(network, (3, 1))
    assert set(got.values()) == {Fraction(1, 2)}
    assert (pair_network_short_side_place_chances(network, (3, 1), {}) == got)


def test_any_order_gives_the_same_chances():
    rng = random.Random(3)
    for network in (_grid(3, 4), _pieces(), _joined_round(3, 3)):
        weights = _random_pairs(network, rng)
        own = _random_places(network, rng)
        want = _listed_chances(network, weights, own)
        for _ in range(10):
            order = list(network)
            rng.shuffle(order)
            got = pair_network_short_side_place_chances(network, weights, own, order=order)
            assert got == want
            assert list(got) == list(network)
        assert pair_network_short_side_place_chances(
            network, weights, own, order=iter(list(network))) == want


# ---------------------------------------------------------------------------
# 6. Refusals of the existing calls
# ---------------------------------------------------------------------------

def _message(call):
    with pytest.raises((ValueError, TypeError)) as refusal:
        call()
    return type(refusal.value), str(refusal.value)


@pytest.mark.parametrize("args,kwargs", [
    ((_grid(6, 6), (2, 1)), {"max_width": 3}),
    ((_grid(6, 6), (2, 1)), {"max_width": 6, "order": sorted(_grid(6, 6))}),
    ((_grid(24, 24), (2, 1)), {}),
    ((_grid(2, 2), (2, 1)), {"max_width": 0}),
    ((_grid(2, 2), (2, 1)), {"order": [(0, 0)]}),
    ((_grid(2, 2), (2, 1), {"nowhere": (1, 2)}), {}),
    ((_grid(2, 2), (2, 1), {(0, 0): 3}), {}),
    ((_grid(2, 2), (float("nan"), 1)), {}),
    (([("a", "a")], (2, 1)), {}),
    ((7, (2, 1)), {}),
])
def test_refusals_are_those_of_the_total(args, kwargs):
    network, pair = args[:2]
    own = args[2] if len(args) > 2 else None
    want = _message(lambda: pair_network_short_side_total(network, pair, own, **kwargs))
    assert _message(lambda: pair_network_short_side_place_chances(
        network, pair, own, **kwargs)) == want
    assert _message(lambda: pair_network_short_side_total_ratio(
        network, pair, own, None, **kwargs)) == want


def test_max_width_at_the_width_runs():
    network = _grid(4, 6)
    width = pn.pair_network_route(network).short_side_width
    assert pair_network_short_side_place_chances(network, (2, 1), max_width=width)
    with pytest.raises(ValueError, match=f"carry {width} places at once"):
        pair_network_short_side_place_chances(network, (2, 1), max_width=width - 1)


def test_the_reference_weights_are_named_in_their_refusals():
    with pytest.raises(ValueError, match=r"^reference_weights: 'nowhere' is not a place"):
        pair_network_short_side_total_ratio(_chain(3), (2, 1), None, {"nowhere": (1, 1)})
    with pytest.raises(ValueError, match=r"^reference_weights\[0\]: expected two weights"):
        pair_network_short_side_total_ratio(_chain(3), (2, 1), None, {0: 5})
    with pytest.raises(ValueError, match="^reference_weights must be a mapping"):
        pair_network_short_side_total_ratio(_chain(3), (2, 1), None, (1, 1))


# ---------------------------------------------------------------------------
# 7 and 8. A total of zero; weights below zero
# ---------------------------------------------------------------------------

def test_a_total_of_zero_is_refused():
    held_apart = {"a": (1, 0), "b": (0, 1)}
    with pytest.raises(ValueError, match="the total is zero"):
        pair_network_short_side_place_chances([("a", "b")], (1, 0), held_apart)
    with pytest.raises(ValueError, match="the total is zero"):
        pair_network_short_side_place_chances([("a", "b")], (1, -1))
    with pytest.raises(ValueError, match="the total is zero"):
        pair_network_short_side_place_chances({"a": []}, {}, {"a": (0, 0)})


def test_weights_below_zero():
    rng = random.Random(77)
    done = outside = 0
    for network in (_grid(3, 3), _chain(6), _every_two(5)) * 6:
        weights = _random_pairs(network, rng, low=-9)
        own = _random_places(_adjacency(network), rng, low=-9)
        if _listing(network, weights, own)[0] == 0:
            continue
        got = pair_network_short_side_place_chances(network, weights, own)
        assert got == _listed_chances(network, weights, own)
        outside += any(not 0 <= c <= 1 for c in got.values())
        done += 1
    assert done >= 12 and outside


# ---------------------------------------------------------------------------
# 9. Floats
# ---------------------------------------------------------------------------

def test_floats_are_taken_as_the_exact_values_they_store():
    from holant_tools._exact import InexactInputWarning

    network = _grid(2, 3)
    own = {(0, 0): (0.1, 0.7), (1, 2): (2.5, 1)}
    exact = {p: (Fraction(a), Fraction(b)) for p, (a, b) in own.items()}
    with pytest.warns(InexactInputWarning):
        got = pair_network_short_side_place_chances(network, (1.5, 0.3), own)
    pair = (Fraction(1.5), Fraction(0.3))
    assert got == _listed_chances(network, pair, exact)
    with pytest.warns(InexactInputWarning):
        ratio = pair_network_short_side_total_ratio(network, (1.5, 0.3), own, None)
    assert ratio == _listing(network, pair, exact)[0] / _listing(network, pair)[0]


# ---------------------------------------------------------------------------
# 10 to 12. The ratio of two totals
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("name", NETWORKS)
def test_the_ratio_equals_two_totals(name):
    network = NETWORKS[name]
    rng = random.Random("ratio " + name)
    places = list(_adjacency(network))
    weights = _random_pairs(network, rng)
    first = _random_places(places, rng)
    second = _random_places(places[::2], rng)
    got = pair_network_short_side_total_ratio(network, weights, first, second)
    assert isinstance(got, Fraction)
    assert got == (pair_network_short_side_total(network, weights, first)
                   / pair_network_short_side_total(network, weights, second))
    assert got == _listing(network, weights, first)[0] / _listing(network, weights, second)[0]
    order = list(places)
    rng.shuffle(order)
    assert pair_network_short_side_total_ratio(
        network, weights, first, second, order=iter(order)) == got
    assert pair_network_short_side_total_ratio(network, weights, first, first) == 1
    assert (pair_network_short_side_total_ratio(network, weights, None, second)
            == 1 / pair_network_short_side_total_ratio(network, weights, second, None))


def test_the_ratio_may_be_zero_and_a_second_total_of_zero_is_refused():
    held_apart = {"a": (1, 0), "b": (0, 1)}
    pairs = [("a", "b")]
    assert pair_network_short_side_total_ratio(pairs, (1, 0), held_apart, None) == 0
    with pytest.raises(ValueError, match="total under reference_weights is zero"):
        pair_network_short_side_total_ratio(pairs, (1, 0), None, held_apart)


def test_the_logarithm_of_a_ratio_too_large_for_a_float():
    network = _chain(400)
    ratio = pair_network_short_side_total_ratio(
        network, (2, 1), {p: (1000, 1000) for p in range(400)}, None)
    assert ratio == 1000 ** 400
    with pytest.raises(OverflowError):
        float(ratio)
    log = math.log(ratio.numerator) - math.log(ratio.denominator)
    assert log == pytest.approx(400 * math.log(1000), rel=1e-12)


def test_the_ratio_is_the_average_of_the_evidence_over_the_patterns():
    """Evidence e_p multiplies the weight of place p when it is 1. The ratio
    is the sum over patterns of (chance of the pattern without the
    evidence) * (product of e_p over its places that are 1)."""
    rng = random.Random(12)
    network = _grid(2, 4)
    places = list(network)
    prior = {p: (Fraction(1, 5), Fraction(4, 5)) for p in places}
    evidence = {p: Fraction(rng.randint(0, 9), rng.randint(1, 4)) for p in places}
    total, _ = _listing(network, (3, 1), prior)
    average = Fraction(0)
    for values in itertools.product((0, 1), repeat=len(places)):
        value = dict(zip(places, values))
        w = Fraction(1)
        for u, v in _pairs_of(network):
            w *= 3 if value[u] == value[v] else 1
        e = Fraction(1)
        for p in places:
            w *= prior[p][0] if value[p] else prior[p][1]
            if value[p]:
                e *= evidence[p]
        average += w / total * e
    read = {p: (prior[p][0] * evidence[p], prior[p][1]) for p in places}
    assert pair_network_short_side_total_ratio(network, (3, 1), read, prior) == average


# ---------------------------------------------------------------------------
# 13. The work
# ---------------------------------------------------------------------------

def test_one_pass_forward_and_one_back(monkeypatch):
    """The forward pass is the existing sum, called once, and the tables it
    keeps are far fewer than the places."""
    calls = []
    forward = pn._short_side_sum

    def counted(*args, **kwargs):
        out = forward(*args, **kwargs)
        calls.append(kwargs.get("keep"))
        return out

    monkeypatch.setattr(pn, "_short_side_sum", counted)
    network = _grid(4, 60)
    pair_network_short_side_place_chances(network, (2, 1), {(0, 0): (3, 1)})
    assert len(calls) == 1
    assert len(calls[0]) <= 2 * 240 / 4


# ---------------------------------------------------------------------------
# 14. Nothing, one place, held places
# ---------------------------------------------------------------------------

def test_the_empty_network_one_place_and_held_places():
    assert pair_network_short_side_place_chances({}, (2, 1)) == {}
    assert pair_network_short_side_place_chances([], (2, 1)) == {}
    assert pair_network_short_side_place_chances({"a": []}, {}, {"a": (3, 4)}) == {
        "a": Fraction(3, 7)}
    assert pair_network_short_side_total_ratio({}, (2, 1), None, None) == 1
    held = {(0, 0): (1, 0), (1, 1): (0, 1)}
    got = pair_network_short_side_place_chances(_grid(2, 3), (2, 1), held)
    assert got[(0, 0)] == 1 and got[(1, 1)] == 0
    assert got == _listed_chances(_grid(2, 3), (2, 1), held)


def test_the_calls_are_exported():
    for name in ("pair_network_short_side_place_chances",
                 "pair_network_short_side_total_ratio"):
        assert name in holant_tools.__all__ and name in pn.__all__
