"""The exact sum along the short side of a network of two-valued places
joined in pairs.

A map of sites. Each site is either up (0) or down (1). Neighbouring sites
tend to go down together: a pair of neighbours weighs 2 when the two are
alike and 1 when they differ. Every site, inside the map or on its edge,
has odds of its own: 1 to 4 that it is down.

With odds on every site the matching route of example 21 does not take
the map at one evaluation. The script totals it by the sum along the short
side, takes the distribution of how many sites are down, checks each
figure against a listing of all 32,768 patterns, and then shows a map that
cannot be drawn flat, a long narrow map, and the width at which the call
stops.

Run:  python short_side_example.py
"""

import itertools
import time
from fractions import Fraction

from holant_tools import (
    pair_network_route,
    pair_network_short_side_sum_distribution,
    pair_network_short_side_total,
    pair_network_total,
)


def grid_map(rows, cols, joined_round=False):
    """The drawing of a rows by cols map: each site's neighbours in
    anticlockwise order (east, north, west, south; rows run down the page).
    With `joined_round` the last column is joined to the first and the
    last row to the first."""
    rotation = {}
    for r in range(rows):
        for c in range(cols):
            around = [(r, c + 1), (r - 1, c), (r, c - 1), (r + 1, c)]
            if joined_round:
                rotation[(r, c)] = [(i % rows, j % cols) for i, j in around]
            else:
                rotation[(r, c)] = [
                    (i, j) for i, j in around if 0 <= i < rows and 0 <= j < cols
                ]
    return rotation


def listing(rotation, pair, site_weights):
    """{number of sites down: weight} over every pattern, one by one. The
    check."""
    sites = list(rotation)
    pairs = [(u, v) for u in sites for v in rotation[u] if u < v]
    out = {}
    for values in itertools.product((0, 1), repeat=len(sites)):
        down = dict(zip(sites, values))
        weight = Fraction(1)
        for u, v in pairs:
            weight *= pair[0] if down[u] == down[v] else pair[1]
        for s in sites:
            if s in site_weights:
                weight *= site_weights[s][0] if down[s] else site_weights[s][1]
        count = sum(values)
        out[count] = out.get(count, 0) + weight
    return out


def main():
    rows, cols = 3, 5
    rotation = grid_map(rows, cols)
    edge = [s for s in rotation if s[0] in (0, rows - 1) or s[1] in (0, cols - 1)]
    pair = (2, 1)                                   # alike, different
    # Every site is down with odds 1 to 4 on its own account.
    odds = {s: (Fraction(1, 5), Fraction(4, 5)) for s in rotation}

    print(f"A {rows} by {cols} map: {len(rotation)} sites, odds on every one of them.")
    print()

    # 1. Which route applies?
    route = pair_network_route(rotation, weighted_places=list(rotation))
    print("1. The route")
    print(f"   matching route: {route.matching_route}, {route.evaluations} Pfaffians")
    try:
        pair_network_total(rotation, pair, place_weights=odds)
    except ValueError as refusal:
        print(f"   pair_network_total: ValueError: {str(refusal).split('. ')[0]}.")
    print(f"   sum along the short side: carries {route.short_side_width} sites at once, "
          f"visits {route.short_side_states} table entries")
    print(f"   cheaper by that count: {route.short_side_cheaper}")
    print()

    # 2. The total, with odds on every site.
    total = pair_network_short_side_total(rotation, pair, place_weights=odds)
    listed = listing(rotation, pair, odds)
    assert total == sum(listed.values())
    print("2. The total with odds on every site")
    print(f"   {total}")
    print()

    # 3. The distribution of the number of sites that are down.
    weights = pair_network_short_side_sum_distribution(
        rotation, pair, amounts={s: 1 for s in rotation}, place_weights=odds)
    assert weights == listed
    assert sum(weights.values()) == total
    print("3. How many sites are down")
    print("   number   probability (decimal)")
    for k, w in weights.items():
        print(f"   {k:>4}     {float(w / total):.6f}")
    at_least_five = sum(w for k, w in weights.items() if k >= 5) / total
    print(f"   five or more down: {at_least_five}")
    print(f"                    = {float(at_least_five):.6f}")
    print()
    print("Every figure above equals a listing of all 32,768 patterns.")
    print()

    # 4. Where both routes apply they agree.
    edge_odds = {s: odds[s] for s in edge}
    by_matching = pair_network_total(rotation, pair, place_weights=edge_odds)
    by_short_side = pair_network_short_side_total(rotation, pair, place_weights=edge_odds)
    assert by_matching == by_short_side
    print("4. Odds on the edge sites only, where the matching route also applies")
    print(f"   pair_network_total:            {by_matching}")
    print(f"   pair_network_short_side_total: {by_short_side}")
    print()

    # 5. A map that cannot be drawn flat: the same map joined round.
    round_map = grid_map(rows, cols, joined_round=True)
    round_odds = {s: odds[s] for s in round_map}
    print("5. The map joined round both ways, which has no flat drawing")
    print(f"   matching route: {pair_network_route(round_map).matching_route}")
    joined = pair_network_short_side_total(round_map, pair, place_weights=round_odds)
    assert joined == sum(listing(round_map, pair, round_odds).values())
    print(f"   total = {joined}")
    print("   (equal to a listing of all 32,768 patterns)")
    print()

    # 6. A long narrow map, far too large to list.
    long_map = grid_map(6, 200)
    long_odds = {s: (Fraction(1, 5), Fraction(4, 5)) for s in long_map}
    long_route = pair_network_route(long_map, weighted_places=list(long_map))
    t0 = time.perf_counter()
    z = pair_network_short_side_total(long_map, pair, place_weights=long_odds)
    seconds = time.perf_counter() - t0
    print("6. A 6 by 200 map, odds on every site: 2^1200 patterns")
    print(f"   matching route: {long_route.matching_route}, "
          f"4^{long_route.handles} Pfaffians")
    print(f"   sum along the short side: carries {long_route.short_side_width} sites at once")
    print(f"   total = a fraction of {len(str(z.numerator))} digits over 5^1200")
    assert z.denominator == 5 ** 1200
    print()

    # 7. Where it stops: the cost doubles with each site of width.
    print("7. Square maps, odds on every site")
    print("   side   sites carried   table entries visited")
    timings = []
    for side in (8, 12, 16):
        square = grid_map(side, side)
        square_odds = {s: (Fraction(1, 5), Fraction(4, 5)) for s in square}
        square_route = pair_network_route(square)
        t0 = time.perf_counter()
        pair_network_short_side_total(square, pair, place_weights=square_odds)
        timings.append((side, time.perf_counter() - t0))
        print(f"   {side:>4}   {square_route.short_side_width:>13}   "
              f"{square_route.short_side_states:>21}")
    wide = grid_map(30, 30)
    try:
        pair_network_short_side_total(wide, pair)
    except ValueError as refusal:
        print("   a 30 by 30 map:")
        print(f"   ValueError: {refusal}")
    return seconds, timings


if __name__ == "__main__":
    elapsed, square_timings = main()
    print()
    print(f"   [{elapsed:.1f} s for the 6 by 200 total on this machine; the square maps of side "
          + ", ".join(str(side) for side, _ in square_timings) + " took "
          + ", ".join(f"{t:.1f}" for _, t in square_timings) + " s]")
