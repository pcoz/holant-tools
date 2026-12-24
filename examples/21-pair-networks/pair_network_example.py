"""Exact totals for a network of two-valued places joined in pairs.

A map of sites. Each site is either up (0) or down (1). Neighbouring sites
tend to go down together: a pair of neighbours weighs 2 when the two are
alike and 1 when they differ. Sites on the edge of the map also have odds
of their own. The weight of a pattern is the product of its pair weights
and site weights, and its probability is its weight over the total.

The script asks four things of a 3 by 5 map, checks each against a listing
of all 32,768 patterns, and then totals a 10 by 10 map, which has 2^100
patterns and cannot be listed.

Run:  python pair_network_example.py
"""

import itertools
import time
from fractions import Fraction

from holant_tools import (
    pair_network_route,
    pair_network_sum_distribution,
    pair_network_total,
)


def grid_map(rows, cols):
    """The drawing of a rows by cols map: each site's neighbours in
    anticlockwise order (east, north, west, south; rows run down the page)."""
    rotation = {}
    for r in range(rows):
        for c in range(cols):
            around = [(r, c + 1), (r - 1, c), (r, c - 1), (r + 1, c)]
            rotation[(r, c)] = [
                (i, j) for i, j in around if 0 <= i < rows and 0 <= j < cols
            ]
    return rotation


def listing(rotation, pair, site_weights, amounts):
    """{sum: weight} over every pattern, one by one. The check."""
    sites = list(rotation)
    pairs = [(u, v) for u in sites for v in rotation[u] if u < v]
    out = {}
    for values in itertools.product((0, 1), repeat=len(sites)):
        down = dict(zip(sites, values))
        weight = Fraction(1)
        for u, v in pairs:
            weight *= pair[0] if down[u] == down[v] else pair[1]
        total = 0
        for s in sites:
            if s in site_weights:
                weight *= site_weights[s][0] if down[s] else site_weights[s][1]
            if down[s]:
                total += amounts.get(s, 0)
        out[total] = out.get(total, 0) + weight
    return out


def main():
    rows, cols = 3, 5
    rotation = grid_map(rows, cols)
    edge = [s for s in rotation if s[0] in (0, rows - 1) or s[1] in (0, cols - 1)]
    inside = [s for s in rotation if s not in edge]
    pair = (2, 1)                                   # alike, different
    # Each edge site is down with odds 1 to 4 on its own account.
    odds = {s: (Fraction(1, 5), Fraction(4, 5)) for s in edge}

    print(f"A {rows} by {cols} map: {len(rotation)} sites, {len(edge)} on the edge, "
          f"{len(inside)} inside.")
    print()

    # 1. Which route applies?
    print("1. The route, with odds on the edge sites only")
    route = pair_network_route(rotation, weighted_places=edge)
    print(f"   verdict: {route.matching_route}")
    print(f"   Pfaffians needed: {route.evaluations}")
    print("   The route, with odds on every site")
    everywhere = pair_network_route(rotation, weighted_places=list(rotation))
    print(f"   verdict: {everywhere.matching_route}")
    print(f"   sites off the outer face: {everywhere.off_outer_face}")
    print(f"   handles: {everywhere.handles}, Pfaffians needed: {everywhere.evaluations}")
    print(f"   a sum along the short side would be cheaper: {everywhere.short_side_cheaper}")
    print()

    # 2. The total of the dependence alone.
    plain = pair_network_total(rotation, pair)
    print("2. The total with no odds on any site")
    print(f"   {plain}")
    assert plain == sum(listing(rotation, pair, {}, {}).values())
    print()

    # 3. The total with odds on the edge sites.
    total = pair_network_total(rotation, pair, place_weights=odds)
    print("3. The total with odds on the edge sites")
    print(f"   {total}")
    assert total == sum(listing(rotation, pair, odds, {}).values())
    print()

    # 4. The distribution of the number of edge sites that are down.
    weights = pair_network_sum_distribution(
        rotation, pair, amounts={s: 1 for s in edge}, place_weights=odds)
    assert weights == listing(rotation, pair, odds, {s: 1 for s in edge})
    assert sum(weights.values()) == total
    print("4. How many edge sites are down")
    print("   number   probability (exact)                 (decimal)")
    for k, w in weights.items():
        p = w / total
        print(f"   {k:>4}     {str(p):<34} {float(p):.6f}")
    at_least_six = sum(w for k, w in weights.items() if k >= 6) / total
    print(f"   six or more down: {at_least_six} = {float(at_least_six):.6f}")
    print()
    print("Every figure above equals a listing of all 32,768 patterns.")
    print()

    # A map too large to list.
    big = grid_map(10, 10)
    t0 = time.perf_counter()
    z = pair_network_total(big, pair)
    seconds = time.perf_counter() - t0
    print("A 10 by 10 map, no odds: 2^100 patterns")
    print(f"   total = {z}")
    print(f"   ({len(str(z.numerator))} digits, from one Pfaffian)")
    return seconds


if __name__ == "__main__":
    elapsed = main()
    print(f"   [{elapsed:.1f} s for the 10 by 10 total on this machine]")
