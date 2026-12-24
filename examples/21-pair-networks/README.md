# Example 21 — Networks of two-valued places joined in pairs

This example shows the three calls for a network of two-valued places joined in pairs: `pair_network_route`, `pair_network_total` (with and without weights on single places) and `pair_network_sum_distribution`.

## Problem

A map of sites. Each site is either up (0) or down (1). Neighbouring sites tend to go down together: a pair of neighbours weighs 2 when the two are alike and 1 when they differ. Sites on the edge of the map also have odds of their own, 1 to 4 that the site is down. The weight of a pattern is the product of its pair weights and site weights, and its probability is its weight over the total of all patterns.

This is an Ising-type model. A map of `n` sites has `2^n` patterns.

**Question:** On a 3 by 5 map, what is the total weight of all patterns, and what is the probability that six or more of the twelve edge sites are down at once?

**Answer:** The total is 162217322237952/244140625, and the probability is 43666981/39603838437, about 0.0011. Both are exact and come from Pfaffians; no pattern is listed.

## Run

```bash
python pair_network_example.py
```

```
A 3 by 5 map: 15 sites, 12 on the edge, 3 inside.

1. The route, with odds on the edge sites only
   verdict: one evaluation
   Pfaffians needed: 1
   The route, with odds on every site
   verdict: at a cost
   sites off the outer face: 3
   handles: 2, Pfaffians needed: 16
   a sum along the short side would be cheaper: True

2. The total with no odds on any site
   274397058

3. The total with odds on the edge sites
   162217322237952/244140625

4. How many edge sites are down
   number   probability (exact)                 (decimal)
      0     21072183296/39603838437            0.532074
      1     11681136640/39603838437            0.294950
      2     4651024384/39603838437             0.117439
      3     520011776/13201279479              0.039391
      4     466664960/39603838437              0.011783
      5     129126848/39603838437              0.003260
      6     33309410/39603838437               0.000841
      7     8070428/39603838437                0.000204
      8     1822910/39603838437                0.000046
      9     126956/13201279479                 0.000010
     10     70969/39603838437                  0.000002
     11     11140/39603838437                  0.000000
     12     1256/39603838437                   0.000000
   six or more down: 43666981/39603838437 = 0.001103

Every figure above equals a listing of all 32,768 patterns.

A 10 by 10 map, no odds: 2^100 patterns
   total = 219575651867954084797716373558535205580874668727241655646522082
   (63 digits, from one Pfaffian)
```

The script ends with the time the last total took on your machine.

## Steps

```python
from fractions import Fraction
from holant_tools import (
    pair_network_route, pair_network_total, pair_network_sum_distribution,
)

rotation = {...}      # each site -> its neighbours in anticlockwise order
edge = [...]          # the sites on the edge of the map
odds = {s: (Fraction(1, 5), Fraction(4, 5)) for s in edge}    # (when down, when up)

# 1. Ask which route applies before evaluating anything.
route = pair_network_route(rotation, weighted_places=edge)
route.matching_route                 # "one evaluation"

# 2. The total with no odds: each pair weighs 2 when alike, 1 when not.
pair_network_total(rotation, (2, 1))                           # 274397058

# 3. The total with odds on the edge sites.
total = pair_network_total(rotation, (2, 1), place_weights=odds)

# 4. The weight of each number of edge sites down.
weights = pair_network_sum_distribution(
    rotation, (2, 1), amounts={s: 1 for s in edge}, place_weights=odds)
probability = {k: w / total for k, w in weights.items()}
```

## Method

Each site becomes a small cluster of points and each pair a line between two clusters, so that the perfect matchings of the new network correspond one for one with the terms of the total (Kasteleyn, Fisher). The total is then one Pfaffian, evaluated exactly. The odds on the edge sites are carried by one further site put outside the map and joined to each of them. The distribution is had by marking each edge site with a power of a variable, evaluating at the whole numbers 0 to 12, and rebuilding the coefficients by exact interpolation.

## Limits

- **Odds on sites inside the map.** Step 1 shows it: with odds on all 15 sites the three inside sites lie off the outer face, and the matching route would need 2 handles and 16 Pfaffians. `pair_network_total` refuses that network with a `ValueError` that gives the count. The library does not build the network on a surface for you. [Example 24](../24-sum-along-the-short-side/) totals this map with odds on every site by the sum along the short side.
- **Narrow maps.** For this 3 by 5 map a sum along the short side would be cheaper, and it takes odds on every site. `route.short_side_cheaper` says so, and `pair_network_short_side_total` gives that sum. The matching route earns its keep on a map too wide to sum across, such as the 10 by 10 map at the end.
- **Negative weights** are refused.

See [`docs/programmers-guide.md`](../../docs/programmers-guide.md) §3.12 and [`ROADMAP.md`](../../ROADMAP.md).
