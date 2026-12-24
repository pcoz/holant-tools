# Example 24 — The exact sum along the short side

This example shows `pair_network_short_side_total` and `pair_network_short_side_sum_distribution`: the exact total, and the exact distribution of a sum, of a network of two-valued places joined in pairs, for a narrow network with weights on every place.

## Problem

A map of sites. Each site is either up (0) or down (1). Neighbouring sites tend to go down together: a pair of neighbours weighs 2 when the two are alike and 1 when they differ. Every site has odds of its own, 1 to 4 that it is down, whether it lies on the edge of the map or inside it. The weight of a pattern is the product of its pair weights and site weights, and its probability is its weight over the total of all patterns.

This is the map of [example 21](../21-pair-networks/) with odds on every site. Example 21 shows that the matching route does not take it at one evaluation: three sites lie inside the map, and `pair_network_total` refuses.

**Question:** On a 3 by 5 map with odds on all fifteen sites, what is the total weight of all patterns, and what is the probability that five or more sites are down at once?

**Answer:** The total is 333132009652224/1220703125, and the probability is 654421151/169439702175, about 0.0039. Both are exact. They come from a table of at most 16 entries carried across the map, and both equal a listing of all 32,768 patterns.

## Run

```bash
python short_side_example.py
```

```
A 3 by 5 map: 15 sites, odds on every one of them.

1. The route
   matching route: at a cost, 16 Pfaffians
   pair_network_total: ValueError: pair network: the places with a weight or an amount of their own do not all lie on one face of the drawing.
   sum along the short side: carries 4 sites at once, visits 190 table entries
   cheaper by that count: True

2. The total with odds on every site
   333132009652224/1220703125

3. How many sites are down
   number   probability (decimal)
      0     0.540759
      1     0.295727
      2     0.113142
      3     0.036075
      4     0.010435
      5     0.002851
      6     0.000755
      7     0.000193
      8     0.000048
      9     0.000012
     10     0.000003
     11     0.000001
     12     0.000000
     13     0.000000
     14     0.000000
     15     0.000000
   five or more down: 654421151/169439702175
                    = 0.003862

Every figure above equals a listing of all 32,768 patterns.

4. Odds on the edge sites only, where the matching route also applies
   pair_network_total:            162217322237952/244140625
   pair_network_short_side_total: 162217322237952/244140625

5. The map joined round both ways, which has no flat drawing
   matching route: not flat
   total = 59698365864083456/1220703125
   (equal to a listing of all 32,768 patterns)

6. A 6 by 200 map, odds on every site: 2^1200 patterns
   matching route: at a cost, 4^198 Pfaffians
   sum along the short side: carries 7 sites at once
   total = a fraction of 1396 digits over 5^1200

7. Square maps, odds on every site
   side   sites carried   table entries visited
      8               9                   17182
     12              13                  567070
     16              17                15320862
   a 30 by 30 map:
   ValueError: pair network: the sum along the short side would carry 31 places at once in the best order the library found, and max_width is 20. The table would have 2^31 = 2147483648 entries at its largest, and the sum would visit 812226037534 entries in all. Pass max_width=31 to run it, or an order that carries fewer places.
```

The script ends with the times the 6 by 200 map and the three square maps took on your machine.

## Steps

```python
from fractions import Fraction
from holant_tools import (
    pair_network_route,
    pair_network_short_side_total,
    pair_network_short_side_sum_distribution,
)

rotation = {...}      # each site -> its neighbours; a list of pairs (u, v) also serves
odds = {s: (Fraction(1, 5), Fraction(4, 5)) for s in rotation}    # (when down, when up)

# 1. Ask what each route would cost.
route = pair_network_route(rotation, weighted_places=list(rotation))
route.matching_route                 # "at a cost"
route.short_side_width               # 4: the sites the sum carries at once

# 2. The total: each pair weighs 2 when alike, 1 when not; odds on every site.
total = pair_network_short_side_total(rotation, (2, 1), place_weights=odds)

# 3. The weight of each number of sites down.
weights = pair_network_short_side_sum_distribution(
    rotation, (2, 1), amounts={s: 1 for s in rotation}, place_weights=odds)
probability = {k: w / total for k, w in weights.items()}

# An order of your own, and a higher limit on the width, are keyword arguments.
by_columns = sorted(rotation, key=lambda s: (s[1], s[0]))
pair_network_short_side_total(rotation, (2, 1), odds, order=by_columns, max_width=24)
```

## Method

The sites are taken one at a time. A table holds one entry for each pattern of values of the sites carried: those already taken that still have a neighbour to come. Taking a site doubles the table for its two values, multiplies each entry by the site's odds and by the weight of each pair that joins it to a carried site, and adds together the entries that differ only in a site whose last neighbour has now been taken. When every site has been taken one entry is left, the total.

On the 3 by 5 map the library's order sweeps across the short side of the map, so the table never holds more than 4 sites, 16 entries. For the distribution the table has one more index, the number of sites down so far.

Weights are scaled to whole numbers, the table is kept in whole numbers of any size, and the scale is divided out at the end. The result is an exact fraction.

When no order is given the library tries the order of the network as written and up to five greedy orders in each connected piece, and follows the one that visits the fewest table entries. `pair_network_route` reports that order as `short_side_order` and its width as `short_side_width`.

## Limits

- **Wide networks.** The table has 2 to the power of the width entries, so the cost doubles with each site of width. Step 7 shows it: a square map of side 16 visits about 900 times the entries of one of side 8. The call refuses a width above `max_width`, which is 20 unless you raise it. On the laptop where the default was chosen, a 19 by 19 map with odds on every site (width 20) took 48 seconds and 340 MB, and a 20 by 20 map (width 21) took 148 seconds and 640 MB. A 30 by 30 map would need a table of two thousand million entries.
- **Wide flat networks belong to the matching route.** With no odds, or odds on the edge sites only, `pair_network_total` takes a wide flat map at the cost of one Pfaffian; example 21 totals a 10 by 10 map that way. A wide map with odds on many sites inside it is taken by neither call.
- **The order is not always the narrowest.** The library's choice is the best of the few orders it tries in each piece. For a network whose short side you know, pass `order=` along it.
- **Large amounts in small units.** The distribution's table grows with the number of values the sum can take. Use the coarsest unit that serves.
- **Signed weights are taken**, since the method is sums and products alone. The total may then be zero or negative. The matching route refuses them.

See [`docs/programmers-guide.md`](../../docs/programmers-guide.md) §3.12 and [`ROADMAP.md`](../../ROADMAP.md).
