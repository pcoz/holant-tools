# Example 22 — Weighted matchings and one matching found

This example shows `find_perfect_matching` and the `weights=` and `positive=` arguments of `kasteleyn_orient`, on a network in one piece and in two, and shows the refusal of a drawing that is not flat.

## Problem

A board of 4 rows and 6 columns is to be covered by dominoes, each lying on two squares that share a side. A tiling is a *perfect matching* of the board's squares: every square is paired with exactly one neighbour.

Three things are asked of the board:

- **one tiling**, to show that the board can be covered at all;
- **the number of tilings**;
- **a weighted total**, in which a domino that lies flat weighs 3/2 and an upright one weighs 1, so that the weight of a tiling is the product of the weights of its dominoes.

**Question:** How many tilings has the board, what is the weighted total, and what is the chance that a tiling drawn in proportion to its weight has no flat domino?

**Answer:** There are 281 tilings. The weighted total is 18806761/4096. One tiling has no flat domino and it weighs 1, so the chance is 4096/18806761, about 0.0002. Each figure comes from one Pfaffian, and each equals a listing of all 281 tilings.

## Run

```bash
python weighted_matchings.py
```

```
A 4 by 6 board: 24 squares, 38 pairs of neighbours.

1. One tiling, from find_perfect_matching
   12 dominoes, the first three: [((0, 0), (0, 1)), ((0, 2), (0, 3)), ((0, 4), (0, 5))]
   a 3 by 3 board has 9 squares and no tiling: None

2. The number of tilings
   kasteleyn_orient + holant_planar: 281
   listing every tiling:             281

3. The weighted total, a flat domino weighing 3/2
   kasteleyn_orient(weights=...) + holant_planar: 18806761/4096
   listing every tiling:                          18806761/4096
   tilings with no flat domino: 1
   chance of drawing one: 4096/18806761 = 0.000218

4. positive=False
   the count up to sign: 281

5. A 2 by 3 board and a 4 by 4 board given together
   together: 108   apart: 3 x 36 = 108

6. A drawing that is not flat
   ValueError: kasteleyn_orient: the drawing is not flat: it needs 1 handle(s) (genus 1). 16 points, 32 lines, 16 faces. A Kasteleyn orientation of this kind is for a planar embedding only, and the Pfaffian of anything it returned would not be the count. For a drawing on a surface with handles use genus_from_rotation_system and kasteleyn_orient_genus_g.
   (Example 23 counts this one on its surface.)
```

## Steps

```python
from fractions import Fraction
from holant_tools import find_perfect_matching, kasteleyn_orient, holant_planar

squares = [...]       # the vertices
lines = [...]         # pairs of squares that share a side
rotation = {...}      # each square -> its neighbours in one turning sense

# 1. One tiling, or None where there is none.
partner = find_perfect_matching(squares, lines)        # square -> its partner

# 2. The number of tilings.
count = holant_planar(kasteleyn_orient(squares, lines, rotation))            # 281

# 3. The weighted total. A line the mapping does not name weighs 1.
weights = {line: Fraction(3, 2) for line in lines if lies_flat(line)}
total = holant_planar(kasteleyn_orient(squares, lines, rotation, weights=weights))

# 4. Without the search for a tiling: the size is right, the sign is not promised.
size = abs(holant_planar(kasteleyn_orient(squares, lines, rotation, positive=False)))
```

## Method

`kasteleyn_orient` gives each line a direction so that every tiling enters the Pfaffian of the resulting matrix with the same sign (Kasteleyn; Fisher, Temperley). The Pfaffian is then the number of tilings, or with weights the sum of the weights of the tilings. The library fixes that common sign as plus by finding one tiling with `find_perfect_matching` and reading its sign, so the result is the count itself and is the same on every run of Python.

`find_perfect_matching` uses Edmonds' blossom method. It serves any network, flat or not, and needs no other package.

## Limits

- **Flat drawings only.** Step 6 gives `kasteleyn_orient` a board whose edges are joined round. That drawing needs one handle, and the call raises `ValueError` and names the genus. [Example 23](../23-surfaces-one-matrix-at-a-time/) counts it on its surface.
- **`positive=False`** saves the search for one tiling, which is a small part of the work. With weights of mixed sign the sign of the total is then lost.
- **Weights** may be whole numbers or fractions and are taken exactly. A float is taken as the exact value it stores, with a warning where that value is not whole.
- **The listing** used as a check here grows with the number of tilings. It is for small networks.

See [`docs/programmers-guide.md`](../../docs/programmers-guide.md) §3.7.
