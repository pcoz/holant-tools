# Example 23 — A surface with handles, one matrix at a time

This example shows `iter_kasteleyn_orient_genus_g`, which gives `holant_genus_g` the matrices of a surface one at a time, with `weights=` on a surface and `dual_cocycles`.

## Problem

A board whose left edge is joined to its right and whose top is joined to its bottom cannot be drawn flat. It lies on a torus, a surface with one handle. On a surface with *g* handles one Pfaffian no longer gives the number of tilings by dominoes. The number is a signed sum of 4^g Pfaffians, one for each *spin structure* of the surface (Galluccio and Loebl).

`kasteleyn_orient_genus_g` returns all 4^g matrices together. `iter_kasteleyn_orient_genus_g` yields them one at a time, so that a caller who evaluates each matrix and lets it go holds one matrix at a time. That matters as the number of handles grows: two handles are 16 matrices and four are 256.

**Question:** How many tilings by dominoes has a 4 by 4 board joined round, and what is the weighted total when a flat domino weighs 3/2?

**Answer:** There are 272 tilings, and the weighted total is 29857/16. Both come from four Pfaffians taken one at a time, and both equal a listing of every tiling.

## Run

```bash
python surfaces_one_matrix_at_a_time.py
```

```
1. A 4 by 4 board joined round
   16 squares, 32 pairs of neighbours, handles: 1
   matrices needed: 4^1 = 4

2. The number of tilings
   every matrix held at once:  272
   one matrix at a time:       272
   listing every tiling:       272

3. What the iterator yields
   spin structure (0, 0): a 16 by 16 matrix
   spin structure (1, 0): a 16 by 16 matrix
   spin structure (0, 1): a 16 by 16 matrix
   spin structure (1, 1): a 16 by 16 matrix

4. The weighted total, a flat domino weighing 3/2
   one matrix at a time:  29857/16
   listing every tiling:  29857/16

5. The two ways round the handle
   cycle 0: 4 lines long; its dual cocycle marks 4 of 32 lines
   cycle 1: 4 lines long; its dual cocycle marks 4 of 32 lines

6. A board of 8 by 8 joined round: 311853312 tilings (time on your machine)
6. A board of 12 by 12 joined round: 4161957566985310208 tilings (time on your machine)
```

## Steps

```python
from holant_tools import (
    genus_from_rotation_system, iter_kasteleyn_orient_genus_g, holant_genus_g,
    symplectic_basis, dual_cocycles,
)

# 1. The number of handles is read from the drawing.
g = genus_from_rotation_system(rotation).genus                      # 1

# 2. The count, holding one matrix at a time.
count = holant_genus_g(
    iter_kasteleyn_orient_genus_g(squares, lines, rotation, g), g)  # 272

# 3. The same with weights.
total = holant_genus_g(
    iter_kasteleyn_orient_genus_g(squares, lines, rotation, g, weights=weights), g)

# 4. The cycles round the handles and the cocycles dual to them.
basis = symplectic_basis(rotation)
cocycles = dual_cocycles(basis.cycles, rotation)    # one {line: 0 or 1} for each cycle
```

## Method

The library reads the faces of the drawing from the rotation system and takes the number of handles from Euler's formula. It finds 2g cycles that go round the handles, paired so that each crosses its partner once (`symplectic_basis`). For each cycle it finds a set of lines of which the partner cycle uses an odd number and every other cycle of the basis an even number (`dual_cocycles`, all 2g from one elimination). A spin structure chooses some of those sets, and turning the direction of the lines in the chosen sets gives its matrix. The signed sum of the 4^g Pfaffians is the count.

Most callers need only steps 1 and 2. Step 4 is shown for those who build their own orientations.

## Limits

- **The number of Pfaffians is 4^g.** The iterator bounds the memory held and leaves the number of evaluations as it is. Eight handles are 65,536 evaluations.
- **The work shared by all the matrices is done before the first is yielded**: the base orientation, the cycles, the cocycles and the alignment of the labels.
- **The `genus` passed must be the drawing's.** A wrong value raises `ValueError`.
- **One piece.** On a surface with handles a network in several pieces is refused.

See [`docs/programmers-guide.md`](../../docs/programmers-guide.md) §3.7 and [Example 15](../15-toroidal-dimer-counting/) for the same count with every matrix held at once.
