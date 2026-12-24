# Example 18 — Fast planar Pfaffian (v0.4.0a15)

This example demonstrates `fast_planar_pfaffian_sparse` — the Klein/nested-dissection sparse Pfaffian implemented in v0.4.0a13–a15. For planar Kasteleyn matrices it gives **20-30× speedup** over the v0.1.x Parlett-Reid baseline on grids where exact float64 arithmetic is sufficient.

## The headline workflow

```python
from holant_tools import (
    kasteleyn_orient,
    fast_planar_pfaffian_sparse,
    perfect_matching_count_brute_force,
)

# Build any planar graph + rotation system, get the Kasteleyn matrix
verts = [(i, j) for i in range(10) for j in range(10)]
edges = [...]   # planar edges
rot = {...}     # planar rotation system

K = kasteleyn_orient(verts, edges, rot)

# Fast: scipy.sparse + Schur complement recursion + integer rounding
pm_count = fast_planar_pfaffian_sparse(K, verts, edges)
print(pm_count)   # 258,584,046,368 for 10x10 grid
```

## Concrete benchmark — 10×10 planar dimer count

For a 10×10 planar grid (n = 100 vertices, 180 edges):

| Method | Time | Output |
|---|---|---|
| Brute-force (backtracking) | many seconds (PMs > 10^11) | exact |
| Parlett-Reid (v0.1.x, sympy exact) | ~0.35 s | 258,584,046,368 |
| Klein sparse (v0.4.0a15, float64 + round) | ~0.02 s | 258,584,046,368 |

**Klein gives ~22× speedup with exact integer output**, since the dimer count (≈ 2.6×10^11) fits comfortably in float64's 2^53 precision range.

## Scaling beyond exact float64

For grids where the dimer count exceeds 2^53 ≈ 9×10^15 (about 12×12 grids and above), float64 rounding becomes unreliable — the *order of magnitude* of the dimer count is correct, but the exact integer is wrong:

| Grid | Dimer count | float64 OK? | Klein time |
|---|---|---|---|
| 8×8 | 12,988,816 (10^7) | yes ✓ | 0.005s |
| 10×10 | 2.6×10^11 | yes ✓ | 0.02s |
| 12×12 | 5.3×10^16 | no — past 2^53; the rounded result is not the exact count | 0.03s |
| 16×16 | ≈ 10^30 | no — order-of-magnitude only | 0.09s |
| 24×24 | ≈ 10^70 | no — order-of-magnitude only | 0.5s |

For exact arithmetic at larger sizes, use `exact_planar_pfaffian` (v0.4.0a16), which gives the exact integer at any size by modular arithmetic; the script prints it beside the float64 result, and `holant_planar` calls it by itself for whole-number matrices of 16 vertices or more.

## Run it

```bash
python fast_pfaffian_benchmark.py
```

The script builds the grids, runs the three routines and prints the two tables above with the times of your machine. It needs SciPy (`pip install scipy`), which `fast_planar_pfaffian_sparse` uses and the rest of the library does not. One run:

```
10 by 10 planar grid (100 vertices, 180 edges)
  method                                              time  output
  pfaffian (exact rationals)                        1.145s  258,584,046,368
  fast_planar_pfaffian_sparse (float64 + round)     0.035s  258,584,046,368
  exact_planar_pfaffian (modular + CRT)             0.042s  258,584,046,368
  the float64 routine was 32 times as fast as the baseline here

Scaling: is the float64 result the exact count?
  grid    exact count                        float64 right?   float64 time  exact time
  8x8     12,988,816                         yes                    0.019s      0.016s
  10x10   258,584,046,368                    yes                    0.024s      0.038s
  12x12   53,060,477,521,960,000             no                     0.090s      0.089s
  16x16   about 10^30                        no                     0.232s      0.336s
  24x24   about 10^69                        no                     1.193s      2.096s

The float64 routine is exact while the count fits in 53 binary places
(about 9 x 10^15). Beyond that use exact_planar_pfaffian, which holant_planar
calls by itself for whole-number matrices of 16 vertices or more.
```

The counts are the same on every machine. The times are not; they vary from machine to machine and from run to run, and the tables above give the figures this page was first written with. The last column is the point of the second table: at 12×12 the count has passed 2^53 and the float64 result is no longer the exact integer.

## Why this matters for real-world use

- **Statistical mechanics**: dimer counts on real-sized lattices (10×10 to 30×30 finite-size effects) are tractable in seconds.
- **PCB / IC yield analysis**: planar layout graphs with hundreds of vertices are now tractable for exact perfect-matching counts under defect models.
- **Chemistry**: Kekulé structure counts for polycyclic aromatic hydrocarbons (benzene, naphthalene, coronene-class molecules) are exact for graphs up to ~100 atoms.

## Honest scope

- **Best fit**: planar (genus 0) graphs of n = 50–200 vertices where the dimer count is ≤ 10^15.
- **Out of scope for the float64 routine**: the exact integer for dimer counts past 2^53 (about 10^16). `exact_planar_pfaffian` gives it; an exact routine with the sparse routine's asymptotic speed (an exact sparse skew LDLT inside the same recursive structure) is not built.
- **Not for**: continuous optimization, time-domain simulation, or general non-planar dense matrices.

## See also

- `examples/15-toroidal-dimer-counting/` — uses the v0.4.0a3 genus-g pipeline (genus-1 torus, genus-2 Petersen). Combine with v0.4.0a15 sparse Pfaffian for scale: 2^(2g) sparse Pfaffian computations.
- `docs/insights-and-techniques.md` §§2.5–2.8 — the genus-g Kasteleyn foundations.
- `docs/holant-tools-theory.md` v0.4 line ships — the Klein Session 1/2/3 release sequence.
