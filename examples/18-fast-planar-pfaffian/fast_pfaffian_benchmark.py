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
pm_count = abs(fast_planar_pfaffian_sparse(K, verts, edges))
print(pm_count)   # 258,584,046,368 for 10x10 grid
```

## Concrete benchmark — 10×10 toroidal dimer count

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
| 12×12 | 5.3×10^16 | borderline | 0.03s |
| 16×16 | ≈ 10^30 | no — order-of-magnitude only | 0.09s |
| 24×24 | ≈ 10^70 | no — order-of-magnitude only | 0.5s |

For exact arithmetic at larger sizes, use the slower `fast_planar_pfaffian_recursive` (sympy exact, same algorithmic structure, but no asymptotic speedup yet). A future hand-rolled exact sparse skew LDLT is on the roadmap for true exact + fast at scale.

## Why this matters for real-world use

- **Statistical mechanics**: dimer counts on real-sized lattices (10×10 to 30×30 finite-size effects) are tractable in seconds.
- **PCB / IC yield analysis**: planar layout graphs with hundreds of vertices are now tractable for exact perfect-matching counts under defect models.
- **Chemistry**: Kekulé structure counts for polycyclic aromatic hydrocarbons (benzene, naphthalene, coronene-class molecules) are exact for graphs up to ~100 atoms.

## Honest scope

- **Best fit**: planar (genus 0) graphs of n = 50–200 vertices where the dimer count is ≤ 10^15.
- **Out of scope** (today): exact arithmetic for very large dimer counts (10^16+). The recursive algorithmic structure is in place; only the inner linear-algebra primitive needs swapping to exact sparse skew LDLT.
- **Not for**: continuous optimization, time-domain simulation, or general non-planar dense matrices.

## See also

- `examples/15-toroidal-dimer-counting/` — uses the v0.4.0a3 genus-g pipeline (genus-1 torus, genus-2 Petersen). Combine with v0.4.0a15 sparse Pfaffian for scale: 2^(2g) sparse Pfaffian computations.
- `docs/insights-and-techniques.md` §§2.5–2.8 — the genus-g Kasteleyn foundations.
- `docs/holant-tools-theory.md` v0.4 line ships — the Klein Session 1/2/3 release sequence.
