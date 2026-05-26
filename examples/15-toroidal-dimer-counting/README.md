# Example 15 — Toroidal dimer counting (v0.4.0a3 + v0.4.0a5)

This example showcases the full **genus-g Kasteleyn / Galluccio–Loebl pipeline** on a classical statistical-mechanics problem: counting *dimers* (perfect matchings) on a 4×4 toroidal lattice.

## The problem

You have a 4×4 grid of cells. The grid is rolled up into a *torus* (the right edge connects to the left, the top edge connects to the bottom — periodic boundary conditions). How many ways are there to **tile the entire grid with 1×2 dominoes**, with each cell covered by exactly one domino?

This is the **dimer model** on a torus — a classical model in statistical mechanics (and an example of a perfect-matching counting problem on a non-planar graph).

**Answer:** 272.

## Why it's interesting

- On a *flat* (planar) lattice, the FKT theorem gives a polynomial-time count via a single Pfaffian.
- On a *torus*, FKT fails. The classical fix is **Galluccio–Loebl 1999**: count via a signed sum of `2^(2g) = 4` Pfaffians, where g=1 is the genus of the torus.
- Each Pfaffian corresponds to a different **spin structure** on the surface — a Z/2-valued choice for each of the 2g = 2 homology generators (the "horizontal loop" and the "vertical loop").
- The signs come from the **Arf invariant** of each spin structure.

This is genuinely "higher maths" applied to a concrete tiling problem. The same machinery extends to genus ≥ 2 (e.g., a "two-handled" lattice).

## What this example does

```python
from holant_tools import (
    genus_from_rotation_system,
    kasteleyn_orient_genus_g,
    holant_genus_g,
    perfect_matching_count_brute_force,
)

# Build the 4x4 toroidal grid as a rotation system
n = 4
rotation = {
    (i, j): [(i, (j + 1) % n), ((i + 1) % n, j),
             (i, (j - 1) % n), ((i - 1) % n, j)]
    for i in range(n) for j in range(n)
}

# 1. Extract the genus from the rotation system (Euler formula).
gres = genus_from_rotation_system(rotation)
print(f"genus = {gres.genus}  (V={gres.num_vertices}, "
      f"E={gres.num_edges}, F={gres.num_faces})")
# -> genus = 1  (V=16, E=32, F=16)

# 2. Build the 2^(2g) = 4 spin-structure-twisted Kasteleyn matrices.
vertices = list(rotation.keys())
edges = [...]  # extracted from rotation
matrices = kasteleyn_orient_genus_g(vertices, edges, rotation, gres.genus)

# 3. Galluccio-Loebl signed sum.
gl_count = holant_genus_g(matrices, gres.genus)
print(f"GL count = {abs(int(gl_count))}")
# -> GL count = 272

# Cross-check via brute force (only feasible for small graphs).
pm = perfect_matching_count_brute_force(vertices, edges)
print(f"brute-force PM count = {pm}")
# -> 272  (matches!)
```

## What's happening under the hood

1. **`genus_from_rotation_system`** — uses the Euler formula χ = V − E + F = 2 − 2g, where F is computed by tracing faces of the embedding from the rotation system.
2. **`homology_generators`** (internal) — finds 2g cycles in the 1-skeleton that span H₁(Σ_g; Z/2). For the 4×4 torus, this is the horizontal and vertical "wrap-around" loops.
3. **`dart_chain_intersection`** (v0.4.0a5, internal) — computes the intersection matrix of the homology generators in canonical symplectic form. *Important:* the older walks formula had a degree-3-vertex blindspot that v0.4.0a5 fixed; the 4×4 torus is degree-4 so it worked under both formulas, but more general graphs (Petersen, Heawood) need the dart-chain primitive.
4. **`poincare_dual_cocycle_general`** (internal) — solves a linear system over GF(2) to get the Poincaré-dual cocycle of each homology generator. These cocycles label edges with signs that implement the spin-structure twists.
5. **`base_kasteleyn_orientation_genus_g`** (internal) — builds a base Kasteleyn orientation via the dual-tree fixup algorithm.
6. **Spin-structure twisting** — for each spin structure θ ∈ (Z/2)², construct M_θ by negating edge signs according to the cocycle combination determined by θ.
7. **Galluccio–Loebl sum** — combine the four Pfaffians with Arf signs:
   ```
   PM(G) = (1/2^g) * Σ_θ Arf(θ) · Pf(M_θ)
   ```

## Why this matters beyond the toy problem

The Galluccio–Loebl formula extends naturally to **bounded-genus graphs**: any embedding on a surface of fixed genus g admits an exact polynomial-time perfect-matching count via 2^(2g) Pfaffians. The same machinery applies to:

- **Statistical mechanics on bounded-genus lattices** — Ising / Potts / 2D dimer models with non-trivial topology.
- **Quantum-circuit simulation** — matchgate circuits on bounded-genus interaction graphs.
- **Counting problems in graph theory** — perfect matchings, spanning trees, and related #P-complete quantities on surface-embedded graphs.

For the more difficult **genus-2 case** (a "double torus"), see the `petersen_genus_2.py` script in this directory — it runs the same pipeline on the Petersen graph's standard genus-2 embedding and confirms PM = 6.

## Verified on

- 4×4 torus, genus 1 → **272** perfect matchings (matches brute force) ✓
- Petersen graph on Σ₂, genus 2 → **6** perfect matchings (matches brute force) ✓
- 3×3 torus, genus 1 → 0 perfect matchings (V=9 odd, no perfect matching exists) ✓

## Scale demonstration: `toroidal_dimer_at_scale.py`

The companion script in this directory benchmarks the v0.4.0a17 Klein arc integration on larger tori. `holant_genus_g(matrices, g)` now auto-routes to the fast exact-integer Pfaffian path; the four spin-structure-twisted matrices are computed in aggregate:

| Torus | n | Slow (sympy) | Fast (auto) | Speedup | Dimer count |
|---|---|---|---|---|---|
| 4×4 | 16 | 0.016 s | 0.074 s | 0.2× (overhead dominates at small n) | 272 |
| 6×6 | 36 | 0.167 s | 0.030 s | **5.6×** | 90,176 |
| 8×8 | 64 | 0.754 s | 0.088 s | **8.6×** | 311,853,312 |

At 8×8 and beyond, the sympy path becomes painful while the auto-routed fast path stays sub-second with exact integer output (no precision loss, no rounding).

See `tests/test_genus_kasteleyn.py` for the full regression suite.

## References

- Kasteleyn 1963 (planar Pfaffian).
- Galluccio–Loebl 1999 (general bounded-genus extension).
- Cimasoni–Reshetikhin 2007 (spin-structure framework).
- `docs/insights-and-techniques.md` §§2.5–2.8 for the novel implementation techniques.
