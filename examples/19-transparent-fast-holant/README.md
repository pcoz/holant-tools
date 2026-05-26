# Example 19 — Transparent fast Holant evaluation (v0.4.0a17)

## Speed + exact-integer precision, transparently

This example shows the end-to-end result of the Klein arc (Sessions 1-4, v0.4.0a13–a17): existing user code calling `holant_planar(K)` or `holant_genus_g(matrices, g)` on integer Kasteleyn matrices now runs **7-19× faster while preserving exact integer arithmetic** — no precision loss, no approximation, mathematically identical output.

Two properties combined:

- **Speed**: 7-19× faster than the v0.4.0a12 sympy Parlett-Reid baseline on planar grids from 8×8 through 14×14. Bigger grids (16×16+) go from intractable for sympy to sub-second.
- **Precision**: the auto-router dispatches to `exact_planar_pfaffian` (modular arithmetic + Chinese Remainder Theorem), not floating-point. Output is the exact Python integer, byte-for-byte identical to what sympy Parlett-Reid would produce (verified via `assert fast == slow`). No precision wall.

The change is transparent — no new function to learn. The existing top-level API does the right thing automatically.

## Before vs after

Same user code, two different library versions:

```python
from holant_tools import kasteleyn_orient, holant_planar

verts = [(i, j) for i in range(14) for j in range(14)]
edges = [...]      # 14x14 planar grid edges
rot = {...}        # CCW rotation system

K = kasteleyn_orient(verts, edges, rot)
pm_count = abs(int(holant_planar(K)))
```

| Library version | Runtime | Output |
|---|---|---|
| `holant-tools < v0.4.0a17` | ~1.9 s (sympy Parlett-Reid) | 112,202,208,776,036,178,000,000 (exact) |
| `holant-tools >= v0.4.0a17` | ~0.13 s (auto fast path) | 112,202,208,776,036,178,000,000 (exact, same answer) |

Same exact integer answer, **15× faster**. No code changes.

## How the auto-routing decides

`holant_planar(K, fast=True)` (the default) dispatches to the fast path when:

- The matrix has integer-valued entries (Kasteleyn ±1 matrices qualify).
- The matrix dimension is ≥ 16.
- The semiring is `StandardSemiring` (the default; tropical is unaffected).

Otherwise it falls back to the existing sympy `pfaffian()` path. Symbolic matrices, small matrices, and tropical-semiring calls all keep their original behavior.

For verification or for forcing the original path, pass `fast=False`:

```python
pm_count_via_sympy = holant_planar(K, fast=False)
pm_count_via_fast = holant_planar(K, fast=True)
assert pm_count_via_sympy == pm_count_via_fast  # always equal for integer K
```

## Same story for genus-g

`holant_genus_g(matrices, g, fast=True)` (default) does the same auto-routing. Each of the 2^(2g) spin-structure-twisted Pfaffians is computed via the fast path when all the matrices qualify.

For a 4×4 torus (g=1), the four Pfaffians take **2.6× less time** in aggregate.

## Worked computation — a 14×14 planar grid

```python
from holant_tools import kasteleyn_orient, holant_planar
import time

n = 14
verts = [(i, j) for i in range(n) for j in range(n)]
edges = []
for i in range(n):
    for j in range(n):
        if j < n - 1: edges.append(((i, j), (i, j + 1)))
        if i < n - 1: edges.append(((i, j), (i + 1, j)))

rot = {}
for i in range(n):
    for j in range(n):
        neighbours = []
        if j < n - 1: neighbours.append((i, j + 1))
        if i < n - 1: neighbours.append((i + 1, j))
        if j > 0: neighbours.append((i, j - 1))
        if i > 0: neighbours.append((i - 1, j))
        rot[(i, j)] = neighbours

K = kasteleyn_orient(verts, edges, rot)

t0 = time.perf_counter()
pm_count = abs(int(holant_planar(K)))
elapsed = time.perf_counter() - t0

print(f'14x14 planar grid:')
print(f'  Perfect matchings: {pm_count:,}')
print(f'  Time: {elapsed:.3f} s')
```

Expected output:
```
14x14 planar grid:
  Perfect matchings: 112,202,208,776,036,178,000,000
  Time: ~0.13 s
```

That count is `≈ 1.12 × 10^23` — well beyond float64 precision (which would lose accuracy above ~10^15). The fast path uses modular arithmetic + Chinese Remainder Theorem under the hood (`exact_planar_pfaffian`), so the answer is exact.

## When the fast path doesn't apply

The fast path needs integer entries; for matrices with symbolic or non-integer entries (e.g., weighted Kasteleyn matrices with rational weights), `holant_planar` falls back to sympy `pfaffian()` automatically.

```python
from sympy import Matrix, Symbol
# A symbolic 4x4 skew matrix
a, b, c = Symbol('a'), Symbol('b'), Symbol('c')
M_symbolic = Matrix([
    [0, a, 0, 0],
    [-a, 0, b, 0],
    [0, -b, 0, c],
    [0, 0, -c, 0],
])
holant_planar(M_symbolic)  # -> a*c (sympy expression, original behavior)
```

## Honest scope

- **Threshold**: matrices smaller than 16×16 don't use the fast path (sympy is comparable or faster at that size due to setup overhead).
- **Integer detection**: the auto-router scans the matrix for integer entries. For a 100×100 matrix that's 10,000 checks — fast, but not free. If you're calling `holant_planar` in a hot loop on the same matrix, cache the result.
- **Same exact answer**: this is a *speedup*, not an approximation. Output is mathematically identical to what `fast=False` would produce.

## See also

- `examples/15-toroidal-dimer-counting/` — the genus-g machinery (v0.4.0a3) the fast path accelerates.
- `examples/18-fast-planar-pfaffian/` — the underlying `fast_planar_pfaffian_sparse` and `exact_planar_pfaffian` primitives directly.
- `docs/holant-tools-theory.md` — the v0.4 line ships block, with the full Klein arc story.
