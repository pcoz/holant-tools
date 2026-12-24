"""Example 18: the float64 sparse Pfaffian against the exact routines.

Counts the perfect matchings (dimer coverings) of n by n planar grids three
ways and prints what the README shows:

  - `pfaffian`                      exact rationals (sympy), the baseline;
  - `fast_planar_pfaffian_sparse`   float64, separator + sparse LU, rounded;
  - `exact_planar_pfaffian`         exact integers, modular + CRT.

The float64 routine is right while the count fits in 53 binary places. The
last column says whether it was right, by comparing with the exact count.

Run:  python fast_pfaffian_benchmark.py        (needs SciPy)
"""

import time
import warnings

from holant_tools import (
    exact_planar_pfaffian,
    fast_planar_pfaffian_sparse,
    kasteleyn_orient,
    pfaffian,
)


def planar_grid(n):
    """Vertices, edges and rotation system of the n by n planar grid."""
    verts = [(i, j) for i in range(n) for j in range(n)]
    edges, rot = [], {}
    for i in range(n):
        for j in range(n):
            if j < n - 1:
                edges.append(((i, j), (i, j + 1)))
            if i < n - 1:
                edges.append(((i, j), (i + 1, j)))
            neighbours = []
            if j < n - 1:
                neighbours.append((i, j + 1))
            if i < n - 1:
                neighbours.append((i + 1, j))
            if j > 0:
                neighbours.append((i, j - 1))
            if i > 0:
                neighbours.append((i - 1, j))
            rot[(i, j)] = neighbours
    return verts, edges, rot


def timed(function, *args):
    start = time.perf_counter()
    value = function(*args)
    return value, time.perf_counter() - start


def main():
    # A first small call, so that the time of importing SciPy is not counted.
    verts, edges, rot = planar_grid(4)
    fast_planar_pfaffian_sparse(kasteleyn_orient(verts, edges, rot), verts, edges)

    # The headline workflow: one 10 by 10 grid, three routines.
    verts, edges, rot = planar_grid(10)
    K = kasteleyn_orient(verts, edges, rot)
    baseline, t_baseline = timed(pfaffian, K)
    sparse, t_sparse = timed(fast_planar_pfaffian_sparse, K, verts, edges)
    exact, t_exact = timed(exact_planar_pfaffian, K)
    print("10 by 10 planar grid (100 vertices, 180 edges)")
    print(f"  {'method':<46} {'time':>9}  output")
    print(f"  {'pfaffian (exact rationals)':<46} {t_baseline:>8.3f}s  {int(baseline):,}")
    print(f"  {'fast_planar_pfaffian_sparse (float64 + round)':<46} {t_sparse:>8.3f}s  {sparse:,}")
    print(f"  {'exact_planar_pfaffian (modular + CRT)':<46} {t_exact:>8.3f}s  {exact:,}")
    assert int(baseline) == sparse == exact == 258584046368
    print(f"  the float64 routine was {t_baseline / t_sparse:.0f} times as fast as the baseline here")
    print()

    # Scaling: where float64 stops being exact.
    print("Scaling: is the float64 result the exact count?")
    print(f"  {'grid':<7} {'exact count':<34} {'float64 right?':<16} {'float64 time':>12} {'exact time':>11}")
    for n in (8, 10, 12, 16, 24):
        verts, edges, rot = planar_grid(n)
        K = kasteleyn_orient(verts, edges, rot)
        exact, t_exact = timed(exact_planar_pfaffian, K)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")          # the routine warns of lost precision
            sparse, t_sparse = timed(fast_planar_pfaffian_sparse, K, verts, edges)
        digits = len(str(exact))
        shown = f"{exact:,}" if digits <= 23 else f"about 10^{digits - 1}"
        right = "yes" if sparse == exact else "no"
        print(f"  {str(n) + 'x' + str(n):<7} {shown:<34} {right:<16} {t_sparse:>11.3f}s {t_exact:>10.3f}s")
    print()
    print("The float64 routine is exact while the count fits in 53 binary places")
    print("(about 9 x 10^15). Beyond that use exact_planar_pfaffian, which holant_planar")
    print("calls by itself for whole-number matrices of 16 vertices or more.")


if __name__ == "__main__":
    main()
