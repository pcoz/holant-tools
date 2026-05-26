"""Klein speedup on toroidal dimer counting at scale.

The v0.4.0a3 genus-g pipeline computes the dimer count on an n x n torus
as a signed sum of 2^(2g) = 4 Pfaffians. With the v0.4.0a17 Klein arc
integration, those four Pfaffians are computed via the fast exact-integer
path automatically -- taking previously-painful torus sizes to sub-second.
"""

import time

from holant_tools import (
    genus_from_rotation_system,
    kasteleyn_orient_genus_g,
    holant_genus_g,
)


def build_toroidal_grid(n):
    rotation = {}
    for i in range(n):
        for j in range(n):
            v = (i, j)
            rotation[v] = [
                (i, (j + 1) % n),
                ((i + 1) % n, j),
                (i, (j - 1) % n),
                ((i - 1) % n, j),
            ]
    vertices = list(rotation.keys())
    edge_set = set()
    for u, neighbours in rotation.items():
        for v in neighbours:
            edge_set.add(frozenset({u, v}))
    edges = [tuple(e) for e in edge_set]
    return vertices, edges, rotation


def main():
    print('Toroidal dimer count via genus-g Kasteleyn pipeline + Klein integration.')
    print('Each row: build the 2^(2g)=4 Kasteleyn matrices, compute holant_genus_g.')
    print('=' * 90)
    print(f'{"Torus":>10}  {"Slow (sympy)":>15}  {"Fast (auto)":>15}  {"Speedup":>10}  Dimer count')
    print('-' * 110)

    for n in [4, 6, 8]:
        vertices, edges, rotation = build_toroidal_grid(n)
        gres = genus_from_rotation_system(rotation)
        matrices = kasteleyn_orient_genus_g(vertices, edges, rotation, gres.genus)

        t0 = time.perf_counter()
        gl_slow = holant_genus_g(matrices, gres.genus, fast=False)
        t_slow = time.perf_counter() - t0

        t0 = time.perf_counter()
        gl_fast = holant_genus_g(matrices, gres.genus, fast=True)
        t_fast = time.perf_counter() - t0

        match = (gl_slow == gl_fast)
        speedup = t_slow / t_fast if t_fast > 0 else float('inf')
        dimer = abs(int(gl_fast))
        print(
            f'{n}x{n} ({n*n:>3} vtx)  '
            f'{t_slow:>14.3f}s  '
            f'{t_fast:>14.3f}s  '
            f'{speedup:>9.1f}x  '
            f'{dimer:,} (match={match})'
        )

    print()
    print('At 8x8 torus and beyond, sympy Parlett-Reid becomes painful.')
    print('The auto-routed fast path stays sub-second with exact integer output.')


if __name__ == '__main__':
    main()
