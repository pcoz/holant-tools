"""Genus-2 perfect matching count: the Petersen graph on a double torus.

The Petersen graph (V=10, E=15) is the famous 3-regular graph with girth 5.
It does NOT embed on the torus but does embed on a double torus (genus 2).

This script runs the same v0.4.0a3 genus-g Kasteleyn pipeline as the
toroidal-dimer example, but at g=2 -- exercising:
  - the dart-chain intersection primitive (v0.4.0a5) for degree-3 vertices
  - 2^(2g) = 16 spin-structure-twisted Kasteleyn matrices
  - the spin-structure base alignment via shift discovery

Expected output: 6 (the known perfect matching count of the Petersen graph).
"""

from holant_tools import (
    genus_from_rotation_system,
    kasteleyn_orient_genus_g,
    holant_genus_g,
    perfect_matching_count_brute_force,
)


def main():
    # Petersen graph: 10 vertices, 15 edges.
    # Outer 5-cycle: 0-1-2-3-4-0
    # Inner 5-cycle (Petersen pentagram): 5-7-9-6-8-5
    # 5 spokes connecting outer to inner: (0,5), (1,6), (2,7), (3,8), (4,9)
    vertices = list(range(10))
    edges = [
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 0),  # outer cycle
        (5, 7), (7, 9), (9, 6), (6, 8), (8, 5),  # inner pentagram
        (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),  # spokes
    ]
    # Genus-2 embedding (rotation system at each vertex).
    rotation = {
        0: [1, 5, 4], 1: [6, 2, 0], 2: [1, 3, 7], 3: [2, 8, 4],
        4: [3, 9, 0], 5: [8, 7, 0], 6: [8, 9, 1], 7: [2, 5, 9],
        8: [3, 5, 6], 9: [6, 7, 4],
    }

    gres = genus_from_rotation_system(rotation)
    print(f"Petersen graph, genus-2 embedding")
    print(f"  V = {gres.num_vertices}, E = {gres.num_edges}, "
          f"F = {gres.num_faces}, chi = {gres.euler_characteristic}")
    print(f"  -> genus g = {gres.genus} (double torus)")

    matrices = kasteleyn_orient_genus_g(vertices, edges, rotation, gres.genus)
    print(f"\nBuilt {len(matrices)} Kasteleyn-oriented matrices "
          f"(2^(2g) = {2 ** (2 * gres.genus)} spin structures)")

    gl_count = holant_genus_g(matrices, gres.genus)
    pm_via_gl = int(gl_count)      # the count itself: the matrices are sign-normalised
    print(f"\nGalluccio-Loebl count: {pm_via_gl}")

    pm_brute = perfect_matching_count_brute_force(vertices, edges)
    print(f"Brute-force count:     {pm_brute}")

    if pm_via_gl == pm_brute == 6:
        print(f"\nMATCH ({pm_via_gl} perfect matchings of Petersen on Sigma_2)")
    else:
        print(f"\nMISMATCH or unexpected count")


if __name__ == "__main__":
    main()
