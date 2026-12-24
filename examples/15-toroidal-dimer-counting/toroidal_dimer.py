"""Count perfect matchings (dimers) on a 4x4 toroidal lattice.

Runs the v0.4.0a3 genus-g Kasteleyn / Galluccio-Loebl pipeline end-to-end:
rotation system -> genus extraction -> symplectic basis -> PD cocycles ->
spin-structure-twisted Kasteleyn matrices -> signed Pfaffian sum.

Cross-checked against a brute-force perfect-matching count.

Expected output: 272 (the known dimer count for the 4x4 toroidal grid).
"""

from holant_tools import (
    genus_from_rotation_system,
    kasteleyn_orient_genus_g,
    holant_genus_g,
    perfect_matching_count_brute_force,
)


def build_toroidal_grid(n):
    """Construct an n x n toroidal grid as a rotation system + edge list."""
    rotation = {}
    for i in range(n):
        for j in range(n):
            v = (i, j)
            # CCW order at v: right, down, left, up (with periodic wrap-around)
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
    n = 4
    vertices, edges, rotation = build_toroidal_grid(n)

    # Step 1: extract genus.
    gres = genus_from_rotation_system(rotation)
    print(f"{n}x{n} toroidal grid embedding")
    print(f"  V = {gres.num_vertices}, E = {gres.num_edges}, "
          f"F = {gres.num_faces}, chi = {gres.euler_characteristic}")
    print(f"  -> genus g = {gres.genus} (the torus)")

    # Step 2: build the 2^(2g) = 4 spin-structure-twisted Kasteleyn matrices.
    matrices = kasteleyn_orient_genus_g(vertices, edges, rotation, gres.genus)
    print(f"\nBuilt {len(matrices)} Kasteleyn-oriented matrices "
          f"(2^(2g) = 2^{2 * gres.genus} = {2 ** (2 * gres.genus)} spin structures)")

    # Step 3: Galluccio-Loebl signed Pfaffian sum.
    gl_count = holant_genus_g(matrices, gres.genus)
    pm_via_gl = int(gl_count)      # the count itself: the matrices are sign-normalised
    print(f"\nGalluccio-Loebl count: {pm_via_gl}")

    # Cross-check via brute force.
    pm_brute = perfect_matching_count_brute_force(vertices, edges)
    print(f"Brute-force count:     {pm_brute}")

    if pm_via_gl == pm_brute == 272:
        print(f"\nMATCH ({pm_via_gl} dimer tilings of the {n}x{n} torus)")
    else:
        print(f"\nMISMATCH or unexpected count")


if __name__ == "__main__":
    main()
