"""Tests for the v0.4.0a3 genus-g Kasteleyn / Galluccio-Loebl pipeline.

End-to-end verification:
  - genus extraction from rotation system (Euler formula).
  - homology generator extraction (spanning-tree + restricted dual).
  - symplectic basis (canonical + search fallback + direction-aware genus-2).
  - Poincare-dual cocycle construction (linear-system + general).
  - genus-g Kasteleyn matrix construction with spin-structure twists.
  - Galluccio-Loebl perfect-matching count vs brute-force ground truth.

Pipeline verified on:
  - Planar C_4 (g=0, PM=2)
  - 3x3 torus grid (g=1, PM=0 since |V| is odd)
  - 4x4 torus grid (g=1, PM=272)
  - Petersen Sigma_2 embedding (g=2, PM=6)
"""

from holant_tools import (
    genus_from_rotation_system,
    homology_generators,
    intersection_number_mod_2,
    intersection_matrix,
    direction_aware_intersection_walks,
    dart_chain_intersection,
    symplectic_basis,
    kasteleyn_orient_genus_g,
    base_kasteleyn_orientation_genus_g,
    perfect_matching_count_brute_force,
    holant_genus_g,
)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _torus_grid_n(n):
    """Standard n x n toroidal grid rotation system + vertices + edges."""
    rotation = {}
    for i in range(n):
        for j in range(n):
            v = (i, j)
            rotation[v] = [
                (i, (j + 1) % n), ((i + 1) % n, j),
                (i, (j - 1) % n), ((i - 1) % n, j),
            ]
    vertices = list(rotation.keys())
    edge_set = set()
    for u, neighbours in rotation.items():
        for vv in neighbours:
            edge_set.add(frozenset({u, vv}))
    edges = [tuple(e) for e in edge_set]
    return vertices, edges, rotation


# ---------------------------------------------------------------------------
# Genus extraction
# ---------------------------------------------------------------------------

def test_genus_tetrahedron_is_zero():
    tet = {0: [1, 2, 3], 1: [0, 3, 2], 2: [0, 1, 3], 3: [0, 2, 1]}
    r = genus_from_rotation_system(tet)
    assert r.genus == 0
    assert r.num_vertices == 4 and r.num_edges == 6 and r.num_faces == 4
    assert r.euler_characteristic == 2


def test_genus_3x3_torus_grid_is_one():
    _, _, rotation = _torus_grid_n(3)
    r = genus_from_rotation_system(rotation)
    assert r.genus == 1
    assert r.num_vertices == 9 and r.num_edges == 18 and r.num_faces == 9


def test_genus_rejects_self_loops():
    try:
        genus_from_rotation_system({0: [0, 1], 1: [0]})
        assert False, "expected ValueError"
    except ValueError as e:
        assert "self-loop" in str(e).lower()


def test_genus_rejects_disconnected():
    try:
        genus_from_rotation_system({0: [1], 1: [0], 2: [3], 3: [2]})
        assert False, "expected ValueError"
    except ValueError as e:
        assert "disconnect" in str(e).lower()


# ---------------------------------------------------------------------------
# Homology generators
# ---------------------------------------------------------------------------

def test_homology_generators_sphere_returns_no_cycles():
    tet = {0: [1, 2, 3], 1: [0, 3, 2], 2: [0, 1, 3], 3: [0, 2, 1]}
    r = homology_generators(tet)
    assert r.genus == 0 and len(r.cycles) == 0


def test_homology_generators_torus_returns_2_cycles():
    _, _, rotation = _torus_grid_n(3)
    r = homology_generators(rotation)
    assert r.genus == 1 and len(r.cycles) == 2
    for cycle in r.cycles:
        assert cycle[0] == cycle[-1]


# ---------------------------------------------------------------------------
# Symplectic basis
# ---------------------------------------------------------------------------

def test_intersection_matrix_torus_is_canonical_symplectic():
    _, _, rotation = _torus_grid_n(3)
    hom = homology_generators(rotation)
    M = intersection_matrix(hom.cycles, rotation)
    assert M == [[0, 1], [1, 0]]


def test_symplectic_basis_torus_returns_symplectic_form():
    _, _, rotation = _torus_grid_n(3)
    r = symplectic_basis(rotation)
    assert r.genus == 1
    assert len(r.cycles) == 2
    assert r.intersection_matrix == [[0, 1], [1, 0]]


def test_symplectic_basis_petersen_genus_2_via_direction_aware():
    """Petersen graph embedded on Sigma_2: canonical homology_generators
    already gives a symplectic basis under direction-aware intersection."""
    rotation = {
        0: [1, 5, 4], 1: [6, 2, 0], 2: [1, 3, 7], 3: [2, 8, 4],
        4: [3, 9, 0], 5: [8, 7, 0], 6: [8, 9, 1], 7: [2, 5, 9],
        8: [3, 5, 6], 9: [6, 7, 4],
    }
    sb = symplectic_basis(rotation)
    assert sb.genus == 2 and len(sb.cycles) == 4
    expected = [[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]]
    assert sb.intersection_matrix == expected


# ---------------------------------------------------------------------------
# Base Kasteleyn orientation
# ---------------------------------------------------------------------------

def test_base_kasteleyn_orientation_torus_3x3_8_odd_1_even():
    vertices, edges, rotation = _torus_grid_n(3)
    r = base_kasteleyn_orientation_genus_g(vertices, edges, rotation)
    odd_count = sum(1 for p in r.face_parities if p == 1)
    even_count = sum(1 for p in r.face_parities if p == 0)
    assert odd_count == 8 and even_count == 1


# ---------------------------------------------------------------------------
# kasteleyn_orient_genus_g (full pipeline)
# ---------------------------------------------------------------------------

def test_kasteleyn_orient_genus_g_planar_4_cycle_end_to_end():
    rotation = {1: [2, 4], 2: [3, 1], 3: [4, 2], 4: [1, 3]}
    g = genus_from_rotation_system(rotation).genus
    assert g == 0
    vertices, edges = [1, 2, 3, 4], [(1, 2), (2, 3), (3, 4), (4, 1)]
    matrices = kasteleyn_orient_genus_g(vertices, edges, rotation, g)
    assert set(matrices.keys()) == {()}
    assert abs(int(holant_genus_g(matrices, g))) == 2


def test_kasteleyn_orient_genus_g_returns_4_matrices_on_torus():
    vertices, edges, rotation = _torus_grid_n(3)
    g = genus_from_rotation_system(rotation).genus
    matrices = kasteleyn_orient_genus_g(vertices, edges, rotation, g)
    assert set(matrices.keys()) == {(0, 0), (0, 1), (1, 0), (1, 1)}


def test_kasteleyn_orient_genus_g_negative_genus_rejected():
    try:
        kasteleyn_orient_genus_g([1, 2], [(1, 2)], {1: [2], 2: [1]}, -1)
        assert False, "expected ValueError"
    except ValueError:
        pass


# ---------------------------------------------------------------------------
# Full-pipeline end-to-end (verified against brute-force PM count)
# ---------------------------------------------------------------------------

def test_full_pipeline_4x4_torus_yields_272():
    """4x4 torus grid (g=1, V=16, E=32). Linear-system PD cocycles bypass
    edge-overlap; GL sum = 272 = perfect-matching count."""
    vertices, edges, rotation = _torus_grid_n(4)
    g = genus_from_rotation_system(rotation).genus
    assert g == 1
    pm = perfect_matching_count_brute_force(vertices, edges)
    assert pm == 272
    matrices = kasteleyn_orient_genus_g(vertices, edges, rotation, g)
    val = holant_genus_g(matrices, g)
    assert abs(int(val)) == pm


def test_full_pipeline_petersen_genus_2_yields_6():
    """Petersen graph on Sigma_2 (g=2, V=10, E=15). Direction-aware
    intersection on walks + spin-structure base alignment via shift
    discovery; GL sum = 6 = PM count (the matrices are sign-normalised)."""
    rotation = {
        0: [1, 5, 4], 1: [6, 2, 0], 2: [1, 3, 7], 3: [2, 8, 4],
        4: [3, 9, 0], 5: [8, 7, 0], 6: [8, 9, 1], 7: [2, 5, 9],
        8: [3, 5, 6], 9: [6, 7, 4],
    }
    vertices = list(range(10))
    edges = [
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
        (5, 7), (7, 9), (9, 6), (6, 8), (8, 5),
        (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
    ]
    g = genus_from_rotation_system(rotation).genus
    assert g == 2
    pm = perfect_matching_count_brute_force(vertices, edges)
    assert pm == 6
    matrices = kasteleyn_orient_genus_g(vertices, edges, rotation, g)
    assert len(matrices) == 16
    val = holant_genus_g(matrices, g)
    assert abs(int(val)) == pm


def test_full_pipeline_3x3_torus_yields_zero():
    """3x3 torus has odd vertex count -> no perfect matchings -> GL = 0."""
    vertices, edges, rotation = _torus_grid_n(3)
    g = genus_from_rotation_system(rotation).genus
    matrices = kasteleyn_orient_genus_g(vertices, edges, rotation, g)
    assert int(holant_genus_g(matrices, g)) == 0


# ---------------------------------------------------------------------------
# Brute-force perfect matching counter (ground-truth oracle)
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Dart-chain intersection (v0.4.0a5): strict improvement over walks formula
# ---------------------------------------------------------------------------

def test_dart_chain_intersection_4x4_torus_gives_canonical():
    """The walks formula returns [[0,0],[0,0]] on 4x4 torus canonical basis
    (relying on a search fallback to recover); the dart-chain primitive
    gives [[0,1],[1,0]] directly."""
    _, _, rotation = _torus_grid_n(4)
    hom = homology_generators(rotation)
    M_dart = [[0]*2 for _ in range(2)]
    for i in range(2):
        for j in range(i + 1, 2):
            M_dart[i][j] = M_dart[j][i] = dart_chain_intersection(
                hom.cycles[i], hom.cycles[j], rotation,
            )
    assert M_dart == [[0, 1], [1, 0]]


def test_dart_chain_intersection_petersen_genus_2_non_degenerate():
    """Petersen Sigma_2 canonical basis: walks formula happens to give
    canonical symplectic; dart-chain gives a non-canonical but full-rank
    matrix. Both routes feed into a working symplectic_basis."""
    rotation = {
        0: [1, 5, 4], 1: [6, 2, 0], 2: [1, 3, 7], 3: [2, 8, 4],
        4: [3, 9, 0], 5: [8, 7, 0], 6: [8, 9, 1], 7: [2, 5, 9],
        8: [3, 5, 6], 9: [6, 7, 4],
    }
    hom = homology_generators(rotation)
    M_dart = [[0]*4 for _ in range(4)]
    for i in range(4):
        for j in range(i + 1, 4):
            M_dart[i][j] = M_dart[j][i] = dart_chain_intersection(
                hom.cycles[i], hom.cycles[j], rotation,
            )

    def _gf2_rank(M):
        m = [r[:] for r in M]
        n = len(m)
        rank = 0
        for col in range(n):
            pv = None
            for r in range(rank, n):
                if m[r][col] == 1:
                    pv = r
                    break
            if pv is None:
                continue
            if pv != rank:
                m[rank], m[pv] = m[pv], m[rank]
            for r in range(n):
                if r != rank and m[r][col] == 1:
                    for c in range(n):
                        m[r][c] ^= m[rank][c]
            rank += 1
        return rank

    assert _gf2_rank(M_dart) == 4


def test_perfect_matching_count_brute_force_basics():
    # K_4 -> 3 perfect matchings
    k4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    assert perfect_matching_count_brute_force([0, 1, 2, 3], k4) == 3
    # C_4 -> 2 perfect matchings
    assert perfect_matching_count_brute_force(
        [0, 1, 2, 3], [(0, 1), (1, 2), (2, 3), (3, 0)],
    ) == 2
    # Triangle (odd-order) -> 0
    assert perfect_matching_count_brute_force(
        [0, 1, 2], [(0, 1), (1, 2), (2, 0)],
    ) == 0
