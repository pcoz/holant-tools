"""Tests for v0.4.0a13 Klein/Borradaile-Klein nested-dissection Pfaffian.

Session 1 (this file): correctness baseline. The Schur complement
decomposition `pfaffian_via_schur_complement` must produce the same
result as Parlett-Reid `pfaffian` on small planar graphs.

The actual O(n^(3/2)) speedup comes in Session 2 (recursion) and
Session 3 (worked example at scale).
"""

import pytest
from holant_tools.kasteleyn import kasteleyn_orient
from holant_tools.holant import pfaffian
from holant_tools.planar_pfaffian import (
    pfaffian_via_schur_complement,
    planar_separator_bfs_layers,
    fast_planar_pfaffian_top_level,
    fast_planar_pfaffian_recursive,
    fast_planar_pfaffian_sparse,
    exact_planar_pfaffian,
)


def _build_planar_grid(n):
    """Build an n x n planar grid: vertices, edges, rotation system."""
    verts = [(i, j) for i in range(n) for j in range(n)]
    edges = []
    for i in range(n):
        for j in range(n):
            if j < n - 1:
                edges.append(((i, j), (i, j + 1)))
            if i < n - 1:
                edges.append(((i, j), (i + 1, j)))
    rot = {}
    for i in range(n):
        for j in range(n):
            neighbours = []
            if j < n - 1: neighbours.append((i, j + 1))
            if i < n - 1: neighbours.append((i + 1, j))
            if j > 0: neighbours.append((i, j - 1))
            if i > 0: neighbours.append((i - 1, j))
            rot[(i, j)] = neighbours
    return verts, edges, rot


def test_schur_complement_planar_4cycle():
    """Planar 4-cycle: 2 perfect matchings. Schur vs Parlett-Reid."""
    verts = [1, 2, 3, 4]
    edges = [(1, 2), (2, 3), (3, 4), (4, 1)]
    rot = {1: [2, 4], 2: [3, 1], 3: [4, 2], 4: [1, 3]}
    K = kasteleyn_orient(verts, edges, rot)
    pf_pr = pfaffian(K)
    pf_klein = fast_planar_pfaffian_top_level(K, verts, edges)
    assert pf_pr == pf_klein
    assert abs(int(pf_pr)) == 2  # 4-cycle has 2 perfect matchings


def test_schur_complement_4x4_grid():
    """Planar 4x4 grid: 36 perfect matchings (the canonical dimer count)."""
    verts, edges, rot = _build_planar_grid(4)
    K = kasteleyn_orient(verts, edges, rot)
    pf_pr = pfaffian(K)
    pf_klein = fast_planar_pfaffian_top_level(K, verts, edges)
    assert pf_pr == pf_klein
    assert abs(int(pf_pr)) == 36


def test_schur_complement_6x6_grid():
    """Planar 6x6 grid: 6728 perfect matchings."""
    verts, edges, rot = _build_planar_grid(6)
    K = kasteleyn_orient(verts, edges, rot)
    pf_pr = pfaffian(K)
    pf_klein = fast_planar_pfaffian_top_level(K, verts, edges)
    assert pf_pr == pf_klein
    assert abs(int(pf_pr)) == 6728


def test_odd_grid_zero_perfect_matchings():
    """Odd-order grid has no perfect matchings; Pfaffian = 0."""
    for n in [3, 5]:
        verts, edges, rot = _build_planar_grid(n)
        K = kasteleyn_orient(verts, edges, rot)
        pf_klein = fast_planar_pfaffian_top_level(K, verts, edges)
        assert pf_klein == 0


def test_bfs_layer_separator_size_bound():
    """For a planar n x n grid, BFS-layer separator should have |S| <= 2*sqrt(N) = 2n."""
    import math
    for n in [3, 4, 5, 6, 7]:
        verts, edges, _ = _build_planar_grid(n)
        A, B, S = planar_separator_bfs_layers(verts, edges)
        # Partition is complete and disjoint
        assert len(A) + len(B) + len(S) == len(verts)
        assert set(A) & set(B) == set()
        assert set(A) & set(S) == set()
        assert set(B) & set(S) == set()
        # Separator is bounded
        N = len(verts)
        assert len(S) <= 2 * math.ceil(math.sqrt(N)) + 1
        # No edges between A and B (the separator-is-a-cut property)
        A_set, B_set = set(A), set(B)
        for u, v in edges:
            if u in A_set and v in B_set:
                assert False, f"edge ({u}, {v}) between A and B (separator failed)"
            if u in B_set and v in A_set:
                assert False, f"edge ({u}, {v}) between B and A"


def test_partition_validation():
    """pfaffian_via_schur_complement should raise on bad partitions."""
    verts, edges, rot = _build_planar_grid(4)
    K = kasteleyn_orient(verts, edges, rot)
    # Missing index
    try:
        pfaffian_via_schur_complement(K, [0, 1], [2, 3], [4])
        assert False, "expected ValueError for incomplete partition"
    except ValueError as e:
        assert "cover" in str(e).lower() or "partition" in str(e).lower()
    # Overlapping
    try:
        pfaffian_via_schur_complement(K, [0, 1, 2], [2, 3], list(range(4, 16)))
        assert False, "expected ValueError for overlapping partition"
    except ValueError as e:
        assert "overlap" in str(e).lower() or "partition" in str(e).lower()


def test_recursive_4x4_grid_matches_parlett_reid():
    """Recursive Klein (Session 2) on 4x4 grid matches Parlett-Reid."""
    verts, edges, rot = _build_planar_grid(4)
    K = kasteleyn_orient(verts, edges, rot)
    pf_pr = pfaffian(K)
    pf_recur = fast_planar_pfaffian_recursive(K, verts, edges, base_threshold=8)
    assert pf_pr == pf_recur
    assert abs(int(pf_pr)) == 36


def test_recursive_6x6_grid_matches_parlett_reid():
    """Recursive Klein on 6x6 grid: 6728 perfect matchings."""
    verts, edges, rot = _build_planar_grid(6)
    K = kasteleyn_orient(verts, edges, rot)
    pf_pr = pfaffian(K)
    pf_recur = fast_planar_pfaffian_recursive(K, verts, edges, base_threshold=8)
    assert pf_pr == pf_recur
    assert abs(int(pf_pr)) == 6728


def test_recursive_8x8_grid_matches_parlett_reid():
    """Recursive Klein on 8x8 grid: |Pf| = 12,988,816 (known dimer count)."""
    verts, edges, rot = _build_planar_grid(8)
    K = kasteleyn_orient(verts, edges, rot)
    pf_pr = pfaffian(K)
    pf_recur = fast_planar_pfaffian_recursive(K, verts, edges, base_threshold=8)
    assert pf_pr == pf_recur
    assert abs(int(pf_pr)) == 12988816


def test_recursive_base_case_is_parlett_reid():
    """At n <= base_threshold, recursion falls through to Parlett-Reid."""
    verts, edges, rot = _build_planar_grid(2)
    K = kasteleyn_orient(verts, edges, rot)
    # 2x2 grid has 4 vertices = 4, way below default threshold 8.
    pf_recur = fast_planar_pfaffian_recursive(K, verts, edges, base_threshold=8)
    pf_pr = pfaffian(K)
    assert pf_recur == pf_pr  # both via Parlett-Reid


def test_sparse_klein_4x4_grid_matches_exact():
    """Sparse Klein on 4x4 grid: 36 PMs (within float64 precision)."""
    pytest.importorskip("scipy")   # skipped where it is not installed
    verts, edges, rot = _build_planar_grid(4)
    K = kasteleyn_orient(verts, edges, rot)
    pf_pr = abs(int(pfaffian(K)))
    pf_klein = abs(fast_planar_pfaffian_sparse(K, verts, edges))
    assert pf_pr == pf_klein == 36


def test_sparse_klein_6x6_grid_matches_exact():
    """Sparse Klein on 6x6 grid: 6,728 PMs."""
    pytest.importorskip("scipy")   # skipped where it is not installed
    verts, edges, rot = _build_planar_grid(6)
    K = kasteleyn_orient(verts, edges, rot)
    pf_pr = abs(int(pfaffian(K)))
    pf_klein = abs(fast_planar_pfaffian_sparse(K, verts, edges))
    assert pf_pr == pf_klein == 6728


def test_sparse_klein_8x8_grid_matches_exact():
    """Sparse Klein on 8x8 grid: 12,988,816 PMs (fits comfortably in float64)."""
    pytest.importorskip("scipy")   # skipped where it is not installed
    verts, edges, rot = _build_planar_grid(8)
    K = kasteleyn_orient(verts, edges, rot)
    pf_pr = abs(int(pfaffian(K)))
    pf_klein = abs(fast_planar_pfaffian_sparse(K, verts, edges))
    assert pf_pr == pf_klein == 12988816


def test_sparse_klein_10x10_grid_matches_exact():
    """Sparse Klein on 10x10 grid: 258,584,046,368 PMs (~2.5e11, well within float64)."""
    pytest.importorskip("scipy")   # skipped where it is not installed
    verts, edges, rot = _build_planar_grid(10)
    K = kasteleyn_orient(verts, edges, rot)
    pf_pr = abs(int(pfaffian(K)))
    pf_klein = abs(fast_planar_pfaffian_sparse(K, verts, edges))
    assert pf_pr == pf_klein == 258584046368


def test_sparse_klein_no_round_returns_float():
    """round_to_int=False returns the raw float Pfaffian."""
    pytest.importorskip("scipy")   # skipped where it is not installed
    verts, edges, rot = _build_planar_grid(6)
    K = kasteleyn_orient(verts, edges, rot)
    pf_raw = fast_planar_pfaffian_sparse(K, verts, edges, round_to_int=False)
    assert isinstance(pf_raw, float)
    assert abs(abs(pf_raw) - 6728) < 1e-6


def test_sparse_klein_accepts_numpy_input():
    """fast_planar_pfaffian_sparse accepts numpy arrays directly (skipping sympy conversion)."""
    pytest.importorskip("scipy")   # skipped where it is not installed
    import numpy as np
    verts, edges, rot = _build_planar_grid(6)
    K = kasteleyn_orient(verts, edges, rot)
    K_np = np.array([[float(K[i, j]) for j in range(K.shape[1])] for i in range(K.shape[0])])
    pf_klein = abs(fast_planar_pfaffian_sparse(K_np, verts, edges))
    assert pf_klein == 6728


def test_exact_planar_pfaffian_4x4():
    """Exact CRT path: matches sympy Parlett-Reid on 4x4 grid."""
    verts, edges, rot = _build_planar_grid(4)
    K = kasteleyn_orient(verts, edges, rot)
    pf_pr = abs(int(pfaffian(K)))
    pf_exact = abs(exact_planar_pfaffian(K))
    assert pf_pr == pf_exact == 36


def test_exact_planar_pfaffian_8x8():
    """Exact CRT path: 8x8 grid, PM = 12,988,816."""
    verts, edges, rot = _build_planar_grid(8)
    K = kasteleyn_orient(verts, edges, rot)
    pf_pr = abs(int(pfaffian(K)))
    pf_exact = abs(exact_planar_pfaffian(K))
    assert pf_pr == pf_exact == 12988816


def test_exact_planar_pfaffian_10x10():
    """Exact CRT path: 10x10 grid, PM = 258,584,046,368."""
    verts, edges, rot = _build_planar_grid(10)
    K = kasteleyn_orient(verts, edges, rot)
    pf_exact = abs(exact_planar_pfaffian(K))
    assert pf_exact == 258584046368


def test_exact_planar_pfaffian_beyond_float_wall_12x12():
    """Exact CRT path: 12x12 grid where float64 Klein gives the wrong answer.
    Exact PM count = 53,060,477,521,960,000."""
    verts, edges, rot = _build_planar_grid(12)
    K = kasteleyn_orient(verts, edges, rot)
    pf_exact = abs(exact_planar_pfaffian(K))
    assert pf_exact == 53060477521960000


def test_exact_planar_pfaffian_beyond_float_wall_14x14():
    """Exact CRT path: 14x14 grid, PM ~ 10^23 (way beyond float64)."""
    verts, edges, rot = _build_planar_grid(14)
    K = kasteleyn_orient(verts, edges, rot)
    pf_exact = abs(exact_planar_pfaffian(K))
    assert pf_exact == 112202208776036178000000


def test_exact_planar_pfaffian_16x16():
    """Exact CRT path: 16x16 grid, PM ~ 2.4 * 10^30 (well beyond float64)."""
    verts, edges, rot = _build_planar_grid(16)
    K = kasteleyn_orient(verts, edges, rot)
    pf_exact = abs(exact_planar_pfaffian(K))
    assert pf_exact == 2444888770250892795802079170816


def test_exact_planar_pfaffian_odd_returns_zero():
    """Exact CRT path on odd-order grids: 0 perfect matchings."""
    verts, edges, rot = _build_planar_grid(5)
    K = kasteleyn_orient(verts, edges, rot)
    pf_exact = exact_planar_pfaffian(K)
    assert pf_exact == 0


def test_exact_planar_pfaffian_custom_primes():
    """User can supply custom primes."""
    verts, edges, rot = _build_planar_grid(6)
    K = kasteleyn_orient(verts, edges, rot)
    # Use small primes (will need more of them to span the answer)
    custom = [1000003, 1000033, 1000037, 1000039, 1000081]
    pf_exact = abs(exact_planar_pfaffian(K, primes=custom))
    assert pf_exact == 6728


def test_holant_planar_fast_path_matches_slow_path():
    """v0.4.0a17 integration: holant_planar(K, fast=True) matches the
    existing sympy Parlett-Reid path for integer Kasteleyn matrices."""
    from holant_tools import holant_planar
    verts, edges, rot = _build_planar_grid(8)
    K = kasteleyn_orient(verts, edges, rot)
    pf_slow = holant_planar(K, fast=False)
    pf_fast = holant_planar(K, fast=True)
    assert pf_slow == pf_fast
    assert abs(int(pf_fast)) == 12988816


def test_holant_planar_fast_path_beyond_sympy_range():
    """holant_planar with fast=True handles a 14x14 grid (PMs ~ 10^23,
    intractable for sympy Parlett-Reid in reasonable time)."""
    from holant_tools import holant_planar
    verts, edges, rot = _build_planar_grid(14)
    K = kasteleyn_orient(verts, edges, rot)
    pf_fast = holant_planar(K, fast=True)
    assert abs(int(pf_fast)) == 112202208776036178000000


def test_holant_planar_fast_default_is_true():
    """fast=True is the default; backward-compatible with existing callers
    via the integer-detection guard (small / symbolic matrices fall back)."""
    from holant_tools import holant_planar
    verts, edges, rot = _build_planar_grid(8)
    K = kasteleyn_orient(verts, edges, rot)
    pf_default = holant_planar(K)
    pf_explicit_slow = holant_planar(K, fast=False)
    assert pf_default == pf_explicit_slow


def test_holant_planar_small_matrix_falls_back():
    """Matrices below the threshold (size < 16) fall through to sympy
    Parlett-Reid regardless of fast=True."""
    from holant_tools import holant_planar
    verts, edges, rot = _build_planar_grid(2)  # 4 vertices, below threshold
    K = kasteleyn_orient(verts, edges, rot)
    pf_fast = holant_planar(K, fast=True)
    pf_slow = holant_planar(K, fast=False)
    assert pf_fast == pf_slow


def test_holant_genus_g_fast_path_matches_slow_path():
    """v0.4.0a17 integration: holant_genus_g(matrices, g, fast=True)
    matches the existing sympy path for integer Kasteleyn matrices on
    a 4x4 torus (g=1, PMs = 272)."""
    from holant_tools import (
        kasteleyn_orient_genus_g, holant_genus_g, genus_from_rotation_system,
    )
    n = 4
    rotation = {
        (i, j): [(i, (j + 1) % n), ((i + 1) % n, j),
                 (i, (j - 1) % n), ((i - 1) % n, j)]
        for i in range(n) for j in range(n)
    }
    vertices = list(rotation.keys())
    edge_set = set()
    for u, neighbours in rotation.items():
        for vv in neighbours:
            edge_set.add(frozenset({u, vv}))
    edges = [tuple(e) for e in edge_set]
    g = genus_from_rotation_system(rotation).genus
    matrices = kasteleyn_orient_genus_g(vertices, edges, rotation, g)
    r_slow = holant_genus_g(matrices, g, fast=False)
    r_fast = holant_genus_g(matrices, g, fast=True)
    assert r_slow == r_fast
    assert int(r_fast) == 272


def test_top_level_falls_back_when_separator_engulfs_graph():
    """If the BFS separator includes the entire graph (e.g., trivial),
    top-level Klein falls back to Parlett-Reid gracefully."""
    # Single edge: separator probably is one of the endpoints, A or B is empty.
    verts = [1, 2]
    edges = [(1, 2)]
    rot = {1: [2], 2: [1]}
    K = kasteleyn_orient(verts, edges, rot)
    pf_pr = pfaffian(K)
    pf_klein = fast_planar_pfaffian_top_level(K, verts, edges)
    assert pf_pr == pf_klein
