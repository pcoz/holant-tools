"""Tests for v0.4.0a13 Klein/Borradaile-Klein nested-dissection Pfaffian.

Session 1 (this file): correctness baseline. The Schur complement
decomposition `pfaffian_via_schur_complement` must produce the same
result as Parlett-Reid `pfaffian` on small planar graphs.

The actual O(n^(3/2)) speedup comes in Session 2 (recursion) and
Session 3 (worked example at scale).
"""

from holant_tools.kasteleyn import kasteleyn_orient
from holant_tools.holant import pfaffian
from holant_tools.planar_pfaffian import (
    pfaffian_via_schur_complement,
    planar_separator_bfs_layers,
    fast_planar_pfaffian_top_level,
    fast_planar_pfaffian_recursive,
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
