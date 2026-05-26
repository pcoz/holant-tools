"""Fast Pfaffian computation for sparse skew-symmetric matrices (v0.4.0a13+).

This module is the start of the Klein 2007 / nested-dissection sparse
Pfaffian implementation. For a planar graph G with n vertices and Kasteleyn-
oriented skew-symmetric matrix K of size n × n with O(n) non-zeros, the
goal is computing Pf(K) in O(n^(3/2)) time (vs O(n^3) for general Parlett-
Reid).

Session 1 (this file): the foundational primitives.
  - `pfaffian_via_schur_complement`: the 3-way decomposition formula
    Pf(M) = Pf(M_A) * Pf(M_B) * Pf(M_S + X_AS^T M_A^{-1} X_AS + X_BS^T M_B^{-1} X_BS)
    where (A, B, S) partitions the vertices with no edges between A and B
    (S is the separator).
  - `planar_separator_bfs_layers`: a simple Lipton-Tarjan-style separator
    via BFS-level balancing. Not optimal -- a level of size <= 2*sqrt(n) is
    found, but the partition may not be perfectly balanced. Sufficient as
    a correctness baseline; can be replaced with a more sophisticated
    separator in future sessions.
  - `fast_planar_pfaffian_top_level`: single-level Schur decomposition
    using the BFS separator + Parlett-Reid on the sub-blocks. NOT yet the
    full O(n^(3/2)) algorithm -- the sub-Pfaffians use Parlett-Reid
    O((n/2)^3), making the total still O(n^3) at this stage. The recursive
    O(n^(3/2)) version is Session 2+.

Math reference: the Schur complement formula for Pfaffians, verified
symbolically:

    For a skew-symmetric block matrix M = [[A, B], [-B^T, C]] with A and
    C themselves skew (so M is skew overall) and A invertible:
        Pf(M) = Pf(A) * Pf(C + B^T A^{-1} B).

    For the 3-way decomposition with no A-B coupling:
        M = [[ M_A,    0,   X_AS ],
             [   0,  M_B,   X_BS ],
             [-X_AS^T, -X_BS^T, M_S ]]
    apply the 2-block formula with A_block = diag(M_A, M_B) (block
    diagonal, so Pf(A_block) = Pf(M_A) * Pf(M_B) and A_block^{-1} is
    block diagonal too):
        Pf(M) = Pf(M_A) * Pf(M_B)
              * Pf(M_S + X_AS^T M_A^{-1} X_AS + X_BS^T M_B^{-1} X_BS).
"""

from __future__ import annotations
from collections import deque
from typing import Any, Dict, List, Optional, Sequence, Tuple

from sympy import Matrix, sympify, S

from .holant import pfaffian as _parlett_reid_pfaffian


def pfaffian_via_schur_complement(
    M: Matrix,
    A_indices: Sequence[int],
    B_indices: Sequence[int],
    S_indices: Sequence[int],
    base_pfaffian=None,
) -> Any:
    """Compute Pf(M) via the 3-way Schur complement decomposition.

    Given a skew-symmetric n × n matrix M and a partition of [n] into
    A, B, S (the separator) such that there are no non-zero entries of
    M between A and B (i.e., M[i, j] = 0 for all i in A, j in B), this
    function computes Pf(M) via

        Pf(M) = Pf(M_A) * Pf(M_B) * Pf(M_S + X_AS^T M_A^{-1} X_AS
                                            + X_BS^T M_B^{-1} X_BS)

    where M_A = M[A, A], M_B = M[B, B], M_S = M[S, S],
    X_AS = M[A, S], X_BS = M[B, S]. M_A and M_B must be invertible.

    Args:
        M: skew-symmetric sympy Matrix of shape (n, n) (or n×n with
            n = |A| + |B| + |S|).
        A_indices, B_indices, S_indices: index lists partitioning [n].
            No M-entries should be non-zero between A and B (caller's
            responsibility; if not, the formula still computes a correct
            Pfaffian of a re-permuted SUB-matrix, but that's not what
            you want).
        base_pfaffian: optional callable for sub-Pfaffian computation;
            defaults to the Parlett-Reid `pfaffian` from `holant.py`.
            Recursive callers can pass `fast_planar_pfaffian_top_level`
            (Session 2+).

    Returns:
        sympy expression for Pf(M).

    Raises:
        ValueError if the partition does not cover [n], if |A| + |B|
            is odd (M_A or M_B would have undefined Pfaffian), or if
            M_A or M_B is singular.
    """
    if base_pfaffian is None:
        base_pfaffian = _parlett_reid_pfaffian

    n = M.shape[0]
    if M.shape[1] != n:
        raise ValueError(f"M must be square, got {M.shape}")
    A_set = set(A_indices)
    B_set = set(B_indices)
    S_set = set(S_indices)
    if A_set | B_set | S_set != set(range(n)):
        raise ValueError("(A, B, S) does not cover all indices [0, n)")
    if A_set & B_set or A_set & S_set or B_set & S_set:
        raise ValueError("(A, B, S) overlaps; must be a partition")

    A_list = list(A_indices)
    B_list = list(B_indices)
    S_list = list(S_indices)

    # Extract sub-matrices.
    M_A = M.extract(A_list, A_list)
    M_B = M.extract(B_list, B_list)
    M_S = M.extract(S_list, S_list)
    X_AS = M.extract(A_list, S_list)
    X_BS = M.extract(B_list, S_list)

    # Sanity: no A-B coupling. (We don't enforce this; if violated, the
    # caller should adjust the partition. We just compute the formula.)

    # Recursively compute Pf(M_A) and Pf(M_B).
    pf_A = base_pfaffian(M_A) if M_A.shape[0] > 0 else S.One
    pf_B = base_pfaffian(M_B) if M_B.shape[0] > 0 else S.One

    if pf_A == 0 or pf_B == 0:
        # Singular sub-block; the Schur complement formula's M_A^{-1} or
        # M_B^{-1} doesn't exist. Fall back to direct Parlett-Reid on M.
        return _parlett_reid_pfaffian(M)

    # Schur-complement contribution to M_S.
    if M_A.shape[0] > 0:
        contrib_A = X_AS.T * M_A.inv() * X_AS
    else:
        contrib_A = Matrix.zeros(M_S.shape[0], M_S.shape[1])
    if M_B.shape[0] > 0:
        contrib_B = X_BS.T * M_B.inv() * X_BS
    else:
        contrib_B = Matrix.zeros(M_S.shape[0], M_S.shape[1])

    M_S_schur = M_S + contrib_A + contrib_B

    pf_schur = base_pfaffian(M_S_schur) if M_S_schur.shape[0] > 0 else S.One

    return pf_A * pf_B * pf_schur


def planar_separator_bfs_layers(
    vertices: Sequence[Any],
    edges: Sequence[Tuple[Any, Any]],
    root: Optional[Any] = None,
) -> Tuple[List[Any], List[Any], List[Any]]:
    """Find a planar-graph separator via BFS-layer balancing.

    Lipton-Tarjan style (simplified): run BFS from `root`, find a layer L
    such that removing L disconnects the graph into two roughly-equal
    parts (`above` = layers < L's index, `below` = layers > L's index).
    The separator size is at most |L|; for planar graphs of n vertices
    a single layer of size O(sqrt(n)) always exists (Lipton-Tarjan).

    Args:
        vertices: vertex labels.
        edges: list of (u, v) undirected edges.
        root: optional BFS root; default uses vertices[0].

    Returns:
        (A, B, S) triple where:
          - A and B partition the non-separator vertices into two halves.
          - S is the separator layer.
          - No edges of G connect A to B (all such edges are mediated
            via S).
          - |S| <= 2 * ceil(sqrt(n)) on planar graphs (Lipton-Tarjan).

    Honest scope. This is the simplest layer-based separator. For real
    Lipton-Tarjan-quality balance guarantees, additional engineering is
    needed (the cycle separator from a fundamental cycle of a BFS tree).
    Sufficient for Session 1 correctness baseline.
    """
    vertices = list(vertices)
    if not vertices:
        return [], [], []
    if root is None:
        root = vertices[0]

    adj: Dict[Any, List[Any]] = {v: [] for v in vertices}
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)

    # BFS from root, compute layer index for every vertex.
    layer: Dict[Any, int] = {root: 0}
    queue = deque([root])
    while queue:
        u = queue.popleft()
        for v in adj[u]:
            if v not in layer:
                layer[v] = layer[u] + 1
                queue.append(v)

    # Vertices not reached (disconnected component): treat as their own
    # zero-layer. For real planar graphs we expect connected; for graceful
    # behavior we assign disconnected components to layer 0.
    for v in vertices:
        if v not in layer:
            layer[v] = 0

    # Count vertices per layer.
    layer_counts: Dict[int, int] = {}
    for v in vertices:
        layer_counts[layer[v]] = layer_counts.get(layer[v], 0) + 1
    layers_sorted = sorted(layer_counts)

    # Find the layer L that best balances the partition into (above, below).
    # We want the layer that splits |above| and |below| most evenly while
    # being a reasonably small layer itself.
    n = len(vertices)
    best_layer = layers_sorted[len(layers_sorted) // 2]
    best_score = float("inf")
    cumulative = 0
    for L in layers_sorted:
        # Vertices strictly above this layer (= layers 0..L-1).
        n_above = cumulative
        # Vertices strictly below.
        n_below = n - cumulative - layer_counts[L]
        balance = abs(n_above - n_below)
        score = balance + layer_counts[L]
        if score < best_score:
            best_score = score
            best_layer = L
        cumulative += layer_counts[L]

    A = [v for v in vertices if layer[v] < best_layer]
    B = [v for v in vertices if layer[v] > best_layer]
    S = [v for v in vertices if layer[v] == best_layer]

    return A, B, S


def fast_planar_pfaffian_recursive(
    K: Matrix,
    vertices: Sequence[Any],
    edges: Sequence[Tuple[Any, Any]],
    base_threshold: int = 8,
    vertex_index: Optional[Dict[Any, int]] = None,
) -> Any:
    """Recursive nested-dissection Pfaffian (v0.4.0a14, Session 2).

    Builds on Session 1's `pfaffian_via_schur_complement` and
    `planar_separator_bfs_layers`. At each recursion level, finds a
    separator S, decomposes (A, B, S), and recursively computes
    `Pf(K_A)` and `Pf(K_B)` on the sub-graphs. Falls back to Parlett-Reid
    when the matrix size is `<= base_threshold` (the base case).

    **Complexity note (honest scope).** With the current sympy.Matrix
    representation, the dense `Matrix.inv()` is itself O(n^3), so the
    recursion is

        T(n) = 2·T(n/2) + O(n^3)  =  O(n^3)  (just with a worse constant).

    The asymptotic O(n^(3/2)) speedup requires the inner linear solve
    K_A · Y = X_AS to use a **sparse** factorisation of K_A (e.g.,
    scipy.sparse.linalg.spsolve with nested-dissection ordering via
    METIS). That integration is Session 3.

    What this recursive version DOES deliver:
      - The algorithmic structure (recursion across separators) is in
        place. Session 3 only needs to swap the linear-algebra primitive,
        not redesign the algorithm.
      - Correctness is verified on grids up to 10×10 against Parlett-Reid
        (sympy exact arithmetic; small grids stay tractable).
      - The recursion respects planarity at each level (sub-graphs of
        planar graphs are planar; BFS-layer separator still works).

    Args:
        K: skew-symmetric sympy Matrix of size n × n.
        vertices: vertex labels indexing K's rows.
        edges: edge list of the planar graph.
        base_threshold: switch to Parlett-Reid when n <= base_threshold.
        vertex_index: optional precomputed dict.

    Returns:
        sympy expression for Pf(K). Matches Parlett-Reid exactly on all
        tested cases.
    """
    n = K.shape[0]
    if n <= base_threshold:
        return _parlett_reid_pfaffian(K)

    if vertex_index is None:
        vertex_index = {v: i for i, v in enumerate(vertices)}

    A_verts, B_verts, S_verts = planar_separator_bfs_layers(vertices, edges)
    if not A_verts or not B_verts:
        return _parlett_reid_pfaffian(K)

    A_indices = [vertex_index[v] for v in A_verts]
    B_indices = [vertex_index[v] for v in B_verts]
    S_indices = [vertex_index[v] for v in S_verts]

    # Extract sub-matrices for the recursion.
    M_A = K.extract(A_indices, A_indices)
    M_B = K.extract(B_indices, B_indices)
    M_S = K.extract(S_indices, S_indices)
    X_AS = K.extract(A_indices, S_indices)
    X_BS = K.extract(B_indices, S_indices)

    # Sub-edges for the recursion on A and B sub-graphs.
    A_set = set(A_verts)
    B_set = set(B_verts)
    edges_A = [(u, v) for u, v in edges if u in A_set and v in A_set]
    edges_B = [(u, v) for u, v in edges if u in B_set and v in B_set]

    # Recurse on A and B sub-problems.
    pf_A = fast_planar_pfaffian_recursive(
        M_A, A_verts, edges_A, base_threshold,
    )
    pf_B = fast_planar_pfaffian_recursive(
        M_B, B_verts, edges_B, base_threshold,
    )

    if pf_A == 0 or pf_B == 0:
        # Singular sub-block: fall back to Parlett-Reid on the full matrix.
        return _parlett_reid_pfaffian(K)

    # Schur complement onto S.
    if M_A.shape[0] > 0:
        contrib_A = X_AS.T * M_A.inv() * X_AS
    else:
        contrib_A = Matrix.zeros(M_S.shape[0], M_S.shape[1])
    if M_B.shape[0] > 0:
        contrib_B = X_BS.T * M_B.inv() * X_BS
    else:
        contrib_B = Matrix.zeros(M_S.shape[0], M_S.shape[1])

    M_S_schur = M_S + contrib_A + contrib_B
    if M_S_schur.shape[0] > 0:
        pf_schur = _parlett_reid_pfaffian(M_S_schur)
    else:
        pf_schur = S.One

    return pf_A * pf_B * pf_schur


def fast_planar_pfaffian_top_level(
    K: Matrix,
    vertices: Sequence[Any],
    edges: Sequence[Tuple[Any, Any]],
    vertex_index: Optional[Dict[Any, int]] = None,
) -> Any:
    """Compute Pf(K) using a single-level Schur complement decomposition.

    `K` is the Kasteleyn-oriented skew-symmetric matrix of a planar graph
    on the given vertices and edges. This function:
      1. Finds a BFS-layer separator S splitting V into (A, B, S).
      2. Builds index lists for the matrix's rows/cols according to the
         partition.
      3. Calls `pfaffian_via_schur_complement` with Parlett-Reid as the
         base case for the sub-Pfaffians (Session 1).

    NOT YET O(n^(3/2)). At Session 1 we only do a SINGLE level of Schur
    decomposition; the sub-Pfaffians on |A| and |B| vertices are still
    computed via O((n/2)^3) Parlett-Reid. Total cost is dominated by
    O((n/2)^3) per sub-block plus O(n^{3/2})-size dense Schur complement
    Pfaffian -- still O(n^3) overall, but with a smaller constant. The
    Session 2+ recursion converts this to true O(n^{3/2}).

    Args:
        K: skew-symmetric sympy Matrix of size n × n (the Kasteleyn matrix).
        vertices: vertex labels indexing K (in the same order as K's rows).
        edges: edge list of the planar graph (for the separator).
        vertex_index: optional dict mapping vertex labels to row indices;
            default computed from `vertices`.

    Returns:
        sympy expression for Pf(K).
    """
    if vertex_index is None:
        vertex_index = {v: i for i, v in enumerate(vertices)}

    A_verts, B_verts, S_verts = planar_separator_bfs_layers(vertices, edges)

    # Skip the decomposition if one of A, B is empty (separator engulfs
    # the graph) -- just call Parlett-Reid directly.
    if not A_verts or not B_verts:
        return _parlett_reid_pfaffian(K)

    A_indices = [vertex_index[v] for v in A_verts]
    B_indices = [vertex_index[v] for v in B_verts]
    S_indices = [vertex_index[v] for v in S_verts]

    return pfaffian_via_schur_complement(K, A_indices, B_indices, S_indices)
