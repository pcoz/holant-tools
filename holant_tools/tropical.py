"""Polynomial-time algorithms for the tropical (min, +) semiring.

v0.2.0a3 ships the Hungarian algorithm (Jonker-Volgenant variant) as the
polynomial-time replacement for v0.2.0a1's O((n-1)!!) enumeration in the
bipartite-assignment case. With Hungarian, the tropical Pfaffian of a
2n x 2n skew weight matrix with bipartite structure is computable in
O(n^3) -- the natural polynomial-time form of the (delta) admissibility-
geometry direction.

The recognised pattern: a 2n x 2n matrix M with M[i, j] = tropical-zero
(= +inf for min-plus) for all i, j in [0, n) and for all i, j in [n, 2n)
encodes a bipartite K_{n,n} with edge weights on the cross block. The
tropical Pfaffian = minimum-weight perfect matching = Hungarian's output.

The polynomial-time tropical Pfaffian for non-bipartite (planar matchgate
networks, bounded-genus matchgate networks) is the v0.2.x deliverable
that uses the tropical-Plucker / tropical-Grassmannian construction.
v0.2.0a3 ships only the bipartite case; the v0.2.0a1 enumeration path
remains the fallback for non-bipartite inputs.

References
----------

- Kuhn, H. W. (1955). *The Hungarian method for the assignment problem.*
  Naval Research Logistics Quarterly 2: 83-97.
- Munkres, J. (1957). *Algorithms for the assignment and transportation
  problems.* J. Soc. Ind. Appl. Math. 5(1): 32-38.
- Jonker, R., Volgenant, A. (1987). *A shortest augmenting path algorithm
  for dense and sparse linear assignment problems.* Computing 38: 325-340.
  The variant implemented below.
- Maclagan, D., Sturmfels, B. (2015). *Introduction to Tropical Geometry.*
  AMS Graduate Studies in Mathematics, vol. 161. For the broader picture:
  Hungarian as tropical Plucker for bipartite assignment.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple


__all__ = [
    "hungarian_min_cost",
    "min_weight_perfect_matching",
    "detect_bipartite_block_structure",
    "extract_bipartite_cost_matrix",
    # v0.3.0a4: planar tropical Pfaffian API
    "PlanarTropicalPfaffianResult",
    "planar_tropical_pfaffian",
]


# ---------------------------------------------------------------------------
# Hungarian algorithm (Jonker-Volgenant variant)
# ---------------------------------------------------------------------------


def hungarian_min_cost(cost: Sequence[Sequence[float]]) -> Tuple[float, List[int]]:
    """Minimum-weight bipartite assignment in O(n^3).

    Solves: given an n x n cost matrix cost[i][j], find the permutation pi
    minimising sum_i cost[i][pi(i)]. This is the tropical (min, +) Pfaffian
    of the skew weight matrix encoding the bipartite K_{n,n} with these
    edge weights.

    The Jonker-Volgenant variant builds the assignment row-by-row, maintaining
    dual potentials u, v and using shortest-augmenting-path within a "tight"
    subgraph. O(n^3) worst case; well-conditioned in practice.

    Args:
        cost: an n x n nested sequence of numeric values. May contain
            math.inf to mark forbidden assignments (no edge in the
            bipartite graph). At least one perfect matching must exist
            (otherwise the result is math.inf and the assignment is
            unreliable).

    Returns:
        (min_cost, assignment) where assignment[i] = j means worker i is
        assigned to job j. min_cost is the sum of cost[i][assignment[i]],
        or math.inf if no perfect matching exists.

    Examples:
        >>> cost = [[4, 1], [2, 3]]
        >>> hungarian_min_cost(cost)
        (3, [1, 0])
        >>> cost = [[7, 5, 9], [3, 8, 4], [6, 2, 7]]
        >>> hungarian_min_cost(cost)[0]
        13
    """
    # ------------------------------------------------------------------
    # Algorithm sketch (Jonker-Volgenant variant of Hungarian):
    #
    # We maintain dual potentials u[i] for rows and v[j] for columns such that
    # the *reduced cost* r[i][j] := cost[i][j] - u[i] - v[j] is non-negative
    # for every (i, j). Edges with r[i][j] == 0 form the "tight subgraph";
    # any perfect matching in the tight subgraph is optimal.
    #
    # We add rows one at a time. For each new row i, we find a shortest
    # augmenting path in the tight subgraph (using Dijkstra in reduced-cost
    # space) and update the dual potentials along the way so a perfect
    # matching of the first i rows always exists in the tight subgraph.
    #
    # The arrays:
    #   u[i], v[j]    : dual potentials (1-indexed; index 0 is a sentinel).
    #   p[j]          : the row currently assigned to column j (0 = unassigned).
    #   way[j]        : the column that was used to reach column j during the
    #                   shortest-path search (for path reconstruction).
    #   minv[j]       : current minimum reduced cost to reach column j.
    #   used[j]       : columns finalised in the shortest-path tree this round.
    # ------------------------------------------------------------------

    n = len(cost)
    if n == 0:
        return 0, []
    for row in cost:
        if len(row) != n:
            raise ValueError(
                f"hungarian_min_cost expects a square matrix; got row of length "
                f"{len(row)} in an n={n} problem"
            )

    INF = math.inf

    # 1-indexed arrays. The leading 0 slot is a Jonker-Volgenant sentinel
    # (lets the augmenting-path loop walk back to "unmatched" cleanly).
    u = [0.0] * (n + 1)
    v = [0.0] * (n + 1)
    p = [0] * (n + 1)  # p[j] = row currently assigned to column j (0 = unassigned)
    way = [0] * (n + 1)

    # Add rows one at a time and find a shortest augmenting path each round.
    for i in range(1, n + 1):
        p[0] = i  # row i is "the unmatched row" at the start of this round
        j0 = 0
        minv = [INF] * (n + 1)
        used = [False] * (n + 1)

        # Dijkstra in reduced-cost space: extend the shortest-path tree one
        # column at a time until we reach an unassigned column (p[j0] == 0).
        while p[j0] != 0:
            used[j0] = True
            i0 = p[j0]  # the row currently assigned to j0
            delta = INF
            j1 = -1
            # Relax edges from row i0 to all unfinalised columns.
            for j in range(1, n + 1):
                if not used[j]:
                    # Reduced cost of edge (i0, j) under current potentials.
                    cur = cost[i0 - 1][j - 1] - u[i0] - v[j]
                    if cur < minv[j]:
                        minv[j] = cur
                        way[j] = j0
                    # Track the minimum reduced cost across all unfinalised
                    # columns -- this is the next column to add to the tree.
                    if minv[j] < delta:
                        delta = minv[j]
                        j1 = j

            if delta == INF:
                # No path forward => no augmenting path => no perfect matching
                # respecting the math.inf edges. Return what we have.
                return INF, _build_assignment(p, n)

            # Dual update: shift potentials so all tree-edges become tight
            # (reduced cost 0) and all minv[] values are advanced by delta.
            for j in range(n + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    minv[j] -= delta

            j0 = j1  # extend the tree by the cheapest column found

        # Augment along the path found: walk back through `way[]` swapping
        # matched/unmatched edges. After this loop, every row 1..i has an
        # assignment in the tight subgraph.
        while j0 != 0:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1

    assignment = _build_assignment(p, n)
    total = sum(cost[i][assignment[i]] for i in range(n)
                if 0 <= assignment[i] < n and cost[i][assignment[i]] != INF)
    # If any assignment is invalid (no edge), return INF.
    if any(assignment[i] < 0 or cost[i][assignment[i]] == INF for i in range(n)):
        return INF, assignment
    return total, assignment


def _build_assignment(p: List[int], n: int) -> List[int]:
    """Convert the 1-indexed column-to-row map p[] into a 0-indexed
    row-to-column assignment."""
    assignment = [-1] * n
    for j in range(1, n + 1):
        if p[j] != 0:
            assignment[p[j] - 1] = j - 1
    return assignment


# ---------------------------------------------------------------------------
# Bipartite block-structure detection
# ---------------------------------------------------------------------------


def detect_bipartite_block_structure(
    matrix: Sequence[Sequence[float]],
    tropical_zero: float = math.inf,
) -> Optional[int]:
    """Detect the K_{n,n} bipartite block structure of a 2n x 2n weight matrix.

    A 2n x 2n weight matrix M encodes bipartite K_{n,n} iff M[i, j] is the
    tropical zero for every i, j with i and j in the same "side" -- i.e.,
    M[0:n, 0:n] and M[n:2n, n:2n] are entirely tropical-zero. The remaining
    cross block M[0:n, n:2n] (and its symmetric M[n:2n, 0:n]) carries the
    edge weights.

    Args:
        matrix: a square 2D sequence of numeric values.
        tropical_zero: the value marking "absent edge". Defaults to math.inf
            (the additive identity for min, +).

    Returns:
        n if the matrix is 2n x 2n with bipartite block structure as described.
        None otherwise (matrix is odd-dimensional, not square, or has finite
        entries on a same-side pair).
    """
    n2 = len(matrix)
    if n2 % 2 != 0:
        return None
    if n2 == 0:
        return 0
    n = n2 // 2

    # All same-side entries must be tropical-zero.
    for i in range(n):
        if len(matrix[i]) != n2:
            return None
        for j in range(n):
            if not _is_tropical_zero(matrix[i][j], tropical_zero):
                return None
    for i in range(n, n2):
        if len(matrix[i]) != n2:
            return None
        for j in range(n, n2):
            if not _is_tropical_zero(matrix[i][j], tropical_zero):
                return None

    return n


def _is_tropical_zero(x: float, tropical_zero: float) -> bool:
    """Test x == tropical_zero, handling +inf comparison carefully."""
    if math.isinf(tropical_zero) and math.isinf(x):
        # Both inf -- check same sign.
        return (x > 0) == (tropical_zero > 0)
    return x == tropical_zero


# ---------------------------------------------------------------------------
# Edmonds blossom (non-bipartite min-weight perfect matching) via NetworkX
# ---------------------------------------------------------------------------
#
# v0.2.0a4 closes the kernel polynomialisation: the bipartite case (v0.2.0a3)
# uses Hungarian, the general case (here) uses Edmonds' blossom algorithm
# (O(n^3) on general graphs, including planar matchgate networks).
#
# Implementation note. A correct from-scratch Edmonds blossom is one of the
# more intricate graph algorithms in CS (500-1000 lines of careful code with
# subtle invariants on blossoms, dual variables, and augmenting paths). The
# pragmatic engineering choice is to delegate to NetworkX's `max_weight_matching`
# (a well-tested implementation of Galil's variant of Edmonds), which we
# negate to obtain min-weight matching.
#
# NetworkX is a soft optional dependency. If it is not installed, this
# function raises ImportError with the install instructions; the
# `pfaffian(M, semiring=TropicalMinPlusSemiring)` dispatch catches the
# ImportError and falls back to the v0.2.0a1 enumeration (correct but
# exponential).
#
# The tropical-Plucker / tropical-Grassmannian construction specific to
# planar graphs (potentially yielding asymptotically faster O(n^{3/2})
# algorithms by exploiting planarity directly) is the theoretical refinement
# we have not yet shipped. Edmonds at O(n^3) is the right engineering
# answer for now -- "every planar matchgate Holant network gets polynomial-
# time tropical evaluation," as the v0.2.0a4 deliverable says.


def min_weight_perfect_matching(
    weights: Sequence[Sequence[float]],
    tropical_zero: float = math.inf,
) -> Tuple[float, Optional[List[Tuple[int, int]]]]:
    """Min-weight perfect matching on a (possibly non-bipartite) weighted graph.

    Solves: given a 2n x 2n weight matrix M, find a perfect matching
    pi minimising sum_{(i,j) in pi} M[i, j]. This is the tropical
    (min, +) Pfaffian of M -- *not* restricted to bipartite block structure
    as in `hungarian_min_cost`.

    The algorithm: build a graph with finite-weight edges, negate weights,
    call NetworkX's `max_weight_matching` (Galil's variant of Edmonds'
    blossom algorithm, O(n^3)), then negate the result back. The total
    is the sum of original (positive-direction) weights.

    Args:
        weights: a 2n x 2n nested sequence of numeric values. M[i, j] is
            the weight of edge (i, j); entries equal to `tropical_zero`
            mark absent edges (no edge in the graph). The diagonal is
            ignored. The matrix should be symmetric in absolute value
            (the algorithm uses only the upper triangle).
        tropical_zero: the marker for absent edges. Defaults to math.inf
            (the additive identity of (min, +)).

    Returns:
        (min_cost, matching) where matching is a list of (i, j) edge
        tuples with i < j. Returns (math.inf, None) if no perfect
        matching exists.

    Raises:
        ImportError: NetworkX is required for this polynomial-time path.
            Install via `pip install holant-tools[networkx]` or
            `pip install networkx`. The bipartite path
            (`hungarian_min_cost`) does NOT require NetworkX.

    Examples:
        >>> import math
        >>> INF = math.inf
        >>> # 4-cycle with weights: edges (0,1)=3, (1,2)=5, (2,3)=2, (3,0)=7
        >>> # Perfect matchings: {(0,1),(2,3)} = 5; {(0,3),(1,2)} = 12
        >>> M = [[INF, 3, INF, 7], [3, INF, 5, INF],
        ...      [INF, 5, INF, 2], [7, INF, 2, INF]]
        >>> min_weight_perfect_matching(M)[0]
        5
    """
    try:
        import networkx as nx
    except ImportError as e:
        raise ImportError(
            "min_weight_perfect_matching requires networkx (optional dependency). "
            "Install via: pip install 'holant-tools[networkx]' or pip install networkx. "
            "The bipartite hungarian_min_cost path does NOT require networkx."
        ) from e

    n = len(weights)
    if n == 0:
        return 0, []
    if n % 2 != 0:
        return math.inf, None
    if any(len(row) != n for row in weights):
        raise ValueError("weight matrix must be square")

    G = nx.Graph()
    G.add_nodes_from(range(n))

    for i in range(n):
        for j in range(i + 1, n):
            w = weights[i][j]
            if not _is_tropical_zero(w, tropical_zero):
                # Negate so that max_weight_matching finds min-weight matching.
                G.add_edge(i, j, weight=-float(w))

    matching = nx.max_weight_matching(G, maxcardinality=True)

    # Check perfect matching: must have n/2 edges covering all n vertices.
    if len(matching) != n // 2:
        return math.inf, None

    edges: List[Tuple[int, int]] = []
    total: float = 0.0
    for u, v in matching:
        i, j = (u, v) if u < v else (v, u)
        edges.append((i, j))
        total += weights[i][j]

    edges.sort()
    return total, edges


def extract_bipartite_cost_matrix(
    matrix: Sequence[Sequence[float]],
    n: int,
) -> List[List[float]]:
    """Extract the n x n cost matrix from the cross block of a 2n x 2n bipartite matrix.

    Given a 2n x 2n matrix M with bipartite block structure (left side
    {0, ..., n-1}, right side {n, ..., 2n-1}), return the n x n cost
    matrix C with C[i][j] = M[i, n + j] for i, j in {0, ..., n - 1}.
    """
    return [[matrix[i][n + j] for j in range(n)] for i in range(n)]


# ---------------------------------------------------------------------------
# v0.3.0a4 -- planar tropical Pfaffian API (signpost, NOT a complexity improvement)
# ---------------------------------------------------------------------------
#
# ## STATUS: this is an API surface, not a complexity improvement
#
# `planar_tropical_pfaffian` is the planned entry point for a Klein-2007-style
# O(n^{3/2}) min-weight perfect matching on planar graphs. In v0.3.0a4 the
# function is **API-only**: it dispatches to the same Edmonds O(n^3) path that
# `min_weight_perfect_matching` already uses for non-bipartite inputs. The
# `rotation_system` parameter is recorded in the result for diagnostics but
# is *not* algorithmically exploited yet.
#
# The point of shipping it now is API stability so a future Klein
# implementation can replace the dispatch internals without breaking
# downstream code. The result dataclass includes `algorithm_used` and
# `complexity_class` fields specifically so that downstream tooling can detect
# which path was taken and adapt.
#
# ## Why not just use min_weight_perfect_matching?
#
# `min_weight_perfect_matching` is the generic dispatch. `planar_tropical_pfaffian`
# adds:
#   1. A formal API for planarity assertion via rotation_system.
#   2. Result diagnostics (which algorithm dispatched, what complexity class).
#   3. A migration surface for the future Klein/Borradaile-Klein/Karzanov path.
#
# ## What this v0.3.0a4 entry point is NOT
#
#   - It is NOT an O(n^{3/2}) implementation. It is currently O(n^3) Edmonds.
#   - It does NOT verify planarity (no Boyer-Myrvold). It TRUSTS the
#     rotation_system input.
#   - It does NOT use tropical Plucker coordinates for stratum-aware speedup
#     (that is research-grade work in admissibility-geometry private repo).
#
# Companion research note (private repo):
# admissibility-geometry/drafts/tropical_plucker_planar_matchgate.md


@dataclass
class PlanarTropicalPfaffianResult:
    """Result of `planar_tropical_pfaffian`.

    The `algorithm_used` and `complexity_class` fields are the migration-stable
    signal: downstream code that branches on planar vs generic should read
    these rather than assume a complexity class.

    Attributes:
        min_cost: minimum-weight perfect matching cost, or math.inf if no
            perfect matching exists.
        matching: list of (i, j) edge tuples in the optimal matching with i<j.
        n_vertices: number of vertices in the input.
        algorithm_used: identifier of the path taken. v0.3.0a4 values:
            "edmonds_networkx" (generic O(n^3)), "trivial_empty", or
            "trivial_odd_dim". Future versions may add "klein_planar".
        is_planar_asserted: True iff a rotation_system was supplied (the
            user *asserted* planarity; v0.3.0a4 does NOT verify).
        complexity_class: short descriptor of runtime class for the actual
            path taken. v0.3.0a4: always reflects the generic O(n^3) path.
            Future: reflects the planar specialisation when implemented.
    """

    min_cost: float
    matching: List[Tuple[int, int]]
    n_vertices: int
    algorithm_used: str
    is_planar_asserted: bool
    complexity_class: str


def planar_tropical_pfaffian(
    weights: Sequence[Sequence[float]],
    rotation_system: Optional[Dict[int, List[int]]] = None,
    tropical_zero: float = math.inf,
) -> PlanarTropicalPfaffianResult:
    """Tropical (min-weight) Pfaffian for a planar matchgate network -- API stub.

    **v0.3.0a4 STATUS**: API surface only. This function dispatches to the
    generic Edmonds-via-NetworkX path at O(n^3). The Klein-2007-style
    O(n^{3/2}) planar algorithm is not yet implemented. The `rotation_system`
    argument is recorded for diagnostics but **not algorithmically exploited**.

    The function is shipped now so that:
      1. Downstream code can adopt the API today; a future release will swap
         the dispatch internals without breaking callers.
      2. Result objects carry `algorithm_used` and `complexity_class` fields
         so callers can detect which path was taken.

    Args:
        weights: a symmetric 2D sequence of edge weights. `weights[i][j]` is
            the cost of edge (i, j); `tropical_zero` (default math.inf) marks
            absent edges. Must be symmetric.
        rotation_system: optional dict mapping each vertex to the cyclic
            counter-clockwise order of its neighbours, the standard
            combinatorial representation of a planar embedding. If supplied,
            the graph is *asserted* planar (not verified). If None, treated
            as potentially non-planar; dispatch is currently identical either
            way.
        tropical_zero: marker for absent edges. Defaults to math.inf.

    Returns:
        PlanarTropicalPfaffianResult.

    Raises:
        ImportError: if NetworkX is not installed (the current generic
            Edmonds path requires it; the future Klein path will not).

    Future work (post-v0.3.0a4):
      - Replace the dispatch with planar-specialised algorithms:
        Klein 2007 (cardinality), Karzanov (bipartite planar), or
        Borradaile-Klein (general weighted planar). Target O(n^{3/2}).
      - Optional Boyer-Myrvold planarity verification when rotation_system
        is supplied; reject non-planar input with a clear error.
      - Tropical-Plucker stratum identification for further specialisation
        on exceptional strata (e.g., the 12 conservation-class families in
        the private repo's conservation-rank theorem).
    """
    n = len(weights)
    if n == 0:
        return PlanarTropicalPfaffianResult(
            min_cost=0.0, matching=[], n_vertices=0,
            algorithm_used="trivial_empty",
            is_planar_asserted=rotation_system is not None,
            complexity_class="O(1)",
        )
    if n % 2 != 0:
        return PlanarTropicalPfaffianResult(
            min_cost=math.inf, matching=[], n_vertices=n,
            algorithm_used="trivial_odd_dim",
            is_planar_asserted=rotation_system is not None,
            complexity_class="O(1)",
        )

    is_planar_asserted = rotation_system is not None

    # Dispatch -- currently identical to the generic Edmonds path. Future
    # work routes to a planar algorithm when is_planar_asserted=True AND
    # an O(n^{3/2}) Klein-style implementation is in place.
    try:
        import networkx as nx
    except ImportError as e:
        raise ImportError(
            "planar_tropical_pfaffian requires networkx (optional dep). "
            "Install via: pip install 'holant-tools[networkx]'. (The future "
            "Klein-2007 planar implementation will not require networkx.)"
        ) from e

    G = nx.Graph()
    G.add_nodes_from(range(n))

    for i in range(n):
        for j in range(i + 1, n):
            w = weights[i][j]
            if math.isinf(w) and w > 0:
                continue
            if w == tropical_zero:
                continue
            # Negate so max_weight_matching finds min-weight matching.
            G.add_edge(i, j, weight=-float(w))

    matching_set = nx.max_weight_matching(G, maxcardinality=True)
    if len(matching_set) != n // 2:
        return PlanarTropicalPfaffianResult(
            min_cost=math.inf, matching=[], n_vertices=n,
            algorithm_used="edmonds_networkx",
            is_planar_asserted=is_planar_asserted,
            complexity_class="O(n^3) generic",
        )

    edges: List[Tuple[int, int]] = []
    total = 0.0
    for u, v in matching_set:
        i, j = (u, v) if u < v else (v, u)
        edges.append((i, j))
        total += float(weights[i][j])

    edges.sort()
    return PlanarTropicalPfaffianResult(
        min_cost=total,
        matching=edges,
        n_vertices=n,
        algorithm_used="edmonds_networkx",
        is_planar_asserted=is_planar_asserted,
        complexity_class=(
            "O(n^3) generic (v0.3.0a4 API stub; Klein O(n^{3/2}) is future work)"
        ),
    )
