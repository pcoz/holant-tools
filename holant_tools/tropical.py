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
from typing import List, Optional, Sequence, Tuple


__all__ = [
    "hungarian_min_cost",
    "detect_bipartite_block_structure",
    "extract_bipartite_cost_matrix",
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

    # 1-indexed dual potentials and assignment arrays (the Jonker-Volgenant
    # convention; row/col 0 is a sentinel).
    u = [0.0] * (n + 1)
    v = [0.0] * (n + 1)
    p = [0] * (n + 1)  # p[j] = row currently assigned to column j (0 = unassigned)
    way = [0] * (n + 1)

    for i in range(1, n + 1):
        p[0] = i
        j0 = 0
        minv = [INF] * (n + 1)
        used = [False] * (n + 1)

        while p[j0] != 0:
            used[j0] = True
            i0 = p[j0]
            delta = INF
            j1 = -1
            for j in range(1, n + 1):
                if not used[j]:
                    cur = cost[i0 - 1][j - 1] - u[i0] - v[j]
                    if cur < minv[j]:
                        minv[j] = cur
                        way[j] = j0
                    if minv[j] < delta:
                        delta = minv[j]
                        j1 = j

            if delta == INF:
                # No augmenting path -> no perfect matching exists.
                return INF, _build_assignment(p, n)

            for j in range(n + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    minv[j] -= delta

            j0 = j1

        # Augment along the path found.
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
