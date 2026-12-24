"""Automatic Kasteleyn-orientation construction for planar graphs.

A *Kasteleyn orientation* of an embedded planar graph is an orientation of its
edges such that every interior face has an odd number of clockwise-oriented
edges when traversed counterclockwise. Kasteleyn 1963 (and the FKT theorem)
established that the Pfaffian of the resulting skew-symmetric matrix equals
the perfect-matching count of the graph (up to sign).

This module constructs such an orientation from a planar embedding given as
a *rotation system*: for each vertex, the cyclic counterclockwise order of
its incident edges.

The algorithm:

  1. Enumerate the faces of the embedding from the rotation system using the
     standard "next edge in face" rule.
  2. Pick an outer face (we default to the largest face).
  3. Orient each edge arbitrarily (lower-index vertex -> higher-index vertex).
  4. Compute initial parity of each face (number of CCW-traversed edges that
     are against their orientation, mod 2).
  5. Build the dual graph (faces as nodes, edges as connections between
     adjacent faces).
  6. Construct a spanning tree of the dual graph rooted at the outer face.
  7. Traverse the spanning tree in reverse-BFS order (leaves first). For each
     non-root face whose interior-face parity is wrong (we want odd), flip
     the edge connecting that face to its parent in the dual tree. This
     flip toggles the parity of both the face and its parent.
  8. After traversal, all interior faces have odd parity (the outer face's
     parity is "free" by Euler's formula).
  9. Return the skew-symmetric matrix from the final orientation.

Worked example. For the 4-cycle on vertices 1, 2, 3, 4 in CCW order, the
rotation system is:

    {1: [2, 4], 2: [3, 1], 3: [4, 2], 4: [1, 3]}

The algorithm constructs an orientation whose Pfaffian equals 2, the number
of perfect matchings of the 4-cycle. See tests in tests/test_holant_tools.py.

Weights. With `weights` (a mapping from an edge to its weight) the entry of
each edge is its weight with the orientation's sign, and the Pfaffian is
the weighted count: the sum over perfect matchings of the product of the
weights of the edges used.

Sign. A Kasteleyn orientation fixes the Pfaffian up to one overall sign,
which turns on the order of the vertices and on which edges the algorithm
happened to turn. `kasteleyn_orient` normalises the orientation so that
every perfect matching counts with a plus sign: the Pfaffian of the
unweighted matrix is the number of perfect matchings itself, not minus it,
and the same on every run. `positive=False` skips the normalising and
leaves the sign as it falls. See `kasteleyn_orient`.

Pieces. A network in two or more pieces is oriented piece by piece. The
Pfaffian of the whole is then the product of the pieces' counts.

References:
  - Kasteleyn 1963 (introduction of the Pfaffian orientation).
  - Galluccio-Loebl 1999 (general bounded-genus extension).
  - Cimasoni-Reshetikhin 2007 (modern treatment via spin structures).
"""

from __future__ import annotations
from collections import deque
from dataclasses import dataclass
from typing import Any, Dict, List, Sequence, Tuple

from sympy import Matrix


# ---------------------------------------------------------------------------
# Face enumeration
# ---------------------------------------------------------------------------

DirectedEdge = Tuple[Any, Any]
Face = Tuple[DirectedEdge, ...]


def _enumerate_faces(
    rotation_system: Dict[Any, List[Any]],
    edges: Sequence[Tuple[Any, Any]],
    ordered: bool = False,
) -> List[Face]:
    """Enumerate faces of a planar embedding from a rotation system.

    Rotation system convention: rotation_system[v] is the list of v's
    neighbors in counterclockwise order around v.

    Face-walk rule: from directed edge (u, v), at v find u in v's rotation;
    the next directed edge is (v, prev) where prev is the neighbor immediately
    BEFORE u in CCW order (i.e., immediately clockwise from u at v).
    This traces the face to the LEFT of (u, v) when walking u -> v.

    Order of the faces. With `ordered=False` each face is started from
    whichever unused directed edge a Python set yields first. That order
    turns on how the labels hash, and for string labels it differs from
    one run of Python to the next. With `ordered=True` each face is started
    from the first unused directed edge in the order of `edges` (each edge
    as given, then reversed), so the faces come in the same order on every
    run. The set of faces is the same either way.
    """
    if ordered:
        pending: Dict[DirectedEdge, None] = {}
        for u, v in edges:
            pending[(u, v)] = None
            pending[(v, u)] = None
        ordered_faces: List[Face] = []
        for start in list(pending):
            if start not in pending:
                continue
            walk: List[DirectedEdge] = []
            cur = start
            while cur in pending:
                del pending[cur]
                walk.append(cur)
                u, v = cur
                v_neighbors = rotation_system[v]
                if u not in v_neighbors:
                    raise ValueError(
                        f"rotation_system at {v} = {v_neighbors} does not contain {u}; "
                        f"rotation system inconsistent with edges"
                    )
                idx = v_neighbors.index(u)
                cur = (v, v_neighbors[(idx - 1) % len(v_neighbors)])
            ordered_faces.append(tuple(walk))
        return ordered_faces

    directed_edges = set()
    for u, v in edges:
        directed_edges.add((u, v))
        directed_edges.add((v, u))

    faces: List[Face] = []
    remaining = set(directed_edges)
    while remaining:
        start = next(iter(remaining))
        face: List[DirectedEdge] = []
        cur = start
        while cur in remaining:
            remaining.remove(cur)
            face.append(cur)
            u, v = cur
            v_neighbors = rotation_system[v]
            if u not in v_neighbors:
                raise ValueError(
                    f"rotation_system at {v} = {v_neighbors} does not contain {u}; "
                    f"rotation system inconsistent with edges"
                )
            idx = v_neighbors.index(u)
            prev_neighbor = v_neighbors[(idx - 1) % len(v_neighbors)]
            cur = (v, prev_neighbor)
        faces.append(tuple(face))
    return faces


def _face_size(face: Face) -> int:
    return len(face)


def _select_outer_face(faces: List[Face]) -> int:
    """Pick the index of the outer face. Default heuristic: the largest face."""
    return max(range(len(faces)), key=lambda i: _face_size(faces[i]))


# ---------------------------------------------------------------------------
# Orientation and parity
# ---------------------------------------------------------------------------

def _initial_orientation(edges: Sequence[Tuple[Any, Any]], vertex_index: Dict[Any, int]) -> Dict[Tuple[Any, Any], int]:
    """Initial orientation: each undirected edge {u, v} oriented as the directed
    pair with smaller vertex_index first.

    Returns a dict: undirected_edge_key -> orientation_sign where the key is the
    canonical tuple (min, max) and the sign is +1 (default: min -> max).
    Edge flips negate the sign.
    """
    orient: Dict[Tuple[Any, Any], int] = {}
    for u, v in edges:
        if vertex_index[u] < vertex_index[v]:
            orient[(u, v)] = +1   # u -> v
        else:
            orient[(v, u)] = +1   # v -> u
    return orient


def _edge_key(u, v, vertex_index):
    """Canonical undirected-edge key (smaller-index, larger-index)."""
    if vertex_index[u] < vertex_index[v]:
        return (u, v)
    return (v, u)


def _directed_against_orientation(
    de: DirectedEdge,
    orient: Dict[Tuple[Any, Any], int],
    vertex_index: Dict[Any, int],
) -> bool:
    """Is the directed edge `de` traversed AGAINST the current orientation?"""
    u, v = de
    key = _edge_key(u, v, vertex_index)
    sign = orient[key]
    # sign +1 means key[0] -> key[1] (i.e., the lower-index vertex points to higher).
    # de is against orientation iff (de == key reversed and sign +1) or (de == key and sign -1).
    if de == key:
        return sign == -1
    else:
        return sign == +1


def _face_parity(
    face: Face,
    orient: Dict[Tuple[Any, Any], int],
    vertex_index: Dict[Any, int],
) -> int:
    """Number of CCW-traversed edges against orientation, mod 2.

    For a Kasteleyn orientation, every interior face must have this parity
    equal to 1 (odd).
    """
    count = 0
    for de in face:
        if _directed_against_orientation(de, orient, vertex_index):
            count += 1
    return count % 2


# ---------------------------------------------------------------------------
# Dual graph + spanning tree
# ---------------------------------------------------------------------------

def _build_dual_adjacency(
    faces: List[Face],
    vertex_index: Dict[Any, int],
) -> Dict[int, List[Tuple[int, Tuple[Any, Any]]]]:
    """For each face index, list of (neighbor face index, canonical edge key).

    Two faces are adjacent in the dual if they share an edge of the primal.
    Each undirected edge of the primal borders exactly two faces.
    """
    # Map canonical edge key -> list of face indices that contain it.
    edge_to_faces: Dict[Tuple[Any, Any], List[int]] = {}
    for fi, face in enumerate(faces):
        for de in face:
            key = _edge_key(de[0], de[1], vertex_index)
            edge_to_faces.setdefault(key, []).append(fi)

    dual_adj: Dict[int, List[Tuple[int, Tuple[Any, Any]]]] = {fi: [] for fi in range(len(faces))}
    for key, face_list in edge_to_faces.items():
        if len(face_list) != 2:
            raise ValueError(
                f"edge {key} borders {len(face_list)} faces (expected 2); "
                f"the planar embedding may be inconsistent"
            )
        f0, f1 = face_list
        dual_adj[f0].append((f1, key))
        dual_adj[f1].append((f0, key))
    return dual_adj


def _dual_spanning_tree(
    dual_adj: Dict[int, List[Tuple[int, Tuple[Any, Any]]]],
    root: int,
) -> Tuple[Dict[int, int], Dict[int, Tuple[Any, Any]], List[int]]:
    """BFS spanning tree of the dual graph rooted at `root`.

    Returns:
      parent: face_idx -> parent_face_idx (root maps to root).
      parent_edge: face_idx -> the primal edge connecting to parent.
      bfs_order: BFS visit order (root first).
    """
    parent: Dict[int, int] = {root: root}
    parent_edge: Dict[int, Tuple[Any, Any]] = {}
    bfs_order: List[int] = [root]
    queue = deque([root])
    while queue:
        f = queue.popleft()
        for nb, edge_key in dual_adj[f]:
            if nb in parent:
                continue
            parent[nb] = f
            parent_edge[nb] = edge_key
            bfs_order.append(nb)
            queue.append(nb)
    return parent, parent_edge, bfs_order


# ---------------------------------------------------------------------------
# The list of lines
# ---------------------------------------------------------------------------

def _distinct_lines(edges: Sequence[Tuple[Any, Any]]) -> List[Tuple[Any, Any]]:
    """Each line of `edges` once, as first given. A list may name a line
    twice, or both ways round; it is one line all the same."""
    seen = set()
    out: List[Tuple[Any, Any]] = []
    for u, v in edges:
        key = frozenset((u, v))
        if key not in seen:
            seen.add(key)
            out.append((u, v))
    return out


def _check_no_line_left_out(
    routine: str,
    lines: Sequence[Tuple[Any, Any]],
    rotation_system: Dict[Any, List[Any]],
) -> None:
    """Refuse a list of lines that leaves out lines the rotation system
    has. The faces are traced through the rotation system, so the two must
    name the same lines; with some left out the faces traced are not those
    of the graph given."""
    listed = {frozenset((u, v)) for u, v in lines}
    missing: List[Tuple[Any, Any]] = []
    seen = set()
    for u, neighbours in rotation_system.items():
        for v in neighbours:
            key = frozenset((u, v))
            if key not in listed and key not in seen:
                seen.add(key)
                missing.append((u, v))
    if missing:
        raise ValueError(
            f"{routine}: the list of edges leaves out {len(missing)} line(s) "
            f"that the rotation system has, for example {missing[0]!r}. The "
            f"edges and the rotation system must name the same lines."
        )


# ---------------------------------------------------------------------------
# Pieces
# ---------------------------------------------------------------------------

def _edge_pieces(
    vertices: Sequence[Any],
    edges: Sequence[Tuple[Any, Any]],
) -> Tuple[int, List[List[Tuple[Any, Any]]]]:
    """The connected pieces of a graph.

    Returns (number of pieces, edge lists). The number counts every piece,
    a vertex with no edges included. The edge lists are those of the
    pieces that have edges, each in the order of `edges`, the pieces in
    the order of their first edge.
    """
    parent: Dict[Any, Any] = {v: v for v in vertices}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for u, v in edges:
        for w in (u, v):
            if w not in parent:
                parent[w] = w
        ru, rv = find(u), find(v)
        if ru != rv:
            parent[ru] = rv
    groups: Dict[Any, List[Tuple[Any, Any]]] = {}
    for u, v in edges:
        groups.setdefault(find(u), []).append((u, v))
    roots = {find(v) for v in parent}
    return len(roots), list(groups.values())


# ---------------------------------------------------------------------------
# Weights and sign
# ---------------------------------------------------------------------------

def _edge_weight_table(
    edges: Sequence[Tuple[Any, Any]],
    weights,
    vertex_index: Dict[Any, int],
) -> Dict[Tuple[Any, Any], Any]:
    """The caller's `weights` keyed by canonical edge (see `_edge_key`).

    `weights` maps an edge, written (u, v) or (v, u), to its weight. An edge
    it does not name weighs 1. Refused with ValueError: a key that is not an
    edge of the graph, an edge given both ways round with two different
    weights, and a weight that is not a finite number. Numbers are read by
    the library's one rule for weights (see `_checked_weight`).
    """
    table: Dict[Tuple[Any, Any], Any] = {}
    if weights is None:
        return table
    edge_keys = {_edge_key(u, v, vertex_index) for u, v in edges}
    for pair, w in weights.items():
        try:
            u, v = pair
            key = _edge_key(u, v, vertex_index)
        except (TypeError, ValueError, KeyError):
            raise ValueError(
                f"weights: {pair!r} is not a pair of vertices of the graph"
            )
        if key not in edge_keys:
            raise ValueError(
                f"weights: {pair!r} is not an edge of the graph"
            )
        w = _checked_weight(w, pair)
        if key in table and table[key] != w:
            raise ValueError(
                f"weights: edge {pair!r} is given two different weights, "
                f"{table[key]!r} and {w!r}"
            )
        table[key] = w
    return table


def _checked_weight(w, pair):
    """One weight, by the library's one rule (`exact_number` in
    `holant_tools._exact`), as sympy holds it: a sympy Integer or Rational
    for a number, the expression itself for a symbol or exact expression."""
    from sympy import Integer, Rational
    from ._exact import exact_number
    value = exact_number(w, f"weights: the weight of edge {pair!r}", symbols=True)
    if hasattr(value, "numerator") and not hasattr(value, "atoms"):
        if value.denominator == 1:
            return Integer(value.numerator)
        return Rational(value.numerator, value.denominator)
    return value


def _oriented_matrix(
    n: int,
    orient: Dict[Tuple[Any, Any], int],
    vertex_index: Dict[Any, int],
    weight_table: Dict[Tuple[Any, Any], Any],
    flip_first_vertex: bool = False,
) -> Matrix:
    """The skew-symmetric matrix of an orientation, with weights.

    `flip_first_vertex` turns every edge at the vertex of index 0, which
    changes the sign of the Pfaffian and leaves every face's parity as it
    was.
    """
    M = Matrix.zeros(n, n)
    for key, sign in orient.items():
        u, v = key   # convention: key[0] -> key[1] when sign = +1
        i = vertex_index[u]
        j = vertex_index[v]
        value = sign
        if flip_first_vertex and (i == 0 or j == 0):
            value = -value
        w = weight_table.get(key)
        if w is not None:
            value = value * w
        M[i, j] = value
        M[j, i] = -value
    return M


def find_perfect_matching(
    vertices: Sequence[Any],
    edges: Sequence[Tuple[Any, Any]],
):
    """Find one perfect matching of a graph, or say there is none.

    Works for any graph, bipartite or not (Edmonds' blossom method). It
    starts from a greedy matching, so on ordinary networks few augmenting
    searches are left to do. Written in plain Python; it needs no other
    package.

    Args:
        vertices: the vertex labels, each once.
        edges: (u, v) pairs of those labels. A line named twice, or both
            ways round, is one line.

    Returns:
        A dict that maps every vertex to its partner, or None if the graph
        has no perfect matching (an odd number of vertices included). For
        no vertices, the empty dict.

    The result depends on the order of `vertices` and `edges` and on
    nothing else, so it is the same on every run.

    Raises:
        ValueError for a vertex listed more than once, an edge that is not
            a pair, an edge to something not among the vertices, and an
            edge from a vertex to itself.
    """
    vertices = list(vertices)
    index: Dict[Any, int] = {}
    for i, v in enumerate(vertices):
        if v in index:
            raise ValueError(
                f"find_perfect_matching: vertex {v!r} is listed more than once"
            )
        index[v] = i
    adj: List[List[int]] = [[] for _ in vertices]
    seen = set()
    for edge in edges:
        try:
            u, v = edge
        except (TypeError, ValueError):
            raise ValueError(
                f"find_perfect_matching: {edge!r} is not a pair of vertices"
            )
        for w in (u, v):
            if w not in index:
                raise ValueError(
                    f"find_perfect_matching: edge {edge!r} names {w!r}, which "
                    f"is not among the vertices"
                )
        if u == v:
            raise ValueError(
                f"find_perfect_matching: edge {edge!r} joins a vertex to itself"
            )
        i, j = index[u], index[v]
        if (i, j) not in seen:
            seen.add((i, j))
            seen.add((j, i))
            adj[i].append(j)
            adj[j].append(i)
    mate = _perfect_matching_by_index(len(vertices), adj)
    if mate is None:
        return None
    return {vertices[i]: vertices[mate[i]] for i in range(len(vertices))}


def _perfect_matching_by_index(n: int, adj: List[List[int]]):
    """`mate` (a list, mate[i] = partner of i) for a perfect matching of
    the graph on 0..n-1 with adjacency lists `adj`, or None if there is
    none. Edmonds' blossom method from a greedy start."""
    if n % 2:
        return None
    mate = [-1] * n
    for v in range(n):
        if mate[v] < 0:
            for u in adj[v]:
                if mate[u] < 0:
                    mate[v] = u
                    mate[u] = v
                    break

    def augmenting_path(root: int):
        """Breadth-first search for an augmenting path from `root`, with
        odd cycles (blossoms) shrunk as they are met. Returns (end, parent)
        or (-1, parent)."""
        used = [False] * n
        parent = [-1] * n
        base = list(range(n))
        used[root] = True
        queue = [root]
        head = 0
        while head < len(queue):
            v = queue[head]
            head += 1
            for to in adj[v]:
                if base[v] == base[to] or mate[v] == to:
                    continue
                if to == root or (mate[to] != -1 and parent[mate[to]] != -1):
                    # An odd cycle. Find its base and shrink it.
                    seen = set()
                    a = v
                    while True:
                        a = base[a]
                        seen.add(a)
                        if mate[a] == -1:
                            break
                        a = parent[mate[a]]
                    b = to
                    while True:
                        b = base[b]
                        if b in seen:
                            break
                        b = parent[mate[b]]
                    current = b
                    in_blossom = set()
                    for start, child in ((v, to), (to, v)):
                        x = start
                        while base[x] != current:
                            in_blossom.add(base[x])
                            in_blossom.add(base[mate[x]])
                            parent[x] = child
                            child = mate[x]
                            x = parent[mate[x]]
                    for i in range(n):
                        if base[i] in in_blossom:
                            base[i] = current
                            if not used[i]:
                                used[i] = True
                                queue.append(i)
                elif parent[to] == -1:
                    parent[to] = v
                    if mate[to] == -1:
                        return to, parent
                    used[mate[to]] = True
                    queue.append(mate[to])
        return -1, parent

    for root in range(n):
        if mate[root] != -1:
            continue
        end, parent = augmenting_path(root)
        if end == -1:
            # No augmenting path from a free vertex: no perfect matching.
            return None
        v = end
        while v != -1:
            pv = parent[v]
            nxt = mate[pv]
            mate[v] = pv
            mate[pv] = v
            v = nxt
    return mate


def _matching_term_sign(mate: List[int], entry) -> int:
    """The sign with which one perfect matching enters a Pfaffian.

    The Pfaffian of a skew matrix K is the sum over perfect matchings of
    sgn(pi) * prod K[i_k][j_k], where pi is the permutation
    (i_1, j_1, i_2, j_2, ...) of the vertices. Here each pair is written
    with i_k < j_k and the pairs in order of i_k; `entry(i, j)` gives the
    sign (+1 or -1) of K[i][j].
    """
    n = len(mate)
    order: List[int] = []
    sign = 1
    for i in range(n):
        j = mate[i]
        if i < j:
            order.append(i)
            order.append(j)
            if entry(i, j) < 0:
                sign = -sign
    # Parity of the permutation `order`, by its cycles.
    seen = [False] * n
    for start in range(n):
        if seen[start]:
            continue
        length = 0
        k = start
        while not seen[k]:
            seen[k] = True
            k = order[k]
            length += 1
        if length % 2 == 0:
            sign = -sign
    return sign


def _pfaffian_of_rows(rows: List[List[int]]) -> int:
    """Exact Pfaffian of a whole-number skew matrix given as nested lists.

    Uses the modular routine where numpy is to hand, and the exact rational
    routine otherwise. Both are exact.
    """
    try:
        import numpy  # noqa: F401
        from .planar_pfaffian import exact_planar_pfaffian
    except ImportError:
        from .holant import pfaffian
        return int(pfaffian(Matrix(rows)))
    return int(exact_planar_pfaffian(rows))


def _orientation_is_negative(
    n: int,
    orient: Dict[Tuple[Any, Any], int],
    vertex_index: Dict[Any, int],
) -> bool:
    """True if the perfect matchings enter the Pfaffian of this Kasteleyn
    orientation with a minus sign.

    Every perfect matching of a Kasteleyn-oriented planar graph enters with
    one and the same sign, so the sign of one of them settles it. One is
    found by `_perfect_matching_by_index`; no Pfaffian is evaluated. With no
    perfect matching the Pfaffian is 0 for every weighting and the answer
    is False.
    """
    adj: List[List[int]] = [[] for _ in range(n)]
    sign_of: Dict[Tuple[int, int], int] = {}
    for (u, v), sign in orient.items():
        i, j = vertex_index[u], vertex_index[v]
        adj[i].append(j)
        adj[j].append(i)
        sign_of[(i, j)] = sign
        sign_of[(j, i)] = -sign
    mate = _perfect_matching_by_index(n, adj)
    if mate is None:
        return False
    return _matching_term_sign(mate, lambda i, j: sign_of[(i, j)]) < 0


# ---------------------------------------------------------------------------
# Top-level: kasteleyn_orient
# ---------------------------------------------------------------------------

def kasteleyn_orient(
    vertices: Sequence[Any],
    edges: Sequence[Tuple[Any, Any]],
    rotation_system: Dict[Any, List[Any]],
    outer_face_index: int = None,
    weights=None,
    positive: bool = True,
) -> Matrix:
    """Build a Kasteleyn-oriented skew-symmetric matrix from a planar embedding.

    Args:
        vertices: sequence of vertex labels. The order determines the row /
            column index of the returned matrix.
        edges: list of (u, v) undirected edges. A line named twice, or
            both ways round, is one line. The list must name every line
            the rotation system has; one that leaves lines out raises
            ValueError.
        rotation_system: dict vertex -> list of neighbors in CCW cyclic order.
        outer_face_index: optional index of the outer face within the enumerated
            faces. If None, the largest face is selected (heuristic). For a
            network in one piece only.
        weights: optional mapping from an edge, written (u, v) or (v, u), to
            its weight. An edge it does not name weighs 1. Numbers follow
            the library's one rule for weights (`exact_number` in
            `holant_tools._exact`; the guide, section 3.7): whole numbers
            and fractions exactly; a float of any kind as the exact value
            it stores, with an `InexactInputWarning` if that is not whole;
            a `Decimal` as its own value; nan, infinities, strings,
            booleans and `None` refused with ValueError. A symbol or an
            exact sympy expression is also taken.
        positive: if True (the default), the orientation is normalised so
            that every perfect matching counts with a plus sign, and the
            matrix is the same on every run. If False, that step is
            skipped. See "Sign" below for what is then given up.

    Returns:
        A sympy Matrix M of shape (n, n), skew-symmetric. Without weights,
        M[i, j] = +1 if the Kasteleyn orientation has an edge
        vertices[i] -> vertices[j], M[i, j] = -1 if vertices[j] ->
        vertices[i], else 0. With weights, the entry of an edge is its
        weight times that sign.

        For a planar graph, Pf(M) is the number of perfect matchings.
        With weights, Pf(M) is the weighted count: the sum over perfect
        matchings of the product of the weights of the edges used. That
        holds for weights of any sign; with weights of mixed sign the
        weighted count may itself be negative, and Pf(M) is then negative.

        A graph with no edges gives the zero matrix (the 0 x 0 matrix for
        no vertices, whose Pfaffian is 1).

    Sign. A Kasteleyn orientation gives the count up to one overall sign,
    which turns on the order of `vertices` and on which edges the
    algorithm turned.

      - `positive=True` (the default) fixes the sign by this convention:
        every perfect matching contributes +1 to the Pfaffian of the
        unweighted matrix. So Pf(M) is the count itself, and with weights
        the weighted count, sign included. The faces are enumerated in the
        order of `edges`, so the matrix is the same on every run. The sign
        is learnt from one perfect matching, found by
        `find_perfect_matching`: all perfect matchings of a Kasteleyn
        orientation enter with one sign, so the sign of one term settles
        it. No Pfaffian is evaluated. On a 40 by 40 grid (1,600 vertices)
        the whole call takes about a tenth of a second, as it does with
        `positive=False`. A graph with no perfect matching needs no
        normalising: its Pfaffian is 0 for every weighting, and the
        matrix is returned as the algorithm left it.
      - `positive=False` skips the search for a matching. The saving is
        small. The caller gives up two things.
        The sign of Pf(M) is then as the algorithm happens to leave it, so
        only |Pf(M)| is the count, and with weights of mixed sign the sign
        of the weighted count is lost. And the faces are started from
        whichever edge a Python set yields first, so for labels whose
        hash differs between runs of Python (strings) the sign, and the
        matrix, can differ from one run to the next on the same input.
        The size of the Pfaffian never differs. Take `abs` of the result.

    Pieces. The graph may be in two or more pieces. Each piece is oriented
    by itself, with its own outer face, and the Pfaffian of the whole
    matrix is the product of the pieces' counts (0 if any piece has an
    odd number of vertices).

    Flat drawings only. The rotation system must describe a planar
    embedding of each piece, and this is checked: the faces of each piece
    are traced, and by Euler's formula points less lines plus faces must
    be 2. A drawing that needs handles (a torus grid, a planar graph drawn
    with a crossing) raises ValueError naming the genus found. Use
    `kasteleyn_orient_genus_g` for such a drawing.

    Raises:
        ValueError if the rotation system is inconsistent with the edge list
        (e.g., an edge {u, v} where u is missing from rotation_system[v]);
        if the list of edges leaves out lines the rotation system has;
        if the drawing of any piece is not flat; if `weights` names a pair
        that is not an edge, gives one edge two different weights, or holds
        a weight of `None`, nan or infinity; or if `outer_face_index` is
        given for a graph in more than one piece.
    """
    vertex_index = {v: i for i, v in enumerate(vertices)}
    n = len(vertices)
    edges = _distinct_lines(edges)
    weight_table = _edge_weight_table(edges, weights, vertex_index)
    _check_no_line_left_out("kasteleyn_orient", edges, rotation_system)

    if len(edges) == 0:
        # No lines: nothing to orient.
        return Matrix.zeros(n, n)

    # 1. Initial orientation.
    orient = _initial_orientation(edges, vertex_index)

    # The pieces of the graph. Each is oriented by itself: its faces, its
    # own outer face, its own dual tree.
    _, pieces = _edge_pieces(vertices, edges)
    if len(pieces) > 1 and outer_face_index is not None:
        raise ValueError(
            f"kasteleyn_orient: outer_face_index is for a graph in one "
            f"piece; this graph has {len(pieces)} pieces with edges. Leave "
            f"it out and each piece takes its largest face."
        )

    for piece_edges in pieces:
        # 2. Face enumeration from the rotation system.
        faces = _enumerate_faces(rotation_system, piece_edges, ordered=positive)

        # 2b. The drawing of this piece must be flat: by Euler's formula,
        #     points less lines plus faces is 2 on the plane.
        piece_points = set()
        for u, v in piece_edges:
            piece_points.add(u)
            piece_points.add(v)
        euler = len(piece_points) - len(piece_edges) + len(faces)
        if euler != 2:
            if (2 - euler) % 2 == 0 and euler < 2:
                found = f"it needs {(2 - euler) // 2} handle(s) (genus {(2 - euler) // 2})"
            else:
                found = f"points less lines plus faces is {euler}, not 2"
            raise ValueError(
                f"kasteleyn_orient: the drawing is not flat: {found}. "
                f"{len(piece_points)} points, {len(piece_edges)} lines, "
                f"{len(faces)} faces"
                + (f", in the piece that holds {piece_edges[0][0]!r}" if len(pieces) > 1 else "")
                + ". A Kasteleyn orientation of this kind is for a planar "
                "embedding only, and the Pfaffian of anything it returned "
                "would not be the count. For a drawing on a surface with "
                "handles use genus_from_rotation_system and "
                "kasteleyn_orient_genus_g."
            )

        # 3. Outer face.
        outer = outer_face_index
        if outer is None:
            outer = _select_outer_face(faces)

        # 4. Compute parity of each face.
        parity = {fi: _face_parity(faces[fi], orient, vertex_index) for fi in range(len(faces))}

        # 5. Build dual graph + spanning tree rooted at outer face.
        dual_adj = _build_dual_adjacency(faces, vertex_index)
        parent, parent_edge, bfs_order = _dual_spanning_tree(dual_adj, outer)

        # 6. Traverse in REVERSE BFS order (leaves first). For each non-root face f
        #    with parity 0 (we want 1 for interior faces), flip the parent edge.
        #    Flipping changes parity of both f and parent.
        for f in reversed(bfs_order):
            if f == outer:
                continue  # outer face's parity is free
            if parity[f] == 0:  # want 1 (odd) for interior
                key = parent_edge[f]
                orient[key] *= -1
                parity[f] ^= 1
                parity[parent[f]] ^= 1

        # 7. Sanity check: every interior face should now have odd parity.
        for fi in range(len(faces)):
            if fi == outer:
                continue
            if parity[fi] != 1:
                raise RuntimeError(
                    f"Kasteleyn-orientation algorithm failed: interior face {fi} "
                    f"has parity {parity[fi]} (expected 1). This indicates a bug "
                    f"or a non-planar input."
                )

    # 8. The sign. Every perfect matching has the same sign in the Pfaffian
    #    of the unweighted matrix; if that sign is minus, turn every edge at
    #    the first vertex.
    flip = False
    if positive and n % 2 == 0:
        flip = _orientation_is_negative(n, orient, vertex_index)

    # 9. Build the skew-symmetric matrix.
    return _oriented_matrix(
        n, orient, vertex_index, weight_table, flip_first_vertex=flip,
    )


# ---------------------------------------------------------------------------
# v0.4 (alpha') -- genus-g Kasteleyn orientation construction
# ---------------------------------------------------------------------------
#
# For a graph G cellularly embedded on Sigma_g via a rotation system,
# kasteleyn_orient_genus_g returns 2^{2g} Kasteleyn-oriented antisymmetric
# matrices indexed by spin structures theta in (Z/2)^{2g}. These are
# precisely the matrices that holant_genus_g(matrices, g) expects as input.
#
# Status by genus:
#   - g = 0 (planar):  wraps kasteleyn_orient above. Returns {(): matrix}.
#   - g >= 1:          one construction for every number of handles:
#                      base orientation, symplectic basis, dual cocycles,
#                      4^g twists, alignment of the labels with the Arf
#                      signs. `iter_kasteleyn_orient_genus_g` gives the
#                      matrices one at a time.

from typing import Dict as _Dict, Iterator as _Iterator, Tuple as _Tuple

# Spin-structure tuple matching the convention in holant.py.
SpinStructure = _Tuple[int, ...]


@dataclass
class BaseKasteleynOrientation:
    """Output of base_kasteleyn_orientation_genus_g.

    A "base orientation" is a Kasteleyn-like orientation that fixes F-1
    face parities to odd (= 1). On a closed surface (genus >= 1), one
    face (the dual-tree root) is left with whatever parity the global
    parity constraint forces: by `sum_f parity(f) = E (mod 2)`, the
    root face has parity `(E - (F - 1)) mod 2`.

    This is the prerequisite for step 3 of the genus-g Kasteleyn
    construction (spin-structure twists): the 2^{2g} twist orientations
    each correct the root face's parity differently while introducing
    sign twists along homology generators.

    Attributes:
        matrix: the skew-symmetric ±1 matrix from the orientation.
        root_face_index: index of the face whose parity was left "free"
            (the dual-tree root in the construction).
        root_face_parity: 0 or 1; the parity of the root face after the
            algorithm. For planar (genus 0), this is always 1 (the
            "outer face" sanity check; in planar all F faces are odd).
            For genus >= 1, this is `(E - (F-1)) mod 2`.
        face_parities: list of length F giving the final parity of each
            face. Should be all 1 except possibly the root face.
        faces: list of face cycles (lists of darts) -- the face
            enumeration used by the algorithm. Useful for downstream
            twist constructions.
    """

    matrix: Matrix
    root_face_index: int
    root_face_parity: int
    face_parities: List[int]
    faces: List[Face]


def base_kasteleyn_orientation_genus_g(
    vertices: Sequence[Any],
    edges: Sequence[Tuple[Any, Any]],
    rotation_system: Dict[Any, List[Any]],
    root_face_index: int = None,
) -> "BaseKasteleynOrientation":
    """Build a base Kasteleyn-like orientation on a graph cellularly embedded
    on an arbitrary orientable surface.

    Generalises `kasteleyn_orient` to closed surfaces: on Σ_g the dual-tree-
    fixup algorithm makes F-1 faces have odd parity, with one face (the
    dual-tree root) carrying whatever parity the global constraint
    `sum_f parity(f) = E (mod 2)` forces.

    For genus 0 (planar input), this is the same algorithm as
    `kasteleyn_orient` (the root face becomes the "outer face"; all F
    faces end up odd because `E ≡ F mod 2` for planar graphs via Euler's
    formula V - E + F = 2). The faces are enumerated in the order of
    `edges`, so the matrix is the same on every run; it can differ from
    the matrix of `kasteleyn_orient` by the turning of all edges at some
    vertices.

    For genus >= 1, the root face's parity is `(E - (F-1)) mod 2`, which
    may or may not be 1. The spin-structure twist construction (step 3
    of the full Kasteleyn algorithm) uses the homology generators to
    correct this.

    Args:
        vertices, edges, rotation_system: as in kasteleyn_orient.
        root_face_index: optional index of the face to use as dual-tree
            root. Default selects the largest face (heuristic).

    Returns:
        BaseKasteleynOrientation with the matrix, root face info, and
        final parity vector.

    Raises:
        ValueError on inconsistent rotation system / edges, and for a
            graph in two or more pieces (a vertex with no edges is a
            piece).
    """
    vertex_index = {v: i for i, v in enumerate(vertices)}
    n = len(vertices)

    edges = _distinct_lines(edges)
    _check_no_line_left_out(
        "base_kasteleyn_orientation_genus_g", edges, rotation_system)
    count, _ = _edge_pieces(vertices, edges)
    if count > 1:
        raise ValueError(
            f"base_kasteleyn_orientation_genus_g: the graph is in {count} "
            f"pieces. A base orientation has one root face and is for a "
            f"graph in one piece. Orient each piece by itself."
        )

    # 1. Initial orientation.
    orient = _initial_orientation(edges, vertex_index)

    # 2. Face enumeration from the rotation system, in the order of `edges`.
    faces = _enumerate_faces(rotation_system, edges, ordered=True)
    F = len(faces)
    E = len(edges)

    # 3. Pick the dual-tree root.
    if root_face_index is None:
        root_face_index = _select_outer_face(faces)

    # 4. Compute parity of each face under the initial orientation.
    parity = {
        fi: _face_parity(faces[fi], orient, vertex_index)
        for fi in range(F)
    }

    # 5. Build dual graph + spanning tree rooted at the chosen face.
    dual_adj = _build_dual_adjacency(faces, vertex_index)
    parent, parent_edge, bfs_order = _dual_spanning_tree(
        dual_adj, root_face_index,
    )

    # 6. Reverse-BFS: fix parities by flipping parent dual-tree edges.
    for f in reversed(bfs_order):
        if f == root_face_index:
            continue
        if parity[f] == 0:  # want odd (1) on F-1 faces
            key = parent_edge[f]
            orient[key] *= -1
            parity[f] ^= 1
            parity[parent[f]] ^= 1

    # 7. Build the skew-symmetric matrix.
    M = _oriented_matrix(n, orient, vertex_index, {})

    # 8. Final parity vector (in face-index order).
    face_parities = [parity[fi] for fi in range(F)]

    # 9. Sanity: F-1 of the non-root faces should be odd.
    non_root_odd_count = sum(
        1 for fi in range(F)
        if fi != root_face_index and face_parities[fi] == 1
    )
    if non_root_odd_count != F - 1:
        raise RuntimeError(
            f"base orientation algorithm failed: expected {F - 1} non-root "
            f"faces to be odd-parity, got {non_root_odd_count}. This is a "
            f"bug or a non-cellular rotation system."
        )

    # 10. Cross-check: sum_f parity(f) ≡ E (mod 2).
    if sum(face_parities) % 2 != E % 2:
        raise RuntimeError(
            f"parity invariant violated: sum_f parity(f) = "
            f"{sum(face_parities)}, expected E mod 2 = {E % 2} (= {E} mod 2). "
            f"Algorithm bug."
        )

    return BaseKasteleynOrientation(
        matrix=M,
        root_face_index=root_face_index,
        root_face_parity=face_parities[root_face_index],
        face_parities=face_parities,
        faces=faces,
    )


def _genus_g_plan(
    vertices: Sequence[Any],
    edges: Sequence[Tuple[Any, Any]],
    rotation_system: Dict[Any, List[Any]],
    genus: int,
):
    """Everything the 4^g matrices of a surface with g >= 1 handles share.

    Returns (base_rows, twists, shift, flip):
      base_rows: the base orientation as nested lists of +1, -1, 0.
      twists: for k in range(2g), the index pairs (i, j) of the edges on
          which the k-th dual cocycle is 1.
      shift: the label, in (Z/2)^{2g}, of the base orientation among the
          spin structures (see `iter_kasteleyn_orient_genus_g`).
      flip: True if every edge at the first vertex must be turned to make
          the signed sum of the unweighted Pfaffians positive.
    """
    import itertools
    from .genus import symplectic_basis, dual_cocycles
    from .holant import arf_invariant

    base = base_kasteleyn_orientation_genus_g(vertices, edges, rotation_system)
    sb = symplectic_basis(rotation_system)
    if len(sb.cycles) != 2 * genus:
        raise RuntimeError(
            f"genus={genus} expected {2 * genus} symplectic-basis "
            f"cycles, got {len(sb.cycles)}"
        )
    cocycles = dual_cocycles(sb.cycles, rotation_system)

    vertex_index = {v: i for i, v in enumerate(vertices)}
    n = len(vertices)
    base_rows = [[int(base.matrix[i, j]) for j in range(n)] for i in range(n)]
    twists: List[frozenset] = []
    for omega in cocycles:
        pairs = set()
        for edge_key, bit in omega.items():
            if bit:
                u, v = tuple(edge_key)
                i, j = vertex_index[u], vertex_index[v]
                pairs.add((min(i, j), max(i, j)))
        twists.append(frozenset(pairs))

    twog = 2 * genus
    labels = list(itertools.product((0, 1), repeat=twog))

    # The Pfaffian of each of the 4^g unweighted matrices, one at a time.
    # Only the 4^g whole numbers are kept.
    pfs: Dict[SpinStructure, int] = {}
    for t in labels:
        pfs[t] = _pfaffian_of_rows(_twisted_rows(base_rows, twists, t))

    # Alignment. The base orientation is one of the 4^g spin structures,
    # not necessarily the one labelled (0, ..., 0). If it is the one
    # labelled `shift`, the matrix twisted by t carries the Arf sign of
    # t + shift. For the right shift every perfect matching enters the
    # signed sum with one and the same sign, so the sum has size
    # 2^g * (number of perfect matchings). For a wrong shift the matchings
    # enter with signs that depend on their homology class, and the size
    # is no greater; where it is equal, the signs were all one sign after
    # all, and that labelling serves equally. So the shift of greatest size
    # is taken, the first such in the order of `itertools.product`.
    # Labels are held as whole numbers here (bit k is label[k]), so that
    # t + shift is one exclusive-or.
    def as_mask(label) -> int:
        return sum(bit << k for k, bit in enumerate(label))

    arf_sign = [0] * (1 << twog)
    for t in labels:
        arf_sign[as_mask(t)] = arf_invariant(t)
    nonzero = [(as_mask(t), p) for t, p in pfs.items() if p]
    best_shift = (0,) * twog
    best_total = None
    for shift in labels:
        s_mask = as_mask(shift)
        total = 0
        for t_mask, p in nonzero:
            total += arf_sign[t_mask ^ s_mask] * p
        if best_total is None or abs(total) > abs(best_total):
            best_total = total
            best_shift = shift
    flip = best_total is not None and best_total < 0
    return base_rows, twists, best_shift, flip


def _twisted_rows(
    base_rows: List[List[int]],
    twists: List[frozenset],
    label: SpinStructure,
    flip: bool = False,
) -> List[List[int]]:
    """The base orientation with the entries of the edges in the twist of
    `label` negated: the sum mod 2 of the cocycles `label` selects."""
    selected: set = set()
    for k, bit in enumerate(label):
        if bit:
            selected ^= twists[k]
    rows = [row[:] for row in base_rows]
    for i, j in selected:
        rows[i][j] = -rows[i][j]
        rows[j][i] = -rows[j][i]
    if flip and rows:
        n = len(rows)
        for j in range(n):
            rows[0][j] = -rows[0][j]
            rows[j][0] = -rows[j][0]
    return rows


def iter_kasteleyn_orient_genus_g(
    vertices: Sequence[Any],
    edges: Sequence[Tuple[Any, Any]],
    rotation_system: Dict[Any, List[Any]],
    genus: int,
    weights=None,
    positive: bool = True,
) -> _Iterator[_Tuple[SpinStructure, Matrix]]:
    """The 2^{2g} Kasteleyn-oriented matrices of `kasteleyn_orient_genus_g`,
    one at a time.

    Yields (theta, matrix) pairs in the order of
    `spin_structures_genus(genus)`. Each matrix is built when it is asked
    for and is not kept, so a caller that evaluates each one and lets it go
    never holds more than one. `holant_genus_g` takes this iterator
    directly:

        total = holant_genus_g(
            iter_kasteleyn_orient_genus_g(vertices, edges, rotation, g), g)

    The work shared by all the matrices (base orientation, symplectic
    basis, dual cocycles, and the alignment of the labels, which takes one
    exact Pfaffian of each of the 4^g unweighted matrices) is done when
    this function is called, before the first matrix is yielded. Of that
    work only 4^g whole numbers are held.

    Arguments, sign convention and errors are those of
    `kasteleyn_orient_genus_g`.

    What it does not do. It does not make 4^g small: for g handles there
    are 4^g matrices to evaluate, the alignment evaluates each once more
    without weights, and its search for the shift takes 16^g additions.
    """
    if genus < 0:
        raise ValueError(f"genus must be >= 0, got {genus}")

    vertex_index = {v: i for i, v in enumerate(vertices)}
    edges = _distinct_lines(edges)
    weight_table = _edge_weight_table(edges, weights, vertex_index)

    if genus == 0:
        M = kasteleyn_orient(
            vertices, edges, rotation_system,
            weights=weights, positive=positive,
        )
        return iter([((), M)])

    count, _ = _edge_pieces(vertices, edges)
    if count > 1:
        raise ValueError(
            f"kasteleyn_orient_genus_g: the graph is in {count} pieces. "
            f"For one handle or more the graph must be in one piece (the "
            f"genus of a drawing is defined for a connected graph). "
            f"Evaluate each piece by itself and multiply the results."
        )

    _check_no_line_left_out("kasteleyn_orient_genus_g", edges, rotation_system)
    if len(edges):
        faces = _enumerate_faces(rotation_system, edges, ordered=True)
        euler = len(vertex_index) - len(edges) + len(faces)
        drawn = (2 - euler) // 2 if (2 - euler) % 2 == 0 else None
    else:
        drawn = 0
    if drawn != genus:
        shown = "is not an orientable cellular drawing" if drawn is None else f"has genus {drawn}"
        raise ValueError(
            f"kasteleyn_orient_genus_g: genus={genus} was given, but the "
            f"drawing {shown} ({len(vertex_index)} points, {len(edges)} "
            f"lines). Take the genus from genus_from_rotation_system."
        )

    base_rows, twists, shift, flip = _genus_g_plan(
        vertices, edges, rotation_system, genus,
    )
    weighted = [
        (vertex_index[key[0]], vertex_index[key[1]], w)
        for key, w in weight_table.items()
    ]

    def generate():
        from .holant import spin_structures_genus
        twog = 2 * genus
        for theta in spin_structures_genus(genus):
            # The matrix that carries the Arf sign of theta is the one
            # twisted by theta - shift.
            raw = tuple((theta[k] - shift[k]) % 2 for k in range(twog))
            M = Matrix(_twisted_rows(base_rows, twists, raw, flip=flip))
            for i, j, w in weighted:
                M[i, j] = M[i, j] * w
                M[j, i] = M[j, i] * w
            yield theta, M

    return generate()


def kasteleyn_orient_genus_g(
    vertices: Sequence[Any],
    edges: Sequence[Tuple[Any, Any]],
    rotation_system: Dict[Any, List[Any]],
    genus: int,
    weights=None,
    positive: bool = True,
) -> _Dict[SpinStructure, Matrix]:
    """Build the 2^{2g} Kasteleyn-oriented antisymmetric matrices for a graph
    cellularly embedded on a genus-g orientable surface.

    The return value is the dict expected by `holant_genus_g(matrices,
    genus)`: keys are spin-structure tuples in (Z/2)^{2g} (an empty tuple
    for g=0), values are sympy skew-symmetric matrices.

    All 4^g matrices are returned at once. Where that is too much to hold,
    use `iter_kasteleyn_orient_genus_g`, which yields the same matrices
    one at a time.

    How it works, for g >= 1 (one handle included):
      1. A base orientation with every face but one odd
         (`base_kasteleyn_orientation_genus_g`).
      2. A symplectic basis of 2g cycles (`symplectic_basis`) and the 2g
         cocycles dual to it (`dual_cocycles`).
      3. For each label t in (Z/2)^{2g}, the base orientation with the
         edges of the cocycles that t selects negated.
      4. Alignment. The base orientation is one of the 4^g spin
         structures, not always the one labelled (0, ..., 0). The exact
         Pfaffian of each unweighted matrix is taken, and the labels are
         shifted so that the signed sum of `holant_genus_g` comes out at
         its greatest size, which is where every perfect matching enters
         with the same sign.

    Args:
        vertices: sequence of vertex labels; index into the matrices.
        edges: list of (u, v) undirected edges.
        rotation_system: dict vertex -> CCW list of neighbours, defining
            the embedding's combinatorial structure.
        genus: the genus g of the surface. Should be consistent with the
            rotation system (use `genus_from_rotation_system` to compute
            it from the rotation system, then pass that value here).
        weights: optional mapping from an edge, written (u, v) or (v, u),
            to its weight, as in `kasteleyn_orient`. An edge it does not
            name weighs 1. `holant_genus_g` of the result is then the
            weighted count of perfect matchings.
        positive: used for genus 0 only, where it is passed to
            `kasteleyn_orient` (default True).

    Returns:
        Dict[SpinStructure, Matrix] with 2^{2g} entries, ready to pass to
        `holant_genus_g(matrices, genus)`.

    Sign. For g >= 1 the matrices are always normalised: every perfect
    matching enters the signed sum of `holant_genus_g` with a plus sign.
    So `holant_genus_g` of the unweighted matrices is the number of
    perfect matchings itself, and with weights it is the weighted count,
    sign included. The faces, cycles and cocycles are found in the order
    the input gives, so the matrices are the same on every run. For g = 0
    the sign is that of `kasteleyn_orient`, which follows the same
    convention unless `positive=False` is passed.

    Pieces. For g = 0 the graph may be in several pieces, as in
    `kasteleyn_orient`. For g >= 1 it must be in one piece; a graph in
    several raises ValueError.

    Cost. The alignment takes 4^g exact Pfaffians of the unweighted
    matrices, and then a search over the 4^g shifts, each scored against
    the 4^g Pfaffians: 16^g additions in plain Python. For 2 handles and
    about 190 vertices the whole is a few seconds. Up to about 7 handles
    the Pfaffians dominate; at 8 handles the search alone is some minutes
    on top of 65,536 Pfaffians. On a surface the sign convention cannot be
    had from one perfect matching, as it can on the plane: which matrix
    carries which sign is what the Pfaffians are taken to learn.

    Raises:
        ValueError if genus < 0; if the rotation system is inconsistent
            with edges; if `genus` is not the genus of the drawing, for
            `genus=0` as for any other (a torus grid passed with
            `genus=0` is refused, not oriented as if it were flat); if
            `weights` is not acceptable (see `kasteleyn_orient`); or if
            the graph is in several pieces and genus >= 1.
    """
    return dict(iter_kasteleyn_orient_genus_g(
        vertices, edges, rotation_system, genus,
        weights=weights, positive=positive,
    ))


# ---------------------------------------------------------------------------
# v0.4 (alpha') -- brute-force perfect matching counter (ground truth)
# ---------------------------------------------------------------------------


def perfect_matching_count_brute_force(
    vertices: Sequence[Any],
    edges: Sequence[Tuple[Any, Any]],
    weights=None,
):
    """Count perfect matchings of an undirected graph by backtracking search.

    O(2^V) worst case but in practice fast for sparse graphs because the
    branching factor at each step is the degree of the next unmatched
    vertex (typically small for sparse graphs).

    Used as ground truth for verifying Galluccio-Loebl / Kasteleyn-style
    perfect-matching computations. Independent of any orientation or
    embedding -- just the bare graph.

    Args:
        vertices: iterable of vertex labels.
        edges: iterable of (u, v) undirected edges.
        weights: optional mapping from an edge, written (u, v) or (v, u),
            to its weight. An edge it does not name weighs 1. As in
            `kasteleyn_orient`, a key that is not an edge and two
            different weights for one edge raise ValueError, and numbers
            follow the library's one rule for weights (`exact_number` in
            `holant_tools._exact`; the guide, section 3.7).

    Returns:
        Without weights, the number of perfect matchings as a non-negative
        integer. With weights that are all numbers, the weighted count
        (the sum over perfect matchings of the product of the weights of
        the edges used), exact: an `int` when it is whole, a
        `fractions.Fraction` otherwise. With a symbol among the weights, a
        sympy expression.
    """
    vertices = list(vertices)
    adj: Dict[Any, List[Any]] = {v: [] for v in vertices}
    for u, v in edges:
        if u == v:
            raise ValueError(f"self-loop edge ({u}, {v}) not supported")
        if v not in adj[u]:
            adj[u].append(v)
            adj[v].append(u)
    weight_of: Dict[frozenset, Any] = {}
    all_numbers = True
    if weights is not None:
        from fractions import Fraction
        from ._exact import exact_number
        known = {frozenset((u, v)) for u, v in edges}
        for pair, w in weights.items():
            try:
                u, v = pair
                key = frozenset((u, v))
            except (TypeError, ValueError):
                raise ValueError(
                    f"weights: {pair!r} is not a pair of vertices of the graph"
                )
            if key not in known:
                raise ValueError(f"weights: {pair!r} is not an edge of the graph")
            w = exact_number(w, f"weights: the weight of edge {pair!r}", symbols=True)
            if not isinstance(w, Fraction):
                all_numbers = False
            if key in weight_of and weight_of[key] != w:
                raise ValueError(
                    f"weights: edge {pair!r} is given two different weights, "
                    f"{weight_of[key]!r} and {w!r}"
                )
            weight_of[key] = w
    if len(vertices) % 2 != 0:
        return 0  # No perfect matchings on odd-order graphs.

    def helper(matched: frozenset):
        unmatched = [v for v in vertices if v not in matched]
        if not unmatched:
            return 1
        v = unmatched[0]
        count = 0
        for u in adj[v]:
            if u not in matched:
                sub = helper(matched | {v, u})
                if weights is not None:
                    sub = sub * weight_of.get(frozenset((v, u)), 1)
                count += sub
        return count

    result = helper(frozenset())
    if weights is not None and all_numbers and getattr(result, "denominator", 0) == 1:
        return int(result)                       # a whole figure comes back whole
    return result
