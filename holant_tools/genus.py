"""Genus extraction from rotation systems.

Closes the v0.3-alpha gap (BOUNDED_GENUS.md "What v0.3-alpha defers", item
1-2) for the genus *coordinate* of the four-coordinate viewing frame
(ADMISSIBILITY_AS_FRAME.md item (ii)). The Holant evaluator
`holant_genus_g` in `holant.py` takes the genus as a known parameter; this
module computes it automatically from a combinatorial-embedding input.

## What's a rotation system

A *rotation system* is the canonical combinatorial representation of a
graph embedded on an orientable surface. It specifies, for each vertex,
the cyclic order (counter-clockwise) of incident edges as they appear in
the embedding. The surface itself is recovered up to homeomorphism from
the rotation system alone (Heffter-Edmonds-Ringel theorem).

We represent a rotation system as

    rotation: Dict[V, List[V]]

where each vertex `u` maps to the CCW list of its neighbours. Each
incident edge appears exactly once in the list for vertex `u` (this
rules out self-loops and multi-edges; see "Scope" below).

## How genus is computed

The genus is recovered from the Euler characteristic of the embedding:

    chi = V - E + F     (Euler formula)
    g = (2 - chi) / 2   (orientable case)

V (vertices) and E (edges) are immediate from the rotation system. F
(faces) is computed by *dart-tracing*. A *dart* (or half-edge) is an
oriented edge (u, v); each undirected edge contributes two darts. The
face containing dart d = (u, v) is traced by repeatedly applying

    next_face_dart(d) = succ_v(reverse(d))

where `reverse(d) = (v, u)` and `succ_v(d')` is the next dart in v's
rotation after d'. The trace terminates when we return to d. Each face
is one cycle of darts under this iteration; F is the number of cycles.

## Scope

This iteration handles the canonical case:

- Connected graph.
- No self-loops (edges with u == v).
- No multi-edges (at most one edge between any two vertices).
- Cellular embedding (every face is a disk, i.e., the rotation system is
  *consistent*). Under this condition the Euler formula gives the genus
  of the embedded surface; for non-cellular embeddings the F count is
  larger than the true face count and the formula gives an underestimate
  of g.

Multi-edges and self-loops require a dart-id-based representation
(rather than (source, target) tuples) and are deferred.

A network with no lines has no darts to trace. The two such networks that
are connected, the empty network and the single point, are reported as
lying on the sphere (genus 0) with one face, the sphere itself.

## Order of results

Faces, generators and cycles are found by walking the rotation system in
the order it is given (the order of its keys, and of each neighbour list).
The same input therefore gives the same faces and cycles on every run,
whatever the labels are.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Hashable, List, Optional, Set, Tuple


@dataclass
class GenusExtractionResult:
    """Output of genus_from_rotation_system.

    Attributes:
        genus: non-negative integer g such that chi = 2 - 2g.
        num_vertices: V.
        num_edges: E.
        num_faces: F (number of darts traced as face cycles).
        euler_characteristic: chi = V - E + F.
        face_cycles: list of face cycles, each a list of darts (u, v).
            Useful for diagnostics and downstream Kasteleyn-orientation
            construction.
    """

    genus: int
    num_vertices: int
    num_edges: int
    num_faces: int
    euler_characteristic: int
    face_cycles: List[List[Tuple[Hashable, Hashable]]] = field(default_factory=list)

    def __repr__(self) -> str:
        return (
            f"GenusExtractionResult(g={self.genus}, V={self.num_vertices}, "
            f"E={self.num_edges}, F={self.num_faces}, chi={self.euler_characteristic})"
        )


def _validate_rotation_system(rotation: Dict[Hashable, List[Hashable]]) -> None:
    """Reject inputs outside this iteration's scope.

    Raises:
        ValueError on self-loops, multi-edges, or asymmetric edge lists.
        TypeError if rotation is not a dict.
    """
    if not isinstance(rotation, dict):
        raise TypeError(
            f"rotation system must be a dict, got {type(rotation).__name__}"
        )
    for u, neighbours in rotation.items():
        if u in neighbours:
            raise ValueError(
                f"self-loop at vertex {u!r} (self-loops are not supported "
                f"in this iteration)"
            )
        if len(set(neighbours)) != len(neighbours):
            duplicates = {n for n in neighbours if neighbours.count(n) > 1}
            raise ValueError(
                f"multi-edges at vertex {u!r}: neighbours {duplicates} "
                f"appear more than once (multi-edges are not supported "
                f"in this iteration)"
            )
        for v in neighbours:
            if v not in rotation:
                raise ValueError(
                    f"vertex {u!r} has neighbour {v!r} not in rotation "
                    f"system keys"
                )
            if u not in rotation[v]:
                raise ValueError(
                    f"asymmetric rotation: ({u!r}, {v!r}) appears but "
                    f"({v!r}, {u!r}) does not"
                )


def _is_connected(rotation: Dict[Hashable, List[Hashable]]) -> bool:
    """BFS from an arbitrary vertex; check we reach every vertex."""
    if not rotation:
        return True
    start = next(iter(rotation))
    seen = {start}
    stack = [start]
    while stack:
        u = stack.pop()
        for v in rotation[u]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return len(seen) == len(rotation)


def genus_from_rotation_system(
    rotation: Dict[Hashable, List[Hashable]],
) -> GenusExtractionResult:
    """Extract the genus of a graph's cellular embedding from its rotation system.

    Computes V, E, F via dart-tracing on the rotation system, then applies
    the Euler formula g = (2 - V + E - F) / 2.

    Args:
        rotation: dict mapping each vertex to the CCW list of its
            neighbours. See module docstring for the convention.

    Returns:
        GenusExtractionResult with the genus and the diagnostic V, E, F,
        chi counts plus the list of traced face cycles. The faces are
        listed in the order their first dart appears in `rotation`.

        A network with no lines (the empty network `{}`, or one point
        with no neighbours) has no darts to trace. It is reported as
        genus 0 with one face, the sphere itself: V = 0 or 1, E = 0,
        F = 1, euler_characteristic = 2 (that of the sphere) and
        face_cycles = [[]]. For the empty network V - E + F is 1, not 2;
        the Euler formula applies to networks with at least one point.

    Raises:
        ValueError on invalid input (self-loops, multi-edges, asymmetric
            edge lists, disconnected graph, or a chi that is not even
            -- which would indicate a non-orientable embedding or a
            non-cellular rotation system).
        TypeError if rotation is not a dict.
    """
    _validate_rotation_system(rotation)
    if not _is_connected(rotation):
        raise ValueError(
            "rotation system describes a disconnected graph; the genus "
            "of a cellular embedding is only defined for connected graphs "
            "(the Euler formula V - E + F = 2 - 2g requires connectivity)"
        )

    vertices = list(rotation.keys())
    V = len(vertices)

    # Build darts (oriented edges) and their reverses, in the order the
    # rotation system gives them. A list, not a set: the order of the faces
    # must not depend on how the labels hash.
    darts: List[Tuple[Hashable, Hashable]] = []
    for u, neighbours in rotation.items():
        for v in neighbours:
            darts.append((u, v))

    if not darts:
        # No lines. Connectivity was checked above, so there is at most one
        # point. Nothing can be traced; the surface is the sphere and its
        # one face is the whole of it.
        return GenusExtractionResult(
            genus=0,
            num_vertices=V,
            num_edges=0,
            num_faces=1,
            euler_characteristic=2,
            face_cycles=[[]],
        )
    # Each edge contributes two darts; |darts| = 2E.
    if len(darts) % 2 != 0:
        # Defensive: validation should have caught asymmetry.
        raise ValueError("internal: odd number of darts; rotation system is asymmetric")
    E = len(darts) // 2

    # Build the per-vertex rotation index: for each vertex u and each
    # neighbour v in u's rotation, store v's position so we can find the
    # successor in O(1).
    rotation_index: Dict[Hashable, Dict[Hashable, int]] = {
        u: {v: i for i, v in enumerate(neighbours)}
        for u, neighbours in rotation.items()
    }

    def succ_at(vertex: Hashable, came_from: Hashable) -> Hashable:
        """Successor of `came_from` in `vertex`'s rotation."""
        rot = rotation[vertex]
        i = rotation_index[vertex][came_from]
        return rot[(i + 1) % len(rot)]

    # Trace faces. Each face is a cycle of darts; F is the count of cycles.
    visited: Set[Tuple[Hashable, Hashable]] = set()
    face_cycles: List[List[Tuple[Hashable, Hashable]]] = []
    for start_dart in darts:
        if start_dart in visited:
            continue
        cycle: List[Tuple[Hashable, Hashable]] = []
        current = start_dart
        while current not in visited:
            visited.add(current)
            cycle.append(current)
            u, v = current
            # Reverse: now at v, "came from" u.
            next_neighbour = succ_at(v, u)
            current = (v, next_neighbour)
        face_cycles.append(cycle)
    F = len(face_cycles)

    chi = V - E + F
    if (2 - chi) % 2 != 0:
        raise ValueError(
            f"Euler characteristic chi = {chi} gives a non-integer genus "
            f"(2 - chi must be even for an orientable cellular embedding); "
            f"the rotation system may describe a non-orientable embedding "
            f"or be non-cellular. V={V}, E={E}, F={F}"
        )
    genus = (2 - chi) // 2
    if genus < 0:
        raise ValueError(
            f"computed genus {genus} is negative; rotation system gives "
            f"chi = {chi} > 2 which is impossible for a cellular "
            f"embedding on an orientable surface. V={V}, E={E}, F={F}"
        )

    return GenusExtractionResult(
        genus=genus,
        num_vertices=V,
        num_edges=E,
        num_faces=F,
        euler_characteristic=chi,
        face_cycles=face_cycles,
    )


# ---------------------------------------------------------------------------
# v0.4 (alpha') -- homology generator extraction
# ---------------------------------------------------------------------------
#
# Step 2 of the genus-g Kasteleyn algorithm (kasteleyn.py spec): find 2g
# cycles in the 1-skeleton that form a basis for H_1(Sigma_g; Z/2).
#
# Algorithm. For a graph G cellularly embedded on Sigma_g via a rotation
# system:
#   1. Build a spanning tree T of the primal graph G (BFS).
#   2. Identify co-tree primal edges (E - V + 1 of them).
#   3. Form the *restricted* dual graph G*_r: F nodes (the faces) with one
#      dual edge per co-tree primal edge connecting the two faces it bounds.
#   4. Build a spanning tree T* of G*_r (BFS). T* has F - 1 edges.
#   5. The (E - V + 1) - (F - 1) = 2g co-tree primal edges NOT in (the
#      primal-edge correspondents of) T* are the homology generators.
#   6. For each such edge e = (u, v), the fundamental cycle is
#      e + path_T(u -> v). These 2g cycles form a basis for H_1.
#
# Caveat. This gives a basis but not necessarily a SYMPLECTIC basis under
# the intersection form mod 2 on Sigma_g. `symplectic_basis` below reduces
# the intersection-form matrix of these generators over GF(2) and returns
# a symplectic basis, as the Kasteleyn spin-structure construction needs.


@dataclass
class HomologyGeneratorsResult:
    """Output of homology_generators.

    Attributes:
        genus: the genus g of the surface (recomputed for consistency).
        cycles: list of 2g cycles in the 1-skeleton. Each cycle is a list
            of vertices [v_0, v_1, ..., v_k, v_0] forming a closed walk.
            These cycles form a basis (not necessarily symplectic) for
            H_1(Sigma_g; Z/2).
        spanning_tree_edges: set of edges in the primal spanning tree T,
            as frozensets {u, v}. Diagnostic / reusable by Kasteleyn
            construction.
    """

    genus: int
    cycles: List[List[Hashable]] = field(default_factory=list)
    spanning_tree_edges: Set[frozenset] = field(default_factory=set)

    def __repr__(self) -> str:
        cycle_lens = [len(c) - 1 for c in self.cycles]  # -1 to exclude wraparound
        return (
            f"HomologyGeneratorsResult(g={self.genus}, "
            f"{len(self.cycles)} cycles, cycle_lengths={cycle_lens})"
        )


def _canonical_edge(u: Hashable, v: Hashable) -> frozenset:
    """An edge represented as a frozenset of its two endpoints (undirected)."""
    return frozenset({u, v})


def _ordered_edges(
    rotation: Dict[Hashable, List[Hashable]],
) -> List[Tuple[Hashable, Hashable]]:
    """Every edge once, as a pair (u, v), in the order the rotation system
    first mentions it. Used wherever the order of edges decides a result,
    so that the result does not depend on how the labels hash."""
    seen: Set[frozenset] = set()
    out: List[Tuple[Hashable, Hashable]] = []
    for u, neighbours in rotation.items():
        for v in neighbours:
            key = _canonical_edge(u, v)
            if key not in seen:
                seen.add(key)
                out.append((u, v))
    return out


def _bfs_spanning_tree(
    rotation: Dict[Hashable, List[Hashable]],
    start: Hashable,
) -> Tuple[Dict[Hashable, Optional[Hashable]], Set[frozenset]]:
    """Build a BFS spanning tree of the primal graph.

    Returns (parent, tree_edges) where parent[v] is the BFS parent of v
    (None for the root) and tree_edges is the set of canonical edges in T.
    """
    parent: Dict[Hashable, Optional[Hashable]] = {start: None}
    tree_edges: Set[frozenset] = set()
    queue: List[Hashable] = [start]
    while queue:
        u = queue.pop(0)
        for v in rotation[u]:
            if v not in parent:
                parent[v] = u
                tree_edges.add(_canonical_edge(u, v))
                queue.append(v)
    return parent, tree_edges


def _tree_path(
    u: Hashable,
    v: Hashable,
    parent: Dict[Hashable, Optional[Hashable]],
) -> List[Hashable]:
    """Find the path from u to v in a tree, given parent map.

    Walks both up to the root; the meeting point (LCA) determines the path.
    Returns [u, ..., LCA, ..., v].
    """
    # Path from u to root.
    path_u: List[Hashable] = [u]
    cur = u
    while parent[cur] is not None:
        cur = parent[cur]
        path_u.append(cur)
    # Path from v to root.
    path_v: List[Hashable] = [v]
    cur = v
    while parent[cur] is not None:
        cur = parent[cur]
        path_v.append(cur)
    # Find LCA = first common vertex when traversing both lists in reverse.
    ancestors_u = set(path_u)
    lca = None
    for ancestor in path_v:
        if ancestor in ancestors_u:
            lca = ancestor
            break
    if lca is None:
        raise RuntimeError(f"no LCA found between {u!r} and {v!r}; tree disconnected?")
    # Build path: u -> LCA (forward), then LCA -> v (reverse of path_v up to LCA).
    idx_u_to_lca = path_u.index(lca)
    idx_v_to_lca = path_v.index(lca)
    return path_u[:idx_u_to_lca + 1] + list(reversed(path_v[:idx_v_to_lca]))


def homology_generators(
    rotation: Dict[Hashable, List[Hashable]],
) -> HomologyGeneratorsResult:
    """Find 2g cycles in the 1-skeleton forming a basis for H_1(Sigma_g; Z/2).

    Algorithm. Spanning tree T of G (V-1 edges) + spanning tree T* of the
    *restricted* dual graph (F-1 dual edges, corresponding to F-1 co-tree
    primal edges) leaves exactly (E - V + 1) - (F - 1) = 2g co-tree primal
    edges. Each such edge, combined with the tree path between its
    endpoints in T, gives a fundamental cycle; the 2g such cycles form a
    basis for H_1(Sigma_g; Z/2).

    Caveat. This is a *basis*, not necessarily a *symplectic* basis. For
    the Kasteleyn spin-structure construction, a symplectic basis is
    required (the intersection form mod 2 must be symplectic, i.e.,
    pairs (a_i, b_i) have intersection 1 mod 2 and all other pairs
    intersect 0). `symplectic_basis` extracts one from this basis.

    The cycles are simple and are returned in the order their closing
    edges appear in `rotation`, so the same input gives the same cycles
    on every run.

    Args:
        rotation: rotation system in the same format as
            genus_from_rotation_system.

    Returns:
        HomologyGeneratorsResult with the 2g cycles + the spanning tree
        edges (useful for downstream construction).

    Raises:
        ValueError on invalid input (delegated to
            genus_from_rotation_system's validation).
    """
    # Run genus extraction to get V, E, F, face_cycles + validate input.
    gres = genus_from_rotation_system(rotation)
    g = gres.genus
    V = gres.num_vertices
    E = gres.num_edges
    F = gres.num_faces
    face_cycles = gres.face_cycles

    if g == 0:
        # Sphere -- H_1(Sigma_0; Z/2) = 0, no homology generators.
        if not rotation:
            return HomologyGeneratorsResult(
                genus=0, cycles=[], spanning_tree_edges=set(),
            )
        start = next(iter(rotation))
        _, tree_edges = _bfs_spanning_tree(rotation, start)
        return HomologyGeneratorsResult(
            genus=0,
            cycles=[],
            spanning_tree_edges=tree_edges,
        )

    # 1. Spanning tree of primal.
    start = next(iter(rotation))
    parent, tree_edges = _bfs_spanning_tree(rotation, start)

    # 2. Co-tree primal edges: all edges not in T, in rotation order.
    ordered = _ordered_edges(rotation)
    all_edges: Set[frozenset] = {_canonical_edge(u, v) for u, v in ordered}
    co_tree_pairs = [
        (u, v) for u, v in ordered if _canonical_edge(u, v) not in tree_edges
    ]
    co_tree_edges = all_edges - tree_edges
    assert len(co_tree_edges) == E - (V - 1), (
        f"co-tree edges count mismatch: got {len(co_tree_edges)}, "
        f"expected {E - V + 1}"
    )

    # 3. Map each primal edge to the two faces it bounds. From face_cycles
    # (lists of darts), each dart (u, v) belongs to one face. The reverse
    # dart (v, u) belongs to another (or the same, in degenerate cases).
    edge_to_faces: Dict[frozenset, List[int]] = {e: [] for e in all_edges}
    for face_idx, face_darts in enumerate(face_cycles):
        for (u, v) in face_darts:
            edge_to_faces[_canonical_edge(u, v)].append(face_idx)

    # 4. Restricted dual graph: F nodes (faces), edges = co-tree primal edges.
    dual_adj: Dict[int, List[Tuple[int, frozenset]]] = {f: [] for f in range(F)}
    for u, v in co_tree_pairs:
        primal_edge = _canonical_edge(u, v)
        face_pair = edge_to_faces[primal_edge]
        if len(face_pair) != 2:
            # Each edge bounds 2 face-incidences (one per dart). For a
            # cellular embedding with no self-loops, len should be 2.
            continue
        fa, fb = face_pair
        if fa != fb:
            dual_adj[fa].append((fb, primal_edge))
            dual_adj[fb].append((fa, primal_edge))

    # 5. BFS spanning tree of restricted dual.
    dual_parent: Dict[int, Optional[int]] = {0: None}
    dual_tree_primal_edges: Set[frozenset] = set()
    dual_queue: List[int] = [0]
    while dual_queue:
        f = dual_queue.pop(0)
        for fnext, primal_edge in dual_adj[f]:
            if fnext not in dual_parent:
                dual_parent[fnext] = f
                dual_tree_primal_edges.add(primal_edge)
                dual_queue.append(fnext)

    # 6. Homology generator primal edges = co-tree minus dual-tree.
    homology_primal_edges = co_tree_edges - dual_tree_primal_edges
    if len(homology_primal_edges) != 2 * g:
        # Defensive: should always be 2g by Euler.
        raise RuntimeError(
            f"homology generator count mismatch: got "
            f"{len(homology_primal_edges)}, expected 2g = {2 * g}. "
            f"Possibly a bug in dual-graph construction."
        )

    # 7. Build fundamental cycles via tree paths, in rotation order.
    cycles: List[List[Hashable]] = []
    for u, v in co_tree_pairs:
        if _canonical_edge(u, v) not in homology_primal_edges:
            continue
        path = _tree_path(u, v, parent)
        # The cycle is the tree path from u to v plus the edge (v, u)
        # closing it. We return the cycle as a list of vertices with
        # the start vertex repeated at the end for clarity.
        cycle = list(path) + [path[0]]
        cycles.append(cycle)

    return HomologyGeneratorsResult(
        genus=g,
        cycles=cycles,
        spanning_tree_edges=tree_edges,
    )


# ---------------------------------------------------------------------------
# v0.4 (alpha') -- symplectic basis upgrade (step 2b)
# ---------------------------------------------------------------------------
#
# The 2g cycles returned by homology_generators form a basis for
# H_1(Sigma_g; Z/2). Step 2b of the genus-g Kasteleyn algorithm requires
# upgrading this to a *symplectic* basis -- one where the 2g x 2g
# intersection-form matrix is symplectic: M_{2i, 2i+1} = M_{2i+1, 2i} = 1
# and M_{i, j} = 0 otherwise.
#
# The intersection number <alpha, beta> mod 2 on cellular surface
# embeddings is computed combinatorially. Push alpha a little to one side
# of itself. A line of the network crosses the pushed copy once for each
# of its ends that sits on alpha and leaves alpha on that side. So at each
# vertex v shared by two simple cycles, the contribution is the number of
# beta's two lines at v that lie strictly between alpha's two lines on
# that side of alpha in v's rotation, mod 2. A line the two cycles share
# is on neither side and counts nothing; the lines by which beta leaves a
# shared stretch count according to their side. Where the two cycles share
# no line at v this is the familiar test: 1 iff their darts alternate.
#
# What is here:
#   - intersection_number_mod_2 for pairs of simple cycles, shared lines
#     included.
#   - intersection_matrix building the 2g x 2g matrix.
#   - symplectic_basis for every genus: the generators' intersection
#     matrix is reduced to symplectic form over GF(2), and the cycles are
#     combined to match.


def _cycle_dart_neighbours(
    cycle: List[Hashable], v: Hashable
) -> Optional[Tuple[Hashable, Hashable]]:
    """At vertex v of a closed walk cycle, return (prev, next) — the two
    cycle neighbours of v.

    Returns None if v does not appear in cycle. Raises ValueError if v
    appears more than once (this iteration does not support self-touching
    cycles).
    """
    if not cycle:
        return None
    # cycle is [v_0, v_1, ..., v_k, v_0]; ignore the wraparound copy.
    body = cycle[:-1] if cycle[-1] == cycle[0] else cycle
    indices = [i for i, x in enumerate(body) if x == v]
    if not indices:
        return None
    if len(indices) > 1:
        raise ValueError(
            f"cycle revisits vertex {v!r} at indices {indices}; "
            f"self-touching cycles are not supported in this iteration"
        )
    i = indices[0]
    n = len(body)
    prev = body[(i - 1) % n]
    nxt = body[(i + 1) % n]
    return prev, nxt


def intersection_number_mod_2(
    alpha: List[Hashable],
    beta: List[Hashable],
    rotation: Dict[Hashable, List[Hashable]],
) -> int:
    """Compute the mod-2 intersection number <alpha, beta> of two simple
    cycles on a cellular embedding described by `rotation`.

    Algorithm. Push alpha a little to one side of itself; the number
    wanted is the number of times beta crosses the pushed copy. For each
    vertex v on both cycles:
      - alpha passes through v between two of v's neighbours, `prev` and
        `next`. The open arc of v's rotation strictly between `prev` and
        `next` (going anticlockwise from `prev`) is one side of alpha.
      - each of beta's two lines at v that lies in that open arc crosses
        the pushed copy once.
    The total is taken mod 2.

    Where alpha and beta share no line at v this is the usual test: the
    contribution is 1 iff the four darts alternate (a, b, a, b) in the
    rotation. Where they share a line at v, the shared line is on neither
    side of alpha and counts nothing, and beta's other line counts
    according to its side. So two cycles that run together along a
    stretch and part on opposite sides are scored as crossing, and two
    that part on the same side are not.

    This is the same rule as `dart_chain_intersection`, which is kept
    under its own name.

    Scope. Both cycles must be simple (no vertex visited twice); a cycle
    that revisits a vertex raises ValueError. Fundamental cycles, as
    returned by `homology_generators`, are simple.

    Args:
        alpha, beta: cycles as closed walks (lists of vertices ending with
            the starting vertex).
        rotation: same rotation system used to extract the cycles.

    Returns:
        0 or 1.
    """
    alpha_body = alpha[:-1] if alpha and alpha[-1] == alpha[0] else alpha
    beta_vertices = set(beta[:-1] if beta and beta[-1] == beta[0] else beta)

    total = 0
    for v in alpha_body:
        if v not in beta_vertices:
            continue
        a = _cycle_dart_neighbours(alpha, v)
        b = _cycle_dart_neighbours(beta, v)
        if a is None or b is None:
            continue
        a_prev, a_next = a
        if a_prev == a_next:
            # alpha goes out and straight back along one line: no side.
            continue
        rot = rotation[v]
        d = len(rot)
        try:
            p_prev = rot.index(a_prev)
            p_next = rot.index(a_next)
            b_positions = [rot.index(x) for x in b]
        except ValueError:
            # Shouldn't happen if cycles are valid walks in the graph.
            continue
        if b_positions[0] == b_positions[1]:
            continue
        # The open arc strictly between a_prev and a_next, anticlockwise.
        arc = set()
        cur = (p_prev + 1) % d
        while cur != p_next:
            arc.add(cur)
            cur = (cur + 1) % d
        for pos in b_positions:
            if pos in arc:
                total ^= 1
    return total


def intersection_matrix(
    cycles: List[List[Hashable]],
    rotation: Dict[Hashable, List[Hashable]],
) -> List[List[int]]:
    """Build the symmetric intersection-form matrix mod 2 for a list of cycles.

    Returns a (2g x 2g) list-of-lists of 0/1 ints. Symmetric (over GF(2),
    antisymmetric = symmetric). Diagonal is 0 (self-intersection in
    homology of orientable surface is 0).

    Args:
        cycles: list of closed walks.
        rotation: rotation system.

    Returns:
        nested list M where M[i][j] = <cycles[i], cycles[j]> mod 2.
    """
    n = len(cycles)
    M = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            x = intersection_number_mod_2(cycles[i], cycles[j], rotation)
            M[i][j] = x
            M[j][i] = x
    return M


@dataclass
class SymplecticBasisResult:
    """Output of symplectic_basis.

    Attributes:
        genus: g.
        cycles: 2g cycles forming a symplectic basis (a_1, b_1, a_2, b_2,
            ..., a_g, b_g). Empty for g = 0. Each is a closed walk (a list
            of vertices), or, where generators had to be summed to reach
            a symplectic basis, an edge set (a set of frozensets {u, v}).
        intersection_matrix: the 2g x 2g intersection-form matrix over
            GF(2) on these cycles. It is symplectic (block-diagonal
            with [[0, 1], [1, 0]] blocks).
        starting_cycles: the cycles returned by homology_generators
            BEFORE the symplectic upgrade (useful for diagnostics).
    """

    genus: int
    cycles: List[List[Hashable]] = field(default_factory=list)
    intersection_matrix: List[List[int]] = field(default_factory=list)
    starting_cycles: List[List[Hashable]] = field(default_factory=list)

    def __repr__(self) -> str:
        return (
            f"SymplecticBasisResult(g={self.genus}, "
            f"{len(self.cycles)} cycles, "
            f"intersection_matrix={self.intersection_matrix})"
        )


def poincare_dual_cocycle(
    alpha: List[Hashable],
    rotation: Dict[Hashable, List[Hashable]],
) -> Dict[frozenset, int]:
    """Compute the Z/2 cocycle on edges that is Poincare-dual to cycle alpha.

    For a cellularly embedded graph G on Sigma_g, Poincare duality gives
    an isomorphism H_1(Sigma_g; Z/2) -> H^1(Sigma_g; Z/2). The cocycle
    omega_alpha representing PD([alpha]) is characterised by the pairing

        sum_{e in gamma} omega_alpha(e)  =  <alpha, gamma> mod 2

    for every cycle gamma in G. This routine computes the "tree-gauge"
    representative: a cocycle satisfying omega_alpha(tree-edge) = 0 for
    a chosen spanning tree T. The non-trivial values live on the co-tree
    edges and are

        omega_alpha(e_i)  =  <alpha, FC_{e_i}> mod 2

    where FC_{e_i} is the fundamental cycle of co-tree edge e_i with
    respect to T.

    The cocycle condition delta(omega_alpha) = 0 follows from the fact
    that <alpha, partial(f)> = 0 for every face f (face boundaries are
    null-homologous).

    Use case. Cimasoni-Reshetikhin 2007 spin-structure Kasteleyn
    construction: the spin-structure twists in
    kasteleyn_orient_genus_g (genus 1) are obtained by negating edge
    entries along PD cocycles of the symplectic homology basis, not
    along the primal cycles themselves.

    Scope. alpha must be a simple cycle (no vertex visited twice), as the
    fundamental cycles are. <alpha, FC_{e_i}> is computed by
    intersection_number_mod_2, which scores shared lines correctly. If
    alpha is not simple that routine raises, and this one then records 0
    for the edge; the result is not to be relied on for such a cycle.

    Args:
        alpha: cycle as a closed walk (list of vertices ending with start).
        rotation: rotation system.

    Returns:
        Dict mapping each edge (as a frozenset {u, v}) to 0 or 1.
    """
    if not rotation:
        return {}
    start = next(iter(rotation))
    parent, tree_edges = _bfs_spanning_tree(rotation, start)
    all_edges: Set[frozenset] = set()
    for u, neighbours in rotation.items():
        for v in neighbours:
            all_edges.add(_canonical_edge(u, v))

    omega: Dict[frozenset, int] = {edge: 0 for edge in all_edges}
    for edge in all_edges - tree_edges:
        u, v = tuple(edge)
        path = _tree_path(u, v, parent)
        fc = list(path) + [path[0]]
        try:
            x = intersection_number_mod_2(alpha, fc, rotation)
        except (ValueError, RuntimeError):
            x = 0  # conservative fallback for problematic cycle structures
        omega[edge] = x
    return omega


def cycle_to_edge_set(cycle: List[Hashable]) -> Set[frozenset]:
    """Convert a vertex-walk cycle [v_0, v_1, ..., v_k, v_0] to its edge set
    as a Python set of frozensets {u, v}."""
    return {
        _canonical_edge(cycle[i], cycle[i + 1])
        for i in range(len(cycle) - 1)
    }


def edge_set_xor(s1: Set[frozenset], s2: Set[frozenset]) -> Set[frozenset]:
    """Symmetric difference of two edge sets (= XOR in cycle space mod 2)."""
    return s1 ^ s2


def direction_aware_intersection_walks(
    walk_a: List[Hashable],
    walk_b: List[Hashable],
    rotation: Dict[Hashable, List[Hashable]],
) -> int:
    """Compute mod-2 intersection number of two cycles using their DIRECTED
    walk representations.

    The formula uses dart-direction information (which edge-set
    representations lose) to correctly handle shared edges:

      Rule 1 (shared edges): each shared edge contributes 1 if the two
        walks traverse it in OPPOSITE directions (transverse crossing),
        0 if SAME direction (tangent).
      Rule 2 (other shared vertices): standard 4-dart alternation in
        the rotation order at vertices visited by both walks but not
        adjacent to any shared edge.

    This is the discrete-topology intersection number on H_1(Sigma_g; Z/2);
    a positive technique for the bilinearity-vs-direction obstruction
    documented at the public `insights-and-techniques.md` section 2.6.

    Empirically verified on Petersen-graph genus-2 cellular embedding:
    yields the canonical symplectic intersection matrix directly from
    the homology_generators output (no Gauss-Jordan needed).

    Args:
        walk_a, walk_b: closed walks (lists of vertices ending with start).
        rotation: rotation system.

    Returns:
        0 or 1.
    """
    if not walk_a or not walk_b:
        return 0
    # Dart sequences (directed edges in walk order).
    darts_a = [(walk_a[i], walk_a[i + 1]) for i in range(len(walk_a) - 1)]
    darts_b = [(walk_b[i], walk_b[i + 1]) for i in range(len(walk_b) - 1)]
    edges_a = {frozenset({d[0], d[1]}) for d in darts_a}
    edges_b = {frozenset({d[0], d[1]}) for d in darts_b}
    shared_edges = edges_a & edges_b

    total = 0
    # Rule 1: shared edges, direction-sensitive.
    for e in shared_edges:
        u, v = tuple(e)
        a_uv = (u, v) in darts_a  # whether walk_a traverses u -> v
        b_uv = (u, v) in darts_b
        # If opposite direction (one True, one False), contribute 1.
        if a_uv != b_uv:
            total ^= 1

    # Rule 2: shared vertices not adjacent to any shared edge.
    verts_a = set(walk_a[:-1] if walk_a and walk_a[-1] == walk_a[0] else walk_a)
    verts_b = set(walk_b[:-1] if walk_b and walk_b[-1] == walk_b[0] else walk_b)
    verts_on_shared_edges = set()
    for e in shared_edges:
        u, v = tuple(e)
        verts_on_shared_edges.add(u)
        verts_on_shared_edges.add(v)
    for v in (verts_a & verts_b) - verts_on_shared_edges:
        rot = rotation[v]
        a_nbs = []
        for i in range(len(walk_a) - 1):
            if walk_a[i] == v:
                a_nbs.append(walk_a[i + 1])
            if walk_a[i + 1] == v:
                a_nbs.append(walk_a[i])
        b_nbs = []
        for i in range(len(walk_b) - 1):
            if walk_b[i] == v:
                b_nbs.append(walk_b[i + 1])
            if walk_b[i + 1] == v:
                b_nbs.append(walk_b[i])
        if len(a_nbs) != 2 or len(b_nbs) != 2:
            continue
        labels = (
            [("a", rot.index(n)) for n in a_nbs]
            + [("b", rot.index(n)) for n in b_nbs]
        )
        labels.sort(key=lambda lp: lp[1])
        kinds = [lp[0] for lp in labels]
        if kinds == ["a", "b", "a", "b"] or kinds == ["b", "a", "b", "a"]:
            total ^= 1
    return total


def dart_chain_intersection(
    walk_a: List[Hashable],
    walk_b: List[Hashable],
    rotation: Dict[Hashable, List[Hashable]],
) -> int:
    """Cimasoni-2012-style dart-chain intersection of two simple directed
    walks on a cellular embedding.

    At each vertex v through which both walks pass simply:
      - alpha's "passage" at v is the ordered pair (in_endpoint, out_endpoint),
        i.e., the two rotation positions where alpha's dart-chain enters and
        leaves v. The "open CCW arc" of this passage is the set of rotation
        positions strictly between in_endpoint and out_endpoint going CCW.
      - The contribution at v is 1 mod 2 iff exactly one of beta's endpoints
        (beta_in or beta_out) lies strictly inside alpha's open CCW arc.

    This handles shared darts correctly:

      - Parallel-shared (alpha and beta have the same passage at v):
        beta's endpoints coincide with alpha's endpoints, NOT strictly
        inside the open arc, so contribution = 0. Correct (cycles are
        locally tangent / coincident over Z/2).

      - Antiparallel-shared (same two edges, opposite traversal directions
        at v): beta_in = alpha_out and beta_out = alpha_in. Both on the
        boundary of alpha's arc, not strictly inside, so contribution = 0.
        Correct (as edge sets the passages are identical, so intersection
        is 0 over Z/2).

      - One shared dart (e.g., alpha_in = beta_in): beta_in not strictly
        inside alpha's open arc; beta_out's position determines contribution.
        If beta_out is strictly inside alpha's open arc, contribution = 1
        (passages diverge to opposite sides); else 0 (same side).

      - No shared darts: reduces to standard 4-position cyclic alternation.

    This formulation avoids the "Rule 2: 4-dart alternation in rotation
    order" limitation of `direction_aware_intersection_walks` at low-degree
    vertices, because it does not require 4 distinct rotation positions --
    it works directly with passage-arcs. The walks formula is retained for
    backward compatibility and comparison; new code should prefer this one.

    Stress-tested on 200 random rotation systems across K_5, K_3,3, K_7,
    K_8, Heawood: gives a non-degenerate intersection matrix on the
    canonical homology basis in 200/200 cases (vs 33/200 for the walks
    formula). See `docs/insights-and-techniques.md` Sec. 2.7.

    Args:
        walk_a, walk_b: closed walks (lists of vertices ending with start).
            Assumed simple (each vertex visited at most once).
        rotation: rotation system.

    Returns:
        0 or 1.

    Honest scope. For non-simple cycles (a cycle that visits the same vertex
    twice), this function uses the last (in_dart, out_dart) pair recorded
    at that vertex. The canonical homology_generators output is always
    simple, but composition / XOR-derived cycles may not be. For those, a
    multi-passage extension is required (not yet implemented).
    """
    if not walk_a or not walk_b:
        return 0

    darts_a = [(walk_a[i], walk_a[i + 1]) for i in range(len(walk_a) - 1)]
    darts_b = [(walk_b[i], walk_b[i + 1]) for i in range(len(walk_b) - 1)]

    a_in_endpoint: Dict[Hashable, Hashable] = {}
    a_out_endpoint: Dict[Hashable, Hashable] = {}
    for u, v in darts_a:
        a_in_endpoint[v] = u
        a_out_endpoint[u] = v

    b_in_endpoint: Dict[Hashable, Hashable] = {}
    b_out_endpoint: Dict[Hashable, Hashable] = {}
    for u, v in darts_b:
        b_in_endpoint[v] = u
        b_out_endpoint[u] = v

    shared_verts = (
        set(a_in_endpoint.keys())
        & set(b_in_endpoint.keys())
        & set(a_out_endpoint.keys())
        & set(b_out_endpoint.keys())
    )

    total = 0
    for v in shared_verts:
        u_a_in = a_in_endpoint[v]
        u_a_out = a_out_endpoint[v]
        u_b_in = b_in_endpoint[v]
        u_b_out = b_out_endpoint[v]

        if u_a_in == u_a_out or u_b_in == u_b_out:
            continue

        rot = rotation[v]
        d = len(rot)
        try:
            p_a_in = rot.index(u_a_in)
            p_a_out = rot.index(u_a_out)
            p_b_in = rot.index(u_b_in)
            p_b_out = rot.index(u_b_out)
        except ValueError:
            continue

        if p_a_in == p_a_out:
            continue

        arc = set()
        cur = (p_a_in + 1) % d
        while cur != p_a_out:
            arc.add(cur)
            cur = (cur + 1) % d

        b_in_in_arc = p_b_in in arc
        b_out_in_arc = p_b_out in arc

        if b_in_in_arc != b_out_in_arc:
            total ^= 1

    return total


def _gf2_gauss_jordan(matrix: List[List[int]]) -> List[List[int]]:
    """In-place Gauss-Jordan elimination on a GF(2) augmented matrix.

    `matrix` is a list of rows; each row is a list of 0/1 ints, with the
    last column being the augmented (target) column. Modifies in place
    and returns the same matrix.
    """
    if not matrix:
        return matrix
    n_rows = len(matrix)
    n_cols = len(matrix[0]) - 1  # last column is target
    row = 0
    for col in range(n_cols):
        # Find pivot
        pivot = None
        for r in range(row, n_rows):
            if matrix[r][col] == 1:
                pivot = r
                break
        if pivot is None:
            continue
        if pivot != row:
            matrix[row], matrix[pivot] = matrix[pivot], matrix[row]
        # Eliminate other rows
        for r in range(n_rows):
            if r != row and matrix[r][col] == 1:
                for c in range(n_cols + 1):
                    matrix[r][c] ^= matrix[row][c]
        row += 1
    return matrix


def _cycle_or_edge_set_to_edge_set(
    cycle_or_set,
) -> Set[frozenset]:
    """Accept either a vertex-walk cycle (list of vertices) or an edge set
    (set/frozenset of frozensets) and return as a Python set of frozensets."""
    if isinstance(cycle_or_set, (set, frozenset)):
        return set(cycle_or_set)
    # Assume vertex walk
    return cycle_to_edge_set(cycle_or_set)


def poincare_dual_cocycle_general(
    target_idx: int,
    symplectic_basis_cycles: list,
    rotation: Dict[Hashable, List[Hashable]],
) -> Dict[frozenset, int]:
    """Compute the PD cocycle of `symplectic_basis_cycles[target_idx]`
    using the SYMPLECTIC structure of the basis as pairing constraints.

    Symplectic structure (genus g): basis is ordered (a_1, b_1, a_2, b_2,
    ..., a_g, b_g) with <a_i, b_i> = 1, all other pairings 0.

    For target = a_i (at indices 0, 2, 4, ..., 2g-2):
        omega evaluated on the 2g basis cycles equals
        e_{2i+1} (1 in position 2i+1, 0 elsewhere).
    For target = b_i (at indices 1, 3, 5, ..., 2g-1):
        omega evaluated equals e_{2i} (1 in position 2i, 0 elsewhere).

    More precisely, for `target_idx = k`:
        omega(c_j) = <c_k, c_j> mod 2
                   = 1 if (k, j) is a symplectic pair, else 0.

    For (k, j) symplectic pair: k and j are 2i, 2i+1 for some i.
    omega(c_k) = 0 (self-intersection on orientable),
    omega(c_partner) = 1, omega(c_other) = 0 for other indices.

    The 2g pairing constraints (one per basis cycle) plus cocycle
    conditions plus tree-gauge uniquely determine omega.

    Args:
        target_idx: index of the cycle in symplectic_basis_cycles whose
            PD cocycle is being computed.
        symplectic_basis_cycles: list of 2g cycles (each a vertex walk
            OR an edge set) forming a symplectic basis.
        rotation: rotation system.

    Returns:
        Dict mapping each edge to 0 or 1.
    """
    gres = genus_from_rotation_system(rotation)
    if gres.genus == 0:
        all_edges = set()
        for u, neighbours in rotation.items():
            for v in neighbours:
                all_edges.add(_canonical_edge(u, v))
        return {e: 0 for e in all_edges}

    V = gres.num_vertices
    E = gres.num_edges
    face_cycles = gres.face_cycles
    twog = len(symplectic_basis_cycles)
    if twog != 2 * gres.genus:
        raise ValueError(
            f"expected {2 * gres.genus} symplectic basis cycles for "
            f"genus {gres.genus}, got {twog}"
        )

    # Enumerate edges with stable index.
    all_edges: Set[frozenset] = set()
    for u, neighbours in rotation.items():
        for v in neighbours:
            all_edges.add(_canonical_edge(u, v))
    edge_list = sorted(all_edges, key=lambda e: tuple(sorted(map(repr, tuple(e)))))
    edge_to_idx = {e: i for i, e in enumerate(edge_list)}

    # Convert all basis cycles to edge sets.
    basis_edges = [_cycle_or_edge_set_to_edge_set(c) for c in symplectic_basis_cycles]

    # Determine the symplectic partner index: 2i <-> 2i+1.
    partner_idx = target_idx ^ 1  # flips the last bit

    rows: List[List[int]] = []

    # 1. Cocycle equations -- one per face. RHS = 0.
    for face_cycle in face_cycles:
        row = [0] * (E + 1)
        for dart in face_cycle:
            u, v = dart
            row[edge_to_idx[_canonical_edge(u, v)]] ^= 1
        rows.append(row)

    # 2. Pairing constraints on each basis cycle.
    for k, edges_k in enumerate(basis_edges):
        row = [0] * (E + 1)
        for e in edges_k:
            row[edge_to_idx[e]] ^= 1
        # RHS: 1 if k is the symplectic partner, else 0.
        row[E] = 1 if k == partner_idx else 0
        rows.append(row)

    # 3. Tree-gauge: omega(tree edge) = 0.
    start = next(iter(rotation))
    parent, tree_edges = _bfs_spanning_tree(rotation, start)
    for tree_edge in tree_edges:
        row = [0] * (E + 1)
        row[edge_to_idx[tree_edge]] = 1
        rows.append(row)

    # 4. Gauss-Jordan over GF(2).
    _gf2_gauss_jordan(rows)

    # 5. Extract solution.
    omega: Dict[frozenset, int] = {e: 0 for e in all_edges}
    for r_row in rows:
        for c in range(E):
            if r_row[c] == 1:
                omega[edge_list[c]] = r_row[E]
                break
        else:
            if r_row[E] == 1:
                raise RuntimeError(
                    f"poincare_dual_cocycle_general: inconsistent constraints "
                    f"for target_idx={target_idx}. The basis may not be "
                    f"symplectic, or homology generators are wrong."
                )
    return omega


def poincare_dual_cocycle_linear_system(
    target_cycle: List[Hashable],
    other_cycle: List[Hashable],
    rotation: Dict[Hashable, List[Hashable]],
) -> Dict[frozenset, int]:
    """Compute the PD cocycle of `target_cycle` by solving the linear system
    over GF(2). Bypasses intersection_number_mod_2's edge-overlap bug
    entirely.

    Given a symplectic basis (alpha, beta) with <alpha, beta> = 1 (from
    symplectic_basis), this routine solves for omega: E -> Z/2 satisfying:

      1. Cocycle: sum_{e in partial(f)} omega(e) = 0 for each face f.
         These are F equations (one is dependent, so F-1 independent).
      2. Pairing on target: sum_{e in target_cycle} omega(e) =
         <target, target> = 0  (orientable: self-intersection 0).
      3. Pairing on other: sum_{e in other_cycle} omega(e) =
         <target, other>  (= 1 if (target, other) is the symplectic pair,
         0 if target == other).
      4. Tree-gauge: omega(tree edge) = 0 for spanning tree edges (V-1
         equations).

    For (alpha, beta) symplectic: <alpha, alpha> = 0, <alpha, beta> = 1.
    Call as poincare_dual_cocycle_linear_system(alpha, beta, rotation)
    for omega_alpha; or with (beta, alpha) for omega_beta (with the
    appropriate (0, 1) pairing values swapped: <beta, beta>=0,
    <beta, alpha>=1).

    Total: (F-1) + 2 + (V-1) = F + V = E + 2 - 2g constraints on E
    unknowns. For g >= 1 this is over-determined but consistent (the F-th
    face constraint is dependent on the others); Gauss-Jordan handles it.

    Args:
        target_cycle: the cycle whose PD cocycle is being computed.
        other_cycle: the OTHER cycle in the symplectic basis (used in
            the pairing constraint with value 1).
        rotation: rotation system.

    Returns:
        Dict mapping each edge to 0 or 1.
    """
    gres = genus_from_rotation_system(rotation)
    if gres.genus == 0:
        # Sphere: H^1 trivial, every cocycle is a coboundary, return zero.
        all_edges = set()
        for u, neighbours in rotation.items():
            for v in neighbours:
                all_edges.add(_canonical_edge(u, v))
        return {e: 0 for e in all_edges}

    V = gres.num_vertices
    E = gres.num_edges
    face_cycles = gres.face_cycles

    # Enumerate edges with stable index.
    all_edges: Set[frozenset] = set()
    for u, neighbours in rotation.items():
        for v in neighbours:
            all_edges.add(_canonical_edge(u, v))
    edge_list = sorted(all_edges, key=lambda e: tuple(sorted(map(repr, tuple(e)))))
    edge_to_idx = {e: i for i, e in enumerate(edge_list)}

    rows: List[List[int]] = []

    # 1. Cocycle equations -- one per face. RHS = 0.
    for face_cycle in face_cycles:
        row = [0] * (E + 1)
        for dart in face_cycle:
            u, v = dart
            row[edge_to_idx[_canonical_edge(u, v)]] ^= 1
        rows.append(row)

    # 2. Pairing on target_cycle: integral = 0. (target . target = 0
    #    on orientable surface.)
    row_target = [0] * (E + 1)
    for i in range(len(target_cycle) - 1):
        row_target[edge_to_idx[_canonical_edge(
            target_cycle[i], target_cycle[i + 1]
        )]] ^= 1
    row_target[E] = 0  # RHS
    rows.append(row_target)

    # 3. Pairing on other_cycle: integral = 1. (<target, other> = 1 by
    #    symplectic property.)
    row_other = [0] * (E + 1)
    for i in range(len(other_cycle) - 1):
        row_other[edge_to_idx[_canonical_edge(
            other_cycle[i], other_cycle[i + 1]
        )]] ^= 1
    row_other[E] = 1  # RHS
    rows.append(row_other)

    # 4. Tree-gauge: omega(tree edge) = 0. (V - 1 equations.)
    start = next(iter(rotation))
    parent, tree_edges = _bfs_spanning_tree(rotation, start)
    for tree_edge in tree_edges:
        row = [0] * (E + 1)
        row[edge_to_idx[tree_edge]] = 1
        rows.append(row)

    # 5. Gauss-Jordan over GF(2).
    _gf2_gauss_jordan(rows)

    # 6. Extract solution: for each pivot row, the leading-1 column is
    #    determined by the RHS.
    omega: Dict[frozenset, int] = {e: 0 for e in all_edges}
    for r_row in rows:
        # Find leading 1 in the data columns (not the RHS column).
        for c in range(E):
            if r_row[c] == 1:
                omega[edge_list[c]] = r_row[E]
                break
        else:
            # All zero row. If RHS is 1, system is inconsistent.
            if r_row[E] == 1:
                raise RuntimeError(
                    "linear-system PD cocycle: inconsistent constraints. "
                    "Check that (target_cycle, other_cycle) is a valid "
                    "symplectic basis with <target, other> = 1."
                )
    return omega


def symplectic_basis(
    rotation: Dict[Hashable, List[Hashable]],
) -> SymplecticBasisResult:
    """Extract 2g cycles forming a SYMPLECTIC basis for H_1(Sigma_g; Z/2).

    For genus 0: returns empty (no homology).

    For genus g >= 1, one handle included:
      1. `homology_generators` gives 2g simple cycles that form a basis.
      2. Their intersection matrix over GF(2) is computed by
         `intersection_number_mod_2`, which is right for simple cycles
         whether or not they share lines.
      3. The matrix is reduced to symplectic form. Take the first cycle
         a; take the first later cycle b with <a, b> = 1; replace every
         remaining cycle c by c + <c, b> a + <c, a> b, which meets neither
         a nor b; repeat on what remains.
      4. A cycle that step 3 left alone is returned as it was, a closed
         walk. A cycle that step 3 combined with others is returned as an
         edge set (a set of frozensets {u, v}): the sum mod 2 of the
         cycles combined.

    On one handle the two generators always meet once, so both come back
    unchanged as walks.

    Args:
        rotation: rotation system.

    Returns:
        SymplecticBasisResult with the 2g cycles (a_1, b_1, ..., a_g, b_g)
        and their intersection matrix, which is block-diagonal with
        [[0, 1], [1, 0]] blocks. `cycles` holds closed walks, and edge
        sets for the cycles that had to be combined;
        `poincare_dual_cocycle_general` and `dual_cocycles` take either.

    Raises:
        RuntimeError if the generators' intersection matrix is singular
            over GF(2). That cannot happen for a cellular embedding, so
            it points to an input that is not one.
    """
    hom = homology_generators(rotation)
    g = hom.genus
    if g == 0:
        return SymplecticBasisResult(
            genus=0,
            cycles=[],
            intersection_matrix=[],
            starting_cycles=[],
        )
    starting_cycles = list(hom.cycles)
    twog = 2 * g

    # The intersection matrix of the generators.
    J = [[0] * twog for _ in range(twog)]
    for i in range(twog):
        for j in range(i + 1, twog):
            x = intersection_number_mod_2(
                starting_cycles[i], starting_cycles[j], rotation,
            )
            J[i][j] = J[j][i] = x

    def pair(x: List[int], y: List[int]) -> int:
        """<x, y> for two combinations of the generators."""
        total = 0
        for i in range(twog):
            if x[i]:
                for j in range(twog):
                    if y[j] and J[i][j]:
                        total ^= 1
        return total

    # Each working vector says which generators are summed.
    remaining: List[List[int]] = [
        [1 if i == j else 0 for j in range(twog)] for i in range(twog)
    ]
    chosen: List[List[int]] = []
    while remaining:
        a = remaining.pop(0)
        partner = None
        for idx, cand in enumerate(remaining):
            if pair(a, cand) == 1:
                partner = idx
                break
        if partner is None:
            raise RuntimeError(
                f"symplectic_basis: the intersection matrix of the homology "
                f"generators is singular over GF(2), which cannot happen for "
                f"a cellular embedding on an orientable surface. Genus {g}; "
                f"matrix {J}."
            )
        # Put the partner next to `a`, as a swap, so that the cycles that
        # need no combining keep the order they had.
        if partner != 0:
            remaining[0], remaining[partner] = remaining[partner], remaining[0]
        b = remaining.pop(0)
        for c in remaining:
            with_b = pair(c, b)
            with_a = pair(c, a)
            if with_b:
                for k in range(twog):
                    c[k] ^= a[k]
            if with_a:
                for k in range(twog):
                    c[k] ^= b[k]
        chosen.append(a)
        chosen.append(b)

    cycles: List = []
    for vec in chosen:
        members = [i for i in range(twog) if vec[i]]
        if len(members) == 1:
            cycles.append(starting_cycles[members[0]])
        else:
            edge_set: Set[frozenset] = set()
            for i in members:
                edge_set ^= cycle_to_edge_set(starting_cycles[i])
            cycles.append(edge_set)

    M = [[pair(chosen[i], chosen[j]) if i != j else 0 for j in range(twog)]
         for i in range(twog)]
    return SymplecticBasisResult(
        genus=g,
        cycles=cycles,
        intersection_matrix=M,
        starting_cycles=starting_cycles,
    )


def dual_cocycles(
    basis_cycles: list,
    rotation: Dict[Hashable, List[Hashable]],
) -> List[Dict[frozenset, int]]:
    """The 2g cocycles dual to a symplectic basis, all from one elimination.

    For basis cycles (c_0, ..., c_{2g-1}) ordered (a_1, b_1, ..., a_g, b_g),
    the k-th cocycle returned is the one `poincare_dual_cocycle_general(k,
    basis_cycles, rotation)` returns: the closed cochain omega_k, zero on
    the edges of the spanning tree, with

        omega_k(c_j) = 1 if j is the partner of k (k XOR 1), else 0.

    It is the Poincare dual of c_k. The result is the same as 2g calls of
    `poincare_dual_cocycle_general`; this routine solves the one linear
    system over GF(2) once for all 2g right-hand sides, with each equation
    held as one whole number, and is much quicker on large networks.

    Args:
        basis_cycles: 2g cycles, each a closed walk or an edge set, as
            `symplectic_basis` returns them.
        rotation: rotation system.

    Returns:
        A list of 2g dicts, each mapping every edge (a frozenset {u, v})
        to 0 or 1. Empty for genus 0.

    Raises:
        ValueError if the number of cycles is not 2g.
        RuntimeError if the system has no solution or more than one,
            which means the cycles are not a basis of H_1.
    """
    gres = genus_from_rotation_system(rotation)
    g = gres.genus
    if g == 0:
        return []
    twog = len(basis_cycles)
    if twog != 2 * g:
        raise ValueError(
            f"expected {2 * g} basis cycles for genus {g}, got {twog}"
        )

    ordered = _ordered_edges(rotation)
    start = next(iter(rotation))
    _, tree_edges = _bfs_spanning_tree(rotation, start)
    # Unknowns: the edges off the tree. Tree edges are zero by the gauge.
    column: Dict[frozenset, int] = {}
    for u, v in ordered:
        key = _canonical_edge(u, v)
        if key not in tree_edges:
            column[key] = len(column)
    C = len(column)

    rows: List[int] = []
    # 1. Closed: each face sums to 0.
    for face_cycle in gres.face_cycles:
        mask = 0
        for u, v in face_cycle:
            col = column.get(_canonical_edge(u, v))
            if col is not None:
                mask ^= 1 << col
        rows.append(mask)
    # 2. Pairing with each basis cycle. Right-hand side k sits at bit C + k.
    for j, cyc in enumerate(basis_cycles):
        mask = 0
        for e in _cycle_or_edge_set_to_edge_set(cyc):
            col = column.get(e)
            if col is not None:
                mask ^= 1 << col
        mask |= 1 << (C + (j ^ 1))
        rows.append(mask)

    # Gauss-Jordan over GF(2) on the first C bits.
    low = (1 << C) - 1
    pivot_of: Dict[int, int] = {}
    rank = 0
    for col in range(C):
        bit = 1 << col
        found = None
        for r in range(rank, len(rows)):
            if rows[r] & bit:
                found = r
                break
        if found is None:
            continue
        rows[rank], rows[found] = rows[found], rows[rank]
        pivot_row = rows[rank]
        for r in range(len(rows)):
            if r != rank and rows[r] & bit:
                rows[r] ^= pivot_row
        pivot_of[col] = rank
        rank += 1
    for r in range(rank, len(rows)):
        if rows[r] >> C:
            raise RuntimeError(
                "dual_cocycles: the pairing conditions cannot all be met. "
                "The cycles given are not a basis of H_1 for this embedding."
            )
    if rank != C:
        raise RuntimeError(
            f"dual_cocycles: the cocycles are not determined ({rank} "
            f"independent conditions on {C} unknowns). The cycles given are "
            f"not a basis of H_1 for this embedding."
        )

    out: List[Dict[frozenset, int]] = []
    for k in range(twog):
        omega: Dict[frozenset, int] = {}
        for u, v in ordered:
            key = _canonical_edge(u, v)
            col = column.get(key)
            if col is None:
                omega[key] = 0
            else:
                omega[key] = (rows[pivot_of[col]] >> (C + k)) & 1
        out.append(omega)
    return out
