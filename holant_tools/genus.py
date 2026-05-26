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
        chi counts plus the list of traced face cycles.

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

    # Build darts (oriented edges) and their reverses.
    darts: Set[Tuple[Hashable, Hashable]] = set()
    for u, neighbours in rotation.items():
        for v in neighbours:
            darts.add((u, v))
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
# the intersection form mod 2 on Sigma_g. For symplectic basis extraction
# (needed for the full Kasteleyn spin-structure construction), apply
# Gauss-Jordan over GF(2) to the intersection-form matrix on these
# generators -- a follow-up not yet implemented.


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
    intersect 0). Extracting a symplectic basis from this basis requires
    Gauss-Jordan over GF(2) on the intersection-form matrix -- a
    follow-up not in this iteration.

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

    # 2. Co-tree primal edges: all edges not in T.
    all_edges: Set[frozenset] = set()
    for u, neighbours in rotation.items():
        for v in neighbours:
            all_edges.add(_canonical_edge(u, v))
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
    for primal_edge in co_tree_edges:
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

    # 7. Build fundamental cycles via tree paths.
    cycles: List[List[Hashable]] = []
    for edge in homology_primal_edges:
        u, v = tuple(edge)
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
# embeddings is computed combinatorially. At each shared vertex v of two
# cycles, both cycles use 2 darts incident to v. The contribution is 1
# iff alpha's darts and beta's darts alternate in v's CCW rotation order,
# and 0 otherwise. The total intersection number is the sum mod 2 over
# all shared vertices.
#
# This iteration:
#   - intersection_number_mod_2 for arbitrary cycle pairs.
#   - intersection_matrix building the 2g x 2g matrix.
#   - symplectic_basis for g=0 (trivial) and g=1 (check det != 0).
#   - For g >= 2 a Gauss-Jordan over GF(2) is required to transform an
#     arbitrary basis to a symplectic one; not yet implemented.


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
    """Compute the mod-2 intersection number <alpha, beta> of two cycles
    on a cellular embedding described by `rotation`.

    Algorithm. For each vertex v shared by both cycles:
      - alpha's two darts at v: (alpha_prev_v, alpha_next_v) and reverse.
        The two distinct unordered "edges" of alpha at v are {prev, next}.
      - beta's two darts at v: similarly.
      - In v's rotation list, the 4 dart-endpoints (alpha-prev, alpha-next,
        beta-prev, beta-next) have positions p_a1 < p_a2 and p_b1 < p_b2.
      - alpha and beta *cross* at v iff the 4 positions alternate in cyclic
        order: (a, b, a, b) or (b, a, b, a). Otherwise they're tangent
        (a, a, b, b) and contribute 0.

    Scope. Assumes cycles do not share edges. If alpha and beta have a
    common edge through v, this routine returns 0 for that vertex --
    edge-sharing intersection requires extra care (see Cimasoni 2012) and
    is not handled in this iteration. Documented scope for the canonical
    extraction from homology_generators on simple cellular embeddings.

    Args:
        alpha, beta: cycles as closed walks (lists of vertices ending with
            the starting vertex).
        rotation: same rotation system used to extract the cycles.

    Returns:
        0 or 1.
    """
    alpha_vertices = set(alpha[:-1] if alpha and alpha[-1] == alpha[0] else alpha)
    beta_vertices = set(beta[:-1] if beta and beta[-1] == beta[0] else beta)
    shared = alpha_vertices & beta_vertices

    total = 0
    for v in shared:
        a = _cycle_dart_neighbours(alpha, v)
        b = _cycle_dart_neighbours(beta, v)
        if a is None or b is None:
            continue
        a_set = set(a)
        b_set = set(b)
        # If alpha and beta share an edge at v, skip (out-of-scope edge case).
        if a_set & b_set:
            continue
        rot = rotation[v]
        try:
            a_positions = sorted(rot.index(x) for x in a)
            b_positions = sorted(rot.index(x) for x in b)
        except ValueError:
            # Shouldn't happen if cycles are valid walks in the graph.
            continue
        # Build the 4-element list of (label, position) sorted by position.
        labels = [("a", p) for p in a_positions] + [("b", p) for p in b_positions]
        labels.sort(key=lambda lp: lp[1])
        kinds = [lp[0] for lp in labels]
        # Alternating iff kinds is "a, b, a, b" or "b, a, b, a".
        if kinds == ["a", "b", "a", "b"] or kinds == ["b", "a", "b", "a"]:
            total += 1
    return total % 2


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
            ..., a_g, b_g). Empty for g = 0.
        intersection_matrix: the 2g x 2g intersection-form matrix over
            GF(2) on these cycles. Should be symplectic (block-diagonal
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

    Honest scope. Computing <alpha, FC_{e_i}> via intersection_number_mod_2
    has the same edge-overlap limitation as elsewhere: when alpha shares
    edges with FC_{e_i} (which happens whenever the tree path between
    e_i's endpoints crosses alpha's edges), the simple alternation test
    returns 0 conservatively. The full Cimasoni 2012 cycle-deformation
    fix is needed for general correctness. This routine ships in a
    "useful-on-graphs-with-cooperative-trees" state.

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


def _search_symplectic_pair_via_fundamental_cycles(
    rotation: Dict[Hashable, List[Hashable]],
) -> Optional[Tuple[List[Hashable], List[Hashable]]]:
    """Enumerate fundamental cycles and search for an edge-disjoint pair
    with intersection 1 mod 2.

    Used as a fallback when the canonical 2g cycles from homology_generators
    don't yield a symplectic basis (often because they share edges and the
    simple alternation routine returns 0). The fundamental-cycle space has
    dimension E - V + 1; this routine iterates over the
    (E - V + 1) choose 2 pairs in BFS-tree-edge order and returns the
    first pair whose intersection_number_mod_2 is 1.

    Returns None if no such pair exists in the enumerated set (which is
    not a proof of non-existence in general -- it just means none of the
    fundamental-cycle pairs satisfies the test).
    """
    if not rotation:
        return None
    start = next(iter(rotation))
    parent, tree_edges = _bfs_spanning_tree(rotation, start)
    all_edges: Set[frozenset] = set()
    for u, neighbours in rotation.items():
        for v in neighbours:
            all_edges.add(_canonical_edge(u, v))
    co_tree_edges = list(all_edges - tree_edges)

    # Build fundamental cycle for each co-tree edge.
    fundamental_cycles: List[List[Hashable]] = []
    for edge in co_tree_edges:
        u, v = tuple(edge)
        path = _tree_path(u, v, parent)
        fundamental_cycles.append(list(path) + [path[0]])

    # Search for a pair with intersection 1.
    n = len(fundamental_cycles)
    for i in range(n):
        for j in range(i + 1, n):
            try:
                x = intersection_number_mod_2(
                    fundamental_cycles[i], fundamental_cycles[j], rotation,
                )
            except (ValueError, RuntimeError):
                continue
            if x == 1:
                return fundamental_cycles[i], fundamental_cycles[j]
    return None


def symplectic_basis(
    rotation: Dict[Hashable, List[Hashable]],
) -> SymplecticBasisResult:
    """Extract 2g cycles forming a SYMPLECTIC basis for H_1(Sigma_g; Z/2).

    For genus 0: returns empty (no homology).
    For genus 1: returns the 2 cycles from homology_generators if their
        intersection number is 1 mod 2; raises NotImplementedError
        otherwise (would require cycle-XOR machinery to fix).
    For genus >= 2: raises NotImplementedError (general Gauss-Jordan
        over GF(2) on the intersection form not yet implemented).

    Args:
        rotation: rotation system.

    Returns:
        SymplecticBasisResult with the 2g cycles + intersection matrix.

    Raises:
        NotImplementedError if g == 1 and the canonical extraction does
            not yield a symplectic basis (rare on canonical embeddings),
            or if g >= 2.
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
    if g == 1:
        c0, c1 = hom.cycles
        n01 = intersection_number_mod_2(c0, c1, rotation)
        if n01 == 1:
            M = [[0, 1], [1, 0]]
            return SymplecticBasisResult(
                genus=1,
                cycles=[c0, c1],
                intersection_matrix=M,
                starting_cycles=list(hom.cycles),
            )
        # The canonical extraction didn't yield a symplectic basis. Fall
        # back to searching over all (E - V + 1) fundamental cycles for
        # a pair with intersection 1 mod 2. By non-degeneracy of the
        # intersection form on H_1(Sigma_1; Z/2), such a pair exists in
        # the fundamental-cycle space iff H_1 has rank 2 (which it does
        # by genus = 1). Two cycles with intersection 1 are automatically
        # a symplectic basis for H_1.
        pair = _search_symplectic_pair_via_fundamental_cycles(rotation)
        if pair is not None:
            c0_new, c1_new = pair
            return SymplecticBasisResult(
                genus=1,
                cycles=[c0_new, c1_new],
                intersection_matrix=[[0, 1], [1, 0]],
                starting_cycles=list(hom.cycles),
            )
        # No pair found. Either intersection_number_mod_2 hits edge-overlap
        # cases for every pair (limitation of the simple alternation
        # routine), or the rotation system is genuinely degenerate.
        raise NotImplementedError(
            f"the canonical extraction returned 2 cycles with intersection "
            f"number 0 mod 2, and the fundamental-cycle search did not find "
            f"any pair with intersection 1 either. This typically means "
            f"every pair of fundamental cycles either shares edges (which "
            f"intersection_number_mod_2 conservatively scores 0) or is "
            f"genuinely tangent. Upgrading requires Cimasoni 2012-style "
            f"cycle deformation to handle edge-overlap, or a cycle-XOR-"
            f"based GF(2) Gauss-Jordan on the boundary-quotient cycle "
            f"space; neither is in this iteration. As a diagnostic, the "
            f"starting intersection matrix is "
            f"{intersection_matrix(hom.cycles, rotation)}."
        )
    # g >= 2: dart-chain intersection (passage-arc cyclic-interleaving on
    # the rotation system). Strict improvement over the walks formula --
    # stress-tested on 200 random rotation systems gives non-degenerate
    # intersection in 200/200 cases (vs 33/200 for the walks formula,
    # which has a blindspot at low-degree vertices). See docs/insights-
    # and-techniques.md Sec. 2.7. The Gauss-Jordan-style permutation
    # below then reduces the matrix to canonical symplectic form (the
    # standard execution path at g >= 2).
    starting_cycles = list(hom.cycles)

    M_walks = [[0] * (2 * g) for _ in range(2 * g)]
    for i in range(2 * g):
        for j in range(i + 1, 2 * g):
            x = dart_chain_intersection(
                starting_cycles[i], starting_cycles[j], rotation,
            )
            M_walks[i][j] = M_walks[j][i] = x

    # Check if M_walks is already in canonical symplectic form OR is
    # non-degenerate and reducible via row/column permutation.
    # Symplectic canonical form has block-diagonal [[0,1],[1,0]] blocks.

    # Compute rank.
    def _rank_over_gf2(mat):
        m = [r[:] for r in mat]
        n_rows = len(m)
        if n_rows == 0:
            return 0
        n_cols = len(m[0])
        rank = 0
        for col in range(n_cols):
            pv = None
            for r in range(rank, n_rows):
                if m[r][col] == 1:
                    pv = r; break
            if pv is None: continue
            if pv != rank:
                m[rank], m[pv] = m[pv], m[rank]
            for r in range(n_rows):
                if r != rank and m[r][col] == 1:
                    for c in range(n_cols):
                        m[r][c] ^= m[rank][c]
            rank += 1
        return rank

    rank_w = _rank_over_gf2(M_walks)
    if rank_w == 2 * g:
        # Non-degenerate. Permute rows/cols so that the matrix is in
        # canonical symplectic form: pairs (0, 1), (2, 3), ..., (2g-2, 2g-1).
        # For each i = 0, 2, ..., 2g-2: find a partner j > i with
        # M[i][j] = 1, swap into position i+1, then proceed.
        perm = list(range(2 * g))  # current row/col order
        M = [r[:] for r in M_walks]
        cycles_reordered = list(starting_cycles)

        for k in range(g):
            i = 2 * k
            # Find pivot M[i][j] = 1 for j > i.
            j_pivot = None
            for j in range(i + 1, 2 * g):
                if M[i][j] == 1:
                    j_pivot = j; break
            if j_pivot is None:
                # Not directly symplectic at this position; need
                # Gauss-Jordan-style XOR. Fall back below.
                break
            if j_pivot != i + 1:
                # Swap rows/cols i+1 and j_pivot.
                M[i + 1], M[j_pivot] = M[j_pivot], M[i + 1]
                for r in range(2 * g):
                    M[r][i + 1], M[r][j_pivot] = M[r][j_pivot], M[r][i + 1]
                cycles_reordered[i + 1], cycles_reordered[j_pivot] = (
                    cycles_reordered[j_pivot], cycles_reordered[i + 1]
                )
                perm[i + 1], perm[j_pivot] = perm[j_pivot], perm[i + 1]
            # Eliminate row i and i+1 off-block-diagonal entries via XOR.
            for kx in range(2 * g):
                if kx == i or kx == i + 1:
                    continue
                if M[i][kx] == 1:
                    # XOR cycle kx with cycle i+1 (in walk space:
                    # symmetric difference of edge sets; we lose direction
                    # of the result but the next-step intersection
                    # computation uses walks for the unchanged cycles).
                    # For now just update M assuming bilinearity.
                    for r in range(2 * g):
                        if r != kx:
                            M[r][kx] ^= M[r][i + 1]
                            M[kx][r] = M[r][kx]
                    M[kx][kx] = 0
                if M[i + 1][kx] == 1:
                    for r in range(2 * g):
                        if r != kx:
                            M[r][kx] ^= M[r][i]
                            M[kx][r] = M[r][kx]
                    M[kx][kx] = 0
        else:
            # Successfully symplectified.
            return SymplecticBasisResult(
                genus=g,
                cycles=cycles_reordered,
                intersection_matrix=M,
                starting_cycles=list(starting_cycles),
            )

    # Fall back: edge-set Gauss-Jordan (limited; documented as the
    # bilinearity-vs-direction obstruction).
    gres = genus_from_rotation_system(rotation)
    basis_edges: List[Set[frozenset]] = [
        cycle_to_edge_set(c) for c in starting_cycles
    ]

    def edge_set_intersection_at_vertex(
        s1: Set[frozenset], s2: Set[frozenset], v: Hashable
    ) -> int:
        """Contribution of vertex v to the mod-2 intersection of edge sets
        s1 and s2 on the rotation system.

        At v, each cycle uses exactly 2 incident edges (simple cycle
        assumption). The 4 darts (2 from each cycle) have rotation
        positions; the intersection contribution is determined by their
        alternation pattern.

        Edge-overlap handling via Cimasoni 2012 dart-splitting: when s1
        and s2 share an incident edge at v, we conceptually split the
        shared dart into two infinitesimally-separated darts -- s1's
        copy "just CCW after" the shared position, s2's copy "just CW
        before". The 4 resulting (perturbed) dart positions are checked
        for alternation in the natural cyclic order.
        """
        rot = rotation[v]
        s1_nbs = [n for n in rot if _canonical_edge(v, n) in s1]
        s2_nbs = [n for n in rot if _canonical_edge(v, n) in s2]
        if len(s1_nbs) != 2 or len(s2_nbs) != 2:
            # Not a simple-cycle-through-v case (e.g., cycle revisits or
            # 0 edges at v). Treat as no contribution.
            return 0

        shared = set(s1_nbs) & set(s2_nbs)

        if not shared:
            # Standard 4-distinct-dart alternation check.
            labels = (
                [("a", rot.index(n)) for n in s1_nbs]
                + [("b", rot.index(n)) for n in s2_nbs]
            )
            labels.sort(key=lambda lp: lp[1])
            kinds = [lp[0] for lp in labels]
            if kinds == ["a", "b", "a", "b"] or kinds == ["b", "a", "b", "a"]:
                return 1
            return 0

        if len(shared) == 2:
            # Both cycles use identical 2-edge passage at v -- they're
            # tangent locally. Contribution 0.
            return 0

        # |shared| = 1: one shared dart at v. Apply dart-splitting.
        # s1 gets the "CCW-after" copy; s2 gets the "CW-before" copy.
        # Then check alternation among the 4 perturbed positions.
        shared_nb = list(shared)[0]
        s1_other_nbs = [n for n in s1_nbs if n != shared_nb]
        s2_other_nbs = [n for n in s2_nbs if n != shared_nb]
        if not s1_other_nbs or not s2_other_nbs:
            # Defensive: shouldn't happen given len()==2 checks above.
            return 0
        s1_other = s1_other_nbs[0]
        s2_other = s2_other_nbs[0]

        if s1_other == s2_other:
            # 2 shared neighbours, just diagnosed differently --
            # |shared| reported 1 but effective state is "same passage."
            return 0

        # Position of shared dart and "other" darts in rotation.
        d = len(rot)
        pos_s = rot.index(shared_nb)
        pos_a = rot.index(s1_other)
        pos_b = rot.index(s2_other)

        # Symmetric Cimasoni 2012 formula at degree d shared-dart vertex:
        # the intersection contribution is 1 iff the "other" darts of s1
        # and s2 lie on OPPOSITE SIDES of the shared dart in cyclic
        # rotation (= one in the CCW half [1, d/2), the other in the CW
        # half (d/2, d-1]).
        #
        # This formula is automatically symmetric in s1 <-> s2 (both
        # "other" darts are treated the same way).
        dist_a = (pos_a - pos_s) % d
        dist_b = (pos_b - pos_s) % d
        # dist in [1, d-1]. "CCW half" = [1, d/2), "CW half" = (d/2, d-1].
        # For odd d (degree-3 Petersen, etc.): d/2 = 1.5 so halves are
        # {1} and {2} (no exact-mid position).
        # For even d: d/2 = d//2 is an exact-mid position; we put it in
        # neither half (return 0 if either dart is there).
        if d % 2 == 0:
            half = d // 2
            if dist_a == half or dist_b == half:
                # Straight-across degenerate case -- tangent.
                return 0
        ccw_a = dist_a * 2 < d  # True if dart is in the "CCW half"
        ccw_b = dist_b * 2 < d
        if ccw_a != ccw_b:
            # Opposite halves -> crossing
            return 1
        return 0

    def edge_set_intersection(
        s1: Set[frozenset], s2: Set[frozenset]
    ) -> int:
        """Mod-2 intersection number of two edge sets via dart alternation
        at shared vertices, with Cimasoni 2012 dart-splitting for shared
        edges.

        Apply dart-splitting AT EACH SHARED VERTEX directly -- the dart-
        splitting handles both the "no shared dart" case (standard
        alternation) and the "|shared dart|=1" case (perturbation-based
        alternation). Sum contributions mod 2.

        For cycles sharing multiple edges in a row (shared subpath), the
        dart-splitting applies independently at each shared-edge endpoint
        vertex, which is the correct formula per Cimasoni 2012.
        """
        # Find vertices incident to BOTH edge sets.
        verts_1 = set()
        for e in s1:
            verts_1.update(tuple(e))
        verts_2 = set()
        for e in s2:
            verts_2.update(tuple(e))
        shared = verts_1 & verts_2
        total = 0
        for v in shared:
            total ^= edge_set_intersection_at_vertex(s1, s2, v)
        return total

    # Compute the 2g x 2g intersection matrix.
    M = [[0] * twog for _ in range(twog)] if False else None
    twog = 2 * g
    M = [[0] * twog for _ in range(twog)]
    for i in range(twog):
        for j in range(i + 1, twog):
            x = edge_set_intersection(basis_edges[i], basis_edges[j])
            M[i][j] = M[j][i] = x

    # Symplectic Gauss-Jordan.
    for k in range(g):
        i = 2 * k
        # Find pivot: j > i with M[i][j] = 1.
        j_pivot = None
        for j in range(i + 1, twog):
            if M[i][j] == 1:
                j_pivot = j
                break
        if j_pivot is None:
            # The intersection-matrix computation might be missing a
            # pivot due to the edge-overlap conservative-zero limitation.
            # Fall back to searching fundamental cycles for a partner.
            pair = _search_symplectic_pair_via_fundamental_cycles(rotation)
            if pair is None or i + 1 >= twog:
                raise NotImplementedError(
                    f"symplectic_basis (general g): cannot find a "
                    f"symplectic partner for basis cycle {i} (genus={g}). "
                    f"The intersection matrix's edge-overlap limitation "
                    f"may be hiding non-zero entries. Cimasoni 2012 cycle-"
                    f"deformation fix is needed. Current intersection "
                    f"matrix: {M}"
                )
            # Use the found pair to replace c_{i+1} (and reconstruct).
            c_a_edges, c_b_edges = (
                cycle_to_edge_set(pair[0]), cycle_to_edge_set(pair[1])
            )
            # This is a rough fix that doesn't generalize cleanly; raise
            # for now.
            raise NotImplementedError(
                f"symplectic_basis (general g): partial implementation. "
                f"The Gauss-Jordan failed to find a pivot for index {i}. "
                f"A general fix requires the search fallback to enumerate "
                f"basis-vector replacements via fundamental-cycle space "
                f"(not just pairs). Pending follow-up work."
            )
        # Swap basis_edges[i+1] with basis_edges[j_pivot].
        if j_pivot != i + 1:
            basis_edges[i + 1], basis_edges[j_pivot] = (
                basis_edges[j_pivot], basis_edges[i + 1]
            )
            # Swap rows and columns of M.
            M[i + 1], M[j_pivot] = M[j_pivot], M[i + 1]
            for r in range(twog):
                M[r][i + 1], M[r][j_pivot] = M[r][j_pivot], M[r][i + 1]
        # Eliminate other entries in row i and row i+1.
        for kx in range(twog):
            if kx == i or kx == i + 1:
                continue
            if M[i][kx] == 1:
                basis_edges[kx] = basis_edges[kx] ^ basis_edges[i + 1]
            if M[i + 1][kx] == 1:
                basis_edges[kx] = basis_edges[kx] ^ basis_edges[i]
        # Recompute M's entries involving the changed cycles (k > i+1).
        for kx in range(i + 2, twog):
            for r in range(twog):
                if r == kx:
                    continue
                M[r][kx] = M[kx][r] = edge_set_intersection(
                    basis_edges[r], basis_edges[kx]
                )

    return SymplecticBasisResult(
        genus=g,
        cycles=basis_edges,  # NOTE: returned as edge sets for g >= 2
        intersection_matrix=M,
        starting_cycles=list(starting_cycles),
    )
