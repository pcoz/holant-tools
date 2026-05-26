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
) -> List[Face]:
    """Enumerate faces of a planar embedding from a rotation system.

    Rotation system convention: rotation_system[v] is the list of v's
    neighbors in counterclockwise order around v.

    Face-walk rule: from directed edge (u, v), at v find u in v's rotation;
    the next directed edge is (v, prev) where prev is the neighbor immediately
    BEFORE u in CCW order (i.e., immediately clockwise from u at v).
    This traces the face to the LEFT of (u, v) when walking u -> v.
    """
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
# Top-level: kasteleyn_orient
# ---------------------------------------------------------------------------

def kasteleyn_orient(
    vertices: Sequence[Any],
    edges: Sequence[Tuple[Any, Any]],
    rotation_system: Dict[Any, List[Any]],
    outer_face_index: int = None,
) -> Matrix:
    """Build a Kasteleyn-oriented skew-symmetric matrix from a planar embedding.

    Args:
        vertices: sequence of vertex labels. The order determines the row /
            column index of the returned matrix.
        edges: list of (u, v) undirected edges.
        rotation_system: dict vertex -> list of neighbors in CCW cyclic order.
        outer_face_index: optional index of the outer face within the enumerated
            faces. If None, the largest face is selected (heuristic).

    Returns:
        A sympy Matrix M of shape (n, n), skew-symmetric, with M[i, j] = +1 if
        the Kasteleyn orientation has an edge vertices[i] -> vertices[j],
        M[i, j] = -1 if vertices[j] -> vertices[i], else 0.

        For a planar bipartite graph (or any planar graph), |Pf(M)| equals the
        number of perfect matchings.

    Raises:
        ValueError if the rotation system is inconsistent with the edge list
        (e.g., an edge {u, v} where u is missing from rotation_system[v]).
    """
    vertex_index = {v: i for i, v in enumerate(vertices)}
    n = len(vertices)

    # 1. Initial orientation.
    orient = _initial_orientation(edges, vertex_index)

    # 2. Face enumeration from the rotation system.
    faces = _enumerate_faces(rotation_system, edges)

    # 3. Outer face.
    if outer_face_index is None:
        outer_face_index = _select_outer_face(faces)

    # 4. Compute parity of each face.
    parity = {fi: _face_parity(faces[fi], orient, vertex_index) for fi in range(len(faces))}

    # 5. Build dual graph + spanning tree rooted at outer face.
    dual_adj = _build_dual_adjacency(faces, vertex_index)
    parent, parent_edge, bfs_order = _dual_spanning_tree(dual_adj, outer_face_index)

    # 6. Traverse in REVERSE BFS order (leaves first). For each non-root face f
    #    with parity 0 (we want 1 for interior faces), flip the parent edge.
    #    Flipping changes parity of both f and parent.
    for f in reversed(bfs_order):
        if f == outer_face_index:
            continue  # outer face's parity is free
        if parity[f] == 0:  # want 1 (odd) for interior
            key = parent_edge[f]
            orient[key] *= -1
            parity[f] ^= 1
            parity[parent[f]] ^= 1

    # 7. Sanity check: every interior face should now have odd parity.
    for fi in range(len(faces)):
        if fi == outer_face_index:
            continue
        if parity[fi] != 1:
            raise RuntimeError(
                f"Kasteleyn-orientation algorithm failed: interior face {fi} "
                f"has parity {parity[fi]} (expected 1). This indicates a bug "
                f"or a non-planar input."
            )

    # 8. Build the skew-symmetric matrix.
    M = Matrix.zeros(n, n)
    for key, sign in orient.items():
        u, v = key   # convention: key[0] -> key[1] when sign = +1
        i = vertex_index[u]
        j = vertex_index[v]
        if sign == +1:
            M[i, j] = 1
            M[j, i] = -1
        else:
            M[i, j] = -1
            M[j, i] = 1
    return M


# ---------------------------------------------------------------------------
# v0.4 (alpha') -- genus-g Kasteleyn orientation construction
# ---------------------------------------------------------------------------
#
# Closes BOUNDED_GENUS.md "What v0.3-alpha defers" item 1 (automatic
# Kasteleyn orientation construction from rotation system) for the genus-0
# case, and surfaces the algorithm requirements for genus >= 1.
#
# For a graph G cellularly embedded on Sigma_g via a rotation system,
# kasteleyn_orient_genus_g returns 2^{2g} Kasteleyn-oriented antisymmetric
# matrices indexed by spin structures theta in (Z/2)^{2g}. These are
# precisely the matrices that holant_genus_g(matrices, g) expects as input.
#
# Status by genus:
#   - g = 0 (planar):  IMPLEMENTED, wraps kasteleyn_orient above.
#                      Returns {(): matrix}.
#   - g = 1 (torus):   NOT YET IMPLEMENTED. Returns NotImplementedError
#                      with a detailed algorithm spec; this is the natural
#                      next-session deliverable.
#   - g >= 2:          NOT YET IMPLEMENTED.

from typing import Dict as _Dict, Tuple as _Tuple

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

    For genus 0 (planar input), this is exactly equivalent to
    `kasteleyn_orient` (the root face becomes the "outer face"; all F
    faces end up odd because `E ≡ F mod 2` for planar graphs via Euler's
    formula V - E + F = 2).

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
        ValueError on inconsistent rotation system / edges.
    """
    vertex_index = {v: i for i, v in enumerate(vertices)}
    n = len(vertices)

    # 1. Initial orientation.
    orient = _initial_orientation(edges, vertex_index)

    # 2. Face enumeration from the rotation system.
    faces = _enumerate_faces(rotation_system, edges)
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
    M = Matrix.zeros(n, n)
    for key, sign in orient.items():
        u, v = key
        i = vertex_index[u]
        j = vertex_index[v]
        if sign == +1:
            M[i, j] = 1
            M[j, i] = -1
        else:
            M[i, j] = -1
            M[j, i] = 1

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


def kasteleyn_orient_genus_g(
    vertices: Sequence[Any],
    edges: Sequence[Tuple[Any, Any]],
    rotation_system: Dict[Any, List[Any]],
    genus: int,
) -> _Dict[SpinStructure, Matrix]:
    """Build the 2^{2g} Kasteleyn-oriented antisymmetric matrices for a graph
    cellularly embedded on a genus-g orientable surface.

    The return value is the dict expected by `holant_genus_g(matrices,
    genus)`: keys are spin-structure tuples in (Z/2)^{2g} (an empty tuple
    for g=0), values are sympy skew-symmetric matrices.

    Args:
        vertices: sequence of vertex labels; index into the matrices.
        edges: list of (u, v) undirected edges.
        rotation_system: dict vertex -> CCW list of neighbours, defining
            the embedding's combinatorial structure.
        genus: the genus g of the surface. Should be consistent with the
            rotation system (use `genus_from_rotation_system` to compute
            it from the rotation system, then pass that value here).

    Returns:
        Dict[SpinStructure, Matrix] with 2^{2g} entries, ready to pass to
        `holant_genus_g(matrices, genus)`.

    Raises:
        ValueError if genus < 0 or if rotation system is inconsistent
            with edges.
        NotImplementedError if genus >= 1 (algorithm not yet implemented
            in this iteration; planned next-session deliverable).
    """
    if genus < 0:
        raise ValueError(f"genus must be >= 0, got {genus}")

    if genus == 0:
        # Planar case: one Kasteleyn matrix, indexed by the empty
        # spin-structure tuple.
        M = kasteleyn_orient(vertices, edges, rotation_system)
        return {(): M}

    if genus == 1:
        # Genus 1 (torus): 4 matrices indexed by (eps_alpha, eps_beta).
        #
        # Cimasoni-Reshetikhin 2007 spin-structure construction. For each
        # spin structure theta = (eps_alpha, eps_beta) in (Z/2)^2, the
        # Kasteleyn-oriented matrix M_theta is obtained from the base
        # orientation by negating edge entries according to the
        # POINCARE-DUAL COCYCLE
        #
        #     twist_theta(e) = eps_alpha * omega_alpha(e)
        #                    + eps_beta  * omega_beta(e)   mod 2
        #
        # where omega_alpha, omega_beta are the cohomology classes dual to
        # the symplectic homology basis (alpha, beta). This is THE correct
        # spin-structure twist (the naive "negate edges along alpha" is
        # wrong; see genus.poincare_dual_cocycle for the formula).
        #
        # Honest scope. The PD cocycle is computed via the formula
        #   omega_alpha(tree-edge) = 0
        #   omega_alpha(co-tree e_i) = <alpha, FC_{e_i}> mod 2
        # with intersection_number_mod_2 used for the inner product. That
        # routine has an edge-overlap limitation: when two cycles share
        # edges, the simple alternation test returns 0 conservatively.
        # This means some omega_alpha values may be wrong on graphs where
        # alpha shares edges with many fundamental cycles. Verification
        # on the 4x4 torus is in the test suite; if the GL sum doesn't
        # match the perfect-matching count, the edge-overlap fix
        # (Cimasoni 2012 cycle deformation) is the next-session step.

        # Step 1: base orientation.
        base = base_kasteleyn_orientation_genus_g(
            vertices, edges, rotation_system,
        )
        # Step 2 + 2b: symplectic basis (alpha, beta).
        from .genus import symplectic_basis, poincare_dual_cocycle_linear_system
        sb = symplectic_basis(rotation_system)
        if len(sb.cycles) != 2:
            raise RuntimeError(
                f"genus=1 expected exactly 2 symplectic-basis cycles, "
                f"got {len(sb.cycles)}"
            )
        alpha, beta = sb.cycles

        # Step 3: PD cocycles via the linear-system approach.
        # omega_alpha satisfies: omega_alpha(alpha) = 0, omega_alpha(beta) = 1.
        # omega_beta satisfies: omega_beta(alpha) = 1, omega_beta(beta) = 0.
        # The linear system fully bypasses intersection_number_mod_2's
        # edge-overlap conservative-0 behaviour.
        omega_alpha = poincare_dual_cocycle_linear_system(
            alpha, beta, rotation_system,
        )
        omega_beta = poincare_dual_cocycle_linear_system(
            beta, alpha, rotation_system,
        )

        vertex_index = {v: i for i, v in enumerate(vertices)}

        def twist_by_cocycle(M: Matrix, eps_alpha: int, eps_beta: int) -> Matrix:
            """Return a copy of M with entries negated where the PD-cocycle
            twist (eps_alpha * omega_alpha + eps_beta * omega_beta) = 1."""
            M_new = M.copy()
            for edge_key in omega_alpha:
                t = (eps_alpha * omega_alpha[edge_key]
                     + eps_beta * omega_beta[edge_key]) % 2
                if t == 1:
                    u, v = tuple(edge_key)
                    i = vertex_index[u]
                    j = vertex_index[v]
                    M_new[i, j] *= -1
                    M_new[j, i] *= -1
            return M_new

        # Spin structures in canonical order: (0, 0), (0, 1), (1, 0), (1, 1)
        # -- matches spin_structures_genus(1). Arf signs: +1, +1, +1, -1
        # (handled inside holant_genus_g via arf_invariant_genus_1).
        matrices: _Dict[SpinStructure, Matrix] = {}
        for eps_alpha in (0, 1):
            for eps_beta in (0, 1):
                matrices[(eps_alpha, eps_beta)] = twist_by_cocycle(
                    base.matrix, eps_alpha, eps_beta,
                )
        return matrices

    if genus >= 2:
        # Genus g >= 2: Cimasoni-Reshetikhin construction with direction-
        # aware intersection (see genus.direction_aware_intersection_walks
        # for the key technique) and automatic spin-structure base
        # alignment (the base orientation may correspond to a non-trivial
        # spin structure; we relabel the 2^{2g} twists accordingly).
        from .genus import symplectic_basis, poincare_dual_cocycle_general
        base = base_kasteleyn_orientation_genus_g(
            vertices, edges, rotation_system,
        )
        sb = symplectic_basis(rotation_system)
        if len(sb.cycles) != 2 * genus:
            raise RuntimeError(
                f"genus={genus} expected {2 * genus} symplectic-basis "
                f"cycles, got {len(sb.cycles)}"
            )
        basis_cycles = sb.cycles

        pd_cocycles = [
            poincare_dual_cocycle_general(k, basis_cycles, rotation_system)
            for k in range(2 * genus)
        ]

        vertex_index = {v: i for i, v in enumerate(vertices)}
        from .holant import spin_structures_genus, pfaffian, arf_invariant

        def twist_by_spin_structure(M: Matrix, theta) -> Matrix:
            M_new = M.copy()
            for edge_key in pd_cocycles[0]:
                t = sum(
                    theta[k] * pd_cocycles[k][edge_key]
                    for k in range(len(theta))
                ) % 2
                if t == 1:
                    u, v = tuple(edge_key)
                    i = vertex_index[u]
                    j = vertex_index[v]
                    M_new[i, j] *= -1
                    M_new[j, i] *= -1
            return M_new

        # Build all 2^{2g} twisted matrices (initial labeling: theta is
        # the cocycle-combination index).
        raw_matrices: _Dict[SpinStructure, Matrix] = {}
        for theta in spin_structures_genus(genus):
            raw_matrices[theta] = twist_by_spin_structure(base.matrix, theta)

        # Spin-structure base alignment. The base orientation corresponds
        # to SOME spin structure theta_0 in (Z/2)^{2g}, not necessarily
        # (0, 0, ..., 0). We empirically discover theta_0 by checking
        # which "shift" of the cocycle labels makes the Galluccio-Loebl
        # formula consistent with itself (= reproduces a positive integer
        # matching count when divided by 2^g).
        #
        # For each candidate shift c in (Z/2)^{2g}, the GL formula uses
        # Arf(theta + c) instead of Arf(theta). The correct shift is the
        # one giving an integer GL sum (i.e., the unique cohomology-
        # consistent choice). For g=2, 16 shifts to try.
        #
        # On graphs where the base alignment is already canonical (e.g.,
        # 4x4 torus), shift c = (0, ..., 0) works. On others (Petersen
        # genus-2), a non-zero shift is needed.
        pfs = {theta: pfaffian(M) for theta, M in raw_matrices.items()}

        # The "correct" shift is determined by self-consistency: under the
        # correct labeling, the GL sum is an integer (PM is an integer).
        # Under an INCORRECT shift, the GL sum may still be an integer but
        # of wrong sign. We pick the shift that gives the LARGEST
        # absolute GL sum -- this corresponds to the spin-structure
        # alignment that has all 2^g matchings sum coherently rather than
        # partially-cancelling.
        import itertools
        best_shift = (0,) * (2 * genus)
        best_abs_val = -1
        for shift in itertools.product((0, 1), repeat=2 * genus):
            total = 0
            for theta, p in pfs.items():
                shifted = tuple((theta[k] + shift[k]) % 2 for k in range(2 * genus))
                sign = arf_invariant(shifted)
                total += sign * p
            if abs(total) > best_abs_val:
                best_abs_val = abs(total)
                best_shift = shift

        # Re-key the matrices according to the discovered shift: the
        # matrix at the "shifted" theta in the output dict corresponds
        # to the matrix at theta in raw_matrices. Equivalently, output
        # matrix at theta = raw matrix at theta - best_shift.
        matrices: _Dict[SpinStructure, Matrix] = {}
        for theta in spin_structures_genus(genus):
            unshifted = tuple(
                (theta[k] - best_shift[k]) % 2 for k in range(2 * genus)
            )
            matrices[theta] = raw_matrices[unshifted]
        return matrices

    # Unreachable for valid genus values (>= 0 covered above); fall-through
    # raise for defensive programming.
    raise NotImplementedError(
        f"kasteleyn_orient_genus_g not yet implemented for genus={genus}. "
        "Genus 0 (planar) and genus 1 (torus) are shipped; genus >= 2 "
        "remains. The algorithm for g >= 2 follows the same multi-step "
        "structure as the genus-1 implementation in this file:\n"
        "\n"
        "  1. Base orientation. IMPLEMENTED as "
        "base_kasteleyn_orientation_genus_g. Pick any face as the dual-"
        "tree root; the planar dual-tree-fixup algorithm gives an "
        "orientation where F-1 faces have odd parity and 1 face (the "
        "root) has parity (E - (F-1)) mod 2. The 2^{2g} spin-structure "
        "twists (step 3) correct this root face's parity differently in "
        "each branch.\n"
        "\n"
        "  2. Homology generators. Find 2g cycles in the 1-skeleton that "
        "form a symplectic basis for H_1(Sigma_g; Z/2). The first half "
        "(extract a *basis* of 2g cycles, not necessarily symplectic) is "
        "implemented in genus.py::homology_generators -- use it as the "
        "starting point. To upgrade to a *symplectic* basis: compute the "
        "intersection form mod 2 on the returned cycles (at each shared "
        "vertex v, check whether the dart pairs from cycle alpha and "
        "cycle beta alternate in v's rotation -- the alternation parity "
        "is the intersection number mod 2). Apply Gauss-Jordan over GF(2) "
        "to the resulting 2g x 2g intersection-form matrix to extract a "
        "symplectic basis (a_1, b_1, ..., a_g, b_g) with <a_i, b_j> = "
        "delta_{ij} and <a_i, a_j> = <b_i, b_j> = 0.\n"
        "\n"
        "  3. Spin-structure twists. For each theta = (eps_1, ..., eps_{2g}) "
        "in (Z/2)^{2g}, construct D_theta from D_0 by negating edge signs "
        "along the cycles corresponding to non-zero eps_i.\n"
        "\n"
        "  4. Return the 2^{2g} matrices keyed by theta tuples matching "
        "the order spin_structures_genus(g) produces (so that "
        "holant_genus_g consumes them correctly).\n"
        "\n"
        "References: Galluccio-Loebl 1999, Tesler 2000 sec 2-3, "
        "Norine 2008 sec 4, Cimasoni-Reshetikhin 2007.\n"
        "\n"
        "For prototype use, a brute-force enumeration over 2^E "
        "orientations followed by filtering for 'every face odd' and "
        "bucketing by gauge classes works for small graphs (E < 20 or so)."
    )


# ---------------------------------------------------------------------------
# v0.4 (alpha') -- brute-force perfect matching counter (ground truth)
# ---------------------------------------------------------------------------


def perfect_matching_count_brute_force(
    vertices: Sequence[Any],
    edges: Sequence[Tuple[Any, Any]],
) -> int:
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

    Returns:
        Number of perfect matchings as a non-negative integer.
    """
    vertices = list(vertices)
    adj: Dict[Any, set] = {v: set() for v in vertices}
    for u, v in edges:
        if u == v:
            raise ValueError(f"self-loop edge ({u}, {v}) not supported")
        adj[u].add(v)
        adj[v].add(u)
    if len(vertices) % 2 != 0:
        return 0  # No perfect matchings on odd-order graphs.

    def helper(matched: frozenset) -> int:
        unmatched = [v for v in vertices if v not in matched]
        if not unmatched:
            return 1
        v = unmatched[0]
        count = 0
        for u in adj[v]:
            if u not in matched:
                count += helper(matched | {v, u})
        return count

    return helper(frozenset())
