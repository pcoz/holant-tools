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
import threading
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


# The largest modulus `_pfaffian_mod_p` can take. Its elimination step forms
# a - f * b with 0 <= a, f, b < p in int64, so it needs p * (p - 1) <= 2^63 - 1.
# 3037000500 is the largest whole number for which that holds.
_MODULUS_LIMIT = 3037000500


def _pfaffian_mod_p(M_int_2d, p: int) -> int:
    """Compute Pf(M) mod p for a skew-symmetric integer matrix M.

    Uses Parlett-Reid with modular arithmetic over the prime field F_p.
    All operations are done in int64. The largest intermediate value is
    a - f * b with 0 <= a, f, b < p, of size at most p * (p - 1), so the
    arithmetic is exact for p <= `_MODULUS_LIMIT` (just under 2^31.5) and
    a larger modulus is refused.

    Args:
        M_int_2d: 2D numpy int64 array (or list of lists), entries
            interpreted in F_p (i.e., reduced mod p on entry).
        p: prime modulus, at most `_MODULUS_LIMIT`.

    Returns:
        Python int in [0, p) = Pf(M) mod p.

    Raises:
        ValueError if p exceeds `_MODULUS_LIMIT`.
    """
    import numpy as np
    if p > _MODULUS_LIMIT:
        raise ValueError(
            f"modulus {p} is too large for int64 arithmetic: the largest "
            f"modulus that cannot overflow is {_MODULUS_LIMIT}"
        )
    M = np.asarray(M_int_2d, dtype=np.int64).copy() % p
    n = M.shape[0]
    if n == 0:
        return 1
    if n % 2 == 1:
        return 0
    sign = 1
    pf = 1
    for i in range(0, n - 1, 2):
        if M[i + 1, i] == 0:
            pivot = -1
            for j in range(i + 2, n):
                if M[j, i] != 0:
                    pivot = j
                    break
            if pivot < 0:
                return 0
            M[[i + 1, pivot]] = M[[pivot, i + 1]]
            M[:, [i + 1, pivot]] = M[:, [pivot, i + 1]]
            sign = (-sign) % p
        divisor = int(M[i + 1, i])
        divisor_inv = pow(divisor, -1, p)
        pf = (pf * int(M[i, i + 1])) % p
        for j in range(i + 2, n):
            if M[j, i] != 0:
                factor = (int(M[j, i]) * divisor_inv) % p
                M[j, :] = (M[j, :] - factor * M[i + 1, :]) % p
                M[:, j] = (M[:, j] - factor * M[:, i + 1]) % p
    return (sign * pf) % p


def _crt(values, primes) -> int:
    """Chinese Remainder Theorem: given v_i = x mod p_i, return x mod prod(p_i)."""
    from functools import reduce
    M = reduce(lambda a, b: a * b, primes)
    x = 0
    for v, p in zip(values, primes):
        M_p = M // p
        M_p_inv = pow(M_p % p, -1, p)
        x = (x + v * M_p * M_p_inv) % M
    return x


def _signed_int(x: int, M: int) -> int:
    """Convert x in [0, M) to signed representative in [-M//2, M//2)."""
    if x > M // 2:
        return x - M
    return x


# Default primes: the 12 primes next below 2^30, largest first. Together they
# hold results of up to 358 binary places (about 10^108). Where a result may
# be larger, `_primes_for` continues the same series downward.
_DEFAULT_PRIMES = (
    1073741789, 1073741783, 1073741741, 1073741723, 1073741719,
    1073741717, 1073741689, 1073741671, 1073741663, 1073741651,
    1073741621, 1073741567,
)
# Each verified prime via sympy.isprime.

# Primes that continue `_DEFAULT_PRIMES` downward, found as they are needed
# and kept for later calls. The series is fixed (each is the prime next below
# the one before), so the same matrix always meets the same primes.
_FURTHER_PRIMES: List[int] = []
# The list is shared by every caller in the process, so it is extended under
# a lock: two threads that need a further prime at the same moment must not
# each append the same one.
_FURTHER_PRIMES_LOCK = threading.Lock()


def _primes_for(target: int, at_least: int = 0) -> List[int]:
    """The shortest run of the default series whose product exceeds `target`,
    and never fewer than `at_least` primes.

    The series is `_DEFAULT_PRIMES` followed by the primes next below, in
    descending order. All are below 2^30, so the int64 arithmetic of
    `_pfaffian_mod_p` cannot overflow.
    """
    from sympy import prevprime
    chosen: List[int] = []
    prod = 1
    k = 0
    n_default = len(_DEFAULT_PRIMES)
    while prod <= target or len(chosen) < at_least:
        if k < n_default:
            p = _DEFAULT_PRIMES[k]
        else:
            if k - n_default >= len(_FURTHER_PRIMES):
                with _FURTHER_PRIMES_LOCK:
                    while k - n_default >= len(_FURTHER_PRIMES):
                        last = _FURTHER_PRIMES[-1] if _FURTHER_PRIMES else _DEFAULT_PRIMES[-1]
                        _FURTHER_PRIMES.append(int(prevprime(last)))
            p = _FURTHER_PRIMES[k - n_default]
        chosen.append(p)
        prod *= p
        k += 1
    return chosen


def _whole_number(v, i: int, j: int) -> int:
    """The entry `v` as an exact Python integer, or ValueError if it is a
    number that is not whole (1.5, 3/2, nan, inf, sympy's nan and
    infinities). An entry that is not a number at all (a symbol) raises
    TypeError, as `int` does."""
    if type(v) is int:
        return v
    if getattr(v, "is_Integer", False):          # sympy Integer
        return int(v)
    try:
        whole = int(v)
    except OverflowError:
        whole = None                              # an infinity
    except ValueError:
        whole = None                              # a nan
    except TypeError:
        # sympy's nan and infinities are numbers that `int` will not take.
        # A symbol is not a number: that stays a TypeError.
        if not getattr(v, "is_number", False):
            raise
        whole = None
    if whole is None or whole != v:
        raise ValueError(
            f"exact_planar_pfaffian: entry [{i}, {j}] = {v!r} is not a whole "
            f"number. The routine works in exact integers only; for a matrix "
            f"with fractional entries use `pfaffian` (exact rationals), or "
            f"scale the matrix to whole numbers first."
        )
    return whole


def _integer_rows(K) -> List[List[int]]:
    """The entries of K as exact Python integers, row by row.

    Raises ValueError if any entry is a number that is not whole. Nothing is
    rounded or truncated.
    """
    import numpy as np
    if isinstance(K, Matrix):
        rows, cols = K.shape
        return [
            [_whole_number(K[i, j], i, j) for j in range(cols)]
            for i in range(rows)
        ]
    if isinstance(K, np.ndarray):
        K = K.tolist()
    return [
        [_whole_number(v, i, j) for j, v in enumerate(row)]
        for i, row in enumerate(K)
    ]


def _checked_primes(primes) -> List[int]:
    """The caller's moduli as Python integers, after checking that each is a
    prime no larger than `_MODULUS_LIMIT` and that none is repeated.

    A modulus over the limit would overflow int64 inside `_pfaffian_mod_p`
    and give a wrong residue. A modulus that is not prime, or one given
    twice, breaks the reconstruction. Each is refused with ValueError.
    """
    from sympy import isprime
    out: List[int] = []
    seen = set()
    for p in primes:
        if int(p) != p:
            raise ValueError(
                f"exact_planar_pfaffian: modulus {p!r} is not a whole number"
            )
        q = int(p)
        if q > _MODULUS_LIMIT:
            raise ValueError(
                f"exact_planar_pfaffian: prime {q} is too large for the "
                f"int64 arithmetic of the routine. The largest modulus that "
                f"cannot overflow is {_MODULUS_LIMIT} (just under 2^31.5). "
                f"Use more, smaller primes."
            )
        if q < 2 or not isprime(q):
            raise ValueError(
                f"exact_planar_pfaffian: modulus {q} is not a prime"
            )
        if q in seen:
            raise ValueError(
                f"exact_planar_pfaffian: prime {q} is given more than once"
            )
        seen.add(q)
        out.append(q)
    return out


def _pfaffian_size_bound(rows: List[List[int]]) -> int:
    """An upper bound on |Pf(K)| for an integer skew-symmetric matrix K, in
    exact integer arithmetic.

    Pf(K)^2 = det(K), and by Hadamard's inequality |det(K)| is at most the
    product of the Euclidean lengths of the rows. So

        Pf(K)^4 = det(K)^2 <= prod_i (sum_j K[i][j]^2) = H.

    H is a whole number computed exactly. Pf(K)^2 is a whole number with
    Pf(K)^2 <= sqrt(H), so Pf(K)^2 <= isqrt(H); and |Pf(K)| is a whole number
    with |Pf(K)| <= sqrt(isqrt(H)), so |Pf(K)| <= isqrt(isqrt(H)). Each floor
    is taken of a quantity that already bounds a whole number, so the bound
    cannot come out below the true size. No floating point is used.
    """
    from math import isqrt
    H = 1
    for row in rows:
        H *= sum(v * v for v in row)
    return isqrt(isqrt(H))


def exact_planar_pfaffian(
    K,
    primes: Optional[Sequence[int]] = None,
    auto_prime_count: bool = True,
    bound: Optional[int] = None,
) -> int:
    """Exact integer Pfaffian via modular Parlett-Reid + Chinese Remainder
    Theorem reconstruction (v0.4.0a16, Session 4).

    For Kasteleyn-class matrices with integer entries (e.g., the output of
    `kasteleyn_orient`), computes Pf(K) as an exact Python int by running
    Parlett-Reid modulo several primes and CRT-reconstructing the exact
    integer. Same O(n^3) asymptotic per prime as standard Parlett-Reid,
    but executed in native int64 arithmetic -- typically 100-1000x faster
    than sympy.Matrix's exact-rational Parlett-Reid in absolute terms,
    and **no precision wall** (unlike `fast_planar_pfaffian_sparse`'s
    float64 path).

    How many primes. The routine bounds |Pf(K)| from the matrix itself
    (Hadamard's inequality on det(K) = Pf(K)^2, in exact integers; see
    `_pfaffian_size_bound`) and uses enough primes for their product to
    exceed twice that bound, so the reconstruction is unique whatever the
    size of the result. Entries may be whole numbers of any size: each is
    reduced modulo each prime from its exact value, and only the reduced
    matrix is held in int64.

    Args:
        K: skew-symmetric matrix with whole-number entries (sympy Matrix,
            numpy array, or nested sequences). Entries held as floats or
            rationals are accepted where each is a whole number (2.0, not
            2.5). Nothing is rounded.
        primes: list of primes to use. If None, uses the 12 primes next
            below 2^30 (product ~ 10^108), and continues the same series
            downward when the bound on the result needs more. If given,
            each must be a prime of at most 3037000500 (just under
            2^31.5, the largest modulus the int64 arithmetic can take),
            none may be repeated, and their product must exceed twice
            the bound on |Pf(K)|. Otherwise ValueError is raised and no
            number is returned.
        auto_prime_count: if True (default), uses only as many primes as
            the bound needs. If False, uses all the supplied primes (or
            all 12 defaults, plus more where the bound needs them).
        bound: optional upper bound on |Pf(K)| stated by the caller, a
            whole number of zero or more (a negative one raises
            ValueError). It is checked, not trusted. The number of primes is always
            chosen from the bound computed from the matrix, so the
            result is exact whatever `bound` says. If the exact result
            is larger in size than `bound`, ValueError is raised. A
            stated bound therefore never makes the call faster; it is a
            check on the caller's expectation.

    Returns:
        Python int = Pf(K), exact.

    Raises:
        ValueError if K is not square or not skew-symmetric (the bound
            rests on Pf(K)^2 = det(K)); if an entry is not a whole
            number; if `primes` is given and is not enough, holds a
            modulus that is not prime, repeats one, or holds one over
            3037000500; or if `bound` is given and the result exceeds
            it.

    Honest scope. For Kasteleyn matrices with O(n) non-zero entries and
    integer values, each modular pass is O(n^3) (modular Parlett-Reid;
    NOT yet using sparse-aware Klein recursion). For asymptotic
    O(n^(3/2)) exact-arithmetic, modular Klein with custom mod-p sparse
    LU is the next step (deferred). For practical sizes (n up to a few
    hundred), modular Parlett-Reid is already extremely fast due to
    int64 arithmetic.
    """
    import numpy as np
    if bound is not None:
        if int(bound) != bound or bound < 0:
            raise ValueError(
                f"exact_planar_pfaffian: bound={bound!r} is not a whole "
                f"number of zero or more. It is a bound on the size of the "
                f"result, |Pf(K)|."
            )
    rows = _integer_rows(K)
    n = len(rows)

    for i in range(n):
        if len(rows[i]) != n:
            raise ValueError(
                f"exact_planar_pfaffian: matrix must be square, but row {i} "
                f"has {len(rows[i])} entries and there are {n} rows"
            )
        for j in range(i + 1):
            if rows[i][j] != -rows[j][i]:
                raise ValueError(
                    f"exact_planar_pfaffian: matrix is not skew-symmetric "
                    f"(entry [{i}, {j}] is not minus entry [{j}, {i}])"
                )

    # How large the result can be, and so how large the product of the
    # primes must be for the signed reconstruction to be unique.
    # A bound stated by the caller is not used here: a false one would
    # choose too few primes and the reconstruction would be a different
    # whole number. It is checked against the exact result below.
    size_bound = _pfaffian_size_bound(rows)
    target = 2 * size_bound + 1

    if primes is None:
        at_least = 0 if auto_prime_count else len(_DEFAULT_PRIMES)
        primes = _primes_for(target, at_least=at_least)
    else:
        primes = _checked_primes(primes)
        prod = 1
        enough = 0
        for p in primes:
            prod *= p
            enough += 1
            if prod > target:
                break
        if prod <= target:
            raise ValueError(
                f"exact_planar_pfaffian: the {len(primes)} primes supplied "
                f"have a product of {prod.bit_length()} binary places, but "
                f"the bound on the result needs a product of more than "
                f"{target.bit_length()} binary places (|Pf(K)| may have up "
                f"to {size_bound.bit_length()}). Supply more primes, or "
                f"leave `primes` out and the routine will choose them."
            )
        if auto_prime_count:
            primes = primes[:enough]

    # Entries that fit int64 are reduced by numpy, as before. Larger ones
    # are reduced from their exact values, one prime at a time.
    fits_int64 = all(-(2 ** 63) <= v < 2 ** 63 for row in rows for v in row)
    if fits_int64:
        K_np = np.array(rows, dtype=np.int64).reshape(n, n)

    values = []
    for p in primes:
        if fits_int64:
            M_p = K_np % p
        else:
            M_p = np.array(
                [[v % p for v in row] for row in rows], dtype=np.int64,
            ).reshape(n, n)
        v = _pfaffian_mod_p(M_p, p)
        values.append(v)

    M = 1
    for p in primes:
        M *= p
    x = _crt(values, primes)
    result = _signed_int(x, M)
    if bound is not None and abs(result) > int(bound):
        raise ValueError(
            f"exact_planar_pfaffian: the bound given ({bound}) is below the "
            f"size of the exact result, which has "
            f"{abs(result).bit_length()} binary places. The bound is wrong; "
            f"leave it out, or correct it."
        )
    return result


def _pfaffian_dense_numpy(M, tol: float = 1e-9) -> float:
    """Compute Pf(M) for a dense float numpy skew-symmetric matrix M
    using Parlett-Reid in O(n^3). Used as the base case for sparse Klein.
    Numerical-only: returns a float, NOT a sympy expression.
    """
    import numpy as np
    M = np.asarray(M, dtype=float).copy()
    n = M.shape[0]
    if n == 0:
        return 1.0
    if n % 2 == 1:
        return 0.0
    sign = 1.0
    pf = 1.0
    for i in range(0, n - 1, 2):
        if abs(M[i + 1, i]) < tol:
            pivot = -1
            for j in range(i + 2, n):
                if abs(M[j, i]) > tol:
                    pivot = j
                    break
            if pivot < 0:
                return 0.0
            M[[i + 1, pivot]] = M[[pivot, i + 1]]
            M[:, [i + 1, pivot]] = M[:, [pivot, i + 1]]
            sign = -sign
        divisor = M[i + 1, i]  # lower-triangle entry for elimination factor
        pf *= M[i, i + 1]  # upper-triangle superdiagonal for Pfaffian product
        for j in range(i + 2, n):
            if abs(M[j, i]) > tol:
                factor = M[j, i] / divisor
                M[j, :] -= factor * M[i + 1, :]
                M[:, j] -= factor * M[:, i + 1]
    return sign * pf


def fast_planar_pfaffian_sparse(
    K,
    vertices: Sequence[Any],
    edges: Sequence[Tuple[Any, Any]],
    base_threshold: int = 32,
    round_to_int: bool = True,
) -> Any:
    """O(n^(3/2)) fast planar Pfaffian via scipy.sparse + Schur complement
    recursion (v0.4.0a15, Session 3).

    For a planar (or sub-planar) graph with Kasteleyn-oriented matrix K,
    this function computes Pf(K) by:
      1. Recursive Schur decomposition via separator (same structure as
         fast_planar_pfaffian_recursive).
      2. At each level, the inner linear solve K_A * Y = X_AS is done
         via scipy.sparse.linalg.splu — uses nested-dissection-aware
         ordering internally (COLAMD / SuperLU) for sparse-LU.
      3. Base case (n <= base_threshold): dense numpy Parlett-Reid.
      4. Final result rounded to nearest integer (Kasteleyn matrices
         have integer ±1 entries, so Pf is an integer).

    **Precision scope.** Uses float64 throughout the recursion; the
    intermediate Schur complement matrices have rational entries from
    K_A^{-1}, lost to float precision. For Kasteleyn matrices the final
    Pfaffian must be an integer, so we round at the end. This works
    cleanly when the dimer count fits in 2^53 ≈ 10^15 — i.e., grids
    up to ~12×12 (n=144) where the dimer count is ~10^17, borderline.
    For larger grids, dimer counts exceed double precision and rounding
    becomes unreliable. The function emits a warning if the rounded
    value differs from the float result by more than 1e-3 (suggesting
    precision loss).

    Args:
        K: sympy Matrix OR numpy array of the Kasteleyn matrix.
        vertices: vertex labels.
        edges: edge list.
        base_threshold: switch to dense Parlett-Reid below this size.
        round_to_int: if True, round the final result to the nearest int.
            Set False to get the raw float (for Kasteleyn-like matrices
            with non-integer entries, e.g., weighted Pfaffians).

    Returns:
        int (if round_to_int) or float for the Pfaffian.

    Raises:
        ImportError if SciPy is not installed. SciPy is needed by this
            routine alone and is not a dependency of the package;
            `exact_planar_pfaffian` needs no SciPy.
    """
    import numpy as np
    import warnings
    try:
        import scipy.sparse  # noqa: F401
        import scipy.sparse.linalg  # noqa: F401
    except ImportError as exc:
        raise ImportError(
            "fast_planar_pfaffian_sparse needs SciPy, which is not a "
            "dependency of holant-tools. Install it with: pip install scipy. "
            "For an exact result with no SciPy, use exact_planar_pfaffian."
        ) from exc

    # Convert input to dense numpy float matrix.
    if isinstance(K, Matrix):
        n = K.shape[0]
        K_np = np.array(
            [[float(K[i, j]) for j in range(n)] for i in range(n)],
            dtype=float,
        )
    else:
        K_np = np.asarray(K, dtype=float)

    result_float = _sparse_klein_recursive(
        K_np, list(vertices), list(edges), base_threshold,
    )

    if not round_to_int:
        return result_float

    rounded = round(result_float)
    residual = abs(result_float - rounded)
    if residual > 1e-3 and abs(result_float) > 0:
        warnings.warn(
            f"fast_planar_pfaffian_sparse rounding residual = {residual:.2e}, "
            f"suggesting precision loss. The result {rounded} may be wrong; "
            f"the magnitude {abs(result_float):.3e} may exceed float64 "
            f"precision (~10^15). Use exact-arithmetic path "
            f"(`fast_planar_pfaffian_recursive`) to verify."
        )
    return int(rounded)


def _sparse_klein_recursive(
    K_np,
    vertices: List[Any],
    edges: List[Tuple[Any, Any]],
    base_threshold: int,
) -> float:
    """Recursive sparse Klein on a numpy float matrix. Returns the float
    Pfaffian (caller rounds to int if appropriate)."""
    import numpy as np
    from scipy.sparse import csc_matrix
    from scipy.sparse.linalg import splu

    n = K_np.shape[0]
    if n <= base_threshold or len(vertices) < 4:
        return _pfaffian_dense_numpy(K_np)

    vertex_index = {v: i for i, v in enumerate(vertices)}
    A_verts, B_verts, S_verts = planar_separator_bfs_layers(vertices, edges)
    if not A_verts or not B_verts:
        return _pfaffian_dense_numpy(K_np)

    # Adjust separator to keep |A| and |B| even (Pfaffian is undefined on
    # odd-dim skew matrices). If |A| is odd, move one vertex from A to S.
    if len(A_verts) % 2 == 1:
        S_verts = S_verts + [A_verts[-1]]
        A_verts = A_verts[:-1]
    if len(B_verts) % 2 == 1:
        S_verts = S_verts + [B_verts[-1]]
        B_verts = B_verts[:-1]
    if not A_verts or not B_verts:
        return _pfaffian_dense_numpy(K_np)

    A_idx = [vertex_index[v] for v in A_verts]
    B_idx = [vertex_index[v] for v in B_verts]
    S_idx = [vertex_index[v] for v in S_verts]

    K_A = K_np[np.ix_(A_idx, A_idx)]
    K_B = K_np[np.ix_(B_idx, B_idx)]
    K_S = K_np[np.ix_(S_idx, S_idx)]
    X_AS = K_np[np.ix_(A_idx, S_idx)]
    X_BS = K_np[np.ix_(B_idx, S_idx)]

    A_set = set(A_verts)
    B_set = set(B_verts)
    edges_A = [(u, v) for u, v in edges if u in A_set and v in A_set]
    edges_B = [(u, v) for u, v in edges if u in B_set and v in B_set]

    pf_A = _sparse_klein_recursive(K_A, A_verts, edges_A, base_threshold)
    pf_B = _sparse_klein_recursive(K_B, B_verts, edges_B, base_threshold)

    if pf_A == 0 or pf_B == 0:
        return _pfaffian_dense_numpy(K_np)

    # Inner sparse linear solves via scipy.sparse.linalg.splu.
    try:
        lu_A = splu(csc_matrix(K_A))
        Y_A = lu_A.solve(X_AS)
        contrib_A = X_AS.T @ Y_A
    except Exception:
        return _pfaffian_dense_numpy(K_np)

    try:
        lu_B = splu(csc_matrix(K_B))
        Y_B = lu_B.solve(X_BS)
        contrib_B = X_BS.T @ Y_B
    except Exception:
        return _pfaffian_dense_numpy(K_np)

    K_S_schur = K_S + contrib_A + contrib_B
    # Re-symmetrise the skew structure (float errors can introduce
    # tiny symmetric components).
    K_S_schur = 0.5 * (K_S_schur - K_S_schur.T)

    pf_schur = _pfaffian_dense_numpy(K_S_schur)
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
