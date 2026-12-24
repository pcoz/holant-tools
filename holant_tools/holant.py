"""Holant evaluation layer for matchgate networks on genus-g surfaces.

v0.3 (alpha): symbolic Pfaffian + Arf-signed sum over spin structures.

This module complements v0.2's realizability layer (`srp_solve` on the basis
manifold M). v0.2 decides whether a common basis exists; this module
*evaluates* the Holant given the basis and the Kasteleyn-oriented matrices.

For planar (genus 0) matchgate networks, the Holant equals a single Pfaffian
(FKT 1961). For genus-g networks, the Galluccio-Loebl formula gives

    Holant(Omega) = (1 / 2^g) * sum_{theta in Spin(Sigma_g)} Arf(theta) Pf(M_theta)

with |Spin(Sigma_g)| = 2^{2g} and M_theta the Kasteleyn-oriented matrix
indexed by spin structure theta. v0.3-alpha takes the M_theta as input
(deferring automatic Kasteleyn-orientation construction to v0.3-beta) and
implements the evaluation:

    pfaffian(M)                  -- O(n^3) skew-LDLT Pfaffian (Parlett-Reid)
    arf_invariant_genus_1(theta) -- Arf for the four spin structures on the torus
    holant_genus_g(matrices, g)  -- Galluccio-Loebl signed sum

See BOUNDED_GENUS.md for the full design + scope statement.
"""

from __future__ import annotations
import math
from typing import Dict, List, Sequence, Tuple

from sympy import Matrix, Rational, S, Symbol, sympify

from .semiring import Semiring, StandardSemiring, TropicalMinPlusSemiring
from .tropical import (
    hungarian_min_cost,
    min_weight_perfect_matching,
    detect_bipartite_block_structure,
    extract_bipartite_cost_matrix,
)


# ---------------------------------------------------------------------------
# Pfaffian (polymorphic over semiring; symbolic Parlett-Reid for standard,
# enumeration over perfect matchings for tropical)
# ---------------------------------------------------------------------------

def pfaffian(M, semiring: Semiring = StandardSemiring):
    """Pfaffian of an antisymmetric matrix, polymorphic over the semiring.

    For a 2n x 2n antisymmetric matrix M over the **standard** semiring
    (sympy expressions, the v0.1.x default), Pf(M) is defined by

        Pf(M)^2 = det(M)

    with a definite sign convention. Computed via the Parlett-Reid skew-LDLT
    decomposition in O(n^3): reduce M to skew-block-tridiagonal form via
    simultaneous row + column operations; Pfaffian is the product of the
    super-diagonal 2x2 blocks' (2i, 2i+1) entries times a sign from row/col
    swaps. This requires BOTH additive and multiplicative inverse and is the
    backward-compatible default.

    Over the **tropical (min, +)** semiring, the sign-alternating sum that
    defines the Pfaffian collapses (no additive inverse -> no signs); the
    resulting object is the **min-weight perfect matching** of the weighted
    graph encoded by M, i.e., the tropical permanent of the unsigned weight
    matrix. v0.2.0a1 computes this by recursive enumeration over perfect
    matchings (O(n!!), fine for n <= 8 ish); the polynomial-time
    Hungarian-style algorithm is on the v0.2.x roadmap.

    Args:
        M: a sympy Matrix (standard semiring) or a 2D iterable of numeric
            values (tropical semiring; +inf marks absent / forbidden edges).
        semiring: the Semiring instance to evaluate over. Defaults to
            `StandardSemiring`, which preserves the v0.1.x behaviour exactly
            (every existing caller is unaffected). Pass
            `TropicalMinPlusSemiring` for argmin / optimisation.

    Returns:
        For standard: a sympy expression for Pf(M).
        For tropical (min, +): a Python number = min cost over perfect
            matchings of M. Returns +inf if M is odd-dimensional or has no
            perfect matching.
    """
    if not semiring.has_additive_inverse:
        return _tropical_pfaffian(M, semiring)

    if not isinstance(M, Matrix):
        M = Matrix(M)
    n = M.shape[0]
    if M.shape[1] != n:
        raise ValueError(f"matrix must be square, got shape {M.shape}")
    if n % 2 != 0:
        # Pfaffian of an odd-dimensional antisymmetric matrix is zero.
        return S.Zero
    if n == 0:
        return S.One
    if n == 2:
        return M[0, 1]

    # For small matrices, use the recursive formula directly (it's a single
    # expansion for n=4 -- 3 terms -- and faster than setting up the LDLT pivoting).
    if n == 4:
        return (
            M[0, 1] * M[2, 3]
            - M[0, 2] * M[1, 3]
            + M[0, 3] * M[1, 2]
        )

    # ------------------------------------------------------------------
    # Parlett-Reid skew-symmetric LDLT (O(n^3)):
    #
    # Reduce the antisymmetric matrix to skew-block-tridiagonal form via
    # *simultaneous* row + column operations (preserving antisymmetry). The
    # block 2x2 structure that emerges looks like
    #
    #     [  0   d_1   0    0   ...]
    #     [-d_1   0    0    0   ...]
    #     [  0    0    0   d_2  ...]
    #     [  0    0  -d_2   0   ...]
    #     [ ...                    ]
    #
    # and Pf(M) = sign * prod_i d_i, where sign tracks row/column swaps.
    #
    # The signed-sum-over-matchings definition of Pf is equivalent but
    # exponential; this LDLT is the polynomial-time way to evaluate it for
    # numeric / symbolic-field matrices.
    # ------------------------------------------------------------------
    A = Matrix(M)
    sign = S.One
    for i in range(0, n - 1, 2):
        # Pivot: we need A[i+1, i] != 0. If it's zero, swap in a non-zero
        # entry from below; each swap flips the sign of the Pfaffian.
        if A[i + 1, i] == 0:
            pivot = None
            for j in range(i + 2, n):
                if A[j, i] != 0:
                    pivot = j
                    break
            if pivot is None:
                return S.Zero
            A.row_swap(i + 1, pivot)
            A.col_swap(i + 1, pivot)
            sign = -sign
        # Eliminate A[j, i] for j > i+1 by row op (and col op to maintain antisymmetry).
        for j in range(i + 2, n):
            if A[j, i] != 0:
                ratio = A[j, i] / A[i + 1, i]
                # Row j -= ratio * row (i+1)
                for k in range(n):
                    A[j, k] = A[j, k] - ratio * A[i + 1, k]
                # Col j -= ratio * col (i+1)
                for k in range(n):
                    A[k, j] = A[k, j] - ratio * A[k, i + 1]
    # Pfaffian is sign * product of super-diagonal entries of 2x2 blocks.
    result = sign
    for i in range(0, n, 2):
        result = result * A[i, i + 1]
    return result


def _tropical_pfaffian(M, semiring: Semiring):
    """Tropical Pfaffian -- polynomial-time when the matrix is bipartite.

    With no additive inverse in the semiring, the Pfaffian's signed-sum
    definition

        Pf(M) = sum_{matchings pi} sign(pi) * prod_{(i,j) in pi} M[i,j]

    collapses to the unsigned tropical-sum / tropical-product

        TropPf(M) = min_{matchings pi} sum_{(i,j) in pi} M[i,j].

    Dispatch (v0.2.0a4):

    - **Bipartite K_{n,n} (auto-detected):** if M is 2n x 2n with M[i, j]
      = tropical-zero whenever i and j are in the same partition
      ({0, ..., n - 1} or {n, ..., 2n - 1}), the matrix encodes a
      bipartite assignment problem. Hungarian (Jonker-Volgenant) runs in
      **O(n^3)** -- the polynomial-time tropical Pfaffian for this case
      (v0.2.0a3). No external dependencies.

    - **Non-bipartite, NetworkX available (v0.2.0a4):** Edmonds' blossom
      algorithm via `min_weight_perfect_matching` (NetworkX's
      `max_weight_matching` with negated weights). **O(n^3)** for general
      weighted matching -- including planar matchgate networks. Closes
      the kernel polynomialisation: every planar matchgate Holant network
      now gets polynomial-time tropical evaluation.

    - **Non-bipartite, no NetworkX:** falls back to the v0.2.0a1 recursive
      enumeration over perfect matchings (O((n - 1)!!)). Correct for any
      input, but practical only for small n. NetworkX is an optional
      dependency -- install via `pip install holant-tools[networkx]`.

    Args:
        M: a 2D iterable (list-of-lists, sympy Matrix, or array-like) of
            semiring elements. For tropical-min-plus: Python numbers or
            math.inf (= semiring.zero) marking absent / forbidden edges.
            The diagonal is irrelevant (no self-edges in matchings); the
            matrix need not be skew, since signs are dropped.
        semiring: a Semiring with has_additive_inverse=False (e.g.,
            TropicalMinPlusSemiring).

    Returns:
        Semiring element: the min cost over perfect matchings. Returns
        semiring.zero (= +inf for tropical-min-plus) if n is odd or no
        perfect matching exists.
    """
    if isinstance(M, Matrix):
        n = M.shape[0]
        if M.shape[1] != n:
            raise ValueError(f"matrix must be square, got shape {M.shape}")
        A = [[M[i, j] for j in range(n)] for i in range(n)]
    else:
        A = [list(row) for row in M]
        n = len(A)
        if any(len(row) != n for row in A):
            raise ValueError("matrix must be square")

    if n % 2 != 0:
        return semiring.zero
    if n == 0:
        return semiring.one

    if semiring is TropicalMinPlusSemiring or (
        not semiring.has_additive_inverse and semiring.zero == math.inf
        and semiring.one == 0
    ):
        # ------ Fast path 1: bipartite K_{n,n} via Hungarian (v0.2.0a3). ------
        bipartite_n = detect_bipartite_block_structure(A, tropical_zero=semiring.zero)
        if bipartite_n is not None and bipartite_n > 0:
            cost = extract_bipartite_cost_matrix(A, bipartite_n)
            min_cost, _ = hungarian_min_cost(cost)
            return min_cost

        # ------ Fast path 2: non-bipartite via NetworkX-Edmonds (v0.2.0a4). ------
        try:
            min_cost, matching = min_weight_perfect_matching(
                A, tropical_zero=semiring.zero
            )
            return min_cost if matching is not None else semiring.zero
        except ImportError:
            # NetworkX not installed; fall through to enumeration.
            pass

    # ------ Fallback: recursive enumeration over perfect matchings. ------
    active = tuple(range(n))
    return _enumerate_matchings(A, active, semiring)


def _enumerate_matchings(A, active: Tuple[int, ...], semiring: Semiring):
    """Sum (in semiring) over perfect matchings of the subgraph on `active`.

    Pairs `active[0]` with each subsequent vertex `u`, takes the semiring
    product of M[v, u] and the recursive result on the remaining vertices,
    and accumulates via semiring.add. The recursion bottoms out at the
    empty vertex set (returning semiring.one -- the empty product).
    """
    if not active:
        return semiring.one
    v = active[0]
    rest = active[1:]
    best = semiring.zero
    for idx, u in enumerate(rest):
        w = A[v][u]
        if w == semiring.zero:
            continue  # absent edge; tropical-zero absorbs in mul
        remaining = rest[:idx] + rest[idx + 1:]
        sub = _enumerate_matchings(A, remaining, semiring)
        if sub == semiring.zero:
            continue
        contribution = semiring.mul(w, sub)
        best = semiring.add(best, contribution)
    return best


# ---------------------------------------------------------------------------
# Spin structures on Sigma_g and their Arf invariants
# ---------------------------------------------------------------------------

# A spin structure is an element of (Z/2)^{2g}. We represent it as a tuple
# of 2g bits. For g = 1, this is (epsilon_1, epsilon_2) in {0, 1}^2.

SpinStructure = Tuple[int, ...]


def spin_structures_genus(g: int) -> List[SpinStructure]:
    """Enumerate the 2^{2g} spin structures on Sigma_g.

    Conventional ordering: lexicographic on tuples of 2g bits.
    """
    if g < 0:
        raise ValueError(f"genus must be >= 0, got {g}")
    if g == 0:
        return [()]  # single (trivial) spin structure on the sphere
    structures: List[SpinStructure] = []
    for mask in range(1 << (2 * g)):
        structures.append(tuple((mask >> i) & 1 for i in range(2 * g)))
    return structures


def arf_invariant(theta: SpinStructure) -> int:
    """Arf-invariant sign of a spin structure on Sigma_g.

    Convention. A spin structure theta = (epsilon_1, ..., epsilon_{2g}) is the
    coordinate vector of a quadratic form q_theta on H_1(Sigma_g; Z/2) with
    respect to a symplectic basis {a_1, b_1, ..., a_g, b_g}, where
    q_theta(a_i) = epsilon_{2i-1} and q_theta(b_i) = epsilon_{2i}.

    The Z/2-valued Arf invariant of q is

        Arf(q) = sum_{i=1}^g q(a_i) * q(b_i)  in Z/2.

    The sign returned here is

        sign(theta) = (-1)^{Arf(q_theta)}

    so for genus 1:

        sign((0, 0)) = +1   (Arf = 0)
        sign((0, 1)) = +1   (Arf = 0)
        sign((1, 0)) = +1   (Arf = 0)
        sign((1, 1)) = -1   (Arf = 1)

    For genus 0 the spin structure is trivial and the sign is +1.

    Note on labeling. The "which spin structure is the special one" depends
    on the choice of symplectic basis for H_1(Sigma_g; Z/2). The convention
    above places the negative sign on theta = (1, 1, ..., 1) and other
    Arf-odd structures. When supplying matrices to holant_genus_g, the
    caller must use the same labeling (i.e., the Kasteleyn orientation
    obtained by "twisting" along both homology cycles is M_{(1, 1)}, etc.).
    This matches Cimasoni-Reshetikhin 2007 / Norine 2008.
    """
    if len(theta) == 0:
        return 1  # genus 0
    if len(theta) % 2 != 0:
        raise ValueError(f"spin structure must have even length, got {len(theta)}")
    g = len(theta) // 2
    arf = sum(theta[2 * i] * theta[2 * i + 1] for i in range(g)) % 2
    return 1 if arf == 0 else -1


def arf_invariant_genus_1(theta: SpinStructure) -> int:
    """Arf sign specialised to genus 1.

    Three even structures (Arf = 0, sign +1) and one odd (Arf = 1, sign -1):

        sign((0, 0)) = +1
        sign((0, 1)) = +1
        sign((1, 0)) = +1
        sign((1, 1)) = -1
    """
    if len(theta) != 2:
        raise ValueError(f"genus-1 spin structure must have length 2, got {len(theta)}")
    return arf_invariant(theta)


# ---------------------------------------------------------------------------
# Galluccio-Loebl Holant evaluation
# ---------------------------------------------------------------------------

def holant_genus_g(matrices: Dict[SpinStructure, Matrix], genus: int,
                   semiring: Semiring = StandardSemiring,
                   fast: bool = True):
    """Galluccio-Loebl signed sum of Pfaffians over spin structures.

        Holant = (1 / 2^g) * sum_theta Arf(theta) * Pf(M_theta)   [standard]

    Polymorphic over semiring (v0.2.0a5):

    - **Standard semiring** (default): the signed Arf sum above. Returns a
      sympy expression. Existing v0.3-alpha behaviour, unchanged.
    - **TropicalMinPlusSemiring**: the Arf signs require an additive
      inverse, which tropical (min, +) does not have. The natural tropical
      analogue collapses signs and returns
          TropHolant = min_theta tropPf(M_theta)
      i.e., the minimum-cost configuration over all spin structures. The
      1/2^g normalisation is also dropped in tropical (no scalar division
      in (min, +)). This is the "best matchgate-network embedding on the
      genus-g surface" reading; for true counting / partition-function-
      style genus-g Holant evaluation, use the standard semiring.

    Args:
        matrices: dict mapping spin structure (tuple of 2g bits) to its
            Kasteleyn-oriented antisymmetric matrix M_theta. Must contain
            exactly the 2^{2g} expected spin structures. Or any iterable
            of (theta, matrix) pairs, such as
            `iter_kasteleyn_orient_genus_g(...)`: each matrix is then
            evaluated as it arrives and let go, so no more than one is
            held at a time. Each of the 2^{2g} spin structures must
            arrive exactly once.
        genus: genus g of the surface.
        semiring: the Semiring to evaluate over. Defaults to
            `StandardSemiring`.
        fast: if True (default), each matrix that is whole-number valued
            and of size >= 16 is evaluated by `exact_planar_pfaffian`;
            the others by `pfaffian`. Both are exact. Pass `fast=False`
            to use `pfaffian` throughout.

    Returns:
        For standard: sympy expression for the Holant.
        For tropical: the min over spin structures of the tropical
        Pfaffian of M_theta.

    Sign. The result carries the sign the matrices give it. Matrices from
    `kasteleyn_orient_genus_g` with one handle or more are normalised so
    that every perfect matching enters with a plus sign: the result is
    then the (weighted) count itself. So are matrices from
    `kasteleyn_orient` for genus 0, unless `positive=False` was passed.

    Raises:
        ValueError if the spin structures supplied are not exactly the
            2^{2g} expected, each once.

    For genus 0, the input dict has one entry under key (); the result is
    just Pf(M_()) (the FKT planar Pfaffian) in both semirings.

    For genus 1, the input dict must have 4 entries; standard returns
    (1/2) * (Arf-signed sum of the 4 Pfaffians); tropical returns
    min over the 4 tropical Pfaffians (no signs, no normalisation).
    """
    expected = spin_structures_genus(genus)
    if isinstance(matrices, dict):
        if set(matrices.keys()) != set(expected):
            raise ValueError(
                f"matrices dict keys {set(matrices.keys())} do not match the "
                f"expected spin structures {set(expected)} for genus {genus}"
            )
        pairs = ((theta, matrices[theta]) for theta in expected)
    else:
        pairs = iter(matrices)

    expected_set = set(expected)
    seen = set()

    def checked(pairs):
        """Pass the pairs through one at a time, refusing a spin structure
        that is not expected or that arrives twice."""
        for theta, M in pairs:
            theta = tuple(theta)
            if theta not in expected_set:
                raise ValueError(
                    f"spin structure {theta} is not one of the "
                    f"{len(expected)} expected for genus {genus}"
                )
            if theta in seen:
                raise ValueError(
                    f"spin structure {theta} was supplied more than once"
                )
            seen.add(theta)
            yield theta, M

    def all_arrived():
        if len(seen) != len(expected):
            missing = [t for t in expected if t not in seen]
            raise ValueError(
                f"{len(missing)} of the {len(expected)} spin structures for "
                f"genus {genus} were not supplied; the first missing is "
                f"{missing[0]}"
            )

    if semiring.has_additive_inverse:
        # Standard path: Arf-signed sum (v0.3-alpha behaviour).
        # Fast-path dispatch (v0.4.0a17): when fast=True, each matrix that
        # is integer-valued and large enough has its Pf(M_theta) computed
        # via the modular-arithmetic + CRT exact path
        # (`exact_planar_pfaffian`). Per-Pfaffian, this is 8-13× faster
        # than sympy Parlett-Reid where both are tractable, and extends
        # exact arithmetic to matrices that sympy cannot handle in
        # reasonable time. Both paths are exact, so the choice is made
        # matrix by matrix. Pass `fast=False` for the sympy path alone.
        total = S.Zero
        for theta, M in checked(pairs):
            a = arf_invariant(theta)
            if (
                fast
                and isinstance(M, Matrix)
                and M.shape[0] >= _FAST_PFAFFIAN_THRESHOLD
                and _matrix_is_integer_valued(M)
            ):
                from .planar_pfaffian import exact_planar_pfaffian
                total += a * sympify(exact_planar_pfaffian(M))
            else:
                total += a * pfaffian(M)
        all_arrived()

        if genus == 0:
            return total
        return Rational(1, 2 ** genus) * total

    # Tropical path: drop Arf signs (no additive inverse), drop 1/2^g
    # normalisation (no division). Return min over spin structures.
    total = semiring.zero
    for theta, M in checked(pairs):
        pf = pfaffian(M, semiring=semiring)
        total = semiring.add(total, pf)
    all_arrived()
    return total


_FAST_PFAFFIAN_THRESHOLD = 16


def _matrix_is_integer_valued(M) -> bool:
    """Check if every entry of the matrix is an integer (or integer-valued
    sympy expression like 0, ±1). Used to decide whether to dispatch to
    the fast modular-arithmetic Pfaffian path."""
    if isinstance(M, Matrix):
        n_rows, n_cols = M.shape
        for i in range(n_rows):
            for j in range(n_cols):
                v = M[i, j]
                if v == 0:
                    continue
                try:
                    if not sympify(v).is_integer:
                        return False
                except Exception:
                    return False
        return True
    # Numpy / list of lists
    try:
        import numpy as np
        arr = np.asarray(M)
        if np.issubdtype(arr.dtype, np.integer):
            return True
        return bool((arr == arr.astype(int)).all())
    except Exception:
        return False


def holant_planar(M, semiring: Semiring = StandardSemiring, fast: bool = True):
    """Convenience: Holant for a planar (genus 0) matchgrid is just Pf(M).

    Polymorphic over semiring (v0.2.0a5). Standard returns sympy Pf(M);
    tropical returns the min-weight perfect matching.

    Fast-path dispatch (v0.4.0a17). When `fast=True` (default), the
    standard-semiring path with an integer matrix of size >= 16 is
    automatically routed to `exact_planar_pfaffian` — the modular
    arithmetic + CRT path from v0.4.0a16 — which gives exact integer
    output at machine speed (8-13× faster than sympy Parlett-Reid).
    For symbolic or small matrices, falls back to the existing
    `pfaffian()` exact-symbolic path. Tropical semiring is unaffected.

    Sign. The Pfaffian is returned with its sign. For a matrix from
    `kasteleyn_orient` that is the count itself (the weighted count, with
    weights). For a matrix from `kasteleyn_orient(..., positive=False)`
    it is the count up to sign: take `abs`.

    Args:
        M: skew-symmetric Kasteleyn matrix (sympy Matrix or numpy array).
        semiring: the Semiring to evaluate over. Default StandardSemiring.
        fast: if True (default), auto-detect integer matrices and use
            `exact_planar_pfaffian`. Pass `fast=False` to force the
            existing sympy `pfaffian()` path (e.g., for verification or
            for matrices with symbolic non-integer entries).
    """
    if (
        fast
        and semiring is StandardSemiring
        and isinstance(M, Matrix)
        and M.shape[0] >= _FAST_PFAFFIAN_THRESHOLD
        and _matrix_is_integer_valued(M)
    ):
        from .planar_pfaffian import exact_planar_pfaffian
        return sympify(exact_planar_pfaffian(M))
    return pfaffian(M, semiring=semiring)


# ---------------------------------------------------------------------------
# Sum-of-Pfaffians evaluator for bounded-matchgate-rank Holant networks
# ---------------------------------------------------------------------------
#
# Setup. A Holant network with signatures sigma_v at each vertex v. If
# every sigma_v decomposes as
#
#     sigma_v = sum_{j=1}^{r_v} lambda_{v, j} * sigma_{v, j}^{mg}
#
# where each sigma_{v, j}^{mg} is matchgate-realisable, then by
# multilinearity of the Holant in the per-vertex signatures:
#
#     Holant(Omega)
#       = sum_{(j_1, ..., j_V)} (prod_v lambda_{v, j_v}) * Holant(Omega_{j_1, ..., j_V})
#
# where Omega_{j_1, ..., j_V} is the matchgate network from selecting
# component j_v at vertex v. Each summand is computable via either
# holant_planar (genus 0) or holant_genus_g (genus g). Total cost:
# (prod_v r_v) * (1 for planar; 4^g for genus g) Pfaffians.
#
# Together with matchgate_rank, these are the building blocks for Holant
# evaluation of configurations whose per-vertex signatures are not
# individually matchgate-realisable but are bounded sums of matchgate
# components. See Bravyi 2008's "matchgate rank" for fermionic states for
# the direct analogue.


def holant_sum_of_pfaffians(terms, semiring: Semiring = StandardSemiring):
    """Weighted sum of Pfaffians of antisymmetric matrices, polymorphic over semiring.

        sum_i coefficient_i * Pf(matrix_i)

    Intended for evaluating a Holant whose per-vertex signatures are
    matchgate-rank-r_v decompositions: one term per choice (j_1, ..., j_V)
    of matchgate components, coefficient prod_v lambda_{v, j_v},
    matrix the Kasteleyn-oriented antisymmetric matrix of the resulting
    planar matchgate network.

    Polymorphic over semiring (v0.2.0a5):

    - **Standard semiring** (default): each term is `coefficient * Pf(matrix)`
      summed via sympy `+`. Returns a sympy expression. Existing v0.1.5
      behaviour, unchanged for all current call sites.
    - **TropicalMinPlusSemiring**: each term is `coefficient + tropPf(matrix)`
      and the outer sum is `min`. Equivalently, returns the minimum-cost
      configuration in a Holant network whose per-vertex signatures
      decompose into r_v tropical-matchgate components. The four-coordinate
      cost factorisation now applies to optimisation as well as counting.

    Args:
        terms: iterable of (coefficient, matrix) pairs. For standard
            semiring, coefficient is any sympy expression and matrix is a
            sympy Matrix. For tropical, coefficient is a Python number
            (or math.inf) and matrix is the tropical weight matrix expected
            by the tropical pfaffian (see `pfaffian` docstring).
        semiring: the Semiring to evaluate over. Defaults to
            `StandardSemiring`.

    Returns:
        For standard: sympy expression for the weighted Pfaffian sum.
        For tropical: the minimum value of `coefficient_i + tropPf(matrix_i)`
            across all terms (= the tropical-sum-of-Pfaffians answer).
    """
    total = semiring.zero
    for coeff, M in terms:
        pf = pfaffian(M, semiring=semiring)
        term = semiring.mul(coeff, pf)
        total = semiring.add(total, term)
    return total


def holant_sum_of_genus_g(terms, genus, semiring: Semiring = StandardSemiring):
    """Weighted sum of genus-g Galluccio-Loebl Holants, polymorphic over semiring.

        sum_i coefficient_i * holant_genus_g(matrices_i, genus)

    Combines bounded matchgate rank (the per-vertex decomposition) with
    bounded genus (the spin-structure sum). Total cost is
    sum_i 2^{2g} Pfaffians = |terms| * 4^g Pfaffians.

    Polymorphic over semiring (v0.2.0a5). Standard returns a sympy
    expression; tropical returns the minimum-cost evaluation across all
    terms × spin structures. For tropical, the genus-g Holant evaluator
    delegates to `holant_genus_g(..., semiring=semiring)` which uses the
    Arf-signed sum -- *but* note that tropical has no additive inverse so
    the Arf signs collapse: the tropical genus-g Holant is the min over
    spin structures of the tropical Pfaffian of M_theta, not the signed
    sum. This is the natural tropical analogue and the formula below
    expresses it via the per-spin-structure tropical Pfaffian sum.

    Args:
        terms: iterable of (coefficient, matrices_dict) pairs.
        genus: g of the surface (same for every term).
        semiring: the Semiring to evaluate over. Defaults to
            `StandardSemiring`.

    Returns:
        For standard: sympy expression for the weighted Galluccio-Loebl sum.
        For tropical: the min over (coefficient + holant_genus_g) across terms.
    """
    total = semiring.zero
    for coeff, matrices in terms:
        h = holant_genus_g(matrices, genus, semiring=semiring)
        term = semiring.mul(coeff, h)
        total = semiring.add(total, term)
    return total
