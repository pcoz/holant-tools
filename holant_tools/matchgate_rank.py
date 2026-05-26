r"""Standard-basis matchgate rank for symmetric Holant signatures.

First v0.4 deliverable from `ADMISSIBILITY_AS_FRAME.md` (the viewing-frame
design doc). Implements coordinate (i) of the four-coordinate apparatus:
**matchgate rank** measured in standard basis.

## Definition

For a symmetric signature $\sigma = (\sigma_0, \ldots, \sigma_n)$ of arity $n$,
the **standard-basis matchgate rank** is the minimum $r$ such that

    sigma_w = sum_{i=1}^{2r} c_i * xi_i^w   for w = 0, 1, ..., n

i.e. $\sigma$ is a sum of $r$ standard-basis matchgate signatures (each one
of which is a Cai-Lu Form-1 sum-of-two-exponentials; Forms 2 and 3 are
degenerate sub-cases of the same family with multiplicity / special
exponents).

## Computation

By Kronecker's theorem on linear recurrences, the Hankel matrix
$H[i,j] = \sigma_{i+j}$ has rank equal to the order of the minimal linear
recurrence satisfied by $\sigma$. Each matchgate component contributes at
most 2 to the recurrence order. Therefore

    matchgate_rank(sigma) = ceil(Hankel_rank(sigma) / 2).

This is computable directly from the signature values via a sympy
`Matrix.rank()` call. No basis search, no polynomial-system solving;
the standard-basis case is closed-form.

## Connection to v0.1 / v0.2

`signatures.find_recurrence` is the *order-2* special case: it returns a
non-trivial null vector of the Hankel matrix $H_2$ (size $(n-1) \times 3$),
which exists iff $\sigma$ has matchgate rank $\leq 1$ (= is itself a
Cai-Lu Form-1 / Form-2 / Form-3 standard-basis signature).

`matchgate_rank` here generalises this to all orders.

## Scope and honest gaps

- **Standard basis only.** A signature $\sigma$ may have a higher
  standard-basis matchgate rank than its rank after pullback by some
  $\beta \in \mathcal{M}$. The basis-aware matchgate rank
  (minimum over $\beta$) is harder; deferred. The standard-basis
  rank is well-defined, computable in poly time, and the natural
  starting coordinate.

- **Repeated-root decompositions.** When the characteristic polynomial of
  the minimal recurrence has a repeated root (Cai-Lu Form 2 case), the
  signature has the form $(\alpha + \beta w) \mu^w$ rather than a sum of
  two distinct exponentials. The Hankel-rank calculation is unchanged
  (still rank 2 in this case), but the explicit decomposition into
  $\sum c_i \xi_i^w$ does not exist with distinct $\xi_i$. The `rank`
  output is still correct; `recurrence` is still recoverable; explicit
  decomposition into Form-1 pieces is deferred to a follow-up.

- **Non-symmetric signatures.** Not handled here. The non-symmetric
  generalisation needs the multi-dimensional Hankel-tensor rank
  (a.k.a. multilinear rank); a separate module.

See `ADMISSIBILITY_AS_FRAME.md` for the broader frame.
"""

from __future__ import annotations
import math
from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

from sympy import Matrix, expand, sympify, S

from .signatures import Signature
from .realizability import (
    U as U_sym,
    V as V_sym,
    inverse_pullback_tau,
    realizability_subvariety,
)


@dataclass
class MatchgateRankResult:
    """Result of a matchgate-rank computation.

    Attributes:
        rank: minimum r such that sigma decomposes into r standard-basis
            matchgate signatures. 0 for the zero signature; None if the
            computation reports an exceeds-bound or underdetermined status.
        hankel_rank: rank of the Hankel matrix of sigma.
        order: order of the minimal linear recurrence the signature
            satisfies (equals hankel_rank when the signature has at least
            2 * hankel_rank + 1 values, otherwise reports None and
            status="underdetermined").
        recurrence: tuple (c_0, c_1, ..., c_order) of the minimal
            recurrence's coefficients, normalised so the leading
            coefficient is non-zero. The signature satisfies
                sum_{i=0}^{order} c_i * sigma_{j+i} = 0  for all valid j.
        status: one of
            "computed"        -- rank determined, recurrence recovered
            "zero"            -- the zero signature, rank 0
            "underdetermined" -- signature too short for a useful Hankel
                                 matrix; the bound is informative but the
                                 minimal recurrence cannot be recovered
            "exceeds_max"     -- rank exceeds the max_rank bound
        max_attempted: the max_rank bound that was checked (only set when
            status="exceeds_max").
    """

    rank: Optional[int]
    hankel_rank: Optional[int] = None
    order: Optional[int] = None
    recurrence: Optional[Tuple] = None
    status: str = "computed"
    max_attempted: Optional[int] = None

    def __repr__(self) -> str:
        if self.status == "zero":
            return "MatchgateRankResult(rank=0, status='zero')"
        if self.status == "exceeds_max":
            return (f"MatchgateRankResult(rank>{self.max_attempted}, "
                    f"hankel_rank={self.hankel_rank}, status='exceeds_max')")
        if self.status == "underdetermined":
            return (f"MatchgateRankResult(rank<={self.rank}, "
                    f"hankel_rank={self.hankel_rank}, "
                    f"status='underdetermined')")
        return (f"MatchgateRankResult(rank={self.rank}, "
                f"hankel_rank={self.hankel_rank}, order={self.order}, "
                f"recurrence={self.recurrence}, status='computed')")


def hankel_matrix(values, k: Optional[int] = None) -> Matrix:
    """Build the Hankel matrix of a sequence.

    For `values` of length L, returns the (L-k) x (k+1) matrix H with
    H[i, j] = values[i+j]. Default k = (L-1) // 2 gives the most-square
    shape and the maximum possible rank.

    Args:
        values: sequence of length L >= 1.
        k: window size; default (L-1) // 2.

    Returns:
        sympy Matrix of shape (L-k) x (k+1).
    """
    L = len(values)
    if L == 0:
        raise ValueError("hankel_matrix needs a non-empty sequence")
    if k is None:
        k = (L - 1) // 2
    if k < 0 or k >= L:
        raise ValueError(f"window size k={k} out of range [0, {L-1}]")
    rows = [[sympify(values[i + j]) for j in range(k + 1)] for i in range(L - k)]
    return Matrix(rows)


def matchgate_rank(sigma: Signature, max_rank: Optional[int] = None) -> MatchgateRankResult:
    """Compute the standard-basis matchgate rank of a symmetric signature.

    Returns a `MatchgateRankResult` with the rank, the Hankel rank, the
    minimal recurrence (when recoverable), and a status flag.

    Algorithm:
        1. If sigma is zero, return rank 0.
        2. Form the most-square Hankel matrix of sigma's values.
        3. Compute its rank H.
        4. Return ceil(H / 2) as the matchgate rank.
        5. Recover the minimal recurrence by reading the null space of the
           order-H Hankel matrix when possible.

    The rank is bounded by `max_rank` if supplied; if the Hankel rank
    exceeds 2 * max_rank, the result reports status="exceeds_max".

    Args:
        sigma: a symmetric Signature.
        max_rank: optional upper bound on the rank to compute. If supplied
            and the rank exceeds the bound, the function returns early
            with status="exceeds_max".

    Returns:
        MatchgateRankResult.
    """
    if not isinstance(sigma, Signature):
        raise TypeError(f"matchgate_rank expects a Signature, got {type(sigma)}")

    values = sigma.values
    L = len(values)

    if all(sympify(v) == S.Zero for v in values):
        return MatchgateRankResult(
            rank=0, hankel_rank=0, order=0, recurrence=(), status="zero"
        )

    # Most-square Hankel; max rank = min(L-k, k+1) with k = (L-1)//2.
    H = hankel_matrix(values)
    hr = H.rank()
    rank = (hr + 1) // 2  # ceil(hr / 2)

    if max_rank is not None and rank > max_rank:
        return MatchgateRankResult(
            rank=None,
            hankel_rank=hr,
            status="exceeds_max",
            max_attempted=max_rank,
        )

    # Recover the minimal recurrence: form the Hankel matrix with window
    # k = hr; its null space gives the recurrence coefficients (c_0, ..., c_hr).
    # Requires L - hr >= 1 (rows) AND hr + 1 <= L (columns); the latter is
    # automatic since hr <= L/2. If L - hr < 1, we can't form the matrix.
    if hr == 0:
        # Zero signature already handled; reaching here means rank is 0
        # but signature is non-zero -- shouldn't happen.
        return MatchgateRankResult(
            rank=0, hankel_rank=0, order=0, recurrence=(),
            status="computed",
        )

    if L - hr < 1 or hr + 1 > L:
        return MatchgateRankResult(
            rank=rank,
            hankel_rank=hr,
            order=None,
            recurrence=None,
            status="underdetermined",
        )

    H_min = hankel_matrix(values, k=hr)
    ns = H_min.nullspace()
    if not ns:
        return MatchgateRankResult(
            rank=rank,
            hankel_rank=hr,
            order=hr,
            recurrence=None,
            status="computed",
        )
    rec = ns[0]
    recurrence = tuple(rec[i] for i in range(rec.shape[0]))

    return MatchgateRankResult(
        rank=rank,
        hankel_rank=hr,
        order=hr,
        recurrence=recurrence,
        status="computed",
    )


# ---------------------------------------------------------------------------
# v0.4.0a11: explicit Cai-Lu Form 1 / 2 / 3 decomposition
# ---------------------------------------------------------------------------
#
# matchgate_rank returns the rank and the minimal recurrence; the explicit
# decomposition into (root, polynomial-in-k) pairs was deferred since v0.1.5.
# This section closes that gap.
#
# For a symmetric signature sigma satisfying a minimal linear recurrence of
# order h with characteristic polynomial p(x), let p(x) factor as
#     p(x) = c_h * prod_j (x - xi_j)^{m_j}
# where xi_1, ..., xi_d are the distinct roots and m_1 + ... + m_d = h.
# Then sigma admits the closed-form expansion
#     sigma_k = sum_j P_j(k) * xi_j^k
# where each P_j(k) = sum_{l=0}^{m_j - 1} c_{j,l} * k^l is a polynomial of
# degree at most m_j - 1, determined uniquely by the first h initial values.
#
# Cai-Lu classification (per component):
#   Form 1: distinct non-zero roots (P_j constant, xi_j != 0).
#   Form 2: repeated non-zero root (m_j >= 2, xi_j != 0; P_j non-constant).
#   Form 3: root at zero (xi_j = 0; the contribution is only at k = 0,
#     since 0^k = 0 for k >= 1 and 0^0 = 1 in sympy's convention).
# An aggregate signature may have multiple components of mixed forms.


@dataclass
class FormDecomposition:
    """Explicit decomposition of a symmetric signature into root-power atoms.

    For a signature sigma of matchgate rank r with minimal recurrence of
    order h = hankel_rank, the decomposition is

        sigma_k = sum_j P_j(k) * xi_j^k

    where xi_j are the distinct roots of the characteristic polynomial and
    P_j is a polynomial of degree (multiplicity_j - 1).

    Attributes:
        rank: matchgate rank (= ceil(hankel_rank / 2)).
        hankel_rank: rank of the Hankel matrix (= recurrence order).
        roots: tuple of distinct roots (sympy expressions).
        multiplicities: tuple of multiplicities parallel to roots.
        polynomial_coefficients: tuple of tuples. For root xi_j with
            multiplicity m_j, the polynomial P_j(k) = c_{j,0} + c_{j,1}*k
            + ... + c_{j,m_j-1}*k^{m_j-1} is encoded as a length-m_j tuple.
        forms: tuple of per-component Cai-Lu Form labels, one per root.
            Each is "Form_1" (m=1, xi != 0), "Form_2" (m>=2, xi != 0),
            or "Form_3" (xi == 0).
        overall_form: aggregate label. "Form_1" if all components are
            Form_1; "Form_2" if all non-Form_3 components are Form_2;
            "Form_3" if any component is Form_3 (including degenerate
            cases like rank 0); "mixed" otherwise.
        reconstruction_check: True iff sum_j P_j(k) * xi_j^k = sigma_k
            holds at all available k in the signature.
        notes: free-form explanation.
    """

    rank: int
    hankel_rank: int
    roots: Tuple = ()
    multiplicities: Tuple[int, ...] = ()
    polynomial_coefficients: Tuple[Tuple, ...] = ()
    forms: Tuple[str, ...] = ()
    overall_form: str = "zero"
    reconstruction_check: bool = True
    notes: str = ""

    def __repr__(self) -> str:
        if self.overall_form == "zero":
            return f"FormDecomposition(rank=0, zero signature)"
        n_components = len(self.roots)
        return (
            f"FormDecomposition(rank={self.rank}, hankel_rank={self.hankel_rank}, "
            f"overall_form={self.overall_form}, {n_components} component(s), "
            f"roots={self.roots}, multiplicities={self.multiplicities}, "
            f"check={'OK' if self.reconstruction_check else 'FAIL'})"
        )


def matchgate_form_decomposition(
    sigma: Signature,
    rank_result: Optional[MatchgateRankResult] = None,
) -> FormDecomposition:
    """Compute the explicit Cai-Lu Form decomposition of a symmetric signature.

    Closes the v0.1.5 deferred gap: matchgate_rank returns the rank and
    minimal recurrence, but the explicit (root, polynomial-in-k) atoms
    were not extracted. This function does that extraction.

    Algorithm:
      1. Compute matchgate_rank if not provided.
      2. Build the characteristic polynomial from the minimal recurrence.
      3. Factor it via sympy.roots to get {root: multiplicity}.
      4. For each root xi_j with multiplicity m_j, set up unknowns
         c_{j,0}, ..., c_{j,m_j-1} for the polynomial P_j(k).
      5. Solve the linear system sigma_k = sum_j P_j(k) * xi_j^k for
         k = 0, 1, ..., h-1 (h equations in h unknowns).
      6. Classify each root by its (multiplicity, value-vs-zero) pair.
      7. Verify reconstruction on all available signature values.

    Args:
        sigma: a symmetric Signature.
        rank_result: optional precomputed MatchgateRankResult. If None,
            matchgate_rank(sigma) is called.

    Returns:
        FormDecomposition with the per-root polynomial-in-k atoms.

    Raises:
        TypeError if sigma is not a Signature.
        ValueError if matchgate_rank returns a non-computed status (e.g.,
            exceeds_max or underdetermined).
    """
    from sympy import Symbol, roots, expand, simplify, linsolve, sympify

    if not isinstance(sigma, Signature):
        raise TypeError(
            f"matchgate_form_decomposition expects a Signature, "
            f"got {type(sigma).__name__}"
        )

    if rank_result is None:
        rank_result = matchgate_rank(sigma)

    # Zero signature
    if rank_result.status == "zero":
        return FormDecomposition(
            rank=0, hankel_rank=0,
            overall_form="zero",
            notes="zero signature",
        )

    if rank_result.status != "computed":
        raise ValueError(
            f"cannot decompose: rank status is {rank_result.status!r}; "
            f"recurrence is not recoverable."
        )

    h = rank_result.hankel_rank
    if h == 0 or h is None:
        return FormDecomposition(
            rank=rank_result.rank, hankel_rank=0,
            overall_form="zero",
            notes="trivial recurrence",
        )

    # Choose a null-space vector of the Hankel matrix with non-zero leading
    # coefficient. For short signatures (L < 2h+1) the null space has
    # dimension > 1, and matchgate_rank may have picked a degenerate
    # recurrence (one with leading c_h = 0, corresponding to a polynomial
    # of degree < h). Such a recurrence is "valid" on the short sequence
    # but does not represent the minimal recurrence on the full sequence
    # extension. We re-select the null-space basis vector with the
    # largest non-zero index = h to get the proper minimal recurrence's
    # characteristic polynomial.
    H_min = hankel_matrix(sigma.values, k=h)
    ns = H_min.nullspace()
    chosen_rec = None
    for v in ns:
        coeffs = [v[i] for i in range(v.shape[0])]
        if coeffs[h] != 0:
            chosen_rec = tuple(coeffs)
            break
    if chosen_rec is None:
        # No null-space vector with non-zero leading coefficient at position h.
        # This is the "degenerate Form 3" case: the recurrence's characteristic
        # polynomial has degree < h, corresponding to one or more "roots at
        # infinity" (Cai-Lu Form 3 with Kronecker-delta structure). The
        # signature is supported on isolated indices and does not admit a
        # sum-of-finite-exponentials decomposition. Report it explicitly.
        return FormDecomposition(
            rank=rank_result.rank, hankel_rank=h,
            overall_form="Form_3_degenerate",
            reconstruction_check=False,
            notes=(
                f"degenerate Form 3 (Cai-Lu root-at-infinity case): the "
                f"signature has Hankel rank {h} but no minimal recurrence "
                f"with non-zero leading coefficient at index {h}. The "
                f"characteristic polynomial degenerates (one or more roots "
                f"at infinity), so the sum-of-finite-exponentials "
                f"decomposition does not apply. Signatures with this "
                f"structure are typically supported on isolated indices "
                f"(e.g., delta_k = Kronecker-delta-like) and require an "
                f"extension to the (xi, polynomial(k)) framework with "
                f"Kronecker atoms (deferred to a future iteration)."
            ),
        )

    # Build characteristic polynomial: p(x) = sum_i c_i * x^i
    x = Symbol("_x_form_decomp", commutative=True)
    char_poly = sum(sympify(chosen_rec[i]) * x**i for i in range(len(chosen_rec)))
    char_poly = expand(char_poly)

    # Factor over algebraic closure of Q (sympy.roots over rationals returns
    # rational/algebraic roots when possible; CRootOf for others).
    roots_dict = roots(char_poly, x)
    sum_mults = sum(roots_dict.values()) if roots_dict else 0
    if sum_mults != h:
        # sympy could not factor fully into closed-form roots. This can
        # happen for high-degree polynomials with no rational/quadratic
        # factorisations. We fall back to a numerical or CRootOf-based
        # path in future work; for now, report the limitation.
        return FormDecomposition(
            rank=rank_result.rank, hankel_rank=h,
            overall_form="mixed",
            reconstruction_check=False,
            notes=(
                f"characteristic polynomial of degree {h} did not factor "
                f"fully into closed-form roots over Q-bar via sympy.roots "
                f"(found {sum_mults} of {h} expected). Higher-degree "
                f"signatures with irrational roots may need CRootOf-based "
                f"handling; deferred."
            ),
        )

    distinct_roots = tuple(roots_dict.keys())
    multiplicities = tuple(roots_dict[r] for r in distinct_roots)

    # Set up linear system for polynomial coefficients
    coef_syms: List[List] = []
    for j, _ in enumerate(distinct_roots):
        m_j = multiplicities[j]
        coef_syms.append([Symbol(f"_c_form_{j}_{l}") for l in range(m_j)])

    def evaluate_at(k_val):
        """sum_j P_j(k_val) * xi_j^k_val for given k_val."""
        total = sympify(0)
        for j, xi in enumerate(distinct_roots):
            m_j = multiplicities[j]
            for l in range(m_j):
                if xi == 0:
                    # xi^k_val = 1 if k_val == 0 else 0 (sympy convention).
                    # Combined with k_val^l: at k_val = 0, contributes 1*0^l
                    # which is 1 if l = 0 else 0. At k_val > 0, xi^k_val = 0.
                    if k_val == 0 and l == 0:
                        total += coef_syms[j][l]
                else:
                    if k_val == 0 and l > 0:
                        # k_val^l = 0 for l > 0, k_val = 0; contributes 0
                        continue
                    total += (
                        coef_syms[j][l]
                        * sympify(k_val) ** l
                        * sympify(xi) ** k_val
                    )
        return total

    all_syms = [s for sublist in coef_syms for s in sublist]
    eqs = [evaluate_at(k) - sympify(sigma.values[k]) for k in range(h)]
    sol_set = linsolve(eqs, all_syms)
    if not sol_set:
        raise RuntimeError(
            f"linsolve failed to find coefficients for the form decomposition; "
            f"this is likely a sympy regression or a degenerate case not yet "
            f"handled."
        )
    sol = next(iter(sol_set))
    sub_dict = dict(zip(all_syms, sol))

    polynomial_coefficients = tuple(
        tuple(sub_dict[coef_syms[j][l]] for l in range(multiplicities[j]))
        for j in range(len(distinct_roots))
    )

    # Classify per-component
    forms = tuple(
        "Form_3" if r == 0 else ("Form_2" if m >= 2 else "Form_1")
        for r, m in zip(distinct_roots, multiplicities)
    )

    # Aggregate classification
    form_set = set(forms)
    if form_set == {"Form_1"}:
        overall = "Form_1"
    elif form_set == {"Form_2"}:
        overall = "Form_2"
    elif form_set == {"Form_3"}:
        overall = "Form_3"
    elif form_set == {"Form_1", "Form_2"}:
        overall = "Form_2"  # generalised: any non-trivial repeated root
    else:
        overall = "mixed"

    # Verify reconstruction at all available k
    ok = True
    for k in range(len(sigma.values)):
        recon = evaluate_at(k).subs(sub_dict)
        if simplify(recon - sympify(sigma.values[k])) != 0:
            ok = False
            break

    return FormDecomposition(
        rank=rank_result.rank,
        hankel_rank=h,
        roots=distinct_roots,
        multiplicities=multiplicities,
        polynomial_coefficients=polynomial_coefficients,
        forms=forms,
        overall_form=overall,
        reconstruction_check=ok,
        notes=(
            f"decomposition: sigma_k = sum_j P_j(k) * xi_j^k with "
            f"{len(distinct_roots)} distinct root(s), multiplicities "
            f"{multiplicities}, forms {forms}"
        ),
    )


# ---------------------------------------------------------------------------
# v0.2.0a7: tropical matchgate rank
# ---------------------------------------------------------------------------
#
# For a *weighted* symmetric signature interpreted under the tropical (min, +)
# semiring, the tropical matchgate rank is the minimum number of "tropical
# matchgate" components needed to express the signature as a tropical sum.
#
# A "tropical matchgate component" of arity n is a linear function of Hamming
# weight: L(w) = alpha + beta * w  for constants alpha, beta. (This is the
# tropicalisation of standard-basis Form-1: sigma_w = c * lambda^w becomes
# log_tropical c + w * log_tropical lambda under semiring change.)
#
# A signature sigma is expressible as a tropical sum of k lines iff
#     sigma_w = min_{j=1..k} (alpha_j + beta_j * w)  for all w.
# This is exactly the *lower envelope* of k lines, which equals sigma iff
# sigma is **concave** as a function of w (slopes non-increasing).
#
# Therefore:
#   tropical_matchgate_rank(sigma) = number of distinct linear segments in
#                                    the concave-piecewise-linear
#                                    interpretation of sigma
# IFF sigma is concave; +inf otherwise (genuinely undefined under tropical
# line decomposition).
#
# Scope:
#
# - This function targets the **finite-valued weighted-signature case**
#   introduced by v0.2.0a6's `compile_to_holant_time_slot_weighted`. Signatures
#   with `math.inf` entries (the standard tropical encoding of 0/1
#   admissibility constraints like AT_MOST_1, EXACT_1) are NOT supported here
#   -- they are not concave-piecewise-linear and their tropical line
#   decomposition is genuinely +inf. Use the standard `matchgate_rank` and
#   `signature_coverage` for those.
#
# - The non-concave finite case ALSO returns +inf, honestly: a sequence that
#   goes up then down (rectified linear units, etc.) cannot be written as
#   min of finite lines.
#
# - For concave finite sequences, the function returns the rank exactly and
#   provides the line decomposition as a witness.


@dataclass
class TropicalMatchgateRankResult:
    """Result of a tropical matchgate-rank computation.

    Attributes:
        rank: number of tropical-line components needed. `math.inf` if the
            input is not concave-piecewise-linear (genuinely undefined).
        is_concave: True iff the input is concave (slopes non-increasing).
            False ⇒ rank is +inf.
        lines: list of (intercept, slope) pairs (alpha_j, beta_j) such that
            sigma_w = min_j (alpha_j + beta_j * w). Empty if rank is +inf or
            the input is empty. Each line is "tight" at one or more values
            of w.
        breakpoints: list of w-values where the dominant line changes.
            len(breakpoints) = rank - 1 for finite rank.
        has_infinite_entry: True iff any input value is +inf (or -inf).
            When True, rank defaults to +inf and the line decomposition
            is not attempted.
    """

    rank: float  # int or math.inf
    is_concave: bool
    lines: List[Tuple[float, float]]
    breakpoints: List[int]
    has_infinite_entry: bool


def tropical_matchgate_rank(values: Sequence[float]) -> TropicalMatchgateRankResult:
    """Tropical (min, +) matchgate rank of a symmetric signature.

    For a finite-valued symmetric signature ``values = (v_0, v_1, ..., v_n)``,
    the tropical matchgate rank is the minimum number of tropical-line
    components ``L_j(w) = alpha_j + beta_j * w`` whose tropical sum (= min)
    equals the value sequence:

        v_w = min_j (alpha_j + beta_j * w)   for all w in 0..n.

    This is well-defined and finite **iff** the sequence is concave
    (slopes ``v_{w+1} - v_w`` are non-increasing). For non-concave finite
    sequences, the tropical rank is genuinely +inf.

    Args:
        values: iterable of numeric values. Length n+1 represents an arity-n
            signature.

    Returns:
        TropicalMatchgateRankResult with the rank, concavity flag, the line
        decomposition as (intercept, slope) pairs, and the breakpoints.

    Examples:
        >>> tropical_matchgate_rank([3, 3, 3, 3]).rank   # constant
        1
        >>> tropical_matchgate_rank([0, 1, 2, 3]).rank   # linear
        1
        >>> tropical_matchgate_rank([0, 1, 1, 0]).rank   # 3-piece concave
        3
        >>> import math
        >>> tropical_matchgate_rank([0, 1, 0, 1]).rank   # non-concave
        inf
        >>> tropical_matchgate_rank([0, float('inf'), 0]).has_infinite_entry
        True

    See `holant_tools.matchgate_rank` (the standard-semiring version) for the
    Hankel-rank-based computation suitable for 0/1-valued (admissibility-
    constraint) signatures.
    """
    vals = list(values)
    n_plus_1 = len(vals)

    if n_plus_1 == 0:
        return TropicalMatchgateRankResult(
            rank=0, is_concave=True, lines=[], breakpoints=[],
            has_infinite_entry=False,
        )

    has_inf = any(
        (isinstance(v, float) and (math.isinf(v) or math.isnan(v))) for v in vals
    )
    if has_inf:
        return TropicalMatchgateRankResult(
            rank=math.inf, is_concave=False, lines=[], breakpoints=[],
            has_infinite_entry=True,
        )

    if n_plus_1 == 1:
        # Single value, single constant line v = vals[0].
        return TropicalMatchgateRankResult(
            rank=1, is_concave=True,
            lines=[(float(vals[0]), 0.0)],
            breakpoints=[],
            has_infinite_entry=False,
        )

    # Slopes between consecutive values.
    slopes = [float(vals[i + 1] - vals[i]) for i in range(n_plus_1 - 1)]

    # Concave iff slopes are non-increasing.
    if any(slopes[i] < slopes[i + 1] - 1e-12 for i in range(len(slopes) - 1)):
        return TropicalMatchgateRankResult(
            rank=math.inf, is_concave=False, lines=[], breakpoints=[],
            has_infinite_entry=False,
        )

    # Concave: each distinct slope-run corresponds to one tropical line.
    # Walk the slopes, accumulating distinct values; for each distinct slope,
    # construct the line L(w) = intercept + slope * w that is tight on that run.
    lines: List[Tuple[float, float]] = []
    breakpoints: List[int] = []
    current_slope = slopes[0]
    run_start_idx = 0  # the value-index where this slope-run began
    for i in range(1, len(slopes)):
        if abs(slopes[i] - current_slope) > 1e-12:
            # Slope change. The line for the run that just ended is the one
            # passing through (run_start_idx, vals[run_start_idx]) with slope
            # `current_slope`. Intercept = vals[run_start_idx] - current_slope * run_start_idx.
            intercept = float(vals[run_start_idx]) - current_slope * run_start_idx
            lines.append((intercept, current_slope))
            # The slope changes between values i and i+1, so the breakpoint
            # (the w at which the dominant line changes) is at w = i.
            breakpoints.append(i)
            current_slope = slopes[i]
            run_start_idx = i
    # Final segment.
    intercept = float(vals[run_start_idx]) - current_slope * run_start_idx
    lines.append((intercept, current_slope))

    return TropicalMatchgateRankResult(
        rank=len(lines),
        is_concave=True,
        lines=lines,
        breakpoints=breakpoints,
        has_infinite_entry=False,
    )


# ---------------------------------------------------------------------------
# v0.4 (alpha') -- basis-aware matchgate rank
# ---------------------------------------------------------------------------
#
# The standard-basis matchgate_rank above is the natural-coordinate version:
# it counts the minimum number of Cai-Lu Form-1 standard-basis matchgate
# components needed to express sigma in *standard* coordinates. The
# basis-aware matchgate rank generalises this: it allows each component its
# own basis beta_j in M, and asks for the minimum r such that
#
#     sigma = sum_{j=1}^{r} lambda_j * sigma_j^mg(beta_j)
#
# where each sigma_j^mg is matchgate-realisable on its own basis.
#
# **Structural theorem (parity-split rank-2 decomposition).** For symmetric
# signatures, the basis-aware matchgate rank is ALWAYS in {0, 1, 2}.
# - 0 iff sigma is zero;
# - 1 iff sigma is matchgate-realisable on some basis (Cai-Lu Theorem 2.5);
# - 2 in all remaining cases.
#
# The proof is a 3-line construction. Choose any beta = (u, v) in M with
# u != v (e.g., (1, -1) over any field with characteristic != 2). Compute
# the forward pullback tau = pullback(sigma, beta). Split tau by
# Hamming-weight parity: tau_even has odd-indexed entries zeroed,
# tau_odd has even-indexed entries zeroed; tau = tau_even + tau_odd
# trivially. Inverse-pullback each back to standard coords:
# sigma^(1) = inverse_pullback(tau_even, beta),
# sigma^(2) = inverse_pullback(tau_odd, beta). By linearity of the
# pullback, sigma = sigma^(1) + sigma^(2). By construction, each
# sigma^(i)'s pullback under beta has parity-zero structure, so each
# sigma^(i) is matchgate-realisable on beta by Cai-Lu Theorem 2.5.
# Hence sigma has a basis-aware rank-2 decomposition on the COMMON
# basis beta.
#
# This contrasts with the standard-basis matchgate rank (above), which
# can be arbitrarily large. The "r <= 3" scope from ADMISSIBILITY_AS_FRAME.md
# item 1 is over-engineered for single symmetric signatures; the
# genuinely-structured rank coordinate lives at the CONFIGURATION level
# (multi-signature with shared basis), where rank can exceed 2.
#
# Public-side write-up: holant-tools docs/insights-and-techniques.md
# section 3.5 (commit 24c1a3c).


@dataclass
class BasisAwareMatchgateRankResult:
    """Result of a basis-aware matchgate-rank computation.

    Distinct from MatchgateRankResult because the semantics differ: this
    quantity is the minimum r over *all* bases beta_j in M, whereas
    MatchgateRankResult.rank is the minimum r in *standard* basis. The
    witness format also differs: a basis-aware result carries an explicit
    (u, v) basis witness on success.

    For symmetric signatures the rank is always in {0, 1, 2}; rank=2
    additionally carries an explicit (sigma_1, sigma_2) decomposition on
    a common basis via the parity-split construction.

    Attributes:
        rank: the basis-aware matchgate rank in {0, 1, 2}, or None if
            the caller requested max_rank=1 and the signature is rank > 1
            (the rank=2 construction is not run unless max_rank >= 2).
        witness_basis: dict {"u": u_value, "v": v_value} of a basis in M
            relevant to the result. For rank=1: a basis on which sigma is
            matchgate-realisable. For rank=2: the common basis of the
            parity-split decomposition.
        branch: parity branch ("even" or "odd") on which sigma realises;
            set when rank == 1. None when rank == 2 (both branches used).
        decomposition_components: for rank=2, a list of
            [(sigma_1, "even"), (sigma_2, "odd")] giving the two matchgate-
            realisable components in standard coordinates and the parity
            branches each occupies relative to witness_basis. None otherwise.
        standard_basis_rank: the corresponding standard-basis matchgate
            rank from MatchgateRankResult.rank (for comparison; may be
            strictly greater than basis-aware rank).
        modulus: the field over which the basis search was performed
            (None for Q-bar; an integer prime for F_p).
        status: one of
            "rank_1"               -- sigma is matchgate-realisable on some
                                      basis (rank = 1)
            "rank_2"               -- parity-split decomposition produced;
                                      sigma = sigma_1 + sigma_2 with each
                                      matchgate on the common witness_basis
            "rank_gt_1_decided"    -- max_rank=1 was requested and sigma
                                      failed the individual-realizability
                                      check (rank > 1 confirmed, but rank=2
                                      construction not performed)
            "zero"                 -- sigma is the zero signature (rank 0)
        notes: free-form explanation, especially useful for the
            "rank_gt_1_decided" and "rank_2" cases.
    """

    rank: Optional[int]
    witness_basis: Optional[dict] = None
    branch: Optional[str] = None
    decomposition_components: Optional[list] = None
    standard_basis_rank: Optional[int] = None
    modulus: Optional[int] = None
    status: str = "rank_1"
    notes: str = ""

    def __repr__(self) -> str:
        if self.status == "zero":
            return "BasisAwareMatchgateRankResult(rank=0, status='zero')"
        if self.status == "rank_1":
            w = self.witness_basis or {}
            return (
                f"BasisAwareMatchgateRankResult(rank=1, "
                f"witness=(u={w.get('u') or w.get('U', '?')}, "
                f"v={w.get('v') or w.get('V', '?')}), "
                f"branch={self.branch!r}, "
                f"modulus={self.modulus!r})"
            )
        if self.status == "rank_2":
            w = self.witness_basis or {}
            n_comp = len(self.decomposition_components or [])
            return (
                f"BasisAwareMatchgateRankResult(rank=2, "
                f"common_basis=(u={w.get('u')}, v={w.get('v')}), "
                f"{n_comp} components, "
                f"standard_basis_rank={self.standard_basis_rank}, "
                f"modulus={self.modulus!r})"
            )
        if self.status == "rank_gt_1_decided":
            return (
                f"BasisAwareMatchgateRankResult(rank>1, decided, "
                f"standard_basis_rank={self.standard_basis_rank})"
            )
        if self.status == "exceeds_max":
            return (
                f"BasisAwareMatchgateRankResult(rank>1, undecided "
                f"in this iteration; standard_basis_rank="
                f"{self.standard_basis_rank})"
            )
        return f"BasisAwareMatchgateRankResult(status={self.status!r})"


def basis_aware_matchgate_rank(
    sigma: Signature,
    max_rank: int = 1,
    modulus: Optional[int] = None,
) -> BasisAwareMatchgateRankResult:
    """Compute the basis-aware matchgate rank of a symmetric signature.

    For r = 1, this decides whether sigma is matchgate-realisable on some
    basis beta in M by checking the Cai-Lu individual-realizability
    condition (Theorem 2.5) and the non-emptiness of the realizability
    subvariety B(sigma) over the requested field (Q-bar by default, or
    F_p when modulus = p is given).

    For r = 2 (max_rank >= 2), uses the **parity-split decomposition**:
    for any beta = (u, v) with u != v, the pullback tau of sigma splits
    by Hamming-weight parity as tau = tau_even + tau_odd; inverse-pulling
    each part back to standard coordinates yields sigma = sigma_1 + sigma_2
    with each sigma_i matchgate-realisable on the common basis beta (by
    Cai-Lu Theorem 2.5). For symmetric signatures the basis-aware rank
    is thus always in {0, 1, 2}; max_rank=3 is reserved for future
    configuration-level rank work and currently returns the rank=2
    answer with a note. Public-side write-up: holant-tools
    docs/insights-and-techniques.md section 3.5 (commit 24c1a3c).

    Args:
        sigma: a symmetric Signature.
        max_rank: the maximum rank to search for, in [1, 3]. The single-
            symmetric-signature rank is provably in {0, 1, 2}, so values
            > 2 are accepted but have no effect on a single signature.
        modulus: optional finite-field modulus p. If given, basis search
            and parity-split are performed in F_p; otherwise over the
            algebraic closure of Q.

    Returns:
        BasisAwareMatchgateRankResult with the decision + witness.

    Raises:
        TypeError if sigma is not a Signature.
        ValueError if max_rank < 1 or max_rank > 3.
    """
    if not isinstance(sigma, Signature):
        raise TypeError(
            f"basis_aware_matchgate_rank expects a Signature, "
            f"got {type(sigma).__name__}"
        )
    if max_rank < 1 or max_rank > 3:
        raise ValueError(
            f"max_rank must be in [1, 3] (the ADMISSIBILITY_AS_FRAME.md "
            f"design-doc scope); got {max_rank}"
        )

    # Zero signature: rank 0 regardless of basis.
    if all(sympify(v) == S.Zero for v in sigma.values):
        return BasisAwareMatchgateRankResult(
            rank=0,
            standard_basis_rank=0,
            status="zero",
        )

    # Standard-basis rank for context (the basis-aware rank is upper-bounded
    # by the standard-basis rank since the standard basis is one element of
    # the basis search).
    sb_result = matchgate_rank(sigma)
    sb_rank = sb_result.rank

    # r = 1 decision via v0.2 realizability machinery. Imported here to
    # avoid a top-level circular import (srp_solver imports realizability;
    # this module also lives at the same layer).
    from .srp_solver import srp_solve

    srp_result = srp_solve([sigma], modulus=modulus)

    if srp_result.feasible:
        # sigma is matchgate-realisable on the witness basis.
        witness = srp_result.witness
        witness_basis = {}
        if witness is not None:
            witness_basis = {
                "u": witness.get(U_sym),
                "v": witness.get(V_sym),
            }
        branch = None
        if srp_result.intersection is not None:
            bc = srp_result.intersection.branch_combination
            if bc:
                branch = bc[0]  # single-signature: one parity branch
        return BasisAwareMatchgateRankResult(
            rank=1,
            witness_basis=witness_basis,
            branch=branch,
            standard_basis_rank=sb_rank,
            modulus=modulus,
            status="rank_1",
            notes=srp_result.notes or "",
        )

    # srp_result.feasible is False. Two sub-cases:
    #   (a) sigma fails individual realizability (Cai-Lu Theorem 2.5) ->
    #       sigma is NOT matchgate on ANY basis, so rank > 1 is decided.
    #   (b) sigma is individually realisable but its subvariety B(sigma) is
    #       empty over the requested field -> rank > 1 over this field. Over
    #       a larger field (different prime, or Q-bar after F_p), rank might
    #       still be 1, but for the field we asked, the basis-aware rank
    #       exceeds 1.
    # In both cases, the r = 1 decision is "no". If max_rank == 1, we stop
    # and report rank > 1. If max_rank > 1, we lack the r = 2 / r = 3
    # implementation in this iteration and report "exceeds_max".

    if max_rank == 1:
        return BasisAwareMatchgateRankResult(
            rank=None,
            standard_basis_rank=sb_rank,
            modulus=modulus,
            status="rank_gt_1_decided",
            notes=(
                f"sigma is not matchgate-realisable on any basis "
                f"{'over F_' + str(modulus) if modulus else 'over Q-bar'}; "
                f"caller requested max_rank=1 so basis-aware rank > 1 "
                f"(rank-2 parity-split construction skipped). "
                f"srp_solve note: {srp_result.notes!r}"
            ),
        )

    # max_rank >= 2: construct the rank-2 parity-split decomposition.
    # For symmetric signatures this ALWAYS succeeds (the structural theorem).
    # Pick a common basis (u, v) with u != v over the working field.
    if modulus == 2:
        # F_2 has only two elements; (0, 1) is the only valid basis.
        u_val, v_val = 0, 1
    else:
        # Default basis (1, -1): u != v in any field with char != 2.
        u_val, v_val = 1, -1

    # Forward pullback of sigma under (u, v) to get tau in beta-coordinates.
    sv = realizability_subvariety(sigma)
    tau_concrete = [
        expand(sympify(t).subs({U_sym: u_val, V_sym: v_val})) for t in sv.tau
    ]

    # If modulus is given, reduce tau values mod p. sympy handles rational
    # arithmetic; we coerce integers to F_p representatives here.
    if modulus is not None:
        tau_concrete = [
            sympify(t) % modulus if t.is_integer else sympify(t)
            for t in tau_concrete
        ]

    n = sigma.arity
    # Parity-split: tau_even has odd-indexed entries zeroed (this is the
    # signature whose pullback satisfies the even-parity branch condition
    # of realizability_subvariety); tau_odd has even-indexed entries zeroed.
    tau_even = [t if k % 2 == 0 else S.Zero for k, t in enumerate(tau_concrete)]
    tau_odd = [t if k % 2 == 1 else S.Zero for k, t in enumerate(tau_concrete)]

    sigma1_vals = inverse_pullback_tau(tau_even, u_val, v_val)
    sigma2_vals = inverse_pullback_tau(tau_odd, u_val, v_val)

    sigma1 = Signature(
        values=sigma1_vals,
        name=(f"{sigma.name}_rank2_comp_even" if sigma.name else "rank2_comp_even"),
    )
    sigma2 = Signature(
        values=sigma2_vals,
        name=(f"{sigma.name}_rank2_comp_odd" if sigma.name else "rank2_comp_odd"),
    )

    return BasisAwareMatchgateRankResult(
        rank=2,
        witness_basis={"u": u_val, "v": v_val},
        branch=None,  # rank=2 uses both parity branches on the common basis
        decomposition_components=[(sigma1, "even"), (sigma2, "odd")],
        standard_basis_rank=sb_rank,
        modulus=modulus,
        status="rank_2",
        notes=(
            f"parity-split decomposition on common basis (u={u_val}, v={v_val}); "
            f"sigma = sigma_1 + sigma_2 with sigma_1 matchgate-realisable on the "
            f"even-parity branch and sigma_2 on the odd-parity branch."
        ),
    )


# ---------------------------------------------------------------------------
# v0.4 (alpha') -- verifier for basis-aware matchgate-rank decompositions
# ---------------------------------------------------------------------------
#
# The structural theorem says rank <= 2 for symmetric signatures, and
# basis_aware_matchgate_rank constructs the decomposition explicitly. The
# verifier confirms the constructed decomposition is correct: sigma equals
# sigma_1 + sigma_2 and each sigma_i is matchgate-realisable on the
# witnessed common basis. This is the diagnostic invariant -- without it,
# the construction would be plausible but not bug-discoverable.
#
# Mirrors the v0.4.0a1 holant-tools rewriter-verifier pattern: explicit
# reason codes, hand-buildable corruption-detection tests prove the
# verifier actually catches bugs.


# Reason-code constants for branching.
VERIFY_OK = "verified_ok"
VERIFY_ZERO_NOT_ZERO = "zero_claimed_but_nonzero"
VERIFY_RANK_1_PARITY_FAILS = "rank_1_witness_parity_fails"
VERIFY_RANK_2_SUM_MISMATCH = "rank_2_sum_mismatch"
VERIFY_RANK_2_COMPONENT_NOT_MATCHGATE = "rank_2_component_not_matchgate"
VERIFY_MISSING_DATA = "missing_required_data"
VERIFY_UNDECIDED = "undecided_skip"


@dataclass
class BasisAwareMatchgateRankVerificationResult:
    """Outcome of verifying a BasisAwareMatchgateRankResult.

    The headline signal is `equivalent: bool`. When True, the verifier has
    confirmed the rank computation and its decomposition are correct for
    the given sigma. When False, `reason_code` identifies the failure mode:

      - VERIFY_ZERO_NOT_ZERO: result claims rank=0 but sigma has a nonzero
        entry.
      - VERIFY_RANK_1_PARITY_FAILS: result claims rank=1 with a witness
        basis but the pullback of sigma under that basis does not actually
        vanish on the claimed parity branch.
      - VERIFY_RANK_2_SUM_MISMATCH: result claims rank=2 but
        sigma_1 + sigma_2 != sigma.
      - VERIFY_RANK_2_COMPONENT_NOT_MATCHGATE: one of the rank-2
        components is not matchgate-realisable on the common basis.
      - VERIFY_MISSING_DATA: the result is missing required fields for
        the claimed rank (e.g., rank=2 without decomposition_components).
      - VERIFY_UNDECIDED: status is "rank_gt_1_decided" (caller asked for
        max_rank=1 only); the verifier skips with no equivalence claim.

    Attributes:
        equivalent: True iff the verification check passed.
        reason_code: stable VERIFY_* constant for branching.
        reason_text: human-readable explanation.
        residuals: optional dict carrying numerical residuals when the
            check fails (e.g., the value of sigma_1 + sigma_2 - sigma at
            each w for a sum mismatch).
    """

    equivalent: bool
    reason_code: str
    reason_text: str
    residuals: Optional[dict] = None


def _sigma_matchgate_on_basis(
    sigma: Signature,
    u_val,
    v_val,
    parity: str,
    modulus: Optional[int] = None,
) -> Tuple[bool, Optional[list]]:
    """Check that sigma is matchgate-realisable on basis (u, v) via the
    given parity branch (\"even\" or \"odd\").

    Returns (ok, residuals). If ok, residuals is None. If not ok,
    residuals is the list of tau values that should have been zero but
    were not.
    """
    sv = realizability_subvariety(sigma)
    if sv.is_trivial:
        # Zero or arity <= 1: vacuously matchgate everywhere.
        return True, None
    if parity == "even":
        eqs = sv.even_parity_equations
    elif parity == "odd":
        eqs = sv.odd_parity_equations
    else:
        raise ValueError(f"parity must be 'even' or 'odd', got {parity!r}")
    residuals = []
    for eq in eqs:
        val = expand(sympify(eq).subs({U_sym: u_val, V_sym: v_val}))
        if modulus is not None and val.is_integer:
            val = sympify(val) % modulus
        if sympify(val) != 0:
            residuals.append(val)
    if residuals:
        return False, residuals
    return True, None


def verify_basis_aware_matchgate_rank_decomposition(
    sigma: Signature,
    result: BasisAwareMatchgateRankResult,
) -> BasisAwareMatchgateRankVerificationResult:
    """Verify that a BasisAwareMatchgateRankResult is correct for `sigma`.

    Strategy:

      - status "zero": verify sigma is the zero signature.
      - status "rank_1": verify sigma's pullback under witness_basis
        vanishes on the witnessed parity branch (Cai-Lu Theorem 2.5).
      - status "rank_2": verify (i) sigma = sigma_1 + sigma_2
        componentwise, and (ii) each sigma_i is matchgate-realisable on
        the common witness_basis with the claimed parity branch.
      - status "rank_gt_1_decided": skip with VERIFY_UNDECIDED (the
        caller asked for max_rank=1 and chose not to construct r=2).

    The corruption-detection invariant: a hand-modified decomposition
    (e.g., a sigma_1 that doesn't reconstruct sigma, or that isn't
    matchgate-on-beta) is caught by this function returning equivalent
    = False with a specific reason code.

    Args:
        sigma: the signature whose rank was computed.
        result: the BasisAwareMatchgateRankResult to verify.

    Returns:
        BasisAwareMatchgateRankVerificationResult with the verdict.
    """
    if not isinstance(sigma, Signature):
        raise TypeError(
            f"verify_basis_aware_matchgate_rank_decomposition expects a "
            f"Signature, got {type(sigma).__name__}"
        )
    if not isinstance(result, BasisAwareMatchgateRankResult):
        raise TypeError(
            f"expected BasisAwareMatchgateRankResult, got {type(result).__name__}"
        )

    if result.status == "zero":
        residuals = {
            w: sympify(sigma.values[w])
            for w in range(len(sigma.values))
            if sympify(sigma.values[w]) != 0
        }
        if residuals:
            return BasisAwareMatchgateRankVerificationResult(
                equivalent=False,
                reason_code=VERIFY_ZERO_NOT_ZERO,
                reason_text=(
                    f"result claims rank=0 (zero signature) but sigma has "
                    f"{len(residuals)} nonzero entries."
                ),
                residuals=residuals,
            )
        return BasisAwareMatchgateRankVerificationResult(
            equivalent=True,
            reason_code=VERIFY_OK,
            reason_text="rank=0 verified: sigma is the zero signature.",
        )

    if result.status == "rank_1":
        if result.witness_basis is None or result.branch is None:
            return BasisAwareMatchgateRankVerificationResult(
                equivalent=False,
                reason_code=VERIFY_MISSING_DATA,
                reason_text=(
                    "rank=1 result is missing witness_basis or branch."
                ),
            )
        u_val = result.witness_basis.get("u")
        v_val = result.witness_basis.get("v")
        ok, residuals = _sigma_matchgate_on_basis(
            sigma, u_val, v_val, result.branch, modulus=result.modulus,
        )
        if not ok:
            return BasisAwareMatchgateRankVerificationResult(
                equivalent=False,
                reason_code=VERIFY_RANK_1_PARITY_FAILS,
                reason_text=(
                    f"rank=1 with witness (u={u_val}, v={v_val}) on "
                    f"{result.branch}-parity branch claimed, but "
                    f"{len(residuals)} parity equation(s) do not vanish."
                ),
                residuals={"parity_residuals": residuals},
            )
        return BasisAwareMatchgateRankVerificationResult(
            equivalent=True,
            reason_code=VERIFY_OK,
            reason_text=(
                f"rank=1 verified: sigma's pullback under (u={u_val}, "
                f"v={v_val}) has zero {result.branch}-parity equations."
            ),
        )

    if result.status == "rank_2":
        if (
            result.witness_basis is None
            or result.decomposition_components is None
            or len(result.decomposition_components) != 2
        ):
            return BasisAwareMatchgateRankVerificationResult(
                equivalent=False,
                reason_code=VERIFY_MISSING_DATA,
                reason_text=(
                    "rank=2 result is missing witness_basis or has "
                    "decomposition_components != 2."
                ),
            )
        u_val = result.witness_basis.get("u")
        v_val = result.witness_basis.get("v")
        sigma1, parity1 = result.decomposition_components[0]
        sigma2, parity2 = result.decomposition_components[1]

        # (i) Sum check: sigma == sigma_1 + sigma_2 componentwise.
        if (
            len(sigma1.values) != len(sigma.values)
            or len(sigma2.values) != len(sigma.values)
        ):
            return BasisAwareMatchgateRankVerificationResult(
                equivalent=False,
                reason_code=VERIFY_RANK_2_SUM_MISMATCH,
                reason_text=(
                    f"arity mismatch: sigma has {len(sigma.values)} values, "
                    f"sigma_1 has {len(sigma1.values)}, sigma_2 has "
                    f"{len(sigma2.values)}."
                ),
            )
        sum_residuals = {}
        for w in range(len(sigma.values)):
            diff = expand(
                sympify(sigma1.values[w])
                + sympify(sigma2.values[w])
                - sympify(sigma.values[w])
            )
            if result.modulus is not None and diff.is_integer:
                diff = sympify(diff) % result.modulus
            if sympify(diff) != 0:
                sum_residuals[w] = diff
        if sum_residuals:
            return BasisAwareMatchgateRankVerificationResult(
                equivalent=False,
                reason_code=VERIFY_RANK_2_SUM_MISMATCH,
                reason_text=(
                    f"rank=2 sum check failed: sigma_1 + sigma_2 - sigma "
                    f"is nonzero at {len(sum_residuals)} index(es)."
                ),
                residuals=sum_residuals,
            )

        # (ii) Matchgate-on-common-basis check for each component.
        ok1, res1 = _sigma_matchgate_on_basis(
            sigma1, u_val, v_val, parity1, modulus=result.modulus,
        )
        if not ok1:
            return BasisAwareMatchgateRankVerificationResult(
                equivalent=False,
                reason_code=VERIFY_RANK_2_COMPONENT_NOT_MATCHGATE,
                reason_text=(
                    f"sigma_1 is NOT matchgate-realisable on (u={u_val}, "
                    f"v={v_val}) under {parity1}-parity: "
                    f"{len(res1)} equation(s) do not vanish."
                ),
                residuals={"sigma_1_parity_residuals": res1},
            )
        ok2, res2 = _sigma_matchgate_on_basis(
            sigma2, u_val, v_val, parity2, modulus=result.modulus,
        )
        if not ok2:
            return BasisAwareMatchgateRankVerificationResult(
                equivalent=False,
                reason_code=VERIFY_RANK_2_COMPONENT_NOT_MATCHGATE,
                reason_text=(
                    f"sigma_2 is NOT matchgate-realisable on (u={u_val}, "
                    f"v={v_val}) under {parity2}-parity: "
                    f"{len(res2)} equation(s) do not vanish."
                ),
                residuals={"sigma_2_parity_residuals": res2},
            )

        return BasisAwareMatchgateRankVerificationResult(
            equivalent=True,
            reason_code=VERIFY_OK,
            reason_text=(
                f"rank=2 verified: sigma = sigma_1 + sigma_2 and each "
                f"component matchgate-realisable on common basis "
                f"(u={u_val}, v={v_val})."
            ),
        )

    if result.status == "rank_gt_1_decided":
        return BasisAwareMatchgateRankVerificationResult(
            equivalent=True,
            reason_code=VERIFY_UNDECIDED,
            reason_text=(
                "result status is rank_gt_1_decided (caller asked for "
                "max_rank=1 and chose not to construct the r=2 decomposition); "
                "verifier skips with no equivalence claim. "
                "Re-run with max_rank=2 to construct and verify the "
                "rank-2 decomposition."
            ),
        )

    # Unknown status -- defensive fallback.
    return BasisAwareMatchgateRankVerificationResult(
        equivalent=False,
        reason_code=VERIFY_MISSING_DATA,
        reason_text=f"unknown result status {result.status!r}",
    )


# ---------------------------------------------------------------------------
# v0.4 (alpha') -- configuration-level basis-aware matchgate rank
# ---------------------------------------------------------------------------
#
# For a collection of symmetric signatures F = {sigma_1, ..., sigma_k}, the
# configuration-level basis-aware matchgate rank is the minimum r such that
# there exists a COMMON basis beta in M on which each sigma_i has a rank-r
# matchgate decomposition. Equivalently, r = max_i (rank of sigma_i on beta)
# over all candidate common bases.
#
# **Structural theorem (configuration parity-split rank-2 decomposition).**
# For ANY symmetric configuration F, the configuration-level basis-aware
# matchgate rank is in {0, 1, 2}:
#   - 0 iff every sigma_i is zero;
#   - 1 iff F is SRP-feasible (Cai-Lu 2011: there exists a common basis on
#     which every sigma_i is individually matchgate);
#   - 2 in all remaining cases.
#
# The proof is the same parity-split argument as the single-signature case,
# applied UNIFORMLY across all signatures on the common basis. Pick any
# beta = (u, v) with u != v. For each sigma_i:
#   - If sigma_i is zero, its rank on beta is 0.
#   - Else if sigma_i's pullback under beta has all odd-indexed tau values
#     zero (even-parity branch) or all even-indexed zero (odd-parity branch),
#     sigma_i has rank 1 on beta.
#   - Else, apply the parity-split: tau = tau_even + tau_odd, and each
#     summand has parity-zero structure on beta, so each is matchgate on
#     beta by Cai-Lu Theorem 2.5. sigma_i = sigma_i^(1) + sigma_i^(2)
#     with both components matchgate on the COMMON beta.
# Hence each sigma_i has rank in {0, 1, 2} on beta. Configuration rank =
# max over i.
#
# This extends the single-signature observation (insight_basis_aware_rank_
# leq_2): not only does each single signature have rank <= 2, but the SHARED-
# BASIS variant for configurations also has rank <= 2, with the SAME basis
# witnessing the rank-2 decomposition for every signature.
#
# Caveat. The above is FOR SYMMETRIC SIGNATURES. For non-symmetric (Bravyi-
# style general fermionic states), configuration-level rank can be unbounded.
# The symmetric restriction is what makes <= 2 work.


@dataclass
class ConfigurationBasisAwareMatchgateRankResult:
    """Configuration-level basis-aware matchgate rank.

    For a collection of symmetric signatures, holds the configuration rank
    and the per-signature decomposition on a single shared basis. The
    structural theorem guarantees rank in {0, 1, 2} for symmetric inputs.

    Attributes:
        rank: max over signatures of the per-signature rank on the common
            basis. None for "rank_gt_1_decided" with max_rank=1.
        common_basis: dict {"u": ..., "v": ...} of the shared basis. Set
            when rank in {1, 2}.
        per_signature_results: list of BasisAwareMatchgateRankResult, one
            per input signature, all sharing the same witness_basis (=
            common_basis). Each per-signature result has its own rank in
            {0, 1, 2}; configuration rank = max.
        modulus: optional finite-field modulus.
        status: one of
            "rank_0"                -- every input is the zero signature
            "rank_1"                -- SRP-feasible (Cai-Lu 2011 shared
                                       basis witness); every sigma_i is
                                       matchgate on the shared basis
            "rank_2"                -- SRP-infeasible (or at least one
                                       sigma_i is rank-2 on the common
                                       basis); parity-split decomposition
                                       on common basis succeeds
            "rank_gt_1_decided"     -- max_rank=1 was requested and SRP
                                       failed; rank > 1 confirmed
        notes: free-form explanation.
    """

    rank: Optional[int]
    common_basis: Optional[dict] = None
    per_signature_results: list = field(default_factory=list)
    modulus: Optional[int] = None
    status: str = "rank_1"
    notes: str = ""

    def __repr__(self) -> str:
        n_sigs = len(self.per_signature_results)
        if self.status == "rank_0":
            return (
                f"ConfigurationBasisAwareMatchgateRankResult(rank=0, "
                f"{n_sigs} sigs all zero)"
            )
        if self.status == "rank_gt_1_decided":
            return (
                f"ConfigurationBasisAwareMatchgateRankResult(rank>1, "
                f"{n_sigs} sigs, decided)"
            )
        return (
            f"ConfigurationBasisAwareMatchgateRankResult(rank={self.rank}, "
            f"common_basis={self.common_basis}, {n_sigs} sigs, "
            f"per_ranks={[r.rank for r in self.per_signature_results]}, "
            f"modulus={self.modulus!r})"
        )


def _signature_is_zero(sigma: Signature) -> bool:
    return all(sympify(v) == S.Zero for v in sigma.values)


def _per_signature_result_on_common_basis(
    sigma: Signature,
    u_val,
    v_val,
    standard_basis_rank,
    modulus: Optional[int],
) -> BasisAwareMatchgateRankResult:
    """Build a BasisAwareMatchgateRankResult for `sigma` *constrained* to the
    common basis (u_val, v_val).

    Returns rank=0 if sigma is zero; rank=1 with the appropriate parity
    branch if sigma is matchgate on (u_val, v_val); rank=2 via parity-split
    otherwise. The witness_basis is always (u_val, v_val) so configuration-
    level common-basis claims can be checked uniformly.
    """
    if _signature_is_zero(sigma):
        return BasisAwareMatchgateRankResult(
            rank=0,
            standard_basis_rank=0,
            modulus=modulus,
            status="zero",
        )

    # Check if sigma is individually matchgate on the SPECIFIED (u, v) on
    # either parity branch. This is local to this basis -- not the same as
    # the general "matchgate on SOME basis" question (which is
    # basis_aware_matchgate_rank's r=1 path via srp_solve).
    ok_even, _ = _sigma_matchgate_on_basis(
        sigma, u_val, v_val, "even", modulus=modulus,
    )
    if ok_even:
        return BasisAwareMatchgateRankResult(
            rank=1,
            witness_basis={"u": u_val, "v": v_val},
            branch="even",
            standard_basis_rank=standard_basis_rank,
            modulus=modulus,
            status="rank_1",
            notes=(
                f"sigma is matchgate-realisable on the common basis "
                f"(u={u_val}, v={v_val}) on the even-parity branch."
            ),
        )
    ok_odd, _ = _sigma_matchgate_on_basis(
        sigma, u_val, v_val, "odd", modulus=modulus,
    )
    if ok_odd:
        return BasisAwareMatchgateRankResult(
            rank=1,
            witness_basis={"u": u_val, "v": v_val},
            branch="odd",
            standard_basis_rank=standard_basis_rank,
            modulus=modulus,
            status="rank_1",
            notes=(
                f"sigma is matchgate-realisable on the common basis "
                f"(u={u_val}, v={v_val}) on the odd-parity branch."
            ),
        )

    # rank-2 via parity-split on the common basis.
    sv = realizability_subvariety(sigma)
    tau_concrete = [
        expand(sympify(t).subs({U_sym: u_val, V_sym: v_val})) for t in sv.tau
    ]
    if modulus is not None:
        tau_concrete = [
            sympify(t) % modulus if sympify(t).is_integer else sympify(t)
            for t in tau_concrete
        ]
    tau_even = [t if k % 2 == 0 else S.Zero for k, t in enumerate(tau_concrete)]
    tau_odd = [t if k % 2 == 1 else S.Zero for k, t in enumerate(tau_concrete)]
    sigma1_vals = inverse_pullback_tau(tau_even, u_val, v_val)
    sigma2_vals = inverse_pullback_tau(tau_odd, u_val, v_val)
    name = sigma.name or "sigma"
    sigma1 = Signature(values=sigma1_vals, name=f"{name}_rank2_even")
    sigma2 = Signature(values=sigma2_vals, name=f"{name}_rank2_odd")
    return BasisAwareMatchgateRankResult(
        rank=2,
        witness_basis={"u": u_val, "v": v_val},
        branch=None,
        decomposition_components=[(sigma1, "even"), (sigma2, "odd")],
        standard_basis_rank=standard_basis_rank,
        modulus=modulus,
        status="rank_2",
        notes=(
            f"parity-split decomposition on common basis "
            f"(u={u_val}, v={v_val})."
        ),
    )


def configuration_basis_aware_matchgate_rank(
    signatures,
    max_rank: int = 1,
    modulus: Optional[int] = None,
) -> ConfigurationBasisAwareMatchgateRankResult:
    """Compute the configuration-level basis-aware matchgate rank.

    For a collection of symmetric signatures, finds the minimum r such
    that there exists a COMMON basis in M on which each signature has a
    rank-r matchgate decomposition. Returns the per-signature
    decompositions, all sharing the same common basis.

    **Structural theorem.** For symmetric configurations, rank is always
    in {0, 1, 2} -- the parity-split construction gives a rank-2
    decomposition on any common basis for the SRP-infeasible case.

    Args:
        signatures: iterable of Signature objects (all should have the
            same arity for the SRP question to be well-posed; mixed
            arities are accepted and analysed per-signature).
        max_rank: 1 (only r=1 / SRP-feasibility check) or >= 2 (run the
            r=2 parity-split construction when SRP fails). Default 1.
        modulus: optional finite-field modulus p.

    Returns:
        ConfigurationBasisAwareMatchgateRankResult with the verdict +
        per-signature decompositions sharing a common basis.

    Raises:
        TypeError if any input is not a Signature.
        ValueError if max_rank not in [1, 3] or signatures is empty.
    """
    signatures = list(signatures)
    if not signatures:
        raise ValueError("configuration must contain at least one signature")
    for sig in signatures:
        if not isinstance(sig, Signature):
            raise TypeError(
                f"all inputs must be Signature; got {type(sig).__name__}"
            )
    if max_rank < 1 or max_rank > 3:
        raise ValueError(
            f"max_rank must be in [1, 3]; got {max_rank}"
        )

    # All-zero short-circuit: rank = 0.
    if all(_signature_is_zero(sig) for sig in signatures):
        per_results = [
            BasisAwareMatchgateRankResult(rank=0, standard_basis_rank=0, status="zero")
            for _ in signatures
        ]
        return ConfigurationBasisAwareMatchgateRankResult(
            rank=0,
            per_signature_results=per_results,
            modulus=modulus,
            status="rank_0",
            notes="every signature in the configuration is the zero signature.",
        )

    # Standard-basis ranks for diagnostic context.
    sb_ranks = [matchgate_rank(sig).rank for sig in signatures]

    # r = 1: SRP via Cai-Lu solver.
    from .srp_solver import srp_solve
    srp_result = srp_solve(signatures, modulus=modulus)

    if srp_result.feasible:
        # Found shared basis. Build per-signature rank-1 results.
        witness = srp_result.witness or {}
        u_val = witness.get(U_sym)
        v_val = witness.get(V_sym)
        bc = (
            srp_result.intersection.branch_combination
            if srp_result.intersection is not None
            else (None,) * len(signatures)
        )
        per_results = []
        for sig, branch, sb_rank in zip(signatures, bc, sb_ranks):
            if _signature_is_zero(sig):
                per_results.append(
                    BasisAwareMatchgateRankResult(
                        rank=0, standard_basis_rank=0,
                        modulus=modulus, status="zero",
                    )
                )
            else:
                per_results.append(
                    BasisAwareMatchgateRankResult(
                        rank=1,
                        witness_basis={"u": u_val, "v": v_val},
                        branch=branch,
                        standard_basis_rank=sb_rank,
                        modulus=modulus,
                        status="rank_1",
                        notes=(
                            f"shared SRP witness: (u={u_val}, v={v_val}) on "
                            f"{branch}-parity branch."
                        ),
                    )
                )
        return ConfigurationBasisAwareMatchgateRankResult(
            rank=1,
            common_basis={"u": u_val, "v": v_val},
            per_signature_results=per_results,
            modulus=modulus,
            status="rank_1",
            notes=(
                f"SRP-feasible: all signatures are individually matchgate "
                f"on the shared basis (u={u_val}, v={v_val}). "
                f"{srp_result.notes or ''}"
            ),
        )

    # SRP infeasible. If max_rank == 1, stop.
    if max_rank == 1:
        return ConfigurationBasisAwareMatchgateRankResult(
            rank=None,
            per_signature_results=[
                BasisAwareMatchgateRankResult(
                    rank=None,
                    standard_basis_rank=sb,
                    modulus=modulus,
                    status="rank_gt_1_decided",
                ) for sb in sb_ranks
            ],
            modulus=modulus,
            status="rank_gt_1_decided",
            notes=(
                f"SRP-infeasible {'over F_' + str(modulus) if modulus else 'over Q-bar'}; "
                f"max_rank=1 so configuration-rank-2 parity-split skipped. "
                f"srp_solve note: {srp_result.notes!r}"
            ),
        )

    # max_rank >= 2: apply parity-split on common basis (1, -1) for each sigma.
    if modulus == 2:
        u_val, v_val = 0, 1
    else:
        u_val, v_val = 1, -1

    per_results = [
        _per_signature_result_on_common_basis(
            sig, u_val, v_val, sb, modulus=modulus,
        )
        for sig, sb in zip(signatures, sb_ranks)
    ]
    config_rank = max(
        (r.rank for r in per_results if r.rank is not None), default=0,
    )

    return ConfigurationBasisAwareMatchgateRankResult(
        rank=config_rank,
        common_basis={"u": u_val, "v": v_val},
        per_signature_results=per_results,
        modulus=modulus,
        status=f"rank_{config_rank}" if config_rank > 0 else "rank_0",
        notes=(
            f"parity-split decomposition on common basis "
            f"(u={u_val}, v={v_val}); per-signature ranks: "
            f"{[r.rank for r in per_results]}."
        ),
    )


# ---------------------------------------------------------------------------
# v0.4 (alpha') -- verifier for configuration-level rank decomposition
# ---------------------------------------------------------------------------


VERIFY_CONFIG_OK = "verified_ok"
VERIFY_CONFIG_PER_SIGNATURE_FAILURE = "per_signature_failure"
VERIFY_CONFIG_BASIS_MISMATCH = "basis_mismatch"
VERIFY_CONFIG_LENGTH_MISMATCH = "length_mismatch"
VERIFY_CONFIG_UNDECIDED = "undecided_skip"


@dataclass
class ConfigurationBasisAwareMatchgateRankVerificationResult:
    """Outcome of verifying a ConfigurationBasisAwareMatchgateRankResult.

    Attributes:
        equivalent: True iff the configuration-level decomposition is
            valid: lengths match, all per-signature results share the
            common basis, and each per-signature decomposition itself
            verifies.
        reason_code: stable VERIFY_CONFIG_* constant.
        reason_text: human-readable explanation.
        per_signature_verifications: list of per-signature verification
            results (one per input).
        failed_signature_index: index of the first signature whose
            per-signature verification failed, if any.
    """

    equivalent: bool
    reason_code: str
    reason_text: str
    per_signature_verifications: list = field(default_factory=list)
    failed_signature_index: Optional[int] = None


def verify_configuration_basis_aware_matchgate_rank_decomposition(
    signatures,
    result: ConfigurationBasisAwareMatchgateRankResult,
) -> ConfigurationBasisAwareMatchgateRankVerificationResult:
    """Verify a configuration-level rank decomposition.

    Checks:
      1. Lengths match between input signatures and per_signature_results.
      2. Every per-signature result claiming rank in {1, 2} has its
         witness_basis equal to the configuration's common_basis (the
         "shared basis" constraint).
      3. Each per-signature decomposition itself verifies via the
         single-signature verifier.
      4. status=rank_gt_1_decided -> skip with UNDECIDED.

    Returns:
        ConfigurationBasisAwareMatchgateRankVerificationResult.
    """
    signatures = list(signatures)
    if not isinstance(result, ConfigurationBasisAwareMatchgateRankResult):
        raise TypeError(
            f"expected ConfigurationBasisAwareMatchgateRankResult, got "
            f"{type(result).__name__}"
        )

    if result.status == "rank_gt_1_decided":
        return ConfigurationBasisAwareMatchgateRankVerificationResult(
            equivalent=True,
            reason_code=VERIFY_CONFIG_UNDECIDED,
            reason_text=(
                "configuration status is rank_gt_1_decided (caller asked "
                "for max_rank=1 and chose not to construct r=2); verifier "
                "skips with no equivalence claim. Re-run with max_rank=2 "
                "to construct and verify the configuration-rank-2 "
                "decomposition."
            ),
        )

    if len(signatures) != len(result.per_signature_results):
        return ConfigurationBasisAwareMatchgateRankVerificationResult(
            equivalent=False,
            reason_code=VERIFY_CONFIG_LENGTH_MISMATCH,
            reason_text=(
                f"length mismatch: {len(signatures)} signatures vs "
                f"{len(result.per_signature_results)} per_signature_results."
            ),
        )

    per_verifications = []
    common_basis = result.common_basis
    for i, (sig, per_res) in enumerate(
        zip(signatures, result.per_signature_results)
    ):
        # Shared-basis constraint: every rank>=1 per_result must use
        # the common_basis as its witness_basis.
        if per_res.rank is not None and per_res.rank >= 1:
            if per_res.witness_basis != common_basis:
                return ConfigurationBasisAwareMatchgateRankVerificationResult(
                    equivalent=False,
                    reason_code=VERIFY_CONFIG_BASIS_MISMATCH,
                    reason_text=(
                        f"sigma_{i}'s per_signature_result claims rank>=1 "
                        f"with witness_basis={per_res.witness_basis} but "
                        f"the configuration claims common_basis="
                        f"{common_basis}. Configuration-level decomposition "
                        f"requires every signature to share the same basis."
                    ),
                    per_signature_verifications=per_verifications,
                    failed_signature_index=i,
                )
        v_i = verify_basis_aware_matchgate_rank_decomposition(sig, per_res)
        per_verifications.append(v_i)
        if not v_i.equivalent:
            return ConfigurationBasisAwareMatchgateRankVerificationResult(
                equivalent=False,
                reason_code=VERIFY_CONFIG_PER_SIGNATURE_FAILURE,
                reason_text=(
                    f"sigma_{i}'s per-signature decomposition is invalid: "
                    f"{v_i.reason_text}"
                ),
                per_signature_verifications=per_verifications,
                failed_signature_index=i,
            )

    return ConfigurationBasisAwareMatchgateRankVerificationResult(
        equivalent=True,
        reason_code=VERIFY_CONFIG_OK,
        reason_text=(
            f"configuration rank={result.rank} verified on common basis "
            f"{common_basis}; all {len(signatures)} per-signature "
            f"decompositions check out."
        ),
        per_signature_verifications=per_verifications,
    )