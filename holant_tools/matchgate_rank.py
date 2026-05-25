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
from dataclasses import dataclass
from typing import List, Optional, Sequence, Tuple

from sympy import Matrix, sympify, S

from .signatures import Signature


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
