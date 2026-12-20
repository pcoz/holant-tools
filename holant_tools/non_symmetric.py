"""Non-symmetric matchgate signatures and their realisability subvarieties.

v0.3-beta prototype (genuine subvariety-intersection extension of v0.2).

A non-symmetric arity-n matchgate signature has 2^n free values (one per
bit string), not n+1 (one per Hamming weight). Symmetric signatures are a
special case (where sigma_b depends only on |b|).

For arities 2 and 3, realisability reduces to a parity condition on the
standard-basis pullback (Valiant 2008 Propositions 6.1, 6.2). For arity >= 4,
the matchgate identities (Grassmann-Plucker) impose additional constraints
beyond parity; that case is deferred to a follow-on.

This module:
  - NonSymmetricSignature dataclass.
  - pullback_tau_non_symmetric: compute tau = beta^{otimes n}-pullback symbolically
    in the chart beta = [[1, u], [1, v]].
  - realizability_subvariety_non_symmetric: build B(sigma) as a Subvariety
    object compatible with intersect_subvarieties.

See BOUNDED_GENUS.md sibling NON_SYMMETRIC.md for the design + scope statement.
"""

from __future__ import annotations
import math
from dataclasses import dataclass, field
from itertools import combinations, product
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from sympy import Matrix, Symbol, symbols, expand, sympify

from ._exact import to_exact
from sympy.polys.polytools import Poly

from .signatures import Signature, SignatureKind
from .realizability import Subvariety, U, V


BitString = Tuple[int, ...]


@dataclass
class NonSymmetricSignature:
    """A non-symmetric matchgate signature of arity n.

    Stored as a dict mapping bit strings of length n to field values. The
    bit string (b_1, ..., b_n) is the input to the matchgate wires; the
    value is the signature entry.

    For arity 2, the four bit strings are (0,0), (0,1), (1,0), (1,1).
    """

    values: Dict[BitString, object]
    arity: int
    kind: SignatureKind = "recognizer"
    name: str = ""

    def __post_init__(self):
        for b, val in self.values.items():
            if len(b) != self.arity:
                raise ValueError(
                    f"signature value has bit string of length {len(b)}, "
                    f"expected {self.arity}"
                )
        # Fill in missing entries as 0.
        for mask in range(1 << self.arity):
            b = tuple((mask >> i) & 1 for i in range(self.arity))
            if b not in self.values:
                self.values[b] = sympify(0)
            else:
                self.values[b] = to_exact(self.values[b], stacklevel=5)

    def is_zero(self) -> bool:
        return all(v == 0 for v in self.values.values())

    def is_symmetric(self) -> bool:
        """True iff sigma_b depends only on |b| (Hamming weight)."""
        by_weight: Dict[int, object] = {}
        for b, val in self.values.items():
            w = sum(b)
            if w in by_weight:
                if sympify(by_weight[w] - val) != 0:
                    return False
            else:
                by_weight[w] = val
        return True

    def __repr__(self) -> str:
        nm = f", name={self.name!r}" if self.name else ""
        entries = ", ".join(
            f"{''.join(str(x) for x in b)}={v}"
            for b, v in sorted(self.values.items())
            if v != 0
        )
        sym = " [symmetric]" if self.is_symmetric() else ""
        return f"NonSymmetricSignature(arity {self.arity}, {{{entries}}}{nm}, {self.kind}{sym})"


# ---------------------------------------------------------------------------
# Pullback via beta^{otimes n}
# ---------------------------------------------------------------------------


def _wire_variables(n: int):
    """Return per-wire variables (s_i, t_i)_{i=0..n-1}."""
    s = symbols(" ".join(f"_s{i}" for i in range(n)))
    t = symbols(" ".join(f"_t{i}" for i in range(n)))
    if n == 1:
        s, t = (s,), (t,)
    return s, t


def pullback_tau_non_symmetric(
    sig: NonSymmetricSignature, chart: str = "primary",
) -> Dict[BitString, object]:
    """Compute the standard-basis pullback tau of sigma under the basis β.

    Two charts of M (v0.3.0a1 multi-chart):

    - **chart="primary"** (v0.1+ default):
        β = [[1, u], [1, v]], each wire transforms as s_i → s_i + t_i,
        t_i → u·s_i + v·t_i.
    - **chart="secondary"** (v0.3.0a1):
        β = [[u, 1], [v, 1]], each wire transforms as s_i → u·s_i + v·t_i,
        t_i → s_i + t_i. Covers bases that primary misses (e.g., bases
        with a zero in the first column).

    Args:
        sig: a non-symmetric matchgate signature.
        chart: "primary" or "secondary".

    Returns:
        Dict mapping bit strings to sympy expressions in U, V. The (U, V)
        interpretation is chart-dependent; callers must track the chart.
    """
    n = sig.arity
    if n == 0:
        return {(): sig.values[()]} if () in sig.values else {(): sympify(0)}

    s, t = _wire_variables(n)
    # Place-holder variables for the substitution.
    s_new, t_new = _wire_variables(n)
    s_new = tuple(Symbol(f"_S{i}") for i in range(n))
    t_new = tuple(Symbol(f"_T{i}") for i in range(n))

    # Build P_sigma(s_0, t_0, ..., s_{n-1}, t_{n-1}).
    P_sigma = sympify(0)
    for b, val in sig.values.items():
        if val == 0:
            continue
        monomial = sympify(1)
        for i, bi in enumerate(b):
            monomial *= t[i] if bi == 1 else s[i]
        P_sigma += val * monomial

    # Substitute according to chart.
    pairs = []
    if chart == "primary":
        # β = [[1, u], [1, v]]: column 1 = (1, 1), column 2 = (u, v).
        for i in range(n):
            pairs.append((s[i], s_new[i] + t_new[i]))
            pairs.append((t[i], U * s_new[i] + V * t_new[i]))
    elif chart == "secondary":
        # β = [[u, 1], [v, 1]]: column 1 = (u, v), column 2 = (1, 1).
        for i in range(n):
            pairs.append((s[i], U * s_new[i] + V * t_new[i]))
            pairs.append((t[i], s_new[i] + t_new[i]))
    else:
        raise ValueError(f"unknown chart {chart!r}; expected 'primary' or 'secondary'")
    P_tau = expand(P_sigma.subs(pairs, simultaneous=True))
    # Rename the new variables back to s_i, t_i for consistency.
    rename = {}
    for i in range(n):
        rename[s_new[i]] = s[i]
        rename[t_new[i]] = t[i]
    P_tau = P_tau.subs(rename)

    # Extract tau coefficients via Poly.
    variables = list(s) + list(t)
    poly = Poly(P_tau, *variables)
    tau: Dict[BitString, object] = {}
    for mask in range(1 << n):
        b = tuple((mask >> i) & 1 for i in range(n))
        monomial = sympify(1)
        for i, bi in enumerate(b):
            monomial *= t[i] if bi == 1 else s[i]
        coef = poly.coeff_monomial(monomial)
        tau[b] = expand(sympify(coef))
    return tau


# ---------------------------------------------------------------------------
# Realisability subvariety
# ---------------------------------------------------------------------------


def matchgate_identity_arity_4_even(tau: Dict[BitString, object]):
    """Even-parity arity-4 matchgate identity (Grassmann-Pluecker on Pfaffians).

    Returns the polynomial

        tau_0000 * tau_1111 - tau_1100 * tau_0011 + tau_1010 * tau_0101 - tau_1001 * tau_0110

    which must vanish for a parity-respecting arity-4 signature to be matchgate-
    realisable beyond the parity condition alone.

    The four pairs in the identity correspond to the three ways of partitioning
    {1, 2, 3, 4} into two pairs (giving Pfaffian products) plus the
    Pfaffian-of-full-matrix term:

        Pf({1,2,3,4}) * Pf(emptyset)  - Pf({1,2}) * Pf({3,4}) + Pf({1,3}) * Pf({2,4}) - Pf({1,4}) * Pf({2,3})

    The bit-string convention identifies subset S with the bit string with 1s
    at positions in S; tau_S = Pf on (complement of S) or (S itself) depending
    on convention -- the identity has the same form either way.
    """
    needed = [(0,0,0,0), (1,1,1,1), (1,1,0,0), (0,0,1,1), (1,0,1,0), (0,1,0,1), (1,0,0,1), (0,1,1,0)]
    for b in needed:
        if b not in tau:
            raise KeyError(f"tau is missing entry {b}; arity-4 even matchgate identity requires all 8 even-weight entries")
    return (
        tau[(0,0,0,0)] * tau[(1,1,1,1)]
        - tau[(1,1,0,0)] * tau[(0,0,1,1)]
        + tau[(1,0,1,0)] * tau[(0,1,0,1)]
        - tau[(1,0,0,1)] * tau[(0,1,1,0)]
    )


def matchgate_identity_arity_4_odd(tau: Dict[BitString, object]):
    """Odd-parity arity-4 matchgate identity (augmented-Pfaffian Grassmann-Pluecker).

    Returns the polynomial

        tau_1000 * tau_0111 - tau_0100 * tau_1011 + tau_0010 * tau_1101 - tau_0001 * tau_1110

    which must vanish for an odd-parity arity-4 signature to be matchgate-realisable.

    Derivation: Pfaffians of submatrices of a (2n+1)x(2n+1) skew Kasteleyn matrix
    on odd-cardinality subsets of {1,2,3,4} vanish, so the framework cannot directly
    represent odd-parity tau values as Pfaffians. The standard fix is to augment
    the index set with a virtual vertex omega: each odd-parity tau_b corresponds to
    the Pfaffian on the *complement* of b in {1,2,3,4,omega}, including omega, so
    the submatrix has even cardinality.

    The augmentation is a proof technique: the 4-pair identity above is derived by
    Grassmann-Pluecker on the augmented 5x5 skew matrix, and the omega-related
    entries cancel pairwise in the final relation. Verified by direct symbolic
    computation (see tests).

    Pair structure: each weight-1 b paired with its bit-flip complement (weight 3).
    """
    needed = [(1,0,0,0), (0,1,1,1), (0,1,0,0), (1,0,1,1), (0,0,1,0), (1,1,0,1), (0,0,0,1), (1,1,1,0)]
    for b in needed:
        if b not in tau:
            raise KeyError(f"tau is missing entry {b}; arity-4 odd matchgate identity requires all 8 odd-weight entries")
    return (
        tau[(1,0,0,0)] * tau[(0,1,1,1)]
        - tau[(0,1,0,0)] * tau[(1,0,1,1)]
        + tau[(0,0,1,0)] * tau[(1,1,0,1)]
        - tau[(0,0,0,1)] * tau[(1,1,1,0)]
    )


def matchgate_identities_arity_n_even(
    tau: Dict[BitString, object], arity: int,
) -> List[object]:
    """Enumerate all 4-term Plücker matchgate identities for even-parity arity n.

    For each 4-subset {a, b, c, d} of positions and each even-cardinality
    subset S of the remaining positions, the Plücker / Grassmann-Plücker
    identity is

        τ(S) · τ(S ∪ {a,b,c,d}) - τ(S ∪ {a,b}) · τ(S ∪ {c,d})
            + τ(S ∪ {a,c}) · τ(S ∪ {b,d}) - τ(S ∪ {a,d}) · τ(S ∪ {b,c}) = 0.

    Here τ(T) denotes the τ-entry indexed by the bit string with 1s at
    positions in T. All eight entries have the same parity (= |S| mod 2),
    so the identity stays within one parity branch.

    For arity 4, this gives one identity: abcd = {0,1,2,3}, S = ∅.
    Reproduces `matchgate_identity_arity_4_even` exactly.

    For arity 5 even-parity, this gives 5 identities (one per choice of
    4-subset from 5 positions, with S = ∅ — the remaining single position
    has odd cardinality 1, so no nonempty S works).

    For arity 6 even-parity, this gives 30 identities (15 four-subsets
    × 2 choices of S: empty, or the two-remaining-positions set).

    For arity n, the count is `C(n,4) × |{ even-cardinality subsets of (n-4) positions }|`
    = `C(n,4) × 2^{n-5}` for n ≥ 5.

    By Plücker's classical result (the quadratic Plücker relations cut out
    the Grassmannian), this enumeration is **complete** for cutting out
    the even-parity matchgate variety inside the affine space of signatures.

    Args:
        tau: dict of 2^n entries indexed by length-n bit strings.
        arity: signature arity n.

    Returns:
        List of expanded sympy polynomials, each = 0 on a matchgate-realisable
        even-parity signature.
    """
    from itertools import combinations
    n = arity
    if n < 4:
        return []  # below arity 4, parity-only suffices

    identities: List[object] = []
    positions = tuple(range(n))

    for abcd in combinations(positions, 4):
        a, b, c, d = abcd
        remaining = tuple(p for p in positions if p not in abcd)
        # Enumerate subsets S of `remaining` of even cardinality.
        for s_size in range(0, len(remaining) + 1, 2):
            for s_set in combinations(remaining, s_size):
                # Build the 8 bit-string entries.
                def make_bits(extras=()):
                    bits = [0] * n
                    for p in s_set:
                        bits[p] = 1
                    for p in extras:
                        bits[p] = 1
                    return tuple(bits)

                bs_S       = make_bits([])
                bs_Sabcd   = make_bits([a, b, c, d])
                bs_Sab     = make_bits([a, b])
                bs_Scd     = make_bits([c, d])
                bs_Sac     = make_bits([a, c])
                bs_Sbd     = make_bits([b, d])
                bs_Sad     = make_bits([a, d])
                bs_Sbc     = make_bits([b, c])

                identity = (
                    tau[bs_S] * tau[bs_Sabcd]
                    - tau[bs_Sab] * tau[bs_Scd]
                    + tau[bs_Sac] * tau[bs_Sbd]
                    - tau[bs_Sad] * tau[bs_Sbc]
                )
                identities.append(expand(identity))
    return identities


def matchgate_identity_augmented_weight_1_arity_n_odd(
    tau: Dict[BitString, object], arity: int,
) -> object:
    """Augmented-Pfaffian weight-1-paired-with-complement identity (v0.3.0a2).

    For arity n with both weight 1 and weight n−1 being odd (i.e., n
    **even**), the augmented-Pfaffian framework gives the n-term identity

        Σ_{i=0}^{n-1} (-1)^i  τ(e_i)  ·  τ(1^n XOR e_i)  =  0

    where e_i is the i-th unit bit string (1 at position i, 0 elsewhere)
    and `1^n XOR e_i` is its complement within {0,1,...,n-1} (all 1s
    except at position i). Both factors have odd Hamming weight (= 1 and
    n−1), so the identity is a genuine constraint on the strict
    odd-parity branch.

    **Same-parity-pair condition (v0.4.0a8 correction).** The identity is
    only *meaningful* when both factors lie in the same parity branch.
    For weight-1 paired with weight-(n−1), both factors are odd ⇔ n is
    even. **At odd n, the formula reduces to 0 = 0** on the strict odd-
    parity branch (where all even-weight τ entries are zero) — this is
    not "tightening" the realisability check, it's *vacuous*. The
    v0.3.0a2 docstring claim that this gave a new identity at arity ≥ 5
    was incorrect for odd arities; v0.4.0a8 corrects the statement.

    Meaningful arities: 4 (the original case), 6, 8, 10, ... (all even
    arities). At odd n, the function still returns the formal expression
    Σ_i (-1)^i τ(e_i) τ(bar e_i) — useful as a symbolic identity on the
    ambient space — but it should not be added to the strict odd-parity
    branch's defining equations.

    **Derivation.** This comes from a Plücker identity on the augmented
    (n+1) × (n+1) Kasteleyn matrix M_ω with a virtual ω vertex (Valiant
    2008, Cai-Lu 2011 §4 augmented-Pfaffian framework). Each odd-parity
    τ(b) is identified with the Pfaffian of M_ω restricted to the
    complement of b in {0,1,...,n-1,ω}.

    **For n=4**: reproduces `matchgate_identity_arity_4_odd` exactly.

    **For n=6, 8, ...**: yields a *new* n-term identity not in the
    standard 4-term Plücker enumeration of v0.3.0a0.

    **Honest scope.** Even at the meaningful even arities, this is *one*
    augmented identity per arity. Larger augmented-Pfaffian Plücker
    relations (involving higher-degree Pfaffian pairings, e.g., weight-3
    × weight-3 at arity 6 with a non-bit-flip-pair structure) exist and
    provide further constraints. Those are research-grade and not yet
    derived in clean implementable form. Treating this single identity
    as a complete check at arity ≥ 6 is still an over-approximation of
    the true matchgate realisability locus, though strictly tighter than
    the v0.3.0a0 standard enumeration alone.

    Args:
        tau: dict mapping length-n bit strings to symbolic / numeric values.
        arity: signature arity n.

    Returns:
        The expanded sympy expression Σ_i (-1)^i τ(e_i) · τ(complement(e_i)).
        Must vanish for a matchgate-realisable odd-parity arity-n signature.
    """
    n = arity
    if n < 2:
        return sympify(0)

    expr = sympify(0)
    for i in range(n):
        e_i = tuple(1 if j == i else 0 for j in range(n))
        c_i = tuple(1 - e_i[j] for j in range(n))
        sign = sympify((-1) ** i)
        expr = expr + sign * tau[e_i] * tau[c_i]
    return expand(expr)


def matchgate_identities_arity_n_odd(
    tau: Dict[BitString, object], arity: int,
) -> List[object]:
    """Enumerate all 4-term Plücker matchgate identities for odd-parity arity n.

    Same enumeration as the even case, but with **|S| odd**. The 8 bit-string
    entries all have odd cardinality (= |S| + 0, 2, or 4 of which 0 and 4 keep
    parity), so the identity stays within the odd-parity branch.

    For arity 4 odd-parity, `|remaining| = 0`, so no odd-size S exists from this
    enumeration. The arity-4 odd identity that DOES exist is derived via the
    augmented-Pfaffian framework (a virtual position ω with τ(ω) = 1 makes
    arity 4 effectively arity 5 even, and the resulting Plücker identity is
    not in this enumeration). See `matchgate_identity_arity_4_odd` for that
    case.

    For arity 5 odd-parity, this enumeration gives 5 identities (one per
    4-subset, with S = {the remaining 1 position}, |S| = 1 odd ✓).

    For arity 6 odd-parity, this gives 30 identities (15 four-subsets × 2
    one-element subsets of remaining 2 positions).

    Args:
        tau: dict of 2^n entries indexed by length-n bit strings.
        arity: signature arity n.

    Returns:
        List of expanded sympy polynomials, each = 0 on a matchgate-realisable
        odd-parity signature.
    """
    from itertools import combinations
    n = arity
    if n < 4:
        return []

    identities: List[object] = []
    positions = tuple(range(n))

    for abcd in combinations(positions, 4):
        a, b, c, d = abcd
        remaining = tuple(p for p in positions if p not in abcd)
        # Enumerate subsets S of `remaining` of odd cardinality.
        for s_size in range(1, len(remaining) + 1, 2):
            for s_set in combinations(remaining, s_size):
                def make_bits(extras=()):
                    bits = [0] * n
                    for p in s_set:
                        bits[p] = 1
                    for p in extras:
                        bits[p] = 1
                    return tuple(bits)

                bs_S       = make_bits([])
                bs_Sabcd   = make_bits([a, b, c, d])
                bs_Sab     = make_bits([a, b])
                bs_Scd     = make_bits([c, d])
                bs_Sac     = make_bits([a, c])
                bs_Sbd     = make_bits([b, d])
                bs_Sad     = make_bits([a, d])
                bs_Sbc     = make_bits([b, c])

                identity = (
                    tau[bs_S] * tau[bs_Sabcd]
                    - tau[bs_Sab] * tau[bs_Scd]
                    + tau[bs_Sac] * tau[bs_Sbd]
                    - tau[bs_Sad] * tau[bs_Sbc]
                )
                identities.append(expand(identity))
    return identities


def matchgate_identities_arity_n_odd_augmented(
    tau: Dict[BitString, object], arity: int,
    *, max_m: Optional[int] = None,
) -> List[object]:
    r"""Augmented-Pfaffian Plücker enumeration at EVEN arity ≥ 6, odd-parity branch.

    Companion to :func:`matchgate_identities_arity_n_odd`, applying the
    Plücker quadratic identities on the AUGMENTED (n+1)-vertex Kasteleyn
    matrix M_ω rather than just on the underlying n-vertex matrix. Each
    odd-parity τ value at arity n is identified with a Pfaffian on M_ω
    via the convention

        τ(b) = Pf( complement(b) in {0..n-1} ∪ {ω} ).                     (1)

    Configuration analysis
    ----------------------
    For every Pfaffian in the Plücker identity

        Pf(S) Pf(S∪{a,b,c,d})
            - Pf(S∪{a,b}) Pf(S∪{c,d})
            + Pf(S∪{a,c}) Pf(S∪{b,d})
            - Pf(S∪{a,d}) Pf(S∪{b,c})  =  0

    to be expressible as a τ value via (1), every subset T = S ∪ X (with
    X ⊆ {a,b,c,d}) must include ω AND have even cardinality. The viable
    configurations are parameterised by

        m := |S \ {ω}|,

    so that |T| takes values m+1, m+3, m+5 (X ∈ {∅, pair, all 4}). For
    these to map to odd Hamming weights via (1), we need m to be ODD
    and m+5 ≤ n (so all three weights stay in {1, 3, 5, ..., n-1}).
    Together: m ∈ {1, 3, 5, ...} with n ≥ m + 5.

      m = 1 → S = {p, ω}, requires n ≥ 6. ``n × C(n-1, 4)`` identities.
              At arity 6: 30. At arity 8: 280. At arity 10: 1260.
      m = 3 → S = {p, q, r, ω}, requires n ≥ 8.
              ``C(n, 3) × C(n-3, 4)`` identities. At arity 8: 280.
              At arity 10: 4200.
      m = 5 → S = {five distinct positions, ω}, requires n ≥ 10.
              ``C(n, 5) × C(n-5, 4)`` identities. At arity 10:
              ``C(10, 5) × C(5, 4) = 252 × 5 = 1260``.
      m = 7 → requires n ≥ 12. ``C(n, 7) × C(n-7, 4)`` identities.
              At arity 12: ``C(12, 7) × C(5, 4) = 792 × 5 = 3960``.
      m = 9 → requires n ≥ 14.
      ...   (the enumeration extends to every odd m with m + 5 ≤ n).

    At ODD arity, every configuration is vacuous on the strict
    odd-parity branch (same-parity-pair condition: weight (n - 1 - m)
    has the wrong parity).

    Coverage (this release: all viable m)
    -------------------------------------
    The enumeration covers every odd m with m + 5 ≤ n. Per Cai-Lu
    2011 §4, the augmented Plücker enumeration across all such m
    together with the standard (non-augmented) Plücker enumeration
    on the underlying n-vertex matrix characterises the
    d-admissibility variety completely at even arity ≥ 6 odd-parity.

    Identity counts (sum over all viable m):
    - **Arity 6 (even):** 30 (m = 1 only).
    - **Arity 8 (even):** 560 (280 + 280; m ∈ {1, 3}).
    - **Arity 10 (even):** 6720 (1260 + 4200 + 1260; m ∈ {1, 3, 5}).
    - **Arity 12 (even):** ~152,460 (12 × C(11,4) + C(12,3)×C(9,4)
      + C(12,5)×C(7,4) + C(12,7)×C(5,4)).

    Note: at higher arities the identity count grows rapidly. The
    full enumeration is intended primarily for mathematical
    completeness in the diagnostic / hardness-candidate-screening
    path. Practical realisability checks at high arity should use
    the ``max_m`` cap argument to bound work to the smallest few m
    values; ``max_m=1`` reproduces the v0.6.0 release behaviour
    (only m=1), ``max_m=3`` reproduces v0.6.1 (m=1 ∪ m=3), and
    ``max_m=None`` (the default) enumerates every viable m.

    Symmetry note
    -------------
    Pairs (m, n-6-m) parameterise complementary subset
    configurations and may produce related identities (one is the
    Pfaffian-complement of the other under the augmented framework).
    No deduplication is applied; downstream callers can filter if
    redundancy matters.

    Derivation verification
    -----------------------
    The m = 1 case (v0.6.0), m = 3 case (v0.6.1), and m = 5 case
    (v0.7.0) were each verified symbolically on a generic skew
    matrix of appropriate size — the Plücker quadratic expression
    vanishes identically when evaluated on the symbolic Pfaffians.
    Numerical verification on signatures built from random skew
    matrices via the augmented Pfaffian framework also passes
    (vanishes to machine precision).

    The general m case follows from the same Pfaffian-Plücker
    quadratic; the configuration analysis (m must be odd, m + 5 ≤
    n) is necessary and sufficient for all 8 Pfaffians to map to τ
    values via the correspondence (1) at odd Hamming weight.

    Args:
        tau: dict of 2^n entries indexed by length-n bit strings.
        arity: signature arity n.
        max_m: optional cap on the largest m to enumerate
            (keyword-only). If ``None`` (default), enumerate every
            viable odd m with m + 5 ≤ n. If a positive odd integer,
            enumerate only m ∈ {1, 3, ..., max_m}.

    Returns:
        List of expanded sympy polynomials, each = 0 on a matchgate-
        realisable odd-parity arity-n signature. Empty list at odd
        arity or arity < 6 (the identities are vacuous there).
    """
    from itertools import combinations

    n = arity
    if n < 6 or n % 2 != 0:
        return []                       # vacuous below arity 6 or at odd arity

    omega_idx = n                       # virtual augmenting position

    def _T_to_bitstring(T):
        """Map an augmented Pfaffian subset T to a bit string via (1):
        b has 1s at positions ABSENT from T (excluding ω)."""
        T_set = set(T)
        T_set.discard(omega_idx)
        return tuple(0 if i in T_set else 1 for i in range(n))

    def _plucker_identity(S_base, abcd):
        """Build one Plücker quadratic identity for the given base
        set S_base (a list of indices including omega_idx) and the
        4-subset abcd (a tuple of 4 indices disjoint from S_base)."""
        a, b, c, d = abcd
        bs_S     = _T_to_bitstring(S_base)
        bs_Sabcd = _T_to_bitstring(S_base + list(abcd))
        bs_Sab   = _T_to_bitstring(S_base + [a, b])
        bs_Scd   = _T_to_bitstring(S_base + [c, d])
        bs_Sac   = _T_to_bitstring(S_base + [a, c])
        bs_Sbd   = _T_to_bitstring(S_base + [b, d])
        bs_Sad   = _T_to_bitstring(S_base + [a, d])
        bs_Sbc   = _T_to_bitstring(S_base + [b, c])
        return (
            tau[bs_S] * tau[bs_Sabcd]
            - tau[bs_Sab] * tau[bs_Scd]
            + tau[bs_Sac] * tau[bs_Sbd]
            - tau[bs_Sad] * tau[bs_Sbc]
        )

    identities: List[object] = []
    positions = tuple(range(n))

    # Enumerate every viable odd m with m + 5 <= n.
    #
    # For each such m:
    #   * For each m-subset M of {0..n-1}, form S = M ∪ {omega}.
    #   * For each 4-subset {a,b,c,d} of {0..n-1} \ M, build the
    #     Plücker quadratic identity on the augmented matrix M_omega.
    #
    # The identity count contribution at fixed (n, m) is
    # C(n, m) * C(n - m, 4). Counts at small arities:
    #   arity  6: m=1 → 30
    #   arity  8: m=1 → 280, m=3 → 280, total 560
    #   arity 10: m=1 → 1260, m=3 → 4200, m=5 → 1260, total 6720
    #   arity 12: m=1 → 3960, m=3 → ~27,720, m=5 → ~27,720, m=7 → 3960
    #
    # The max_m kwarg caps the enumeration to {1, 3, ..., max_m}.
    # Setting max_m=1 reproduces v0.6.0 behaviour; max_m=3 reproduces
    # v0.6.1; max_m=None (default) ships the full Cai-Lu §4 set.
    m = 1
    while m + 5 <= n:
        if max_m is not None and m > max_m:
            break
        for M_subset in combinations(positions, m):
            S_base = list(M_subset) + [omega_idx]
            remaining = [i for i in positions if i not in M_subset]
            for abcd in combinations(remaining, 4):
                identities.append(expand(_plucker_identity(S_base, abcd)))
        m += 2

    return identities


def realizability_subvariety_non_symmetric(
    sig: NonSymmetricSignature, chart: str = "primary",
) -> Subvariety:
    """Build the realisability subvariety B(sigma) in the (u, v) chart of M.

    Two parity branches:
        even: tau_b = 0 for all b with sum(b) odd.
        odd:  tau_b = 0 for all b with sum(b) even.

    For arity 4 (even-parity branch only, this session): adds the
    Grassmann-Pluecker matchgate identity equation to the even-parity branch.

    For arity >= 5 and for the odd-parity branch at arity 4: parity is
    necessary but NOT sufficient -- the full matchgate identities (general
    Grassmann-Pluecker / augmented Pfaffian framework) impose additional
    constraints. These cases return parity-only subvarieties and are
    therefore over-approximations of the true realisability locus
    (could report feasibility where the true answer is infeasibility).

    Returns a Subvariety object compatible with intersect_subvarieties.
    """
    n = sig.arity
    if n < 2 or sig.is_zero():
        from .signatures import Signature
        proxy = Signature(values=(0,) * (n + 1), kind=sig.kind, name=sig.name)
        return Subvariety(proxy, [], [], tau=[], is_trivial=True, chart=chart)

    tau = pullback_tau_non_symmetric(sig, chart=chart)

    even_eqs = []  # weight-odd entries zero
    odd_eqs = []   # weight-even entries zero
    for b, val in sorted(tau.items()):
        w = sum(b)
        if w == 0:
            continue  # included separately below
        if w % 2 == 1:
            even_eqs.append(val)
        else:
            odd_eqs.append(val)
    zero_b = tuple([0] * n)
    if zero_b in tau:
        odd_eqs.insert(0, tau[zero_b])

    # Matchgate identities (Grassmann-Plücker / Cai-Lu Thm 2.2).
    #
    # Arity 4: hand-coded identities -- both parities. The odd-parity case
    # uses the augmented-Pfaffian framework; that one identity does NOT fall
    # out of the general Plücker enumeration below.
    #
    # Arity >= 5: general Plücker enumeration via matchgate_identities_arity_n_*.
    # Both parities covered for arity 5+ via the standard enumeration; the
    # augmented-Pfaffian "weight-1 paired with weight-3" identities of arity
    # 4 odd-parity are extended by the general enumeration for arity 5+ odd.
    if n == 4:
        even_eqs.append(expand(matchgate_identity_arity_4_even(tau)))
        odd_eqs.append(expand(matchgate_identity_arity_4_odd(tau)))
    elif n >= 5:
        even_eqs.extend(matchgate_identities_arity_n_even(tau, n))
        odd_eqs.extend(matchgate_identities_arity_n_odd(tau, n))
        # v0.3.0a2 augmented-Pfaffian weight-1-with-complement identity.
        # v0.4.0a8 correction: the identity is only MEANINGFUL on the
        # strict odd-parity branch when both factors have odd weight,
        # which requires n even. For n odd, weight-(n-1) is even and the
        # second factor vanishes identically on the odd-parity branch --
        # making the whole formula reduce to 0 = 0 and contribute no
        # constraint. We therefore only include the augmented identity
        # at even arities here.
        if n % 2 == 0:
            odd_eqs.append(
                matchgate_identity_augmented_weight_1_arity_n_odd(tau, n)
            )
            # v0.6.0: augmented Plücker enumeration (|S|=2 configuration)
            # on M_omega. Adds n * C(n-1, 4) identities at even arity n
            # >= 6, closing the v0.3 "tight necessary but not provably
            # sufficient" gap at arity 6 odd-parity. (Higher-|S|
            # configurations at arity >= 8 are a follow-on.)
            odd_eqs.extend(
                matchgate_identities_arity_n_odd_augmented(tau, n)
            )

    from .signatures import Signature
    proxy = Signature(values=(0,) * (n + 1), kind=sig.kind, name=sig.name or f"<non-sym arity {n}>")
    sv = Subvariety(proxy, even_eqs, odd_eqs, tau=list(tau.values()), is_trivial=False, chart=chart)
    return sv


# ---------------------------------------------------------------------------
# v0.4.0a12: non-symmetric matchgate rank via Hankel-tensor flattenings
# ---------------------------------------------------------------------------
#
# Symmetric matchgate signatures have rank computable via the Hankel matrix:
# matchgate_rank(sigma) = ceil(Hankel_rank / 2). For NON-symmetric signatures
# (depending on the full 2^n-bit-string indexing, not just Hamming weight),
# the natural generalisation is the *multilinear rank* of the 2^n-dim tensor.
#
# A non-trivial bipartition A | [n]\A of the n wire positions induces a
# *flattening matrix* M_A with rows indexed by {0,1}^A and columns indexed
# by {0,1}^([n]\A): M_A[a_bits, b_bits] = tau(merge(a_bits, b_bits)) where
# merge places a_bits at positions in A and b_bits at positions in [n]\A.
#
# Bravyi 2008 (fermionic Gaussian states / matchgate quantum simulation):
# for a matchgate state with matchgate rank r, the maximum flattening rank
# is bounded by 2^r — the "bond dimension" of the underlying free-fermion
# state. So
#
#     max_{A} rank(M_A) <= 2^r
#         <=>  r >= ceil(log_2(max_flattening_rank)).
#
# This gives a LOWER BOUND on the matchgate rank, computable in polynomial
# time once the signature is given.
#
# Honest scope (v0.4.0a12). This module ships the lower-bound computation
# only. The exact matchgate rank (involving a search for the optimal
# fermionic Gaussian state representation) is research-grade; the lower
# bound from flattenings is a useful coordinate in the matchgate viewing
# frame.


@dataclass
class NonSymmetricMatchgateRankResult:
    """Result of a non-symmetric matchgate rank computation via flattenings.

    For a non-symmetric (or symmetric) signature tau of arity n, the
    matchgate rank r satisfies max_A rank(M_A) <= 2^r (Bravyi 2008), so
    r >= ceil(log_2(max_flattening_rank)). This dataclass holds the
    per-flattening ranks and the derived lower bound.

    Attributes:
        arity: signature arity n.
        flattening_ranks: dict mapping each subset A (as a sorted tuple
            of positions) to rank(M_A). Only one of {A, [n]\\A} is
            stored (the smaller-or-lex-earlier one) since rank(M_A) =
            rank(M_{[n]\\A}^T) is the same.
        max_flattening_rank: max over all A of rank(M_A).
        rank_lower_bound: ceil(log_2(max_flattening_rank)). A lower
            bound on the true matchgate rank.
        status: "computed" or "zero".
        notes: free-form.
    """

    arity: int
    flattening_ranks: Dict[Tuple[int, ...], int] = field(default_factory=dict)
    max_flattening_rank: int = 0
    rank_lower_bound: int = 0
    status: str = "computed"
    notes: str = ""

    def __repr__(self) -> str:
        if self.status == "zero":
            return f"NonSymmetricMatchgateRankResult(arity={self.arity}, rank=0, zero)"
        return (
            f"NonSymmetricMatchgateRankResult(arity={self.arity}, "
            f"max_flattening_rank={self.max_flattening_rank}, "
            f"rank_lower_bound={self.rank_lower_bound}, "
            f"{len(self.flattening_ranks)} flattenings)"
        )


def _signature_to_value_dict(
    sig: Union[Signature, NonSymmetricSignature],
) -> Tuple[Dict[BitString, Any], int]:
    """Normalise either a symmetric `Signature` or a `NonSymmetricSignature`
    to a `(values_dict, arity)` pair indexed by bit strings of length arity.
    """
    if isinstance(sig, NonSymmetricSignature):
        return dict(sig.values), sig.arity
    if isinstance(sig, Signature):
        n = sig.arity
        values: Dict[BitString, Any] = {}
        for mask in range(1 << n):
            b = tuple((mask >> i) & 1 for i in range(n))
            values[b] = sympify(sig.values[sum(b)])
        return values, n
    raise TypeError(
        f"expected Signature or NonSymmetricSignature, got {type(sig).__name__}"
    )


def _flatten_signature(
    values: Dict[BitString, Any], arity: int, A: Tuple[int, ...]
) -> Matrix:
    """Build the flattening matrix M_A for the given subset A subset of [arity].

    Rows are indexed by {0,1}^|A| (size 2^|A|), columns by {0,1}^(arity - |A|)
    (size 2^(arity - |A|)). Entry M_A[a_bits, b_bits] = tau(merge(a_bits, b_bits))
    where merge places a_bits at positions in A and b_bits at the remaining
    positions, with iteration in ascending bit-vector order.
    """
    A_set = set(A)
    B_positions = [p for p in range(arity) if p not in A_set]
    rows = []
    for a_bits in product((0, 1), repeat=len(A)):
        row = []
        for b_bits in product((0, 1), repeat=len(B_positions)):
            full = [0] * arity
            for idx, p in enumerate(A):
                full[p] = a_bits[idx]
            for idx, p in enumerate(B_positions):
                full[p] = b_bits[idx]
            row.append(values.get(tuple(full), sympify(0)))
        rows.append(row)
    return Matrix(rows)


def nonsymmetric_matchgate_rank(
    sig: Union[Signature, NonSymmetricSignature],
) -> NonSymmetricMatchgateRankResult:
    """Compute the non-symmetric matchgate rank lower bound via Hankel-tensor
    flattenings (v0.4.0a12).

    For each non-trivial bipartition A | [arity]\\A of the wire positions,
    forms the flattening matrix M_A (rows in {0,1}^|A|, cols in
    {0,1}^(arity-|A|)) and computes its rank. The maximum over all bipartitions
    bounds the matchgate rank from below:

        matchgate_rank(sigma) >= ceil(log_2(max_A rank(M_A)))

    via Bravyi's 2008 fermionic-Gaussian-state bond-dimension result.

    Args:
        sig: either a symmetric `Signature` (converted to non-symmetric on
            the fly) or a `NonSymmetricSignature`.

    Returns:
        A `NonSymmetricMatchgateRankResult` with the per-flattening ranks
        and the derived lower bound on matchgate rank.

    Honest scope. Lower bound only; the exact rank requires a search for
    the optimal fermionic Gaussian state representation (deferred). For
    SYMMETRIC signatures, comparison to `matchgate_rank` (the Hankel-based
    exact rank for symmetric signatures): the two are NOT in general equal
    -- they measure different quantities. For a symmetric signature with
    matchgate rank r, max_flattening_rank can be up to 2^r (achieved when
    the flattening matrix is full-rank), while the symmetric Hankel rank
    is at most 2r. So the flattening lower bound `ceil(log_2(max_flat))`
    is comparable to the exact symmetric rank when the flattening
    saturates Bravyi's bound, but may under-estimate when it does not.
    """
    values, n = _signature_to_value_dict(sig)

    if all(sympify(v) == 0 for v in values.values()):
        return NonSymmetricMatchgateRankResult(
            arity=n,
            flattening_ranks={},
            max_flattening_rank=0,
            rank_lower_bound=0,
            status="zero",
            notes="zero signature",
        )

    flattening_ranks: Dict[Tuple[int, ...], int] = {}
    max_rank = 0
    # Enumerate bipartitions A | [n]\A with 1 <= |A| <= n/2 (the other
    # half is a transpose; same rank).
    for k in range(1, n // 2 + 1):
        for A in combinations(range(n), k):
            # Skip duplicates from the symmetric case (only when k == n - k)
            if k == n - k and A > tuple(p for p in range(n) if p not in set(A)):
                continue
            M = _flatten_signature(values, n, A)
            r = M.rank()
            flattening_ranks[A] = r
            if r > max_rank:
                max_rank = r

    if max_rank <= 1:
        rank_lower_bound = 0 if max_rank == 0 else 1
    else:
        rank_lower_bound = math.ceil(math.log2(max_rank))

    return NonSymmetricMatchgateRankResult(
        arity=n,
        flattening_ranks=flattening_ranks,
        max_flattening_rank=max_rank,
        rank_lower_bound=rank_lower_bound,
        status="computed",
        notes=(
            f"computed via {len(flattening_ranks)} non-trivial bipartitions; "
            f"max flattening rank = {max_rank}; "
            f"matchgate rank >= ceil(log_2({max_rank})) = {rank_lower_bound}"
        ),
    )
