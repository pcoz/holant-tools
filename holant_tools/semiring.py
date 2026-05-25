"""Semiring abstraction for Holant evaluation.

A semiring (S, +, *, 0, 1) is the algebraic structure a Holant network is
evaluated over. The "standard" semiring is a field of characteristic 0 (the
v0.1.x baseline): tropical-multiplication accumulates probability/count
amplitudes along a configuration and tropical-addition sums over branches.
Evaluating a Holant over the standard semiring computes counting / weighted
counting / partition functions / probabilistic inference.

The **tropical (min, +) semiring** inverts this: tropical-multiplication is
arithmetic + (it ACCUMULATES cost along a configuration) and tropical-
addition is min (it picks the BEST configuration). Evaluating a Holant over
(min, +) computes **argmin over the admissible set -- optimisation**.

This is the (delta) sub-path on the admissibility-geometry roadmap. The
"category limit" framing -- "Holant counts and sums, does not minimise" --
turns out to be rhetorical, not real: optimisation is a *semiring choice*
over the admissible set, with the same bounded-coordinate cost factorisation
transferring structurally. See `NEXT.md` (delta) in the admissibility-geometry
companion repo for the framing.

v0.2.0a1 ships:

- `Semiring` dataclass: name, add, mul, zero, one, plus algebraic flags
  (`has_additive_inverse`, `has_multiplicative_inverse`).
- `StandardSemiring`: sympy add/mul, S.Zero, S.One. The v0.1.x default;
  every existing caller of `pfaffian(M)` keeps the same behaviour.
- `TropicalMinPlusSemiring`: min, +, +inf, 0. No additive inverse (you can't
  "un-min"), so the Pfaffian's sign-alternating sum collapses to the
  unsigned permanent-style enumeration over perfect matchings.

The polynomial-time tropical Pfaffian / matchgate-rank machinery (Hungarian
algorithm as the tropical Pfaffian for bipartite assignment; tropical
Plücker / tropical Grassmannian) is on the v0.2.x roadmap; v0.2.0a1 ships
the smoke implementation (enumeration -- correct for small inputs).

References
----------

- Pachter & Sturmfels (2004), *Tropical geometry of statistical models*.
- Maclagan & Sturmfels (2015), *Introduction to Tropical Geometry*.
- Kuhn (1955) / Munkres (1957), the Hungarian algorithm as tropical
  Pfaffian / tropical permanent for bipartite assignment.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Callable

from sympy import S, sympify


@dataclass(frozen=True)
class Semiring:
    """An algebraic semiring (S, +, *, 0, 1) for Holant evaluation.

    A semiring is the minimal algebraic structure on which the Holant
    network can be evaluated: addition combines branches, multiplication
    accumulates per-configuration. A ring has additive inverse (negation);
    a field has both inverses. The Pfaffian's signed-sum-over-matchings
    definition requires additive inverse; without it (tropical), the
    "Pfaffian" is the unsigned permanent-style min over matchings.

    Attributes:
        name: identifier (used in __repr__ and dispatch logs).
        add: binary operation S x S -> S.
        mul: binary operation S x S -> S.
        zero: additive identity (a + 0 = a). Note for tropical: zero = +inf.
        one: multiplicative identity (a * 1 = a). Note for tropical: one = 0.
        has_additive_inverse: True if every element has a negative in S.
            Standard fields: True. Tropical (min, +): False.
        has_multiplicative_inverse: True if every non-zero element has a
            reciprocal in S. Standard fields: True. Tropical (min, +): True
            (the multiplicative op is +, and the inverse is unary minus).
    """

    name: str
    add: Callable[[Any, Any], Any]
    mul: Callable[[Any, Any], Any]
    zero: Any
    one: Any
    has_additive_inverse: bool
    has_multiplicative_inverse: bool

    def __repr__(self) -> str:
        return f"Semiring({self.name!r})"


# ---------------------------------------------------------------------------
# Standard ring: a field of characteristic 0 over sympy expressions.
# ---------------------------------------------------------------------------
#
# This is the v0.1.x baseline. Pfaffian is computed via Parlett-Reid skew-LDLT
# (O(n^3), the v0.1.4 fast path) which requires both additive and multiplicative
# inverse. All existing callers of `pfaffian(M)` get this semiring by default;
# no behaviour change.

StandardSemiring = Semiring(
    name="standard",
    add=lambda a, b: sympify(a) + sympify(b),
    mul=lambda a, b: sympify(a) * sympify(b),
    zero=S.Zero,
    one=S.One,
    has_additive_inverse=True,
    has_multiplicative_inverse=True,
)


# ---------------------------------------------------------------------------
# Tropical (min, +) semiring: argmin via Holant evaluation.
# ---------------------------------------------------------------------------
#
# Conventions:
#   a +_T b := min(a, b)     -- tropical addition picks the better branch
#   a *_T b := a + b          -- tropical mult accumulates cost along a config
#   0_T = +inf                -- additive identity: min(x, +inf) = x
#   1_T = 0                   -- multiplicative identity: x + 0 = x
#
# Distributivity check: a *_T (b +_T c) = a + min(b, c) = min(a+b, a+c) ok.
#
# Algebraic properties:
#   - No additive inverse: there is no y with min(x, y) = +inf for finite x.
#     (min "loses information" -- it cannot be undone.) This is what forces
#     the tropical "Pfaffian" to drop signs and become an unsigned
#     enumeration. The natural object in (min, +) is the min-weight perfect
#     matching, not a signed Pfaffian.
#   - Multiplicative inverse: yes -- the multiplicative op is + and its
#     inverse is unary minus. Useful if one wants "tropical division" later.

TropicalMinPlusSemiring = Semiring(
    name="tropical-min-plus",
    add=min,
    mul=lambda a, b: a + b,
    zero=math.inf,
    one=0,
    has_additive_inverse=False,
    has_multiplicative_inverse=True,
)


__all__ = [
    "Semiring",
    "StandardSemiring",
    "TropicalMinPlusSemiring",
]
