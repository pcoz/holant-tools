"""Exact-input guard.

The realizability code decides everything by exact symbolic arithmetic: zero
tests (``v == 0``), null spaces, and Groebner bases over Q. sympy does not
treat a floating-point number as equal to the exact number it prints as
(``Float(1.0) == Integer(1)`` and ``Float(0.0) == 0`` are both False), so a
float that reaches those tests gives wrong decisions without raising. The
worst case was the SRP solvers: with float input the saturated Groebner basis
is ``[1.0]``, the "1 is in the ideal" test missed it, and every infeasible
configuration was reported feasible with an empty witness.

``to_exact`` is applied wherever values enter. A float is replaced by the
exact rational number it stores, so the decision is exact for the numbers
actually supplied. A warning is raised when a non-integer float is converted,
because a relation that holds only after rounding (``a * b == 1`` for
``a = exp(J)``, ``b = exp(-J)`` held as floats) is not a relation between the
stored numbers.
"""

from __future__ import annotations

import os
import sys
import warnings

from sympy import Float, Rational, nan, oo, sympify, zoo


class InexactInputWarning(UserWarning):
    """A floating-point value was converted to the exact rational it stores."""


def has_float(expr) -> bool:
    """True iff the (sympified) expression contains a floating-point atom."""
    return bool(sympify(expr).atoms(Float))


_PACKAGE_DIR = os.path.dirname(os.path.abspath(__file__))


def _warn(message: str, stacklevel: int) -> None:
    # Point the warning at the caller's line, outside this package, where the
    # interpreter can do so (Python 3.12+); otherwise fall back to stacklevel.
    if sys.version_info >= (3, 12):
        warnings.warn(message, InexactInputWarning, skip_file_prefixes=(_PACKAGE_DIR,))
    else:
        warnings.warn(message, InexactInputWarning, stacklevel=stacklevel + 1)


def to_exact(value, *, warn: bool = True, stacklevel: int = 3):
    """Sympify ``value`` and replace every float in it by its exact rational.

    Integers, rationals, symbols and exact algebraic expressions pass through
    unchanged. A float becomes the rational number it stores exactly (0.5 ->
    1/2; 0.1 -> 3602879701896397/36028797018963968). NaN and infinities raise
    ``ValueError``.

    Args:
        value: anything ``sympy.sympify`` accepts.
        warn: raise ``InexactInputWarning`` when a non-integer float is
            converted. Integer-valued floats (2.0) convert silently.
        stacklevel: frames to skip when attributing the warning, on Python
            versions before 3.12 (later versions attribute it to the first
            frame outside this package).
    """
    expr = sympify(value)
    # sympify turns float('nan') and float('inf') into the symbols nan and oo,
    # which are not Float atoms; refuse them here.
    if expr.has(nan, oo, -oo, zoo):
        raise ValueError(
            f"holant-tools: non-finite value {value!r} cannot be used in exact arithmetic"
        )
    floats = expr.atoms(Float)
    if not floats:
        return expr
    mapping = {}
    non_integer = []
    for f in floats:
        if not f.is_finite:
            raise ValueError(
                f"holant-tools: non-finite value {f} cannot be used in exact arithmetic"
            )
        q = Rational(f)
        mapping[f] = q
        if q.q != 1:
            non_integer.append(f)
    if warn and non_integer:
        shown = ", ".join(repr(float(f)) for f in sorted(non_integer, key=float)[:4])
        more = "" if len(non_integer) <= 4 else f" (and {len(non_integer) - 4} more)"
        _warn(
            f"holant-tools: floating-point value(s) {shown}{more} converted to the "
            f"exact rational they store. The decision is exact for those numbers; "
            f"a relation that holds only after rounding is not seen. Pass integers, "
            f"sympy.Rational or exact expressions for values meant exactly.",
            stacklevel,
        )
    return expr.xreplace(mapping)
