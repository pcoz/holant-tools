"""Intersection of realizability subvarieties on the basis manifold M.

This is the sufficient condition step of the Simultaneous Realizability Problem
(Cai-Lu 2011 Theorem 4.1). v0.1's necessary check (each signature individually
realizable) leaves open whether a common basis exists; this module decides it
by intersecting the per-signature subvarieties B(sigma_i) in M.

Algorithmic shape
-----------------

Each Subvariety has two parity branches; B(sigma_i) is the union. Across N
signatures the joint realizability locus is the union of 2^N branch combinations.
We enumerate the 2^N combinations, collect all equations per combination, and
solve in sympy. If any combination has a non-trivial solution (with u != v in
the chart of M), SRP is feasible.

Solving modes
-------------

* algebraic closure of Q (default): sympy.solve on the polynomial system.
  Returns complex / algebraic-number solutions.
* finite field F_p (modulus argument): brute-force enumeration over F_p^2.
  Needed for problems like Cai-Lu #_7 Pl-Rtw-Mon-3CNF where the realizability
  condition forces a finite-field setting (cube roots of unity in F_7, etc.).

For symmetric signatures this is polynomial-time in input size (Cai-Lu Theorem
4.1). The brute-force F_p mode is O(p^2 * total-equations), fine for small p.
"""

from __future__ import annotations
from dataclasses import dataclass, field
from itertools import product
from typing import List, Optional, Sequence, Tuple

from sympy import (
    Symbol, sympify, Rational, fraction, together, simplify,
    zoo, oo, nan, S, groebner, Dummy, Poly, gcd, sqrt,
    expand, CRootOf,
)

from ._exact import to_exact
from .realizability import Subvariety, U, V


@dataclass
class IntersectionResult:
    """Outcome of an SRP intersection computation."""

    feasible: bool
    witness: Optional[dict] = None  # {U: value, V: value} if feasible
    branch_combination: Optional[Tuple[str, ...]] = None  # parity per signature
    all_solutions: List[dict] = field(default_factory=list)
    notes: str = ""

    def __repr__(self) -> str:
        if not self.feasible:
            return f"IntersectionResult(infeasible: {self.notes})"
        w = self.witness or {}
        u_val = w.get(U)
        v_val = w.get(V)
        bc = ", ".join(self.branch_combination) if self.branch_combination else ""
        return (
            f"IntersectionResult(feasible, witness=(u={u_val}, v={v_val}), "
            f"branches=[{bc}])"
        )


def _evaluate_mod_p(expr, u_val: int, v_val: int, p: int) -> Optional[int]:
    """Evaluate a sympy polynomial in U, V at (u_val, v_val) mod p.

    Returns the residue in {0, ..., p-1}, or None if the denominator (after
    substitution) is not invertible mod p (we treat that as "undefined" and
    skip the candidate).
    """
    val = sympify(expr).subs({U: u_val, V: v_val})
    val = together(val)
    num, den = fraction(val)
    try:
        num_i = int(num)
        den_i = int(den)
    except TypeError:
        return None
    if den_i % p == 0:
        return None
    # In F_p: num * den^{-1}.
    try:
        den_inv = pow(den_i % p, -1, p)
    except ValueError:
        return None
    return (num_i * den_inv) % p


def _solve_mod_p(equations: Sequence, p: int) -> List[dict]:
    """Brute-force enumeration of solutions to equations over F_p^2.

    Includes the u != v constraint (chart of M requires invertible basis).
    """
    equations = _exact_equations(equations)
    # Drop equations that are identically zero (trivially satisfied).
    equations = [eq for eq in equations if sympify(eq) != 0]
    solutions = []
    for u_val in range(p):
        for v_val in range(p):
            if u_val == v_val:
                continue
            ok = True
            for eq in equations:
                r = _evaluate_mod_p(eq, u_val, v_val, p)
                if r is None or r != 0:
                    ok = False
                    break
            if ok:
                solutions.append({U: u_val, V: v_val})
    return solutions


_SIMPLE_CANDIDATES = [S.Zero, S.One, S(-1), S(2), S(-2), Rational(1, 2), Rational(-1, 2)]

# Degree above which we do not isolate an algebraic V-root for the (purely
# informational) witness. Feasibility is already decided exactly by the
# saturation test; beyond this bound we report feasibility without a concrete
# point rather than pay for high-degree root isolation. Comfortably above the
# degrees the realizability systems produce in practice.
_WITNESS_ISOLATION_MAX_DEGREE = 12


def _is_zero_cheap(expr) -> bool:
    """Cheap exact zero test. Uses structural ``expand`` and -- only when no
    ``CRootOf`` atoms are present -- a bounded ``simplify``. Never calls evalf
    (which can enter an unbounded mpmath precision-doubling loop), and never
    runs the expensive symbolic ``simplify`` over algebraic-root atoms.
    """
    expr = sympify(expr)
    if expr.is_zero:
        return True
    e = expand(expr)
    if e == 0 or e.is_zero:
        return True
    if e.atoms(CRootOf):
        return False
    try:
        return simplify(e) == 0
    except Exception:
        return False


def _distinct(a, b) -> bool:
    """Cheap U != V check that avoids heavy simplify / evalf over CRootOf."""
    return not _is_zero_cheap(sympify(a) - sympify(b))


def _rational_roots(poly_expr, var) -> List:
    """Rational roots of ``poly_expr`` in ``var`` (cheap; no root isolation)."""
    try:
        poly = Poly(poly_expr, var)
    except Exception:
        return []
    if poly.degree() < 1:
        return []
    try:
        return list(poly.ground_roots().keys())
    except Exception:
        return []


def _one_u_root(u_polys: Sequence, vval):
    """One exact U-value solving ``u_polys`` (already substituted at V=vval).

    Linear -> exact; degree 2 -> quadratic formula; otherwise prefer a rational
    root, else one isolated ``CRootOf``. Returns a list of candidates. All
    evalf-free; no all-roots isolation for high degree.
    """
    g = sympify(u_polys[0])
    for q in u_polys[1:]:
        g = gcd(g, sympify(q))
    try:
        poly = Poly(g, U)
    except Exception:
        return []
    deg = poly.degree()
    if deg < 1:
        return []
    if deg == 1:
        a, b = poly.nth(1), poly.nth(0)
        return [together(-b / a)] if a != 0 else []
    if deg == 2:
        a, b, c = poly.all_coeffs()
        disc = sqrt(b * b - 4 * a * c)
        return [(-b + disc) / (2 * a), (-b - disc) / (2 * a)]
    out = _rational_roots(g, U)
    coeffs = poly.all_coeffs()
    if not out and all(getattr(c, "is_rational", False) for c in coeffs) \
            and deg <= _WITNESS_ISOLATION_MAX_DEGREE:
        try:
            out = [CRootOf(poly, 0)]
        except Exception:
            out = []
    return out


def _witness_from_basis(basis: Sequence) -> Optional[dict]:
    """Best-effort exact witness (U, V) with U != V from a triangular lex
    Groebner basis in (U, V) with U > V. Returns None if none could be built.

    Two passes, both evalf-free:

    1. **Rational pass** -- try rational V-values (rational roots of the
       V-elimination polynomial, plus a few simple constants); for each, solve
       the U-relations over the rationals and verify cheaply. This catches the
       low-degree systems whose witnesses tests actually inspect.
    2. **Algebraic pass** -- if no rational witness exists (genuinely irrational
       variety, e.g. XOR arity >= 5), isolate a single ``CRootOf`` of the
       V-elimination polynomial and read U off the triangular (shape-position)
       relation. The lex basis is already saturated by ``(U - V)``, so the
       ``U == V`` branch is gone and the U-relation is typically linear, giving
       a guaranteed on-variety pairing without an expensive re-verification.

    The witness is informational; feasibility itself is decided upstream by the
    saturation test, so a missing witness (None) never changes the verdict.
    """
    G = [sympify(g) for g in basis if sympify(g) != 0]
    if not G or S.One in G:
        return None

    v_only = [g for g in G if U not in g.free_symbols]
    u_bearing = [g for g in G if U in g.free_symbols]

    pv = None
    if v_only:
        pv = sympify(v_only[0])
        for q in v_only[1:]:
            pv = gcd(pv, sympify(q))

    # --- pass 1: rational witness (cheap, verified) ---
    if pv is not None:
        v_candidates = _rational_roots(pv, V) + _SIMPLE_CANDIDATES
    else:
        v_candidates = list(_SIMPLE_CANDIDATES)  # V free
    for vval in v_candidates:
        u_polys = [g.subs(V, vval) for g in u_bearing]
        u_polys = [p for p in u_polys if not _is_zero_cheap(p)]
        if u_polys:
            u_candidates = _rational_roots(gcd_list(u_polys), U) + _SIMPLE_CANDIDATES
        else:
            u_candidates = list(_SIMPLE_CANDIDATES)  # U free given this V
        for uval in u_candidates:
            if uval in (zoo, oo, -oo, nan, S.ComplexInfinity):
                continue
            if not _distinct(uval, vval):
                continue
            if all(_is_zero_cheap(g.subs({V: vval, U: uval})) for g in G):
                return {U: uval, V: vval}

    # --- pass 2: single algebraic root via the triangular structure ---
    if pv is not None:
        try:
            poly_v = Poly(pv, V)
        except Exception:
            poly_v = None
        if poly_v is not None and 1 <= poly_v.degree() <= _WITNESS_ISOLATION_MAX_DEGREE \
                and all(getattr(c, "is_rational", False) for c in poly_v.all_coeffs()):
            try:
                vroot = CRootOf(poly_v, 0)
            except Exception:
                vroot = None
            if vroot is not None:
                u_polys = [g.subs(V, vroot) for g in u_bearing]
                u_polys = [p for p in u_polys if not _is_zero_cheap(p)]
                u_candidates = _one_u_root(u_polys, vroot) if u_polys else _SIMPLE_CANDIDATES
                for uval in u_candidates:
                    if uval in (zoo, oo, -oo, nan, S.ComplexInfinity):
                        continue
                    if _distinct(uval, vroot):
                        return {U: uval, V: vroot}
    return None


def gcd_list(polys: Sequence):
    g = sympify(polys[0])
    for q in polys[1:]:
        g = gcd(g, sympify(q))
    return g


def _exact_equations(equations: Sequence) -> List:
    """Equations with any float coefficient replaced by its exact rational.

    Signatures are made exact on construction, so this only acts on equations
    built by hand. It keeps the solvers below on exact arithmetic whatever
    they are handed.
    """
    return [to_exact(eq) for eq in equations]


def _is_nonzero_constant(g) -> bool:
    """True iff g is a non-zero number, of any numeric type.

    A Groebner basis containing a non-zero constant generates the unit ideal.
    The test is on the value and does not rely on ``g == S.One``, which is
    False for the float 1.0.
    """
    g = sympify(g)
    return bool(g.is_number) and g != 0 and not _is_zero_cheap(g)


def _solve_complex(equations: Sequence) -> List[dict]:
    """Solve a polynomial system in U, V over the algebraic closure of Q.

    Returns a single-element list ``[{U: u, V: v}]`` with u != v (as the M
    chart requires) when the system is simultaneously satisfiable, or ``[]``
    when it is not.

    Robustness (v0.7.3): feasibility is decided by Groebner-basis elimination,
    NOT ``sympy.solve``. ``sympy.solve`` evaluates roots numerically (evalf)
    while processing casus-irreducibilis systems -- e.g. the arity-7 XOR
    realizability locus, whose V-elimination factor
    ``v**6 + 21*v**4 + 35*v**2 + 7`` has trigonometric (tan k*pi/7) roots --
    and that evalf can enter an effectively unbounded mpmath precision-
    doubling loop. The result is a platform-dependent hang (observed on
    windows / CPython 3.13: the test runner lost communication after ~50 min).
    Groebner basis is exact rational arithmetic: no floats, no evalf, and
    deterministic across platforms.

    The chart constraint U != V is folded into the feasibility test by
    Rabinowitsch saturation: the variety ``{equations = 0, U != V}`` is
    non-empty over the algebraic closure iff 1 is NOT in the ideal
    ``<equations, t*(U - V) - 1>``.
    """
    # Exact arithmetic only: a float coefficient would make sympy compute the
    # basis over an inexact field and return the unit ideal as [1.0].
    equations = _exact_equations(equations)
    # Drop equations that are identically zero (trivially satisfied).
    equations = [eq for eq in equations if sympify(eq) != 0]
    if not equations:
        return [{U: sympify(0), V: sympify(1)}]

    t = Dummy("t_sat")
    try:
        sat_basis = list(groebner([*equations, t * (U - V) - 1], t, U, V, order="lex").exprs)
    except Exception:
        return []
    if not sat_basis or any(_is_nonzero_constant(g) for g in sat_basis):
        return []

    # Feasible. The generators free of the slack variable t form a triangular
    # lex basis of the saturated ideal (the U != V locus); extract a concrete
    # witness from it (exact, evalf-free, low-degree). If no concrete witness
    # could be cheaply built, still report feasibility (the saturation test is
    # authoritative) with an empty -- but present -- witness.
    uv_basis = [g for g in sat_basis if t not in sympify(g).free_symbols]
    witness = _witness_from_basis(uv_basis)
    return [witness if witness is not None else {}]


def intersect_subvarieties(
    subvarieties: Sequence[Subvariety],
    modulus: Optional[int] = None,
) -> IntersectionResult:
    """Decide SRP feasibility by intersecting per-signature subvarieties on M.

    Args:
        subvarieties: per-signature Subvariety objects (from realizability_subvariety).
        modulus: if given, solve in F_p; otherwise over the algebraic closure of Q.

    Returns:
        IntersectionResult with feasibility status, a witness basis if feasible,
        and a note describing the branch combination that worked.

    Algorithm:
        For each combination of parity branches across signatures, gather all
        equations and solve. Return the first feasible combination.
    """
    if not subvarieties:
        return IntersectionResult(
            feasible=True,
            witness={U: sympify(0), V: sympify(1)},
            branch_combination=(),
            notes="no signatures: vacuous SRP",
        )

    # All subvarieties must share the same chart of M -- the (U, V) symbols
    # have chart-dependent interpretation, so mixing charts would silently
    # produce wrong results. (v0.3.0a1 multi-chart guard.)
    charts = {getattr(sv, "chart", "primary") for sv in subvarieties}
    if len(charts) > 1:
        raise ValueError(
            f"intersect_subvarieties received subvarieties from multiple charts "
            f"{charts}; build all subvarieties with the same chart argument. Use "
            f"srp_solve_multi_chart for automatic multi-chart dispatch."
        )

    # Identity-chart special case (v0.4.0a7). At β = Id, τ = σ, so each
    # equation is concrete (no U/V symbols). The "intersection" is then
    # just: each signature independently picks a parity branch on which
    # all its (concrete) equations evaluate to zero. Feasible iff every
    # signature has such a branch. The witness is the empty dict (identity
    # has no parameters).
    chart = next(iter(charts)) if charts else "primary"
    if chart == "identity":
        labels: List[str] = []
        for sv in subvarieties:
            if sv.is_trivial:
                labels.append("trivial")
                continue
            chosen_branch = None
            for label, eqs in sv.branches():
                if all(to_exact(eq) == 0 for eq in eqs):
                    chosen_branch = label
                    break
            if chosen_branch is None:
                name = sv.signature.name if sv.signature is not None else "<unnamed>"
                return IntersectionResult(
                    feasible=False,
                    notes=(
                        f"identity-chart infeasible: signature {name!r} has no "
                        f"parity branch with all equations vanishing "
                        f"(σ is not identity-realisable)"
                    ),
                )
            labels.append(chosen_branch)
        return IntersectionResult(
            feasible=True,
            witness={},
            branch_combination=tuple(labels),
            notes="solved at identity basis (chart='identity')",
        )

    # Each subvariety B(sigma_i) is a *union* of parity branches (one for
    # even Hamming-weight, one for odd; see realizability.py for the
    # construction). The simultaneous realizability locus is therefore the
    # union over all 2^N branch combinations, intersected. We enumerate the
    # combinations and try each.
    #
    # This is the *substantive content* of Cai-Lu 2011 Theorem 4.1: the
    # branch combinations are at most 2^N (linear in input length when N is
    # the number of signatures), so even with the sympy / brute-force solve
    # the total work is polynomial. The trivial-subvariety case (B(sigma) = M
    # because sigma is the zero signature, etc.) contributes one "vacuous"
    # branch with no equations.
    branch_lists: List[List[Tuple[str, list]]] = []
    for sv in subvarieties:
        if sv.is_trivial:
            branch_lists.append([("trivial", [])])
        else:
            branch_lists.append(sv.branches())

    field_desc = f"F_{modulus}" if modulus is not None else "algebraic closure of Q"
    tried = 0
    # Enumerate the Cartesian product of branch choices across signatures.
    # The first feasible combination wins; later ones are not searched.
    for combo in product(*[range(len(bl)) for bl in branch_lists]):
        tried += 1
        labels: List[str] = []
        all_eqs: List = []
        for i, branch_idx in enumerate(combo):
            label, eqs = branch_lists[i][branch_idx]
            labels.append(label)
            all_eqs.extend(eqs)

        if modulus is not None:
            solutions = _solve_mod_p(all_eqs, modulus)
        else:
            solutions = _solve_complex(all_eqs)

        if solutions:
            return IntersectionResult(
                feasible=True,
                witness=solutions[0],
                branch_combination=tuple(labels),
                all_solutions=solutions,
                notes=f"solved over {field_desc} (tried {tried} branch combination(s))",
            )

    return IntersectionResult(
        feasible=False,
        notes=(
            f"no common solution over {field_desc} across {tried} branch "
            f"combination(s)"
        ),
    )
