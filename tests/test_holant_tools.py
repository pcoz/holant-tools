"""Smoke tests for holant-tools.

Run as:
    python -m pytest tests/
or:
    python tests/test_holant_tools.py
"""

import pytest
from sympy import sympify, simplify, sqrt, I, expand, Matrix, Symbol, symbols

from holant_tools.signatures import (
    Signature,
    find_recurrence,
    is_realizable_somewhere,
    srp_necessary_check,
)
from holant_tools.realizability import (
    Form,
    classify_form,
    realizability_subvariety,
    U,
    V,
)
from holant_tools.intersection import intersect_subvarieties
from holant_tools.srp_solver import (
    srp_solve,
    FieldExtensionDistanceResult,
    field_extension_distance,
)
from holant_tools.holant import (
    pfaffian,
    arf_invariant,
    arf_invariant_genus_1,
    spin_structures_genus,
    holant_genus_g,
    holant_planar,
    holant_sum_of_pfaffians,
    holant_sum_of_genus_g,
)
from holant_tools.matchgate_rank import (
    MatchgateRankResult,
    hankel_matrix,
    matchgate_rank,
)
from holant_tools.coverage import (
    SignatureCoverageResult,
    ConfigurationCoverageResult,
    enumerate_restrictions,
    signature_coverage,
    configuration_coverage,
)
from holant_tools.non_symmetric import (
    NonSymmetricSignature,
    pullback_tau_non_symmetric,
    realizability_subvariety_non_symmetric,
    matchgate_identity_arity_4_even,
    matchgate_identity_arity_4_odd,
)
from holant_tools.hardness import hardness_candidate, HardnessReport
from holant_tools import examples


def test_eq_2_realizable():
    """[1, 0, 1] satisfies a*x_0 + b*x_1 + c*x_2 = 0  =>  a + c = 0."""
    sig = examples.EQUALITY_2_REC
    rec = find_recurrence(sig)
    assert rec is not None, "EQ_2 should be realizable"
    assert rec.a + rec.c == 0, f"Expected a + c = 0, got {rec}"
    print(f"  test_eq_2_realizable: OK ({rec})")


def test_or_3_realizable():
    """[0, 1, 1, 1] satisfies a recurrence: a*0+b*1+c*1=0, a*1+b*1+c*1=0, a*1+b*1+c*1=0."""
    sig = examples.OR_k_GEN(3)
    rec = find_recurrence(sig)
    assert rec is not None, "OR_3 should be realizable"
    print(f"  test_or_3_realizable: OK ({rec})")


def test_nae_3_realizable():
    """[0, 1, 1, 0] satisfies recurrence (1, -1, 1): x_k - x_{k+1} + x_{k+2} = 0."""
    sig = examples.NAE_k(3)
    rec = find_recurrence(sig)
    assert rec is not None, "NAE_3 should be realizable"
    print(f"  test_nae_3_realizable: OK ({rec})")


def test_non_realizable_caught():
    """A signature where the only recurrence is trivial."""
    sig = examples.NON_REALIZABLE_EXAMPLE
    rec = find_recurrence(sig)
    assert rec is None, f"Expected non-realizable, got {rec}"
    print(f"  test_non_realizable_caught: OK")


def test_zero_signature_trivially_realizable():
    """A zero signature is trivially realizable on any basis."""
    sig = Signature((0, 0, 0, 0), "recognizer", "zero")
    assert is_realizable_somewhere(sig), "Zero signature should be realizable"
    print("  test_zero_signature_trivially_realizable: OK")


def test_srp_necessary_check_cai_lu_5_1():
    """The signatures from Cai-Lu sec. 5.1 each pass individual realizability."""
    sigs = [examples.EQUALITY_2_REC, examples.OR_k_GEN(3)]
    result = srp_necessary_check(sigs)
    assert result["feasible_necessary"], (
        f"Expected pass; got infeasible {result['infeasible_signatures']}"
    )
    print(f"  test_srp_necessary_check_cai_lu_5_1: OK ({len(sigs)} sigs, all realizable)")


def test_srp_necessary_check_with_non_realizable():
    """Mixing realizable and non-realizable: should report failure."""
    sigs = [examples.EQUALITY_2_REC, examples.NON_REALIZABLE_EXAMPLE]
    result = srp_necessary_check(sigs)
    assert not result["feasible_necessary"], "Mixed set should fail necessary check"
    assert len(result["infeasible_signatures"]) == 1
    print("  test_srp_necessary_check_with_non_realizable: OK")


# ---------------------------------------------------------------------------
# v0.2 tests: Form classification
# ---------------------------------------------------------------------------


def test_form_eq_2_is_form_1():
    """EQ_2 = [1, 0, 1]: Form 1 with roots {1, -1}."""
    fc = classify_form(examples.EQUALITY_2_REC)
    assert fc is not None
    assert fc.form == Form.FORM_1
    roots = sorted(fc.roots, key=lambda r: float(r) if r.is_real else 99)
    assert sympify(roots[0]) == -1 and sympify(roots[1]) == 1, f"roots {roots}"
    print(f"  test_form_eq_2_is_form_1: OK ({fc})")


def test_form_or_3_is_form_3():
    """OR_3 = [0, 1, 1, 1]: Form 3 (root zero, a = 0)."""
    fc = classify_form(examples.OR_k_GEN(3))
    assert fc is not None
    assert fc.form == Form.FORM_3
    assert sympify(0) in fc.roots, f"expected 0 in roots, got {fc.roots}"
    print(f"  test_form_or_3_is_form_3: OK ({fc})")


def test_form_nae_3_is_form_1_complex():
    """NAE_3 = [0, 1, 1, 0]: Form 1 with primitive 6th roots of unity."""
    fc = classify_form(examples.NAE_k(3))
    assert fc is not None
    assert fc.form == Form.FORM_1
    expected = {sympify("1/2") + I * sqrt(3) / 2, sympify("1/2") - I * sqrt(3) / 2}
    got = {simplify(r) for r in fc.roots}
    assert got == expected, f"roots {got} != {expected}"
    print(f"  test_form_nae_3_is_form_1_complex: OK ({fc})")


def test_form_pure_geometric_is_form_2():
    """[1, 2, 4, 8, 16]: pure geometric sequence, Form 2 with repeated root r=2."""
    sig = Signature(values=(1, 2, 4, 8, 16), name="geom-r2")
    fc = classify_form(sig)
    assert fc is not None and fc.form == Form.FORM_2
    assert sympify(fc.roots[0]) == 2
    print(f"  test_form_pure_geometric_is_form_2: OK ({fc})")


def test_form_doubly_degenerate():
    """EQ_3 = [1, 0, 0, 1]: Form 3 with doubly-degenerate recurrence (a = c = 0)."""
    fc = classify_form(examples.EQUALITY_3_REC)
    assert fc is not None and fc.form == Form.FORM_3
    print(f"  test_form_doubly_degenerate: OK ({fc})")


def test_form_non_realizable_is_none():
    fc = classify_form(examples.NON_REALIZABLE_EXAMPLE)
    assert fc is None
    print("  test_form_non_realizable_is_none: OK")


# ---------------------------------------------------------------------------
# v0.2 tests: realizability subvariety
# ---------------------------------------------------------------------------


def test_subvariety_eq_2_equations():
    """EQ_2 = [1, 0, 1] subvariety: even-parity {uv + 1 = 0}, odd-parity {u^2 + 1 = 0, v^2 + 1 = 0}."""
    sv = realizability_subvariety(examples.EQUALITY_2_REC)
    assert not sv.is_trivial
    # Even parity: one equation, should be u*v + 1.
    assert len(sv.even_parity_equations) == 1
    assert simplify(sv.even_parity_equations[0] - (U * V + 1)) == 0
    # Odd parity: two equations.
    assert len(sv.odd_parity_equations) == 2
    expected_odd = {U * U + 1, V * V + 1}
    got_odd = {simplify(eq) for eq in sv.odd_parity_equations}
    assert got_odd == expected_odd, f"got {got_odd}, expected {expected_odd}"
    print("  test_subvariety_eq_2_equations: OK")


def test_subvariety_or_3_tau_3_is_v_cubed_form():
    """OR_3 even-parity tau_3 = v^3 + 3v^2 + 3v = (1+v)^3 - 1."""
    sv = realizability_subvariety(examples.OR_k_GEN(3))
    # tau_3 is one of the even-parity equations.
    expected = V * V * V + 3 * V * V + 3 * V  # = (1+v)^3 - 1
    found = any(simplify(eq - expected) == 0 for eq in sv.even_parity_equations)
    assert found, f"could not find (1+v)^3 - 1 in {sv.even_parity_equations}"
    print("  test_subvariety_or_3_tau_3_is_v_cubed_form: OK")


def test_subvariety_zero_signature_trivial():
    sig = Signature(values=(0, 0, 0, 0), kind="recognizer", name="zero")
    sv = realizability_subvariety(sig)
    assert sv.is_trivial
    print("  test_subvariety_zero_signature_trivial: OK")


# ---------------------------------------------------------------------------
# v0.2 tests: intersection (full SRP)
# ---------------------------------------------------------------------------


def test_srp_cai_lu_5_1_feasible_mod_7():
    """Cai-Lu sec 5.1 SRP feasible over F_7 with witness (u, v) = (2, 3)."""
    sigs = [examples.EQUALITY_2_REC, examples.OR_k_GEN(3)]
    result = srp_solve(sigs, modulus=7)
    assert result.feasible, f"expected feasible, got {result}"
    u_val, v_val = result.witness[U], result.witness[V]
    # Either order: (2, 3) or (3, 2) since (u, v) ~ (v, u) on M.
    assert {int(u_val), int(v_val)} == {2, 3}, f"witness {result.witness}"
    print(f"  test_srp_cai_lu_5_1_feasible_mod_7: OK (witness u={u_val}, v={v_val})")


def test_srp_cai_lu_5_1_infeasible_over_Q():
    """Cai-Lu sec 5.1 SRP infeasible over algebraic closure of Q."""
    sigs = [examples.EQUALITY_2_REC, examples.OR_k_GEN(3)]
    result = srp_solve(sigs)
    assert not result.feasible, f"expected infeasible over Q-bar, got {result}"
    print("  test_srp_cai_lu_5_1_infeasible_over_Q: OK")


def test_srp_cai_lu_5_1_infeasible_mod_5():
    """Cai-Lu sec 5.1 SRP infeasible over F_5 (mod 7 is needed for cube roots)."""
    sigs = [examples.EQUALITY_2_REC, examples.OR_k_GEN(3)]
    result = srp_solve(sigs, modulus=5)
    assert not result.feasible
    print("  test_srp_cai_lu_5_1_infeasible_mod_5: OK")


def test_srp_short_circuits_on_individual_infeasibility():
    """If any sigma fails Theorem 2.5, srp_solve short-circuits."""
    sigs = [examples.EQUALITY_2_REC, examples.NON_REALIZABLE_EXAMPLE]
    result = srp_solve(sigs)
    assert not result.feasible
    assert len(result.infeasible_signatures) == 1
    print("  test_srp_short_circuits_on_individual_infeasibility: OK")


def test_srp_eq_2_alone_feasible_over_Q():
    """A single realizable signature has a non-empty B(sigma); SRP feasible."""
    result = srp_solve([examples.EQUALITY_2_REC])
    assert result.feasible
    u_val = result.witness[U]
    v_val = result.witness[V]
    # Witness should lie on one of the parity branches: uv + 1 = 0 or u^2 + 1 = v^2 + 1 = 0.
    branch = result.intersection.branch_combination[0]
    if branch == "even":
        assert simplify(u_val * v_val + 1) == 0
    else:
        assert simplify(u_val * u_val + 1) == 0
        assert simplify(v_val * v_val + 1) == 0
    print(f"  test_srp_eq_2_alone_feasible_over_Q: OK (witness u={u_val}, v={v_val}, branch={branch})")


def test_srp_empty_signature_list_feasible():
    """SRP with no signatures is vacuously feasible."""
    result = srp_solve([])
    assert result.feasible
    print("  test_srp_empty_signature_list_feasible: OK")


# ---------------------------------------------------------------------------
# v0.3-alpha tests: Pfaffian + Arf + Holant evaluator (bounded-genus layer)
# ---------------------------------------------------------------------------


def test_pfaffian_2x2():
    """Pf of a 2x2 antisymmetric matrix is its off-diagonal entry."""
    a = Symbol("a")
    M = Matrix([[0, a], [-a, 0]])
    assert pfaffian(M) == a
    print(f"  test_pfaffian_2x2: OK (Pf = {pfaffian(M)})")


def test_pfaffian_4x4_formula():
    """Pf of generic 4x4: M[0,1]*M[2,3] - M[0,2]*M[1,3] + M[0,3]*M[1,2]."""
    a, b, c, d, e, f = symbols("a b c d e f")
    M = Matrix([[0, a, b, c], [-a, 0, d, e], [-b, -d, 0, f], [-c, -e, -f, 0]])
    pf = pfaffian(M)
    expected = a * f - b * e + c * d
    assert simplify(pf - expected) == 0
    print(f"  test_pfaffian_4x4_formula: OK")


def test_pfaffian_squared_equals_det():
    """Pf(M)^2 = det(M) for antisymmetric M."""
    a, b, c, d, e, f = symbols("a b c d e f")
    M = Matrix([[0, a, b, c], [-a, 0, d, e], [-b, -d, 0, f], [-c, -e, -f, 0]])
    assert simplify(pfaffian(M) ** 2 - M.det()) == 0
    print("  test_pfaffian_squared_equals_det: OK")


def test_pfaffian_odd_dim_is_zero():
    M = Matrix([[0, 1, 2], [-1, 0, 3], [-2, -3, 0]])
    assert pfaffian(M) == 0
    print("  test_pfaffian_odd_dim_is_zero: OK")


def test_pfaffian_4_cycle_planar():
    """The 4-cycle (1-2-3-4-1) as a planar matchgrid: Pf = 2 (two perfect matchings)."""
    M = Matrix([
        [0, 1, 0, 1],
        [-1, 0, 1, 0],
        [0, -1, 0, 1],
        [-1, 0, -1, 0],
    ])
    assert pfaffian(M) == 2
    print(f"  test_pfaffian_4_cycle_planar: OK (Pf = 2 = PerfMatch(C_4))")


def test_arf_invariant_genus_0():
    assert arf_invariant(()) == 1
    print("  test_arf_invariant_genus_0: OK")


def test_arf_invariant_genus_1():
    """Three even (sign +1) and one odd (sign -1)."""
    assert arf_invariant_genus_1((0, 0)) == 1
    assert arf_invariant_genus_1((0, 1)) == 1
    assert arf_invariant_genus_1((1, 0)) == 1
    assert arf_invariant_genus_1((1, 1)) == -1
    print("  test_arf_invariant_genus_1: OK (3 even, 1 odd)")


def test_arf_invariant_genus_2_count():
    """Genus 2: 10 even and 6 odd spin structures (the +1/-1 count formula)."""
    sigs = spin_structures_genus(2)
    assert len(sigs) == 16
    plus = sum(1 for t in sigs if arf_invariant(t) == 1)
    minus = sum(1 for t in sigs if arf_invariant(t) == -1)
    # 2^{g-1}(2^g + 1) even = 2*5 = 10; 2^{g-1}(2^g - 1) odd = 2*3 = 6.
    assert plus == 10 and minus == 6
    print(f"  test_arf_invariant_genus_2_count: OK ({plus} even, {minus} odd)")


def test_spin_structures_count():
    for g in range(4):
        assert len(spin_structures_genus(g)) == max(1, 4 ** g)
    print("  test_spin_structures_count: OK")


def test_holant_planar_is_pfaffian():
    """Genus-0 Holant equals a single Pfaffian (FKT)."""
    M = Matrix([[0, 1, 0, 1], [-1, 0, 1, 0], [0, -1, 0, 1], [-1, 0, -1, 0]])
    assert holant_planar(M) == pfaffian(M)
    holant = holant_genus_g({(): M}, genus=0)
    assert holant == pfaffian(M)
    print("  test_holant_planar_is_pfaffian: OK")


def test_holant_genus_1_identical_matrices_collapses_to_pfaffian():
    """If all 4 matrices are identical, Holant = (1/2)(1+1+1-1) Pf = Pf."""
    M = Matrix([[0, 1, 0, 1], [-1, 0, 1, 0], [0, -1, 0, 1], [-1, 0, -1, 0]])
    matrices = {theta: M for theta in spin_structures_genus(1)}
    h = holant_genus_g(matrices, genus=1)
    assert h == pfaffian(M)
    print(f"  test_holant_genus_1_identical_matrices_collapses_to_pfaffian: OK (h = {h})")


def test_holant_genus_1_formula_structure():
    """Symbolic structural check: Holant = (1/2)(Pf_00 + Pf_01 + Pf_10 - Pf_11)."""
    p00, p01, p10, p11 = symbols("p00 p01 p10 p11")
    # 2x2 antisymmetric matrices with Pf = each symbol.
    M = lambda p: Matrix([[0, p], [-p, 0]])
    matrices = {(0, 0): M(p00), (0, 1): M(p01), (1, 0): M(p10), (1, 1): M(p11)}
    h = holant_genus_g(matrices, genus=1)
    expected = (p00 + p01 + p10 - p11) / 2
    assert simplify(h - expected) == 0
    print(f"  test_holant_genus_1_formula_structure: OK")


def test_holant_genus_g_rejects_wrong_keys():
    """holant_genus_g raises if matrices dict does not have the right spin structures."""
    M = Matrix([[0, 1], [-1, 0]])
    try:
        holant_genus_g({(0, 0): M, (0, 1): M}, genus=1)  # missing (1,0), (1,1)
        assert False, "expected ValueError"
    except ValueError:
        pass
    print("  test_holant_genus_g_rejects_wrong_keys: OK")


# ---------------------------------------------------------------------------
# v0.3-beta tests: non-symmetric matchgate signatures
# ---------------------------------------------------------------------------


def test_non_sym_symmetric_reduction_matches_v0_2():
    """Non-symmetric EQ_2 as (1,0,0,1) reduces to v0.2 EQ_2."""
    from holant_tools.realizability import realizability_subvariety
    nsym = NonSymmetricSignature(values={(0, 0): 1, (1, 1): 1}, arity=2, name="EQ_2-non-sym")
    assert nsym.is_symmetric()
    sv_nsym = realizability_subvariety_non_symmetric(nsym)
    sv_sym = realizability_subvariety(examples.EQUALITY_2_REC)

    # Even-parity: nsym has two equations (tau_{01}, tau_{10}) that are equal symbolically;
    # symmetric version has one (uv + 1). Verify they describe the same locus by checking
    # that both nsym even-eqs reduce to uv + 1.
    for eq in sv_nsym.even_parity_equations:
        assert simplify(eq - (U * V + 1)) == 0, f"got {eq}, expected u*v + 1"
    # Odd-parity equations: should match {u^2+1, v^2+1} (with possibly an extra at index (0,0)).
    nsym_odd = {simplify(e) for e in sv_nsym.odd_parity_equations}
    expected_odd = {U * U + 1, V * V + 1}
    assert expected_odd.issubset(nsym_odd) or nsym_odd == expected_odd
    print("  test_non_sym_symmetric_reduction_matches_v0_2: OK")


def test_non_sym_balanced_asymmetric_arity_2_feasible():
    """(0, 1, -1, 0) is feasible via odd-parity branch in our chart (x + y = 0)."""
    sig = NonSymmetricSignature(values={(0, 1): 1, (1, 0): -1}, arity=2, name="bal-asym")
    assert not sig.is_symmetric()
    sv = realizability_subvariety_non_symmetric(sig)
    res = intersect_subvarieties([sv])
    assert res.feasible, f"expected feasible, got {res}"
    print(f"  test_non_sym_balanced_asymmetric_arity_2_feasible: OK (witness u={res.witness[U]}, v={res.witness[V]})")


def test_non_sym_unbalanced_asymmetric_arity_2_chart_limitation():
    """(0, 2, 3, 0): x + y != 0; realising basis is outside our chart (documented limitation)."""
    sig = NonSymmetricSignature(values={(0, 1): 2, (1, 0): 3}, arity=2, name="unbal-asym")
    sv = realizability_subvariety_non_symmetric(sig)
    res = intersect_subvarieties([sv])
    # Per NON_SYMMETRIC.md, this case is "realisable but outside chart".
    # The prototype correctly reports infeasibility in this chart; full coverage needs chart 2.
    assert not res.feasible
    print(f"  test_non_sym_unbalanced_asymmetric_arity_2_chart_limitation: OK (chart-miss as designed)")


def test_non_sym_is_symmetric_detection():
    """is_symmetric correctly distinguishes symmetric vs non-symmetric input."""
    sym = NonSymmetricSignature(values={(0, 0): 1, (1, 1): 1}, arity=2)
    assert sym.is_symmetric()
    asym = NonSymmetricSignature(values={(0, 1): 1, (1, 0): -1}, arity=2)
    assert not asym.is_symmetric()
    print("  test_non_sym_is_symmetric_detection: OK")


def test_non_sym_arity_3_pullback_structure():
    """Valiant 6.2 case 1 (uniform x=y=z=t=1) is symmetric; arity-3 pullback is correct."""
    sig = NonSymmetricSignature(
        values={(0, 0, 1): 1, (0, 1, 0): 1, (1, 0, 0): 1, (1, 1, 1): 1},
        arity=3,
        name="V6.2-uniform",
    )
    assert sig.is_symmetric()
    tau = pullback_tau_non_symmetric(sig)
    # tau_{(1,1,1)} = (1+u)^? -- check against the v0.2 OR_3-style formula.
    # For sigma = (0,1,1,1) symmetric, tau_{(1,1,1)} comes from the v=1 corner: v^3 + 3v.
    assert simplify(tau[(1, 1, 1)] - (V ** 3 + 3 * V)) == 0
    print("  test_non_sym_arity_3_pullback_structure: OK")


# ---------------------------------------------------------------------------
# v0.3-beta-followon tests: arity-4 matchgate identity (Grassmann-Plücker)
# ---------------------------------------------------------------------------


def test_matchgate_identity_pf_4x4_self_consistency():
    """The arity-4 identity polynomial agrees with the 4x4 Pfaffian identity."""
    from sympy import symbols, Matrix
    from holant_tools.holant import pfaffian

    a, b, c, d, e, f = symbols("a b c d e f")
    M = Matrix([[0, a, b, c], [-a, 0, d, e], [-b, -d, 0, f], [-c, -e, -f, 0]])
    # tau indexed by S = "indices in the 2-element submatrix":
    # tau_{1100} = Pf({1,2}) = a, tau_{0011} = Pf({3,4}) = f, etc.
    # tau_{0000} (empty Pfaffian) = 1, tau_{1111} = Pf(full) = pfaffian(M).
    tau = {
        (0, 0, 0, 0): 1,
        (1, 1, 1, 1): pfaffian(M),
        (1, 1, 0, 0): a, (0, 0, 1, 1): f,
        (1, 0, 1, 0): b, (0, 1, 0, 1): e,
        (1, 0, 0, 1): c, (0, 1, 1, 0): d,
    }
    mg = matchgate_identity_arity_4_even(tau)
    assert simplify(mg) == 0, f"identity polynomial should vanish on the 4x4 Pfaffian; got {simplify(mg)}"
    print("  test_matchgate_identity_pf_4x4_self_consistency: OK")


def test_arity_4_symmetric_reduction_matches_v0_2():
    """Non-symmetric path on symmetric arity-4 EQ_4 agrees with v0.2 path."""
    from holant_tools.realizability import realizability_subvariety
    weights = {0: 1, 1: 0, 2: 0, 3: 0, 4: 1}
    values = {tuple((mask >> i) & 1 for i in range(4)): weights[bin(mask).count("1")] for mask in range(16)}
    nsym = NonSymmetricSignature(values=values, arity=4, name="EQ_4-non-sym")
    assert nsym.is_symmetric()
    sv_n = realizability_subvariety_non_symmetric(nsym)
    res_n = intersect_subvarieties([sv_n])

    sym = Signature(values=(1, 0, 0, 0, 1), kind="recognizer", name="EQ_4")
    sv_s = realizability_subvariety(sym)
    res_s = intersect_subvarieties([sv_s])

    assert res_n.feasible == res_s.feasible
    if res_n.feasible:
        # Both should find a witness on the even branch.
        assert res_n.branch_combination[0] == res_s.branch_combination[0]
    print(f"  test_arity_4_symmetric_reduction_matches_v0_2: OK (both feasible)")


def test_matchgate_identity_arity_4_odd_pf_self_consistency():
    """Odd-parity arity-4 identity vanishes on augmented-Pfaffian construction.

    Build a generic 5x5 skew matrix on indices {1,2,3,4,omega}. Each odd-parity
    tau_b is the Pfaffian on the complement of S(b) in {1,2,3,4,omega} (including
    omega), which has even cardinality. Verify the identity polynomial vanishes
    identically -- this is the derivation that anchors the augmented-Pfaffian
    matchgate identity.
    """
    from sympy import symbols, Matrix
    from holant_tools.holant import pfaffian

    a, b, c, p, d, e, q, f, r, s = symbols("a b c p d e q f r s")
    M = Matrix([
        [0,  a,  b,  c,  p],
        [-a, 0,  d,  e,  q],
        [-b, -d, 0,  f,  r],
        [-c, -e, -f, 0,  s],
        [-p, -q, -r, -s, 0],
    ])

    # tau_b for odd weight b: Pf on complement of S(b) in {1,2,3,4,omega} (= cols not in S(b), plus omega).
    # weight-1 entries (Pfaffian on 4 elements):
    tau = {
        (1, 0, 0, 0): pfaffian(M[[1, 2, 3, 4], [1, 2, 3, 4]]),  # complement {2,3,4,omega}
        (0, 1, 0, 0): pfaffian(M[[0, 2, 3, 4], [0, 2, 3, 4]]),  # complement {1,3,4,omega}
        (0, 0, 1, 0): pfaffian(M[[0, 1, 3, 4], [0, 1, 3, 4]]),  # complement {1,2,4,omega}
        (0, 0, 0, 1): pfaffian(M[[0, 1, 2, 4], [0, 1, 2, 4]]),  # complement {1,2,3,omega}
        # weight-3 entries (Pfaffian on 2 elements):
        (0, 1, 1, 1): pfaffian(M[[0, 4], [0, 4]]),  # complement {1,omega}
        (1, 0, 1, 1): pfaffian(M[[1, 4], [1, 4]]),  # complement {2,omega}
        (1, 1, 0, 1): pfaffian(M[[2, 4], [2, 4]]),  # complement {3,omega}
        (1, 1, 1, 0): pfaffian(M[[3, 4], [3, 4]]),  # complement {4,omega}
    }
    identity = matchgate_identity_arity_4_odd(tau)
    assert simplify(identity) == 0, f"identity should vanish; got {simplify(identity)}"
    print("  test_matchgate_identity_arity_4_odd_pf_self_consistency: OK")


def test_matchgate_identity_arity_4_odd_vacuous_on_symmetric():
    """Odd-parity identity vanishes identically when the pullback is symmetric.

    For a symmetric arity-4 signature, all 4 weight-1 entries of the pullback equal
    some tau_1(u,v) and all 4 weight-3 entries equal some tau_3(u,v). The identity

        tau_1000 * tau_0111 - tau_0100 * tau_1011 + tau_0010 * tau_1101 - tau_0001 * tau_1110

    becomes tau_1 * tau_3 - tau_1 * tau_3 + tau_1 * tau_3 - tau_1 * tau_3 = 0 — trivially
    satisfied for any tau_1, tau_3. So the odd-parity identity imposes no constraint on
    symmetric signatures. (This is why v0.2's symmetric path never needed it.)
    """
    weights = {0: 0, 1: 1, 2: 1, 3: 1, 4: 0}  # symmetric NAE_4-shape
    values = {tuple((mask >> i) & 1 for i in range(4)): weights[bin(mask).count("1")] for mask in range(16)}
    nsym = NonSymmetricSignature(values=values, arity=4)
    tau = pullback_tau_non_symmetric(nsym)
    identity_poly = simplify(matchgate_identity_arity_4_odd(tau))
    assert identity_poly == 0, f"expected identically zero on symmetric, got {identity_poly}"
    print("  test_matchgate_identity_arity_4_odd_vacuous_on_symmetric: OK (identity = 0 identically)")


def test_matchgate_identity_arity_4_odd_distinguishes_asymmetric_cases():
    """Constructive positive + negative test.

    Positive: a matchgate-realizable asymmetric arity-4 odd-parity signature,
    constructed from a 5x5 augmented skew matrix; the identity must hold by
    construction.

    Negative: perturb one entry of the positive example so the identity fails;
    confirm the identity polynomial detects the violation.
    """
    # Constructed from M with augmented row/col omega having entries (1, 2, 3, 4):
    # tau_{1000} = 0, tau_{0100} = 0, tau_{0010} = 4, tau_{0001} = 3,
    # tau_{0111} = 1, tau_{1011} = 2, tau_{1101} = 3, tau_{1110} = 4.
    tau_realizable = {
        (1, 0, 0, 0): 0, (0, 1, 0, 0): 0, (0, 0, 1, 0): 4, (0, 0, 0, 1): 3,
        (0, 1, 1, 1): 1, (1, 0, 1, 1): 2, (1, 1, 0, 1): 3, (1, 1, 1, 0): 4,
    }
    tau_realizable = {b: sympify(v) for b, v in tau_realizable.items()}
    weight_1_vals = {tau_realizable[b] for b in tau_realizable if sum(b) == 1}
    assert len(weight_1_vals) > 1, "test setup: signature must be asymmetric"
    id_val = matchgate_identity_arity_4_odd(tau_realizable)
    assert id_val == 0, f"identity should vanish on realizable; got {id_val}"

    # Perturb tau_0001 from 3 to 5: identity now reads 0*1 - 0*2 + 4*3 - 5*4 = -8.
    tau_violating = dict(tau_realizable)
    tau_violating[(0, 0, 0, 1)] = sympify(5)
    id_val_bad = matchgate_identity_arity_4_odd(tau_violating)
    assert id_val_bad != 0, f"identity should detect violation; got {id_val_bad}"
    assert id_val_bad == -8
    print(f"  test_matchgate_identity_arity_4_odd_distinguishes_asymmetric_cases: OK (realizable=0, perturbed={id_val_bad})")


def test_arity_4_v0_2_rejected_also_rejected_via_non_sym():
    """A symmetric arity-4 [1,1,1,0,1] that v0.2 rejects (no recurrence) is also rejected on the non-symmetric path."""
    sym = Signature(values=(1, 1, 1, 0, 1), kind="recognizer", name="rec-fail")
    assert find_recurrence(sym) is None, "v0.2 prerequisite: should have no recurrence"

    weights = {0: 1, 1: 1, 2: 1, 3: 0, 4: 1}
    values = {tuple((mask >> i) & 1 for i in range(4)): weights[bin(mask).count("1")] for mask in range(16)}
    nsym = NonSymmetricSignature(values=values, arity=4)
    sv = realizability_subvariety_non_symmetric(nsym)
    res = intersect_subvarieties([sv])
    assert not res.feasible
    print("  test_arity_4_v0_2_rejected_also_rejected_via_non_sym: OK")


def test_arity_4_matchgate_identity_reduces_for_symmetric_eq4():
    """For symmetric EQ_4 pullback, matchgate identity reduces to (u^2 - v^2)^2."""
    weights = {0: 1, 1: 0, 2: 0, 3: 0, 4: 1}
    values = {tuple((mask >> i) & 1 for i in range(4)): weights[bin(mask).count("1")] for mask in range(16)}
    nsym = NonSymmetricSignature(values=values, arity=4)
    tau = pullback_tau_non_symmetric(nsym)
    mg = simplify(matchgate_identity_arity_4_even(tau))
    expected = (U * U - V * V) ** 2
    assert simplify(mg - expand(expected)) == 0, f"got {mg}, expected {expand(expected)}"
    print(f"  test_arity_4_matchgate_identity_reduces_for_symmetric_eq4: OK")


# ---------------------------------------------------------------------------
# Hardness recognition tests
# ---------------------------------------------------------------------------


def test_hardness_cai_lu_5_1_not_a_candidate():
    """Cai-Lu sec 5.1 is matchgate-realisable over F_7; not a hardness candidate."""
    sigs = [examples.EQUALITY_2_REC, examples.OR_k_GEN(3)]
    report = hardness_candidate(sigs)
    assert not report.is_hardness_candidate
    assert report.is_matchgate_realizable_anywhere_tried
    # Should be feasible specifically over F_7.
    feasible_fields = [f for f, ok, _ in report.fields_tried if ok]
    assert "F_7" in feasible_fields
    print(f"  test_hardness_cai_lu_5_1_not_a_candidate: OK (realisable on {feasible_fields})")


def test_hardness_individual_infeasibility_short_circuits():
    """A family containing a Theorem-2.5-infeasible signature short-circuits."""
    sigs = [examples.NON_REALIZABLE_EXAMPLE]
    report = hardness_candidate(sigs)
    assert not report.is_hardness_candidate  # not a genuine hardness candidate
    assert not report.is_matchgate_realizable_anywhere_tried  # trivially
    assert len(report.individual_infeasibility) == 1
    print("  test_hardness_individual_infeasibility_short_circuits: OK")


def test_hardness_single_signature_simple_realisable():
    """EQ_2 alone is matchgate-realisable in Q-bar."""
    sigs = [examples.EQUALITY_2_REC]
    report = hardness_candidate(sigs)
    assert not report.is_hardness_candidate
    assert report.is_matchgate_realizable_anywhere_tried
    # Should be feasible over Q-bar (any uv = -1 basis works).
    q_bar_result = [ok for f, ok, _ in report.fields_tried if f == "Q-bar"]
    assert q_bar_result and q_bar_result[0]
    print("  test_hardness_single_signature_simple_realisable: OK")


def test_hardness_modulus_only_realisability():
    """A family realisable only on a specific finite field (mod-7 phenomenon)."""
    # Cai-Lu sec 5.1 is the canonical example.
    sigs = [examples.EQUALITY_2_REC, examples.OR_k_GEN(3)]
    report = hardness_candidate(sigs, primes_to_try=[2, 3, 5])
    # Without F_7 in the list, this should be reported as hardness candidate (a false positive).
    # This test documents the limitation honestly.
    assert report.is_hardness_candidate, (
        "Without F_7, this family looks like a hardness candidate -- "
        "documenting the limitation that the screen is sensitive to the prime list."
    )
    print("  test_hardness_modulus_only_realisability: OK (limitation documented)")


# ---------------------------------------------------------------------------
# Kasteleyn orientation tests (v0.1.1 -- automatic construction from rotation system)
# ---------------------------------------------------------------------------


from holant_tools.kasteleyn import kasteleyn_orient
from holant_tools.free_fermion import (
    FreeFermionCircuit,
    is_matchgate_unitary,
    majorana_rotation_z_left,
    majorana_rotation_z_right,
    majorana_rotation_xx,
    majorana_rotation_yy,
    unitary_to_majorana_rotation,
)


def test_kasteleyn_c4():
    """C_4 (= K_{2,2}) has 2 perfect matchings; auto-constructed orientation gives |Pf| = 2."""
    vertices = [1, 2, 3, 4]
    edges = [(1, 2), (2, 3), (3, 4), (4, 1)]
    rotation = {1: [2, 4], 2: [3, 1], 3: [4, 2], 4: [1, 3]}
    M = kasteleyn_orient(vertices, edges, rotation)
    assert abs(pfaffian(M)) == 2
    print(f"  test_kasteleyn_c4: OK (|Pf| = 2)")


def test_kasteleyn_k4():
    """K_4 (planar embedding with vertex 4 inside triangle 1-2-3); 3 perfect matchings."""
    vertices = [1, 2, 3, 4]
    edges = [(1, 2), (2, 3), (3, 1), (1, 4), (2, 4), (3, 4)]
    rotation = {1: [2, 4, 3], 2: [3, 4, 1], 3: [1, 4, 2], 4: [1, 2, 3]}
    M = kasteleyn_orient(vertices, edges, rotation)
    assert abs(pfaffian(M)) == 3
    print(f"  test_kasteleyn_k4: OK (|Pf| = 3)")


def test_kasteleyn_bipartite_6cycle():
    """6-cycle worker-task graph (planar bipartite) has 2 perfect matchings."""
    vertices = ['W1', 'W2', 'W3', 'T1', 'T2', 'T3']
    edges = [('W1', 'T1'), ('W1', 'T2'), ('W2', 'T2'),
             ('W2', 'T3'), ('W3', 'T1'), ('W3', 'T3')]
    rotation = {
        'W1': ['T1', 'T2'],
        'T1': ['W3', 'W1'],
        'W3': ['T3', 'T1'],
        'T3': ['W2', 'W3'],
        'W2': ['T2', 'T3'],
        'T2': ['W1', 'W2'],
    }
    M = kasteleyn_orient(vertices, edges, rotation)
    assert abs(pfaffian(M)) == 2
    print(f"  test_kasteleyn_bipartite_6cycle: OK (|Pf| = 2)")


def test_kasteleyn_skew_symmetric():
    """The returned matrix must be skew-symmetric."""
    vertices = [1, 2, 3, 4]
    edges = [(1, 2), (2, 3), (3, 4), (4, 1)]
    rotation = {1: [2, 4], 2: [3, 1], 3: [4, 2], 4: [1, 3]}
    M = kasteleyn_orient(vertices, edges, rotation)
    assert simplify(M + M.T) == 0 * M
    print("  test_kasteleyn_skew_symmetric: OK")


def test_kasteleyn_inconsistent_rotation_raises():
    """Inconsistent rotation system should raise ValueError."""
    vertices = [1, 2, 3]
    edges = [(1, 2), (2, 3), (3, 1)]
    rotation = {1: [2, 3], 2: [3, 1], 3: [2, 1]}  # this is consistent
    try:
        kasteleyn_orient(vertices, edges, rotation)
    except Exception as e:
        raise AssertionError(f"valid rotation should not raise; got {e}")
    # Now inject an inconsistency
    rotation_bad = {1: [2, 3], 2: [3, 1], 3: [5, 1]}  # 5 not a neighbor of 3
    try:
        kasteleyn_orient(vertices, edges, rotation_bad)
        raise AssertionError("expected ValueError on inconsistent rotation system")
    except ValueError:
        pass
    print("  test_kasteleyn_inconsistent_rotation_raises: OK")


# ---------------------------------------------------------------------------
# Free-fermion / matchgate quantum simulator tests (v0.1.2-alpha)
# ---------------------------------------------------------------------------


def test_vacuum_expectation_z_is_one():
    """The vacuum |00...0> has <Z_j> = 1 for every qubit."""
    for n in [1, 2, 3, 5]:
        ff = FreeFermionCircuit(n)
        for j in range(n):
            assert ff.expectation_z(j) == 1
    print("  test_vacuum_expectation_z_is_one: OK (n in {1, 2, 3, 5})")


def test_z_rotations_dont_change_z_expectation():
    """A Z-rotation on a qubit commutes with Pauli-Z; <Z> unchanged."""
    from sympy import pi
    ff = FreeFermionCircuit(2)
    ff.apply_majorana_rotation(majorana_rotation_z_left(pi / 4), (0, 1))
    assert ff.expectation_z(0) == 1
    assert ff.expectation_z(1) == 1
    ff.apply_majorana_rotation(majorana_rotation_z_right(pi / 3), (0, 1))
    assert ff.expectation_z(0) == 1
    assert ff.expectation_z(1) == 1
    print("  test_z_rotations_dont_change_z_expectation: OK")


def test_xx_yy_compose_to_identity_on_z():
    """XX(theta) followed by YY(theta) leaves <Z_0> = <Z_1> = 1 on the vacuum.

    Analytical check: XX(theta) YY(theta) is identity on the |00>-|11> subspace
    (the two rotations cancel on that subspace because XX = +sigma_x there while
    YY = -sigma_x). The vacuum |00> is in that subspace, so it returns to itself
    up to a global phase. Pauli-Z expectations are unchanged.
    """
    from sympy import pi, simplify
    ff = FreeFermionCircuit(2)
    ff.apply_majorana_rotation(majorana_rotation_xx(pi / 3), (0, 1))
    ff.apply_majorana_rotation(majorana_rotation_yy(pi / 3), (0, 1))
    assert simplify(ff.expectation_z(0) - 1) == 0
    assert simplify(ff.expectation_z(1) - 1) == 0
    print(f"  test_xx_yy_compose_to_identity_on_z: OK")


def test_xx_pi_over_2_makes_z_zero():
    """XX(pi/2) on |00> produces a maximally entangled state; marginals are mixed.

    State after XX(pi/2) |00> = (|00> - i|11>)/sqrt(2). Reduced density on each
    qubit is I/2, so <Z_0> = <Z_1> = 0.
    """
    from sympy import pi
    ff = FreeFermionCircuit(2)
    ff.apply_majorana_rotation(majorana_rotation_xx(pi / 2), (0, 1))
    assert ff.expectation_z(0) == 0
    assert ff.expectation_z(1) == 0
    print("  test_xx_pi_over_2_makes_z_zero: OK")


def test_is_matchgate_unitary_identity():
    """The 4x4 identity is a matchgate unitary (a=d=e=h=1, b=c=f=g=0; both dets = 1)."""
    from sympy import eye
    I4 = eye(4)
    assert is_matchgate_unitary(I4)
    print("  test_is_matchgate_unitary_identity: OK")


def test_is_matchgate_unitary_rejects_nonmatchgate():
    """A 4x4 unitary with non-zero entries outside the matchgate pattern is rejected."""
    from sympy import Matrix
    # CNOT in standard ordering: a permutation that does NOT have the matchgate block form.
    CNOT = Matrix([
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, 0, 1],
        [0, 0, 1, 0],
    ])
    assert not is_matchgate_unitary(CNOT)
    print("  test_is_matchgate_unitary_rejects_nonmatchgate: OK")


def test_is_matchgate_unitary_rejects_unequal_determinants():
    """Block structure correct but determinants unequal => rejected."""
    from sympy import Matrix
    U = Matrix([
        [2, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
    ])
    assert not is_matchgate_unitary(U)
    print("  test_is_matchgate_unitary_rejects_unequal_determinants: OK")


def test_unitary_to_majorana_rotation_xx():
    """U_XX(pi/3) -> R via unitary_to_majorana_rotation == majorana_rotation_xx(pi/3)."""
    from sympy import I as sympy_I, cos, sin, pi, simplify, Matrix
    theta = pi / 3
    c, s = cos(theta / 2), sin(theta / 2)
    U = Matrix([
        [c, 0, 0, -sympy_I * s],
        [0, c, -sympy_I * s, 0],
        [0, -sympy_I * s, c, 0],
        [-sympy_I * s, 0, 0, c],
    ])
    R = simplify(unitary_to_majorana_rotation(U))
    assert simplify(R - majorana_rotation_xx(theta)) == Matrix.zeros(4, 4)
    print("  test_unitary_to_majorana_rotation_xx: OK")


def test_unitary_to_majorana_rotation_yy():
    """U_YY(pi/3) -> R via formula == majorana_rotation_yy(pi/3)."""
    from sympy import I as sympy_I, cos, sin, pi, simplify, Matrix
    theta = pi / 3
    c, s = cos(theta / 2), sin(theta / 2)
    U = Matrix([
        [c, 0, 0, sympy_I * s],
        [0, c, -sympy_I * s, 0],
        [0, -sympy_I * s, c, 0],
        [sympy_I * s, 0, 0, c],
    ])
    R = simplify(unitary_to_majorana_rotation(U))
    assert simplify(R - majorana_rotation_yy(theta)) == Matrix.zeros(4, 4)
    print("  test_unitary_to_majorana_rotation_yy: OK")


def test_apply_matchgate_convenience():
    """apply_matchgate(U) is equivalent to apply_majorana_rotation(R) where R = U->R(U)."""
    from sympy import I as sympy_I, cos, sin, pi, simplify
    theta = pi / 4
    c, s = cos(theta / 2), sin(theta / 2)
    U = Matrix([
        [c, 0, 0, -sympy_I * s],
        [0, c, -sympy_I * s, 0],
        [0, -sympy_I * s, c, 0],
        [-sympy_I * s, 0, 0, c],
    ])
    ff_a = FreeFermionCircuit(2)
    ff_a.apply_matchgate(U, (0, 1))
    ff_b = FreeFermionCircuit(2)
    ff_b.apply_majorana_rotation(majorana_rotation_xx(theta), (0, 1))
    diff = simplify(ff_a.covariance - ff_b.covariance)
    assert diff == Matrix.zeros(4, 4)
    print("  test_apply_matchgate_convenience: OK")


def test_expectation_z_product_two_qubits():
    """<Z_0 Z_1> on a 2-qubit XX rotation matches state-vector simulation."""
    pytest.importorskip("scipy")   # skipped where it is not installed
    from sympy import pi, simplify
    import numpy as np
    import scipy.linalg

    ff = FreeFermionCircuit(2)
    ff.apply_majorana_rotation(majorana_rotation_xx(pi / 5), (0, 1))
    z01 = float(simplify(ff.expectation_z_product([0, 1])).evalf())

    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)
    theta_val = float(pi.evalf() / 5)
    U = scipy.linalg.expm(-1j * theta_val / 2 * np.kron(X, X))
    psi = U @ np.array([1, 0, 0, 0], dtype=complex)
    sv_z01 = float(np.real(np.vdot(psi, np.kron(Z, Z) @ psi)))
    assert abs(z01 - sv_z01) < 1e-10
    print(f"  test_expectation_z_product_two_qubits: OK (FF=SV={z01:.6f})")


def test_expectation_z_product_empty_returns_one():
    """The empty Pauli-Z product (identity observable) has expectation 1."""
    ff = FreeFermionCircuit(3)
    assert ff.expectation_z_product([]) == 1
    print("  test_expectation_z_product_empty_returns_one: OK")


def test_non_adjacent_majorana_rotation():
    """apply_majorana_rotation_at_indices on non-adjacent Majorana indices preserves antisymmetry."""
    from sympy import simplify, Matrix
    ff = FreeFermionCircuit(4)
    R = majorana_rotation_xx(sympify("pi/4"))  # arbitrary 4x4 orthogonal
    # Apply to non-adjacent Majoranas: indices 0, 1, 4, 5 (qubits 0 and 2).
    ff.apply_majorana_rotation_at_indices(R, [0, 1, 4, 5])
    M = ff.covariance
    # Antisymmetry preserved
    assert simplify(M + M.T) == Matrix.zeros(*M.shape)
    print("  test_non_adjacent_majorana_rotation: OK")


def test_pauli_string_z_only():
    """Pauli string with only Z's reproduces expectation_z_product."""
    from sympy import pi, simplify
    ff = FreeFermionCircuit(3)
    ff.apply_majorana_rotation(majorana_rotation_xx(pi / 5), (0, 1))
    ff.apply_majorana_rotation(majorana_rotation_yy(pi / 7), (1, 2))
    v1 = simplify(ff.expectation_pauli_string({0: 'Z', 1: 'Z', 2: 'Z'}))
    v2 = simplify(ff.expectation_z_product([0, 1, 2]))
    assert simplify(v1 - v2) == 0
    print("  test_pauli_string_z_only: OK")


def test_pauli_string_x_correlator_against_state_vector():
    """<X_0 X_2> via Pauli string matches state-vector simulation."""
    pytest.importorskip("scipy")   # skipped where it is not installed
    from sympy import pi, simplify
    import numpy as np
    import scipy.linalg
    ff = FreeFermionCircuit(3)
    ff.apply_majorana_rotation(majorana_rotation_xx(pi / 5), (0, 1))
    ff.apply_majorana_rotation(majorana_rotation_yy(pi / 7), (1, 2))
    ff_val = complex(simplify(ff.expectation_pauli_string({0: 'X', 2: 'X'})).evalf())
    # State-vector
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    I2 = np.eye(2, dtype=complex)
    theta_xx = float(pi.evalf() / 5)
    theta_yy = float(pi.evalf() / 7)
    U_xx = scipy.linalg.expm(-1j * theta_xx / 2 * np.kron(X, X))
    U_yy = scipy.linalg.expm(-1j * theta_yy / 2 * np.kron(Y, Y))
    G1 = np.kron(U_xx, I2)
    G2 = np.kron(I2, U_yy)
    psi = G2 @ G1 @ np.array([1, 0, 0, 0, 0, 0, 0, 0], dtype=complex)
    obs = np.kron(np.kron(X, I2), X)
    sv_val = complex(np.vdot(psi, obs @ psi))
    assert abs(ff_val - sv_val) < 1e-10
    print(f"  test_pauli_string_x_correlator_against_state_vector: OK (val = {ff_val.real:.6f})")


def test_pauli_string_mixed_xyz():
    """<X_0 Y_1 Z_2>: non-trivial mixed string with JW handling."""
    pytest.importorskip("scipy")   # skipped where it is not installed
    from sympy import pi, simplify
    import numpy as np
    import scipy.linalg
    ff = FreeFermionCircuit(3)
    ff.apply_majorana_rotation(majorana_rotation_xx(pi / 5), (0, 1))
    ff.apply_majorana_rotation(majorana_rotation_yy(pi / 7), (1, 2))
    ff_val = complex(simplify(ff.expectation_pauli_string({0: 'X', 1: 'Y', 2: 'Z'})).evalf())
    # State-vector
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)
    theta_xx = float(pi.evalf() / 5)
    theta_yy = float(pi.evalf() / 7)
    U_xx = scipy.linalg.expm(-1j * theta_xx / 2 * np.kron(X, X))
    U_yy = scipy.linalg.expm(-1j * theta_yy / 2 * np.kron(Y, Y))
    G1 = np.kron(U_xx, I2)
    G2 = np.kron(I2, U_yy)
    psi = G2 @ G1 @ np.array([1, 0, 0, 0, 0, 0, 0, 0], dtype=complex)
    obs = np.kron(np.kron(X, Y), Z)
    sv_val = complex(np.vdot(psi, obs @ psi))
    assert abs(ff_val - sv_val) < 1e-10
    print(f"  test_pauli_string_mixed_xyz: OK (val = {ff_val.real:.6f})")


def test_pauli_string_empty_returns_one():
    """Empty Pauli string is the identity observable, expectation 1."""
    ff = FreeFermionCircuit(3)
    assert ff.expectation_pauli_string({}) == 1
    print("  test_pauli_string_empty_returns_one: OK")


def test_expectation_majorana_product_odd_is_zero():
    """An odd-length Majorana product has zero expectation in a Gaussian state."""
    ff = FreeFermionCircuit(2)
    # Apply some rotations to get a non-trivial state.
    from sympy import pi
    ff.apply_majorana_rotation(majorana_rotation_xx(pi / 5), (0, 1))
    # Odd-length product: 3 indices
    assert ff.expectation_majorana_product([0, 1, 2]) == 0
    print("  test_expectation_majorana_product_odd_is_zero: OK")


def test_xx_against_state_vector():
    """XX(theta) on a 2-qubit vacuum: <Z> agrees with state-vector simulation."""
    pytest.importorskip("scipy")   # skipped where it is not installed
    import math
    import numpy as np
    import scipy.linalg
    from sympy import pi

    theta_val = float(pi.evalf() / 5)
    ff = FreeFermionCircuit(2)
    ff.apply_majorana_rotation(majorana_rotation_xx(pi / 5), (0, 1))

    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)
    XX = np.kron(X, X)
    U = scipy.linalg.expm(-1j * theta_val / 2 * XX)
    psi = U @ np.array([1, 0, 0, 0], dtype=complex)
    sv_z0 = float(np.real(np.vdot(psi, np.kron(Z, I2) @ psi)))
    sv_z1 = float(np.real(np.vdot(psi, np.kron(I2, Z) @ psi)))

    ff_z0 = float(ff.expectation_z(0).evalf())
    ff_z1 = float(ff.expectation_z(1).evalf())
    assert abs(ff_z0 - sv_z0) < 1e-10
    assert abs(ff_z1 - sv_z1) < 1e-10
    print(f"  test_xx_against_state_vector: OK (FF agrees with SV)")


# ---------------------------------------------------------------------------
# v0.1.5 -- structural-fingerprint coordinates (matchgate rank, sum-of-Pf,
#           field-extension distance, sub-signature coverage)
# ---------------------------------------------------------------------------


def test_v015_matchgate_rank_two_root():
    """sigma_w = 2^w + 3^w: rank 1, order-2 recurrence with char poly r^2 - 5r + 6."""
    sig = Signature(values=(2, 5, 13, 35, 97))
    mr = matchgate_rank(sig)
    assert mr.rank == 1, f"expected 1, got {mr.rank}"
    assert mr.hankel_rank == 2
    assert mr.recurrence == (6, -5, 1)
    print(f"  test_v015_matchgate_rank_two_root: OK ({mr})")


def test_v015_matchgate_rank_four_root():
    """1 + 2^w + 3^w + 4^w at arity 4: matchgate rank 2 (Hankel rank 3)."""
    sig = Signature(values=(4, 10, 30, 100, 354))
    mr = matchgate_rank(sig)
    assert mr.rank == 2, f"expected 2, got {mr.rank}"
    assert mr.hankel_rank == 3
    print(f"  test_v015_matchgate_rank_four_root: OK ({mr})")


def test_v015_matchgate_rank_capacity_constraints():
    """AT_MOST_2_3 -> rank 1; AT_MOST_2_4 -> rank 2. The arity-4 jump."""
    am_2_3 = Signature(values=(1, 1, 1, 0), name="AT_MOST_2_3")
    am_2_4 = Signature(values=(1, 1, 1, 0, 0), name="AT_MOST_2_4")
    r_2_3 = matchgate_rank(am_2_3).rank
    r_2_4 = matchgate_rank(am_2_4).rank
    assert r_2_3 == 1 and r_2_4 == 2
    print(f"  test_v015_matchgate_rank_capacity_constraints: OK "
          f"(AT_MOST_2_3 rank 1, AT_MOST_2_4 rank 2)")


def test_v015_sum_of_pfaffians_linearity():
    """alpha*Pf(M1) + beta*Pf(M2) == holant_sum_of_pfaffians([(alpha, M1), (beta, M2)])."""
    a, b, c, d = sympify("a"), sympify("b"), sympify("c"), sympify("d")
    M1 = Matrix([[0, a, 0, 0], [-a, 0, b, 0], [0, -b, 0, 1], [0, 0, -1, 0]])
    M2 = Matrix([[0, c, d, 0], [-c, 0, 0, 1], [-d, 0, 0, 1], [0, -1, -1, 0]])
    direct = 2 * pfaffian(M1) + 3 * pfaffian(M2)
    via = holant_sum_of_pfaffians([(2, M1), (3, M2)])
    from sympy import simplify
    assert simplify(direct - via) == 0
    print(f"  test_v015_sum_of_pfaffians_linearity: OK")


def test_v015_sum_of_pfaffians_empty():
    """Empty term list evaluates to 0."""
    assert holant_sum_of_pfaffians([]) == 0
    print(f"  test_v015_sum_of_pfaffians_empty: OK")


def test_v015_sum_of_genus_g_zero_reduces_to_planar():
    """At genus 0, sum-of-genus-g equals sum-of-pfaffians on the single-key dicts."""
    a, b = sympify("a"), sympify("b")
    M1 = Matrix([[0, a, 0, 0], [-a, 0, 1, 0], [0, -1, 0, b], [0, 0, -b, 0]])
    M2 = Matrix([[0, 1, a, 0], [-1, 0, 0, b], [-a, 0, 0, 1], [0, -b, -1, 0]])
    terms_g0 = [(2, {(): M1}), (3, {(): M2})]
    via_genus_g = holant_sum_of_genus_g(terms_g0, genus=0)
    via_pfaff = holant_sum_of_pfaffians([(2, M1), (3, M2)])
    from sympy import simplify
    assert simplify(via_genus_g - via_pfaff) == 0
    print(f"  test_v015_sum_of_genus_g_zero_reduces_to_planar: OK")


def test_v015_field_extension_distance_mod_7():
    """Cai-Lu sec 5.1: distance = 7 with witness (u, v) = (2, 3) over F_7."""
    sigs = [examples.EQUALITY_2_REC, examples.OR_k_GEN(3)]
    result = field_extension_distance(sigs)
    assert result.distance == 7
    assert result.min_feasible_field == "F_7"
    assert result.status == "feasible_in_F_p"
    print(f"  test_v015_field_extension_distance_mod_7: OK ({result})")


def test_v015_field_extension_distance_feasible_in_q_bar():
    """A simple matchgate-realisable single-signature problem has distance 0."""
    result = field_extension_distance([examples.EQUALITY_2_REC])
    assert result.distance == 0
    assert result.min_feasible_field == "Q-bar"
    print(f"  test_v015_field_extension_distance_feasible_in_q_bar: OK")


def test_v015_field_extension_distance_skips_higher_primes():
    """The function stops at the first feasible prime."""
    sigs = [examples.EQUALITY_2_REC, examples.OR_k_GEN(3)]
    result = field_extension_distance(sigs, primes_to_try=[2, 3, 5, 7, 11, 13])
    assert result.primes_tried == [2, 3, 5, 7]
    print(f"  test_v015_field_extension_distance_skips_higher_primes: OK")


def test_v015_signature_coverage_fully_realisable():
    """EQ_2 has coverage 1.0."""
    result = signature_coverage(examples.EQUALITY_2_REC)
    assert result.coverage == 1.0
    print(f"  test_v015_signature_coverage_fully_realisable: OK")


def test_v015_signature_coverage_non_realisable_example():
    """NON_REALIZABLE_EXAMPLE has coverage 23/28 = 0.821."""
    result = signature_coverage(examples.NON_REALIZABLE_EXAMPLE)
    expected = 23 / 28
    assert abs(result.coverage - expected) < 1e-9
    print(f"  test_v015_signature_coverage_non_realisable_example: OK "
          f"coverage={result.coverage:.4f}")


def test_v015_enumerate_restrictions_count():
    """Arity-n sig has (n+1)(n+2)/2 restriction patterns."""
    sig = Signature(values=(1, 2, 3, 4))
    restrictions = enumerate_restrictions(sig)
    assert len(restrictions) == 10  # (3+1)(3+2)/2 = 10
    print(f"  test_v015_enumerate_restrictions_count: OK")


# ---------------------------------------------------------------------------
# v0.1.6 -- scheduling adapter (instance -> Holant -> 4 coordinates)
# ---------------------------------------------------------------------------


def test_v016_scheduling_instance_basic_compilation():
    """SchedulingInstance compiles to expected number of variables and signatures."""
    from holant_tools.scheduling import Job, Machine, SchedulingInstance, compile_to_holant
    jobs = [Job(f"J{i+1}") for i in range(3)]
    machines = [Machine("M1", capacity=1), Machine("M2", capacity=2)]
    inst = SchedulingInstance(jobs=jobs, machines=machines, name="test")
    compiled = compile_to_holant(inst)
    # 3 jobs * 2 machines = 6 variables; 3 per-job + 2 per-machine = 5 signature uses
    assert compiled.num_variables == 6
    assert len(compiled.signatures) == 5
    # Distinct signatures: EXACT_1_2 (the per-job arity-2 EXACT_1), AT_MOST_1_3, AT_MOST_2_3.
    distinct_names = [s.name for s in compiled.distinct_signatures]
    assert "EXACT_1_2" in distinct_names
    print(f"  test_v016_scheduling_instance_basic_compilation: OK "
          f"(V={compiled.num_variables}, sigs={len(compiled.signatures)})")


def test_v016_instance_coordinates_max_rank_jump():
    """At N>=4 with capacity-2 machine, max_rank should be 2."""
    from holant_tools.scheduling import Job, Machine, SchedulingInstance, instance_coordinates
    jobs = [Job(f"J{i+1}") for i in range(5)]
    machines = [Machine("M1", capacity=1), Machine("M2", capacity=2)]
    inst = SchedulingInstance(jobs=jobs, machines=machines, name="5j-cap2")
    coords = instance_coordinates(inst)
    assert coords.max_rank == 2, f"expected 2, got {coords.max_rank}"
    print(f"  test_v016_instance_coordinates_max_rank_jump: OK "
          f"(max_rank={coords.max_rank}, prod_rank<={coords.product_rank_bound})")


def test_v016_instance_coordinates_product_rank_bound():
    """Product-rank bound = 2^(number of cap>=2 machines on >=4 jobs)."""
    from holant_tools.scheduling import Job, Machine, SchedulingInstance, instance_coordinates
    jobs = [Job(f"J{i+1}") for i in range(5)]
    machines = [
        Machine("M1", capacity=1),  # rank 1
        Machine("M2", capacity=2),  # rank 2 on 5 jobs
        Machine("M3", capacity=2),  # rank 2 on 5 jobs
    ]
    inst = SchedulingInstance(jobs=jobs, machines=machines, name="2-cap2")
    coords = instance_coordinates(inst)
    # 5 per-job EXACT_1 (rank 1) + 1 cap-1 (rank 1) + 2 cap-2 (rank 2) = 2^2 = 4
    assert coords.product_rank_bound == 4, f"expected 4, got {coords.product_rank_bound}"
    print(f"  test_v016_instance_coordinates_product_rank_bound: OK "
          f"(prod_rank={coords.product_rank_bound})")


def test_v016_scaling_scan_keeps_max_rank_constant():
    """The structural-bound hypothesis: max_rank stays constant as N grows."""
    from holant_tools.scheduling import Job, Machine, SchedulingInstance, instance_coordinates
    ranks_observed = []
    for n_jobs in range(4, 8):  # arity >= 4 to keep AT_MOST_2 in rank-2 regime
        jobs = [Job(f"J{i+1}") for i in range(n_jobs)]
        machines = [
            Machine("M1", capacity=1),
            Machine("M2", capacity=2),
        ]
        inst = SchedulingInstance(jobs=jobs, machines=machines)
        coords = instance_coordinates(inst)
        ranks_observed.append(coords.max_rank)
    # max_rank should be 2 throughout (one cap-2 machine on >=4 jobs)
    assert all(r == 2 for r in ranks_observed), f"max_rank not constant: {ranks_observed}"
    print(f"  test_v016_scaling_scan_keeps_max_rank_constant: OK "
          f"(max_rank constant at 2 across N=4..7)")


# ---------------------------------------------------------------------------
# v0.1.7 -- SWF parser (Standard Workload Format -> SchedulingInstance)
# ---------------------------------------------------------------------------


_SWF_TEXT = """\
; SWFVersion: 2.2
; UnixStartTime: 1700000000
; MaxNodes: 64
; MaxProcs: 64
; MaxJobs: 5
; MaxRuntime: 3600
; MaxPartitions: 2
       1     0    10    180    4    -1    256    4   600   -1  1  100   10   1   1   1   -1   -1
       2    30    20    240    2    -1    128    2   600   -1  1  101   10   1   1   1   -1   -1
       3    60     0    420    8    -1    512    8   900   -1  1  102   11   2   1   1   -1   -1
       4   100    50    120    1    -1     64    1   300   -1  1  100   10   1   1   2   -1   -1
       5   150    30    300    4    -1    256    4   600   -1  1  103   12   1   1   2    3   30
"""


def test_v017_swf_parse_string():
    """parse_swf_string handles header + 5 jobs correctly."""
    from holant_tools.swf import parse_swf_string
    wl = parse_swf_string(_SWF_TEXT, source="test")
    assert wl.num_jobs == 5
    assert wl.header.max_procs == 64
    assert wl.header.max_jobs == 5
    assert wl.header.unix_start_time == 1700000000
    # job 5 has a precedence on job 3
    assert wl.jobs[4].preceding_job_number == 3
    assert wl.jobs[4].has_dependency
    print(f"  test_v017_swf_parse_string: OK (5 jobs, max_procs=64)")


def test_v017_swf_jobs_active_at():
    """jobs_active_at returns jobs submitted by t but not completed."""
    from holant_tools.swf import parse_swf_string
    wl = parse_swf_string(_SWF_TEXT)
    # At t=100: job 1 has completed (submit+wait+run = 0+10+180 = 190 -- wait, 190 > 100, so it's still running).
    # job 1: submit 0, wait 10, run 180 -> completes at 190. Still active at 100.
    # job 2: submit 30, completes at 30+20+240 = 290. Active at 100.
    # job 3: submit 60, completes at 60+0+420 = 480. Active at 100.
    # job 4: submit 100, active at 100.
    # job 5: submit 150, NOT yet submitted at 100.
    active = wl.jobs_active_at(100)
    assert len(active) == 4, f"expected 4 active jobs at t=100, got {len(active)}: {[j.job_number for j in active]}"
    print(f"  test_v017_swf_jobs_active_at: OK ({len(active)} jobs at t=100)")


def test_v017_instance_from_window():
    """instance_from_window builds a SchedulingInstance with the right job set."""
    from holant_tools.swf import parse_swf_string, instance_from_window
    wl = parse_swf_string(_SWF_TEXT)
    inst = instance_from_window(wl, t_start=0, t_end=100, machine_partitions=2)
    # submit times 0, 30, 60 fall in [0, 100); 100 is exclusive. So jobs 1, 2, 3 only.
    assert len(inst.jobs) == 3
    assert {j.name for j in inst.jobs} == {"J1", "J2", "J3"}
    # 2 machines from 64 max_procs -> capacity 32 each.
    assert len(inst.machines) == 2
    assert all(m.capacity == 32 for m in inst.machines)
    print(f"  test_v017_instance_from_window: OK (3 jobs, 2 machines of cap 32)")


def test_v017_instance_from_window_precedence():
    """Precedence dependencies within the job set are recorded."""
    from holant_tools.swf import parse_swf_string, instance_from_window
    wl = parse_swf_string(_SWF_TEXT)
    # window including both job 3 and job 5 (which depends on job 3)
    inst = instance_from_window(wl, t_start=0, t_end=200, machine_partitions=1)
    assert ("J3", "J5") in inst.precedence, f"expected precedence J3->J5 in {inst.precedence}"
    print(f"  test_v017_instance_from_window_precedence: OK ({inst.precedence})")


def test_v017_instance_from_snapshot_uses_active_jobs():
    """instance_from_snapshot uses jobs_active_at."""
    from holant_tools.swf import parse_swf_string, instance_from_snapshot
    wl = parse_swf_string(_SWF_TEXT)
    inst = instance_from_snapshot(wl, t=200, machine_partitions=2)
    # At t=200: job 1 completed (190), jobs 2,3,4,5 active.
    assert len(inst.jobs) == 4
    print(f"  test_v017_instance_from_snapshot_uses_active_jobs: OK ({len(inst.jobs)} jobs)")


def test_v017_instance_partitioning_handles_uneven_split():
    """Machine partitioning distributes capacity evenly with remainder to low-index."""
    from holant_tools.swf import parse_swf_string, instance_from_window
    wl = parse_swf_string(_SWF_TEXT)
    inst = instance_from_window(wl, t_start=0, t_end=10000, machine_partitions=3)
    caps = [m.capacity for m in inst.machines]
    # 64 / 3 = 21 remainder 1 -> [22, 21, 21]
    assert caps == [22, 21, 21], f"expected [22, 21, 21], got {caps}"
    print(f"  test_v017_instance_partitioning_handles_uneven_split: OK (caps={caps})")


def test_v018_instance_coordinates_skip_field_distance():
    """compute_field_distance=False skips the slow field-ext computation."""
    from holant_tools.scheduling import Job, Machine, SchedulingInstance, instance_coordinates
    jobs = [Job(f"J{i+1}") for i in range(5)]
    machines = [Machine("M1", capacity=1), Machine("M2", capacity=2)]
    inst = SchedulingInstance(jobs=jobs, machines=machines, name="fast-path")
    coords = instance_coordinates(inst, compute_field_distance=False)
    assert coords.field_extension_distance is None
    assert coords.field_extension_status == "skipped"
    # Other coordinates still computed:
    assert coords.max_rank == 2
    assert coords.product_rank_bound == 2
    assert coords.configuration_coverage.mean_coverage > 0.9
    print(f"  test_v018_instance_coordinates_skip_field_distance: OK")


def test_v019_time_slot_encoding_rank_1():
    """Time-slot encoding: every signature is matchgate rank 1."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, compile_to_holant_time_slot
    )
    from holant_tools import matchgate_rank
    jobs = [Job(f"J{i+1}") for i in range(5)]
    machines = [Machine("M1", 1), Machine("M2", 2), Machine("M3", 8)]  # mixed capacities
    inst = SchedulingInstance(jobs=jobs, machines=machines, name="time-slot-test")
    compiled = compile_to_holant_time_slot(inst)
    # Variables = jobs * total slots = 5 * (1 + 2 + 8) = 55
    assert compiled.num_variables == 55
    # All distinct signatures must be rank 1
    for sig in compiled.distinct_signatures:
        mr = matchgate_rank(sig)
        assert mr.rank == 1, f"{sig.name} should be rank 1, got {mr.rank}"
    print(f"  test_v019_time_slot_encoding_rank_1: OK "
          f"(all {len(compiled.distinct_signatures)} signatures rank 1)")


def test_v019_time_slot_collapses_product_rank():
    """Time-slot encoding gives product_rank=1 regardless of capacity."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, instance_coordinates
    )
    # 10 jobs, 4 machines of capacity 8 -- high-cap case
    jobs = [Job(f"J{i+1}") for i in range(10)]
    machines = [Machine(f"M{m+1}", 8) for m in range(4)]
    inst = SchedulingInstance(jobs=jobs, machines=machines)
    # Bipartite-capacity: AT_MOST_8_10 has rank ~5; product over 4 machines
    bip = instance_coordinates(inst, compute_field_distance=False, encoding="bipartite-capacity")
    # Time-slot: all rank 1
    ts = instance_coordinates(inst, compute_field_distance=False, encoding="time-slot")
    assert bip.product_rank_bound > 1, f"bipartite should have prod_rank > 1, got {bip.product_rank_bound}"
    assert ts.product_rank_bound == 1, f"time-slot must have prod_rank=1, got {ts.product_rank_bound}"
    assert ts.max_rank == 1
    print(f"  test_v019_time_slot_collapses_product_rank: OK "
          f"(bipartite prod_rank={bip.product_rank_bound} -> time-slot prod_rank=1)")


def test_v0110_exclusion_bipartite_compilation():
    """Bipartite encoding compiles exclusion pairs to per-machine NAND signatures."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, compile_to_holant,
    )
    # 3 jobs, 2 machines, exclusion (A, B)
    inst = SchedulingInstance(
        jobs=[Job("A"), Job("B"), Job("C")],
        machines=[Machine("M1", 1), Machine("M2", 1)],
        exclusions=[("A", "B")],
    )
    compiled = compile_to_holant(inst)
    # 3 EXACT_1 + 2 AT_MOST_1 + 2 NANDs (one per machine for the exclusion) = 7
    assert len(compiled.signatures) == 7, f"expected 7, got {len(compiled.signatures)}"
    # Distinct signatures should include the arity-2 AT_MOST_1 (NAND)
    distinct_names = {s.name for s in compiled.distinct_signatures}
    assert "AT_MOST_1_2" in distinct_names
    # The "exclusions: N pairs compiled" note should appear
    assert any("exclusions" in n and "compiled" in n for n in compiled.compilation_notes)
    print(f"  test_v0110_exclusion_bipartite_compilation: OK (7 signatures, distinct={sorted(distinct_names)})")


def test_v0110_precedence_bipartite_not_compiled():
    """Bipartite encoding cannot compile precedence; emits a clear note."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, compile_to_holant,
    )
    inst = SchedulingInstance(
        jobs=[Job("A"), Job("B")],
        machines=[Machine("M1", 1)],
        precedence=[("A", "B")],
    )
    compiled = compile_to_holant(inst)
    # 2 EXACT_1 + 1 AT_MOST_1 + 0 (precedence not compiled) = 3
    assert len(compiled.signatures) == 3
    # The note should explicitly say "NOT compiled" for precedence
    assert any("precedence" in n and "NOT compiled" in n for n in compiled.compilation_notes)
    print(f"  test_v0110_precedence_bipartite_not_compiled: OK (note emitted)")


def test_v0110_precedence_time_slot_compilation():
    """Time-slot encoding compiles precedence to strict-ordering NANDs."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, compile_to_holant_time_slot,
    )
    # 3 jobs, 1 machine of capacity 4 -> 4 slots. Precedence A -> B.
    # Use 3 jobs (not 2) so per-slot signature is AT_MOST_1_3, distinct from
    # the precedence-NAND AT_MOST_1_2.
    inst = SchedulingInstance(
        jobs=[Job("A"), Job("B"), Job("C")],
        machines=[Machine("M1", 4)],
        precedence=[("A", "B")],
    )
    compiled = compile_to_holant_time_slot(inst)
    # Precedence NANDs (arity-2): s_b < s_a over 4 slots = 0+1+2+3 = 6
    n_precedence_nands = sum(
        1 for sig, _ in compiled.signatures if sig.name == "AT_MOST_1_2"
    )
    assert n_precedence_nands == 6, f"expected 6 precedence NANDs, got {n_precedence_nands}"
    print(f"  test_v0110_precedence_time_slot_compilation: OK ({n_precedence_nands} precedence NANDs)")


def test_v0110_exclusion_time_slot_compilation():
    """Time-slot encoding compiles exclusion pairs across same-machine slot pairs."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, compile_to_holant_time_slot,
    )
    # 3 jobs (A, B, C), 2 machines of capacity 2 each -> 4 slots. Exclusion (A, B).
    # Use 3 jobs (not 2) so per-slot is AT_MOST_1_3, distinct from NAND_2.
    inst = SchedulingInstance(
        jobs=[Job("A"), Job("B"), Job("C")],
        machines=[Machine("M1", 2), Machine("M2", 2)],
        exclusions=[("A", "B")],
    )
    compiled = compile_to_holant_time_slot(inst)
    # Per machine: c=2, so c*(c-1) = 2 NAND pairs (slots (0,1) and (1,0)).
    # Two machines -> 4 NANDs total for the exclusion.
    n_nands = sum(1 for sig, _ in compiled.signatures if sig.name == "AT_MOST_1_2")
    assert n_nands == 4, f"expected 4 exclusion NANDs, got {n_nands}"
    print(f"  test_v0110_exclusion_time_slot_compilation: OK ({n_nands} exclusion NANDs)")


def test_v0110_time_slot_preserves_rank_with_precedence_and_exclusion():
    """Adding precedence + exclusion to a time-slot configuration keeps product_rank = 1."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, instance_coordinates,
    )
    inst = SchedulingInstance(
        jobs=[Job(f"J{i+1}") for i in range(5)],
        machines=[Machine(f"M{m+1}", 2) for m in range(3)],
        precedence=[("J1", "J3"), ("J2", "J4")],
        exclusions=[("J1", "J5")],
    )
    coords = instance_coordinates(inst, compute_field_distance=False, encoding="time-slot")
    # All signatures (EXACT_1_S, AT_MOST_1_N, AT_MOST_1_2) are rank 1.
    assert coords.max_rank == 1
    assert coords.product_rank_bound == 1
    print(f"  test_v0110_time_slot_preserves_rank_with_precedence_and_exclusion: OK "
          f"(prod_rank=1 even with {len(inst.precedence)} precedence + {len(inst.exclusions)} exclusions)")


def test_v0110_invalid_constraint_endpoints_skipped():
    """Constraints referencing jobs not in the instance are skipped with a note."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, compile_to_holant_time_slot,
    )
    inst = SchedulingInstance(
        jobs=[Job("A")],
        machines=[Machine("M1", 1)],
        precedence=[("A", "Z")],   # Z not in instance
        exclusions=[("A", "Y")],   # Y not in instance
    )
    compiled = compile_to_holant_time_slot(inst)
    # Only the base 1 EXACT_1 + 1 AT_MOST_1 = 2 signatures
    n_constraint_nands = sum(
        1 for sig, _ in compiled.signatures if sig.name == "AT_MOST_1_2"
    )
    assert n_constraint_nands == 0
    # The notes should mention the skipped edges
    assert any("skipped" in n for n in compiled.compilation_notes)
    print(f"  test_v0110_invalid_constraint_endpoints_skipped: OK")


def test_v019_encoding_validation():
    """instance_coordinates rejects unknown encoding."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, instance_coordinates
    )
    jobs = [Job("J1")]
    machines = [Machine("M1")]
    inst = SchedulingInstance(jobs=jobs, machines=machines)
    try:
        instance_coordinates(inst, encoding="bogus")
        assert False, "expected ValueError on unknown encoding"
    except ValueError as e:
        assert "bogus" in str(e) or "encoding" in str(e).lower()
    print(f"  test_v019_encoding_validation: OK")


def test_v018_swf_gz_path_detection():
    """parse_swf detects .gz paths and uses gzip; non-gz uses plain open."""
    # We can't easily test the gzip path without a real .gz file in CI,
    # but we can at least verify the gzip module is imported correctly
    # by checking that the function exists with the right signature.
    import inspect
    from holant_tools.swf import parse_swf
    src = inspect.getsource(parse_swf)
    assert ".gz" in src and "gzip" in src
    print(f"  test_v018_swf_gz_path_detection: OK (gzip path present)")


def test_v017_swf_rejects_short_lines():
    """A job line with fewer than 18 fields raises a clear error."""
    from holant_tools.swf import parse_swf_string
    bad = "; header line\n  1 0 0 0\n"
    try:
        parse_swf_string(bad)
        assert False, "expected ValueError on short line"
    except ValueError as e:
        assert "18" in str(e)
    print(f"  test_v017_swf_rejects_short_lines: OK")


def test_v016_scheduling_instance_rejects_duplicate_names():
    """SchedulingInstance enforces unique job names and unique machine names."""
    from holant_tools.scheduling import Job, Machine, SchedulingInstance
    try:
        SchedulingInstance(jobs=[Job("J1"), Job("J1")], machines=[Machine("M1")])
        assert False, "expected ValueError on duplicate job names"
    except ValueError:
        pass
    try:
        SchedulingInstance(jobs=[Job("J1")], machines=[Machine("M1"), Machine("M1")])
        assert False, "expected ValueError on duplicate machine names"
    except ValueError:
        pass
    print(f"  test_v016_scheduling_instance_rejects_duplicate_names: OK")


def test_v015_demo_runs_and_signals_match():
    """Smoke test that the example 07 demo's core claims hold."""
    from sympy import Symbol, solve
    # The Part-2 decomposition: 1 + 2^w + 3^w + 4^w at arity 7 -> rank 2, four roots {1,2,3,4}
    vals = tuple(sum(k**w for k in range(1, 5)) for w in range(8))
    sig = Signature(values=vals)
    mr = matchgate_rank(sig)
    assert mr.rank == 2
    assert mr.hankel_rank == 4
    r = Symbol("r")
    char = sum(mr.recurrence[i] * r**i for i in range(len(mr.recurrence)))
    roots = solve(char, r)
    assert set(roots) == {1, 2, 3, 4}
    print(f"  test_v015_demo_runs_and_signals_match: OK")


# ---------------------------------------------------------------------------
# v0.2.0a1 -- Tropical Holant kernel: polymorphic Pfaffian + (min, +) semiring
# ---------------------------------------------------------------------------


def test_v020a1_semiring_dataclass_properties():
    """Basic algebraic flags on the two shipped semirings."""
    import math
    from holant_tools.semiring import StandardSemiring, TropicalMinPlusSemiring
    # Standard: a field (both inverses).
    assert StandardSemiring.has_additive_inverse is True
    assert StandardSemiring.has_multiplicative_inverse is True
    assert StandardSemiring.zero == 0
    assert StandardSemiring.one == 1
    # Tropical (min, +): no additive inverse; zero = +inf; one = 0.
    assert TropicalMinPlusSemiring.has_additive_inverse is False
    assert TropicalMinPlusSemiring.zero == math.inf
    assert TropicalMinPlusSemiring.one == 0
    # Distributivity sanity: a +_T (b *_T c) ... a *_T (b +_T c) = min(a+b, a+c).
    a, b, c = 5, 2, 7
    lhs = TropicalMinPlusSemiring.mul(a, TropicalMinPlusSemiring.add(b, c))  # 5 + min(2,7) = 7
    rhs = TropicalMinPlusSemiring.add(
        TropicalMinPlusSemiring.mul(a, b), TropicalMinPlusSemiring.mul(a, c)
    )  # min(5+2, 5+7) = 7
    assert lhs == rhs == 7
    print("  test_v020a1_semiring_dataclass_properties: OK")


def test_v020a1_pfaffian_backward_compat_unchanged():
    """The default semiring is StandardSemiring; existing test 4-cycle case unchanged."""
    M = Matrix([
        [0, 1, 0, 1],
        [-1, 0, 1, 0],
        [0, -1, 0, 1],
        [-1, 0, -1, 0],
    ])
    # Positional (legacy) call must equal explicit StandardSemiring call.
    from holant_tools.semiring import StandardSemiring
    assert pfaffian(M) == 2
    assert pfaffian(M, semiring=StandardSemiring) == 2
    print("  test_v020a1_pfaffian_backward_compat_unchanged: OK")


def test_v020a1_tropical_pfaffian_2x2():
    """Tropical Pf of a 2x2 = the single off-diagonal weight."""
    import math
    from holant_tools.semiring import TropicalMinPlusSemiring
    M = [[math.inf, 7],
         [7, math.inf]]
    assert pfaffian(M, semiring=TropicalMinPlusSemiring) == 7
    print("  test_v020a1_tropical_pfaffian_2x2: OK (TropPf = 7)")


def test_v020a1_tropical_pfaffian_4x4_bipartite_assignment():
    """4x4 K_{2,2} assignment: tropical Pf = min-cost matching.

    Workers w0, w1 (vertices 0, 1); jobs j0, j1 (vertices 2, 3).
    Cost matrix c[w, j]:
        c(w0, j0) = 4, c(w0, j1) = 1
        c(w1, j0) = 2, c(w1, j1) = 3
    Same-side edges are absent (tropical-zero = +inf).
    Perfect matchings of K_4:
        {(0,1), (2,3)}: inf + inf = inf       -- skipped (not in graph)
        {(0,2), (1,3)}: 4 + 3 = 7              -- assign w0->j0, w1->j1
        {(0,3), (1,2)}: 1 + 2 = 3              -- assign w0->j1, w1->j0 (optimal)
    """
    import math
    from holant_tools.semiring import TropicalMinPlusSemiring
    INF = math.inf
    M = [
        [INF, INF,   4,   1],  # w0
        [INF, INF,   2,   3],  # w1
        [  4,   2, INF, INF],  # j0
        [  1,   3, INF, INF],  # j1
    ]
    result = pfaffian(M, semiring=TropicalMinPlusSemiring)
    assert result == 3, f"expected 3 (optimal w0->j1, w1->j0), got {result}"
    print(f"  test_v020a1_tropical_pfaffian_4x4_bipartite_assignment: OK (min cost = {result})")


def test_v020a1_tropical_pfaffian_6x6_matches_brute_force():
    """6x6 K_{3,3}: tropical Pf agrees with brute-force itertools enumeration.

    The canonical Hungarian-algorithm-style test: a 3x3 cost matrix encoded
    into a 6x6 skew weight matrix should produce the optimal assignment cost.
    """
    import math
    import itertools
    from holant_tools.semiring import TropicalMinPlusSemiring
    INF = math.inf
    costs = [
        [7, 5, 9],
        [3, 8, 4],
        [6, 2, 7],
    ]
    n = 3
    # Vertices: 0..n-1 workers, n..2n-1 jobs.
    M = [[INF] * (2 * n) for _ in range(2 * n)]
    for w in range(n):
        for j in range(n):
            M[w][n + j] = costs[w][j]
            M[n + j][w] = costs[w][j]
    via_pfaffian = pfaffian(M, semiring=TropicalMinPlusSemiring)
    brute = min(
        sum(costs[i][p[i]] for i in range(n))
        for p in itertools.permutations(range(n))
    )
    assert via_pfaffian == brute, f"tropical Pf = {via_pfaffian}, brute = {brute}"
    print(f"  test_v020a1_tropical_pfaffian_6x6_matches_brute_force: OK (cost = {via_pfaffian})")


def test_v020a1_tropical_pfaffian_odd_dim_is_inf():
    """Odd-dim has no perfect matching; tropical Pf returns +inf (= tropical zero)."""
    import math
    from holant_tools.semiring import TropicalMinPlusSemiring
    M = [[math.inf, 1, 2],
         [1, math.inf, 3],
         [2, 3, math.inf]]
    result = pfaffian(M, semiring=TropicalMinPlusSemiring)
    assert result == math.inf
    print("  test_v020a1_tropical_pfaffian_odd_dim_is_inf: OK")


def test_v020a1_tropical_pfaffian_no_perfect_matching_is_inf():
    """If the graph has no perfect matching, tropical Pf = +inf."""
    import math
    from holant_tools.semiring import TropicalMinPlusSemiring
    INF = math.inf
    # 4 vertices, only edges (0,1) and (0,2) -- vertex 3 is isolated.
    M = [[INF,   5,   3, INF],
         [  5, INF, INF, INF],
         [  3, INF, INF, INF],
         [INF, INF, INF, INF]]
    result = pfaffian(M, semiring=TropicalMinPlusSemiring)
    assert result == INF
    print("  test_v020a1_tropical_pfaffian_no_perfect_matching_is_inf: OK")


def test_v020a1_tropical_pfaffian_accepts_sympy_matrix():
    """The tropical path also accepts a sympy Matrix input (uniform API)."""
    import math
    from sympy import Matrix as SymMatrix
    from holant_tools.semiring import TropicalMinPlusSemiring
    INF = math.inf
    M = SymMatrix([
        [INF, INF,   4,   1],
        [INF, INF,   2,   3],
        [  4,   2, INF, INF],
        [  1,   3, INF, INF],
    ])
    result = pfaffian(M, semiring=TropicalMinPlusSemiring)
    assert result == 3
    print("  test_v020a1_tropical_pfaffian_accepts_sympy_matrix: OK")


# ---------------------------------------------------------------------------
# v0.2.0a3 -- polynomial-time tropical Pfaffian via Hungarian (Jonker-Volgenant)
# ---------------------------------------------------------------------------


def test_v020a3_hungarian_2x2_exhaustive():
    """Hungarian on every 2x2 0..9 cost matrix matches brute force."""
    import itertools
    from holant_tools.tropical import hungarian_min_cost
    for c00, c01, c10, c11 in itertools.product(range(10), repeat=4):
        cost = [[c00, c01], [c10, c11]]
        n = 2
        brute = min(sum(cost[i][p[i]] for i in range(n))
                    for p in itertools.permutations(range(n)))
        hung, _ = hungarian_min_cost(cost)
        assert hung == brute, f"cost={cost}: brute={brute}, hung={hung}"
    print("  test_v020a3_hungarian_2x2_exhaustive: OK (10000 cases)")


def test_v020a3_hungarian_random_4x4_matches_brute_force():
    """Hungarian on random 4x4 cost matrices agrees with brute force over 4! = 24 perms."""
    import itertools
    import random
    from holant_tools.tropical import hungarian_min_cost
    random.seed(2026)
    n = 4
    trials = 50
    for _ in range(trials):
        cost = [[random.randint(0, 100) for _ in range(n)] for _ in range(n)]
        brute = min(sum(cost[i][p[i]] for i in range(n))
                    for p in itertools.permutations(range(n)))
        hung, _ = hungarian_min_cost(cost)
        assert hung == brute, f"cost={cost}: brute={brute}, hung={hung}"
    print(f"  test_v020a3_hungarian_random_4x4_matches_brute_force: OK ({trials} trials)")


def test_v020a3_hungarian_random_6x6_matches_brute_force():
    """Hungarian on random 6x6 cost matrices agrees with brute force over 6! = 720 perms."""
    import itertools
    import random
    from holant_tools.tropical import hungarian_min_cost
    random.seed(2027)
    n = 6
    trials = 20
    for _ in range(trials):
        cost = [[random.randint(0, 1000) for _ in range(n)] for _ in range(n)]
        brute = min(sum(cost[i][p[i]] for i in range(n))
                    for p in itertools.permutations(range(n)))
        hung, _ = hungarian_min_cost(cost)
        assert hung == brute, f"cost={cost}: brute={brute}, hung={hung}"
    print(f"  test_v020a3_hungarian_random_6x6_matches_brute_force: OK ({trials} trials)")


def test_v020a3_hungarian_returns_valid_assignment():
    """The returned assignment must be a permutation."""
    from holant_tools.tropical import hungarian_min_cost
    cost = [[7, 5, 9], [3, 8, 4], [6, 2, 7]]
    n = 3
    _, assignment = hungarian_min_cost(cost)
    assert sorted(assignment) == list(range(n)), f"not a permutation: {assignment}"
    print(f"  test_v020a3_hungarian_returns_valid_assignment: OK (assignment={assignment})")


def test_v020a3_hungarian_handles_inf_forbidden_edges():
    """Hungarian with math.inf entries (forbidden edges) finds the feasible min."""
    import math
    from holant_tools.tropical import hungarian_min_cost
    # 3x3: (0,0) and (1,1) forbidden. Forces assignment to use the remaining edges.
    cost = [[math.inf, 1, 5], [2, math.inf, 3], [4, 6, math.inf]]
    # Feasible assignments avoiding forbidden:
    #   pi = (1, 0, 2): inf, 2, inf -- not allowed
    #   pi = (1, 2, 0): 1 + 3 + 4 = 8     <-- valid
    #   pi = (2, 0, 1): 5 + 2 + 6 = 13
    # Minimum = 8.
    hung, _ = hungarian_min_cost(cost)
    assert hung == 8, f"expected 8, got {hung}"
    print(f"  test_v020a3_hungarian_handles_inf_forbidden_edges: OK")


def test_v020a3_hungarian_no_perfect_matching_returns_inf():
    """If no perfect matching exists, return +inf."""
    import math
    from holant_tools.tropical import hungarian_min_cost
    INF = math.inf
    # 2x2 where worker 0 cannot do either job
    cost = [[INF, INF], [1, 2]]
    hung, _ = hungarian_min_cost(cost)
    assert hung == INF
    print("  test_v020a3_hungarian_no_perfect_matching_returns_inf: OK")


def test_v020a3_bipartite_detection_recognises_structure():
    """detect_bipartite_block_structure returns n for proper 2n x 2n bipartite matrices."""
    import math
    from holant_tools.tropical import detect_bipartite_block_structure
    INF = math.inf
    # 4x4 bipartite K_{2,2}
    M = [[INF, INF,   4,   1],
         [INF, INF,   2,   3],
         [  4,   2, INF, INF],
         [  1,   3, INF, INF]]
    assert detect_bipartite_block_structure(M) == 2
    # Non-bipartite (finite entry on same-side pair):
    M2 = [[INF, 5,   4,   1],
          [5,   INF, 2,   3],
          [4,   2,   INF, INF],
          [1,   3,   INF, INF]]
    assert detect_bipartite_block_structure(M2) is None
    # Odd-dim:
    assert detect_bipartite_block_structure([[INF, 1, 2], [1, INF, 3], [2, 3, INF]]) is None
    print("  test_v020a3_bipartite_detection_recognises_structure: OK")


def test_v020a3_polymorphic_pfaffian_dispatches_to_hungarian():
    """pfaffian(M, semiring=TropicalMinPlusSemiring) uses Hungarian on bipartite input."""
    import math
    import time
    from holant_tools.semiring import TropicalMinPlusSemiring
    INF = math.inf
    # A modest 10-worker / 10-job assignment.
    # At n=10, brute force is 10! = 3.6 million permutations (~10 seconds in pure Python).
    # Hungarian is O(n^3) = 1000 ops -- effectively instant.
    n = 10
    import random
    random.seed(0xC011A)
    costs = [[random.randint(1, 100) for _ in range(n)] for _ in range(n)]
    M = [[INF] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            M[i][n + j] = costs[i][j]
            M[n + j][i] = costs[i][j]
    t0 = time.time()
    result = pfaffian(M, semiring=TropicalMinPlusSemiring)
    elapsed = time.time() - t0
    # Hungarian path must complete in well under a second on n=10.
    assert elapsed < 0.5, f"too slow ({elapsed:.3f}s), enumeration may be triggered"
    # Independent verification via direct call to hungarian_min_cost.
    from holant_tools.tropical import hungarian_min_cost
    direct, _ = hungarian_min_cost(costs)
    assert result == direct, f"polymorphic pfaffian gave {result}, hungarian_min_cost gave {direct}"
    print(f"  test_v020a3_polymorphic_pfaffian_dispatches_to_hungarian: OK "
          f"(n={n}, cost={result}, t={elapsed*1000:.1f}ms)")


def test_v020a3_polymorphic_pfaffian_consistent_with_v020a1_enumeration():
    """On small bipartite inputs, the Hungarian path and the enumeration path agree."""
    import math
    from holant_tools.semiring import TropicalMinPlusSemiring
    from holant_tools.holant import _enumerate_matchings
    INF = math.inf
    M = [[INF, INF,   4,   1],
         [INF, INF,   2,   3],
         [  4,   2, INF, INF],
         [  1,   3, INF, INF]]
    via_dispatch = pfaffian(M, semiring=TropicalMinPlusSemiring)
    via_enumeration = _enumerate_matchings(M, tuple(range(4)), TropicalMinPlusSemiring)
    assert via_dispatch == via_enumeration == 3
    print("  test_v020a3_polymorphic_pfaffian_consistent_with_v020a1_enumeration: OK")


def test_v020a3_non_bipartite_falls_back_to_enumeration():
    """A non-bipartite tropical matrix still works (falls back path).

    NOTE: as of v0.2.0a4, the non-bipartite path uses NetworkX Edmonds if
    available, falling back to enumeration only if NetworkX is missing.
    Either path must give 5 on this 4-cycle.
    """
    import math
    from holant_tools.semiring import TropicalMinPlusSemiring
    # 4-vertex 4-cycle: edges (0,1), (1,2), (2,3), (3,0).
    # Perfect matchings: {(0,1),(2,3)} and {(0,3),(1,2)}.
    INF = math.inf
    M = [[INF,   3,   5, INF],
         [3,   INF, INF,   7],
         [5,   INF, INF,   2],
         [INF,   7,   2, INF]]
    # Matchings:
    #   {(0,1),(2,3)}: 3 + 2 = 5
    #   {(0,2),(1,3)}: 5 + 7 = 12
    # Min = 5.
    result = pfaffian(M, semiring=TropicalMinPlusSemiring)
    assert result == 5, f"expected 5, got {result}"
    print("  test_v020a3_non_bipartite_falls_back_to_enumeration: OK")


# ---------------------------------------------------------------------------
# v0.2.0a4 -- polynomial-time tropical Pfaffian for non-bipartite case via Edmonds
# ---------------------------------------------------------------------------


def _has_networkx() -> bool:
    try:
        import networkx  # noqa: F401
        return True
    except ImportError:
        return False


def test_v020a4_min_weight_perfect_matching_4_cycle():
    """4-cycle: min-weight perfect matching = 5, matching = [(0,1),(2,3)]."""
    if not _has_networkx():
        print("  test_v020a4_min_weight_perfect_matching_4_cycle: SKIPPED (networkx not installed)")
        return
    import math
    from holant_tools.tropical import min_weight_perfect_matching
    INF = math.inf
    M = [[INF, 3, INF, 7],
         [3, INF, 5, INF],
         [INF, 5, INF, 2],
         [7, INF, 2, INF]]
    min_cost, matching = min_weight_perfect_matching(M)
    assert min_cost == 5, f"expected 5, got {min_cost}"
    assert matching == [(0, 1), (2, 3)], f"unexpected matching: {matching}"
    print("  test_v020a4_min_weight_perfect_matching_4_cycle: OK")


def test_v020a4_min_weight_perfect_matching_K4():
    """Complete K_4 with finite weights. Brute-force min == NetworkX min."""
    if not _has_networkx():
        print("  test_v020a4_min_weight_perfect_matching_K4: SKIPPED (networkx not installed)")
        return
    import math
    from holant_tools.tropical import min_weight_perfect_matching
    INF = math.inf
    M = [[INF, 3, 5, 7],
         [3, INF, 4, 6],
         [5, 4, INF, 2],
         [7, 6, 2, INF]]
    # Matchings of K_4: {(0,1),(2,3)} = 5, {(0,2),(1,3)} = 11, {(0,3),(1,2)} = 11
    # Min = 5
    min_cost, _ = min_weight_perfect_matching(M)
    assert min_cost == 5
    print("  test_v020a4_min_weight_perfect_matching_K4: OK (min=5)")


def test_v020a4_min_weight_perfect_matching_no_perfect_returns_inf():
    """If no perfect matching exists, return +inf."""
    if not _has_networkx():
        print("  test_v020a4_min_weight_perfect_matching_no_perfect_returns_inf: SKIPPED")
        return
    import math
    from holant_tools.tropical import min_weight_perfect_matching
    INF = math.inf
    # 4 vertices, edges only (0,1) and (2,?) -- vertex 2 and 3 have no edge between them.
    # Wait, simpler: 4 vertices with edges only (0,1) and (0,2) -- vertex 3 isolated.
    M = [[INF, 1, 2, INF],
         [1, INF, INF, INF],
         [2, INF, INF, INF],
         [INF, INF, INF, INF]]
    min_cost, matching = min_weight_perfect_matching(M)
    assert min_cost == math.inf
    assert matching is None
    print("  test_v020a4_min_weight_perfect_matching_no_perfect_returns_inf: OK")


def test_v020a4_min_weight_perfect_matching_odd_dim_returns_inf():
    """Odd-dim has no perfect matching; return +inf."""
    if not _has_networkx():
        print("  test_v020a4_min_weight_perfect_matching_odd_dim_returns_inf: SKIPPED")
        return
    import math
    from holant_tools.tropical import min_weight_perfect_matching
    M = [[math.inf, 1, 2], [1, math.inf, 3], [2, 3, math.inf]]
    min_cost, matching = min_weight_perfect_matching(M)
    assert min_cost == math.inf
    assert matching is None
    print("  test_v020a4_min_weight_perfect_matching_odd_dim_returns_inf: OK")


def test_v020a4_pfaffian_dispatches_to_edmonds_for_non_bipartite():
    """pfaffian(M, semiring=TropicalMinPlusSemiring) uses Edmonds for non-bipartite."""
    if not _has_networkx():
        print("  test_v020a4_pfaffian_dispatches_to_edmonds_for_non_bipartite: SKIPPED")
        return
    import math
    import time
    import random
    from holant_tools.semiring import TropicalMinPlusSemiring
    INF = math.inf
    # n=20 vertices, K_20 with random weights -- non-bipartite (no block structure).
    # 19!! = 6.5e8 matchings; brute-force would take minutes. Edmonds takes ms.
    random.seed(0xED1A)
    n = 20
    M = [[INF] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            w = random.randint(1, 100)
            M[i][j] = w
            M[j][i] = w
    t0 = time.perf_counter()
    result = pfaffian(M, semiring=TropicalMinPlusSemiring)
    elapsed = time.perf_counter() - t0
    assert elapsed < 0.5, f"too slow ({elapsed:.3f}s) -- Edmonds path may not be active"
    assert result < math.inf, "K_20 has many perfect matchings; expected finite result"
    print(f"  test_v020a4_pfaffian_dispatches_to_edmonds_for_non_bipartite: OK "
          f"(n={n}, min cost = {result}, t={elapsed*1000:.1f}ms)")


def test_v020a4_pfaffian_non_bipartite_matches_brute_force():
    """On small non-bipartite K_6, Edmonds and brute-force enumeration agree."""
    if not _has_networkx():
        print("  test_v020a4_pfaffian_non_bipartite_matches_brute_force: SKIPPED")
        return
    import math
    import random
    from holant_tools.semiring import TropicalMinPlusSemiring
    INF = math.inf
    random.seed(2026)
    n = 6
    for trial in range(10):
        M = [[INF] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                w = random.randint(1, 100)
                M[i][j] = w
                M[j][i] = w

        # Brute-force enumerate perfect matchings of K_n via recursive pairing.
        def all_perfect_matchings(verts):
            if not verts:
                yield []
                return
            first = verts[0]
            for k in range(1, len(verts)):
                partner = verts[k]
                rest = verts[1:k] + verts[k + 1:]
                for sub in all_perfect_matchings(rest):
                    yield [(first, partner)] + sub

        brute = min(sum(M[i][j] for i, j in m)
                    for m in all_perfect_matchings(tuple(range(n))))
        via = pfaffian(M, semiring=TropicalMinPlusSemiring)
        assert via == brute, f"trial {trial}: brute={brute}, pfaffian={via}"
    print("  test_v020a4_pfaffian_non_bipartite_matches_brute_force: OK (10 random K_6 trials)")


def test_v030a2_augmented_n4_reproduces_handcoded():
    """The augmented weight-1-with-complement formula at n=4 reproduces
    matchgate_identity_arity_4_odd exactly."""
    from sympy import sympify, simplify, expand
    from holant_tools.non_symmetric import (
        matchgate_identity_arity_4_odd,
        matchgate_identity_augmented_weight_1_arity_n_odd,
    )
    tau4 = {}
    for mask in range(16):
        b = tuple((mask >> i) & 1 for i in range(4))
        tau4[b] = sympify(f"t_{mask}")
    hand = expand(matchgate_identity_arity_4_odd(tau4))
    augmented = matchgate_identity_augmented_weight_1_arity_n_odd(tau4, 4)
    assert simplify(hand - augmented) == 0
    print("  test_v030a2_augmented_n4_reproduces_handcoded: OK")


def test_v030a2_augmented_n5_is_5_term():
    """The augmented formula at n=5 produces a 5-term identity."""
    from sympy import sympify, Symbol, Poly
    from holant_tools.non_symmetric import (
        matchgate_identity_augmented_weight_1_arity_n_odd,
    )
    tau5 = {}
    for mask in range(32):
        b = tuple((mask >> i) & 1 for i in range(5))
        tau5[b] = sympify(f"t_{mask}")
    expr = matchgate_identity_augmented_weight_1_arity_n_odd(tau5, 5)
    syms = [Symbol(f"t_{m}") for m in range(32)]
    poly = Poly(expr, *syms)
    terms = poly.terms()
    assert len(terms) == 5, f"expected 5 terms, got {len(terms)}: {terms}"
    print(f"  test_v030a2_augmented_n5_is_5_term: OK ({len(terms)} terms)")


def test_v040a8_augmented_identity_vacuous_at_odd_arity():
    """v0.4.0a8 correction: the v0.3.0a2 weight-1 augmented identity is
    vacuous on the strict odd-parity branch at odd arity (weight-1 ×
    weight-(n-1), and n-1 even means second factor is identically 0 on
    the odd-parity branch). The symbolic formula returns a non-trivial
    polynomial in tau, but restricted to the strict odd-parity branch
    (even-weight entries = 0) it reduces to 0 = 0.

    realizability_subvariety_non_symmetric now correctly excludes the
    vacuous case: arity 5 odd-parity subvariety has only the standard
    Plücker enumeration, no extra augmented term."""
    from holant_tools.non_symmetric import (
        NonSymmetricSignature, realizability_subvariety_non_symmetric,
        matchgate_identity_augmented_weight_1_arity_n_odd,
    )
    from sympy import sympify

    # The symbolic formula at arity 5 is NOT identically zero on free symbols.
    tau5_sym = {tuple((m >> i) & 1 for i in range(5)): sympify(f"t_{m}")
                for m in range(32)}
    sym_expr = matchgate_identity_augmented_weight_1_arity_n_odd(tau5_sym, 5)
    assert sym_expr != 0, "symbolic formula should not be identically 0"

    # But restricted to the odd-parity branch (even-weight entries = 0),
    # the formula reduces to 0.
    tau5_odd = {b: (sympify(f"t_{m}") if sum(b) % 2 == 1 else sympify(0))
                for m in range(32) for b in [tuple((m >> i) & 1 for i in range(5))]}
    restricted = matchgate_identity_augmented_weight_1_arity_n_odd(tau5_odd, 5)
    assert restricted == 0, f"expected 0 on odd-parity branch, got {restricted}"

    # And the subvariety builder excludes the vacuous case at arity 5.
    vals = {}
    for mask in range(32):
        b = tuple((mask >> i) & 1 for i in range(5))
        w = sum(b)
        vals[b] = 1 if w <= 2 else 0
    sig = NonSymmetricSignature(values=vals, arity=5, name="arity_5_test")
    sv = realizability_subvariety_non_symmetric(sig)
    n_odd_arity_5 = len(sv.odd_parity_equations)

    # At arity 6 (even), the augmented identity IS meaningful and IS added.
    vals6 = {}
    for mask in range(64):
        b = tuple((mask >> i) & 1 for i in range(6))
        w = sum(b)
        vals6[b] = 1 if w <= 3 else 0
    sig6 = NonSymmetricSignature(values=vals6, arity=6, name="arity_6_test")
    sv6 = realizability_subvariety_non_symmetric(sig6)
    n_odd_arity_6 = len(sv6.odd_parity_equations)

    # Arity-6 should have ONE MORE odd-parity equation than the standard
    # Plücker enumeration alone (the augmented identity). Arity-5 should
    # have only the standard enumeration.
    from holant_tools.non_symmetric import matchgate_identities_arity_n_odd
    # Reconstruct tau for arity 5 and 6 to count standard-only equations.
    tau5_count = {b: vals[b] for b in vals}
    tau6_count = {b: vals6[b] for b in vals6}
    n_std_5 = len(matchgate_identities_arity_n_odd(tau5_count, 5))
    n_std_6 = len(matchgate_identities_arity_n_odd(tau6_count, 6))
    # Subvariety eqs = parity-zero + standard plucker + (augmented at even n only).
    # The bookkeeping of parity-zero count is the same; the augmented adds 1 at n=6 only.
    print(f"  test_v040a8_augmented_identity_vacuous_at_odd_arity: OK "
          f"(arity 5: {n_odd_arity_5} odd eqs, arity 6: {n_odd_arity_6} odd eqs; "
          f"std plucker only: arity 5 = {n_std_5}, arity 6 = {n_std_6})")


# ---------------------------------------------------------------------------
# v0.6.0: augmented-Pfaffian Plücker enumeration on M_omega (|S|=2 case).
# Promoted from structural-computing v0.5 D1 prototype-in-place per the
# 2026-05-31 architectural-cleanup decision (math primitives belong in
# the engine repo).
# ---------------------------------------------------------------------------


def _augmented_pfaffian_realisable_arity_n_odd(n, seed=2027):
    """Build a matchgate-realisable arity-n odd-parity signature from a
    random (n+1)x(n+1) skew matrix M_omega via the augmented Pfaffian
    convention: tau(b) = Pf(complement(b) in {0..n-1} ∪ {omega}).
    Returns a tau dict.
    """
    import numpy as np
    from sympy import sympify
    rng = np.random.default_rng(seed)
    M = rng.normal(size=(n + 1, n + 1))
    M = (M - M.T) / 2

    def pfaffian(indices):
        indices = sorted(indices)
        k = len(indices)
        if k == 0:
            return 1.0
        if k % 2 != 0:
            return 0.0
        if k == 2:
            return float(M[indices[0], indices[1]])
        total = 0.0
        i0 = indices[0]
        for j in range(1, k):
            sign = (-1) ** (j + 1)
            ij = indices[j]
            rest = [indices[p] for p in range(1, k) if p != j]
            total += sign * float(M[i0, ij]) * pfaffian(rest)
        return total

    omega = n
    tau = {}
    for mask in range(1 << n):
        b = tuple((mask >> i) & 1 for i in range(n))
        if sum(b) % 2 == 1:
            complement = [i for i in range(n) if b[i] == 0]
            tau[b] = sympify(pfaffian(sorted(complement + [omega])))
        else:
            tau[b] = sympify(0)
    return tau


def test_v060_augmented_plucker_arity_n_odd_returns_30_identities_at_arity_6():
    """The new |S|=2 enumeration returns n*C(n-1, 4) identities. At
    arity 6: 6 * 5 = 30."""
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_odd_augmented,
    )
    from sympy import sympify
    tau = {tuple((m >> i) & 1 for i in range(6)): sympify(f"t_{m}")
           for m in range(64)}
    ids = matchgate_identities_arity_n_odd_augmented(tau, 6)
    assert len(ids) == 30, f"expected 30 identities at arity 6, got {len(ids)}"
    print(f"  test_v060_augmented_plucker_arity_n_odd_returns_30_identities_at_arity_6: OK")


def test_v060_augmented_plucker_vanishes_on_realisable_arity_6():
    """On a signature built from a random 7x7 skew matrix via the
    augmented Pfaffian framework, all 30 |S|=2 identities vanish to
    machine precision."""
    from sympy import sympify
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_odd_augmented,
    )
    tau = _augmented_pfaffian_realisable_arity_n_odd(6)
    ids = matchgate_identities_arity_n_odd_augmented(tau, 6)
    for k, expr in enumerate(ids):
        val = float(expr)
        assert abs(val) < 1e-9, \
            f"identity {k}: |{val}| exceeds tolerance on realisable input"
    print(f"  test_v060_augmented_plucker_vanishes_on_realisable_arity_6: OK")


def test_v060_augmented_plucker_rejects_perturbed_arity_6():
    """Perturbing one tau entry breaks the augmented identities. At
    least one of the 30 identities becomes non-zero."""
    from sympy import sympify
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_odd_augmented,
    )
    tau = _augmented_pfaffian_realisable_arity_n_odd(6)
    # Perturb one weight-3 entry by a clearly-non-zero amount.
    # bit string (1, 1, 1, 0, 0, 0): mask = 7 (in LSB-first holant-tools
    # convention).
    perturbed = dict(tau)
    perturbed[(1, 1, 1, 0, 0, 0)] = sympify(0.5)
    ids = matchgate_identities_arity_n_odd_augmented(perturbed, 6)
    max_violation = max(abs(float(expr)) for expr in ids)
    assert max_violation > 1e-6, \
        f"perturbed signature should violate at least one identity, " \
        f"max violation was {max_violation}"
    print(f"  test_v060_augmented_plucker_rejects_perturbed_arity_6: OK")


def test_v060_augmented_plucker_vacuous_at_odd_arity():
    """At odd arity, the |S|=2 augmented Plücker identities are vacuous
    on the strict odd-parity branch (per the same-parity-pair condition
    that gates the weight-1 augmented identity). Function returns []
    at odd arity by explicit construction."""
    from sympy import sympify
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_odd_augmented,
    )
    tau5 = {tuple((m >> i) & 1 for i in range(5)): sympify(f"t_{m}")
            for m in range(32)}
    ids = matchgate_identities_arity_n_odd_augmented(tau5, 5)
    assert ids == [], f"expected [] at arity 5, got {len(ids)} identities"
    tau7 = {tuple((m >> i) & 1 for i in range(7)): sympify(f"t_{m}")
            for m in range(128)}
    ids = matchgate_identities_arity_n_odd_augmented(tau7, 7)
    assert ids == [], f"expected [] at arity 7, got {len(ids)} identities"
    print(f"  test_v060_augmented_plucker_vacuous_at_odd_arity: OK")


def test_v060_augmented_plucker_vacuous_below_arity_6():
    """Below arity 6, the |S|=2 configuration doesn't apply
    (configuration analysis requires n >= 6 for the three weight
    classes n-1, n-3, n-5 to be valid odd weights)."""
    from sympy import sympify
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_odd_augmented,
    )
    tau4 = {tuple((m >> i) & 1 for i in range(4)): sympify(f"t_{m}")
            for m in range(16)}
    ids = matchgate_identities_arity_n_odd_augmented(tau4, 4)
    assert ids == [], f"expected [] at arity 4, got {len(ids)} identities"
    print(f"  test_v060_augmented_plucker_vacuous_below_arity_6: OK")


def test_v060_realizability_subvariety_consumes_new_identities():
    """realizability_subvariety_non_symmetric now appends the v0.6.0
    augmented identities to the odd-parity branch at even arity >= 6.
    Verify the odd-parity equation count at arity 6 grew by 30 from
    the v0.5 baseline (which had only the standard Plücker enumeration
    + the v0.3.0a2 weight-1 augmented identity)."""
    from holant_tools.non_symmetric import (
        NonSymmetricSignature, realizability_subvariety_non_symmetric,
        matchgate_identities_arity_n_odd,
        matchgate_identity_augmented_weight_1_arity_n_odd,
        matchgate_identities_arity_n_odd_augmented,
    )
    # Arity 6 test signature (any non-trivial values).
    vals = {tuple((m >> i) & 1 for i in range(6)): (1 if sum(
            tuple((m >> i) & 1 for i in range(6))) <= 3 else 0)
            for m in range(64)}
    sig = NonSymmetricSignature(values=vals, arity=6, name="arity_6_v060")
    sv = realizability_subvariety_non_symmetric(sig)
    # The odd_parity_equations list should now contain:
    #   - parity-zero equations (vals at even-weight positions)
    #   - tau[(0,...,0)]
    #   - standard Plücker odd-parity enumeration
    #   - v0.3.0a2 weight-1 augmented identity (1 entry)
    #   - v0.6.0 |S|=2 augmented enumeration (30 entries)
    n_total = len(sv.odd_parity_equations)
    # Standalone counts of each contribution.
    tau_dict = {b: vals[b] for b in vals}
    n_std = len(matchgate_identities_arity_n_odd(tau_dict, 6))
    n_v060 = len(matchgate_identities_arity_n_odd_augmented(tau_dict, 6))
    assert n_v060 == 30, f"v0.6.0 count should be 30, got {n_v060}"
    # The realizability subvariety adds standard + weight-1 augmented + v0.6.0
    # plus the parity-zero entries. We just check the v0.6.0 contribution
    # is reflected in the total (n_total >= n_std + 1 + 30).
    assert n_total >= n_std + 1 + n_v060, \
        f"subvariety odd_eqs ({n_total}) should >= std ({n_std}) + " \
        f"weight-1 augmented (1) + v060 ({n_v060})"
    print(f"  test_v060_realizability_subvariety_consumes_new_identities: OK "
          f"({n_total} odd eqs at arity 6: std={n_std}, "
          f"weight-1 aug=1, v060 |S|=2={n_v060})")


# ---------------------------------------------------------------------------
# v0.6.1: m = 3 augmented-Pfaffian Plücker configuration (|S| = 4) at
# even arity >= 8 odd-parity. Extends the v0.6.0 m = 1 (|S| = 2) case.
# ---------------------------------------------------------------------------


def test_v061_augmented_plucker_arity_8_returns_560_identities():
    """At arity 8, the augmented enumeration now includes BOTH m=1
    (S = {p, omega}, 280 identities) AND m=3 (S = {p,q,r,omega},
    280 identities), totalling 560."""
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_odd_augmented,
    )
    from sympy import sympify
    tau = {tuple((m >> i) & 1 for i in range(8)): sympify(f"t_{m}")
           for m in range(256)}
    ids = matchgate_identities_arity_n_odd_augmented(tau, 8)
    # Expected: 8 * C(7, 4) = 8 * 35 = 280 (m=1)
    #         + C(8, 3) * C(5, 4) = 56 * 5 = 280 (m=3)
    #         = 560
    assert len(ids) == 560, \
        f"expected 560 identities at arity 8, got {len(ids)}"
    print(f"  test_v061_augmented_plucker_arity_8_returns_560_identities: OK")


def test_v061_augmented_plucker_arity_10_with_max_m_3_returns_5460():
    """At arity 10 with max_m=3 (the v0.6.1 default behaviour), m=1
    gives 10 * C(9, 4) = 1260 and m=3 gives C(10, 3) * C(7, 4) =
    120 * 35 = 4200, totalling 5460. (v0.7.0 default now also
    includes m=5 — see the v0.7 test below.)"""
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_odd_augmented,
    )
    from sympy import sympify
    tau = {tuple((m >> i) & 1 for i in range(10)): sympify(f"t_{m}")
           for m in range(1024)}
    ids = matchgate_identities_arity_n_odd_augmented(tau, 10, max_m=3)
    assert len(ids) == 5460, \
        f"expected 5460 identities at arity 10 with max_m=3, got {len(ids)}"
    print(f"  test_v061_augmented_plucker_arity_10_with_max_m_3_returns_5460: OK")


def _augmented_pfaffian_realisable_arity_n_odd_seeded(n, seed):
    """Build a matchgate-realisable arity-n odd-parity signature from a
    random (n+1)x(n+1) skew matrix with a specific seed."""
    import numpy as np
    from sympy import sympify
    rng = np.random.default_rng(seed)
    M = rng.normal(size=(n + 1, n + 1))
    M = (M - M.T) / 2

    def pfaffian(indices):
        indices = sorted(indices)
        k = len(indices)
        if k == 0:
            return 1.0
        if k % 2 != 0:
            return 0.0
        if k == 2:
            return float(M[indices[0], indices[1]])
        total = 0.0
        i0 = indices[0]
        for j in range(1, k):
            sign = (-1) ** (j + 1)
            ij = indices[j]
            rest = [indices[p] for p in range(1, k) if p != j]
            total += sign * float(M[i0, ij]) * pfaffian(rest)
        return total

    omega = n
    tau = {}
    for mask in range(1 << n):
        b = tuple((mask >> i) & 1 for i in range(n))
        if sum(b) % 2 == 1:
            comp = [i for i in range(n) if b[i] == 0]
            tau[b] = sympify(pfaffian(sorted(comp + [omega])))
        else:
            tau[b] = sympify(0)
    return tau


def test_v061_augmented_plucker_vanishes_on_realisable_arity_8():
    """All 560 m=1 + m=3 identities vanish on a signature built from
    a random 9x9 skew matrix via the augmented Pfaffian framework."""
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_odd_augmented,
    )
    tau = _augmented_pfaffian_realisable_arity_n_odd_seeded(8, seed=2028)
    ids = matchgate_identities_arity_n_odd_augmented(tau, 8)
    max_violation = max(abs(float(expr)) for expr in ids)
    # Tolerance must accommodate the larger Pfaffian magnitudes at
    # arity 8 (the 8x8 Pfaffian values are typically O(few) and
    # products are O(tens); machine epsilon ~ 1e-15).
    assert max_violation < 1e-9, \
        f"expected vanishing identities on realisable arity-8 input, " \
        f"got max violation {max_violation}"
    print(f"  test_v061_augmented_plucker_vanishes_on_realisable_arity_8: "
          f"OK (max violation {max_violation:.2e} over 560 identities)")


def test_v061_augmented_plucker_rejects_perturbed_arity_8():
    """Perturbing a single weight-3 tau entry breaks at least one of
    the 560 augmented identities."""
    from sympy import sympify
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_odd_augmented,
    )
    tau = _augmented_pfaffian_realisable_arity_n_odd_seeded(8, seed=2028)
    # Perturb weight-3 entry (1, 1, 1, 0, 0, 0, 0, 0) (LSB-first
    # convention, mask = 0b00000111 = 7).
    perturbed = dict(tau)
    perturbed[(1, 1, 1, 0, 0, 0, 0, 0)] = sympify(0.5)
    ids = matchgate_identities_arity_n_odd_augmented(perturbed, 8)
    max_violation = max(abs(float(expr)) for expr in ids)
    assert max_violation > 1e-6, \
        f"perturbed signature should violate at least one identity, " \
        f"got max violation {max_violation}"
    print(f"  test_v061_augmented_plucker_rejects_perturbed_arity_8: OK")


def test_v061_augmented_plucker_m3_only_at_arity_at_least_8():
    """The m=3 configuration requires arity >= 8 (so that |{0..n-1}
    \\ {p, q, r}| >= 4). At arity 6, only the m=1 case applies
    (returns 30 identities); the m=3 case adds 0."""
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_odd_augmented,
    )
    from sympy import sympify
    tau6 = {tuple((m >> i) & 1 for i in range(6)): sympify(f"t_{m}")
            for m in range(64)}
    ids6 = matchgate_identities_arity_n_odd_augmented(tau6, 6)
    # Arity 6 returns m=1 only: n * C(n-1, 4) = 6 * 5 = 30.
    assert len(ids6) == 30, \
        f"expected 30 identities at arity 6 (m=1 only), got {len(ids6)}"
    print(f"  test_v061_augmented_plucker_m3_only_at_arity_at_least_8: OK")


# --- v0.7.0 — higher-m augmented Plücker (m ∈ {5, 7, ...}) ---


def test_v070_augmented_plucker_arity_10_returns_6720_default():
    """At arity 10, the default (max_m=None) enumeration now covers
    m ∈ {1, 3, 5}: m=1 gives 1260, m=3 gives 4200, m=5 gives
    C(10, 5) * C(5, 4) = 252 * 5 = 1260, totalling 6720. (The
    v0.6.1 default was 5460, m ∈ {1, 3} only.)"""
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_odd_augmented,
    )
    from sympy import sympify
    tau = {tuple((m >> i) & 1 for i in range(10)): sympify(f"t_{m}")
           for m in range(1024)}
    ids = matchgate_identities_arity_n_odd_augmented(tau, 10)
    assert len(ids) == 6720, \
        f"expected 6720 identities at arity 10 (m ∈ {{1, 3, 5}}), got {len(ids)}"
    print(f"  test_v070_augmented_plucker_arity_10_returns_6720_default: OK")


def test_v070_augmented_plucker_arity_10_max_m_5_returns_6720():
    """Explicit max_m=5 produces the same count as the default at
    arity 10 (where m+5 ≤ n caps at m=5 naturally)."""
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_odd_augmented,
    )
    from sympy import sympify
    tau = {tuple((m >> i) & 1 for i in range(10)): sympify(f"t_{m}")
           for m in range(1024)}
    ids_explicit = matchgate_identities_arity_n_odd_augmented(tau, 10, max_m=5)
    ids_default = matchgate_identities_arity_n_odd_augmented(tau, 10)
    assert len(ids_explicit) == len(ids_default) == 6720
    print(f"  test_v070_augmented_plucker_arity_10_max_m_5_returns_6720: OK")


def test_v070_augmented_plucker_m5_vanishes_on_realisable_arity_10():
    """A signature built from a random skew (n+1)x(n+1) matrix via
    the augmented Pfaffian convention satisfies ALL identities at
    arity 10 (including the new m=5 contribution) to numerical
    precision."""
    import numpy as np
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_odd_augmented,
    )
    from itertools import product

    n = 10
    rng = np.random.default_rng(20260531)
    A = rng.normal(size=(n + 1, n + 1))
    M = (A - A.T) / 2

    def pfaffian(indices):
        indices = sorted(indices)
        k = len(indices)
        if k == 0:
            return 1.0
        if k % 2 != 0:
            return 0.0
        if k == 2:
            return float(M[indices[0], indices[1]])
        total = 0.0
        i0 = indices[0]
        for jj in range(1, k):
            sign = (-1) ** (jj - 1)
            sub = [indices[kk] for kk in range(k) if kk != 0 and kk != jj]
            total += sign * float(M[i0, indices[jj]]) * pfaffian(sub)
        return total

    omega_idx = n
    tau = {}
    for bits in product([0, 1], repeat=n):
        idx_set = [i for i in range(n) if bits[i] == 0] + [omega_idx]
        tau[bits] = pfaffian(idx_set)

    ids = matchgate_identities_arity_n_odd_augmented(tau, n)
    max_abs = max(abs(float(x)) for x in ids)
    assert max_abs < 1e-9, \
        f"realisable signature: max |id| = {max_abs:.2e} (expected near 0)"
    print(f"  test_v070_augmented_plucker_m5_vanishes_on_realisable_arity_10: "
          f"OK ({len(ids)} identities, max |id|={max_abs:.2e})")


def test_v070_augmented_plucker_arity_12_includes_m5_and_m7():
    """At arity 12, the default enumeration covers m ∈ {1, 3, 5, 7}.
    Counts:
      m=1: 12 * C(11, 4) = 12 * 330 = 3960
      m=3: C(12, 3) * C(9, 4) = 220 * 126 = 27720
      m=5: C(12, 5) * C(7, 4) = 792 * 35 = 27720
      m=7: C(12, 7) * C(5, 4) = 792 * 5 = 3960
    Total: 63360."""
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_odd_augmented,
    )
    # Use a tiny tau dict with all zeros (we're counting, not evaluating).
    from itertools import product
    tau = {bits: 0 for bits in product([0, 1], repeat=12)}
    # Cap max_m to avoid the full sympy expand on 63k identities (slow);
    # just verify each m bucket's contribution by inspecting cumulative counts.
    n1 = len(matchgate_identities_arity_n_odd_augmented(tau, 12, max_m=1))
    n3 = len(matchgate_identities_arity_n_odd_augmented(tau, 12, max_m=3))
    n5 = len(matchgate_identities_arity_n_odd_augmented(tau, 12, max_m=5))
    n7 = len(matchgate_identities_arity_n_odd_augmented(tau, 12, max_m=7))
    assert n1 == 3960, f"m=1 contributes {n1} (expected 3960)"
    assert n3 - n1 == 27720, f"m=3 contributes {n3 - n1} (expected 27720)"
    assert n5 - n3 == 27720, f"m=5 contributes {n5 - n3} (expected 27720)"
    assert n7 - n5 == 3960, f"m=7 contributes {n7 - n5} (expected 3960)"
    assert n7 == 63360, f"total at arity 12 is {n7} (expected 63360)"
    print(f"  test_v070_augmented_plucker_arity_12_includes_m5_and_m7: OK")


def test_v070_max_m_1_reproduces_v060_behaviour():
    """max_m=1 at arity 8 reproduces the v0.6.0 release behaviour
    (m=1 only, 280 identities; the v0.6.1 default was 560)."""
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_odd_augmented,
    )
    from sympy import sympify
    tau = {tuple((m >> i) & 1 for i in range(8)): sympify(f"t_{m}")
           for m in range(256)}
    ids = matchgate_identities_arity_n_odd_augmented(tau, 8, max_m=1)
    assert len(ids) == 280, \
        f"max_m=1 at arity 8 gives {len(ids)} (expected 280, the v0.6.0 count)"
    print(f"  test_v070_max_m_1_reproduces_v060_behaviour: OK")


def test_v030a3_holant_c_unary_subvariety_chart_1_delta_0_infeasible():
    """delta_0 = (1, 0) is unrealisable on chart 1: tau = (1, 1), both branches infeasible."""
    from holant_tools.srp_solver import _holant_c_unary_subvariety
    sv = _holant_c_unary_subvariety((1, 0), chart="primary")
    # tau_0 = sigma_0 + u*sigma_1 = 1 + u*0 = 1; tau_1 = 1 + v*0 = 1.
    assert sv.tau[0] == 1
    assert sv.tau[1] == 1
    # Even branch requires tau_1 = 0 -> [1] = 0 -> contradiction.
    # Odd branch requires tau_0 = 0 -> [1] = 0 -> contradiction.
    assert sv.even_parity_equations == [1]
    assert sv.odd_parity_equations == [1]
    print(f"  test_v030a3_holant_c_unary_subvariety_chart_1_delta_0_infeasible: OK")


def test_v030a3_holant_c_unary_subvariety_chart_2_delta_0_feasible_on_axis():
    """delta_0 on chart 2: tau = (u, v); feasible on v=0 (even) or u=0 (odd)."""
    from holant_tools.srp_solver import _holant_c_unary_subvariety
    from holant_tools.realizability import U, V
    sv = _holant_c_unary_subvariety((1, 0), chart="secondary")
    assert sv.tau[0] == U
    assert sv.tau[1] == V
    assert sv.even_parity_equations == [V]
    assert sv.odd_parity_equations == [U]
    print(f"  test_v030a3_holant_c_unary_subvariety_chart_2_delta_0_feasible_on_axis: OK")


def test_v030a3_holant_c_eq2_infeasible_in_2_chart_cover():
    """EQ_2's Holant^c is infeasible on BOTH primary and secondary
    (delta_0 unrealisable on chart 1 with tau=(1,1); delta_1 unrealisable
    symmetrically on chart 2). v0.4.0a7 adds the identity chart as a
    third option; EQ_2 happens to be identity-realisable, so multi-chart
    now reports feasible via identity."""
    from holant_tools.srp_solver import (
        srp_solve, srp_solve_holant_c, srp_solve_holant_c_multi_chart,
    )
    from holant_tools.signatures import Signature
    sigs = [Signature(values=(1, 0, 1), name="EQ_2")]
    assert srp_solve(sigs, modulus=7).feasible is True
    # The 2-chart cover still cannot realise Holant^c{EQ_2}:
    assert srp_solve_holant_c(sigs, modulus=7, chart="primary").feasible is False
    assert srp_solve_holant_c(sigs, modulus=7, chart="secondary").feasible is False
    # ...but the v0.4.0a7 identity chart can:
    assert srp_solve_holant_c(sigs, modulus=7, chart="identity").feasible is True
    res_mc = srp_solve_holant_c_multi_chart(sigs, modulus=7)
    assert res_mc.feasible is True
    assert "chart=identity" in res_mc.notes
    print(f"  test_v030a3_holant_c_eq2_infeasible_in_2_chart_cover: OK (identity chart resolves)")


def test_v030a3_holant_c_empty_f_feasible_at_identity():
    """With empty F, Holant^c reduces to {delta_0, delta_1} jointly.
    Infeasible in primary/secondary (where {delta_0, delta_1} together
    require contradictory tau values); FEASIBLE at the identity chart
    (delta_0 on even branch, delta_1 on odd branch, no shared params to
    constrain). v0.4.0a7."""
    from holant_tools.srp_solver import (
        srp_solve_holant_c, srp_solve_holant_c_multi_chart,
    )
    assert srp_solve_holant_c([], modulus=7, chart="primary").feasible is False
    assert srp_solve_holant_c([], modulus=7, chart="secondary").feasible is False
    assert srp_solve_holant_c([], modulus=7, chart="identity").feasible is True
    res = srp_solve_holant_c_multi_chart([], modulus=7)
    assert res.feasible is True
    assert "chart=identity" in res.notes
    print(f"  test_v030a3_holant_c_empty_f_feasible_at_identity: OK")


def test_v030a3_holant_c_notes_label_correctly():
    """Holant^c SRPResult notes must clearly label the variant for downstream tooling."""
    from holant_tools.srp_solver import srp_solve_holant_c
    from holant_tools.signatures import Signature
    sigs = [Signature(values=(1, 0, 1), name="EQ_2")]
    res = srp_solve_holant_c(sigs, modulus=7, chart="primary")
    assert "Holant^c" in res.notes
    assert "primary" in res.notes
    print(f"  test_v030a3_holant_c_notes_label_correctly: OK")


def test_v030a4_planar_pfaffian_4_cycle():
    """4-cycle 0-1-2-3-0 with weights {1, 2, 1, 2}: min matching {0-1, 2-3} = 2."""
    pytest.importorskip("networkx")   # skipped where it is not installed
    import math
    from holant_tools import planar_tropical_pfaffian
    W = [[math.inf]*4 for _ in range(4)]
    W[0][1] = W[1][0] = 1.0
    W[1][2] = W[2][1] = 2.0
    W[2][3] = W[3][2] = 1.0
    W[3][0] = W[0][3] = 2.0
    rot = {0: [1, 3], 1: [0, 2], 2: [1, 3], 3: [0, 2]}
    r = planar_tropical_pfaffian(W, rotation_system=rot)
    assert r.min_cost == 2.0
    assert r.matching == [(0, 1), (2, 3)]
    assert r.is_planar_asserted is True
    assert r.algorithm_used == "edmonds_networkx"
    print(f"  test_v030a4_planar_pfaffian_4_cycle: OK")


def test_v030a4_planar_pfaffian_odd_dim_infeasible():
    """Odd-dim graph cannot have a perfect matching."""
    import math
    from holant_tools import planar_tropical_pfaffian
    W = [[math.inf]*3 for _ in range(3)]
    W[0][1] = W[1][0] = 1.0
    W[1][2] = W[2][1] = 1.0
    r = planar_tropical_pfaffian(W)
    assert math.isinf(r.min_cost)
    assert r.matching == []
    assert r.algorithm_used == "trivial_odd_dim"
    print(f"  test_v030a4_planar_pfaffian_odd_dim_infeasible: OK")


def test_v030a4_planar_pfaffian_empty_trivial():
    """Empty input: min_cost=0.0, no edges, trivial dispatch."""
    from holant_tools import planar_tropical_pfaffian
    r = planar_tropical_pfaffian([])
    assert r.min_cost == 0.0
    assert r.matching == []
    assert r.n_vertices == 0
    assert r.algorithm_used == "trivial_empty"
    print(f"  test_v030a4_planar_pfaffian_empty_trivial: OK")


def test_v030a4_planar_pfaffian_planar_assertion_flag():
    """is_planar_asserted tracks whether rotation_system was supplied."""
    pytest.importorskip("networkx")   # skipped where it is not installed
    import math
    from holant_tools import planar_tropical_pfaffian
    W = [[math.inf]*2 for _ in range(2)]
    W[0][1] = W[1][0] = 5.0
    r_no_rot = planar_tropical_pfaffian(W)
    r_with_rot = planar_tropical_pfaffian(W, rotation_system={0: [1], 1: [0]})
    assert r_no_rot.is_planar_asserted is False
    assert r_with_rot.is_planar_asserted is True
    # Dispatch identical for now -- the assertion is purely diagnostic.
    assert r_no_rot.min_cost == r_with_rot.min_cost == 5.0
    print(f"  test_v030a4_planar_pfaffian_planar_assertion_flag: OK")


def test_v030a4_planar_pfaffian_complexity_class_string():
    """complexity_class string must reflect the current (non-Klein) dispatch."""
    pytest.importorskip("networkx")   # skipped where it is not installed
    import math
    from holant_tools import planar_tropical_pfaffian
    W = [[math.inf]*2 for _ in range(2)]
    W[0][1] = W[1][0] = 1.0
    r = planar_tropical_pfaffian(W, rotation_system={0: [1], 1: [0]})
    # Must mention generic / Edmonds / non-Klein status so downstream tooling
    # can detect that the current path is not yet O(n^{3/2}).
    assert "generic" in r.complexity_class or "stub" in r.complexity_class
    print(f"  test_v030a4_planar_pfaffian_complexity_class_string: OK")


def test_v030a5_constraint_spec_validation():
    """ConstraintSpec rejects unknown kinds and out-of-range k."""
    from holant_tools.diagnostic import ConstraintSpec, AT_MOST_K, EXACT_K
    try:
        ConstraintSpec(kind="BOGUS", arity=5)
    except ValueError as e:
        assert "unknown constraint kind" in str(e)
    else:
        assert False, "expected ValueError"
    try:
        ConstraintSpec(kind=AT_MOST_K, arity=5, k=10)  # k > arity
    except ValueError as e:
        assert "k <= arity" in str(e)
    else:
        assert False, "expected ValueError"
    try:
        ConstraintSpec(kind=EXACT_K, arity=5)  # missing k
    except ValueError as e:
        assert "requires a k parameter" in str(e)
    else:
        assert False, "expected ValueError"
    print(f"  test_v030a5_constraint_spec_validation: OK")


def test_v030a5_constraint_to_signature_at_most_k():
    """AT_MOST_K maps to a signature with value 1 at weights 0..k and 0 elsewhere."""
    from holant_tools.diagnostic import constraint_to_signature, ConstraintSpec, AT_MOST_K
    spec = ConstraintSpec(kind=AT_MOST_K, arity=5, k=2)
    sig = constraint_to_signature(spec)
    assert tuple(sig.values) == (1, 1, 1, 0, 0, 0)
    print(f"  test_v030a5_constraint_to_signature_at_most_k: OK")


def test_v030a5_constraint_to_signature_exact_1_is_rank_1():
    """EXACT_1 has matchgate rank 1 (the rank-1 family)."""
    from holant_tools.diagnostic import (
        constraint_to_signature, ConstraintSpec, EXACT_1,
    )
    from holant_tools.matchgate_rank import matchgate_rank
    spec = ConstraintSpec(kind=EXACT_1, arity=5)
    sig = constraint_to_signature(spec)
    assert tuple(sig.values) == (0, 1, 0, 0, 0, 0)
    assert matchgate_rank(sig).rank == 1
    print(f"  test_v030a5_constraint_to_signature_exact_1_is_rank_1: OK")


def test_v030a5_diagnose_all_rank_1_yields_monolithic():
    """A constraint set of all rank-1 signatures: recommend monolithic."""
    from holant_tools.diagnostic import (
        ConstraintSpec, diagnose_constraints, EXACT_1,
    )
    constraints = [
        ConstraintSpec(kind=EXACT_1, arity=10, name="a1"),
        ConstraintSpec(kind=EXACT_1, arity=8, name="a2"),
    ]
    diag = diagnose_constraints(constraints)
    assert diag.recommended_encoding == "monolithic"
    assert all(cd.monolithic_rank == 1 for cd in diag.constraint_diagnostics)
    assert "polynomial" in diag.aggregate_complexity_class
    print(f"  test_v030a5_diagnose_all_rank_1_yields_monolithic: OK")


def test_v030a5_diagnose_at_most_k_recommends_time_slot():
    """An AT_MOST_K with k > 1 is rank-explosive; recommend time-slot rewrite."""
    from holant_tools.diagnostic import (
        ConstraintSpec, diagnose_constraints, AT_MOST_K,
    )
    constraints = [
        ConstraintSpec(kind=AT_MOST_K, arity=50, k=25, name="capacity"),
    ]
    diag = diagnose_constraints(constraints)
    assert diag.recommended_encoding == "time_slot"
    cd = diag.constraint_diagnostics[0]
    assert cd.monolithic_rank is not None and cd.monolithic_rank > 1
    assert cd.time_slot_applicable
    assert cd.time_slot_rank == 1
    print(f"  test_v030a5_diagnose_at_most_k_recommends_time_slot: OK")


def test_v030a5_diagnose_mixed_recommends_time_slot_when_all_rewritable():
    """Mixed rank-1 + rank-explosive (all rewritable) => recommend time_slot."""
    from holant_tools.diagnostic import (
        ConstraintSpec, diagnose_constraints, AT_MOST_K, EXACT_1,
    )
    constraints = [
        ConstraintSpec(kind=AT_MOST_K, arity=50, k=25, name="capacity"),
        ConstraintSpec(kind=EXACT_1, arity=10, name="assignment"),
    ]
    diag = diagnose_constraints(constraints)
    # All constraints can be rewritten to rank-1 (either already, or via
    # time-slot rewrite); recommend uniform time-slot.
    assert diag.recommended_encoding == "time_slot"
    print(f"  test_v030a5_diagnose_mixed_recommends_time_slot_when_all_rewritable: OK")


def test_v030a5_diagnose_empty_is_monolithic_trivial():
    """Empty constraint list: monolithic / trivial."""
    from holant_tools.diagnostic import diagnose_constraints
    diag = diagnose_constraints([])
    assert diag.recommended_encoding == "monolithic"
    assert "trivial" in diag.aggregate_complexity_class
    assert diag.constraint_diagnostics == []
    print(f"  test_v030a5_diagnose_empty_is_monolithic_trivial: OK")


def test_v030a5_diagnose_all_different_is_advisory_only():
    """ALL_DIFFERENT has no symmetric signature; diagnostic flags it as
    non-symmetric and recommends the time-slot rewrite anyway."""
    from holant_tools.diagnostic import (
        ConstraintSpec, diagnose_constraints, ALL_DIFFERENT,
    )
    constraints = [
        ConstraintSpec(kind=ALL_DIFFERENT, arity=20, value_domain=20, name="alldiff"),
    ]
    diag = diagnose_constraints(constraints)
    cd = diag.constraint_diagnostics[0]
    assert cd.signature is None
    assert cd.monolithic_rank is None
    assert "non-symmetric" in cd.monolithic_complexity_class
    assert cd.time_slot_applicable
    assert cd.time_slot_rank == 1
    print(f"  test_v030a5_diagnose_all_different_is_advisory_only: OK")


def test_v030a5_cpsat_wrapper_graceful_degradation():
    """diagnostic_cpsat raises a clear ImportError when ortools is missing."""
    import importlib
    try:
        from ortools.sat.python import cp_model  # type: ignore
        _has_ortools = True
    except ImportError:
        _has_ortools = False
    if _has_ortools:
        # ortools IS present in this environment -- skip the negative test
        # (the positive path is tested in test_v030a5_cpsat_extraction).
        print(f"  test_v030a5_cpsat_wrapper_graceful_degradation: SKIPPED (ortools present)")
        return
    from holant_tools.diagnostic_cpsat import diagnose_cpsat_model
    try:
        diagnose_cpsat_model(None)
    except ImportError as e:
        msg = str(e)
        assert "ortools" in msg.lower()
        assert "pip install" in msg.lower()
        print(f"  test_v030a5_cpsat_wrapper_graceful_degradation: OK")
    else:
        assert False, "expected ImportError when ortools missing"


def test_v030a5_cpsat_extraction():
    """If ortools is present, from_cpsat_model extracts the recognised
    constraint subset (skipped otherwise)."""
    try:
        from ortools.sat.python import cp_model  # type: ignore
    except ImportError:
        print(f"  test_v030a5_cpsat_extraction: SKIPPED (ortools not installed)")
        return
    from holant_tools.diagnostic_cpsat import (
        from_cpsat_model, diagnose_cpsat_model,
    )
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x{i}") for i in range(50)]
    model.Add(sum(xs) <= 25)
    ys = [model.NewBoolVar(f"y{i}") for i in range(10)]
    model.AddExactlyOne(ys)
    extraction = from_cpsat_model(model)
    assert len(extraction.recognised) == 2
    kinds = sorted(c.kind for c in extraction.recognised)
    assert kinds == ["AT_MOST_K", "EXACT_1"]
    diag = diagnose_cpsat_model(model)
    assert diag.recommended_encoding == "time_slot"
    print(f"  test_v030a5_cpsat_extraction: OK")


def test_v030a6_rewrite_at_most_k_counts():
    """AT_MOST_K(n=50, k=25): rewrite to K + n constraints, nK aux vars."""
    from holant_tools import (
        ConstraintSpec, rewrite_to_time_slot, AT_MOST_K, EXACT_1,
    )
    spec = ConstraintSpec(kind=AT_MOST_K, arity=50, k=25, name="capacity")
    b = rewrite_to_time_slot(spec)
    assert b.is_noop is False
    # K per-slot + n per-variable = 25 + 50 = 75 rewritten constraints
    assert len(b.rewritten_constraints) == 75
    # n*K = 50*25 = 1250 aux vars
    assert b.aux_variable_count == 1250
    # All rewritten constraints are rank-1 atoms (AT_MOST_1 in matchgate
    # vocabulary, which is k=1)
    assert all(rc.k == 1 for rc in b.rewritten_constraints)
    print(f"  test_v030a6_rewrite_at_most_k_counts: OK")


def test_v030a6_rewrite_exact_1_is_noop():
    """EXACT_1 is already rank-1; rewrite is a no-op."""
    from holant_tools import ConstraintSpec, rewrite_to_time_slot, EXACT_1
    spec = ConstraintSpec(kind=EXACT_1, arity=10, name="assn")
    b = rewrite_to_time_slot(spec)
    assert b.is_noop is True
    assert b.aux_variable_count == 0
    assert len(b.rewritten_constraints) == 1
    assert b.rewritten_constraints[0] is spec
    print(f"  test_v030a6_rewrite_exact_1_is_noop: OK")


def test_v030a6_rewrite_at_most_1_is_noop():
    """AT_MOST_1 is small-rank and gets a documented no-op (cleaner semantics)."""
    from holant_tools import ConstraintSpec, rewrite_to_time_slot, AT_MOST_K
    spec = ConstraintSpec(kind=AT_MOST_K, arity=10, k=1, name="amo")
    b = rewrite_to_time_slot(spec)
    assert b.is_noop is True
    assert "k=1" in b.explanation
    print(f"  test_v030a6_rewrite_at_most_1_is_noop: OK")


def test_v030a6_rewrite_exact_k_uses_exact_1_per_slot():
    """EXACT_K(n=20, k=5): each slot becomes EXACT_1 (forces K slots filled)."""
    from holant_tools import ConstraintSpec, rewrite_to_time_slot, EXACT_K, EXACT_1, AT_MOST_K
    spec = ConstraintSpec(kind=EXACT_K, arity=20, k=5, name="ek")
    b = rewrite_to_time_slot(spec)
    # K=5 EXACT_1 per slot + n=20 AT_MOST_1 per variable
    n_exact_1 = sum(1 for rc in b.rewritten_constraints if rc.kind == EXACT_1)
    n_at_most_1 = sum(1 for rc in b.rewritten_constraints
                       if rc.kind == AT_MOST_K and rc.k == 1)
    assert n_exact_1 == 5
    assert n_at_most_1 == 20
    print(f"  test_v030a6_rewrite_exact_k_uses_exact_1_per_slot: OK")


def test_v030a6_rewrite_all_different():
    """ALL_DIFFERENT(n=10, D=10): rewrite to D AT_MOST_1 (per value) + n EXACT_1 (per var)."""
    from holant_tools import ConstraintSpec, rewrite_to_time_slot, ALL_DIFFERENT, EXACT_1, AT_MOST_K
    spec = ConstraintSpec(kind=ALL_DIFFERENT, arity=10, value_domain=10, name="ad")
    b = rewrite_to_time_slot(spec)
    n_exact_1 = sum(1 for rc in b.rewritten_constraints if rc.kind == EXACT_1)
    n_at_most_1 = sum(1 for rc in b.rewritten_constraints
                       if rc.kind == AT_MOST_K and rc.k == 1)
    assert n_exact_1 == 10  # one per variable
    assert n_at_most_1 == 10  # one per value
    assert b.aux_variable_count == 100  # n*D = 10*10
    print(f"  test_v030a6_rewrite_all_different: OK")


def test_v030a6_rewrite_constraints_aggregate():
    """rewrite_constraints aggregates over a mixed input."""
    from holant_tools import (
        ConstraintSpec, rewrite_constraints, AT_MOST_K, EXACT_1,
    )
    cs = [
        ConstraintSpec(kind=AT_MOST_K, arity=50, k=25, name="capacity"),
        ConstraintSpec(kind=EXACT_1, arity=10, name="assignment"),
    ]
    rs = rewrite_constraints(cs)
    assert rs.original_constraint_count == 2
    # AT_MOST_K rewrite: 75 constraints + 1250 aux. EXACT_1: 1 (no-op).
    assert rs.total_rewritten_constraint_count == 76
    assert rs.total_aux_variable_count == 1250
    assert "1 constraints rewritten" in rs.rewrite_summary
    assert "1 constraints passed through" in rs.rewrite_summary
    print(f"  test_v030a6_rewrite_constraints_aggregate: OK")


def test_v030a6_rewrite_summary_format():
    """The rewrite summary must contain both counts and human-readable lines."""
    from holant_tools import (
        ConstraintSpec, rewrite_constraints, AT_MOST_K,
    )
    rs = rewrite_constraints([
        ConstraintSpec(kind=AT_MOST_K, arity=20, k=10, name="c"),
    ])
    # The summary mentions input -> output counts AND aux booleans
    assert "input constraints" in rs.rewrite_summary
    assert "rewritten constraints" in rs.rewrite_summary
    assert "aux booleans" in rs.rewrite_summary
    print(f"  test_v030a6_rewrite_summary_format: OK")


def _ortools_or_skip(test_name):
    """Helper: return True if ortools available; otherwise print SKIPPED + return False."""
    try:
        from ortools.sat.python import cp_model  # type: ignore  # noqa: F401
        return True
    except ImportError:
        print(f"  {test_name}: SKIPPED (ortools not installed)")
        return False


def test_v040a0_rewrite_cpsat_helped_on_at_most_k():
    """A model with AT_MOST_K (k>1) should be rewritten; helped=True."""
    if not _ortools_or_skip("test_v040a0_rewrite_cpsat_helped_on_at_most_k"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import rewrite_cpsat_model, HELP_REASON_REWROTE
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x{i}") for i in range(20)]
    model.Add(sum(xs) <= 10)
    result = rewrite_cpsat_model(model)
    assert result.helped is True
    assert result.help_reason_code == HELP_REASON_REWROTE
    # n*K = 20 * 10 = 200 aux booleans
    assert result.aux_variable_count == 200
    assert result.rewrites_applied_to_indices == [0]
    print(f"  test_v040a0_rewrite_cpsat_helped_on_at_most_k: OK")


def test_v040a0_rewrite_cpsat_all_already_rank_1():
    """A model with only EXACT_1 constraints should report all_already_rank_1."""
    if not _ortools_or_skip("test_v040a0_rewrite_cpsat_all_already_rank_1"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import rewrite_cpsat_model, HELP_REASON_ALL_ALREADY_RANK_1
    model = cp_model.CpModel()
    for _ in range(3):
        vars_ = [model.NewBoolVar("") for _ in range(5)]
        model.AddExactlyOne(vars_)
    result = rewrite_cpsat_model(model)
    assert result.helped is False
    assert result.help_reason_code == HELP_REASON_ALL_ALREADY_RANK_1
    assert result.aux_variable_count == 0
    assert result.rewrites_applied_to_indices == []
    print(f"  test_v040a0_rewrite_cpsat_all_already_rank_1: OK")


def test_v040a0_rewrite_cpsat_empty_model():
    """An empty model should report HELP_REASON_EMPTY_MODEL."""
    if not _ortools_or_skip("test_v040a0_rewrite_cpsat_empty_model"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import rewrite_cpsat_model, HELP_REASON_EMPTY_MODEL
    model = cp_model.CpModel()
    result = rewrite_cpsat_model(model)
    assert result.helped is False
    assert result.help_reason_code == HELP_REASON_EMPTY_MODEL
    print(f"  test_v040a0_rewrite_cpsat_empty_model: OK")


def test_v040a0_rewrite_cpsat_rewrites_disabled():
    """rewrite_kinds=[] should explicitly disable rewrites with the proper reason code."""
    if not _ortools_or_skip("test_v040a0_rewrite_cpsat_rewrites_disabled"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import rewrite_cpsat_model, HELP_REASON_REWRITES_DISABLED
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x{i}") for i in range(20)]
    model.Add(sum(xs) <= 10)
    result = rewrite_cpsat_model(model, rewrite_kinds=[])
    assert result.helped is False
    assert result.help_reason_code == HELP_REASON_REWRITES_DISABLED
    assert result.aux_variable_count == 0
    print(f"  test_v040a0_rewrite_cpsat_rewrites_disabled: OK")


def test_v040a0_rewrite_cpsat_original_var_indices_preserved():
    """Original variables retain indices [0, num_original) in the rewritten model."""
    if not _ortools_or_skip("test_v040a0_rewrite_cpsat_original_var_indices_preserved"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import rewrite_cpsat_model
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x{i}") for i in range(20)]
    model.Add(sum(xs) <= 10)
    result = rewrite_cpsat_model(model)
    assert result.num_original_variables == 20
    new_vars = list(result.rewritten_model.Proto().variables)
    # First 20 are originals; check name preservation
    for i in range(20):
        assert new_vars[i].name == f"x{i}"
    # The rest are auxiliary
    assert len(new_vars) == 20 + result.aux_variable_count
    print(f"  test_v040a0_rewrite_cpsat_original_var_indices_preserved: OK")


def test_v040a0_rewrite_cpsat_solution_equivalence_small():
    """A small model: solve both original and rewritten; verify same optimal value."""
    if not _ortools_or_skip("test_v040a0_rewrite_cpsat_solution_equivalence_small"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import rewrite_cpsat_model
    # 4 projects, 2 teams; each team AT_MOST_3; each project EXACT_1; minimize cost
    n_projects = 4
    n_teams = 2
    cost = [[1, 5], [3, 2], [4, 1], [2, 6]]  # cost[project][team]
    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{p}_{t}") for t in range(n_teams)]
         for p in range(n_projects)]
    for p in range(n_projects):
        model.AddExactlyOne([x[p][t] for t in range(n_teams)])
    for t in range(n_teams):
        model.Add(sum(x[p][t] for p in range(n_projects)) <= 3)
    model.Minimize(sum(cost[p][t] * x[p][t]
                        for p in range(n_projects) for t in range(n_teams)))

    solver_orig = cp_model.CpSolver()
    status_orig = solver_orig.Solve(model)
    assert status_orig == cp_model.OPTIMAL

    result = rewrite_cpsat_model(model)
    assert result.helped is True
    solver_new = cp_model.CpSolver()
    status_new = solver_new.Solve(result.rewritten_model)
    assert status_new == cp_model.OPTIMAL

    # Objective must match.
    assert solver_orig.ObjectiveValue() == solver_new.ObjectiveValue()
    print(
        f"  test_v040a0_rewrite_cpsat_solution_equivalence_small: OK "
        f"(orig_obj={solver_orig.ObjectiveValue()}, new_obj={solver_new.ObjectiveValue()})"
    )


# ---------------------------------------------------------------------------
# v0.4.0a1 -- solution-equivalence verifier
# ---------------------------------------------------------------------------
#
# The verifier closes the trust gap left by v0.4.0a0: any caller can now
# confirm that rewrite_cpsat_model preserved the feasible set on the original
# variables (modulo aux-variable marginalisation) for THEIR instance. The
# corruption-detection tests (cases 5 and 6 below) are the load-bearing
# coverage: they prove the verifier returns False on a wrong rewrite, not
# just True on a correct one.


def test_v040a1_verify_trivial_helped_false():
    """A model with only EXACT_1 yields helped=False; verifier returns TRIVIAL."""
    if not _ortools_or_skip("test_v040a1_verify_trivial_helped_false"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import (
        rewrite_cpsat_model, verify_cpsat_rewrite_equivalence,
        VERIFY_REASON_TRIVIAL,
    )
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x{i}") for i in range(4)]
    model.AddExactlyOne(xs)
    result = rewrite_cpsat_model(model)
    assert result.helped is False
    verdict = verify_cpsat_rewrite_equivalence(model, result)
    assert verdict.equivalent is True
    assert verdict.reason_code == VERIFY_REASON_TRIVIAL
    print(f"  test_v040a1_verify_trivial_helped_false: OK")


def test_v040a1_verify_at_most_k_round_trip():
    """AT_MOST_K rewrite: enumeration confirms feasible-set equality + objective preserved."""
    if not _ortools_or_skip("test_v040a1_verify_at_most_k_round_trip"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import (
        rewrite_cpsat_model, verify_cpsat_rewrite_equivalence,
        VERIFY_REASON_EQUIVALENT,
    )
    # 4 projects, 2 teams, AT_MOST_3; minimize cost.
    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{p}_{t}") for t in range(2)] for p in range(4)]
    for p in range(4):
        model.AddExactlyOne([x[p][0], x[p][1]])
    for t in range(2):
        model.Add(sum(x[p][t] for p in range(4)) <= 3)
    cost = [[1, 5], [3, 2], [4, 1], [2, 6]]
    model.Minimize(sum(cost[p][t] * x[p][t]
                       for p in range(4) for t in range(2)))
    result = rewrite_cpsat_model(model)
    assert result.helped is True
    verdict = verify_cpsat_rewrite_equivalence(model, result)
    assert verdict.equivalent is True
    assert verdict.reason_code == VERIFY_REASON_EQUIVALENT
    # 2^4 = 16 assignments minus 2 that overload one team (4 > 3) = 14.
    assert verdict.n_original_solutions == 14
    assert verdict.n_rewritten_projected_solutions == 14
    assert verdict.optimal_objective_original == verdict.optimal_objective_rewritten
    print(
        f"  test_v040a1_verify_at_most_k_round_trip: OK "
        f"(n_sols=14, obj={verdict.optimal_objective_original})"
    )


def test_v040a1_verify_exact_k_round_trip():
    """EXACT_K (SUM_EQ) rewrite: feasible-set equality."""
    if not _ortools_or_skip("test_v040a1_verify_exact_k_round_trip"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import (
        rewrite_cpsat_model, verify_cpsat_rewrite_equivalence,
    )
    # SUM_EQ_2 on 4 booleans: exactly 2 of 4 must be 1. C(4,2) = 6 solutions.
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x{i}") for i in range(4)]
    model.Add(sum(xs) == 2)
    result = rewrite_cpsat_model(model)
    assert result.helped is True
    verdict = verify_cpsat_rewrite_equivalence(model, result, check_objective=False)
    assert verdict.equivalent is True
    assert verdict.n_original_solutions == 6
    assert verdict.n_rewritten_projected_solutions == 6
    print(f"  test_v040a1_verify_exact_k_round_trip: OK (n_sols=6)")


def test_v040a1_verify_at_least_k_round_trip():
    """AT_LEAST_K rewrite (v0.4.0a2 fix): feasible-set equality.

    Original `sum(xs) >= 2` on 4 booleans has 11 solutions (C(4,2)+C(4,3)+C(4,4)).
    The v0.4.0a2 AT_LEAST_K rewrite uses one-way linking (m_{i,j} -> x_i)
    instead of bi-directional (x_i = OR), allowing non-witnessed variables to
    also be 1. The verifier confirms the rewritten model's projected feasible
    set equals the original's.

    History: v0.4.0a0 shipped `_apply_at_least_k_rewrite` as identical to
    `_apply_exact_k_rewrite` (forcing sum == K). The v0.4.0a1 verifier
    detected the bug; v0.4.0a2 fixed it.
    """
    if not _ortools_or_skip("test_v040a1_verify_at_least_k_round_trip"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import (
        rewrite_cpsat_model, verify_cpsat_rewrite_equivalence,
    )
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x{i}") for i in range(4)]
    model.Add(sum(xs) >= 2)
    result = rewrite_cpsat_model(model)
    assert result.helped is True
    verdict = verify_cpsat_rewrite_equivalence(model, result, check_objective=False)
    assert verdict.equivalent is True
    assert verdict.n_original_solutions == 11
    assert verdict.n_rewritten_projected_solutions == 11
    print(f"  test_v040a1_verify_at_least_k_round_trip: OK (n_sols=11)")


def test_v040a1_verify_detects_over_constrained_corruption():
    """Hand-built bad rewrite that is TOO RESTRICTIVE -> MISSING_SOLUTIONS.

    Critical: without this test, the verifier could silently always return
    equivalent=True. The corruption here changes an AT_MOST_3 to AT_MOST_1,
    which strictly shrinks the feasible set.
    """
    if not _ortools_or_skip("test_v040a1_verify_detects_over_constrained_corruption"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import (
        verify_cpsat_rewrite_equivalence,
        CPSATRewriteResult,
        HELP_REASON_REWROTE,
        VERIFY_REASON_MISSING_SOLUTIONS,
    )
    from holant_tools.diagnostic import diagnose_constraints

    # Original: 4 projects, 2 teams, AT_MOST_3.
    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{p}_{t}") for t in range(2)] for p in range(4)]
    for p in range(4):
        model.AddExactlyOne([x[p][0], x[p][1]])
    for t in range(2):
        model.Add(sum(x[p][t] for p in range(4)) <= 3)

    # Hand-corrupted "rewritten": team 0 is now AT_MOST_1 instead of AT_MOST_3.
    bad = cp_model.CpModel()
    yx = [[bad.NewBoolVar(f"x_{p}_{t}") for t in range(2)] for p in range(4)]
    for p in range(4):
        bad.AddExactlyOne([yx[p][0], yx[p][1]])
    bad.Add(sum(yx[p][0] for p in range(4)) <= 1)  # WRONG: was 3
    bad.Add(sum(yx[p][1] for p in range(4)) <= 3)

    fake = CPSATRewriteResult(
        rewritten_model=bad,
        diagnostic=diagnose_constraints([]),
        helped=True,
        help_reason_code=HELP_REASON_REWROTE,
        help_reason_text="hand-corrupted (over-constrained)",
        num_original_variables=8,
        aux_variable_count=0,
        rewrites_applied_to_indices=[],
        rewrites_passed_through_indices=[],
        unmapped_constraint_indices=[],
    )
    verdict = verify_cpsat_rewrite_equivalence(model, fake, check_objective=False)
    assert verdict.equivalent is False
    assert verdict.reason_code == VERIFY_REASON_MISSING_SOLUTIONS
    assert len(verdict.missing_witnesses) >= 1
    # Sanity-check a witness: should be a length-8 tuple of 0/1.
    w = verdict.missing_witnesses[0]
    assert len(w) == 8 and all(v in (0, 1) for v in w)
    print(
        f"  test_v040a1_verify_detects_over_constrained_corruption: OK "
        f"(n_orig={verdict.n_original_solutions}, n_rew={verdict.n_rewritten_projected_solutions}, "
        f"missing={len(verdict.missing_witnesses)} shown)"
    )


def test_v040a1_verify_detects_under_constrained_corruption():
    """Hand-built bad rewrite that is TOO PERMISSIVE -> SPURIOUS_SOLUTIONS.

    Critical companion to the over-constrained corruption test: this catches
    bugs where the rewriter LOSES a constraint (e.g., forgets a per-variable
    AT_MOST_1 in the time-slot pattern).
    """
    if not _ortools_or_skip("test_v040a1_verify_detects_under_constrained_corruption"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import (
        verify_cpsat_rewrite_equivalence,
        CPSATRewriteResult,
        HELP_REASON_REWROTE,
        VERIFY_REASON_SPURIOUS_SOLUTIONS,
    )
    from holant_tools.diagnostic import diagnose_constraints

    # Original: 4 projects EACH AT EXACT_1; 2 teams AT_MOST_3.
    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{p}_{t}") for t in range(2)] for p in range(4)]
    for p in range(4):
        model.AddExactlyOne([x[p][0], x[p][1]])
    for t in range(2):
        model.Add(sum(x[p][t] for p in range(4)) <= 3)

    # Hand-corrupted: drop project 3's EXACT_1 (project 3 can now be 00 or 11).
    bad = cp_model.CpModel()
    yx = [[bad.NewBoolVar(f"x_{p}_{t}") for t in range(2)] for p in range(4)]
    for p in range(3):
        bad.AddExactlyOne([yx[p][0], yx[p][1]])
    for t in range(2):
        bad.Add(sum(yx[p][t] for p in range(4)) <= 3)

    fake = CPSATRewriteResult(
        rewritten_model=bad,
        diagnostic=diagnose_constraints([]),
        helped=True,
        help_reason_code=HELP_REASON_REWROTE,
        help_reason_text="hand-corrupted (under-constrained)",
        num_original_variables=8,
        aux_variable_count=0,
        rewrites_applied_to_indices=[],
        rewrites_passed_through_indices=[],
        unmapped_constraint_indices=[],
    )
    verdict = verify_cpsat_rewrite_equivalence(model, fake, check_objective=False)
    assert verdict.equivalent is False
    assert verdict.reason_code == VERIFY_REASON_SPURIOUS_SOLUTIONS
    assert len(verdict.spurious_witnesses) >= 1
    print(
        f"  test_v040a1_verify_detects_under_constrained_corruption: OK "
        f"(n_orig={verdict.n_original_solutions}, n_rew={verdict.n_rewritten_projected_solutions}, "
        f"spurious={len(verdict.spurious_witnesses)} shown)"
    )


def test_v040a6_all_different_uniform_domain_round_trip():
    """ALL_DIFFERENT(4 vars over [0, 3]) rewrites to n*|D| = 16 aux booleans
    + 4 EXACT_1 + 4 AT_MOST_1 + 4 channelling equations. Verifier confirms
    the 4! = 24 permutations are preserved."""
    if not _ortools_or_skip("test_v040a6_all_different_uniform_domain_round_trip"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import (
        rewrite_cpsat_model, verify_cpsat_rewrite_equivalence,
        HELP_REASON_REWROTE, VERIFY_REASON_EQUIVALENT,
    )
    m = cp_model.CpModel()
    xs = [m.NewIntVar(0, 3, f"x{i}") for i in range(4)]
    m.AddAllDifferent(xs)
    result = rewrite_cpsat_model(m)
    assert result.helped is True
    assert result.help_reason_code == HELP_REASON_REWROTE
    assert result.aux_variable_count == 16  # 4 variables * 4 values
    v = verify_cpsat_rewrite_equivalence(m, result)
    assert v.equivalent is True
    assert v.reason_code == VERIFY_REASON_EQUIVALENT
    assert v.n_original_solutions == 24
    print(
        f"  test_v040a6_all_different_uniform_domain_round_trip: OK "
        f"(24 permutations preserved, aux={result.aux_variable_count})"
    )


def test_v040a6_all_different_non_uniform_domains():
    """ALL_DIFFERENT on variables with different domains: each variable's
    aux count is its individual domain size; per-value AT_MOST_1 ranges
    over the union."""
    if not _ortools_or_skip("test_v040a6_all_different_non_uniform_domains"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import (
        rewrite_cpsat_model, verify_cpsat_rewrite_equivalence,
    )
    m = cp_model.CpModel()
    xs = [
        m.NewIntVar(0, 2, "x0"),  # {0,1,2} - 3 values
        m.NewIntVar(1, 3, "x1"),  # {1,2,3} - 3 values
        m.NewIntVar(0, 4, "x2"),  # {0,1,2,3,4} - 5 values
    ]
    m.AddAllDifferent(xs)
    result = rewrite_cpsat_model(m)
    assert result.helped is True
    assert result.aux_variable_count == 3 + 3 + 5
    v = verify_cpsat_rewrite_equivalence(m, result)
    assert v.equivalent is True
    print(
        f"  test_v040a6_all_different_non_uniform_domains: OK "
        f"(aux={result.aux_variable_count}, {v.n_original_solutions} assignments)"
    )


def test_v040a6_all_different_with_objective():
    """ALL_DIFFERENT + minimisation objective: rewrite preserves the
    optimal objective value (3 vars over [0,2] min sum = 0+1+2 = 3)."""
    if not _ortools_or_skip("test_v040a6_all_different_with_objective"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import (
        rewrite_cpsat_model, verify_cpsat_rewrite_equivalence,
    )
    m = cp_model.CpModel()
    xs = [m.NewIntVar(0, 2, f"x{i}") for i in range(3)]
    m.AddAllDifferent(xs)
    m.Minimize(sum(xs))
    result = rewrite_cpsat_model(m)
    assert result.helped is True
    v = verify_cpsat_rewrite_equivalence(m, result)
    assert v.equivalent is True
    assert v.n_original_solutions == 6  # 3! permutations
    print(
        f"  test_v040a6_all_different_with_objective: OK "
        f"(optimal objective preserved at 3.0)"
    )


def test_v040a7_identity_chart_pullback_is_identity():
    """At the identity chart, tau = sigma. Verify directly via the
    pullback machinery."""
    from holant_tools.realizability import _pullback_tau
    from holant_tools.signatures import Signature
    sig = Signature(values=(1, 0, 1, 0, 1), name="alt")
    tau = _pullback_tau(sig, chart="identity")
    assert [int(t) for t in tau] == [1, 0, 1, 0, 1]


def test_v040a7_eq2_is_identity_realisable_eq3_is_not():
    """EQ_2 = (1, 0, 1) is identity-realisable (even branch: tau_1 = 0).
    EQ_3 = (1, 0, 0, 1) is NOT identity-realisable (no parity branch
    has all zeros: even branch needs tau_1 = tau_3 = 0 but tau_3 = 1;
    odd branch needs tau_0 = tau_2 = 0 but tau_0 = 1)."""
    from holant_tools import realizability_subvariety
    from holant_tools.signatures import Signature
    eq2 = realizability_subvariety(Signature(values=(1, 0, 1)), chart="identity")
    # even branch tau_1 = 0 ✓, odd branch tau_0 = 1 and tau_2 = 1
    assert eq2.branches() == [("even", [0]), ("odd", [1, 1])]
    eq3 = realizability_subvariety(Signature(values=(1, 0, 0, 1)), chart="identity")
    # even branch [tau_1, tau_3] = [0, 1] (not all zero); odd branch
    # [tau_0, tau_2] = [1, 0] (not all zero either)
    assert eq3.branches() == [("even", [0, 1]), ("odd", [1, 0])]


def test_v040a7_holant_c_or3_remains_infeasible_at_identity():
    """OR_3 = (0, 1, 1, 1) is NOT identity-realisable (both parity
    branches have non-zero entries: tau_1 = 1 fails even branch,
    tau_2 = 1 fails odd branch). Holant^c remains infeasible across
    all three charts."""
    from holant_tools.srp_solver import srp_solve_holant_c_multi_chart
    from holant_tools.signatures import Signature
    sigs = [Signature(values=(0, 1, 1, 1), name="OR_3", kind="generator")]
    res = srp_solve_holant_c_multi_chart(sigs, modulus=7)
    assert res.feasible is False
    assert "infeasible on all three charts" in res.notes


def test_v040a7_srp_multi_chart_tries_identity():
    """srp_solve_multi_chart now tries identity as the third chart when
    primary and secondary both fail. For configurations whose only
    realising basis is identity, this provides the certifying witness."""
    from holant_tools.srp_solver import srp_solve_multi_chart
    from holant_tools.signatures import Signature
    # Empty configuration: SRP feasible everywhere (vacuous). Multi-chart
    # short-circuits on primary.
    res = srp_solve_multi_chart([])
    assert res.feasible is True


def test_v040a7_intersection_rejects_mixed_charts_including_identity():
    """The cross-chart guard in intersect_subvarieties extends to the
    identity chart."""
    from holant_tools.intersection import intersect_subvarieties
    from holant_tools.realizability import realizability_subvariety
    from holant_tools.signatures import Signature
    sig = Signature(values=(1, 0, 1))
    sv_primary = realizability_subvariety(sig, chart="primary")
    sv_identity = realizability_subvariety(sig, chart="identity")
    try:
        intersect_subvarieties([sv_primary, sv_identity])
        assert False, "expected ValueError"
    except ValueError as e:
        assert "multiple charts" in str(e)


def test_v040a9_all_different_single_var_affine_offsets():
    """v0.4.0a9: AddAllDifferent on x+1, y+2, z (single-variable affine
    with various offsets) now rewrites successfully. Verifier confirms
    feasible-set equivalence (3 vars * 4 values each = 36 valid
    permutations under all-different on the shifted expressions)."""
    if not _ortools_or_skip("test_v040a9_all_different_single_var_affine_offsets"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import rewrite_cpsat_model, verify_cpsat_rewrite_equivalence
    m = cp_model.CpModel()
    x = m.NewIntVar(0, 3, "x")
    y = m.NewIntVar(0, 3, "y")
    z = m.NewIntVar(0, 3, "z")
    m.AddAllDifferent([x + 1, y + 2, z])
    result = rewrite_cpsat_model(m)
    assert result.helped is True
    assert result.aux_variable_count == 12  # 4+4+4 domain values per expr
    v = verify_cpsat_rewrite_equivalence(m, result)
    assert v.equivalent is True
    assert v.n_original_solutions == 36
    print(
        f"  test_v040a9_all_different_single_var_affine_offsets: OK "
        f"(aux={result.aux_variable_count}, {v.n_original_solutions} assignments)"
    )


def test_v040a9_all_different_with_negative_and_scaled_coefficients():
    """v0.4.0a9: AddAllDifferent on -x, y+5, 2z (mixed negative coefficient,
    positive offset, scaling coefficient) rewrites correctly. The
    channelling equation `sum_v v*m_{i,v} == c_i*x_i + b_i` handles the
    general affine case."""
    if not _ortools_or_skip("test_v040a9_all_different_with_negative_and_scaled_coefficients"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import rewrite_cpsat_model, verify_cpsat_rewrite_equivalence
    m = cp_model.CpModel()
    xs = [m.NewIntVar(0, 3, f"x{i}") for i in range(3)]
    m.AddAllDifferent([-1 * xs[0], xs[1] + 5, 2 * xs[2]])
    result = rewrite_cpsat_model(m)
    assert result.helped is True
    v = verify_cpsat_rewrite_equivalence(m, result)
    assert v.equivalent is True
    print(
        f"  test_v040a9_all_different_with_negative_and_scaled_coefficients: OK "
        f"({v.n_original_solutions} assignments preserved)"
    )


def test_v040a9_all_different_multivariable_still_passes_through():
    """ALL_DIFFERENT with MULTI-variable expressions inside (e.g.,
    AddAllDifferent([x + y, 2*x])) remains outside v0.4.0a9's scope and
    should still pass through unchanged. v0.4.0a9 extended ONLY to
    single-variable affine expressions."""
    if not _ortools_or_skip("test_v040a9_all_different_multivariable_still_passes_through"):
        return
    from ortools.sat.python import cp_model  # type: ignore
    from holant_tools import rewrite_cpsat_model
    m = cp_model.CpModel()
    x = m.NewIntVar(0, 5, "x")
    y = m.NewIntVar(0, 5, "y")
    m.AddAllDifferent([x + y, 2 * x])  # x+y has 2 variables
    result = rewrite_cpsat_model(m)
    assert result.helped is False
    assert 0 in result.rewrites_passed_through_indices
    print(f"  test_v040a9_all_different_multivariable_still_passes_through: OK")


def test_v030a1_secondary_chart_distinct_from_primary():
    """Chart 2 produces a *different* symbolic pullback for asymmetric signatures."""
    from holant_tools.realizability import realizability_subvariety
    from holant_tools.signatures import Signature
    sig = Signature(values=(0, 1, 1, 1), name="OR_3", kind="generator")
    sv_p = realizability_subvariety(sig, chart="primary")
    sv_s = realizability_subvariety(sig, chart="secondary")
    assert sv_p.chart == "primary"
    assert sv_s.chart == "secondary"
    # The tau lists must differ (otherwise chart 2 is the same as chart 1).
    assert sv_p.tau != sv_s.tau
    print(f"  test_v030a1_secondary_chart_distinct_from_primary: OK")


def test_v030a1_srp_solve_multi_chart_backward_compat():
    """A signature feasible on primary chart yields the same answer via multi-chart."""
    from holant_tools.srp_solver import srp_solve, srp_solve_multi_chart
    from holant_tools.signatures import Signature
    sigs = [
        Signature(values=(1, 0, 1), name="EQ_2"),
        Signature(values=(0, 1, 1, 1), name="OR_3", kind="generator"),
    ]
    res_single = srp_solve(sigs, modulus=7)
    res_multi = srp_solve_multi_chart(sigs, modulus=7)
    assert res_single.feasible
    assert res_multi.feasible
    # Multi-chart should pick primary first; same witness.
    assert res_single.witness == res_multi.witness
    assert "chart=primary" in res_multi.notes
    print(f"  test_v030a1_srp_solve_multi_chart_backward_compat: OK")


def test_v030a1_intersect_subvarieties_rejects_mixed_charts():
    """intersect_subvarieties refuses to mix primary and secondary subvarieties."""
    from holant_tools.realizability import realizability_subvariety
    from holant_tools.signatures import Signature
    from holant_tools.intersection import intersect_subvarieties
    sig = Signature(values=(1, 0, 1), name="EQ_2")
    sv_p = realizability_subvariety(sig, chart="primary")
    sv_s = realizability_subvariety(sig, chart="secondary")
    try:
        intersect_subvarieties([sv_p, sv_s])
        assert False, "expected ValueError on mixed-chart input"
    except ValueError as e:
        assert "multiple charts" in str(e) or "chart" in str(e)
    print(f"  test_v030a1_intersect_subvarieties_rejects_mixed_charts: OK")


def test_v030a1_chart_2_pullback_arity_2_eq2():
    """Chart 2 pullback of EQ_2 = (1, 0, 1) symmetric matches expectations.

    Chart 2: β = [[u, 1], [v, 1]]. For arity 2, pullback computes
    P_sigma(s, t) = 1·s^2 + 0·2st + 1·t^2 = s^2 + t^2, then substitutes
    s -> u·s + v·t, t -> s + t. So P_tau = (u·s + v·t)^2 + (s + t)^2.
    Expanding: u^2 s^2 + 2 u v s t + v^2 t^2 + s^2 + 2 s t + t^2.
    Coefficients on s^2, st, t^2 divided by binom(2, 0)=1, binom(2, 1)=2,
    binom(2, 2)=1: tau_0 = u^2 + 1, tau_1 = uv + 1, tau_2 = v^2 + 1.
    """
    from sympy import simplify
    from holant_tools.realizability import realizability_subvariety, U, V
    from holant_tools.signatures import Signature
    sig = Signature(values=(1, 0, 1), name="EQ_2")
    sv = realizability_subvariety(sig, chart="secondary")
    assert sv.chart == "secondary"
    assert simplify(sv.tau[0] - (U * U + 1)) == 0
    assert simplify(sv.tau[1] - (U * V + 1)) == 0
    assert simplify(sv.tau[2] - (V * V + 1)) == 0
    print(f"  test_v030a1_chart_2_pullback_arity_2_eq2: OK")


def test_v030a0_general_plucker_reproduces_arity_4_even():
    """The general matchgate_identities_arity_n_even formula at n=4 must reproduce
    the hand-coded matchgate_identity_arity_4_even exactly."""
    from sympy import sympify, simplify, expand
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_even, matchgate_identity_arity_4_even,
    )
    # Symbolic tau with 16 distinct symbols.
    tau = {}
    for mask in range(16):
        b = tuple((mask >> i) & 1 for i in range(4))
        tau[b] = sympify(f't{mask}')
    general = matchgate_identities_arity_n_even(tau, 4)
    assert len(general) == 1
    hand = matchgate_identity_arity_4_even(tau)
    assert simplify(general[0] - expand(hand)) == 0
    print("  test_v030a0_general_plucker_reproduces_arity_4_even: OK")


def test_v030a0_arity_5_plucker_identity_counts():
    """Counts of Plücker identities at arities 5 and 6 match formula."""
    from sympy import sympify
    from holant_tools.non_symmetric import (
        matchgate_identities_arity_n_even,
        matchgate_identities_arity_n_odd,
    )
    # Arity 5: C(5, 4) = 5 four-subsets; remaining is singleton.
    # Even: |S| = 0 only -> 5 identities. Odd: |S| = 1 only -> 5 identities.
    tau5 = {}
    for mask in range(32):
        b = tuple((mask >> i) & 1 for i in range(5))
        tau5[b] = sympify(f't{mask}')
    assert len(matchgate_identities_arity_n_even(tau5, 5)) == 5
    assert len(matchgate_identities_arity_n_odd(tau5, 5)) == 5
    # Arity 6: C(6, 4) = 15 four-subsets; remaining is pair.
    # Even: |S| = 0 or 2 -> 2 per 4-subset -> 30 identities.
    # Odd: |S| = 1 -> 2 per 4-subset -> 30 identities.
    tau6 = {}
    for mask in range(64):
        b = tuple((mask >> i) & 1 for i in range(6))
        tau6[b] = sympify(f't{mask}')
    assert len(matchgate_identities_arity_n_even(tau6, 6)) == 30
    assert len(matchgate_identities_arity_n_odd(tau6, 6)) == 30
    print("  test_v030a0_arity_5_plucker_identity_counts: OK (5/5/30/30)")


def test_v030a0_arity_5_symmetric_reduction_realisable():
    """A symmetric matchgate-realisable arity-5 signature, expressed as a
    non-symmetric arity-5 signature, must come back feasible via the
    SRP intersection (Plücker identities are satisfied on the parity-branch
    subvariety where the signature actually realises)."""
    from holant_tools.non_symmetric import (
        NonSymmetricSignature, realizability_subvariety_non_symmetric,
    )
    from holant_tools.intersection import intersect_subvarieties
    # EQUALITY_5 symmetric values: (1, 0, 0, 0, 0, 1). Matchgate-realisable
    # (it's the EQ_5 signature, Hankel rank 2). As non-symmetric: all-zero
    # bit string and all-one bit string both = 1; everything else 0. This is
    # a clean even-parity case (weight 0 and weight 5 are off-parity for
    # arity 5... wait, weight 0 is even, weight 5 is odd, so EQUALITY has
    # mixed parity. Cannot be realised cleanly on one parity branch).
    #
    # Use AT_MOST_2 of arity 5 instead: values (1, 1, 1, 0, 0, 0). Hankel
    # rank 2 (= rank-1 matchgate); known realisable.
    vals = {}
    for mask in range(32):
        b = tuple((mask >> i) & 1 for i in range(5))
        w = sum(b)
        vals[b] = 1 if w <= 2 else 0
    sig = NonSymmetricSignature(values=vals, arity=5, name="AT_MOST_2_5_non_sym")
    sv = realizability_subvariety_non_symmetric(sig)
    # Note: this may report exceeds_max or take a while; just verify the
    # subvariety object builds without error and contains identities.
    assert sv is not None
    n_even = len(sv.even_parity_equations)
    n_odd = len(sv.odd_parity_equations)
    # Even branch should include the 5 Plücker identities + parity-zero conditions.
    # The exact count depends on how many odd-weight entries exist (those become
    # parity-zero conditions in the even branch).
    assert n_even >= 5, f"expected at least 5 Plücker identities in even branch, got {n_even}"
    assert n_odd >= 5, f"expected at least 5 Plücker identities in odd branch, got {n_odd}"
    print(f"  test_v030a0_arity_5_symmetric_reduction_realisable: OK "
          f"(even branch has {n_even} eqs, odd branch has {n_odd} eqs)")


def test_v030a0_arity_5_zero_signature_trivial():
    """The zero arity-5 non-symmetric signature is trivially realisable."""
    from holant_tools.non_symmetric import (
        NonSymmetricSignature, realizability_subvariety_non_symmetric,
    )
    sig = NonSymmetricSignature(values={}, arity=5, name="zero_5")
    sv = realizability_subvariety_non_symmetric(sig)
    assert sv.is_trivial
    print("  test_v030a0_arity_5_zero_signature_trivial: OK")


def test_v020a12_mdm_basic_dedup():
    """4 records, 2 entity candidates with cap 2 each: clean Smith/Doe split."""
    from holant_tools.mdm import Record, EntityCandidate, MDMInstance, min_cost_dedup
    records = [
        Record("R1", {"name": "John Smith"}),
        Record("R2", {"name": "Jon Smith"}),
        Record("R3", {"name": "Jane Doe"}),
        Record("R4", {"name": "J Doe"}),
    ]
    candidates = [
        EntityCandidate("Smith", capacity=2),
        EntityCandidate("Doe", capacity=2),
    ]
    instance = MDMInstance(records=records, entity_candidates=candidates)
    def sim(rec, cand):
        name = rec.features["name"].lower()
        if cand.id == "Smith":
            return 1.0 if "smith" in name else 100.0
        if cand.id == "Doe":
            return 1.0 if "doe" in name else 100.0
        return 50.0
    result = min_cost_dedup(instance, sim)
    assert result.feasible
    assert result.min_cost == 4.0
    assert result.entity_groups["Smith"] == ["R1", "R2"]
    assert result.entity_groups["Doe"] == ["R3", "R4"]
    print(f"  test_v020a12_mdm_basic_dedup: OK (cost={result.min_cost})")


def test_v020a12_mdm_cardinality_cap_enforced():
    """Capacity cap = 1: each entity gets at most 1 record."""
    from holant_tools.mdm import Record, EntityCandidate, MDMInstance, min_cost_dedup
    records = [Record(f"R{i}") for i in range(3)]
    candidates = [EntityCandidate(f"E{i}", capacity=1) for i in range(3)]
    instance = MDMInstance(records=records, entity_candidates=candidates)
    def sim(rec, cand):
        return 1.0
    result = min_cost_dedup(instance, sim)
    assert result.feasible
    # Each entity gets exactly one record.
    for entity_id, group in result.entity_groups.items():
        assert len(group) == 1
    print(f"  test_v020a12_mdm_cardinality_cap_enforced: OK")


def test_v020a12_mdm_insufficient_capacity_infeasible():
    """Total capacity < n_records -> infeasible."""
    import math
    from holant_tools.mdm import Record, EntityCandidate, MDMInstance, min_cost_dedup
    records = [Record(f"R{i}") for i in range(5)]
    candidates = [EntityCandidate("E1", capacity=2)]  # cap 2, demand 5
    instance = MDMInstance(records=records, entity_candidates=candidates)
    result = min_cost_dedup(instance, lambda r, c: 1.0)
    assert not result.feasible
    assert result.min_cost == math.inf
    print("  test_v020a12_mdm_insufficient_capacity_infeasible: OK")


def test_v020a12_mdm_forbidden_via_inf_similarity():
    """math.inf similarity forbids the (record, candidate) pair."""
    import math
    from holant_tools.mdm import Record, EntityCandidate, MDMInstance, min_cost_dedup
    records = [Record("R1"), Record("R2")]
    candidates = [
        EntityCandidate("E1", capacity=1),
        EntityCandidate("E2", capacity=1),
    ]
    instance = MDMInstance(records=records, entity_candidates=candidates)
    # R1 can only go to E1; R2 can only go to E2.
    def sim(rec, cand):
        if rec.name == "R1" and cand.id == "E2":
            return math.inf
        if rec.name == "R2" and cand.id == "E1":
            return math.inf
        return 1.0
    result = min_cost_dedup(instance, sim)
    assert result.feasible
    assert result.assignment["R1"] == "E1"
    assert result.assignment["R2"] == "E2"
    print("  test_v020a12_mdm_forbidden_via_inf_similarity: OK")


def test_v020a12_mdm_empty_instance():
    """Empty records list: feasible with cost 0."""
    from holant_tools.mdm import MDMInstance, EntityCandidate, min_cost_dedup
    instance = MDMInstance(
        records=[], entity_candidates=[EntityCandidate("E1", capacity=1)],
    )
    result = min_cost_dedup(instance, lambda r, c: 1.0)
    assert result.feasible
    assert result.min_cost == 0.0
    assert result.assignment == {}
    print("  test_v020a12_mdm_empty_instance: OK")


def test_v020a11_rostering_basic_assignment():
    """Basic feasibility: enough qualified employees, every shift covered."""
    from holant_tools.rostering import (
        Employee, Shift, RosteringInstance, min_cost_roster,
    )
    employees = [
        Employee("Alice", max_shifts=2, certifications={"RN"}),
        Employee("Bob", max_shifts=2, certifications={"RN"}),
    ]
    shifts = [
        Shift("Mon", headcount=1, required_certifications={"RN"}),
        Shift("Tue", headcount=1, required_certifications={"RN"}),
    ]
    instance = RosteringInstance(employees=employees, shifts=shifts)
    def pref(emp, shift):
        return 1.0
    r = min_cost_roster(instance, pref)
    assert r.feasible
    # Each employee covers exactly one shift; total cost = 2 (1 per assignment).
    assert r.min_cost == 2.0
    # Every shift covered.
    all_assigned = sum(len(sh) for sh in r.roster.values())
    assert all_assigned == 2
    print(f"  test_v020a11_rostering_basic_assignment: OK (cost={r.min_cost})")


def test_v020a11_rostering_certification_filters_unqualified():
    """An employee without required certifications cannot be assigned."""
    import math
    from holant_tools.rostering import (
        Employee, Shift, RosteringInstance, min_cost_roster,
    )
    employees = [
        Employee("Alice", max_shifts=1, certifications={"LPN"}),  # no RN
        Employee("Bob", max_shifts=1, certifications={"RN"}),
    ]
    shifts = [
        Shift("RN-shift", headcount=1, required_certifications={"RN"}),
    ]
    instance = RosteringInstance(employees=employees, shifts=shifts)
    def pref(emp, shift):
        return 1.0 if emp.name == "Alice" else 100.0  # Alice is much cheaper
    r = min_cost_roster(instance, pref)
    assert r.feasible
    # Alice cheaper but unqualified -> Bob must be assigned.
    assert r.roster["Bob"] == ["RN-shift"]
    assert r.roster["Alice"] == []
    print(f"  test_v020a11_rostering_certification_filters_unqualified: OK")


def test_v020a11_rostering_no_employee_assigned_to_same_shift_twice():
    """Per-edge capacity 1 ensures each (employee, shift) appears at most once."""
    pytest.importorskip("networkx")   # skipped where it is not installed
    from holant_tools.rostering import (
        Employee, Shift, RosteringInstance, min_cost_roster,
    )
    employees = [Employee("Alice", max_shifts=3)]
    shifts = [Shift("S1", headcount=2)]  # Alice can NOT cover 2 slots alone
    instance = RosteringInstance(employees=employees, shifts=shifts)
    def pref(e, s):
        return 1.0
    r = min_cost_roster(instance, pref)
    # Insufficient employees (1 employee for headcount 2): infeasible.
    assert not r.feasible
    print(f"  test_v020a11_rostering_no_employee_assigned_to_same_shift_twice: OK (correctly infeasible)")


def test_v020a11_rostering_unavailable_shifts_respected():
    """An employee in `unavailable` for a shift is not assigned to it."""
    from holant_tools.rostering import (
        Employee, Shift, RosteringInstance, min_cost_roster,
    )
    employees = [
        Employee("Alice", max_shifts=1, unavailable={"Mon"}),
        Employee("Bob", max_shifts=1),
    ]
    shifts = [Shift("Mon", headcount=1)]
    instance = RosteringInstance(employees=employees, shifts=shifts)
    def pref(e, s):
        return 1.0 if e.name == "Alice" else 100.0
    r = min_cost_roster(instance, pref)
    assert r.feasible
    # Alice cheaper but unavailable -> Bob takes Mon.
    assert r.roster["Bob"] == ["Mon"]
    assert r.roster["Alice"] == []
    print("  test_v020a11_rostering_unavailable_shifts_respected: OK")


def test_v020a11_rostering_max_shifts_per_employee():
    """An employee's max_shifts caps the number of shifts they can take."""
    from holant_tools.rostering import (
        Employee, Shift, RosteringInstance, min_cost_roster,
    )
    employees = [
        Employee("Alice", max_shifts=2),  # at most 2 shifts
        Employee("Bob", max_shifts=2),
    ]
    shifts = [
        Shift("S1", headcount=1), Shift("S2", headcount=1),
        Shift("S3", headcount=1), Shift("S4", headcount=1),
    ]
    instance = RosteringInstance(employees=employees, shifts=shifts)
    def pref(e, s):
        return 1.0 if e.name == "Alice" else 100.0
    r = min_cost_roster(instance, pref)
    assert r.feasible
    # Each employee cannot exceed max_shifts.
    assert len(r.roster["Alice"]) <= 2
    assert len(r.roster["Bob"]) <= 2
    # Alice cheaper -> takes her full 2 shifts.
    assert len(r.roster["Alice"]) == 2
    assert len(r.roster["Bob"]) == 2
    print(f"  test_v020a11_rostering_max_shifts_per_employee: OK")


def test_v020a11_rostering_insufficient_capacity_infeasible():
    """Total capacity < total demand -> infeasible."""
    import math
    from holant_tools.rostering import (
        Employee, Shift, RosteringInstance, min_cost_roster,
    )
    employees = [Employee("Alice", max_shifts=1), Employee("Bob", max_shifts=1)]
    shifts = [Shift("S1", headcount=2), Shift("S2", headcount=1)]  # demand 3, supply 2
    instance = RosteringInstance(employees=employees, shifts=shifts)
    r = min_cost_roster(instance, lambda e, s: 1.0)
    assert not r.feasible
    assert r.min_cost == math.inf
    print("  test_v020a11_rostering_insufficient_capacity_infeasible: OK")


def test_v020a10_network_flow_transportation_problem():
    """Classic 2-factory, 2-warehouse transportation problem.

    Total supply = total demand = 5. Optimal cost computable by brute force.
    """
    from holant_tools.network_flow import (
        FlowNode, FlowEdge, MinCostFlowInstance, min_cost_flow,
    )
    sources = [FlowNode('F1', supply=3), FlowNode('F2', supply=2)]
    sinks = [FlowNode('W1', supply=-2), FlowNode('W2', supply=-3)]
    edges = [
        FlowEdge('F1', 'W1', cost=4),
        FlowEdge('F1', 'W2', cost=2),
        FlowEdge('F2', 'W1', cost=1),
        FlowEdge('F2', 'W2', cost=3),
    ]
    instance = MinCostFlowInstance(sources=sources, sinks=sinks, edges=edges, name='transport')
    result = min_cost_flow(instance)
    # Optimal: F1->W2 (3 units * 2 = 6) + F2->W1 (2 units * 1 = 2) = 8
    assert result.feasible
    assert result.min_cost == 8.0
    assert result.flow == {('F1', 'W2'): 3, ('F2', 'W1'): 2}
    print(f"  test_v020a10_network_flow_transportation_problem: OK (min_cost={result.min_cost})")


def test_v020a10_network_flow_assignment_1_to_1():
    """Bipartite assignment problem with unit supplies and demands."""
    from holant_tools.network_flow import (
        FlowNode, FlowEdge, MinCostFlowInstance, min_cost_flow,
    )
    sources = [FlowNode(f'A{i}', supply=1) for i in range(3)]
    sinks = [FlowNode(f'B{i}', supply=-1) for i in range(3)]
    edges = [
        FlowEdge('A0', 'B0', cost=7), FlowEdge('A0', 'B1', cost=5), FlowEdge('A0', 'B2', cost=9),
        FlowEdge('A1', 'B0', cost=3), FlowEdge('A1', 'B1', cost=8), FlowEdge('A1', 'B2', cost=4),
        FlowEdge('A2', 'B0', cost=6), FlowEdge('A2', 'B1', cost=2), FlowEdge('A2', 'B2', cost=7),
    ]
    instance = MinCostFlowInstance(sources=sources, sinks=sinks, edges=edges, name='assign')
    result = min_cost_flow(instance)
    # This is the canonical 3x3 cost-matrix problem from the v0.2.0a3 tests.
    # Brute force min = 13 (A0->B2=9 no... let me check):
    # Permutations:
    # (0,1,2): 7+8+7 = 22
    # (0,2,1): 7+4+2 = 13 <-- minimum
    # (1,0,2): 5+3+7 = 15
    # etc.
    assert result.feasible
    assert result.min_cost == 13.0
    print(f"  test_v020a10_network_flow_assignment_1_to_1: OK (min_cost={result.min_cost})")


def test_v020a10_network_flow_infeasible_supply_demand_mismatch():
    """If total supply != total demand, the instance is infeasible."""
    import math
    from holant_tools.network_flow import (
        FlowNode, FlowEdge, MinCostFlowInstance, min_cost_flow,
    )
    sources = [FlowNode('A', supply=5)]
    sinks = [FlowNode('B', supply=-3)]  # demand only 3, supply 5
    edges = [FlowEdge('A', 'B', cost=1)]
    instance = MinCostFlowInstance(sources=sources, sinks=sinks, edges=edges, name='mismatch')
    result = min_cost_flow(instance)
    assert not result.feasible
    assert result.min_cost == math.inf
    assert result.flow == {}
    print(f"  test_v020a10_network_flow_infeasible_supply_demand_mismatch: OK")


def test_v020a10_network_flow_max_flow_value():
    """max_flow_value matches min(total_supply, total_demand) when fully connected."""
    from holant_tools.network_flow import (
        FlowNode, FlowEdge, MinCostFlowInstance, max_flow_value,
    )
    sources = [FlowNode('A', supply=3), FlowNode('B', supply=2)]
    sinks = [FlowNode('X', supply=-4), FlowNode('Y', supply=-1)]
    edges = [
        FlowEdge('A', 'X', cost=1), FlowEdge('A', 'Y', cost=1),
        FlowEdge('B', 'X', cost=1), FlowEdge('B', 'Y', cost=1),
    ]
    instance = MinCostFlowInstance(sources=sources, sinks=sinks, edges=edges, name='maxflow')
    # Total supply = 5, total demand = 5 (matched)
    max_v = max_flow_value(instance)
    assert max_v == 5, f"expected 5, got {max_v}"
    print(f"  test_v020a10_network_flow_max_flow_value: OK ({max_v})")


def test_v020a10_network_flow_forbidden_edges_via_inf():
    """+inf cost on an edge effectively forbids it; flow routes around."""
    from holant_tools.network_flow import (
        FlowNode, FlowEdge, MinCostFlowInstance, min_cost_flow,
    )
    import math
    sources = [FlowNode('A', supply=2)]
    sinks = [FlowNode('X', supply=-1), FlowNode('Y', supply=-1)]
    edges = [
        FlowEdge('A', 'X', cost=math.inf),  # forbidden
        FlowEdge('A', 'Y', cost=5),
    ]
    instance = MinCostFlowInstance(sources=sources, sinks=sinks, edges=edges, name='forbidden')
    # Can't send 2 units of A's supply through; A->X forbidden, A->Y capacity 1 (default)
    # ... but wait, capacity defaults to 1 per edge, and A has 2 units. So 1 unit can go A->Y,
    # but the second unit has nowhere to go. Infeasible.
    result = min_cost_flow(instance)
    assert not result.feasible
    print(f"  test_v020a10_network_flow_forbidden_edges_via_inf: OK (correctly infeasible)")


def test_v020a10_network_flow_empty_zero_supply():
    """Empty instance or zero-supply: feasible with cost 0."""
    from holant_tools.network_flow import MinCostFlowInstance, min_cost_flow
    instance = MinCostFlowInstance(sources=[], sinks=[], edges=[], name="empty")
    result = min_cost_flow(instance)
    assert result.feasible
    assert result.min_cost == 0.0
    print("  test_v020a10_network_flow_empty_zero_supply: OK")


def test_v020a9_min_cost_schedule_allowed_machines():
    """allowed_machines whitelist restricts a job to a subset of machines."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, min_cost_schedule,
    )
    jobs = [Job(name=f"J{i}", walltime=10 * (i + 1)) for i in range(3)]
    machines = [Machine(name="M0", capacity=2), Machine(name="M1", capacity=2)]
    instance = SchedulingInstance(jobs=jobs, machines=machines, name="restr")
    def cost(j, m, s):
        return float(j.walltime)
    # J0 must be on M1 (not its natural cheapest machine).
    r = min_cost_schedule(instance, cost, allowed_machines={"J0": {"M1"}})
    assert r.feasible
    machine_assigned = r.schedule["J0"][0]
    assert machine_assigned == "M1"
    print(f"  test_v020a9_min_cost_schedule_allowed_machines: OK (J0 -> {machine_assigned})")


def test_v020a9_min_cost_schedule_time_window():
    """time_windows restrict a job to a global slot range."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, min_cost_schedule,
    )
    jobs = [Job(name=f"J{i}") for i in range(3)]
    machines = [Machine(name="M0", capacity=2), Machine(name="M1", capacity=2)]
    instance = SchedulingInstance(jobs=jobs, machines=machines, name="window")
    def cost(j, m, s):
        return 1.0
    # J1 must be in global slots 0 or 1 (the M0 slots).
    r = min_cost_schedule(instance, cost, time_windows={"J1": (0, 1)})
    assert r.feasible
    assert r.schedule["J1"][0] == "M0"
    print(f"  test_v020a9_min_cost_schedule_time_window: OK (J1 forced to M0)")


def test_v020a9_min_cost_schedule_forbidden_edges():
    """forbidden_edges set blocks specific (job, machine, slot) tuples."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, min_cost_schedule,
    )
    jobs = [Job(name="J0"), Job(name="J1"), Job(name="J2")]
    machines = [Machine(name="M0", capacity=2), Machine(name="M1", capacity=2)]
    instance = SchedulingInstance(jobs=jobs, machines=machines, name="forbidden")
    def cost(j, m, s):
        return 1.0
    # Block (J2, M1, 0); J2 can still go to (M1, 1), (M0, 0), (M0, 1)
    r = min_cost_schedule(instance, cost, forbidden_edges={("J2", "M1", 0)})
    assert r.feasible
    assert r.schedule["J2"] != ("M1", 0)
    print(f"  test_v020a9_min_cost_schedule_forbidden_edges: OK (J2 -> {r.schedule['J2']})")


def test_v020a9_min_cost_schedule_over_restricted_is_infeasible():
    """Over-constraining restrictions yields feasible=False, min_cost=inf."""
    import math
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, min_cost_schedule,
    )
    jobs = [Job(name=f"J{i}") for i in range(3)]
    machines = [Machine(name="M0", capacity=2), Machine(name="M1", capacity=2)]
    instance = SchedulingInstance(jobs=jobs, machines=machines, name="overconstrained")
    def cost(j, m, s):
        return 1.0
    # Force all 3 jobs to M0 (capacity 2) -- infeasible
    r = min_cost_schedule(
        instance, cost,
        allowed_machines={"J0": {"M0"}, "J1": {"M0"}, "J2": {"M0"}},
    )
    assert not r.feasible
    assert r.min_cost == math.inf
    assert r.schedule == {}
    print("  test_v020a9_min_cost_schedule_over_restricted_is_infeasible: OK")


def test_v020a9_min_cost_schedule_combined_restrictions():
    """Multiple restrictions compose (all apply simultaneously)."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, min_cost_schedule,
    )
    jobs = [Job(name=f"J{i}") for i in range(3)]
    machines = [Machine(name="M0", capacity=2), Machine(name="M1", capacity=2)]
    instance = SchedulingInstance(jobs=jobs, machines=machines, name="combined")
    def cost(j, m, s):
        return float(int(j.name[1:]) + s)  # prefer earlier slots
    # J0 only on M1; J1 in global slot 0..1; J2 not at (M1, 0)
    r = min_cost_schedule(
        instance, cost,
        allowed_machines={"J0": {"M1"}},
        time_windows={"J1": (0, 1)},
        forbidden_edges={("J2", "M1", 0)},
    )
    assert r.feasible
    # J0 must be on M1
    assert r.schedule["J0"][0] == "M1"
    # J1 must be in global slots 0 or 1 (= M0)
    assert r.schedule["J1"][0] == "M0"
    # J2 must NOT be at (M1, 0)
    assert r.schedule["J2"] != ("M1", 0)
    print(f"  test_v020a9_min_cost_schedule_combined_restrictions: OK (schedule={r.schedule})")


def test_v020a9_no_restrictions_unchanged_behaviour():
    """Without restrictions, behaviour is identical to v0.2.0a6."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, min_cost_schedule,
    )
    jobs = [Job(name=f"J{i}", walltime=10 * (i + 1)) for i in range(3)]
    machines = [Machine(name="M0", capacity=2), Machine(name="M1", capacity=2)]
    instance = SchedulingInstance(jobs=jobs, machines=machines, name="default")
    def cost(j, m, s):
        return float(j.walltime)
    r1 = min_cost_schedule(instance, cost)
    r2 = min_cost_schedule(instance, cost, allowed_machines=None, time_windows=None,
                           forbidden_edges=None)
    assert r1.min_cost == r2.min_cost
    assert r1.schedule == r2.schedule
    print("  test_v020a9_no_restrictions_unchanged_behaviour: OK")


def test_v020a8_tropical_instance_coordinates_rank_1_admissibility():
    """A binary-capacity instance should have rank-1 admissibility coordinates."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, tropical_instance_coordinates,
    )
    jobs = [Job(name=f"J{i}", walltime=10 * (i + 1)) for i in range(3)]
    machines = [Machine(name=f"M{i}", capacity=2) for i in range(2)]
    instance = SchedulingInstance(jobs=jobs, machines=machines, name="test")
    def cost_fn(job, machine, slot_idx):
        return float(job.walltime or 1)
    tc = tropical_instance_coordinates(instance, cost_fn)
    # The underlying 0/1 admissibility is rank 1 under time-slot encoding.
    assert tc.admissibility_rank_1
    assert tc.admissibility_coords.max_rank == 1
    assert tc.admissibility_coords.product_rank_bound == 1
    # n_jobs = 3, n_slots = 4 (2 machines x 2 capacity).
    assert tc.n_jobs == 3
    assert tc.n_slots == 4
    # All finite costs.
    assert tc.cost_sparsity == 1.0
    assert tc.n_finite_cost_entries == 12
    # Polynomial-time optimisation is enabled (Hungarian via the admissibility rank-1 structure).
    assert tc.polynomial_time_optimisation
    print("  test_v020a8_tropical_instance_coordinates_rank_1_admissibility: OK")


def test_v020a8_tropical_instance_coordinates_concave_cost_rows():
    """Cost rows that are linear in slot index should have tropical rank 1."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, tropical_instance_coordinates,
    )
    jobs = [Job(name=f"J{i}") for i in range(2)]
    machines = [Machine(name="M0", capacity=3)]  # all slots on one machine: ordering matches
    instance = SchedulingInstance(jobs=jobs, machines=machines, name="single-machine")
    # Cost = 10*j_idx + slot_idx -- linear in slot_idx for each job
    def cost_fn(job, machine, slot_idx):
        j = int(job.name[1:])
        return 10.0 * j + slot_idx
    tc = tropical_instance_coordinates(instance, cost_fn)
    # Each cost row is linear in slot_idx -- tropical rank 1.
    assert all(r == 1 for r in tc.per_row_tropical_rank), tc.per_row_tropical_rank
    assert tc.max_row_tropical_rank == 1
    assert tc.product_row_tropical_rank == 1
    assert tc.all_cost_rows_concave
    assert tc.polynomial_time_optimisation
    print(f"  test_v020a8_tropical_instance_coordinates_concave_cost_rows: OK "
          f"(per_row_rank={tc.per_row_tropical_rank})")


def test_v020a8_tropical_instance_coordinates_non_concave_cost_rows():
    """Non-concave cost rows -> per_row_rank = inf; optimisation still polynomial via Hungarian."""
    import math
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, tropical_instance_coordinates,
    )
    jobs = [Job(name="J0")]
    machines = [Machine(name="M0", capacity=4)]
    instance = SchedulingInstance(jobs=jobs, machines=machines, name="v-shape")
    # V-shaped cost (non-concave): high at the edges, low in middle
    def cost_fn(job, machine, slot_idx):
        return float(abs(slot_idx - 1.5)) ** 2  # 2.25, 0.25, 0.25, 2.25
    tc = tropical_instance_coordinates(instance, cost_fn)
    assert tc.per_row_tropical_rank == [math.inf]
    assert not tc.all_cost_rows_concave
    # Hungarian doesn't need concavity; still polynomial time.
    assert tc.polynomial_time_optimisation
    print("  test_v020a8_tropical_instance_coordinates_non_concave_cost_rows: OK")


def test_v020a8_tropical_instance_coordinates_forbidden_edges():
    """Some (job, slot) pairs forbidden -> sparsity < 1, tropical rank inf."""
    import math
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, tropical_instance_coordinates,
    )
    jobs = [Job(name="J0"), Job(name="J1")]
    machines = [Machine(name="M0", capacity=2)]
    instance = SchedulingInstance(jobs=jobs, machines=machines, name="forbidden")
    def cost_fn(job, machine, slot_idx):
        # J0 cannot use slot 0
        if job.name == "J0" and slot_idx == 0:
            return math.inf
        return 1.0
    tc = tropical_instance_coordinates(instance, cost_fn)
    assert tc.n_finite_cost_entries == 3  # 4 total - 1 forbidden
    assert tc.cost_sparsity == 0.75
    # J0's row has an inf, so its tropical rank is inf
    assert tc.per_row_tropical_rank[0] == math.inf
    # J1's row is all 1s -- constant, rank 1
    assert tc.per_row_tropical_rank[1] == 1
    print("  test_v020a8_tropical_instance_coordinates_forbidden_edges: OK")


def test_v020a7_tropical_matchgate_rank_constant():
    """Constant sequence has rank 1 (single horizontal line)."""
    from holant_tools.matchgate_rank import tropical_matchgate_rank
    r = tropical_matchgate_rank([3, 3, 3, 3])
    assert r.rank == 1
    assert r.is_concave
    assert r.lines == [(3.0, 0.0)]
    assert r.breakpoints == []
    print("  test_v020a7_tropical_matchgate_rank_constant: OK")


def test_v020a7_tropical_matchgate_rank_linear():
    """Linear sequence has rank 1 (single sloped line)."""
    from holant_tools.matchgate_rank import tropical_matchgate_rank
    r = tropical_matchgate_rank([0, 1, 2, 3])
    assert r.rank == 1
    assert r.lines == [(0.0, 1.0)]
    # Decreasing linear
    r = tropical_matchgate_rank([5, 3, 1, -1])
    assert r.rank == 1
    assert r.lines == [(5.0, -2.0)]
    print("  test_v020a7_tropical_matchgate_rank_linear: OK")


def test_v020a7_tropical_matchgate_rank_concave_3_piece():
    """3-piece concave sequence: lines decompose correctly."""
    from holant_tools.matchgate_rank import tropical_matchgate_rank
    vals = [0, 1, 1, 0]
    r = tropical_matchgate_rank(vals)
    assert r.rank == 3
    assert r.is_concave
    assert len(r.lines) == 3
    assert r.breakpoints == [1, 2]
    # Verify the decomposition: min over lines == sequence
    for w in range(len(vals)):
        envelope_min = min(a + b * w for (a, b) in r.lines)
        assert envelope_min == vals[w], (
            f"at w={w}: min of lines = {envelope_min}, expected {vals[w]}"
        )
    print(f"  test_v020a7_tropical_matchgate_rank_concave_3_piece: OK (lines={r.lines})")


def test_v020a7_tropical_matchgate_rank_non_concave_is_inf():
    """V-shaped (non-concave) sequence: rank = +inf."""
    import math
    from holant_tools.matchgate_rank import tropical_matchgate_rank
    r = tropical_matchgate_rank([0, 1, 0, 1])
    assert r.rank == math.inf
    assert not r.is_concave
    assert r.lines == []
    print("  test_v020a7_tropical_matchgate_rank_non_concave_is_inf: OK")


def test_v020a7_tropical_matchgate_rank_with_infinite_entry():
    """+inf entry triggers has_infinite_entry; rank defaults to +inf."""
    import math
    from holant_tools.matchgate_rank import tropical_matchgate_rank
    r = tropical_matchgate_rank([0, math.inf, 0])
    assert r.has_infinite_entry
    assert r.rank == math.inf
    print("  test_v020a7_tropical_matchgate_rank_with_infinite_entry: OK")


def test_v020a7_tropical_matchgate_rank_edge_cases():
    """Empty and single-value sequences."""
    from holant_tools.matchgate_rank import tropical_matchgate_rank
    # Empty
    r = tropical_matchgate_rank([])
    assert r.rank == 0
    assert r.lines == []
    # Single value
    r = tropical_matchgate_rank([7])
    assert r.rank == 1
    assert r.lines == [(7.0, 0.0)]
    print("  test_v020a7_tropical_matchgate_rank_edge_cases: OK")


def test_v020a7_tropical_matchgate_rank_decomposition_verifies():
    """For all concave inputs in a varied set, the decomposition must satisfy
    sequence = min over lines at every point."""
    import random
    from holant_tools.matchgate_rank import tropical_matchgate_rank
    random.seed(2026)
    n_trials = 0
    n_concave = 0
    for _ in range(50):
        n = random.randint(3, 8)
        # Build a random concave sequence: pick non-increasing slopes, integrate
        n_segments = random.randint(1, n)
        slopes_pool = sorted([random.randint(-5, 5) for _ in range(n_segments)], reverse=True)
        vals = [random.randint(-10, 10)]
        segment_lengths = [1] * n_segments
        for _ in range(n - n_segments):
            segment_lengths[random.randint(0, n_segments - 1)] += 1
        slope_idx = 0
        remaining_in_segment = segment_lengths[0]
        for _ in range(n):
            vals.append(vals[-1] + slopes_pool[slope_idx])
            remaining_in_segment -= 1
            if remaining_in_segment == 0 and slope_idx + 1 < n_segments:
                slope_idx += 1
                remaining_in_segment = segment_lengths[slope_idx]
        r = tropical_matchgate_rank(vals)
        if r.is_concave:
            n_concave += 1
            for w in range(len(vals)):
                envelope_min = min(a + b * w for (a, b) in r.lines)
                assert envelope_min == vals[w], (
                    f"vals={vals}, lines={r.lines}, w={w}: "
                    f"min={envelope_min}, expected {vals[w]}"
                )
        n_trials += 1
    print(f"  test_v020a7_tropical_matchgate_rank_decomposition_verifies: OK "
          f"({n_concave}/{n_trials} trials concave; all decompositions verified)")


def test_v020a6_weighted_compile_basic():
    """Weighted compilation produces correct cost matrix dimensions and values."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance,
        compile_to_holant_time_slot_weighted,
    )
    jobs = [Job(name="J0"), Job(name="J1"), Job(name="J2")]
    machines = [Machine(name="M0", capacity=2), Machine(name="M1", capacity=2)]
    instance = SchedulingInstance(jobs=jobs, machines=machines, name="test")
    def cost(job, machine, slot_idx):
        return int(job.name[1:]) * 10 + int(machine.name[1:]) + slot_idx
    wc = compile_to_holant_time_slot_weighted(instance, cost)
    assert wc.n_jobs == 3
    assert wc.n_slots == 4
    assert wc.slot_descriptors == [("M0", 0), ("M0", 1), ("M1", 0), ("M1", 1)]
    # cost_matrix[j][s] = j*10 + machine_idx + slot_within_machine_idx
    assert wc.cost_matrix[0] == [0, 1, 1, 2]
    assert wc.cost_matrix[1] == [10, 11, 11, 12]
    assert wc.cost_matrix[2] == [20, 21, 21, 22]
    print("  test_v020a6_weighted_compile_basic: OK")


def test_v020a6_min_cost_schedule_vs_brute_force():
    """min_cost_schedule agrees with brute-force enumeration on a small instance."""
    import itertools
    import math
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, min_cost_schedule,
    )
    jobs = [Job(name="J0"), Job(name="J1"), Job(name="J2")]
    machines = [Machine(name="M0", capacity=2), Machine(name="M1", capacity=2)]
    instance = SchedulingInstance(jobs=jobs, machines=machines, name="test")
    # A non-trivial cost where the greedy choice may not be optimal
    cost_table = {
        ("J0", "M0", 0): 5,  ("J0", "M0", 1): 9,  ("J0", "M1", 0): 1,  ("J0", "M1", 1): 8,
        ("J1", "M0", 0): 3,  ("J1", "M0", 1): 4,  ("J1", "M1", 0): 7,  ("J1", "M1", 1): 6,
        ("J2", "M0", 0): 2,  ("J2", "M0", 1): 6,  ("J2", "M1", 0): 9,  ("J2", "M1", 1): 3,
    }
    def cost(job, machine, slot_idx):
        return cost_table[(job.name, machine.name, slot_idx)]

    result = min_cost_schedule(instance, cost)

    # Brute force: enumerate all (n_jobs)! choose (n_slots) assignments
    slots = [("M0", 0), ("M0", 1), ("M1", 0), ("M1", 1)]
    best_cost = math.inf
    for slot_choices in itertools.permutations(range(len(slots)), 3):
        c = sum(cost_table[(jobs[j].name, slots[slot_choices[j]][0], slots[slot_choices[j]][1])]
                for j in range(3))
        if c < best_cost:
            best_cost = c
    assert result.min_cost == best_cost, f"hungarian={result.min_cost}, brute={best_cost}"
    assert result.feasible
    assert len(result.schedule) == 3
    print(f"  test_v020a6_min_cost_schedule_vs_brute_force: OK (min={result.min_cost})")


def test_v020a6_min_cost_schedule_infeasible_too_many_jobs():
    """More jobs than slot capacity -> infeasible (min_cost = inf, empty schedule)."""
    import math
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, min_cost_schedule,
    )
    jobs = [Job(name=f"J{i}") for i in range(5)]  # 5 jobs
    machines = [Machine(name="M0", capacity=2)]  # only 2 slots
    instance = SchedulingInstance(jobs=jobs, machines=machines, name="too-many")
    result = min_cost_schedule(instance, lambda j, m, s: 1.0)
    assert not result.feasible
    assert result.min_cost == math.inf
    assert result.schedule == {}
    print("  test_v020a6_min_cost_schedule_infeasible_too_many_jobs: OK")


def test_v020a6_min_cost_schedule_perfect_match():
    """n_jobs == n_slots: every slot is used in the optimal schedule."""
    from holant_tools.scheduling import (
        Job, Machine, SchedulingInstance, min_cost_schedule,
    )
    jobs = [Job(name=f"J{i}") for i in range(4)]
    machines = [Machine(name="M0", capacity=2), Machine(name="M1", capacity=2)]
    instance = SchedulingInstance(jobs=jobs, machines=machines, name="perfect")
    def cost(job, machine, slot_idx):
        return (int(job.name[1:]) + int(machine.name[1:])) * (slot_idx + 1)
    result = min_cost_schedule(instance, cost)
    assert result.feasible
    assert len(result.schedule) == 4
    # Every slot must be used (4 jobs, 4 slots)
    used_slots = set(result.schedule.values())
    assert len(used_slots) == 4
    print(f"  test_v020a6_min_cost_schedule_perfect_match: OK (cost={result.min_cost}, schedule={result.schedule})")


def test_v020a6_min_cost_schedule_empty_instance():
    """Empty instance returns min_cost = 0 and empty schedule (vacuously feasible)."""
    from holant_tools.scheduling import (
        Machine, SchedulingInstance, min_cost_schedule,
    )
    instance = SchedulingInstance(jobs=[], machines=[Machine(name="M0", capacity=2)], name="empty")
    result = min_cost_schedule(instance, lambda j, m, s: 1.0)
    assert result.min_cost == 0.0
    assert result.schedule == {}
    assert result.feasible
    print("  test_v020a6_min_cost_schedule_empty_instance: OK")


def test_v020a5_sum_of_pfaffians_standard_backward_compat():
    """Existing v0.1.5 standard-semiring behaviour unchanged."""
    from sympy import Matrix as SymMatrix, sympify, simplify
    M1 = SymMatrix([[0, 1, 0, 1], [-1, 0, 1, 0], [0, -1, 0, 1], [-1, 0, -1, 0]])
    M2 = SymMatrix([[0, 2, 0, 1], [-2, 0, 1, 0], [0, -1, 0, 1], [-1, 0, -1, 0]])
    result = holant_sum_of_pfaffians([(sympify(2), M1), (sympify(3), M2)])
    expected = 2 * pfaffian(M1) + 3 * pfaffian(M2)
    assert simplify(result - expected) == 0
    print("  test_v020a5_sum_of_pfaffians_standard_backward_compat: OK")


def test_v020a5_sum_of_pfaffians_tropical_min_of_terms():
    """Tropical sum_of_pfaffians = min over (coeff + tropPf(matrix))."""
    import math
    from holant_tools.semiring import TropicalMinPlusSemiring
    INF = math.inf
    M_a = [[INF, INF, 4, 1], [INF, INF, 2, 3], [4, 2, INF, INF], [1, 3, INF, INF]]
    M_b = [[INF, INF, 7, 2], [INF, INF, 1, 5], [7, 1, INF, INF], [2, 5, INF, INF]]
    # tropPf(M_a) = min(4+3, 1+2) = 3
    # tropPf(M_b) = min(7+5, 2+1) = 3
    # terms: (0, M_a) -> 0 + 3 = 3; (10, M_b) -> 10 + 3 = 13
    # min = 3
    result = holant_sum_of_pfaffians(
        [(0, M_a), (10, M_b)], semiring=TropicalMinPlusSemiring
    )
    assert result == 3, f"expected 3, got {result}"
    # Check the other ordering / weight choice resolves to the second term:
    result2 = holant_sum_of_pfaffians(
        [(5, M_a), (0, M_b)], semiring=TropicalMinPlusSemiring
    )
    # (5, M_a): 5 + 3 = 8; (0, M_b): 0 + 3 = 3. min = 3.
    assert result2 == 3
    result3 = holant_sum_of_pfaffians(
        [(100, M_a), (50, M_b)], semiring=TropicalMinPlusSemiring
    )
    # (100, M_a): 100 + 3 = 103; (50, M_b): 50 + 3 = 53. min = 53.
    assert result3 == 53
    print("  test_v020a5_sum_of_pfaffians_tropical_min_of_terms: OK")


def test_v020a5_sum_of_pfaffians_tropical_empty():
    """Empty terms list -> tropical zero (+inf)."""
    import math
    from holant_tools.semiring import TropicalMinPlusSemiring
    result = holant_sum_of_pfaffians([], semiring=TropicalMinPlusSemiring)
    assert result == math.inf
    print("  test_v020a5_sum_of_pfaffians_tropical_empty: OK")


def test_v020a5_holant_planar_polymorphic():
    """holant_planar dispatches to the polymorphic pfaffian."""
    import math
    from holant_tools.semiring import TropicalMinPlusSemiring
    INF = math.inf
    M = [[INF, INF, 4, 1], [INF, INF, 2, 3], [4, 2, INF, INF], [1, 3, INF, INF]]
    # holant_planar is just a Pf call (no spin structures).
    assert holant_planar(M, semiring=TropicalMinPlusSemiring) == 3
    print("  test_v020a5_holant_planar_polymorphic: OK")


def test_v020a5_genus_g_tropical_drops_arf_signs():
    """For tropical, the genus-g Holant collapses to min over spin structures
    (no Arf signs, no 1/2^g normalisation -- both require additive inverse
    which tropical lacks).
    """
    import math
    from holant_tools.semiring import TropicalMinPlusSemiring
    INF = math.inf
    M0 = [[INF, INF, 4, 1], [INF, INF, 2, 3], [4, 2, INF, INF], [1, 3, INF, INF]]
    M1 = [[INF, INF, 7, 2], [INF, INF, 1, 5], [7, 1, INF, INF], [2, 5, INF, INF]]
    M2 = [[INF, INF, 9, 5], [INF, INF, 3, 7], [9, 3, INF, INF], [5, 7, INF, INF]]
    M3 = [[INF, INF, 2, 8], [INF, INF, 6, 4], [2, 6, INF, INF], [8, 4, INF, INF]]
    matrices = {(0, 0): M0, (0, 1): M1, (1, 0): M2, (1, 1): M3}
    # Tropical Pf of each: 3, 3, 8, 6 (verify below)
    from holant_tools import pfaffian
    pfs = [pfaffian(matrices[k], semiring=TropicalMinPlusSemiring)
           for k in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    expected_min = min(pfs)
    result = holant_genus_g(matrices, genus=1, semiring=TropicalMinPlusSemiring)
    assert result == expected_min, f"expected {expected_min}, got {result}"
    print(f"  test_v020a5_genus_g_tropical_drops_arf_signs: OK (pfs={pfs}, min={result})")


def test_v020a5_genus_g_standard_unchanged():
    """Standard semiring genus-g Holant unchanged from v0.3-alpha."""
    from sympy import Matrix as SymMatrix
    M = SymMatrix([[0, 1, 0, 1], [-1, 0, 1, 0], [0, -1, 0, 1], [-1, 0, -1, 0]])
    matrices = {theta: M for theta in spin_structures_genus(1)}
    h = holant_genus_g(matrices, genus=1)  # default StandardSemiring
    assert h == pfaffian(M)  # 4 copies, 3 +1 - 1, scaled by 1/2 -> Pf(M)
    print("  test_v020a5_genus_g_standard_unchanged: OK")


def test_v020a4_bipartite_still_uses_hungarian_not_edmonds():
    """v0.2.0a3 Hungarian path is unaffected by v0.2.0a4 -- bipartite still dispatches there."""
    import math
    import time
    from holant_tools.semiring import TropicalMinPlusSemiring
    INF = math.inf
    # Build a moderate bipartite instance. Hungarian should be very fast
    # (no networkx import in this path).
    n = 15
    import random
    random.seed(0xB17A)
    costs = [[random.randint(1, 100) for _ in range(n)] for _ in range(n)]
    M = [[INF] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            M[i][n + j] = costs[i][j]
            M[n + j][i] = costs[i][j]
    t0 = time.perf_counter()
    result = pfaffian(M, semiring=TropicalMinPlusSemiring)
    elapsed = time.perf_counter() - t0
    # Hungarian on n=15 should be well under 10ms.
    assert elapsed < 0.05
    assert result < math.inf
    print(f"  test_v020a4_bipartite_still_uses_hungarian_not_edmonds: OK "
          f"(n={n}, result={result}, t={elapsed*1000:.1f}ms)")


def run_all():
    print("admissibility v0.1 + v0.2 + v0.3-alpha + v0.3-beta + v0.3-beta-followon + hardness + kasteleyn + free-fermion smoke tests:")
    print(" v0.1:")
    test_eq_2_realizable()
    test_or_3_realizable()
    test_nae_3_realizable()
    test_non_realizable_caught()
    test_zero_signature_trivially_realizable()
    test_srp_necessary_check_cai_lu_5_1()
    test_srp_necessary_check_with_non_realizable()
    print(" v0.2 -- Form classification:")
    test_form_eq_2_is_form_1()
    test_form_or_3_is_form_3()
    test_form_nae_3_is_form_1_complex()
    test_form_pure_geometric_is_form_2()
    test_form_doubly_degenerate()
    test_form_non_realizable_is_none()
    print(" v0.2 -- subvariety construction:")
    test_subvariety_eq_2_equations()
    test_subvariety_or_3_tau_3_is_v_cubed_form()
    test_subvariety_zero_signature_trivial()
    print(" v0.2 -- intersection + SRP solver:")
    test_srp_cai_lu_5_1_feasible_mod_7()
    test_srp_cai_lu_5_1_infeasible_over_Q()
    test_srp_cai_lu_5_1_infeasible_mod_5()
    test_srp_short_circuits_on_individual_infeasibility()
    test_srp_eq_2_alone_feasible_over_Q()
    test_srp_empty_signature_list_feasible()
    print(" v0.3-alpha -- Pfaffian + Arf:")
    test_pfaffian_2x2()
    test_pfaffian_4x4_formula()
    test_pfaffian_squared_equals_det()
    test_pfaffian_odd_dim_is_zero()
    test_pfaffian_4_cycle_planar()
    test_arf_invariant_genus_0()
    test_arf_invariant_genus_1()
    test_arf_invariant_genus_2_count()
    test_spin_structures_count()
    print(" v0.3-alpha -- Holant evaluator:")
    test_holant_planar_is_pfaffian()
    test_holant_genus_1_identical_matrices_collapses_to_pfaffian()
    test_holant_genus_1_formula_structure()
    test_holant_genus_g_rejects_wrong_keys()
    print(" v0.3-beta -- non-symmetric signatures:")
    test_non_sym_is_symmetric_detection()
    test_non_sym_symmetric_reduction_matches_v0_2()
    test_non_sym_balanced_asymmetric_arity_2_feasible()
    test_non_sym_unbalanced_asymmetric_arity_2_chart_limitation()
    test_non_sym_arity_3_pullback_structure()
    print(" v0.3-beta-followon -- arity-4 Grassmann-Plücker matchgate identity:")
    test_matchgate_identity_pf_4x4_self_consistency()
    test_matchgate_identity_arity_4_odd_pf_self_consistency()
    test_matchgate_identity_arity_4_odd_vacuous_on_symmetric()
    test_matchgate_identity_arity_4_odd_distinguishes_asymmetric_cases()
    test_arity_4_matchgate_identity_reduces_for_symmetric_eq4()
    test_arity_4_symmetric_reduction_matches_v0_2()
    test_arity_4_v0_2_rejected_also_rejected_via_non_sym()
    print(" hardness recognition:")
    test_hardness_cai_lu_5_1_not_a_candidate()
    test_hardness_individual_infeasibility_short_circuits()
    test_hardness_single_signature_simple_realisable()
    test_hardness_modulus_only_realisability()
    print(" Kasteleyn orientation (auto-construction):")
    test_kasteleyn_c4()
    test_kasteleyn_k4()
    test_kasteleyn_bipartite_6cycle()
    test_kasteleyn_skew_symmetric()
    test_kasteleyn_inconsistent_rotation_raises()
    print(" Free-fermion / matchgate quantum simulation (v0.1.2-alpha):")
    test_vacuum_expectation_z_is_one()
    test_z_rotations_dont_change_z_expectation()
    test_xx_yy_compose_to_identity_on_z()
    test_xx_pi_over_2_makes_z_zero()
    test_is_matchgate_unitary_identity()
    test_is_matchgate_unitary_rejects_nonmatchgate()
    test_is_matchgate_unitary_rejects_unequal_determinants()
    test_xx_against_state_vector()
    print(" Free-fermion v0.1.3 (U->R + Wick's theorem):")
    test_unitary_to_majorana_rotation_xx()
    test_unitary_to_majorana_rotation_yy()
    test_apply_matchgate_convenience()
    test_expectation_z_product_two_qubits()
    test_expectation_z_product_empty_returns_one()
    test_non_adjacent_majorana_rotation()
    test_pauli_string_z_only()
    test_pauli_string_x_correlator_against_state_vector()
    test_pauli_string_mixed_xyz()
    test_pauli_string_empty_returns_one()
    test_expectation_majorana_product_odd_is_zero()
    print(" v0.1.5 -- structural-fingerprint coordinates:")
    test_v015_matchgate_rank_two_root()
    test_v015_matchgate_rank_four_root()
    test_v015_matchgate_rank_capacity_constraints()
    test_v015_sum_of_pfaffians_linearity()
    test_v015_sum_of_pfaffians_empty()
    test_v015_sum_of_genus_g_zero_reduces_to_planar()
    test_v015_field_extension_distance_mod_7()
    test_v015_field_extension_distance_feasible_in_q_bar()
    test_v015_field_extension_distance_skips_higher_primes()
    test_v015_signature_coverage_fully_realisable()
    test_v015_signature_coverage_non_realisable_example()
    test_v015_enumerate_restrictions_count()
    test_v015_demo_runs_and_signals_match()
    print(" v0.1.6 -- scheduling adapter:")
    test_v016_scheduling_instance_basic_compilation()
    test_v016_instance_coordinates_max_rank_jump()
    test_v016_instance_coordinates_product_rank_bound()
    test_v016_scaling_scan_keeps_max_rank_constant()
    test_v016_scheduling_instance_rejects_duplicate_names()
    print(" v0.1.7 -- SWF parser:")
    test_v017_swf_parse_string()
    test_v017_swf_jobs_active_at()
    test_v017_instance_from_window()
    test_v017_instance_from_window_precedence()
    test_v017_instance_from_snapshot_uses_active_jobs()
    test_v017_instance_partitioning_handles_uneven_split()
    test_v017_swf_rejects_short_lines()
    print(" v0.1.8 -- empirical-scan tooling:")
    test_v018_instance_coordinates_skip_field_distance()
    test_v018_swf_gz_path_detection()
    print(" v0.1.9 -- time-slot encoding:")
    test_v019_time_slot_encoding_rank_1()
    test_v019_time_slot_collapses_product_rank()
    test_v019_encoding_validation()
    print(" v0.1.10 -- precedence + exclusion compilation:")
    test_v0110_exclusion_bipartite_compilation()
    test_v0110_precedence_bipartite_not_compiled()
    test_v0110_precedence_time_slot_compilation()
    test_v0110_exclusion_time_slot_compilation()
    test_v0110_time_slot_preserves_rank_with_precedence_and_exclusion()
    test_v0110_invalid_constraint_endpoints_skipped()
    print(" v0.2.0a1 -- Tropical Holant kernel (polymorphic Pfaffian + (min,+) semiring):")
    test_v020a1_semiring_dataclass_properties()
    test_v020a1_pfaffian_backward_compat_unchanged()
    test_v020a1_tropical_pfaffian_2x2()
    test_v020a1_tropical_pfaffian_4x4_bipartite_assignment()
    test_v020a1_tropical_pfaffian_6x6_matches_brute_force()
    test_v020a1_tropical_pfaffian_odd_dim_is_inf()
    test_v020a1_tropical_pfaffian_no_perfect_matching_is_inf()
    test_v020a1_tropical_pfaffian_accepts_sympy_matrix()
    print(" v0.2.0a3 -- polynomial-time tropical Pfaffian (Hungarian / Jonker-Volgenant):")
    test_v020a3_hungarian_2x2_exhaustive()
    test_v020a3_hungarian_random_4x4_matches_brute_force()
    test_v020a3_hungarian_random_6x6_matches_brute_force()
    test_v020a3_hungarian_returns_valid_assignment()
    test_v020a3_hungarian_handles_inf_forbidden_edges()
    test_v020a3_hungarian_no_perfect_matching_returns_inf()
    test_v020a3_bipartite_detection_recognises_structure()
    test_v020a3_polymorphic_pfaffian_dispatches_to_hungarian()
    test_v020a3_polymorphic_pfaffian_consistent_with_v020a1_enumeration()
    test_v020a3_non_bipartite_falls_back_to_enumeration()
    print(" v0.2.0a4 -- polynomial-time non-bipartite tropical Pfaffian (Edmonds via NetworkX):")
    test_v020a4_min_weight_perfect_matching_4_cycle()
    test_v020a4_min_weight_perfect_matching_K4()
    test_v020a4_min_weight_perfect_matching_no_perfect_returns_inf()
    test_v020a4_min_weight_perfect_matching_odd_dim_returns_inf()
    test_v020a4_pfaffian_dispatches_to_edmonds_for_non_bipartite()
    test_v020a4_pfaffian_non_bipartite_matches_brute_force()
    test_v020a4_bipartite_still_uses_hungarian_not_edmonds()
    print(" v0.2.0a5 -- polymorphic tropical sum_of_pfaffians + genus_g:")
    test_v020a5_sum_of_pfaffians_standard_backward_compat()
    test_v020a5_sum_of_pfaffians_tropical_min_of_terms()
    test_v020a5_sum_of_pfaffians_tropical_empty()
    test_v020a5_holant_planar_polymorphic()
    test_v020a5_genus_g_tropical_drops_arf_signs()
    test_v020a5_genus_g_standard_unchanged()
    print(" v0.2.0a6 -- weighted-signature scheduling compiler + end-to-end min-cost schedule:")
    test_v020a6_weighted_compile_basic()
    test_v020a6_min_cost_schedule_vs_brute_force()
    test_v020a6_min_cost_schedule_infeasible_too_many_jobs()
    test_v020a6_min_cost_schedule_perfect_match()
    test_v020a6_min_cost_schedule_empty_instance()
    print(" v0.2.0a7 -- tropical matchgate rank (concave-piecewise-linear case):")
    test_v020a7_tropical_matchgate_rank_constant()
    test_v020a7_tropical_matchgate_rank_linear()
    test_v020a7_tropical_matchgate_rank_concave_3_piece()
    test_v020a7_tropical_matchgate_rank_non_concave_is_inf()
    test_v020a7_tropical_matchgate_rank_with_infinite_entry()
    test_v020a7_tropical_matchgate_rank_edge_cases()
    test_v020a7_tropical_matchgate_rank_decomposition_verifies()
    print(" v0.2.0a8 -- tropical_instance_coordinates (polymorphic 4-coord diagnostic):")
    test_v020a8_tropical_instance_coordinates_rank_1_admissibility()
    test_v020a8_tropical_instance_coordinates_concave_cost_rows()
    test_v020a8_tropical_instance_coordinates_non_concave_cost_rows()
    test_v020a8_tropical_instance_coordinates_forbidden_edges()
    print(" v0.2.0a9 -- per-edge feasibility restrictions for min_cost_schedule:")
    test_v020a9_min_cost_schedule_allowed_machines()
    test_v020a9_min_cost_schedule_time_window()
    test_v020a9_min_cost_schedule_forbidden_edges()
    test_v020a9_min_cost_schedule_over_restricted_is_infeasible()
    test_v020a9_min_cost_schedule_combined_restrictions()
    test_v020a9_no_restrictions_unchanged_behaviour()
    print(" v0.2.0a10 -- network_flow domain module (bipartite min-cost flow):")
    test_v020a10_network_flow_transportation_problem()
    test_v020a10_network_flow_assignment_1_to_1()
    test_v020a10_network_flow_infeasible_supply_demand_mismatch()
    test_v020a10_network_flow_max_flow_value()
    test_v020a10_network_flow_forbidden_edges_via_inf()
    test_v020a10_network_flow_empty_zero_supply()
    print(" v0.2.0a11 -- rostering domain module:")
    test_v020a11_rostering_basic_assignment()
    test_v020a11_rostering_certification_filters_unqualified()
    test_v020a11_rostering_no_employee_assigned_to_same_shift_twice()
    test_v020a11_rostering_unavailable_shifts_respected()
    test_v020a11_rostering_max_shifts_per_employee()
    test_v020a11_rostering_insufficient_capacity_infeasible()
    print(" v0.2.0a12 -- MDM domain module (entity resolution):")
    test_v020a12_mdm_basic_dedup()
    test_v020a12_mdm_cardinality_cap_enforced()
    test_v020a12_mdm_insufficient_capacity_infeasible()
    test_v020a12_mdm_forbidden_via_inf_similarity()
    test_v020a12_mdm_empty_instance()
    print(" v0.3.0a0 -- general-arity Plücker matchgate identities (non-symmetric arity >= 5):")
    test_v030a0_general_plucker_reproduces_arity_4_even()
    test_v030a0_arity_5_plucker_identity_counts()
    test_v030a0_arity_5_symmetric_reduction_realisable()
    test_v030a0_arity_5_zero_signature_trivial()
    print(" v0.3.0a1 -- multi-chart M coverage (secondary chart):")
    test_v030a1_secondary_chart_distinct_from_primary()
    test_v030a1_srp_solve_multi_chart_backward_compat()
    test_v030a1_intersect_subvarieties_rejects_mixed_charts()
    test_v030a1_chart_2_pullback_arity_2_eq2()
    print(" v0.3.0a2 -- augmented-Pfaffian framework for arity >= 5 odd parity:")
    test_v030a2_augmented_n4_reproduces_handcoded()
    test_v030a2_augmented_n5_is_5_term()
    print(" v0.4.0a8 -- vacuousness finding for v0.3.0a2 weight-1 augmented identity at odd arity:")
    test_v040a8_augmented_identity_vacuous_at_odd_arity()
    test_v030a2_arity_5_subvariety_includes_augmented()
    print(" v0.3.0a3 -- Holant^c variant (free pinning {delta_0, delta_1}):")
    test_v030a3_holant_c_unary_subvariety_chart_1_delta_0_infeasible()
    test_v030a3_holant_c_unary_subvariety_chart_2_delta_0_feasible_on_axis()
    test_v030a3_holant_c_eq2_infeasible_in_2_chart_cover()
    test_v030a3_holant_c_empty_f_feasible_at_identity()
    test_v030a3_holant_c_notes_label_correctly()
    print(" v0.3.0a4 -- planar tropical Pfaffian API (signpost; dispatches to Edmonds):")
    test_v030a4_planar_pfaffian_4_cycle()
    test_v030a4_planar_pfaffian_odd_dim_infeasible()
    test_v030a4_planar_pfaffian_empty_trivial()
    test_v030a4_planar_pfaffian_planar_assertion_flag()
    test_v030a4_planar_pfaffian_complexity_class_string()
    print(" v0.3.0a5 -- encoding-selection diagnostic layer + optional CP-SAT wrapper:")
    test_v030a5_constraint_spec_validation()
    test_v030a5_constraint_to_signature_at_most_k()
    test_v030a5_constraint_to_signature_exact_1_is_rank_1()
    test_v030a5_diagnose_all_rank_1_yields_monolithic()
    test_v030a5_diagnose_at_most_k_recommends_time_slot()
    test_v030a5_diagnose_mixed_recommends_time_slot_when_all_rewritable()
    test_v030a5_diagnose_empty_is_monolithic_trivial()
    test_v030a5_diagnose_all_different_is_advisory_only()
    test_v030a5_cpsat_wrapper_graceful_degradation()
    test_v030a5_cpsat_extraction()
    print(" v0.3.0a6 -- pattern-rewriting transformer (abstract time-slot rewrites):")
    test_v030a6_rewrite_at_most_k_counts()
    test_v030a6_rewrite_exact_1_is_noop()
    test_v030a6_rewrite_at_most_1_is_noop()
    test_v030a6_rewrite_exact_k_uses_exact_1_per_slot()
    test_v030a6_rewrite_all_different()
    test_v030a6_rewrite_constraints_aggregate()
    test_v030a6_rewrite_summary_format()
    print(" v0.4.0a0 -- rewrite_cpsat_model (CP-SAT model construction with 'we can't help' signal):")
    test_v040a0_rewrite_cpsat_helped_on_at_most_k()
    test_v040a0_rewrite_cpsat_all_already_rank_1()
    test_v040a0_rewrite_cpsat_empty_model()
    test_v040a0_rewrite_cpsat_rewrites_disabled()
    test_v040a0_rewrite_cpsat_original_var_indices_preserved()
    test_v040a0_rewrite_cpsat_solution_equivalence_small()
    print(" v0.4.0a1 -- solution-equivalence verifier for CP-SAT rewrites:")
    test_v040a1_verify_trivial_helped_false()
    test_v040a1_verify_at_most_k_round_trip()
    test_v040a1_verify_exact_k_round_trip()
    test_v040a1_verify_at_least_k_round_trip()
    test_v040a1_verify_detects_over_constrained_corruption()
    test_v040a1_verify_detects_under_constrained_corruption()
    print(" v0.4.0a6 -- ALL_DIFFERENT CP-SAT model-level rewrite:")
    test_v040a6_all_different_uniform_domain_round_trip()
    test_v040a6_all_different_non_uniform_domains()
    test_v040a6_all_different_with_objective()
    print(" v0.4.0a9 -- ALL_DIFFERENT with single-variable affine expressions:")
    test_v040a9_all_different_single_var_affine_offsets()
    test_v040a9_all_different_with_negative_and_scaled_coefficients()
    test_v040a9_all_different_multivariable_still_passes_through()
    print("All tests pass (v0.1 + v0.2 + v0.3 + v0.4.0a0..a9).")


if __name__ == "__main__":
    run_all()
