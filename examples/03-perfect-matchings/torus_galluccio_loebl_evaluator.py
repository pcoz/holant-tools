"""Galluccio-Loebl Holant evaluator demonstrated on a genus-1 torus.

For a graph G embedded on Sigma_g, the Galluccio-Loebl theorem gives

    PerfMatch(G) = (1/2^g) * sum_{theta in Spin(Sigma_g)} Arf(theta) * Pf(M_theta)

where M_theta is the Kasteleyn-oriented matrix indexed by spin structure
theta, and Arf(theta) in {-1, +1} is the Arf invariant.

For genus 1 (the torus), there are 4 spin structures with Arf invariants:
    (0, 0): +1   (0, 1): +1   (1, 0): +1   (1, 1): -1
(three even, one odd; the convention is documented in holant_tools.holant).

This demo:
  1. Shows the evaluator on the genus-0 case (a single Pfaffian, FKT).
  2. Shows the evaluator on the genus-1 case with all 4 matrices IDENTICAL —
     the formula collapses to (1/2)(Pf + Pf + Pf - Pf) = Pf, demonstrating
     internal consistency.
  3. Shows a genus-1 evaluation where the matrices differ structurally.

NOTE on scope. v0.1 ships the evaluator. Automatic construction of the 4
Kasteleyn-oriented matrices from a torus-embedded graph specification is
v0.2 work. For the demo below we hand-build the matrices.

Run as:
    python examples/03-perfect-matchings/torus_galluccio_loebl_evaluator.py
"""

from sympy import Matrix, sympify

from holant_tools import holant_planar, holant_genus_g, pfaffian, spin_structures_genus


# A 4-cycle Kasteleyn matrix (as in planar_4cycle_pfaffian.py).
M_baseline = Matrix([
    [0,  1,  0,  1],
    [-1, 0,  1,  0],
    [0, -1,  0,  1],
    [-1, 0, -1,  0],
])


def part_1_planar():
    """Genus 0: the evaluator equals a single Pfaffian (FKT)."""
    print("=" * 60)
    print("Part 1: genus 0 (planar). Holant evaluator == single Pfaffian.")
    print("=" * 60)
    pf = pfaffian(M_baseline)
    h0 = holant_planar(M_baseline)
    h_genus0 = holant_genus_g({(): M_baseline}, genus=0)
    print(f"  Pf(M)               = {pf}")
    print(f"  holant_planar(M)    = {h0}")
    print(f"  holant_genus_g(..)  = {h_genus0}")
    assert pf == h0 == h_genus0 == 2
    print(f"  All three equal {pf}. FKT consistency verified.\n")


def part_2_torus_all_identical():
    """Genus 1 with all four matrices identical.

    The formula reads (1/2) * (+Pf - Pf + Pf + Pf) where the signs are
    {+, +, +, -} for the spin structures {(0,0), (0,1), (1,0), (1,1)}.
    (Recall: Arf=0 -> sign +1; Arf=1 -> sign -1; for genus 1, only (1,1)
    has Arf 1.)

    With all four matrices = M, the signed sum is:
        (1/2) * (Pf(M) + Pf(M) + Pf(M) - Pf(M)) = (1/2) * 2*Pf(M) = Pf(M).
    """
    print("=" * 60)
    print("Part 2: genus 1 with all four spin-structure matrices identical.")
    print("=" * 60)
    matrices = {theta: M_baseline for theta in spin_structures_genus(1)}
    h_torus = holant_genus_g(matrices, genus=1)
    pf = pfaffian(M_baseline)
    print(f"  4 identical matrices, genus=1")
    print(f"  Galluccio-Loebl sum: (1/2)*(Pf + Pf + Pf - Pf) = Pf")
    print(f"  Pf(M)               = {pf}")
    print(f"  holant_genus_g(..)  = {h_torus}")
    assert h_torus == pf == 2
    print("  Evaluator consistency on identical matrices verified.\n")


def part_3_torus_with_distinct_matrices():
    """Genus 1 with structurally distinct matrices per spin structure.

    Take M_(1,1) (the Arf-odd spin structure) to be a perturbation of the
    baseline; the others stay at baseline. The Galluccio-Loebl sum becomes:

        (1/2) * (Pf(M_baseline) + Pf(M_baseline) + Pf(M_baseline) - Pf(M_(1,1)))
      = (3/2) * Pf(M_baseline) - (1/2) * Pf(M_(1,1)).

    This is the algebraic structure that a real torus-embedded graph would
    produce; the four Pfaffian values would come from four different
    Kasteleyn orientations (differing on edges that cross the two homology
    cycles of the torus). The signed sum recovers the integer
    perfect-matching count.
    """
    print("=" * 60)
    print("Part 3: genus 1 with one matrix structurally different.")
    print("=" * 60)
    # Perturb the (1,1) spin structure's matrix by flipping the sign of one
    # off-diagonal entry. This simulates the kind of difference real
    # Kasteleyn orientations produce: edges crossing the torus's homology
    # cycles change sign between spin structures.
    M_alt = Matrix(M_baseline)
    M_alt[0, 1] = -1
    M_alt[1, 0] = 1

    matrices = {
        (0, 0): M_baseline,
        (0, 1): M_baseline,
        (1, 0): M_baseline,
        (1, 1): M_alt,
    }
    pf_base = pfaffian(M_baseline)
    pf_alt = pfaffian(M_alt)
    h_torus = holant_genus_g(matrices, genus=1)
    expected = sympify(3) / 2 * pf_base - sympify(1) / 2 * pf_alt
    print(f"  Pf(M_baseline)      = {pf_base}")
    print(f"  Pf(M_alt)           = {pf_alt}")
    print(f"  (3/2)*Pf_base - (1/2)*Pf_alt = {expected}")
    print(f"  holant_genus_g(..)  = {h_torus}")
    assert h_torus == expected
    print("  Galluccio-Loebl signed-sum structure verified.\n")


def main():
    part_1_planar()
    part_2_torus_all_identical()
    part_3_torus_with_distinct_matrices()
    print("All three parts pass. Genus-g Holant evaluator working.")


if __name__ == "__main__":
    main()
