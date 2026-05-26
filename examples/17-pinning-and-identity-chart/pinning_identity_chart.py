"""Demonstrate the v0.4.0a7 identity chart resolving Holant^c with pinning.

Holant^c is the Holant problem augmented with free pinning unaries
(delta_0 = (1, 0) and delta_1 = (0, 1)). v0.3.0a3 found that the
2-chart cover (primary + secondary) is provably infeasible for any F:
delta_0 fails primary, delta_1 fails secondary.

v0.4.0a7 added the identity chart as the third "chart" of M (a single
point at beta = Id). For F = {EQ_2}, Holant^c becomes feasible at
identity because both delta_0 and EQ_2 are identity-realisable on the
even branch, and delta_1 is identity-realisable on the odd branch --
the per-signature parity branches can differ at identity since there
are no shared basis parameters to constrain.
"""

from holant_tools import (
    from_symmetric,
    srp_solve_holant_c,
    srp_solve_holant_c_multi_chart,
)


def report(F, F_name):
    print(f"\nF = {F_name}")
    r_p = srp_solve_holant_c(F, modulus=7, chart="primary")
    r_s = srp_solve_holant_c(F, modulus=7, chart="secondary")
    r_i = srp_solve_holant_c(F, modulus=7, chart="identity")
    print(f"  primary  : feasible = {r_p.feasible}")
    print(f"  secondary: feasible = {r_s.feasible}")
    print(f"  identity : feasible = {r_i.feasible}")
    mc = srp_solve_holant_c_multi_chart(F, modulus=7)
    if mc.feasible:
        # The notes start with "chart=<name>" indicating which chart succeeded.
        if mc.notes.startswith("chart=primary"):
            print(f"  multi-chart: feasible via primary")
        elif mc.notes.startswith("chart=secondary"):
            print(f"  multi-chart: feasible via secondary")
        elif mc.notes.startswith("chart=identity"):
            print(f"  multi-chart: feasible via identity (primary + secondary failed)")
        else:
            print(f"  multi-chart: feasible (notes={mc.notes[:80]})")
    else:
        print(f"  multi-chart: infeasible on all three charts")


def main():
    F = [from_symmetric([1, 0, 1], name="EQ_2")]
    report(F, "{EQ_2 = (1, 0, 1)}")

    F = [from_symmetric([0, 0, 1], name="AND_2")]
    report(F, "{AND_2 = (0, 0, 1)}")

    F = [from_symmetric([0, 1, 1, 1], name="OR_3", kind="generator")]
    report(F, "{OR_3 = (0, 1, 1, 1)} (NOT identity-realisable)")

    F = []
    report(F, "empty (just delta_0, delta_1)")


if __name__ == "__main__":
    main()
