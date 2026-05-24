"""Algorithm portfolio routing: try matchgate route first, fall back to brute force.

This is the canonical "kernel of a routing layer" use case. A solver portfolio
that asks `holant-tools` whether the matchgate / holographic-algorithm route
is available; if yes, takes it (polynomial-time exact); if no, falls back to
a general-purpose method.

The matchgate-realisability check is polynomial-time per Cai-Lu 2011 Theorem
4.1, so the cost of *asking* is essentially nothing. The benefit when the
check returns "yes" is polynomial-time exact computation.

This script demonstrates the routing pattern with a toy fallback (a literal
brute-force enumerator over a bounded domain). In production, the fallback
would be a real solver (Z3, sharpSAT, ApproxMC, etc.).

Run as:
    python examples/05-portfolio-routing/portfolio_router.py
"""

from typing import List, Tuple

from holant_tools import from_symmetric, srp_solve


def matchgate_route(signatures, modulus=None):
    """Try the matchgate / holographic-algorithm route.

    Returns (success, witness_basis) where:
      - success: bool, True iff a witness basis was found.
      - witness_basis: the (u, v) basis if success, else None.

    On success, downstream code can construct the Pfaffian-of-Kasteleyn-matrix
    computation using the witness basis (not done here; see
    examples/03-perfect-matchings/ for the Pfaffian evaluation step).
    """
    result = srp_solve(signatures, modulus=modulus)
    if result.feasible:
        return True, result.witness
    return False, None


def brute_force_fallback(signatures):
    """Toy fallback: would invoke a real solver in production.

    In production this would be Z3 / sharpSAT / ApproxMC / a custom DP /
    network analysis / etc., depending on the problem class.

    For this demo we just return a placeholder string.
    """
    return "(general solver would run here; e.g., Z3, sharpSAT, ...)"


def route_and_solve(signatures, label="<unnamed problem>", modulus=None):
    """The routing function.

    Asks `holant-tools` first. If matchgate route is available, returns
    a polynomial-time exact-computation path. Otherwise falls back to a
    general solver.
    """
    print(f"--- Routing for: {label} ---")
    print(f"  Trying matchgate / holographic-algorithm route (modulus={modulus})...")
    ok, witness = matchgate_route(signatures, modulus=modulus)
    if ok:
        print(f"  SUCCESS: matchgate route applies. Witness basis: {witness}.")
        print(f"  -> Construct the matchgrid in this basis and compute Pf(M).")
        print(f"  -> Polynomial-time exact answer.")
        return ("matchgate", witness)
    print(f"  Matchgate route unavailable. Falling back to general solver.")
    fallback_result = brute_force_fallback(signatures)
    print(f"  Fallback: {fallback_result}")
    return ("fallback", None)


def main():
    print("=" * 60)
    print("Algorithm portfolio routing demo")
    print("=" * 60)
    print()
    print("Pattern: ask holant-tools whether matchgate route is available.")
    print("If yes, take the polynomial-time exact path. If no, fall back.")
    print()

    # Case 1: Cai-Lu sec 5.1 (the canonical matchgate-realisable example).
    sigs_cai_lu = [
        from_symmetric([1, 0, 1], name="EQ_2"),
        from_symmetric([0, 1, 1, 1], name="OR_3", kind="generator"),
    ]
    decision, witness = route_and_solve(
        sigs_cai_lu, label="#_7 Pl-Rtw-Mon-3CNF (Cai-Lu sec 5.1)", modulus=7
    )
    print()

    # Case 2: simple matchgate-realisable family over Q-bar.
    sigs_simple = [
        from_symmetric([1, 0, 1], name="EQ_2"),
        from_symmetric([1, 0, 0, 1], name="EQ_3", kind="generator"),
    ]
    decision, witness = route_and_solve(sigs_simple, label="EQ_2 + EQ_3 (over Q-bar)")
    print()

    # Case 3: a constructed non-realisable example (Theorem 2.5 failure).
    # The signature [1,1,1,0,1,0,1] of arity 6 has no recurrence; the family
    # short-circuits to infeasible.
    sigs_bad = [
        from_symmetric([1, 0, 1], name="EQ_2"),
        from_symmetric([1, 1, 1, 0, 1, 0, 1], name="non-realizable"),
    ]
    decision, witness = route_and_solve(sigs_bad, label="EQ_2 + non-realizable")
    print()

    print("=" * 60)
    print("Summary")
    print("=" * 60)
    print("The matchgate-route check is polynomial-time and cheap.")
    print("In a real portfolio, this routing decision happens upfront;")
    print("the heavy general-purpose solver only runs when needed.")


if __name__ == "__main__":
    main()
