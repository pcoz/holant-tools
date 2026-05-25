"""Tropical Holant: HPC job-to-machine assignment minimising total cost.

Demonstrates the (delta) admissibility-geometry direction shipped in
v0.2.0a1: optimisation via semiring choice. The SAME Holant network that
counts admissible assignments under (+, x) computes the *cheapest* admissible
assignment under (min, +).

The story
---------

Standard scheduling treats objective as primary and constraints as
subordinate: "find argmin over constraint-satisfying assignments." The
admissibility / Holant framing inverts this: the admissible set is primary,
and optimisation is a derived secondary operation -- a semiring choice over
that set. (See `admissibility_inverts_standard_scheduling` memory and
admissibility-geometry's NEXT.md (delta).)

The example
-----------

Five jobs, five machines, with a `cost[job, machine]` matrix that encodes
e.g. walltime estimates weighted by job size, energy cost, or whatever
cost-function the operator cares about. The constraint is "each job runs
on exactly one machine; each machine takes exactly one job" -- the
perfect-matching admissibility on K_{5,5}.

Under the **standard** semiring the matchgate machinery would *count*
admissible assignments (= 5! = 120). Under the **tropical (min, +)**
semiring the SAME machinery returns the cost of the cheapest admissible
assignment. v0.2.0a1 ships the kernel: a polymorphic `pfaffian(M, semiring=...)`.

Honest scope
------------

- v0.2.0a1 computes the tropical Pfaffian by recursive enumeration over
  perfect matchings -- correct, but O((n-1)!!). Fine for n <= 8 or so;
  the polynomial-time tropical-Pfaffian / Hungarian-style algorithm is on
  the v0.2.x roadmap.
- This example does NOT yet compose with `compile_to_holant_time_slot`
  (the v0.1.9 / v0.1.10 scheduling compiler emits 0/1-valued signatures,
  not cost-weighted ones). Composing the two -- weighted compilation,
  then tropical evaluation -- is the v0.2.x deliverable that closes the
  "counting -> optimisation" loop end-to-end on real PWA traces.
"""

import itertools
import math
import sys

from holant_tools import pfaffian
from holant_tools.semiring import StandardSemiring, TropicalMinPlusSemiring


INF = math.inf


def cost_matrix_to_skew_weight_matrix(costs):
    """Encode an n x n bipartite cost matrix as a (2n) x (2n) skew weight matrix.

    Vertex layout: 0..n-1 are jobs, n..2n-1 are machines. The weight matrix
    has cost[i, j] on edges (job_i, machine_j) and tropical-zero (= +inf)
    on same-side edges (no job-job or machine-machine matching is allowed).
    The matrix is symmetric in absolute value; signs are irrelevant under
    the tropical semiring (it has no additive inverse, so signs collapse).
    """
    n = len(costs)
    M = [[INF] * (2 * n) for _ in range(2 * n)]
    for j in range(n):
        for m in range(n):
            M[j][n + m] = costs[j][m]
            M[n + m][j] = costs[j][m]
    return M


def assignment_from_brute_force(costs):
    """Reference: enumerate all n! assignments and return the cheapest."""
    n = len(costs)
    best_cost = INF
    best_perm = None
    for perm in itertools.permutations(range(n)):
        c = sum(costs[j][perm[j]] for j in range(n))
        if c < best_cost:
            best_cost = c
            best_perm = perm
    return best_cost, best_perm


def main():
    # Five jobs (J0..J4), five machines (M0..M4).
    # cost[j][m] = some cost (e.g., job-j walltime on machine-m, weighted by
    # priority / energy). Constructed so the optimum is non-obvious.
    costs = [
        # M0  M1  M2  M3  M4
        [12,  4,  8, 15,  9],   # J0
        [ 7, 11, 13,  6, 10],   # J1
        [14, 16,  5,  8, 12],   # J2
        [ 3,  9,  7, 14,  6],   # J3
        [10,  8, 11,  5,  4],   # J4
    ]
    job_names = ["J0", "J1", "J2", "J3", "J4"]
    machine_names = ["M0", "M1", "M2", "M3", "M4"]

    print("Tropical Holant -- HPC job-to-machine assignment, n = 5")
    print("=" * 60)
    print()
    print("Cost matrix cost[job][machine]:")
    header = "       " + "  ".join(f"{m:>4}" for m in machine_names)
    print(header)
    for j, row in enumerate(costs):
        print(f"  {job_names[j]}:  " + "  ".join(f"{c:>4}" for c in row))
    print()

    # Encode as a 10x10 skew weight matrix.
    M = cost_matrix_to_skew_weight_matrix(costs)

    # 1. Tropical Pfaffian: min cost over perfect matchings.
    min_cost = pfaffian(M, semiring=TropicalMinPlusSemiring)

    # 2. Brute-force reference (5! = 120 permutations).
    brute_cost, brute_perm = assignment_from_brute_force(costs)

    print(f"Tropical Pfaffian (min cost over admissible assignments): {min_cost}")
    print(f"Brute-force min cost (reference):                          {brute_cost}")
    print()

    if min_cost != brute_cost:
        print("MISMATCH -- the tropical kernel and brute force disagree.")
        return 1

    print(f"Optimal assignment (from brute force):")
    for j, m in enumerate(brute_perm):
        print(f"  {job_names[j]} -> {machine_names[m]}  (cost = {costs[j][m]})")
    print(f"  total = {brute_cost}")
    print()

    # 3. Calibration: counting admissibility (standard semiring) sees the
    #    same network but counts matchings rather than minimising. For a
    #    fully-connected bipartite K_{n,n} with weights, the standard
    #    Pfaffian sees signed Pfaffian on the Kasteleyn-oriented matrix --
    #    not directly the count = n!. The point of comparing here is the
    #    METHODOLOGICAL one: identical network, different semiring,
    #    different question answered.
    print("Note: a structurally identical Holant network under the STANDARD")
    print("(+, x) semiring would compute counting / partition-function-style")
    print("quantities over the same admissible set. The shift to tropical")
    print("(min, +) is a SEMIRING CHOICE -- the admissible set is unchanged.")
    print("This is the methodological inversion: 'admissible set primary,")
    print("objective secondary'. The optimisation is derived from the same")
    print("structural object that did the counting.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
