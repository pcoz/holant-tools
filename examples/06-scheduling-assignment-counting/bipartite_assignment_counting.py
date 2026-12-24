"""Bipartite worker-task assignment counting via FKT Pfaffian.

Concrete demonstration of holant-tools' applicability to a class of scheduling
problems: count the number of valid worker-task assignments when each worker
is assigned exactly one task and each task is assigned exactly one worker
(a perfect matching of the worker-task compatibility graph).

For a planar bipartite compatibility graph, the FKT theorem reduces this
count to a Pfaffian: polynomial-time exact counting of all valid schedules.

This example:
  1. Defines a small worker-task compatibility graph (3 workers, 3 tasks,
     planar bipartite).
  2. Builds the Kasteleyn-oriented antisymmetric matrix.
  3. Computes the Pfaffian via holant_planar.
  4. Verifies by brute-force enumeration of all 6 permutations.
  5. Demonstrates the "four-question test" that decides whether a given
     scheduling problem fits the matchgate-tractable corner.

Run as:
    python examples/06-scheduling-assignment-counting/bipartite_assignment_counting.py
"""

from itertools import permutations
from sympy import Matrix

from holant_tools import holant_planar, kasteleyn_orient


# ---------------------------------------------------------------------------
# Problem setup: a small worker-task compatibility graph
# ---------------------------------------------------------------------------

# Workers W1, W2, W3 and tasks T1, T2, T3.
# Compatibility (worker can do task):
#   W1 can do {T1, T2}
#   W2 can do {T2, T3}
#   W3 can do {T1, T3}
#
# This bipartite graph has 6 vertices and 6 edges. It is planar (the smallest
# non-planar bipartite graph is K_{3,3} with 9 edges).
#
# Question: how many distinct valid assignments?

WORKERS = ["W1", "W2", "W3"]
TASKS = ["T1", "T2", "T3"]

# Compatibility as a set of allowed (worker, task) pairs.
COMPATIBILITY = {
    ("W1", "T1"), ("W1", "T2"),
    ("W2", "T2"), ("W2", "T3"),
    ("W3", "T1"), ("W3", "T3"),
}


def brute_force_count():
    """Enumerate all assignments and count the valid ones."""
    count = 0
    valid_assignments = []
    for perm in permutations(TASKS):
        # perm[i] is the task assigned to WORKERS[i].
        assignment = list(zip(WORKERS, perm))
        if all((w, t) in COMPATIBILITY for w, t in assignment):
            count += 1
            valid_assignments.append(assignment)
    return count, valid_assignments


def fkt_count():
    """Count via the Pfaffian of a Kasteleyn-oriented antisymmetric matrix.

    Uses the v0.1.1 automatic Kasteleyn-orientation construction. The graph
    forms a single bipartite 6-cycle (W1-T1-W3-T3-W2-T2-W1), and the rotation
    system for that cycle is straightforward.
    """
    vertices = WORKERS + TASKS
    edges = [(w, t) for (w, t) in COMPATIBILITY]
    # Planar embedding: the compatibility graph is a single 6-cycle
    # W1-T1-W3-T3-W2-T2-W1. Rotation at each vertex: two neighbours in cycle order.
    rotation = {
        "W1": ["T1", "T2"],
        "T1": ["W3", "W1"],
        "W3": ["T3", "T1"],
        "T3": ["W2", "W3"],
        "W2": ["T2", "T3"],
        "T2": ["W1", "W2"],
    }
    M = kasteleyn_orient(vertices, edges, rotation)
    return holant_planar(M), M


# ---------------------------------------------------------------------------
# The four-question test
# ---------------------------------------------------------------------------

def four_question_test(problem_description: dict) -> tuple:
    """Decide whether a scheduling problem fits the matchgate-tractable corner.

    The four questions:
      1. Is the question a COUNT (not a single feasibility / optimisation)?
      2. Is the compatibility graph PLANAR (or bounded-genus with g = O(log n))?
      3. Do the constraints reduce to MATCHGATE signatures (EQ, OR, NAE,
         exact-K, ...)?
      4. Is the constraint "each position filled EXACTLY ONCE" — i.e.,
         perfect matching / exact cover style, no slack?

    Returns: (fits, reasons) where `fits` is bool and `reasons` is a list of
    explanations (one per question).
    """
    reasons = []
    fits = True
    if not problem_description.get("counting", False):
        fits = False
        reasons.append("Q1 FAIL: not a counting question; the matchgate route counts, it does not optimise.")
    else:
        reasons.append("Q1 PASS: counting question.")

    if not problem_description.get("planar_or_bounded_genus", False):
        fits = False
        reasons.append("Q2 FAIL: compatibility graph not planar / bounded-genus. FKT-style reduction does not apply.")
    else:
        reasons.append("Q2 PASS: planar (or bounded-genus) compatibility graph.")

    if not problem_description.get("matchgate_constraints", False):
        fits = False
        reasons.append("Q3 FAIL: constraints do not reduce to matchgate signatures.")
    else:
        reasons.append("Q3 PASS: constraints reducible to matchgate signatures.")

    if not problem_description.get("exact_fit", False):
        fits = False
        reasons.append("Q4 FAIL: not a perfect-matching / exact-cover style constraint; slack or capacity > 1 breaks the structure.")
    else:
        reasons.append("Q4 PASS: 'each position filled exactly once' (perfect matching / exact cover).")

    return fits, reasons


# ---------------------------------------------------------------------------
# Main demo
# ---------------------------------------------------------------------------

def part_1_count_assignments():
    """Compute the assignment count two ways and verify they agree."""
    print("=" * 60)
    print("Part 1: counting valid worker-task assignments")
    print("=" * 60)
    print()
    print(f"Workers: {WORKERS}")
    print(f"Tasks:   {TASKS}")
    print(f"Compatibility (worker, task) pairs: {sorted(COMPATIBILITY)}")
    print()

    bf_count, valid = brute_force_count()
    print(f"Brute-force enumeration over all 3! = 6 permutations:")
    for a in valid:
        print(f"  Valid: {dict(a)}")
    print(f"Total: {bf_count} valid assignments.")
    print()

    pf, M = fkt_count()
    print(f"FKT via Pfaffian (auto-constructed Kasteleyn orientation):")
    print(f"  6x6 Kasteleyn-oriented skew matrix M built via kasteleyn_orient()")
    print(f"  Pf(M) = {pf}")
    print()
    print("  The Kasteleyn orientation is constructed automatically from the")
    print("  planar embedding (rotation system), and normalised so that every")
    print("  perfect matching counts with a plus sign. For the 6-cycle")
    print("  worker-task graph, the perfect-matching count equals Pf(M) exactly.")
    print()

    assert bf_count == pf == 2, f"Mismatch: brute={bf_count}, FKT={pf}"
    print(f"Brute-force and FKT agree: {bf_count} assignments.")
    print(f"Polynomial-time exact count of all valid schedules verified.\n")


def part_2_four_question_test():
    """Run the four-question test on this problem (should pass)."""
    print("=" * 60)
    print("Part 2: the four-question test")
    print("=" * 60)
    print()
    print("Problem: count worker-task assignments on a planar bipartite")
    print("compatibility graph.")
    print()
    problem = {
        "counting": True,
        "planar_or_bounded_genus": True,
        "matchgate_constraints": True,  # each vertex covered exactly once = matching
        "exact_fit": True,
    }
    fits, reasons = four_question_test(problem)
    for r in reasons:
        print(f"  {r}")
    print()
    print(f"VERDICT: {'fits matchgate-tractable corner' if fits else 'does NOT fit'}")
    print()


def part_3_counter_example_non_planar():
    """Counter-example: non-planar compatibility (e.g., dense bipartite).

    Most realistic scheduling problems have dense compatibility graphs that
    are not planar. K_{n,n} for n >= 3 is non-planar; matching counting on
    K_{n,n} is computing the permanent of the all-1 matrix = n!, which is
    polynomial here because of the special structure but not via FKT.
    For general non-planar bipartite graphs, the matchgate route does not
    apply.
    """
    print("=" * 60)
    print("Part 3: counter-example (non-planar)")
    print("=" * 60)
    print()
    print("Problem: count worker-task assignments on the complete bipartite")
    print("graph K_{3,3} (every worker compatible with every task).")
    print()
    problem = {
        "counting": True,
        "planar_or_bounded_genus": False,  # K_{3,3} is the canonical non-planar bipartite graph
        "matchgate_constraints": True,
        "exact_fit": True,
    }
    fits, reasons = four_question_test(problem)
    for r in reasons:
        print(f"  {r}")
    print()
    print(f"VERDICT: {'fits' if fits else 'does NOT fit matchgate-tractable corner'}")
    print()
    print("(On K_{3,3} specifically, n! = 6 matchings exist; counting is trivial.")
    print(" But the FKT Pfaffian route does not apply to K_{3,3} because it is non-planar.")
    print(" In general, dense bipartite compatibility graphs require permanent-of-matrix")
    print(" methods, which are #P-hard in the worst case.)\n")


def part_4_counter_example_capacity():
    """Counter-example: capacity > 1 (a worker can do multiple tasks).

    Most realistic scheduling allows a worker to handle multiple tasks
    sequentially or a task to use multiple workers. This breaks the
    "exactly once" perfect-matching structure.
    """
    print("=" * 60)
    print("Part 4: counter-example (capacity > 1)")
    print("=" * 60)
    print()
    print("Problem: count worker-task assignments where each worker can")
    print("handle up to 2 tasks (capacity 2), each task uses 1 worker.")
    print()
    problem = {
        "counting": True,
        "planar_or_bounded_genus": True,
        "matchgate_constraints": False,  # capacity-2 not a matchgate constraint at arity 2
        "exact_fit": False,               # not perfect matching
    }
    fits, reasons = four_question_test(problem)
    for r in reasons:
        print(f"  {r}")
    print()
    print(f"VERDICT: {'fits' if fits else 'does NOT fit matchgate-tractable corner'}")
    print()
    print("(Capacity-> 1 problems generally need MILP or constraint-programming")
    print(" approaches. This is where the standard scheduling-OR toolchain")
    print(" applies, not the matchgate route.)\n")


def main():
    print(__doc__)
    part_1_count_assignments()
    part_2_four_question_test()
    part_3_counter_example_non_planar()
    part_4_counter_example_capacity()
    print("All parts pass. The example demonstrates where the matchgate")
    print("route applies to scheduling (narrow but real) and where it does not")
    print("(most realistic scheduling problems).")


if __name__ == "__main__":
    main()
