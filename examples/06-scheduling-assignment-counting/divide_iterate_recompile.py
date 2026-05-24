"""Divide-iterate-recompile: counting on graphs that don't fit the matchgate corner.

The `bipartite_assignment_counting.py` example shows where matchgate-tractability
applies cleanly (planar bipartite compatibility). This script shows what to do
when the global problem FAILS the four-question test — typically because the
compatibility graph is non-planar.

Strategy: find a small "bridge" subset of vertices (or edges) whose REMOVAL
leaves a planar bipartite remainder. For each possible assignment of the
bridge subset, the remainder is matchgate-tractable; count via FKT Pfaffian;
sum across bridge-assignments.

If the bridge has size O(1) or O(log n), the whole algorithm is polynomial.
For larger bridges the cost is exp(|bridge|) * poly(n) — still useful as a
preprocessing or partial-evaluation step.

This script demonstrates:
  1. K_{3,3} (the simplest non-planar bipartite graph) FAILS the test
     globally, but YIELDS to the divide-iterate-recompile pattern with a
     bridge of size 1 (one worker).
  2. K_{4,4} (slightly larger) yields with bridge of size 2.
  3. A worked picture of how the partial-counts compose into the global count.

Run as:
    python examples/06-scheduling-assignment-counting/divide_iterate_recompile.py
"""

from itertools import permutations

from holant_tools import holant_planar, kasteleyn_orient


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _bipartite_cycle_rotation(workers, tasks, compatibility):
    """Build a planar embedding (rotation system) for a planar bipartite graph
    given as a single alternating cycle of compatibility edges.

    This helper handles the special case where the compatibility relation forms
    a single bipartite cycle (the smallest non-trivial planar bipartite graphs).
    For K_{2,2} and similar small cases this is sufficient. General planar
    bipartite graphs would require a true planar-embedding step from coordinates
    or a planar-embedding algorithm; that is left to the caller.

    Returns (rotation_system, vertices_in_cycle_order) or None if the graph is
    not a single cycle.
    """
    if len(workers) != len(tasks):
        return None
    n = len(workers)
    # Build adjacency: each worker has a list of compatible tasks, vice versa.
    adj = {}
    for w in workers:
        adj[w] = [t for t in tasks if (w, t) in compatibility]
    for t in tasks:
        adj[t] = [w for w in workers if (w, t) in compatibility]

    # For a single-cycle bipartite graph, each vertex has degree 2.
    if any(len(adj[v]) != 2 for v in workers + tasks):
        return None

    # Trace the cycle starting from workers[0].
    cycle = [workers[0]]
    prev = None
    cur = workers[0]
    while True:
        nbrs = adj[cur]
        nxt = nbrs[0] if nbrs[0] != prev else nbrs[1]
        if nxt == workers[0]:
            break
        cycle.append(nxt)
        prev, cur = cur, nxt
        if len(cycle) > 2 * n:
            return None  # safety: didn't close

    if len(cycle) != 2 * n:
        return None  # not a single cycle covering all vertices

    # Rotation system: at each vertex of the cycle, the two neighbors are the
    # adjacent cycle vertices, in CCW order. For a single planar cycle we can
    # use the cyclic-order convention directly.
    rotation = {}
    for i, v in enumerate(cycle):
        prev_v = cycle[(i - 1) % len(cycle)]
        next_v = cycle[(i + 1) % len(cycle)]
        rotation[v] = [next_v, prev_v]
    return rotation, cycle


def count_planar_bipartite_matchings(compatibility, workers, tasks):
    """Count perfect matchings of a (planar) bipartite graph via FKT.

    Uses the v0.1.1 Kasteleyn-orientation algorithm when the graph forms a
    single bipartite cycle (the case actually arising in the K_{n,n} bridge
    decompositions below). For non-cycle cases, falls back to brute force
    (Kasteleyn-orientation construction from a general planar embedding is
    a future-release feature; the caller would supply the rotation system).

    Returns the perfect-matching count.
    """
    n_w = len(workers)
    n_t = len(tasks)
    if n_w != n_t:
        return 0
    n = n_w
    if n == 0:
        return 1
    if n == 1:
        return 1 if (workers[0], tasks[0]) in compatibility else 0

    # Try to express the graph as a single bipartite cycle.
    cycle_info = _bipartite_cycle_rotation(workers, tasks, compatibility)
    if cycle_info is not None:
        rotation, cycle = cycle_info
        vertices = workers + tasks
        edges = [(w, t) for w in workers for t in tasks if (w, t) in compatibility]
        M = kasteleyn_orient(vertices, edges, rotation)
        return abs(holant_planar(M))

    # Fallback: brute-force enumeration (used when not a single cycle).
    return _brute_count(compatibility, workers, tasks)


def _brute_count(compatibility, workers, tasks):
    """Brute-force perfect matching count via permutation enumeration."""
    if len(workers) != len(tasks):
        return 0
    count = 0
    for perm in permutations(tasks):
        if all((w, t) in compatibility for w, t in zip(workers, perm)):
            count += 1
    return count


def brute_force_count(compatibility, workers, tasks):
    """Brute-force count of perfect matchings (for verification)."""
    return _brute_count(compatibility, workers, tasks)


# ---------------------------------------------------------------------------
# K_{3,3}: divide-iterate-recompile with bridge of size 1
# ---------------------------------------------------------------------------

def k33_demo():
    """K_{3,3}: 3 workers x 3 tasks, all pairs compatible.

    K_{3,3} is the smallest non-planar bipartite graph; FKT does not apply
    directly. But removing any single worker (or task) leaves K_{2,2}, which
    IS planar. So we can subdivide on one bridge worker.
    """
    print("=" * 70)
    print("K_{3,3}: 3 workers x 3 tasks, all pairs compatible")
    print("=" * 70)
    workers = ["W1", "W2", "W3"]
    tasks = ["T1", "T2", "T3"]
    compatibility = {(w, t) for w in workers for t in tasks}

    bf = brute_force_count(compatibility, workers, tasks)
    print(f"\nBrute-force count: {bf} (should equal 3! = 6)")

    print("\nDivide-iterate-recompile with bridge = {W1}:")
    bridge = "W1"
    bridge_options = [t for t in tasks if (bridge, t) in compatibility]
    print(f"  Bridge {bridge} can be assigned to: {bridge_options}")

    total = 0
    remaining_workers = [w for w in workers if w != bridge]
    for t_assigned in bridge_options:
        remaining_tasks = [t for t in tasks if t != t_assigned]
        # The remainder is a bipartite graph on remaining_workers x remaining_tasks.
        # For K_{3,3} minus one worker and one task, the remainder is K_{2,2},
        # which is planar (and bipartite).
        sub_compat = {
            (w, t) for (w, t) in compatibility
            if w in remaining_workers and t in remaining_tasks
        }
        sub_count = count_planar_bipartite_matchings(sub_compat, remaining_workers, remaining_tasks)
        print(f"  {bridge} -> {t_assigned}: remainder is K_{{2,2}}, "
              f"PerfMatch = {sub_count}")
        total += sub_count

    print(f"\nRecompiled total: {total}")
    assert total == bf, f"divide-iterate-recompile gave {total}; brute-force says {bf}"
    print(f"Matches brute-force: {bf}. The bridge-of-size-1 decomposition works.\n")


# ---------------------------------------------------------------------------
# K_{4,4}: divide-iterate-recompile with bridge of size 2
# ---------------------------------------------------------------------------

def k44_demo():
    """K_{4,4}: 4 workers x 4 tasks, all pairs compatible.

    K_{4,4} is non-planar. Removing one worker leaves K_{3,4} — still non-planar
    (contains K_{3,3} as a subgraph). Need to remove TWO workers (and two of
    their assignments) to get to K_{2,2}, which is planar.

    Equivalent: enumerate the assignments of a bridge set of size 2 (here, two
    workers). For each pair of assignments, the remainder is K_{2,2}.
    """
    print("=" * 70)
    print("K_{4,4}: 4 workers x 4 tasks, all pairs compatible")
    print("=" * 70)
    workers = ["W1", "W2", "W3", "W4"]
    tasks = ["T1", "T2", "T3", "T4"]
    compatibility = {(w, t) for w in workers for t in tasks}

    bf = brute_force_count(compatibility, workers, tasks)
    print(f"\nBrute-force count: {bf} (should equal 4! = 24)")

    print("\nDivide-iterate-recompile with bridge = {W1, W2}:")
    bridge = ["W1", "W2"]
    remaining_workers = [w for w in workers if w not in bridge]
    print(f"  Bridge workers: {bridge}")
    print(f"  After bridge assignment, remainder has {len(remaining_workers)} workers x"
          f" {len(tasks) - len(bridge)} tasks (K_{{2,2}}, planar).")

    total = 0
    options = 0
    # Bridge assignments: each bridge worker gets a distinct task.
    for t1 in tasks:
        for t2 in tasks:
            if t2 == t1:
                continue
            t_taken = {t1, t2}
            remaining_tasks = [t for t in tasks if t not in t_taken]
            sub_compat = {
                (w, t) for (w, t) in compatibility
                if w in remaining_workers and t in remaining_tasks
            }
            sub_count = count_planar_bipartite_matchings(
                sub_compat, remaining_workers, remaining_tasks
            )
            total += sub_count
            options += 1

    print(f"  Tried {options} bridge assignments.")
    print(f"\nRecompiled total: {total}")
    assert total == bf, f"divide-iterate-recompile gave {total}; brute-force says {bf}"
    print(f"Matches brute-force: {bf}. The bridge-of-size-2 decomposition works.\n")


# ---------------------------------------------------------------------------
# Cost analysis
# ---------------------------------------------------------------------------

def cost_analysis():
    """When is divide-iterate-recompile actually a win?"""
    print("=" * 70)
    print("Cost analysis")
    print("=" * 70)
    print()
    print("Let G be a bipartite graph on n workers and n tasks. The brute-force")
    print("count of perfect matchings is n! — superpolynomial.")
    print()
    print("The matchgate route gives polynomial time when G is planar. When G")
    print("is NOT planar, find a 'bridge set' B of size b such that G - B is")
    print("planar bipartite. Then:")
    print()
    print("  - For each of O((n choose b) * b!) bridge assignments, count")
    print("    matchings in the planar remainder via FKT: O(n^3) per call.")
    print("  - Total: O(n^b * b! * n^3) = O(b! * n^(b+3)).")
    print()
    print("This is polynomial in n iff b = O(1) and b grows at most as")
    print("O(log n / log log n) (Stirling for b!).")
    print()
    print("For bipartite graphs with structural 'crossings' (worker / task")
    print("incompatibilities that violate planarity), the bridge-set size is")
    print("often O(1) for naturally occurring structures — the divide-iterate-")
    print("recompile pattern then converts an n! brute-force into n^O(1).")
    print()
    print("For dense non-planar graphs (e.g., complete K_{n,n}) the bridge")
    print("must scale with n, and the pattern is not asymptotically faster")
    print("than brute force. The pattern is useful precisely when the")
    print("non-planarity is SPARSE — a small number of obstructions in an")
    print("otherwise planar structure.")
    print()


def main():
    print(__doc__)
    k33_demo()
    k44_demo()
    cost_analysis()
    print("=" * 70)
    print("Summary")
    print("=" * 70)
    print()
    print("The matchgate route does not apply globally to non-planar bipartite")
    print("graphs. But it composes with a divide-iterate-recompile loop: choose")
    print("a small bridge subset, enumerate its assignments, count the planar")
    print("remainder via FKT, sum.")
    print()
    print("This is the natural deployment pattern for the matchgate tool inside")
    print("a larger scheduling pipeline: use it on the matchgate-tractable")
    print("subproblems; combine the counts at the bridge layer.")


if __name__ == "__main__":
    main()
