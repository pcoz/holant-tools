"""ALL_DIFFERENT on affine lecture-time expressions.

A small department schedules 5 lectures into 5 time slots. Each lecturer
has a preferred offset (some want to start +1 hours late, some -2 hours
early, etc.). The constraint is that no two lectures finish at the same
wall-clock time:

    AddAllDifferent([slot[i] + offset[i] for i in range(5)])

This exercises v0.4.0a9's ALL_DIFFERENT rewriter on single-variable
affine expressions.
"""

from ortools.sat.python import cp_model

from holant_tools import (
    rewrite_cpsat_model,
    verify_cpsat_rewrite_equivalence,
)


def main():
    n_lectures = 5
    n_slots = 5
    offsets = [+1, -2, 0, +2, -1]

    m = cp_model.CpModel()
    slots = [m.NewIntVar(0, n_slots - 1, f"slot_{i}") for i in range(n_lectures)]
    finish_times = [slots[i] + offsets[i] for i in range(n_lectures)]
    m.AddAllDifferent(finish_times)

    print(f"Timetable assignment: {n_lectures} lectures, {n_slots} slots")
    print(f"  Per-lecturer offsets: {offsets}")
    print(f"  Constraint: AddAllDifferent({{slot[i] + offset[i]}})")
    print()

    # Apply the rewriter
    result = rewrite_cpsat_model(m)
    print(f"Rewriter:")
    print(f"  helped = {result.helped}")
    print(f"  reason = {result.help_reason_code}")
    print(f"  aux booleans added = {result.aux_variable_count}")
    print(f"  original variables preserved at indices 0..{result.num_original_variables - 1}")
    print()

    # Verify
    verdict = verify_cpsat_rewrite_equivalence(m, result)
    print(f"Solution-equivalence verifier:")
    print(f"  equivalent = {verdict.equivalent}")
    print(f"  reason = {verdict.reason_code}")
    print(f"  {verdict.reason_text}")

    # Solve both and compare
    print()
    print("Sample solutions from the rewritten model:")
    solver = cp_model.CpSolver()

    class _Collector(cp_model.CpSolverSolutionCallback):
        def __init__(self):
            cp_model.CpSolverSolutionCallback.__init__(self)
            self.solutions = []
        def on_solution_callback(self):
            sol = [int(self.SolutionIntegerValue(i)) for i in range(n_lectures)]
            self.solutions.append(sol)
            if len(self.solutions) >= 3:
                self.StopSearch()

    collector = _Collector()
    solver.parameters.enumerate_all_solutions = True
    solver.Solve(result.rewritten_model, collector)
    for i, sol in enumerate(collector.solutions):
        finish_actual = [sol[k] + offsets[k] for k in range(n_lectures)]
        print(f"  solution {i+1}: slots={sol}, finish times={finish_actual} "
              f"(all distinct: {len(set(finish_actual)) == n_lectures})")


if __name__ == "__main__":
    main()
