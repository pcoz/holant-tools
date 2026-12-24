"""Domino tilings of a board whose edges are joined round (a torus).

Shows `iter_kasteleyn_orient_genus_g`, which hands `holant_genus_g` the
4^g matrices of a surface one at a time, `weights=` on a surface, and
`dual_cocycles`. The counts are checked against a listing of every tiling.

Run:  python surfaces_one_matrix_at_a_time.py
"""

import time
from fractions import Fraction

from holant_tools import (
    dual_cocycles,
    genus_from_rotation_system,
    holant_genus_g,
    iter_kasteleyn_orient_genus_g,
    kasteleyn_orient_genus_g,
    perfect_matching_count_brute_force,
    symplectic_basis,
)


def round_board(n):
    """An n-by-n board with its left edge joined to its right and its top
    to its bottom, as (squares, lines, rotation system)."""
    rotation = {(i, j): [(i, (j + 1) % n), ((i + 1) % n, j), (i, (j - 1) % n), ((i - 1) % n, j)]
                for i in range(n) for j in range(n)}
    lines = sorted({tuple(sorted((u, v))) for u in rotation for v in rotation[u]})
    return list(rotation), lines, rotation


def lies_flat(line):
    """True for a line between two squares of the same row."""
    (i, _), (a, _) = line
    return i == a


def lines_of(cycle):
    """The number of lines in a cycle, which `symplectic_basis` gives either
    as a closed walk (its first square repeated at the end) or as a set of
    lines."""
    if isinstance(cycle, (set, frozenset)):
        return len(cycle)
    return len(cycle) - 1 if cycle[0] == cycle[-1] else len(cycle)


def main():
    # 1. The surface is read from the drawing.
    squares, lines, rotation = round_board(4)
    surface = genus_from_rotation_system(rotation)
    g = surface.genus
    print("1. A 4 by 4 board joined round")
    print(f"   {len(squares)} squares, {len(lines)} pairs of neighbours, handles: {g}")
    print(f"   matrices needed: 4^{g} = {4 ** g}\n")

    # 2. All the matrices at once, then one at a time. The count is the same.
    at_once = holant_genus_g(kasteleyn_orient_genus_g(squares, lines, rotation, g), g)
    in_turn = holant_genus_g(iter_kasteleyn_orient_genus_g(squares, lines, rotation, g), g)
    listed = perfect_matching_count_brute_force(squares, lines)
    print("2. The number of tilings")
    print(f"   every matrix held at once:  {at_once}")
    print(f"   one matrix at a time:       {in_turn}")
    print(f"   listing every tiling:       {listed}\n")
    assert at_once == in_turn == listed

    # 3. The matrices themselves, as the iterator yields them.
    print("3. What the iterator yields")
    for theta, matrix in iter_kasteleyn_orient_genus_g(squares, lines, rotation, g):
        print(f"   spin structure {tuple(theta)}: a {matrix.rows} by {matrix.cols} matrix")
    print()

    # 4. Weights on a surface: a flat domino weighs 3/2.
    weights = {line: Fraction(3, 2) for line in lines if lies_flat(line)}
    total = holant_genus_g(
        iter_kasteleyn_orient_genus_g(squares, lines, rotation, g, weights=weights), g)
    listed_total = perfect_matching_count_brute_force(squares, lines, weights=weights)
    print("4. The weighted total, a flat domino weighing 3/2")
    print(f"   one matrix at a time:  {total}")
    print(f"   listing every tiling:  {listed_total}\n")
    assert total == listed_total

    # 5. The cycles that go round the handle, and the cocycles dual to them.
    basis = symplectic_basis(rotation)
    cocycles = dual_cocycles(basis.cycles, rotation)
    print("5. The two ways round the handle")
    for k, (cycle, cocycle) in enumerate(zip(basis.cycles, cocycles)):
        marked = sum(cocycle.values())
        print(f"   cycle {k}: {lines_of(cycle)} lines long; its dual cocycle marks {marked} of {len(lines)} lines")
    print()

    # 6. A larger board. Past a few hundred squares a listing is out of
    #    reach and the surface route still answers.
    for n in (8, 12):
        squares, lines, rotation = round_board(n)
        start = time.perf_counter()
        count = holant_genus_g(iter_kasteleyn_orient_genus_g(squares, lines, rotation, 1), 1)
        seconds = time.perf_counter() - start
        print(f"6. A board of {n} by {n} joined round: {count} tilings ({seconds:.2f} s)")


if __name__ == "__main__":
    main()
