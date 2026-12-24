"""Domino tilings of a board, counted plainly and with weights.

Shows `find_perfect_matching`, the `weights=` and `positive=` arguments of
`kasteleyn_orient`, a network in two pieces, and the refusal of a drawing
that is not flat. Every figure is checked against a listing of all the
tilings.

Run:  python weighted_matchings.py
"""

from fractions import Fraction

from holant_tools import (
    find_perfect_matching,
    holant_planar,
    kasteleyn_orient,
    perfect_matching_count_brute_force,
)


def board(rows, cols, tag=None):
    """A rows-by-cols board as (squares, lines, rotation system).

    Each square is a vertex, and two squares that share a side are joined
    by a line. The rotation system lists the neighbours of each square in
    one turning sense: right, down, left, up.
    """
    def name(i, j):
        return (i, j) if tag is None else (tag, i, j)

    rotation = {}
    lines = []
    for i in range(rows):
        for j in range(cols):
            around = []
            for di, dj in ((0, 1), (1, 0), (0, -1), (-1, 0)):
                a, b = i + di, j + dj
                if 0 <= a < rows and 0 <= b < cols:
                    around.append(name(a, b))
                    if (i, j) < (a, b):
                        lines.append((name(i, j), name(a, b)))
            rotation[name(i, j)] = around
    return list(rotation), lines, rotation


def lies_flat(line):
    """True for a line between two squares of the same row."""
    (i, _), (a, _) = line
    return i == a


def main():
    rows, cols = 4, 6
    squares, lines, rotation = board(rows, cols)
    print(f"A {rows} by {cols} board: {len(squares)} squares, {len(lines)} pairs of neighbours.\n")

    # 1. One tiling, found without counting anything.
    partner = find_perfect_matching(squares, lines)
    dominoes = sorted({tuple(sorted((s, partner[s]))) for s in squares})
    print("1. One tiling, from find_perfect_matching")
    print(f"   {len(dominoes)} dominoes, the first three: {dominoes[:3]}")
    odd_squares, odd_lines, _ = board(3, 3)
    print(f"   a 3 by 3 board has 9 squares and no tiling: {find_perfect_matching(odd_squares, odd_lines)}\n")

    # 2. The number of tilings: one Pfaffian.
    K = kasteleyn_orient(squares, lines, rotation)
    count = holant_planar(K)
    listed = perfect_matching_count_brute_force(squares, lines)
    print("2. The number of tilings")
    print(f"   kasteleyn_orient + holant_planar: {count}")
    print(f"   listing every tiling:             {listed}\n")
    assert count == listed

    # 3. Weights: a domino that lies flat weighs 3/2, an upright one 1.
    weights = {line: Fraction(3, 2) for line in lines if lies_flat(line)}
    K_weighted = kasteleyn_orient(squares, lines, rotation, weights=weights)
    total = holant_planar(K_weighted)
    listed_total = perfect_matching_count_brute_force(squares, lines, weights=weights)
    print("3. The weighted total, a flat domino weighing 3/2")
    print(f"   kasteleyn_orient(weights=...) + holant_planar: {total}")
    print(f"   listing every tiling:                          {listed_total}")
    assert total == listed_total

    # The chance that a tiling drawn with these weights has no flat domino.
    # On this board exactly one tiling is all upright, and it weighs 1.
    upright_only = [line for line in lines if not lies_flat(line)]
    all_upright = perfect_matching_count_brute_force(squares, upright_only)
    print(f"   tilings with no flat domino: {all_upright}")
    print(f"   chance of drawing one: {Fraction(all_upright) / Fraction(total)}"
          f" = {float(Fraction(all_upright) / Fraction(total)):.6f}\n")

    # 4. positive=False skips the search for a tiling. The size is right
    #    and the sign is not promised.
    K_fast = kasteleyn_orient(squares, lines, rotation, positive=False)
    print("4. positive=False")
    print(f"   the count up to sign: {abs(holant_planar(K_fast))}\n")
    assert abs(holant_planar(K_fast)) == count

    # 5. Two boards given as one network: each piece is oriented by itself.
    a_squares, a_lines, a_rotation = board(2, 3, tag="a")
    b_squares, b_lines, b_rotation = board(4, 4, tag="b")
    both = holant_planar(kasteleyn_orient(
        a_squares + b_squares, a_lines + b_lines, {**a_rotation, **b_rotation}))
    one = holant_planar(kasteleyn_orient(a_squares, a_lines, a_rotation))
    other = holant_planar(kasteleyn_orient(b_squares, b_lines, b_rotation))
    print("5. A 2 by 3 board and a 4 by 4 board given together")
    print(f"   together: {both}   apart: {one} x {other} = {one * other}\n")
    assert both == one * other

    # 6. A drawing that is not flat is refused. Here the board's edges are
    #    joined round, left to right and top to bottom, which needs a handle.
    n = 4
    wrapped = {(i, j): [(i, (j + 1) % n), ((i + 1) % n, j), (i, (j - 1) % n), ((i - 1) % n, j)]
               for i in range(n) for j in range(n)}
    wrapped_lines = sorted({tuple(sorted((u, v))) for u in wrapped for v in wrapped[u]})
    print("6. A drawing that is not flat")
    try:
        kasteleyn_orient(list(wrapped), wrapped_lines, wrapped)
    except ValueError as refusal:
        print(f"   ValueError: {refusal}")
    print("   (Example 23 counts this one on its surface.)")


if __name__ == "__main__":
    main()
