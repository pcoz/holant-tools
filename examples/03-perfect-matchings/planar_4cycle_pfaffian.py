"""FKT theorem demonstrated on the 4-cycle.

The 4-cycle C_4 (vertices 1, 2, 3, 4 in a square) has two perfect matchings:
    {(1, 2), (3, 4)}
    {(2, 3), (4, 1)}

The Fisher-Kasteleyn-Temperley theorem reduces perfect-matching counts on
planar graphs to a Pfaffian. Build the Kasteleyn-oriented skew matrix M and
compute Pf(M) — it should equal 2.

Run as:
    python examples/03-perfect-matchings/planar_4cycle_pfaffian.py
"""

from sympy import Matrix

from holant_tools import holant_planar


def main():
    # Vertices 1, 2, 3, 4 arranged in a square. Edges: (1,2), (2,3), (3,4), (1,4).
    # A Kasteleyn orientation assigns a direction to each edge such that every
    # interior face has an odd number of clockwise-oriented edges (when the
    # face is traversed counterclockwise). On C_4, the single interior face
    # is bounded by all four edges. With orientation 1->2, 2->3, 3->4, 1->4,
    # the CCW traversal 1->2->3->4->1 follows the first three edges with
    # their orientation and reverses the fourth (since the edge is 1->4 but
    # we traverse 4->1). One edge "against" the CCW direction = one clockwise
    # edge in the CCW frame, which is odd. The orientation is Kasteleyn.

    M = Matrix([
        [0,  1,  0,  1],   # edges from 1: 1->2 (+), 1->4 (+)
        [-1, 0,  1,  0],   # edges from 2: 1->2 (antisym -), 2->3 (+)
        [0, -1,  0,  1],   # edges from 3: 2->3 (antisym -), 3->4 (+)
        [-1, 0, -1,  0],   # edges from 4: 1->4 (antisym -), 3->4 (antisym -)
    ])

    pf = holant_planar(M)
    print("Kasteleyn matrix M for C_4:")
    print(M)
    print()
    print(f"PerfMatch(C_4) = Pf(M) = {pf}")
    print(f"Expected: 2 (matchings {{(1,2),(3,4)}} and {{(2,3),(4,1)}})")
    assert pf == 2, f"Expected Pf = 2, got {pf}"
    print("FKT verified.")


if __name__ == "__main__":
    main()
