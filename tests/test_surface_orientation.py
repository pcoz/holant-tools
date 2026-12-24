"""Orientation of networks on the plane and on surfaces with handles:
one handle, weights, the sign of the result, the matrices one at a time,
and the network with nothing in it.

Every count is checked against a listing of every perfect matching, made
here by a routine that shares no code with the library.
"""

import os
import random
import subprocess
import sys
from fractions import Fraction

import pytest
from sympy import Matrix, Rational

import holant_tools as ht
from holant_tools import (
    genus_from_rotation_system,
    holant_genus_g,
    holant_planar,
    homology_generators,
    intersection_matrix,
    intersection_number_mod_2,
    kasteleyn_orient,
    kasteleyn_orient_genus_g,
    perfect_matching_count_brute_force,
    pfaffian,
    symplectic_basis,
)


# ---------------------------------------------------------------------------
# An independent listing of perfect matchings
# ---------------------------------------------------------------------------

def _listing(vertices, edges, weights=None):
    """The sum over perfect matchings of the product of the weights of the
    edges used (1 for an edge with no weight). Plain recursion."""
    vertices = list(vertices)
    weight = {}
    for u, v in edges:
        w = 1
        if weights is not None:
            w = weights.get((u, v), weights.get((v, u), 1))
        weight[frozenset((u, v))] = w

    def go(free):
        if not free:
            return 1
        v = free[0]
        total = 0
        for u in free[1:]:
            w = weight.get(frozenset((v, u)))
            if w is not None:
                rest = [x for x in free[1:] if x != u]
                total += w * go(rest)
        return total

    return go(vertices)


# ---------------------------------------------------------------------------
# Networks
# ---------------------------------------------------------------------------

K33_EDGES = [(a, b) for a in range(3) for b in range(3, 6)]
CUBE_EDGES = [(i, i ^ (1 << b)) for i in range(8) for b in range(3)
              if i < i ^ (1 << b)]
PETERSEN_EDGES = [
    (0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
    (5, 7), (7, 9), (9, 6), (6, 8), (8, 5),
    (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
]
HEAWOOD_EDGES = ([(i, (i + 1) % 14) for i in range(14)]
                 + [(i, (i + 5) % 14) for i in range(0, 14, 2)])
K6_EDGES = [(a, b) for a in range(6) for b in range(a + 1, 6)]

# One handle, three lines at every point.
ONE_HANDLE_CUBIC = {
    "K33": (6, K33_EDGES, {
        0: [4, 5, 3], 1: [5, 3, 4], 2: [3, 5, 4],
        3: [0, 2, 1], 4: [1, 2, 0], 5: [2, 0, 1]}),
    "cube": (8, CUBE_EDGES, {
        0: [2, 1, 4], 1: [0, 5, 3], 2: [0, 3, 6], 3: [1, 7, 2],
        4: [5, 0, 6], 5: [7, 1, 4], 6: [4, 2, 7], 7: [6, 3, 5]}),
    "Petersen": (10, PETERSEN_EDGES, {
        0: [4, 1, 5], 1: [6, 0, 2], 2: [3, 7, 1], 3: [2, 8, 4],
        4: [9, 0, 3], 5: [8, 7, 0], 6: [1, 9, 8], 7: [9, 2, 5],
        8: [6, 3, 5], 9: [6, 7, 4]}),
    "Heawood": (14, HEAWOOD_EDGES, {
        0: [13, 5, 1], 1: [10, 2, 0], 2: [7, 1, 3], 3: [2, 12, 4],
        4: [3, 9, 5], 5: [6, 4, 0], 6: [11, 7, 5], 7: [8, 2, 6],
        8: [7, 9, 13], 9: [8, 10, 4], 10: [9, 11, 1], 11: [12, 10, 6],
        12: [11, 13, 3], 13: [0, 8, 12]}),
}

# K33 on two handles. Its four generators are not symplectic as they come:
# two of them have to be summed with others.
K33_TWO_HANDLES = {0: [5, 4, 3], 1: [4, 3, 5], 2: [5, 4, 3],
                   3: [1, 0, 2], 4: [0, 1, 2], 5: [2, 0, 1]}

PETERSEN_TWO_HANDLES = {
    0: [1, 5, 4], 1: [6, 2, 0], 2: [1, 3, 7], 3: [2, 8, 4],
    4: [3, 9, 0], 5: [8, 7, 0], 6: [8, 9, 1], 7: [2, 5, 9],
    8: [3, 5, 6], 9: [6, 7, 4],
}


def _torus(n, label=lambda i, j: (i, j)):
    rotation = {}
    for i in range(n):
        for j in range(n):
            rotation[label(i, j)] = [
                label(i, (j + 1) % n), label((i + 1) % n, j),
                label(i, (j - 1) % n), label((i - 1) % n, j),
            ]
    vertices = list(rotation)
    edges = []
    for i in range(n):
        for j in range(n):
            edges.append((label(i, j), label(i, (j + 1) % n)))
            edges.append((label(i, j), label((i + 1) % n, j)))
    return vertices, edges, rotation


def _grid(h, w, label=lambda i, j: (i, j)):
    verts = [label(i, j) for i in range(h) for j in range(w)]
    edges, rot = [], {}
    for i in range(h):
        for j in range(w):
            if j < w - 1:
                edges.append((label(i, j), label(i, j + 1)))
            if i < h - 1:
                edges.append((label(i, j), label(i + 1, j)))
            nb = []
            if j < w - 1:
                nb.append(label(i, j + 1))
            if i < h - 1:
                nb.append(label(i + 1, j))
            if j > 0:
                nb.append(label(i, j - 1))
            if i > 0:
                nb.append(label(i - 1, j))
            rot[label(i, j)] = nb
    return verts, edges, rot


def _random_rotation(n, edges, rng):
    rot = {v: [] for v in range(n)}
    for u, v in edges:
        rot[u].append(v)
        rot[v].append(u)
    for v in range(n):
        rng.shuffle(rot[v])
    return rot


def _random_weights(edges, rng, signed=False):
    out = {}
    for e in edges:
        w = rng.randint(1, 9)
        if signed and rng.random() < 0.4:
            w = -w
        out[e] = w
    return out


# ---------------------------------------------------------------------------
# One handle
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("name", sorted(ONE_HANDLE_CUBIC))
def test_one_handle_with_three_lines_at_every_point(name):
    """The one-handle branch used to raise NotImplementedError on each of
    these: with three lines at a point, two cycles that cross share a line."""
    n, edges, rotation = ONE_HANDLE_CUBIC[name]
    assert all(len(nb) == 3 for nb in rotation.values())
    assert genus_from_rotation_system(rotation).genus == 1
    vertices = list(range(n))
    count = _listing(vertices, edges)
    assert count > 0
    matrices = kasteleyn_orient_genus_g(vertices, edges, rotation, 1)
    assert set(matrices) == {(0, 0), (0, 1), (1, 0), (1, 1)}
    assert holant_genus_g(matrices, 1) == count


@pytest.mark.parametrize("name", sorted(ONE_HANDLE_CUBIC))
def test_one_handle_symplectic_basis_is_two_walks_that_meet_once(name):
    n, edges, rotation = ONE_HANDLE_CUBIC[name]
    sb = symplectic_basis(rotation)
    assert sb.genus == 1 and len(sb.cycles) == 2
    assert all(isinstance(c, list) and c[0] == c[-1] for c in sb.cycles)
    assert sb.intersection_matrix == [[0, 1], [1, 0]]
    assert intersection_matrix(sb.cycles, rotation) == [[0, 1], [1, 0]]


def test_cycles_that_share_a_line_and_cross_are_scored_as_crossing():
    """On K33 drawn on one handle the two generators share the line 4-0.
    They meet an odd number of times, as any basis of one handle must."""
    _, _, rotation = ONE_HANDLE_CUBIC["K33"]
    a, b = homology_generators(rotation).cycles
    lines_a = {frozenset(p) for p in zip(a, a[1:])}
    lines_b = {frozenset(p) for p in zip(b, b[1:])}
    assert lines_a & lines_b
    assert intersection_number_mod_2(a, b, rotation) == 1
    assert intersection_number_mod_2(b, a, rotation) == 1
    assert intersection_number_mod_2(a, a, rotation) == 0


def test_intersection_number_agrees_with_dart_chain_on_generators():
    rng = random.Random(4)
    for n, edges in ((6, K33_EDGES), (10, PETERSEN_EDGES), (6, K6_EDGES)):
        for _ in range(5):
            rot = _random_rotation(n, edges, rng)
            cycles = homology_generators(rot).cycles
            for i in range(len(cycles)):
                for j in range(len(cycles)):
                    if i != j:
                        assert (
                            intersection_number_mod_2(cycles[i], cycles[j], rot)
                            == ht.dart_chain_intersection(cycles[i], cycles[j], rot)
                        )


# ---------------------------------------------------------------------------
# Two handles and more
# ---------------------------------------------------------------------------

def test_two_handles_where_generators_must_be_summed():
    """K33 on two handles has 6 perfect matchings. The signed sum used to
    come back as -4: the basis was reported symplectic while the cycles
    returned had not been summed to match."""
    assert genus_from_rotation_system(K33_TWO_HANDLES).genus == 2
    sb = symplectic_basis(K33_TWO_HANDLES)
    assert sb.intersection_matrix == [
        [0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]]
    assert any(isinstance(c, (set, frozenset)) for c in sb.cycles)
    vertices = list(range(6))
    matrices = kasteleyn_orient_genus_g(vertices, K33_EDGES, K33_TWO_HANDLES, 2)
    assert holant_genus_g(matrices, 2) == _listing(vertices, K33_EDGES) == 6


def test_dual_cocycles_pair_with_the_basis_as_stated():
    for rotation in (K33_TWO_HANDLES, PETERSEN_TWO_HANDLES,
                     ONE_HANDLE_CUBIC["Heawood"][2]):
        sb = symplectic_basis(rotation)
        cocycles = ht.dual_cocycles(sb.cycles, rotation)
        assert len(cocycles) == 2 * sb.genus
        faces = genus_from_rotation_system(rotation).face_cycles
        for k, omega in enumerate(cocycles):
            for face in faces:                               # closed
                assert sum(omega[frozenset(d)] for d in face) % 2 == 0
            for j, cyc in enumerate(sb.cycles):
                if isinstance(cyc, list):
                    lines = {frozenset(p) for p in zip(cyc, cyc[1:])}
                else:
                    lines = set(cyc)
                value = sum(omega[e] for e in lines) % 2
                assert value == (1 if j == (k ^ 1) else 0)
            general = ht.poincare_dual_cocycle_general(k, sb.cycles, rotation)
            assert general == omega


@pytest.mark.parametrize("name, n, edges, trials", [
    ("K33", 6, K33_EDGES, 12),
    ("cube", 8, CUBE_EDGES, 10),
    ("Petersen", 10, PETERSEN_EDGES, 10),
    ("K6", 6, K6_EDGES, 4),
    ("Heawood", 14, HEAWOOD_EDGES, 4),
])
def test_random_drawings_give_the_count_itself(name, n, edges, trials):
    """Each network is drawn at random on whatever surface the drawing
    needs (one to five handles). The signed sum must be the number of
    perfect matchings, with a plus sign."""
    rng = random.Random(f"drawings of {name}")
    vertices = list(range(n))
    count = _listing(vertices, edges)
    seen = set()
    for _ in range(trials):
        rot = _random_rotation(n, edges, rng)
        g = genus_from_rotation_system(rot).genus
        seen.add(g)
        matrices = kasteleyn_orient_genus_g(vertices, edges, rot, g)
        assert len(matrices) == 4 ** g
        assert holant_genus_g(matrices, g) == count, (name, g, rot)
    assert max(seen) >= 2


# ---------------------------------------------------------------------------
# Weights
# ---------------------------------------------------------------------------

def test_weights_on_a_flat_network_give_the_weighted_count():
    rng = random.Random(11)
    for h, w in ((2, 2), (2, 3), (3, 4), (4, 4)):
        verts, edges, rot = _grid(h, w)
        weights = _random_weights(edges, rng)
        K = kasteleyn_orient(verts, edges, rot, weights=weights)
        assert K.T == -K
        expected = _listing(verts, edges, weights)
        assert abs(holant_planar(K)) == expected
        assert abs(pfaffian(K)) == expected
        assert perfect_matching_count_brute_force(
            verts, edges, weights=weights) == expected


def test_weights_scale_the_entries_of_the_unweighted_matrix():
    verts, edges, rot = _grid(3, 4)
    weights = {e: 2 + k for k, e in enumerate(edges)}
    plain = kasteleyn_orient(verts, edges, rot, positive=True)
    weighted = kasteleyn_orient(verts, edges, rot, weights=weights,
                                positive=True)
    index = {v: i for i, v in enumerate(verts)}
    for (u, v), w in weights.items():
        i, j = index[u], index[v]
        assert plain[i, j] in (1, -1)
        assert weighted[i, j] == plain[i, j] * w
        assert weighted[j, i] == -weighted[i, j]


def test_weights_may_be_given_either_way_round_and_default_to_one():
    verts, edges, rot = _grid(2, 3)
    some = {(edges[0][1], edges[0][0]): 5, edges[3]: 7}
    K = kasteleyn_orient(verts, edges, rot, weights=some, positive=True)
    assert pfaffian(K) == _listing(verts, edges, some)


def test_fraction_weights_stay_exact():
    verts, edges, rot = _grid(2, 4)
    weights = {e: Rational(k + 1, k + 3) for k, e in enumerate(edges)}
    as_fractions = {e: Fraction(k + 1, k + 3) for k, e in enumerate(edges)}
    K = kasteleyn_orient(verts, edges, rot, weights=weights, positive=True)
    expected = _listing(verts, edges, as_fractions)
    got = pfaffian(K)
    assert Fraction(int(got.p), int(got.q)) == expected


def test_weights_that_name_no_edge_are_refused():
    verts, edges, rot = _grid(2, 2)
    with pytest.raises(ValueError, match="not an edge"):
        kasteleyn_orient(verts, edges, rot, weights={((0, 0), (1, 1)): 3})
    with pytest.raises(ValueError):
        kasteleyn_orient(verts, edges, rot, weights={((0, 0), (9, 9)): 3})
    with pytest.raises(ValueError, match="two different weights"):
        kasteleyn_orient(verts, edges, rot, weights={
            ((0, 0), (0, 1)): 3, ((0, 1), (0, 0)): 4})


def test_signed_weights_on_a_flat_network_with_positive():
    """With `positive=True` the Pfaffian is the weighted count, sign
    included, even where the weights are of mixed sign."""
    rng = random.Random(12)
    seen_negative = False
    for trial in range(12):
        verts, edges, rot = _grid(3, 4)
        weights = _random_weights(edges, rng, signed=True)
        expected = _listing(verts, edges, weights)
        seen_negative = seen_negative or expected < 0
        K = kasteleyn_orient(verts, edges, rot, weights=weights, positive=True)
        assert pfaffian(K) == expected
    assert seen_negative


def test_weights_on_one_handle_and_on_two():
    rng = random.Random(13)
    cases = [(list(range(n)), edges, rot, 1)
             for n, edges, rot in ONE_HANDLE_CUBIC.values()]
    cases.append((list(range(6)), K33_EDGES, K33_TWO_HANDLES, 2))
    cases.append((list(range(10)), PETERSEN_EDGES, PETERSEN_TWO_HANDLES, 2))
    verts, edges, rot = _torus(4)
    cases.append((verts, edges, rot, 1))
    for verts, edges, rot, g in cases:
        assert genus_from_rotation_system(rot).genus == g
        for signed in (False, True):
            weights = _random_weights(edges, rng, signed=signed)
            matrices = kasteleyn_orient_genus_g(verts, edges, rot, g,
                                                weights=weights)
            assert holant_genus_g(matrices, g) == _listing(verts, edges, weights)


# ---------------------------------------------------------------------------
# The sign
# ---------------------------------------------------------------------------

def test_positive_gives_the_count_itself_on_flat_networks():
    for h, w in ((2, 2), (2, 3), (4, 4), (4, 5), (6, 6)):
        verts, edges, rot = _grid(h, w)
        K = kasteleyn_orient(verts, edges, rot, positive=True)
        count = perfect_matching_count_brute_force(verts, edges)
        assert count > 0
        assert holant_planar(K) == count
        assert holant_planar(kasteleyn_orient(verts, edges, rot)) == count
        assert abs(holant_planar(
            kasteleyn_orient(verts, edges, rot, positive=False))) == count


def test_positive_does_not_depend_on_the_order_of_the_vertices():
    verts, edges, rot = _grid(4, 4)
    rng = random.Random(14)
    for _ in range(6):
        shuffled = verts[:]
        rng.shuffle(shuffled)
        K = kasteleyn_orient(shuffled, edges, rot, positive=True)
        assert holant_planar(K) == 36


def test_positive_on_a_network_with_no_perfect_matching():
    verts, edges, rot = _grid(3, 3)                 # nine points
    assert pfaffian(kasteleyn_orient(verts, edges, rot, positive=True)) == 0
    path = ["a", "b", "c", "d"]                     # a star has none
    star_edges = [("a", "b"), ("a", "c"), ("a", "d")]
    star_rot = {"a": ["b", "c", "d"], "b": ["a"], "c": ["a"], "d": ["a"]}
    K = kasteleyn_orient(path, star_edges, star_rot, positive=True)
    assert pfaffian(K) == 0


def test_without_normalising_the_size_is_right():
    """With `positive=False` the size is right and the sign is as it falls."""
    verts, edges, rot = _grid(4, 4, label=lambda i, j: f"p{i}_{j}")
    K = kasteleyn_orient(verts, edges, rot, positive=False)
    assert abs(holant_planar(K)) == 36


_SIGN_SCRIPT = r"""
import sys
from holant_tools import (kasteleyn_orient, kasteleyn_orient_genus_g,
                          holant_genus_g, pfaffian)
def grid(h, w):
    L = lambda i, j: "p%d_%d" % (i, j)
    verts = [L(i, j) for i in range(h) for j in range(w)]
    edges, rot = [], {}
    for i in range(h):
        for j in range(w):
            if j < w - 1: edges.append((L(i, j), L(i, j + 1)))
            if i < h - 1: edges.append((L(i, j), L(i + 1, j)))
            nb = []
            if j < w - 1: nb.append(L(i, j + 1))
            if i < h - 1: nb.append(L(i + 1, j))
            if j > 0: nb.append(L(i, j - 1))
            if i > 0: nb.append(L(i - 1, j))
            rot[L(i, j)] = nb
    return verts, edges, rot
def torus(n):
    L = lambda i, j: "t%d_%d" % (i, j)
    rot, edges = {}, []
    for i in range(n):
        for j in range(n):
            rot[L(i, j)] = [L(i, (j + 1) % n), L((i + 1) % n, j),
                            L(i, (j - 1) % n), L((i - 1) % n, j)]
            edges.append((L(i, j), L(i, (j + 1) % n)))
            edges.append((L(i, j), L((i + 1) % n, j)))
    return list(rot), edges, rot
v, e, r = grid(3, 4)
K = kasteleyn_orient(v, e, r, positive=True)
print("flat", pfaffian(K), list(K))
v, e, r = torus(4)
ms = kasteleyn_orient_genus_g(v, e, r, 1)
print("torus", holant_genus_g(ms, 1), [list(ms[t]) for t in sorted(ms)])
"""


def test_result_is_the_same_on_every_run_of_python():
    """String labels hash differently in each run of Python. The matrices
    with `positive=True`, and the matrices for a surface with handles, must
    not depend on that."""
    outputs = []
    for seed in ("1", "2", "3"):
        env = dict(os.environ)
        env["PYTHONHASHSEED"] = seed
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        env["PYTHONPATH"] = root + os.pathsep + env.get("PYTHONPATH", "")
        done = subprocess.run(
            [sys.executable, "-B", "-c", _SIGN_SCRIPT],
            capture_output=True, text=True, env=env, cwd=root,
        )
        assert done.returncode == 0, done.stderr
        outputs.append(done.stdout)
    assert outputs[0] == outputs[1] == outputs[2]
    lines = outputs[0].splitlines()
    assert lines[0].startswith("flat 11 ")
    assert lines[1].startswith("torus 272 ")


def test_surface_sums_are_positive_for_the_existing_examples():
    verts, edges, rot = _torus(4)
    assert holant_genus_g(kasteleyn_orient_genus_g(verts, edges, rot, 1), 1) == 272
    v10 = list(range(10))
    matrices = kasteleyn_orient_genus_g(v10, PETERSEN_EDGES, PETERSEN_TWO_HANDLES, 2)
    assert holant_genus_g(matrices, 2) == 6


# ---------------------------------------------------------------------------
# The matrices one at a time
# ---------------------------------------------------------------------------

def test_iterator_yields_the_same_matrices_as_the_dict():
    verts = list(range(10))
    rng = random.Random(15)
    weights = _random_weights(PETERSEN_EDGES, rng, signed=True)
    for w in (None, weights):
        as_dict = kasteleyn_orient_genus_g(
            verts, PETERSEN_EDGES, PETERSEN_TWO_HANDLES, 2, weights=w)
        it = ht.iter_kasteleyn_orient_genus_g(
            verts, PETERSEN_EDGES, PETERSEN_TWO_HANDLES, 2, weights=w)
        assert not isinstance(it, (dict, list, tuple))
        first = next(it)
        assert first[0] == (0, 0, 0, 0) and first[1] == as_dict[(0, 0, 0, 0)]
        rest = list(it)
        assert [t for t, _ in [first] + rest] == ht.spin_structures_genus(2)
        for theta, M in rest:
            assert M == as_dict[theta]


def test_signed_sum_takes_the_matrices_one_at_a_time():
    verts = list(range(10))
    expected = _listing(verts, PETERSEN_EDGES)
    held = {"now": 0, "most": 0}

    class Counted:
        """Stands for one matrix and counts how many are alive at once."""
        def __init__(self, M):
            self.M = M
            held["now"] += 1
            held["most"] = max(held["most"], held["now"])

        def __del__(self):
            held["now"] -= 1

    def one_at_a_time():
        for theta, M in ht.iter_kasteleyn_orient_genus_g(
                verts, PETERSEN_EDGES, PETERSEN_TWO_HANDLES, 2):
            token = Counted(M)
            yield theta, token.M
            del token

    assert holant_genus_g(one_at_a_time(), 2) == expected
    assert held["most"] == 1


def test_signed_sum_refuses_missing_and_repeated_structures():
    verts, edges, rot = _torus(4)
    pairs = list(ht.iter_kasteleyn_orient_genus_g(verts, edges, rot, 1))
    with pytest.raises(ValueError, match="not supplied"):
        holant_genus_g(iter(pairs[:3]), 1)
    with pytest.raises(ValueError, match="more than once"):
        holant_genus_g(iter(pairs + pairs[:1]), 1)
    with pytest.raises(ValueError, match="not one of"):
        holant_genus_g(iter([((0, 0, 0, 0), pairs[0][1])]), 1)
    assert holant_genus_g(iter(pairs), 1) == holant_genus_g(dict(pairs), 1) == 272


def test_iterator_for_a_flat_network_and_for_a_bad_genus():
    verts, edges, rot = _grid(2, 3)
    pairs = list(ht.iter_kasteleyn_orient_genus_g(verts, edges, rot, 0,
                                                  positive=True))
    assert len(pairs) == 1 and pairs[0][0] == ()
    assert holant_genus_g(iter(pairs), 0) == 3
    with pytest.raises(ValueError):
        ht.iter_kasteleyn_orient_genus_g(verts, edges, rot, -1)


def test_alignment_does_not_use_the_rational_pfaffian_on_large_matrices(monkeypatch):
    """The 4^g Pfaffians of the alignment were taken in exact rationals, and
    took nearly all the time of the call. They now go by the modular
    routine."""
    import holant_tools.holant as holant_module
    real = holant_module.pfaffian
    calls = []

    def watched(M, *args, **kwargs):
        calls.append(Matrix(M).shape[0])
        return real(M, *args, **kwargs)

    monkeypatch.setattr(holant_module, "pfaffian", watched)
    # A prism over an 8-cycle: 16 points, three lines at each. Drawn at
    # random until the drawing needs two handles.
    edges = ([(i, (i + 1) % 8) for i in range(8)]
             + [(8 + i, 8 + (i + 1) % 8) for i in range(8)]
             + [(i, 8 + i) for i in range(8)])
    rng = random.Random(16)
    rot = _random_rotation(16, edges, rng)
    while genus_from_rotation_system(rot).genus != 2:
        rot = _random_rotation(16, edges, rng)
    verts = list(range(16))
    matrices = kasteleyn_orient_genus_g(verts, edges, rot, 2)
    assert len(matrices) == 16
    assert [n for n in calls if n >= 16] == []
    monkeypatch.undo()
    assert holant_genus_g(matrices, 2) == _listing(verts, edges)


# ---------------------------------------------------------------------------
# The network with nothing in it
# ---------------------------------------------------------------------------

def test_empty_network_is_flat():
    r = genus_from_rotation_system({})
    assert r.genus == 0
    assert (r.num_vertices, r.num_edges, r.num_faces) == (0, 0, 1)
    assert homology_generators({}).cycles == []
    assert symplectic_basis({}).cycles == []


def test_single_point_is_flat():
    r = genus_from_rotation_system({"a": []})
    assert r.genus == 0
    assert (r.num_vertices, r.num_edges, r.num_faces) == (1, 0, 1)
    assert r.euler_characteristic == 2


def test_orientation_of_a_network_with_no_lines():
    K = kasteleyn_orient([], [], {})
    assert K.shape == (0, 0)
    assert holant_planar(K) == 1                  # the empty matching
    assert holant_genus_g(kasteleyn_orient_genus_g([], [], {}, 0), 0) == 1
    one = kasteleyn_orient(["a"], [], {"a": []})
    assert one.shape == (1, 1) and holant_planar(one) == 0
    assert perfect_matching_count_brute_force([], []) == 1
