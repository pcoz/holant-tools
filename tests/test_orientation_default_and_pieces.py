"""The default sign of `kasteleyn_orient`, networks in several pieces, and
what the package needs installed.

Counts are checked against a listing of every perfect matching, made here
by a routine that shares no code with the library.
"""

import os
import random
import subprocess
import sys

import pytest

from holant_tools import (
    base_kasteleyn_orientation_genus_g,
    exact_planar_pfaffian,
    holant_genus_g,
    holant_planar,
    iter_kasteleyn_orient_genus_g,
    kasteleyn_orient,
    kasteleyn_orient_genus_g,
    pfaffian,
)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _listing(vertices, edges, weights=None):
    """The sum over perfect matchings of the product of the weights of the
    edges used (1 for an edge with no weight). Plain recursion."""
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
                total += w * go([x for x in free[1:] if x != u])
        return total

    return go(list(vertices))


def _cycle(names):
    names = list(names)
    n = len(names)
    edges = [(names[i], names[(i + 1) % n]) for i in range(n)]
    rot = {names[i]: [names[(i + 1) % n], names[(i - 1) % n]] for i in range(n)}
    return names, edges, rot


def _grid(h, w, tag="g"):
    def label(i, j):
        return (tag, i, j)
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


def _torus(n, tag="t"):
    def label(i, j):
        return (tag, i, j)
    rot, edges = {}, []
    for i in range(n):
        for j in range(n):
            rot[label(i, j)] = [label(i, (j + 1) % n), label((i + 1) % n, j),
                                label(i, (j - 1) % n), label((i - 1) % n, j)]
            edges.append((label(i, j), label(i, (j + 1) % n)))
            edges.append((label(i, j), label((i + 1) % n, j)))
    return list(rot), edges, rot


def _join(*parts):
    verts, edges, rot = [], [], {}
    for v, e, r in parts:
        verts += v
        edges += e
        rot.update(r)
    return verts, edges, rot


PIECES = {
    "two 4-cycles": _join(_cycle([1, 2, 3, 4]), _cycle([5, 6, 7, 8])),
    "4-cycle and 6-cycle": _join(_cycle("abcd"), _cycle("uvwxyz")),
    "two grids": _join(_grid(2, 2, "g"), _grid(2, 3, "h")),
    "three grids": _join(_grid(2, 3, "p"), _grid(2, 2, "q"), _grid(4, 4, "r")),
    "three single lines": (
        list("abcdef"), [("a", "b"), ("c", "d"), ("e", "f")],
        {"a": ["b"], "b": ["a"], "c": ["d"], "d": ["c"], "e": ["f"], "f": ["e"]}),
    "grid and a point alone": _join(_grid(3, 4, "g"), (["alone"], [], {"alone": []})),
    "grid and an odd cycle": _join(_grid(2, 2, "g"), _cycle("xyz")),
}


# ---------------------------------------------------------------------------
# The default sign
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("h, w, count", [
    (2, 2, 2), (2, 3, 3), (3, 4, 11), (4, 4, 36), (6, 6, 6728), (8, 8, 12988816),
])
def test_default_gives_the_count_itself(h, w, count):
    """No `abs`, no keyword: the Pfaffian is the number of perfect
    matchings."""
    verts, edges, rot = _grid(h, w)
    K = kasteleyn_orient(verts, edges, rot)
    assert holant_planar(K) == count
    assert exact_planar_pfaffian(K) == count
    if h * w <= 16:
        assert count == _listing(verts, edges)


def test_default_does_not_depend_on_the_order_of_vertices_or_edges():
    verts, edges, rot = _grid(4, 4)
    rng = random.Random(1)
    for _ in range(8):
        v, e = verts[:], edges[:]
        rng.shuffle(v)
        rng.shuffle(e)
        assert holant_planar(kasteleyn_orient(v, e, rot)) == 36


_SEED_SCRIPT = r"""
from holant_tools import kasteleyn_orient, pfaffian
def grid(h, w):
    L = lambda i, j: "place %d/%d" % (i, j)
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
for h, w in ((2, 3), (3, 4), (2, 6)):
    v, e, r = grid(h, w)
    K = kasteleyn_orient(v, e, r)
    print(h, w, pfaffian(K), list(K))
v, e, r = grid(2, 6)
print("weighted", pfaffian(kasteleyn_orient(v, e, r, weights={e[0]: 5, e[3]: -2})))
"""


def test_the_same_call_gives_one_value_under_several_hash_seeds():
    """String labels hash differently in each run of Python. The call, as
    it comes, must give the same matrix and the same value in every run."""
    outputs = []
    for seed in ("0", "1", "2", "3", "4"):
        env = dict(os.environ)
        env["PYTHONHASHSEED"] = seed
        env["PYTHONPATH"] = ROOT + os.pathsep + env.get("PYTHONPATH", "")
        done = subprocess.run(
            [sys.executable, "-B", "-c", _SEED_SCRIPT],
            capture_output=True, text=True, env=env, cwd=ROOT,
        )
        assert done.returncode == 0, done.stderr
        outputs.append(done.stdout)
    assert len(set(outputs)) == 1
    lines = outputs[0].splitlines()
    assert lines[0].startswith("2 3 3 ")
    assert lines[1].startswith("3 4 11 ")
    assert lines[2].startswith("2 6 13 ")


def test_positive_false_gives_the_size_and_skips_the_search_for_a_matching(monkeypatch):
    import holant_tools.kasteleyn as kasteleyn_module
    calls = []
    real = kasteleyn_module._perfect_matching_by_index

    def watched(n, adj):
        calls.append(n)
        return real(n, adj)

    monkeypatch.setattr(kasteleyn_module, "_perfect_matching_by_index", watched)
    verts, edges, rot = _grid(4, 4)
    K = kasteleyn_orient(verts, edges, rot, positive=False)
    assert calls == []
    assert abs(holant_planar(K)) == 36
    kasteleyn_orient(verts, edges, rot)
    assert calls == [16]


# ---------------------------------------------------------------------------
# Networks in several pieces
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("name", sorted(PIECES))
def test_pieces_give_the_count_of_the_whole(name):
    """The pieces are oriented one by one. The Pfaffian of the whole is
    the product of the pieces' counts, whatever the order of the vertices."""
    verts, edges, rot = PIECES[name]
    count = _listing(verts, edges)
    rng = random.Random(name)
    for trial in range(5):
        order = verts[:]
        if trial:
            rng.shuffle(order)
        K = kasteleyn_orient(order, edges, rot)
        assert K.T == -K
        assert holant_planar(K) == count
        assert abs(holant_planar(kasteleyn_orient(order, edges, rot, positive=False))) == count


def test_pieces_with_weights_of_mixed_sign():
    rng = random.Random(2)
    for name in ("two 4-cycles", "two grids", "three single lines"):
        verts, edges, rot = PIECES[name]
        for _ in range(4):
            weights = {e: rng.choice([-3, -2, -1, 1, 2, 3, 5]) for e in edges}
            order = verts[:]
            rng.shuffle(order)
            K = kasteleyn_orient(order, edges, rot, weights=weights)
            assert pfaffian(K) == _listing(order, edges, weights)


def test_pieces_through_the_surface_call_with_genus_zero():
    verts, edges, rot = PIECES["two grids"]
    matrices = kasteleyn_orient_genus_g(verts, edges, rot, 0)
    assert holant_genus_g(matrices, 0) == _listing(verts, edges) == 6


def test_outer_face_index_is_for_one_piece():
    verts, edges, rot = PIECES["two 4-cycles"]
    with pytest.raises(ValueError, match="one piece"):
        kasteleyn_orient(verts, edges, rot, outer_face_index=0)
    v, e, r = _grid(3, 4)
    for index in range(7):
        assert holant_planar(kasteleyn_orient(v, e, r, outer_face_index=index)) == 11


def test_surfaces_with_handles_refuse_several_pieces_plainly():
    """Two separate tori. The calls for handles take one piece only and
    say so; they do not raise from deep inside."""
    verts, edges, rot = _join(_torus(4, "s"), _torus(4, "t"))
    with pytest.raises(ValueError, match="pieces"):
        kasteleyn_orient_genus_g(verts, edges, rot, 1)
    with pytest.raises(ValueError, match="pieces"):
        iter_kasteleyn_orient_genus_g(verts, edges, rot, 2)
    with pytest.raises(ValueError, match="pieces"):
        base_kasteleyn_orientation_genus_g(verts, edges, rot)
    one = _torus(4)
    assert holant_genus_g(kasteleyn_orient_genus_g(*one, 1), 1) == 272


# ---------------------------------------------------------------------------
# What must be installed
# ---------------------------------------------------------------------------

def test_numpy_is_a_declared_dependency():
    """`holant_planar` sends whole-number matrices of 16 points or more to
    a routine that needs numpy, so numpy must be declared."""
    tomllib = pytest.importorskip("tomllib")
    with open(os.path.join(ROOT, "pyproject.toml"), "rb") as handle:
        project = tomllib.load(handle)["project"]
    names = [d.split()[0].split(">")[0].split("=")[0].lower()
             for d in project["dependencies"]]
    assert "sympy" in names and "numpy" in names
    assert "scipy" not in names


def test_sparse_routine_says_plainly_when_scipy_is_missing(monkeypatch):
    """Runs whether or not SciPy is installed: SciPy is hidden for the
    test, so where it is truly absent the test sees the same thing."""
    from holant_tools import fast_planar_pfaffian_sparse
    verts, edges, rot = _grid(8, 8)
    K = kasteleyn_orient(verts, edges, rot)
    for name in ("scipy", "scipy.sparse", "scipy.sparse.linalg"):
        monkeypatch.setitem(sys.modules, name, None)
    with pytest.raises(ImportError, match="pip install scipy"):
        fast_planar_pfaffian_sparse(K, verts, edges)
    # the exact routine needs no scipy
    assert exact_planar_pfaffian(K) == 12988816


def test_sparse_routine_works_where_scipy_is_installed():
    pytest.importorskip("scipy")
    from holant_tools import fast_planar_pfaffian_sparse
    verts, edges, rot = _grid(8, 8)
    K = kasteleyn_orient(verts, edges, rot)
    assert fast_planar_pfaffian_sparse(K, verts, edges) == 12988816
