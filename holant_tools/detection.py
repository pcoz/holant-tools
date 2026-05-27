r"""Structured-pattern matched detection -- "information filtering" via the Holant kernel.

This module turns the planar-Pfaffian kernel into a **generalised matched
filter**: a polynomial-time detector for the question

    "does this noisy observation contain SOME member of a (possibly
     exponentially large) structured signal family?"

## The idea

A classical matched filter detects a *single* known waveform by correlation.
But often the target is known only up to a *structured family* of templates --
a code's codewords, a periodic signal of unknown phase, a spatially-structured
pattern. Detecting "is *any* member present?" with classical tools needs a
matched-filter *bank* with one filter per template -- exponentially many.

If the family is the set of **perfect matchings of a planar graph**, the optimal
detector is computed by a *single* Pfaffian. Let member matching $m$ define a
template $t_m$: a matched edge $e=(u,v)$ deposits a known pulse amplitude $a_e$
on both endpoints, so $t_m[i] = a_{e(i)}$ (the amplitude of the unique matched
edge at vertex $i$). For an equiprobable family in Gaussian noise the
Bayes-optimal detection statistic is the marginal log-likelihood ratio

    score(x) = log Z(x),   Z(x) = sum_m exp(beta * <x, t_m>).

Because $\langle x, t_m\rangle = \sum_{e\in m} a_e (x_u + x_v)$ factorises over
edges,

    Z(x) = sum_m prod_{e in m} w_e(x),   w_e(x) = exp(beta * a_e * (x_u + x_v)),

which is a **weighted planar perfect-matching sum = |Pf(Kasteleyn-oriented
weighted matrix)|** -- computed in polynomial time by FKT, where a matched-filter
bank would be exponential. `score` returns $\log Z(x)$ in the numerically stable
log-domain (half the log-abs-determinant); `score_exact` reproduces it via the
exact symbolic Pfaffian for verification on small graphs.

## When this beats classical detection (and when it does not)

It beats classical methods when **all** of:
  1. the target is *some member* of an exponentially-large family (not one fixed
     waveform -- for a single template use a classical matched filter);
  2. members are *distinguishable* (low mutual overlap -- e.g. signed / coded
     amplitudes; if every member looks alike, one filter already suffices);
  3. the family is **planar-matching structured** (or holographically reducible
     to it -- decide that with `srp_solve` / `hardness_candidate`).

If the family is non-planar / dense, there is no edge; use a classical filter,
a junction tree (bounded treewidth), or an approximate method.

## Applications

**Free-fermion / quantum.** Certifying / detecting **free-fermion (matchgate) structure** in
quantum-measurement data: the family of Gaussian fermionic configurations is
matchgate-native (cf. `free_fermion`), and the Pfaffian evidence is the natural
detection statistic.

**Signal processing.** Weak **structured-signal detection on planar / spatial sensor
arrays** -- a faint signal of known structured shape but unknown member, on a
grid of sensors, pulled from deep noise by coherently summing the matched
response over the whole structured family (e.g. a periodic / coded spatial
pattern on a utility, seismic, or antenna array laid out as a planar lattice).

## Scope and honest gaps

- Perfect-matching (dimer) families on planar graphs only. General matchgate
  families that need a holographic change of basis/field are *decided* by
  `srp_solve_multi_chart` / `hardness_candidate`; this module assumes the family
  is already in dimer form.
- The numeric `score` needs NumPy; `score_exact` / `score_by_enumeration` do not.
- For a single fixed template, or for small families, a plain matched filter /
  filter bank is simpler and equivalent -- the win here is purely the
  polynomial-time sum over an *exponentially large* family.
"""
from __future__ import annotations

import math
from typing import Any, List, Optional, Sequence, Tuple

import sympy as sp

try:  # numeric fast path is optional
    import numpy as np
except ImportError:  # pragma: no cover
    np = None

from .kasteleyn import kasteleyn_orient
from .holant import pfaffian

__all__ = ["MatchgateFamilyDetector"]


def _enumerate_perfect_matchings(
    vertices: Sequence[Any], edge_ij: Sequence[Tuple[int, int]]
) -> List[Tuple[int, ...]]:
    """All perfect matchings as tuples of edge indices (recursive; small graphs)."""
    n = len(vertices)
    adj: List[List[Tuple[int, int]]] = [[] for _ in range(n)]
    for ei, (i, j) in enumerate(edge_ij):
        adj[i].append((j, ei))
        adj[j].append((i, ei))
    matchings: List[Tuple[int, ...]] = []

    def rec(unmatched: List[int], chosen: List[int]) -> None:
        if not unmatched:
            matchings.append(tuple(chosen))
            return
        u = unmatched[0]
        rest = unmatched[1:]
        for (w, ei) in adj[u]:
            if w in rest:
                rec([v for v in rest if v != w], chosen + [ei])

    rec(list(range(n)), [])
    return matchings


class MatchgateFamilyDetector:
    """Generalised matched filter over a planar perfect-matching signal family.

    Args:
        vertices: sequence of vertex labels (their order fixes matrix indices).
        edges: list of (u, v) undirected edges.
        rotation_system: dict vertex -> CCW-ordered neighbour list (a planar
            embedding), as required by `kasteleyn_orient`.
        amplitudes: per-edge pulse amplitudes a_e (the *known* signal shape); one
            per edge, in the order of `edges`. Defaults to all-ones. Use signed
            amplitudes to make family members distinguishable.
        beta: inverse-temperature / detector sharpness (default 1.0).

    The detector is built once (one Kasteleyn orientation); scoring an
    observation is a single Pfaffian.
    """

    def __init__(
        self,
        vertices: Sequence[Any],
        edges: Sequence[Tuple[Any, Any]],
        rotation_system: dict,
        amplitudes: Optional[Sequence[float]] = None,
        beta: float = 1.0,
    ) -> None:
        self.vertices = list(vertices)
        self.edges = list(edges)
        self.n = len(self.vertices)
        self.beta = float(beta)
        self._idx = {v: i for i, v in enumerate(self.vertices)}

        if amplitudes is None:
            amplitudes = [1.0] * len(self.edges)
        if len(amplitudes) != len(self.edges):
            raise ValueError("amplitudes must have exactly one entry per edge")
        self.amplitudes = [float(a) for a in amplitudes]

        # The FKT kernel: a Kasteleyn orientation of the planar graph, built once.
        self._orient = kasteleyn_orient(self.vertices, self.edges, rotation_system)
        self._edge_ij: List[Tuple[int, int]] = [
            (self._idx[u], self._idx[v]) for (u, v) in self.edges
        ]
        self._edge_sign: List[float] = [
            float(self._orient[i, j]) for (i, j) in self._edge_ij
        ]
        if np is not None:
            self._orient_np = np.array(self._orient.tolist(), dtype=float)
        else:  # pragma: no cover
            self._orient_np = None
        self._matchings: Optional[List[Tuple[int, ...]]] = None

    # -- helpers ----------------------------------------------------------
    def _obs_vector(self, observation: Sequence[float]) -> List[float]:
        x = list(observation)
        if len(x) != self.n:
            raise ValueError(f"observation must have length n = {self.n}")
        return [float(v) for v in x]

    def _edge_weight(self, x: Sequence[float], ei: int) -> float:
        i, j = self._edge_ij[ei]
        return math.exp(self.beta * self.amplitudes[ei] * (x[i] + x[j]))

    @property
    def perfect_matchings(self) -> List[Tuple[int, ...]]:
        """All perfect matchings (edge-index tuples). Exponential; small graphs."""
        if self._matchings is None:
            self._matchings = _enumerate_perfect_matchings(self.vertices, self._edge_ij)
        return self._matchings

    def template(self, matching: Sequence[int]) -> List[float]:
        """The template vector t_m for a matching given as a list of edge indices."""
        t = [0.0] * self.n
        for ei in matching:
            i, j = self._edge_ij[ei]
            t[i] += self.amplitudes[ei]
            t[j] += self.amplitudes[ei]
        return t

    # -- scoring ----------------------------------------------------------
    def score(self, observation: Sequence[float]) -> float:
        """log Z(x): matched-filter score over the whole family, one Pfaffian.

        Computed as 0.5 * log|det(weighted Kasteleyn)| in the numerically stable
        log-domain (det = Pf^2, and the all-positive edge weights make
        |Pf| = the weighted perfect-matching sum). Requires NumPy.
        """
        if np is None:  # pragma: no cover
            raise RuntimeError("score() needs NumPy; use score_exact() without it")
        x = self._obs_vector(observation)
        M = self._orient_np.copy()
        for ei, (i, j) in enumerate(self._edge_ij):
            w = self._edge_weight(x, ei) * self._edge_sign[ei]
            M[i, j] = w
            M[j, i] = -w
        sign, logabsdet = np.linalg.slogdet(M)
        return 0.5 * float(logabsdet)

    def scores(self, observations: Sequence[Sequence[float]]) -> "np.ndarray":
        """Vectorised `score` over a batch of observations (rows)."""
        if np is None:  # pragma: no cover
            raise RuntimeError("scores() needs NumPy")
        return np.array([self.score(x) for x in observations])

    def score_exact(self, observation: Sequence[float]) -> float:
        """log Z(x) via the exact symbolic Pfaffian (`holant_tools.pfaffian`).

        Matches `score` to machine precision; intended for verification and for
        environments without NumPy. Small graphs only.
        """
        x = self._obs_vector(observation)
        Mw = sp.zeros(self.n, self.n)
        for ei, (i, j) in enumerate(self._edge_ij):
            w = self._edge_sign[ei] * sp.exp(
                self.beta * self.amplitudes[ei] * (x[i] + x[j])
            )
            Mw[i, j] = w
            Mw[j, i] = -w
        return float(sp.log(sp.Abs(pfaffian(Mw))))

    def score_by_enumeration(self, observation: Sequence[float]) -> float:
        """log Z(x) by explicit summation over all perfect matchings.

        The ground-truth reference (exponential; small graphs only).
        """
        x = self._obs_vector(observation)
        w = [self._edge_weight(x, ei) for ei in range(len(self.edges))]
        total = 0.0
        for m in self.perfect_matchings:
            prod = 1.0
            for ei in m:
                prod *= w[ei]
            total += prod
        return math.log(total)

    # -- convenience constructor -----------------------------------------
    @classmethod
    def on_grid(
        cls,
        rows: int,
        cols: int,
        amplitudes: Optional[Sequence[float]] = None,
        beta: float = 1.0,
    ) -> "MatchgateFamilyDetector":
        """Detector for the perfect-matching family on an R x C planar grid."""
        verts = [(r, c) for r in range(rows) for c in range(cols)]
        vset = set(verts)
        edges: List[Tuple[Any, Any]] = []
        for (r, c) in verts:
            if c + 1 < cols:
                edges.append(((r, c), (r, c + 1)))
            if r + 1 < rows:
                edges.append(((r, c), (r + 1, c)))
        rot = {}
        for (r, c) in verts:
            cand = [(r, c + 1), (r - 1, c), (r, c - 1), (r + 1, c)]  # CCW: R,U,L,D
            rot[(r, c)] = [v for v in cand if v in vset]
        return cls(verts, edges, rot, amplitudes=amplitudes, beta=beta)
