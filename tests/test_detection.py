"""Tests for the structured-pattern matched detector (`MatchgateFamilyDetector`).

Coverage:
  - the three scoring paths agree (numeric `score`, exact symbolic `score_exact`,
    brute-force `score_by_enumeration`) -- the correctness anchor;
  - `on_grid` builds the right perfect-matching family (4x4 grid has 36);
  - `template` deposits the edge amplitudes on both endpoints;
  - the core claim: over a distinguishable (signed-amplitude) family, the
    family detector beats both a single fixed-template matched filter and a
    shape-blind energy detector.

The exact / enumeration paths use sympy only, so they run in the sympy-only
smoke job; the numeric paths are guarded by `pytest.importorskip("numpy")`.
"""

import math

import pytest

from holant_tools import MatchgateFamilyDetector


def test_scoring_paths_agree_exact_and_enumeration():
    det = MatchgateFamilyDetector.on_grid(2, 3)        # 6 vertices, 3 matchings
    x = [0.5, -0.3, 0.2, -0.1, 0.4, -0.2]
    assert abs(det.score_exact(x) - det.score_by_enumeration(x)) < 1e-9


def test_numeric_score_agrees():
    np = pytest.importorskip("numpy")
    det = MatchgateFamilyDetector.on_grid(2, 4)        # 8 vertices
    rng = np.random.default_rng(0)
    for _ in range(5):
        x = rng.normal(size=det.n)
        assert abs(det.score(x) - det.score_by_enumeration(x)) < 1e-8


def test_on_grid_matching_count():
    det = MatchgateFamilyDetector.on_grid(4, 4)        # 4x4 planar grid
    assert len(det.perfect_matchings) == 36


def test_template_deposits_amplitudes():
    det = MatchgateFamilyDetector.on_grid(2, 2)        # 4-cycle, 4 edges, 2 matchings
    m = det.perfect_matchings[0]
    t = det.template(m)
    # every vertex is covered exactly once -> nonzero template entry everywhere
    assert all(abs(v) > 0 for v in t)
    # template entry at a vertex equals the amplitude of its matched edge (=1)
    assert all(abs(v - 1.0) < 1e-12 for v in t)


def test_beta_scaling_monotone():
    det = MatchgateFamilyDetector.on_grid(2, 3, beta=2.0)
    x = [1.0, 0.0, 0.0, 0.0, 0.0, 1.0]
    # a stronger observation aligned with the pulses raises the score
    assert det.score_by_enumeration(x) > det.score_by_enumeration([0.0] * det.n)


def _auc(scores, labels):
    pos = [s for s, l in zip(scores, labels) if l == 1]
    neg = [s for s, l in zip(scores, labels) if l == 0]
    wins = 0.0
    for p in pos:
        for q in neg:
            wins += 1.0 if p > q else (0.5 if p == q else 0.0)
    return wins / (len(pos) * len(neg))


def test_family_beats_single_template_and_energy():
    np = pytest.importorskip("numpy")
    rng = np.random.default_rng(1)
    # signed amplitudes -> distinguishable family members
    det = MatchgateFamilyDetector.on_grid(4, 4)
    det.amplitudes = list(rng.uniform(-1.5, 1.5, size=len(det.edges)))
    matchings = det.perfect_matchings
    m0 = matchings[0]                       # the single-template detector's guess
    t0 = np.array(det.template(m0))

    a_sig = 0.45
    holant, single, energy, labels = [], [], [], []
    for _ in range(160):
        present = rng.random() < 0.5
        x = rng.normal(0, 1.0, size=det.n)
        if present:
            mstar = matchings[rng.integers(len(matchings))]
            x = x + a_sig * np.array(det.template(mstar))
        labels.append(int(present))
        holant.append(det.score(x))
        single.append(float(x @ t0))
        energy.append(float(x @ x))

    auc_h = _auc(holant, labels)
    auc_s = _auc(single, labels)
    auc_e = _auc(energy, labels)
    assert auc_h > 0.65            # the family detector actually detects
    assert auc_h > auc_s + 0.05    # ... beats betting on one member
    assert auc_h > auc_e + 0.05    # ... and beats the shape-blind energy detector
