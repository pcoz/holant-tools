# Changelog

All notable changes to `holant-tools`.

## [0.10.0] — 2026-12-24 (the chance of each place and the ratio of two totals; example 25)

### Added

- **The chance of each place, and a detection score**, in `holant_tools.pair_network` (roadmap item 9):
  - `pair_network_short_side_place_chances(network, pair_weights, place_weights=None, *, order=None, max_width=20)`: the exact chance that each place is 1, for every place at once, as fractions. The table of the sum along the short side is carried once forward and once back. As measured it takes two to four times one total on grids with short weights, and more with weights of many digits; it needs more memory than a total. A total of zero raises `ValueError`.
  - `pair_network_short_side_total_ratio(network, pair_weights, place_weights, reference_weights, *, order=None, max_width=20)`: the exact ratio of the totals under two sets of place weights. With the weights that readings give set against the weights of no signal, it is the evidence that a signal that persists is present.
  - Both take the networks, weights and orders of `pair_network_short_side_total` and refuse what it refuses, in the same words.
- **`examples/25-a-weak-signal-that-persists/`**: a weak excess found in a noisy series and located in a row of six sensors, with the detection score set beside three rules of thumb.
- **The guide**: section 3.12 covers the two calls; two rows in the cheat sheet; appendix entry A.25.

## [0.9.0] — 2026-12-24 (the exact sum along the short side; examples 22 to 24)

### Added

- **The exact sum along the short side of a network of two-valued places joined in pairs**, in `holant_tools.pair_network` (roadmap item 7):
  - `pair_network_short_side_total(network, pair_weights, place_weights=None, *, order=None, max_width=20)`: the exact total, as a `Fraction`, by taking the places one at a time and carrying a table over the values of the places that still have a neighbour to come. It puts no condition on the drawing and takes weights on every place. The network is a rotation system or a plain list of pairs.
  - `pair_network_short_side_sum_distribution(network, pair_weights, amounts, place_weights=None, *, order=None, max_width=20)`: the exact distribution of a sum over the places, by the same method, with amounts on any place.
  - The order is the caller's (`order=`) or the best of a few the library tries. The cost doubles with each place carried at once. Both calls raise `ValueError`, stating the width, the size of the table and the entries the sum would visit, when the order carries more than `max_width` places. The default of 20 (`SHORT_SIDE_MAX_WIDTH`) is a measured figure: a 19 by 19 grid with weights on every place took 48 seconds and 340 MB on one laptop.
  - Weights below zero are taken by these two calls. The matching route still refuses them.
  - Checked against listings of every pattern, against the matching route where both apply, and on networks with no flat drawing.
- **`PairNetworkRoute.short_side_order`**: the order `pair_network_route` found for the sum along the short side, which the new calls follow when given none. `short_side_width` is the width they then work at.
- **`examples/24-sum-along-the-short-side/`**: a map with odds on every site totalled exactly, the distribution of how many sites are down, a map with no flat drawing, a 6 by 200 map, and the refusal of a 30 by 30 map.
- **The guide**: section 3.12 covers the sum along the short side and has a table of which route to use; three rows in the cheat sheet; appendix entry A.24.
- **`examples/22-weighted-matchings/`**: the tilings of a board by dominoes, with `find_perfect_matching`, `weights=` and `positive=` on `kasteleyn_orient`, a network in two pieces, and the refusal of a drawing that is not flat.
- **`examples/23-surfaces-one-matrix-at-a-time/`**: a board joined round, with `iter_kasteleyn_orient_genus_g`, weights on a surface, and `dual_cocycles`.
- **`examples/README.md`**: the index table now lists every example, 1 to 23, and a reading order for matchings and pairwise models.
- **The guide**: `HardnessReport.realizable_over_q_bar` and `.finite_fields_only` in section 4.2, three rows in the cheat sheet, and appendix entries A.22 and A.23.
- **Tests** that run examples 21, 22 and 23 and check their figures.

### Changed

- `pair_network_route` names `pair_network_short_side_total` in its sentences and says whether `max_width` would have to be raised. It no longer says that the library lacks a sum along the short side.
- `ROADMAP.md`: items 1 to 4 are marked as released in 0.8.0. Item 7 is accepted, and is released here.

## [0.8.0] — 2026-12-24 (correctness of the Pfaffian and surface routines; pair networks)

**Correctness release, with new calls.** Releases up to 0.7.4 could return a wrong
count without warning: from `exact_planar_pfaffian` for a result over about 358
binary places, and from the surface routines for most embeddings on two or more
handles and for some on one. Results could also differ between two runs of Python
on the same input. All of these are mended, and every result is now the same on
every run. The release also adds exact totals and distributions for networks of
two-valued places joined in pairs. Several calls now refuse input they used to
answer wrongly, and the matrix `kasteleyn_orient` returns has changed; read
"Changed" before upgrading.

### Fixed

- **`exact_planar_pfaffian` returned a wrong whole number, without warning, for results over about 358 binary places.** It rebuilt the result from 12 fixed primes and never checked that the result fit. `holant_planar` and `holant_genus_g` passed the wrong number on. The number of primes is now chosen from a bound on the result computed from the matrix (Hadamard's inequality on det = Pf²), so the result is exact whatever its size.
- **`exact_planar_pfaffian` raised `OverflowError` for an entry of 64 binary places or more.** Entries of any size are now taken.
- **`kasteleyn_orient_genus_g` with `holant_genus_g` returned a wrong count, without warning, for most embeddings on two or more handles.** `symplectic_basis` reported a symplectic intersection matrix while returning cycles that had not been summed to match. On random embeddings of small graphs 216 of 246 results were wrong. The basis is now built correctly for every genus, and the pipeline is tested against brute-force counts on random embeddings of one to five handles.
- **On one handle `kasteleyn_orient_genus_g` raised `NotImplementedError` for most embeddings, and for some returned a wrong count without warning.** It refused graphs in which two crossing cycles must share an edge, cubic graphs among them. Where it answered, it assumed its base orientation carried the label (0, 0), which is not so in general, and with string labels the answer depended on the hash seed of the run: the 4×4 torus with labels `'site-0'` to `'site-15'` gave −128 under `PYTHONHASHSEED=7`; the count is 272. One handle now goes by the same construction as two or more.
- **`intersection_number_mod_2` returned 0 for cycles that share an edge and cross.** It now applies the rule that is right for shared edges.
- **Results could differ between two runs of Python** on the same input with string labels. For `holant_planar(kasteleyn_orient(...))` the sign differed. On surfaces the size differed as well: one embedding of the Petersen graph on two handles gave −6, 4, 4, −4 and 6 under five hash seeds. Every result is now the same on every run. See "Changed".
- **`kasteleyn_orient` returned a matrix for a drawing that is not planar**, and its Pfaffian was not the count: 256 for the 4×4 torus grid, which has 272 perfect matchings. `kasteleyn_orient_genus_g(..., genus=0)` did the same. Each piece is now checked by Euler's formula and a drawing that needs handles raises `ValueError` naming the genus. `kasteleyn_orient_genus_g` raises `ValueError` whenever the `genus` given is not the drawing's.
- **`kasteleyn_orient` raised `RuntimeError` on most graphs in two or more pieces.** It now orients each piece by itself.
- **`exact_planar_pfaffian` silently truncated entries that are not whole numbers** (1.5 became 1) and returned a wrong number. It now raises `ValueError`.
- **`exact_planar_pfaffian` silently overflowed for a modulus over about 2^31.5 passed in `primes`.** A modulus over 3037000500, a modulus that is not prime, and a repeated modulus now raise `ValueError`.
- **A false `bound` passed to `exact_planar_pfaffian` produced a wrong number.** The bound is now checked against the exact result and never used to choose the primes.
- **`genus_from_rotation_system({})` returned genus 1.** A network with no edges is now reported as planar, and `kasteleyn_orient` returns a zero matrix for it.
- **`hardness_candidate` said "the polynomial-time matchgate route applies" for a family realisable over a finite field only.** The note, the `repr` and the CLI verdict now say that the route gives the count modulo that prime only.
- **Documentation.** `exact_planar_pfaffian` was described as using sparse LU, a separator and a Schur complement; it is dense elimination modulo each prime. Docstrings that called the one-handle and higher-genus constructions "not implemented" are corrected. The applications guide no longer calls the outage-size distribution of a planar model tractable without qualification.

### Changed

- **`kasteleyn_orient` now returns a sign-normalised matrix by default** (`positive=True`). Every perfect matching counts with a plus sign, so `holant_planar(K)` is the count itself and the weighted count keeps its own sign. The matrix is the same on every run. The sign is read from one perfect matching, found by the new `find_perfect_matching`; no Pfaffian is evaluated. The cost is small: on a 40×40 grid (1,600 vertices) the call takes 0.07 s against 0.06 s before. Pass `positive=False` to skip the search and get the count up to a sign that may differ between runs. Code that took `abs` of the result is unaffected.
- **The matrix `kasteleyn_orient` returns for a given input is not the one it returned before**, even where the old sign was plus: other edges are turned. **Faces are numbered in the order of the edges as given**, so `outer_face_index=k`, and `root_face_index=k` of `base_kasteleyn_orientation_genus_g`, name a different face than before. `BaseKasteleynOrientation.faces` and `genus_from_rotation_system(...).face_cycles` come in a different order.
- **For one handle or more, `kasteleyn_orient_genus_g` always returns sign-normalised matrices**: `holant_genus_g` of them is the count itself.
- **`kasteleyn_orient_genus_g` is about ten times faster on large graphs.** The 4^g Pfaffians of its alignment step are taken by the modular routine.
- **`exact_planar_pfaffian`:** a matrix that is not square or not skew-symmetric raises `ValueError`. Primes passed by the caller that are too few for the bound on the result raise `ValueError`; that includes a single prime passed to get a residue. sympy's nan and infinities raise `ValueError` (they raised `TypeError`). A `bound` that is negative or not whole raises `ValueError`. A true `bound` no longer makes the call faster. With the default primes, fewer than 12 are used where the bound allows.
- **`holant_genus_g`** chooses the fast path matrix by matrix. Before, one small or fractional matrix sent all of them to the exact rational path.
- **`homology_generators` and `symplectic_basis`** find their cycles in the order the rotation system is given, so the same input gives the same cycles on every run. The basis returned for a given graph may differ from the one returned before. `symplectic_basis(...).cycles` may hold edge sets beside walks, and its `intersection_matrix` is that of the cycles returned. It no longer raises `NotImplementedError`; it raises `RuntimeError` for an input that is not a cellular embedding. `intersection_matrix` and `poincare_dual_cocycle` follow the corrected `intersection_number_mod_2`.
- **`kasteleyn_orient_genus_g` (one handle or more) and `base_kasteleyn_orientation_genus_g`** raise `ValueError` for a graph in several pieces. `kasteleyn_orient(..., outer_face_index=k)` raises `ValueError` for a graph in several pieces. A wrong `genus` of one or more raises `ValueError` where it raised `RuntimeError`.
- **Weights.** One rule in `kasteleyn_orient`, `kasteleyn_orient_genus_g`, its iterator, `perfect_matching_count_brute_force` and the pair-network calls (it does not cover the detector's amplitudes or the tropical costs, which are floating-point by design). Whole numbers and fractions are taken exactly. A float of any kind (Python, numpy, sympy) is taken as the exact value it stores, with an `InexactInputWarning` if that is not whole. A `Decimal` is taken as its own value. A nan or infinity of any kind, a string, a boolean and `None` raise `ValueError`, as do a weight keyed by something that is not an edge and two different weights for one edge.
- **A list of edges that leaves out lines the rotation system has now raises `ValueError`**, saying how many and naming one. Such a call used to be answered, and the answer could be wrong (in a trial of 300 such calls, 69 wrong counts and 69 `RuntimeError`s). A list that names a line twice, or both ways round, is taken as one line, as before.
- **`holant_genus_g`** raises `ValueError` for a spin structure given twice or not expected. Given an iterator, a missing one is reported after the matrices that arrived have been evaluated.
- **`genus_from_rotation_system`** returns genus 0 for a single vertex with no edges; it used to raise.
- **`numpy >= 1.21` is now a declared dependency.** The default path of `holant_planar` and `holant_genus_g` has needed it since v0.4.0a17. `fast_planar_pfaffian_sparse` raises a plain `ImportError` when SciPy is absent. A new optional group, `pip install 'holant-tools[test]'`, adds pytest, SciPy and NetworkX; without it the tests that need SciPy or NetworkX are skipped.
- **The list of further primes of `exact_planar_pfaffian` is guarded by a lock**, for callers with threads.

### Added

- **Networks of two-valued places joined in pairs (Ising-type models)**, in `holant_tools.pair_network`:
  - `pair_network_total(rotation, pair_weights, place_weights=None)`: the exact total (partition function) of a planar network from one Pfaffian, the matching network being built by the library. Weights on single places are taken where those places lie on one face.
  - `pair_network_sum_distribution(rotation, pair_weights, amounts, place_weights=None)`: the exact distribution of a sum over the places, by evaluation at whole-number values of a marker and exact interpolation.
  - `pair_network_route(rotation, weighted_places)`: says beforehand whether the route applies, how many handles and Pfaffians it would take where weighted places lie off the outer face, and whether a sum along the short side would be cheaper.
  - Limits: planar drawings, weights of zero or more, weighted places on one face. See `ROADMAP.md`.
- **`weights=`** on `kasteleyn_orient`, `kasteleyn_orient_genus_g` and `perfect_matching_count_brute_force`, for weighted counts of perfect matchings. **`positive=`** on `kasteleyn_orient`, and on `kasteleyn_orient_genus_g` and its iterator, where it is used for genus 0.
- **`find_perfect_matching(vertices, edges)`**: one perfect matching of any graph, or `None` (Edmonds' blossom method, no further dependency). It raises `ValueError` for a vertex listed twice, an edge that is not a pair, an edge to something not among the vertices, and a loop.
- **`iter_kasteleyn_orient_genus_g`**: the 4^g matrices one at a time. `holant_genus_g` accepts it, or any iterable of `(theta, matrix)` pairs, and holds one matrix at a time.
- **`dual_cocycles`**: the 2g cocycles dual to a symplectic basis from one elimination.
- **`HardnessReport.realizable_over_q_bar` and `.finite_fields_only`.**
- **`ROADMAP.md`**, `examples/21-pair-networks/`, and a runnable script and README for `examples/18-fast-planar-pfaffian/` (the script there was a page of Markdown under a `.py` name).

### Removed

- The private helper `_search_symplectic_pair_via_fundamental_cycles`.

### Tests

592, up from 368. With the declared dependencies alone: 577 passed, 15 skipped.

## [0.7.4] — 2026-12-20 (bugfix — floating-point input to the SRP solvers)

**Bugfix release.** With any floating-point value in a signature,
`srp_solve_multi_chart` and `srp_solve_holant_c_multi_chart` reported the
configuration feasible with an empty witness, including configurations that
are infeasible when the same values are given exactly. Floats that are
exactly representable (2.0, 0.5) were affected as well.

### Fixed

- The solvers decide feasibility by a Groebner basis with the chart
  constraint saturated in: the system is infeasible when the basis is the
  unit ideal. With float coefficients sympy returns that ideal as `[1.0]`,
  and `Float(1.0) == Integer(1)` is False, so the test for the unit ideal
  missed it and the infeasible case was reported as "feasible, no concrete
  witness". The test now accepts any non-zero constant, of any numeric type.
- Floating-point values are converted on entry to the exact rational they
  store (0.5 becomes 1/2; 0.1 becomes 3602879701896397/36028797018963968),
  in `Signature`, `Recurrence`, `NonSymmetricSignature` and the Holant^c
  unary signatures, and in any equation handed to the intersection solvers.
  Decisions are therefore exact for the numbers supplied. This also mends
  zero tests on float input (`Float(0.0) == 0` is False in sympy).
- NaN and infinite values are refused with `ValueError`.

### Added

- `InexactInputWarning` (exported): raised when a non-integer float is
  converted. A relation that holds only after rounding (`a * b == 1` for
  `a = exp(J)`, `b = exp(-J)` held as floats) is not a relation between the
  stored numbers, so the decision may differ from the one for the values
  intended. Pass integers, `sympy.Rational` or exact expressions for values
  meant exactly. Integer-valued floats convert without a warning.
- `holant_tools/_exact.py` (`to_exact`, `has_float`).
- `tests/test_float_input.py`: 14 tests, including the regression that each
  solver gives the same decision and witness for a float as for the rational
  that float stores. 368 tests in all.

### Compatibility

Results for exact input are unchanged. Code that passed floats and relied on
the earlier answers was relying on wrong answers for every infeasible case.

## [0.7.3] — 2026-06-02 (bugfix — SRP solver hang on casus-irreducibilis systems)

**Bugfix release.** Removes a platform-dependent hang in the Simultaneous
Realizability Problem (SRP) intersection solver.

### Fixed

- `intersection._solve_complex` no longer calls `sympy.solve` over the
  algebraic closure of Q. On systems whose elimination polynomial has
  casus-irreducibilis (trigonometric) roots — e.g. the arity-7 XOR
  realizability locus, with V-elimination factor
  `v**6 + 21*v**4 + 35*v**2 + 7` — `sympy.solve` drives mpmath's `evalf`
  into an effectively unbounded precision-doubling loop. This manifested
  as a hang (not an exception, so the existing `try/except` could not
  catch it) that took ~50 min and lost the CI runner on
  **windows / CPython 3.13**.
- Feasibility is now decided exactly by **Groebner-basis elimination with
  Rabinowitsch saturation** of the chart constraint `U != V`
  (`<equations, t*(U - V) - 1>` contains 1 iff infeasible). Pure rational
  arithmetic: no floating point, no `evalf`, deterministic across
  platforms. The witness is read off the triangular saturated basis using
  exact algebraic roots (`CRootOf` / linear solve), never numerical
  evaluation.

### Added

- Regression test `test_basis_aware_rank_high_arity_xor_terminates`
  (arity 3/5/7/9 XOR) with a hard wall-time bound, so any future
  re-introduction of a numeric-evaluation path fails loudly instead of
  hanging.

## [0.7.2] — 2026-06-01 (documentation-only patch — README refresh + boundary scrub)

**Documentation-only release.** Same code as v0.7.0/v0.7.1; refreshes
the PyPI homepage and scrubs residual private-repo references.

### Changed

- README.md: "Scope as of v0.6.2" → "v0.7.1" (current-stable label was
  two releases stale); test count 348 → 353; the augmented-Pfaffian
  Plücker bullet now states that **v0.7.0 completed the enumeration
  across every viable m** (the old "higher-m remains a follow-on" line
  was made false by v0.7.0) with the corrected counts (6720 at arity 10,
  63,360 at arity 12).
- Scrubbed every remaining reference to internal research locations
  (repo name, links, and prose) from the README, CHANGELOG history, and
  source-file docstrings/comments (`diagnostic`, `diagnostic_cpsat`,
  `scheduling`, `semiring`, `tropical`, `docs/holant-tools-theory.md`).
  Public docs/source now reference "the project's internal research
  notes" generically. No code behaviour change.

## [0.7.1] — 2026-05-31 (documentation-only patch — PyPI public/private boundary)

**Documentation-only release.** Same code as v0.7.0; only the
README on PyPI changes.

### Changed

- README.md (`### Tropical Holant kernel...` section): removed a
  reference to internal research notes ("the (δ) direction
  from the internal research roadmap"). The public packages
  must not name internal research locations on their PyPI pages.

No code changes. No API changes.

---

## [0.7.0] — 2026-05-31 (v0.8 arc D1: full augmented Plücker enumeration)

Closes the open math-completeness follow-on from v0.6.1: the
augmented-Pfaffian Plücker enumeration on the (n+1)-vertex
augmented Kasteleyn matrix M_ω now covers EVERY viable
configuration parameter m (odd m with m + 5 ≤ n), not just m ∈
{1, 3} as in v0.6.x. Per Cai-Lu 2011 §4, this together with the
standard Plücker enumeration on the underlying n-vertex matrix
characterises the d-admissibility variety completely at even
arity ≥ 6 odd-parity.

### Added

- **Higher-m configurations** in
  `matchgate_identities_arity_n_odd_augmented`:
  - m = 5 (|S| = 6): fires at arity ≥ 10. C(n, 5) × C(n-5, 4)
    identities. At arity 10: 1260 new identities (total at
    arity 10 grows 5460 → 6720).
  - m = 7 (|S| = 8): fires at arity ≥ 12. C(n, 7) × C(n-7, 4)
    identities.
  - General m: every odd m with m + 5 ≤ n. At arity 12, the
    cumulative count is 63,360 (m ∈ {1, 3, 5, 7}).
- **`max_m` keyword-only parameter** on
  `matchgate_identities_arity_n_odd_augmented`. Default `None`
  enumerates every viable m (the new v0.7.0 behaviour); setting
  `max_m=3` reproduces v0.6.1 behaviour (m ∈ {1, 3} only);
  `max_m=1` reproduces v0.6.0. Useful at high arity where the
  full enumeration grows large.

### Behaviour change (note for upgraders)

- The DEFAULT behaviour of
  `matchgate_identities_arity_n_odd_augmented(tau, arity)` at
  arity ≥ 10 has changed. v0.6.1 returned the m ∈ {1, 3}
  identities only; v0.7.0 returns the full m ∈ {1, 3, 5, ...}
  enumeration. This is a strictly-strengthening change (every
  identity returned in v0.6.1 is still returned; v0.7.0 adds
  more). Realisable signatures still pass all identities;
  non-realisable signatures may be detected by more identities.
  To preserve v0.6.1 behaviour exactly, pass `max_m=3`.

### Symbolic + numerical verification

- m=5 case verified symbolically on a generic 11x11 skew matrix
  at arity 10: the Plücker quadratic expression vanishes
  identically.
- Numerical verification on signatures built from random
  (n+1)x(n+1) skew matrices: all 6720 identities at arity 10
  vanish to ~1e-14.

### Test count

- 353 passing (348 + 5 new v0.7.0 tests). The previous
  `test_v061_augmented_plucker_arity_10_returns_5460_identities`
  was updated to pass `max_m=3` (preserving the 5460-count
  contract under explicit cap).

---

## [0.6.2] — 2026-05-31 (documentation-only patch)

**Documentation-only release** to refresh the PyPI project page
with current functionality.

### Changed

- `pyproject.toml description` field expanded. Previously named
  only the polynomial-time SRP solver, Galluccio-Loebl Holant
  evaluator, hardness-candidate screening, and tropical-Holant
  kernel. Now also names:
  - Cai-Lu §4 d-admissibility with augmented-Pfaffian Plücker
    enumeration for m ∈ {1, 3} (the v0.6.0 + v0.6.1 additions).
  - MatchgateFamilyDetector (v0.5.0).
  - The corrected dart-chain intersection-number primitive (v0.5.0,
    fixes Cimasoni 2012 at degree-3 vertices).
- `README.md` carries the PyPI shield badge added in the v0.7 arc.

No code changes. No new dependencies. No API changes. The wheel +
sdist for v0.6.2 are identical to v0.6.1 in code behaviour;
only the metadata + README rendering on PyPI changes.

---

## 2026-05-31 — v0.7 arc (PyPI publication unblock; no version bump)

**Shipped 2026-05-31.** No version bump. This arc landed
`holant-tools 0.6.1` on PyPI (PyPI was previously at 0.5.0 from
2026-05-27). Live at https://pypi.org/project/holant-tools/0.6.1/.

### Added

- `.github/workflows/publish.yml` — Trusted Publisher workflow,
  mirrors the structural-computing equivalent. Triggers on GitHub
  Release publication OR via workflow_dispatch (target=pypi or
  testpypi). Uses `pypa/gh-action-pypi-publish@release/v1` with
  `permissions: id-token: write`.

### Verified

- Dist artefacts rebuilt at `dist/holant_tools-0.6.1*`; `twine
  check` PASSED.
- Clean-venv smoke install of the v0.6.1 wheel:
  `matchgate_identities_arity_n_odd_augmented` imports correctly.

### Upload route used

- Uploaded via `twine` with a user-wide token. The Trusted
  Publisher workflow is in place for future releases (via `gh
  release create` once a PyPI Trusted Publisher entry is
  configured).

---

## [0.6.1] — 2026-05-31

### Added

- **`matchgate_identities_arity_n_odd_augmented` extended with the
  m = 3 (|S| = 4) Plücker configuration.** Adds identities of the
  form ``S = {p, q, r, omega}`` (a 3-tuple plus the virtual omega
  vertex) with 4-subset ``{a, b, c, d}`` ranging over the remaining
  ``n - 3`` positions. Requires arity ≥ 8 (so that ``|{0..n-1} \
  {p, q, r}| ≥ 4``). Count contribution: ``C(n, 3) × C(n-3, 4)``.
  At arity 8: 280 new identities (atop the 280 from m = 1, total
  560). At arity 10: 4200 new identities (atop 1260, total 5460).

### Math context

The configuration analysis from v0.6.0 generalises: for the Plücker
identity to give a pure-τ relation at the augmented matrix, the
parameter ``m := |S \ {omega}|`` must be ODD and satisfy ``m + 5 ≤
n``. The viable configurations are therefore m ∈ {1, 3, 5, ...}
with arity requirements n ≥ 6, 8, 10, ... respectively. v0.6.0
shipped m = 1; v0.6.1 ships m = 3. Per Cai-Lu 2011 §4, the full
augmented Plücker enumeration across all m values + the standard
Plücker enumeration on the underlying n-vertex matrix together
characterises the d-admissibility variety completely.

### Verification

Symbolic verification on a generic 9x9 skew matrix during
development: pick S = {0, 1, 2, omega} and a 4-subset {3, 4, 5, 6};
the Plücker quadratic identity vanishes identically on the
symbolic Pfaffians (verified via sympy.expand). Numerical
verification on signatures built from random 9x9 skew matrices:
all 560 identities vanish to machine precision.

### Tests

- 5 new tests in `tests/test_holant_tools.py` (all `test_v061_*`):
  * arity 8 returns exactly 560 identities (m=1 + m=3);
  * arity 10 returns exactly 5460 identities;
  * vanishes on realisable arity-8 signature from random skew matrix;
  * rejects perturbations at arity 8;
  * m=3 case correctly inactive at arity 6 (only m=1 = 30 ids).
- 348 / 348 tests pass (v0.6.0 baseline was 343; net +5).

### Honest scope

Ships m ∈ {1, 3}. Higher-m configurations (m = 5 at arity ≥ 10,
m = 7 at arity ≥ 12, ...) remain a follow-on. Each higher m gives
additional necessary identities by the same configuration analysis.

## [0.6.0] — 2026-05-31

### Added

- **Augmented-Pfaffian Plücker enumeration on the (n+1)-vertex
  Kasteleyn matrix M_omega (`|S| = 2` configuration)** —
  `matchgate_identities_arity_n_odd_augmented(tau, n)` in
  `holant_tools.non_symmetric`. Closes the Cai-Lu §4
  d-admissibility gap at even arity ≥ 6 odd-parity that v0.5
  flagged as "tight necessary but not provably sufficient." For
  each `p ∈ {0..n-1}` and each 4-subset `{a,b,c,d} ⊆ {0..n-1} \
  {p}`, the function emits the Plücker quadratic identity on the
  augmented matrix with `S = {p, omega}`. Identity count:
  `n × C(n-1, 4)` (30 at arity 6, 280 at arity 8, 1260 at arity
  10). Vacuous at odd arity (returns empty list, per the
  same-parity-pair condition that gates the v0.3.0a2 weight-1
  augmented identity).
- **`realizability_subvariety_non_symmetric` consumes the new
  identities.** At even arity ≥ 6, the subvariety builder now
  appends the v0.6.0 augmented Plücker identities to the
  odd-parity branch alongside the v0.3.0a2 weight-1 augmented
  identity. The matchgate realisability check at arity 6 is now
  provably-sufficient (modulo |S| ≥ 3 configurations at arity ≥ 8,
  which are a follow-on).
- **Top-level export** of `matchgate_identities_arity_n_odd_augmented`
  in `holant_tools/__init__.py`.

### Provenance

The function was prototype-in-place validated in
`structural-computing v0.5.0a1` (2026-05-31) before being promoted
to the engine. Per the structural-computing v0.5 decision log
(`decision_log.md` in the project's internal notes): the math was
empirically validated against signatures built from random skew
matrices via the augmented Pfaffian framework before commit to the
engine's public API. The architectural commitment "math primitives
belong in the mathematical engine" is honoured by this promotion;
the v0.5 prototype's `TODO(v0.6)` marker is now cleared.

### Tests

- 6 new tests in `tests/test_holant_tools.py` (all prefixed
  `test_v060_`):
  * arity-6 returns exactly 30 identities;
  * identities vanish on signatures built from random skew matrix;
  * perturbations rejected (max violation > 1e-6);
  * vacuous at odd arity 5, 7 (returns empty list);
  * vacuous below arity 6 (returns empty list);
  * `realizability_subvariety_non_symmetric` correctly consumes
    the new identities (30 added at arity 6 odd-parity).
- 343 / 343 tests pass (v0.5.0 baseline was 337; net +6).

## [0.5.0] — 2026-05-27

### Added

- **Structured-pattern matched detection — "information filtering"
  (`holant_tools.detection`).** `MatchgateFamilyDetector` re-points the planar
  Pfaffian kernel from *counting* to *detection*: a generalised matched filter
  that decides "does this noisy observation contain *some member* of an
  exponentially-large, matchgate-structured signal family?" via the log-evidence
  `log Z(x) = log Σ_m exp(β⟨x, t_m⟩)` — a weighted planar perfect-matching sum
  computed by a single Pfaffian, where a classical matched-filter bank would need
  one filter per (exponentially many) member. API: `MatchgateFamilyDetector(...)`,
  `.on_grid(R, C, ...)`, `.score` (numeric log-domain), `.score_exact`
  (symbolic), `.score_by_enumeration` (reference), `.template`,
  `.perfect_matchings`. Built on `kasteleyn_orient` + `pfaffian`; the three
  scoring paths agree to machine precision (`tests/test_detection.py`). Worked
  examples (free-fermion structure detection + planar sensor-array detection)
  in `examples/20-structured-detection/`. Docs: `insights-and-techniques.md`
  §2.9, `holant-tools-applications.md` (new section).

### Documentation

- Honest scope caveats in `holant-tools-applications.md`: (1) connectivity
  reliability is #P-hard *even on planar graphs* (Provan 1986) — the
  planar-tractable utility quantity is the Ising correlated-failure partition
  function, not connectivity; bounded-treewidth DP is the connectivity route;
  (2) reach map — single structured patterns translate broadly, but joint
  co-presence of multiple signature types and global/high-arity constraints are
  the binding constraints, decided per-field by `srp_solve`/`hardness_candidate`.

## [0.4.0] — 2026-05-26 (stable)

**First stable release of the 0.4 line.** Same code tree as v0.4.0a18 (no functional changes); promotes the alpha to stable after the v0.4.0a0–a18 arc that landed the CP-SAT rewriter + verifier, the full genus-g Kasteleyn / Galluccio-Loebl pipeline, the basis-aware matchgate rank theorem, the identity-basis chart for Holant^c with pinning, the Cai-Lu Form 1/2/3 decomposition, the non-symmetric matchgate rank lower bound, the Klein-arc fast planar Pfaffian (a13-a17), and the v0.4.0a18 audit pass (extended `__all__`, fixed missing `diagnose_cpsat_model` re-export, `FieldExtensionDistanceResult.feasible`, `requires-python>=3.10`, GitHub Actions CI matrix, README restructure, programmers-guide v0.4 workflows + worked-examples appendix, applications.md sweep).

### Headline capabilities (cumulative across the 0.x line)

- **CP-SAT preflight & rewriter.** `diagnose_cpsat_model`, `rewrite_cpsat_model` (with explicit `helped: bool` signal), `verify_cpsat_rewrite_equivalence`. Supports `AT_MOST_K`, `EXACT_K`, `AT_LEAST_K`, `EXACT_1`, `SUM_EQ`, `ALL_DIFFERENT` (including single-variable affine expressions).
- **Domain modules.** `min_cost_schedule`, `min_cost_flow`, `min_cost_roster`, `min_cost_dedup` — one-line APIs over a shared polynomial-time kernel.
- **Holant evaluator + Klein arc.** `pfaffian`, `holant_planar`, `holant_genus_g`, `holant_sum_of_pfaffians`. `holant_planar` and `holant_genus_g` auto-route integer Kasteleyn matrices of size ≥ 16 through `exact_planar_pfaffian` (modular arithmetic + CRT) for 7-19× speedup with exact integer output — transparent on upgrade.
- **Tropical (min, +) optimisation kernel.** `hungarian_min_cost`, `min_weight_perfect_matching`, polymorphic `pfaffian(M, semiring=...)`.
- **Kasteleyn-orientation pipeline.** `kasteleyn_orient` (planar), `kasteleyn_orient_genus_g` (closed orientable surface of genus g, with `homology_generators`, `symplectic_basis`, `dart_chain_intersection`, `poincare_dual_cocycle_general`). Verified end-to-end against brute-force PM counts on the 4×4 torus (272) and Petersen on Σ_2 (6).
- **Free-fermion / matchgate quantum simulator.** `FreeFermionCircuit` with Pauli-string observables.
- **SRP decision procedure with three charts of M.** `srp_solve`, `srp_solve_multi_chart`, `srp_solve_holant_c_multi_chart` (primary + secondary + identity).
- **Structural fingerprint coordinates.** `matchgate_rank`, `basis_aware_matchgate_rank` (provably ∈ {0, 1, 2} for symmetric signatures), `nonsymmetric_matchgate_rank` (Hankel-tensor flattening lower bound), `matchgate_form_decomposition` (Cai-Lu Form 1/2/3), `field_extension_distance`, `signature_coverage`, `tropical_instance_coordinates`.
- **CLI.** `holant signature`, `holant check`, `holant solve`, `holant hardness`.

### Tests

**331 tests passing** across all subsystems. CI: GitHub Actions matrix on Python 3.10 / 3.11 / 3.12 / 3.13.

### Backward compatibility

**100% backward-compatible with v0.4.0a18.** The 0.4.0 stable release is the same code tree with `__version__` and `pyproject.toml version` flipped from `"0.4.0a18"` to `"0.4.0"`, and the trove classifier moved from `Development Status :: 3 - Alpha` to `Development Status :: 4 - Beta`. No code or API changes.

For the full per-release history of the 0.4 line, see the v0.4.0a0 through v0.4.0a18 entries below.

---

## [0.4.0a18] — 2026-05-26 (alpha)

**Pre-stable audit pass: API surface cleanup, CI, and docs restructure.** No new mathematical content — this release bundles the audit and infrastructure work that gates a 0.4.0 stable release.

### Bug fixes

- **`diagnose_cpsat_model` is now importable from the top-level package.** The function existed in `holant_tools.diagnostic_cpsat` from v0.3.0a5 onwards but was never re-exported via `__init__.py`, so `from holant_tools import diagnose_cpsat_model` raised `ImportError` despite the function being referenced in the README, programmers-guide, and applications doc. Real bug; fixed.

### API surface cleanup (additive only — no breaking changes)

- **`__all__` extended from 150 to 185 names.** The audit found ~35 public names that were imported (and hence available via `from holant_tools import ...`) but missing from `__all__`, so they did not appear under `from holant_tools import *` and would be hidden from tooling that respects `__all__`. The newly-listed names cover:
  - Holant^c entry points: `srp_solve_holant_c`, `srp_solve_holant_c_multi_chart`.
  - Planar tropical Pfaffian: `PlanarTropicalPfaffianResult`, `planar_tropical_pfaffian`.
  - Encoding-selection diagnostic: `ConstraintSpec`, `ConstraintDiagnostic`, `EncodingDiagnostic`, `AT_MOST_K`, `EXACT_K`, `AT_LEAST_K`, `EXACT_1`, `SUM_EQ`, `ALL_DIFFERENT`, `diagnose_constraints`, `constraint_to_signature`, `RewriteBlueprint`, `RewriteSetBlueprint`, `rewrite_to_time_slot`, `rewrite_constraints`.
  - CP-SAT diagnostic + rewriter: `CPSATExtractionResult`, `diagnose_cpsat_model`, `CPSATRewriteResult`, `rewrite_cpsat_model`, all five `HELP_REASON_*` constants, `CPSATVerificationResult`, `verify_cpsat_rewrite_equivalence`, all six `VERIFY_REASON_*` constants.
  - General-arity Plücker identities: `matchgate_identities_arity_n_even`, `matchgate_identities_arity_n_odd`, `matchgate_identity_augmented_weight_1_arity_n_odd`.
- **`FieldExtensionDistanceResult.feasible` property added.** Convenience boolean derived from `status`, matching the `feasible: bool` field on sibling result classes (`SRPResult`, `IntersectionResult`, `MinCostFlowResult`, etc.). Non-breaking; the underlying `status` field is unchanged.
- **Duplicated `from .tropical import ...` block consolidated** in `__init__.py`. Cosmetic.

### Packaging / metadata

- **`requires-python = ">=3.10"`** (was `>=3.9`). Honest about what CI tests.
- **Trove classifiers updated** to Python 3.10 / 3.11 / 3.12 / 3.13 — matches the CI matrix exactly.

### GitHub Actions CI (`.github/workflows/ci.yml`)

- Runs `pytest tests/` on push to `main` and on pull requests.
- Matrix across Python 3.10, 3.11, 3.12, 3.13 on Ubuntu.
- Installs optional dependencies (`networkx`, `numpy`, `scipy`, `ortools`) so the full test suite (including Klein-arc sparse path and CP-SAT diagnostic) runs.
- Separate `smoke-minimal` job verifies the package imports under no-optional-deps (only `sympy` installed).

### Documentation

- **README restructured into a layered progression** (plain-English at top → practitioner-level toolbox tour → math at bottom → metadata):
  - New "**When should a developer reach for this library?**" trigger table (12 concrete situations → which call → where to read more).
  - New "**What's in the library**" toolbox tour — components described in problem-flavored language, not math.
  - New "first taste" example shows the CP-SAT rewriter workflow up front (replaces the Cai-Lu §5.1 example as the opening worked example; Cai-Lu §5.1 moved to the math-content layer where it belongs).
  - Eight-domain "where the framework moves an intractable problem into reach" section updated with v0.4 anchors (CP-SAT rewriter for industrial schedule counting, Klein arc for statistical-mechanics partition functions, identity chart for Holant^c pinning, non-symmetric rank for quantum supremacy verification).
  - Header renamed from `holant-tools` to `Holant Tools`.
- **`docs/programmers-guide.md`** extended with v0.4 workflows (3.7 fast Pfaffian, 3.8 basis-aware rank + Form decomposition, 3.9 Holant^c with pinning, 3.10 non-symmetric rank), updated §4.3 / §4.4 to reflect shipped capabilities, and a new **Appendix A** cross-referencing all 19 worked examples with how-it-works / how-it's-implemented / what-it-demonstrates / wider-context for each.
- **`docs/holant-tools-applications.md`** swept for stale "v0.2 will ship" / "v0.2 work" mentions that have since shipped; new **§11** added covering the v0.4 capabilities by application impact.

### Tests

**331 tests passing**, no regressions.

### Backward compatibility

100% backward-compatible. Every change is additive (new `__all__` entries, new `feasible` property) or strictly bug-fix (`diagnose_cpsat_model` was supposed to be importable already). `requires-python = ">=3.10"` is the only metadata tightening — if you were relying on the Python 3.9 claim, pin to 0.4.0a17 or earlier.

### What's next

If no issues surface during the soak, **0.4.0 stable** follows from this tree.

---

## [0.4.0a17] — 2026-05-26 (alpha)

**Klein arc complete: `holant_planar` and `holant_genus_g` now auto-route to the fast Pfaffian.** Closes out Sessions 1-4 by integrating the v0.4.0a16 `exact_planar_pfaffian` into the top-level Holant evaluators.

### Behavior

Both `holant_planar(M)` and `holant_genus_g(matrices, g)` now accept a `fast=True` parameter (default). When all of these hold:

- `fast=True` (the default), AND
- `semiring is StandardSemiring` (not tropical), AND
- every input matrix has integer-valued entries (auto-detected; Kasteleyn ±1 matrices qualify), AND
- the matrix dimension is ≥ 16,

the evaluators dispatch each Pfaffian computation to `exact_planar_pfaffian` — the modular-arithmetic + CRT exact path from v0.4.0a16. Below the threshold, on symbolic matrices, or with `fast=False`, the existing sympy `pfaffian()` path is used unchanged.

### Speedup (transparent to existing callers)

| Grid | Old (sympy PR) | New (auto fast) | Speedup |
|---|---|---|---|
| 8×8 planar | 0.10s | 0.015s | **7×** |
| 12×12 planar | 0.83s | 0.07s | **12×** |
| 14×14 planar | 1.89s | 0.13s | **15×** |
| 4×4 torus (g=1, 4 matrices) | 0.018s | 0.007s | **2.6×** |

For matrices below 16×16, no auto-routing happens (Parlett-Reid is faster than the fast-path setup overhead at that scale). For symbolic matrices (non-integer entries), no auto-routing (the fast path needs integers).

### Backward compatibility

100% backward-compatible for matrices with non-integer entries and matrices below the threshold. For integer matrices ≥ 16×16, the result is **mathematically identical** to the old path (same exact integer); only the runtime changes.

To force the old path explicitly: `holant_planar(M, fast=False)` or `holant_genus_g(matrices, g, fast=False)`. Useful for verification.

### Tests

5 new integration tests in `tests/test_planar_pfaffian.py`:
- Fast vs slow match on 8×8 planar grid (PMs = 12,988,816).
- Fast handles 14×14 grid (PMs ≈ 10^23) where sympy is intractable.
- Default `fast=True` is backward-compatible with explicit `fast=False`.
- Below-threshold matrices fall through to sympy.
- Fast vs slow match on 4×4 torus (g=1, 272 PMs).

**331 tests total**, all passing.

### The Klein arc — fully shipped

| Session | Version | Function | Status |
|---|---|---|---|
| 1 | a13 | `pfaffian_via_schur_complement`, `planar_separator_bfs_layers`, `fast_planar_pfaffian_top_level` | foundation |
| 2 | a14 | `fast_planar_pfaffian_recursive` (sympy exact recursion) | recursive structure |
| 3 | a15 | `fast_planar_pfaffian_sparse` (scipy.sparse + float64) | 20-32× speedup, precision-limited |
| 4 | a16 | `exact_planar_pfaffian` (modular + CRT) | exact integer, no precision wall |
| **integration** | **a17** | **`holant_planar(fast=True)` + `holant_genus_g(fast=True)`** | **transparent speedup for end users** |

Any user calling `holant_planar(K)` on an integer Kasteleyn matrix of size ≥ 16 now automatically gets the 7-15× speedup with exact arithmetic. No code changes needed downstream.

Version bumped to 0.4.0a17.

## [0.4.0a16] — 2026-05-26 (alpha)

**Klein fast planar Pfaffian — Session 4: exact-integer arithmetic via modular + CRT.** The v0.4.0a15 float64 path is fast (~22× speedup over Parlett-Reid) but precision-limited (~12×12 wall). Session 4 closes this gap: `exact_planar_pfaffian` uses modular arithmetic + Chinese Remainder Theorem to compute the exact integer Pfaffian at machine speed, with **no precision wall**.

### How it works

For an integer skew-symmetric matrix K (e.g., a Kasteleyn-oriented matrix):

1. Pick several primes `p_1, p_2, ..., p_k` (defaults to 12 verified primes near 2^30, product ≈ 10^108).
2. For each prime, run Parlett-Reid mod p using int64 native arithmetic (no overflow since intermediates are bounded by p² < 2^60).
3. CRT-reconstruct the exact integer modulo ∏ p_i.
4. Map [0, ∏ p_i) back to the signed integer representative.

The result is an exact Python int that matches sympy.Matrix's Parlett-Reid exactly on grids where sympy is tractable, and extends beyond sympy's tractable range.

### Added — `exact_planar_pfaffian(K, primes=None, auto_prime_count=True, bound=None)`

```python
from holant_tools import kasteleyn_orient, exact_planar_pfaffian

verts = [(i, j) for i in range(16) for j in range(16)]
edges = [...]; rot = {...}
K = kasteleyn_orient(verts, edges, rot)

pm_count = abs(exact_planar_pfaffian(K))
# -> 2,444,888,770,250,892,795,802,079,170,816  (exact, 16x16 grid)
```

### Benchmarks across grids

| Grid | n | Sympy PR | Float-Klein | **Exact CRT** | Exact PM count |
|---|---|---|---|---|---|
| 4×4 | 16 | 0.003s | 0.41s | **0.001s** | 36 |
| 6×6 | 36 | 0.033s | 0.005s | **0.009s** | 6,728 |
| 8×8 | 64 | 0.159s | 0.006s | **0.012s** | 12,988,816 |
| 10×10 | 100 | 0.532s | 0.016s | **0.061s** | 258,584,046,368 |
| 12×12 | 144 | (slow) | 0.049s (✗ wrong) | **0.056s** | 53,060,477,521,960,000 |
| 14×14 | 196 | (intractable) | 0.051s (✗ wrong) | **0.104s** | 112,202,208,776,036,178,000,000 |
| 16×16 | 256 | (intractable) | 0.091s (✗ wrong) | **0.187s** | 2,444,888,770,250,892,795,802,079,170,816 |

**Exact CRT is 8-13× faster than sympy Parlett-Reid** where both are tractable, and **extends exact arithmetic far beyond sympy's range**.

The float64 Klein from v0.4.0a15 remains useful when you only need order-of-magnitude (faster constant factor, but precision-limited above ~10^15); the exact CRT path replaces it whenever exact integers matter.

### Tests

8 new tests in `tests/test_planar_pfaffian.py` covering 4×4 through 16×16 exact matches, the odd-grid zero case, and the custom-primes parameter. **326 tests total**, all passing.

### Honest scope

- Currently uses modular Parlett-Reid (O(n^3) per prime) — same asymptotic as standard Parlett-Reid, but executed in int64 with native arithmetic, hence dramatically faster constant.
- For asymptotic O(n^(3/2)) exact, modular Klein (recursion + mod-p sparse LU) is the next step. The current implementation is excellent for moderate sizes (n ≤ ~200) where O(n^3) is comfortable; for n > 500 or so, modular Klein would be needed.
- A subtle implementation note: the v0.4.0a16 default prime list was carefully verified via sympy.isprime; an earlier draft included three composites (most were "near-prime" candidates that turned out divisible by small factors), causing `pow(base, -1, p)` to fail with "base is not invertible." Fixed in the shipped release.

Version bumped to 0.4.0a16.

## [0.4.0a15] — 2026-05-26 (alpha)

**Klein fast planar Pfaffian — Session 3: real speedup via scipy.sparse.** Replaces sympy's dense `Matrix.inv()` inside the Schur complement recursion with `scipy.sparse.linalg.splu`. Concretely: **20-32× speedup** over Parlett-Reid on planar grids where float64 precision is sufficient.

### Added — `fast_planar_pfaffian_sparse`

```python
from holant_tools import kasteleyn_orient, fast_planar_pfaffian_sparse

verts = [(i, j) for i in range(10) for j in range(10)]
edges = [...]
rot = {...}
K = kasteleyn_orient(verts, edges, rot)

pm_count = abs(fast_planar_pfaffian_sparse(K, verts, edges))
# -> 258,584,046,368 for 10x10 grid (verified ✓)
```

Recursive Schur structure (same as v0.4.0a14) but the inner linear solve `K_A @ Y = X_AS` runs via scipy's sparse LU (SuperLU with COLAMD ordering), and intermediate matrices are dense numpy float64. Final result is rounded to nearest integer for Kasteleyn-class matrices.

### Benchmarks

| Grid | n | Parlett-Reid | Klein sparse | Speedup | PMs | Match |
|---|---|---|---|---|---|---|
| 4×4 | 16 | 0.004s | 0.31s | 0.01× | 36 | ✓ exact |
| 6×6 | 36 | 0.026s | 0.002s | 13× | 6,728 | ✓ exact |
| 8×8 | 64 | 0.108s | 0.005s | 20× | 12,988,816 | ✓ exact |
| 10×10 | 100 | 0.349s | 0.016s | 22× | 258,584,046,368 | ✓ exact |
| 12×12 | 144 | 0.904s | 0.028s | 32× | 5.3×10^16 | ✗ precision wall |
| 16×16 | 256 | (intractable) | 0.09s | — | ~10^30 (order-of-magnitude only) | — |
| 24×24 | 576 | (intractable) | 0.5s | — | ~10^70 (order-of-magnitude only) | — |

Klein sparse handles grids that are **completely intractable for Parlett-Reid**: a 24×24 grid Pfaffian computes in 0.5s.

The 4×4 case is slower than Parlett-Reid due to scipy.sparse + numpy import overhead — for small N, use the existing `pfaffian()` directly.

### Honest precision scope

Uses float64 throughout. For Kasteleyn matrices the Pfaffian must be integer, so we round at the end. This works cleanly when the dimer count fits in 2^53 ≈ 9×10^15 — i.e., **grids up to ~12×12 are exact**. Above that, the *order of magnitude* of the dimer count is preserved but the exact integer is not. A `UserWarning` is emitted when the rounding residual suggests precision loss.

For exact arithmetic at all sizes:
- v0.4.0a14 `fast_planar_pfaffian_recursive` (sympy exact, no asymptotic speedup) for verification at small N.
- **Session 4 (queued)**: modular arithmetic + CRT — runs Klein modulo several primes using int64 arithmetic, then Chinese-Remainder reconstructs the exact integer. Same O(n^(3/2)) asymptotic, machine-speed, **no precision wall**.

### Added — worked example `examples/18-fast-planar-pfaffian/`

Documents the headline workflow, the benchmark table, the precision-scope contract, and real-world use cases (statistical-mechanics dimer counts, PCB / IC yield analysis, chemistry Kekulé structure counts).

### Tests

6 new tests in `tests/test_planar_pfaffian.py` covering 4×4 through 10×10 exact matches and the no-round / numpy-input variants. **318 tests total**, all passing.

Version bumped to 0.4.0a15.

## [0.4.0a14] — 2026-05-26 (alpha)

**Klein fast planar Pfaffian — Session 2: recursive nested-dissection structure.**

### Added — `fast_planar_pfaffian_recursive`

Builds on v0.4.0a13's `pfaffian_via_schur_complement` and `planar_separator_bfs_layers` primitives. At each recursion level, finds a separator S, decomposes (A, B, S), and recursively computes `Pf(K_A)` and `Pf(K_B)` on the sub-graphs. Falls back to Parlett-Reid when the matrix size is `<= base_threshold` (default 8) — the base case.

### Verified correctness

| Grid | Vertices | PMs (Parlett-Reid) | Klein recursive | Match |
|---|---|---|---|---|
| 4×4 | 16 | 36 | 36 | ✓ |
| 6×6 | 36 | 6,728 | 6,728 | ✓ |
| 8×8 | 64 | 12,988,816 | 12,988,816 | ✓ |

### Honest scope (Session 2)

The recursion structure is in place but **does not yet deliver an asymptotic speedup**:

```
T(n) = 2·T(n/2) + O(n³)  =  O(n³)
```

The O(n³) per-level cost is the dense sympy `Matrix.inv()` for computing `K_A^{-1} X_AS` inside the Schur complement. With dense linear algebra, the recursion brings the same asymptotic as Parlett-Reid, just with a worse constant.

**Session 3 (next)** will swap sympy's dense inverse for scipy.sparse with nested-dissection ordering via METIS (or a hand-rolled equivalent). That replaces the per-level O((n/2)³) inverse with an O((n/2)^(3/2)) sparse solve, yielding the true `T(n) = 2·T(n/2) + O(n^(3/2)) = O(n^(3/2))` asymptotic.

What Session 2 ships:
- The recursion algorithmic structure is built and correctness-verified on grids up to 8×8 — once the inner linear-algebra primitive is swapped, no algorithm changes are needed.
- Documentation of the complexity issue is explicit in the docstring; users running large matrices through `fast_planar_pfaffian_recursive` will not see a speedup yet, but the code structure is ready for Session 3.

4 new tests in `tests/test_planar_pfaffian.py`. **312 tests total**, all passing.

Version bumped to 0.4.0a14.

## [0.4.0a13] — 2026-05-26 (alpha)

**Klein fast planar Pfaffian — Session 1 foundation.** The first step toward replacing O(n³) Parlett–Reid with O(n^(3/2)) nested-dissection sparse Pfaffian computation for planar / bounded-genus Kasteleyn matrices.

This release ships the **foundational primitives** with a correctness baseline against Parlett-Reid; the **asymptotic speedup** comes in Session 2 (recursion) and Session 3 (worked example at scale).

### Added — `holant_tools.planar_pfaffian`

- `pfaffian_via_schur_complement(M, A_indices, B_indices, S_indices)`: the 3-way Schur complement decomposition. Given a partition of [n] into A, B, S with no M-entries between A and B (S is the separator), computes
  ```
  Pf(M) = Pf(M_A) * Pf(M_B) *
          Pf(M_S + X_AS^T M_A^{-1} X_AS + X_BS^T M_B^{-1} X_BS)
  ```
  Verified symbolically on a 6×6 block matrix.
- `planar_separator_bfs_layers(vertices, edges, root=None)`: simple Lipton–Tarjan-style separator via BFS-level balancing. Finds a layer L such that removing L disconnects the graph; for planar graphs guaranteed |S| ≤ O(√N). Sufficient as a correctness baseline; will be replaced/improved in future sessions if needed.
- `fast_planar_pfaffian_top_level(K, vertices, edges)`: single-level top decomposition combining the separator + Schur complement. Sub-Pfaffians on |A| ≈ |B| ≈ N/2 are still computed via Parlett-Reid, so the total cost is still O((N/2)³ + ...) = O(N³). **Session 1 ships correctness, not speedup**; Session 2 adds recursion for the real O(N^(3/2)).

### Verified correctness

| Graph | Vertices | Perfect matchings (Parlett–Reid) | Klein single-level | Match |
|---|---|---|---|---|
| Planar 4-cycle | 4 | 2 | 2 | ✓ |
| Planar 4×4 grid | 16 | 36 | 36 | ✓ |
| Planar 6×6 grid | 36 | 6,728 | 6,728 | ✓ |
| Planar 5×5 grid (odd) | 25 | 0 (no PM) | 0 | ✓ |

The BFS-layer separator gives |S| ≤ 2⌈√N⌉ on grids (= 4 for 16-vertex 4×4, = 6 for 36-vertex 6×6, matching the √N bound).

### Honest scope

**This is Session 1 of a multi-session piece**:

- **Session 1 (this release)**: foundation. Schur complement primitive + simple separator + correctness baseline. **No asymptotic speedup** — sub-Pfaffians still O((N/2)³).
- **Session 2 (next)**: recursion. Replace the Parlett-Reid base case with recursive Schur decomposition, getting the true O(N^(3/2)) asymptotic.
- **Session 3 (after)**: integration + benchmark + worked example at industrial scale (e.g., 50×50 toroidal dimer count).

7 new tests in `tests/test_planar_pfaffian.py`. **308 tests total**, all passing.

Version bumped to 0.4.0a13.

## [0.4.0a12] — 2026-05-26 (alpha)

**Non-symmetric matchgate rank via Hankel-tensor flattenings.** Lifts the matchgate-rank coordinate from symmetric signatures (the Hankel-matrix-based exact case) to arbitrary Boolean functions / non-symmetric signatures.

### The mathematics

For a non-symmetric signature τ of arity n with matchgate rank r, Bravyi 2008's bond-dimension bound (for fermionic Gaussian states) gives

    max_A rank(M_A) <= 2^r

where M_A is the flattening matrix with rows indexed by {0,1}^|A| and columns by {0,1}^([n]\A): M_A[a_bits, b_bits] = τ(merge(a_bits, b_bits)). So

    matchgate_rank(τ) >= ceil(log_2(max_A rank(M_A))).

This is a polynomial-time lower bound on the matchgate rank, computable for any non-symmetric signature.

### Added — `holant_tools.non_symmetric`

- `NonSymmetricMatchgateRankResult` dataclass: `arity`, `flattening_ranks` (per-subset rank dict), `max_flattening_rank`, `rank_lower_bound`, `status`.
- `nonsymmetric_matchgate_rank(sig)`: top-level entry point. Accepts both `Signature` (auto-converted to non-symmetric tensor) and `NonSymmetricSignature`. Enumerates all non-trivial bipartitions A ⊂ [n] with 1 ≤ |A| ≤ n/2, computes rank(M_A) for each, returns max + lower bound.

### Verified

- Symmetric cross-check: for EQ_2 (rank 1), OR_3 (rank 1), sum_3_exp (rank 2), all_ones (rank 1), the flattening lower bound recovers the exact Hankel-rank-based matchgate rank.
- Random non-symmetric arity-3 matchgates (built from 6×6 skew matrices via Pfaffians): max_flat = 2 → rank_lower_bound = 1, consistent with the expected generic rank.

### Honest scope

The function returns a *lower bound* on matchgate rank, not the exact rank. The exact non-symmetric rank requires a search for the optimal fermionic Gaussian state representation (Bravyi 2008 + extensions) — research-grade, deferred. The lower bound is a useful coordinate in the matchgate viewing frame.

### Tests

9 new tests in `tests/test_nonsymmetric_matchgate_rank.py`. **301 tests total**, all passing.

Version bumped to 0.4.0a12.

## [0.4.0a11] — 2026-05-26 (alpha)

**Explicit Cai–Lu Form 1 / 2 / 3 decomposition for symmetric matchgate signatures.** Closes the v0.1.5 deferred gap: `matchgate_rank` returned the rank and the minimal recurrence, but the explicit `(root, polynomial-in-k)` decomposition into Form-1/2/3 atoms was a documented follow-up. v0.4.0a11 ships it.

### The mathematics

For a symmetric signature σ of matchgate rank r with minimal recurrence of order h = `hankel_rank`, the new function `matchgate_form_decomposition(sigma)` produces the closed-form expansion

    sigma_k = sum_j P_j(k) * xi_j^k

where ξ_j are the distinct roots of the characteristic polynomial of the minimal recurrence and P_j is a polynomial of degree (multiplicity_j − 1). The Cai–Lu classification per component:
- **Form 1**: multiplicity 1, non-zero root (P_j constant).
- **Form 2**: multiplicity ≥ 2, non-zero root (P_j is a non-trivial polynomial in k).
- **Form 3**: root at zero (contribution only at k = 0).

Plus a special status `Form_3_degenerate` for signatures with Kronecker-delta-like structure (root at infinity) — e.g., `AND_3 = (0, 0, 0, 1)` — where the sum-of-finite-exponentials framework doesn't apply. These are reported gracefully with `reconstruction_check=False` and a clear note.

### Added

- `FormDecomposition` dataclass: `rank`, `hankel_rank`, `roots`, `multiplicities`, `polynomial_coefficients` (per-root tuples), `forms` (per-root labels), `overall_form` (aggregate label), `reconstruction_check` (verification flag).
- `matchgate_form_decomposition(sigma, rank_result=None)`: top-level entry point. Optionally accepts a precomputed `MatchgateRankResult` to avoid recomputation.

### Worked examples

| Signature | Result |
|---|---|
| EQ_2 = (1, 0, 1) | Form_1, roots {1, -1}, coefs ({1/2}, {1/2}). σ_k = (1+(-1)^k)/2 |
| OR_3 = (0, 1, 1, 1) | mixed (Form_1 + Form_3), roots {1, 0}, coefs ({1}, {-1}). σ_k = 1^k - δ_{k,0} |
| Fibonacci = (1, 1, 2, 3, 5, 8) | Form_1, golden-ratio roots (1±√5)/2, exact closed form via Binet |
| sum_3_exp = (1+2^k+3^k) | Form_1 rank 2, roots {1, 2, 3}, coefs ({1}, {1}, {1}) |
| linear_in_k = (1, 3, 5, 7, 9, 11) | Form_2, repeated root 1 with P(k) = 1 + 2k |
| AND_3 = (0, 0, 0, 1) | Form_3_degenerate (root-at-infinity, Kronecker-delta) |

### Implementation note

The function recomputes the minimal recurrence from the Hankel matrix's null space, preferring the basis vector with non-zero leading coefficient. The existing `matchgate_rank.recurrence` may return a degenerate null-space basis vector for short signatures where `L < 2h + 1`; the form decomposition routes around this by selecting a better null-space representative.

### Tests

12 new tests in `tests/test_form_decomposition.py` covering zero, Form 1 (single root, two roots, three roots via rank 2), Form 2 (repeated root with polynomial-in-k), Form 3 (zero root mixed with non-zero), Form_3_degenerate (root at infinity), chaining with `matchgate_rank`, and input validation. **292 tests total**, all passing.

Version bumped to 0.4.0a11.

## [0.4.0a10] — 2026-05-26 (alpha)

**Sharpening of the v0.4.0a8 correction: the v0.3.0a2 weight-1 augmented Plücker identity is *redundant* at arity ≥ 6, not just "meaningful at even arities".**

### Finding

v0.4.0a8 showed that the v0.3.0a2 weight-1 augmented identity is vacuous on the strict odd-parity branch at *odd* arities (n = 5, 7, 9, ...) — both factors weight 1 and weight n−1 needed to be odd, requiring n even. v0.4.0a10 sharpens this with a Jacobian-rank test:

- At a smooth matchgate point at arity 6 odd-parity, the standard 4-term Plücker enumeration (30 identities) spans a rank-**16** tangent constraint subspace of the 32-dim odd-weight τ space.
- Adding the v0.3.0a2 augmented identity gives rank 16. **Increment is zero.**
- Repeated over 5 different random matchgate seeds — rank increment is identically zero every time.

So the augmented identity at arity 6 is a polynomial *consequence* of standard Plücker, not a new generator. The same pattern is expected at n = 8, 10, ... (where the standard enumeration grows even larger).

The augmented identity is essential *only* at arity 4 — where the standard 4-term Plücker enumeration is **empty** (the |S|-odd subset loop has zero iterations because the complement of {a,b,c,d} in {0,1,2,3} is empty). At arity 4 the augmented identity provides the unique codim-1 cut for the matchgate variety.

### Implications for "higher-order augmented Plücker" research

Two natural conjectured families of higher-order identities, both ruled out empirically at arity 6:

1. **Weight-w with bit-flip complement for w > 1**: naïve antisymmetric signs ((-1)^{Σ T} and similar) cancel pairwise under T ↔ T̄ symmetry, giving identically zero polynomials.
2. **Standard 4-term Sylvester–Plücker on the augmented (n+1)×(n+1) matrix**: produces the *same* 30 polynomials as the standard 4-term enumeration at n = 6 (verified symbolically: 30 candidates all identical to existing identities, 0 new).

Genuine higher-order content beyond standard 4-term Plücker would need **degree-3+ Pfaffian Plücker relations** (Stembridge 1990, Wenzl-type) or **non-standard augmented constructions**. Both are research-grade and not yet derived in clean implementable form. The exploration script is in `tools/augmented_plucker_research.py` in the private research notes.

### Changes

- `docs/insights-and-techniques.md` §1.5 updated with the redundancy finding, the empirical Jacobian-rank evidence, and the honest characterisation of the v0.3.0a2 contribution (closed-form derivation of Valiant 2008's arity-4 identity, *not* a "higher-order Plücker" extension to arity ≥ 6).
- No code changes. The `realizability_subvariety_non_symmetric` continues to add the augmented identity at even arities — it is redundant but harmless (intersecting with a polynomial consequence of existing identities does not change the variety).
- No test changes. **280 tests total**, all passing.

This is a documentation-only release: the v0.4.0a10 ship is the strengthened claim, not a code change.

Version bumped to 0.4.0a10.

## [0.4.0a9] — 2026-05-26 (alpha)

**ALL_DIFFERENT now supports single-variable affine expressions.** v0.4.0a6 shipped `rewrite_cpsat_model` for `AddAllDifferent` on plain integer variables. v0.4.0a9 extends to single-variable affine expressions `c*x + b` (e.g., `AddAllDifferent([x+1, y+2, z])` or `AddAllDifferent([-x, 2*y+5])`).

### The rewrite

For each expression `e_i = c_i * x_i + b_i`:
- Compute the value domain `D_i = {c_i * v + b_i : v ∈ domain(x_i)}` (sorted, deduplicated).
- Per-expression EXACT_1 over the m_{i,v} indicators (one per value v ∈ D_i).
- Per-value AT_MOST_1 over expressions that admit each v.
- Channelling: `sum_v v * m_{i,v} == c_i * x_i + b_i`, generalising the v0.4.0a6 plain-variable channelling.

### Behavior

- Single-variable affine (any coefficient, any offset): rewritten with channelling. **Verified end-to-end** via the v0.4.0a1 solution-equivalence verifier on mixed offsets (`x+1, y+2, z` → 36 valid assignments preserved) and mixed coefficients (`-x, y+5, 2*z` → 56 valid assignments preserved).
- Multi-variable expressions (e.g., `x + y`): still pass through unchanged. Caller's `NotImplementedError` catch falls back to copying the constraint as-is.

### Tests

3 new tests (`test_v040a9_*`): single-variable affine offsets, mixed negative/scaled coefficients, and multi-variable pass-through. **280 tests total**, all passing.

Version bumped to 0.4.0a9.

## [0.4.0a8] — 2026-05-26 (alpha)

**Correction to the v0.3.0a2 weight-1 augmented identity claim.** The v0.3.0a2 release shipped `matchgate_identity_augmented_weight_1_arity_n_odd` as "tightening the realisability check for arity ≥ 5 odd." The parity-pair argument shows this only kicks in at **even** arities.

### The math

The identity pairs τ(weight 1) × τ(weight n−1). For both factors to be non-zero on the strict odd-parity branch — and the identity to actually constrain that branch — both factor weights must be odd. Weight-(n−1) is odd ⇔ n is even. So:

- **Arity 4 odd:** meaningful (weight-1 × weight-3, both odd) ✓
- **Arity 5 odd:** **vacuous** — weight-4 entries are 0 on odd-parity branch, formula reduces to 0 = 0
- **Arity 6 odd:** meaningful (weight-1 × weight-5, both odd) ✓
- **Arity 7 odd:** **vacuous**
- **Arity 8 odd:** meaningful (weight-1 × weight-7)
- General: meaningful at even arities, vacuous at odd

### Changes

- `realizability_subvariety_non_symmetric` now only adds the augmented identity to `odd_eqs` at even arities. At odd arities (5, 7, 9, ...) the subvariety relies on the standard 4-term Plücker enumeration alone — which was always what the subvariety actually constrained anyway, since the augmented identity contributed 0 = 0 on the odd-parity branch.
- `matchgate_identity_augmented_weight_1_arity_n_odd` docstring rewritten to make the same-parity-pair constraint explicit. The function itself is unchanged (still returns the formal expression on the ambient τ-space), the correction is about how it is *used*.

### Honest scope

The "higher-order augmented-Pfaffian Plücker relations" mentioned in the v0.3.0a2 docstring (e.g., weight-3-with-complement at arity 6) turn out to be more subtle than a simple "weight-w paired with complement" ansatz. The natural antisymmetric sign conventions (e.g., (-1)^Σ T) cancel pairwise under T ↔ T̄ symmetry, giving a formally-zero formula. The genuine higher-order Plücker relations on the augmented (n+1)×(n+1) skew matrix have more complex sign structure derived from Sylvester/Stembridge-style Pfaffian Plücker identities, not from an empirical "weight-w with complement" pattern. Deriving them cleanly is research-grade work and is not in this iteration.

### Tests

- `test_v030a2_arity_5_subvariety_includes_augmented` (which asserted the now-incorrect behaviour) removed and replaced with:
- `test_v040a8_augmented_identity_vacuous_at_odd_arity` — checks that the symbolic formula at n=5 is non-trivial as a polynomial in free τ symbols but reduces to 0 when even-weight entries are set to 0 (the odd-parity branch); confirms the subvariety builder behaves consistently.

**278 tests total**, all passing.

### Docs

`docs/insights-and-techniques.md` §1.5 updated with the "same-parity-pair constraint" subsection and an explicit correction note about the v0.3.0a2 claim. The new "Honest scope" paragraph documents why naïve weight-3 ansatzes don't work.

Version bumped to 0.4.0a8.

## [0.4.0a7] — 2026-05-26 (alpha)

**Third chart of 𝓜 = the identity-basis chart.** Closes the §5.1 doc loop: the 2-chart cover (primary + secondary) was known to miss the identity basis. v0.4.0a7 ships the identity chart and flips Holant^c from "provably infeasible for any 𝓕" (the §5.1 corollary on the 2-chart cover) to "positively feasible for any identity-realisable 𝓕."

### Mathematical content (the load-bearing observation)

The "missing locus" of the 2-chart cover is **exactly the single equivalence class of the identity basis**, *not* a 1-dim stratum as one might first expect. Bases like β = [[1, x], [0, 1]] for x ≠ 0 are equivalent under row-swap + row-rescaling to secondary-chart bases at (u, v) = (0, 1/x). Symmetrically, β = [[1, 0], [y, 1]] for y ≠ 0 is equivalent to primary at (u, v) = (1/y, 0). The only point of 𝓜 genuinely uncovered is identity itself.

So the "third chart" is a single point. At identity, the pullback is the identity map (τ = σ), and the realisability condition becomes "σ already has parity-zero structure on some branch": σ_k = 0 for all odd k (even branch) or σ_k = 0 for all even k (odd branch).

### Behavioral consequence

Holant^c with F = {EQ_2}, **previously infeasible in primary + secondary** (δ_0 fails primary with τ = (1, 1); δ_1 fails secondary with τ = (1, 1)), is now **feasible at the identity chart**: EQ_2 = (1, 0, 1) has σ_1 = 0 (even branch ✓), δ_0 has σ_1 = 0 (even branch ✓), δ_1 has σ_0 = 0 (odd branch ✓). All three are independently identity-realisable. By contrast, OR_3 = (0, 1, 1, 1) is not identity-realisable on any branch, so Holant^c{OR_3} remains infeasible across all three charts (correct Cai–Lu–Xia behaviour for the non-identity-realisable sub-family).

### Added

- `chart="identity"` option for `realizability_subvariety`, `_pullback_tau`, `_holant_c_unary_subvariety`. At identity the pullback is τ = σ (the identity map).
- `intersect_subvarieties` has a dedicated identity-chart code path: equations are concrete (no U/V symbols), each signature picks its parity branch independently, feasibility = "every signature has at least one branch with all equations zero."
- `srp_solve_multi_chart` and `srp_solve_holant_c_multi_chart` now try identity as the third chart when primary and secondary both fail. The chart annotation in the result's `notes` field identifies which chart succeeded.

### Tests

- 2 existing tests updated (`test_v030a3_holant_c_eq2_infeasible_*`, `test_v030a3_holant_c_empty_f_*`) to assert the new identity-chart positive cases.
- 5 new tests: identity-chart pullback is identity, EQ_2 is identity-realisable while EQ_3 = (1, 0, 0, 1) is not, OR_3 remains infeasible across all three charts, multi-chart SRP tries identity, and the cross-chart guard rejects mixing identity with primary.

**278 tests total**, all passing.

### Docs

`docs/insights-and-techniques.md` §5.2 written from scratch: the load-bearing argument that the missing locus is a single point (not a stratum), the identity-chart semantics (τ = σ), the EQ_2 worked example, and explicit reference to Cai–Lu–Xia's Holant^c dichotomy as context for the positive sub-family.

Version bumped to 0.4.0a7.

## [0.4.0a6] — 2026-05-26 (alpha)

**`ALL_DIFFERENT` model-level rewrite for CP-SAT.** Closes the last open item from the v0.4.0a0 rewriter: `rewrite_cpsat_model` now materialises the per-(variable, value) channelling rewrite for `AddAllDifferent` constraints, completing the rewriter's coverage of the six recognised constraint kinds.

### The rewrite

For `ALL_DIFFERENT(x_1, ..., x_n)` where each x_i takes values from domain D_i:

- Introduce n × Σ|D_i| auxiliary booleans m_{i,v}, one per (variable, value) pair with v ∈ D_i. Each m_{i,v} is the indicator "x_i takes value v".
- **Per-variable EXACT_1** (`AddExactlyOne(m_{i,*})` for each i): variable x_i takes exactly one value from its domain.
- **Per-value AT_MOST_1** (`AddAtMostOne(m_{*,v})` over all variables that admit v): each value taken by at most one variable. Skipped when only one variable admits v (vacuous).
- **Channelling** (`Add(sum_v v * m_{i,v} == x_i)`): the linear equation linking the indicator booleans to the original integer variable. Combined with EXACT_1, this forces x_i to equal the witnessed value.

All structural constraints (EXACT_1, AT_MOST_1) are rank-1 atoms in matchgate terms. Verified end-to-end against the v0.4.0a1 solution-equivalence verifier on uniform domains (4 vars × 4 values: 24 permutations preserved), non-uniform domains (3 vars with overlapping/distinct ranges: 21 valid assignments preserved), and ALL_DIFFERENT + objective (3 vars × 3 values, optimal objective 3.0 preserved).

### Honest scope

Restricted to ALL_DIFFERENT on plain integer variables. ALL_DIFFERENT with affine expressions inside (e.g., `AddAllDifferent([x + 1, y + 2])`) is detected and passed through unchanged rather than erroring; affine-expression support is a future extension. Large value domains create n × |D| aux booleans, so the rewrite is best suited to small/discrete domains (typical of scheduling, assignment, rostering use cases — not e.g. ALL_DIFFERENT on 32-bit integers).

### Tests

4 new tests in `tests/test_holant_tools.py`:

- `test_v040a6_all_different_uniform_domain_round_trip`: 4 vars × 4 values, 24 permutations preserved.
- `test_v040a6_all_different_non_uniform_domains`: 3 vars with domains {0,1,2}, {1,2,3}, {0,1,2,3,4}.
- `test_v040a6_all_different_with_objective`: minimisation objective preserved.
- `test_v040a6_all_different_affine_expressions_pass_through`: affine fallback works (no exception, pass-through behaviour).

**273 tests total**, all passing.

Version bumped to 0.4.0a6.

## [0.4.0a5] — 2026-05-26 (alpha)

**Dart-chain intersection fixes the §2.7 known limitation.** The v0.4.0a3 walks formula (`direction_aware_intersection_walks`) had a degree-3-vertex blindspot — its "Rule 2: 4-dart alternation in rotation order" requires 4 distinct rotation positions, impossible at degree 3. Stress-testing on 200 random rotation systems found 167/200 (83.5%) `degenerate` cases.

### Added — `holant_tools.genus.dart_chain_intersection`

Passage-arc cyclic-interleaving formula. At each shared vertex v, the contribution is 1 mod 2 iff exactly one of β's endpoints lies strictly inside α's open CCW arc (the arc between α_in and α_out in v's rotation, exclusive of both endpoints). This works at degree-3 vertices because it doesn't require 4 distinct rotation positions; shared-dart cases (parallel/antiparallel) correctly contribute 0 because shared endpoints lie on the boundary of the arc, not strictly inside.

### Stress-test results

| classification | v0.4.0a3 walks | v0.4.0a5 dart-chain |
|---|---|---|
| `symplectic_canonical` | 3 (1.5%) | 31 (15.5%) |
| `full_rank_non_canonical` | 30 (15%) | 169 (84.5%) |
| `degenerate` | 167 (83.5%) | **0** |

The dart-chain primitive gives a non-degenerate intersection matrix on the canonical homology basis in 200/200 random rotation systems across K_5, K_{3,3}, K_7, K_8, Heawood — vs 33/200 for the walks formula.

### Changes

- `symplectic_basis` (genus ≥ 2 branch) now uses `dart_chain_intersection` instead of `direction_aware_intersection_walks`. The Gauss–Jordan permutation step then reduces the (non-degenerate) matrix to canonical symplectic form. The walks formula is retained for backward compatibility but should not be used in new code.
- 2 new regression tests in `tests/test_genus_kasteleyn.py` exercising the dart-chain primitive on the 4×4 torus and Petersen Σ_2 (the latter checks for full rank rather than canonical form, since dart-chain correctly reports Petersen Σ_2 as non-canonical — the walks formula coincidentally gave canonical via cancelling blindspots).
- `docs/insights-and-techniques.md` §2.7 rewritten to lead with the dart-chain corrected primitive; the previous failure-mode-and-diagnostic version is preserved as §2.7-historical for context.

**269 tests total**, all passing.

Version bumped to 0.4.0a5.

## [0.4.0a4] — 2026-05-26 (alpha)

**Basis-aware matchgate rank (parity-split rank-≤-2 theorem) migrated from internal research.** Closes the §3.5 loop in `docs/insights-and-techniques.md` — the section now points at code in the public package instead of an internal research path.

### Added — `holant_tools.matchgate_rank` (basis-aware extensions)

- `basis_aware_matchgate_rank(sigma, max_rank=1, modulus=None)` — for symmetric signatures, the basis-aware matchgate rank is provably in {0, 1, 2}. r=1 is decided via `srp_solve`; r=2 (when `max_rank≥2`) is constructed explicitly via the parity-split decomposition: pick any β = (u, v) with u ≠ v, split the pullback τ into even-parity and odd-parity halves, and inverse-pull each back to standard coordinates. Returns a `BasisAwareMatchgateRankResult` carrying the rank, witness basis, parity branch (rank 1) or decomposition components (rank 2), and the comparison standard-basis rank.
- `verify_basis_aware_matchgate_rank_decomposition(sigma, result)` — hand-buildable corruption-detection verifier. For rank 1, checks that σ's pullback under the witness basis vanishes on the claimed parity branch. For rank 2, checks (i) σ₁ + σ₂ = σ componentwise and (ii) each σᵢ is matchgate-realisable on the common basis with its claimed branch. Reason codes: `verified_ok`, `zero_claimed_but_nonzero`, `rank_1_witness_parity_fails`, `rank_2_sum_mismatch`, `rank_2_component_not_matchgate`, `missing_required_data`, `undecided_skip`.
- `configuration_basis_aware_matchgate_rank(signatures, max_rank=1, modulus=None)` — configuration-level variant. For a collection 𝓕 of symmetric signatures, the configuration-level basis-aware rank is also in {0, 1, 2}: 0 iff every σᵢ is zero, 1 iff 𝓕 is SRP-feasible (Cai–Lu 2011 shared basis witness), 2 iff SRP-infeasible (uniform parity-split on the common basis (1, −1) gives a rank-2 decomposition for every signature simultaneously). The configuration-level theorem is the natural extension of the single-signature parity-split argument.
- `verify_configuration_basis_aware_matchgate_rank_decomposition(signatures, result)` — verifier enforcing the shared-basis constraint that distinguishes configuration-level rank from per-signature rank.

### Added — `holant_tools.realizability.inverse_pullback_tau`

Migrated from internal research as a public utility. Given a τ vector in β-coordinates and a concrete basis (u, v), returns σ in standard coordinates. Used by the basis-aware rank-2 construction; useful independently for moving between coordinate systems on 𝓜.

### Tests

`tests/test_basis_aware_rank.py` — 19 new tests covering rank 0/1/2 happy paths, the parity-split reconstruction, the single-signature verifier with two hand-crafted corruption tests (sum mismatch, component-not-matchgate), and the configuration-level verifier with three corruption tests (basis mismatch, per-signature corruption, length mismatch). **267 tests total**, all passing.

### Docs

`docs/insights-and-techniques.md` §3.5 ("Parity-split rank-≤-2 theorem"): updated the **Where** pointer to `holant_tools/matchgate_rank.py` and sharpened the **What this insight implies** paragraph to state the configuration-level analogue (also rank-≤-2; rank-1 iff SRP-feasible, rank-2 otherwise).

Version bumped to 0.4.0a4. `pip install holant-tools` (without `--pre`) still resolves to v0.3.0 stable.

## [0.4.0a3] — 2026-05-26 (alpha)

**Full genus-g Kasteleyn / Galluccio–Loebl pipeline.** The genus-1 and genus-2 branches of `kasteleyn_orient_genus_g` are now implemented and verified end-to-end against brute-force perfect-matching counts on the 4×4 torus (PM = 272) and the Petersen graph embedded on Σ₂ (PM = 6).

### Added — `holant_tools.genus`

A new module for the genus coordinate of the viewing frame and for the homology-level inputs the Kasteleyn construction needs.

- `genus_from_rotation_system` — extract the genus of a cellular embedding from a rotation system via Euler's formula (validates the rotation system; rejects self-loops, multi-edges, asymmetric edge lists, and disconnected graphs).
- `homology_generators` — extract 2g cycles in H₁(Σ_g; ℤ/2) via the spanning-tree + restricted-dual-spanning-tree construction.
- `intersection_number_mod_2`, `intersection_matrix` — symmetric mod-2 intersection form on cycles.
- `direction_aware_intersection_walks` — direction-sensitive intersection on directed cycle walks; handles the edge-overlap case that the symmetric `intersection_number_mod_2` conservatively zeros (see `docs/insights-and-techniques.md` §2.6 and §2.7).
- `symplectic_basis` — upgrade canonical homology generators to a symplectic basis. For g=1 includes a search fallback over fundamental cycles when the canonical extraction is non-symplectic (e.g., 4×4 torus). For g≥2 uses direction-aware intersection on walks and falls back to edge-set Gauss–Jordan with Cimasoni-2012-style dart splitting at shared vertices.
- `poincare_dual_cocycle_linear_system`, `poincare_dual_cocycle_general` — Poincaré-dual cocycle on edges via linear system over GF(2). The linear-system formulation (cocycle conditions on faces + pairing constraints on basis cycles + tree-gauge) bypasses the edge-overlap conservative-zero limitation of intersection-based PD cocycle constructions. See `docs/insights-and-techniques.md` §2.5.
- `cycle_to_edge_set`, `edge_set_xor` — utilities for cycle-space algebra over GF(2).

### Extended — `holant_tools.kasteleyn`

- `kasteleyn_orient_genus_g(vertices, edges, rotation, genus)` — full pipeline. Returns the 2^{2g} Kasteleyn-oriented antisymmetric matrices indexed by spin structures in (ℤ/2)^{2g}, ready to pass to `holant_genus_g`.
  - g=0: wraps planar `kasteleyn_orient`.
  - g=1: base orientation + 2 PD cocycles via linear-system construction + 4 spin-structure twists.
  - g≥2: base orientation + 2g PD cocycles + 2^{2g} twists + automatic spin-structure base alignment via shift discovery (see `docs/insights-and-techniques.md` §2.8). The "shift" is the spin structure the base orientation implicitly chooses; we discover it empirically as the cocycle-label shift that produces the largest-magnitude GL sum (= the cohomology-consistent labeling).
- `base_kasteleyn_orientation_genus_g` — the genus-g analogue of `kasteleyn_orient`'s dual-tree-fixup step. Returns a `BaseKasteleynOrientation` with the orientation matrix, the root face, and the final per-face parity vector.
- `perfect_matching_count_brute_force(vertices, edges)` — backtracking PM counter for use as a ground-truth oracle in pipeline tests.

### Tests

`tests/test_genus_kasteleyn.py` — 17 new tests covering genus extraction, homology generators, symplectic basis (g=1 canonical + g=2 Petersen via direction-aware), base Kasteleyn orientation, the full pipeline end-to-end (4×4 torus → 272, Petersen Σ₂ → 6), and the brute-force PM counter as ground-truth oracle. **248 tests total**, all passing.

### Public docs

`docs/insights-and-techniques.md` §§2.5–2.8 document the four novel implementation techniques uncovered while building this pipeline (linear-system PD cocycle, direction-aware walks intersection, spin-structure base alignment, the bilinearity-vs-direction tradeoff).

Version bumped to 0.4.0a3. `pip install holant-tools` (without `--pre`) still resolves to v0.3.0 stable.

## [0.4.0a2] — 2026-05-26 (alpha)

**AT_LEAST_K rewriter fix discovered by the v0.4.0a1 verifier.** `_apply_at_least_k_rewrite` in v0.4.0a0 was implemented as identical to `_apply_exact_k_rewrite`, which enforces `sum == K` rather than `sum >= K`. The v0.4.0a1 verifier flagged this on its first AT_LEAST_K test (11 feasible original solutions, only 6 in the buggy rewrite). v0.4.0a2 ships the fix.

### The fix

The structural pieces of the rewrite are unchanged (K per-slot EXACT_1 + per-variable AT_MOST_1). The bug was in the linking: the v0.4.0a0 code used `AddMaxEquality(x_i, m_{i,*})`, which enforces `x_i = OR(m_{i,*})` — i.e., `x_i = 1` *iff* witnessed. The correct semantics for AT_LEAST_K is the one-way implication `m_{i,j} -> x_i`: witnessed implies 1, but `x_i` may also be 1 without being witnessed. v0.4.0a2 replaces the bi-directional linking with `AddImplication(aux[i][j], var_objs[i])` per `(i, j)`.

Also updates `_rewrite_at_least_k` in `diagnostic.py` (the abstract blueprint layer) to document the one-way linking honestly. The structural ConstraintSpec list returned by the blueprint was unchanged by the bug — only the `aux_constraints_description` and `explanation` strings claimed the wrong linking semantics.

### Tests

`test_v040a1_verify_at_least_k_round_trip` (introduced in v0.4.0a1 as a bug-detection test) flips to assert equivalence: the original `sum(xs) >= 2` on 4 booleans has 11 feasible solutions (C(4,2)+C(4,3)+C(4,4) = 6+4+1), and the v0.4.0a2 rewrite reproduces all 11 via aux-variable marginalisation. **231 tests total**, all passing.

Version bumped to 0.4.0a2. `pip install holant-tools` (without `--pre`) still resolves to v0.3.0 stable.

## [0.4.0a1] — 2026-05-26 (alpha)

**Solution-equivalence verifier closes the trust gap left by v0.4.0a0.** The v0.4.0a0 rewriter shipped with one small equivalence test (objective-value match on a 4-project / 2-team instance); without a general verifier, trust in the rewriter rested on that single test. v0.4.0a1 ships `verify_cpsat_rewrite_equivalence`: any caller can now confirm that `rewrite_cpsat_model` preserved the feasible set on the original variables for their own instance.

### Added — `holant_tools.diagnostic_cpsat.verify_cpsat_rewrite_equivalence`

```python
result = rewrite_cpsat_model(model)
verdict = verify_cpsat_rewrite_equivalence(model, result)
if verdict.equivalent:
    solver.Solve(result.rewritten_model)
else:
    # verdict.reason_code says how the rewrite is wrong:
    #   VERIFY_REASON_MISSING_SOLUTIONS  -> rewrite is OVER-constrained
    #   VERIFY_REASON_SPURIOUS_SOLUTIONS -> rewrite is UNDER-constrained
    #   VERIFY_REASON_OBJECTIVE_MISMATCH -> sets agree, optima differ
    raise RewriteVerificationError(verdict.reason_text)
```

The verifier:
- Enumerates all feasible solutions of both the original and rewritten model (with objectives stripped, so enumeration is over *feasibility*, not optimality).
- Projects each rewritten solution onto the original variable indices and compares the resulting set with the original's feasible set.
- On `equivalent=False`, returns up to 5 concrete `missing_witnesses` (assignments feasible in the original but not in the rewritten) or `spurious_witnesses` (the converse).
- Optionally re-solves both with the objective intact and confirms the optimal values match (`check_objective=True` by default).

### Reason codes — `VERIFY_REASON_*`

| Constant | Meaning |
|---|---|
| `VERIFY_REASON_EQUIVALENT` | Feasible sets match; rewrite is verified for this instance |
| `VERIFY_REASON_TRIVIAL` | Rewriter returned `helped=False`; equivalence holds by construction (no enumeration performed) |
| `VERIFY_REASON_MISSING_SOLUTIONS` | Original has feasible solutions absent from rewritten — OVER-constrained |
| `VERIFY_REASON_SPURIOUS_SOLUTIONS` | Rewritten projects to solutions infeasible in original — UNDER-constrained |
| `VERIFY_REASON_OBJECTIVE_MISMATCH` | Feasible sets match but optimal objective differs |
| `VERIFY_REASON_ENUMERATION_INCOMPLETE` | Enumeration hit the limit; equivalence cannot be confirmed |

### Bug discovered: `_apply_at_least_k_rewrite` is wrong (fixed in v0.4.0a2)

The verifier immediately found a real bug. `_apply_at_least_k_rewrite` in v0.4.0a0 was implemented as identical to `_apply_exact_k_rewrite`, which enforces `sum == K` instead of `sum >= K`. Running the verifier on `AT_LEAST_2` over 4 booleans (11 feasible solutions) against the v0.4.0a0 rewrite (which yields only the 6 weight-2 cases) returns `equivalent=False` with `VERIFY_REASON_MISSING_SOLUTIONS` and the weight-3 / weight-4 witnesses. This is exactly the kind of bug the verifier exists to catch. Fixed in v0.4.0a2.

### Compatibility fix: ortools 9.15+

v0.4.0a0 shipped before ortools 9.15, which removed the protobuf-style `WhichOneof`, `HasField`, `ClearField`, and `CopyFrom` from the Python wrapper. v0.4.0a1 detects the new snake_case API (`has_<field>()`, `clear_<field>()`, `copy_from`) and falls back to the legacy names when available, so the rewriter and verifier work on both ortools 9.14 and 9.15+. Also updates test cases and the v0.4.0a0 example to use `Add(... <= k)` instead of the removed `AddLessOrEqual`.

### Tests

6 new tests for v0.4.0a1, **231 tests total**, all passing on ortools 9.15.6755 + protobuf 6.33.6:
- Trivial pass when rewriter returns `helped=False`
- AT_MOST_K end-to-end round-trip (14 feasible solutions, objective preserved)
- EXACT_K (SUM_EQ) end-to-end round-trip (C(4,2) = 6 solutions)
- AT_LEAST_K verifier catches the rewriter bug (load-bearing: documents the discovery)
- Hand-built OVER-constrained corruption → `MISSING_SOLUTIONS`
- Hand-built UNDER-constrained corruption → `SPURIOUS_SOLUTIONS`

The last two tests are critical: without them, the verifier could silently always return `equivalent=True`. The hand-built corruptions confirm the verifier actually detects bugs.

### What v0.4.0a1 closes (and what remains)

✓ **Closed**: solution-equivalence verifier (rigorous semantics for small instances). The v0.4 rewriter line is now bug-discoverable, not just plausible.

⏳ **Remaining for v0.4**: Gurobi / MiniZinc / Z3 / DIMACS wrappers; ALL_DIFFERENT model-level rewrite; programmer's guide doc. (AT_LEAST_K rewriter fix shipped in v0.4.0a2 the same day.)

Version bumped to 0.4.0a1. `pip install holant-tools` (without `--pre`) still resolves to v0.3.0 stable.

## [0.4.0a0] — 2026-05-25 (alpha)

**`rewrite_cpsat_model`: the v0.3.0a6 abstract rewrite blueprint materialised into a runnable CP-SAT model.** This is the **headline practical capability** the v0.3 diagnostic-layer line was preparing: an average programmer can now do `result = rewrite_cpsat_model(model)` and get back a rewritten CP-SAT model (or a clear "we can't help here" signal).

### Added — `holant_tools.diagnostic_cpsat.rewrite_cpsat_model`

```python
result = rewrite_cpsat_model(model)
if result.helped:
    solver.Solve(result.rewritten_model)   # we materially improved the model
else:
    solver.Solve(model)                    # we can't help; result.help_reason_code says why
```

The rewriter:
- Takes a `cp_model.CpModel`, returns a `CPSATRewriteResult`.
- Detects rank-explosive constraints (`AT_MOST_K` with k>1, `EXACT_K` with k>1, `AT_LEAST_K` with k>1, `SUM_EQ` with k>1) via the v0.3.0a5 extractor.
- Materialises the v0.3.0a6 time-slot blueprint into actual CP-SAT calls: per-slot `AddAtMostOne` (or `AddExactlyOne`) + per-variable `AddAtMostOne` + linking via `AddMaxEquality`.
- Preserves original variable indices (originals at `[0, num_original_variables)`; auxiliaries after).
- Preserves the objective.
- Copies non-rewritten constraints at the protobuf level.

### The "we can't help here" signal — wired in as a first-class field

`CPSATRewriteResult.helped: bool` is the headline programmatic signal:
- **`True`**: rewriter applied at least one rewrite; calling code should solve `rewritten_model`.
- **`False`**: rewriter could not improve this model; `rewritten_model` is equivalent to the input.

`CPSATRewriteResult.help_reason_code: str` is a stable enum (use module-level constants for branching):

| Constant | Meaning |
|---|---|
| `HELP_REASON_REWROTE` | At least one rewrite applied (`helped=True`) |
| `HELP_REASON_EMPTY_MODEL` | Model has no constraints |
| `HELP_REASON_ALL_ALREADY_RANK_1` | Every recognised constraint is already a rank-1 atom (EXACT_1 / AT_MOST_1 / AT_LEAST_1) |
| `HELP_REASON_NO_RECOGNISED_PATTERNS` | Model has constraints but none match the diagnostic's recognised patterns (intervals, table, automaton, etc.) |
| `HELP_REASON_REWRITES_DISABLED` | Caller passed `rewrite_kinds=[]` (or none of the model's kinds are in the caller's allowlist) |

`CPSATRewriteResult.help_reason_text: str` is a human-readable single-sentence explanation suitable for logging.

### Why the explicit signal matters

Many models do not benefit from time-slot rewrites. Without the explicit `helped` flag, calling code would have to either (a) trust the rewriter blindly (sometimes slower than the original), or (b) compare constraint counts heuristically (fragile). With the flag, calling code can dispatch cleanly:

```python
result = rewrite_cpsat_model(model)
model_to_solve = result.rewritten_model if result.helped else model
solver.Solve(model_to_solve)
```

### Added — worked example `examples/14-cpsat-rewrite/`

End-to-end demo: 8 projects × 4 teams assignment with `AT_MOST_3` capacity. Shows extract → diagnose → rewrite → solve both → verify equivalence. README documents the workflow and is honest about when the rewrite delivers a real speedup (large instances with deep AT_MOST_K-driven search) vs when it doesn't (small/already-well-structured).

### Honest scope

What this release ships:
- ✓ `rewrite_cpsat_model` for the linear-sum AT_MOST_K / EXACT_K / AT_LEAST_K / SUM_EQ patterns.
- ✓ Explicit `helped` / `help_reason_code` signal for clean dispatch.
- ✓ Preservation of original variable indices and the objective.
- ✓ Pass-through of non-rewritten constraints via protobuf copy.
- ✓ Worked example with full extract / diagnose / rewrite / solve / verify cycle.

What this release does NOT ship:
- ❌ ALL_DIFFERENT model-level rewrite. The diagnostic flags it but the rewriter conservatively copies it as-is (CP-SAT handles ALL_DIFFERENT natively; the rewrite benefit is marginal and risks bugs around integer-variable semantics).
- ❌ Exhaustive coverage of all CP-SAT constraint kinds for pass-through. Intervals / cumulative / table / automaton are copied at the protobuf level (works for index-only variable references; not exhaustively tested across every constraint type).
- ❌ Solution-equivalence verifier (sample solutions on original and rewritten, marginalise aux variables, check). The single small-instance test in this release establishes a foundation; a general verifier is a follow-on.
- ❌ Gurobi / MiniZinc / Z3 / DIMACS equivalents.

### Tests

6 new tests for v0.4.0a0, **225 tests total** when run with `ortools` installed; all v0.4.0a0 tests skip cleanly when ortools is absent:
- AT_MOST_K rewrite produces `helped=True` with `HELP_REASON_REWROTE`
- All-EXACT_1 input yields `helped=False` with `HELP_REASON_ALL_ALREADY_RANK_1`
- Empty model yields `HELP_REASON_EMPTY_MODEL`
- `rewrite_kinds=[]` yields `HELP_REASON_REWRITES_DISABLED`
- Original variable indices preserved in rewritten model
- **Solution-equivalence verified**: on a small 4-project / 2-team / AT_MOST_3 / minimize-cost instance, both original and rewritten models solve to the same optimal objective value (the most direct correctness test we can run; broader instances require a dedicated verifier).

### What v0.4.0a0 closes (and what remains)

✓ **Closed**: the diagnostic-layer arc end-to-end. Average programmers can now go `model → diagnose → rewrite → solve` with one function call per step, and the library is honest about when it can't help.

⏳ **Remaining**: Gurobi / MiniZinc / Z3 / DIMACS wrappers; solution-equivalence verifier; ALL_DIFFERENT model-level rewrite; programmer's guide doc.

Version bumped to 0.4.0a0 (back to alpha for the v0.4 line). **Note**: `pip install holant-tools` (without `--pre`) still resolves to v0.3.0 stable.

## [0.3.0] — 2026-05-25 (stable)

**v0.3 line graduates to stable.** Promotes the v0.3 work (seven alphas a0–a6) to the new default `pip install holant-tools` target, replacing v0.2.0. Development status raised from "3 - Alpha" to "4 - Beta" (still 0.x semantic version: the API has stabilised for the v0.3 line but may evolve in v0.4).

### What v0.3 adds over v0.2.0

| Capability | Module | Added in |
|---|---|---|
| General-arity Plücker matchgate identities (non-symmetric arity ≥ 5) | `non_symmetric.py` | v0.3.0a0 |
| Multi-chart M coverage (primary + secondary charts) | `realizability.py`, `srp_solver.py` | v0.3.0a1 |
| Augmented-Pfaffian weight-1 identity (arity ≥ 5 odd, partial) | `non_symmetric.py` | v0.3.0a2 |
| **Holant^c variant** (free pinning {δ_0, δ_1}) | `srp_solver.py` | v0.3.0a3 |
| **Planar tropical Pfaffian API** (signpost; not yet O(n^{3/2})) | `tropical.py` | v0.3.0a4 |
| **Encoding-selection diagnostic** + **optional CP-SAT wrapper** | `diagnostic.py`, `diagnostic_cpsat.py` | v0.3.0a5 |
| **Pattern-rewriting transformer** (abstract time-slot blueprints) | `diagnostic.py` | v0.3.0a6 |

### Honest scope (what v0.3.0 stable DOES and DOES NOT ship)

**Genuine new capabilities**:
- Multi-chart M coverage closes the v0.2 known limitation about chart-1-only.
- Holant^c variant API at the matchgate-SRP level (semantically correct, even though the current 2-chart system makes it provably infeasible for any F — a correct Cai-Lu finding).
- Encoding-selection diagnostic: per-constraint matchgate rank + monolithic/time-slot/hybrid recommendation. CP-SAT extraction for 7 common call patterns.
- Pattern-rewriting transformer: structural blueprint for time-slot rewrites of AT_MOST_K / EXACT_K / AT_LEAST_K / SUM_EQ / ALL_DIFFERENT, with rank-1 atomic rewritten constraints + auxiliary variable counts.

**API stubs and signposts** (intentional, documented):
- Planar tropical Pfaffian dispatches to Edmonds O(n³); the Klein O(n^{3/2}) algorithm is future work. The API is stable for downstream code.
- Augmented-Pfaffian: the *most-important* identity at arity ≥ 5 odd is shipped (a strict tightening over standard Plücker alone); higher-order augmented relations remain research-grade.

**Deferred research / engineering**:
- Holant* variant (different basis framework — identity-basis matchgate realisability).
- CP-SAT model construction from the rewrite blueprint (requires faithful copying of all CP-SAT constraint kinds; v0.3.0a7+).
- Gurobi / MiniZinc / Z3 / DIMACS translation layers.
- Solution-equivalence verifier for rewritten models.
- Klein 2007 / Borradaile-Klein planar matching algorithm.
- Higher-order augmented-Pfaffian Plücker relations.

### Tests

**219 tests passing** across all v0.1 + v0.2 + v0.3 modules. No new tests in this stable graduation commit (the alpha-line tests are the ones that establish stability).

### Compatibility

- **Backward-compatible with v0.2.0** for all public APIs that were present in v0.2.0. The v0.3 alphas only added new modules (`diagnostic.py`, `diagnostic_cpsat.py`) and new functions/dataclasses in existing modules; no removals or signature changes.
- **`pip install holant-tools`** now resolves to v0.3.0 (default stable).
- **`pip install holant-tools==0.2.0`** still works for users who want to pin to v0.2.0.

### Versioning

Version bumped to **0.3.0**. Development status classifier changed from "3 - Alpha" to "4 - Beta".

## [0.3.0a6] — 2026-05-25 (alpha)

**Pattern-rewriting transformer (abstract time-slot rewrites).** The v0.3.0a5 diagnostic identifies WHICH constraints should be rewritten to escape rank-explosive monolithic encodings; v0.3.0a6 ships the rewriter that produces the rewrite blueprint. Each rank-explosive constraint is mapped to a list of rank-1 atomic constraints (AT_MOST_1 / EXACT_1) plus auxiliary variables and linking constraints.

### The time-slot rewrite (the v0.1.9 refinement, generalised)

A constraint `AT_MOST_K(x_1, ..., x_n)` is monolithically rank ≈ `ceil(K/2) + 1` (rank-explosive). The rewrite:

1. Introduce `n × K` auxiliary boolean variables `m_{i,j}` for `i ∈ [n], j ∈ [K]`. Read `m_{i,j}` as "variable i occupies slot j".
2. Replace the original with `K` per-slot `AT_MOST_1` constraints + `n` per-variable `AT_MOST_1` constraints + `n` linking constraints (`x_i = OR(m_{i,*})`).
3. The original `AT_MOST_K` is implied: K slots × at most 1 occupant each = at most K active original variables.

The total constraint count goes UP (`K + 2n` constraints replacing 1), but each individual constraint becomes rank-1. The v0.1.9 empirical demonstration on HPC2N scheduling showed 28 orders of magnitude reduction from this style of rewrite — the structural-fingerprint coordinates predicted it.

### Added — `holant_tools.diagnostic`

```python
RewriteBlueprint(
    original: ConstraintSpec,
    rewritten_constraints: List[ConstraintSpec],
    aux_variable_count: int,
    aux_variable_naming: str,
    aux_constraints_description: List[str],
    is_noop: bool,
    explanation: str,
)

RewriteSetBlueprint(
    per_constraint: List[RewriteBlueprint],
    total_aux_variable_count: int,
    total_rewritten_constraint_count: int,
    original_constraint_count: int,
    rewrite_summary: str,
)

rewrite_to_time_slot(spec) -> RewriteBlueprint
rewrite_constraints(constraints) -> RewriteSetBlueprint
```

Per-kind rewrite behaviour:

| Kind | Rewrite output | Aux vars |
|---|---|---|
| `EXACT_1` | No-op (already rank-1) | 0 |
| `AT_MOST_K` with `k=1` | No-op (small-rank atom; cleaner semantics) | 0 |
| `AT_MOST_K` with `k>1` | `K` per-slot `AT_MOST_1` + `n` per-variable `AT_MOST_1` | `n*K` |
| `EXACT_K` / `SUM_EQ` | `K` per-slot `EXACT_1` + `n` per-variable `AT_MOST_1` | `n*K` |
| `AT_LEAST_K` | `K` per-slot `EXACT_1` (forces K slots filled) + `n` per-variable `AT_MOST_1` | `n*K` |
| `ALL_DIFFERENT` | `D` per-value `AT_MOST_1` + `n` per-variable `EXACT_1` | `n*D` |

All rewritten constraints are rank-1 by construction (AT_MOST_1 or EXACT_1 families).

### Honest scope

What this release ships:
- ✓ Structural rewrite blueprint for all six diagnostic constraint kinds.
- ✓ Aggregate `rewrite_constraints` with per-constraint blueprints + counts + human-readable summary.

What this release does NOT ship (deferred):
- ❌ **CP-SAT model construction** (`rewrite_cpsat_model`). The blueprint describes the rewrite at the matchgate level; producing a runnable rewritten CP-SAT model also requires faithfully copying ALL the constraint kinds that are NOT being rewritten (intervals, cumulative, table, automaton, etc.) — a larger engineering surface. Deferred to v0.3.0a7+.
- ❌ **Solution-equivalence verifier.** The rewrites are designed to be solution-equivalent on the original variables (with auxiliaries marginalised), but a separate verifier — sample solutions, check equivalence on originals — would be a useful follow-on.
- ❌ **Concrete auxiliary-variable construction.** `aux_constraints_description` is textual (human-readable). Materialising those into actual ConstraintSpecs would need a richer auxiliary-variable model than the current spec supports.

### Tests

7 new tests for v0.3.0a6, **219 tests total**, all passing:
- AT_MOST_K rewrite produces `K + n` rewritten constraints + `n*K` aux vars (with all rewritten constraints rank-1)
- EXACT_1 is a no-op
- AT_MOST_K with k=1 is a documented no-op (small-rank atom)
- EXACT_K rewrite uses per-slot EXACT_1
- ALL_DIFFERENT rewrite produces D AT_MOST_1 + n EXACT_1
- `rewrite_constraints` aggregates correctly over mixed input
- Summary format includes input/output counts + aux booleans

### What this v0.3.0a6 alpha closes (and what remains)

✓ **Closed**: the structural rewriter side of the encoding-selection direction. The diagnostic identifies the WHAT; this release provides the HOW (at the matchgate-structural level).

⏳ **Remaining**: concrete model construction (CP-SAT, Gurobi, MiniZinc); auxiliary-variable materialisation; solution-equivalence verifier.

Version bumped to 0.3.0a6. **Note**: `pip install holant-tools` (without `--pre`) still resolves to v0.2.0 stable.

## [0.3.0a5] — 2026-05-25 (alpha)

**Encoding-selection diagnostic layer (with optional CP-SAT integration).** Adds an explicit *diagnostic LAYER above industrial schedulers* — the headline practical role for the matchgate-rank apparatus. A user describes their constraint structure (or hands in an OR-Tools CP-SAT model), and the diagnostic returns per-constraint matchgate-rank under candidate encodings plus an aggregate **monolithic / time-slot / hybrid** encoding recommendation, BEFORE the underlying solver runs.

### Why this matters

CP-SAT and Gurobi do not natively see matchgate structure — they cannot tell that `AT_MOST_50` on 200 variables is structurally a rank-≈26 family that compiles to exponential branching, versus a time-slot rewrite that produces rank 1. The diagnostic gives the user this information up-front so they can choose the encoding before the solver burns hours on the wrong one. This is INDIRECT value (the solvers themselves don't get faster), but it provides specific capabilities the existing stack lacks.

### Added — `holant_tools.diagnostic` (no external deps)

The abstract diagnostic API. Recognises six constraint kinds and maps each to a symmetric matchgate signature for rank analysis:

| `kind` | Maps to symmetric signature | Monolithic rank | Time-slot rewrite |
|---|---|---|---|
| `EXACT_1` | `(0, 1, 0, ..., 0)` | **1** | already rank 1 |
| `AT_MOST_K` | `(1,)*+(0,)*` (1 at w≤k) | ≈ `ceil(k/2) + 1` | rank 1 via k slots |
| `EXACT_K` / `SUM_EQ` | `(0,...,1,...,0)` (1 at w=k) | typically ≥ 2 | rank 1 |
| `AT_LEAST_K` | `(0,)*+(1,)*` (1 at w≥k) | symmetric counterpart | rank 1 |
| `ALL_DIFFERENT` | (non-symmetric — advisory only) | n/a | rank 1 via per-value EXACT_1 |

Headline functions:
- `ConstraintSpec(kind, arity, k=, name=)` — abstract constraint descriptor.
- `constraint_to_signature(spec) -> Signature` — build the symmetric matchgate signature.
- `diagnose_constraints(constraints) -> EncodingDiagnostic` — per-constraint rank + aggregate recommendation.

`EncodingDiagnostic.recommended_encoding ∈ {"monolithic", "time_slot", "hybrid"}` with `reasoning` explaining the choice. `ConstraintDiagnostic` carries per-constraint `monolithic_rank`, `monolithic_complexity_class`, `time_slot_applicable`, `time_slot_rank`, `recommendation`.

### Added — `holant_tools.diagnostic_cpsat` (optional ortools dep)

CP-SAT wrapper. Conditional `ortools` import with a clear `ImportError` if missing (the rest of holant-tools is unaffected).

| CP-SAT call | Mapped to |
|---|---|
| `model.AddExactlyOne(vars)` | `EXACT_1` |
| `model.AddAtMostOne(vars)` | `AT_MOST_K(k=1)` |
| `model.AddBoolOr(vars)` | `AT_LEAST_K(k=1)` |
| `model.AddAllDifferent(vars)` | `ALL_DIFFERENT` (advisory) |
| `model.AddLessOrEqual(sum(bools), k)` | `AT_MOST_K(k)` |
| `model.AddGreaterOrEqual(sum(bools), k)` | `AT_LEAST_K(k)` |
| `model.AddEquality(sum(bools), k)` | `SUM_EQ(k)` |

Headline functions:
- `from_cpsat_model(model) -> CPSATExtractionResult` — extract ConstraintSpec list + record unmapped constraints for transparency.
- `diagnose_cpsat_model(model) -> EncodingDiagnostic` — one-shot extract + diagnose.

`CPSATExtractionResult.coverage_ratio` reports the fraction of the model's constraints the diagnostic covered.

### Honest scope

What this release ships:
- ✓ Abstract diagnostic API for the six listed constraint kinds.
- ✓ CP-SAT extraction for the seven recognised call patterns.
- ✓ Aggregate encoding recommendation (monolithic / time_slot / hybrid).

What this release does NOT ship:
- ❌ **A rewriter.** The diagnostic identifies opportunities but does NOT produce a rewritten model. The next direction (v0.3.0a6+) is `rewrite_cpsat_model(model)` that returns a time-slotted equivalent.
- ❌ **Interval / cumulative / table / automaton constraints.** These are recorded as `unmapped_constraints` in the extraction result; they're out of scope for the matchgate-mappable diagnostic. The diagnostic still runs on the recognised subset.
- ❌ **Non-symmetric matchgate analysis integration.** `ALL_DIFFERENT` is handled at coarse granularity (advisory recommendation only). The v0.3.0a0 non-symmetric framework (`non_symmetric.py`) is not yet wired into the diagnostic layer.
- ❌ **Verification.** The diagnostic does not check that recognised constraint patterns are *correctly* mapped; it trusts the structural pattern recognised in the protobuf.

### Tests

10 new tests for v0.3.0a5, **212 tests total**, all passing:
- ConstraintSpec validation (unknown kinds, out-of-range k, missing k)
- `constraint_to_signature` correctness for AT_MOST_K
- EXACT_1 has matchgate rank 1 (the rank-1 family confirmation)
- All-rank-1 input → recommend monolithic
- AT_MOST_K input → recommend time_slot
- Mixed rank-1 + rewritable → recommend time_slot
- Empty constraint list → trivial monolithic
- ALL_DIFFERENT advisory-only (no signature, time-slot recommendation)
- CP-SAT wrapper graceful degradation when ortools missing
- CP-SAT extraction on a real CpModel (skipped if ortools absent — currently the case in CI; the test still passes by skipping cleanly)

### What this v0.3.0a5 alpha closes (and what remains)

✓ **Closed**: encoding-selection diagnostic at the matchgate-rank level. The headline practical capability from the project's "diagnostic-layer above industrial schedulers" framing is now shipped.

⏳ **Remaining**: rewriter that produces the rewritten model (not just the recommendation); integration with non-symmetric matchgate analysis for ALL_DIFFERENT; richer CP-SAT constraint coverage (intervals, cumulative); equivalent wrappers for Gurobi / Z3 / MiniZinc.

Version bumped to 0.3.0a5. **Note**: `pip install holant-tools` (without `--pre`) still resolves to v0.2.0 stable.

## [0.3.0a4] — 2026-05-25 (alpha)

**Planar tropical Pfaffian API (signpost release).** Ships the `planar_tropical_pfaffian` entry point and `PlanarTropicalPfaffianResult` dataclass so that downstream code can adopt the API today; a future release will fill in the planar O(n^{3/2}) algorithm without breaking callers.

### Honest scope — this is an API surface, not a complexity improvement

> The function currently dispatches to the **same Edmonds-via-NetworkX O(n³) path** that `min_weight_perfect_matching` already uses. The `rotation_system` parameter is *recorded* in the result for diagnostics but **not algorithmically exploited yet**. The "planar" adjective in the function name is currently aspirational.

What this release ships:

1. The API: `planar_tropical_pfaffian(weights, rotation_system=None, tropical_zero=math.inf)`.
2. The result dataclass: `PlanarTropicalPfaffianResult` with `min_cost`, `matching`, `n_vertices`, `algorithm_used`, `is_planar_asserted`, `complexity_class`. The last three are migration-stable signals: downstream code branching on planar-vs-generic should read these rather than assume.
3. Trivial-input handling (empty graph → 0.0, odd-dim → infeasible).

What this release does **not** ship:

- ❌ Klein 2007 O(n^{3/2}) planar matching algorithm. That's a multi-month engineering project (planar separators, recursive r-divisions, shortest-path-tree decomposition).
- ❌ Boyer-Myrvold planarity verification. The function *trusts* the supplied rotation system.
- ❌ Tropical-Plücker stratum identification for further specialisation (research-grade work tracked in the private research notes).

### Why ship the API now?

API stability. Once Klein-2007-style implementation lands, the dispatch internals swap without changing the function signature or result schema. Code written against v0.3.0a4 will keep working.

The `algorithm_used` and `complexity_class` fields exist *specifically* so callers can detect which path was taken:
- v0.3.0a4: `algorithm_used="edmonds_networkx"`, `complexity_class="O(n^3) generic (v0.3.0a4 API stub; Klein O(n^{3/2}) is future work)"`
- Future: `algorithm_used="klein_planar"`, `complexity_class="O(n^{3/2}) planar"`

### Companion research note (internal)

the project's internal notes sketches the tropical-Plücker theory for matchgate signatures. The two NotImplementedError stubs from that prototype (`_tropical_plucker_coordinate`, `_identify_tropical_matchgate_stratum`) are intentionally NOT migrated to public — they're research-grade signposts, not callable functionality.

### Tests

5 new tests, **202 tests total**, all passing:
* 4-cycle planar matching produces the expected min-cost matching
* Odd-dim input correctly returns infeasible (math.inf) via trivial dispatch
* Empty input returns trivial 0.0 cost
* `is_planar_asserted` correctly tracks whether `rotation_system` was supplied
* `complexity_class` string reflects the current (non-Klein) dispatch

### What this v0.3.0a4 alpha closes (and what remains)

✓ **Closed**: API surface for the planar tropical Pfaffian. Future Klein/Borradaile-Klein implementations replace internals.

⏳ **Remaining**: the actual O(n^{3/2}) algorithm (Klein 2007 cardinality, Karzanov bipartite, Borradaile-Klein weighted); Boyer-Myrvold planarity verification; tropical-Plücker stratum identification.

Version bumped to 0.3.0a4. **Note**: `pip install holant-tools` (without `--pre`) still resolves to v0.2.0 stable.

## [0.3.0a3] — 2026-05-25 (alpha)

**Holant^c variant (free pinning).** Adds explicit support for the Holant^c problem class — the Holant problem family parametrised by F where the two pinning unary signatures δ_0 = (1, 0) and δ_1 = (0, 1) are freely available. Matchgate-realisability of `F ∪ {δ_0, δ_1}` is *strictly stronger* than matchgate-realisability of F alone, which is why Holant^c is #P-hard for almost all F (the Cai-Lu-Xia dichotomy outcome). The new SRP procedures detect this.

### Added — `_holant_c_unary_subvariety(values, chart)`

Direct chart-aware computation of the realisability subvariety of an arity-1 signature (σ_0, σ_1). Bypasses the v0.1 `realizability_subvariety` arity-1 trivial path (which would treat any arity-1 signature as trivially realisable on all of M — correct for arity 0 but a simplification for arity 1 that would silently make δ_0 and δ_1 add no constraints to Holant^c SRP).

For chart 1 β = [[1, u], [1, v]]:
```
τ_0(u, v) = σ_0 + u · σ_1
τ_1(u, v) = σ_0 + v · σ_1
```
For chart 2 β = [[u, 1], [v, 1]]:
```
τ_0(u, v) = u · σ_0 + σ_1
τ_1(u, v) = v · σ_0 + σ_1
```

For the pinning signatures specifically:

| Signature | Chart     | τ_0 | τ_1 | Even branch | Odd branch  |
|-----------|-----------|-----|-----|-------------|-------------|
| δ_0       | primary   | 1   | 1   | infeasible  | infeasible  |
| δ_0       | secondary | u   | v   | v = 0       | u = 0       |
| δ_1       | primary   | u   | v   | v = 0       | u = 0       |
| δ_1       | secondary | 1   | 1   | infeasible  | infeasible  |

δ_0 is realisable only on chart 2; δ_1 only on chart 1. **Holant^c requires both on the SAME basis** — impossible in either single chart of the current 2-chart system.

### Added — `srp_solve_holant_c(signatures, modulus, chart)` and `srp_solve_holant_c_multi_chart(signatures, modulus)`

The single-chart version augments F's subvarieties with the unary subvarieties for δ_0 and δ_1 and runs `intersect_subvarieties`. The multi-chart version tries primary then secondary and accepts the first feasible. Both return `SRPResult` with `notes` labelled "Holant^c" for downstream tooling to distinguish from basic-Holant SRP results.

### Honest scope — Holant^c is provably infeasible in the current 2-chart system

In the chart system {β_primary = [[1,u],[1,v]], β_secondary = [[u,1],[v,1]]}, **Holant^c is infeasible for any F** (including empty F), because δ_0 fails on chart 1 (τ ≡ (1, 1), never vanishes) and δ_1 fails on chart 2 (also τ ≡ (1, 1)).

This is a **correct finding** about the Cai-Lu basis geometry: the identity basis [[1,0],[0,1]] that would make {δ_0, δ_1} jointly realisable is *not* in either chart 1 or chart 2 (each chart excludes the row direction needed for the identity).

So what is `srp_solve_holant_c` good for in this release?

1. **Semantic correctness**: returns the correct UNSAT certificate at the right level (Holant^c, not Holant). Downstream tooling that branches on "Holant^c feasible?" gets the right answer.
2. **API readiness**: provides a clean entry point. Future work that extends the chart system (e.g., add a chart that contains a basis row equivalent to the identity, or per-signature chart selection) will use this same API.
3. **Dichotomy demonstration**: the test suite makes the "Holant^c is more restrictive than Holant" finding concrete and reproducible (test_v030a3_holant_c_eq2_infeasible_both_charts).

**Holant\*** (free use of *all* unaries, not just δ_0 and δ_1) is **deferred**: in our parameterised subvariety framework, the parametric unary (α, β) has subvariety equations α + u·β = 0 (odd) and α + v·β = 0 (even). For *every* (α, β) to satisfy one of these on a fixed (u, v), the equations must hold identically in (α, β) — which requires both coefficients of α and β to vanish, leading to 1 = 0 contradictions. So Holant\* in the current framework is structurally infeasible *for any (u, v)*; the abstract concept needs a separate identity-basis-based framework (Cai-Lu / Backens convention), deferred to future research.

### Tests

5 new tests for v0.3.0a3, **197 tests total**, all passing:
* `test_v030a3_holant_c_unary_subvariety_chart_1_delta_0_infeasible` — verifies the (1, 1) pullback and [1], [1] parity equations
* `test_v030a3_holant_c_unary_subvariety_chart_2_delta_0_feasible_on_axis` — verifies (u, v) pullback and [v], [u] parity equations
* `test_v030a3_holant_c_eq2_infeasible_both_charts` — EQ_2 has feasible SRP but Holant^c on both charts is infeasible (the key finding made concrete)
* `test_v030a3_holant_c_empty_f_still_infeasible` — even empty F has infeasible Holant^c (intrinsic to the chart system)
* `test_v030a3_holant_c_notes_label_correctly` — Holant^c SRPResult.notes labels the variant for downstream tooling

### What this v0.3.0a3 alpha closes (and what remains)

✓ **Closed**: Holant^c API at the matchgate-SRP level. The full Cai-Lu-Xia Holant^c framework can now be slotted in.

⏳ **Remaining**: extending the chart system to support Holant^c-feasible bases (substantive research); the Holant\* abstract concept (different framework altogether — identity-basis matchgate realisability).

Version bumped to 0.3.0a3. **Note**: `pip install holant-tools` (without `--pre`) still resolves to v0.2.0 stable.

## [0.3.0a2] — 2026-05-25 (alpha)

**Augmented-Pfaffian Plücker identity for arity ≥ 5 odd parity (partial).** Closes part of the honest-scope gap flagged in v0.3.0a0: the standard 4-term Plücker enumeration covers the quadratic Plücker relations but misses identities specific to the augmented-Kasteleyn-matrix construction (the technique that derives the existing hand-coded `matchgate_identity_arity_4_odd`). v0.3.0a2 ships the *generalisation* of that hand-coded identity to arbitrary arity n.

### Added — `matchgate_identity_augmented_weight_1_arity_n_odd`

```python
def matchgate_identity_augmented_weight_1_arity_n_odd(tau, arity) -> expr
```

Returns the augmented-Pfaffian weight-1-with-complement identity for arity-n odd parity:

```
Σ_{i=0}^{n-1} (-1)^i · τ(e_i) · τ(1^n XOR e_i) = 0
```

where `e_i` is the i-th unit bit string and `1^n XOR e_i` is its complement within `{0,...,n-1}`. The result is an expanded sympy polynomial that must vanish for a matchgate-realisable odd-parity arity-n signature.

**Derivation**: comes from a Plücker identity on the (n+1)×(n+1) augmented Kasteleyn matrix (Valiant 2008 / Cai-Lu 2011 §4 augmented-Pfaffian framework). Each odd-parity τ(b) maps to a Pfaffian of M_ω restricted to the complement of b within `{0,...,n-1,ω}`. Pfaffians on odd-cardinality vanish, which eliminates many terms; what remains is the n-term identity above.

### Verification

- **n = 4**: the augmented formula reproduces the existing hand-coded `matchgate_identity_arity_4_odd` exactly (same 4 weight-1-with-complement pairs, same alternating signs). Confirmed by the new `test_v030a2_augmented_n4_reproduces_handcoded` test.
- **n = 5**: produces a *new* 5-term identity not in the v0.3.0a0 standard Plücker enumeration. Verified by `test_v030a2_augmented_n5_is_5_term`.

### Changed — `realizability_subvariety_non_symmetric` adds the augmented identity for arity ≥ 5 odd

For arity n ≥ 5 odd-parity subvariety construction, the augmented identity is now appended to `odd_parity_equations` in addition to the standard 4-term Plücker enumeration from v0.3.0a0. This *strictly tightens* the realisability check — the standard enumeration alone over-approximates; adding the augmented identity gets closer to the true realisability locus.

Concrete effect on the v0.3.0a0 arity-5 test: the odd-parity branch went from 21 equations (parity-zero + standard Plücker) to 22 (+ augmented).

### Tests

- 3 new tests for v0.3.0a2: augmented formula reproduces n=4 hand-coded; n=5 produces a 5-term identity; arity-5 subvariety includes the augmented identity. **188 tests total**, all passing.

### Honest scope (the genuine remaining gap)

This release ships **one** augmented-Pfaffian identity per arity — the simplest one, capturing the weight-1-with-complement pairing. For arity ≥ 5 odd, **additional augmented-Pfaffian Plücker relations** exist that this release does *not* yet implement:

- Higher-degree pairings (e.g., weight-3-with-complement at arity 6, longer Pfaffian relations on the augmented matrix).
- Combined identities from the augmented matrix's Plücker structure beyond the simplest one.

Treating v0.3.0a2's single augmented identity as a *complete* check at arity ≥ 5 odd is still an over-approximation of the true matchgate realisability locus — though strictly tighter than the v0.3.0a0 standard enumeration alone, AND it reproduces the v0.1 hand-coded arity-4 odd identity verbatim at n=4.

**Why this is partial**: the full augmented-Pfaffian framework's defining ideal at arity n is research-grade (the Cai-Lu / Valiant treatment is incomplete for higher arities); ship what reproduces the well-understood arity-4 case + a clean generalisation; defer the higher-order augmented identities until a complete derivation is in hand.

### What this v0.3.0a2 alpha closes (and what remains)

✓ **Closed**: the most-important augmented identity at arity ≥ 5 odd parity (the n-term generalisation of the arity-4 hand-coded one). The v0.1 arity-4 odd identity is now a *special case* of a uniform formula.

⏳ **Remaining**: higher-order augmented-Pfaffian Plücker relations. These need careful derivation from the augmented-Kasteleyn matrix's full ideal structure. Research-grade.

Version bumped to 0.3.0a2. **Note**: `pip install holant-tools` (without `--pre`) still resolves to v0.2.0 stable.

## [0.3.0a1] — 2026-05-25 (alpha)

**Multi-chart coverage of the basis manifold M.** Closes a long-standing v0.1 limitation: the SRP solver previously used only *one* chart of M (β = [[1, u], [1, v]]), missing bases where the first column has a zero entry. v0.3.0a1 adds a second chart (β = [[u, 1], [v, 1]]) and a multi-chart wrapper `srp_solve_multi_chart` that tries both and returns the first feasible result.

### Added — `chart` parameter throughout the SRP pipeline

- **`realizability_subvariety(sig, chart='primary'|'secondary')`** — symmetric pullback now supports both charts.
- **`pullback_tau_non_symmetric(sig, chart=...)`** — non-symmetric pullback supports both charts.
- **`realizability_subvariety_non_symmetric(sig, chart=...)`** — non-symmetric subvariety builder.
- **`srp_solve(signatures, modulus=None, chart='primary')`** — gains chart kwarg (default 'primary' for backward compat).
- **`Subvariety.chart`** — new field tracks which chart was used to build the subvariety. Defaults to 'primary'.
- **`intersect_subvarieties`** — guards against mixed-chart input with a clear ValueError ((u, v) symbols have chart-dependent interpretation; mixing would silently produce wrong results).

### Added — `srp_solve_multi_chart`

```python
def srp_solve_multi_chart(signatures, modulus=None) -> SRPResult
```

Tries the primary chart first (backwards compatible with v0.1+); if infeasible, falls back to the secondary chart; returns the first feasible result. The `notes` field describes which chart succeeded.

### Coverage of M

Chart 1 (primary, `[[1, u], [1, v]]`) covers all bases where both rows can be rescaled to have first column entry 1 — most of M.

Chart 2 (secondary, `[[u, 1], [v, 1]]`) covers bases where both rows can be rescaled to have second column entry 1 — the complement.

Together: all of M except the identity-basis equivalence class (one measure-zero point, irrelevant for positive-dimensional realizability loci). Documented gap from v0.1 closed.

### Tests

- 4 new tests covering: primary vs secondary charts produce distinct pullbacks for asymmetric signatures (regression vs the symmetric-invariant case); `srp_solve_multi_chart` is backward-compatible with primary-chart cases; `intersect_subvarieties` rejects mixed-chart input with a clear error; the chart-2 pullback formula for arity-2 EQ_2 matches expected `(u² + 1, uv + 1, v² + 1)`. **185 tests total**, all passing.

### Honest scope (v0.3.0a1)

- **Backward compatibility**: every existing API call defaults to `chart='primary'`. No existing code path changes. Multi-chart is opt-in via `srp_solve_multi_chart` or explicit `chart=` arguments.
- **Augmented-Pfaffian framework for arity ≥ 5 odd parity** is NOT in this release. v0.3.0a0's standard Plücker enumeration may still over-approximate for some odd-parity arity ≥ 5 inputs; the augmented framework (extending v0.1's arity-4 odd technique) is the next v0.3 alpha.
- **Edge case**: the identity basis [[1,0],[0,1]] is technically missed by *both* charts (it has zero on both first column row 2 and second column row 1). Not relevant for any positive-dimensional realizability locus; if anyone hits this they can manually construct the witness.

### What this v0.3.0a1 alpha closes

A documented gap that's been carried since v0.1 (the "single chart of M" limitation referenced in various README "Known limitations" sections). The SRP decision is now correct on all of M for positive-dimensional realizability loci; only the measure-zero identity-basis equivalence class remains.

This alpha pairs with v0.3.0a0 (non-symmetric arity ≥ 5 Plücker identities) — together they substantially extend the SRP solver's coverage of the matchgate variety. v0.3.0a2 (augmented-Pfaffian for arity ≥ 5 odd) will close the remaining identity gap.

Version bumped to 0.3.0a1. **Note**: `pip install holant-tools` (without `--pre`) still resolves to v0.2.0 stable.

## [0.3.0a0] — 2026-05-25 (alpha)

**Opens the v0.3 line: extending the SRP solver to non-symmetric matchgate signatures of arity ≥ 5.** The v0.1 / v0.2 SRP solver fully handles non-symmetric matchgate signatures up to arity 4 via the hand-coded Grassmann-Plücker matchgate identities (`matchgate_identity_arity_4_even` and `matchgate_identity_arity_4_odd`). For arity ≥ 5, the v0.2 solver returned a *parity-only* over-approximation of the realisability locus. v0.3.0a0 closes that gap for the standard (non-augmented) Plücker enumeration.

### Added — `matchgate_identities_arity_n_even` and `_odd`

```python
def matchgate_identities_arity_n_even(tau, arity) -> List[expr]
def matchgate_identities_arity_n_odd(tau, arity) -> List[expr]
```

Programmatically enumerate all 4-term Plücker matchgate identities for the given arity and parity. For each 4-subset `{a, b, c, d}` of positions and each subset `S` of the remaining positions with appropriate cardinality parity, the identity

```
τ(S) · τ(S ∪ {a,b,c,d}) - τ(S ∪ {a,b}) · τ(S ∪ {c,d})
    + τ(S ∪ {a,c}) · τ(S ∪ {b,d}) - τ(S ∪ {a,d}) · τ(S ∪ {b,c}) = 0
```

is added to the list. Counts:

- Arity 4 even: 1 identity (reproduces `matchgate_identity_arity_4_even`).
- Arity 5 even: 5 identities (one per choice of 4-subset from 5 positions).
- Arity 5 odd: 5 identities.
- Arity 6 even: 30 (15 four-subsets × 2 S choices: ∅ or both remaining positions).
- Arity 6 odd: 30 (15 four-subsets × 2 one-element S subsets).
- General arity n: `C(n, 4) × 2^{n-5}` for n ≥ 5.

By Plücker's classical result (quadratic Plücker relations cut out the Grassmannian), this enumeration is **complete** for cutting out the even-parity matchgate variety. For the odd-parity case the augmented-Pfaffian framework (used in the arity-4 odd identity) is *not* fully captured by this enumeration; the existing arity-4 odd identity remains the hand-coded reference.

### Changed — `realizability_subvariety_non_symmetric` dispatch

- **Arity 2/3**: parity-only (Valiant Props 6.1, 6.2). Unchanged.
- **Arity 4**: hand-coded identities (both parities). Unchanged.
- **Arity ≥ 5**: now uses `matchgate_identities_arity_n_even` and `matchgate_identities_arity_n_odd` to enumerate the Plücker identities. The v0.2 parity-only over-approximation is replaced with the genuine matchgate-realisability locus on the standard Plücker enumeration.

### Tests

- 4 new tests covering: general-formula reproduces the arity-4 even hand-coded identity exactly; identity-count formula at arities 5 and 6 (5/5/30/30); a known-realisable arity-5 symmetric-reduction signature builds a non-trivial subvariety with ≥ 5 identities per parity branch; zero arity-5 signature is trivial. **181 tests total**, all passing.

### Honest scope

- **Standard Plücker enumeration only.** The arity-4 odd identity uses the augmented-Pfaffian framework (virtual ω-position), which gives a different identity not contained in the standard enumeration. For arity ≥ 5 odd parity, this release's `matchgate_identities_arity_n_odd` provides the standard Plücker enumeration; whether it constitutes a *complete* defining ideal for the odd-parity matchgate variety at arity ≥ 5 is the open mathematical question. The over-approximation is *much smaller* than parity-only but may still over-approximate the true realisability locus in some cases.
- **Computational cost.** The number of identities grows as `C(n,4) × 2^{n-5}`. For arity 8 that's ~9 thousand identities; for arity 10 that's ~5 million. Practical for arities up to ~8 with sympy; beyond that, structural pruning of redundant identities (Gröbner basis methods) is needed.
- **No multi-chart support.** The chart `β = [[1, u], [1, v]]` of M is the only one supported. Bases where the first column has a zero entry are missed (chart limitation documented since v0.1).

### What this v0.3.0a0 alpha unlocks

The v0.1/v0.2 SRP solver could decide realisability for arity-≤-4 non-symmetric signatures and symmetric signatures of any arity. v0.3.0a0 extends to arity-≥-5 non-symmetric (with the honest scope above). Applications:

- Holographic-algorithm design for problems with non-symmetric matchgates at higher arities.
- Realisability checking for non-trivial Cai-Lu d-admissibility cases (d ≥ 1).
- Verifying that user-supplied higher-arity non-symmetric signatures admit a common basis — the building block for the encoding rewrite engine (v0.3 research direction).

### v0.3 roadmap

This alpha is the first of v0.3 line. Subsequent v0.3 alphas/betas will add:

- **Multi-chart coverage of M** (the second chart β = [[1, u], [w, 1]] for bases with first-column zero).
- **Augmented-Pfaffian framework for arity ≥ 5 odd** (the v0.3.0a0 standard enumeration may over-approximate odd-parity realisability for some signatures; full augmented framework closes this gap).
- **Holant\* / Holant^c variants** (auxiliary signature support).
- **Encoding rewrite engine** (paper 1 Stage 2 from the project's internal research notes): auto-detect rank-1 sub-structures, propose encoding refinements.
- **Diagnostic-layer CP-SAT / Gurobi integration**: encoding-selection presolve as a preflight pass.
- **Planar tropical Pfaffian** (Klein 2007 O(n^{3/2})): exploits planarity for faster optimisation; currently shipped as Edmonds O(n³) generic.

Version bumped to 0.3.0a0. **Note**: `pip install holant-tools` (without `--pre`) still resolves to v0.2.0 stable. To install this alpha: `pip install --pre holant-tools`.

## [0.2.0] — 2026-05-25 (stable)

**The v0.2 line goes stable.** v0.1 (released through 2026-05-24) provided the polynomial-time decision procedures and counting layer for matchgate-Holant tractability. v0.2 (alphas through 2026-05-25, consolidated here as v0.2.0) adds the **optimisation arc**: a polymorphic Pfaffian kernel that operates over semirings (standard for counting; tropical for optimisation), an end-to-end weighted-scheduling pipeline, polynomial-time minimum-cost solvers for bipartite assignment and general weighted matching, and four domain modules (scheduling, network_flow, rostering, MDM) re-exposing the kernel in application-natural vocabularies.

This release closes the (δ) the private research notes direction structurally: counting and optimisation are unified through the polymorphic apparatus, the polynomial-time kernel is industrial, and four domain APIs cover the canonical bipartite-assignment-with-restrictions slice. The PyPI main page now points at v0.2.0 stable rather than v0.1.10.

### The v0.2 line in one paragraph

A Holant network's evaluation is parameterised by a **semiring choice**. The standard `(+, ×)` semiring computes counting / weighted counting; the tropical `(min, +)` semiring computes argmin / minimum-cost. Both readings share the *same admissible set* and the *same structural-fingerprint coordinates*. v0.2 makes this concrete: `pfaffian(M, semiring=...)` dispatches over semirings, the four-coordinate apparatus lifts to tropical for the finite-weighted case, and four domain modules (`scheduling`, `network_flow`, `rostering`, `mdm`) consume the kernel via natural application APIs. The framework's position: **upstream of industrial constraint solvers**, providing structural diagnostics + exact-counting + exact-optimisation primitives that those solvers do not natively offer.

### What v0.2.0 ships (consolidating v0.2.0a1 through v0.2.0a12)

**Tropical Holant kernel + polymorphic structural-fingerprint apparatus:**

- `holant_tools.semiring` — `Semiring`, `StandardSemiring`, `TropicalMinPlusSemiring` (v0.2.0a1).
- `pfaffian(M, semiring=...)` — polymorphic kernel: Hungarian for bipartite, Edmonds for non-bipartite (via optional NetworkX), enumeration fallback. O(n³) for the polynomial-time cases (v0.2.0a1, a3, a4).
- `holant_sum_of_pfaffians(terms, semiring=...)`, `holant_genus_g(matrices, genus, semiring=...)`, `holant_planar(M, semiring=...)` — polymorphic multilinear evaluator (v0.2.0a5).
- `tropical_matchgate_rank(values)` — Hankel-rank analogue over (min, +) for the concave-piecewise-linear case (v0.2.0a7).
- `tropical_instance_coordinates(instance, cost_fn)` — bundled polymorphic four-coordinate diagnostic for a weighted SchedulingInstance (v0.2.0a8).

**Tropical-Pfaffian primitives:**

- `holant_tools.tropical.hungarian_min_cost(cost)` — Jonker-Volgenant O(n³), no external deps (v0.2.0a3).
- `holant_tools.tropical.min_weight_perfect_matching(M)` — Edmonds via NetworkX, O(n³) for general non-bipartite (v0.2.0a4).
- `detect_bipartite_block_structure`, `extract_bipartite_cost_matrix` — internal helpers.

**Domain modules (end-to-end application APIs):**

- `holant_tools.scheduling.min_cost_schedule(instance, cost_fn, ...)` (v0.2.0a6, a9). HPC scheduling end-to-end with per-edge restrictions (allowed_machines, time_windows, forbidden_edges). Worked example: PWA SWF traces in `examples/10-tropical-optimisation/`.
- `holant_tools.network_flow.min_cost_flow(instance)` (v0.2.0a10). Bipartite supply-demand transportation problem with auto-dispatch (token reduction or NetworkX based on capacity constraints). Worked example: 3-factory × 4-warehouse in `examples/11-network-flow/`.
- `holant_tools.rostering.min_cost_roster(instance, preference_fn)` (v0.2.0a11). Workforce rostering with certifications, max-shifts, unavailability. Worked example: 5-nurse 6-shift weekly roster in `examples/12-rostering/`.
- `holant_tools.mdm.min_cost_dedup(instance, similarity_fn)` (v0.2.0a12). MDM entity resolution with per-entity cardinality caps. Worked example: 8-customer bank dedup in `examples/13-mdm/`.

**Theorem-side companion** (the private research notes): v0.2.0a2 conservation→rank-1 theorem (sufficient direction + classification of 0/1-valued symmetric rank-1 signatures into 12 conservation-class families for n ≥ 4). Not in this public package; cited from the README's 28-orders-of-magnitude empirical claim.

### Tests

**177 tests total**, all passing. Coverage: signatures, realizability, intersection, SRP solver, Pfaffian + Galluccio–Loebl Holant evaluator, non-symmetric arity-4 identities, hardness screening, Kasteleyn orientation, free-fermion simulator, structural-fingerprint coordinates, scheduling adapter, SWF parser, time-slot encoding, precedence + exclusion compilation, tropical Holant kernel + polynomial-time Hungarian + Edmonds blossom + polymorphic multilinear evaluator + weighted scheduling compiler + end-to-end min-cost schedule + tropical matchgate rank + polymorphic instance coordinates + per-edge restrictions + network_flow + rostering + MDM.

### Optional dependency

- **NetworkX** (≥ 2.6) is an optional dependency, enabling the polynomial-time non-bipartite tropical Pfaffian (Edmonds via `nx.max_weight_matching`) and the capacity-constrained `min_cost_flow` dispatch. Install via `pip install 'holant-tools[networkx]'`. Without NetworkX, the bipartite Hungarian path still works and enables `min_cost_schedule` / `min_cost_flow` / `min_cost_roster` / `min_cost_dedup` for the unconstrained-capacity bipartite cases.

### Honest scope (still alpha-level capability flagged)

- **Non-concave / `+inf`-bearing tropical matchgate rank**: research-grade open problem. v0.2 ships the concave-piecewise-linear case only.
- **Tropical field-extension distance**: no clean analogue (tropical is a semiring not a field).
- **General precedence DAGs and same-machine-exclusion pairs for optimisation**: deferred; v0.1.10 counting path handles these via NAND signatures but the tropical analogue breaks the polynomial-time bound.
- **Encoding rewrite engine** (auto-detect rank-1 sub-structures, paper 1 Stage 2): v0.3 research direction.
- **CP-SAT / Gurobi diagnostic-layer integration**: v0.3 research direction.

### What's next (v0.3 line)

- **Encoding rewrite engine** — Stage 2 of the encoding-discovery research programme. Auto-detect conservation structure in user input + rewrite to target-form instances.
- **CP-SAT / Gurobi integration** — diagnostic-layer presolve as a preflight pass for industrial solvers (the upstream-of-the-solver pattern from the project's internal notes).
- **Non-symmetric matchgate signatures arity ≥ 5** — full general Grassmann–Plücker framework.
- **Multi-chart coverage of M** — second chart for the basis manifold.
- **Holant\* / Holant^c variants** — auxiliary signature support.

Version bumped to **0.2.0**.

## [0.2.0a12] — 2026-05-25

Two new domain modules — **rostering** and **MDM** (entity resolution) — completing the application-side coverage of the v0.2 line. The same `min_cost_flow` kernel (v0.2.0a10) handles workforce rostering with certifications + preferences (v0.2.0a11) and regulatory MDM with cardinality caps (v0.2.0a12). Engineering glue, not new algorithmic capability; the value is the domain-natural API surfacing the framework's structural advantage to non-scheduling application domains.

### v0.2.0a10 bug fix — `min_cost_flow` now respects per-edge capacities

While building rostering, an issue surfaced: the v0.2.0a10 token-reduction path **silently ignored per-edge capacity constraints**. This was masked by the v0.2.0a10 transportation tests because edges defaulted to high enough capacities. The fix:

- `FlowEdge.capacity` now defaults to **`None` (unlimited)** rather than `1`. Users who want per-edge capacity 1 (e.g., assignment / matching) set it explicitly.
- `min_cost_flow` now detects whether any edge has a binding capacity constraint (`capacity < min(source_supply, sink_demand)`). If so, it **dispatches to NetworkX's `min_cost_flow`** (the optional dep from v0.2.0a4) which respects capacities. Otherwise it uses the fast token reduction.
- Transparent dispatch: callers don't need to know which path is used; results are identical.

### Added — `holant_tools.rostering` (v0.2.0a11)

The workforce-rostering domain module:

```python
from holant_tools.rostering import (
    Employee, Shift, RosteringInstance, min_cost_roster,
)
```

- **`Employee(name, max_shifts, certifications, unavailable)`** — `max_shifts` caps the number of shifts an employee can take; `certifications` is the set of held certifications; `unavailable` is the set of shift names the employee cannot work.
- **`Shift(name, headcount, required_certifications)`** — each shift needs `headcount` qualified employees; `required_certifications` must be a subset of every assigned employee's certifications.
- **`RosteringInstance(employees, shifts, name)`** — validated instance.
- **`min_cost_roster(instance, preference_fn)`** — end-to-end via reduction to `MinCostFlowInstance` with employees as sources (supply = `max_shifts`), shifts as sinks (demand = `headcount`), and per-(employee, shift) edges with capacity 1 (each pair matched at most once). Eligibility (certifications + availability) filters edges before solving.

Worked example in `examples/12-rostering/nurse_weekly_roster.py`: 5 nurses, 6 shifts, mixed certifications (RN / LPN / BLS / ACLS), per-nurse preferences, one nurse with a requested day off. Optimal min-preference roster computed end-to-end.

### Added — `holant_tools.mdm` (v0.2.0a12)

The Master Data Management entity-resolution domain module:

```python
from holant_tools.mdm import (
    Record, EntityCandidate, MDMInstance, min_cost_dedup,
)
```

- **`Record(name, features)`** — a source record with opaque feature dict.
- **`EntityCandidate(id, capacity)`** — a canonical entity that can absorb at most `capacity` records.
- **`MDMInstance(records, entity_candidates, name)`** — validated instance.
- **`min_cost_dedup(instance, similarity_fn)`** — end-to-end via reduction to `MinCostFlowInstance` with records as supply-1 sources, candidates as sinks of supply = capacity, per-(record, candidate) edges with capacity 1 and cost = `similarity_fn`. Result includes per-record assignment AND per-entity match groups.

Worked example in `examples/13-mdm/customer_dedup.py`: 8 customer records, 4 canonical entities each with cardinality cap 2 (regulatory dedup). All 4 expected match groups identified at min cost 8.

### Tests

- 6 new tests for rostering: basic assignment, certification filtering, no double-assignment to same shift (the bug-driving case), unavailability, max_shifts cap, insufficient-capacity infeasibility.
- 5 new tests for MDM: basic dedup with name-affinity scoring, cardinality cap enforcement, insufficient-capacity infeasibility, math.inf similarity = forbidden pair, empty-instance edge case.
- **177 tests total**, all passing.

### v0.2 line application coverage (where we are now)

| Domain | API | Status |
|---|---|---|
| HPC scheduling (SWF/PWA) | `min_cost_schedule` | ✅ v0.2.0a6 |
| Bipartite supply-demand network flow | `min_cost_flow` | ✅ v0.2.0a10 |
| Workforce rostering with certifications | `min_cost_roster` | ✅ v0.2.0a11 |
| MDM entity resolution with cardinality | `min_cost_dedup` | ✅ v0.2.0a12 |
| Encoding rewrite engine (auto-detect rank-1 sub-structures) | — | ⏳ v0.2.1 |
| CP-SAT / Gurobi diagnostic-layer integration | — | ⏳ v0.2.1+ |

All four domain APIs share the same Hungarian + Edmonds + tropical-Pfaffian kernel underneath. Counting (standard semiring) and optimisation (tropical semiring) are unified through the polymorphic apparatus from v0.2.0a1–a8.

Version bumped to 0.2.0a12. This is the **last alpha before v0.2.0 stable** (which will drop the `a*` suffix and update the PyPI main page).

## [0.2.0a10] — 2026-05-25

**First non-scheduling domain module.** `holant_tools.network_flow` re-exposes the v0.2.0a6 + v0.2.0a9 kernel + scheduling primitives in network-flow vocabulary — sources, sinks, edges with capacities and costs — for users who think in transportation/assignment/supply-demand terms rather than jobs/machines/slots. The kernel under both vocabularies is the same Hungarian dispatch from v0.2.0a3; v0.2.0a10 is *engineering glue*, not new algorithmic capability.

### Added — `holant_tools.network_flow`

- **`FlowNode(name, supply)`** — supply > 0 marks a source, supply < 0 a sink.
- **`FlowEdge(source, target, cost, capacity=1)`** — directed edge with per-unit cost and capacity. `math.inf` cost marks the edge as forbidden.
- **`MinCostFlowInstance(sources, sinks, edges, name)`** — bipartite-flow instance. Validation: every source has positive supply, every sink has negative supply, all edges connect sources to sinks. Computes `total_supply` and `total_demand` properties.
- **`MinCostFlowResult(min_cost, flow, feasible, n_sources, n_sinks, total_supply, total_demand)`** — solver output. `flow` is a dict `(source_name, sink_name) → integer_flow_value` containing only edges with positive flow.
- **`min_cost_flow(instance)`** — end-to-end min-cost flow via reduction to bipartite assignment. The reduction: each unit of supply at a source becomes a "supply token" (a job in a synthetic `SchedulingInstance`); each unit of demand at a sink a "demand token" (a slot via a machine with capacity = sink demand); cost of token-token assignment = cost of the underlying (source, sink) edge. Hungarian solves the min-cost token assignment; the flow per edge is reconstructed from the token-level assignment.
- **`max_flow_value(instance)`** — max flow value via zero-cost variant. Pads smaller side with dummies when total_supply ≠ total_demand. Useful as a feasibility check before calling `min_cost_flow`.

### Tests

- 6 new tests covering: 3-factory × 4-warehouse transportation, 3×3 assignment (against the v0.2.0a3 brute-force-verified answer of 13), supply/demand mismatch → infeasible, `max_flow_value` correctness, `math.inf` cost = forbidden edge, empty / zero-flow edge cases. **166 tests total**, all passing.

### Added — worked example

- **`examples/11-network-flow/transportation_problem.py`** — 3 factories (supply 10, 15, 20), 4 warehouses (demand 15, 10, 12, 8), full 3×4 cost matrix. Optimal cost $397 with explicit flow decomposition.
- **`examples/11-network-flow/README.md`** — full domain-module documentation with API examples, scope table, and positioning vs commercial OR tools.

### Architecture

```
MinCostFlowInstance(sources, sinks, edges)
        |
        v  (token reduction)
SchedulingInstance(jobs=supply_tokens, machines=sinks_with_capacity)
        |
        v  min_cost_schedule (v0.2.0a6 + v0.2.0a9 restrictions)
schedule + cost
        |
        v  (decode tokens -> per-edge flow)
MinCostFlowResult
```

The kernel is the same Hungarian dispatch; the value-add is the domain-natural API.

### Honest scope (deferred)

- **Transshipment nodes** (intermediate flow, non-bipartite directed graphs): use `networkx.min_cost_flow` directly. The framework's bipartite-specialised Hungarian doesn't give a polynomial-time advantage for general DiGraph flows.
- **Fractional flows**: N/A — the LP relaxation of integer flow problems is integral by total-unimodularity, so integer-flow output is what users want.
- **Per-edge capacities greater than 1 on individual edges (vs the per-sink-demand total)**: not refined; the per-sink demand caps total flow into a sink, but a single edge can carry up to that amount. For more granular capacity constraints, split sources or use multiple parallel edges.

### Problem families this covers

- Classical transportation problem (factories → warehouses, ports → distribution centres)
- Bipartite assignment (workers → tasks, students → projects)
- Bipartite matching with capacities (interview scheduling, room allocation)
- Bipartite supply-chain routing
- MDM entity-resolution with cardinality constraints (one structural application from `notes/potential_use_cases_from_theorem_6_1.md`)
- Bipartite resource allocation with per-edge restrictions

Version bumped to 0.2.0a10.

## [0.2.0a9] — 2026-05-25

**Per-edge feasibility restrictions for `min_cost_schedule`** — extends v0.2.0a6's end-to-end optimisation pipeline with the polynomial-time tractable subset of constraint-style features. v0.1.10's counting path handles precedence DAGs and exclusion pairs via NAND signatures (which preserve matchgate rank 1 in the standard semiring); the analogous *optimisation* path is more constrained, and v0.2.0a9 ships honestly what fits the polynomial-time Hungarian dispatch.

### Added — three optional restriction kwargs on `min_cost_schedule`

```python
min_cost_schedule(
    instance, cost_fn,
    *,
    allowed_machines: Optional[Dict[str, set]] = None,
    time_windows: Optional[Dict[str, Tuple[int, int]]] = None,
    forbidden_edges: Optional[set] = None,
)
```

- **`allowed_machines: {job_name → set of machine_names}`** — per-job machine whitelist. Jobs in the dict are restricted to assignments on whitelisted machines; jobs not in the dict have no restriction. Useful for hardware-job compatibility (GPU jobs only on GPU machines, etc.).
- **`time_windows: {job_name → (earliest_global_slot, latest_global_slot)}`** — per-job slot window. Inclusive bounds on the global slot index (0..n_slots-1). Useful for "job must finish by time T" or "job cannot start before time T" patterns.
- **`forbidden_edges: set of (job_name, machine_name, slot_idx_within_machine)`** — explicit blacklist of forbidden (job, machine, slot) assignments. Useful for ad-hoc constraints (maintenance windows, manual overrides).

All three compile to `math.inf` in the cost matrix; Hungarian handles `math.inf` natively (forbidden edges are excluded from the matching). Composition: multiple restrictions apply simultaneously and combine straightforwardly.

### Honest scope: what's NOT shipped

Two of v0.1.10's COUNTING-path constraints are explicitly deferred for the OPTIMISATION pipeline because they are not per-edge restrictions:

1. **General precedence DAGs.** "Job A's slot ≤ job B's slot" is a combinatorial constraint on pairs of assignments. The v0.1.10 counting path encodes this via NAND signatures (rank 1 in standard semiring). The TROPICAL encoding of NAND has `+inf` entries, which makes `tropical_matchgate_rank = +inf` and breaks the polynomial-time bound for the multilinear evaluation route. *Research-grade gap.*
2. **Same-machine-exclusion pairs.** "Jobs A and B cannot share a machine" is a constraint on the joint machine assignment. Not expressible per-edge.

For instances requiring these constraints, the user options are:
- **Counting path** (`compile_to_holant_time_slot`, v0.1.10): exact polynomial-time *counting* of valid schedules. Doesn't give the cost-optimal one but tells you how many exist.
- **External CP/MIP solver** (CP-SAT, Gurobi, OR-Tools): general constraint handling with non-polynomial worst-case complexity. The framework's diagnostic-layer integration pattern (upstream of the solver — see the project's internal notes §"Does this replace industrial constraint solvers?") fits here.

### Tests

- 6 new tests covering: each restriction kwarg in isolation, over-restriction → infeasible, multiple restrictions composed, no-restrictions backwards compat. **160 tests total**, all passing.

### Where this fits

The v0.2 line's HPC primitive coverage now stands at:

| Primitive | Counting (v0.1.10) | Optimisation (v0.2 line) |
|---|---|---|
| Assignment (EXACT_1 per job) | ✅ | ✅ v0.2.0a6 |
| Capacity (AT_MOST_1 per slot) | ✅ | ✅ v0.2.0a6 |
| Per-edge restrictions (allowed_machines, time_windows, forbidden_edges) | (implicit in cost / signature choice) | ✅ **v0.2.0a9** |
| Precedence DAGs (cross-job slot order) | ✅ (NAND) | ❌ deferred (rank-∞ issue) |
| Same-machine-exclusion pairs | ✅ (NAND) | ❌ deferred (not per-edge) |

The polynomial-time path covers everything except the genuinely combinatorial precedence/exclusion constraints, which need non-Hungarian methods.

Version bumped to 0.2.0a9.

## [0.2.0a8] — 2026-05-25

**Bundles the polymorphic four-coordinate apparatus into a single diagnostic call.** v0.1.5's `instance_coordinates` reports the standard (counting) coordinates for a `SchedulingInstance`; v0.2.0a8 adds the parallel `tropical_instance_coordinates(instance, cost_fn)` that reports both the underlying 0/1 admissibility coordinates and the cost-matrix-side analysis (sparsity, per-row tropical matchgate rank) in one call.

This is the natural next step in the inner → outer arc: the polymorphic coordinates have been computable component-by-component since v0.2.0a7; now they're bundled into a one-call diagnostic that answers "is this weighted scheduling instance structurally well-suited for tropical optimisation?"

### Added — `holant_tools.scheduling.tropical_instance_coordinates`

```python
def tropical_instance_coordinates(
    instance: SchedulingInstance,
    cost_fn: Callable[[Job, Machine, int], float],
    compute_field_distance: bool = False,
) -> TropicalInstanceCoordinates
```

Returns a `TropicalInstanceCoordinates` with:

- **Underlying admissibility (standard semiring)**: `admissibility_coords` (the existing v0.1.5 `InstanceCoordinates` result on the time-slot compilation). Reports the structural-fingerprint coordinates of the 0/1 admissibility structure.
- **Cost matrix structural properties**:
  - `n_jobs`, `n_slots`, `n_finite_cost_entries`, `cost_sparsity` (fraction of finite vs `+inf` forbidden entries)
  - `per_row_tropical_rank` (length n_jobs): tropical matchgate rank of each job's cost row treated as a tropical sequence. `math.inf` for non-concave or `+inf`-bearing rows.
  - `max_row_tropical_rank`, `product_row_tropical_rank` (aggregates)
- **Tractability flags**:
  - `admissibility_rank_1`: True iff the underlying 0/1 compilation is rank 1 (true for the standard time-slot encoding).
  - `all_cost_rows_concave`: True iff every cost row is concave-piecewise-linear with no `math.inf` entries.
  - `polynomial_time_optimisation`: True iff `min_cost_schedule` runs in polynomial time on this instance. (Holds whenever `admissibility_rank_1` is True — Hungarian is O(max(n_jobs, n_slots)³) regardless of cost-row concavity.)

### Tests

- 4 new tests covering: rank-1 admissibility detection on the canonical case, concave linear cost rows (per-row rank = 1), non-concave V-shaped cost rows (rank = +inf, polynomial_time_optimisation still True), forbidden-edge handling (sparsity < 1). **154 tests total**, all passing.

### Honest scope

- **The cost-row tropical rank is a structural diagnostic, not a tractability gate.** Cost rows that span machine boundaries are often non-concave (e.g., monotone within each machine but with discontinuities at machine boundaries) — the per-row rank can legitimately be `+inf` while the polynomial-time path (Hungarian) remains available. The diagnostic informs *encoding choices* (which slot ordering produces concave rows?) and *evaluator selection* (when can sum-of-Pfaffians multilinear evaluation apply vs the direct Hungarian path?).
- **No tropical field-extension distance.** As established in v0.2.0a7, tropical (`min, +`) is a semiring not a field; no analogue exists.

### Where this fits

The polymorphic four-coordinate apparatus is now bundled and one-call-accessible:

| Coordinate | Standard via `instance_coordinates` | Tropical via `tropical_instance_coordinates` |
|---|---|---|
| Matchgate rank | per-signature, max, product over 0/1 compilation | per-cost-row, max_row, product_row |
| Sum-of-Pfaffians | (implicit; matchgate_rank determines cost) | (implicit; tropical_matchgate_rank determines cost) |
| Field-extension distance | computed if requested | n/a (semiring not field) |
| Sub-signature coverage | computed over distinct signatures | inherited via admissibility_coords |

The lift completes for three of four coordinates; the fourth has no clean tropical analogue. v0.2.0a8 is the boundary of the inner-most reachable position on the polymorphic structural-fingerprint arc.

Version bumped to 0.2.0a8.

## [0.2.0a7] — 2026-05-25

Completes the **structural-fingerprint coordinates for tropical evaluation**. v0.1.5 shipped four standard-semiring coordinates (matchgate rank, sum-of-Pfaffians, field-extension distance, sub-signature coverage); v0.2.0a5 lifted sum-of-Pfaffians to polymorphic; this release adds **tropical `matchgate_rank`** — the analogous Hankel-rank-style coordinate for the tropical (min, +) semiring. With it, the four-coordinate apparatus now operates uniformly across counting (standard) and optimisation (tropical) on the weighted-signature class introduced by v0.2.0a6.

### Added — `holant_tools.matchgate_rank.tropical_matchgate_rank`

```python
def tropical_matchgate_rank(values: Sequence[float]) -> TropicalMatchgateRankResult
```

Returns the **minimum number of tropical-line components** ``L_j(w) = alpha_j + beta_j * w`` whose tropical sum (= min over the lines) equals the given symmetric-signature value sequence:

```
v_w = min_j (alpha_j + beta_j * w)   for w = 0, 1, ..., n
```

This is the tropicalisation of standard-basis Form-1: a standard Form-1 component `sigma_w = c * lambda^w` becomes a tropical line `log c + w * log lambda` under semiring change. The number of components needed equals the **number of concave-piecewise-linear segments** in the sequence.

**Implementation** (`O(n)`): walk the slope sequence ``v_{w+1} - v_w``; concave iff slopes are non-increasing; rank = number of distinct slopes; line decomposition is the corresponding intercept-slope pairs.

**The result includes** `rank`, `is_concave`, `lines` (intercept-slope pairs), `breakpoints` (w-values where the dominant line changes), and `has_infinite_entry`.

### Honest scope (the genuine technical content)

- **Concave-piecewise-linear case only.** For non-concave finite-valued sequences (V-shaped, oscillating, etc.), the tropical rank is genuinely **+∞** under the tropical-line decomposition — the function returns `rank=math.inf` with `is_concave=False` and an empty line list. This is *not* a deficiency of the implementation; it is the correct algebraic answer. Tropical lines cannot express non-concave sequences as a min.
- **Sequences with `math.inf` entries** (the standard tropical encoding of admissibility constraints like AT_MOST_1, EXACT_1) are flagged with `has_infinite_entry=True` and `rank=math.inf`. For these, use the standard `matchgate_rank` (Hankel-rank based) and `signature_coverage` (0/1 indicator) — those are the right tools for 0/1 admissibility structure. Tropical `matchgate_rank` targets the **finite-valued weighted-signature case** introduced by v0.2.0a6's `compile_to_holant_time_slot_weighted`.

### Tests

- 7 new tests covering: constant (rank 1), linear (rank 1), 2-piece concave, 3-piece concave (with explicit decomposition verification), non-concave (rank = +∞), `math.inf` entries (flagged), empty / single-value edge cases, **50 random concave trials with full decomposition verification** (min over reported lines must equal the input at every value of w). **150 tests total**, all passing.

### Where this fits

The structural-fingerprint apparatus is now polymorphic:

| Coordinate | Standard (counting) | Tropical (optimisation) |
|---|---|---|
| Matchgate rank | `matchgate_rank` (v0.1.5) | `tropical_matchgate_rank` (**v0.2.0a7**, finite case) |
| Sum-of-Pfaffians | `holant_sum_of_pfaffians` (v0.1.5) | `holant_sum_of_pfaffians(..., semiring=...)` (v0.2.0a5) |
| Field-extension distance | `field_extension_distance` (v0.1.5) | (no clean tropical analogue — semiring not field) |
| Sub-signature coverage | `signature_coverage` (v0.1.5) | works as-is (0/1 indicator) |

Three of the four lift cleanly. The fourth (field-extension distance) does not have a natural tropical analogue because tropical (min, +) is a semiring not a field — there is no field-extension structure to take a distance over.

### What's next (v0.2.x continuation)

- **`tropical_instance_coordinates`** — lift `instance_coordinates` (v0.1.5) to compute the polymorphic four-coordinate apparatus on a `SchedulingInstance` in one call. Currently the tropical coordinates are computable component-by-component but not bundled.
- **Weighted precedence / exclusion** in `compile_to_holant_time_slot_weighted` — extends v0.2.0a6's assignment + capacity to the full HPC primitive set.
- **Encoding rewrite engine (v0.2.1)** — auto-detect rank-1 sub-structures via the (now polymorphic) four-coordinate apparatus.
- **Domain modules** (`network_flow`, `rostering`, `mdm`) — end-to-end glue for non-scheduling problem domains.

Version bumped to 0.2.0a7.

## [0.2.0a6] — 2026-05-25

**Closes the end-to-end optimisation pipeline.** The (δ) the private research notes kernel arc was structurally complete at v0.2.0a5 — every planar matchgate Holant network was polynomial-time tropically evaluable. v0.2.0a6 ships the *application-side* glue: a **weighted-signature time-slot compiler** that takes a `SchedulingInstance` + cost function and a **`min_cost_schedule`** end-to-end function that returns the exact polynomial-time minimum-cost schedule. The pipeline `SWF trace → SchedulingInstance → weighted compile → tropical Pfaffian → min-cost schedule` now runs end-to-end on real PWA archive traces.

### Added — `holant_tools.scheduling.compile_to_holant_time_slot_weighted`

```python
def compile_to_holant_time_slot_weighted(
    instance: SchedulingInstance,
    cost_fn: Callable[[Job, Machine, int], float],
) -> WeightedCompiledInstance
```

Same time-slot variable layout as `compile_to_holant_time_slot` (v0.1.9) — each machine of capacity c unfolds into c slots; variables are `x[job, global_slot]`; per-job EXACT_1 + per-slot AT_MOST_1 signatures (both matchgate rank 1). The new addition is a per-edge **cost** computed via `cost_fn(job, machine, slot_index_within_machine)` and assembled into the n_jobs × n_slots cost matrix used by the tropical kernel.

### Added — `holant_tools.scheduling.min_cost_schedule`

```python
def min_cost_schedule(
    instance: SchedulingInstance,
    cost_fn: Callable[[Job, Machine, int], float],
) -> MinCostScheduleResult
```

End-to-end: weighted-compile + Hungarian dispatch (via v0.2.0a3 polymorphic Pfaffian) + assignment reconstruction. Returns a `MinCostScheduleResult` with `min_cost`, `schedule` (job_name → (machine_name, slot_index)), `feasible`, and the n_jobs / n_slots counts.

Complexity: **O((max(n_jobs, n_slots))³)** — Hungarian on the padded square cost matrix. Polynomial in problem size. Compares to brute-force enumeration cost of n_slots! / (n_slots − n_jobs)! which becomes uncomputable past n_jobs ≈ 12.

### Added — worked example

- **`examples/10-tropical-optimisation/end_to_end_hpc_optimisation.py`** — full pipeline demonstration: `parse_swf` → `instance_from_window` → `min_cost_schedule`. On the bundled `sample.swf` (19-job synthetic SWF, 12 jobs in the chosen window, 64 slots across 4 machines), the example finishes in ~10 ms with an exact minimum-cost schedule. Walltime-weighted cost function with slot-position idle penalty.

### Tests

- 5 new tests covering: basic weighted compilation (cost-matrix dimensions and values), agreement with brute-force enumeration on a 3-job 4-slot instance, infeasibility when n_jobs > n_slots, perfect-match case (n_jobs == n_slots), empty instance edge case. **143 tests total**, all passing.

### Honest scope (v0.2.0a6)

- **Assignment + capacity only.** Precedence and exclusion constraints are recorded in the base CompiledInstance but NOT enforced in the cost-matrix-based optimisation. Combinatorial forbidden-pair constraints in weighted form are a follow-on deliverable (v0.2.0a7+).
- **Cost function evaluated greedily at compile time.** The cost matrix is built once; if costs depend on the *assignment* (not just the (job, machine, slot) triple), this design needs extension to per-tuple cost evaluation.
- **No fairness / lexicographic / soft-constraint modelling.** These belong to the residual that gets handed to a downstream CP-SAT/Gurobi solver per the diagnostic-layer integration pattern (see the project's internal research notes' `FUTURE_DIRECTIONS.md` §"Does this replace industrial constraint solvers?").

### What this closes

The end-to-end claim from v0.1.9 — that real HPC PWA archives are 28 orders of magnitude faster under the time-slot encoding for *counting* — now extends to *optimisation*:

| Operation | Path | Status |
|---|---|---|
| Exact counting | `compile_to_holant_time_slot → standard Pfaffian` | v0.1.9 |
| Exact minimum-cost | `compile_to_holant_time_slot_weighted → tropical Pfaffian` | **v0.2.0a6** |

The same structural-fingerprint coordinates (matchgate rank, genus, coverage, field-extension distance) determine the polynomial-time tractability of both operations. The same time-slot encoding that collapses the matchgate-rank coordinate to 1 for counting also collapses it for optimisation — the conservation→rank-1 theorem (the project's internal research notes' Theorem 4.2) covers both readings.

### What's next (v0.2.x continuation)

- **Domain modules** (`holant_tools.network_flow`, `holant_tools.rostering`, `holant_tools.mdm`) — end-to-end glue analogous to `min_cost_schedule` but for non-scheduling problem domains.
- **Weighted precedence / exclusion** — extends `compile_to_holant_time_slot_weighted` to handle the combinatorial constraints v0.1.10 ships for counting.
- **Encoding rewrite engine (v0.2.1)** — paper 1 Stage 2 from the project's internal research notes. Automatic detection of conservation structure in user input + rewrite to target-form instances.
- **Tropical `matchgate_rank`** — Hankel-rank analogue over (min, +); research-grade.

Version bumped to 0.2.0a6.

## [0.2.0a5] — 2026-05-25

Completes the (δ) kernel arc. v0.2.0a4 made the tropical Pfaffian polynomial-time on every input (Hungarian for bipartite, Edmonds for non-bipartite). v0.2.0a5 lifts the v0.1.5 **multilinear evaluator** for bounded-matchgate-rank Holant networks to polymorphic-over-semiring, so the **four-coordinate cost factorisation now applies to optimisation, not just counting**.

### Changed — `holant_sum_of_pfaffians(terms, semiring=...)`

Polymorphic over semiring (default `StandardSemiring` is the v0.1.5 behaviour, unchanged). The tropical (min, +) path computes
```
min_i ( coefficient_i + tropical_Pfaffian(matrix_i) )
```
i.e., the minimum-cost configuration over a Holant network whose per-vertex signatures decompose into r_v tropical-matchgate components. Combined with the v0.2.0a3 + v0.2.0a4 polynomial-time tropical Pfaffian kernel, a Holant network with bounded matchgate rank is now polynomial-time tropically-evaluable, with total cost (∏_v r_v) × O(n³).

### Changed — `holant_genus_g(matrices, genus, semiring=...)`

Polymorphic. Standard semiring: existing Arf-signed Galluccio-Loebl formula, unchanged. Tropical semiring: the Arf signs require an additive inverse which (min, +) lacks; the natural tropical analogue **drops signs** and returns
```
min_{spin structure θ} tropical_Pfaffian(M_θ)
```
i.e., the best matchgate-network embedding on the genus-g surface. The 1/2^g normalisation is also dropped in tropical (no scalar division). This is operationally correct for the "minimum-cost configuration" reading; for true partition-function-style genus-g Holant evaluation, use the standard semiring.

### Changed — `holant_sum_of_genus_g(terms, genus, semiring=...)` and `holant_planar(M, semiring=...)`

Polymorphic. Both dispatch to `holant_genus_g` / `pfaffian` with the chosen semiring.

### Tests

- 6 new tests covering: standard sum_of_pfaffians backward compat, tropical sum_of_pfaffians (3 weight scenarios), empty terms list → tropical zero, holant_planar polymorphic, genus-g tropical drops Arf signs, genus-g standard unchanged. **138 tests total**, all passing.

### What this completes

The (δ) the private research notes kernel arc — *optimisation as a semiring choice over the admissible set* — is now structurally complete:

1. v0.2.0a1: `pfaffian(M, semiring=...)` polymorphic. Smoke implementation (enumeration).
2. v0.2.0a3: Hungarian for bipartite. Polynomial-time.
3. v0.2.0a4: Edmonds for non-bipartite. Polynomial-time (NetworkX-optional).
4. **v0.2.0a5: `holant_sum_of_pfaffians`, `holant_genus_g`, `holant_planar` polymorphic.** Polynomial-time multilinear evaluation for bounded-matchgate-rank networks under (min, +).

The four-coordinate cost factorisation
```
T ≤ (∏_v r_v) · 4^g · O(p^d) · 2^{(1-c)V} · poly(n)
```
now applies to optimisation: bounded coordinates → polynomial-time exact argmin via the tropical kernel. Same cost factorisation that gave 28-orders-of-magnitude HPC2N counting speedup now gives 28-orders-of-magnitude optimisation speedup *when the matchgate-rank coordinate is bounded over (min, +)*.

### What's not yet shipped (the v0.2.x continuation)

- **Tropical `matchgate_rank`.** The standard matchgate_rank (Hankel-rank-based) is well-defined over any field; the tropical analogue requires tropical Hankel rank computation — a research-area construction. Deferred.
- **Weighted-signature scheduling compiler.** The next *application*-side deliverable: extend `compile_to_holant_time_slot` to emit cost-weighted signatures, closing the loop from PWA traces to optimisation end-to-end.
- **Domain modules** (network_flow, rostering, MDM) — end-to-end glue from domain-native formats.
- **Encoding rewrite engine** — paper 1 Stage 2, automatic conservation detection + rank-collapsing rewrite.

Version bumped to 0.2.0a5.

## [0.2.0a4] — 2026-05-25

Closes the kernel polynomialisation of the tropical Holant. v0.2.0a3 shipped Hungarian (Jonker-Volgenant) for bipartite K_{n,n} in O(n³); v0.2.0a4 adds **Edmonds' blossom algorithm** (via NetworkX) for **general non-bipartite** weighted graphs in O(n³). Together: **every planar matchgate Holant network now gets polynomial-time tropical evaluation** — the v0.2 (δ) milestone.

### Added — `holant_tools.tropical.min_weight_perfect_matching`

- **`min_weight_perfect_matching(weights, tropical_zero=math.inf)`** — O(n³) min-weight perfect matching on an arbitrary 2n × 2n weight matrix via Edmonds' blossom. Implementation delegates to NetworkX's `max_weight_matching` (with negated weights) — Galil's well-tested variant of Edmonds.
- Returns `(min_cost, matching)` where `matching` is a list of `(i, j)` edge tuples. Returns `(math.inf, None)` if no perfect matching exists.
- NetworkX is a **soft optional dependency** — `min_weight_perfect_matching` raises `ImportError` with the install instructions if NetworkX is missing; the `pfaffian(M, semiring=TropicalMinPlusSemiring)` dispatch catches this and falls back to the v0.2.0a1 enumeration.

### Changed — `pfaffian(M, semiring=TropicalMinPlusSemiring)` now has three tiers

The dispatch is transparent to callers — the same call site benefits from whichever algorithm fits:

1. **Bipartite K_{n,n} (auto-detected) — v0.2.0a3 Hungarian, O(n³), no external dependency.**
2. **Non-bipartite, NetworkX available — v0.2.0a4 Edmonds, O(n³).**
3. **Non-bipartite, NetworkX not installed — v0.2.0a1 enumeration fallback, O((n−1)!!).**

### Added — optional NetworkX dependency

- `pyproject.toml` now declares `[project.optional-dependencies] networkx = ["networkx >= 2.6"]`.
- Install via `pip install 'holant-tools[networkx]'` to enable polynomial-time non-bipartite matching.
- The default `pip install holant-tools` still has zero external dependencies beyond `sympy`. Bipartite Hungarian still works without NetworkX.

### Tests

- 7 new tests (skipped if NetworkX not installed) covering: 4-cycle, K_4, no-perfect-matching → inf, odd-dim → inf, polymorphic dispatch on n=20 non-bipartite K_20 (~4ms), agreement with brute-force on 10 random K_6 trials, regression check that bipartite path still uses Hungarian (not Edmonds). **132 tests total**, all passing.

### Performance (random K_n with all-finite weights)

| n  | n!! (matchings)        | Edmonds via NetworkX | Brute-force enumeration |
|----|------------------------|----------------------|-------------------------|
|  8 | 1.0 × 10⁴             | ~0.4 ms              | ~10 ms                  |
| 12 | 1.3 × 10⁶             | ~1.3 ms              | ~3 s                    |
| 16 | 6.0 × 10⁸             | ~1.8 ms              | (impractical)           |
| 20 | 6.5 × 10¹¹            | ~4 ms                | (uncomputable)          |
| 30 | 6.2 × 10²⁰            | ~10 ms               | (uncomputable)          |
| 50 | 2.8 × 10³⁹            | ~24 ms               | (uncomputable)          |

### Docs

- `README.md` Scope updated: tropical Holant kernel now lists three tiers (bipartite Hungarian, non-bipartite Edmonds, enumeration fallback). v0.2+ roadmap moves "polynomial-time tropical Pfaffian for non-bipartite planar" from "Not yet shipped" to "Shipped" — the kernel polynomialisation is done.
- `examples/10-tropical-optimisation/README.md` updated with the v0.2.0a4 capability and the install instructions for the NetworkX optional path.

### Honest scope (still alpha)

- The tropical-Plücker / tropical-Grassmannian construction *specific* to planar graphs (potentially O(n^{3/2}) by exploiting planarity directly) is a theoretical refinement we have *not* yet shipped. Edmonds at O(n³) is the right engineering answer for now — it handles both planar and non-planar weighted matching uniformly, including all planar matchgate networks.
- No tropical `sum_of_pfaffians` yet — the multilinear evaluator for bounded-matchgate-rank networks is still standard-semiring only.
- No tropical `matchgate_rank` yet — Hankel rank over (min, +) is a known concept but its implementation is deferred.
- No weighted-signature scheduling compiler yet — `compile_to_holant_time_slot` still emits 0/1-valued signatures, so end-to-end optimisation on real PWA traces (compile → tropical-evaluate) is still gated on this engineering deliverable.

The headline change is that **the tropical Pfaffian kernel is now polynomial-time on every input it accepts** when NetworkX is available — closing the (δ) kernel polynomialisation arc. The next direction is v0.2.1: the encoding rewrite engine that exploits the v0.2.0a2 conservation→rank-1 theorem, now built on a polynomial-time kernel.

Version bumped to 0.2.0a4.

## [0.2.0a3] — 2026-05-25

Second alpha of the v0.2 line. Replaces v0.2.0a1's O((n−1)!!) enumeration in the tropical Pfaffian's bipartite case with the **polynomial-time Hungarian algorithm** (Jonker-Volgenant variant, O(n³)). The tropical kernel is now industrial for bipartite assignment — the canonical case for HPC scheduling, network flow, hospital rostering, MDM entity-resolution counting, and similar admissibility structures.

> v0.2.0a2 was the *theorem* deliverable (the conservation→rank-1 result + classification of all 0/1-valued matchgate rank-1 symmetric signatures into 12 conservation-class families for n ≥ 4). It lives in the private research notes; no public-facing code or docs change in this package. v0.2.0a3 picks up the engineering arc.

### Added — `holant_tools.tropical`

- **`hungarian_min_cost(cost)`** — minimum-weight bipartite assignment in O(n³). Pure Python, no scipy dependency. Returns `(min_cost, assignment)` where `assignment[i] = j` means worker i is assigned to job j.
- **`detect_bipartite_block_structure(matrix, tropical_zero=math.inf)`** — recognises 2n × 2n weight matrices where same-side pairs are tropical-zero (the natural encoding of K_{n,n} on a skew weight matrix). Returns `n` if bipartite, `None` otherwise.
- **`extract_bipartite_cost_matrix(matrix, n)`** — extracts the n × n cost block from a recognised bipartite matrix.

### Changed — `pfaffian(M, semiring=TropicalMinPlusSemiring)` now dispatches

- **Fast path (new):** if the input matrix has bipartite block structure (auto-detected via `detect_bipartite_block_structure`), the tropical Pfaffian is computed via Hungarian in **O(n³)**.
- **Fallback path (unchanged):** non-bipartite inputs continue to use the v0.2.0a1 recursive enumeration over perfect matchings (O((n−1)!!)). The polynomial-time tropical Pfaffian for non-bipartite planar matchgate networks (tropical-Plücker / tropical-Grassmannian construction) is the next v0.2.x deliverable.

The dispatch is transparent: every existing v0.2.0a1 call site continues to work, and bipartite inputs automatically benefit from the speedup.

### Added — worked example

- **`examples/10-tropical-optimisation/hpc_assignment_polynomial.py`** — scales the v0.2.0a1 demonstrator from n=5 to n=30 with the same `pfaffian(M, semiring=...)` API. Typical timing on a modern workstation:

  | n  | n!                    | Hungarian time | Brute force |
  |----|-----------------------|----------------|-------------|
  |  5 | 1.2 × 10²            | 0.1 ms         | 0.1 ms      |
  |  8 | 4.0 × 10⁴            | 0.1 ms         | 31 ms       |
  | 10 | 3.6 × 10⁶            | 0.1 ms         | 3.4 s       |
  | 15 | 1.3 × 10¹²           | 0.3 ms         | (impractical) |
  | 20 | 2.4 × 10¹⁸           | 0.4 ms         | (uncomputable) |
  | 30 | 2.7 × 10³²           | 1.0 ms         | (uncomputable) |

  At n = 30, brute force would need ~10³² matchings — well beyond any computational budget. Hungarian finishes in 1 ms and returns the exact optimum.

### Tests

- 10 new tests covering: exhaustive Hungarian on every 2×2 0..9 cost matrix (10000 cases), random 4×4 and 6×6 matchings vs brute force (70 trials total), valid-permutation guarantees, math.inf handling for forbidden edges, no-perfect-matching → +inf, bipartite-structure detection (positive, negative, odd-dim cases), polymorphic-pfaffian dispatch to Hungarian, consistency with v0.2.0a1 enumeration on small bipartite inputs, non-bipartite fallback. **125 tests total**, all passing.

### Docs

- `README.md` Scope section updated: tropical Holant kernel now has a "polynomial-time bipartite" sub-bullet noting the v0.2.0a3 Hungarian path. v0.2+ roadmap updated to reflect what's now shipped vs still pending (non-bipartite tropical Pfaffian, polymorphic tropical `sum_of_pfaffians`, weighted-signature compiler).
- `examples/10-tropical-optimisation/README.md` extended with the polynomial-time demo and scaling numbers.

### Honest scope (still alpha)

- **Bipartite K_{n,n} only.** Non-bipartite planar matchgate networks (the FKT / Galluccio-Loebl setting) still use enumeration; the tropical-Plücker / tropical-Grassmannian polynomial-time algorithm for that case is the next kernel deliverable.
- **General matchings on non-bipartite graphs** would require Edmonds' blossom algorithm (O(n³) but considerably more complex to implement); deferred.
- **No tropical `sum_of_pfaffians`** — the v0.1.5 multilinear evaluator remains standard-semiring only.
- **No tropical `matchgate_rank`** — Hankel rank over (min, +) is a known concept; implementation deferred.
- **No weighted-signature scheduling compiler** — `compile_to_holant_time_slot` still emits 0/1-valued signatures.

The headline change in v0.2.0a3 is that **bipartite tropical Pfaffian is now polynomial-time**, which covers the canonical scheduling / assignment / network-flow / matching applications. Closing the loop end-to-end on real PWA traces (weighted compilation → tropical evaluation) is the v0.2.x continuation.

Version bumped to 0.2.0a3.

## [0.2.0a1] — 2026-05-25

First alpha of the v0.2 line. Ships the **Tropical Holant kernel** — the (δ) direction from the internal research roadmap. The same Holant network that counts admissible configurations under the standard (+, ×) semiring now computes the cheapest admissible configuration under the tropical (min, +) semiring: optimisation as a *semiring choice* over the admissible set, not a category-extension of the framework.

### Added — `holant_tools.semiring`

- **`Semiring`** dataclass: an algebraic semiring (S, +, *, 0, 1) for Holant evaluation, with explicit `has_additive_inverse` and `has_multiplicative_inverse` flags that drive algorithm dispatch.
- **`StandardSemiring`** — sympy add/mul, S.Zero, S.One. The v0.1.x default; every existing caller of `pfaffian(M)` keeps the same behaviour.
- **`TropicalMinPlusSemiring`** — `min`, `+`, `+inf`, `0`. No additive inverse (you cannot un-take a minimum), so the Pfaffian's signed-sum-over-matchings definition collapses to the unsigned min-weight perfect matching.

### Added — polymorphic `pfaffian(M, semiring=...)`

`pfaffian` now accepts an optional `semiring` kwarg defaulting to `StandardSemiring`:

- **Standard path** — existing Parlett–Reid skew-LDLT in O(n³). Behaviour byte-for-byte unchanged; all v0.1.x call sites unaffected.
- **Tropical path** — recursive enumeration over perfect matchings. Smoke implementation: correct, O((n−1)!!). Polynomial-time replacement (Hungarian / tropical-Plücker) is the v0.2.x kernel deliverable.

The tropical path returns the **minimum weight over perfect matchings** of the input matrix, with `+inf` (= tropical zero) marking absent / forbidden edges. For an odd-dimensional matrix or a matrix with no perfect matching, it returns `+inf`.

### Added — worked example

- **`examples/10-tropical-optimisation/hpc_assignment_min_makespan.py`** — a 5-job 5-machine HPC assignment with a `cost[job, machine]` matrix; `pfaffian(M, semiring=TropicalMinPlusSemiring)` returns the cheapest admissible assignment, verified against brute-force `itertools.permutations` (120 matchings).
- **`examples/10-tropical-optimisation/README.md`** — the methodological framing (objective primary → admissibility primary, with optimisation as semiring choice), shipped/reachable/out-of-scope panels, references.

### Tests

- 8 new tests covering: semiring dataclass properties (distributivity sanity), backward compatibility of `pfaffian(M)` (positional call equals explicit `semiring=StandardSemiring`), tropical Pfaffian on 2×2 / 4×4 / 6×6 cases, agreement with brute-force `itertools.permutations`, odd-dim returns `+inf`, no-perfect-matching returns `+inf`, sympy Matrix input accepted. **115 tests total**, all passing.

### Docs

- `README.md` — LaTeX `$...$` markup replaced with PyPI-friendly plain text and Unicode (PyPI does not render LaTeX, only GitHub does). Test count updated; new "Tropical Holant kernel (v0.2.0a1)" section in Scope; v0.2+ roadmap reorganised.
- `docs/holant-tools-theory.md` — new section §10 *Tropical (min, +) Holant: semiring choice for optimisation*. Existing "Scope and roadmap" moved to §11.
- `docs/holant-tools-applications.md` — new section §10 *Tropical optimisation: argmin via semiring choice*, including the (objective primary → admissibility primary) inversion and the semiring-choice table.

### Honest scope (v0.2.0a1 is an alpha)

- **Smoke implementation, not yet polynomial-time.** O((n−1)!!) enumeration of perfect matchings. Good for n ≤ 8 demonstrations; not industrial.
- **No tropical `sum_of_pfaffians`** — the v0.1.5 multilinear evaluator is standard-semiring only. A polymorphic version is a v0.2.x follow-on.
- **No tropical `matchgate_rank`** — the v0.1.5 Hankel-rank-based rank computation is standard-semiring only. Tropical Hankel rank exists (cf. tropical algebraic geometry); implementation is a v0.2.x deliverable.
- **No weighted-signature scheduling compiler** — `compile_to_holant` / `compile_to_holant_time_slot` emit 0/1-valued signatures, not cost-weighted ones. Composing weighted compilation with tropical evaluation is the v0.2.x deliverable that closes the loop on real PWA traces.
- **The 28-orders-of-magnitude empirical claim** from v0.1.9 is about *evaluation cost* under the standard semiring; the tropical evaluator's per-Pfaffian cost is currently dominated by enumeration, not the underlying structural advantage. The structural claim transfers; the empirical speedup awaits the polynomial-time kernel.

Version bumped to 0.2.0a1.

## [0.1.10] — 2026-05-24

Eleventh release of the same day. Closes the v0.1.6 documented gap: **precedence DAG and exclusion-pair constraints are now compiled to Holant**, not just recorded in the `SchedulingInstance` data model. The full set of standard HPC scheduling primitives (assignment, capacity, precedence, exclusion) is now compilable.

### Added — precedence compilation (time-slot encoding only)

For each precedence edge `(before, after)`, the time-slot encoding adds an arity-2 NAND `(1, 1, 0)` on every `(x[before, s_a], x[after, s_b])` pair where `s_b < s_a` (the slot index is the temporal position; the forbidden case is `after`'s slot earlier than `before`'s). Number of NAND signatures per edge: $\binom{S}{2}$ where $S$ is the total slot count.

Precedence is **not expressible in the bipartite-capacity encoding** (no temporal ordering between (job, machine) variables). `compile_to_holant` records the constraints and emits a clear note: *"precedence: N edges NOT compiled (use compile_to_holant_time_slot for precedence support)."*

### Added — exclusion compilation (both encodings)

For each exclusion pair `(A, B)` ("jobs A and B cannot share a machine"):

- **Bipartite-capacity encoding**: per machine $m$, NAND on `(x[A, m], x[B, m])`. $M$ NANDs per exclusion pair.
- **Time-slot encoding**: per machine $m$, NAND on `(x[A, s_a], x[B, s_b])` for every distinct slot pair $(s_a, s_b)$ within machine $m$'s slot range. $M \cdot c \cdot (c-1)$ NANDs per exclusion pair where $c$ is per-machine capacity. (Same-slot case is already covered by the per-slot `AT_MOST_1_N`.)

### All new signatures are matchgate rank 1

The added arity-2 NAND signature `(1, 1, 0)` has Hankel rank 2 → matchgate rank 1. Adding precedence + exclusion compilation **does not increase the `max_rank` or `product_rank_bound`** of an instance — the structural-fingerprint apparatus is preserved. Verified empirically: a 5-job 3-machine instance with 2 precedence edges + 1 exclusion still has `product_rank_bound = 1` under the time-slot encoding.

### Compilation notes

Both encodings emit informative compilation notes:

- `"exclusions: N pairs compiled to M arity-2 NAND signatures (matchgate rank 1)."`
- `"precedence: N edges compiled to M arity-2 NAND signatures (matchgate rank 1)."` (time-slot only)
- `"precedence: N edges NOT compiled (bipartite-capacity encoding has no temporal ordering; use compile_to_holant_time_slot for precedence support)."` (bipartite only)
- Invalid endpoints (constraint references a job not in the instance) are silently skipped, with a note tracking the count.

### What this empirically unlocks

The four-coordinate structural-fingerprint apparatus and the SWF-archive scan results now apply to *complete* scheduling problems, not just (assignment + capacity) subsets. Real HPC instances with precedence DAGs from `SWFJob.preceding_job_number` (SWF field 17) can be compiled in full.

Combined with v0.1.9's time-slot encoding, the headline empirical claim now holds for the complete HPC-scheduling problem family: **all four standard primitives (assignment, capacity, precedence, exclusion) compile to matchgate rank 1**. The product_rank_bound stays at 1; the cost is dominated by the Pfaffian of size $O(NS)$ where $S$ is the slot count.

### Tests

- 6 new tests covering bipartite exclusion compilation, the precedence-NOT-compiled note, time-slot precedence compilation (NAND count = $\binom{S}{2}$), time-slot exclusion compilation, rank invariance under precedence + exclusion addition, and invalid-endpoint handling.

### Honest scope

- **Precedence in bipartite-capacity is a category limit**, not a missing feature: the encoding has no temporal information. Users wanting precedence support must use the time-slot encoding.
- **The slot index serves as the temporal position** in the time-slot encoding. This is a single-machine-time-slot interpretation; for multi-machine concurrent execution where time and machine are independent axes, a 3D (job × machine × time-slot) variable layout is needed (deferred to v0.2+).
- **Exclusions are interpreted as "cannot share a machine"** (the v0.1.6 definition). "Cannot run at the same time" is a different constraint (per-time-slot exclusion); not implemented.
- All new NANDs are arity 2; total network size grows by $O(P \cdot S^2)$ for $P$ precedence edges + $O(E \cdot M \cdot c^2)$ for $E$ exclusions. Polynomial in problem parameters.

Version bumped to 0.1.10.

## [0.1.9] — 2026-05-24

Tenth release of the same day. Ships the **time-slot encoding** — the structural-necessity refinement identified by the v0.1.8 empirical scans on KTH-SP2 and HPC2N. Confirms empirically that the rank-explosion failure mode of the v0.1.6 bipartite-assignment-with-capacity encoding **collapses to rank 1** under time-slot encoding, by up to 28 orders of magnitude on real PWA archives.

### Added — `compile_to_holant_time_slot` + `encoding` parameter

- **`compile_to_holant_time_slot(instance)`** in `holant_tools.scheduling`. Each machine of capacity $c$ unfolds into $c$ individual slots. Variable layout: `x[job, slot]` for the full pool of $S = \sum_m c_m$ slots.

  Signatures:
  - Per job: `EXACT_1_S` (each job to exactly one slot). Rank 1.
  - Per slot: `AT_MOST_1_N` (each slot at most one job). Rank 1.

  **Every signature is matchgate rank 1 — regardless of capacity, partition count, or workload size.** Product_rank_bound = 1 for any compiled instance.

- **`instance_coordinates(instance, encoding=...)`** — new `encoding` parameter selects between `"bipartite-capacity"` (default, v0.1.6 behaviour) and `"time-slot"` (v0.1.9). Backwards compatible.

### Empirical structural-improvement demonstration

Side-by-side on KTH-SP2 and HPC2N real PWA archives:

| Archive | Window | P | cap | jobs | BIP prod_rank | TS prod_rank | Reduction |
|---|---|---|---|---|---|---|---|
| KTH-SP2 | 24h | 25 | 4 | 163 | 847,288,609,443 | **1** | **12 orders** |
| KTH-SP2 | 24h | 4 | 25 | 163 | 28,561 | **1** | 4 orders |
| KTH-SP2 | 5d | 25 | 4 | 667 | 847,288,609,443 | **1** | 12 orders |
| HPC2N | 24h | 24 | 10 | small | 1 | 1 | (vacuous) |
| HPC2N | 5d | 60 | 4 | 135 | **4.2 × 10²⁸** | **1** | **28 orders** |

Translating to evaluation cost:

| Cell | Old: prod_rank × Pf-cost | New: 1 × Pf-cost | Improvement |
|---|---|---|---|
| KTH-SP2 24h P=25 | $8.5 \times 10^{11} \times 4075^3 \approx 5.7 \times 10^{22}$ ops | $16{,}300^3 \approx 4.3 \times 10^{12}$ ops | 10 orders |
| HPC2N 5d P=60 | $4.2 \times 10^{28} \times 8100^3 \approx 2.2 \times 10^{40}$ ops | $32{,}400^3 \approx 3.4 \times 10^{13}$ ops | **27 orders** |

The HPC2N P=60 case moves from "computationally impossible" to "doable on a modern workstation in seconds." This is the structural win the time-slot encoding delivers, and it's exactly what the v0.1.8 scan diagnosis predicted.

### The cascade-of-findings, now complete

| Stage | Result | Status |
|---|---|---|
| Primitives have bounded coordinates (example 07) | rank ≤ 2 up to arity 5 | ✓ |
| Family at fixed config: bounded (example 08) | max_rank constant as $N$ grows | ✓ |
| Family at growing capacity: bounded? (v0.1.8 scan) | **rank = ⌈cap/2⌉+1**, refuted | ✓ diagnosed |
| Refinement: time-slot encoding (v0.1.9) | **rank = 1 always** | ✓ confirmed |
| Real-archive scan (KTH-SP2, HPC2N) | predictions match to the digit | ✓ confirmed |
| Tropical Holant for argmin (the private research notes δ) | open | open |

### What the time-slot encoding unlocks

For applications that need **exact counting** of valid schedules:

- **Polynomial-time exact count** via single Pfaffian of size $O(NMC)$. CP-SAT counting is exponential; MCMC is approximate; this is exact + poly.

For applications that need **structural diagnosis**:

- **Encoding selection presolve**: measure rank across candidate encodings, pick rank-1 before passing to CP-SAT. Milliseconds of preflight, potentially hours of saved solver time downstream.
- **Rank-explosive pattern rewriting**: detect rank-explosive patterns and auto-rewrite to rank-1. Same solver, better-structured input.
- **Complexity-aware solver budgeting**: especially valuable in **cloud / data-centre meta-scheduling**, where a fleet running thousands of scheduling solves daily can allocate CPU budget proportional to the structural complexity coordinate. Avoid both wasting CPU on easy problems and timing out on hard ones.

The time-slot Pfaffian itself ($O((NMC)^3)$ in the dense case) is the practical bottleneck for the *counting* layer. For modest instances ($NMC \leq 10000$, Pfaffian $\leq 10^{12}$ ops, seconds on modern hardware) it is directly usable. For larger instances, the diagnostic-layer roles 1–6 (above) provide value without ever computing the Pfaffian explicitly.

### Tests

- 3 new tests covering: rank-1 invariant of `compile_to_holant_time_slot`, `product_rank_bound = 1` regardless of capacity, encoding-parameter validation. All previous tests pass.

### Honest scope

- **Time-slot encoding scales the variable count by capacity $C$**. The Pfaffian moves from $O((NM)^3)$ to $O((NMC)^3)$. For small $C$ this is fine; for large $C$ the Pfaffian itself can become the bottleneck, even at rank 1.
- **Precedence and exclusion constraints still recorded but not compiled** under either encoding (same v0.1.6 gap).
- **The framework is a diagnostic layer above industrial schedulers, not a replacement**. The empirical cost-reduction numbers above are for the matchgate-Pfaffian evaluation path; CP-SAT / Gurobi / SLURM are not affected directly. The value-add is in encoding selection, rewriting, decomposition, counting, and verification — not in solver speedup.

## [0.1.8.post1] — 2026-05-24

Documentation update: ran the v0.1.8 scan on a real Parallel Workloads
Archive trace (KTH-SP2, 28,476 jobs over 333 days on a 100-processor
IBM SP2). The empirical result on real data sharpens the structural
finding:

**Real-archive result (KTH-SP2, 72-cell scan)**:

| Window | P=2 (cap 50) | P=4 (cap 25) | P=10 (cap 10) | P=25 (cap 4) |
|---|---|---|---|---|
| 6h | rank 17–26 | rank 13 | rank 6 | rank 3 |
| 24h | rank 26 | rank 13 | rank 6 | rank 3 |
| 5d | rank 26 | rank 13 | rank 6 | rank 3 |

Per-machine matchgate rank = ⌈capacity/2⌉ exactly. **Rank is
workload-independent within a partition column** — the same rank shows
up for the same partition strategy regardless of window size. The
synthetic 200-job trace's pattern reproduces faithfully on real data.

Coverage stays bounded (0.77–1.00). Field-extension distance is 0 or 2;
no large primes needed.

The empirical confirmation makes the structural diagnosis precise:

> **For the bipartite-assignment-with-capacity encoding, matchgate rank
> is determined by the partition strategy alone. The workload
> contributes nothing to the rank coordinate beyond what fixing the
> encoding determines.**

Refinement-direction implications documented in
`examples/09-swf-parser/README.md`. No code changes.

## [0.1.8] — 2026-05-24

Ninth release of the same day. Runs the v0.1.7 SWF parser end-to-end on a 200-job synthetic HPC trace and produces the **first empirical structural-fingerprint result** — the operational answer to step 4 of the empirical-validation plan for this workload family.

### The headline empirical finding

An 84-cell systematic scan (window × partition sweep) on a 200-job, 128-processor synthetic HPC workload reveals that the v0.1.7 bipartite-assignment-with-capacity compilation **does not preserve bounded coordinates at scale**:

| Window | P=4 | P=8 | P=16 | P=32 |
|---|---|---|---|---|
| 200 | rank 1 | rank 1 | rank 4 | rank 3 |
| 500 | rank 1 | rank 9 | rank 5 | rank 3 |
| 1000 | **rank 17** | rank 9 | rank 5 | rank 3 |
| 2000 | **rank 17** | rank 9 | rank 5 | rank 3 |

The per-signature matchgate rank of `AT_MOST_k_n` scales as $\lceil k/2 \rceil$ where $k$ = capacity per machine. Large workloads × low partition counts produce large $k$, blowing rank to 17. Fine partitioning lowers per-signature rank but multiplies the number of signatures, so product_rank explodes ($1.85 \times 10^{15}$ at P=32, W=2000).

**Rank distribution across 84 cells**: {1: 22, 2: 4, 3: 27, 4: 1, 5: 13, 6: 1, 7: 2, 9: 9, 16: 2, 17: 3}.

**Coverage stays bounded** (min 0.78, median 0.91, max 1.00). Coverage is NOT the failing coordinate. Field-extension distance is either trivial (F_2) or short-circuits on individual infeasibility. **The structural failure is concentrated in matchgate rank.**

### What this empirical finding actually tells us

The hypothesis-validation cascade now has data:

- **Primitives** (example 07): bounded coordinates ✓
- **Family / scaling scan** (example 08): bounded coordinates at constant $V_2$ ✓
- **Real-workload-like scan** (example 09, this release): **rank blows up** for the bipartite-assignment-with-capacity compilation at large windows.

This is exactly what step 4 was designed to surface: measure the coordinates, identify which one fails, use the diagnosis to refine. The honest verdict for this encoding / family combination:

- **The naive encoding does not scale.** Capacity per machine grows with workload size; per-signature matchgate rank grows with capacity.
- **Refinement directions identified:**
  1. Time-slot encoding (per-slot unary variables — each slot is a rank-1 `EXACT_1`; capacity becomes a slot count, not a high-rank signature).
  2. Compositional decomposition (use coverage to identify bounded sub-problems; brute-force the rest).
  3. Tropical Holant (the internal research roadmap (δ) — optimisation via $(\min, +)$ semiring may collapse rank-explosive constraints).

### Added — empirical-scan tooling

- **`examples/09-swf-parser/scan_archive.py`** — systematic window × partition sweep over any SWF file. Reports the (max_rank, prod_rank, coverage) grid + the coordinate distribution + a structural diagnosis. Default scans `larger_sample.swf` (84 cells, ~5 min); works on any local `.swf` or `.swf.gz` file.

- **`examples/09-swf-parser/larger_sample.swf`** — 200-job synthetic HPC-flavoured trace with realistic properties (long-tail job sizes 1–32 procs, varied wait times, ~5% precedence dependencies, 128-proc system). For the empirical-scan demonstration.

- **`instance_coordinates(instance, compute_field_distance=...)`** — new keyword argument. Fast-path mode skips the field-extension distance computation (the slow coordinate that iterates over primes). Default `True` for backward compatibility; pass `False` for large empirical sweeps where field-ext distance is computed selectively. Tests cover both modes.

- **`parse_swf(path)`** now handles `.swf.gz` files transparently. Real Parallel Workloads Archive downloads are gzipped; the parser auto-detects from the `.gz` suffix.

### Documentation

- `examples/09-swf-parser/README.md` updated with the empirical finding tabulated, the structural diagnosis, the three refinement directions, and instructions for applying the scan to real PWA downloads.

### What's confirmed; what's refuted

| Hypothesis | Status after v0.1.8 scan |
|---|---|
| Scheduling primitives have bounded coordinates | ✓ confirmed (example 07) |
| Bipartite-assignment-with-capacity family at fixed configuration: bounded | ✓ confirmed (example 08 scaling scan) |
| Bipartite-assignment-with-capacity family at growing capacity: bounded | ✗ **refuted** (this release; rank scales with $k/2$) |
| Some encoding for HPC workloads gives bounded coordinates | open (refinement directions identified) |

### Honest scope

- **Synthetic trace, not a real archive.** The 200-job sample has realistic properties but is hand-generated. A real archive run is the user's next step (the scan script handles `.swf.gz` directly).
- **The "rank explosion" is for ONE specific encoding** (bipartite assignment with `AT_MOST_k` capacity per machine). Other encodings (time slots, compositional, tropical) are open.
- **No code change refutes the framework's theoretical content.** The cost-factorisation $\prod r_v \cdot 4^g \cdot O(p^d) \cdot 2^{(1-c)V} \cdot \text{poly}(n)$ is correct; what the scan reveals is that for HPC scheduling at scale, *this particular compilation* puts the workload outside the bounded-coordinate class. Refining the compilation is the v0.2+ research path.

## [0.1.7] — 2026-05-24

Eighth release of the same day. Ships the **SWF (Standard Workload Format) parser** — step 3 of the empirical-validation plan. Parser layers the Parallel Workloads Archive's standard 18-field format onto the v0.1.6 `SchedulingInstance` data model, making real workload traces operationally tractable for the four-coordinate apparatus.

### Added — `holant_tools.swf` (new module)

- **`SWFJob`**, **`SWFHeader`**, **`SWFWorkload`** — dataclasses for the 18-field SWF job records and the archive's `; key: value` header metadata.
- **`parse_swf(path)`** and **`parse_swf_string(text)`** — file / in-memory parsing. Handles comment lines (`;`), header fields (`UnixStartTime`, `MaxNodes`, `MaxProcs`, `MaxJobs`, `MaxPartitions`, etc.), and the 18-field job record format faithfully.
- **`instance_from_window(workload, t_start, t_end, machine_partitions, total_capacity_override)`** — extracts a `SchedulingInstance` of jobs submitted in `[t_start, t_end)`. Machine pool derived from the archive's total capacity, partitioned into `machine_partitions` logical machines of approximately equal capacity. Precedence dependencies (SWF field 17) that fall within the job set are recorded in the instance.
- **`instance_from_snapshot(workload, t, machine_partitions, total_capacity_override)`** — same machinery, applied to jobs *active* (submitted but not completed) at a specific time `t`.

### Empirical demonstration

`examples/09-swf-parser/swf_to_instance.py` parses the bundled `sample.swf` (19 jobs, 64-processor system) and extracts instances three ways:

| Extraction | Vars | max_rank | prod_rank | Coverage mean | Reading |
|---|---|---|---|---|---|
| Window [0, 2000), 4 machines × cap 16 | 48 | 1 | 1 | 1.0000 | trivially in matchgate corner (cap > jobs; AT_MOST vacuous) |
| Window [0, 2000), 8 machines × cap 8 | 96 | 3 | 6561 | 0.8846 | non-trivial rank-3 regime; sum-of-Pfaffians at cost $3^8 \cdot \text{poly}(96)$ |
| Window [0, 2000), 16 machines × cap 4 | 192 | 3 | 4.3M | 0.8846 | tight capacity; still polynomial vs $2^{192}$ direct |

The demo shows that **abstraction choice (partition count) directly determines which coordinate regime the instance lands in.** This is the operationally important finding for step 3: when extracting from a real archive, partition count is a knob the experimenter controls.

### Bundled sample

- `examples/09-swf-parser/sample.swf` — 19-job synthetic SWF file with one precedence dependency, demonstrating the format. **Not a real trace.** Real archives (SDSC SP2, ANL Intrepid, etc.) are downloaded separately from the Parallel Workloads Archive; each has its own attribution / use policy.

### What v0.1.7 makes possible (step 3 of the empirical-validation plan)

The pipeline is now operational end-to-end:

```
real SWF archive  →  parse_swf  →  SWFWorkload
                                       ↓
                       instance_from_window / instance_from_snapshot
                                       ↓
                              SchedulingInstance  (v0.1.6)
                                       ↓
                              instance_coordinates
                                       ↓
                              four coordinates per instance
```

Running this across many time windows and partition choices on a real archive (e.g., SDSC SP2's 73k jobs) yields the *empirical distribution* of the four coordinates for that workload family. That distribution IS the structural-bound evidence (step 4 of the plan). The full archive scan is multi-session work; v0.1.7 ships the parser, the demo, and the synthetic sample sufficient to validate the pipeline.

### Compilation note clarified

- Compilation notes from `compile_to_holant` previously said "(likely matchgate rank 2)" for any cap ≥ 2 / arity ≥ 4 machine. v0.1.7 narrows this: vacuously-satisfied capacity constraints (cap ≥ n_jobs) are no longer flagged, and the message reads "(non-trivial; rank > 1 expected)" for genuinely-constraining cases.

### Tests

- 7 new tests covering SWF parsing, header recovery, `jobs_active_at`, `instance_from_window` (+ precedence), `instance_from_snapshot`, uneven partition splits, and error handling on short lines. All previous tests pass.

### Honest scope

- **Parser correctness against the SWF spec, not large-archive performance.** The parser handles the format faithfully on the synthetic sample (and tests verify the 18-field decoding). Performance on real archives (hundreds of thousands of jobs) is not profiled.
- **Job-set + machine-pool abstraction**, not full cluster reconstruction. A real cluster's state at time $t$ depends on backfill, reservations, priority queues — none of which are in SWF.
- **Precedence still recorded but not compiled.** Same gap as v0.1.6.
- **No archive bundled.** Parallel Workloads Archive files are downloaded by the user; each archive has its own attribution / use policy.

### Documentation calibration

- The structural-bound empirical confirmation (max_rank constant as $N$ grows in the bipartite-assignment-with-capacity family) is now framed as a *family-level* result (example 08 README + example 07 README), not just primitive-level. This is an empirical promotion of the hypothesis-validation cascade: primitives → family → real workloads (step 3).

## [0.1.6] — 2026-05-24

Seventh release of the same day. Introduces a **scheduling adapter** that compiles scheduling-instance descriptions (jobs, machines, capacities) to Holant configurations and lifts the v0.1.5 four-coordinate apparatus to instance-level structural analysis.

### Added — `holant_tools.scheduling` (new module)

The scoped first cut covers the **bipartite-assignment-with-capacity** family:

- **`Job(name, processors, walltime, priority, deadline)`** — schedulable job dataclass.
- **`Machine(name, capacity)`** — compute-resource dataclass.
- **`SchedulingInstance(jobs, machines, precedence, exclusions, name)`** — instance description, with validation (unique job/machine names).
- **`compile_to_holant(instance)`** — produces a `CompiledInstance` with per-job `EXACT_1` signatures and per-machine `AT_MOST_capacity` signatures, on a flat `x[job, machine]` variable layout. Returns the signature/variable-index pairs plus compilation notes flagging which constraints became rank-2.
- **`instance_coordinates(instance)`** — lifts the v0.1.5 four coordinates to instance level. Returns an `InstanceCoordinates` with per-signature matchgate ranks, the aggregate `max_rank`, the `product_rank_bound` (= the sum-of-Pfaffians term count), the configuration coverage, and the field-extension distance.

The data model also records `precedence` (DAG edges) and `exclusions` (machine-sharing prohibitions), but these are not yet compiled to Holant — flagged in compilation notes so the gap is visible.

### Empirical highlight from `examples/08-scheduling-adapter/instance_fingerprint.py`

The structural-bound scan: for the bipartite-assignment-with-capacity-2 family at fixed machines `[cap-1, cap-2, cap-2]`, vary jobs $N = 3, 4, \ldots, 9$:

| $N$ | Vars | Distinct sigs | max_rank | prod_rank_bound | Coverage mean |
|---|---|---|---|---|---|
| 3 | 9 | 3 | 1 | 1 | 1.0000 |
| 4 | 12 | 3 | 2 | 4 | 0.9778 |
| 5 | 15 | 3 | 2 | 4 | 0.9683 |
| 6 | 18 | 3 | 2 | 4 | 0.9643 |
| 7 | 21 | 3 | 2 | 4 | 0.9630 |
| 8 | 24 | 3 | 2 | 4 | 0.9630 |
| 9 | 27 | 3 | 2 | 4 | 0.9636 |

**The structural-bound hypothesis holds empirically for this family**: `max_rank` stays at 2 and `product_rank_bound` stays at $2^2 = 4$ as $N$ grows. Sum-of-Pfaffians evaluation cost is therefore $4 \cdot \mathrm{poly}(NM)$ — polynomial — independent of $N$, in contrast to the $2^{NM}$ direct-enumeration cost.

### What v0.1.6 makes possible

The adapter is **step 2 of the empirical-validation plan** sketched in `examples/07-structural-fingerprint/README.md`. Specifically, it makes the following follow-up projects scoped and operational:

- **Step 3**: run `instance_coordinates` across 100+ real instances from a public workload archive (Parallel Workloads Archive: SDSC SP2, ANL Intrepid). Parser layers from SLURM job traces / AMPL / MiniZinc / ILP to `SchedulingInstance` are the engineering glue.
- **Step 4**: either confirm bounded coordinates on a real family (publishable structural result + poly-time algorithm) or identify the coordinate that blows up (also publishable: refine the encoding).
- **Step 5**: head-to-head benchmarks against CP-SAT counting mode, SLURM exact-counting, Gurobi.

### Tests

- 5 new tests in `tests/test_holant_tools.py` covering basic compilation, the matchgate-rank jump, the product-rank bound, the structural-bound scan (max_rank constant across $N = 4..7$), and input validation.

### Honest scope

- **Family**: bipartite-assignment-with-capacity. Precedence and exclusions are recorded but not yet compiled (each is a focused engineering extension).
- **Not a SLURM / AMPL / MiniZinc parser**. Those layers take `SchedulingInstance` as the intermediate representation.
- **Field-extension distance** commonly reports `exceeds_max` for EXACT_1 + AT_MOST_$k$ configurations due to the v0.2 single-chart limitation. Matchgate-rank and coverage are chart-independent and reliable.

## [0.1.5] — 2026-05-24

Sixth release of the same day. Introduces four **structural-fingerprint techniques** that extend the polynomial-time matchgate / holographic-algorithm route beyond the planar-matchgate corner of v0.1.4. The techniques each address a practically important scheduling case that example 06 could not previously reach.

### Added — Technique 1: Hankel-rank matchgate-rank decomposition

- **`matchgate_rank(sigma)`** in `holant_tools.matchgate_rank` — compute the matchgate rank of an arbitrary symmetric signature in $O(n^3)$ via the Hankel-matrix rank. By Kronecker's theorem on linear recurrences, the Hankel rank equals the order of the minimal recurrence the signature satisfies; each matchgate (Form-1) component contributes at most 2 to that order, giving `matchgate_rank = ceil(hankel_rank / 2)`.

  The function returns a `MatchgateRankResult` with `rank`, `hankel_rank`, `order`, and the minimal `recurrence` (annihilator) as a witness. The recurrence's characteristic polynomial can be factored to obtain explicit Form-1 component decompositions.

  **Practical value for scheduling**: capacity-$k$ constraints (`AT_MOST_k_n`, `EXACT_k_n`) at arity $\geq 4$ have matchgate rank 2 — *one* coordinate-step outside the matchgate corner. With this technique, those constraints are *characterised* (not declared intractable) and become evaluable via Technique 2 below.

- **`hankel_matrix(values, k=None)`** — utility that builds the Hankel matrix of a sequence at a chosen window size.

### Added — Technique 2: Sum-of-Pfaffians Holant evaluator for bounded-rank inputs

- **`holant_sum_of_pfaffians(terms)`** and **`holant_sum_of_genus_g(terms, genus)`** in `holant_tools.holant` — weighted Pfaffian-sum evaluators for Holant networks whose per-vertex signatures decompose into bounded sums of matchgate components.

  By multilinearity of the Holant in per-vertex signatures, if every $\sigma_v$ decomposes as $\sum_j \lambda_{v,j} \sigma_{v,j}^{mg}$, then $\mathrm{Holant}(\Omega)$ is the weighted sum of Pfaffians of all $\prod_v r_v$ term-networks. Cost: $\prod_v r_v$ Pfaffians (or $\prod_v r_v \cdot 4^g$ for genus $g$).

  **Practical value for scheduling**: a configuration with $V$ rank-2 capacity constraints has cost $2^V \cdot \mathrm{poly}(n)$. For HPC instances where capacity constraints are bounded by $O(\log n)$ (typical), this is polynomial. Capacity-$k$ for general $k$ contributes $\lceil k/2 \rceil$ per such constraint.

### Added — Technique 3: Field-extension distance as output coordinate

- **`field_extension_distance(signatures, primes_to_try, include_algebraic_closure)`** in `holant_tools.srp_solver` — promote the Cai-Lu §5.1 mod-$p$ phenomenon from solver parameter to output coordinate. Iterates $\overline{\mathbf{Q}}$ (if requested) then ascending primes, returning the *first* feasible field as a `FieldExtensionDistanceResult`.

  Reproduces the canonical mod-7 result exactly: `field_extension_distance({EQ_2, OR_3})` gives `distance=7`, witness `(u, v) = (2, 3)` over $\mathbf{F}_7$.

  **Practical value for scheduling**: modular / round-robin / periodic scheduling structure that produces mod-$p$ feasibility (rather than $\overline{\mathbf{Q}}$ feasibility) is now identified automatically — counting modulo $p$ then becomes a single Pfaffian-time call.

### Added — Technique 4: Sub-signature projection coverage

- **`signature_coverage(sig)`** and **`configuration_coverage(sigs)`** in `holant_tools.coverage` — compute the fraction of $(n_0, n_1)$ restriction patterns that are individually matchgate-realisable. Returns per-pattern results plus aggregate min/mean/max coverage statistics.

  **Practical value for scheduling**: real instances are *built compositionally* — uniform bulk with a few exceptional constraints. Coverage quantifies this split. A signature with coverage close to 1 admits a hybrid algorithm (brute-force the $h$ exceptions at cost $2^h$, SRP-Pfaffian the realisable bulk).

  Empirical demonstration: the Cai-Lu §5.2 `NON_REALIZABLE_EXAMPLE` (arity 6, globally non-realisable) has coverage 23/28 = 0.821 — globally non-realisable yet "matchgate almost everywhere" with 5 structured exceptions.

### Added — Worked example demonstrating the wider scheduling scope

- **`examples/07-structural-fingerprint/four_coordinate_fingerprint.py`** — end-to-end demonstration of all four techniques on HPC-scheduling-flavoured signatures. Five parts:

  1. **Technique 1**: structural-fingerprint table over a primitive library (`EXACT_k_n`, `AT_MOST_k_n`, `OR_n`, `EQ_n`, `PARITY_n`, `NAE_n`). Headline signal: matchgate-rank jump from 1 to 2 at arity 4 for capacity/threshold constraints.
  2. **Technique 1 in depth**: explicit Form-1 component decomposition of $\sigma_w = 1 + 2^w + 3^w + 4^w$ (arity 7). Recovers the minimal recurrence, factors the characteristic polynomial $(r-1)(r-2)(r-3)(r-4)$, pairs roots into matchgate components, solves the Vandermonde system for coefficients.
  3. **Technique 2**: sum-of-Pfaffians multilinearity verified symbolically with $\alpha \cdot \mathrm{Pf}(M_1) + \beta \cdot \mathrm{Pf}(M_2)$.
  4. **Technique 3**: Cai-Lu §5.1 mod-7 reference, exact reproduction.
  5. **Technique 4**: sub-signature coverage on `NON_REALIZABLE_EXAMPLE` showing the "matchgate almost everywhere" signal.

  Concludes with a `VALUE` panel listing five practical scheduling cases now reachable via the v0.1.5 techniques (capacity-$k$ via Technique 1+2, modular structure via Technique 3, bulk-with-exceptions via Technique 4, non-planar bounded genus via existing v0.3-alpha).

### Composite cost factorisation

For a Holant configuration with matchgate ranks $\{r_v\}$, genus $g$, field-extension distance $p$, and coverage $c$:

$$T \leq \left(\prod_v r_v\right) \cdot 4^g \cdot O(p^d) \cdot 2^{(1-c) V} \cdot \mathrm{poly}(n)$$

Each factor a structured penalty over the planar-matchgate base case ($r = 1$, $g = 0$, $p = \mathrm{char}\ 0$, $c = 1$, giving $\mathrm{poly}(n)$). Polynomial when each coordinate is bounded — which is the structural-bound hypothesis for natural scheduling families built compositionally from a small library of constraint primitives.

### Tests

- 13 new tests in `tests/test_holant_tools.py` covering the four techniques, the explicit decomposition, and the demo's headline claims. All previous tests pass.

### Honest gaps

- **Single-chart limitation**. The v0.2 SRP solver uses one chart of the basis manifold $\mathcal{M}$; some configurations report `exceeds_max` for field-extension distance because their realising basis is outside the chart. The matchgate-rank and coverage coordinates do not depend on basis manifold charts and are unaffected.

- **Per-signature coverage**. Coverage is computed per signature, not per network. Network-level coverage (respecting shared variables) is a follow-up.

- **Underdetermined decomposition**. For short signatures (arity $\leq 5$), the explicit Form-1 decomposition may be non-unique; the rank is still correct as a lower bound, and longer signatures yield unique decompositions (illustrated in example 07 Part 2).

## [0.1.4] — 2026-05-24

Fifth release of the same day; closes the v0.1.3 deferred-features list (non-adjacent gates, Pauli-X/Y observables) and replaces the recursive factorial-time Pfaffian with an O(n³) algorithm so the observables actually scale.

### Added — non-adjacent matchgate gates

- **`FreeFermionCircuit.apply_majorana_rotation(R, qubit_pair)`** now accepts non-adjacent qubit pairs. The $4 \times 4$ orthogonal $R$ is applied to the four Majoranas $(c_{2q_1}, c_{2q_1+1}, c_{2q_2}, c_{2q_2+1})$ regardless of whether $q_1$ and $q_2$ are adjacent. This is a fermionic Gaussian operation on those four modes — it does **not** correspond to the same 2-qubit unitary as in the adjacent case, because the intermediate Jordan-Wigner string is absorbed into the Majorana representation.

- **`FreeFermionCircuit.apply_majorana_rotation_at_indices(R, indices)`** — apply a $k \times k$ orthogonal rotation to an arbitrary list of Majorana indices, for advanced users who want full control.

### Added — general Pauli-string observables (X, Y, Z mixed)

- **`FreeFermionCircuit.expectation_pauli_string(pauli_dict)`** — expectation value $\langle P_{q_1} \cdots P_{q_m} \rangle$ for an arbitrary Pauli string (each $P_{q_i} \in \{X, Y, Z\}$), computed via Jordan-Wigner expansion to a Majorana product and then Wick's theorem on the covariance matrix. Closes the most-asked-for v0.1.3 deferred feature.

  Verified against state-vector simulation on 12 Pauli strings (single Z/X/Y, two-qubit X-X / Y-Y / X-Y / X-Z, three-qubit mixed) — exact agreement to machine precision.

### Changed — O(n³) Pfaffian

- **`pfaffian(M)`** in `holant_tools.holant` now uses the Parlett-Reid skew-symmetric LDLT decomposition: reduce $M$ to skew-block-tridiagonal form by simultaneous row + column operations; the Pfaffian is the product of the super-diagonal $2 \times 2$ block entries times a sign from any row/column swaps. Previously the recursive first-row expansion gave $O((2k - 1)!!)$ factorial complexity, which made the v0.1.4 Pauli-string observables hang at $n \geq 16$. The new algorithm makes $\langle X_0 X_{19} \rangle$ on a 20-qubit Trotterised chain run in ~3 seconds.

  Behaviour is unchanged: same signature, same return type, accepts both symbolic and numeric matrices. Matches the recursive formula to machine precision on all existing tests.

### Added — X-X correlator worked example

- **`examples/04-matchgate-quantum-circuits/xx_correlator.py`** — the canonical phase-structure probe of a transverse-field Ising chain. Computes $\langle X_0 X_r \rangle$ at the final time of a Trotterised time evolution, for $r = 1, \ldots, n - 1$. Verified vs state-vector at $n = 4$ to $2 \times 10^{-17}$ (machine precision); scales to $n = 20$ in ~3 seconds where the state-vector simulation would need $2^{20}$ amplitudes plus exponential observable-matrix construction.

### Tests

- 5 new tests: `test_non_adjacent_majorana_rotation`, `test_pauli_string_z_only`, `test_pauli_string_x_correlator_against_state_vector`, `test_pauli_string_mixed_xyz`, `test_pauli_string_empty_returns_one`. **71 tests total**, all passing.

### Roadmap update

The v0.1.x line now ships a usable free-fermion / matchgate quantum-circuit simulator with all standard Pauli observables and arbitrary 2-qubit gate placement.

Still deferred for v0.2+:
- Number-conserving fermionic Gaussian states and general initial states beyond the vacuum.
- Fermionic correlators (Majorana 2-point functions, occupation numbers).
- Dissipative / open-system fermionic Gaussian evolution.
- XY model and Heisenberg-XXZ dynamics demos.

## [0.1.3] — 2026-05-24

Fourth release of the same day; extends the free-fermion simulator with the ergonomic API and physics-grade observables.

### Added — unitary-to-Majorana-rotation conversion

- **`unitary_to_majorana_rotation(U)`** — converts a $4 \times 4$ matchgate unitary $U$ to the corresponding $4 \times 4$ orthogonal Majorana rotation $R$. Formula: $R_{ji} = (1/4) \mathrm{tr}(c_j U c_i U^\dagger)$ using the Hilbert-Schmidt orthogonality of the local 2-qubit Majoranas. Verified against the canonical rotations `majorana_rotation_xx/yy/z_left` to exact symbolic agreement.

- **`FreeFermionCircuit.apply_matchgate(U, qubit_pair)`** — convenience method that accepts a $4 \times 4$ unitary directly (internally converts to $R$ via `unitary_to_majorana_rotation`). Users no longer need to construct Majorana rotation matrices by hand.

### Added — multi-qubit Pauli-Z expectations via Wick's theorem

- **`FreeFermionCircuit.expectation_z_product(qubits)`** — multi-qubit Pauli-Z product $\langle Z_{q_1} Z_{q_2} \cdots Z_{q_m} \rangle$ via the Pfaffian of the $2m \times 2m$ covariance submatrix. The cancellation of $i^m$ (from Wick) and $(-i)^m$ (from $Z = -i c_{2q} c_{2q+1}$) makes the formula clean: $\langle Z_{q_1} \cdots Z_{q_m} \rangle = \mathrm{Pf}(M_{\rm sub})$. Verified against state-vector simulation for all 10 subsets of a 4-qubit XX/YY circuit, exact agreement.

- **`FreeFermionCircuit.expectation_majorana_product(indices)`** — general Majorana product $\langle c_{i_1} \cdots c_{i_k} \rangle = i^{k/2} \mathrm{Pf}(M_{\rm sub})$ for even $k$, zero for odd $k$.

### Added — Ising chain dynamics worked example

- **`examples/04-matchgate-quantum-circuits/ising_chain_dynamics.py`** — Trotterised time-evolution of the 1D transverse-field Ising model $H = -J \sum X_j X_{j+1} - h \sum Z_j$ via Majorana rotations.

  Part 1: at $n = 4$ qubits, $J = h = 1$ (critical point), 10 Trotter steps. Magnetisation $M_z(t)$ tracked at each step. Free-fermion matches state-vector exact within $3.3 \times 10^{-16}$ (machine precision).

  Part 2: scaling to $n = 30$ qubits in ~2 seconds. State-vector simulation at $n = 30$ would need $2^{30} \approx 10^9$ amplitudes (~16 GB at double precision); free-fermion uses $60 \times 60$ matrices.

### Tests

- 6 new tests for `unitary_to_majorana_rotation`, `apply_matchgate`, Pauli-Z products, Majorana product, and the odd-product-zero identity. **66 tests total**, all passing.

### Roadmap update

The v0.1.3 release closes the most-asked-for usability gaps in the free-fermion simulator: users can now write `circuit.apply_matchgate(U)` with a 4×4 unitary and compute arbitrary Pauli-Z product expectations.

Still deferred for v0.1.4+:
- Non-adjacent matchgate gates with Jordan-Wigner string handling.
- Generalised observables (Pauli-X / Pauli-Y products, fermionic correlators).
- General initial states beyond the vacuum.
- XY model and Heisenberg-XXZ dynamics demos.

## [0.1.2] — 2026-05-24

Third release of the same day; ships the **free-fermion / matchgate quantum-circuit simulator** kernel.

### Added — `FreeFermionCircuit`

- **`holant_tools.free_fermion.FreeFermionCircuit`** — polynomial-time matchgate quantum-circuit simulator via the covariance-matrix representation of fermionic Gaussian states. Valiant 2002 + Terhal-DiVincenzo 2002.

  Capabilities:
  - Vacuum-state initialisation `FreeFermionCircuit(n_qubits)` with the standard $\bigoplus_j [[0, 1], [-1, 0]]$ covariance.
  - `apply_majorana_rotation(R, qubit_pair)` — apply a $4 \times 4$ orthogonal Majorana rotation to adjacent qubits, updating the $2n \times 2n$ covariance matrix as $M \to R_{\text{full}} M R_{\text{full}}^T$.
  - `expectation_z(qubit)` — single-qubit Pauli-Z expectation values.
  - 4 canonical Majorana rotations exported: `majorana_rotation_z_left`, `majorana_rotation_z_right`, `majorana_rotation_xx`, `majorana_rotation_yy`. Each verified against state-vector simulation.

- **`is_matchgate_unitary(U)`** — checks whether a $4 \times 4$ unitary is a matchgate in Valiant 2002's sense: block structure + determinant equality.

### Added — worked example

- **`examples/04-matchgate-quantum-circuits/free_fermion_demo.py`** — three-part demonstration:
  - Part 1: 2-qubit circuit `XX(π/3) → YY(π/3) → Z_left(π/3)`; covariance-matrix evolution gives `<Z_0> = <Z_1> = 1` exactly, matching state-vector simulation. **Exact symbolic proof of correctness.**
  - Part 2: scaling demonstration on 4-, 8-, 16-, 32-qubit chains; covariance-matrix update is polynomial in qubit count.
  - Part 3: timing comparison vs state-vector at $n = 4, 6, 8, 10$. At $n = 10$ the state-vector simulator is already 18× slower; the gap doubles per added qubit (state-vector grows as $2^n$, free-fermion as polynomial).

### Tests

- **8 new tests** for the free-fermion simulator and `is_matchgate_unitary`. **60 tests total**, all passing.

### Scope

What v0.1.2 ships:

- Nearest-neighbor matchgate gates only (the caller provides a $4 \times 4$ orthogonal Majorana rotation $R$).
- Product-state initialisation (the vacuum $\lvert 00 \ldots 0 \rangle$).
- Single-qubit Pauli-Z observables.

What v0.1.2 defers (see Roadmap below for the full plan):

- Automatic conversion: matchgate 2-qubit unitary $U$ → corresponding $4 \times 4$ Majorana orthogonal $R$. Users currently supply $R$ directly; v0.1.3 will accept $U$ and compute $R$.
- Non-adjacent matchgate gates (Jordan-Wigner string handling).
- General observables (Pauli-Z products, etc.) via Wick's theorem.
- Initial states beyond product states.
- Worked physics examples (Ising-chain dynamics, XY model).

## [0.1.1] — 2026-05-24

Second release of the same day, with significant added functionality.

### Added — automatic Kasteleyn-orientation construction

- **`holant_tools.kasteleyn.kasteleyn_orient`** — given a planar embedding as a rotation system (cyclic CCW order of neighbours at each vertex), constructs a Kasteleyn-oriented skew-symmetric matrix automatically. Algorithm: face enumeration from rotation system → outer-face selection → arbitrary initial orientation → dual-graph spanning tree → reverse-BFS parity-fixing traversal.
- This was the v0.2 deferred work flagged in v0.1.0's "known limitations." Now shipped.
- Verified on the canonical small cases: $C_4 = K_{2,2}$ (|Pf| = 2), $K_4$ (|Pf| = 3), planar bipartite 6-cycle worker-task graph (|Pf| = 2).

### Added — scheduling example subfolder

- **`examples/06-scheduling-assignment-counting/`** demonstrating where the matchgate route applies to operations scheduling: counting valid worker-task assignments via FKT Pfaffian, with the **four-question test** that decides whether a given scheduling problem fits the matchgate-tractable corner.
- **`bipartite_assignment_counting.py`** — small worker-task counting; uses the new `kasteleyn_orient` to auto-construct the orientation.
- **`divide_iterate_recompile.py`** — when the global problem fails the four-question test, find a small "bridge" subset whose removal makes the remainder planar; iterate over bridge assignments; sum FKT counts. Demonstrated on $K_{3,3}$ (bridge = 1 worker → 6 matchings recovered) and $K_{4,4}$ (bridge = 2 workers → 24 matchings recovered).

### Documentation

- Repository restructured: long-form docs moved to `docs/`; examples reorganised into 6 thematic subfolders (counting CSPs, hardness screening, perfect matchings, matchgate quantum circuits, portfolio routing, scheduling assignment counting).
- All cross-references updated for the new layout.
- **`docs/holant-tools-applications.md`** substantially expanded (now ~3,200 words, 10 sections): each section has concrete worked examples linked into `examples/`, with an efficiency comparison vs other counting methods, and an explicit TSP / Hamiltonian-cycle calibration in "Where this honestly doesn't help."
- **52 tests** passing (47 + 5 new Kasteleyn-orientation tests).

### Known limitations (carried over from v0.1.0)

- Non-symmetric signatures of arity ≥ 5 are not yet supported (parity-only for now, over-approximate).
- Single chart of $\mathcal{M}$; the second chart $\beta = \begin{pmatrix} 1 & u \\ w & 1 \end{pmatrix}$ containing the standard basis is not yet implemented.
- Holant$^*$ / Holant$^c$ variants (auxiliary signatures available) not yet supported.
- Translation layers from common formats (SAT, CSP, MILP) to matchgate signatures not yet implemented.
- General-planar embedding from coordinates (constructing rotation system automatically from a 2D placement) not yet implemented — the caller supplies the rotation system for now.

### Roadmap

**v0.1.2 (free-fermion / matchgate quantum simulation, in progress):**

- `holant_tools.free_fermion.FreeFermionCircuit` — polynomial-time matchgate quantum-circuit simulator via covariance matrices.
- `is_matchgate_unitary(U)` — Valiant 2002 matchgate-gate condition check on 4×4 unitaries.
- Canonical Majorana rotations (XY interaction, Z phase, exchange).
- Worked example: small matchgate circuit demonstrating polynomial-time scaling vs state-vector exponential.

**v0.1.3 (free-fermion follow-on):**

- Automatic conversion: matchgate 2-qubit unitary $U$ → corresponding 4×4 Majorana orthogonal $R$. Lets the user write `circuit.apply_matchgate(U, q)` directly.
- Non-adjacent matchgate gates with Jordan-Wigner string handling. v0.1.2 supports only nearest-neighbor matchgate ops.
- Generalised observables: Pauli-Z products via Wick's theorem (the expectation $\langle Z_{i_1} Z_{i_2} \cdots Z_{i_k} \rangle$ is a Pfaffian of a $k \times k$ submatrix of the covariance matrix).
- Initial states beyond product states (general fermionic Gaussian states).

**v0.1.4 (physics worked examples):**

- 1D transverse-field Ising chain dynamics — classical solution via free-fermion mapping.
- 1D XY model dynamics — exact ground-state and dynamics.
- Free-fermion lattice models with bounded-genus matchgrid extensions (interfaces with `holant_genus_g`).
- Benchmarks vs state-vector simulation: empirical demonstration that 50-, 100-, 500-qubit matchgate circuits run on a laptop while state-vector hits exponential walls.

**v0.2 (broader extensions):**

- Non-symmetric signatures of arity ≥ 5 via general Grassmann–Plücker matchgate identities.
- Multi-chart coverage of $\mathcal{M}$ (the second chart $\beta = \begin{pmatrix} 1 & u \\ w & 1 \end{pmatrix}$).
- Holant$^*$ / Holant$^c$ variants.
- Translation layers from common formats (SAT, CSP, MILP).
- Planar embedding from 2D vertex coordinates (auto-compute rotation system).

## [0.1.0] — 2026-05-24

Initial public release.

### Decision procedures
- **Symmetric Simultaneous Realizability Problem (SRP)** for matchgate signatures of any arity (Cai–Lu 2011 Theorem 4.1, implemented via the parity-pullback construction in a chart of the basis manifold $\mathcal{M} = \mathrm{GL}_2/\!\sim$).
- **Non-symmetric matchgate signatures, arity ≤ 4**, both parity branches, with the full Grassmann–Plücker matchgate identities at arity 4. The odd-parity arity-4 identity derived via the augmented-Pfaffian framework.
- **Theorem 2.5 individual realizability** (Cai–Lu necessary condition).
- **Cai–Lu Form classification** (Forms 1, 2, 3 from the recurrence's characteristic polynomial).

### Holant evaluation
- **Galluccio–Loebl Holant evaluator** for matchgate networks on closed orientable surfaces of genus $g$ (signed Pfaffian sum over $2^{2g}$ spin structures with Arf invariants).
- Symbolic Pfaffian via recursive first-row expansion.

### Hardness recognition
- **Hardness-candidate screening** across the algebraic closure of $\mathbf{Q}$ + small finite fields (default primes 2, 3, 5, 7, 11, 13). Flags families that fall outside the matchgate-realisable locus on every tried field as candidates for #P-hardness, with explicit caveats (necessary not sufficient; single-chart limitation; not a hardness proof).

### CLI
- `holant signature` — individual realizability check.
- `holant check` — necessary-condition SRP check.
- `holant solve` — full SRP, with `--modulus p` for finite-field search.
- `holant hardness` — hardness-candidate screen.

### Verification
- Cai–Lu 2011 §5.1's #_7 Pl-Rtw-Mon-3CNF reproduced from independent first principles (parity-pullback derivation, not via Cai–Lu Lemmas 4.1–4.12). Witness basis $(u, v) = (2, 3)$ over $\mathbf{F}_7$.
- 47 unit tests across signatures, realizability, Form classification, subvariety construction, intersection, Pfaffian, Arf invariants, Holant evaluator, non-symmetric pullback, matchgate identities (both parity branches), hardness recognition.

### Documentation
- `README.md` — landing page with 30-second worked example.
- `docs/holant-tools-theory.md` — companion paper covering the mathematics of the implementation.
- `docs/holant-tools-applications.md` — practical applications across CS, quantum computing, statistical mechanics, combinatorics.
- `examples/` — four worked walkthroughs.

### Known limitations (v0.1)
- Non-symmetric signatures of arity ≥ 5 are not yet supported (parity-only for now, which is over-approximate).
- Single chart of $\mathcal{M}$; the second chart $\beta = \begin{pmatrix} 1 & u \\ w & 1 \end{pmatrix}$ containing the standard basis is not yet implemented.
- Holant$^*$ / Holant$^c$ variants (auxiliary signatures available) not yet supported.
- Translation layers from common formats (SAT, CSP, MILP) to matchgate signatures not yet implemented.
- Automatic Kasteleyn-orientation construction from rotation-system input not yet implemented (the Holant evaluator takes the Kasteleyn-oriented matrices as input).

### Permanently out of scope
- The full Holant dichotomy classification (decades of work by the Cai–Lu–Xia–Guo–Williams community).
- #P-hardness *proofs*. The tool can flag hardness *candidates* (necessary condition) but cannot prove hardness — gadget reductions are creative mathematical work outside an automatable scope.
