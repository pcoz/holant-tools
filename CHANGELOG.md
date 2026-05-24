# Changelog

All notable changes to `holant-tools`.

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
- **Hardness-candidate screening** across the algebraic closure of $\mathbf{Q}$ + small finite fields (default primes 2, 3, 5, 7, 11, 13). Flags families that fall outside the matchgate-realisable locus on every tried field as candidates for $\#\mathsf{P}$-hardness, with explicit caveats (necessary not sufficient; single-chart limitation; not a hardness proof).

### CLI
- `holant signature` — individual realizability check.
- `holant check` — necessary-condition SRP check.
- `holant solve` — full SRP, with `--modulus p` for finite-field search.
- `holant hardness` — hardness-candidate screen.

### Verification
- Cai–Lu 2011 §5.1's $\#_7\mathrm{Pl}\text{-}\mathrm{Rtw}\text{-}\mathrm{Mon}\text{-}3\mathrm{CNF}$ reproduced from independent first principles (parity-pullback derivation, not via Cai–Lu Lemmas 4.1–4.12). Witness basis $(u, v) = (2, 3)$ over $\mathbf{F}_7$.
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
- $\#\mathsf{P}$-hardness *proofs*. The tool can flag hardness *candidates* (necessary condition) but cannot prove hardness — gadget reductions are creative mathematical work outside an automatable scope.
