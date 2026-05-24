# Changelog

All notable changes to `holant-tools`.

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
- `holant-tools-theory.md` — companion paper covering the mathematics of the implementation.
- `holant-tools-applications.md` — practical applications across CS, quantum computing, statistical mechanics, combinatorics.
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
