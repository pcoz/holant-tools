# Original techniques in `holant-tools`

**A structured catalogue of what this library contributed, with each technique explained as Problem → Approach → What's novel.**

---

## Introduction — what this library is about

`holant-tools` is a Python library that turns the **matchgate / Holant framework** of Valiant 2008 [Val08] and Cai–Lu 2011 [CL11] — a theoretical characterisation of a polynomial-time tractable corner of computational counting and optimisation — into a **practical structural-diagnostic layer** that sits above general-purpose constraint solvers (CP-SAT, Gurobi, SLURM) and tells them which encoding of a problem will solve fast.

The library's architectural arc, in five layers, is:

1. **Decision procedures** — decide whether a set of constraints admits a polynomial-time matchgate route via the Simultaneous Realizability Problem (SRP) on the basis manifold **M = GL₂/~**.
2. **Evaluation procedures** — once a basis exists, evaluate the Holant value of the constraint network exactly in polynomial time (counting via signed Pfaffian sums; optimisation via the same routine under the tropical (min, +) semiring).
3. **Coordinate apparatus** — four structural-fingerprint coordinates (matchgate rank, sum-of-Pfaffians, field-extension distance, sub-signature coverage) that quantify deviation from planar-matchgate tractability for arbitrary problem instances, not just ones the SRP solver accepts.
4. **Diagnostic-LAYER above industrial schedulers** — an explicit preflight pass that takes a user's CP-SAT model, identifies rank-explosive constraints, and rewrites them to rank-1 equivalents. Includes an explicit "we can't help here" programmatic signal.
5. **Domain modules** — four operations-research vocabularies (scheduling, network flow, rostering, master-data management) share the same polynomial-time kernel; new domains require only a vocabulary adapter.

This document is the canonical reference for **what was original** in building this stack. Each technique is explained as **Problem → Approach → What's novel** in a consistent template so you can scan, find the relevant section, and stop.

### Quick list of original techniques

For citation and overview. Click an entry to jump to its full Problem/Approach/What's-novel section. 🟢 = novel; 🔵 = runnable form of prior theory.

**Decision procedures — the SRP core ([§1](#1-decision-procedures--the-srp-core))**

- 🔵 [Runnable parity-pullback SRP solver](#11--runnable-parity-pullback-srp-solver-v010) (v0.1.0)
- 🟢 [Multi-chart **M** coverage](#12--multi-chart-m-coverage-v030a1) (v0.3.0a1)
- 🔵 [Hand-coded arity-4 Grassmann–Plücker matchgate identities](#13--hand-coded-grassmannplücker-matchgate-identities-arity--4-v010) (v0.1.0)
- 🟢 [General-arity Plücker matchgate identities enumeration](#14--general-arity-plücker-matchgate-identities-enumeration-v030a0) (v0.3.0a0)
- 🟢 [Augmented-Pfaffian weight-1 identity for arbitrary arity](#15--augmented-pfaffian-weight-1-identity-generalised-to-arbitrary-arity-v030a2) (v0.3.0a2)
- 🔵 [Hardness-candidate screening across multiple fields](#16--hardness-candidate-screening-across-multiple-fields-v010) (v0.1.0)

**Evaluation procedures — counting and optimisation ([§2](#2-evaluation-procedures--counting-and-optimisation))**

- 🔵 [Galluccio–Loebl Holant evaluator for genus-g networks](#21--galluccioloebl-holant-evaluator-for-genus-g-networks-v010) (v0.1.0)
- 🟢 [Polymorphic Pfaffian under semiring choice](#22--polymorphic-pfaffian-under-semiring-choice-v020a1) (v0.2.0a1)
- 🟢 [Three-tier tropical Pfaffian auto-dispatch](#23--three-tier-tropical-pfaffian-auto-dispatch-v020a3a4) (v0.2.0a3–a4)
- 🟢 [Polymorphic multilinear evaluator](#24--polymorphic-multilinear-evaluator-v020a5) (v0.2.0a5)
- 🔵 [Free-fermion / matchgate quantum-circuit simulator](#25--free-fermion--matchgate-quantum-circuit-simulator-v0124) (v0.1.2–4)
- 🔵 [Automatic Kasteleyn-orientation construction](#26--automatic-kasteleyn-orientation-construction-v01x) (v0.1.x)
- 🟢 [Planar tropical Pfaffian API (signpost)](#27--planar-tropical-pfaffian-api-signpost-v030a4) (v0.3.0a4)

**The four-coordinate structural-fingerprint apparatus ([§3](#3-the-four-coordinate-structural-fingerprint-apparatus))**

- 🔵 [Matchgate rank as a structural complexity measure](#31--matchgate-rank-as-a-structural-complexity-measure-v015) (v0.1.5)
- 🟢 [Tropical matchgate rank with concavity criterion](#32--tropical-matchgate-rank-with-concavity-criterion-v020a7) (v0.2.0a7)
- 🟢 [Field-extension distance — original coordinate](#33--field-extension-distance--original-coordinate-v015) (v0.1.5)
- 🟢 [Sub-signature coverage — original coordinate](#34--sub-signature-coverage--original-coordinate-v015) (v0.1.5)
- 🟢 [Instance-level coordinate aggregation (counting + tropical)](#35--instance-level-coordinate-aggregation-counting--tropical-v016-v020a8) (v0.1.6, v0.2.0a8)

**The diagnostic-LAYER above industrial schedulers ([§4](#4-the-diagnostic-layer-above-industrial-schedulers))**

- 🟢 [SchedulingInstance adapter — bridge from OR vocabularies to Holant](#40--schedulinginstance-adapter--bridge-from-or-vocabularies-to-holant-v016) (v0.1.6)
- 🟢 [Time-slot encoding as a rank-collapsing rewrite](#41--time-slot-encoding-as-a-rank-collapsing-rewrite-v019) (v0.1.9)
- 🔵 [SWF parser + empirical Parallel-Workloads-Archive scan](#42--swf-parser--empirical-parallel-workloads-archive-scan-v017) (v0.1.7)
- 🟢 [Precedence + exclusion compilation via NAND signatures](#43--precedence--exclusion-compilation-via-nand-signatures-v0110) (v0.1.10)
- 🟢 [Weighted time-slot compilation](#44--weighted-time-slot-compilation-v020a6) (v0.2.0a6)
- 🟢 [Per-edge feasibility restrictions](#45--per-edge-feasibility-restrictions-v020a9) (v0.2.0a9)
- 🟢 [Encoding-selection diagnostic + CP-SAT extraction](#46--encoding-selection-diagnostic--cp-sat-extraction-v030a5) (v0.3.0a5)
- 🟢 [Pattern-rewriting transformer (abstract blueprint)](#47--pattern-rewriting-transformer-abstract-blueprint-v030a6) (v0.3.0a6)
- 🟢 [`rewrite_cpsat_model` — materialised CP-SAT rewriter](#48-rewrite_cpsat_model--materialised-cp-sat-rewriter-v040a0) (v0.4.0a0)

**Domain modules ([§5](#5-domain-modules--one-kernel-many-vocabularies))**

- 🟢 [Four domain modules over a single matchgate kernel](#51--four-domain-modules-over-a-single-matchgate-kernel-v020a6-a10-a11-a12) (v0.2.0a6, a10, a11, a12)

**Holant variants — extended problem classes ([§6](#6-holant-variants--extended-problem-classes))**

- 🟢 [Holant^c chart-aware infeasibility finding](#61--holantc-chart-aware-infeasibility-finding-v030a3) (v0.3.0a3)

**API design patterns ([§7](#7-api-design-patterns))**

- 🟢 [Semiring-polymorphic API](#71--semiring-polymorphic-api-v020a1a5) (v0.2.0a1–a5)
- 🟢 [The `helped: bool` + `help_reason_code` signal](#72--the-helped-bool--help_reason_code-signal-v040a0) (v0.4.0a0)
- 🟢 [Hardness-recognition vs. hardness-proof separation](#73--hardness-recognition-vs-hardness-proof-separation-v010) (v0.1.0)

---

## How to read this document

Each technique has the same five-field structure:

> **Problem.** What gap or pain point existed before.
> **Approach.** How this library addressed it.
> **What's novel.** The specific library contribution — separated from prior art.
> **Where.** File paths + key function names.
> **Status.** Implementation + scope flags.

Techniques are grouped **by kind** (decision procedures, evaluation, coordinates, diagnostic layer, …), not by release date. Within each group they are listed in dependency order (foundation first, refinements after). A version stamp like `(v0.2.0a3)` indicates when the technique was first shipped.

**Two categories of contribution:**

- **Novel** (marked 🟢) — the technique itself is a claim of originality.
- **Runnable form** (marked 🔵) — the underlying theory is prior art; this library is the first known runnable implementation. The contribution is the implementation, the derivation made explicit, and the runnable verification.

Both matter; they are different kinds of contribution and the doc surfaces which is which.

---

## Table of contents

1. [Decision procedures — the SRP core](#1-decision-procedures--the-srp-core)
2. [Evaluation procedures — counting and optimisation](#2-evaluation-procedures--counting-and-optimisation)
3. [The four-coordinate structural-fingerprint apparatus](#3-the-four-coordinate-structural-fingerprint-apparatus)
4. [The diagnostic-LAYER above industrial schedulers](#4-the-diagnostic-layer-above-industrial-schedulers)
5. [Domain modules — one kernel, many vocabularies](#5-domain-modules--one-kernel-many-vocabularies)
6. [Holant variants — extended problem classes](#6-holant-variants--extended-problem-classes)
7. [API design patterns](#7-api-design-patterns)
8. [What this list does *not* claim](#8-what-this-list-does-not-claim)
9. [References + citation](#9-references--citation)

---

## 1. Decision procedures — the SRP core

The Simultaneous Realizability Problem (SRP) decides whether a set of matchgate signatures admits a common basis on **M = GL₂/~**. A YES answer constructs a polynomial-time holographic algorithm; a NO answer is structural evidence of #P-hardness.

### 1.1 🔵 Runnable parity-pullback SRP solver *(v0.1.0)*

> **Problem.** Cai–Lu 2011 [CL11] proves the existence of a polynomial-time SRP algorithm via Theorem 4.1 and Lemmas 4.1–4.12. The proof is constructive in principle but stood as paper-only from 2011 to 2026 — no published runnable implementation existed.
>
> **Approach.** We derived the SRP procedure independently of the Cai–Lu lemma chain via a direct **parity-pullback construction** in a chart of **M**:
> 1. Pick the chart β = [[1, u], [1, v]].
> 2. For each signature σ, pull back to its tau-image τ(u, v) by polynomial substitution.
> 3. Demand that τ vanish on one of two parity branches (even or odd Hamming weight) — this is the *realizability subvariety* in (u, v)-space.
> 4. Intersect subvarieties across all signatures; a non-empty intersection yields a witness basis.
>
> **What's novel.** To the author's knowledge, **this is the first published runnable implementation** of Cai–Lu's SRP solver. The runnable form required: the parity-pullback derivation in a chart (not Cai–Lu's path); the intersection routine over **Q̄** and finite fields; the modular dispatch loop. Reproduces Cai–Lu §5.1's `#₇ Pl-Rtw-Mon-3CNF` mod-7 result from first principles (witness u=2, v=3).
>
> **Where.** `holant_tools/realizability.py` (`_pullback_tau`, `realizability_subvariety`), `holant_tools/intersection.py`, `holant_tools/srp_solver.py::srp_solve`. Reproduction: [`examples/01-counting-csps/`](../examples/01-counting-csps/).
>
> **Status.** Shipped in v0.1.0; remains the foundation of every subsequent release.

### 1.2 🟢 Multi-chart **M** coverage *(v0.3.0a1)*

> **Problem.** A single chart β = [[1, u], [1, v]] misses bases where the first column is degenerate (e.g., n₀ = 0). For symmetric signatures, the realisability subvarieties usually intersect this chart anyway, so single-chart coverage was "operationally adequate but incomplete." For non-symmetric signatures, the gap was more consequential.
>
> **Approach.** Add a **secondary chart** β = [[u, 1], [v, 1]] with its own pullback formula. The two charts cover all of **M** except a measure-zero edge case. `srp_solve_multi_chart(signatures, modulus=...)` tries primary then secondary and returns the first feasible result. A guard in `intersect_subvarieties` rejects mixed-chart subvarieties to prevent silent incoherence.
>
> **What's novel.** The explicit secondary-chart pullback formulas, the runnable two-chart dispatch wrapper, the mixed-chart-rejection guard. The geometric idea of multi-chart coverage of **M** is routine; the explicit pair + dispatch logic in a runnable SRP solver is not (to the author's knowledge) published elsewhere.
>
> **Where.** `holant_tools/realizability.py` (chart kwarg on `_pullback_tau` and `realizability_subvariety`), `holant_tools/srp_solver.py::srp_solve_multi_chart`, `holant_tools/intersection.py` (mixed-chart guard).
>
> **Status.** Closes the v0.2 known-limitation about chart-1-only coverage.

### 1.3 🔵 Hand-coded Grassmann–Plücker matchgate identities, arity ≤ 4 *(v0.1.0)*

> **Problem.** For non-symmetric signatures of arity ≥ 4, parity is *necessary but not sufficient* for matchgate-realisability — additional Grassmann–Plücker identities must vanish on the tau-image (Valiant 2008 [Val08] Propositions 6.1–6.3). Without these, the SRP solver would over-approximate the realisability locus at arity 4.
>
> **Approach.** Implemented the arity-4 Plücker identity for both parity branches:
> - Even parity: the 4-term identity from the 4×4 Pfaffian relation.
> - Odd parity: the augmented-Pfaffian identity using a virtual (n+1)-th vertex.
>
> Hand-coded as `matchgate_identity_arity_4_even` and `matchgate_identity_arity_4_odd`.
>
> **What's novel.** The runnable form. Valiant's framework is well-established; this is the first runnable check (we are aware of). Both identities were verified against published examples.
>
> **Where.** `holant_tools/non_symmetric.py::matchgate_identity_arity_4_even` and `matchgate_identity_arity_4_odd`.
>
> **Status.** Generalised to arity ≥ 5 in §1.4 (still uses the hand-coded forms for arity 4).

### 1.4 🟢 General-arity Plücker matchgate identities enumeration *(v0.3.0a0)*

> **Problem.** The hand-coded arity-4 identities from §1.3 do not generalise mechanically to arity ≥ 5; for arbitrary n the number of independent identities grows (5 for arity-5 odd, 30 for arity-6 even, in general C(n,4) × 2^{n-5}). No closed-form runnable enumeration existed.
>
> **Approach.** Enumerate all 4-term Plücker identities `τ(S)·τ(S∪{a,b,c,d}) - τ(S∪{a,b})·τ(S∪{c,d}) + τ(S∪{a,c})·τ(S∪{b,d}) - τ(S∪{a,d})·τ(S∪{b,c}) = 0` parameterised by 4-subset {a,b,c,d} and remaining-positions subset S of the right parity. Each identity stays within one parity branch.
>
> **What's novel.** The systematic enumeration in closed form, the runnable implementation, and the verification that at n=4 it reproduces Valiant's hand-coded identities exactly. By Plücker's classical result (quadratic Plücker relations cut out the Grassmannian), this enumeration is **complete** for the standard quadratic relations.
>
> **Where.** `holant_tools/non_symmetric.py::matchgate_identities_arity_n_even` and `matchgate_identities_arity_n_odd`.
>
> **Status.** Strictly tightened in §1.5 with the augmented-Pfaffian identity at arity ≥ 5 odd.

### 1.5 🟢 Augmented-Pfaffian weight-1 identity, generalised to arbitrary arity *(v0.3.0a2)*

> **Problem.** The standard 4-term Plücker enumeration (§1.4) covers the quadratic Plücker relations on the matchgate variety. It does NOT cover identities that arise from the **augmented-Kasteleyn matrix** construction — the technique that derives Valiant's hand-coded arity-4 odd identity. The v0.3.0a0 enumeration over-approximated the realisability locus at arity ≥ 5 odd.
>
> **Approach.** Derived a closed-form n-term identity from the (n+1)×(n+1) augmented Kasteleyn matrix M_ω, exploiting that Pfaffians on odd-cardinality subsets vanish:
>
> ```
>     Σ_{i=0}^{n-1} (-1)^i · τ(eᵢ) · τ(1ⁿ ⊕ eᵢ)  =  0
> ```
>
> where eᵢ is the i-th unit bit string and `1ⁿ ⊕ eᵢ` is its complement within `{0,…,n−1}`.
>
> **What's novel.** The closed-form generalisation. At n=4 the formula reproduces Valiant's hand-coded `matchgate_identity_arity_4_odd` **exactly** (same 4 weight-1-with-complement pairs, same alternating signs). At n=5+ it produces a new n-term identity not in the v0.3.0a0 standard enumeration. To the author's knowledge this specific closed-form is not published; if it is, please open an issue with the citation.
>
> **Where.** `holant_tools/non_symmetric.py::matchgate_identity_augmented_weight_1_arity_n_odd`.
>
> **Status.** Strictly tightens the v0.3.0a0 enumeration; remains a *partial* coverage — higher-order augmented-Pfaffian Plücker relations (weight-3-with-complement at arity 6+) are not yet implemented.

### 1.6 🔵 Hardness-candidate screening across multiple fields *(v0.1.0)*

> **Problem.** A signature set that is #P-hard over **Q̄** may still be tractable mod p for specific p. The Cai–Lu literature treats field choice as a parameter; programmatically searching multiple fields requires repeated SRP solving with different moduli.
>
> **Approach.** Loop `srp_solve` over a list of fields (Q̄, mod p for a configurable list of primes) and report which fields admit a basis. Failure across all fields is structural evidence of #P-hardness.
>
> **What's novel.** The runnable screening loop. The idea is standard; the systematic implementation is the contribution.
>
> **Where.** `holant_tools/hardness.py`. Example: [`examples/02-hardness-screening/`](../examples/02-hardness-screening/).
>
> **Status.** Used by §3.3 (field-extension distance coordinate).

---

## 2. Evaluation procedures — counting and optimisation

Once the SRP says YES (a witness basis exists), the Holant value of the constraint network is evaluated. This section covers the *evaluation* layer.

### 2.1 🔵 Galluccio–Loebl Holant evaluator for genus-g networks *(v0.1.0)*

> **Problem.** Matchgate networks on closed orientable surfaces of genus g require summing 2^{2g} signed Pfaffians corresponding to the 2g-dimensional space of spin structures (Galluccio–Loebl 1999 [GL99]). No published runnable implementation existed before this library.
>
> **Approach.** Implemented `holant_genus_g(matrices, genus)` which takes the 2^{2g} Kasteleyn-oriented matrices and computes the signed Pfaffian sum. The genus-0 case (planar) reduces to a single Pfaffian (FKT theorem). Polynomial-time tractable iff 2^{2g} = poly(n), i.e., genus = O(log n).
>
> **What's novel.** Runnable form. Architectural separation made explicit: the *realisability* layer (SRP on **M**) is genus-agnostic — the basis manifold and per-signature subvarieties are identical for any genus; the *evaluation* layer (Holant computation) gains the 2^{2g} factor.
>
> **Where.** `holant_tools/holant.py::holant_genus_g`, `holant_sum_of_pfaffians`, `holant_planar`, `pfaffian`. Examples: [`examples/03-perfect-matchings/`](../examples/03-perfect-matchings/).

### 2.2 🟢 Polymorphic Pfaffian under semiring choice *(v0.2.0a1)*

> **Problem.** The same Holant network that *counts* admissible configurations under the standard (+, ×) semiring should compute the **cheapest** admissible configuration under the tropical (min, +) semiring. Implementing two parallel Pfaffian routines would duplicate code and risk divergence.
>
> **Approach.** Introduced a `Semiring` abstraction (`Semiring` dataclass with `add`, `mul`, `zero`, `one`, etc.) and made `pfaffian(M, semiring=...)` polymorphic. The default `StandardSemiring` is the v0.1.x Parlett-Reid path (every existing call site unaffected). The `TropicalMinPlusSemiring` path computes the min-weight perfect matching: the signed Pfaffian sum collapses (no additive inverse → no signs) to the unsigned tropical permanent.
>
> **What's novel.** The semiring-polymorphic Pfaffian under a single API. The same call site supports counting and optimisation; downstream tools (`holant_sum_of_pfaffians`, `holant_genus_g`, `holant_planar`) inherit the polymorphism without modification.
>
> **Where.** `holant_tools/semiring.py` (`Semiring`, `StandardSemiring`, `TropicalMinPlusSemiring`), `holant_tools/holant.py::pfaffian`.

### 2.3 🟢 Three-tier tropical Pfaffian auto-dispatch *(v0.2.0a3–a4)*

> **Problem.** Tropical Pfaffian = min-weight perfect matching. For *bipartite* K_{n,n} inputs there is a clean O(n³) Hungarian (Jonker–Volgenant) algorithm with no external dependencies. For *non-bipartite* inputs the standard polynomial-time algorithm is Edmonds blossom (O(n³)), available via NetworkX. Callers should not have to choose.
>
> **Approach.** `pfaffian(M, semiring=TropicalMinPlusSemiring)` auto-detects:
> 1. Bipartite K_{n,n} block structure → Hungarian (Jonker-Volgenant, in-tree).
> 2. Non-bipartite + NetworkX available → Edmonds blossom via NetworkX.
> 3. Non-bipartite, no NetworkX → enumeration fallback (the v0.2.0a1 path).
>
> All transparent to the caller.
>
> **What's novel.** The three-tier dispatch under a single API. The Hungarian variant (Jonker-Volgenant) is the in-tree implementation; the NetworkX edge is an optional installation. The dispatch logic is the contribution.
>
> **Where.** `holant_tools/tropical.py` (Hungarian + dispatch helpers), `holant_tools/holant.py::pfaffian` (the integration point).

### 2.4 🟢 Polymorphic multilinear evaluator *(v0.2.0a5)*

> **Problem.** §2.2 polymorphised the Pfaffian itself, but the multilinear evaluators that build on it (`holant_sum_of_pfaffians` for genus-0/planar via sum, `holant_genus_g` for genus-g networks) were locked to the standard semiring. To get tropical optimisation for bounded-matchgate-rank Holant networks, the evaluators themselves had to become polymorphic.
>
> **Approach.** Added `semiring=` parameter to `holant_sum_of_pfaffians`, `holant_genus_g`, `holant_planar`. Internally each routes the per-Pfaffian computation through §2.2's polymorphic core.
>
> **What's novel.** The lift from "polymorphic kernel" to "polymorphic evaluation layer." With this in place, a Holant network with bounded coordinates under (min, +) is **exact polynomial-time evaluable for both counting and optimisation** through the same API.
>
> **Where.** `holant_tools/holant.py::holant_sum_of_pfaffians`, `holant_genus_g`, `holant_planar`.

### 2.5 🔵 Free-fermion / matchgate quantum-circuit simulator *(v0.1.2–4)*

> **Problem.** Free-fermion / matchgate quantum circuits are classically simulable in polynomial time (Valiant 2002, Terhal–DiVincenzo 2002, Knill 2001), but published Python implementations focused on the gate-level simulation, not the integration with the matchgate-Holant framework.
>
> **Approach.** Implemented a free-fermion simulator (`holant_tools/free_fermion.py`) with Pauli-string observables and a Trotterised transverse-field Ising chain X–X correlator demo at n = 20 qubits.
>
> **What's novel.** Runnable form integrated with the matchgate framework. Cross-references the same matchgate signatures used by the rest of the library.
>
> **Where.** `holant_tools/free_fermion.py`. Example: [`examples/04-matchgate-quantum-circuits/`](../examples/04-matchgate-quantum-circuits/).

### 2.6 🔵 Automatic Kasteleyn-orientation construction *(v0.1.x)*

> **Problem.** The Galluccio–Loebl Holant evaluator (§2.1) takes Kasteleyn-oriented matrices as input. Constructing these from a planar graph + rotation system is a classical but non-trivial step that previously required hand-rolling.
>
> **Approach.** `kasteleyn_orient(rotation_system)` takes the canonical combinatorial representation of a planar embedding (cyclic CCW neighbour order per vertex) and returns the Kasteleyn-oriented signed-adjacency matrix.
>
> **What's novel.** Runnable form. The algorithm is classical; the implementation is the contribution.
>
> **Where.** `holant_tools/kasteleyn.py::kasteleyn_orient`.

### 2.7 🟢 Planar tropical Pfaffian API (signpost) *(v0.3.0a4)*

> **Problem.** Klein 2007 [Kl07] / Borradaile–Klein give O(n^{3/2}) planar matching algorithms. A faithful implementation is multi-month engineering work (planar separators, recursive r-divisions, shortest-path-tree decomposition). Until that lands, downstream code that *would* call a planar-tropical-Pfaffian function has nowhere stable to call.
>
> **Approach.** Ship the **API surface** now — `planar_tropical_pfaffian(weights, rotation_system=None) -> PlanarTropicalPfaffianResult` — with internals that dispatch to the existing Edmonds-via-NetworkX path. The `rotation_system` argument is *recorded* but not algorithmically exploited yet. Result fields `algorithm_used` and `complexity_class` let downstream code detect which dispatch path was taken.
>
> **What's novel.** The **API design** for a future-swap. When Klein-style internals land, downstream callers do not need to change. The result fields expose the dispatch path explicitly, so downstream tooling that wants to wait for the O(n^{3/2}) path can check programmatically.
>
> **Where.** `holant_tools/tropical.py::planar_tropical_pfaffian`, `PlanarTropicalPfaffianResult`.
>
> **Status.** Currently O(n³); planar O(n^{3/2}) is future engineering work.

---

## 3. The four-coordinate structural-fingerprint apparatus

`holant-tools` ships a four-coordinate apparatus that quantifies a signature's deviation from planar-matchgate tractability. Three of the four lift cleanly to the tropical (min, +) semiring; the fourth has no natural tropical analogue.

| Coordinate | Standard (counting) | Tropical (optimisation) |
|---|---|---|
| Matchgate rank | `matchgate_rank` (Hankel-rank based) | `tropical_matchgate_rank` (concave case) |
| Sum-of-Pfaffians | `holant_sum_of_pfaffians` | `holant_sum_of_pfaffians(..., semiring=...)` |
| Field-extension distance | `field_extension_distance` | (no tropical analogue — correctly) |
| Sub-signature coverage | `signature_coverage` | (works as-is — semiring-independent) |

### 3.1 🔵 Matchgate rank as a structural complexity measure *(v0.1.5)*

> **Problem.** Bravyi 2008 [Br08] introduces matchgate rank in the context of fermionic states / quantum-circuit simulability. Adoption as a **structural complexity coordinate** for arbitrary constraint-counting problems is not standard.
>
> **Approach.** Implemented `matchgate_rank(signature)` via Hankel-rank decomposition. The signature decomposes into r "standard" matchgate signatures iff its Hankel matrix has rank r. Rank 1 = polynomial-time matchgate-tractable; rank ≥ 2 = exponentially many standard pieces.
>
> **What's novel.** The use as a **diagnostic coordinate** for general counting problems (not just quantum-circuit simulation). The Hankel-rank implementation is in-tree.
>
> **Where.** `holant_tools/matchgate_rank.py::matchgate_rank`. Example: [`examples/07-structural-fingerprint/`](../examples/07-structural-fingerprint/).

### 3.2 🟢 Tropical matchgate rank with concavity criterion *(v0.2.0a7)*

> **Problem.** Matchgate rank for the standard semiring relies on Hankel-matrix linear algebra. The same idea over the tropical (min, +) semiring requires generalising "linear dependence" to "tropical combination" — and the analogue isn't obvious because (min, +) is a semiring, not a ring.
>
> **Approach.** Defined tropical matchgate rank as the **minimum number of tropical-line components** `L(w) = α + β·w` whose tropical sum (= elementwise min) equals the input sequence. Implemented `tropical_matchgate_rank(values)` returning `TropicalMatchgateRankResult` with rank + the line decomposition (when finite).
>
> **What's novel.** The specific Hankel-rank-analogue for (min, +) and the **concavity criterion**: a finite sequence has finite tropical-Form-1 rank iff it is concave (in the discrete piecewise-linear sense); non-concave sequences have genuinely **infinite tropical rank** (a *correct* mathematical finding, not a failure case).
>
> **Where.** `holant_tools/matchgate_rank.py::tropical_matchgate_rank`.

### 3.3 🟢 Field-extension distance — original coordinate *(v0.1.5)*

> **Problem.** The Cai–Lu literature treats the underlying field as a parameter. Some signature sets are #P-hard over **Q̄** but tractable mod p; some need degree-d algebraic extensions of **Q**; some work over **Q** directly. No published coordinate quantifies this *field-extension cost* of getting a witness basis.
>
> **Approach.** `field_extension_distance(signatures, modulus=None)` returns:
> - **0** if there is a basis in the prime field.
> - **d** if a degree-d algebraic extension of **Q** is needed.
> - `"mod p only"` if no Q̄-basis exists but a witness exists over a finite field.
> - **∞** if no field admits a basis (structural evidence of #P-hardness).
>
> **What's novel.** The coordinate itself. To the author's knowledge no comparable measure exists in the Holant / matchgate literature.
>
> **Where.** `holant_tools/srp_solver.py::field_extension_distance`, `FieldExtensionDistanceResult`.
>
> **Tropical analogue.** None — (min, +) is a semiring, not a field, so there is no field-extension structure. We document this as a correct finding, not a gap.

### 3.4 🟢 Sub-signature coverage — original coordinate *(v0.1.5)*

> **Problem.** A signature might be matchgate-tractable on *most* 0/1-pinned restrictions but not on a few exceptional ones; this kind of "structured exception" pattern is common but had no diagnostic coordinate.
>
> **Approach.** `signature_coverage(sig)` enumerates all 0/1-pinning restrictions of a signature and returns the fraction that are themselves matchgate-realisable. High coverage = "matchgate almost everywhere with structured exceptions" — amenable to decompositional algorithms (Pfaffian for bulk + brute-force for exceptions + combine). Low coverage = "matchgate only sporadically."
>
> **What's novel.** The coordinate itself + the configuration-level extension `configuration_coverage(signatures)` that handles multi-signature constraint sets.
>
> **Where.** `holant_tools/coverage.py::signature_coverage`, `configuration_coverage`.

### 3.5 🟢 Instance-level coordinate aggregation (counting + tropical) *(v0.1.6, v0.2.0a8)*

> **Problem.** The four coordinates (§3.1–§3.4) are computed *per signature*. Real problems are constraint *networks* with many signatures; practitioners want a single-call diagnostic that aggregates the coordinates over the whole network and returns tractability flags.
>
> **Approach.** Two-stage:
> - **v0.1.6**: `instance_coordinates(instance)` takes a `SchedulingInstance` (§4.0), compiles it to a Holant configuration, and returns per-signature matchgate ranks (+ aggregate `max_rank`), field-extension distance of the distinct-signature set, and aggregate sub-signature coverage. This is the *counting* bundle.
> - **v0.2.0a8**: `tropical_instance_coordinates(instance, cost_fn)` adds the cost-matrix dimension: underlying 0/1 admissibility coordinates + cost-matrix sparsity (`+∞` count) + per-row tropical matchgate rank + tractability flags (`admissibility_rank_1`, `all_cost_rows_concave`, `polynomial_time_optimisation`).
>
> **What's novel.** The **bundling** of independent coordinates into a single instance-level diagnostic call + the lift of three of the four to the tropical semiring. The **"what lifts and what doesn't" finding** (field-extension distance has no tropical analogue) is itself a result of building the apparatus.
>
> **Where.** `holant_tools/scheduling.py::instance_coordinates` (v0.1.6), `tropical_instance_coordinates` (v0.2.0a8), `InstanceCoordinates`, `TropicalInstanceCoordinates`.

---

## 4. The diagnostic-LAYER above industrial schedulers

The matchgate framework was historically a *theoretical* tractability characterisation. This release line repositions it as a **practical structural-diagnostic layer** that operates above CP-SAT / Gurobi / SLURM — not as a replacement.

### 4.0 🟢 SchedulingInstance adapter — bridge from OR vocabularies to Holant *(v0.1.6)*

> **Problem.** The matchgate-Holant framework speaks in *signatures* (Boolean functions indexed by bit strings). Real OR practitioners speak in *jobs*, *machines*, *capacities*, *precedence*, *exclusions*. Without an adapter, every user would have to compile their problem into matchgate signatures manually — a barrier that effectively locked the framework to specialists.
>
> **Approach.** Defined a `SchedulingInstance` dataclass capturing the natural HPC-batch-scheduling primitives (jobs with optional processor / walltime / priority / deadline; machines with capacity; precedence pairs; exclusion pairs) and built `compile_to_holant(instance)` that returns a `CompiledInstance` with `signatures: List[(Signature, var_index_list)]` + `variables: List[(job, machine) names]`. The constraint hypergraph is implicit in the variable-index lists. `instance_coordinates(instance)` (§3.5) lifts the four-coordinate apparatus to instance-level statistics.
>
> **What's novel.** The **OR-vocabulary-to-Holant compilation interface**. Without it, the diagnostic-layer (§4.4–§4.8) and the domain modules (§5) could not have been built. The bipartite-assignment-with-capacity compilation is the v0.1.6 base; time-slot refinement (§4.1) and weighted variant (§4.4) build on it.
>
> **Where.** `holant_tools/scheduling.py::SchedulingInstance`, `compile_to_holant`, `CompiledInstance`. Example: [`examples/08-scheduling-adapter/`](../examples/08-scheduling-adapter/).

### 4.1 🟢 Time-slot encoding as a rank-collapsing rewrite *(v0.1.9)*

> **Problem.** A naive bipartite-with-capacity scheduling encoding uses per-machine `AT_MOST_capacity` signatures, which have matchgate rank ≈ ceil(capacity/2)+1 — rank-explosive in the capacity. Solve times blow up. Practitioners knew "time-indexed formulations" work better empirically (classical scheduling literature, e.g., Pinedo), but the matchgate-rank-based explanation was not articulated.
>
> **Approach.** Reformulate each machine into per-(machine, time-slot) units, each with an `EXACT_1` signature. This **collapses rank to 1**. The empirical demonstration on the HPC2N parallel-workload archive showed a **28 orders of magnitude reduction** in evaluation cost. The structural-fingerprint coordinates *predicted* the win.
>
> **What's novel.** The **identification of a classical refinement (time-indexed scheduling) as a rank-collapsing rewrite via the matchgate framework** — the structural-fingerprint coordinates predicted the empirical win. The HPC2N empirical scan and the bipartite-vs-time-slot comparison.
>
> **Where.** `holant_tools/scheduling.py::compile_to_holant_time_slot`. Example: [`examples/09-swf-parser/`](../examples/09-swf-parser/) (real PWA traces).

### 4.2 🔵 SWF parser + empirical Parallel-Workloads-Archive scan *(v0.1.7)*

> **Problem.** The structural-fingerprint coordinates (§3) make claims about real workloads, but without a parser for real workload-archive data the claims remain theoretical. The Standard Workload Format (SWF) of the Parallel Workloads Archive (Feitelson, Tsafrir, Krakov 2014) is the canonical format for real HPC scheduling traces (KTH-SP2, HPC2N, NASA-iPSC, …).
>
> **Approach.** `parse_swf(path)` reads the 18-field SWF schema and returns a list of job records. `instance_from_window(jobs, window_size, ...)` extracts a sliding-window `SchedulingInstance` from the trace. Combined with `instance_coordinates` (§3.5), this yields a structural-fingerprint number for every window of every real PWA trace.
>
> **What's novel.** Runnable form. The SWF format is a published convention; the structural-fingerprint application to PWA data is the empirical contribution. The KTH-SP2 / HPC2N empirical scan (combined with §4.1's time-slot rewrite) yielded the 28-orders-of-magnitude reduction headline finding — empirical validation that the structural-fingerprint apparatus predicts solver-cost differences.
>
> **Where.** `holant_tools/swf.py::parse_swf`, `instance_from_window`. Example: [`examples/09-swf-parser/`](../examples/09-swf-parser/) (KTH-SP2 + HPC2N scans with bipartite-vs-time-slot comparison).

### 4.3 🟢 Precedence + exclusion compilation via NAND signatures *(v0.1.10)*

> **Problem.** §4.1's time-slot encoding handles assignment + capacity. Real scheduling problems also have **precedence constraints** (job A must finish before job B starts) and **same-machine exclusions** (jobs A and B cannot share a machine). These are pair-relations, not per-slot signatures, and don't fit the bipartite-assignment-with-capacity skeleton directly.
>
> **Approach.** Compile each precedence pair (A before B) into a NAND signature on the *slot-order* variables: for each (A_slot, B_slot) pair with B_slot ≤ A_slot, set the NAND to forbid that combination. Similarly for exclusions: for each (A_machine, B_machine) pair with A_machine = B_machine, set the NAND to forbid the combination. The NAND signature is `[0, 0, 0, 1]` (returns 1 only when both inputs are 0 — equivalently, "not both selected"), which is symmetric and matchgate-friendly.
>
> **What's novel.** The **compilation of pair-relations to NAND signatures** within the matchgate framework. Preserves the polynomial-time tractability of the counting path. (The analogous *weighted* / optimisation path is research-grade and explicitly out of scope per the v0.2.0a9 CHANGELOG.)
>
> **Where.** `holant_tools/scheduling.py::compile_to_holant_time_slot` (precedence + exclusion compilation logic).

### 4.4 🟢 Weighted time-slot compilation *(v0.2.0a6)*

> **Problem.** §4.1's time-slot encoding handles counting (admissibility); for *optimisation* with weights, the same encoding had to be lifted to the (min, +) semiring with per-edge weights.
>
> **Approach.** `compile_to_holant_time_slot_weighted(instance, cost_fn)` produces the time-slot Holant network annotated with per-(job, machine, slot) weights from `cost_fn`. Dispatches to Hungarian via §2.3. `min_cost_schedule(instance, cost_fn)` is the end-to-end pipeline returning the polynomial-time exact minimum-cost schedule.
>
> **What's novel.** The weighted lift of v0.1.9's structural refinement. End-to-end `parse_swf → instance_from_window → min_cost_schedule` pipeline runs in ~10 ms on bundled SWF traces.
>
> **Where.** `holant_tools/scheduling.py::compile_to_holant_time_slot_weighted`, `min_cost_schedule`.

### 4.5 🟢 Per-edge feasibility restrictions *(v0.2.0a9)*

> **Problem.** Real scheduling problems have job-specific constraints: allowed machines, time windows, forbidden (job, machine, slot) triples. These do not fit the symmetric-signature framework directly.
>
> **Approach.** `min_cost_schedule` gains optional kwargs `allowed_machines`, `time_windows`, `forbidden_edges`. Each compiles to `math.inf` in the cost matrix; Hungarian handles them natively (an `inf` edge is never selected in an optimal matching).
>
> **What's novel.** The mapping from per-edge restrictions to `+∞` cost edges that the polynomial-time core handles natively. Preserves exactness; preserves polynomial time.
>
> **Where.** `holant_tools/scheduling.py::min_cost_schedule` (kwargs).
>
> **Status.** General precedence DAGs and same-machine-exclusion pairs in weighted form are *not* covered — those are combinatorial-on-pairs, not per-edge. (The counting path in §4.3 handles them via NAND signatures; the analogous optimisation path is research-grade.)

### 4.6 🟢 Encoding-selection diagnostic + CP-SAT extraction *(v0.3.0a5)*

> **Problem.** CP-SAT, Gurobi, and SLURM do not natively see matchgate structure. They cannot tell that `AT_MOST_50` on 200 variables is structurally a rank-≈26 family that compiles to exponential branching, versus a time-slot rewrite that produces rank 1.
>
> **Approach.** Built an abstract diagnostic API: `diagnose_constraints(constraints)` takes a list of `ConstraintSpec` (six kinds: AT_MOST_K, EXACT_K, AT_LEAST_K, EXACT_1, SUM_EQ, ALL_DIFFERENT) and returns per-constraint matchgate-rank + aggregate `monolithic / time_slot / hybrid` recommendation. A companion `diagnose_cpsat_model(model)` wraps `cp_model.CpModel` via optional `ortools` dependency.
>
> **What's novel.** The diagnostic-layer framing itself: the matchgate-rank apparatus as a **preflight pass** that tells the user which encoding to use *before* the underlying solver runs. The CP-SAT extraction covers 7 common call patterns and reports `coverage_ratio` for transparency.
>
> **Where.** `holant_tools/diagnostic.py::diagnose_constraints`, `holant_tools/diagnostic_cpsat.py::diagnose_cpsat_model`, `from_cpsat_model`.

### 4.7 🟢 Pattern-rewriting transformer (abstract blueprint) *(v0.3.0a6)*

> **Problem.** §4.4 tells you WHICH constraints to rewrite. It does NOT tell you HOW. Without the rewriter, users had to manually understand matchgates, time-slot encoding, auxiliary variables, and linking constraints — a barrier most won't cross.
>
> **Approach.** `rewrite_to_time_slot(spec)` returns a **structural blueprint** describing the rewritten constraints, auxiliary variable count, and linking constraint structure. `rewrite_constraints(constraints)` aggregates over a constraint set. For AT_MOST_K(n, k):
> - K per-slot AT_MOST_1.
> - n per-variable AT_MOST_1 over slots.
> - n linking constraints `xᵢ = OR(m_{i,*})`.
> - n·K auxiliary booleans.
>
> All rewritten constraints are **rank-1 by construction**.
>
> **What's novel.** The closed-form blueprint generation across all six constraint kinds, with auxiliary-variable counting and aux-constraint description. EXACT_1 and AT_MOST_K (k=1) are documented no-ops; ALL_DIFFERENT rewrites via per-value EXACT_1.
>
> **Where.** `holant_tools/diagnostic.py::rewrite_to_time_slot`, `rewrite_constraints`, `RewriteBlueprint`, `RewriteSetBlueprint`.

### 4.8 🟢 `rewrite_cpsat_model` — materialised CP-SAT rewriter *(v0.4.0a0)*

> **Problem.** §4.5 ships a structural *blueprint*; users still had to materialise it into a runnable CP-SAT model themselves (creating variables, calling `AddAtMostOne`, wiring up the linking constraints). This is the gap that prevented average programmers from using the diagnostic layer end-to-end.
>
> **Approach.** `rewrite_cpsat_model(model)` takes a `cp_model.CpModel`, returns a new model where rank-explosive constraints are replaced by their time-slot equivalents (using §4.5's blueprint as the structural plan). Materialises:
> - Per-slot `AddAtMostOne` / `AddExactlyOne`.
> - Per-variable `AddAtMostOne` over slots.
> - Linking via `AddMaxEquality(x_i, [m_{i,*}])` — since variables are Boolean, `OR == max`.
> - Original variable indices preserved at `[0, num_original_variables)`; auxiliaries occupy higher indices.
> - Non-rewritten constraints copied at the protobuf level; objective preserved.
>
> **What's novel.** The end-to-end materialisation that completes the diagnostic-layer arc. The user's workflow becomes a single call: `result = rewrite_cpsat_model(model); solver.Solve(result.rewritten_model if result.helped else model)`. Worked example: [`examples/14-cpsat-rewrite/`](../examples/14-cpsat-rewrite/).
>
> **Where.** `holant_tools/diagnostic_cpsat.py::rewrite_cpsat_model`, `CPSATRewriteResult`.
>
> **Companion.** The "we can't help here" signal (§7.2) is wired into the return value.

---

## 5. Domain modules — one kernel, many vocabularies

### 5.1 🟢 Four domain modules over a single matchgate kernel *(v0.2.0a6, a10, a11, a12)*

> **Problem.** Different operations-research domains (scheduling, network flow, rostering, master-data management) have distinct vocabularies but often share the same underlying polynomial-time tractable substrate. Without domain-specific entry points, users would have to compile their problem into matchgate signatures themselves.
>
> **Approach.** Four domain modules expose domain-natural APIs while sharing the same Hungarian/Edmonds matchgate kernel:
> - `scheduling.py` — `SchedulingInstance`, `min_cost_schedule(instance, cost_fn)` (jobs × machines × time slots).
> - `network_flow.py` — `MinCostFlowInstance`, `min_cost_flow`, `max_flow_value` (transportation, supply-demand).
> - `rostering.py` — `Employee`, `Shift`, `RosteringInstance`, `min_cost_roster` (workforce rostering with certifications).
> - `mdm.py` — `Record`, `EntityCandidate`, `MDMInstance`, `min_cost_dedup` (entity resolution with cardinality caps).
>
> Each module compiles to the same time-slot encoding (§4.1) and dispatches to the same Hungarian/Edmonds path (§2.3).
>
> **What's novel.** The **demonstration that domain-distinct OR vocabularies share a single matchgate substrate**. New domain modules (combinatorial auctions, supply-chain routing, sensor allocation, …) can be added with only the vocabulary adapter — same kernel, same tractability guarantees.
>
> **Where.** `holant_tools/scheduling.py`, `network_flow.py`, `rostering.py`, `mdm.py`. Examples 10–13.

---

## 6. Holant variants — extended problem classes

### 6.1 🟢 Holant^c chart-aware infeasibility finding *(v0.3.0a3)*

> **Problem.** Holant^c (the Holant class with free pinning {δ_0, δ_1}) is part of the Cai–Lu–Xia dichotomy. It is #P-hard for almost all signature sets F at the complexity level, but the *basis-geometry view* (the **why**) was not explicitly articulated in the literature.
>
> **Approach.** Built `srp_solve_holant_c` that augments F with the pinning unary signatures via direct chart-aware subvariety computation (bypassing the v0.1 arity-1-trivial path that would silently make {δ_0, δ_1} add no constraints). Computed the per-chart tau values explicitly:
>
> | Pinning unary | Chart 1 (primary) | Chart 2 (secondary) |
> |---|---|---|
> | δ_0 = (1, 0) | τ = (1, 1) — **infeasible** | τ = (u, v) — feasible on v=0 or u=0 |
> | δ_1 = (0, 1) | τ = (u, v) — feasible on v=0 or u=0 | τ = (1, 1) — **infeasible** |
>
> **What's novel.** The chart-pair-explicit finding: the identity basis [[1,0],[0,1]] — which *would* make {δ_0, δ_1} simultaneously realisable — lies in **neither chart 1 nor chart 2** (each chart excludes the row direction needed for identity). This is the runnable counterpart of the abstract dichotomy result: the SRP solver correctly returns INFEASIBLE for any non-empty F under Holant^c, and the per-chart formulas above explain *why*.
>
> **Where.** `holant_tools/srp_solver.py::_holant_c_unary_subvariety`, `srp_solve_holant_c`, `srp_solve_holant_c_multi_chart`.
>
> **Status.** API in place for future extension. Adding a third chart containing the identity basis would give positive Holant^c feasibility for the F that admit it.

---

## 7. API design patterns

These are not mathematical techniques but library-level design decisions that materially affect usability.

### 7.1 🟢 Semiring-polymorphic API *(v0.2.0a1–a5)*

> **Problem.** Counting and optimisation are mathematically the same operation under different semirings, but typical library APIs duplicate them (one routine for counting, one for min-cost). Code drift and divergence are inevitable.
>
> **Approach.** Pass a `Semiring` instance as a kwarg to every relevant function: `pfaffian(M, semiring=...)`, `holant_sum_of_pfaffians(..., semiring=...)`, `holant_genus_g(..., semiring=...)`, `holant_planar(..., semiring=...)`. Default is `StandardSemiring` (so existing code is unaffected). Pass `TropicalMinPlusSemiring` to get optimisation.
>
> **What's novel.** The pervasive semiring-polymorphic dispatch across the evaluation layer. The mathematical insight that counting and optimisation share an evaluator is standard (Pachter–Sturmfels); the consistent Python API is the contribution.

### 7.2 🟢 The `helped: bool` + `help_reason_code` signal *(v0.4.0a0)*

> **Problem.** Many models do not benefit from time-slot rewrites. Without an explicit signal, calling code would either trust the rewriter blindly (sometimes slower than original) or compare constraint counts heuristically (fragile).
>
> **Approach.** `rewrite_cpsat_model` returns a `CPSATRewriteResult` carrying two first-class fields:
> - `helped: bool` — `True` iff at least one rewrite was applied.
> - `help_reason_code: str` — stable enum (`HELP_REASON_REWROTE`, `HELP_REASON_EMPTY_MODEL`, `HELP_REASON_ALL_ALREADY_RANK_1`, `HELP_REASON_NO_RECOGNISED_PATTERNS`, `HELP_REASON_REWRITES_DISABLED`).
>
> Calling code dispatches on the enum without parsing strings:
>
> ```python
> result = rewrite_cpsat_model(model)
> solver.Solve(result.rewritten_model if result.helped else model)
> ```
>
> **What's novel.** Not the **honest-scope-return** *pattern* (that's standard API hygiene), but the **specific articulation for the matchgate-rewriter case**: the reason for "no benefit" is itself useful information (already-rank-1 means the model is in good form; no-recognised-patterns means the user might have intervals or table constraints to consider). The signal is wired into the result dataclass, not into exception types — solving a non-improvable model is a *correct* outcome, not an exceptional condition.
>
> **Where.** `holant_tools/diagnostic_cpsat.py::CPSATRewriteResult` + the `HELP_REASON_*` constants.

### 7.3 🟢 Hardness-recognition vs. hardness-proof separation *(v0.1.0)*

> **Problem.** "#P-hardness recognition" and "#P-hardness proof" are different problems. Recognition is a by-product of failed SRP solving; proof requires human mathematical work (gadget construction). Libraries that conflate them mislead users.
>
> **Approach.** `holant-tools` ships hardness *recognition* via §1.6 (failed SRP across all candidate fields = structural evidence of #P-hardness) and is **explicit that it does not ship hardness proofs**. The CHANGELOG and docs flag the distinction.
>
> **What's novel.** The explicit separation in the API surface and the docs. Recognition is automated; proof remains human work.

---

## 8. What this list does *not* claim

We do **not** claim originality for:

- The matchgate framework itself; the SRP problem; the Holant problem; the Cai–Lu basis manifold **M**; the Grassmann–Plücker matchgate identities (the *abstract* identities, before being made runnable); the Galluccio–Loebl genus-g evaluator (the *theorem*, before being made runnable); the FKT theorem; the Kasteleyn orientation (the *theory*); the Pfaffian-based perfect-matching count; the Hungarian algorithm; Edmonds blossom; the tropical semiring; Bravyi's matchgate rank (the *concept*, before being lifted to a structural-fingerprint coordinate); time-indexed formulations in scheduling (the *empirical practice* in classical OR).
- The **#P-hardness dichotomy** for Holant — that is decades of work by Cai, Lu, Xia, Guo, Williams, and many collaborators across many papers.
- The Klein 2007 planar-matching algorithm or any O(n^{3/2}) planar-Pfaffian variant.

We **do not yet know** whether the closed-form n-term augmented-Pfaffian identity in §1.5 is published elsewhere. We have searched and not found it; please open an issue with a citation if you have one.

---

## 9. References + citation

### Cited literature

- **[CL11]** Cai, J.-Y. and Lu, P. (2011). *Holographic algorithms: from art to science.* J. Comput. Syst. Sci. 77(1), 41–61.
- **[Val08]** Valiant, L. G. (2008). *Holographic algorithms.* SIAM J. Comput. 37(5), 1565–1594.
- **[Br08]** Bravyi, S. (2008). *Lagrangian representation for fermionic linear optics.* Quantum Inf. Comput. 5(3).
- **[MS15]** Maclagan, D. and Sturmfels, B. (2015). *Introduction to tropical geometry.* AMS Graduate Studies in Mathematics, vol. 161.
- **[GL99]** Galluccio, A. and Loebl, M. (1999). *On the theory of Pfaffian orientations.* Electron. J. Combin. 6.
- **[Kl07]** Klein, P. N. (2007). *Multiple-source shortest paths in planar graphs.* SODA.

A fuller reference list lives in [`holant-tools-theory.md`](holant-tools-theory.md).

### How to cite this library

```bibtex
@software{holant_tools,
  author  = {Chalk, Edward},
  title   = {holant-tools: decision procedures for matchgate-Holant tractability},
  year    = {2026},
  url     = {https://github.com/pcoz/holant-tools},
  version = {0.4.0a0},
}
```

When citing a specific technique in this document, please cite the section number alongside — e.g., *"(holant-tools §4.6, v0.4.0a0)"*.

### See also

- [`README.md`](../README.md) — project landing page.
- [`programmers-guide.md`](programmers-guide.md) — working-programmer's tour (when to call what).
- [`holant-tools-theory.md`](holant-tools-theory.md) — the mathematics.
- [`holant-tools-applications.md`](holant-tools-applications.md) — domain-by-domain application catalogue.
- [`../CHANGELOG.md`](../CHANGELOG.md) — release notes per version.
