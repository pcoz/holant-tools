# Matchgate-Holant tractability: the SRP decision procedure

**`holant-tools` v0.3.0 — companion paper to the implementation.**

*Author: Edward Chalk (sapientronic.ai). Released under the holant-tools license; see `LICENSE`.*

> **This document covers the SRP procedure in detail.** For a catalogue of all original mathematical insights and techniques in this library (definitions, theorems, derivations), see [`insights-and-techniques.md`](insights-and-techniques.md). For a working-programmer's API tour, see [`programmers-guide.md`](programmers-guide.md). For domain applications, see [`holant-tools-applications.md`](holant-tools-applications.md).

## Abstract

We describe the polynomial-time decision procedure implemented in `holant-tools` for the Simultaneous Realizability Problem (SRP) of Cai–Lu 2011 [CL11], extended to non-symmetric matchgate signatures of arity ≤ 4 via the Grassmann–Plücker matchgate identities (Valiant 2008 [Val08] Propositions 6.1–6.3). The procedure decides, given a finite collection of matchgate signatures, whether a common basis $\beta$ exists in the basis manifold $\mathcal{M} = \mathrm{GL}_2/\!\sim$ on which all signatures are simultaneously realizable. Where such a basis exists, a polynomial-time holographic algorithm for the associated $\mathrm{Holant}$ problem follows constructively via Valiant's Holant Theorem and the Fisher–Kasteleyn–Temperley reduction. The implementation reproduces Cai–Lu's #_7 Pl-Rtw-Mon-3CNF mod-7 result from independent first principles via a *parity-pullback* construction in a chart of $\mathcal{M}$, and ships a Galluccio–Loebl genus-$g$ Holant evaluator for matchgate networks on closed orientable surfaces.

## 1. Setup

A **matchgate signature** of arity $n$ is a function $\sigma: \{0, 1\}^n \to \mathbf{F}$ on bit-strings, with entries denoted $\sigma_{\mathbf{b}}$ for $\mathbf{b} \in \{0, 1\}^n$. A *symmetric* signature has $\sigma_{\mathbf{b}} = \sigma_{\mathbf{b}'}$ whenever $|\mathbf{b}| = |\mathbf{b}'|$ (i.e., depends only on Hamming weight); a symmetric arity-$n$ signature is denoted $[x_0, x_1, \ldots, x_n]$ with $x_k$ the value at weight $k$.

A **basis** is an element of $\mathrm{GL}_2(\mathbf{F})$, presented as a $2 \times 2$ invertible matrix $\beta = \begin{pmatrix} n_0 & p_0 \\ n_1 & p_1 \end{pmatrix}$. Cai–Lu's **basis manifold** is the quotient

$$\mathcal{M} = \mathrm{GL}_2(\mathbf{F}) / \!\sim$$

where $\beta \sim \beta'$ if $\beta'$ is obtained from $\beta$ by independent row-scaling (rescale row 1 by any non-zero $\lambda_1$, row 2 by any non-zero $\lambda_2$) or by exchanging the two rows. The quotient is 2-dimensional. For $\mathbf{F} = \mathbf{R}$ it is topologically a Möbius strip.

A symmetric signature $\sigma$ is **realizable on basis $\beta$** if there exists a standard-basis matchgate $\tau$ such that the basis transformation $\beta^{\otimes n}$ (acting on the symmetric tensor power) sends $\tau$ to $\sigma$. A non-symmetric signature is realizable on $\beta$ under the analogous full tensor power. The **Simultaneous Realizability Problem (SRP)** asks: given a finite collection $\{\sigma_i\}$ of matchgate signatures, does there exist a common basis $\beta \in \mathcal{M}$ on which every $\sigma_i$ is realizable?

Cai–Lu's main result (Theorem 4.1) is that SRP for *symmetric* matchgate signatures is polynomial-time decidable. The decision procedure proceeds by realizing the realizability locus of each signature as an algebraic subvariety of $\mathcal{M}$ and intersecting all subvarieties. Each subvariety is a finite point set, a line, or a quadratic curve on the 2-dimensional manifold $\mathcal{M}$; intersection of finitely many such is polynomial-time decidable via standard symbolic algebra.

`holant-tools` implements this decision procedure for symmetric signatures via a particular construction (the *parity-pullback*), and extends to non-symmetric signatures of arity ≤ 4 via the full Grassmann–Plücker matchgate identities.

## 2. The chart on $\mathcal{M}$

We work in a single open chart. By row-scaling, we may assume $n_0 = n_1 = 1$ (this is possible on the dense open subset where both first-column entries are non-zero); then the equivalence class of $\beta$ is determined by $(u, v) = (p_0, p_1)$, with the invertibility constraint $\det(\beta) = v - u \ne 0$. The row-swap symmetry identifies $(u, v) \sim (v, u)$. So the chart of $\mathcal{M}$ used throughout `holant-tools` is

$$\beta(u, v) = \begin{pmatrix} 1 & u \\ 1 & v \end{pmatrix}, \quad u \ne v.$$

The complement (bases where $n_0 = 0$ or $n_1 = 0$) is a measure-zero subset of $\mathcal{M}$. For symmetric signatures, the realizability subvarieties generically intersect this chart, so single-chart coverage is operationally adequate. For non-symmetric signatures, the chart-coverage gap is more consequential. **v0.3.0a1 ships multi-chart support** (`srp_solve_multi_chart`): the secondary chart $\beta = [[u, 1], [v, 1]]$ covers the complement of the primary chart, and the solver tries both in sequence.

## 3. The Theorem 2.5 realizability criterion

Cai–Lu Theorem 2.5: *A symmetric signature $[x_0, x_1, \ldots, x_n]$ is realizable on some basis $\beta \in \mathcal{M}$ if and only if there exist constants $(a, b, c)$, not all zero, such that*

$$a \cdot x_k + b \cdot x_{k+1} + c \cdot x_{k+2} = 0 \quad \text{for all } k = 0, 1, \ldots, n - 2.$$

Equivalently, the Hankel matrix

$$H(\sigma) = \begin{pmatrix} x_0 & x_1 & x_2 \\ x_1 & x_2 & x_3 \\ \vdots & \vdots & \vdots \\ x_{n-2} & x_{n-1} & x_n \end{pmatrix}$$

has a non-trivial right null space. The characteristic polynomial of the recurrence, $\chi(r) = c r^2 + b r + a$, determines the **Cai–Lu Form** of the signature:

- **Form 1** — two distinct non-zero roots $r_1, r_2$. The signature is a sum of two pure tensor powers: $x_k = c_1 r_1^k + c_2 r_2^k$. The realizability subvariety in $\mathcal{M}$ is a *quadratic curve*.
- **Form 2** — repeated non-zero root $r$. The signature is a "differentiated" tensor power: $x_k = (c_1 + c_2 k) r^k$. The realizability subvariety is a *line*.
- **Form 3** — at least one root zero or the recurrence is degenerate. Includes the cases $\sigma$ pure tensor power with a structural zero. The realizability subvariety is a *line*.

The Form classification is implemented in `holant_tools.realizability.classify_form`. Form-specific handling of degenerate cases — arity 2 (Hankel matrix has rank ≤ 1), pure geometric sequences of any arity (Hankel rank 1), doubly-degenerate recurrences ($a = c = 0$) — is necessary for the implementation to be correct on the full range of symmetric signatures encountered in practice; the details are in the source.

## 4. The parity-pullback construction

For each symmetric signature $\sigma$, we construct the realizability subvariety $B(\sigma) \subset \mathcal{M}$ explicitly as the zero locus of polynomial equations in $(u, v)$. The construction is the **parity-pullback**.

**Setup.** Identify the symmetric arity-$n$ signature $\sigma$ with the homogeneous polynomial

$$P_\sigma(s, t) = \sum_{k=0}^{n} \binom{n}{k} \sigma_k s^{n-k} t^k.$$

The basis transformation $\beta(u, v)$ acts on this polynomial via substitution in the dual variables:

$$P_\tau(s, t) = P_\sigma(s + t, \ u s + v t).$$

Here $\tau$ is the *standard-basis pullback* of $\sigma$ — what the signature looks like in the standard basis after the basis change $\beta$. Reading off the coefficients of $P_\tau$ as a polynomial in $s, t$ gives the entries $\tau_k$ as polynomial functions of $(u, v)$.

**The parity criterion.** A standard-basis matchgate signature is supported on bit-strings of *either* even Hamming weight *or* odd Hamming weight, not both. This is the parity constraint of Valiant Prop 6.1 / 6.2 (for arity 2 and 3, parity is the complete realizability criterion; for higher arity, parity is necessary but not sufficient — see §6).

For a symmetric arity-$n$ signature $\sigma$, the realizability subvariety in the chart of $\mathcal{M}$ is therefore the union of *two parity branches*:

- **Even-parity branch:** $\tau_k(u, v) = 0$ for all odd $k$.
- **Odd-parity branch:** $\tau_k(u, v) = 0$ for all even $k$.

Each branch is the simultaneous-zero locus of $\lceil(n+1)/2\rceil$ polynomial equations in $(u, v)$. The full subvariety $B(\sigma)$ is the union.

**Why this works for symmetric signatures.** The matchgate identities of Cai–Lu Theorem 2.2 (Grassmann–Plücker relations on the Pfaffians of the underlying Kasteleyn matrix) impose *additional* algebraic constraints on $\tau$ beyond parity. For *symmetric* signatures, however, these identities collapse: a symmetric signature satisfies Theorem 2.5's 2nd-order linear recurrence, which is preserved under the symmetric-tensor-power basis transformation; so the pullback $\tau$ also satisfies a 2nd-order recurrence, which is exactly the matchgate-identity condition for symmetric matchgates. Parity becomes the *only* additional constraint.

This is the operational insight that makes the parity-pullback construction work without explicitly checking the full Grassmann–Plücker identities for symmetric signatures of any arity. The implementation is short and the symbolic algebra in $(u, v)$ stays manageable.

## 5. SRP intersection

Given a list of $N$ signatures $\{\sigma_i\}$, the full SRP solver:

1. Computes the realizability subvariety $B(\sigma_i)$ of each, as an even-branch equation list and an odd-branch equation list.
2. Enumerates the $2^N$ combinations of parity-branch choices across signatures.
3. For each combination, collects all equations and solves the resulting polynomial system in $(u, v)$.
4. If any combination has a non-trivial solution $(u, v)$ with $u \ne v$, SRP is **feasible** and the witness basis is returned.
5. If no combination has a solution, SRP is **infeasible** in the searched field.

The solver supports two field settings: the algebraic closure of $\mathbf{Q}$ (using `sympy.solve` on the polynomial system) and a specific finite field $\mathbf{F}_p$ (brute-force enumeration over $\mathbf{F}_p^2$, viable for small $p$).

For finitely many parity branches per signature, the intersection of finitely many subvarieties on a 2-dimensional manifold is polynomial-time decidable — this is the operational content of Cai–Lu Theorem 4.1. The $2^N$ branch enumeration is exponential in $N$ but with small constants; for $N \le 10$ or so the SRP solver is fast in practice. (Cai–Lu show the search can be done in polynomial time in the joint size; the branch enumeration here is a simplification appropriate to the implementation's scope.)

## 6. Non-symmetric signatures: Grassmann–Plücker matchgate identities

The parity-pullback construction generalizes to non-symmetric signatures: each wire is transformed independently under the same basis $\beta$, and parity remains an obstacle in the pullback $\tau$. For arity ≤ 3, parity is the complete characterization (Valiant Props 6.1 and 6.2): every parity-respecting standard-basis signature of arity ≤ 3 is matchgate-realizable.

For arity ≥ 4, parity is **necessary but not sufficient**. Additional constraints come from the *matchgate identities* — Grassmann–Plücker relations on Pfaffians of the underlying skew-symmetric Kasteleyn matrix (Cai–Lu Theorem 2.2). The simplest non-trivial case is arity 4, where the matchgate identities reduce to one polynomial relation per parity branch:

**Even-parity arity-4 matchgate identity:**
$$\tau_{0000} \tau_{1111} - \tau_{1100} \tau_{0011} + \tau_{1010} \tau_{0101} - \tau_{1001} \tau_{0110} = 0.$$

This is the 4×4 Pfaffian identity $\mathrm{Pf}(M) = \mathrm{Pf}_{12} \mathrm{Pf}_{34} - \mathrm{Pf}_{13} \mathrm{Pf}_{24} + \mathrm{Pf}_{14} \mathrm{Pf}_{23}$ for a generic 4×4 skew matrix, translated to the bit-string indexing of matchgate signatures (with τ_{S} interpreted as the Pfaffian on the index subset S).

**Odd-parity arity-4 matchgate identity:**
$$\tau_{1000} \tau_{0111} - \tau_{0100} \tau_{1011} + \tau_{0010} \tau_{1101} - \tau_{0001} \tau_{1110} = 0.$$

The odd-parity case requires the *augmented-Pfaffian* framework: the Pfaffian-of-submatrix interpretation does not directly apply to odd-cardinality subsets of $\{1, 2, 3, 4\}$ (Pfaffians of odd-dimensional skew matrices vanish). We adjoin a virtual fifth index $\omega$ and reinterpret each odd-weight $\tau_{\mathbf{b}}$ as a Pfaffian on a 2- or 4-element subset of $\{1, 2, 3, 4, \omega\}$ that includes $\omega$ (and therefore has even cardinality). Grassmann–Plücker on the augmented 5×5 skew matrix produces the identity above; the $\omega$-related entries cancel pairwise in the final polynomial relation, so the augmentation is a *proof technique* and not a runtime structure. The identity is verified directly by symbolic computation: feed a generic 5×5 skew matrix into the formula and the polynomial vanishes identically.

**A subtle feature.** The odd-parity arity-4 identity is *vacuous on symmetric signatures*. For a symmetric input, the pullback has all four weight-1 entries equal (to some $\tau_1$) and all four weight-3 entries equal (to some $\tau_3$); substituting into the identity:

$$\tau_1 \tau_3 - \tau_1 \tau_3 + \tau_1 \tau_3 - \tau_1 \tau_3 = 0,$$

identically. So the odd-parity matchgate identity imposes no constraint on symmetric inputs; this is why the symmetric-only solver of §§3–5 never needed it. The identity *bites* exactly on genuinely asymmetric arity-4 odd-parity signatures, which is the new content v0.1 of `holant-tools` adds beyond Cai–Lu's symmetric-only setting.

For arity ≥ 5, multiple independent matchgate identities arise; their enumeration via Grassmann–Plücker on the augmented framework **ships in v0.3.0a0 + v0.3.0a2**: `matchgate_identities_arity_n_even/_odd` produces the standard Plücker enumeration, and `matchgate_identity_augmented_weight_1_arity_n_odd` adds the most-important augmented-Pfaffian identity (a strict tightening over standard Plücker alone, which still over-approximates the true realisability locus at arity ≥ 5 odd). Higher-order augmented-Pfaffian relations remain research-grade.

## 7. Worked example: Cai–Lu §5.1 reproduced

The canonical published example is #_7 Pl-Rtw-Mon-3CNF — counting modulo 7 the satisfying assignments to planar, read-twice, monotone 3-CNF formulae. Cai–Lu show this is polynomial-time, via a holographic reduction with two signatures: the recognizer $\mathrm{EQ}_2 = [1, 0, 1]$ for the variable side and the generator $\mathrm{OR}_3 = [0, 1, 1, 1]$ for the clause side. The modulus 7 is essential — the same problem is #P-complete over $\mathbf{Q}$ — and the modulus must divide $2^3 - 1 = 7$.

In `holant-tools`:

```bash
$ holant solve examples/01-counting-csps/cai_lu_5_1_mod7_3cnf.json --modulus 7
SRP: FEASIBLE
  Witness basis: u = 2, v = 3
  Branch combination: [even, even]
```

The mod-7 specificity falls out of the implementation. The pullback of $\mathrm{EQ}_2$ in the chart gives even-parity equation $uv + 1 = 0$. The pullback of $\mathrm{OR}_3$ gives a system that, combined with $uv + 1$, requires $(1 + v)^3 = 1$ on the even branch — a condition that says $1 + v$ is a primitive cube root of unity. Such a root exists in $\mathbf{F}_p$ iff $p \mid 2^3 - 1 = 7$. The intersection over $\mathbf{F}_7$ yields exactly the witness $(u, v) = (2, 3)$ (and its row-swap partner $(3, 2)$).

This verification was implemented independently of Cai–Lu's case-analysis Lemmas 4.1–4.12: the parity-pullback derivation does not pass through their proof. The agreement is therefore non-trivial cross-validation of both the Cai–Lu algorithm and the parity-pullback construction.

## 8. Galluccio–Loebl Holant evaluator: bounded-genus matchgate networks

The Fisher–Kasteleyn–Temperley theorem reduces perfect-matching counts on planar graphs to a Pfaffian. For graphs embedded in closed orientable surfaces of genus $g$, Galluccio–Loebl [GL99], Tesler [Tes00], and Norine [Nor08] established that the perfect-matching count is a signed sum over $2^{2g}$ spin structures:

$$\mathrm{PerfMatch}(G) = \frac{1}{2^g} \sum_{\theta \in \mathrm{Spin}(\Sigma_g)} \mathrm{Arf}(\theta) \cdot \mathrm{Pf}(M_\theta).$$

Here $\mathrm{Spin}(\Sigma_g) \cong H^1(\Sigma_g; \mathbf{Z}/2) \cong (\mathbf{Z}/2)^{2g}$ is the set of spin structures; $M_\theta$ is the Kasteleyn-oriented antisymmetric matrix indexed by $\theta$; $\mathrm{Arf}(\theta) \in \{+1, -1\}$ is the Arf invariant.

`holant_tools.holant.holant_genus_g` implements this signed-Pfaffian sum. For genus 1, the convention used is the standard quadratic-form Arf:

| $\theta$ | $\mathrm{Arf}(\theta)$ | Sign |
|---|---|---|
| $(0, 0)$ | 0 | +1 |
| $(0, 1)$ | 0 | +1 |
| $(1, 0)$ | 0 | +1 |
| $(1, 1)$ | 1 | −1 |

Three even and one odd, with the odd carrying the negative sign. The formula reduces to a single Pfaffian for genus 0 (planar matchgate FKT) and to the four-term signed sum above for genus 1 (the torus).

The evaluator takes Kasteleyn-oriented matrices as input; automatic construction of these matrices from a graph + surface-embedding specification is a v0.4 feature (a v0.2 placeholder ship is no longer planned). The architectural separation is clean: the **realisability** layer (SRP on $\mathcal{M}$) is genus-agnostic — the basis manifold and per-signature subvarieties are the same for any genus — while the **evaluation** layer (Holant computation) gains the factor $2^{2g}$ at genus $g$. Polynomial-time tractability of the evaluation layer requires $2^{2g} = \mathrm{poly}(n)$, i.e., $g = O(\log n)$.

## 9. Hardness-candidate recognition

A natural by-product of the SRP solver is hardness-candidate recognition. If a signature family is *not* matchgate-realisable on any chart and any reasonable field choice, the polynomial-time matchgate / holographic-algorithm route is unavailable for it — a necessary (not sufficient) condition for the family to be #P-hard in the Cai–Lu–Xia dichotomy framework.

`holant_tools.hardness.hardness_candidate` screens a signature family by running `srp_solve` over $\overline{\mathbf{Q}}$ and a list of small finite fields (default: 2, 3, 5, 7, 11, 13). The verdict:

- **Matchgate-realisable** — at least one tried field admits a witness basis. The polynomial-time matchgate route is available.
- **Hardness candidate** — no tried field admits a witness. The matchgate route is unavailable; further investigation is warranted to determine whether the family is actually #P-hard, or whether other tractability mechanisms (bounded treewidth, planarity, ad-hoc reductions) apply.
- **Short-circuit** — at least one signature individually fails Cai–Lu Theorem 2.5; the family is trivially unrealizable for an uninteresting reason.

Three caveats are documented prominently in the source and CLI output:

1. **Necessary but not sufficient** for hardness. Other tractability mechanisms outside the matchgate world (Markov–Shi bounded-treewidth, planar reductions, structural decompositions) may still apply to a "hardness candidate" by this screening.
2. **Single chart of $\mathcal{M}$** — a realising basis could exist outside the tried chart. False positives are possible.
3. **Screening, not proof** — actual hardness proofs require gadget reductions (Cai–Xia and successors); the creative mathematical content of those proofs is not automatable.

The most appropriate use is as a first-pass screen: *"worth investigating further as hardness-side"* vs *"almost certainly polynomial-time via the matchgate route."*

## 10. Tropical (min, +) Holant: semiring choice for optimisation

The v0.1.x Holant evaluator is implicitly parameterised over the *standard semiring* — the field of characteristic zero, with addition = arithmetic + and multiplication = arithmetic ×. Under this semiring, Holant evaluation answers **counting** / **weighted-counting** / **partition-function** questions over the admissible set.

A different semiring choice produces a different question over the *same* admissible set. The tropical (min, +) semiring is the cleanest example:

$$
a \oplus_T b := \min(a, b), \qquad a \otimes_T b := a + b, \qquad 0_T = +\infty, \qquad 1_T = 0.
$$

Distributivity holds: $a \otimes_T (b \oplus_T c) = a + \min(b, c) = \min(a+b, a+c) = (a \otimes_T b) \oplus_T (a \otimes_T c)$.

Under (min, +), tropical-multiplication *accumulates cost* along a configuration and tropical-addition *picks the cheapest branch*. Holant evaluation over (min, +) therefore computes **argmin over the admissible set — optimisation**.

**Algebraic consequence for the Pfaffian.** The Pfaffian's signed-sum-over-perfect-matchings definition

$$
\mathrm{Pf}(M) = \sum_{\pi \in \mathrm{PM}} \mathrm{sgn}(\pi) \prod_{(i,j) \in \pi} M_{ij}
$$

requires additive inverse. The tropical semiring has none (you cannot un-take a minimum), so signs collapse. The "tropical Pfaffian" is the unsigned tropical sum

$$
\mathrm{TropPf}(M) = \min_{\pi \in \mathrm{PM}} \sum_{(i,j) \in \pi} M_{ij}
$$

— exactly the **minimum-weight perfect matching**. For bipartite graphs, this is the value computed by the Hungarian algorithm (Kuhn 1955, Munkres 1957); the Hungarian algorithm is the polynomial-time tropical Pfaffian.

**Bounded-coordinate cost factorisation transfers.** The composite cost bound from §10 of `holant-tools-applications.md`,
$$T \leq \left(\prod_v r_v\right) \cdot 4^g \cdot O(p^d) \cdot 2^{(1-c) V} \cdot \mathrm{poly}(n),$$
is a structural bound on the *number of Pfaffian evaluations* required by the sum-of-Pfaffians construction. The bound is semiring-agnostic: replace standard-Pfaffian with tropical-Pfaffian, the same factorisation holds for the tropical version, and exact-polynomial-time *optimisation* follows from bounded coordinates under the tropical refinement.

**v0.2 ships** (alphas v0.2.0a1–a12, consolidated as the v0.2 line):

- `holant_tools.semiring.Semiring`, `StandardSemiring`, `TropicalMinPlusSemiring`.
- `pfaffian(M, semiring=...)` — polymorphic dispatch with full polynomial-time tropical path: Hungarian (Jonker–Volgenant) for bipartite, Edmonds' blossom (via NetworkX) for non-bipartite, enumeration fallback. O(n³) for the polynomial cases.
- Polymorphic `holant_sum_of_pfaffians`, `holant_genus_g`, `holant_planar` — multilinear evaluator polymorphic over semiring.
- `tropical_matchgate_rank` — finite-valued concave-piecewise-linear case (the natural tropical-Form-1 representable family).
- `compile_to_holant_time_slot_weighted`, `min_cost_schedule`, `tropical_instance_coordinates` — end-to-end weighted-signature scheduling pipeline with per-edge restrictions.
- Domain modules: `network_flow`, `rostering`, `mdm`.
- Worked examples: `examples/10-tropical-optimisation/`, `examples/11-network-flow/`, `examples/12-rostering/`, `examples/13-mdm/`.

The (δ) kernel arc is structurally complete: every planar matchgate Holant network gets polynomial-time tropical evaluation, and the four-coordinate apparatus is polymorphic across counting (standard semiring) and optimisation (tropical semiring).

## 11. Scope and roadmap

**v0.1 ships:**

- Symmetric matchgate signatures, any arity (Cai–Lu Theorem 2.5 + 4.1).
- Non-symmetric signatures, arity ≤ 4, both parity branches, with full Grassmann–Plücker matchgate identities at arity 4.
- Galluccio–Loebl Holant evaluator for genus-$g$ matchgate networks.
- Hardness-candidate screening.

**v0.2 ships** (alphas v0.2.0a1–a12, see CHANGELOG):

- Tropical Holant kernel + polymorphic four-coordinate apparatus.
- Polynomial-time tropical Pfaffian (Hungarian for bipartite, Edmonds for non-bipartite via optional NetworkX).
- Polymorphic `sum_of_pfaffians`, `genus_g`, and `matchgate_rank` (concave-piecewise-linear case).
- End-to-end domain modules: scheduling, network flow, rostering, MDM.

**v0.3 ships** (alphas v0.3.0a0–a6, consolidated as the v0.3 line):

- Non-symmetric arity ≥ 5 via the general Grassmann–Plücker framework (`matchgate_identities_arity_n_even`/`_odd`) plus the augmented-Pfaffian weight-1 identity at arity ≥ 5 odd parity (the most-important identity from the augmented-Kasteleyn framework; higher-order augmented relations remain research-grade).
- Multi-chart $\mathcal{M}$ coverage. Primary chart $\beta = [[1, u], [1, v]]$ + secondary chart $\beta = [[u, 1], [v, 1]]$ together cover all of $\mathcal{M}$ except a measure-zero edge case (`srp_solve_multi_chart`).
- Holant$^c$ variant API (`srp_solve_holant_c`). In the current 2-chart system Holant$^c$ is provably infeasible for any $\mathcal{F}$ — a correct Cai-Lu-Xia dichotomy finding at the matchgate-realisability level. Holant$^*$ remains deferred (requires identity-basis matchgate realisability, a different framework).
- Planar tropical Pfaffian API (`planar_tropical_pfaffian`). Signpost only: currently dispatches to Edmonds at $O(n^3)$; the Klein 2007 / Borradaile-Klein $O(n^{3/2})$ planar algorithm is future engineering work. The API is stable so downstream code can adopt it today.
- Encoding-selection diagnostic layer + optional CP-SAT integration (`holant_tools.diagnostic` and `holant_tools.diagnostic_cpsat`). Per-constraint matchgate-rank + monolithic/time-slot/hybrid encoding recommendation. CP-SAT extraction for seven common call patterns.
- Pattern-rewriting transformer (`rewrite_to_time_slot`, `rewrite_constraints`). Structural blueprint for time-slot rewrites of AT_MOST_K / EXACT_K / AT_LEAST_K / SUM_EQ / ALL_DIFFERENT; all rewritten constraints rank-1 by construction.

**v0.4 line ships (v0.4.0a0–a17):**

- `rewrite_cpsat_model` (v0.4.0a0): materialises the v0.3.0a6 rewrite blueprint into a runnable CP-SAT model with an explicit `helped: bool` signal.
- `verify_cpsat_rewrite_equivalence` (v0.4.0a1): sample-based solution-equivalence verifier on the original variables, with auxiliaries marginalised. Flagged a real `AT_LEAST_K` rewriter bug on its first run.
- `AT_LEAST_K` rewriter fix (v0.4.0a2): one-way `m_{i,j} -> x_i` implication replacing the bi-directional v0.4.0a0 linking that was inadvertently enforcing `sum == K`.
- Full genus-g Kasteleyn / Galluccio–Loebl pipeline (v0.4.0a3): new `holant_tools.genus` module + `kasteleyn_orient_genus_g` extension. Verified end-to-end against brute-force PM counts on the 4×4 torus and Petersen on Σ_2.
- Basis-aware matchgate rank (v0.4.0a4): parity-split rank-≤-2 theorem migrated from private research repo. `basis_aware_matchgate_rank` (single signature) and `configuration_basis_aware_matchgate_rank` (configuration level), both with corruption-detection verifiers. Closes the §3.5 doc loop.
- Dart-chain intersection (v0.4.0a5): `dart_chain_intersection` — passage-arc cyclic-interleaving formula that fixes the degree-3-vertex blindspot in the v0.4.0a3 walks formula. Stress-tested on 200 random rotation systems: 200/200 non-degenerate intersection matrices (vs 33/200 for the walks formula). `symplectic_basis` (g≥2) now uses it internally; the genus-g Kasteleyn pipeline is correct by construction on arbitrary rotation systems.
- `ALL_DIFFERENT` CP-SAT model-level rewrite (v0.4.0a6): closes the last open item in the v0.4.0a0 rewriter. `rewrite_cpsat_model` now materialises the per-(variable, value) channelling rewrite for `AddAllDifferent` constraints; verifier confirms feasible-set + objective preservation. Affine expressions deferred.
- Third chart of 𝓜 — the identity-basis chart (v0.4.0a7): closes the §5.1 doc loop. The 2-chart cover misses *exactly* the single identity-basis equivalence class (not a 1-dim stratum). Adding `chart="identity"` to the SRP machinery flips Holant^c{EQ_2} (and any identity-realisable F) from "infeasible in primary + secondary" to "feasible at identity."
- Vacuousness correction for v0.3.0a2 weight-1 augmented identity at odd arity (v0.4.0a8): the same-parity-pair constraint (both weight-1 and weight-(n−1) need to be odd, requiring n even) means the v0.3.0a2 identity is *vacuous* on the strict odd-parity branch at n = 5, 7, 9, ... Subvariety builder now only adds it at even arities (where it is meaningful). Docs at §1.5 updated.
- ALL_DIFFERENT with single-variable affine expressions (v0.4.0a9): extends v0.4.0a6's plain-variable rewriter to `AddAllDifferent([c_i * x_i + b_i for i in range(n)])`. Channelling generalises to `sum_v v * m_{i,v} == c_i * x_i + b_i`. Multi-variable expressions (e.g., `x + y`) still pass through.
- Augmented Plücker redundancy sharpening (v0.4.0a10): a Jacobian-rank check confirms that the v0.3.0a2 weight-1 augmented identity is *linearly dependent on the standard 4-term Plücker enumeration* at arity 6 (and by the same reasoning at all arities n ≥ 6 even). The augmented identity is essential only at arity 4 (where the standard Plücker enumeration is empty). Documentation-only release; no code changes. See `docs/insights-and-techniques.md` §1.5.
- Explicit Cai–Lu Form 1/2/3 decomposition for symmetric matchgate signatures (v0.4.0a11): closes the v0.1.5 deferred gap. `matchgate_form_decomposition(sigma)` returns the closed-form expansion σ_k = Σ_j P_j(k) ξ_j^k as a `FormDecomposition` with per-root forms classified Form_1 / Form_2 / Form_3. Handles single-root, multi-root distinct, repeated-root (polynomial-in-k), and zero-root cases; reports `Form_3_degenerate` for Kronecker-delta-like signatures (root at infinity, out of the sum-of-finite-exponentials scope). 12 new tests, 292 total.
- Non-symmetric matchgate rank via Hankel-tensor flattenings (v0.4.0a12): `nonsymmetric_matchgate_rank(sigma)` lifts the matchgate-rank coordinate from symmetric signatures (the Hankel-matrix-based exact case) to arbitrary Boolean functions / non-symmetric signatures. For each bipartition A | [n]\\A, computes rank of the flattening matrix M_A; the max bounds the matchgate rank from below via Bravyi 2008's $\max_A \text{rank}(M_A) \leq 2^r$. Returns a `NonSymmetricMatchgateRankResult` with per-flattening ranks and `rank_lower_bound = \lceil \log_2(\max\_\text{flattening\_rank}) \rceil`. Accepts both `Signature` (auto-converted) and `NonSymmetricSignature` inputs. 9 new tests, 301 total. Exact non-symmetric rank (via search for the optimal fermionic Gaussian state representation) is deferred to research-grade work.
- Klein fast planar Pfaffian — Session 1 foundation (v0.4.0a13): new module `planar_pfaffian.py` shipping the foundational primitives for the eventual O(n^(3/2)) nested-dissection sparse Pfaffian. `pfaffian_via_schur_complement(M, A, B, S)` implements the 3-way Schur decomposition $\mathrm{Pf}(M) = \mathrm{Pf}(M_A) \cdot \mathrm{Pf}(M_B) \cdot \mathrm{Pf}(M_S + X_{AS}^T M_A^{-1} X_{AS} + X_{BS}^T M_B^{-1} X_{BS})$. `planar_separator_bfs_layers` finds a Lipton–Tarjan-style separator via BFS-level balancing ($|S| \leq O(\sqrt{N})$ on planar graphs). `fast_planar_pfaffian_top_level` combines them in a single-level top decomposition. **Correctness baseline only**: matches Parlett-Reid on planar 4-cycle (Pf=2), 4×4 grid (Pf=36), 6×6 grid (Pf=6,728). Sub-Pfaffians still O((N/2)³); the asymptotic O(N^(3/2)) comes from recursion in Session 2. 7 new tests, 308 total.
- Klein fast planar Pfaffian — Session 2 recursive structure (v0.4.0a14): `fast_planar_pfaffian_recursive(K, vertices, edges, base_threshold)` recurses on the A and B sub-graphs at each level, falling back to Parlett-Reid below the base-case threshold. Correctness verified on 4×4 (36), 6×6 (6,728), 8×8 (12,988,816) grids. **Still O(n³)** because the inner linear solve uses sympy's dense `Matrix.inv()`. Session 3 will swap to scipy.sparse with nested-dissection ordering for the true O(n^(3/2)) asymptotic. 4 new tests, 312 total.
- Klein fast planar Pfaffian — Session 3 scipy.sparse fast path (v0.4.0a15): `fast_planar_pfaffian_sparse(K, vertices, edges)` swaps sympy's dense `Matrix.inv()` for `scipy.sparse.linalg.splu` (SuperLU + COLAMD ordering) inside the Schur recursion. **20-32× speedup** over Parlett-Reid on grids up to the float64 precision wall. Concrete: 10×10 grid (PMs = 258,584,046,368) in 0.02s vs 0.35s for Parlett-Reid; 24×24 grid (intractable for Parlett-Reid) in 0.5s with float64-precision order-of-magnitude output. **Exact integer output up to ~12×12** (dimer count ≤ 10^15 fits in 2^53). Worked example: `examples/18-fast-planar-pfaffian/`. 6 new tests, 318 total. Session 4 will add modular-arithmetic + CRT for exact arithmetic at arbitrary precision.
- Klein fast planar Pfaffian — Session 4 exact-integer via modular + CRT (v0.4.0a16): `exact_planar_pfaffian(K)` computes the exact integer Pfaffian using modular Parlett-Reid (int64 native) over several primes near 2^30, plus Chinese Remainder Theorem reconstruction. **8-13× faster than sympy Parlett-Reid** where both are tractable, and **extends exact arithmetic to grids that sympy cannot handle in reasonable time**: 16×16 grid (PMs ~ 2.4×10^30) in 0.19s. Lifts the float64 precision wall — exact integer for any grid size, with no upper limit on dimer count magnitude. Currently O(n^3) per prime (same asymptotic as Parlett-Reid; dramatically faster constant via int64 arithmetic). A future modular-Klein extension (recursion + mod-p sparse LU) would give O(n^(3/2)) per prime, useful for n > 500. 8 new tests, 326 total.
- Klein arc integration into top-level evaluators (v0.4.0a17): `holant_planar(M, fast=True)` and `holant_genus_g(matrices, g, fast=True)` now auto-route to `exact_planar_pfaffian` for integer Kasteleyn matrices of size ≥ 16 (backward-compatible: small or symbolic matrices fall through to the existing sympy `pfaffian()` path). End users get 7-15× transparent speedup on existing code with no API changes. The Klein arc is now end-to-end: build a planar/bounded-genus graph, call `holant_planar` or `holant_genus_g`, get an exact integer answer 8-15× faster than v0.4.0a12. 5 new integration tests, 331 total.

**v0.5+ roadmap (selected):**

- Gurobi / MiniZinc / Z3 / DIMACS translation layers — each opens the diagnostic layer to a different audience.
- Higher-order augmented-Pfaffian Plücker relations for arity ≥ 5 odd (research-grade; v0.4.0a8/a10 showed the natural weight-1-with-complement family is not the right form; degree-3+ Pfaffian Plücker (Stembridge 1990) is the real research direction).
- Klein 2007 fast planar Pfaffian for COUNTING perfect matchings — **shipped** through v0.4.0a13–a15 (single-level Schur → recursive Schur → scipy.sparse with float64). v0.4.0a15 gives 20-32× speedup over Parlett-Reid on grids up to the float64 precision wall (~12×12). Multi-session research engineering down to 3 focused sessions of incremental implementation thanks to the genus-g Kasteleyn pipeline being already shipped. **Next: Session 4 (queued)** — modular arithmetic + Chinese Remainder Theorem for exact-integer arithmetic at machine speed.
- **Klein Session 4: modular arithmetic + Chinese Remainder Theorem** (queued, 1-2 focused sessions) — the natural exact-arithmetic extension of v0.4.0a15. For Kasteleyn matrices with integer entries, run Klein modulo several small primes $p_1, p_2, \ldots$ using native int64 arithmetic (each $p_i < 2^{30}$ so products fit safely). Then CRT-reconstruct the exact integer Pfaffian modulo $\prod p_i$, with $k = O(\log(\max|\mathrm{Pf}|) / \log p)$ primes needed. For a 24×24 grid with PMs $\approx 10^{70}$, $k \approx 8$ primes — total cost $\approx 8\times$ a single float64 pass = ~4s, still highly tractable. This is the standard computer-algebra-system approach (used in Magma, Macsyma, sympy internally) and **lifts the precision wall entirely** without sacrificing machine-speed asymptotic. The hand-rolled exact sparse-skew-LDLT alternative is more code (4-6 sessions) and largely superseded by CRT.
- Borradaile–Klein 2010 fast planar MIN-WEIGHT matching, $O(n \log^3 n)$ — *not* accelerated by our matchgate framework. Borradaile–Klein is fundamentally a planar shortest-path algorithm (reduces min-weight matching to min-cost flow on the planar dual), not a Pfaffian computation. The v0.3.0a4 `planar_tropical_pfaffian` signpost would need implementing planar shortest path from scratch — still **multi-month engineering**, mostly unchanged by our recent insights. This is the case where the matchgate route and the fast-matching route are genuinely independent algorithmic traditions.
- Pre-filter via the structural diagnostic — already shipped as the 4-coordinate (matchgate rank, genus, field-extension distance, sub-signature coverage) plus today's v0.4.0a12 non-symmetric matchgate rank lower bound. Users who care about Klein/Borradaile-Klein speedups can use the diagnostic to determine *which* algorithm to invoke before committing to the implementation work above.
- ALL_DIFFERENT with multi-variable expressions inside (e.g., `AddAllDifferent([x + y, z])`) — v0.4.0a9 handles single-variable affine; multi-variable currently passes through unchanged.

**Explicitly out of scope, permanently:**

- The full Holant dichotomy classification. Decades of work by Cai, Lu, Xia, Guo, Williams, and collaborators across many papers; orders of magnitude beyond a single-tool extension.
- #P-hardness *proofs*. Gadget-construction creativity, not solver-extension. Hardness *recognition* (screening) is a by-product of the SRP work; hardness *proofs* require human mathematical work.

## References

[CL11] J.-Y. Cai, P. Lu. *Holographic Algorithms: From Art to Science.* Journal of Computer and System Sciences **77** (1) (2011) 41–61.

[Val08] L. G. Valiant. *Holographic Algorithms.* SIAM Journal on Computing **37** (5) (2008) 1565–1594.

[GL99] A. Galluccio, M. Loebl. *On the theory of Pfaffian orientations. I. Perfect matchings and permanents.* Journal of Algebraic Combinatorics **9** (1999) 241–268.

[Tes00] G. Tesler. *Matchings in graphs on non-orientable surfaces.* Journal of Combinatorial Theory, Series B **78** (2000) 198–231.

[Nor08] S. Norine. *Matching structure and Pfaffian orientations of graphs.* PhD thesis, Georgia Institute of Technology, 2005.

[Val79] L. G. Valiant. *The complexity of computing the permanent.* Theoretical Computer Science **8** (1979) 189–201.

[CR07] D. Cimasoni, N. Reshetikhin. *Dimers on surface graphs and spin structures. I.* Communications in Mathematical Physics **275** (2007) 187–208.

[Kas63] P. W. Kasteleyn. *Dimer statistics and phase transitions.* Journal of Mathematical Physics **4** (1963) 287–293.

[FKT61] M. E. Fisher, P. W. Kasteleyn, H. N. V. Temperley. *Statistical mechanics of dimers on a planar lattice.* (Fisher 1961 + Kasteleyn 1961 + Temperley–Fisher 1961 — three independent contemporaneous derivations.)
