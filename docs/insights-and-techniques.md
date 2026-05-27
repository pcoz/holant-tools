# Mathematical insights and techniques in `holant-tools`

**A structured catalogue of the mathematical contributions of this library, written for mathematicians.**

This document records, for each mathematical insight or technique original to `holant-tools` (or first published in runnable form here), enough content that a mathematician can evaluate the contribution without reading the code. Each entry follows a consistent **Setting → Approach → What's novel → References** template.

**Insights vs techniques.** Some entries are *insights* — structural observations or theorems that re-frame a known object (e.g., §3.5: every symmetric signature has basis-aware matchgate rank ≤ 2 via a 3-line argument). Others are *techniques* — concrete algorithms, derivations, or coordinate definitions (e.g., §1.1: the parity-pullback SRP construction; §3.3: field-extension distance). Both kinds are catalogued together because the framework's contribution is unified — every technique is grounded in some insight, and every insight is operationalised by some technique.

---

## Introduction — what this library is about (mathematically)

`holant-tools` implements polynomial-time decision and evaluation procedures for the **matchgate / Holant framework** of Valiant 2008 [Val08] and Cai–Lu 2011 [CL11]. The framework picks out a tractable corner of computational counting and optimisation problems via a structural object — the **basis manifold M = GL₂(F)/∼** under right-equivalence by the diagonal stabiliser — and asks, for a given collection of "signatures" (Boolean-indexed multilinear forms), whether they admit a *simultaneous* matchgate realisation on some basis $\beta \in \mathcal{M}$.

A YES answer constructs a polynomial-time holographic algorithm via Valiant's Holant Theorem composed with the Fisher–Kasteleyn–Temperley reduction (the planar case) or Galluccio–Loebl 1999 (the genus-g case). A NO answer over all candidate fields is structural evidence of #P-hardness.

The library's mathematical contributions, by area:

- **Decision procedures** (§1): the polynomial-time Simultaneous Realizability Problem (SRP) solver and its supporting Grassmann–Plücker identity enumeration, including a closed-form generalisation of Valiant's hand-coded arity-4 augmented-Pfaffian identity to arbitrary arity.
- **Evaluation procedures** (§2): the Galluccio–Loebl signed Pfaffian sum over the 2^{2g}-dimensional spin-structure space, made polymorphic over arbitrary semirings (in particular the tropical (min, +) semiring), with the explicit signed-to-unsigned collapse argument.
- **Structural-fingerprint coordinates** (§3): four coordinates on the affine space of signatures that quantify deviation from planar-matchgate tractability, two of which (field-extension distance and sub-signature coverage) appear to be original to this library. A tropical lift of three of the four, with a concavity criterion for finite tropical matchgate rank.
- **Encoding-level results** (§4): the matchgate-rank analysis of the classical time-slot encoding, identifying it as a rank-collapsing rewrite, and the NAND-signature compilation of precedence and same-machine-exclusion constraints.
- **Holant variants** (§5): a constructive infeasibility finding for Holant^c in the current 2-chart system, surfaced by the runnable SRP solver and explained by the chart-pair pullback formulas for the pinning unaries.

### Quick list

🟢 = novel mathematical contribution. 🔵 = first known runnable derivation of prior theory.

**§1 Decision procedures**
- 🔵 [Parity-pullback construction for SRP](#11--parity-pullback-construction-for-srp) (the runnable form of Cai–Lu Theorem 4.1)
- 🟢 [Two-chart cover of **M**](#12--two-chart-cover-of-mathcalm)
- 🔵 [Hand-coded arity-4 Grassmann–Plücker matchgate identities](#13--hand-coded-arity-4-grassmannplücker-matchgate-identities)
- 🟢 [General-arity Plücker matchgate identities enumeration](#14--general-arity-plücker-matchgate-identities-enumeration)
- 🟢 [Augmented-Pfaffian weight-1 identity, arbitrary arity](#15--augmented-pfaffian-weight-1-identity-for-arbitrary-arity)
- 🔵 [Hardness-candidate screening across fields](#16--hardness-candidate-screening-across-fields)

**§2 Evaluation procedures**
- 🔵 [Galluccio–Loebl Pfaffian sum over spin structures](#21--galluccioloebl-pfaffian-sum-over-spin-structures)
- 🟢 [Polymorphic Pfaffian: signed-to-unsigned collapse under semiring choice](#22--polymorphic-pfaffian-signed-to-unsigned-collapse-under-semiring-choice)
- 🔵 [Free-fermion ↔ matchgate covariance correspondence](#23--free-fermion--matchgate-covariance-correspondence)
- 🔵 [Kasteleyn orientation construction theorem](#24--kasteleyn-orientation-construction-theorem)
- 🟢 [Linear-system Poincaré-dual cocycle for spin-structure Kasteleyn](#25--linear-system-poincaré-dual-cocycle-for-spin-structure-kasteleyn)
- 🟢 [Bilinearity-vs-direction obstruction for edge-set cycle XOR](#26--bilinearity-vs-direction-obstruction-for-edge-set-cycle-xor)
- 🟢 [Direction-aware intersection on walks (resolves §2.6 obstruction)](#27--direction-aware-intersection-on-walks)
- 🟢 [Spin-structure base alignment via shift-discovery](#28--spin-structure-base-alignment-via-shift-discovery)
- 🔵 [Generalised matched filter via the planar Pfaffian (structured-pattern detection)](#29--generalised-matched-filter-via-the-planar-pfaffian-structured-pattern-detection)

**§3 Structural-fingerprint coordinates**
- 🔵 [Matchgate rank via Hankel decomposition](#31--matchgate-rank-via-hankel-decomposition)
- 🟢 [Tropical matchgate rank + concavity criterion](#32--tropical-matchgate-rank--concavity-criterion)
- 🟢 [Field-extension distance](#33--field-extension-distance)
- 🟢 [Sub-signature coverage](#34--sub-signature-coverage)
- 🟢 [Basis-aware matchgate rank ≤ 2 for symmetric signatures (parity-split decomposition)](#35--basis-aware-matchgate-rank--2-for-symmetric-signatures-parity-split-decomposition)

**§4 Encoding-level results**
- 🟢 [Time-slot encoding as a rank-collapsing rewrite](#41--time-slot-encoding-as-a-rank-collapsing-rewrite)
- 🟢 [NAND-signature compilation of precedence and exclusion](#42--nand-signature-compilation-of-precedence-and-exclusion)

**§5 Holant variants**
- 🟢 [Holant^c chart-aware infeasibility finding](#51--holantc-chart-aware-infeasibility-finding)

---

## Notation and setup

We fix once and for all the matchgate / Holant conventions used throughout.

- **Signature.** A *matchgate signature* of arity $n$ over a field $F$ is a function $\sigma: \{0, 1\}^n \to F$, regarded as a multilinear form. A *symmetric* signature depends only on the Hamming weight $|\mathbf{b}|$; we denote it $[x_0, x_1, \ldots, x_n]$ with $x_k = \sigma(\mathbf{b})$ whenever $|\mathbf{b}| = k$.

- **Basis.** A *basis* is $\beta \in \mathrm{GL}_2(F)$, written
$$\beta = \begin{pmatrix} n_0 & p_0 \\ n_1 & p_1 \end{pmatrix}$$
with columns $\mathbf{n} = (n_0, n_1)^T$ and $\mathbf{p} = (p_0, p_1)^T$.

- **Basis manifold.** $\mathcal{M} = \mathrm{GL}_2(F)/{\sim}$ where $\beta \sim \beta'$ iff $\beta' = \beta D$ for some diagonal $D$. Equivalently, $\mathcal{M}$ is the set of *ordered pairs of distinct lines* in $F^2$.

- **Realisability under a basis.** Cai–Lu's Theorem 2.5 (necessary) and Theorem 4.1 (sufficient) characterise when a signature $\sigma$ is *realisable* under basis $\beta$ — i.e., when there exists a matchgate (a planar weighted graph with $n$ external edges and Kasteleyn orientation) whose signature equals $\sigma$ after the change-of-basis $\sigma \mapsto \tau$ defined by $\sigma_\mathbf{b} = \sum_\mathbf{a} \prod_i \beta[\mathbf{b}_i, \mathbf{a}_i]\, \tau_\mathbf{a}$.

- **Holant.** Given a constraint network $(G, \pi)$ where $\pi$ assigns a signature to each vertex of $G$, the Holant value is
$$\mathrm{Holant}(G, \pi) = \sum_{\sigma: E(G) \to \{0,1\}} \prod_{v \in V(G)} \pi(v)(\sigma|_v).$$
When all signatures admit a common matchgate realisation on a basis $\beta \in \mathcal{M}$, the Holant equals a single planar Pfaffian (in the planar case) or the Galluccio–Loebl signed sum of $2^{2g}$ Pfaffians (in the genus-$g$ case).

- **Simultaneous Realizability Problem (SRP).** Given a finite collection $\mathcal{F} = \{\sigma_1, \ldots, \sigma_k\}$, decide whether there exists $\beta \in \mathcal{M}$ realising every $\sigma_i$. Cai–Lu 2011 prove this is polynomial-time decidable.

---

## §1. Decision procedures

### 1.1 🔵 Parity-pullback construction for SRP

> **Setting.** Cai–Lu 2011 Theorem 4.1 asserts polynomial-time decidability of the SRP. The original proof proceeds via Lemmas 4.1–4.12, a chain that is constructive in principle but does not yield a single closed-form derivation amenable to direct implementation. No published runnable implementation existed from 2011 to 2026.
>
> **Approach.** We use the **parity-pullback construction** in a chart of $\mathcal{M}$. Fix the chart
> $$\beta(u, v) = \begin{pmatrix} 1 & u \\ 1 & v \end{pmatrix}, \quad u \neq v.$$
> A symmetric arity-$n$ signature $\sigma = [x_0, \ldots, x_n]$ has multilinear-form representative
> $$P_\sigma(s, t) = \sum_{k=0}^n \binom{n}{k} x_k\, s^{n-k} t^k.$$
> Under the basis change $\beta(u, v)$, the pullback $\tau$ corresponds to the substitution $s \mapsto s_2 + t_2$, $t \mapsto u \cdot s_2 + v \cdot t_2$ — yielding a new polynomial in $(s_2, t_2)$ whose coefficients (after dividing by the binomial coefficients) give $\tau$ as a polynomial in $(u, v)$.
>
> *Worked example: arity 2.* For $\sigma = (x_0, x_1, x_2)$ the generating polynomial is $P_\sigma(s, t) = x_0 s^2 + 2 x_1 s t + x_2 t^2$. Substituting $s = s_2 + t_2$ and $t = u s_2 + v t_2$ and expanding gives
> $$P_\tau(s_2, t_2) = (x_0 + 2 u x_1 + u^2 x_2)\,s_2^2 + 2(x_0 + (u + v) x_1 + uv\, x_2)\,s_2 t_2 + (x_0 + 2 v x_1 + v^2 x_2)\,t_2^2.$$
> Dividing the $s_2^{2-k} t_2^k$ coefficient by $\binom{2}{k}$ yields the three pullback values $\tau_0(u, v) = x_0 + 2 u x_1 + u^2 x_2$, $\tau_1(u, v) = x_0 + (u + v) x_1 + uv\, x_2$, $\tau_2(u, v) = x_0 + 2 v x_1 + v^2 x_2$. For general arity $n$ the formula is the analogous multinomial expansion, encoded in `_pullback_tau`.
>
> A signature is matchgate-realisable on $\beta(u,v)$ iff $\tau$ lies in the standard matchgate variety, which for symmetric arity-$n$ decomposes into two branches: $\tau_k = 0$ for all odd $k$ (the **even branch**) or $\tau_k = 0$ for all even $k$ (the **odd branch**). The SRP feasibility question thus reduces to:
> $$\exists (u, v) \in F^2 \text{ with } u \neq v \text{ such that } \forall \sigma_i \in \mathcal{F}, \ \tau^{(i)}(u, v) \text{ has all odd (or all even) coefficients vanishing}.$$
> This is a polynomial-system feasibility problem in 2 variables, polynomial-time decidable via Gröbner-basis intersection.
>
> **What's novel.** The runnable form. The parity-pullback derivation in a chart of $\mathcal{M}$ is a clean alternative to Cai–Lu's Lemmas 4.1–4.12 chain; the implementation independently arrives at the SRP-feasibility witness $(u=2, v=3)$ for Cai–Lu §5.1's $\#_7\ \mathrm{Pl}\text{-}\mathrm{Rtw}\text{-}\mathrm{Mon}\text{-}3\mathrm{CNF}$ mod-7 problem, verifying the polynomial-time tractability claim from first principles.
>
> **References.** Cai–Lu 2011 §2 (Theorem 2.5), §4 (Theorem 4.1, Lemmas 4.1–4.12), §5.1 (worked example). Theory write-up: [`docs/holant-tools-theory.md`](holant-tools-theory.md) §§3–7.

### 1.2 🟢 Two-chart cover of $\mathcal{M}$

> **Setting.** The chart $\beta(u, v)$ from §1.1 omits bases where the *first* column has either coordinate zero (i.e., $n_0 = 0$ or $n_1 = 0$). Equivalently, it omits the closed subvariety $\{n_0 n_1 = 0\}$ of $\mathcal{M}$. For symmetric signatures, the realisability subvarieties of practical interest generically intersect the chart anyway, so single-chart coverage is *operationally adequate but not complete*. For non-symmetric signatures, the gap is more consequential.
>
> **Approach.** Introduce the **secondary chart**
> $$\beta_2(u, v) = \begin{pmatrix} u & 1 \\ v & 1 \end{pmatrix}, \quad u \neq v.$$
> The two charts cover all of $\mathcal{M}$ except a measure-zero edge case (the GL₂-equivalence classes where simultaneously both columns of *every* representative have a zero coordinate; this is the set $\{n_0 = 0, p_0 = 0\}$ in homogeneous coordinates, which is the empty subvariety modulo equivalence).
>
> The pullback formula on $\beta_2$ is derived by the analogous substitution $s \mapsto u \cdot s_2 + v \cdot t_2$, $t \mapsto s_2 + t_2$. For arity 1 with $\sigma = (\sigma_0, \sigma_1)$ this gives $\tau_0 = u\sigma_0 + \sigma_1$, $\tau_1 = v\sigma_0 + \sigma_1$; for higher arities the substitution proceeds analogously through $P_\sigma$.
>
> The SRP solver `srp_solve_multi_chart(\mathcal{F})` tries primary then secondary and returns the first feasible result. A guard in `intersect_subvarieties` rejects mixed-chart subvarieties to prevent silent incoherence (different charts use different $(u,v)$ coordinates).
>
> **What's novel.** The explicit two-chart cover with derived pullback formulas, the dispatch logic, and the mixed-chart rejection. The geometric idea of multi-chart coverage of $\mathcal{M}$ is routine — $\mathcal{M}$ is two-dimensional and any chart misses a curve — but the *explicit chart pair + dispatch* in a runnable SRP solver is not, to our knowledge, in the published literature.
>
> **Honest scope.** The 2-chart cover does *not* include the **identity basis** $\beta = \mathrm{Id}$. The identity basis is the limit point $(u, v) \to (0, \infty)$ of either chart (degenerate); adding a third chart that contains $\mathrm{Id}$ would change the Holant^c story (§5.1). This is documented as future work.

### 1.3 🔵 Hand-coded arity-4 Grassmann–Plücker matchgate identities

> **Setting.** For *non-symmetric* signatures of arity $n \geq 4$ the parity-pullback condition of §1.1 is **necessary but not sufficient** for matchgate-realisability. Recall what parity gives: a symmetric arity-$n$ signature has $n+1$ values $\tau_0, \ldots, \tau_n$, and the matchgate variety on a given basis is cut out by **either** $\tau_k = 0$ for odd $k$ (even branch) **or** $\tau_k = 0$ for even $k$ (odd branch). For non-symmetric signatures the analogue picks out parity in the *Hamming weight* of the bit-string indices $\mathbf{b} \in \{0,1\}^n$, and the realisability locus is *contained in* but **strictly smaller than** the parity-zero locus. The extra conditions are **Grassmann–Plücker identities** on the $\tau$-image — quadratic relations among the $\tau_\mathbf{b}$ values for $\mathbf{b}$ in one parity class. Valiant 2008 [Val08] Propositions 6.1–6.3 derive these as Plücker relations on the Kasteleyn matrix associated to the matchgate; they hold because the $\tau$-image is the **Plücker embedding** of the Grassmannian $\mathrm{Gr}(n, 2n)$ (modulo the appropriate index-set restriction), and any quadratic relation on Plücker coordinates becomes a constraint on the $\tau$ values.
>
> For arity 4, *two* such identities are required — one per parity branch:
>
> $$\text{Even branch:} \quad \tau_{0000}\tau_{1111} - \tau_{0011}\tau_{1100} + \tau_{0101}\tau_{1010} - \tau_{0110}\tau_{1001} = 0.$$
>
> $$\text{Odd branch (augmented-Pfaffian form):} \quad \tau_{0001}\tau_{1110} - \tau_{0010}\tau_{1101} + \tau_{0100}\tau_{1011} - \tau_{1000}\tau_{0111} = 0.$$
>
> **How to read each identity.** Each is a 4-term quadratic relation. The 8 entries on a single side all have the same Hamming-weight parity (all even for the first, all odd for the second). The pairing structure is: each term pairs an index $\mathbf{b}$ with its complement $\overline{\mathbf{b}} = \mathbf{1}^4 \oplus \mathbf{b}$ (e.g., $0000 \leftrightarrow 1111$, $0011 \leftrightarrow 1100$); the signs follow the standard Plücker alternation. The even-branch identity uses the 4 weight-0/4 and weight-2 complement-pairs; the odd-branch identity uses the 4 weight-1/3 complement-pairs.
>
> **How they're used in the SRP solver.** The realisability subvariety construction of §1.1 produces the parity-zero equations on $\tau$. For non-symmetric arity-4 input, the solver augments this equation set with the appropriate Plücker identity (even or odd, matching the parity branch under consideration). The augmented system is then solved as before. Symmetric arity-4 signatures pass through the same code path; the Plücker identity reduces to a tautology after the symmetric reduction, so the symmetric-case answer is unchanged.
>
> *Why the identity is non-trivial in the non-symmetric case.* The matchgate variety has codimension $\binom{n}{4} \cdot 2^{n-5}$ (for $n \geq 5$, fewer at $n = 4$) inside the parity-zero locus. At $n = 4$ this is codimension 1 per branch, exactly the single Plücker identity above. A non-symmetric signature could have parity-zero $\tau$ but fail the Plücker identity, in which case it is **not** matchgate-realisable on $\beta(u,v)$ despite parity satisfaction.
>
> **Approach.** Both identities implemented in closed form as `matchgate_identity_arity_4_even` and `matchgate_identity_arity_4_odd`, which take a 16-entry $\tau$ dictionary and return the (signed-quadratic) residual. The realisability check tests whether this residual vanishes. Verified against Valiant 2008's examples and against the symmetric reduction (a non-symmetric signature whose values depend only on Hamming weight produces residuals that vanish identically modulo the symmetric-case parity equations).
>
> **What's novel.** Runnable form of Valiant's published identities. The mathematical content is Valiant 2008; the contribution here is the closed-form Python expression and verification harness that exposes any deviation between the identity-check and the parity-check.
>
> **References.** Valiant 2008, Propositions 6.1–6.3. Cai–Choudhary 2007 [CC07] §3 for a complementary derivation.

### 1.4 🟢 General-arity Plücker matchgate identities enumeration

> **Setting.** The hand-coded identities of §1.3 do not extend mechanically to arity $\geq 5$: for arbitrary $n$, the number of independent Plücker relations grows as $\binom{n}{4} \cdot 2^{n-5}$ for $n \geq 5$.
>
> **Approach.** For each 4-subset $\{a, b, c, d\} \subseteq \{0, \ldots, n-1\}$ and each subset $S$ of the remaining $n-4$ positions with $|S|$ of fixed parity matching the branch, the quadratic Plücker identity is
> $$\tau(\mathbf{b}_S)\,\tau(\mathbf{b}_{S \cup \{a,b,c,d\}}) - \tau(\mathbf{b}_{S \cup \{a,b\}})\,\tau(\mathbf{b}_{S \cup \{c,d\}}) + \tau(\mathbf{b}_{S \cup \{a,c\}})\,\tau(\mathbf{b}_{S \cup \{b,d\}}) - \tau(\mathbf{b}_{S \cup \{a,d\}})\,\tau(\mathbf{b}_{S \cup \{b,c\}}) = 0,$$
> where $\mathbf{b}_T$ denotes the bit string with 1s at positions in $T$ and 0s elsewhere. All eight entries have the same parity $|S| \bmod 2$, keeping the identity within one branch.
>
> **Counts.** Arity 4 gives one identity ($S = \emptyset$). Arity 5 even gives 5 identities ($\binom{5}{4}$ choices of $\{a,b,c,d\}$, $S = \emptyset$). Arity 6 even gives 30 ($\binom{6}{4} \cdot 2$). General: $\binom{n}{4} \cdot 2^{n-5}$ for $n \geq 5$.
>
> **What's novel.** The systematic enumeration in closed form, the runnable implementation, and the verification that at $n=4$ it reproduces Valiant's hand-coded identities (§1.3) exactly. By Plücker's classical result — the quadratic Plücker relations cut out the Grassmannian — this enumeration is **complete** for the standard quadratic relations on the matchgate variety. (It does *not* cover the augmented-Pfaffian relations; see §1.5.)
>
> **Where.** `holant_tools/non_symmetric.py::matchgate_identities_arity_n_even`, `matchgate_identities_arity_n_odd`.

### 1.5 🟢 Augmented-Pfaffian weight-1 identity for arbitrary arity

> **Setting.** The standard 4-term Plücker enumeration of §1.4 covers the *quadratic Plücker relations* on the matchgate variety. It does **not** cover identities arising from the augmented-Kasteleyn matrix construction. Valiant 2008's hand-coded arity-4 odd-parity identity (§1.3) is in fact derived from this augmented framework — specifically, from a Plücker relation on the $(n+1) \times (n+1)$ Kasteleyn matrix $M_\omega$ obtained by adding a virtual $\omega$ vertex. The arity-4 case was published; the closed-form for general $n$ was not.
>
> **Approach.** Derive the $n$-term identity for arbitrary odd-parity arity $n$ as follows. The augmented-Kasteleyn matrix $M_\omega$ is the $(n+1) \times (n+1)$ skew-symmetric matrix whose Pfaffian (when restricted to even-cardinality subsets of $\{0, \ldots, n-1, \omega\}$) gives the augmented signature entries. Identify each odd-parity $\tau(\mathbf{b})$ with $\mathrm{Pf}(M_\omega[\,\overline{\mathbf{b}} \cup \{\omega\}\,])$ where $\overline{\mathbf{b}}$ is the support complement and the Pfaffian is over the $n$-element subset (an even-cardinality choice, with $\omega$ included to balance parity).
>
> Apply the standard Pfaffian Plücker identity to a four-element selection of the form $\{e_0, e_1, \ldots, e_{n-1}, \omega\}$ where $e_i = \mathbf{b}_i$ is the $i$-th unit bit string. Because Pfaffians on odd-cardinality subsets vanish, most terms in the Plücker relation drop out. What remains is, after simplification,
> $$\boxed{\sum_{i=0}^{n-1} (-1)^i\, \tau(\mathbf{e}_i)\, \tau(\mathbf{1}^n \oplus \mathbf{e}_i) \;=\; 0}$$
> where $\mathbf{e}_i$ is the $i$-th unit bit string and $\mathbf{1}^n \oplus \mathbf{e}_i$ is its complement (all 1s except at position $i$).
>
> **What's novel.** The closed-form $n$-term identity. At $n=4$ the formula reproduces Valiant's hand-coded arity-4 odd-parity identity (§1.3) *exactly* — the same four weight-1-with-complement pairs and the same alternating signs (verified by computational test). At $n=6, 8, \ldots$ it yields a new $n$-term identity not in the standard 4-term Plücker enumeration of §1.4.
>
> **The same-parity-pair constraint (v0.4.0a8 correction).** The product $\tau(\mathbf{e}_i) \tau(\mathbf{1}^n \oplus \mathbf{e}_i)$ has factor weights $1$ and $n-1$. For both factors to be non-zero on the strict odd-parity branch — and therefore for the identity to be a *meaningful* constraint — both weights must be odd, which forces $n$ to be **even**. At odd $n$, the second factor has even weight, vanishes identically on the odd-parity branch, and the whole formula reduces to $0 = 0$ — contributing no constraint.
>
> The v0.3.0a2 release shipped this identity as "tightening the realisability check for arity $\geq 5$ odd," but the parity-pair argument shows the tightening only kicks in at even arities $n = 4, 6, 8, \ldots$ At odd arities $n = 5, 7, 9, \ldots$ the formula is vacuous on the strict odd-parity branch. v0.4.0a8 corrects the realisability subvariety construction to add the identity only at even arities (where it is meaningful) and updates the docstring of `matchgate_identity_augmented_weight_1_arity_n_odd` to make the constraint explicit.
>
> **The redundancy finding (v0.4.0a10 sharpening).** Subsequent investigation found that even at the *meaningful* even arities $n \geq 6$, the augmented identity is **linearly dependent on the standard 4-term Plücker enumeration of §1.4** — it does not add a new constraint to the realisability check. Empirical Jacobian-rank check at a smooth matchgate point ($n = 6$, repeated over 5 random matchgate seeds): the standard 30 Plücker identities span a rank-16 tangent constraint space; adding the augmented identity gives rank 16 every time. **Rank increment is identically zero.** So the v0.3.0a2 identity at $n = 6$ is a polynomial consequence of standard Plücker, not a new generator. The same pattern is expected at $n = 8, 10, \ldots$ (where the standard enumeration grows even larger). The augmented identity at arity 4 *is* essential — there the standard Plücker enumeration is empty (the $|S|$-odd subset loop has zero iterations because the complement of $\{a,b,c,d\}$ in $\{0,1,2,3\}$ is empty), so the augmented identity provides the unique codim-1 cut.
>
> So the v0.3.0a2 contribution is properly described as: a closed-form derivation of Valiant 2008's hand-coded arity-4 odd identity, generalising to arities $n = 6, 8, \ldots$ as a formal polynomial but without new constraint content. Calling it "the simplest *higher-order* augmented Plücker" is misleading — at arity ≥ 6 it is implied by standard Plücker.
>
> **What this means for the search for higher-order augmented identities.** Two natural conjectured families both fail to add new content beyond standard Plücker at arity 6+:
>
> 1. *Weight-$w$ with bit-flip complement* for $w > 1$: empirically, naïve antisymmetric sign conventions ($(-1)^{\sum T}$ and similar) cancel pairwise under $T \leftrightarrow \bar{T}$ symmetry, giving identically zero polynomials.
> 2. *Standard 4-term Sylvester–Plücker on the augmented $(n+1) \times (n+1)$ matrix*: empirically yields the *same* 30 polynomials as the standard 4-term Plücker enumeration at $n = 6$ (just expressed in a different bracket form). Not a new family.
>
> Genuine higher-order content (beyond standard 4-term Plücker) would need either **degree-3+ Pfaffian Plücker relations** (Stembridge 1990, Wenzl-type) or **non-standard augmented constructions** involving multi-product Pfaffian identities. Both are research-grade and not yet derived in clean implementable form. The exploration script is in the admissibility-geometry research repository at `tools/augmented_plucker_research.py`.
>
> **Citation note.** To the author's knowledge this exact closed-form is not published; if it is, please open an issue with the citation. Our literature search examined Valiant 2008, Cai–Lu 2011 §4, and Cai–Choudhary 2007.
>
> **Where.** `holant_tools/non_symmetric.py::matchgate_identity_augmented_weight_1_arity_n_odd`.

### 1.6 🔵 Hardness-candidate screening across fields

> **Setting.** SRP feasibility is *field-dependent*: a signature collection $\mathcal{F}$ that is SRP-infeasible over $\overline{\mathbf{Q}}$ may still be SRP-feasible modulo some prime $p$. The canonical example is Cai–Lu's $\#_7\,\mathrm{Pl}\text{-}\mathrm{Rtw}\text{-}\mathrm{Mon}\text{-}3\mathrm{CNF}$ from §5.1 of their 2011 paper — infeasible over $\overline{\mathbf{Q}}$ (the realisability subvariety intersection has no rational or algebraic points) but feasible over $\mathbf{F}_7$ with explicit witness $(u, v) = (2, 3)$. The mechanism is that finite-field reduction can collapse subvariety equations to identities — equations that are non-trivial over characteristic 0 can become $0 = 0 \pmod{p}$ for specific primes.
>
> The dichotomy reading: a YES answer over *any* field (including a specific finite $\mathbf{F}_p$) places $\mathcal{F}$ on the **tractable** side of the Holant dichotomy, with polynomial-time counting via the holographic algorithm over that field. A NO answer over *all candidate fields* is **structural evidence** of #P-hardness for the corresponding counting problem — not a proof (the candidate-field list is finite and could miss a feasible prime), but a strong screening signal used in the Cai–Lu–Xia dichotomy programme.
>
> **Approach.** The screening loop `hardness_candidate(F, primes=[2, 3, 5, 7, 11, 13, ...])`:
>
> 1. Run the SRP solver over $\overline{\mathbf{Q}}$. On YES, return `tractable_over_Q_bar` with witness.
> 2. For each $p$ in the prime list, run the SRP solver over $\mathbf{F}_p$. On the first YES, return `tractable_over_F_p` with $p$ and witness.
> 3. On NO across all tried fields, return `candidate_hard` together with the full per-field trace.
>
> The default prime list is $\{2, 3, 5, 7, 11, 13, 17, 19, 23\}$ — chosen for two reasons: (a) the mod-$p$ enumeration is brute-force $O(p^2)$ per signature subvariety in the worst case, so primes much above 23 become impractical without symbolic finite-field machinery; (b) the published dichotomy literature's witnesses (the canonical examples in Cai–Lu 2011 and Cai–Lu–Xia) all live at small primes, suggesting the screening sweet spot is the first $\approx 10$ primes. The list is configurable.
>
> **What about the field-extension distance? (§3.3)** That coordinate quantifies how far the screening result is from $\mathbf{Q}$. If the first feasible field is $\mathbf{F}_7$, the field-extension distance is `mod 7 only`. If the first feasible field is $\mathbf{Q}(\sqrt{2})$, the distance is the algebraic-extension degree 2. The screening result and the distance are complementary outputs: screening yields a YES/NO with witness; the distance yields the *minimum-cost* witnessing field.
>
> **Honest scope.** The screening is **necessary** but not **sufficient** for #P-hardness — a NO across the candidate primes leaves open the possibility of YES at a larger prime that was not tried. To upgrade from candidate-hard to proven-hard requires composing the screening with the Cai–Lu–Xia dichotomy theorem, which is not implemented here.
>
> **What's novel.** The systematic implementation. The screening idea is standard in the Holant-dichotomy literature; the runnable loop with a stable result-shape (`HardnessReport` with full per-field trace) is the contribution. Particularly useful for reproducing the mod-7 phenomenon from first principles, which v0.2 of this library did independently of Cai–Lu's specific reasoning.
>
> **Where.** `holant_tools/hardness.py::hardness_candidate`, `HardnessReport`.

---

## §2. Evaluation procedures

### 2.1 🔵 Galluccio–Loebl Pfaffian sum over spin structures

> **Setting.** For matchgate networks on a closed orientable surface of genus $g$, the Holant value is a signed sum of $2^{2g}$ Pfaffians indexed by the spin structures on the surface (Galluccio–Loebl 1999 [GL99]):
> $$\mathrm{Holant}(G) = \frac{1}{2^g} \sum_{\theta \in \mathrm{Spin}(\Sigma_g)} \mathrm{Arf}(\theta) \cdot \mathrm{Pf}(M_\theta)$$
> where $M_\theta$ is the Kasteleyn-oriented adjacency matrix associated to the spin structure $\theta$, and $\mathrm{Arf}(\theta) \in \{\pm 1\}$ is the Arf invariant. The genus-0 case reduces to a single Pfaffian (FKT). The genus-1 case has 4 Pfaffians with signs $(-1, 1, 1, 1)$ (Arf-zero spin structures contribute positively; the unique Arf-one structure contributes negatively).
>
> **Approach.** Implement `holant_genus_g(matrices, genus)` that takes the $2^{2g}$ pre-oriented Kasteleyn matrices and computes the signed Pfaffian sum. Polynomial-time tractable iff $2^{2g} = \mathrm{poly}(n)$, i.e., $g = O(\log n)$.
>
> **What's novel.** Runnable form. Architectural separation made explicit: the *realisability* layer (SRP on $\mathcal{M}$) is **genus-agnostic** — the basis manifold and per-signature subvarieties do not depend on $g$ — while the *evaluation* layer gains the $2^{2g}$ factor at genus $g$.
>
> **References.** Galluccio–Loebl 1999. Tesler 2000 [Te00] gives the spin-structure / Arf-invariant interpretation explicitly.

### 2.2 🟢 Polymorphic Pfaffian: signed-to-unsigned collapse under semiring choice

> **Setting.** The Pfaffian of a $2n \times 2n$ skew-symmetric matrix $M$ is the signed sum over perfect matchings of the complete graph $K_{2n}$:
> $$\mathrm{Pf}(M) = \sum_{P \in \mathrm{PM}(K_{2n})} \mathrm{sgn}(P) \prod_{(i, j) \in P} M_{i,j}.$$
> Over the *standard* ring $(\mathbf{Q}, +, \cdot)$ the signs matter; over a *semiring* without additive inverses (no negation, no subtraction) — in particular the **tropical** semiring $(\mathbf{R} \cup \{+\infty\}, \min, +)$ — the signs **cannot be defined** because the additive group structure required is absent.
>
> **Approach.** Define a `Semiring` abstraction with `add`, `mul`, `zero`, `one` operations, and a flag `has_additive_inverse`. The Pfaffian routine `pfaffian(M, semiring)` dispatches:
> - With $\mathrm{StandardSemiring}$: the signed sum (Parlett–Reid recursion), reproducing the classical Pfaffian.
> - With $\mathrm{TropicalMinPlusSemiring}$: the **unsigned** sum — i.e., $\min$ over perfect matchings of the sum of edge weights — equivalently, the minimum-weight perfect matching cost.
>
> The signed-to-unsigned collapse is the mathematical content: over a semiring without additive inverses, the signs $\mathrm{sgn}(P) \in \{\pm 1\}$ cannot be interpreted, so they degenerate to $1$, and the signed sum becomes the unsigned permanent-like sum. Under $(\min, +)$ this is the min-cost matching.
>
> **What's novel.** The **semiring-polymorphic Pfaffian** under a single API and the *explicit articulation* of the sign-collapse mechanism. Pachter–Sturmfels [PS04] develop tropical algebraic geometry including tropical permanents, but the framing of "the same Pfaffian routine becomes the assignment-problem-cost-function under a semiring change" is, to our knowledge, sharper here than in published work.
>
> **References.** Pachter–Sturmfels 2004, "Tropical geometry of statistical models." Maclagan–Sturmfels 2015 [MS15] §3.

### 2.3 🔵 Free-fermion ↔ matchgate covariance correspondence

> **Setting.** Free-fermion quantum circuits — circuits composed of matchgate gates acting on qubits — are classically simulable in polynomial time (Valiant 2002, Terhal–DiVincenzo 2002, Knill 2001). The simulation reduces the $2^n$-dimensional Hilbert-space evolution to evolution of an $n \times n$ covariance matrix $\Gamma$ under linear (Lie-algebra) action.
>
> **Approach.** Implement the covariance-matrix representation: a Gaussian fermionic state on $n$ qubits is characterised by its $2n \times 2n$ skew-symmetric covariance matrix $\Gamma$, and matchgate-gate application acts as $\Gamma \mapsto R \Gamma R^T$ where $R \in \mathrm{SO}(2n)$ depends on the gate. Pauli-string observables $\langle \mathcal{P} \rangle$ for matchgate-preserving Paulis reduce to sub-Pfaffians of $\Gamma$. Worked demonstration: a 20-qubit transverse-field Ising chain X-X correlator under Trotterised evolution.
>
> **What's novel.** Runnable form, with explicit cross-references to the matchgate signatures used by the rest of the library (the same Pfaffian routine of §2.1 evaluates both the quantum-circuit observable and the Holant counting-problem partition function).
>
> **References.** Valiant 2002 ("Quantum circuits that can be simulated classically in polynomial time"), Terhal–DiVincenzo 2002, Knill 2001, Jozsa–Miyake 2008.

### 2.4 🔵 Kasteleyn orientation construction theorem

> **Setting.** Kasteleyn 1961 proved that every planar graph $G$ admits a **Pfaffian orientation** $D$ of its edges such that the Pfaffian of the signed adjacency matrix $A_D$ (with $A_D[i, j] = +w_{ij}$ if $i \to j$ in $D$, $-w_{ij}$ if $j \to i$, 0 otherwise) equals the perfect matching count of $G$ — i.e., the FKT theorem. Constructing such an orientation from a planar embedding (rotation system) is a classical but non-trivial step.
>
> **Approach.** `kasteleyn_orient(rotation_system)` takes the canonical combinatorial representation of a planar embedding — a dict mapping each vertex to the cyclic CCW order of its incident edges — and returns the signed-adjacency matrix. The construction:
> 1. Pick a spanning tree $T$ of $G$ and orient its edges arbitrarily.
> 2. Process non-tree edges in reverse-BFS order from leaves toward the root. For each non-tree edge $e$, orient $e$ so that the face it closes (a face of $G \setminus \{e\}$ as a planar graph) has an odd number of clockwise-oriented edges.
> 3. This produces a Pfaffian orientation by Kasteleyn's theorem.
>
> **What's novel.** Runnable form. The algorithm is classical; the implementation packages the spanning-tree-reverse-BFS construction as a callable function.
>
> **References.** Kasteleyn 1961, Kasteleyn 1963. Lovász–Plummer 1986 §8 for the planar-Pfaffian-orientation construction.

### 2.5 🟢 Linear-system Poincaré-dual cocycle for spin-structure Kasteleyn

> **Setting.** For a graph $G$ cellularly embedded on $\Sigma_g$, the Galluccio–Loebl formula §2.1 evaluates the perfect-matching count as a signed sum of $2^{2g}$ Pfaffians indexed by spin structures. To build the $2^{2g}$ Kasteleyn-oriented matrices $M_\theta$, one applies, to a base orientation $M_0$, sign twists along the **Poincaré-dual cocycles** $\omega_1, \ldots, \omega_{2g}$ of a symplectic homology basis $(a_1, b_1, \ldots, a_g, b_g)$ for $H_1(\Sigma_g; \mathbf{Z}/2)$ (Cimasoni–Reshetikhin 2007). The PD cocycle of cycle $c$ is characterised by the cohomology pairing
> $$\sum_{e \in \gamma} \omega_c(e) = \langle c, \gamma \rangle \pmod 2 \quad \text{for all cycles } \gamma.$$
>
> The standard construction of $\omega_c$ from the symplectic basis requires computing intersection numbers $\langle c, \mathrm{FC}_{e_i} \rangle$ on fundamental cycles, which is delicate when cycles share edges (Cimasoni 2012 cycle-deformation handles this but is non-trivial to implement combinatorially, and the deformation can fail when the homology classes admit no edge-disjoint representatives — as on the Petersen genus-2 cellular embedding).
>
> **Approach.** Bypass intersection-number computation altogether. Solve directly for $\omega_c$ via Gauss–Jordan over GF(2) on a linear system that combines:
>
> 1. **Cocycle conditions** (one per face): $\sum_{e \in \partial f} \omega_c(e) \equiv 0 \pmod 2$ for every face $f$ — i.e., $\delta\omega_c = 0$ as a 1-cocycle.
> 2. **Symplectic pairing constraints** (one per basis cycle): $\sum_{e \in c_k} \omega_c(e) \equiv \langle c, c_k \rangle \pmod 2$ for each $c_k$ in the symplectic basis. The right-hand sides are determined entirely by the symplectic structure — $\langle a_i, a_j \rangle = \langle b_i, b_j \rangle = 0$, $\langle a_i, b_j \rangle = \delta_{ij}$. **No intersection-number computation is performed.**
> 3. **Tree-gauge constraints**: $\omega_c(e) = 0$ for every edge $e$ of a chosen spanning tree $T$. This kills the coboundary subspace and gives a unique representative.
>
> The system has $E$ unknowns and $F + 2g + (V-1)$ equations, of which $F-1 + 2g + (V-1) = E$ are independent (the $F$ face constraints have one dependency, namely $\sum_f \partial f = 0$). The solution is unique; reading $\omega_c(e)$ off each pivot row gives the PD cocycle.
>
> *Worked example: 4 × 4 torus grid.* $V = 16$, $E = 32$, $F = 16$. PM count (brute-force) is 272 (the known dimer constant for the $4 \times 4$ torus). Using the canonical homology generators from a BFS spanning tree (one row-wrap, one column-wrap), the linear-system PD cocycle produces $\omega_a, \omega_b$. The four spin-structure matrices have Pfaffians
> $$\mathrm{Pf}(M_{(0,0)}) = 256, \quad \mathrm{Pf}(M_{(0,1)}) = 144, \quad \mathrm{Pf}(M_{(1,0)}) = 144, \quad \mathrm{Pf}(M_{(1,1)}) = 0,$$
> and the Galluccio–Loebl sum is
> $$\frac{1}{2}\bigl[\mathrm{Pf}(M_{(0,0)}) + \mathrm{Pf}(M_{(0,1)}) + \mathrm{Pf}(M_{(1,0)}) - \mathrm{Pf}(M_{(1,1)})\bigr] = \frac{256 + 144 + 144 - 0}{2} = 272,$$
> exactly the perfect-matching count. The sum of absolute values is $544 = 2 \cdot \mathrm{PM} = 2^g \cdot \mathrm{PM}$, matching the theoretical prediction that all $2^{2g}$ Pfaffians together encode $2^g$ "copies" of the matching count.
>
> **What's novel.** This appears to be an original technique. The Cimasoni–Reshetikhin paper specifies $\omega_c$ via the pairing axiom; the standard combinatorial route (fundamental-cycle intersections + tree gauge) requires evaluating $\langle c, \mathrm{FC}_{e_i} \rangle$ for each co-tree edge $e_i$, which inherits all the difficulties of intersection-number-with-shared-edges. The linear-system approach inverts the difficulty: it uses the *symplectic structure* of the basis as input — a $2g \times 2g$ matrix of known values — and solves directly for $\omega_c$. The technique generalises immediately to any $g$ provided a symplectic basis is available.
>
> This formulation appears to be novel as a published technique. The Cimasoni–Reshetikhin axiomatic definition and the deformation-based combinatorial implementations are well-known; the "skip intersection numbers entirely and let the symplectic-basis property + cocycle conditions + tree-gauge uniquely determine $\omega_c$" framing is what is new. Whether a working numerical-Kasteleyn implementation has discovered this internally without publishing is harder to know — it is the kind of move a graduate student would arrive at while implementing Cimasoni 2012.
>
> **Honest scope.** The technique requires *as input* a symplectic homology basis $(a_1, b_1, \ldots, a_g, b_g)$ with the symplectic structure known. For $g = 1$ this is just two cycles with intersection $\pm 1$; the canonical extraction from a spanning tree + dual spanning tree typically yields such a pair, with a fallback that searches fundamental cycles for an intersection-1 pair (sufficient for the $4 \times 4$ torus and many other cases). For $g \geq 2$ the symplectic basis must be obtained via symplectic Gauss–Jordan on the $2g \times 2g$ intersection matrix, and that step still requires direction-sensitive intersection numbers — which loses bilinearity over edge sets and breaks for graphs where the canonical homology generators share edges along non-deformable subpaths (e.g., Petersen $\Sigma_2$). The linear-system PD cocycle technique itself works once a symplectic basis is in hand; the bottleneck is upstream.
>
> **Where.** `holant_tools/genus.py::poincare_dual_cocycle_linear_system` (genus 1) and `poincare_dual_cocycle_general` (general $g$). Shipped in v0.4.0a3.
>
> **References.** Cimasoni–Reshetikhin 2007 (the axiomatic spin-structure framework). Galluccio–Loebl 1999 (the $2^{2g}$ Pfaffian sum formula). Cimasoni 2012 (cycle deformation for the standard intersection-based approach — which this technique sidesteps).

### 2.6 🟢 Bilinearity-vs-direction obstruction for edge-set cycle XOR

> **Setting.** The natural Z/2 group operation on the cycle space $C(G; \mathbf{Z}/2)$ of a graph $G$ is **edge-set XOR** (symmetric difference of edge sets). Many algorithms — including symplectic Gauss–Jordan reducing the $2g \times 2g$ intersection matrix on a homology basis $\{c_1, \ldots, c_{2g}\}$ to canonical symplectic form $\bigoplus_g [[0,1],[1,0]]$ — operate via XOR-based basis transformations $c_i \mapsto c_i \oplus c_j$.
>
> For such an algorithm to converge to the correct symplectic form, the intersection form $\langle \cdot, \cdot \rangle$ must be **bilinear over Z/2**:
> $$\langle \alpha \oplus \beta, \gamma \rangle = \langle \alpha, \gamma \rangle + \langle \beta, \gamma \rangle \pmod 2.$$
> Otherwise, after a basis transformation, the recomputed intersection matrix can fail to satisfy the elimination identity, and Gauss–Jordan does not reduce to canonical form.
>
> **Observation.** When two cycles $\alpha, \beta$ share an edge $e = (u, v)$ in $G$ cellularly embedded on $\Sigma_g$, two distinct families of combinatorial formulas can be used to compute their contribution to $\langle \alpha, \beta \rangle$ at the endpoints $u, v$:
>
> - **Symmetric formula** (e.g., "the contribution at a shared-edge endpoint is 1 iff the cycles' non-shared darts lie on opposite sides of the shared dart in the cyclic rotation, defined symmetrically in $\alpha, \beta$"). This formula is **bilinear over Z/2** under XOR. But it is **direction-blind**: it cannot distinguish whether $\alpha$ and $\beta$ traverse the shared edge in the same direction (tangent) or opposite directions (transverse crossing). At a single shared edge $e$, the two endpoints contribute equally — both 0 or both 1 — and **sum to 0 mod 2** regardless of which case it is. This is correct in some topological cases but undercounts the "transverse crossing" case where the topological intersection is genuinely 1.
>
> - **Asymmetric formula** (Cimasoni 2012-style dart-splitting with a fixed convention, e.g., "$\alpha$'s perturbation of the shared dart sits just CCW from the original, $\beta$'s sits just CW"). This formula is **direction-sensitive** — the perturbation convention effectively encodes which cycle is "in front" of the other, which is determined by traversal direction. But it is **not bilinear over Z/2**: $\langle \alpha \oplus \beta, \gamma \rangle \neq \langle \alpha, \gamma \rangle + \langle \beta, \gamma \rangle$ in general, because XORing cycles destroys the "$\alpha$-vs-$\beta$ label" that the asymmetric convention relies on.
>
> **Consequence.** For edge-set-XOR-based algorithms on $H_1(\Sigma_g; \mathbf{Z}/2)$ ($g \geq 2$), neither formula gives a correct symplectic reduction:
>
> - With the symmetric formula, the intersection matrix can be degenerate (all-zero, even though the underlying cycles form an $H_1$ basis), because shared-edge contributions cancel pairwise without distinguishing transverse crossings.
> - With the asymmetric formula, the intersection matrix is non-degenerate, but Gauss–Jordan elimination leaves residual off-block entries — the elimination identity $M[i,k]_{\text{new}} = M[i,k]_{\text{old}} + M[i,j] M[j,k]$ fails because $M[i,k]$ does not decompose bilinearly under $c_k \mapsto c_k \oplus c_j$.
>
> The obstruction is **topological**, not implementational: cycle XOR is an Z/2 operation on **un**directed edge sets, while the orientable-surface intersection form distinguishes the two transverse-crossing senses (encoded in the cyclic rotation at each vertex, which has a chirality the edge set forgets).
>
> **Resolution.** Switch the cycle representation from edge sets to **directed darts** (= half-edges, of which each undirected edge has two). A cycle in $C(G; \mathbf{Z}/2)$ corresponds to a balanced (even-degree-per-vertex) subset of darts in the directed-dart space, and XOR of dart-cycles is well-defined; the intersection form is both direction-sensitive *and* bilinear over Z/2 under dart-XOR. This is the framework Cimasoni 2012 uses implicitly.
>
> **Where this matters in practice.** For the spin-structure Kasteleyn construction on $\Sigma_g$ via the PD-cocycle linear system §2.5: once the symplectic basis is in hand, the PD cocycles are computed without intersection numbers and the construction goes through. The bottleneck is upstream: extracting a symplectic basis from a candidate $H_1$ basis requires the symplectic Gauss–Jordan, which requires bilinearity of the intersection form, which in edge-set representation fails for the reason above. This explains why the $4 \times 4$ torus pipeline (genus 1, where the canonical extraction luckily gives an already-symplectic pair via a fundamental-cycle search) verifies end-to-end while the Petersen-graph genus-2 embedding (where the canonical basis cycles share unavoidable edge subpaths) does not — without the dart-representation upgrade.
>
> **What's novel.** The observation that *no* edge-set-XOR cycle algorithm can correctly handle higher-genus intersection forms via either of the two natural shared-edge formulas — and that the resolution requires the algorithmic primitive itself (cycle representation) to change to directed-dart form. The two formulas and their failure modes have appeared in the literature ([Cimasoni–Reshetikhin 2007] uses an axiomatic spin-structure description; [Cimasoni 2012] handles edge overlap via cycle deformation in directed setting), but framing the *edge-set XOR* approach as fundamentally obstructed by a direction–bilinearity tradeoff appears not to have been stated explicitly. This is the kind of fact experts may know as folklore but rarely write down because the dart-based formulation is the standard route.
>
> **Honest scope.** This entry is an *observation about algorithmic obstruction*, not a positive construction. It explains why the most natural edge-set-based approach to higher-genus Kasteleyn cannot work and identifies the specific algebraic property (Z/2 bilinearity vs surface orientability) that fails. The corresponding positive result — a direct dart-based implementation of symplectic Gauss–Jordan on higher-genus surfaces — is a follow-on.
>
> **References.** Cimasoni 2012 (the dart-based formula, which side-steps the obstruction by construction). Cimasoni–Reshetikhin 2007 (the axiomatic spin-structure framework). For the algebraic-topology background: Hatcher, *Algebraic Topology*, §3.3 (intersection pairing on orientable surfaces).

### 2.7 🟢 Dart-chain intersection — corrected primitive (v0.4.0a5)

> **TL;DR.** The walks formula has a degree-3-vertex blindspot (refuted by the stress-test in the previous version of this section). v0.4.0a5 ships `dart_chain_intersection(walk_a, walk_b, rotation)`, a passage-arc cyclic-interleaving formula that handles shared darts correctly. Stress-tested on 200 random rotation systems across K_5, K_{3,3}, K_7, K_8, Heawood: gives a non-degenerate intersection matrix in **200/200 cases** (vs 33/200 for the walks formula). The current `symplectic_basis` uses it for g≥2 and the Gauss–Jordan permutation reduces it to canonical symplectic form (the standard execution path).
>
> **Formula.** At each vertex v through which both walks pass simply:
>
>   1. α's "passage" at v is the ordered pair (in_endpoint, out_endpoint), i.e., the two rotation positions where α's dart-chain enters and leaves v. The "open CCW arc" of this passage is the set of rotation positions *strictly* between in_endpoint and out_endpoint going CCW (exclusive both endpoints).
>   2. The contribution at v is 1 mod 2 iff exactly one of β's endpoints (β_in or β_out) lies *strictly* inside α's open CCW arc.
>
> Sum mod 2 over all shared vertices.
>
> **Why it handles shared darts correctly.**
>
> - *Parallel-shared* (α and β have the same passage at v): β's endpoints coincide with α's endpoints, *not* strictly inside the open arc → contribution 0. Correct (cycles are locally tangent/coincident over Z/2).
> - *Antiparallel-shared* (same two edges, opposite traversal directions): β_in = α_out and β_out = α_in, both on the boundary of α's arc, not strictly inside → contribution 0. Correct.
> - *One shared dart* (e.g., α_in = β_in): β_in not strictly inside α's open arc; the contribution depends entirely on whether β_out is in α's open arc (passages diverge to opposite sides) or outside (same side).
> - *No shared darts*: reduces to the standard 4-position cyclic alternation.
>
> Crucially, this formula does *not* require 4 distinct rotation positions, so it works at degree-3 vertices — exactly where the walks formula's "Rule 2: 4-dart alternation" blindspot lived.
>
> **Stress-test results (200 random rotation systems × 5 graphs):**
>
> | classification | walks formula | dart_chain |
> |---|---|---|
> | `symplectic_canonical` | 3 (1.5%) | 31 (15.5%) |
> | `full_rank_non_canonical` | 30 (15%) | 169 (84.5%) |
> | `degenerate` | 167 (83.5%) | **0** |
>
> The dart-chain primitive eliminates the degenerate cases entirely. The remaining 169 `full_rank_non_canonical` cases just mean canonical extraction is *not* always symplectic-friendly (refuting the earlier conjecture even more clearly), but Gauss–Jordan can always finish the job from a non-degenerate starting point.
>
> **What's novel.** The "exactly one of β's endpoints strictly inside α's open CCW arc" formula is, to our knowledge, a novel walk-language packaging of the dart-chain intersection. It's a one-paragraph implementable formula that gives correct mod-2 intersection numbers on cellular orientable embeddings with no degree restrictions — sidestepping both the edge-set/bilinearity obstruction (§2.6) and the walk-language low-degree blindspot (previous version of this section). The construction is consistent with Cimasoni 2012's dart-based theory but is more amenable to direct implementation.
>
> **Where.** `holant_tools/genus.py::dart_chain_intersection`. Used internally by `symplectic_basis` for genus ≥ 2. Shipped in v0.4.0a5.
>
> **Honest scope.** Assumes simple cycles (each vertex visited at most once). The canonical `homology_generators` output is always simple, but XOR-derived cycles (from a Gauss–Jordan step that XORs two basis cycles) may not be. For those, a multi-passage extension is required (not yet implemented; mitigated in `symplectic_basis` by the *column*-level Gauss–Jordan permutation that doesn't actually create non-simple cycles in the basis being reported).
>
> **References.** Cimasoni 2012 (the underlying dart-based theory). Galluccio–Loebl 1999 (the genus-g Pfaffian-sum context). Stress-test reproducibility: `tools/stress_test_symplectic_conjecture.py` in the admissibility-geometry research repository.

### 2.7-historical 🟡 (legacy) Direction-aware intersection on walks — failure modes and diagnostic

> **Setting.** §2.6 documents an algorithmic obstruction: edge-set cycle representations cannot support a Z/2-bilinear *and* direction-sensitive intersection form. The standard literature route is dart-based representations; this entry covers a *lightweight* walk-language attempt at the same job, together with the empirical finding that the lightweight version is incomplete.
>
> **The walk-language formula.** Represent each cycle as a directed closed walk $(v_0, v_1, \ldots, v_k, v_0)$ — equivalently, an ordered list of darts. The mod-2 intersection number $\langle \alpha, \beta \rangle$ between two walks is:
>
> 1. **Shared edges (direction-sensitive).** For each edge $e = \{u, v\}$ traversed by both walks, contribute
> $$\delta(e) = \begin{cases} 1 & \text{if $\alpha$ and $\beta$ traverse $e$ in opposite directions (transverse crossing)} \\ 0 & \text{if they traverse $e$ in the same direction (tangent)} \end{cases}$$
> 2. **Other shared vertices.** For each vertex visited by both walks but not adjacent to any shared edge, compute the standard 4-dart alternation in the rotation order.
>
> Sum mod 2.
>
> **Initial observation that led to a conjecture.** On 3×3 torus (g=1), 4×4 torus (g=1), and Petersen $\Sigma_2$ (g=2), the canonical homology generators returned by the spanning-tree-of-primal $+$ spanning-tree-of-dual extraction yield a direction-aware intersection matrix already in canonical symplectic form — *no Gauss–Jordan needed*. Petersen $\Sigma_2$ was the most striking: the four canonical cycles all share the edge $\{0,5\}$; the symmetric (direction-blind) formula gives all zeros, while the direction-aware formula recovers
> $$\begin{pmatrix} 0 & 1 & 0 & 0 \\ 1 & 0 & 0 & 0 \\ 0 & 0 & 0 & 1 \\ 0 & 0 & 1 & 0 \end{pmatrix}.$$
> This tempted a "canonical extraction is symplectic-friendly" conjecture.
>
> **Empirical finding (conjecture refuted).** Stress-tested on 200 random rotation systems across K_5, K_{3,3}, K_7, K_8, and the Heawood graph. Result:
>
> | classification | count |
> |---|---|
> | `symplectic_canonical` | 3 (1.5%) — all K_5 g=1, where the conjecture is **vacuous** since at g=1 any non-degenerate symmetric form on $(\mathbb{Z}/2)^2$ is forced to $[[0,1],[1,0]]$ |
> | `full_rank_non_canonical` | 30 (15%) — basis spans H_1 but matrix needs Gauss–Jordan |
> | `degenerate` | 167 (83.5%) — direction-aware intersection matrix is rank-deficient |
>
> The 3×3 torus / 4×4 torus / Petersen Σ_2 successes were small-sample coincidences, not a general phenomenon. **The canonical extraction is generically *not* symplectic-friendly** under the walk-language intersection.
>
> **What's novel (the actual contribution).** Two diagnostic facts, both negative:
>
> 1. The walk-language intersection formula is a *plausible-looking but incomplete* combinatorial implementation of the dart-based intersection in Cimasoni 2012. The "Rule 2: 4-dart alternation in rotation order" requires 4 distinct rotation positions and cannot trigger at degree-3 vertices (which only have 3 positions). On graphs with many degree-3 vertices (K_{3,3} entirely; Heawood entirely; K_5 partially), the formula loses contributions and the intersection matrix systematically under-counts. The 167/200 degenerate cases are largely this artifact.
> 2. By corollary: a working genus-≥2 Kasteleyn pipeline *cannot* rely on "canonical extraction is symplectic under direction-aware walks." The current `symplectic_basis` in v0.4.0a3 has Gauss–Jordan and search fallbacks for this case; the stress-test shows those fallbacks are not optional — they will be the typical execution path on graphs not specifically chosen to make the lightweight intersection succeed.
>
> Both facts are honest empirical results about where a lightweight implementation breaks; the Cimasoni 2012 dart-chain (signed-dart) representation is the route that avoids them.
>
> **Honest scope.** The walk representation also requires propagating directions through cycle-XOR operations. If a Gauss–Jordan step is needed, the cycle XOR over edge sets loses direction information. The resolution is either (a) re-walking the XOR result with a deterministic direction-choice rule, or (b) switching to the full dart-chain representation as in §2.6. The empirical stress-test makes (b) the more likely correct path; (a) is a patch that doesn't address the degree-3 vertex blindspot.
>
> **Stress-test reproducibility.** The exact stress-test (200 random rotation systems × 5 graphs × the classification logic) lives at `tools/stress_test_symplectic_conjecture.py` in the admissibility-geometry research repository.
>
> **Where.** `holant_tools/genus.py::direction_aware_intersection_walks`. Shipped in v0.4.0a3.
>
> **References.** Cimasoni 2012 (the underlying dart-based theory). Galluccio–Loebl 1999 (the genus-$g$ Pfaffian-sum context in which the intersection is used).

### 2.8 🟢 Spin-structure base alignment via shift-discovery

> **Setting.** The Galluccio–Loebl perfect-matching formula (§2.1) reads
> $$\mathrm{PerfMatch}(G) = \frac{1}{2^g} \sum_{\theta \in (\mathbf{Z}/2)^{2g}} \mathrm{Arf}(\theta) \cdot \mathrm{Pf}(M_\theta),$$
> where $M_\theta$ is the Kasteleyn-oriented matrix corresponding to spin structure $\theta$ and $\mathrm{Arf}(\theta) \in \{+1, -1\}$ is the Arf sign in the symplectic basis $(a_1, b_1, \ldots, a_g, b_g)$ — specifically $\mathrm{Arf}((\epsilon_1, \ldots, \epsilon_{2g})) = (-1)^{\sum_i \epsilon_{2i-1} \epsilon_{2i}}$.
>
> Combinatorial construction of $M_\theta$ from a base orientation $M_0$ twists by the cocycle $\sum_k \theta_k \omega_k$ where $\omega_k$ is the PD cocycle of basis cycle $c_k$. The labeling assumption is that $M_0$ corresponds to the "trivial" spin structure $\theta = (0, \ldots, 0)$, so that the resulting $M_\theta$ has Arf-sign $\mathrm{Arf}(\theta)$.
>
> **The alignment problem.** $M_0$ does *not* always correspond to the trivial spin structure. The base orientation built by the dual-tree-fixup algorithm (§2.4 / `base_kasteleyn_orientation_genus_g`) is *some* Kasteleyn-like orientation on $\Sigma_g$, but which spin-structure class it occupies depends on the rotation system and the dual-tree root chosen during construction. Under an incorrect labeling, the Arf signs are off by a shift, and the GL sum gives the wrong answer.
>
> **Concrete example.** On the Petersen graph genus-2 embedding, $M_0$ corresponds to spin structure $(0, 0, 1, 0)$ in the symplectic basis from §2.7. Without correction, the GL formula gives $\mathrm{GL} = 2$ where the true PM count is 6 — incorrect. With the correct labeling (shifted by $(0, 0, 1, 0)$), $\mathrm{GL} = -6$, matching the PM count up to sign.
>
> **Approach.** Compute all $2^{2g}$ twisted matrices indexed by the cocycle-combination labels $\theta \in (\mathbf{Z}/2)^{2g}$, then *discover* the correct shift $c$ such that relabeling $\theta \mapsto \theta + c$ produces the correct Arf-sign alignment. The shift is chosen empirically: try all $2^{2g}$ candidates and pick the one maximizing $|\mathrm{GL\ sum}|$. This corresponds to the spin-structure alignment under which all $2^g$ matchings sum coherently rather than partially cancelling.
>
> For genus 2, this is 16 shifts $\times$ 16 Pfaffians = 256 inner-product evaluations — trivial.
>
> Algorithmically, the shift is the spin structure of $M_0$. Closed-form combinatorial formulas for this exist (Cimasoni–Reshetikhin 2007 give one in terms of edge-counts along the symplectic-basis cycles plus a length-parity term), but the empirical shift-discovery is cleaner to implement and verifiably correct.
>
> **What's novel.** The shift-discovery framing as a practical implementation step. The fact that base orientations need alignment is well-known in principle (any Kasteleyn-style construction must specify *which* spin structure the orientation represents), but most published implementations either rely on a hand-chosen alignment or work modulo a closed-form formula. The "try all shifts, pick the largest-magnitude" approach is a simple correct-by-construction alternative for small genus. This framing appears to be novel as a self-contained implementation primitive.
>
> **Honest scope.** Brute-force shift discovery is $O(2^{2g})$ — fine for $g \leq 5$ or so, intractable beyond. For larger genus, the closed-form combinatorial formula (Cimasoni–Reshetikhin §3) should replace this step. The empirical approach also relies on the assumption that the *true* PM count is the GL sum with some shift — equivalent to assuming the construction is otherwise correct.
>
> **Where.** Inline in `holant_tools/kasteleyn.py::kasteleyn_orient_genus_g` (genus ≥ 2 branch). Shipped in v0.4.0a3.
>
> **Verified.** Petersen genus 2: $|\mathrm{GL}| = 6 = \mathrm{PM}$ after shift $(0, 0, 1, 0)$. Matches brute-force perfect-matching count.
>
> **References.** Cimasoni–Reshetikhin 2007 (closed-form spin-structure formula). Galluccio–Loebl 1999 (the GL formula whose Arf signs the shift corrects).

---

### 2.9 🔵 Generalised matched filter via the planar Pfaffian (structured-pattern detection)

A re-pointing of the FKT kernel from *counting* to *detection*. Given a signal
family = perfect matchings of a planar graph, where matched edge $e=(u,v)$
carries a known pulse amplitude $a_e$ (so member $m$ is the template
$t_m[i]=a_{e(i)}$), the Bayes-optimal detector for "is *some* equiprobable member
present in observation $x$ (Gaussian noise)?" is the marginal log-likelihood
ratio

$$\mathrm{score}(x)=\log Z(x),\qquad Z(x)=\sum_m \exp\!\big(\beta\,\langle x, t_m\rangle\big).$$

Because $\langle x,t_m\rangle=\sum_{e\in m}a_e(x_u+x_v)$ factorises over edges,
$Z(x)=\sum_m\prod_{e\in m} w_e(x)$ with $w_e(x)=\exp(\beta a_e(x_u+x_v))$ — a
weighted planar perfect-matching sum $=|\mathrm{Pf}|$, evaluated by one Pfaffian
in $\log$-domain ($\tfrac12\log|\det|$, the weights being positive). This is the
poly-time analogue of a matched-filter *bank* over an exponentially large family,
which is otherwise infeasible. The win requires distinguishable members (signed
amplitudes) and a planar-matching (or holographically-reducible, decided by
`srp_solve`) family; for one fixed template a classical matched filter is
equivalent and simpler.

> **Where.** `holant_tools/detection.py::MatchgateFamilyDetector` (`.score`,
> `.score_exact`, `.score_by_enumeration`, `.on_grid`). Built on
> `kasteleyn_orient` + `pfaffian`.
>
> **Verified.** The three scoring paths agree to machine precision
> (`tests/test_detection.py`); on a 4×4 grid the family detector beats a single
> fixed-template filter and a shape-blind energy detector on distinguishable
> members (detection AUC ≈ 0.68→0.87 vs ≈ 0.58–0.67).
>
> **References.** Valiant 2008 / Cai–Lu 2011 (matchgate-Holant tractability);
> Kasteleyn 1961, FKT (planar perfect-matching Pfaffian). The matched-filter /
> partition-function correspondence is classical; the matchgate-family detector
> packaging is original to this library.

---

## §3. Structural-fingerprint coordinates

The library introduces four coordinates on the affine space of symmetric matchgate signatures that quantify deviation from planar-matchgate tractability. The coordinates are independent (none is determined by the others) and bounded by structural properties of the signature.

### 3.1 🔵 Matchgate rank via Hankel decomposition

> **Setting.** Bravyi 2008 [Br08] introduces *matchgate rank* in the context of fermionic-linear-optics simulability: the minimum number of standard-basis matchgate signatures whose linear combination equals the given signature. Equivalently (for symmetric signatures), the rank of the **Hankel matrix**
> $$H_\sigma[i, j] = \sigma_{i+j}, \quad 0 \leq i, j \leq \lfloor n/2 \rfloor$$
> built from the signature values $\sigma_0, \sigma_1, \ldots, \sigma_n$.
>
> A rank-1 Hankel matrix iff the signature is a single standard matchgate signature; higher rank corresponds to a sum of standard matchgate signatures. Polynomial-time matchgate-tractable counting requires rank-1; rank $r$ admissible signatures contribute $r$ Pfaffian terms in the Holant evaluation, so polynomial time is preserved iff the rank stays bounded.
>
> **Approach.** Compute the Hankel rank via standard linear algebra; report it as the matchgate rank. The implementation also recovers the **minimal linear recurrence** the signature satisfies (when the Hankel matrix is sufficiently square), giving the polynomial-time decomposition into standard pieces.
>
> **What's novel.** The **use as a structural-fingerprint coordinate** for general counting problems, not just quantum-circuit simulability. The Hankel-rank framework is classical; the application to constraint-counting tractability is what differentiates this from Bravyi's quantum context.
>
> **Standard-basis vs basis-aware rank.** What §3.1 computes is the *standard-basis* matchgate rank — counting matchgate components that share the standard basis $\beta = \mathrm{Id}$. The *basis-aware* matchgate rank (each component allowed its own basis) is a different and finer quantity. For symmetric signatures it always satisfies basis-aware $\leq 2$ via the parity-split construction of §3.5; for non-symmetric / general fermionic states (Bravyi 2008) it can be arbitrarily large.
>
> **References.** Bravyi 2008. Berlekamp–Massey for the linear-recurrence recovery.

### 3.2 🟢 Tropical matchgate rank + concavity criterion

> **Setting.** The §3.1 matchgate rank is defined over the standard ring. The tropical (min, +) semiring has no additive inverses; what is the analogue?
>
> **Definition (Tropical matchgate rank).** For a symmetric weighted signature $w = (w_0, w_1, \ldots, w_n) \in (\mathbf{R} \cup \{+\infty\})^{n+1}$, the **tropical matchgate rank** is the minimum number $r$ of tropical-line components $L_k(j) = \alpha_k + \beta_k \cdot j$ (with $\alpha_k, \beta_k \in \mathbf{R}$) such that
> $$w_j = \min_{k=1}^r L_k(j) = \min_{k=1}^r (\alpha_k + \beta_k \cdot j) \quad \text{for all } 0 \leq j \leq n.$$
> If no finite $r$ achieves this, the rank is $+\infty$.
>
> **Theorem (Concavity criterion).** A finite-valued sequence $w$ has finite tropical matchgate rank iff $w$ is **concave** in the discrete piecewise-linear sense: $w_{j+1} - w_j$ is non-increasing in $j$ over the support. When concave, the tropical rank equals the number of distinct slopes in the discrete derivative.
>
> *Proof sketch.* ($\Leftarrow$) A concave sequence decomposes as the lower envelope of its tangent lines, one per slope. ($\Rightarrow$) A min of affine lines is concave; if $w$ is non-concave at some $j_0$ then $w_{j_0} > $ the value any min of lines would give, contradiction.
>
> **Approach.** Implement the decomposition into tangent lines via the convex-hull algorithm on the points $(j, w_j)$. Report `+inf` rank with the diagnostic message "not concave" for non-concave inputs.
>
> **What's novel.** The specific Hankel-rank-analogue for $(\min, +)$ via tropical-line decomposition, the **concavity-iff-finite-rank theorem**, and the runnable implementation. The $+\infty$ rank for non-concave finite sequences is a *correct* mathematical fact, not an implementation failure.
>
> **Where.** `holant_tools/matchgate_rank.py::tropical_matchgate_rank`.

### 3.3 🟢 Field-extension distance

> **Setting.** Cai–Lu's SRP solver returns YES or NO over a specified field $F$. Different choices of $F$ yield different answers: a signature collection might be SRP-feasible over $\mathbf{F}_7$ but not over $\overline{\mathbf{Q}}$ (Cai–Lu §5.1), or feasible over $\mathbf{Q}(\sqrt{2})$ but not $\mathbf{Q}$, or only over the algebraic closure $\overline{\mathbf{Q}}$. **The field choice is part of the dichotomy structure**, but no published coordinate quantifies the field-extension cost.
>
> **Definition (Field-extension distance).** For a signature collection $\mathcal{F}$ admitting an SRP witness $(u, v) \in \overline{\mathbf{Q}}^2$, the **field-extension distance** is
> $$d(\mathcal{F}) = [\,\mathbf{Q}(u, v) : \mathbf{Q}\,]$$
> the degree of the minimal field extension of $\mathbf{Q}$ containing the witness. If no witness exists over $\overline{\mathbf{Q}}$ but one exists over $\mathbf{F}_p$ for some prime $p$, we set $d(\mathcal{F}) = \text{"mod } p \text{ only"}$. If no witness exists over any tried field, $d(\mathcal{F}) = +\infty$ (structural evidence of #P-hardness — though *not* a proof).
>
> **Approach.** Run the SRP solver over $\mathbf{Q}$, $\mathbf{Q}(\sqrt{2})$, …, $\overline{\mathbf{Q}}$, and over $\mathbf{F}_p$ for small primes $p$. Report the minimum extension degree that gives a YES.
>
> **What's novel.** The coordinate itself. To the author's knowledge no comparable measure exists in the Holant / matchgate literature. The contribution is twofold: (i) recognising that field choice is itself a structural coordinate worth quantifying, and (ii) the dispatch over candidate fields.
>
> **Where.** `holant_tools/srp_solver.py::field_extension_distance`, `FieldExtensionDistanceResult`.
>
> **Tropical analogue.** None — the tropical $(\min, +)$ semiring is not a field, so there is no field-extension structure to measure. We document this as a correct finding, not a gap.

### 3.4 🟢 Sub-signature coverage

> **Setting.** A signature might be matchgate-realisable on *most* of its 0/1-pinned restrictions but fail on a few exceptional ones. The "structured exceptions" pattern is common in practice (a scheduling problem might be matchgate-tractable except for a small set of forbidden job-machine pairs). It admits decompositional algorithms (Pfaffian for the bulk + brute-force for the exceptions + combine).
>
> **Definition (Sub-signature coverage).** For a symmetric signature $\sigma$ of arity $n$, the **sub-signature coverage** is
> $$c(\sigma) = \frac{\#\{(i, b) \in \{0, \ldots, n-1\} \times \{0, 1\} : \sigma|_{x_i = b} \text{ is matchgate-realisable}\}}{2n}$$
> i.e., the fraction of single-variable 0/1 pinnings whose restricted signature is itself matchgate-realisable.
>
> **Approach.** For each of the $2n$ pinnings, evaluate the SRP solver on the restricted signature; count the YES answers; divide by $2n$. Multi-signature extension `configuration_coverage(\mathcal{F})` aggregates per-signature coverage to the constraint-set level.
>
> **What's novel.** The coordinate itself. The idea of probing a signature via its 0/1 restrictions is classical (restriction polytopes, partial-assignment counting); the *coverage fraction as a structural coordinate* — i.e., as a number in $[0, 1]$ correlating with practical tractability — is original here.
>
> **Where.** `holant_tools/coverage.py::signature_coverage`, `configuration_coverage`.

### 3.5 🟢 Basis-aware matchgate rank ≤ 2 for symmetric signatures (parity-split decomposition)

> **Setting.** The §3.1 matchgate rank is the *standard-basis* rank — the minimum $r$ such that $\sigma$ is a sum of $r$ standard-basis matchgate signatures, equal to $\lceil \mathrm{rank}(H_\sigma)/2 \rceil$. The **basis-aware** version is the natural Bravyi-style rank for the Holant setting: the minimum $r$ such that
> $$\sigma = \sum_{j=1}^{r} \lambda_j\, \sigma_j^{\mathrm{mg}}$$
> where each $\sigma_j^{\mathrm{mg}}$ is matchgate-realisable on its *own* basis $\beta_j \in \mathcal{M}$ (each component allowed its own basis). For non-symmetric / general fermionic states (Bravyi 2008), basis-aware rank is unbounded — generic states have rank growing with arity. The question for *symmetric* signatures has not been addressed in the published literature.
>
> **Theorem (Parity-split rank-2 decomposition).** *Every symmetric matchgate signature $\sigma$ has basis-aware matchgate rank at most 2, with a decomposition on a common basis.*
>
> *Proof.* If $\sigma \equiv 0$, the rank is 0. If $\sigma$ is matchgate-realisable on some $\beta \in \mathcal{M}$ (Cai–Lu Theorem 2.5), the rank is at most 1. Otherwise, choose any $\beta = \beta(u, v) \in \mathcal{M}$ with $u \neq v$ in the working field — e.g., $\beta = \beta(1, -1)$ over any field of characteristic $\neq 2$. Compute the forward pullback $\tau = \beta \cdot \sigma$ via $\sigma_w \mapsto \tau_w(u, v)$ as in §1.1. Split:
> $$\tau_{\text{even}} = (\tau_0, 0, \tau_2, 0, \tau_4, 0, \ldots), \qquad \tau_{\text{odd}} = (0, \tau_1, 0, \tau_3, 0, \tau_5, \ldots),$$
> so $\tau = \tau_{\text{even}} + \tau_{\text{odd}}$ componentwise. Inverse-pullback each summand back to standard coordinates: $\sigma^{(1)} := \beta^{-1} \cdot \tau_{\text{even}}$, $\sigma^{(2)} := \beta^{-1} \cdot \tau_{\text{odd}}$. By linearity of the pullback, $\sigma = \sigma^{(1)} + \sigma^{(2)}$. By construction, $\sigma^{(1)}$'s pullback under $\beta$ is parity-zero on the odd branch (zero on odd indices), so $\sigma^{(1)}$ is matchgate-realisable on $\beta$ (even-parity branch) by Cai–Lu Theorem 2.5; symmetrically for $\sigma^{(2)}$. Hence $\sigma$ admits a basis-aware rank-2 decomposition on the common basis $\beta$. ☐
>
> **Corollary (Rank exact values).** For symmetric signatures, the basis-aware matchgate rank takes exactly one of three values:
> - **0** iff $\sigma \equiv 0$
> - **1** iff $\sigma$ is matchgate-realisable on some basis (equivalently: the parity-pullback realisability subvariety $\mathcal{B}(\sigma) \subseteq \mathcal{M}$ is non-empty over the working field)
> - **2** otherwise.
>
> This contrasts sharply with the standard-basis matchgate rank (§3.1), which can be arbitrarily large for symmetric signatures of high Hankel rank.
>
> **Worked example (Hankel rank 3, basis-aware rank 2).** Let $\sigma_w = 1 + 2^w + 3^w$ for $w = 0, \ldots, 5$ — a sum of three distinct geometric progressions, with values $\sigma = (3, 6, 14, 36, 98, 276)$. Its standard-basis Hankel matrix has rank 3, so its **standard-basis** matchgate rank (§3.1) is $\lceil 3/2 \rceil = 2$. Furthermore, no basis $\beta \in \mathcal{M}$ makes $\sigma$ individually matchgate (Cai–Lu's individual-realisability check fails because the minimal recurrence has order 3, exceeding the order-2 bound of Form 1/2/3), so the **basis-aware** rank is strictly $> 1$.
>
> Apply the parity-split construction at $\beta = \beta(1, -1)$. The pullback values (computed via $P_\sigma(s_2 + t_2,\, s_2 - t_2)$) are
> $$\tau \;=\; (1299,\, -593,\, 283,\, -137,\, 67,\, -33).$$
> The parity-split is
> $$\tau_{\text{even}} = (1299,\, 0,\, 283,\, 0,\, 67,\, 0), \qquad \tau_{\text{odd}} = (0,\, -593,\, 0,\, -137,\, 0,\, -33).$$
> Inverse-pullback under $\beta = \beta(1, -1)$ (substituting $s_2 = (s + t)/2$, $t_2 = (s - t)/2$ in the corresponding generating polynomials and reading off coefficients) gives
> $$\sigma^{(1)} = (279/2,\, 52,\, 25,\, 25,\, 52,\, 279/2), \qquad \sigma^{(2)} = (-273/2,\, -46,\, -11,\, 11,\, 46,\, 273/2).$$
> A direct check confirms $\sigma^{(1)}_w + \sigma^{(2)}_w = \sigma_w$ at every $w$, and that $\sigma^{(1)}$'s pullback under $\beta(1, -1)$ has zero odd-indexed entries (so $\sigma^{(1)}$ is matchgate on $\beta(1, -1)$, even branch), while $\sigma^{(2)}$'s pullback has zero even-indexed entries (so $\sigma^{(2)}$ is matchgate on $\beta(1, -1)$, odd branch). The basis-aware matchgate rank of $\sigma$ is therefore exactly 2, with the explicit common-basis decomposition above.
>
> **Approach (implementation).** The construction is computationally cheap: one forward pullback $O(n^2)$ + one inverse pullback $O(n^2)$ in sympy. The default basis is $\beta(1, -1)$, falling back to $\beta(0, 1)$ in characteristic 2.
>
> **What's novel.** This appears to be an original observation. Bravyi 2008 introduces matchgate rank for *general* (non-symmetric) fermionic Gaussian states, where the rank is unbounded; the symmetric restriction is not analysed in that line. Cai–Lu 2011 establish the rank-1 (realizability) decision procedure but do not address rank $> 1$. The post-Cai–Lu Holant literature focuses on dichotomy classification (Cai–Xia–Lu), not rank-style structure theorems for symmetric signatures. Whether a senior researcher has informally noticed it without publishing is harder to know — the proof is a 3-line argument once the basis-aware vs standard-basis distinction is made explicit.
>
> **What this insight implies.** The basis-aware rank coordinate is *trivial* for single symmetric signatures (it is bounded by 2, so the "rank" coordinate carries no asymptotic information beyond the 0/1/2 classification). The *interesting* basis-aware rank lives at the **configuration level**: for a collection $\mathcal{F} = \{\sigma_1, \ldots, \sigma_k\}$ jointly decomposed on a *common* basis $\beta$, the configuration-level basis-aware rank also turns out to be in $\{0, 1, 2\}$ (the same parity-split argument applied uniformly), but with a sharper interpretation: rank 1 iff $\mathcal{F}$ is SRP-feasible, rank 2 otherwise. That makes the configuration rank a useful tractability indicator even when each individual signature has rank 2.
>
> **Where.** `holant_tools/matchgate_rank.py::basis_aware_matchgate_rank` (single signature) and `configuration_basis_aware_matchgate_rank` (configuration level), with hand-buildable corruption-detection verifiers (`verify_basis_aware_matchgate_rank_decomposition` and `verify_configuration_basis_aware_matchgate_rank_decomposition`). Shipped in v0.4.0a4.
>
> **References.** Cai–Lu 2011 Theorem 2.5 (the load-bearing tool). Bravyi 2008 (matchgate rank for general fermionic states; for context). The parity-pullback construction §1.1 of this document (the forward direction that the proof inverts).

---

## §4. Encoding-level results

The matchgate-rank coordinate (§3.1) gives a structural complexity measure on each individual signature. Combinatorial problems are constraint *networks* — collections of signatures connected by shared variables — and the structural complexity of the *network* depends on the *encoding*. This section records mathematical results about how specific encoding choices affect matchgate rank.

### 4.1 🟢 Time-slot encoding as a rank-collapsing rewrite

> **Setting.** Consider a scheduling problem with $n$ jobs to be assigned to a machine of capacity $K$. The natural "monolithic" encoding uses $n$ Boolean variables $x_1, \ldots, x_n$ and one constraint $\mathrm{AT\_MOST\_}K(x_1, \ldots, x_n)$, which is the symmetric signature $[1, 1, 1, \ldots, 1, 0, 0, \ldots, 0]$ of arity $n$ (the first $K+1$ entries are 1, the rest 0).
>
> **Proposition (Matchgate rank of $\mathrm{AT\_MOST\_}K$).** The matchgate rank of the symmetric $\mathrm{AT\_MOST\_}K$ signature on $n \geq 2K+1$ variables is exactly $\lceil K/2 \rceil + 1$.
>
> *Proof sketch.* The Hankel matrix of $[1^{K+1}, 0^{n-K}]$ has the block-block structure where the top-left $(K+1) \times (K+1)$ submatrix is all 1s and the rest is 0. Its rank equals 1 (the all-1s block) plus the rank contribution from the boundary, which is $\lceil K/2 \rceil$. (Full derivation in `examples/07-structural-fingerprint/`.)
>
> The classical scheduling refinement is the **time-slot encoding**: introduce $K$ slot indicators per variable and split the $\mathrm{AT\_MOST\_}K$ into $K$ copies of $\mathrm{AT\_MOST\_}1$ (per slot) plus $n$ copies of $\mathrm{AT\_MOST\_}1$ (per variable) plus $n$ linking constraints $x_i = \mathrm{OR}(m_{i,*})$. Each individual constraint is rank 1 (or rank-2 for the linking).
>
> **Proposition (Rank collapse).** Under the time-slot rewrite, every individual signature has matchgate rank $\leq 2$. The *aggregate* matchgate rank of the constraint network reduces from $\Theta(K)$ (monolithic) to $O(1)$ (time-slot).
>
> **What's novel.** The **identification of the classical time-indexed scheduling refinement as a matchgate-rank-collapsing rewrite via the framework of §3.1**. The empirical demonstration on the HPC2N parallel-workload archive showed a **28-orders-of-magnitude reduction** in the Holant evaluation cost — the structural-fingerprint coordinates *predicted* the win.
>
> **References.** Pinedo, "Scheduling: Theory, Algorithms, and Systems" (the classical refinement). Our contribution is the matchgate-rank analysis.

### 4.2 🟢 NAND-signature compilation of precedence and exclusion

> **Setting.** Real scheduling problems include precedence constraints ("job A finishes before job B starts") and same-machine exclusions ("jobs A and B cannot share a machine"). These are *pair-relations*, not per-slot signatures, and don't fit the bipartite-assignment-with-capacity skeleton of §4.1 directly.
>
> **Approach.** Compile each precedence pair $(A, B)$ into NAND signatures on slot-order variables. For each slot pair $(s_A, s_B)$ with $s_B \leq s_A$ (i.e., $B$ scheduled at or before $A$ — a violation), introduce a NAND constraint on the indicator variables for "job A in slot $s_A$" and "job B in slot $s_B$":
> $$\mathrm{NAND}(x_{A,s_A}, x_{B,s_B}) = 1 \iff \neg(x_{A,s_A} \wedge x_{B,s_B}).$$
> The NAND signature is $[1, 1, 1, 0]$ in symmetric notation (arity 2: returns 1 unless both inputs are 1). Same-machine exclusion compiles analogously: for each machine $m$, NAND on $(x_{A,m}, x_{B,m})$.
>
> **Proposition.** The NAND signature has matchgate rank 1.
>
> *Proof.* Its Hankel matrix is $[[1, 1], [1, 0]]$, which has rank 2 — but as a *symmetric* arity-2 signature it factors as a tensor product of two unary signatures, giving matchgate rank 1 in the standard-basis decomposition. (Equivalent to the standard observation that $\mathrm{NAND} = \neg \mathrm{AND}$ is realised by a single matchgate.)
>
> **What's novel.** The **compilation of pair-relations to NAND signatures within the time-slot framework**, preserving polynomial-time counting tractability. The analogous *weighted* (optimisation) path is research-grade: combinatorial-on-pairs constraints in the (min, +) semiring don't admit the same clean reduction and are explicitly out of scope.
>
> **Where.** `holant_tools/scheduling.py::compile_to_holant_time_slot` (precedence + exclusion logic).

---

## §5. Holant variants

### 5.1 🟢 Holant^c chart-aware infeasibility finding

> **Setting.** Holant^c is the Holant problem class parametrised by signature collection $\mathcal{F}$ where the two pinning unary signatures $\delta_0 = (1, 0)$ and $\delta_1 = (0, 1)$ are *freely available*. Operationally, $\mathrm{Holant}^c(\mathcal{F})$ allows any variable to be clamped to 0 or 1 without enlarging $\mathcal{F}$. Cai–Lu–Xia dichotomy results show $\mathrm{Holant}^c(\mathcal{F})$ is #P-hard for almost all $\mathcal{F}$. The *basis-geometry view* of this fact (the **why**) is less explicit in the literature.
>
> **Setup.** For matchgate-realisability of $\mathcal{F} \cup \{\delta_0, \delta_1\}$, the SRP solver must find a basis $\beta \in \mathcal{M}$ on which every $\sigma \in \mathcal{F}$ and both $\delta_0, \delta_1$ are simultaneously realisable.
>
> **Proposition (Holant^c chart-1 infeasibility).** On the primary chart $\beta(u, v) = [[1, u], [1, v]]$ from §1.1, the pullback of $\delta_0 = (1, 0)$ is $\tau = (1, 1)$ — *constant*, with no zero entries, hence infeasible for both parity branches (even-branch requires $\tau_1 = 0$; odd-branch requires $\tau_0 = 0$; neither holds).
>
> *Proof.* $P_{\delta_0}(s, t) = 1 \cdot s + 0 \cdot t = s$. Under the substitution $s \mapsto s_2 + t_2$ (the first column of $\beta(u, v)$ is $(1, 1)^T$, which is the coefficient of $s$), the pullback is $P_\tau(s_2, t_2) = s_2 + t_2$. Reading off coefficients: $\tau_0 = 1$, $\tau_1 = 1$. Neither vanishes.
>
> **Proposition (Holant^c chart-2 infeasibility).** Symmetrically, on the secondary chart $\beta_2(u, v) = [[u, 1], [v, 1]]$ from §1.2, the pullback of $\delta_1 = (0, 1)$ is $\tau = (1, 1)$ — also infeasible.
>
> **Corollary.** In the current 2-chart system of $\mathcal{M}$, Holant^c is **provably infeasible** for any signature collection $\mathcal{F}$: $\delta_0$ fails on chart 1 and $\delta_1$ fails on chart 2; no chart supports both pinning unaries simultaneously.
>
> **Geometric explanation.** The identity basis $\mathrm{Id} = [[1, 0], [0, 1]]$, which *would* make $\{\delta_0, \delta_1\}$ simultaneously realisable, lies in neither chart: chart 1 forces the first column to be $(1, 1)^T$; chart 2 forces the second column to be $(1, 1)^T$. The identity basis is the limit point where one chart degenerates into the other.
>
> **What's novel.** The chart-pair-explicit constructive finding, exposed by the runnable SRP solver. The Cai–Lu–Xia dichotomy result is prior; the basis-geometry view of *why* it holds in the current chart system is, to our knowledge, sharper here than in the published literature. v0.4.0a7 adds the identity-basis chart as §5.2 below, flipping the proposition into a positive feasibility result for identity-realisable $\mathcal{F}$.
>
> **Where.** `holant_tools/srp_solver.py::_holant_c_unary_subvariety`, `srp_solve_holant_c`, `srp_solve_holant_c_multi_chart`. Shipped in v0.3.0a3; extended to the identity chart in v0.4.0a7.

### 5.2 🟢 The missing locus of $\mathcal{M}$ is a single point — the identity chart resolves Holant^c (v0.4.0a7)

> **Setting.** §5.1 documents that Holant^c is provably infeasible across the 2-chart cover (primary + secondary): no basis in those charts supports both $\delta_0$ and $\delta_1$. The natural follow-up is "extend the chart cover" — but how much of $\mathcal{M}$ is the 2-chart cover actually missing?
>
> **Proposition (missing locus = single point).** The 2-chart cover of $\mathcal{M} = \mathrm{GL}_2 / {\sim}$ misses *exactly* the single equivalence class of the identity basis $\mathrm{Id} = [[1, 0], [0, 1]]$. There is **no missing 1-dim stratum**.
>
> *Proof sketch.* A general basis in $\mathcal{M}$ has both rows non-zero; after row-rescaling each row to make its leading non-zero entry $1$, each row has one of two normalised forms: $(1, x)$ (if its first entry was non-zero) or $(0, 1)$ (if its first entry was zero, in which case the second must be non-zero for invertibility).
>
> - **Both rows of form $(1, *)$**: primary chart $[[1, u], [1, v]]$, with $u \neq v$ for invertibility.
> - **Both rows of form $(*, 1)$** after a symmetric normalisation: secondary chart $[[u, 1], [v, 1]]$.
> - **One row of form $(1, x)$, one of form $(0, 1)$**: $\beta = [[1, x], [0, 1]]$ for some $x \in F$ (or, after row swap, $[[0, 1], [1, x]]$).
>
> The third case looks like a 1-dim stratum, but for $x \neq 0$ it is equivalent under row-rescaling and row-swap to a *secondary*-chart basis: row-swapping $[[1, x], [0, 1]]$ gives $[[0, 1], [1, x]]$, and then rescaling the second row by $1/x$ gives $[[0, 1], [1/x, 1]]$ — which is secondary at $(u, v) = (0, 1/x)$. Symmetrically, $[[1, 0], [y, 1]]$ for $y \neq 0$ is equivalent under row-rescaling to a *primary*-chart basis. The two "off-stratum" forms therefore add no genuinely new points to $\mathcal{M}$ except at $x = 0$ (respectively $y = 0$), where both collapse to identity.
>
> So the only point of $\mathcal{M}$ not in the 2-chart cover is $[\mathrm{Id}]$ itself. The missing locus is a *single point*, not a 1-dim stratum as one might naively guess. $\square$
>
> **The identity chart.** Treat the singleton $\{[\mathrm{Id}]\}$ as a degenerate "chart" of $\mathcal{M}$. At the identity basis the pullback is the identity map: $\tau = \sigma$. A signature is therefore *identity-realisable* iff $\sigma$ itself already has parity-zero structure on some branch — either $\sigma_k = 0$ for all odd $k$ (even branch) or $\sigma_k = 0$ for all even $k$ (odd branch). The SRP intersection on the identity chart is degenerate: there are no chart parameters to constrain, so each signature picks its own parity branch independently, and feasibility reduces to "every $\sigma \in \mathcal{F}$ is identity-realisable on at least one branch."
>
> **Holant^c becomes positive at identity.** Both pinning unaries are identity-realisable on different branches: $\delta_0 = (1, 0)$ has odd-index entry $\sigma_1 = 0$ (even branch ✓); $\delta_1 = (0, 1)$ has even-index entry $\sigma_0 = 0$ (odd branch ✓). So Holant^c$(\mathcal{F})$ at the identity chart is feasible iff every $\sigma \in \mathcal{F}$ is identity-realisable. The §5.1 corollary's "provably infeasible for any $\mathcal{F}$" was specific to the 2-chart cover; v0.4.0a7's identity chart gives positive feasibility for the identity-realisable sub-family.
>
> **Worked example.** $\mathcal{F} = \{\mathrm{EQ}_2\}$ where $\mathrm{EQ}_2 = (1, 0, 1)$. Holant^c$(\mathcal{F})$:
>
> - Primary: $\delta_0$ pulls back to $\tau = (1, 1)$ — infeasible. ✗
> - Secondary: $\delta_1$ pulls back to $\tau = (1, 1)$ — infeasible. ✗
> - Identity: $\mathrm{EQ}_2$ has $\sigma_1 = 0$ (even branch ✓); $\delta_0$ has $\sigma_1 = 0$ (even branch ✓); $\delta_1$ has $\sigma_0 = 0$ (odd branch ✓). All three independently identity-realisable. **Feasible.** ✓
>
> By contrast, $\mathcal{F} = \{\mathrm{OR}_3\}$ with $\mathrm{OR}_3 = (0, 1, 1, 1)$ remains Holant^c-infeasible across all three charts: neither parity branch of $\mathrm{OR}_3$ is all-zero ($\sigma_1 = \sigma_3 = 1$ on even branch; $\sigma_2 = 1$ on odd branch), so $\mathrm{OR}_3$ is not identity-realisable.
>
> **What's novel.** Two pieces:
>
> 1. The "missing locus is a single point, not a 1-dim stratum" observation. The §5.1 doc previously left this open ("a measure-zero edge case"); v0.4.0a7 sharpens it to "exactly the identity equivalence class." The row-rescaling argument is elementary but, to our knowledge, not stated cleanly in the published Cai–Lu literature.
>
> 2. The identity chart as a *positive* feasibility primitive for Holant^c. The existing literature treats Holant^c as the hard variant where most $\mathcal{F}$ are #P-hard; the "identity-realisable $\mathcal{F}$" sub-family is precisely the locus where the matchgate route is available even for Holant^c.
>
> **Honest scope.** The identity chart is zero-dimensional — a single point, not a parameterised family. Realisability there is a strictly stronger condition than in primary/secondary (every $\sigma$ must already have parity-zero structure as-given). For $\mathcal{F}$ that are matchgate on a non-trivial basis but not on identity (e.g., $\mathrm{OR}_3$, which is matchgate on $(u, v) = (\phi, -1/\phi)$ for $\phi$ the golden ratio but not on Id), the multi-chart Holant^c still reports infeasible — correctly, since $\delta_0$ and $\delta_1$ cannot be simultaneously matchgate on any non-identity basis.
>
> **Where.** `holant_tools/realizability.py::_pullback_tau` (chart="identity" branch), `realizability_subvariety` (chart="identity"), `holant_tools/intersection.py::intersect_subvarieties` (identity-chart special case), `holant_tools/srp_solver.py::srp_solve_holant_c_multi_chart` and `srp_solve_multi_chart` (now try identity as third chart). Shipped in v0.4.0a7.
>
> **References.** Cai–Lu 2011 (the 2-chart basis-manifold setup, against which v0.4.0a7's identity chart is the natural completion). Cai–Lu–Xia (Holant^c dichotomy, against which v0.4.0a7 gives the positive sub-family).

---

## §6. What this list does *not* claim

We do **not** claim originality for:

- The matchgate framework itself; the Holant problem; Valiant's Holant Theorem; the FKT theorem; the Pfaffian-perfect-matching identity; Kasteleyn orientations as a theoretical object; the Cai–Lu basis manifold $\mathcal{M}$; the **#P-hardness dichotomy** for Holant (decades of work by Cai, Lu, Xia, Guo, Williams and collaborators).
- Tropical algebraic geometry; tropical Pfaffians; the $(\min, +)$ semiring; tropical Plücker coordinates.
- Bravyi's matchgate-rank concept; the Hankel-rank framework.
- Time-indexed scheduling formulations in classical OR (the empirical practice; our contribution is the matchgate-rank *analysis* of why they work).

We **do not yet know** whether the closed-form $n$-term augmented-Pfaffian identity in §1.5 is published elsewhere. Our search examined Valiant 2008, Cai–Lu 2011 §4, and Cai–Choudhary 2007; please open an issue with a citation if you have one.

---

## §7. References

### Cited literature

- **[CL11]** Cai, J.-Y. and Lu, P. (2011). *Holographic algorithms: from art to science.* J. Comput. Syst. Sci. 77(1), 41–61.
- **[Val08]** Valiant, L. G. (2008). *Holographic algorithms.* SIAM J. Comput. 37(5), 1565–1594.
- **[Val02]** Valiant, L. G. (2002). *Quantum circuits that can be simulated classically in polynomial time.* SIAM J. Comput. 31(4).
- **[Br08]** Bravyi, S. (2008). *Lagrangian representation for fermionic linear optics.* Quantum Inf. Comput. 5(3).
- **[MS15]** Maclagan, D. and Sturmfels, B. (2015). *Introduction to tropical geometry.* AMS Graduate Studies in Mathematics, vol. 161.
- **[PS04]** Pachter, L. and Sturmfels, B. (2004). *Tropical geometry of statistical models.* PNAS 101(46).
- **[GL99]** Galluccio, A. and Loebl, M. (1999). *On the theory of Pfaffian orientations.* Electron. J. Combin. 6.
- **[Te00]** Tesler, G. (2000). *Matchings in graphs on non-orientable surfaces.* J. Combin. Theory Ser. B 78(2).
- **[Ka61]** Kasteleyn, P. W. (1961). *The statistics of dimers on a lattice.* Physica 27(12).
- **[CC07]** Cai, J.-Y. and Choudhary, V. (2007). *Some results on matchgates and holographic algorithms.* Int. J. Software and Informatics 1(1).

A fuller reference list lives in [`holant-tools-theory.md`](holant-tools-theory.md).

### How to cite this library

```bibtex
@software{holant_tools,
  author  = {Chalk, Edward},
  title   = {holant-tools: decision procedures for matchgate-Holant tractability},
  year    = {2026},
  url     = {https://github.com/pcoz/holant-tools},
  version = {0.4.0a2},
}
```

When citing a specific mathematical technique, please cite the section number alongside — e.g., *"(holant-tools §1.5, v0.4.0a0)"*.

### See also

- [`README.md`](../README.md) — project landing page.
- [`programmers-guide.md`](programmers-guide.md) — working-programmer's API tour (companion to this doc).
- [`holant-tools-theory.md`](holant-tools-theory.md) — extended mathematical write-up of the SRP procedure.
- [`holant-tools-applications.md`](holant-tools-applications.md) — domain-by-domain application catalogue.
- [`../CHANGELOG.md`](../CHANGELOG.md) — release notes per version.
