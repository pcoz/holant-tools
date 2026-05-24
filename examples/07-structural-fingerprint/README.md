# Structural fingerprint coordinates — extending the matchgate route to wider scheduling

A worked demonstration of **four techniques** introduced in v0.1.5 that
extend the polynomial-time matchgate route well beyond the planar-matchgate
corner shown in example 06.

This example is for scheduling practitioners who hit the wall in example 06
("our compatibility graph is non-planar / our capacity > 1 / our constraints
need a modulus") and want to know what v0.1.5 actually lets them do.

## Why this matters for real scheduling

Example 06's matchgate corner — planar compatibility, capacity 1, individual
matchgate-realisability — covers a small slice of real-world scheduling.
The vast majority of practical instances violate at least one of those
conditions:

- **Shared resources with capacity > 1** (a machine with $k$ parallel slots,
  a network link with $k$ channels, a meeting room with capacity $c$, an
  HPC node with $c$ cores). Constraint signature: `AT_MOST_k_n` at arity
  $n \geq 4$, which sits one matchgate-rank step **outside** the matchgate
  corner.
- **Counting under specific cyclic structure** (assignments that count
  modulo a small prime $p$ for reasons of structural symmetry — the
  Cai-Lu §5.1 mod-7 phenomenon is the canonical case).
- **Largely-regular problems with few structured exceptions** (most jobs
  obey a uniform constraint; a small number are special-cased).

The four techniques below convert each of these "outside the corner" cases
into a quantitative coordinate, and (for the rank and genus coordinates) a
polynomial-time evaluation route at a multiplicative cost.

## The four techniques (v0.1.5 contribution)

### Technique 1: Hankel-rank matchgate decomposition

**What it is.** Given an arbitrary symmetric signature $\sigma$, compute
the rank of its Hankel matrix $H[i, j] = \sigma_{i + j}$. By Kronecker's
theorem, the Hankel rank equals the order of the minimal linear recurrence
satisfied by $\sigma$. Each matchgate component contributes at most 2 to
that order. Therefore

$$\text{matchgate rank}(\sigma) = \lceil \text{Hankel rank} / 2 \rceil.$$

The decomposition is then: factor the characteristic polynomial of the
recurrence, take the distinct roots $\xi_1, \ldots, \xi_k$, solve the
Vandermonde system for the coefficients, pair the roots into matchgate
components (each component = 2 roots = a Cai-Lu Form-1 sum-of-two-
exponentials).

**Implementation.** `matchgate_rank(sig)`.

**Value for scheduling.** This is the technique that converts "capacity > 1
is outside the matchgate corner" into "capacity > 1 is matchgate rank 2,
poly-time evaluable at $\times 2$ cost." The arity-4 jump for capacity /
threshold constraints is a structural fact about the constraint family, not
a wall.

### Technique 2: Sum-of-Pfaffians Holant evaluation

**What it is.** By multilinearity of the Holant in per-vertex signatures,
a configuration with signatures $\sigma_v$ of matchgate rank $r_v$ has

$$\text{Holant}(\Omega) = \sum_{(j_1, \ldots, j_V)} \left(\prod_v \lambda_{v, j_v}\right) \cdot \text{Holant}(\Omega_{j_1, \ldots, j_V})$$

where each term-network $\Omega_{j_1, \ldots, j_V}$ is a planar matchgate
network (each per-vertex signature replaced by one of its $r_v$ matchgate
components), evaluable by FKT Pfaffian. Total: $\prod_v r_v$ Pfaffians.

**Implementation.** `holant_sum_of_pfaffians(terms)` and
`holant_sum_of_genus_g(terms, genus)` for the genus-$g$ extension.

**Value for scheduling.** A scheduling instance with $V$ rank-2 capacity
constraints has Holant cost $2^V \cdot \text{poly}(n)$. For HPC clusters
where the number of capacity-2 (or higher) shared resources is bounded
by $O(\log n)$, the cost remains polynomial. This is **the** practical
extension that makes capacity > 1 scheduling tractable via the matchgate
route.

### Technique 3: Field-extension distance as output coordinate

**What it is.** v0.2's `srp_solve(signatures, modulus=p)` decides SRP
feasibility over a specific field. The Cai-Lu §5.1 mod-7 phenomenon shows
that the *minimum* prime $p$ where SRP becomes feasible is itself a
structural invariant of the configuration. v0.1.5's
`field_extension_distance` iterates over Q-bar and ascending primes,
returning the first feasible field.

**Implementation.** `field_extension_distance(signatures)`.

**Value for scheduling.** Cyclic / modular structure shows up in real
scheduling — round-robin shifts, periodic deadlines, modular precedence
chains. Configurations that fail SRP over $\overline{\mathbf{Q}}$ may
become feasible at a specific prime $p$. The field-extension distance
makes this prime an output of the analysis, not a hand-picked solver
parameter. Counting modulo $p$ then becomes a single Pfaffian-time call.

### Technique 4: Sub-signature projection coverage

**What it is.** For each symmetric arity-$n$ signature $\sigma$, enumerate
all $\binom{n + 2}{2}$ restriction patterns $(n_0, n_1)$ (fix $n_0$
variables to 0, $n_1$ to 1). Check each restricted signature for
individual matchgate-realisability (Cai-Lu Theorem 2.5). Coverage =
fraction realisable.

**Implementation.** `signature_coverage(sig)` and `configuration_coverage(sigs)`.

**Value for scheduling.** Real scheduling instances are built
*compositionally* — most constraints are uniform (the matchgate-friendly
bulk); a few are special-cased (the structured exceptions). Coverage
quantifies this split. A signature with coverage close to 1 is
"matchgate almost everywhere" — the exceptions are explicit and few in
number, suggesting a hybrid algorithm: brute-force on the few exceptions
($O(2^h)$ for $h$ exceptional restrictions) + SRP-Pfaffian on the
realisable bulk.

## Cost factorisation

The four coordinates compose multiplicatively:

```
T <= (prod_v r_v) * 4^g * O(p^d) * 2^{(1-c) V} * poly(n)
```

where $r_v$ is rank-i, $g$ is genus, $p$ is field-extension distance, $c$
is coverage. Each factor a structured penalty over the planar-matchgate
base case ($r = 1, g = 0, p = \mathrm{char}\ 0, c = 1$, giving $T \leq \text{poly}(n)$).

For scheduling: polynomial cost when each coordinate is bounded —
which is the structural-bound hypothesis for natural scheduling families.

## Wider scheduling scope: concrete value statements

The four techniques together extend the polynomial-time matchgate route as
follows. Each row is a *practically important* scheduling case previously
outside the matchgate corner, now reachable via a specific v0.1.5 technique:

| Scheduling case | Example 06 reach | v0.1.5 technique | New evaluation cost |
|---|---|---|---|
| Capacity-2 shared resource | ❌ (capacity > 1 outside corner) | Technique 1 + 2 | $2 \cdot \text{poly}(n)$ per such constraint |
| Capacity-$k$ shared resource | ❌ | Technique 1 + 2 | $\lceil k/2 \rceil \cdot \text{poly}(n)$ per constraint |
| Round-robin / modular precedence | ❌ (mod-$p$ structure mistaken for hard) | Technique 3 | $O(p^d) \cdot \text{poly}(n)$ for the cyclic prime $p$ |
| Bulk-uniform + few exceptions | ❌ (one bad constraint kills all) | Technique 4 + hybrid | $2^h \cdot \text{poly}(n)$ for $h$ exceptions |
| Non-planar but bounded genus | ✓ partial (v0.3-alpha) | Galluccio-Loebl genus-$g$ | $4^g \cdot \text{poly}(n)$ |

**The concrete value.** Consider an HPC cluster with $N$ jobs, $M$ machines
of capacity $c \in \{1, 2, 4, 8\}$, and uniform-with-exceptions constraint
structure. Example 06's matchgate corner handles only the $c = 1$,
planar-compatibility, no-exceptions case — that is $\ll 1\%$ of practical
instances.

With the v0.1.5 techniques, the *same Pfaffian-based polynomial-time route*
extends to:

- **Any constant capacity $c$** at the cost $\lceil c/2 \rceil \cdot \text{poly}(n)$.
- **Modular scheduling** (round-robin patterns, periodic constraints) at
  the cost $O(p^d) \cdot \text{poly}(n)$.
- **Bulk-uniform configurations** with $h$ exceptional constraints at
  cost $2^h \cdot \text{poly}(n)$.
- **Genus-$g$ embeddings** at cost $4^g \cdot \text{poly}(n)$.

For instances where these factors compose to a polynomial — typical of
naturally-occurring schedules built from a bounded library of constraint
primitives — *exact polynomial-time counting* of valid schedules becomes
available. That includes counting deadlock-free assignments, expected
makespan exact summation, deterministic load-balance verification, and
similar problems that were previously approximated or sampled.

The Cai-Lu §5.1 mod-7 phenomenon is reproduced as a reference landmark:
`field_extension_distance({EQ_2, OR_3}) = 7`, with witness
$(u, v) = (2, 3) \in \mathbf{F}_7$. Same prime, same witness, but now
returned as an output coordinate rather than a hand-picked solver argument.

## Files

| File | What it shows |
|---|---|
| `four_coordinate_fingerprint.py` | Five parts: (1) structural-fingerprint table over a scheduling primitive library; (2) explicit matchgate-rank decomposition of a rank-2 signature into two Form-1 components with concrete roots; (3) `holant_sum_of_pfaffians` evaluating a network whose per-vertex signatures have matchgate rank 2; (4) Cai-Lu mod-7 reference for field-extension distance; (5) sub-signature coverage as a structural fingerprint on a globally-non-realisable signature. |

## Run

```bash
python examples/07-structural-fingerprint/four_coordinate_fingerprint.py
```

## Reading

After running, the cleanest empirical signal is:

- **AT_MOST_2_3** = `(1, 1, 1, 0)`: rank 1, coverage 1.000. *In the matchgate corner.*
- **AT_MOST_2_4** = `(1, 1, 1, 0, 0)`: rank 2, coverage 0.933. *One coordinate-step outside.*
- **AT_MOST_3_5** = `(1, 1, 1, 1, 0, 0)`: rank 2, coverage 0.905. *Same one step.*

As a capacity / threshold constraint widens to cover more resources, the
signature crosses out of the matchgate corner — but only by *one* rank
step, and the sum-of-Pfaffians evaluator handles it with a $\times 2$
cost factor. The matchgate world is not a hard boundary; it is a base
case with structured deviations measured by the coordinates.

## Honest gaps

- **Per-signature coverage, not network coverage.** The coverage coordinate
  is computed per signature; a network-level coverage that respects
  shared variables is a follow-up.
- **The single-chart limitation.** SRP solver uses one chart of the basis
  manifold $\mathcal{M}$; some configurations report "exceeds_max" for
  field-extension distance because their realising basis is outside the
  chart. The matchgate-rank and coverage coordinates are chart-independent
  and unaffected.
- **The explicit matchgate-component decomposition (Part 2)** uses signatures
  with enough data to recover the minimal recurrence uniquely. For shorter
  signatures, the rank is still well-defined but the decomposition is
  underdetermined.
