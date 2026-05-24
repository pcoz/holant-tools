# Counting CSPs

Worked examples of counting constraint satisfaction problems that admit holographic-algorithm routes via matchgate signatures. These are the canonical demonstrations of `holant-tools`' core use case.

## Files

| File | Problem | Source |
|---|---|---|
| `cai_lu_5_1_mod7_3cnf.json` | $\#_7 \mathrm{Pl}\text{-}\mathrm{Rtw}\text{-}\mathrm{Mon}\text{-}3\mathrm{CNF}$ | Cai-Lu 2011 §5.1 |
| `cai_lu_5_2_vertex_cover.json` | $\#_7 \mathrm{Pl}\text{-}k/2\text{-}\mathrm{Bip}\text{-}\mathrm{VC}$ ($k=3$) | Cai-Lu 2011 §5.2 |
| `pl_3_nae_sat.json` | $\#\mathrm{Pl}\text{-}3\text{-}\mathrm{NAE}\text{-}\mathrm{SAT}$ | Cai-Lu 2011 §6.1 |
| `eq_2_alone.json` | Single signature (tutorial) | — |
| `eq_4_arity_4.json` | EQ on 4 inputs (arity-4 path) | — |

## 1. `cai_lu_5_1_mod7_3cnf.json` — counting mod-7 Pl-Rtw-Mon-3CNF

The canonical published example. Two signatures: $\mathrm{EQ}_2 = [1, 0, 1]$ for the variable side, $\mathrm{OR}_3 = [0, 1, 1, 1]$ for the clause side. Together they encode the planar, read-twice, monotone 3-CNF counting problem modulo 7.

```bash
$ holant solve examples/01-counting-csps/cai_lu_5_1_mod7_3cnf.json --modulus 7
SRP: FEASIBLE
  Witness basis: u = 2, v = 3
  Branch combination: [even, even]
```

The same problem is **infeasible over $\overline{\mathbf{Q}}$**:

```bash
$ holant solve examples/01-counting-csps/cai_lu_5_1_mod7_3cnf.json
SRP: INFEASIBLE
```

The mod-7 specificity is the "$\#_7$" in the problem name — it falls out of the algorithm, not a configuration choice. The condition $(1+v)^3 = 1$ on the even-parity branch requires $1+v$ to be a primitive cube root of unity, which exists in $\mathbf{F}_p$ iff $p \mid 2^3 - 1 = 7$.

## 2. `cai_lu_5_2_vertex_cover.json` — vertex cover counting

Cai-Lu 2011 §5.2 establishes $\#_7\mathrm{Pl}\text{-}k/2\text{-}\mathrm{Bip}\text{-}\mathrm{VC}$ for $k = 3$: counting vertex covers of $(k, 2)$-regular bipartite planar graphs modulo $2^k - 1 = 7$.

Signatures: $\mathrm{VC}_2 = [2, 1, 1]$ (recognizer, the vertex-cover predicate for degree-2 vertices), $\mathrm{OR}_3 = [0, 1, 1, 1]$ (generator, "this vertex is in the cover or not, but we need coverage").

```bash
$ holant solve examples/01-counting-csps/cai_lu_5_2_vertex_cover.json --modulus 7
SRP: FEASIBLE
  Witness basis: u = 5, v = 0
```

This family is matchgate-realisable on a wider range of fields than `#_7 3-CNF` — most small primes work, with $v = 0$ in each case.

## 3. `pl_3_nae_sat.json` — Not-All-Equal 3-SAT (planar)

Cai-Lu 2011 §6.1 discusses $\#\mathrm{Pl}\text{-}3\text{-}\mathrm{NAE}\text{-}\mathrm{SAT}$: counting satisfying assignments to planar 3-NAE-SAT formulae (where each clause is satisfied iff its three literals are **not all equal**).

Signatures: $\mathrm{NAE}_3 = [0, 1, 1, 0]$ (clause side — the NAE constraint on 3 variables), $\mathrm{EQ}_3 = [1, 0, 0, 1]$ (variable side — equality on the 3 occurrences of each variable in a read-thrice instance).

```bash
$ holant solve examples/01-counting-csps/pl_3_nae_sat.json
SRP: FEASIBLE
  Witness basis: u = 1, v = -1
```

This one is feasible **over $\overline{\mathbf{Q}}$** itself — no finite-field magic needed. The witness $(u, v) = (1, -1)$ gives a basis in standard rational coordinates, which then yields the polynomial-time holographic algorithm for $\#\mathrm{Pl}\text{-}3\text{-}\mathrm{NAE}\text{-}\mathrm{SAT}$.

## 4. `eq_2_alone.json` — single signature (tutorial)

Just $\mathrm{EQ}_2 = [1, 0, 1]$ on its own. Useful for understanding what a "trivially feasible" SRP looks like — any individually realizable signature has a feasible SRP when paired with no other signatures.

```bash
$ holant solve examples/01-counting-csps/eq_2_alone.json
SRP: FEASIBLE
  Witness basis: u = -1, v = 1
```

The realizability subvariety $B(\mathrm{EQ}_2)$ has the even-parity branch $uv + 1 = 0$ (a hyperbola in $\mathcal{M}$) and the odd-parity branch $u^2 + 1 = v^2 + 1 = 0$ (complex points). The witness $(-1, 1)$ lies on the even-parity branch.

## 5. `eq_4_arity_4.json` — exercise the arity-4 code path

$\mathrm{EQ}_4 = [1, 0, 0, 0, 1]$ — arity-4 symmetric. Exercises the arity-4 matchgate-identity logic on both parity branches. Since $\mathrm{EQ}_4$ is symmetric, the odd-parity matchgate identity is vacuous (it imposes no constraint on symmetric inputs); the even-parity matchgate identity reduces to $(u^2 - v^2)^2 = 0$, requiring $u = \pm v$.

```bash
$ holant solve examples/01-counting-csps/eq_4_arity_4.json
SRP: FEASIBLE
  Witness basis: u = -1, v = 1
```

Combined with the parity equations $u^3 v + 1 = 0$ and $uv^3 + 1 = 0$, this pins the witness at $u = -v$ with $u^4 = 1$, giving $(u, v) = (\pm 1, \mp 1)$ over $\overline{\mathbf{Q}}$.

## More

See `../README.md` for the index of all examples and the [holant-tools-applications.md](../../docs/holant-tools-applications.md) document for the broader context: where Holant problems appear in computer science, quantum computing, statistical mechanics, and combinatorics.
