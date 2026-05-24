# examples

Worked examples for `holant-tools`. Each file is a JSON list of symmetric matchgate signatures, plus a brief walkthrough below.

JSON format:

```json
[
  {"values": [1, 0, 1], "kind": "recognizer", "name": "EQ_2"},
  ...
]
```

- `values`: signature entries by Hamming weight (length = arity + 1).
- `kind`: `"recognizer"` or `"generator"`.
- `name`: optional display name.

## 01 — Cai-Lu §5.1: `#_7 Pl-Rtw-Mon-3CNF`

`01_cai_lu_5_1.json` — the canonical worked example. Two signatures: `EQ_2 = [1, 0, 1]` and `OR_3 = [0, 1, 1, 1]`.

```bash
$ holant solve examples/01_cai_lu_5_1.json --modulus 7
SRP: FEASIBLE
  Witness basis: u = 2, v = 3
  Branch combination: [even, even]
```

The same problem is **infeasible over the algebraic closure of $\mathbf{Q}$**:

```bash
$ holant solve examples/01_cai_lu_5_1.json
SRP: INFEASIBLE
```

The mod-7 specificity is the "$\#_7$" in `#_7 Pl-Rtw-Mon-3CNF` — Cai-Lu (2011, Theorem 5.1) showed the modulus must divide $2^k - 1$ for `k`-CNF. For $k = 3$, $2^3 - 1 = 7$.

## 02 — A single signature

`02_eq_2_alone.json` — `EQ_2 = [1, 0, 1]` by itself. The realizability subvariety has the even-parity branch $uv + 1 = 0$ (a hyperbola in $\mathcal{M}$) and the odd-parity branch $u^2 + 1 = v^2 + 1 = 0$ (complex points). SRP is feasible for any individually-realizable signature; the question is more interesting with multiple signatures.

```bash
$ holant solve examples/02_eq_2_alone.json
SRP: FEASIBLE
  Witness basis: u = -1, v = 1
  Branch combination: [even]
```

## 03 — A short-circuit hardness candidate

`03_hardness_candidate.json` — `EQ_2` plus a constructed non-realizable signature `[1, 1, 1, 0, 1, 0, 1]` (arity 6, fails Cai-Lu Theorem 2.5 individually).

```bash
$ holant hardness examples/03_hardness_candidate.json
VERDICT: family contains an individually non-realisable signature (short-circuit).
  Failed: ['non-realizable']
```

The screening short-circuits: if any single signature fails individual realizability, the whole family is unrealizable for the trivial reason. This is NOT a hardness candidate in the interesting sense — it's a trivial infeasibility.

## 04 — Arity-4 symmetric

`04_arity_4_non_symmetric.json` — `EQ_4 = [1, 0, 0, 0, 1]`, an arity-4 symmetric signature. Exercises the arity-4 code path, including the Grassmann-Plücker matchgate identities on the even-parity branch.

```bash
$ holant solve examples/04_arity_4_non_symmetric.json
SRP: FEASIBLE
  Witness basis: u = -1, v = 1
```

The symmetric reduction of the matchgate identity here is $(u^2 - v^2)^2 = 0$ (i.e., $u = \pm v$), which combined with the parity equations $u^3 v + 1 = 0$ and $u v^3 + 1 = 0$ pins the witness at $u = -v$ with $u^4 = 1$, giving $(u, v) = (\pm 1, \mp 1)$ or $(\pm i, \mp i)$.

## More

See `holant-tools-theory.md` for the math and `holant-tools-applications.md` for where Holant problems show up in practice.
