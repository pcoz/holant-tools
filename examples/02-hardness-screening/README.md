# Hardness-candidate screening

Worked examples of using `holant hardness` to screen signature families for matchgate-tractability across multiple fields. A "hardness candidate" is a family where no tried field admits a realising basis — *a necessary but not sufficient condition* for #P-hardness in the Cai-Lu-Xia dichotomy framework.

## Files

| File | Verdict | Meaning |
|---|---|---|
| `matchgate_realisable_simple.json` | matchgate-realisable | $\mathrm{EQ}_2 + \mathrm{EQ}_3$; feasible over $\overline{\mathbf{Q}}$ + most $\mathbf{F}_p$ |
| `matchgate_realisable_mod7_only.json` | matchgate-realisable modulo 7 only | $\mathrm{EQ}_2 + \mathrm{OR}_3$ (the Cai-Lu §5.1 example); feasible *only* over $\mathbf{F}_7$ in the default prime list |
| `individually_infeasible.json` | short-circuit | one signature individually fails Cai-Lu Theorem 2.5; SRP trivially infeasible |

## 1. `matchgate_realisable_simple.json` — clean success

$\mathrm{EQ}_2 = [1, 0, 1]$ + $\mathrm{EQ}_3 = [1, 0, 0, 1]$. Both are individually realizable, and the joint SRP has solutions over almost every field tried.

```bash
$ holant hardness examples/02-hardness-screening/matchgate_realisable_simple.json
Per-field SRP screening:
  Q-bar      feasible  witness={u: 1, v: -1}
  F_2        infeasible
  F_3        feasible  witness={u: 1, v: 2}
  F_5        feasible  witness={u: 1, v: 4}
  F_7        feasible  witness={u: 1, v: 6}
  F_11       feasible  witness={u: 1, v: 10}
  F_13       feasible  witness={u: 1, v: 12}

VERDICT: matchgate-realisable
```

This is a screen result that confirms: the polynomial-time holographic-algorithm route is available. The family is **not** a hardness candidate. A constraint-counting problem encoded as $\mathrm{EQ}_2 + \mathrm{EQ}_3$ Holant has a polynomial-time algorithm — just take the FKT Pfaffian on the matchgrid in basis $(1, -1)$ (or any other listed witness).

## 2. `matchgate_realisable_mod7_only.json` — the Cai-Lu §5.1 family

$\mathrm{EQ}_2 + \mathrm{OR}_3$ — the canonical #_7 Pl-Rtw-Mon-3CNF instance. The SRP is feasible **only** over $\mathbf{F}_7$ in the default prime list.

```bash
$ holant hardness examples/02-hardness-screening/matchgate_realisable_mod7_only.json
Per-field SRP screening:
  Q-bar      infeasible
  F_2        infeasible
  F_3        infeasible
  F_5        infeasible
  F_7        feasible  witness={u: 2, v: 3}
  F_11       infeasible
  F_13       infeasible

VERDICT: matchgate-realisable modulo 7 only
```

The verdict names the modulus because a basis over $\mathbf{F}_7$ alone gives the count modulo 7 and nothing more: not the count itself, and not a total with weights that are fractions. The note printed under the verdict says so.

This example illustrates the **finite-field-only matchgate realizability** phenomenon. Without $\mathbf{F}_7$ in the prime list, this family would be **falsely flagged** as a hardness candidate:

```bash
$ holant hardness examples/02-hardness-screening/matchgate_realisable_mod7_only.json --primes 2 3 5 11 13
VERDICT: HARDNESS CANDIDATE
```

This is the screening tool's main false-positive risk and is documented prominently in the CLI output and the `hardness_candidate` docstring. Production use of the screen should always include the small primes likely to harbor cyclotomic structure ($2, 3, 5, 7, 11, 13$ as defaults).

## 3. `individually_infeasible.json` — short-circuit

$\mathrm{EQ}_2 + \texttt{non-realizable}$, where the second signature `[1, 1, 1, 0, 1, 0, 1]` (arity 6) fails Cai-Lu Theorem 2.5 individually — its Hankel matrix has rank 3 (no non-trivial right null space).

```bash
$ holant hardness examples/02-hardness-screening/individually_infeasible.json
Per-field SRP screening:
  (skipped; family contains an individually non-realisable signature)

VERDICT: family contains an individually non-realisable signature (short-circuit).
  Failed: ['non-realizable']
```

The screening short-circuits here because the trivial-infeasibility case is distinguishable from a genuine hardness candidate. A real hardness candidate is a family where every signature *individually* passes Theorem 2.5 but the joint intersection on $\mathcal{M}$ is empty across every tried field. This file demonstrates the *non-candidate-but-infeasible* case.

## Caveats (always)

Three caveats on the hardness verdict, documented in the CLI output:

1. **Necessary, not sufficient.** A "hardness candidate" verdict means the polynomial-time *matchgate* route is unavailable. Other tractability mechanisms (Markov-Shi bounded-treewidth, planar reductions, ad-hoc) may still apply.
2. **Single chart of $\mathcal{M}$.** A realising basis could lie outside the implementation's chart. False positives are possible. v0.2 will add multi-chart support.
3. **Screening, not a proof.** Real #P-hardness proofs require gadget reductions (Cai-Xia and successors). The screen identifies *candidates worth investigating further*; it does not establish hardness.

## More

See `../README.md` for the index of all examples and the [holant-tools-applications.md](../../docs/holant-tools-applications.md) document for context.
