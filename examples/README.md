# Examples

Worked examples for `holant-tools`, organised by application area. Each subfolder is a self-contained walkthrough with its own README, runnable scripts, and / or signature JSON files.

## Quick reference

| # | Subfolder | Topic | Best read after |
|---|---|---|---|
| 1 | [`01-counting-csps/`](01-counting-csps/) | Counting CSPs ($\#_7$Pl-Rtw-Mon-3CNF, vertex cover, NAE-SAT) | top-level [README.md](../README.md) |
| 2 | [`02-hardness-screening/`](02-hardness-screening/) | Hardness-candidate screening across multiple fields | §1 |
| 3 | [`03-perfect-matchings/`](03-perfect-matchings/) | FKT theorem (planar) + Galluccio-Loebl Holant evaluator (genus-1) | §1 |
| 4 | [`04-matchgate-quantum-circuits/`](04-matchgate-quantum-circuits/) | Matchgate quantum gates + simulability check | §1, §3 |
| 5 | [`05-portfolio-routing/`](05-portfolio-routing/) | Routing layer pattern: try matchgate route first, fall back | §1, §2 |

## Reading order

If you have 5 minutes: just run the 30-second example in the top-level [README.md](../README.md) — that's Cai-Lu §5.1 in five lines.

If you have 30 minutes: walk through `01-counting-csps/` first (the canonical Cai-Lu §§5.1, 5.2, 6.1 examples) to see what the tool decides on the canonical literature instances. Then `02-hardness-screening/` to see the hardness-candidate framing.

If you have an hour: continue with `03-perfect-matchings/` (FKT + Galluccio-Loebl in code) to see the Pfaffian-based evaluation step that follows a successful SRP decision. Then `05-portfolio-routing/` to see how everything composes into a routing layer.

If you have specific applied interests: jump to the relevant section of [holant-tools-applications.md](../docs/holant-tools-applications.md):

- counting CSPs / #SAT preprocessing → §1
- weighted model counting → §2
- matchgate quantum circuits → §3
- statistical mechanics → §4
- perfect-matching counts → §5
- combinatorial enumeration → §6
- tractable CSP design → §7
- algorithm portfolios → §8

## JSON input format

For signatures-from-file examples, the JSON schema is:

```json
[
  {"values": [1, 0, 1],    "kind": "recognizer", "name": "EQ_2"},
  {"values": [0, 1, 1, 1], "kind": "generator",  "name": "OR_3"}
]
```

- `values`: signature entries by Hamming weight, length = arity + 1.
- `kind`: `"recognizer"` (input matchgate) or `"generator"` (output matchgate).
- `name`: optional display string.

This format covers symmetric signatures. Non-symmetric signatures (2^n-valued by bit-string) are best constructed via the Python API; see `04-matchgate-quantum-circuits/` for example.

## Related documents

- **[../README.md](../README.md)** — landing page, 30-second example, install, scope.
- **[../docs/holant-tools-theory.md](../docs/holant-tools-theory.md)** — the mathematics behind the decision procedure.
- **[../docs/holant-tools-applications.md](../docs/holant-tools-applications.md)** — where Holant problems appear in practice (CS, quantum computing, statistical mechanics, combinatorics).
- **[../CHANGELOG.md](../CHANGELOG.md)** — release notes and known limitations.
