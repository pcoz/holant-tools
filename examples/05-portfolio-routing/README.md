# Algorithm portfolio routing

The canonical *"kernel of a routing layer"* use case for `holant-tools`. A solver portfolio asks `holant-tools` whether the polynomial-time matchgate / holographic-algorithm route is available for the current problem; if yes, takes it (polynomial time, exact answer); if no, falls back to a general-purpose method (Z3, sharpSAT, ApproxMC, MILP, custom DP, ...).

## Files

| File | What it demonstrates |
|---|---|
| `portfolio_router.py` | A working routing layer demo on three signature families: Cai-Lu §5.1 (succeeds via $\mathbf{F}_7$ branch), $\mathrm{EQ}_2 + \mathrm{EQ}_3$ (succeeds over $\overline{\mathbf{Q}}$), and an unrealisable case (falls back). |

## Pattern

```python
from holant_tools import srp_solve

def route(signatures, modulus=None):
    result = srp_solve(signatures, modulus=modulus)
    if result.feasible:
        # Polynomial-time exact path. Construct the matchgrid in `result.witness`
        # basis and compute the Pfaffian; see examples/03-perfect-matchings/.
        return matchgate_evaluator(signatures, result.witness)
    # Matchgate route unavailable in this chart + field. Fall back.
    return general_purpose_solver(signatures)
```

## Why the routing decision is cheap

Cai-Lu 2011 Theorem 4.1 proves the SRP decision procedure is **polynomial-time** in the joint size of the signatures and the chart of $\mathcal{M}$. Concretely, `srp_solve` runs in well under a second for the example families.

The benefit when the check returns "feasible" is polynomial-time exact computation — orders of magnitude faster than brute-force enumeration. The cost when it returns "infeasible" is the time taken by the check itself (negligible).

## Running the demo

```bash
$ python examples/05-portfolio-routing/portfolio_router.py
```

The demo iterates three cases and shows the routing decision for each:

1. **`#_7 Pl-Rtw-Mon-3CNF` over $\mathbf{F}_7$** — Cai-Lu §5.1; matchgate route succeeds with witness $(u, v) = (2, 3)$.
2. **$\mathrm{EQ}_2 + \mathrm{EQ}_3$ over $\overline{\mathbf{Q}}$** — matchgate route succeeds with witness $(u, v) = (1, -1)$.
3. **$\mathrm{EQ}_2$ + non-realisable signature** — matchgate route unavailable; falls back to general solver (toy placeholder in the demo).

## Honest scope

This is the **decision** half of the routing layer. The Pfaffian-evaluation step that would follow a matchgate-route success (constructing the matchgrid in the witness basis and computing the Pfaffian on the resulting Kasteleyn matrix) is not yet automated — for v0.1, the user would manually construct the matchgrid using the existing matchgate-signatures literature plus the witness basis as input. The Pfaffian computation itself is shipped (`holant_tools.pfaffian`).

A v0.2 deliverable: **automatic matchgrid construction** from a problem-class description + witness basis. This would close the loop — a CSP solver could ship a one-liner `solve_via_matchgate_if_possible(constraints)` that goes from constraints in standard format directly to the integer count.

## What this enables

The routing pattern is the natural deployment of `holant-tools` inside larger systems:

- **Constraint-counting frontends.** A `#SAT`-style frontend asks for the count; the matchgate-route check decides whether to take the polynomial-time path or the general counting path.
- **Quantum-simulability gatekeepers.** Quantum circuit researchers can check at design time whether their circuit is classically simulable via the matchgate route — early-out signal for benchmark / advantage circuits.
- **Statistical-mechanics partition-function calculators.** Many lattice models reduce to matchgate signatures; the routing layer detects when the polynomial-time path applies.

See [`../../docs/holant-tools-applications.md`](../../docs/holant-tools-applications.md) for the broader applied context.
