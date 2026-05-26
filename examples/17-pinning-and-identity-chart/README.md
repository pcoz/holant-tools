# Example 17 — Holant^c pinning and the identity chart (v0.4.0a7)

This example showcases the **identity-basis chart** — the third chart of the basis manifold 𝓜 that v0.4.0a7 added to the SRP solver. The behavioral consequence is concrete: **Holant^c** (the Holant problem class with free variable-pinning) flips from "infeasible in primary + secondary" to "feasible at identity" for the right family of signature collections.

## The problem

Suppose you have a counting problem on a network of binary variables, plus the ability to **pin** any variable to a specific value (0 or 1) — i.e., to inject the unary "pin to 0" and "pin to 1" signatures `δ₀ = (1, 0)` and `δ₁ = (0, 1)` anywhere in the network. This is **Holant^c**: the Holant problem augmented with free pinning unaries.

Concrete example: counting structures in a reliability network where some components are *known* to be in a specific state (failed = 0, operational = 1).

The matchgate-Holant decision problem: **Is there a basis β ∈ 𝓜 on which every signature in F ∪ {δ₀, δ₁} is simultaneously realisable?** If yes, the counting problem has a polynomial-time Holant evaluator.

## The pre-v0.4.0a7 finding (§5.1)

The 2-chart cover of 𝓜 — primary (β = [[1, u], [1, v]]) and secondary (β = [[u, 1], [v, 1]]) — has a structural obstruction:

- In primary: `δ₀ = (1, 0)` pulls back to τ = (1, 1). Neither parity branch (even or odd) can vanish — **δ₀ is unrealisable on primary.**
- In secondary: `δ₁ = (0, 1)` pulls back to τ = (1, 1) symmetrically. **δ₁ is unrealisable on secondary.**

So Holant^c is **provably infeasible for any F** on the 2-chart cover. This was the §5.1 finding from v0.3.0a3.

## The v0.4.0a7 resolution

The 2-chart cover misses **exactly** one point of 𝓜: the identity basis β = Id = [[1, 0], [0, 1]]. (Surprisingly, the missing locus is *not* a 1-dim stratum — bases like [[1, x], [0, 1]] for x ≠ 0 turn out to be equivalent under row-swap + row-rescaling to secondary-chart bases. See §5.2 of the insights doc for the proof.)

At identity, the pullback is the identity map: τ = σ. A signature is **identity-realisable** iff σ already has parity-zero structure on some branch (σ_k = 0 for all odd k, or all even k).

Both pinning unaries are identity-realisable on **different** branches:
- `δ₀ = (1, 0)`: σ_1 = 0 (even branch ✓)
- `δ₁ = (0, 1)`: σ_0 = 0 (odd branch ✓)

So Holant^c{F} at the identity chart is feasible iff every σ ∈ F is identity-realisable.

## The workflow

```python
from holant_tools import (
    from_symmetric,
    srp_solve_holant_c,
    srp_solve_holant_c_multi_chart,
)

# Configuration: EQ_2 = (1, 0, 1) (a binary equality constraint)
F = [from_symmetric([1, 0, 1], name="EQ_2")]

# Pre-v0.4.0a7: infeasible on primary and secondary
print("primary :", srp_solve_holant_c(F, modulus=7, chart="primary").feasible)
print("secondary:", srp_solve_holant_c(F, modulus=7, chart="secondary").feasible)
# -> primary : False
# -> secondary: False

# v0.4.0a7: feasible at identity
print("identity:", srp_solve_holant_c(F, modulus=7, chart="identity").feasible)
# -> identity: True

# Multi-chart wrapper tries all three and returns the first feasible
r = srp_solve_holant_c_multi_chart(F, modulus=7)
print(f"multi-chart: feasible={r.feasible}, {r.notes[:100]}")
# -> feasible=True, chart=identity (primary + secondary failed)
```

## When the trick works (and when it doesn't)

**Holant^c at identity is feasible iff every σ ∈ F is identity-realisable** — meaning σ itself has support on a single parity class (all odd-weight entries zero, or all even-weight entries zero).

| F | identity-realisable? | Holant^c result |
|---|---|---|
| {EQ_2 = (1, 0, 1)} | ✓ (σ_1 = 0, even branch) | **feasible at identity** |
| {AND_2 = (0, 0, 1)} | ✓ (σ_1 = 0, even branch) | feasible at identity |
| {OR_3 = (0, 1, 1, 1)} | ✗ (σ_1=1, σ_3=1 break even; σ_2=1 breaks odd) | infeasible everywhere |
| {(1, 2, 3, 4, 5)} | ✗ (no parity branch zeros) | infeasible everywhere |
| ∅ (just δ₀, δ₁ alone) | trivially ✓ | feasible at identity |

The identity chart isn't universal — it's a **strictly stronger condition** than primary/secondary realisability (every σ must have parity-zero structure as-given, not just on some basis change). But for the family that satisfies it, the matchgate-Holant route is available even with free pinning unaries — a positive Holant^c feasibility result.

## Common-domain analogues

The identity-realisability condition shows up naturally in:

- **Reliability networks** where each component constraint is symmetric (the "k-of-n" family: ≤ k failures, ≥ k failures, exactly k failures, etc. — many of these have parity-zero structure).
- **Spin systems with conserved parity** (Ising-like models where the constraint preserves the parity of the spin sum).
- **Graph-property counting** under specific "global parity" constraints (e.g., counting subgraphs where every vertex has even degree).

## References

- `docs/insights-and-techniques.md` §5.2 — the proof that the missing locus of the 2-chart cover is a single point.
- `docs/insights-and-techniques.md` §5.1 — the original chart-1/chart-2 infeasibility finding.
- Cai–Lu 2011 — the basis manifold setup.
- Cai–Lu–Xia dichotomy — the Holant^c #P-hardness result the identity chart sidesteps for the identity-realisable sub-family.
