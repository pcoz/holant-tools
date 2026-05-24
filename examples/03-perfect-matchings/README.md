# Perfect-matching counting on planar and bounded-genus graphs

Worked examples showing the **Fisher-Kasteleyn-Temperley (FKT)** Pfaffian reduction for planar graphs and the **Galluccio-Loebl-Tesler-Norine** generalisation to bounded-genus surfaces.

## Files

| File | What it shows |
|---|---|
| `planar_4cycle_pfaffian.py` | FKT theorem: perfect-matching count of $C_4$ as the Pfaffian of a Kasteleyn-oriented skew matrix. |
| `torus_galluccio_loebl_evaluator.py` | Galluccio-Loebl signed-Pfaffian sum for genus-1 (torus); demonstrates the v0.3-alpha Holant evaluator across three parts of increasing structural difference. |

## 1. `planar_4cycle_pfaffian.py` — the FKT theorem in 8 lines

The 4-cycle $C_4$ has 2 perfect matchings: $\{(1,2), (3,4)\}$ and $\{(2,3), (4,1)\}$. The FKT theorem says this count equals the Pfaffian of a Kasteleyn-oriented antisymmetric matrix derived from the graph.

The example walks through:
1. Defining a Kasteleyn orientation on $C_4$ (the single interior face must have an odd number of clockwise edges).
2. Building the skew matrix $M$ from that orientation.
3. Computing $\mathrm{Pf}(M)$ via `holant_tools.pfaffian`.
4. Verifying $\mathrm{Pf}(M) = 2 = \mathrm{PerfMatch}(C_4)$.

```bash
$ python examples/03-perfect-matchings/planar_4cycle_pfaffian.py
Kasteleyn matrix M for C_4: ...
PerfMatch(C_4) = Pf(M) = 2
Expected: 2 (matchings {(1,2),(3,4)} and {(2,3),(4,1)})
FKT verified.
```

## 2. `torus_galluccio_loebl_evaluator.py` — Holant evaluator on the torus

For a graph on a closed orientable surface of genus $g$, Galluccio-Loebl give:

$$\mathrm{PerfMatch}(G) \;=\; \frac{1}{2^g} \sum_{\theta \in \mathrm{Spin}(\Sigma_g)} \mathrm{Arf}(\theta) \cdot \mathrm{Pf}(M_\theta)$$

For genus 1 (the torus), four spin structures contribute, with Arf-invariant signs $\{+1, +1, +1, -1\}$ following the standard convention (only the $(1, 1)$ structure is odd).

The example demonstrates the evaluator across three parts:

**Part 1 — Genus 0 (planar).** The formula reduces to a single Pfaffian; the evaluator agrees with `holant_planar` and with the direct `pfaffian` call. Sanity check for FKT consistency.

**Part 2 — Genus 1 with all four matrices identical.** When the input matrices are all the same (e.g., when the underlying graph has no edges crossing the homology cycles of the torus), the signed sum collapses:

$$\frac{1}{2}(\mathrm{Pf} + \mathrm{Pf} + \mathrm{Pf} - \mathrm{Pf}) = \mathrm{Pf}.$$

The evaluator returns $\mathrm{Pf}(M)$, consistent with the genus-0 case.

**Part 3 — Genus 1 with one matrix structurally different.** Perturb the $(1, 1)$-indexed matrix (the Arf-odd one) by flipping the sign of one edge — the kind of perturbation that real Kasteleyn orientations produce when edges cross the torus's homology cycles. The signed sum becomes

$$\tfrac{3}{2} \mathrm{Pf}(M_{\mathrm{base}}) - \tfrac{1}{2} \mathrm{Pf}(M_{\mathrm{alt}})$$

and the evaluator returns this combination exactly.

```bash
$ python examples/03-perfect-matchings/torus_galluccio_loebl_evaluator.py
Part 1: genus 0 (planar). Holant evaluator == single Pfaffian.
  All three equal 2. FKT consistency verified.

Part 2: genus 1 with all four spin-structure matrices identical.
  Evaluator consistency on identical matrices verified.

Part 3: genus 1 with one matrix structurally different.
  (3/2)*Pf_base - (1/2)*Pf_alt = 3
  Galluccio-Loebl signed-sum structure verified.

All three parts pass. Genus-g Holant evaluator working.
```

## Scope note (v0.1)

The genus-$g$ examples demonstrate the **Holant evaluator**: given the four Kasteleyn-oriented matrices (one per spin structure), compute the signed sum that gives the perfect-matching count. The matrices here are hand-built. **Automatic construction of these matrices from a torus-embedded graph specification is v0.2 work** — it requires implementing the Kasteleyn-orientation algorithm with twisting by each of the $2^{2g}$ spin structures, which is non-trivial graph-theoretic machinery.

For genus-0 (planar) graphs, the Kasteleyn-orientation construction is much simpler (any spanning tree gives an orientation; a single "twist" edge fixes the parity), so genus-0 examples can be hand-built ad hoc.

## What this enables

Perfect-matching counting is the **algorithmic substrate** of:

- **Holographic algorithms** — every Cai-Lu §5 algorithm reduces to a planar perfect-matching count via FKT after the basis transformation.
- **Dimer models** in statistical mechanics — partition function = perfect-matching count on the lattice graph.
- **Ising model on planar lattices** — Onsager's exact solution goes through perfect-matching counts via the Fisher graph reduction.
- **Combinatorial enumeration** — domino tilings of the Aztec diamond, rhombus tilings of hexagons, lozenge tilings of various regions, and many other classical enumerations admit Pfaffian formulae via FKT or its planar / bounded-genus generalisations.

See [`../../docs/holant-tools-applications.md`](../../docs/holant-tools-applications.md) sections 4 and 5 for the broader applied context.
