# 20 — Structured-pattern matched detection (information filtering)

`MatchgateFamilyDetector` turns the planar-Pfaffian kernel into a **generalised
matched filter**: a polynomial-time detector for *"does this noisy observation
contain **some member** of a structured signal family?"* — where the family is
the perfect matchings of a planar graph, and a classical matched-filter *bank*
would need one filter per (exponentially many) member.

The detection statistic is `log Z(x) = log Σ_m exp(β⟨x, t_m⟩)`, a weighted planar
perfect-matching sum `= |Pf(Kasteleyn-oriented weighted matrix)|`, computed by a
single Pfaffian. See the `holant_tools.detection` module docstring for the math.

## Worked examples

| script | what it shows |
|---|---|
| `planar_array_detection.py` | a faint structured signal of unknown member on a planar sensor array; the family detector beats a single-template filter and a shape-blind energy detector (detection AUC vs SNR) |
| `free_fermion_detection.py` | detecting / certifying free-fermion / dimer (matchgate) structure in measurement data via the Pfaffian log-evidence |

```bash
python planar_array_detection.py
python free_fermion_detection.py
```

## When this is the right tool (and when it is not)

Use it when **all** of: the target is *some member* of an exponentially-large
family (not one fixed waveform); members are *distinguishable* (e.g. signed /
coded amplitudes); and the family is **planar-matching structured** — or
holographically reducible to it, which you can **decide** in polynomial time with
`srp_solve_multi_chart` / `hardness_candidate`.

For a single fixed template, use a classical matched filter. For non-planar /
dense families, use a junction tree (bounded treewidth) or an approximate method.
The win here is purely the polynomial-time sum over an *exponentially large*
structured family.
