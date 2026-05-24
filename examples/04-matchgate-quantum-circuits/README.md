# Matchgate quantum circuits

`holant-tools` can decide whether a 2-qubit quantum gate's signature satisfies the matchgate condition — equivalently, whether the gate is in the **matchgate / free-fermion simulable class** (Valiant 2002, Terhal-DiVincenzo 2002). Quantum circuits built entirely from matchgate gates are classically simulable in polynomial time.

## Files

| File | What it demonstrates |
|---|---|
| `matchgate_gate_simulability_check.py` | Two cases: a non-symmetric arity-4 signature that satisfies the matchgate identity (matchgate-realisable, gate is classically simulable) and a perturbation that violates it (not matchgate-realisable in standard basis). |
| `free_fermion_demo.py` *(v0.1.2)* | Hands-on tour of `FreeFermionCircuit`: vacuum-state initialisation, Majorana rotations (`majorana_rotation_xx/yy/z_left/z_right`), per-qubit `expectation_z`, agreement with state-vector simulation. |
| `ising_chain_dynamics.py` *(v0.1.3)* | Trotterised time-evolution of the 1D transverse-field Ising model. Part 1: $n=4$ at the critical point $J=h=1$, magnetisation tracked across 10 Trotter steps, agreement with state-vector to machine precision. Part 2: scaling to $n=30$ qubits in ~2 seconds (state-vector would need 16 GB). |
| `xx_correlator.py` *(v0.1.4)* | The canonical X-X correlator $\langle X_0 X_r\rangle$ in a transverse-field Ising chain, computed via Jordan-Wigner expansion + Wick's theorem on the covariance matrix. Verified against state-vector at $n=4$ (machine precision); scales to $n=20$ in ~3 seconds via the O(n³) Pfaffian. |

## Background

A 2-qubit quantum gate $U$ is a $4 \times 4$ unitary matrix. The **matchgate condition** of Valiant 2002 says $U$ is matchgate iff it has the block structure

$$U \;=\; \begin{pmatrix} a & 0 & 0 & b \\ 0 & e & f & 0 \\ 0 & g & h & 0 \\ c & 0 & 0 & d \end{pmatrix} \quad\text{with}\quad \det\begin{pmatrix}a & b \\ c & d\end{pmatrix} = \det\begin{pmatrix}e & f \\ g & h\end{pmatrix}.$$

Equivalently, viewing $U$ as a 4-tensor on the 4 wires (2 inputs + 2 outputs), the tensor is a non-symmetric arity-4 **matchgate signature** in the Valiant 2008 / Cai-Lu 2011 sense — it satisfies the Grassmann-Plücker matchgate identity.

`holant-tools` implements the matchgate-identity check on arity-4 non-symmetric signatures (both parity branches, with the odd-parity branch derived via augmented-Pfaffian Grassmann-Plücker; see `../../docs/holant-tools-theory.md`). Given a candidate gate's signature, the tool decides whether it satisfies the matchgate condition.

## Walkthrough

### Part 1: a signature constructed to be matchgate-realisable

The example constructs a non-symmetric arity-4 even-parity signature by taking Pfaffians of submatrices of a generic $5 \times 5$ skew matrix. By the Grassmann-Plücker / Cai-Lu Theorem 2.2, the resulting signature *automatically* satisfies the matchgate identity. The tool confirms:

```bash
$ python examples/04-matchgate-quantum-circuits/matchgate_gate_simulability_check.py
...
Matchgate identity polynomial value: 0
  -> The signature satisfies the arity-4 even-parity matchgate identity.
  -> The gate it represents is matchgate-realisable, and hence the
     quantum circuit built from such gates is classically simulable
     in polynomial time (Valiant 2002).
```

### Part 2: perturb the signature to violate the identity

Change one entry (`tau_{1111}` from its Pfaffian value to an arbitrary `999`) and the matchgate identity polynomial evaluates to a non-zero value:

```
Matchgate identity polynomial value: 998 * (some Pfaffian product)
  -> The signature VIOLATES the matchgate identity.
  -> The gate it represents is NOT matchgate-realisable in the standard basis.
```

A perturbed signature may still be matchgate-realisable under a basis change — the SRP solver would search the basis manifold. If no witness exists across the chart + tried fields, the gate is in the matchgate-non-realisable class and is *not* part of the polynomial-time classical-simulation toolbox.

## Honest scope

The example illustrates the **matchgate identity check** directly on signatures. The translation from a concrete 2-qubit unitary $U$ to its arity-4 matchgate signature involves a convention choice (indexing input/output wires, ordering bit-strings) that is beyond v0.1 — v0.2 will provide a `from_2qubit_unitary(U)` helper.

In v0.1, the example demonstrates the underlying machinery on signatures-as-such. The conceptual import — *"satisfying the matchgate identity = being in the classically-simulable matchgate class"* — is the same.

## Why this matters

Matchgate quantum circuits are the **canonical classically-simulable restriction** of universal quantum computation:

- **Quantum benchmarks.** When designing a quantum benchmark intended to be classically intractable, you want to confirm it is *not* matchgate-simulable.
- **Free-fermion physics simulation.** Many condensed-matter Hamiltonians (free-fermion lattice models, certain superconducting models) correspond exactly to matchgate quantum dynamics. Classical simulation is the standard tool.
- **Hybrid quantum-classical algorithms.** A subroutine that admits matchgate simulation can be moved off the quantum hardware onto a classical pre/post-processing stage.
- **Error correction.** Some quantum-error-correcting code structures live in the matchgate-simulable corner.

See [`../../docs/holant-tools-applications.md`](../../docs/holant-tools-applications.md) section 3 for the broader applied context.
