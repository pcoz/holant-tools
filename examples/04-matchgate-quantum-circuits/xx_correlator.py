"""X-X correlation function <X_0 X_r> in a free-fermion chain.

In statistical mechanics and quantum many-body physics, the spatial decay of
the X-X correlator <X_0 X_r> as a function of distance r is one of the
canonical observables: it distinguishes phases (long-range order vs short-
range correlations vs algebraic decay at criticality).

Computing <X_0 X_r> on a state-vector simulator requires exponential memory
for the state and exponential time for the observable. With the free-fermion
simulator, both reduce to polynomial-time operations on the covariance matrix
via Wick's theorem applied to the Jordan-Wigner expansion of X_0 X_r.

This script:
  1. Builds a transverse-field Ising chain in a Trotterised time evolution.
  2. Computes <X_0 X_r> for r = 1, 2, ..., n-1 at the final time.
  3. Verifies against state-vector simulation at n=4.
  4. Scales to n=20 where state-vector simulation needs 2^20 amplitudes.

Run as:
    python examples/04-matchgate-quantum-circuits/xx_correlator.py
"""

import math
import time

import numpy as np
import scipy.linalg
from sympy import Matrix

from holant_tools import FreeFermionCircuit
from holant_tools.free_fermion import majorana_rotation_xx, majorana_rotation_z_left, majorana_rotation_z_right


def _to_float_matrix(M):
    return Matrix([[float(M[i, j]) for j in range(M.shape[1])] for i in range(M.shape[0])])


def trotter_step_tfim(ff, n_qubits, J, h, dt, R_z_left, R_z_right, R_xx):
    """One Trotter step of e^{-i dt H_TFIM}."""
    for j in range(n_qubits - 1):
        ff.apply_majorana_rotation(R_z_left, (j, j + 1))
    ff.apply_majorana_rotation(R_z_right, (n_qubits - 2, n_qubits - 1))
    for j in range(n_qubits - 1):
        ff.apply_majorana_rotation(R_xx, (j, j + 1))


def run_ff_simulation(n_qubits, J, h, total_time, n_steps):
    """Evolve TFIM and compute X-X correlator at each distance."""
    ff = FreeFermionCircuit(n_qubits)
    ff._M = _to_float_matrix(ff._M)
    dt = total_time / n_steps
    R_z_left = _to_float_matrix(majorana_rotation_z_left(-2 * h * dt))
    R_z_right = _to_float_matrix(majorana_rotation_z_right(-2 * h * dt))
    R_xx = _to_float_matrix(majorana_rotation_xx(-2 * J * dt))
    for _ in range(n_steps):
        trotter_step_tfim(ff, n_qubits, J, h, dt, R_z_left, R_z_right, R_xx)
    # Compute X-X correlators
    correlators = []
    for r in range(1, n_qubits):
        c = float(ff.expectation_pauli_string({0: 'X', r: 'X'}))
        correlators.append((r, c))
    return correlators


def run_sv_simulation(n_qubits, J, h, total_time, n_steps):
    """Reference state-vector simulation for comparison."""
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)

    def single(j, op):
        parts = [I2] * n_qubits
        parts[j] = op
        out = parts[0]
        for p in parts[1:]:
            out = np.kron(out, p)
        return out

    def pair(j, op1, op2):
        parts = [I2] * n_qubits
        parts[j] = op1
        parts[j + 1] = op2
        out = parts[0]
        for p in parts[1:]:
            out = np.kron(out, p)
        return out

    H_x = sum(pair(j, X, X) for j in range(n_qubits - 1))
    H_z = sum(single(j, Z) for j in range(n_qubits))
    psi = np.zeros(2 ** n_qubits, dtype=complex)
    psi[0] = 1.0
    dt = total_time / n_steps
    U_z = scipy.linalg.expm(1j * h * dt * H_z)
    U_x = scipy.linalg.expm(1j * J * dt * H_x)
    for _ in range(n_steps):
        psi = U_z @ psi
        psi = U_x @ psi
    correlators = []
    for r in range(1, n_qubits):
        obs = single(0, X) @ single(r, X)
        c = float(np.real(np.vdot(psi, obs @ psi)))
        correlators.append((r, c))
    return correlators


def part_1_verify_vs_state_vector():
    """At n=4, free-fermion matches state-vector exactly."""
    print("=" * 60)
    print("Part 1: <X_0 X_r> at n=4, free-fermion vs state-vector")
    print("=" * 60)
    n_qubits = 4
    J, h = 1.0, 0.5
    total_time = 0.5
    n_steps = 5

    ff_corr = run_ff_simulation(n_qubits, J, h, total_time, n_steps)
    sv_corr = run_sv_simulation(n_qubits, J, h, total_time, n_steps)

    print(f"  {'r':>3} {'FF <X_0 X_r>':>16} {'SV <X_0 X_r>':>16} {'diff':>10}")
    max_diff = 0.0
    for (r, ff), (_, sv) in zip(ff_corr, sv_corr):
        diff = abs(ff - sv)
        max_diff = max(max_diff, diff)
        print(f"  {r:>3} {ff:>16.8f} {sv:>16.8f} {diff:>10.2e}")
    print(f"  Max difference: {max_diff:.2e}")
    print()


def part_2_scale_to_n_20():
    """Run at n=20 where state-vector is starting to be expensive."""
    print("=" * 60)
    print("Part 2: <X_0 X_r> at n=20")
    print("=" * 60)
    n_qubits = 20
    J, h = 1.0, 0.5
    total_time = 0.5
    n_steps = 5

    t0 = time.time()
    ff_corr = run_ff_simulation(n_qubits, J, h, total_time, n_steps)
    elapsed = time.time() - t0
    print(f"  Free-fermion simulation: {elapsed:.2f}s for {n_qubits} qubits.")
    print(f"  State-vector would need 2^{n_qubits} = {2 ** n_qubits:,} amplitudes (~{2 ** n_qubits * 16 / 1e9:.1f} GB at double precision).")
    print()
    print(f"  {'r':>3} {'<X_0 X_r>':>14}")
    for r, c in ff_corr:
        print(f"  {r:>3} {c:>14.6f}")
    print()
    print("  The X-X correlator's distance dependence reveals the phase structure")
    print("  of the chain (paramagnetic / critical / ordered) — extracted in")
    print("  polynomial time without storing any 2^n state vector.")


def main():
    print(__doc__)
    part_1_verify_vs_state_vector()
    part_2_scale_to_n_20()
    print()
    print("=" * 60)
    print("Summary")
    print("=" * 60)
    print()
    print("The X-X correlator <X_0 X_r> is one of the canonical observables of")
    print("statistical mechanics — it reveals the phase structure of the chain.")
    print("With Jordan-Wigner + Wick's theorem on the free-fermion covariance")
    print("matrix, computing it for arbitrary r is polynomial in n. This demo")
    print("verifies exactness at n=4 and scales to n=20 in a second.")


if __name__ == "__main__":
    main()
