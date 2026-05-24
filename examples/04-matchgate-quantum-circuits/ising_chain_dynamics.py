"""1D transverse-field Ising model dynamics via free-fermion / matchgate simulation.

The transverse-field Ising model on an open chain of n sites:

    H = -J Sigma_{j=0}^{n-2} X_j X_{j+1}  -  h Sigma_{j=0}^{n-1} Z_j

Under the Jordan-Wigner transformation, H becomes quadratic in Majorana
operators, hence the time-evolution e^{-i t H} is a matchgate operation —
classically simulable in polynomial time via the covariance-matrix
representation that `holant_tools.FreeFermionCircuit` ships.

This script demonstrates:
  1. Trotterised time evolution of |00...0> under TFIM.
  2. Tracking the magnetisation M_z(t) = (1/n) Sigma_j <Z_j(t)> in time.
  3. Verification against state-vector simulation at n = 4.
  4. Polynomial-time scaling: same simulation at n = 20, 30 where state-vector
     simulation is infeasible.

Run as:
    python examples/04-matchgate-quantum-circuits/ising_chain_dynamics.py
"""

import math
import time

import numpy as np
import scipy.linalg
from sympy import Matrix, pi as sympy_pi

from holant_tools import FreeFermionCircuit
from holant_tools.free_fermion import majorana_rotation_xx, majorana_rotation_z_left


def _to_float_matrix(M):
    """Convert symbolic sympy Matrix to numerical floats."""
    return Matrix([[float(M[i, j]) for j in range(M.shape[1])] for i in range(M.shape[0])])


def trotter_step_tfim(ff, n_qubits, J, h, dt):
    """One Trotter step of e^{-i dt H_TFIM} on the free-fermion circuit.

    Splitting:
        e^{-i dt H} ≈ ∏_j e^{i J dt X_j X_{j+1}}  ·  ∏_j e^{i h dt Z_j}
    so the rotation angles (for our convention e^{-i theta/2 (XX or Z)}) are
        theta_xx = -2 J dt   for the XX rotation
        theta_z  = -2 h dt   for the Z rotation on each qubit
    """
    # Z rotations: a Z_left rotation on the pair (j, j+1) only acts on qubit j.
    # To apply Z on every qubit, iterate over pairs and use Z_left, then handle
    # the last qubit with a Z_right rotation on the (n-2, n-1) pair.
    R_z = _to_float_matrix(majorana_rotation_z_left(-2 * h * dt))
    for j in range(n_qubits - 1):
        ff.apply_majorana_rotation(R_z, (j, j + 1))
    # Last qubit: Z on it via Z_right rotation on the last adjacent pair.
    from holant_tools.free_fermion import majorana_rotation_z_right
    R_z_last = _to_float_matrix(majorana_rotation_z_right(-2 * h * dt))
    ff.apply_majorana_rotation(R_z_last, (n_qubits - 2, n_qubits - 1))

    # XX rotations on each adjacent pair.
    R_xx = _to_float_matrix(majorana_rotation_xx(-2 * J * dt))
    for j in range(n_qubits - 1):
        ff.apply_majorana_rotation(R_xx, (j, j + 1))


def simulate_tfim(n_qubits, J, h, total_time, n_steps):
    """Simulate TFIM time evolution; return list of (t, magnetisation)."""
    ff = FreeFermionCircuit(n_qubits)
    ff._M = _to_float_matrix(ff._M)
    dt = total_time / n_steps
    times = [0.0]
    mags = [float(sum(ff.expectation_z_all())) / n_qubits]
    for step in range(n_steps):
        trotter_step_tfim(ff, n_qubits, J, h, dt)
        times.append((step + 1) * dt)
        zs = [float(ff.expectation_z(j)) for j in range(n_qubits)]
        mags.append(sum(zs) / n_qubits)
    return times, mags


def state_vector_tfim_reference(n_qubits, J, h, total_time, n_steps):
    """Reference state-vector simulation for comparison at small n."""
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)

    # Build the full TFIM Hamiltonian.
    H = np.zeros((2 ** n_qubits, 2 ** n_qubits), dtype=complex)
    for j in range(n_qubits - 1):
        op = [I2] * n_qubits
        op[j] = X
        op[j + 1] = X
        H_term = op[0]
        for p in op[1:]:
            H_term = np.kron(H_term, p)
        H -= J * H_term
    for j in range(n_qubits):
        op = [I2] * n_qubits
        op[j] = Z
        H_term = op[0]
        for p in op[1:]:
            H_term = np.kron(H_term, p)
        H -= h * H_term

    # Build the time-evolution operator e^{-i dt H} and apply it n_steps times.
    psi = np.zeros(2 ** n_qubits, dtype=complex)
    psi[0] = 1.0
    dt = total_time / n_steps

    times = [0.0]
    mags = [_magnetisation_sv(psi, n_qubits, Z, I2)]
    for step in range(n_steps):
        # Apply Trotter step to match the FF side (so both have same error).
        # Z step:
        H_z = sum(_single_qubit_op(j, Z, n_qubits, I2) for j in range(n_qubits))
        U_z = scipy.linalg.expm(1j * h * dt * H_z)  # exp(+i h dt Z) since H_TFIM has -h Z
        psi = U_z @ psi
        # XX step:
        H_xx = sum(_two_qubit_op(j, X, X, n_qubits, I2) for j in range(n_qubits - 1))
        U_xx = scipy.linalg.expm(1j * J * dt * H_xx)  # exp(+i J dt XX)
        psi = U_xx @ psi
        times.append((step + 1) * dt)
        mags.append(_magnetisation_sv(psi, n_qubits, Z, I2))
    return times, mags


def _single_qubit_op(j, op, n_qubits, I2):
    parts = [I2] * n_qubits
    parts[j] = op
    out = parts[0]
    for p in parts[1:]:
        out = np.kron(out, p)
    return out


def _two_qubit_op(j, op1, op2, n_qubits, I2):
    parts = [I2] * n_qubits
    parts[j] = op1
    parts[j + 1] = op2
    out = parts[0]
    for p in parts[1:]:
        out = np.kron(out, p)
    return out


def _magnetisation_sv(psi, n_qubits, Z, I2):
    total = 0.0
    for j in range(n_qubits):
        Zj = _single_qubit_op(j, Z, n_qubits, I2)
        total += float(np.real(np.vdot(psi, Zj @ psi)))
    return total / n_qubits


def part_1_correctness_check():
    """At n=4: free-fermion magnetisation matches state-vector exactly."""
    print("=" * 60)
    print("Part 1: TFIM dynamics at n=4, comparison vs state-vector")
    print("=" * 60)
    n_qubits = 4
    J, h = 1.0, 1.0   # critical point
    total_time = 1.0
    n_steps = 10

    t_ff, m_ff = simulate_tfim(n_qubits, J, h, total_time, n_steps)
    t_sv, m_sv = state_vector_tfim_reference(n_qubits, J, h, total_time, n_steps)

    print(f"  J = {J}, h = {h}, total_time = {total_time}, n_steps = {n_steps}")
    print(f"  {'t':>6}  {'FF M_z':>10}  {'SV M_z':>10}  {'diff':>10}")
    max_diff = 0.0
    for t, m1, m2 in zip(t_ff, m_ff, m_sv):
        diff = abs(m1 - m2)
        max_diff = max(max_diff, diff)
        print(f"  {t:>6.2f}  {m1:>10.6f}  {m2:>10.6f}  {diff:>10.2e}")
    assert max_diff < 1e-8, f"FF and SV disagree by up to {max_diff}"
    print(f"  Max difference: {max_diff:.2e}. FF and SV agree to numerical precision.")
    print()


def part_2_scaling_demonstration():
    """Run TFIM dynamics at n = 4, 10, 20, 30; report timing.

    At n = 30, state-vector would need 2^30 ~ 10^9 complex amplitudes
    (~16 GB at double precision), and applying gates would require matrix-
    vector products on that scale — minutes per gate. Free-fermion is sub-second.
    """
    print("=" * 60)
    print("Part 2: TFIM scaling on chains of n qubits")
    print("=" * 60)
    print(f"  {'n_qubits':>8}  {'n_steps':>8}  {'time (s)':>10}")
    J, h = 1.0, 0.5
    total_time = 0.5
    n_steps = 5
    for n in [4, 10, 20, 30]:
        t0 = time.time()
        _, mags = simulate_tfim(n, J, h, total_time, n_steps)
        elapsed = time.time() - t0
        print(f"  {n:>8d}  {n_steps:>8d}  {elapsed:>10.4f}    final M_z = {mags[-1]:.6f}")
    print()
    print("  Each n adds an n*n_steps cost factor; total is polynomial in n.")
    print("  State-vector simulation at n=30 would need 2^30 ~ 10^9 amplitudes")
    print("  (~16 GB at double precision); free-fermion runs in under a second.")


def main():
    print(__doc__)
    part_1_correctness_check()
    part_2_scaling_demonstration()
    print()
    print("=" * 60)
    print("Summary")
    print("=" * 60)
    print()
    print("The 1D transverse-field Ising model is the canonical free-fermion")
    print("system: Jordan-Wigner makes its Hamiltonian quadratic in Majoranas,")
    print("hence matchgate-simulable in polynomial time. This demo simulates")
    print("Trotterised TFIM dynamics at n = 4, 10, 20, 30 qubits — verified")
    print("exactly against state-vector at n = 4, and scaling polynomially")
    print("to 30 qubits where state-vector simulation would need ~16 GB.")


if __name__ == "__main__":
    main()
