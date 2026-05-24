"""Polynomial-time matchgate quantum-circuit simulation via covariance matrices.

Valiant 2002 + Terhal-DiVincenzo 2002: quantum circuits built from matchgate
gates are classically simulable in polynomial time. The mechanism: matchgate
gates correspond to Gaussian operations on Majorana fermions; the state's
evolution is captured by a 2n x 2n real antisymmetric covariance matrix
instead of the 2^n complex amplitudes of the full state vector.

This example demonstrates the scaling difference on a small circuit, and
verifies the simulator against state-vector simulation.

Run as:
    python examples/04-matchgate-quantum-circuits/free_fermion_demo.py
"""

import math
import time

import numpy as np
import scipy.linalg

from sympy import pi, Rational, simplify

from holant_tools import FreeFermionCircuit
from holant_tools.free_fermion import (
    majorana_rotation_z_left,
    majorana_rotation_z_right,
    majorana_rotation_xx,
    majorana_rotation_yy,
)


def part_1_correctness_check():
    """Two-qubit circuit: verify free-fermion matches state-vector simulation."""
    import scipy.linalg

    print("=" * 60)
    print("Part 1: 2-qubit circuit, correctness against state-vector")
    print("=" * 60)

    theta_val = float(pi.evalf() / 3)

    # Build the equivalent 2-qubit unitary by stacking generators.
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)

    # Apply XX(theta), then YY(theta), then Z_left(theta).
    # Free-fermion side:
    ff = FreeFermionCircuit(2)
    ff.apply_majorana_rotation(majorana_rotation_xx(pi / 3), (0, 1))
    ff.apply_majorana_rotation(majorana_rotation_yy(pi / 3), (0, 1))
    ff.apply_majorana_rotation(majorana_rotation_z_left(pi / 3), (0, 1))

    # State-vector side:
    U = scipy.linalg.expm(-1j * theta_val / 2 * np.kron(X, X))
    U = scipy.linalg.expm(-1j * theta_val / 2 * np.kron(Y, Y)) @ U
    U = scipy.linalg.expm(-1j * theta_val / 2 * np.kron(Z, I2)) @ U
    psi = U @ np.array([1, 0, 0, 0], dtype=complex)

    # Compare expectations.
    print("  Free-fermion <Z_0> =", float(ff.expectation_z(0).evalf()),
          ", <Z_1> =", float(ff.expectation_z(1).evalf()))
    sv_Z0 = float(np.real(np.vdot(psi, np.kron(Z, I2) @ psi)))
    sv_Z1 = float(np.real(np.vdot(psi, np.kron(I2, Z) @ psi)))
    print(f"  State-vector  <Z_0> = {sv_Z0:.6f}, <Z_1> = {sv_Z1:.6f}")
    assert abs(float(ff.expectation_z(0).evalf()) - sv_Z0) < 1e-9
    assert abs(float(ff.expectation_z(1).evalf()) - sv_Z1) < 1e-9
    print("  Free-fermion and state-vector agree to numerical precision.\n")


def _to_float_matrix(M):
    """Convert a sympy Matrix's symbolic entries to floats."""
    from sympy import Matrix as _M
    return _M([[float(M[i, j]) for j in range(M.shape[1])] for i in range(M.shape[0])])


def part_2_scaling_demonstration():
    """Apply many matchgate gates on increasing qubit counts; report timing.

    Uses NUMERIC (float) covariance entries because the scaling demonstration
    is about runtime, not exactness. Part 1 above already verified exact
    correctness on a small symbolic case.
    """
    print("=" * 60)
    print("Part 2: scaling on a chain of qubits (float arithmetic)")
    print("=" * 60)
    print(f"{'qubits':>8} {'gates':>8} {'covariance time (s)':>22}")

    R_xx_f = _to_float_matrix(majorana_rotation_xx(math.pi / 7))
    R_zl_f = _to_float_matrix(majorana_rotation_z_left(math.pi / 5))

    for n_qubits in [4, 8, 16, 32]:
        ff = FreeFermionCircuit(n_qubits)
        ff._M = _to_float_matrix(ff._M)
        t0 = time.time()
        gate_count = 0
        for layer in range(4):
            for q in range(n_qubits - 1):
                ff.apply_majorana_rotation(R_xx_f, (q, q + 1))
                ff.apply_majorana_rotation(R_zl_f, (q, q + 1))
                gate_count += 2
        t1 = time.time()
        print(f"{n_qubits:>8} {gate_count:>8} {t1 - t0:>22.4f}")

    print()
    print("  Note: covariance-matrix update per gate is O(n); circuit of G gates")
    print("  costs O(G * n) total. State-vector simulation would cost O(G * 2^n);")
    print("  for 32 qubits, 2^32 amplitudes is ~32 GB at single precision; for")
    print("  64 qubits, 2^64 amplitudes is impossible to store.")
    print()


def part_3_compare_to_state_vector_at_small_n():
    """At small n where state-vector is feasible, run both and compare timing."""

    print("=" * 60)
    print("Part 3: timing comparison vs state-vector at small n")
    print("=" * 60)
    print(f"{'qubits':>8} {'state-vec time (s)':>20} {'free-fermion time (s)':>22}")

    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)

    R_xx_f = _to_float_matrix(majorana_rotation_xx(math.pi / 7))
    R_zl_f = _to_float_matrix(majorana_rotation_z_left(math.pi / 5))

    for n_qubits in [4, 6, 8, 10]:
        theta = math.pi / 7
        XX = np.kron(X, X)
        ZI = np.kron(Z, I2)
        U_xx_local = scipy.linalg.expm(-1j * theta / 2 * XX)
        U_zl_local = scipy.linalg.expm(-1j * theta / 2 * ZI)

        # State-vector side: apply 2-qubit gates to the full state vector.
        psi = np.zeros(2 ** n_qubits, dtype=complex)
        psi[0] = 1.0
        t0 = time.time()
        for layer in range(4):
            for q in range(n_qubits - 1):
                left_dim = 2 ** q
                right_dim = 2 ** (n_qubits - q - 2)
                G_xx = np.kron(np.kron(np.eye(left_dim), U_xx_local), np.eye(right_dim))
                G_zl = np.kron(np.kron(np.eye(left_dim), U_zl_local), np.eye(right_dim))
                psi = G_zl @ G_xx @ psi
        t_sv = time.time() - t0

        # Free-fermion side (float arithmetic).
        ff = FreeFermionCircuit(n_qubits)
        ff._M = _to_float_matrix(ff._M)
        t0 = time.time()
        for layer in range(4):
            for q in range(n_qubits - 1):
                ff.apply_majorana_rotation(R_xx_f, (q, q + 1))
                ff.apply_majorana_rotation(R_zl_f, (q, q + 1))
        t_ff = time.time() - t0

        print(f"{n_qubits:>8} {t_sv:>20.4f} {t_ff:>22.4f}")

    print()
    print("  State-vector grows as 2^n; free-fermion grows as polynomial in n.")
    print("  The gap widens dramatically with each additional qubit.")


def main():
    print(__doc__)
    part_1_correctness_check()
    part_2_scaling_demonstration()
    part_3_compare_to_state_vector_at_small_n()
    print()
    print("=" * 60)
    print("Summary")
    print("=" * 60)
    print()
    print("FreeFermionCircuit simulates matchgate quantum circuits in")
    print("polynomial time on classical hardware. For circuits that fit the")
    print("matchgate restriction (Valiant 2002), classical simulation extends")
    print("to thousands of qubits where state-vector hits an exponential wall")
    print("at ~50 qubits.")


if __name__ == "__main__":
    main()
