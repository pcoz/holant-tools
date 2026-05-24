"""Free-fermion / matchgate quantum simulation via covariance matrices.

Valiant 2002 / Terhal-DiVincenzo 2002 established that quantum circuits built
from *matchgate gates* are classically simulable in polynomial time. The
mechanism: matchgate gates correspond to Gaussian operations on Majorana
fermions under the Jordan-Wigner transformation; their action on the state
is captured by an O(n) x O(n) real antisymmetric covariance matrix instead
of the 2^n complex amplitudes of the full state vector.

This module ships the kernel of a free-fermion simulator.

Conventions (Jordan-Wigner)
---------------------------

For an n-qubit system, define 2n Majorana operators c_1, c_2, ..., c_{2n}:

    c_{2j-1} = Z_1 Z_2 ... Z_{j-1} X_j   (the "X-type" Majorana at qubit j)
    c_{2j}   = Z_1 Z_2 ... Z_{j-1} Y_j   (the "Y-type" Majorana at qubit j)

Anticommutation: {c_i, c_j} = 2 * delta_{ij}.

The covariance matrix M of a fermionic Gaussian state |psi> is the 2n x 2n
real antisymmetric matrix

    M_{ij} = (i / 2) * <psi | [c_i, c_j] | psi>

equivalently, for i < j, M_{ij} = i * <c_i c_j>; M_{ji} = -M_{ij}; M_{ii} = 0.

For the vacuum state |00...0> (all fermion modes empty), the covariance
matrix is the direct sum of 2x2 blocks:

    M_vac = diag_block( [[0, 1], [-1, 0]],  ... n times )

Equivalently, M_vac[2j-1, 2j] = 1 (i.e., M_vac[2j-2, 2j-1] in 0-indexed).

Matchgate action
----------------

A matchgate gate acting on adjacent qubits j and j+1 corresponds to a 4x4
orthogonal transformation R on the four Majorana operators c_{2j-1}, c_{2j},
c_{2j+1}, c_{2j+2}. The covariance matrix updates as

    M -> R_full @ M @ R_full.T

where R_full is the 2n x 2n orthogonal matrix that acts as R on the four
relevant Majorana indices and as identity elsewhere.

For this v0.1.2-alpha prototype, we accept the 4x4 R directly (the conversion
from a matchgate 2-qubit unitary U to the corresponding orthogonal R is a
v0.1.3 follow-on).

Observables
-----------

Pauli-Z on qubit j corresponds to -i * c_{2j-1} * c_{2j}:

    <sigma_z^(j)> = M[2j-1, 2j]   (1-indexed; M[2j-2, 2j-1] in 0-indexed Python)

For the vacuum, this gives +1 (the |0> state has <Z> = +1).

References
----------

- L. G. Valiant, *Quantum Circuits That Can Be Simulated Classically in
  Polynomial Time*, SIAM J. Comput. 31 (4) (2002).
- B. M. Terhal, D. P. DiVincenzo, *Classical simulation of noninteracting-
  fermion quantum circuits*, Phys. Rev. A 65 (2002).
- S. Bravyi, *Lagrangian representation for fermionic linear optics*,
  Quantum Info. Comput. 5 (3) (2005).
"""

from __future__ import annotations
from typing import Sequence, Tuple

from sympy import Matrix, eye, zeros, simplify, sympify, Rational, Integer


# ---------------------------------------------------------------------------
# Matchgate unitary recognition (Valiant 2002 condition)
# ---------------------------------------------------------------------------

def is_matchgate_unitary(U):
    """Check whether a 4x4 unitary U is a matchgate (Valiant 2002).

    A 4x4 matrix is a matchgate iff it has the block-diagonal structure

        [[a, 0, 0, b],
         [0, e, f, 0],
         [0, g, h, 0],
         [c, 0, 0, d]]

    with det([[a, b], [c, d]]) = det([[e, f], [g, h]]).

    Returns:
        bool: True iff U has the matchgate form (block structure + determinant
        equality). Does NOT check unitarity itself; the caller is responsible
        if that matters.
    """
    if not isinstance(U, Matrix):
        U = Matrix(U)
    if U.shape != (4, 4):
        return False

    # Block structure: entries outside the {00, 03, 11, 12, 21, 22, 30, 33} pattern must be zero.
    nonzero_positions = {(0, 0), (0, 3), (3, 0), (3, 3),
                         (1, 1), (1, 2), (2, 1), (2, 2)}
    for i in range(4):
        for j in range(4):
            if (i, j) not in nonzero_positions:
                if simplify(U[i, j]) != 0:
                    return False

    # Determinant equality of the two 2x2 blocks.
    outer_det = U[0, 0] * U[3, 3] - U[0, 3] * U[3, 0]
    inner_det = U[1, 1] * U[2, 2] - U[1, 2] * U[2, 1]
    if simplify(outer_det - inner_det) != 0:
        return False
    return True


# ---------------------------------------------------------------------------
# FreeFermionCircuit: covariance-matrix simulator
# ---------------------------------------------------------------------------

class FreeFermionCircuit:
    """Polynomial-time simulator for matchgate / free-fermion quantum circuits.

    State: a fermionic Gaussian state on n qubits, represented by its 2n x 2n
    real antisymmetric covariance matrix M (in the Majorana basis under the
    Jordan-Wigner convention; see module docstring).

    Initial state: the vacuum |00...0>.

    Updates: matchgate gates on adjacent qubits, applied as 4x4 orthogonal
    rotations on the corresponding 4 Majorana indices. Each gate updates M in
    O(n) work (the relevant 4 rows/columns); a circuit of G gates costs
    O(G * n) total. Compare to state-vector simulation: O(G * 2^n) memory,
    O(G * n * 2^n) time -- exponential.

    Observables (this prototype): <sigma_z^(j)> = M[2j-2, 2j-1] (0-indexed).
    """

    def __init__(self, n_qubits: int):
        if n_qubits < 1:
            raise ValueError(f"n_qubits must be >= 1, got {n_qubits}")
        self.n_qubits = n_qubits
        self.n_majorana = 2 * n_qubits
        self._M = self._vacuum_covariance_matrix(n_qubits)

    @property
    def covariance(self) -> Matrix:
        """The current covariance matrix (2n x 2n real antisymmetric)."""
        return Matrix(self._M)

    @staticmethod
    def _vacuum_covariance_matrix(n_qubits: int) -> Matrix:
        """M_vac = diag_block([[0, 1], [-1, 0]], n times)."""
        n = 2 * n_qubits
        M = zeros(n, n)
        for j in range(n_qubits):
            # Block at rows/cols 2j, 2j+1 (0-indexed).
            M[2 * j, 2 * j + 1] = 1
            M[2 * j + 1, 2 * j] = -1
        return M

    def apply_majorana_rotation(self, R, qubit_pair: Tuple[int, int]):
        """Apply a 4x4 orthogonal Majorana rotation R to qubits (q1, q2).

        The qubits must be adjacent: qubit_pair = (j, j+1) for some j in
        [0, n_qubits - 2] (0-indexed).

        R acts on the four Majorana operators c_{2j}, c_{2j+1}, c_{2j+2},
        c_{2j+3} (0-indexed). The covariance matrix updates as
        M -> R_full @ M @ R_full.T where R_full is R extended to the full
        2n x 2n space (identity on other Majorana indices).

        Args:
            R: a 4x4 orthogonal matrix (sympy Matrix or convertible).
            qubit_pair: (q1, q2) with q2 == q1 + 1.

        Raises:
            ValueError: if R is not 4x4 or qubits are not adjacent.
        """
        if not isinstance(R, Matrix):
            R = Matrix(R)
        if R.shape != (4, 4):
            raise ValueError(f"R must be 4x4, got {R.shape}")
        q1, q2 = qubit_pair
        if q2 != q1 + 1:
            raise ValueError(
                f"qubits must be adjacent: got ({q1}, {q2}); v0.1.2 supports only nearest-neighbor matchgate gates"
            )
        if q1 < 0 or q2 >= self.n_qubits:
            raise ValueError(f"qubit indices ({q1}, {q2}) out of range [0, {self.n_qubits - 1}]")

        # The four Majorana indices affected: 2*q1, 2*q1+1, 2*q2, 2*q2+1.
        idx = [2 * q1, 2 * q1 + 1, 2 * q2, 2 * q2 + 1]

        # Update M in-place: only the rows/cols at idx change non-trivially.
        # M -> R_full M R_full^T. The relevant block manipulation:
        # For the 4 rows at idx, replace with R @ M[idx, :].
        # For the 4 cols at idx, replace with M[:, idx] @ R^T.
        # Equivalent: a 4x4 block + the 4x(n-4) off-diagonal block update.

        # Step 1: M' = M; transform rows at idx.
        # M'[idx, :] = R @ M[idx, :]
        M = self._M
        new_rows = R * M[idx, :]
        for i, gi in enumerate(idx):
            for j in range(self.n_majorana):
                M[gi, j] = new_rows[i, j]

        # Step 2: transform cols at idx (now M' has new rows; apply R^T from right on cols).
        # M''[:, idx] = M'[:, idx] @ R^T
        new_cols = M[:, idx] * R.T
        for j_idx, gj in enumerate(idx):
            for i in range(self.n_majorana):
                M[i, gj] = new_cols[i, j_idx]

        self._M = M

    def expectation_z(self, qubit: int):
        """<sigma_z^(qubit)> = M[2*qubit, 2*qubit+1].

        For the vacuum |00...0>, this is +1 for all qubits.
        """
        if qubit < 0 or qubit >= self.n_qubits:
            raise ValueError(f"qubit {qubit} out of range [0, {self.n_qubits - 1}]")
        return self._M[2 * qubit, 2 * qubit + 1]

    def expectation_z_all(self):
        """List of <sigma_z^(j)> for j = 0, 1, ..., n_qubits - 1."""
        return [self.expectation_z(j) for j in range(self.n_qubits)]


# ---------------------------------------------------------------------------
# Canonical matchgate Majorana rotations
# ---------------------------------------------------------------------------

def majorana_rotation_z_left(theta) -> Matrix:
    """Z-rotation on the LEFT qubit of the pair: U = exp(-i theta/2 * Z_{q1}).

    Action on the local 4 Majoranas (c_{2q1}, c_{2q1+1}, c_{2q2}, c_{2q2+1}):
    rotates the first pair (c_{2q1}, c_{2q1+1}) by angle theta, leaves the
    second pair (c_{2q2}, c_{2q2+1}) untouched.
    """
    from sympy import cos, sin
    c = cos(theta)
    s = sin(theta)
    return Matrix([
        [c, -s, 0, 0],
        [s,  c, 0, 0],
        [0,  0, 1, 0],
        [0,  0, 0, 1],
    ])


def majorana_rotation_z_right(theta) -> Matrix:
    """Z-rotation on the RIGHT qubit of the pair: U = exp(-i theta/2 * Z_{q2}).

    Action on the local 4 Majoranas: rotates the second pair (c_{2q2}, c_{2q2+1})
    by angle theta, leaves the first pair (c_{2q1}, c_{2q1+1}) untouched.
    """
    from sympy import cos, sin
    c = cos(theta)
    s = sin(theta)
    return Matrix([
        [1, 0, 0,  0],
        [0, 1, 0,  0],
        [0, 0, c, -s],
        [0, 0, s,  c],
    ])


def majorana_rotation_xx(theta) -> Matrix:
    """Joint-XX rotation: U = exp(-i theta/2 * X_{q1} X_{q2}).

    Action on the local 4 Majoranas: rotates the CROSS pair (c_{2q1+1}, c_{2q2}),
    leaves the outer pair (c_{2q1}, c_{2q2+1}) untouched.

    In Majorana operator language, X_{q1} X_{q2} = -i c_{2q1+1} c_{2q2} (in our
    Jordan-Wigner convention), so the generator is bilinear in c_{2q1+1} and c_{2q2},
    producing a 2D rotation in that plane.
    """
    from sympy import cos, sin
    c = cos(theta)
    s = sin(theta)
    return Matrix([
        [1, 0,  0, 0],
        [0, c, -s, 0],
        [0, s,  c, 0],
        [0, 0,  0, 1],
    ])


def majorana_rotation_yy(theta) -> Matrix:
    """Joint-YY rotation: U = exp(-i theta/2 * Y_{q1} Y_{q2}).

    Action on the local 4 Majoranas: rotates the OUTER pair (c_{2q1}, c_{2q2+1}),
    leaves the cross pair (c_{2q1+1}, c_{2q2}) untouched.

    Y_{q1} Y_{q2} = i c_{2q1} c_{2q2+1} in our Jordan-Wigner convention.
    Heisenberg evolution under H = (1/2) Y_{q1} Y_{q2}:
        c_{2q1}    -> c_{2q1} cos(theta) + c_{2q2+1} sin(theta)
        c_{2q2+1}  -> -c_{2q1} sin(theta) + c_{2q2+1} cos(theta)
    """
    from sympy import cos, sin
    c = cos(theta)
    s = sin(theta)
    return Matrix([
        [c,  0, 0, s],
        [0,  1, 0, 0],
        [0,  0, 1, 0],
        [-s, 0, 0, c],
    ])
