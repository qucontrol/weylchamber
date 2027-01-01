"""Cartan decomposition of two-qubit gates."""

import numpy as np
import qutip
from qutip import Qobj

from ._types import Gate
from .coordinates import canonical_gate
from .gates import Qmagic, SxSx, SySy, SzSz

__all__ = ['cartan_decomposition']

_Q = Qmagic.full()

_SIGMA = [op.full() for op in (qutip.sigmax(), qutip.sigmay(), qutip.sigmaz())]

_SIGMA_SIGMA = [op.full() for op in (SxSx, SySy, SzSz)]


def cartan_decomposition(U: Gate) -> tuple[Qobj, Qobj, Qobj]:
    r"""Calculate the Cartan decomposition of the given `U` in U(4).

    $$
    \Op{U} = e^{i \alpha} \Op{k}_1  \Op{A}  \Op{k}_2
    $$

    Arguments:

    - `U` ({class}`qutip.Qobj` or {class}`numpy.ndarray`): Two-qubit quantum
      gate. Must be unitary.

    Returns a tuple $(\Op{k}_1, \Op{A}, \Op{k}_2)$ of {class}`qutip.Qobj`,
    where $\Op{k}_1$ and $\Op{k}_2$ are local operations in SU(2) × SU(2), and
    $\Op{A}$ is the {func}`.canonical_gate` for the Weyl chamber coordinates of
    `U`.

    Raises:

    - `ValueError`: If `U` is not a unitary 4×4 matrix

    Example:

    The global phase is not part of the result. It follows from the product of
    the three factors:

    ```python
    >>> U = qutip.core.gates.cnot()
    >>> k1, A, k2 = cartan_decomposition(U)
    >>> phase_factor = ((k1 * A * k2).dag() * U).tr() / 4
    >>> assert (phase_factor * k1 * A * k2 - U).norm() < 1e-13

    ```

    :::{note}
    The phase factor $e^{i \alpha}$ is one of the four values of
    $(\det \Op{U})^{\frac{1}{4}}$, but not necessarily the principal one.

    The local operations are not unique. If $\Op{U}$ is on a face of the Weyl
    chamber other than $c_3 = 0$, they have continuous degrees of freedom.

    If you are working with a logical subspace, you should unitarize `U` before
    calculating the Cartan decomposition. Deviations from unitarity below
    $10^{-8}$ are allowed; the result is then the decomposition of the closest
    unitary matrix.
    :::

    See [Zhang et al., Phys. Rev. A 67, 042313
    (2003)](https://doi.org/10.1103/PhysRevA.67.042313) and [Bullock and
    Markov, Phys. Rev. A 68, 012318
    (2003)](https://doi.org/10.1103/PhysRevA.68.012318).
    """
    if isinstance(U, Qobj):
        U = U.full()
    U = np.array(U, dtype=np.complex128)
    if U.shape != (4, 4):
        raise ValueError("Gates must have a 4×4 shape")
    if not np.linalg.norm(U.conj().T @ U - np.identity(4)) < 1e-8:
        raise ValueError("U must be unitary")
    V, _, Wh = np.linalg.svd(U)
    U = V @ Wh  # closest unitary matrix

    # In the magic basis, UB = O_1 F O_2 with O_1, O_2 in SO(4) and the
    # diagonal matrix F = exp(i θ). Thus, O_2 diagonalizes m = O_2^T F^2 O_2.
    UB = _Q.conj().T @ U @ _Q
    m = UB.T @ UB
    O_2 = _real_eigenbasis(m)
    theta = np.angle(np.diag(O_2 @ m @ O_2.T)) / 2
    O_1 = (UB @ O_2.T * np.exp(-1j * theta)).real
    # Orthogonal matrices with determinant -1 correspond to a local operation
    # multiplied with SWAP
    if np.linalg.det(O_1) < 0:
        theta[0] += np.pi
        O_1[:, 0] *= -1

    c = np.array(
        [theta[0] + theta[1], theta[1] + theta[3], theta[0] + theta[3]]
    )
    c = (c - np.sum(theta) / 2) / np.pi
    k1 = _Q @ O_1 @ _Q.conj().T
    k2 = _Q @ O_2 @ _Q.conj().T
    k1, c, k2 = _move_to_weyl_chamber(k1, c, k2)

    dims = [[2, 2], [2, 2]]
    return Qobj(k1, dims=dims), canonical_gate(*c), Qobj(k2, dims=dims)


def _real_eigenbasis(m):
    """Return a matrix O in SO(4) for which O m O^T is diagonal.

    The matrix `m` must be unitary and symmetric. Its eigenvectors can be
    chosen as real, but the eigenvectors that {func}`numpy.linalg.eig` returns
    for degenerate eigenvalues are neither real nor orthogonal. They are
    accurate only if the eigenvalues are well separated.

    Instead, this diagonalizes the real symmetric matrix Re[exp(-i φ) m], which
    has the same eigenvectors, unless φ is such that two different eigenvalues
    of `m` have the same real part. Each of the six pairs of eigenvalues
    excludes one value of φ (modulo π). Thus, for at least one out of seven
    equidistant values, the eigenvalues are as well separated as those of `m`,
    up to a factor sin(π/14).
    """
    smallest_error = np.inf
    for phi in np.arange(7) * np.pi / 7:
        _, V = np.linalg.eigh((np.exp(-1j * phi) * m).real)
        D = V.T @ m @ V
        error = np.linalg.norm(D - np.diag(np.diag(D)))
        if error < smallest_error:
            smallest_error = error
            O = V.T
    if np.linalg.det(O) < 0:
        O[0] *= -1
    return O


def _move_to_weyl_chamber(k1, c, k2, tol=1e-12):
    """Move the coordinates `c` (in units of π) into the Weyl chamber.

    Return new `k1`, `c`, `k2` so that k1 A(c) k2 is unchanged, up to a global
    phase. On the base of the chamber (c3 = 0), choose the point with
    c1 <= 0.5.
    """
    c = np.array(c)

    def shift(i, n):
        """Add n to c[i]."""
        nonlocal k2
        c[i] += n
        if n % 2 != 0:
            k2 = -_SIGMA_SIGMA[i] @ k2  # -σσ = (iσ)(iσ) is in SU(2) x SU(2)

    def conjugate(V):
        nonlocal k1, k2
        k1 = k1 @ V
        k2 = V.conj().T @ k2

    def flip(i, j):
        """Reverse the signs of c[i] and c[j]."""
        conjugate(np.kron(1j * _SIGMA[3 - i - j], np.identity(2)))
        c[[i, j]] *= -1

    def sort():
        """Sort c in descending order."""
        for i, j in [(0, 1), (1, 2), (0, 1)]:
            if c[i] < c[j]:
                R = (np.identity(2) + 1j * _SIGMA[3 - i - j]) / np.sqrt(2)
                conjugate(np.kron(R, R))
                c[[i, j]] = c[[j, i]]

    for i in range(3):
        shift(i, -int(np.floor(c[i] + tol)))
    sort()
    if c[0] + c[1] > 1 + tol:
        flip(0, 1)
        shift(0, 1)
        shift(1, 1)
        sort()
    if c[2] < tol and c[0] > 0.5 + tol:
        flip(0, 2)
        shift(0, 1)
        sort()
    return k1, c, k2
