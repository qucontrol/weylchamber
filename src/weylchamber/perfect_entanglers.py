"""Perfect entanglers, and the functional for their optimization.

The perfect entanglers are the two-qubit gates that can generate a maximally
entangled state from a separable state. They form a polyhedron in the Weyl
chamber.
"""

import numpy as np
import qutip
from numpy import pi, sin

from ._types import CTuple
from .coordinates import c1c2c3, from_magic, weyl_region
from .gates import Qmagic
from .gates import bell_basis as get_bell_basis
from .gates import gate as construct_gate
from .gates import mapped_basis as apply_gate

__all__ = [
    'project_to_PE',
    'F_PE',
    'concurrence',
    'make_PE_krotov_chi_constructor',
]


# Dictionary of Weyl chamber region name to normal vectors for the surface
# that separates the region from the polyhedron of perfect entanglers (pointing
# outwards from the PE polyhedron). The three regions are:
#
# * 'W0': region from the origin point (O) to the PE polyhedron
# * 'W0*': region from the A1 point to the PE polyhedron
# * 'W1': region from the A3 point (SWAP gate) to the PE polyhedron
_normal = {
    'W0': (np.sqrt(2.0) / 2.0) * np.array((-1, -1, 0)),
    'W0*': (np.sqrt(2.0) / 2.0) * np.array((1, -1, 0)),
    'W1': (np.sqrt(2.0) / 2.0) * np.array((0, 1, 1)),
}


# Dictionary of anchor points for the normal vectors (i.e., an arbitrary point
# on the surface that separates the region specified by the key from the
# perfect entanglers polyhedron)
_anchor = {
    'W0': np.array((0.5, 0, 0)),
    'W0*': np.array((0.5, 0, 0)),
    'W1': np.array((0.5, 0.5, 0)),
}


def project_to_PE(c1: float, c2: float, c3: float, check_weyl=True) -> CTuple:
    """Project onto the boundary surface of the perfect entanglers.

    Arguments:

    - `c1`, `c2`, `c3` (`float`): Weyl chamber coordinates, in units of π
    - `check_weyl` (`bool`): If `True`, raise an exception if the point is
      outside of the Weyl chamber

    Returns the new point $(c_1', c_2', c_3')$ obtained by projecting the
    given input point $(c_1, c_2, c_3)$ onto the closest boundary of the
    perfect entanglers polyhedron ({class}`numpy.ndarray`). If the input point
    already is a perfect entangler, it is returned unchanged (`tuple` of
    `float`).

    Raises:

    - `ValueError`: If `check_weyl` is `True` and the point is outside of the
      Weyl chamber

    Example:

    ```python
    >>> from weylchamber.visualize import WeylChamber
    >>> print("%.2f, %.2f, %.2f" % tuple(project_to_PE(*WeylChamber.A3)))
    0.50, 0.25, 0.25
    >>> print("%.3f, %.3f, %.3f" % tuple(project_to_PE(0.5, 0.5, 0.25)))
    0.500, 0.375, 0.125
    >>> print("%.3f, %.3f, %.3f" % tuple(project_to_PE(0.25, 0, 0)))
    0.375, 0.125, 0.000
    >>> print("%.3f, %.3f, %.3f" % tuple(project_to_PE(0.75, 0, 0)))
    0.625, 0.125, 0.000
    >>> res = project_to_PE(0.3125, 0.0625, 0.01)
    >>> print("%.3f, %.3f, %.3f" % tuple(res))
    0.375, 0.125, 0.010
    >>> print("%.1f, %.1f, %.1f" % tuple(project_to_PE(0.5, 0, 0)))
    0.5, 0.0, 0.0
    >>> print("%.1f, %.1f, %.1f" % tuple(project_to_PE(0.5, 0.2, 0.2)))
    0.5, 0.2, 0.2
    >>> try:
    ...     project_to_PE(1.0, 0.5, 0)
    ... except ValueError as e:
    ...     print(e)
    (1, 0.5, 0) is not in the Weyl chamber

    ```
    """
    region = weyl_region(c1, c2, c3, check_weyl=check_weyl)
    if region == 'PE':
        return c1, c2, c3
    else:
        p = np.array((c1, c2, c3))
        n = _normal[region]
        a = _anchor[region]
        return p - np.inner((p - a), n) * n


def concurrence(c1: float, c2: float, c3: float) -> float:
    r"""Calculate the concurrence directly from the Weyl chamber coordinates.

    The concurrence is 1 inside the perfect entanglers polyhedron. Elsewhere in
    the Weyl chamber, it is

    $$
    \max_{i \neq j} \Abs{\sin\left(\pi (c_i \pm c_j)\right)}.
    $$

    Arguments:

    - `c1`, `c2`, `c3` (`float`): Weyl chamber coordinates, in units of π

    Returns the concurrence (`float`).

    Example:

    ```python
    >>> import qutip
    >>> from weylchamber.coordinates import c1c2c3
    >>> '%.1f' % concurrence(*c1c2c3(qutip.core.gates.swap()))
    '0.0'
    >>> '%.1f' % concurrence(*c1c2c3(qutip.core.gates.cnot()))
    '1.0'
    >>> '%.1f' % concurrence(*c1c2c3(qutip.identity([2, 2])))
    '0.0'

    ```
    """
    if ((c1 + c2) >= 0.5) and (c1 - c2 <= 0.5) and ((c2 + c3) <= 0.5):
        # if we're inside the perfect-entangler polyhedron in the Weyl chamber
        # the concurrence is 1 by definition. the "regular" formula gives wrong
        # results in this case.
        return 1.0
    else:
        c1_c2_c3 = np.array([c1, c2, c3])
        c3_c1_c2 = np.roll(c1_c2_c3, 1)
        m = np.concatenate((c1_c2_c3 - c3_c1_c2, c1_c2_c3 + c3_c1_c2))
        res = np.max(abs(sin(pi * m)))
        if abs(res) < 1e-15:
            return 0.0
        elif abs(res - 1) < 1e-15:
            return 1.0
        return float(res)


def F_PE(g1: float, g2: float, g3: float) -> float:
    r"""Evaluate the perfect-entanglers functional.

    $$
    F_{PE} = g_3 \sqrt{g_1^2 + g_2^2} - g_1
    $$

    The functional is zero on the surfaces that separate the perfect entanglers
    polyhedron from the other regions of the Weyl chamber. It is positive in
    the regions `'W0'` and `'W0*'` of the Weyl chamber, and negative in the
    region `'W1'`, see {func}`.point_in_region`. Inside the polyhedron, it can
    have either sign.

    Arguments:

    - `g1`, `g2`, `g3` (`float`): Local invariants, see {func}`.g1g2g3`

    Returns the value of the functional (`float`).

    Example:

    ```python
    >>> import qutip
    >>> from weylchamber.local_invariants import g1g2g3
    >>> "%.1f" % F_PE(*g1g2g3(qutip.core.gates.cnot()))
    '0.0'
    >>> "%.1f" % F_PE(*g1g2g3(qutip.identity([2, 2])))
    '2.0'

    ```
    """
    return g3 * (g1**2 + g2**2) ** 0.5 - g1 + 0.0


def make_PE_krotov_chi_constructor(canonical_basis, unitarity_weight=0):
    r"""Constructor for the states $\ket{\chi_i}$ in a PE optimization.

    The returned `chi_constructor` determines the boundary condition of the
    backward propagation in an optimization towards a perfect entangler in
    Krotov's method, based on the forward propagation of the Bell states. In
    detail, it calculates

    $$
    \ket{\chi_{i}}
    = -\left.\frac{\partial F_{PE}}{\partial \bra{\phi_i}}
      \right\vert_{\ket{\phi_{i}(T)}}
    $$

    for all $i$, with $\ket{\phi_{0}(T)}, \dots, \ket{\phi_{3}(T)}$ the
    forward-propagated Bell states at final time $T$, cf. Eq. (33b) in
    [Goerz et al., Phys. Rev. A 91, 062307
    (2015)](https://doi.org/10.1103/PhysRevA.91.062307). $F_{PE}$ is the
    perfect-entanglers functional {func}`.F_PE`. For the details of the
    derivative, see Appendix G in [M. H. Goerz, *Optimizing Robust Quantum
    Gates in Open Quantum Systems*, PhD thesis, University of Kassel
    (2015)](https://michaelgoerz.net/research/diss_goerz.pdf).

    In the region `'W1'` of the Weyl chamber (see {func}`.point_in_region`),
    where $F_{PE}$ is negative, the states have the opposite sign, so that the
    optimization goes towards the perfect entanglers, not towards SWAP.

    Arguments:

    - `canonical_basis` (`list` of {class}`qutip.Qobj`): A list of four basis
      states that define the canonical basis $\ket{00}$, $\ket{01}$,
      $\ket{10}$, and $\ket{11}$ of the logical subspace
    - `unitarity_weight` (`float`): A weight in [0, 1] that determines how much
      emphasis is placed on maintaining population in the logical subspace.
      Values outside of this range are clipped.

    Returns a function `chi_constructor(fw_states_T, **kwargs)` that receives
    the result of a forward propagation of the Bell states (obtained from
    `canonical_basis` via {func}`.bell_basis`), and returns a list of states
    $\ket{\chi_{i}}$ that are the boundary condition for the backward
    propagation in Krotov's method. Keyword arguments other than `fw_states_T`
    are ignored.
    """

    bell_basis = get_bell_basis(canonical_basis)

    w = unitarity_weight
    if w < 0:
        w = 0
    if w > 1:
        w = 1

    def chi_constructor(fw_states_T, **kwargs):
        # **kwargs is ignored, it exists so that the chi_constructor fits the
        # krotov API directly
        UB = construct_gate(bell_basis, fw_states_T)
        A = (Qmagic * _get_a_kl_PE(UB)) / 2

        chis = apply_gate(A, canonical_basis)

        # unitarity corrections
        n = len(fw_states_T)
        chis_out = []
        for i in range(n):
            bell_proj = qutip.Qobj(np.zeros(shape=fw_states_T[i].shape))
            for j in range(n):
                bell_proj += (
                    bell_basis[j].overlap(fw_states_T[i]) * bell_basis[j]
                )
            chis_out.append((1.0 - w) * chis[i] + 0.25 * w * bell_proj)
        return chis_out

    return chi_constructor


def _get_a_kl_PE(UB):
    """Return the coefficient matrix for the perfect-entanglers functional.

    Arguments:

    - `UB` ({class}`qutip.Qobj`): The achieved two-qubit gate, in the Bell
      basis

    Returns the 4×4 matrix of the coefficients `A_kl` ({class}`qutip.Qobj`).
    """

    # Compute auxiliary scalar quantities
    detU = _cmat4_det(UB)
    rcdetU1 = 1.0 / detU
    mU = UB.trans() * UB
    tr_mU = mU.tr()
    tr_mU_sq = (mU * mU).tr()
    g3 = 0.25 * (tr_mU**2 - tr_mU_sq)
    Re2Tr = np.real(tr_mU) ** 2 / 16.0  # This contains already the 1/16 factor
    Im2Tr = np.imag(tr_mU) ** 2 / 16.0  # This contains already the 1/16 factor
    Tr2 = tr_mU**2 / 16.0  # This contains already the 1/16 factor

    # `alpha` and `beta` are the real and imaginary part of `UB`, respectively
    alpha = np.zeros(shape=(4, 4))
    beta = np.zeros(shape=(4, 4))
    for i in range(4):
        for j in range(4):
            alpha[i, j] = np.real(UB[i, j])
            beta[i, j] = np.imag(UB[i, j])
    alpha = qutip.Qobj(alpha)
    beta = qutip.Qobj(beta)

    # The c1c2c3 function expects `UB` to be given in the canonical basis, thus
    # we have to convert it from the Bell basis on input
    c1, c2, c3 = c1c2c3(from_magic(UB))

    drcdetU1dAlpha = np.zeros(shape=(4, 4), dtype=complex)
    drcdetU1dBeta = np.zeros(shape=(4, 4), dtype=complex)
    dg3dAlpha = np.zeros(shape=(4, 4), dtype=complex)
    dg3dBeta = np.zeros(shape=(4, 4), dtype=complex)
    dRe2TrdAlpha = np.zeros(shape=(4, 4))
    dRe2TrdBeta = np.zeros(shape=(4, 4))
    dIm2TrdAlpha = np.zeros(shape=(4, 4))
    dIm2TrdBeta = np.zeros(shape=(4, 4))
    dTr2dAlpha = np.zeros(shape=(4, 4), dtype=complex)
    dTr2dBeta = np.zeros(shape=(4, 4), dtype=complex)

    # Compute auxiliary matrix quantities
    for a in range(4):
        for b in range(4):

            drcdetU1dAlpha[a, b] = -_dDetUdAlpha(UB, a, b) / detU**2
            drcdetU1dBeta[a, b] = -_dDetUdBeta(UB, a, b) / detU**2

            for k in range(4):
                for i in range(4):
                    dg3dAlpha[a, b] = (
                        dg3dAlpha[a, b]
                        + alpha[a, b] * alpha[k, i] * alpha[k, i]
                        - alpha[a, b] * beta[k, i] * beta[k, i]
                        - 2.0 * beta[a, b] * alpha[k, i] * beta[k, i]
                        - alpha[k, i] * alpha[a, i] * alpha[k, b]
                        + alpha[k, b] * beta[a, i] * beta[k, i]
                        + 2.0 * beta[k, b] * alpha[a, i] * beta[k, i]
                    )
                    dg3dBeta[a, b] = (
                        dg3dBeta[a, b]
                        + beta[a, b] * beta[k, i] * beta[k, i]
                        - beta[a, b] * alpha[k, i] * alpha[k, i]
                        - 2.0 * alpha[a, b] * alpha[k, i] * beta[k, i]
                        - beta[k, i] * beta[a, i] * beta[k, b]
                        + beta[k, b] * alpha[a, i] * alpha[k, i]
                        + 2.0 * alpha[k, b] * beta[a, i] * alpha[k, i]
                    )
                    dg3dAlpha[a, b] = dg3dAlpha[a, b] + 1j * (
                        +beta[a, b] * alpha[k, i] * alpha[k, i]
                        - beta[a, b] * beta[k, i] * beta[k, i]
                        + 2.0 * alpha[a, b] * alpha[k, i] * beta[k, i]
                        - alpha[a, i] * alpha[k, i] * beta[k, b]
                        - alpha[k, b] * alpha[k, i] * beta[a, i]
                        - alpha[k, b] * alpha[a, i] * beta[k, i]
                        + beta[a, i] * beta[k, i] * beta[k, b]
                    )
                    dg3dBeta[a, b] = dg3dBeta[a, b] + 1j * (
                        -alpha[a, b] * beta[k, i] * beta[k, i]
                        + alpha[a, b] * alpha[k, i] * alpha[k, i]
                        - 2.0 * beta[a, b] * beta[k, i] * alpha[k, i]
                        + beta[a, i] * beta[k, i] * alpha[k, b]
                        + beta[k, b] * beta[k, i] * alpha[a, i]
                        + beta[k, b] * beta[a, i] * alpha[k, i]
                        - alpha[a, i] * alpha[k, i] * alpha[k, b]
                    )

            for k in range(4):
                for i in range(4):
                    dTr2dAlpha[a, b] = (
                        dTr2dAlpha[a, b]
                        + 0.25 * alpha[a, b] * alpha[k, i] * alpha[k, i]
                        - 0.25 * alpha[a, b] * beta[k, i] * beta[k, i]
                        - 0.50 * beta[a, b] * alpha[k, i] * beta[k, i]
                    )
                    dTr2dBeta[a, b] = (
                        dTr2dBeta[a, b]
                        + 0.25 * beta[a, b] * beta[k, i] * beta[k, i]
                        - 0.25 * beta[a, b] * alpha[k, i] * alpha[k, i]
                        - 0.50 * alpha[a, b] * beta[k, i] * alpha[k, i]
                    )
                    dTr2dAlpha[a, b] = dTr2dAlpha[a, b] + 1j * (
                        +0.25 * beta[a, b] * alpha[k, i] * alpha[k, i]
                        - 0.25 * beta[a, b] * beta[k, i] * beta[k, i]
                        + 0.50 * alpha[a, b] * alpha[k, i] * beta[k, i]
                    )
                    dTr2dBeta[a, b] = dTr2dBeta[a, b] + 1j * (
                        -0.25 * alpha[a, b] * beta[k, i] * beta[k, i]
                        + 0.25 * alpha[a, b] * alpha[k, i] * alpha[k, i]
                        - 0.50 * beta[a, b] * beta[k, i] * alpha[k, i]
                    )

            for k in range(4):
                for i in range(4):
                    dRe2TrdAlpha[a, b] = dRe2TrdAlpha[a, b] + np.real(
                        0.25 * alpha[a, b] * alpha[k, i] * alpha[k, i]
                        - 0.25 * alpha[a, b] * beta[k, i] * beta[k, i]
                    )
                    dRe2TrdBeta[a, b] = dRe2TrdBeta[a, b] + np.real(
                        0.25 * beta[a, b] * beta[k, i] * beta[k, i]
                        - 0.25 * beta[a, b] * alpha[k, i] * alpha[k, i]
                    )
                    dIm2TrdAlpha[a, b] = dIm2TrdAlpha[a, b] + np.real(
                        0.50 * alpha[k, i] * beta[a, b] * beta[k, i]
                    )
                    dIm2TrdBeta[a, b] = dIm2TrdBeta[a, b] + np.real(
                        0.50 * beta[k, i] * alpha[a, b] * alpha[k, i]
                    )

    # Construct the a_kl coefficients with the previously computed quantities
    a_kl_coeffs = np.zeros(shape=(4, 4), dtype=complex)
    for l in range(4):
        for k in range(4):
            a_kl_coeffs[k, l] = np.real(
                -drcdetU1dAlpha[k, l] * g3 * Re2Tr
                - rcdetU1 * dg3dAlpha[k, l] * Re2Tr
                - rcdetU1 * g3 * dRe2TrdAlpha[k, l]
                - drcdetU1dAlpha[k, l] * g3 * Im2Tr
                - rcdetU1 * dg3dAlpha[k, l] * Im2Tr
                - rcdetU1 * g3 * dIm2TrdAlpha[k, l]
                + drcdetU1dAlpha[k, l] * Tr2
                + rcdetU1 * dTr2dAlpha[k, l]
            ) + 1j * np.real(
                -drcdetU1dBeta[k, l] * g3 * Re2Tr
                - rcdetU1 * dg3dBeta[k, l] * Re2Tr
                - rcdetU1 * g3 * dRe2TrdBeta[k, l]
                - drcdetU1dBeta[k, l] * g3 * Im2Tr
                - rcdetU1 * dg3dBeta[k, l] * Im2Tr
                - rcdetU1 * g3 * dIm2TrdBeta[k, l]
                + drcdetU1dBeta[k, l] * Tr2
                + rcdetU1 * dTr2dBeta[k, l]
            )

    if c2 + c3 > 0.5:
        # UB is in the W1 region of the Weyl chamber (between the PE polyhedron
        # and the SWAP gate at the A3 point). In this region, the PE-functional
        # has the wrong sign (cf. Fig 6.1 in Goerz, PhD Thesis, Kassel).
        a_kl_coeffs = -a_kl_coeffs
        # Without this corrections, gates would be pushed towards [SWAP]

    return qutip.Qobj(a_kl_coeffs, dims=[[2, 2], [2, 2]])


def _cmat4_det(m):
    r"""Calculate the complex determinant of a 4×4 matrix.

    Arguments:

    - `m` ({class}`qutip.Qobj`): A 4×4 quantum gate for a two-qubit system

    Returns the determinant $\det(m)$ (`complex`).
    """
    d = (
        m[0, 3] * m[1, 2] * m[2, 1] * m[3, 0]
        - m[0, 2] * m[1, 3] * m[2, 1] * m[3, 0]
        - m[0, 3] * m[1, 1] * m[2, 2] * m[3, 0]
        + m[0, 1] * m[1, 3] * m[2, 2] * m[3, 0]
        + m[0, 2] * m[1, 1] * m[2, 3] * m[3, 0]
        - m[0, 1] * m[1, 2] * m[2, 3] * m[3, 0]
        - m[0, 3] * m[1, 2] * m[2, 0] * m[3, 1]
        + m[0, 2] * m[1, 3] * m[2, 0] * m[3, 1]
        + m[0, 3] * m[1, 0] * m[2, 2] * m[3, 1]
        - m[0, 0] * m[1, 3] * m[2, 2] * m[3, 1]
        - m[0, 2] * m[1, 0] * m[2, 3] * m[3, 1]
        + m[0, 0] * m[1, 2] * m[2, 3] * m[3, 1]
        + m[0, 3] * m[1, 1] * m[2, 0] * m[3, 2]
        - m[0, 1] * m[1, 3] * m[2, 0] * m[3, 2]
        - m[0, 3] * m[1, 0] * m[2, 1] * m[3, 2]
        + m[0, 0] * m[1, 3] * m[2, 1] * m[3, 2]
        + m[0, 1] * m[1, 0] * m[2, 3] * m[3, 2]
        - m[0, 0] * m[1, 1] * m[2, 3] * m[3, 2]
        - m[0, 2] * m[1, 1] * m[2, 0] * m[3, 3]
        + m[0, 1] * m[1, 2] * m[2, 0] * m[3, 3]
        + m[0, 2] * m[1, 0] * m[2, 1] * m[3, 3]
        - m[0, 0] * m[1, 2] * m[2, 1] * m[3, 3]
        - m[0, 1] * m[1, 0] * m[2, 2] * m[3, 3]
        + m[0, 0] * m[1, 1] * m[2, 2] * m[3, 3]
    )
    return d


def _dDetUdAlpha(U, a, b):
    r"""Calculate the derivative of det(U) for the real part of U[a, b].

    $$
    \partial \det(U) / \partial \alpha_{a,b} = \det(U'_{a,b})
    $$

    where $U'_{a,b}$ is constructed from $U$ by replacing the row $a$ with the
    unit vector $b$, and $\alpha$ is the real part of $U$.

    Arguments:

    - `U` ({class}`qutip.Qobj`): A 4×4 quantum gate for a two-qubit system
    - `a` (`int`): The row index $a$
    - `b` (`int`): The column index $b$

    Returns the derivative as specified by $a$ and $b$ (`complex`).
    """
    U_prime = np.zeros(shape=(4, 4), dtype=complex)
    for i in range(4):
        for j in range(4):
            if i == a:
                U_prime[i, j] = 0
            else:
                U_prime[i, j] = U[i, j]
    U_prime[a, b] = 1
    return _cmat4_det(qutip.Qobj(U_prime))


def _dDetUdBeta(U, a, b):
    r"""Calculate the derivative of det(U) for the imaginary part of U[a, b].

    $$
    \partial \det(U) / \partial \beta_{a,b} = i \det(U'_{a,b})
    $$

    where $U'_{a,b}$ is constructed from $U$ by replacing the row $a$ with the
    unit vector $b$, and $\beta$ is the imaginary part of $U$.

    Arguments:

    - `U` ({class}`qutip.Qobj`): A 4×4 quantum gate for a two-qubit system
    - `a` (`int`): The row index $a$
    - `b` (`int`): The column index $b$

    Returns the derivative as specified by $a$ and $b$ (`complex`).
    """
    return 1j * _dDetUdAlpha(U, a, b)
