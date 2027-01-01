"""Calculation of Weyl chamber coordinates"""

import numpy as np
import qutip
from numpy import greater
from numpy import greater_equal as greater_eq
from numpy import less
from numpy import less_equal as less_eq
from numpy import logical_and as And

from ._types import CTuple, Gate
from .gates import Qmagic, SxSx, SySy, SzSz
from .prec import DEFAULT_WEYL_PRECISSION

__all__ = [
    'c1c2c3',
    'canonical_gate',
    'from_magic',
    'point_in_region',
    'point_in_weyl_chamber',
    'random_gate',
    'random_weyl_point',
    'to_magic',
    'weyl_region',
]


def c1c2c3(U: Gate, ndigits=DEFAULT_WEYL_PRECISSION) -> CTuple:
    """Calculate Weyl chamber coordinates $(c_1, c_2, c_3)$

    Given U (in canonical basis), calculate the Weyl Chamber coordinates
    $(c_1, c_2, c_3)$, in units of π.

    In order to facility numerical stability, the resulting coordinates are
    rounded to the given precision (cf. `ndigits` parameter of the built-in
    `round` function). Otherwise, rounding errors would likely to result in
    points that are not in the Weyl chamber, e.g. (0.1, 0.0, 1.0e-13)

    On the base of the Weyl chamber, $c_3 = 0$, the points $(c_1, c_2, 0)$ and
    $(1 - c_1, c_2, 0)$ are locally equivalent. The result is always the point
    with $c_1 \\leq 0.5$.

    Algorithm from Childs et al., PRA 68, 052311 (2003).

    Example:
        >>> print("%.2f %.2f %.2f" % c1c2c3(qutip.core.gates.cnot()))
        0.50 0.00 0.00
        >>> print("%.2f %.2f %.2f" % c1c2c3(canonical_gate(0.75, 0.25, 0)))
        0.25 0.25 0.00
    """
    U = qutip.Qobj(U, dims=[[2, 2], [2, 2]])
    if U.shape != (4, 4):
        raise ValueError("Gates must have a 4×4 shape")
    U_tilde = SySy * U.trans() * SySy
    ev = np.linalg.eigvals(
        ((U * U_tilde).full()) / np.sqrt(complex(np.linalg.det(U.full())))
    )
    two_S = np.angle(ev) / np.pi
    # The tolerance puts eigenvalues that are at the branch cut up to rounding
    # errors (SWAP) on the same side. It also guarantees n >= 0.
    two_S[two_S < -0.5 + 1e-10] += 2.0
    S = np.sort(two_S / 2.0)[::-1]  # sort decreasing
    n = int(round(sum(S)))
    S -= np.r_[np.ones(n), np.zeros(4 - n)]
    S = np.roll(S, -n)
    M = np.array([[1, 1, 0], [1, 0, 1], [0, 1, 1]])
    c1, c2, c3 = np.dot(M, S[:3])
    if c3 < 0:
        c1 = 1 - c1
        c3 = -c3
    if round(c3, min(ndigits, 12)) == 0:  # base of the Weyl chamber
        c3 = 0.0
        if c1 > 0.5:
            c1 = max(1 - c1, c2)
    return (
        float(round(c1, ndigits) + 0.0),  # adding 0.0 turns -0.0 into +0.0
        float(round(c2, ndigits) + 0.0),
        float(round(c3, ndigits) + 0.0),
    )


def point_in_weyl_chamber(
    c1: float, c2: float, c3: float, raise_exception=False, tol=1e-12
) -> bool:
    """Check if the coordinates $(c_1, c_2, c_3)$ are inside the Weyl chamber

    Points on the surface of the Weyl chamber are inside the Weyl chamber. All
    conditions have a tolerance `tol` for numerical errors in the coordinates.
    The default value accounts for rounding errors. Use a larger value for
    coordinates with a lower accuracy.

    Examples:

        >>> BGATE = qutip.core.gates.berkeley()
        >>> point_in_weyl_chamber(*c1c2c3(BGATE))
        True
        >>> point_in_weyl_chamber(*c1c2c3(qutip.identity([2, 2])))
        True
        >>> point_in_weyl_chamber(0.9, 0.1, 0.05)  # 1 - 0.9 < 0.1
        True
        >>> point_in_weyl_chamber(0.2, 0.1, -0.1)
        False

        The coordinates may also be array-like, in which case a boolean numpy
        array is returned.

        >>> res = point_in_weyl_chamber(
        ...     [0.0,0.5,0.8], [1.0,0.25,0.0], [1.0,0.25,0.0])
        >>> assert np.all(res == np.array([False,  True,  True]))

        If `raise_exception` is True, raise an :exc:`ValueError` if any values
        are outside the Weyl chamber.

        >>> try:
        ...     point_in_weyl_chamber(1.0, 0.5, 0, raise_exception=True)
        ... except ValueError as e:
        ...     print(e)
        (1, 0.5, 0) is not in the Weyl chamber
    """
    a1, a2, a3 = np.array(c1), np.array(c2), np.array(c3)
    # These conditions imply c2 >= 0 and 0 <= c1 <= 1
    result = And(
        And(
            less_eq(a2, np.minimum(a1, 1.0 - a1) + tol), less_eq(a3, a2 + tol)
        ),
        greater_eq(a3, -tol),
    )
    if raise_exception:
        if not np.all(result):
            if np.isscalar(c1):  # assume c2, c3 are scalar, too
                raise ValueError(
                    "(%g, %g, %g) is not in the Weyl chamber" % (c1, c2, c3)
                )
            else:
                raise ValueError(
                    "Not all values (c1, c2, c3) are in the Weyl chamber"
                )
    return _as_bool(result)


def _as_bool(result):
    """Convert a scalar numpy boolean to `bool`, but leave arrays unchanged"""
    return result if np.ndim(result) > 0 else bool(result)


def point_in_region(
    region: str, c1: float, c2: float, c3: float, check_weyl=False, tol=1e-12
) -> bool:
    """Check if $(c_1, c_2, c_3)$ are in the given region of the Weyl chamber

    The regions are 'W0' (between origin O and perfect entanglers polyhedron),
    'W0*' (between point A1 and perfect entangler polyhedron), 'W1' (between A3
    point and perfect entanglers polyhedron), and 'PE' (inside perfect
    entanglers polyhedron)

    If the `check_weyl` parameter is given a True, raise a ValueError for any
    points outside of the Weyl chamber

    Points on the surface of the perfect entanglers polyhedron are in the
    region 'PE'. See :func:`point_in_weyl_chamber` for the tolerance `tol`.

    Examples:
        >>> from weylchamber.visualize import WeylChamber
        >>> point_in_region('W0', *WeylChamber.O)
        True
        >>> point_in_region('W0', 0.2, 0.05, 0.0)
        True
        >>> point_in_region('W0', *WeylChamber.L)
        False
        >>> point_in_region('W0', *WeylChamber.Q)
        False
        >>> point_in_region('PE', *WeylChamber.Q)
        True
        >>> point_in_region('W0*', *WeylChamber.A1)
        True
        >>> point_in_region('W0*', 0.8, 0.1, 0.1)
        True
        >>> point_in_region('W1', *WeylChamber.A3)
        True
        >>> point_in_region('W1', 0.5, 0.4, 0.25)
        True
        >>> point_in_region('W1', 0.5, 0.25, 0)
        False
        >>> point_in_region('PE', 0.5, 0.25, 0)
        True

        The function may be also applied against arrays::

        >>> res = point_in_region('W1', [0.5,0.5], [0.4,0.25], [0.25,0.0])
        >>> assert np.all(res == np.array([ True, False]))
    """
    regions = ['W0', 'W0*', 'W1', 'PE']
    if region == 'PE':
        return _point_in_PE(c1, c2, c3, check_weyl=check_weyl, tol=tol)
    else:
        in_weyl = point_in_weyl_chamber(
            c1, c2, c3, raise_exception=check_weyl, tol=tol
        )
        c1 = np.array(c1)
        c2 = np.array(c2)
        c3 = np.array(c3)
        if region == 'W0':
            return _as_bool(And(in_weyl, less(c1 + c2, 0.5 - tol)))
        elif region == 'W0*':
            return _as_bool(And(in_weyl, greater(c1 - c2, 0.5 + tol)))
        elif region == 'W1':
            return _as_bool(And(in_weyl, greater(c2 + c3, 0.5 + tol)))
        else:
            raise ValueError("region %s is not in %s" % (region, regions))


def _point_in_PE(c1, c2, c3, check_weyl=False, tol=1e-12):
    """Return True if the coordinates c1, c2, c3 are inside the
    perfect-entangler polyhedron

    >>> BGATE = qutip.core.gates.berkeley()
    >>> _point_in_PE(*c1c2c3(BGATE))
    True
    >>> _point_in_PE(*c1c2c3(qutip.identity(4)))
    False

    >>> res = _point_in_PE([0.0, 0.5, 0.8], [1.0, 0.25, 0.0], [1.0, 0.25, 0.0])
    >>> assert np.all(res == np.array([False,  True, False]))
    """
    in_weyl = point_in_weyl_chamber(
        c1, c2, c3, raise_exception=check_weyl, tol=tol
    )
    c1 = np.array(c1)
    c2 = np.array(c2)
    c3 = np.array(c3)
    result = And(
        in_weyl,
        And(
            And(greater_eq(c1 + c2, 0.5 - tol), less_eq(c1 - c2, 0.5 + tol)),
            less_eq(c2 + c3, 0.5 + tol),
        ),
    )
    return _as_bool(result)


def weyl_region(
    c1: float, c2: float, c3: float, check_weyl=True, tol=1e-12
) -> str:
    """Return the region of the Weyl chamber the given point is in.

    Points on the surface of the perfect entanglers polyhedron are in the
    region 'PE'. See :func:`point_in_weyl_chamber` for the tolerance `tol`.

    Returns:
        One of 'W0', 'W0*', 'W1', 'PE'

    Examples:

        >>> from weylchamber.visualize import WeylChamber
        >>> print(weyl_region(*WeylChamber.O))
        W0
        >>> print(weyl_region(*WeylChamber.A1))
        W0*
        >>> print(weyl_region(*WeylChamber.A3))
        W1
        >>> print(weyl_region(*WeylChamber.L))
        PE
        >>> print(weyl_region(0.2, 0.05, 0.0))
        W0
        >>> print(weyl_region(0.8, 0.1, 0.1))
        W0*
        >>> print(weyl_region(0.5, 0.25, 0))
        PE
        >>> print(weyl_region(0.5, 0.4, 0.25))
        W1
        >>> try:
        ...     weyl_region(1.0, 0.5, 0)
        ... except ValueError as e:
        ...     print(e)
        (1, 0.5, 0) is not in the Weyl chamber
        >>> print(weyl_region(1.0, 0.1, 0, check_weyl=False))
        W0*

    Only scalar values are accepted for c1, c2, c3
    """
    point_in_weyl_chamber(c1, c2, c3, raise_exception=check_weyl, tol=tol)
    if c1 + c2 < 0.5 - tol:
        return 'W0'
    elif c1 - c2 > 0.5 + tol:
        return 'W0*'
    elif c2 + c3 > 0.5 + tol:
        return 'W1'
    else:
        return 'PE'


def to_magic(A: Gate) -> qutip.Qobj:
    """Convert `A` from the canonical basis to the the "magic" Bell basis"""
    if A.shape != (4, 4):
        raise ValueError("Gates must have a 4×4 shape")
    return Qmagic.dag() * qutip.Qobj(A, dims=[[2, 2], [2, 2]]) * Qmagic


def from_magic(A: Gate) -> qutip.Qobj:
    """The inverse of :func:`.to_magic`"""
    if A.shape != (4, 4):
        raise ValueError("Gates must have a 4×4 shape")
    return Qmagic * qutip.Qobj(A, dims=[[2, 2], [2, 2]]) * Qmagic.dag()


def random_weyl_point(region=None) -> CTuple:
    """Return a random point $(c_1, c_2, c_3)$ in the Weyl chamber (units of π)

    If region is given in ['W0', 'W0*', 'W1', 'PE'], the point will be in the
    specified region of the Weyl chamber

    Example:
        >>> c1, c2, c3 = random_weyl_point()
        >>> point_in_weyl_chamber(c1, c2, c3)
        True
        >>> c1, c2, c3 = random_weyl_point(region='PE')
        >>> point_in_region('PE', c1, c2, c3)
        True
        >>> c1, c2, c3 = random_weyl_point(region='W0')
        >>> point_in_region('W0', c1, c2, c3)
        True
        >>> c1, c2, c3 = random_weyl_point(region='W0*')
        >>> point_in_region('W0*', c1, c2, c3)
        True
        >>> c1, c2, c3 = random_weyl_point(region='W1')
        >>> point_in_region('W1', c1, c2, c3)
        True
    """
    while True:
        c1 = np.random.rand()
        c2 = 0.5 * np.random.rand()
        c3 = 0.5 * np.random.rand()
        if point_in_weyl_chamber(c1, c2, c3):
            if region is None:
                return c1, c2, c3
            else:
                if point_in_region(region, c1, c2, c3):
                    return c1, c2, c3


def _U2(phi, theta, phi1, phi2):
    r"""Return a unitary gate as numpy array using the parametrization

    .. math::

        U = e^{i \phi} \begin{bmatrix}
             \cos\theta e^{ i\phi_1}  & \sin\theta e^{ i\phi_2}\\
            -\sin\theta e^{-i\phi_2}  & \cos\theta e^{-i\phi_1}\\
            \end{bmatrix}
    """
    from numpy import cos, exp, sin

    return exp(1j * phi) * np.array(
        [
            [cos(theta) * exp(1j * phi1), sin(theta) * exp(1j * phi2)],
            [-sin(theta) * exp(-1j * phi2), cos(theta) * exp(-1j * phi1)],
        ]
    )


def _SQ_unitary(
    phi_left,
    theta_left,
    phi1_left,
    phi2_left,
    phi_right,
    theta_right,
    phi1_right,
    phi2_right,
):
    """Return a non-entangling two-qubit gate (a two-qubit gate locally
    equivalent to the identity)"""
    Id = np.identity(2)
    return qutip.Qobj(
        np.kron(_U2(phi_left, theta_left, phi1_left, phi2_left), Id).dot(
            np.kron(Id, _U2(phi_right, theta_right, phi1_right, phi2_right))
        ),
        dims=[[2, 2], [2, 2]],
    )


def canonical_gate(c1: float, c2: float, c3: float) -> qutip.Qobj:
    r"""Return the canonical gate for the given $(c_1, c_2, c_3)$

    The canonical gate is defined as

    .. math::

        \Op{A} = e^{i \frac{\pi}{2} \left(
            c_1 \Op{\sigma}_x \Op{\sigma}_x +
            c_2 \Op{\sigma}_y \Op{\sigma}_y +
            c_3 \Op{\sigma}_z \Op{\sigma}_z \right)}

    Example:
        >>> gate = qutip.Qobj(
        ...     [[0.707107+0.000000j, 0.000000+0.000000j, 0.000000+0.000000j, 0.000000+0.707107j],
        ...      [0.000000+0.000000j, 0.707107+0.000000j, 0.000000+0.707107j, 0.000000+0.000000j],
        ...      [0.000000+0.000000j, 0.000000+0.707107j, 0.707107+0.000000j, 0.000000+0.000000j],
        ...      [0.000000+0.707107j, 0.000000+0.000000j, 0.000000+0.000000j, 0.707107+0.000000j]],
        ... dims=[[2,2], [2,2]])
        >>> U = canonical_gate(0.5,0,0)
        >>> assert (U - gate).norm() < 1e-5
        >>> assert np.max(np.abs(
        ...     np.array(c1c2c3(U)) - np.array([0.5, 0, 0]))) < 1e-15
        """
    return (np.pi * 0.5j * (c1 * SxSx + c2 * SySy + c3 * SzSz)).expm()


def random_gate(region=None) -> qutip.Qobj:
    """Return a random two-qubit gate

    If region is not None, the gate will be in the specified region of the Weyl
    chamber.  The following region names are allowed:

    * 'SQ': single qubit gates, consisting of the Weyl chamber points O, A2
    * 'PE': polyhedron of perfect entanglers
    * 'W0': region between point O and the PE polyhedron
    * 'W0*': region between point A2 and the PE polyhedron
    * 'W1': region between point A3 ([SWAP]) and the PE polyhedron
    """
    if region == 'SQ':
        p = 2.0 * np.pi * np.random.random(8)
        return _SQ_unitary(*p)
    else:
        A = canonical_gate(*random_weyl_point(region=region))  # Qobj
        p = 2.0 * np.pi * np.random.random(16)
        return _SQ_unitary(*p[:8]) * A * _SQ_unitary(*p[8:])
