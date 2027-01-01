"""Local invariants of two-qubit gates, and functionals based on them.

Two gates have the same local invariants $(g_1, g_2, g_3)$ if and only if they
are equivalent up to single-qubit operations.
"""

import logging

import numpy as np
import qutip
import scipy
from numpy import cos, pi, sin
from scipy.optimize import leastsq

from ._types import Gate, GTuple
from .coordinates import _SQ_unitary, c1c2c3, canonical_gate, to_magic
from .prec import DEFAULT_WEYL_PRECISSION

__all__ = [
    'g1g2g3',
    'g1g2g3_from_c1c2c3',
    'J_T_LI',
    'closest_LI',
    'make_LI_krotov_chi_constructor',
]


def g1g2g3(U: Gate, ndigits=DEFAULT_WEYL_PRECISSION) -> GTuple:
    """Calculate the local invariants $(g_1, g_2, g_3)$.

    Arguments:

    - `U` ({class}`qutip.Qobj` or {class}`numpy.ndarray`): Two-qubit gate, in
      the canonical basis
    - `ndigits` (`int`): Number of decimal digits to which to round the
      result, for numerical stability, cf. the built-in {func}`round` function

    Returns the tuple $(g_1, g_2, g_3)$ of local invariants (`float`).

    Raises:

    - `ValueError`: If `U` is not a 4×4 matrix

    Example:

    ```python
    >>> print("%.2f %.2f %.2f" % g1g2g3(qutip.core.gates.cnot()))
    0.00 0.00 1.00

    ```
    """
    # mathematically, the determinant of U and UB is the same, but
    # we seem to get better numerical accuracy if we calculate detU with
    # the rotated U
    UB = to_magic(U).full()  # instance of np.ndarray
    detU = np.linalg.det(UB)
    m = UB.T @ UB
    g1_2 = (np.trace(m)) ** 2 / (16.0 * detU)
    g3 = (np.trace(m) ** 2 - np.trace(m @ m)) / (4.0 * detU)
    g1 = round(g1_2.real, ndigits) + 0.0  # adding 0.0 turns -0.0 into +0.0
    g2 = round(g1_2.imag, ndigits) + 0.0
    g3 = round(g3.real, ndigits) + 0.0
    return (float(g1), float(g2), float(g3))


def g1g2g3_from_c1c2c3(
    c1: float, c2: float, c3: float, ndigits=DEFAULT_WEYL_PRECISSION
) -> GTuple:
    """Calculate the local invariants from the Weyl chamber coordinates.

    Arguments:

    - `c1`, `c2`, `c3` (`float`): Weyl chamber coordinates
      $(c_1, c_2, c_3)$, in units of π
    - `ndigits` (`int`): Number of decimal digits to which to round the
      result, for numerical stability, cf. the built-in {func}`round` function

    Returns the tuple $(g_1, g_2, g_3)$ of local invariants (`float`).

    Example:

    ```python
    >>> CNOT = qutip.core.gates.cnot()
    >>> print("%.2f %.2f %.2f" % g1g2g3_from_c1c2c3(*c1c2c3(CNOT)))
    0.00 0.00 1.00

    ```
    """
    c1 *= pi
    c2 *= pi
    c3 *= pi
    g1 = round(
        cos(c1) ** 2 * cos(c2) ** 2 * cos(c3) ** 2
        - sin(c1) ** 2 * sin(c2) ** 2 * sin(c3) ** 2,
        ndigits,
    )
    g1 += 0.0  # adding 0.0 turns -0.0 into +0.0
    g2 = round(0.25 * sin(2 * c1) * sin(2 * c2) * sin(2 * c3), ndigits) + 0.0
    g3 = round(4 * g1 - cos(2 * c1) * cos(2 * c2) * cos(2 * c3), ndigits) + 0.0
    return (float(g1), float(g2), float(g3))


def J_T_LI(O: Gate, U: Gate, form='g'):
    r"""Calculate the value of the local-invariants functional.

    For `form='g'`, the value is

    $$
    \sum_{i=1}^{3} \Abs{\Delta g_i}^2
    $$

    where $\Delta g_i$ is the difference of the local invariants of `O` and
    `U`, see {func}`.g1g2g3`. It is zero if the two gates are locally
    equivalent.

    For `form='c'`, the value is

    $$
    \prod_{i=1}^{3} \cos\left(\frac{\pi}{2} \Delta c_i\right)
    $$

    where $\Delta c_i$ is the difference of the Weyl chamber coordinates of `O`
    and `U` in units of π, see {func}`.c1c2c3`. It is one if the two gates are
    locally equivalent.

    Arguments:

    - `O` ({class}`qutip.Qobj` or {class}`numpy.ndarray`): The optimal gate
    - `U` ({class}`qutip.Qobj` or {class}`numpy.ndarray`): The achieved gate
    - `form` (`str`): Form of the functional to use, `'g'` or `'c'`

    Returns the value of the functional (`float`).

    Raises:

    - `ValueError`: If `form` is not one of the supported values
    """
    if form == 'g':
        delta_g = np.array(g1g2g3(O)) - np.array(g1g2g3(U))
        return float(np.sum(np.abs(delta_g) ** 2))
    elif form == 'c':
        delta_c = np.array(c1c2c3(O)) - np.array(c1c2c3(U))
        return float(np.prod(cos(np.pi * delta_c / 2.0)))
    else:
        raise ValueError("Illegal value for 'form'")


def closest_LI(
    U: Gate, c1: float, c2: float, c3: float, method='leastsq', limit=1.0e-6
):
    """Find the closest gate that has the given Weyl chamber coordinates.

    The distance between two gates is the Hilbert-Schmidt norm of their
    difference. It is minimized numerically, for different random starting
    points, until the result agrees with the smallest distance for the
    previous starting points.

    Arguments:

    - `U` ({class}`qutip.Qobj` or {class}`numpy.ndarray`): Two-qubit gate, in
      the canonical basis
    - `c1`, `c2`, `c3` (`float`): Weyl chamber coordinates, in units of π
    - `method` (`str`): Name of the minimization method. Either `'leastsq'`
      for {func}`scipy.optimize.leastsq`, or the name of a method of
      {func}`scipy.optimize.minimize` that does not require a gradient.
    - `limit` (`float`): Absolute difference to the previous smallest distance
      below which the minimization is considered as converged. The limit is
      automatically increased by an order of magnitude every 100 iterations.

    Returns the gate with the coordinates $(c_1, c_2, c_3)$ that is closest to
    `U` ({class}`qutip.Qobj`).
    """
    A = canonical_gate(c1, c2, c3)

    def f_U(p):
        return _SQ_unitary(*p[:8]) * A * _SQ_unitary(*p[8:])

    return _closest_gate(U, f_U, n=16, method=method, limit=limit)


def _closest_gate(U, f_U, n, x_max=2 * pi, method='leastsq', limit=1.0e-6):
    """Find the closest gate to `U` in the parametrization `f_U`.

    Arguments:

    - `U` ({class}`qutip.Qobj` or {class}`numpy.ndarray`): Target gate
    - `f_U` (callable): Function that takes an array of `n` values and returns
      a gate
    - `n` (`int`): Number of parameters (size of the argument of `f_U`)
    - `x_max` (`float`): Maximum value in the random starting point for each
      element of the array passed as an argument to `f_U`. There is no way to
      have a different range for the different elements.
    - `method` (`str`): Name of the minimization method, either `'leastsq'` or
      any of the gradient-free methods implemented by
      {func}`scipy.optimize.minimize`
    - `limit` (`float`): Convergence limit for the absolute difference between
      the distance (of the target gate and the optimized gate) for the current
      starting point and the smallest distance for the previous starting
      points. The limit is automatically increased by an order of magnitude
      every 100 iterations.

    Returns the optimized gate, i.e., the result of `f_U`.
    """
    logger = logging.getLogger(__name__)
    logger.debug("_closests_gate with method %s", method)
    from scipy.optimize import minimize

    if method == 'leastsq':

        def f_minimize(p):
            d = _vectorize(f_U(p) - U)
            return np.concatenate([d.real, d.imag])

    else:

        def f_minimize(p):
            return _norm(U - f_U(p))

    dist_min = None
    iter = 0
    while True:
        iter += 1
        if iter > 100:
            iter = 0
            limit *= 10
            logger.debug("_closests_gate limit -> %.2e", limit)
        p0 = x_max * np.random.random(n)
        success = False
        if method == 'leastsq':
            p, info = leastsq(f_minimize, p0)
            U_min = f_U(p)
            if info in [1, 2, 3, 4]:
                success = True
        else:
            res = minimize(f_minimize, p0, method=method)
            U_min = f_U(res.x)
            success = res.success
        if success:
            dist = _norm(U_min - U)
            logger.debug("_closests_gate dist = %.5e", dist)
            if dist_min is None:
                dist_min = dist
                logger.debug("_closests_gate dist_min -> %.5e", dist_min)
            else:
                logger.debug(
                    "_closests_gate delta_dist = %.5e", abs(dist - dist_min)
                )
                if abs(dist - dist_min) < limit:
                    return U_min
                else:
                    if dist < dist_min:
                        dist_min = dist
                        logger.debug(
                            "_closests_gate dist_min -> %.5e", dist_min
                        )


def _vectorize(a, order='F'):
    """Return the vectorization of a multi-dimensional array or matrix `a`.

    Examples:

    ```python
    >>> a = np.array([1, 2, 3, 4])
    >>> _vectorize(a)
    array([1, 2, 3, 4])

    >>> a = np.array([[1, 2], [3, 4]])
    >>> _vectorize(a)
    array([1, 3, 2, 4])

    >>> _vectorize(a, order='C')
    array([1, 2, 3, 4])

    ```
    """
    if isinstance(a, qutip.Qobj):
        a = a.full()
    N = a.size
    return np.squeeze(np.asarray(a).reshape((1, N), order=order))


def _norm(v):
    """Calculate the norm of a vector or matrix `v`.

    If `v` is a vector, the norm is the 2-norm (i.e., the standard Euclidean
    vector norm).

    If `v` is a matrix, the norm is the Hilbert-Schmidt (also known as
    Frobenius) norm. The HS norm of a matrix is identical to the 2-norm of any
    vectorization of that matrix (e.g., writing the columns of the matrix
    underneath each other). Also, the HS norm of an m×1 matrix is the same as
    the 2-norm of the equivalent m-dimensional vector.
    """
    if isinstance(v, qutip.Qobj):
        v = v.full()
    if isinstance(v, scipy.sparse.spmatrix):
        return scipy.sparse.linalg.norm(v)
    else:
        return scipy.linalg.norm(v)


def make_LI_krotov_chi_constructor(gate, canonical_basis, unitarity_weight=0):
    r"""Constructor for the states $\ket{\chi}$ in an LI optimization.

    :::{note}
    This function is not implemented. Calling it raises a
    `NotImplementedError`.
    :::

    The `chi_constructor` determines the boundary condition of the backward
    propagation in an optimization towards the local equivalence class of
    `gate` in Krotov's method, based on the forward propagation of the Bell
    states.

    Arguments:

    - `gate` ({class}`qutip.Qobj`): A 4×4 quantum gate, in the
      `canonical_basis`
    - `canonical_basis` (`list` of {class}`qutip.Qobj`): A list of four basis
      states that define the canonical basis $\ket{00}$, $\ket{01}$,
      $\ket{10}$, and $\ket{11}$ of the logical subspace
    - `unitarity_weight` (`float`): A weight in [0, 1] that determines how much
      emphasis is placed on maintaining population in the logical subspace

    Returns a function `chi_constructor(fw_states_T, *args)` that receives the
    result of a forward propagation of the Bell states (obtained from
    `canonical_basis` via {func}`.bell_basis`), and returns a list of states
    $\ket{\chi}$ that are the boundary condition for the backward propagation
    in Krotov's method. Positional arguments beyond `fw_states_T` are ignored.

    Raises:

    - `NotImplementedError`: Always
    """
    # see make_PE_krotov_chi_constructor
    raise NotImplementedError()


def _get_a_kl_PE(UB):
    """Return the coefficient matrix for the perfect-entanglers functional.

    This function is not implemented, see `_get_a_kl_PE` in
    {mod}`weylchamber.perfect_entanglers`.
    """
    raise NotImplementedError()
