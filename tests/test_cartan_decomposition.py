"""Tests for the Cartan decomposition"""

import numpy as np
import pytest
import qutip

from weylchamber import (
    c1c2c3,
    canonical_gate,
    cartan_decomposition,
    random_gate,
    to_magic,
)

# For most of these gates, the matrix m = UB^T UB has degenerate eigenvalues
SPECIAL_POINTS = {
    'identity': (0, 0, 0),
    'CNOT': (0.5, 0, 0),
    'BGATE': (0.5, 0.25, 0),
    'iSWAP': (0.5, 0.5, 0),
    'SWAP': (0.5, 0.5, 0.5),
    'sqrtISWAP': (0.25, 0.25, 0),
    'inverse sqrtSWAP': (0.25, 0.25, 0.25),
    'sqrtSWAP': (0.75, 0.25, 0.25),
    'weak CPHASE': (0.01, 0, 0),
}


@pytest.fixture(autouse=True)
def seed():
    np.random.seed(20240603)


def dress(U):
    """Multiply `U` with random local gates, including random phases"""
    return random_gate('SQ') * U * random_gate('SQ')


def assert_local(k):
    """Check that `k` is in SU(2) x SU(2)

    A test for zero concurrence would not be sufficient, because it does not
    distinguish local gates from SWAP.
    """
    # k is a tensor product if and only if this matrix has rank 1
    R = k.full().reshape(2, 2, 2, 2).transpose(0, 2, 1, 3).reshape(4, 4)
    singular_values = np.linalg.svd(R, compute_uv=False)
    assert np.allclose(singular_values, [2, 0, 0, 0], rtol=0, atol=1e-13)
    # SU(2) x SU(2) is SO(4) in the magic basis, without any phase factor
    assert np.max(np.abs(to_magic(k).full().imag)) < 1e-13


def assert_cartan(U, k1, A, k2):
    """Check U = k1 A k2 up to a global phase, with local `k1`, `k2`"""
    for factor in (k1, A, k2):
        assert factor.dims == [[2, 2], [2, 2]]
    assert_local(k1)
    assert_local(k2)
    product = k1 * A * k2
    phase_factor = (product.dag() * U).tr() / 4
    assert abs(abs(phase_factor) - 1) < 1e-13
    assert np.max(np.abs((phase_factor * product - U).full())) < 1e-13


def test_cartan_decomposition_random():
    """Test random gates, including the coordinates of the canonical gate"""
    for _ in range(200):
        U = random_gate()
        k1, A, k2 = cartan_decomposition(U)
        assert_cartan(U, k1, A, k2)
        assert (A - canonical_gate(*c1c2c3(U))).norm() < 1e-6


@pytest.mark.parametrize('name', SPECIAL_POINTS)
def test_cartan_decomposition_special(name):
    """Test gates at special points of the Weyl chamber"""
    c = SPECIAL_POINTS[name]
    for _ in range(50):
        U = dress(canonical_gate(*c))
        k1, A, k2 = cartan_decomposition(U)
        assert_cartan(U, k1, A, k2)
        assert (A - canonical_gate(*c)).norm() < 1e-12


@pytest.mark.parametrize('name', SPECIAL_POINTS)
def test_cartan_decomposition_near_special(name):
    """Test gates with nearly degenerate eigenvalues"""
    for distance in 10.0 ** np.arange(-16, -1):
        for _ in range(5):
            delta = distance * np.random.uniform(-1, 1, size=3)
            U = dress(canonical_gate(*(SPECIAL_POINTS[name] + delta)))
            assert_cartan(U, *cartan_decomposition(U))


@pytest.mark.parametrize(
    'U',
    [
        qutip.core.gates.cnot(),
        qutip.core.gates.iswap(),
        qutip.core.gates.swap(),
        qutip.core.gates.berkeley(),
        qutip.identity([2, 2]),
        -1j * qutip.core.gates.sqrtswap(),
    ],
)
def test_cartan_decomposition_textbook_gates(U):
    """Test gates without additional local factors, as Qobj and array"""
    assert_cartan(U, *cartan_decomposition(U))
    assert_cartan(U, *cartan_decomposition(U.full()))


def test_cartan_decomposition_invalid():
    """Test input that has no Cartan decomposition"""
    with pytest.raises(ValueError, match="unitary"):
        cartan_decomposition(0.9 * qutip.core.gates.cnot())
    with pytest.raises(ValueError, match="unitary"):
        cartan_decomposition(np.full((4, 4), np.nan))
    with pytest.raises(ValueError, match="4×4"):
        cartan_decomposition(np.identity(2))


def test_cartan_decomposition_noisy():
    """Test that the result for a nearly unitary matrix is exactly unitary"""
    U = random_gate()
    noise = 1e-10 * np.random.uniform(-1, 1, size=(4, 4))
    k1, A, k2 = cartan_decomposition(U.full() + noise)
    assert_local(k1)
    assert_local(k2)
    product = k1 * A * k2
    phase_factor = (product.dag() * U).tr() / 4
    assert np.max(np.abs((phase_factor * product - U).full())) < 1e-9
