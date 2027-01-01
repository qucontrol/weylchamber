"""Tests for the calculation of Weyl chamber coordinates"""

import numpy as np
import pytest
import qutip

from weylchamber import c1c2c3, canonical_gate, random_gate


@pytest.fixture(autouse=True)
def seed():
    np.random.seed(20240603)


def dress(U):
    """Multiply `U` with random local gates, including random phases"""
    return random_gate('SQ') * U * random_gate('SQ')


@pytest.mark.parametrize('ndigits', [8, 15])
@pytest.mark.parametrize(
    'c, expected',
    [
        ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0)),
        ((1.0, 0.0, 0.0), (0.0, 0.0, 0.0)),
        ((0.3, 0.2, 0.0), (0.3, 0.2, 0.0)),
        ((0.7, 0.2, 0.0), (0.3, 0.2, 0.0)),
        ((0.75, 0.25, 0.0), (0.25, 0.25, 0.0)),
        ((0.5, 0.0, 0.0), (0.5, 0.0, 0.0)),
        ((0.5, 0.5, 0.0), (0.5, 0.5, 0.0)),
        # only the points with c3 = 0 have a locally equivalent mirror image
        ((0.7, 0.2, 0.1), (0.7, 0.2, 0.1)),
        ((0.75, 0.25, 0.25), (0.75, 0.25, 0.25)),
        ((0.5, 0.5, 0.5), (0.5, 0.5, 0.5)),
    ],
)
def test_c1c2c3_unique(c, expected, ndigits):
    """Test that the coordinates don't depend on the local factors"""
    for _ in range(100):
        result = c1c2c3(dress(canonical_gate(*c)), ndigits=ndigits)
        assert np.max(np.abs(np.subtract(result, expected))) < 1e-7


def test_c1c2c3_cphase():
    """Test that CPHASE(φ) and CPHASE(2π-φ) have the same coordinates"""
    for phase in np.linspace(0, 2 * np.pi, 20):
        c = c1c2c3(qutip.core.gates.cphase(phase))
        c1 = min(phase, 2 * np.pi - phase) / (2 * np.pi)
        assert np.max(np.abs(np.subtract(c, (c1, 0, 0)))) < 1e-7
        assert not np.any(np.signbit(c))


@pytest.mark.parametrize('n_above', range(5))
def test_c1c2c3_swap_branch_cut(monkeypatch, n_above):
    """Test a SWAP with rounding errors on either side of the branch cut

    All four phases of a SWAP are at the branch cut at -π/2. Rounding errors
    put all of them above the cut only for about one in a thousand gates.
    """
    phases = np.full(4, -0.5 * np.pi - 1e-15)
    phases[:n_above] += 2e-15
    monkeypatch.setattr(np.linalg, 'eigvals', lambda m: np.exp(1j * phases))
    assert c1c2c3(qutip.core.gates.swap()) == (0.5, 0.5, 0.5)
