"""Tests for the calculation of Weyl chamber coordinates"""

import numpy as np
import pytest
import qutip

from weylchamber import (
    F_PE,
    J_T_LI,
    c1c2c3,
    canonical_gate,
    concurrence,
    g1g2g3,
    g1g2g3_from_c1c2c3,
    point_in_region,
    point_in_weyl_chamber,
    random_gate,
    weyl_region,
)

REGIONS = ['W0', 'W0*', 'W1', 'PE']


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


@pytest.mark.parametrize(
    'c, region',
    [
        # surface of the Weyl chamber
        ((0.0, 0.0, 0.0), 'W0'),
        ((0.1, 0.0, 0.0), 'W0'),
        ((0.2, 0.1, 0.1), 'W0'),
        ((0.2, 0.2, 0.1), 'W0'),
        ((0.9, 0.1, 0.05), 'W0*'),
        ((0.8, 0.1, 0.1), 'W0*'),
        ((0.4, 0.4, 0.2), 'W1'),
        ((0.6, 0.4, 0.3), 'W1'),
        ((0.5, 0.5, 0.5), 'W1'),
        # surface of the perfect entanglers
        ((0.5, 0.0, 0.0), 'PE'),
        ((0.5, 0.5, 0.0), 'PE'),
        ((0.25, 0.25, 0.0), 'PE'),
        ((0.25, 0.25, 0.25), 'PE'),
        ((0.75, 0.25, 0.25), 'PE'),
        ((0.3, 0.2, 0.1), 'PE'),
        ((0.7, 0.2, 0.1), 'PE'),
        ((0.5, 0.3, 0.2), 'PE'),
    ],
)
def test_region_on_surface(c, region):
    """Test that rounding errors don't change the region of a point"""
    points = [c]
    for ndigits in [8, 15]:
        for _ in range(20):
            U = dress(canonical_gate(*c))
            points.append(c1c2c3(U, ndigits=ndigits))
    for point in points:
        assert point_in_weyl_chamber(*point)
        assert weyl_region(*point) == region
        assert [r for r in REGIONS if point_in_region(r, *point)] == [region]
    # array input
    assert np.all(point_in_weyl_chamber(*np.transpose(points)))
    assert np.all(point_in_region(region, *np.transpose(points)))


def test_region_random_surface_gates():
    """Test random gates on the surface c2 = 1 - c1"""
    for _ in range(200):
        c2 = 0.5 * np.random.rand()
        c3 = c2 * np.random.rand()
        c = c1c2c3(dress(canonical_gate(1 - c2, c2, c3)))
        assert point_in_weyl_chamber(*c)
        assert weyl_region(*c) in REGIONS


@pytest.mark.parametrize(
    'c',
    [
        (0.2, 0.1, 0.1 + 1e-10),
        (0.2, 0.2 + 1e-10, 0.1),
        (0.8, 0.2 + 1e-10, 0.1),
        (-1e-10, 0.0, 0.0),
        (1 + 1e-10, 0.0, 0.0),
        (0.2, 0.1, -1e-10),
        (0.2, 0.1, -0.1),
        (0.5, 0.2, -0.1),
        (1.2, -0.3, -0.3),
        (-0.2, -0.3, -0.3),
        (np.nan, np.nan, np.nan),
    ],
)
def test_outside_of_weyl_chamber(c):
    """Test points outside of the Weyl chamber by more than rounding errors"""
    assert not point_in_weyl_chamber(*c)
    assert not any(point_in_region(region, *c) for region in REGIONS)
    with pytest.raises(ValueError, match="not in the Weyl chamber"):
        weyl_region(*c)


def test_custom_tolerance():
    """Test the keyword argument `tol`"""
    # outside of the Weyl chamber by 1e-9
    c = (0.2, 0.1, 0.1 + 1e-9)
    assert not point_in_weyl_chamber(*c)
    assert point_in_weyl_chamber(*c, tol=1e-8)
    assert point_in_region('W0', *c, tol=1e-8)
    assert weyl_region(*c, tol=1e-8) == 'W0'
    # outside of the perfect entanglers by 1e-9
    for c, region in [
        ((0.3 - 1e-9, 0.2, 0.1), 'W0'),
        ((0.7 + 1e-9, 0.2, 0.1), 'W0*'),
        ((0.5, 0.3, 0.2 + 1e-9), 'W1'),
    ]:
        assert weyl_region(*c) == region
        assert point_in_region(region, *c)
        assert not point_in_region('PE', *c)
        assert weyl_region(*c, tol=1e-8) == 'PE'
        assert not point_in_region(region, *c, tol=1e-8)
        assert point_in_region('PE', *c, tol=1e-8)
    # exact comparison
    assert not point_in_weyl_chamber(0.9, 0.1, 0.05, tol=0)
    assert weyl_region(0.75, 0.25, 0.25, tol=0) == 'PE'


@pytest.mark.parametrize('region', REGIONS)
def test_builtin_types(region):
    """Test that results for a single gate are not numpy scalars"""
    U = random_gate(region)
    c = c1c2c3(U)
    values = [
        *c,
        *g1g2g3(U),
        *g1g2g3_from_c1c2c3(*c),
        concurrence(*c),
        F_PE(*g1g2g3(U)),
        J_T_LI(U, random_gate(), form='g'),
        J_T_LI(U, random_gate(), form='c'),
    ]
    assert {type(value) for value in values} == {float}
    assert point_in_weyl_chamber(*c) is True
    assert point_in_region(region, *c) is True
    assert point_in_region('PE', *c) is (region == 'PE')
