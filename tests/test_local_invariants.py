import math
import warnings

import qutip

from weylchamber import (
    c1c2c3,
    canonical_gate,
    closest_LI,
    g1g2g3,
    g1g2g3_from_c1c2c3,
)


def test_closest_LI_trivial_powell():
    """Test that a gate exactly at (c1, c2, c3) is in fact closest to itself"""
    warnings.filterwarnings(
        'ignore', message='the matrix subclass is not the recommended way'
    )
    CNOT = qutip.core.gates.cnot()
    U = closest_LI(CNOT, *c1c2c3(CNOT), method='Powell')
    assert isinstance(U, qutip.Qobj)
    assert (CNOT - U).norm() < 1e-8


def test_closest_LI_trivial_leastsq():
    """Test that a gate exactly at (c1, c2, c3) is in fact closest to itself"""
    warnings.filterwarnings(
        'ignore', message='the matrix subclass is not the recommended way'
    )
    CNOT = qutip.core.gates.cnot()
    U = closest_LI(CNOT, *c1c2c3(CNOT), method='leastsq')
    assert isinstance(U, qutip.Qobj)
    assert (CNOT - U).norm() < 1e-8


def test_no_negative_zero():
    """Test that rounding errors do not result in an invariant of -0.0"""
    for c1 in (0, 0.25, 0.5, 0.75, 1):
        for c2 in (0, 0.1, 0.25, 0.5):
            for c3 in (0, 0.1, 0.25, 0.5):
                invariants = [
                    *g1g2g3(canonical_gate(c1, c2, c3)),
                    *g1g2g3_from_c1c2c3(c1, c2, c3),
                ]
                zeros = [g for g in invariants if g == 0]
                assert all(math.copysign(1, g) == 1 for g in zeros)
