"""Type aliases for the signatures of the public functions."""

import numpy as np
from qutip import Qobj

__all__ = []
__private__ = ['Gate', 'CTuple', 'GTuple']

Gate = Qobj | np.ndarray
"""Two-qubit gate, as a QuTiP object or a numpy array."""

CTuple = tuple[float, float, float]
"""Weyl chamber coordinates (c1, c2, c3), in units of π."""

GTuple = tuple[float, float, float]
"""Local invariants (g1, g2, g3)."""
