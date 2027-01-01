"""Python package for analyzing two-qubit gates in the Weyl chamber."""

# flake8: noqa: F401, F403, F405

from importlib.metadata import version

from .cartan_decomposition import *
from .coordinates import *
from .local_invariants import *
from .perfect_entanglers import *
from .visualize import *
from .gates import *
from . import prec

__version__ = version('weylchamber')

# All members whose name does not start with an underscore must be listed
# either in __all__ or in __private__
__all__ = [
    'cartan_decomposition',
    'c1c2c3',
    'canonical_gate',
    'from_magic',
    'point_in_region',
    'point_in_weyl_chamber',
    'random_gate',
    'random_weyl_point',
    'to_magic',
    'weyl_region',
    'g1g2g3',
    'g1g2g3_from_c1c2c3',
    'J_T_LI',
    'closest_LI',
    'project_to_PE',
    'F_PE',
    'concurrence',
    'WeylChamber',
    'bell_basis',
    'gate',
    'mapped_basis',
]
__private__ = [
    'version',
    # submodules
    'coordinates',
    'gates',
    'local_invariants',
    'perfect_entanglers',
    'prec',
    'visualize',
    # members of the submodules
    'Qmagic',
    'SxSx',
    'SySy',
    'SzSz',
    'make_LI_krotov_chi_constructor',
    'make_PE_krotov_chi_constructor',
]
