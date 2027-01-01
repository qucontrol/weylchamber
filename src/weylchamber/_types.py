"""Type hints"""

from typing import Tuple, Union

import numpy as np
from qutip import Qobj

Gate = Union[Qobj, np.ndarray]
CTuple = Tuple[float, float, float]
GTuple = Tuple[float, float, float]
