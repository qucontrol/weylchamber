"""Set up the environment for doctests

This file is automatically evaluated by py.test. It ensures that we can write
doctests without distracting import statements in the doctest.
"""

import numpy as np
import pytest
import qutip

import weylchamber


@pytest.fixture(autouse=True)
def set_doctest_env(doctest_namespace):
    """Inject commonly used packages into the doctest namespace."""
    doctest_namespace['np'] = np
    doctest_namespace['qutip'] = qutip
    doctest_namespace['weylchamber'] = weylchamber
