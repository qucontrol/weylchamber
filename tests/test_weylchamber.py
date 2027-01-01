"""Tests for `weylchamber` package."""

from packaging.version import parse as parse_version

import weylchamber


def test_valid_version():
    """Check that the package defines a valid __version__"""
    assert parse_version(weylchamber.__version__) >= parse_version("0.1.0")
