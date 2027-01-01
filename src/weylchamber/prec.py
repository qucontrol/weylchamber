"""Numerical precision of Weyl chamber coordinates and local invariants."""

__all__ = ['DEFAULT_WEYL_PRECISSION']

DEFAULT_WEYL_PRECISSION = 8
"""Default number of decimal digits to which to round Weyl chamber coordinates
or local invariants.

Making the precision too high can lead to numerical instabilities, as rounding
errors can put a point outside of the Weyl chamber when it should be inside, or
into a different region.
"""
