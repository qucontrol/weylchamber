# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

* Removed: Support for Python versions before 3.11. Version 0.6.0 declared support for Python 3.8 and 3.9. With Python 3.10 or older, `pip` continues to install version 0.6.0.
* Changed: The package requires at least QuTiP 5.1, `numpy` 1.26, `scipy` 1.12, and `matplotlib` 3.8. Version 0.6.0 required QuTiP 5.0 and `matplotlib` 3.3, and had no lower limit for `numpy` and `scipy`.
* Changed: The coordinates returned by `c1c2c3` are now unique. On the base of the Weyl chamber (`c3 = 0`), the points `(c1, c2, 0)` and `(1 - c1, c2, 0)` are locally equivalent, and the function returned either one, depending on rounding errors. It now always returns the point with `c1 <= 0.5`. For example, the coordinates of `canonical_gate(0.75, 0.25, 0)` are now `(0.25, 0.25, 0.0)`. If you compare the result to a point with `c1 > 0.5` and `c3 = 0`, replace `c1` of that point with `1 - c1` [[#16]]
* Changed: Points with negative coordinates are no longer considered to be inside the Weyl chamber. For these points, `point_in_weyl_chamber` and `point_in_region` return `False`, or raise a `ValueError` with `raise_exception=True` and `check_weyl=True`, respectively. The functions `weyl_region` and `project_to_PE` raise a `ValueError`, unless called with `check_weyl=False`. Use `c1c2c3(canonical_gate(c1, c2, c3))` to obtain the equivalent point inside the Weyl chamber [[#18], [#19]]
* Changed: For a single gate or point, `c1c2c3`, `g1g2g3`, `g1g2g3_from_c1c2c3`, `J_T_LI`, `concurrence`, `F_PE`, `point_in_weyl_chamber`, and `point_in_region` return the built-in types `float` and `bool` instead of `numpy` scalars. If you use `numpy` methods such as `.item()` on the results, remove these calls. The functions `point_in_weyl_chamber` and `point_in_region` still return an array for array input.
* Changed: The documentation is now written in Markdown. The pages of the API documentation moved from `API/` to `apidocs/weylchamber/`, e.g., from `API/weylchamber.coordinates.html` to `apidocs/weylchamber/weylchamber.coordinates.html`, and `history.html` is now `changelog.html`. Update any links to these pages.
* Added: The function `cartan_decomposition`, which was removed in version 0.6.0, is back with a new method that gives correct results for all two-qubit gates. The signature is the same as in version 0.5.0, and the product `k1 * A * k2` is still equal to the gate only up to a global phase. The old function raised an exception for many gates, including CNOT, and could return `k1` and `k2` that contained a SWAP and thus were not local operations. Recalculate any results that you obtained with it. A gate that is not unitary now raises a `ValueError`, so unitarize the gate first if it describes the dynamics in a logical subspace [[#1], [#16]]
* Added: Keyword argument `tol` for `point_in_weyl_chamber`, `point_in_region`, and `weyl_region`. The default value `1e-12` accounts for rounding errors. Use a larger value for coordinates with a lower accuracy [[#17], [#19]]
* Added: Support for Python 3.11 through 3.15
* Added: Support for `numpy` 2. Version 0.6.0 required `numpy < 2.0`.
* Fixed: Points on the surface of the Weyl chamber, such as `(0.9, 0.1, 0.05)`, could be classified as outside of the Weyl chamber due to rounding errors, so that `weyl_region` raised a `ValueError`. In the same way, points on the surface of the perfect entanglers could be assigned to an adjacent region. These are now always in the region `'PE'` [[#17], [#19]]
* Fixed: `c1c2c3` raised the exception "negative dimensions are not allowed" for some gates that are locally equivalent to SWAP [[#16]]
* Fixed: `g1g2g3` and `g1g2g3_from_c1c2c3` no longer return `-0.0` due to rounding errors.
* Fixed: `project_to_PE` with `check_weyl=False` raised a `KeyError` for some points outside of the Weyl chamber, such as `(0.5, 0.2, 0.25)`. It now returns these points unchanged [[#19]]
* Fixed: Errors in the documentation, such as the sign of the states calculated by the `chi_constructor` from `make_PE_krotov_chi_constructor`, and the positions of the regions `'W0*'` and `'W1'` in `random_gate`

## [v0.6.0] - 2024-06-04

* Changed: QuTiP >= 5.0 is now required [[#12]]
* Removed: Compatibility with QuTiP < 5.0 [[#12]]
* Removed: Function `cartan_decomposition`. This would return wrong results, and it is not clear how to implement it correctly. [[#11]]

## [v0.5.0] - 2024-06-03

* Removed: Compatibility with `matplotlib` < 3.3 [[#9]] (thanks to [@evmckinney9](https://github.com/evmckinney9))
* Removed: Compatibility with QuTiP >= 5.0 [[#10]]

## [v0.4.0] - 2022-03-18

This is a maintenance release updating to the latest versions of Python and QuTiP and dropping support of versions that have reached end-of-life.

* Removed: Support for Python 3.5 through 3.7 [[#7]]
* Added: Support for Python 3.8 and 3.9 [[#7]]
* Changed: Use QuTiP 4.6 [[#7]]

## [v0.3.2] - 2019-08-02

* Fixed: Adapt to changes in QuTiP 4.4
* Fixed: Adapt to changes in Sphinx (better-apidoc 0.3.1)

## [v0.3.1] - 2019-02-15

* Fixed: The routine `make_PE_krotov_chi_constructor` now returns a function that is compatible with a stricter interface for `chi_constructor` in the [`krotov`](https://github.com/qucontrol/krotov) package (which now requires that `chi_constructor` routines accept keyword arguments).

## [v0.3.0] - 2019-01-26

* Added: Routine `make_PE_krotov_chi_constructor` for calculating the boundary conditions for the backward propagation in an optimization towards a perfect entangler using Krotov's method

## [v0.2.1](https://github.com/qucontrol/weylchamber/releases/tag/0.2.1) - 2018-12-18

* Fixed: Project metadata

## [v0.2.0](https://github.com/qucontrol/weylchamber/releases/tag/0.2.0) - 2018-12-18

* Added: Conversion between canonical basis and Bell basis: functions `bell_basis`, `gate`, and `mapped_basis`

## [v0.1.0] - 2018-11-22

* Initial release

[Unreleased]: https://github.com/qucontrol/weylchamber/compare/v0.6.0..HEAD
[v0.6.0]: https://github.com/qucontrol/weylchamber/releases/tag/v0.6.0
[v0.5.0]: https://github.com/qucontrol/weylchamber/releases/tag/v0.5.0
[v0.4.0]: https://github.com/qucontrol/weylchamber/releases/tag/v0.4.0
[v0.3.2]: https://github.com/qucontrol/weylchamber/releases/tag/v0.3.2
[v0.3.1]: https://github.com/qucontrol/weylchamber/releases/tag/v0.3.1
[v0.3.0]: https://github.com/qucontrol/weylchamber/releases/tag/v0.3.0
[v0.1.0]: https://github.com/qucontrol/weylchamber/releases/tag/v0.1.0
[#1]: https://github.com/qucontrol/weylchamber/issues/1
[#7]: https://github.com/qucontrol/weylchamber/pull/7
[#9]: https://github.com/qucontrol/weylchamber/pull/9
[#10]: https://github.com/qucontrol/weylchamber/pull/10
[#11]: https://github.com/qucontrol/weylchamber/pull/11
[#12]: https://github.com/qucontrol/weylchamber/pull/12
[#16]: https://github.com/qucontrol/weylchamber/pull/16
[#17]: https://github.com/qucontrol/weylchamber/issues/17
[#18]: https://github.com/qucontrol/weylchamber/issues/18
[#19]: https://github.com/qucontrol/weylchamber/pull/19
