# Weylchamber Python Package

[![Source code on Github](https://img.shields.io/badge/github-qucontrol/weylchamber-blue.svg)][Github]
[![PyPI](https://img.shields.io/pypi/v/weylchamber.svg)](https://pypi.org/project/weylchamber/)
[![Documentation](https://img.shields.io/badge/docs-gh--pages-blue.svg)][docs]
[![Docs](https://github.com/qucontrol/weylchamber/actions/workflows/docs.yml/badge.svg?branch=master)](https://github.com/qucontrol/weylchamber/actions?query=workflow%3ADocs)
[![Tests](https://github.com/qucontrol/weylchamber/actions/workflows/test.yml/badge.svg?branch=master)](https://github.com/qucontrol/weylchamber/actions?query=workflow%3ATests)
[![Codecov](https://codecov.io/gh/qucontrol/weylchamber/branch/master/graph/badge.svg)](https://codecov.io/gh/qucontrol/weylchamber)
[![BSD License](https://img.shields.io/badge/License-BSD-green.svg)](https://opensource.org/licenses/BSD-3-Clause)
[![Launch Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/qucontrol/weylchamber/master?filepath=docs%2Fsources%2Ftutorial.ipynb)

Python package for analyzing two-qubit gates in the Weyl chamber.

Every two-qubit gate is associated with a point in the "Weyl chamber". Gates that differ only by single-qubit operations are associated with the same point. The `weylchamber` package is built on top of [QuTiP](https://qutip.org). It can

- calculate the Weyl chamber coordinates and the local invariants of a gate,
- decompose a gate into local operations and a canonical gate (Cartan decomposition),
- identify perfect entanglers and the other regions of the Weyl chamber, and calculate the gate concurrence,
- generate random gates, in the entire Weyl chamber or in a specific region,
- plot gates in a three-dimensional rendering of the Weyl chamber, and
- evaluate functionals for optimizing a gate towards a local equivalence class or towards an arbitrary perfect entangler.

The [`krotov` package](https://github.com/qucontrol/krotov) uses `weylchamber` for the [optimization towards a perfect entangler](https://qucontrol.github.io/krotov/howto.html#howto-pe-optimization) with Krotov's method. The function `weylchamber.perfect_entanglers.make_PE_krotov_chi_constructor` provides the required `chi_constructor`. For a local equivalence class, only the functional `J_T_LI` is available, not the `chi_constructor`.

Development happens on [Github][]. You can read the full documentation [online][docs].

## Installation

To install the latest released version of `weylchamber`:

```
pip install weylchamber
```

or, if you use [uv](https://docs.astral.sh/uv/):

```
uv add weylchamber
```

To install the latest development version from [Github][]:

```
pip install git+https://github.com/qucontrol/weylchamber.git@master
```

## Usage

Calculate the Weyl chamber coordinates of a gate, in units of π, and check whether it is a perfect entangler:

```python
>>> import qutip
>>> import weylchamber
>>> U = qutip.core.gates.sqrtiswap()
>>> c1, c2, c3 = weylchamber.c1c2c3(U)
>>> (c1, c2, c3)
(0.25, 0.25, 0.0)
>>> weylchamber.weyl_region(c1, c2, c3)
'PE'
>>> weylchamber.concurrence(c1, c2, c3)
1.0

```

Decompose it into the canonical gate `A` for these coordinates and the local operations `k1` and `k2`, up to a global phase:

```python
>>> k1, A, k2 = weylchamber.cartan_decomposition(U)
>>> A == weylchamber.canonical_gate(c1, c2, c3)
True
>>> phase_factor = ((k1 * A * k2).dag() * U).tr() / 4
>>> (phase_factor * k1 * A * k2 - U).norm() < 1e-12
True

```

Show the gate in the Weyl chamber:

```python
>>> w = weylchamber.WeylChamber()
>>> w.add_point(c1, c2, c3)

```

In a Jupyter notebook, `w` in the last line of a cell displays the figure. Elsewhere, call `w.plot()` to draw it with `matplotlib`.

See the [Tutorial](https://qucontrol.github.io/weylchamber/tutorial.html) for details.

## Development

The project uses [uv](https://docs.astral.sh/uv/) to manage the development environment and [`make`](https://www.gnu.org/software/make/) as a task runner. After cloning the repository, run

```
make develop
```

to create a virtual environment with all development dependencies. Run `make help` for an overview of available targets, and see [CONTRIBUTING.md][] for full contributing guidelines.

[Github]: https://github.com/qucontrol/weylchamber
[docs]: https://qucontrol.github.io/weylchamber/
[CONTRIBUTING.md]: https://github.com/qucontrol/weylchamber/blob/master/CONTRIBUTING.md
