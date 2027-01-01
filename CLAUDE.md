# CLAUDE.md

Python package for analyzing two-qubit gates in the Weyl chamber, on top of [QuTiP](https://qutip.org). Python package `weylchamber` in `src/`.

## Development

The environment is managed by `uv`; the `Makefile` wraps common tasks (`make help`).

- `make test` runs the test suite (pytest, including doctests in modules and `*.md` files; stops at the first failure)
- `make test-lowest` runs it against the lowest supported Python and dependencies
- `make test-notebooks` re-executes the tutorial notebook and compares it to its stored output
- `make lint` runs `black-check`, `isort-check`, `flake8`, `pylint`, and `check-changelog`
- `make black` and `make isort` reformat the code
- `make docs` builds the Sphinx HTML documentation; warnings are errors

Run a single test with `uv run pytest tests/test_weylchamber.py::test_name`.

Keep `CHANGELOG.md` up to date with every user-facing change, see the "Changelog" section of @CONTRIBUTING.md. Entries for breaking changes must tell users how to adapt.

## Conventions

- Python code has a line length of 79. Markdown prose is never hard-wrapped.
- Docstrings are MyST Markdown, rendered by autodoc2 on the API pages. They are user-facing: put implementation rationale in `#` comments. Doctests go in fenced ` ```python ` blocks, with a blank line before the closing fence.
- Every name without a leading underscore in a module is listed in `__all__` or `__private__`.
- An object is documented on the page of the submodule that defines it. The page of the `weylchamber` package only links to the objects it re-exports (`docs/sources/apidoc_renderer.py`).
- Weyl chamber coordinates are in units of π. Gates are `qutip.Qobj` instances or `numpy` arrays in the canonical basis, unless a function expects the Bell basis ("magic basis").
- Comparisons of coordinates with the surfaces of the Weyl chamber or the perfect entanglers need a tolerance, see `tol` in `src/weylchamber/coordinates.py`.
- The stored output of `docs/sources/tutorial.ipynb` is part of the tests. Re-evaluate it with `make notebooks` only if the results are supposed to change.

## Use in the `krotov` package

The [`krotov`](https://github.com/qucontrol/krotov) package depends on this package for its development environment:

- Its doctests and tests use `bell_basis`.
- Its example notebook `07_example_PE.ipynb` uses `make_PE_krotov_chi_constructor`, `from_magic`, `gate`, `c1c2c3`, `g1g2g3_from_c1c2c3`, `concurrence`, `F_PE`, and `WeylChamber`. The stored output of the notebook includes the docstring of `make_PE_krotov_chi_constructor`.
- Its documentation is configured to link to the API documentation of this package on `master` through intersphinx. Objects are referenced by the submodule that defines them, e.g., `weylchamber.perfect_entanglers.make_PE_krotov_chi_constructor`, so moving an object to another submodule breaks such links.

Check any change to these objects with `make test` and `make NOTEBOOKS=docs/sources/notebooks/07_example_PE.ipynb test-notebooks` in a checkout of `krotov` that uses the modified version of this package.

See @CONTRIBUTING.md.
