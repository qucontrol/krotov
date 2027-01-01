# CLAUDE.md

Python implementation of Krotov's method for quantum optimal control, on top of [QuTiP](https://qutip.org). Python package `krotov` in `src/`.

## Development

The environment is managed by `uv`; the `Makefile` wraps common tasks (`make help`).

- `make test` runs the test suite (pytest, including doctests in modules and `*.md` files; stops at the first failure)
- `make test-lowest` runs it against the lowest supported Python and dependencies
- `make test-notebooks` re-executes the example notebooks and compares them to their stored output (several minutes); set `NOTEBOOKS` to select notebooks
- `make lint` runs `black-check`, `isort-check`, `flake8`, `pylint`, and `check-changelog`
- `make black` and `make isort` reformat the code
- `make docs` builds the Sphinx HTML documentation; warnings are errors

Run a single test with `uv run pytest tests/test_krotov.py::test_name`.

Keep `CHANGELOG.md` up to date with every user-facing change, see the "Changelog" section of @CONTRIBUTING.md. Entries for breaking changes must tell users how to adapt.

## Conventions

- Python code has a line length of 79. Markdown prose is never hard-wrapped.
- Docstrings are MyST Markdown, rendered by autodoc2 on the API pages. They are user-facing: put implementation rationale in `#` comments. Doctests go in fenced ` ```python ` blocks, with a blank line before the closing fence.
- Every name without a leading underscore in a module is listed in `__all__` or `__private__`.
- An object is documented on the page of the submodule that defines it. The page of the `krotov` package only links to the objects it re-exports (`docs/sources/apidoc_renderer.py`).
- "Controls" are defined on the points of the time grid, "pulses" on its intervals, see `src/krotov/conversions.py`.
- The stored output of the example notebooks is part of the tests. Re-evaluate them with `make notebooks` only if the results are supposed to change.

See @CONTRIBUTING.md.
