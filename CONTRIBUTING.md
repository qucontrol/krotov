Contributing
============


Contributions are welcome, and they are greatly appreciated! Every little bit helps, and credit will always be given.

Code of Conduct
---------------

Everyone interacting in the `krotov` project's code base, issue tracker, and any communication channels is expected to follow the [PyPA Code of Conduct](https://www.pypa.io/en/latest/code-of-conduct/).

Report Bugs and Submit Feedback
-------------------------------

Report bugs and propose features by filing an issue at <https://github.com/qucontrol/krotov/issues>.

When reporting a bug, please include:

-   Your operating system name and version.
-   Any details about your local setup that might be helpful in troubleshooting.
-   Detailed steps to reproduce the bug, ideally a minimal but complete script or notebook.
-   All error messages in full, as plain text. If the output is long, attach it as a file.

When proposing a feature, explain how it would work and keep the scope as narrow as possible. Remember that this is a volunteer-driven project.

Get Started!
------------

The project uses [uv](https://docs.astral.sh/uv/) to manage the development environment and [`make`](https://www.gnu.org/software/make/) as a task runner. uv downloads and manages the required Python interpreters for you, so these two tools are all you need to install.

Follow [Aaron Meurer's Git Workflow Notes](https://www.asmeurer.com/git-workflow/) (with `qucontrol/krotov` instead of `sympy/sympy`). In short:

1.  Fork the repo on GitHub to your personal account and add your fork as a remote.
2.  Pull in the latest changes from the `master` branch.
3.  Create a topic branch, make your changes, and commit them (testing locally).
4.  Push the topic branch to *your* fork and open a pull request against the base `master` branch.

In your checkout, run `make develop` to create a virtual environment with all development dependencies and an editable install of the package. Run `make help` to see all available targets.

Pull Request Guidelines
-----------------------

Before you submit a pull request, check that it meets these guidelines:

1.  The pull request should include tests.
2.  If the pull request adds functionality, the docs should be updated.
3.  Check <https://github.com/qucontrol/krotov/actions> and make sure that the tests pass for all supported Python versions.

Commit messages and pull request descriptions follow the guidelines at <https://github.com/goerz/commit-pr-messages>.

Branching Model
---------------

For developers with direct access to the repository, `krotov` uses a simple branching model where all development happens directly on the `master` branch. Releases are tags on `master`. Every commit on `master` *should* pass all tests and be well-documented, so that `git bisect` remains effective.

For any non-trivial issue, work on a topic branch instead. To create one that addresses issue #1:

~~~ shell
git checkout -b 1-title-of-issue
git push -u origin 1-title-of-issue
~~~

Commit early and often on topic branches; they carry no restrictions and you are welcome to rewrite history by force-pushing. Before merging, clean up the commit history:

-   Use `git commit --amend` to fold work into your previous commit and to fix commit messages. This is the ideal way to make frequent snapshots without leaving behind meaningless commits like "fix typos".
-   Squash related commits together, e.g. `git rebase -i HEAD~4`. See the ["Rewriting History" chapter of Pro Git](https://git-scm.com/book/en/v2/Git-Tools-Rewriting-History).
-   The `--fixup` flag for `git commit` marks a commit to be squashed into an earlier one with `git rebase --autosquash`.
-   If significant work lands on `master` while you work, periodically rebase onto it (`git rebase master`) rather than merging it in. See [Merging vs. Rebasing](https://www.atlassian.com/git/tutorials/merging-vs-rebasing).

If you collaborate with others on a topic branch, coordinate before rewriting history.

When the issue is fixed, merge the topic branch back with an explicit merge commit and delete it:

~~~ shell
git checkout master
git merge --no-ff 1-title-of-issue
git push origin master
git push --delete origin 1-title-of-issue
git branch -D 1-title-of-issue
~~~

The `--no-ff` option is critical, so that an explicit merge commit is created (especially if you rebased). Summarize the branch's changes in that commit message.

Testing
-------

The `krotov` package includes a full test suite using [pytest](https://docs.pytest.org/en/latest/). We strive for a [test coverage](https://codecov.io/gh/qucontrol/krotov) above 90%.

From a checkout of the repository, run

~~~ console
make test
~~~

to run the entire suite except for the example notebooks. By default, uv selects the highest supported Python; use e.g. `make PYTHON=3.11 test` to run on a specific interpreter, or `make test-lowest` to test against the lowest supported Python and dependency versions.

Tests live in the `tests` subfolder, in files named `test_*.py` containing functions named `test_*`. In addition, [doctests](https://docs.python.org/3/library/doctest.html) in docstrings and in the documentation source files are collected and run. Write doctests inside fenced ` ```python ` blocks, with a blank line before the closing fence.

To run a subset of the tests, call `pytest` directly, e.g. `uv run pytest tests/test_krotov.py` for a single file, `uv run pytest tests/test_krotov.py::test_valid_version` for a single test, or `uv run pytest --doctest-modules src` for the doctests in the docstrings.

The [example notebooks](#contribute-examples) are also tests: the [nbval plugin](https://nbval.readthedocs.io/en/latest/) re-executes each notebook and compares the result to the stored output. This takes several minutes, so it is a separate target:

~~~ console
make test-notebooks
make NOTEBOOKS=docs/sources/notebooks/09_example_numpy.ipynb test-notebooks
~~~

The `master` branch should always pass all tests. To commit a test that currently fails, push it to a topic branch, or mark it as failing: with the decorator `@pytest.mark.xfail` for a normal test, or with the comment `# NBVAL_RAISES_EXCEPTION` (preferred) or `# NBVAL_SKIP` in the first line of a notebook cell.

To set a debugger breakpoint, use Python's built-in `breakpoint()` and run `pytest` with the option `-s`. The development environment includes [ipdb](https://github.com/gotcha/ipdb); activate it by setting the environment variable `PYTHONBREAKPOINT=ipdb.set_trace`. For a notebook, convert it to a script first:

~~~ console
uv run jupyter nbconvert --to=python --stdout docs/sources/notebooks/05_example_transmon_xgate.ipynb > debug.py
uv run --with ipython ipython --pdb debug.py
~~~

The `krotov.optimize_pulses` routine emits log messages for debugging. To see them, set the level of the `krotov` logger:

~~~ python
import logging
logging.basicConfig(format="%(asctime)s:%(message)s")
logging.getLogger('krotov').setLevel(logging.DEBUG)
~~~

Code Style
----------

All code must be compatible with [PEP 8](https://peps.python.org/pep-0008/), with a line length limit of 79 characters (exceptions are permissible where they significantly improve readability). Beyond that, the project uses the [Black code style](https://black.readthedocs.io/en/stable/the_black_code_style/current_style.html) and sorts imports with [isort](https://pycqa.github.io/isort/) per the configuration in `pyproject.toml`.

-   `make black` / `make isort` reformat the code in place; `make black-check` / `make isort-check` only report deviations.
-   The style is enforced by the test suite and by [pre-commit](https://pre-commit.com) git hooks that block non-conforming commits. Install them with `make pre-commit`.
-   `make flake8` and `make pylint` provide additional, non-mandatory guidance on possible improvements.

Write Documentation
-------------------

More documentation is always welcome, whether in the official docs, in docstrings, or elsewhere on the web. The documentation is built with [Sphinx](https://www.sphinx-doc.org/) from [MyST Markdown](https://myst-parser.readthedocs.io/) sources (`.md`). Both prose and docstrings may include [math in LaTeX syntax](https://www.sphinx-doc.org/en/master/usage/extensions/math.html). Aim to structure the documentation along the [four Diátaxis categories](https://diataxis.fr): tutorials, how-to guides, reference/API, and explanations.

Every public function or class needs a [docstring](https://peps.python.org/pep-0257/), and every public name must be listed in its module's `__all__` (or in `__private__`), because the API page is generated automatically from `__all__`.
The API page is built by [sphinx-autodoc2](https://sphinx-autodoc2.readthedocs.io/).
Write docstrings in MyST Markdown, matching the prose sources.

Document module variables and attributes with a string immediately after the definition. Instance attributes are declared in the class body as an annotation (`tlist: np.ndarray`) with such a string. Describe the arguments of `__init__` in the class docstring; the `__init__` method itself should have no docstring.

Markdown prose is not hard-wrapped: a paragraph, a list item, or a table row is one long line, so that editing a sentence never reflows the lines around it. Only fenced code blocks keep their own line breaks. Docstrings are wrapped at 79 characters.

Citations use the keys in `docs/sources/refs.bib`, e.g. `` {cite}`GoerzSPP2019` `` (see [sphinxcontrib-bibtex](https://sphinxcontrib-bibtex.readthedocs.io/en/latest/)).

The documentation defines TeX macros for quantum mechanics (see `mathjax3_config` in `docs/sources/conf.py`). Use them instead of writing out the notation:

-   `\bra{\Psi}`, `\ket{\Psi}`, and `\Braket{\Phi}{\Psi}` for states and overlaps (`\Bra` and `\Ket` resize automatically). Do not use `\langle`, `\rangle`, or `\vert` directly.
-   `\Op{H}` for operators, `\identity`, `\Liouville`, and `\DynMap`
-   `\Abs{x}`, `\AbsSq{x}`, `\Norm{x}`, and `\avg{x}` (`\Avg` resizes automatically)
-   `\dd` for the differential
-   `\tr`, `\diag`, `\abs`, `\pop`, `\Re`, and `\Im` for functions
-   `\aux`, `\opt`, `\tgt`, `\init`, `\lab`, and `\rwa` for text labels

Build the documentation locally with

~~~ console
make docs
~~~

Every push to GitHub builds the documentation, and a push to `master` or of a release tag deploys it to the `gh-pages` branch, which is served at <https://qucontrol.github.io/krotov/>. Do not edit that branch manually.

Contribute Examples
-------------------

Examples are [Jupyter notebooks](https://jupyter.org) in the folder `docs/sources/notebooks`. They are rendered as part of the documentation, with the output that is stored in the notebook, and verified by the automated tests. To add one:

1.  Put all imports in a cell near the top of the notebook, with `# NBVAL_IGNORE_OUTPUT` as the first line. Use the [watermark](https://github.com/rasbt/watermark) package to print the versions of imported packages:

    ~~~ python
    # NBVAL_IGNORE_OUTPUT
    %load_ext watermark
    import qutip
    import numpy as np
    import matplotlib.pylab as plt
    %watermark -v --iversions
    ~~~

2.  If the notebook uses the TeX macros, redefine them in a Markdown cell below the imports, so that they also work outside of the documentation. Copy that cell from one of the existing notebooks. In all Markdown cells, do not start a line inside a formula with a character that has a meaning in Markdown, such as `#`, `+`, `-`, `*`, or `>`. GitHub would render it as a heading or a list, even inside of `$...$`.

3.  Evaluate the notebook in the development environment with `make NOTEBOOKS=docs/sources/notebooks/<name>.ipynb notebooks`.

4.  Check that the notebook passes `make test-notebooks` and renders correctly with `make docs`. After pushing your branch, also check the notebook on GitHub, since it may fail to render formulas that are correct in the documentation.

Run `make jupyter-lab` to edit the notebooks in the development environment. To get readable diffs for notebooks, install [nbdime](https://nbdime.readthedocs.io/en/latest/) and run `nbdime config-git --enable --global`.

Changelog
---------

User-facing changes are tracked in [`CHANGELOG.md`](https://github.com/qucontrol/krotov/blob/master/CHANGELOG.md), which follows the [Keep a Changelog](https://keepachangelog.com/en/1.0.0/) format. Whenever you make a user-facing change — in a pull request or a direct commit, add a bullet under the `## [Unreleased]` heading at the top of the file, with an inline category prefix (`Added:`, `Changed:`, `Deprecated:`, `Removed:`, `Fixed:`, or `Security:`):

~~~ markdown
## [Unreleased]

* Added: `frobnicate` function [[#12]]
* Fixed: crash when reading an empty input file [[#15], [#16]]
~~~

Link the relevant issue and pull request with a reference-style label `[[#N]]` (listing the issue before the pull request that closes it). You only need to write the `[[#N]]` marker in the bullet; run `make changelog` to fill in the matching link definition at the bottom of the file (it queries the GitHub API to record whether `#N` is an issue or a pull request, so it needs network access). Skip changelog entries for changes that are not user-facing: CI, dependency bumps, formatting, typo fixes, and internal-only refactoring (a leading underscore, e.g. `_helper`, marks a name as internal).

Validate the file with:

~~~ console
make check-changelog   # verify every reference has a link definition (no network)
make changelog         # additionally add any missing [#N] link definitions
~~~

`make check-changelog` runs as part of `make lint` and in CI. It is purely textual and makes no network calls; it does not verify that the links actually resolve or that the issue-vs-pull-request category is correct, so double-check those manually.

You never edit the release headings or version links by hand: `make release` transforms the changelog automatically. For the release commit it renames `## [Unreleased]` to `## [vX.Y.Z] - YYYY-MM-DD` and updates the version links at the bottom (pointing `[Unreleased]` at `…/compare/vX.Y.Z..HEAD` and adding `[vX.Y.Z]: …/releases/tag/vX.Y.Z`), opening the file in your editor first so you can review and refine the release notes. The tagged release commit therefore contains no `## [Unreleased]` section; a fresh empty one is added back in the immediately following `+dev` version-bump commit that opens the next development cycle. The signed git tag and the GitHub release for the version reuse that section's notes verbatim, so the release notes never have to be retyped.

Versioning
----------

Releases follow [Semantic Versioning](https://semver.org) and version numbers must be compatible with [PEP 440](https://peps.python.org/pep-0440/): `major.minor.patch`, e.g. `0.1.0` for the first release and `1.0.0` for the first *stable* release. Pre-releases (`1.0.0-rc1`, `1.0.0-dev1`) and, sparingly, post-releases for metadata/documentation fixes (`1.0.0.post1`) are permitted.

The current version is exposed as the `__version__` attribute of the `krotov` package. Between releases, `__version__` on `master` carries a `+dev` local-version suffix (["local version identifier"](https://peps.python.org/pep-0440/#local-version-identifiers)); this suffix must never appear in a release published to [PyPI](https://pypi.org).

Releases can only be made by administrators of the GitHub repository who are also maintainers of the [PyPI project](https://pypi.org/project/krotov/). Cut a release with

~~~ shell
make release
~~~

which applies the conventions above automatically. Releases are tagged in git using the version string prefixed with "v" (e.g. `v1.0.0`), which publishes them at <https://github.com/qucontrol/krotov/releases>.
