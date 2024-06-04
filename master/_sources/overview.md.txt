# Krotov Python Package

```{only} html
[![Source code on Github](https://img.shields.io/badge/github-qucontrol/krotov-blue.svg)](https://github.com/qucontrol/krotov)
[![Documentation](https://img.shields.io/badge/docs-gh--pages-blue.svg)](https://qucontrol.github.io/krotov)
[![Krotov on the Python Package Index](https://img.shields.io/pypi/v/krotov.svg)](https://pypi.org/project/krotov)
[![Docs](https://github.com/qucontrol/krotov/actions/workflows/docs.yml/badge.svg?branch=master)](https://github.com/qucontrol/krotov/actions?query=workflow%3ADocs)
[![Tests](https://github.com/qucontrol/krotov/actions/workflows/test.yml/badge.svg?branch=master)](https://github.com/qucontrol/krotov/actions?query=workflow%3ATests)
[![Codecov](https://codecov.io/gh/qucontrol/krotov/branch/master/graph/badge.svg)](https://codecov.io/gh/qucontrol/krotov)
[![BSD License](https://img.shields.io/badge/License-BSD-green.svg)](https://opensource.org/licenses/BSD-3-Clause)
[![Launch Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/qucontrol/krotov/master?filepath=docs%2Fsources%2Fnotebooks)
[![DOI](https://img.shields.io/badge/DOI-10.21468/SciPostPhys.7.6.080-blue.svg)](https://doi.org/10.21468/SciPostPhys.7.6.080)
```

Python implementation of Krotov's method for quantum optimal control.

This implementation follows the original implementation in the [QDYN Fortran library](https://www.qdyn-library.net).

The {mod}`krotov` package is built on top of [QuTiP](https://qutip.org).

Development happens on [Github](https://github.com/qucontrol/krotov). You can read the full documentation [online](https://qucontrol.github.io/krotov).

If you use the {mod}`krotov` package in your research, please {ref}`cite it <citing-krotov>`.

## Purpose

Optimal control is a cornerstone of quantum technology: relying not just on a passive understanding of quantum mechanics, but on the *active* utilization of the quantum properties of matter. Quantum optimal control asks how to manipulate the dynamics of a quantum system in some desired way. This is essential for the realization of quantum computers and related technologies such as quantum sensing.

Krotov's method and GRAPE are the two leading gradient-based optimization algorithms used in numerical quantum optimal control. Krotov's method distinguishes itself by guaranteeing monotonic convergence for near-continuous control fields. This makes it particularly useful for exploring the limits of controllability in a physical system. While GRAPE is found in various software packages, there was no open source implementation of Krotov's method before this package, which provides that missing implementation.

The Krotov package targets both students wishing to enter the field of quantum control and researchers in the field. It was designed towards the following goals:

- Use the [QuTiP](https://qutip.org) library as a platform for numerically describing quantum systems.
- Provide a collection of examples inspired by recent publications in the [Jupyter notebook](https://jupyter.org) format, allowing for interactive exploration of the method.
- Define a general interface for formulating *any* quantum control problem, which may extend to other optimization methods in the future.
- Serve as a reference implementation of Krotov's method, and as a foundation against which to test other implementations.
- Enable the more widespread use of Krotov's method, for example in the design of experiments.

## Prerequisites

The Krotov package requires Python 3.11 or later. Its main dependency is [QuTiP](https://qutip.org) (version 5), apart from the [core packages of the Python scientific ecosystem](https://scipy.org). All dependencies are installed automatically.

Install the package into a [virtual environment](https://docs.python.org/3/glossary.html#term-virtual-environment), so that its dependencies cannot conflict with those of other projects. You can create one with the {mod}`venv` module of the Python standard library, or with [uv](https://docs.astral.sh/uv/).

## Installation

To install the latest released version of {mod}`krotov` with [pip](https://pip.pypa.io), create and activate a virtual environment, and then install the package from the [Python Package Index](https://pypi.org/project/krotov):

```shell
python -m venv .venv
source .venv/bin/activate  # on Windows: .venv\Scripts\activate
python -m pip install krotov
```

If you manage your project with [uv](https://docs.astral.sh/uv/), add {mod}`krotov` to the dependencies of the project:

```shell
uv add krotov
```

Outside of a project, use `uv` to create a virtual environment and to install the package into it:

```shell
uv venv
uv pip install krotov
```

To install the latest development version of {mod}`krotov` from [Github](https://github.com/qucontrol/krotov), replace the package name with the URL of the repository:

```shell
python -m pip install git+https://github.com/qucontrol/krotov.git@master
```

The same URL works with `uv pip install` and `uv add`.

The [Python Packaging User Guide](https://packaging.python.org/en/latest/tutorials/installing-packages/) explains the installation of Python packages in more detail.

## Usage

To use Krotov's method for quantum optimal control in a Python script or [Jupyter notebook](https://jupyter.org), start with

```python
import krotov
import qutip
```

Then,

1. define the necessary quantum operators and states using [QuTiP](https://qutip.org).
2. create a list of objectives, as instances of {class}`krotov.Objective <krotov.objectives.Objective>`.
3. call {func}`krotov.optimize_pulses <krotov.optimize.optimize_pulses>` to perform an optimization of an arbitrary number of control fields over all the objectives.

See {ref}`using-krotov-with-qutip` and {ref}`krotov-example-notebooks` for details. You can read the example notebooks [on nbviewer](https://nbviewer.org/github/qucontrol/krotov/blob/master/docs/sources/notebooks/), or [run them on Binder](https://mybinder.org/v2/gh/qucontrol/krotov/master?filepath=docs%2Fsources%2Fnotebooks) without installing anything.

(citing-krotov)=
## Citing the Krotov Package

:::{attention}
Please cite the {mod}`krotov` package as

- M. H. Goerz *et al*., *Krotov: A Python implementation of Krotov's method for quantum optimal control*, [SciPost Phys. 7, 080](https://scipost.org/SciPostPhys.7.6.080) (2019)
:::

You can also print this from `krotov.__citation__`:

```python
>>> print(krotov.__citation__)
M. H. Goerz et al., Krotov: A Python implementation of Krotov's method for quantum optimal control, SciPost Phys. 7, 080 (2019)

```

The corresponding BibTeX entry is available in `krotov.__bibtex__`:

```python
>>> print(krotov.__bibtex__)
@article{GoerzSPP2019,
    author = {Michael H. Goerz and Daniel Basilewitsch and Fernando Gago-Encinas and Matthias G. Krauss and Karl P. Horn and Daniel M. Reich and Christiane P. Koch},
    title = {Krotov: A {Python} implementation of {Krotov's} method for quantum optimal control},
    journal={SciPost Phys.},
    volume={7},
    pages={80},
    year={2019},
    doi={10.21468/SciPostPhys.7.6.080},
}

```
