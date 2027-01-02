r"""Time propagation, for use as `propagator` in {func}`.optimize_pulses`.

The numerical effort involved in the optimization is almost entirely within the
simulation of the system dynamics. In every iteration and for every objective,
the system must be "propagated" once forward in time and once backward in time,
see also {mod}`krotov.parallelization`. The update in Krotov's method is
"sequential": the value of the controls in each time step depends on the states
at that time. This makes it impossible to use a routine like
{func}`qutip.mesolve` for propagating over the entire time grid.

## Propagation methods

The recommended choice is `propagator='auto'`, or the name of one of the
methods described in {func}`.init_prop`. For each objective, the optimization
then sets up a {class}`.PWCPropagator` object that holds the propagated state
and all required memory, and that steps through the time grid. This avoids
converting between data structures in every time step.

The options of a method can be set with {func}`functools.partial`. For example,
to use the ODE solver of QuTiP with a specific integrator and precision, pass
the following as `propagator`:

```python
>>> from functools import partial
>>> from krotov.propagators import QutipPropagator
>>> propagator = partial(QutipPropagator, integrator='vern7', atol=1e-10)

```

## Propagator functions

Alternatively, the `propagator` may be a function that propagates a given state
by a single time step. This is useful if the states or operators are not QuTiP
objects, or for dynamics that are not covered by the above methods, such as
time-dependent Lindblad operators. The signature of the function must be the
same as that of the "reference" {func}`.expm` propagator:

```python
>>> str(inspect.signature(krotov.propagators.expm))
'(H, state, dt, c_ops=None, backwards=False, initialize=False)'

```

The arguments are as follows (cf. {class}`.Propagator`):

- `H` is the system Hamiltonian or Liouvillian, in a nested-list format similar
  to that used by {func}`qutip.mesolve`, e.g., for a Hamiltonian
  $\Op{H} = \Op{H}_0 + c \Op{H}_1$, where $c$ is the value of a control field
  at a particular point in time, `propagator` would receive a list
  `[H0, [H1, c]]` where `H0` and `H1` are {class}`qutip.Qobj` operators. The
  nested list for `H` used here, with scalar values for the controls, is
  obtained internally from the format used by {func}`~qutip.mesolve`,
  with time-dependent controls over the entire time grid, via
  {func}`.plug_in_pulse_values`.
- `state` is the {class}`qutip.Qobj` state that should be propagated, either a
  Hilbert space state, or a density matrix.
- `dt` is the time step (a float). It is always positive, even for
  `backwards=True`.
- `c_ops` is `None`, or a list of collapse (Lindblad) operators, where each
  list element is a {class}`qutip.Qobj` instance (or possibly a nested list,
  for time-dependent Lindblad operators). Note that it is generally preferred
  for `H` to be a Liouvillian, for dissipative dynamics.
- `backwards` (`bool`): If passed as `True`, the `propagator` should propagate
  backward in time. In Hilbert space, this means using `-dt` instead of `dt`.
  In Liouville space, there is no difference between forward and backward
  propagation. In the context of Krotov's method, the backward propagation uses
  the conjugate Hamiltonian, respectively Liouvillian. However, the
  `propagator` routine does not need to be aware of this fact: it will receive
  the appropriate `H` and `c_ops`.
- `initialize` (`bool`): A flag to indicate the beginning of a propagation over
  a time grid. If `False` in subsequent calls, the `propagator` may assume that
  the input `state` is the result of the previous call to `propagator`.

The {func}`.expm` propagator is exact to machine precision, but slow.

The `initialize` flag enables "stateful" propagators that cache data between
calls. This can significantly improve numerical efficiency.
{class}`.DensityMatrixODEPropagator` is an example for such a propagator. In
general, any stateful `propagator` function should be an instance of
{class}`.Propagator`.
"""

import cmath
import copy
import math
from abc import ABC, abstractmethod
from functools import cache, partial
from types import SimpleNamespace

import numpy as np
import qutip
import scipy
import threadpoolctl
from qutip.core.superoperator import stack_columns, unstack_columns

from .conversions import (
    _pulses_for_propagation,
    extract_controls,
    extract_controls_mapping,
)
from .parameterizations import _get_parameterization, _is_same_parameterization

__all__ = [
    'init_prop',
    'PWCPropagator',
    'ChebyPropagator',
    'TaylorPropagator',
    'ExpPropagator',
    'QutipPropagator',
    'PROPAGATION_METHODS',
    'expm',
    'Propagator',
    'DensityMatrixODEPropagator',
]
__private__ = []


def init_prop(
    state,
    H,
    tlist,
    *,
    method='auto',
    c_ops=None,
    args=None,
    backward=False,
    **kwargs,
):
    r"""Initialize a propagator that steps through the time grid.

    Arguments:

    - `state` ({class}`qutip.Qobj`): The initial state, a ket or a density
      matrix. Any operator is treated as a density matrix. For a backward
      propagation, this is the state at the final time.
    - `H` (`list` or {class}`qutip.Qobj`): The Hamiltonian or Liouvillian, in
      nested-list format. Each control is a function, a string, a
      `qutip.Coefficient`, or an array of values on the points of `tlist`. It
      may be wrapped in a {class}`.ParameterizedAmplitude`.
    - `tlist` (`numpy.ndarray`): The time grid. The values must be strictly
      increasing, but do not have to be uniform.
    - `method` (`str` or `type`): One of `'auto'`, `'cheby'`, `'taylor'`,
      `'expm'`, `'qutip'`, or a subclass of {class}`PWCPropagator`, see below.
    - `c_ops` (`list` or `None`): Time-independent Lindblad operators. These
      are combined with `H` into a Liouvillian, and require that `state` is a
      density matrix.
    - `args` (`dict` or `None`): Values for the static parameters of the
      controls
    - `backward` (`bool`): If `True`, step backward from the end of the time
      grid. For a Hamiltonian, this inverts the time evolution, except that
      any `c_ops` enter as the adjoint of the dissipator. If `H` is a
      Liouvillian $\Liouville$, each step applies $\exp[\Liouville \dd t]$
      independently of the direction, so that `H` should be the *adjoint*
      Liouvillian (the convention for the co-states in Krotov's method).
    - `**kwargs`: Options for the `method`

    Returns a {class}`PWCPropagator`.

    The available methods are

    - `'cheby'`: {class}`ChebyPropagator`, for a Hermitian Hamiltonian
    - `'taylor'`: {class}`TaylorPropagator`, for any Hamiltonian or Liouvillian
    - `'expm'`: {class}`ExpPropagator`, for very small systems
    - `'qutip'`: {class}`QutipPropagator`, for using the ODE solvers of QuTiP
    - `'auto'`: For a Hermitian Hamiltonian, `'expm'` up to a dimension of 10,
      and `'cheby'` for larger systems. Otherwise, `'taylor'`.

    For example, to propagate a two-level system:

    ```python
    >>> import numpy as np
    >>> import qutip
    >>> H = [qutip.sigmaz(), [qutip.sigmax(), lambda t: 0.5]]
    >>> tlist = np.linspace(0, 1, 11)
    >>> propagator = init_prop(qutip.basis(2, 0), H, tlist)
    >>> while propagator.prop_step() is not None:
    ...     pass
    >>> print("t = %.1f" % propagator.t)
    t = 1.0
    >>> print("population: %.3f" % abs(propagator.state[1, 0])**2)
    population: 0.162

    ```
    """
    nested_list = H if isinstance(H, list) else [H]
    for item in nested_list:
        op = item[0] if isinstance(item, list) and len(item) == 2 else item
        if not isinstance(op, qutip.Qobj):
            msg = (
                "H must be a qutip.Qobj, or a nested list of operators and "
                "controls, not contain %r" % type(op)
            )
            raise TypeError(msg)
    dynamics = SimpleNamespace(H=nested_list, c_ops=(c_ops or []))
    controls = extract_controls([dynamics])
    mapping = extract_controls_mapping([dynamics], controls)[0]
    pulses = _pulses_for_propagation(nested_list, controls, tlist, args)
    generator = _Generator(
        state, nested_list, pulses, mapping, c_ops, backward=backward
    )
    return _init_prop(
        state, generator, tlist, method=method, backward=backward, **kwargs
    )


def _init_prop(state, generator, tlist, *, method, backward, **kwargs):
    """Initialize a propagator from a `_Generator`."""
    if isinstance(method, str):
        if method == 'auto':
            method = 'taylor'
            if generator.isherm:
                method = 'expm' if generator.size <= 10 else 'cheby'
        try:
            method = PROPAGATION_METHODS[method]
        except KeyError:
            msg = "Unknown propagation method %r. Must be one of %s" % (
                method,
                ", ".join(
                    repr(name) for name in ['auto', *PROPAGATION_METHODS]
                ),
            )
            raise ValueError(msg) from None
    return method(state, generator, tlist, backward=backward, **kwargs)


_NO_METHOD_MSG = (
    "%s has no option 'method'. Use 'integrator' for the integrator of "
    "QutipPropagator"
)


def _parse_method(propagator):
    """Split the `propagator` argument of `optimize_pulses` into a `method` and
    `kwargs` for `_init_prop`.

    Return `None` if `propagator` is instead a function (or `Propagator`) that
    propagates a given state by a single time step.
    """
    args, kwargs = (), {}
    if isinstance(propagator, partial):
        args, kwargs = propagator.args, propagator.keywords
        propagator = propagator.func
    if isinstance(propagator, str):
        return propagator, kwargs
    if isinstance(propagator, type) and issubclass(propagator, PWCPropagator):
        if len(args) > 0:
            msg = "The options of %s must be keyword arguments" % (
                propagator.__name__
            )
            raise TypeError(msg)
        if 'method' in kwargs:
            raise TypeError(_NO_METHOD_MSG % propagator.__name__)
        return propagator, kwargs
    if isinstance(propagator, PWCPropagator):
        msg = (
            "The propagator must be the name of a method or a subclass of "
            "PWCPropagator, not an instance of %s" % type(propagator).__name__
        )
        raise TypeError(msg)
    if not callable(propagator):
        msg = (
            "The propagator must be the name of a method, a subclass of "
            "PWCPropagator, or a function, not %r" % (propagator,)
        )
        raise TypeError(msg)
    return None


class _Generator:
    """Numerical data for the right-hand side of the equation of motion.

    The equation of motion is `∂v/∂t = factor * H(t) * v`, where `v` is the
    vector that represents the state, and `H(t) = H₀ + ∑ₗ ϵₗ(t) Hₗ`. For a
    ket, `H` is the Hamiltonian and `factor` is -1j. For a density matrix, `v`
    contains the stacked columns, `H` is the Liouvillian, and `factor` is 1.

    Note that `H₀` is always the first element of `ops`, or `None` if there is
    no drift. It is followed by the `Hₗ`. For each of these, `terms` contains a
    tuple `(i, parameterization)`, where `i` is the index in `pulses`. The
    `ϵₗ(t)` is either that pulse directly, if the `parameterization` is `None`,
    or a function of it.

    With `backward=True`, if the generator for a density matrix is constructed
    from a Hamiltonian, it is the one for the backward propagation. For a ket,
    `PWCPropagator` takes care of the direction.
    """

    def __init__(
        self, state, H, pulses, mapping, c_ops=None, *, backward=False
    ):
        c_ops = c_ops or []
        if not isinstance(state, qutip.Qobj):
            msg = "The state must be a qutip.Qobj, not %s" % type(state)
            raise TypeError(msg)
        if any(isinstance(c_op, list) for c_op in c_ops):
            msg = (
                "Time-dependent collapse operators are not implemented. "
                "Use a time-dependent Liouvillian as H instead."
            )
            raise NotImplementedError(msg)
        controlled = set(i for indices in mapping[0] for i in indices)
        drift = [
            # An item that is not controlled may be `[H1, value]`
            item[0] * item[1] if isinstance(item, list) else item
            for (i, item) in enumerate(H)
            if i not in controlled
        ]
        is_super = any(
            op.issuper for op in drift + [H[i][0] for i in controlled]
        )
        self.dims = state.dims
        self.shape = state.shape
        self.is_ket = state.isket and not is_super
        self.factor = -1j if self.is_ket else 1.0
        if self.is_ket and len(c_ops) > 0:
            msg = "The state must be a density matrix if there are any c_ops"
            raise ValueError(msg)
        if not (self.is_ket or state.isoper or state.isoperket):
            msg = "Cannot propagate a state of type %r" % state.type
            raise ValueError(msg)

        ops = [sum(drift[1:], start=drift[0]) if len(drift) > 0 else None]
        self.terms = []
        for i_pulse, indices in enumerate(mapping[0]):
            for i in indices:
                op, ampl = H[i]
                term = (i_pulse, _get_parameterization(ampl))
                for j, (j_pulse, parameterization) in enumerate(self.terms):
                    if j_pulse == i_pulse and _is_same_parameterization(
                        parameterization, term[1]
                    ):
                        ops[j + 1] += op
                        break
                else:
                    self.terms.append(term)
                    ops.append(op)
        if not self.is_ket:
            if is_super:
                dissipators = [qutip.lindblad_dissipator(c) for c in c_ops]
                if len(dissipators) > 0:
                    start = 0 if ops[0] is None else ops[0]
                    ops[0] = sum(dissipators, start=start)
            else:
                sign = -1.0 if backward else 1.0
                ops = [
                    None if op is None else sign * qutip.liouvillian(op)
                    for op in ops
                ]
                if len(c_ops) > 0:
                    dissipator = qutip.liouvillian(None, c_ops)
                    if backward:
                        dissipator = dissipator.dag()
                    ops[0] = (
                        dissipator if ops[0] is None else ops[0] + dissipator
                    )
        self.size = math.prod(self.shape)
        self.ops = [None if op is None else _as_sparse_array(op) for op in ops]
        self.isherm = self.is_ket and all(
            _is_hermitian(op) for op in self.ops if op is not None
        )
        for op in self.ops:
            if op is not None and op.shape != (self.size, self.size):
                msg = "The state %s is incompatible with an operator %s" % (
                    self.shape,
                    op.shape,
                )
                raise ValueError(msg)
        self.pulses = pulses

    def adjoint(self):
        """The generator for the backward propagation of co-states."""
        result = copy.copy(self)
        result.ops = [
            None if op is None else op.conj().T.tocsr() for op in self.ops
        ]
        return result

    def to_vec(self, state):
        """Convert a `Qobj` to a one-dimensional array."""
        return state.full(order='F').ravel(order='F').astype(complex)

    def to_state(self, vec):
        """Convert a one-dimensional array to a `Qobj`, with its own data."""
        data = np.array(vec).reshape(self.shape, order='F')
        return qutip.Qobj(data, dims=self.dims, copy=False)

    def derivative_operators(self):
        """For each pulse, a list of tuples `(parameterization, factor, op)`.

        The derivative in the abstract equation of motion
        `∂v/∂t = -1j * H(t) * v` is the sum of `factor * ∂ϵ/∂u * op`, where
        `∂ϵ/∂u` is 1 if the `parameterization` is `None`.
        """
        # The abstract H for a Liouvillian `L` is `1j * L`
        factor = 1.0 if self.is_ket else 1j
        result = [[] for _ in self.pulses]
        for (i_pulse, parameterization), op in zip(self.terms, self.ops[1:]):
            result[i_pulse].append((parameterization, factor, _as_data(op)))
        return result


def _as_sparse_array(op):
    """Convert a `Qobj` to a sparse array."""
    result = scipy.sparse.csr_array(op.to('csr').data.as_scipy(), copy=True)
    result.eliminate_zeros()
    return result


_HERM_TOL = 1e-13


def _is_hermitian(op):
    """Whether a sparse array is Hermitian.

    The tolerance is relative to the largest matrix element. In contrast,
    `Qobj.isherm` has an absolute tolerance, and ignores the decay rates in
    units where these have small values.
    """
    if op.nnz == 0:
        return True
    return abs(op - op.conj().T).max() <= _HERM_TOL * abs(op).max()


def _as_data(op):
    """Convert a sparse array to the QuTiP format for fast multiplication."""
    n = op.shape[0]
    if op.nnz > 0.25 * n**2 and n > 16:
        return qutip.data.Dense(np.asfortranarray(op.toarray()), copy=False)
    data = (op.data.astype(complex), *_int32(op.indices, op.indptr))
    return qutip.data.CSR(data, shape=op.shape, copy=False)


def _int32(*arrays):
    return tuple(a.astype(np.int32) for a in arrays)


def _as_column(vec):
    """Wrap a one-dimensional array for `_multiply`, sharing its memory."""
    return qutip.data.Dense(vec.reshape((-1, 1)), copy=False)


_multiply = qutip.data.matmul
# The call `_multiply(op, a, scale, b)` adds `scale * op @ a` to `b` in-place.
# For small systems, this is several times faster than the equivalent in scipy.


class _LinearCombination:
    """The operator `∑ᵢ cᵢ Aᵢ` with pre-allocated memory for the result.

    All operators share the sparsity pattern of the sum, so that calculating a
    linear combination is a product of `coeffs` with a dense matrix.
    """

    def __init__(self, ops):
        size = ops[0].shape[0]
        # Adding random numbers instead of the entries avoids cancellation
        rng = np.random.default_rng(seed=0)
        pattern = scipy.sparse.csr_array((size, size))
        for op in ops:
            values = 1.0 + rng.random(op.nnz)
            pattern = pattern + scipy.sparse.csr_array(
                (values, op.indices, op.indptr), shape=op.shape
            )
        pattern.sort_indices()
        self._is_dense = pattern.nnz > 0.25 * size**2 and size > 16
        if self._is_dense:
            self._terms = np.array([op.toarray().ravel('F') for op in ops])
            self._values = np.zeros(size**2, dtype=complex)
        else:
            rows = np.repeat(np.arange(size), np.diff(pattern.indptr))
            index = rows.astype(np.int64) * size + pattern.indices
            self._terms = np.zeros((len(ops), pattern.nnz), dtype=complex)
            for i, op in enumerate(ops):
                op = op.tocoo()
                positions = np.searchsorted(
                    index, op.row.astype(np.int64) * size + op.col
                )
                np.add.at(self._terms[i], positions, op.data)
            self._values = np.zeros(pattern.nnz, dtype=complex)
            self._indices = pattern.indices.astype(np.int32)
            self._indptr = pattern.indptr.astype(np.int32)
        self.size = size
        self._wrap()

    def _wrap(self):
        """Set `data`, which shares its memory with `_values`."""
        size = self.size
        if self._is_dense:
            array = self._values.reshape((size, size), order='F')
            self.data = qutip.data.Dense(array, copy=False)
        else:
            arrays = (self._values, self._indices, self._indptr)
            self.data = qutip.data.CSR(arrays, shape=(size, size), copy=False)

    def set_coeffs(self, coeffs):
        """Update `data` for the given `coeffs`, and return it."""
        np.dot(coeffs, self._terms, out=self._values)
        return self.data

    def toarray(self):
        """The current operator as a dense array."""
        return self.data.to_array()

    # The copied or unpickled `data` would not share its memory with `_values`

    def __getstate__(self):
        state = self.__dict__.copy()
        del state['data']
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        self._wrap()


class PWCPropagator(ABC):
    r"""Abstract base class for propagators that step through a time grid.

    The dynamics are piecewise constant (PWC), on the intervals of the time
    grid. A propagator keeps its internal state between the steps, and
    allocates memory only when it is initialized. The interface follows the
    Julia package
    [QuantumPropagators.jl](https://github.com/JuliaQuantumControl/QuantumPropagators.jl).

    Use {func}`init_prop` to instantiate one of the subclasses. To optimize
    with a particular subclass, pass it as the `propagator` to
    {func}`.optimize_pulses`.

    The values in {attr}`parameters` may be modified at any time, and take
    effect in the next {meth}`prop_step`. This is what makes the "sequential"
    update in Krotov's method possible. The values must be real.

    To implement a custom propagation method, define a subclass with a method
    {meth}`step_vec`. This may use {meth}`get_generator`. For example:

    ```python
    >>> import scipy.sparse.linalg
    >>> class KrylovPropagator(PWCPropagator):
    ...     def step_vec(self, vec, n, dt):
    ...         G = self.get_generator(n)
    ...         return scipy.sparse.linalg.expm_multiply(G * dt, vec)

    ```

    A subclass that extends `__init__` must accept the same arguments, followed
    by keyword arguments for any options.
    """

    tlist: np.ndarray
    """The time grid."""

    parameters: list
    """The values of each control on the intervals of the time grid, as a list
    of arrays."""

    backward: bool
    """Whether the propagation runs backward in time."""

    def __init__(self, state, generator, tlist, *, backward=False):
        self.tlist = np.asarray(tlist, dtype=float)
        self.parameters = generator.pulses
        self.backward = bool(backward)
        self._generator = generator
        self._dt = np.diff(self.tlist)
        if not np.all(self._dt > 0.0):
            raise ValueError("The values in tlist must be strictly increasing")
        self._factor = generator.factor
        if backward:
            self._factor = np.conjugate(self._factor)
        # The index of the pulse for each operator is -1 for the drift
        terms = [(-1, None), *generator.terms]
        present = [i for i, op in enumerate(generator.ops) if op is not None]
        if len(present) == 0:
            raise ValueError("The Hamiltonian must not be empty")
        self._terms = [terms[i] for i in present]
        self._ops = [generator.ops[i] for i in present]
        self._coeffs = np.ones(len(present), dtype=complex)
        self.reinit_prop(state)

    @abstractmethod
    def step_vec(self, vec, n, dt):
        r"""Apply the time evolution operator for a single interval.

        Arguments:

        - `vec` (`numpy.ndarray`): The current state as a one-dimensional
          array (the stacked columns of a density matrix)
        - `n` (`int`): The index of the interval of the time grid
        - `dt` (`float`): The duration of the interval (always positive)

        Returns the propagated state $\exp[G_n \dd t] \vec{v}$ for the state
        $\vec{v}$ and the result $G_n$ of {meth}`get_generator`. The `vec` may
        be modified.
        """

    def get_generator(self, n):
        r"""The operator $G_n$ in the equation of motion for the interval `n`.

        The equation of motion is $\partial \vec{v} / \partial t = G_n \vec{v}$
        for the vector $\vec{v}$ that represents the state. That is,
        $G_n = -i \Op{H}$ (or $+i \Op{H}$ for a backward propagation) for a
        Hamiltonian, and $G_n = \Liouville$ for a Liouvillian.

        Returns a {class}`scipy.sparse.csr_array`.
        """
        terms = [c * op for (c, op) in zip(self._update_coeffs(n), self._ops)]
        return self._factor * sum(terms[1:], start=terms[0])

    @property
    def state(self):
        """The current state ({class}`qutip.Qobj`)."""
        return self._generator.to_state(self._vec)

    @property
    def t(self):
        """The current time, a point in {attr}`tlist`."""
        return float(self.tlist[self._index])

    def reinit_prop(self, state=None):
        """Return to the beginning of the propagation.

        If a `state` is given, it becomes the initial state. Otherwise, the
        previous initial state is used again.
        """
        if state is not None:
            self._initial_vec = self._to_vec(state)
        self._reinit()

    def set_state(self, state):
        """Replace the current state, without changing the time."""
        self._vec = self._to_vec(state)

    def prop_step(self):
        """Advance the propagation by a single time step.

        Returns the new {attr}`state`, or `None` if the propagation was already
        at the end of the time grid.
        """
        if self._advance():
            return self.state
        return None

    def _to_vec(self, state):
        if state.shape != self._generator.shape:
            msg = "The shape of the state must be %s, not %s" % (
                self._generator.shape,
                state.shape,
            )
            raise ValueError(msg)
        return self._generator.to_vec(state)

    def _reinit(self):
        self._vec = self._initial_vec.copy()
        self._index = len(self.tlist) - 1 if self.backward else 0

    def _advance(self):
        """Like `prop_step`, but return only whether there was a step."""
        if self.backward:
            n = self._index - 1  # the interval to propagate over
            if n < 0:
                return False
            self._vec = self.step_vec(self._vec, n, self._dt[n])
            self._index = n
        else:
            n = self._index
            if n >= len(self._dt):
                return False
            self._vec = self.step_vec(self._vec, n, self._dt[n])
            self._index = n + 1
        return True

    def _update_coeffs(self, n):
        """Set `_coeffs` to the coefficient of each operator in `_ops` for the
        interval `n`."""
        for i, (pulse_index, parameterization) in enumerate(self._terms):
            if pulse_index >= 0:
                value = self.parameters[pulse_index][n]
                if parameterization is not None:
                    value = parameterization.epsilon_of_u(value)
                self._coeffs[i] = value
        return self._coeffs

    def _propagate(self, storage=None):
        """Propagate from the beginning to the end of the time grid.

        If given, `storage` must be a container with an item for each point of
        the time grid. If it is a two-dimensional array, it is filled with the
        vectors for the propagated states, and otherwise with the states.
        """
        use_vecs = isinstance(storage, np.ndarray) and storage.ndim == 2
        self._reinit()
        while True:
            if storage is not None:
                storage[self._index] = self._vec if use_vecs else self.state
            if not self._advance():
                break


class ChebyPropagator(PWCPropagator):
    r"""Propagation by expansion into Chebychev polynomials.

    This is very efficient, but requires a Hermitian Hamiltonian. The number of
    matrix-vector products in each time step is determined by the spectral
    range of the Hamiltonian, which is estimated automatically as an upper
    bound from the eigenvalues of the individual operators. If the norm of the
    state is not preserved, {meth}`step_vec` raises a {exc}`RuntimeError`.

    The option `limit` is the magnitude of the coefficients at which to
    truncate the expansion, and thus determines the precision. It must be
    between 0 and 1.
    """

    def __init__(
        self, state, generator, tlist, *, backward=False, limit=1e-12
    ):
        if not generator.isherm:
            msg = "ChebyPropagator requires a ket and a Hermitian Hamiltonian"
            if generator.is_ket:
                msg += (
                    ". The given operators are not Hermitian within a "
                    "relative tolerance of %.0e. If this is only due to "
                    "rounding errors, use (H + H.dag()) / 2" % _HERM_TOL
                )
            raise ValueError(msg)
        super().__init__(state, generator, tlist, backward=backward)
        self.limit = _check_limit(limit)
        ranges = [_spectral_range(op) for op in self._ops]
        self._center = np.array([0.5 * (a + b) for (a, b) in ranges])
        self._radius = np.array([0.5 * (b - a) for (a, b) in ranges])
        identity = scipy.sparse.eye_array(generator.size, format='csr')
        # Shifting the operators centers the spectrum at zero
        self._H = _LinearCombination(
            [op - c * identity for (op, c) in zip(self._ops, self._center)]
        )
        self._series = {}  # cached expansion coefficients
        self._tmp = np.zeros(generator.size, dtype=complex)

    def _get_series(self, radius, dt):
        """The expansion coefficients, and the actual radius they apply to.

        There are only few distinct values of the radius, so that the
        coefficients do not have to be calculated in every time step.
        """
        if radius == 0.0:
            return 1.0, [1.0]
        # round up to the next power of 1.05
        exponent = math.ceil(math.log(radius * dt) / _LOG_STEP)
        alpha = math.exp(exponent * _LOG_STEP)
        key = (exponent, self.limit)
        if key not in self._series:
            order = np.arange(int(1.5 * alpha) + 50)
            coeffs = scipy.special.jv(order, alpha)
            coeffs[1:] *= 2
            relevant = np.nonzero(np.abs(coeffs) > self.limit)[0]
            # For a very long time step, all coefficients may be small
            n = relevant[-1] + 1 if len(relevant) > 0 else len(coeffs)
            self._series[key] = coeffs[:n].tolist()
        return alpha / dt, self._series[key]

    def step_vec(self, vec, n, dt):
        coeffs = self._update_coeffs(n)
        if coeffs.imag.any():
            raise ValueError("ChebyPropagator requires real parameters")
        norm = _norm(vec)
        H = self._H.set_coeffs(coeffs)
        radius, series = self._get_series(
            float(np.abs(coeffs) @ self._radius), dt
        )
        # Recursion for ϕₖ₊₁ = 2 X ϕₖ + ϕₖ₋₁ with X = ∓i H / radius. Only two
        # of these vectors are needed at any time.
        a = vec
        col_a = _as_column(a)
        result = series[0] * a
        if len(series) > 1:
            c = self._factor / radius
            tmp = self._tmp
            b = np.zeros_like(a)
            col_b = _as_column(b)
            _multiply(H, col_a, c, col_b)
            result += np.multiply(b, series[1], out=tmp)
            c = 2 * c
            for coeff in series[2:]:
                _multiply(H, col_b, c, col_a)
                a, b, col_a, col_b = b, a, col_b, col_a
                result += np.multiply(b, coeff, out=tmp)
        phase = self._factor * float(coeffs.real @ self._center) * dt
        result *= cmath.exp(phase)
        # The expansion diverges outside of the assumed spectral range. This
        # must not go unnoticed, if the range was underestimated. The last term
        # is for the rounding errors in an expansion with very many terms.
        tolerance = 10 * self.limit + 1e-10 + 1e-16 * radius * dt
        if not abs(_norm(result) - norm) <= tolerance * norm:
            msg = (
                "The Chebychev expansion did not preserve the norm of the "
                "state in time step %d. Use the 'taylor' method instead." % n
            )
            raise RuntimeError(msg)
        return result


_LOG_STEP = math.log(1.05)


def _norm(vec):
    return math.sqrt(np.vdot(vec, vec).real)


def _check_limit(limit):
    if not 0.0 < limit < 1.0:
        raise ValueError("The limit must be between 0 and 1, not %r" % limit)
    return limit


def _spectral_range(op):
    """Lower and upper bound for the eigenvalues of a Hermitian operator."""
    if op.shape[0] <= 200:
        eigenvalues = np.linalg.eigvalsh(op.toarray())
        return eigenvalues[0], eigenvalues[-1]
    # Gershgorin's theorem is a strict bound, but may be too generous
    diag = op.diagonal().real
    offdiag = abs(op).sum(axis=1) - abs(op.diagonal())
    lower, upper = np.min(diag - offdiag), np.max(diag + offdiag)
    width = upper - lower
    if width <= 0.0:
        return lower, upper
    # ARPACK may miss an eigenvalue that is exactly zero, e.g., for the ground
    # state of a Hamiltonian that preserves the number of excitations. Thus,
    # map the eigenvalues from the above bounds to the range from 1 to 2.
    identity = scipy.sparse.eye_array(op.shape[0], format='csr')
    scaled = (op - lower * identity) / width + identity
    v0 = np.random.default_rng(seed=0).normal(size=op.shape[0])
    try:
        a, b = (
            lower
            + width
            * (
                scipy.sparse.linalg.eigsh(
                    scaled,
                    k=1,
                    which=which,
                    v0=v0.astype(scaled.dtype),
                    tol=1e-6,
                    return_eigenvectors=False,
                )[0]
                - 1.0
            )
            for which in ('SA', 'LA')
        )
        margin = 0.01 * (b - a) + 1e-5 * width
        return max(lower, a - margin), min(upper, b + margin)
    except scipy.sparse.linalg.ArpackError:
        return lower, upper


class TaylorPropagator(PWCPropagator):
    r"""Propagation by a Taylor expansion of the time evolution operator.

    This works for any Hamiltonian or Liouvillian. If necessary, a time step
    is divided into smaller steps. The order of the expansion is chosen
    automatically, based on the norm of the operators.

    The option `limit` is the magnitude at which to truncate the expansion, and
    thus determines the precision. It must be between 0 and 1.
    """

    def __init__(
        self, state, generator, tlist, *, backward=False, limit=1e-12
    ):
        super().__init__(state, generator, tlist, backward=backward)
        self.limit = _check_limit(limit)
        size = generator.size
        identity = scipy.sparse.eye_array(size, format='csr')
        # Subtracting the average eigenvalue minimizes the norm
        self._center = np.array([op.trace() / size for op in self._ops])
        ops = [op - c * identity for (op, c) in zip(self._ops, self._center)]
        self._norms = np.array([_norm_bound(op) for op in ops])
        self._H = _LinearCombination(ops)
        self._tmp = np.zeros(size, dtype=complex)

    def _get_order(self, norm):
        """The number of sub-steps, and the order of the expansion."""
        substeps = max(1, math.ceil(norm / 3.0))
        norm /= substeps
        order, term = 1, norm
        while term > self.limit:
            order += 1
            term *= norm / order
        return substeps, order

    def step_vec(self, vec, n, dt):
        coeffs = self._update_coeffs(n)
        H = self._H.set_coeffs(coeffs)
        substeps, order = self._get_order(
            float(np.abs(coeffs) @ self._norms) * dt
        )
        c = self._factor * dt / substeps
        # Applying this only once, after the last sub-step, could overflow
        phase = cmath.exp(c * complex(coeffs @ self._center))
        term, out = vec, self._tmp
        col_term, col_out = _as_column(term), _as_column(out)
        for _ in range(substeps):
            result = term.copy()
            for k in range(1, order + 1):
                out.fill(0.0)
                _multiply(H, col_term, c / k, col_out)
                term, out, col_term, col_out = out, term, col_out, col_term
                result += term
            result *= phase
            np.copyto(term, result)
        return result


def _norm_bound(op):
    """Upper bound for the 2-norm of a sparse array."""
    if op.nnz == 0:
        return 0.0
    magnitude = abs(op)
    return math.sqrt(magnitude.sum(axis=0).max() * magnitude.sum(axis=1).max())


class ExpPropagator(PWCPropagator):
    """Propagation by exact exponentiation of the Hamiltonian or Liouvillian.

    The numerical effort scales with the third power of the size of the vector
    that represents the state. Thus, this is suitable only for very small
    systems, or to verify the precision of the other propagators.
    """

    def __init__(self, state, generator, tlist, *, backward=False):
        super().__init__(state, generator, tlist, backward=backward)
        self._H = _LinearCombination(self._ops)

    def step_vec(self, vec, n, dt):
        coeffs = self._update_coeffs(n)
        self._H.set_coeffs(coeffs)
        H = self._H.toarray()
        if self._generator.isherm and not coeffs.imag.any():
            values, vectors = np.linalg.eigh(H)
            phases = np.exp(self._factor * dt * values)
            return vectors @ (phases * (vectors.conj().T @ vec))
        return scipy.linalg.expm(self._factor * dt * H) @ vec


class QutipPropagator(PWCPropagator):
    """Propagation with the ODE solvers of QuTiP.

    This uses {class}`qutip.SESolver` for a Hamiltonian, respectively
    {class}`qutip.MESolver` for a Liouvillian. The option `integrator` is the
    name of the integrator, e.g. `'vern7'`, which QuTiP calls the `method` of
    the solver. Any other keyword arguments are passed as `options` to the
    solver. In particular, `atol` and `rtol` determine the precision.

    The integrator has to be restarted in every time step, as the values of the
    controls change discontinuously. This makes it slower than the other
    propagators in most cases.
    """

    def __init__(
        self,
        state,
        generator,
        tlist,
        *,
        backward=False,
        integrator='adams',
        **options,
    ):
        if 'method' in options:
            raise TypeError(_NO_METHOD_MSG % 'QutipPropagator')
        super().__init__(state, generator, tlist, backward=backward)
        self.options = {
            **options,
            'method': integrator,
            'progress_bar': '',
            'normalize_output': False,
        }
        self._init_solver()

    def _init_solver(self):
        generator = self._generator
        if generator.is_ket:
            solver_class = qutip.SESolver
            dims = [generator.dims[0], generator.dims[0]]
            # The solver always integrates forward in its own time variable
            sign = -1.0 if self.backward else 1.0
        else:
            solver_class = qutip.MESolver
            # An operator-ket has the dimensions of the operator in `dims[0]`
            dims = generator.dims
            if generator.shape[1] == 1 and isinstance(dims[0][0], list):
                dims = dims[0]
            dims = [dims, dims]
            sign = 1.0
        H = [
            [
                qutip.Qobj(_as_data(sign * op), dims=dims),
                _CurrentValue(self._coeffs, i),
            ]
            for (i, op) in enumerate(self._ops)
        ]
        self._solver = solver_class(qutip.QobjEvo(H), options=self.options)

    def step_vec(self, vec, n, dt):
        self._update_coeffs(n)  # accessed by `_solver`
        self._solver.start(self._generator.to_state(vec), 0.0)
        return self._generator.to_vec(self._solver.step(dt))

    def __getstate__(self):
        state = self.__dict__.copy()
        del state['_solver']
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        self._init_solver()


class _CurrentValue:
    """Function of time that returns the current value of `array[i]`."""

    def __init__(self, array, i):
        self.array = array
        self.i = i

    def __call__(self, t):
        return self.array[self.i]


PROPAGATION_METHODS = {
    'cheby': ChebyPropagator,
    'taylor': TaylorPropagator,
    'expm': ExpPropagator,
    'qutip': QutipPropagator,
}
"""The propagation methods that can be referred to by name."""


@cache
def _threadpool_controller():
    """The thread pools of the current process."""
    # Finding the thread pools requires a scan of all loaded libraries. This is
    # too slow to do in every time step. Also, on Linux, threadpoolctl < 3.7
    # does the scan in a ctypes callback, where Python prints and then ignores
    # any KeyboardInterrupt.
    return threadpoolctl.ThreadpoolController()


def expm(H, state, dt, c_ops=None, backwards=False, initialize=False):
    """Propagate using matrix exponentiation.

    This supports `H` being a Hamiltonian (for a Hilbert space `state`) or a
    Liouvillian (for `state` being a density matrix) in nested-list format.
    Collapse operators `c_ops` are not supported. The propagator is not
    stateful, thus `initialize` is ignored. The matrix exponentiation is
    evaluated in single-threaded mode, to prevent accidental nested
    parallelization.
    """
    if c_ops is None:
        c_ops = []
    if len(c_ops) > 0:
        raise NotImplementedError("Liouville exponentiation not implemented")
    assert isinstance(H, list) and len(H) > 0
    eqm_factor = -1j  # factor in front of H on rhs of the equation of motion
    if isinstance(H[0], list):
        if H[0][1].type == 'super':
            eqm_factor = 1
        if backwards:
            eqm_factor = eqm_factor.conjugate()
        A = (eqm_factor * H[0][1]) * H[0][0]
    else:
        if H[0].type == 'super':
            eqm_factor = 1
        if backwards:
            eqm_factor = eqm_factor.conjugate()
        A = eqm_factor * H[0]
    for part in H[1:]:
        if isinstance(part, list):
            A += (eqm_factor * part[1]) * part[0]
        else:
            A += eqm_factor * part
    ok_types = (state.type == 'oper' and A.type == 'super') or (
        state.type in ['ket', 'bra'] and A.type == 'oper'
    )
    if ok_types:
        with _threadpool_controller().limit(limits=1):
            return ((A * dt).expm())(state)
    else:
        raise NotImplementedError(
            "Cannot handle argument types A:%s, state:%s"
            % (A.type, state.type)
        )


class Propagator(ABC):
    """Abstract base class for stateful propagators."""

    @abstractmethod
    def __call__(
        self, H, state, dt, c_ops=None, backwards=False, initialize=False
    ):
        """Evaluate a single propagation step.

        Arguments:

        - `H` (`list`): A Hamiltonian or Liouvillian in QuTiP's nested-list
          format, with a scalar value in the place of a time-dependency. For
          example, `[H0, [H1, u]]` for a drift Hamiltonian `H0`, a control
          Hamiltonian `H1`, and a scalar value `u` that is a time-dependent
          control evaluated for a particular point in time.
        - `state` ({class}`qutip.Qobj`): The state to propagate
        - `dt` (`float`): The time step over which to propagate
        - `c_ops` (`list` or `None`): A list of Lindblad operators. Using
          explicit Lindblad operators should be avoided: it is usually more
          efficient to convert them into a Lindbladian, passed as `H`.
        - `backwards` (`bool`): Whether the propagation is forward in time or
          backward in time
        - `initialize` (`bool`): Whether the propagator should (re-)initialize
          for a new propagation. When the propagator is used to advance on a
          time grid, `initialize` should be passed as `True` for the initial
          time step (0 to `dt` in a forward propagation, or `T` to `T-dt` for a
          backward propagation), and `False` otherwise.

        Returns the propagated state ({class}`qutip.Qobj`).

        :::{note}
        A propagator may assume the propagation to be "sequential" when
        `initialize` is `False`. That is, the state to propagate is the result
        of the previous call to the propagator.
        :::
        """
        pass


class DensityMatrixODEPropagator(Propagator):
    """Propagator for density matrix evolution under a Lindbladian.

    All arguments except `reentrant` are options of the "zvode" integrator of
    {class}`scipy.integrate.ode`. Passing `True` for `reentrant` re-initializes
    the propagator in every time step.

    :::{warning}
    By default, the propagator is not "re-entrant". That is, you cannot use
    more than one instance of {class}`.DensityMatrixODEPropagator` in the same
    process at the same time. This limitation is due to
    {class}`scipy.integrate.ode` with the "zvode" integrator not being
    re-entrant. Passing `reentrant=True` side-steps this problem by
    re-initializing {class}`scipy.integrate.ode` in every time step. This makes
    it possible to use {class}`.DensityMatrixODEPropagator` in the optimization
    of multiple objectives, but creates a significant overhead.
    :::
    """

    def __init__(
        self,
        method='adams',
        order=12,
        atol=1e-8,
        rtol=1e-6,
        nsteps=1000,
        first_step=0,
        min_step=0,
        max_step=0,
        reentrant=False,
    ):
        self.method = method
        self.order = order
        self.atol = atol
        self.rtol = rtol
        self.nsteps = nsteps
        self.first_step = first_step
        self.min_step = min_step
        self.max_step = max_step
        self._L_list = None  # cached Liouvillian data
        self._control_indices = None  # which indices in `L` have a control val
        self._r = None  # the integrator
        self._t = 0.0  # time up to which we've integrated
        self._y = None  # current vectorized state
        self.reentrant = reentrant

    def __call__(
        self, H, state, dt, c_ops=None, backwards=False, initialize=False
    ):
        """Evaluate a single propagation step.

        Arguments:

        - `H` (`list`): A Liouvillian superoperator in QuTiP's nested-list
          format, with a scalar value in the place of a time-dependency. For
          example, `[L0, [L1, u]]` for a drift Liouvillian `L0`, a control
          Liouvillian `L1`, and a scalar value `u` that is a time-dependent
          control evaluated for a particular point in time. If `initialize` is
          `False`, only the control values are taken into account; any
          operators are assumed to be identical to the internally cached values
          of `H` during initialization.
        - `state` ({class}`qutip.Qobj`): The density matrix to propagate. The
          passed value is ignored unless `initialize` is given as `True`.
          Otherwise, it is assumed that `state` matches the (internally stored)
          state that was the result from the previous propagation step.
        - `dt` (`float`): The time step over which to propagate
        - `c_ops` (`list` or `None`): An empty list, or `None`. Since this
          propagator assumes a full Liouvillian, it cannot be combined with
          Lindblad operators.
        - `backwards` (`bool`): Whether the propagation is forward in time or
          backward in time. Since the equation of motion for a Liouvillian and
          conjugate Liouvillian is the same, this parameter has no effect.
          Instead, for the backward propagation, the conjugate Liouvillian must
          be passed for `H`.
        - `initialize` (`bool`): Whether to (re-)initialize for a new
          propagation. This caches `H` (except for the control values) and
          `state` internally.

        Returns the propagated density matrix ({class}`qutip.Qobj`).
        """
        # H is really an L, but it's a very bad idea for a subclass not to
        # follow the interface of the parent (including argument names).
        # Internally, however, we'll use L instead of H
        if initialize or self.reentrant:
            self._initialize(H, state, dt, c_ops, backwards)
        else:
            if self.reentrant:
                self._initialize_integrator(self._y)
            # only update the control values
            for i in self._control_indices:
                self._L_list[i][1] = H[i][1]
        self._t += dt
        self._r.integrate(self._t)
        self._y = self._r.y
        return qutip.Qobj(
            unstack_columns(self._y),
            dims=state.dims,
            isherm=True,
        )

    @staticmethod
    def _rhs(t, rho, L_list):
        # _rhs being a staticmethod enables the propagator to be pickled (for
        # parallelization)
        L = L_list[0][0]
        L_coeff = L_list[0][1]
        rho = qutip.data.Dense(rho, copy=False)
        out = qutip.data.matmul(L, rho, scale=L_coeff)
        for n in range(1, len(L_list)):
            L = L_list[n][0]
            L_coeff = L_list[n][1]
            out += qutip.data.matmul(L, rho, scale=L_coeff)
        return out.as_ndarray().ravel()  # zvode requires a 1D array

    def _initialize(self, L, rho, dt, c_ops, backwards):
        self._initialize_data(L, rho, dt, c_ops, backwards)
        self._initialize_integrator(self._y)

    def _initialize_data(self, L, rho, dt, c_ops, backwards):
        L_list = []
        control_indices = []
        if not (c_ops is None or len(c_ops) == 0):
            # in principle, we could convert c_ops to a Lindbladian, here
            raise NotImplementedError("c_ops not implemented")
        for i, spec in enumerate(L):
            if isinstance(spec, qutip.Qobj):
                l_op = spec
                l_coeff = 1
            elif isinstance(spec, list) and isinstance(spec[0], qutip.Qobj):
                l_op = spec[0]
                l_coeff = spec[1]
                control_indices.append(i)
            else:
                raise ValueError(
                    "Incorrect specification of time-dependent Liouvillian"
                )
            if l_op.type == 'super':
                L_list.append([l_op.data, l_coeff, False])
            else:
                raise ValueError(
                    "Incorrect specification of time-dependent Liouvillian"
                )
        self._L_list = L_list
        self._control_indices = control_indices

        if rho.type == 'oper':
            self._y = stack_columns(rho.full()).ravel('F')  # initial state
        else:
            raise ValueError("rho must be a density matrix")

    def _initialize_integrator(self, initial_vector):
        r = scipy.integrate.ode(self._rhs)
        r.set_integrator(
            'zvode',
            method=self.method,
            order=self.order,
            atol=self.atol,
            rtol=self.rtol,
            nsteps=self.nsteps,
            first_step=self.first_step,
            min_step=self.min_step,
            max_step=self.max_step,
        )
        r.set_initial_value(initial_vector)
        r.set_f_params(self._L_list)
        self._r = r
        self._t = 0.0
