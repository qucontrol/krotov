"""Routines for formulating objectives.

Objectives, represented as an {class}`.Objective` instance, describe the
*physical* objective of an optimization, e.g., a state-to-state transformation,
or a quantum gate. This is distinct from the *mathematical* formulation of an
optimization functional ({mod}`krotov.functionals`). For the same physical
objective, there are usually several different functionals whose minimization
achieves that objective.
"""

import copy
import inspect
import itertools
from collections import defaultdict
from functools import partial

import numpy as np
import qutip
from qutip.solver import Result as QutipSolverResult
from scipy.interpolate import BSpline, PPoly

from .conversions import (
    _bind_args,
    _nested_list_shallow_copy,
    _pulses_for_propagation,
    _takes_args_dict,
    discretize,
    extract_controls,
    extract_controls_mapping,
    plug_in_pulse_values,
)
from .info_hooks import _propagator_name
from .parameterizations import (
    ParameterizedAmplitude,
    _get_control,
    _is_same_parameterization,
    _replace_control,
)
from .propagators import _parse_method, init_prop

__all__ = [
    'Objective',
    'gate_objectives',
    'ensemble_objectives',
    'liouvillian',
]
__private__ = []


def _adjoint(op, ignore_errors=False):
    """Calculate the adjoint of an object.

    Specifically, `op` may be an operator in QuTiP nested-list format. Controls
    are not modified.

    If the adjoint of `op` cannot be calculated, raise a {exc}`ValueError` or
    return `op` unchanged if `ignore_errors` is `True`.
    """
    if isinstance(op, list):
        adjoint_op = []
        for item in op:
            if isinstance(item, list):
                if len(item) != 2:
                    if ignore_errors:
                        return op
                    else:
                        raise ValueError(
                            "%s is not in the expected format of the "
                            "two-element list '[operator, control]'" % item
                        )
                adjoint_op.append([_adjoint(item[0]), item[1]])
            else:
                adjoint_op.append(_adjoint(item))
        return adjoint_op
    elif op is None:
        return None
    elif isinstance(op, str):
        return op  # e.g. "PE" target
    else:
        try:
            return op.dag()  # qutip
        except AttributeError:
            try:
                return op.conj().T  # numpy
            except AttributeError:
                try:
                    return op.conjugate().transpose()  # numpy-like
                except AttributeError:
                    if ignore_errors:
                        return op
                    else:
                        raise ValueError("Cannot calculate adjoint of %s" % op)


class Objective:
    """A single objective for optimization with Krotov's method.

    Arguments:

    - `initial_state` ({class}`qutip.Qobj`): value for {attr}`initial_state`
    - `H` ({class}`qutip.Qobj` or `list`): value for {attr}`H`
    - `target` ({class}`qutip.Qobj` or `None`): value for {attr}`target`
    - `c_ops` (`list` or `None`): value for {attr}`c_ops`

    Raises:

    - {exc}`ValueError`: If any arguments have an invalid type or structure.
      This can be suppressed by setting the {attr}`type_checking` class
      attribute to `False`.

    For example:

    ```python
    >>> H0 = - 0.5 * qutip.operators.sigmaz()
    >>> H1 = qutip.operators.sigmax()
    >>> eps = lambda t, args: ampl0
    >>> H = [H0, [H1, eps]]
    >>> krotov.Objective(
    ...     initial_state=qutip.ket('0'), target=qutip.ket('1'), H=H
    ... )
    Objective[|Ψ₀(2)⟩ to |Ψ₁(2)⟩ via [H₀[2,2], [H₁[2,2], u₁(t)]]]

    ```

    :::{note}
    Giving collapse operators via {attr}`c_ops` only makes sense if the
    `propagator` passed to {func}`.optimize_pulses` takes them into account
    explicitly. It is strongly recommended to set {attr}`H` as a Liouvillian
    instead, see {func}`.liouvillian`.
    :::
    """

    initial_state: 'qutip.Qobj'
    """The initial state, as a Hilbert space state, or a density matrix."""

    H: 'qutip.Qobj | list'
    """The (time-dependent) Hamiltonian or Liouvillian in nested-list format,
    cf. {func}`qutip.mesolve`. This includes the control fields."""

    target: object
    """An object describing the "target" of the optimization, for the dynamics
    starting from {attr}`initial_state`.

    Usually, this will be the target state (the state into which
    {attr}`initial_state` should evolve). More generally, it can be an
    arbitrary object meeting the conventions of a specific `chi_constructor`
    function that will be passed to {func}`.optimize_pulses`."""

    c_ops: list
    """List of collapse operators, cf. {func}`qutip.mesolve`, in lieu
    of {attr}`H` being a Liouvillian."""

    _counter = defaultdict(int)
    _counter['u{count}(t)'] = 1  # it's nicer to start counting controls from 1
    _count_cache = {}
    _default_attribs = ['initial_state', 'H', 'target', 'c_ops']

    str_use_unicode = True
    """Whether the string representation of an {class}`.Objective` may use
    unicode symbols, cf. {meth}`summarize` (class attribute)."""

    type_checking = True
    """Whether to check the types of the arguments (class attribute).

    By default, instantiating {class}`.Objective` with invalid types raises a
    {exc}`ValueError`. Setting this to `False` disables type checks in the
    initializer, allowing certain advanced use cases such as using plain numpy
    objects instead of QuTiP objects."""

    def __init__(self, *, initial_state, H, target, c_ops=None):
        if c_ops is None:
            c_ops = []
        if self.type_checking:
            if not isinstance(H, (qutip.Qobj, list)):
                raise ValueError(
                    "Invalid H, must be a Qobj, or a nested list, not %s"
                    % H.__class__.__name__
                )
        self.H = H
        if self.type_checking:
            if not isinstance(initial_state, qutip.Qobj):
                raise ValueError(
                    "Invalid initial_state: must be Qobj, not %s"
                    % initial_state.__class__.__name__
                )
        self.initial_state = initial_state
        self.target = target
        if self.type_checking:
            if not isinstance(c_ops, list):
                raise ValueError(
                    "Invalid c_ops: must be a list, not %s"
                    % c_ops.__class__.__name__
                )
        self.c_ops = c_ops

    def __copy__(self):
        # When we use copy.copy(objective), we want a
        # semi-deep copy where nested lists in the Hamiltonian and the c_ops
        # are re-created (copy by value), but non-list elements are copied by
        # reference.
        new_objective = Objective(
            H=_nested_list_shallow_copy(self.H),
            initial_state=self.initial_state,
            target=self.target,
            c_ops=[_nested_list_shallow_copy(c) for c in self.c_ops],
        )
        # restore custom attributes (like 'weight')
        self._copy_custom_attributes(new_objective)
        return new_objective

    def __deepcopy__(self, memo):
        new_objective = Objective(
            H=copy.deepcopy(self.H, memo),
            initial_state=copy.deepcopy(self.initial_state, memo),
            target=copy.deepcopy(self.target, memo),
            c_ops=[copy.deepcopy(c, memo) for c in self.c_ops],
        )
        # copy custom attributes (like 'weight')
        for attr in self.__dict__:
            if attr not in self._default_attribs:
                setattr(
                    new_objective,
                    attr,
                    copy.deepcopy(getattr(self, attr), memo),
                )
        return new_objective

    def __eq__(self, other):
        if other.__class__ is self.__class__:
            if self.__dict__.keys() != other.__dict__.keys():
                return False
            for attr in self.__dict__:
                a = getattr(self, attr)
                b = getattr(other, attr)
                if not _recursive_eq(a, b):
                    return False
            return True
        else:
            return NotImplemented

    def __ne__(self, other):  # pragma: nocover
        result = self.__eq__(other)
        if result is NotImplemented:
            return NotImplemented
        else:
            return not result

    def adjoint(self):
        """The {class}`.Objective` containing the adjoint of all components.

        This does not affect the controls in {attr}`H`: these are assumed to be
        real-valued. Also, {attr}`target` will be left unchanged if its adjoint
        cannot be calculated (if it is not a target state).
        """
        adjoint_objective = Objective(
            H=_adjoint(self.H),
            initial_state=_adjoint(self.initial_state),
            target=_adjoint(self.target, ignore_errors=True),
            c_ops=[_adjoint(op) for op in self.c_ops],
        )
        self._copy_custom_attributes(adjoint_objective)
        return adjoint_objective

    def _copy_custom_attributes(self, other):
        """Copy custom attributes (like 'weight') to another objective."""
        for attr in self.__dict__:
            if attr not in self._default_attribs:
                setattr(other, attr, getattr(self, attr))

    def mesolve(
        self,
        tlist,
        *,
        rho0=None,
        H=None,
        c_ops=None,
        e_ops=None,
        args=None,
        **kwargs,
    ):
        """Run {func}`qutip.mesolve` on the system of the objective.

        Solve the dynamics for the {attr}`H` and {attr}`c_ops` of the
        objective, starting from the objective's {attr}`initial_state`, by
        delegating to {func}`qutip.mesolve`. Both the initial state and
        the dynamical generator for the propagation can be overridden by
        passing `rho0` and `H`/`c_ops`.

        Arguments:

        - `tlist` (`numpy.ndarray`): array of time grid points on which the
          states are defined
        - `rho0` ({class}`qutip.Qobj` or `None`): The initial state for the
          propagation. If `None`, the {attr}`initial_state` attribute is used.
        - `H` ({class}`qutip.Qobj` or `None`): The dynamical generator
          (Hamiltonian or Liouvillian) for the propagation. If `None`, the
          {attr}`H` attribute is used.
        - `c_ops` (`list` or `None`): List of collapse (Lindblad) operators. If
          `None`, the {attr}`c_ops` attribute is used.
        - `e_ops` (`list` or `None`): A list of operators whose expectation
          values to calculate, for every point in `tlist`. See
          {func}`qutip.mesolve`.
        - `args` (`dict` or `None`): dictionary of parameters for
          time-dependent Hamiltonians and collapse operators
        - `**kwargs`: All further arguments will be passed to
          {func}`qutip.mesolve`.

        Returns the result of the propagation ({class}`qutip.solver.Result`),
        see {func}`qutip.mesolve` for details.
        """
        if rho0 is None:
            rho0 = self.initial_state
        if e_ops is None:
            e_ops = []
        if H is None:
            H = self.H
        if c_ops is None:
            c_ops = self.c_ops
        if args is None:
            args = {}
        H = _plug_in_qutip_coefficients(H, tlist, args)
        c_ops = [
            _plug_in_qutip_coefficients(c_op, tlist, args) for c_op in c_ops
        ]

        return qutip.mesolve(
            H=H,
            rho0=rho0,
            tlist=tlist,
            c_ops=c_ops,
            e_ops=e_ops,
            args=args,
            **kwargs,
        )

    def propagate(
        self,
        tlist,
        *,
        propagator,
        rho0=None,
        H=None,
        c_ops=None,
        e_ops=None,
        args=None,
        expect=qutip.expect,
    ):
        """Propagate the system of the objective over the entire time grid.

        Solve the dynamics for the `H` and `c_ops` of the objective. If `rho0`
        is not given, the {attr}`initial_state` will be propagated. This is
        similar to the {meth}`mesolve` method, but instead of using
        {func}`qutip.mesolve`, the `propagator` function is used to go
        between points on the time grid. This function is the same as what is
        passed to {func}`.optimize_pulses`. The crucial difference between this
        and {meth}`mesolve` is in the time discretization convention. While
        {meth}`mesolve` uses piecewise-constant controls centered around the
        values in `tlist` (the control field switches in the middle between two
        points in `tlist`), {meth}`propagate` uses piecewise-constant controls
        on the intervals of `tlist` (the control field switches on the points
        in `tlist`).

        Comparing the result of {meth}`mesolve` and {meth}`propagate` allows
        estimating the "time discretization error". If the error is
        significant, a shorter time step should be used.

        Arguments:

        - `propagator` (`callable` or `str` or `type`): The propagation method,
          or a function that propagates a state by a single time step, see
          {mod}`krotov.propagators`
        - `expect` (`callable`): The function used to calculate expectation
          values. It receives two parameters, an operator from `e_ops` and a
          state, and must return the expectation value of the operator.

        All other arguments are the same as in {meth}`mesolve`.

        Returns the result of the propagation ({class}`qutip.solver.Result`),
        using the same structure as {meth}`mesolve`.
        """
        if H is None:
            H = self.H
        if c_ops is None:
            c_ops = self.c_ops
        if e_ops is None:
            e_ops = []
        if args is None:
            args = {}
        result_options = {
            "store_final_state": False,
            "store_states": None,
            "normalize_output": False,
        }
        # QuTiP evaluates a callable as `e_op(t, state)`
        if not isinstance(e_ops, dict):
            e_ops = dict(enumerate(e_ops))
        e_ops = {
            key: partial(_evaluate_expect, expect, oper)
            for (key, oper) in e_ops.items()
        }
        result = QutipSolverResult(e_ops=e_ops, options=result_options)

        result.solver = _propagator_name(propagator)
        state = rho0
        if state is None:
            state = self.initial_state
        result.add(tlist[0], state)
        method = _parse_method(propagator)
        if method is not None:
            method, kwargs = method
            propagator = init_prop(
                state,
                H,
                tlist,
                method=method,
                c_ops=c_ops,
                args=args,
                **kwargs,
            )
            for t in tlist[1:]:
                result.add(t, propagator.prop_step())
            return result
        controls = extract_controls([self])
        pulses_mapping = extract_controls_mapping([self], controls)
        mapping = pulses_mapping[0]  # "first objective" (dummy structure)
        pulses = _pulses_for_propagation(
            [item for h in (H, *c_ops) if isinstance(h, list) for item in h],
            controls,
            tlist,
            args,
        )
        for time_index in range(len(tlist) - 1):  # index over intervals
            H_at_t = plug_in_pulse_values(H, pulses, mapping[0], time_index)
            c_ops_at_t = [
                plug_in_pulse_values(c_op, pulses, mapping[ic + 1], time_index)
                for (ic, c_op) in enumerate(c_ops)
            ]
            dt = tlist[time_index + 1] - tlist[time_index]
            state = propagator(
                H_at_t,
                state,
                dt,
                c_ops_at_t,
                initialize=True,  # initialize=(time_index == 0)
            )
            result.add(tlist[time_index + 1], state)
        return result

    @classmethod
    def reset_symbol_counters(cls):
        """Reset the internal symbol counters used for printing objectives.

        See {meth}`summarize`.
        """
        cls._counter = defaultdict(int)
        cls._counter['u{count}(t)'] = 1
        cls._count_cache = {}

    def summarize(self, use_unicode=True, reset_symbol_counters=False):
        """Return a one-line summary of the objective as a string.

        Arguments:

        - `use_unicode` (`bool`): If `False`, only use ASCII symbols in the
          output
        - `reset_symbol_counters` (`bool`): If `True`, reset the internal
          object counters (see {meth}`reset_symbol_counters`) before
          calculating the result

        The {meth}`summarize` method (which is also used for the {func}`repr`
        and `__str__` of an {class}`.Objective`) keeps per-process internal
        counters for the various categories of objects that may occur as
        attributes of an {class}`.Objective` (kets, bras, Hermitian operators,
        non-Hermitian operators, density matrices, Liouvillians, Lindblad
        operators, numpy arrays, control functions). This allows keeping track
        of objects across multiple objectives. The counters can be reset with
        {meth}`reset_symbol_counters`.

        The output uses various unicode symbols (or ASCII equivalents, if
        `use_unicode` is `False`):

        - `Ψ` (`Psi`) for {class}`qutip.Qobj` quantum states (kets or bras)
        - `ρ` (`rho`) for {class}`qutip.Qobj` operators that occur as initial
          or target states (density matrices)
        - `L` for Lindblad operators (elements of {attr}`c_ops`)
        - `H` for Hermitian {class}`qutip.Qobj` operators (Hamiltonians)
        - `A` for non-Hermitian {class}`qutip.Qobj` operators in {attr}`H`
        - `𝓛` (`Lv`) for {class}`qutip.Qobj` super-operators (Liouvillians)
        - `a` for numpy arrays (of any dimension)
        - `u` for (callable) control functions
        - `ϵ(…)` (`eps(…)`) for a {class}`.ParameterizedAmplitude`, with the
          underlying control as the argument

        A control that is a string is shown directly, truncated to 40
        characters.

        For example:

        ```python
        >>> from qutip import ket, tensor, sigmaz, sigmax, sigmap, identity
        >>> u1 = lambda t, args: 1.0
        >>> u2 = lambda t, args: 1.0
        >>> a1 = np.random.random(100) + 1j*np.random.random(100)
        >>> a2 = np.random.random(100) + 1j*np.random.random(100)
        >>> H = [
        ...     tensor(sigmaz(), identity(2)) +
        ...     tensor(identity(2), sigmaz()),
        ...     [tensor(sigmax(), identity(2)), u1],
        ...     [tensor(identity(2), sigmax()), u2]]
        >>> C1 = [[tensor(identity(2), sigmap()), a1]]
        >>> C2 = [[tensor(sigmap(), identity(2)), a2]]
        >>> ket00 = ket((0,0))
        >>> ket11 = ket((1,1))
        >>> obj = Objective(
        ...     initial_state=ket00,
        ...     target=ket11,
        ...     H=H
        ... )
        >>> obj.reset_symbol_counters()
        >>> obj.summarize()
        '|Ψ₀(2⊗2)⟩ to |Ψ₁(2⊗2)⟩ via [H₀[2⊗2,2⊗2], [H₁[2⊗2,2⊗2], u₁(t)], [H₂[2⊗2,2⊗2], u₂(t)]]'
        >>> obj = Objective(
        ...     initial_state=ket00,
        ...     target=ket11,
        ...     H=H,
        ...     c_ops=[C1, C2]
        ... )
        >>> obj.summarize()
        '|Ψ₀(2⊗2)⟩ to |Ψ₁(2⊗2)⟩ via {H:[H₀[2⊗2,2⊗2], [H₁[2⊗2,2⊗2], u₁(t)], [H₂[2⊗2,2⊗2], u₂(t)]], c_ops:([[L₀[2⊗2,2⊗2], a₀[100]]],[[L₁[2⊗2,2⊗2], a₁[100]]])}'
        >>> obj.summarize(use_unicode=False)
        '|Psi0(2*2)> to |Psi1(2*2)> via {H:[H0[2*2,2*2], [H1[2*2,2*2], u1(t)], [H2[2*2,2*2], u2(t)]], c_ops:([[L0[2*2,2*2], a0[100]]],[[L1[2*2,2*2], a1[100]]])}'
        >>> copy.deepcopy(obj).summarize()  # different objects!
        '|Ψ₂(2⊗2)⟩ to |Ψ₃(2⊗2)⟩ via {H:[H₃[2⊗2,2⊗2], [H₄[2⊗2,2⊗2], u₁(t)], [H₅[2⊗2,2⊗2], u₂(t)]], c_ops:([[L₂[2⊗2,2⊗2], a₂[100]]],[[L₃[2⊗2,2⊗2], a₃[100]]])}'
        >>> copy.deepcopy(obj).summarize(reset_symbol_counters=True)
        '|Ψ₀(2⊗2)⟩ to |Ψ₁(2⊗2)⟩ via {H:[H₀[2⊗2,2⊗2], [H₁[2⊗2,2⊗2], u₁(t)], [H₂[2⊗2,2⊗2], u₂(t)]], c_ops:([[L₀[2⊗2,2⊗2], a₀[100]]],[[L₁[2⊗2,2⊗2], a₁[100]]])}'

        ```
        """
        if reset_symbol_counters:
            self.reset_symbol_counters()
        res = _summarize_component(
            self.initial_state,
            role='state',
            counter=self._counter,
            count_cache=self._count_cache,
            use_unicode=use_unicode,
        )
        if self.target is not None:
            res += " to "
            role = 'target'
            if (
                isinstance(self.initial_state, qutip.Qobj)
                and isinstance(self.target, qutip.Qobj)
                and (self.target.dims == self.initial_state.dims)
            ):
                role = 'state'
            res += _summarize_component(
                self.target,
                role=role,
                counter=self._counter,
                count_cache=self._count_cache,
                use_unicode=use_unicode,
            )
        res += " via "

        if len(self.c_ops) == 0:
            res += _summarize_component(
                self.H,
                role='op',
                counter=self._counter,
                count_cache=self._count_cache,
                use_unicode=use_unicode,
            )
        else:
            res += '{H:'
            res += _summarize_component(
                self.H,
                role='op',
                counter=self._counter,
                count_cache=self._count_cache,
                use_unicode=use_unicode,
            )
            rendered_c_ops = [
                _summarize_component(
                    c_op,
                    role='lindblad',
                    counter=self._counter,
                    count_cache=self._count_cache,
                    use_unicode=use_unicode,
                )
                for c_op in self.c_ops
            ]
            res += ', c_ops:('
            res += ",".join(rendered_c_ops)
            res += ')}'
        return res

    def __str__(self):
        return self.summarize(use_unicode=self.str_use_unicode)

    def __repr__(self):
        return "%s[%s]" % (self.__class__.__name__, str(self))


def _Objective_reduce_init(initial_state, H, target, c_ops):
    # args-only version of Objective.__init__, for _Objective_reduce
    return Objective(
        initial_state=initial_state, H=H, target=target, c_ops=c_ops
    )


def _Objective_reduce(obj):
    """Reduce {class}`.Objective` for pickling.

    This is a reduction function for customized pickling, see
    {func}`copyreg.pickle`. It is used in {meth}`.Result.dump`.

    In the standard library's {mod}`pickle`, lambdas are not pickleable, so we
    replace those non-pickleable entries with a placeholder.
    """
    return (
        _Objective_reduce_init,
        (
            obj.initial_state,
            _remove_functions_from_nested_list(obj.H),
            obj.target,
            _remove_functions_from_nested_list(obj.c_ops),
        ),
        {
            k: v
            for (k, v) in obj.__dict__.items()
            if k not in obj._default_attribs
        },
    )


class _ControlPlaceholder:
    """Placeholder for a control function, for pickling."""

    def __init__(self, id):
        self.id = id

    def __str__(self):
        return "u%s" % self.id

    def __repr__(self):
        return "%s(%s)" % (self.__class__.__name__, self.id)

    def __eq__(self, other):
        return (self.__class__ == other.__class__) and (self.id == other.id)


def _remove_functions_from_nested_list(lst):
    if isinstance(lst, list):
        return [_remove_functions_from_nested_list(v) for v in lst]
    else:
        control = _get_control(lst)
        if callable(control) and not isinstance(control, qutip.Qobj):
            return _replace_control(lst, _ControlPlaceholder(id(control)))
        else:
            return lst


def _plug_in_qutip_coefficients(H, tlist, args=None):
    """Convert the controls in the nested list `H` for use in QuTiP solvers.

    Array controls become piecewise-constant coefficients that switch in the
    middle between two points in `tlist` (QuTiP would use a cubic spline).
    Functions with the signature `f(t, args)`, which QuTiP deprecates, are
    wrapped to have the signature `f(t, **kwargs)`.
    """
    if not isinstance(H, list):
        return H
    H = _nested_list_shallow_copy(H)
    items = [item for item in H if isinstance(item, list)]
    if len(items) == 0 and len(H) == 2 and not isinstance(H[1], qutip.Qobj):
        items = [H]  # a single term `[op, control]`, usually in `c_ops`
    for item in items:
        control = item[1]
        if isinstance(control, ParameterizedAmplitude):
            item[1] = _amplitude_as_coefficient(control, tlist, args)
        elif isinstance(control, np.ndarray):
            item[1] = _array_as_coefficient(control, tlist)
        elif isinstance(control, qutip.Coefficient):
            if args:
                # With QuTiP 5.1, `mesolve` ignores the `args` for a
                # `Coefficient` if the state is a density matrix
                item[1] = control.replace_arguments(args)
        elif isinstance(control, qutip.QobjEvo):
            continue
        elif callable(control):
            # Strings and numbers are not callable, and left to QuTiP
            item[1] = _as_qutip_function(control, args)
    return H


def _array_as_coefficient(array, tlist):
    """Piecewise-constant coefficient, switching between `tlist` points."""
    tlist = np.asarray(tlist, dtype=float)
    midpoints = 0.5 * (tlist[:-1] + tlist[1:])
    # With `order=0`, `array[i]` applies from `switch_times[i]` onwards
    switch_times = np.concatenate((tlist[:1], midpoints))
    return qutip.coefficient(array, tlist=switch_times, order=0)


def _amplitude_as_coefficient(ampl, tlist, args):
    """Convert a `ParameterizedAmplitude` for use in QuTiP solvers."""
    epsilon_of_u = ampl.parameterization.epsilon_of_u
    if isinstance(ampl.control, np.ndarray):
        return _array_as_coefficient(epsilon_of_u(ampl.control), tlist)
    control = _bind_args(ampl.control, args)
    try:
        # An exception inside of `epsilon` would be obscured by QuTiP
        discretize(control, tlist, args=())
    except (TypeError, np.exceptions.ComplexWarning) as exc_info:
        msg = "The control in %r must be real-valued: %s" % (ampl, exc_info)
        raise ValueError(msg) from exc_info

    def epsilon(t):
        # Most `qutip.Coefficient` objects return complex numbers
        return _as_number(epsilon_of_u(np.real(control(t))))

    return epsilon


def _as_qutip_function(func, args):
    """Convert the control `func` to a function that is suitable for QuTiP.

    For `func(t, args)`, this is a function with the signature
    `f(t, **kwargs)`. Otherwise, the signature is unchanged.

    The result is always a plain function: since QuTiP 5.2, other callables,
    such as `functools.partial`, raise an exception with Python 3.13 or earlier
    if there are any `c_ops`.
    """
    if _takes_args_dict(func, args):

        def control(t, /, **kwargs):
            return _as_number(func(t, kwargs))

    elif inspect.isfunction(func) or inspect.ismethod(func):
        return func
    elif isinstance(func, (PPoly, BSpline)):
        # QuTiP has an efficient implementation for splines
        return func
    else:

        def control(t, /, **kwargs):
            return _as_number(func(t, **kwargs))

        # QuTiP passes only the `args` that are in the signature
        control.__signature__ = inspect.signature(func)

    return control


def _as_number(value):
    """Convert a 0-d array, e.g., from `np.vectorize`, to a number."""
    if isinstance(value, np.ndarray) and value.ndim == 0:
        return value.item()
    return value


def _evaluate_expect(expect, oper, t, state):
    """Evaluate `expect(oper, state)`, with the time `t` from QuTiP."""
    return expect(oper, state)


def _reversed_enumerate(collection):
    # better than `reversed(list(enumerate(collection)))`, because it doesn't
    # create copies, via `list`
    return zip(reversed(range(len(collection))), reversed(collection))


def _rho1(basis_states):
    """State ρ₁ from the "3states" functional."""
    d = len(basis_states)  # dimension of logical subspace
    return sum(
        [
            (2 * (d - i) / (d * (d + 1))) * psi * psi.dag()
            for (i, psi) in enumerate(basis_states)
            # note that i is 0-based, unlike in the paper
        ]
    )


def _rho2(basis_states):
    """State ρ₂ from the "3states" functional."""
    d = len(basis_states)  # dimension of logical subspace
    return (1.0 / d) * sum(
        [
            psi_i * psi_j.dag()
            for (psi_i, psi_j) in itertools.product(basis_states, repeat=2)
        ]
    )


def _rho3(basis_states):
    """State ρ₃ from the "3states" functional."""
    d = len(basis_states)  # dimension of logical subspace
    return (1.0 / d) * sum([psi * psi.dag() for psi in basis_states])


def gate_objectives(
    basis_states,
    gate,
    H,
    *,
    c_ops=None,
    local_invariants=False,
    liouville_states_set=None,
    weights=None,
    normalize_weights=True,
):
    r"""Construct a list of objectives for optimizing towards a quantum gate.

    Arguments:

    - `basis_states` (`list[qutip.Qobj]`): A list of $n$ canonical basis states
    - `gate`: The gate to optimize for, as an $n \times n$ matrix-like object
      (must have a `shape` attribute, and be indexable by two indices).
      Alternatively, `gate` may be the string `'perfect_entangler'` or `'PE'`,
      to indicate the optimization for an arbitrary two-qubit perfect
      entangler.
    - `H` (`list` or {class}`qutip.Qobj`): The Hamiltonian (or Liouvillian) for
      the time evolution, in nested-list format.
    - `c_ops` (`list` or `None`): A list of collapse (Lindblad) operators, or
      `None` for unitary dynamics or if `H` is a Liouvillian (preferred!)
    - `local_invariants` (`bool`): If `True`, initialize the objectives for an
      optimization towards a two-qubit gate that is "locally equivalent" to
      `gate`. That is, the result of the optimization should implement `gate`
      up to single-qubit operations.
    - `liouville_states_set` (`None` or `str`): If not `None`, one of `'full'`,
      `'3states'`, `'d+1'`. This sets the objectives for a gate optimization in
      Liouville space, using the states defined in Goerz *et al.*, New J. Phys.
      16, 055012 (2014) {cite}`GoerzNJP2014`. See the examples below for
      details.
    - `weights` (`None` or `list`): If given as a list, weights for the
      different objectives. These will be added as a custom attribute to the
      respective {class}`.Objective`, and may be used by a particular
      functional (`chi_constructor`). The intended use case is for the
      `liouville_states_set` values `'3states'` and `'d+1'`, where the
      different objectives have clear physical interpretations that might be
      given differing importance. A weight of 0 will completely drop the
      corresponding objective.
    - `normalize_weights` (`bool`): If `True`, and if `weights` is given as a
      list of values, normalize the weights so that they sum to $N$, the number
      of objectives. If `False`, the weights will be used unchanged.

    Returns the objectives that define the optimization towards the gate
    (`list[Objective]`). For a "normal" gate with a basis in Hilbert space, the
    objectives will have the `basis_states` as each
    {attr}`.Objective.initial_state` and the result of applying `gate` to the
    `basis_states` as each {attr}`.Objective.target`.

    For an optimization towards a perfect entangler, or for the
    `local_invariants` of the given `gate`, each
    {attr}`.Objective.initial_state` will be the Bell basis state described in
    "Theorem 1" in Y. Makhlin, Quantum Inf. Process. 1, 243 (2002), derived
    from the canonical `basis_states`. The {attr}`.Objective.target` will be
    the string `'PE'` for a perfect-entanglers optimization, and `gate` for the
    local-invariants optimization.

    Raises:

    - {exc}`ValueError`: If `gate`, `basis_states`, and `local_invariants` are
      incompatible, or `gate` is invalid (not a recognized string)

    :::{note}
    The dimension of the `basis_states` is not required to be the dimension of
    the `gate`; the `basis_states` may define a logical subspace in a larger
    Hilbert space.
    :::

    The following examples show the objectives for different types of gate
    optimizations. For a single-qubit gate:

    ```python
    >>> from qutip import ket, bra, tensor
    >>> from qutip import sigmaz, sigmax, sigmay, sigmam, identity
    >>> basis = [ket([0]), ket([1])]
    >>> gate = sigmay()  # = -i|0⟩⟨1| + i|1⟩⟨0|
    >>> H = [sigmaz(),[sigmax(), lambda t, args: 1.0]]
    >>> objectives = gate_objectives(basis, gate, H)
    >>> assert objectives == [
    ...     Objective(
    ...         initial_state=basis[0],
    ...         target=(1j * basis[1]),
    ...         H=H
    ...     ),
    ...     Objective(
    ...         initial_state=basis[1],
    ...         target=(-1j * basis[0]),
    ...         H=H
    ...     )
    ... ]

    ```

    For an arbitrary two-qubit perfect entangler:

    ```python
    >>> basis = [ket(n) for n in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    >>> H = [
    ...     tensor(sigmaz(), identity(2)) +
    ...     tensor(identity(2), sigmaz()),
    ...     [tensor(sigmax(), identity(2)), lambda t, args: 1.0],
    ...     [tensor(identity(2), sigmax()), lambda t, args: 1.0]]
    >>> objectives = gate_objectives(basis, 'PE', H)
    >>> from weylchamber import bell_basis
    >>> for i in range(4):
    ...     assert objectives[i] == Objective(
    ...        initial_state=bell_basis(basis)[i],
    ...        target='PE',
    ...        H=H
    ...     )

    ```

    For a two-qubit gate, up to single-qubit operations ("local invariants"):

    ```python
    >>> CNOT = qutip.Qobj(
    ...     [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]],
    ...     dims=[[2, 2], [2, 2]]
    ... )
    >>> objectives = gate_objectives(
    ...     basis, CNOT, H, local_invariants=True
    ... )
    >>> for i in range(4):
    ...     assert objectives[i] == Objective(
    ...        initial_state=bell_basis(basis)[i],
    ...        target=CNOT,
    ...        H=H
    ...     )

    ```

    For a two-qubit gate in a dissipative system tracked by 3 density matrices:

    ```python
    >>> L = krotov.objectives.liouvillian(H, c_ops=[
    ...     tensor(sigmam(), identity(2)),
    ...     tensor(identity(2), sigmam())])
    >>> objectives = gate_objectives(
    ...     basis, CNOT, L,
    ...     liouville_states_set='3states',
    ...     weights=[20, 1, 1]
    ... )

    ```

    The three states, for a system with a logical subspace of dimension $d$
    with a basis $\{\ket{i}\}$, $i \in [1, d]$, are:

    $$
    \begin{split}
    \Op{\rho}_1 &= \sum_{i=1}^{d}
        \frac{2 (d-i+1)}{d (d+1)} \ketbra{i}{i} \\
    \Op{\rho}_2 &= \sum_{i,j=1}^{d}
        \frac{1}{d} \ketbra{i}{j} \\
    \Op{\rho}_3 &= \sum_{i=1}^{d}
        \frac{1}{d} \ketbra{i}{i}
    \end{split}
    $$

    The explicit form of the three states in this example is:

    ```python
    >>> assert np.allclose(objectives[0].initial_state.full(),
    ...     np.diag([0.4, 0.3, 0.2, 0.1]))

    >>> assert np.allclose(objectives[1].initial_state.full(),
    ...     np.full((4, 4), 1/4))

    >>> assert np.allclose(objectives[2].initial_state.full(),
    ...     np.diag([1/4, 1/4, 1/4, 1/4]))

    ```

    The objectives in this example are weighted (20/1/1):

    ```python
    >>> "%.5f" % objectives[0].weight
    '2.72727'
    >>> "%.5f" % objectives[1].weight
    '0.13636'
    >>> "%.5f" % objectives[2].weight
    '0.13636'
    >>> sum_of_weights = sum([obj.weight for obj in objectives])
    >>> "%.1f" % sum_of_weights
    '3.0'

    ```

    For a two-qubit gate in a dissipative system tracked by $d + 1 = 5$
    pure-state density matrices:

    ```python
    >>> objectives = gate_objectives(
    ...     basis, CNOT, L,
    ...     liouville_states_set='d+1'
    ... )

    ```

    The first four initial states are the pure states corresponding to the
    Hilbert space basis:

    ```python
    >>> assert objectives[0].initial_state == qutip.ket2dm(ket('00'))
    >>> assert objectives[1].initial_state == qutip.ket2dm(ket('01'))
    >>> assert objectives[2].initial_state == qutip.ket2dm(ket('10'))
    >>> assert objectives[3].initial_state == qutip.ket2dm(ket('11'))

    ```

    The fifth state is $\Op{\rho}_2$ from `'3states'`:

    ```python
    >>> assert np.allclose(objectives[4].initial_state.full(),
    ...     np.full((4, 4), 1/4))

    ```

    For a two-qubit gate in a dissipative system tracked by the full Liouville
    space basis:

    ```python
    >>> objectives = gate_objectives(
    ...     basis, CNOT, L,
    ...     liouville_states_set='full'
    ... )

    ```

    The Liouville space basis states are all the possible dyadic products of
    the Hilbert space basis:

    ```python
    >>> assert objectives[0].initial_state == ket('00') * bra('00')
    >>> assert objectives[1].initial_state == ket('00') * bra('01')
    >>> assert objectives[2].initial_state == ket('00') * bra('10')
    >>> assert objectives[3].initial_state == ket('00') * bra('11')
    >>> assert objectives[4].initial_state == ket('01') * bra('00')
    >>> assert objectives[5].initial_state == ket('01') * bra('01')
    >>> assert objectives[6].initial_state == ket('01') * bra('10')
    >>> assert objectives[7].initial_state == ket('01') * bra('11')
    >>> assert objectives[8].initial_state == ket('10') * bra('00')
    >>> assert objectives[9].initial_state == ket('10') * bra('01')
    >>> assert objectives[10].initial_state == ket('10') * bra('10')
    >>> assert objectives[11].initial_state == ket('10') * bra('11')
    >>> assert objectives[12].initial_state == ket('11') * bra('00')
    >>> assert objectives[13].initial_state == ket('11') * bra('01')
    >>> assert objectives[14].initial_state == ket('11') * bra('10')
    >>> assert objectives[15].initial_state == ket('11') * bra('11')

    ```
    """
    if isinstance(gate, str):
        if gate.lower().replace(' ', '_') in ['pe', 'perfect_entangler']:
            return _gate_objectives_li_pe(basis_states, 'PE', H, c_ops)
        else:
            raise ValueError(
                "gate must be either a square matrix, or one of the strings "
                "'PE' or 'perfect_entangler', not '" + gate + "'"
            )
    elif local_invariants:
        if not gate.shape == (4, 4):
            raise ValueError(
                "If local_invariants is True, gate must be a 4 × 4 matrix, "
                "not " + str(gate.shape)
            )
        return _gate_objectives_li_pe(basis_states, gate, H, c_ops)

    # "Normal" gate:

    if not gate.shape[0] == gate.shape[1] == len(basis_states):
        raise ValueError(
            "gate must be a matrix of the same dimension as the number of "
            "basis states"
        )
    mapped_basis_states = [
        sum(
            [
                complex(gate[i, j]) * basis_states[i]
                for i in range(gate.shape[0])
            ]
        )
        for j in range(gate.shape[1])
    ]
    # Lots of gates just rearrange the basis states, and we can avoid some
    # complexity (and make the repr of an Objective look nicer) by identifying
    # this and setting the mapped_basis_states to the identical objects as the
    # original basis_states
    for i, state in enumerate(mapped_basis_states):
        for j, basis_state in enumerate(basis_states):
            if state == basis_state:
                mapped_basis_states[i] = basis_state
    if liouville_states_set is None:
        # standard gate in Hilbert space
        initial_states = basis_states
        target_states = mapped_basis_states
    elif liouville_states_set.lower() == 'full':
        initial_states = [
            psi_i * psi_j.dag()
            for (psi_i, psi_j) in itertools.product(basis_states, repeat=2)
        ]
        target_states = [
            psi_i * psi_j.dag()
            for (psi_i, psi_j) in itertools.product(
                mapped_basis_states, repeat=2
            )
        ]
    elif liouville_states_set.replace(" ", "").lower() == '3states':
        d = len(basis_states)  # dimension of logical subspace
        initial_states = [
            _rho1(basis_states),
            _rho2(basis_states),
            _rho3(basis_states),
        ]
        target_states = [
            _rho1(mapped_basis_states),
            _rho2(mapped_basis_states),
            _rho3(mapped_basis_states),
        ]
    elif liouville_states_set.replace(" ", "").lower() == 'd+1':
        d = len(basis_states)
        initial_states = [
            basis_states[i] * basis_states[i].dag() for i in range(d)
        ]
        initial_states.append(_rho2(basis_states))
        target_states = [
            mapped_basis_states[i] * mapped_basis_states[i].dag()
            for i in range(d)
        ]
        target_states.append(_rho2(mapped_basis_states))
    else:
        raise ValueError(
            "Invalid `liouville_states_set`: %s" % liouville_states_set
        )
    objectives = [
        Objective(
            initial_state=initial_state, target=target_state, H=H, c_ops=c_ops
        )
        for (initial_state, target_state) in zip(initial_states, target_states)
    ]
    # apply weights
    if weights is not None:
        if len(weights) != len(objectives):
            raise ValueError(
                "If weights are given, there must be a weight for each "
                "objective"
            )
        if normalize_weights:
            N = len(objectives)
            weights = N * np.array(weights) / np.sum(weights)
        for i, weight in _reversed_enumerate(weights):
            weight = float(weight)
            if weight < 0:
                raise ValueError("weights must be greater than zero")
            objectives[i].weight = weight
            if weight == 0:
                del objectives[i]
    return objectives


def _gate_objectives_li_pe(basis_states, gate, H, c_ops):
    """Objectives for two-qubit local-invariants or perfect-entangler
    optimization."""
    if len(basis_states) != 4:
        raise ValueError(
            "Optimization towards a two-qubit gate requires 4 basis_states"
        )
    # Bell states as in "Theorem 1" in
    # Y. Makhlin, Quantum Inf. Process. 1, 243 (2002)
    psi1 = (basis_states[0] + basis_states[3]) / np.sqrt(2)
    psi2 = (1j * basis_states[1] + 1j * basis_states[2]) / np.sqrt(2)
    psi3 = (basis_states[1] - basis_states[2]) / np.sqrt(2)
    psi4 = (1j * basis_states[0] - 1j * basis_states[3]) / np.sqrt(2)
    return [
        Objective(initial_state=psi, target=gate, H=H, c_ops=c_ops)
        for psi in [psi1, psi2, psi3, psi4]
    ]


def ensemble_objectives(objectives, Hs, *, keep_original_objectives=True):
    """Extend `objectives` for an "ensemble optimization".

    This creates a list of objectives for an optimization for robustness with
    respect to variations in some parameter of the Hamiltonian. The trick is to
    simply optimize over the average of multiple copies of the system (the
    `Hs`) sampling that variation. See Goerz, Halperin, Aytac, Koch, and
    Whaley, Phys. Rev. A 90, 032329 (2014) {cite}`GoerzPRA2014` for details.

    Arguments:

    - `objectives` (`list[Objective]`): The $n$ original objectives
    - `Hs` (`list`): List of $m$ variations of the original
      Hamiltonian/Liouvillian
    - `keep_original_objectives` (`bool`): If given as `False`, drop the
      original objectives from the result. This is especially useful if `Hs`
      contains the original Hamiltonian (which is often more straightforward).

    Returns a list of $n (m+1)$ new objectives (`list[Objective]`) that
    consists of the original objectives, plus one copy of the original
    objectives per element of `Hs` where the `H` attribute of each objective is
    replaced by that element. Alternatively, for
    `keep_original_objectives=False`, returns a list of $n m$ new objectives
    without the original objectives. The copies keep any custom attributes of
    the original objectives, such as a `weight`.
    """
    new_objectives = []
    if keep_original_objectives:
        new_objectives = copy.copy(objectives)
    for H in Hs:
        for obj in objectives:
            new_objective = Objective(
                H=H,
                initial_state=obj.initial_state,
                target=obj.target,
                c_ops=obj.c_ops,
            )
            obj._copy_custom_attributes(new_objective)
            new_objectives.append(new_objective)
    return new_objectives


def liouvillian(H, c_ops):
    """Convert Hamiltonian and Lindblad operators into a Liouvillian.

    This is like {func}`qutip.liouvillian`, but `H` may be a
    time-dependent Hamiltonian in nested-list format. `H` is assumed to contain
    a drift Hamiltonian, and the Lindblad operators in `c_ops` cannot be
    time-dependent.
    """
    if isinstance(H, qutip.Qobj):
        return qutip.liouvillian(H, c_ops)
    elif isinstance(H, list):
        res = []
        for spec in H:
            if isinstance(spec, qutip.Qobj):
                res.append(qutip.liouvillian(spec, c_ops))
                c_ops = []
            else:
                res.append([qutip.liouvillian(spec[0]), spec[1]])
        assert len(c_ops) == 0, "No drift Hamiltonian"
        return res
    else:
        raise ValueError(
            "H must either be a Qobj, or a time-dependent Hamiltonian in "
            "nested-list format"
        )


def _obj_str_pattern(obj, role, use_unicode):
    """Return a "string pattern" for summarizing the given `obj`.

    The pattern is for the `obj` as a component of an {class}`.Objective`. The
    resulting string should be formatted with the keys `count` (a unique `str`
    counter for the `obj` in its category), and `dims` with a `str` summary of
    the shape/dimensions of `obj`.
    """
    if callable(obj) and not isinstance(obj, qutip.Qobj):
        if role == 'op':
            return 'u{count}(t)'  # control
        else:
            return None
    elif isinstance(obj, np.ndarray):
        return 'a{count}[{dims}]'  # array
    elif isinstance(obj, qutip.Qobj):
        if obj.type == 'ket':
            if use_unicode:
                return '|Ψ{count}({dims})⟩'
            else:
                return '|Psi{count}({dims})>'
        elif obj.type == 'bra':
            if use_unicode:
                return '⟨Ψ{count}({dims})|'
            else:
                return '<Psi{count}({dims})|'
        elif obj.type == 'oper':
            if role == 'lindblad':
                return 'L{count}[{dims}]'
            if obj.isherm:
                if role == 'state':
                    if use_unicode:
                        return 'ρ{count}[{dims}]'
                    else:
                        return 'rho{count}[{dims}]'
                else:
                    return 'H{count}[{dims}]'
            else:
                return 'A{count}[{dims}]'
        elif obj.type == 'super':
            if use_unicode:
                return "𝓛{count}[{dims}]"
            else:
                return "Lv{count}[{dims}]"
        else:
            raise NotImplementedError("Unknown qobj type: %s" % obj.type)
    else:
        return None  # unknown object


def _obj_dims_str(obj, use_unicode):
    """Return a string that summarizes the shape/dimensions of `obj`."""
    tensor = '*'
    if use_unicode:
        tensor = '⊗'
    if isinstance(obj, qutip.Qobj):
        if obj.type == 'ket':
            return tensor.join(["%d" % d for d in obj.dims[0]])
        elif obj.type == 'bra':
            return tensor.join(["%d" % d for d in obj.dims[1]])
        elif obj.type == 'oper':
            return ",".join(
                [tensor.join(["%d" % d for d in dim]) for dim in obj.dims]
            )
        elif obj.type == 'super':
            dims = []
            for dim in obj.dims:
                dim1 = tensor.join(["%d" % d for d in dim[0]])
                dim2 = tensor.join(["%d" % d for d in dim[1]])
                dims.append('[%s,%s]' % (dim1, dim2))
            return ",".join(dims)
        else:
            raise NotImplementedError("Unknown qobj type: %s" % obj.type)
    elif hasattr(obj, 'shape'):
        return ",".join(str(int(d)) for d in obj.shape)
    else:
        return None


def _summarize_component(
    obj, role, counter=None, count_cache=None, use_unicode=True
):
    """Return a string for a component when summarizing an objective.

    Arguments:

    - `obj`: Any object that occurs in any attribute of an {class}`.Objective`.
    - `role` (`str`): The role the `obj` plays in the objective, one of
      `'state'`, `'target'`, `'op'`, `'lindblad'`.
    - `counter` (`defaultdict`): A dictionary that maps a string pattern (as an
      identifier for the category of the `obj`) to the number of objects that
      have been observed in that category.
    - `count_cache` (`dict`): For any previously seen `obj`, the value of
      `counter[_obj_str_pattern(obj)]` from when that `obj` was first seen
    - `use_unicode` (`bool`): If `True`, return a unicode representation, ASCII
      otherwise

    For a given `obj`, let's say a ket-{class}`qutip.Qobj`, this works as
    follows:

    - {func}`_obj_str_pattern` returns `"|Ψ{count}({dims})⟩"`. This unformatted
      string defines the "category" of the `obj`. Any object with the same
      unformatted string is in the same category (kets, bras, Hermitian
      operators, non-Hermitian operators, density matrices, Liouvillians,
      Lindblad operators).
    - If we have seen that particular `obj` before, `{count}` gets set from the
      `count_cache`. Otherwise, we increase the count for the category, and add
      the object to `count_cache` (using the memory address of `obj` as a key).
    - The `{dims}` get set by {func}`_obj_dims_str`.
    """
    allowed_roles = ['state', 'target', 'op', 'lindblad']
    if role not in allowed_roles:
        raise ValueError("Unknown %s not in %s" % (role, allowed_roles))
    if counter is None:
        counter = Objective._counter
    if count_cache is None:
        count_cache = Objective._count_cache
    if isinstance(obj, list):
        return _summarize_nested_list(
            obj, role, counter, count_cache, use_unicode
        )
    elif isinstance(obj, ParameterizedAmplitude):
        control = _summarize_component(
            obj.control, role, counter, count_cache, use_unicode
        )
        return ("ϵ(%s)" if use_unicode else "eps(%s)") % control
    elif isinstance(obj, _ControlPlaceholder):
        return str(obj)
    elif isinstance(obj, (float, complex)):
        return str(obj)
    str_pattern = _obj_str_pattern(obj, role, use_unicode)
    if str_pattern is None:
        # we're dealing with some kind of unknown object, so we'll fall back to
        # a single line, truncated str-representation
        res = str(obj).replace("\n", " ")
        if len(res) > 40:
            if use_unicode:
                res = res[:39] + "…"
            else:
                res = res[:37] + "..."
    else:
        key = id(obj)
        # Lots of objects that occur as components of an Objective, e.g.
        # numpy arrays, are not hashable, and thus cannot be used as dictionary
        # keys. Thus we use the memory address of the object (integer returned
        # by `id`) as the key. This matches the intuition that objects
        # with the same subscript are really the same object, not different
        # objects that are potentially numerically equal.
        dims = _obj_dims_str(obj, use_unicode)
        if key in count_cache:
            count = count_cache[key]
        else:
            count = counter[str_pattern]
            count_cache[key] = count
            counter[str_pattern] += 1
            # Things look a bit nicer if we synchronize the counters for
            # Hermitian and Non-Hermitian operators
            if str_pattern == 'A{count}[{dims}]':
                counter['H{count}[{dims}]'] += 1
            elif str_pattern == 'H{count}[{dims}]':
                counter['A{count}[{dims}]'] += 1
        count_str = str(count)
        if use_unicode:
            # transform all digits in counter to unicode subscripts.
            # Subscript symbols start at code point 0x2080
            count_str = "".join(
                chr(ord(d) - ord('0') + 0x2080) for d in str(count)
            )
        res = str_pattern.format(count=count_str, dims=dims)
    return res


def _summarize_nested_list(lst, role, counter, count_cache, use_unicode):
    """Recursively call {func}`_summarize_component` for a nested list.

    QuTiP uses such nested lists for time-dependent operators.
    """
    return (
        '['
        + ", ".join(
            [
                _summarize_component(
                    obj, role, counter, count_cache, use_unicode
                )
                for obj in lst
            ]
        )
        + ']'
    )


def _recursive_eq(a, b):
    """Recursively compare `a` and `b`.

    The parameters `a` and `b` are assumed to be attributes of
    {class}`.Objective`, so we're making some assumptions about these either
    being "standard" values ({class}`qutip.Qobj` and numpy arrays potentially
    occurring in nested lists as time-dependent controls), or else `a` and `b`
    comparing directly with `==` without throwing an exception.

    If that's not enough, it will be up to the user to use wrapper objects that
    implement a useful `__eq__`.

    We need this because `==` does not work for numpy arrays. Cf.
    <https://stackoverflow.com/questions/55778847>.
    """
    if type(a) != type(b):
        return False
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(
            _recursive_eq(v, w) for (v, w) in zip(a, b)
        )
    elif isinstance(a, dict):
        return len(a) == len(b) and all(
            _recursive_eq(v, b[k]) for (k, v) in a.items()
        )
    elif isinstance(a, ParameterizedAmplitude):
        return _is_same_parameterization(
            a.parameterization, b.parameterization
        ) and _recursive_eq(a.control, b.control)
    else:
        try:
            return bool(a == b)
        except ValueError:
            if isinstance(a, np.ndarray):
                return np.array_equal(a, b)
            else:
                raise
