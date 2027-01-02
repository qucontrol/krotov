"""Routines for structural conversions.

Conversion between data structures used by QuTiP's
{func}`~qutip.mesolve` and data structures used internally in an
optimization with Krotov's method. This includes the time discretization of
control fields, and in particular converting between a discretization defined
on the *points* of the time grid ("controls") and piecewise-constant "pulses"
defined on the *intervals* of the time grid.
"""

import copy
import inspect
import logging
import warnings

import numpy as np
import qutip

from .parameterizations import (
    ParameterizedAmplitude,
    _get_control,
    _get_parameterization,
)

__all__ = [
    'control_onto_interval',
    'discretize',
    'extract_controls',
    'extract_controls_mapping',
    'plug_in_pulse_values',
    'pulse_onto_tlist',
    'pulse_options_dict_to_list',
]


def _nested_list_shallow_copy(l):
    if isinstance(l, list):
        return [copy.copy(h) if isinstance(h, list) else h for h in l]
    else:
        return l


def _tlist_midpoints(tlist):
    """Calculate array of midpoints in `tlist`."""
    tlist_midpoints = []
    for i in range(len(tlist) - 1):
        tlist_midpoints.append(0.5 * (tlist[i + 1] + tlist[i]))
    return np.array(tlist_midpoints)


def _is_same_control(a, b):
    """Whether `a` and `b` are the same control.

    Controls are compared by identity, so that two controls with the same
    values can be optimized independently. There are two exceptions: Accessing
    the method of an object creates a new (but equal) Python object every time.
    For strings, it is up to the Python interpreter whether two equal strings
    are the same object, and they are the same key in the `pulse_options`.
    """
    if a is b:
        return True
    if isinstance(a, str) and isinstance(b, str):
        return a == b
    return inspect.ismethod(a) and inspect.ismethod(b) and a == b


def _find_in_list(val, list_to_search):
    """Return index of the control `val` in `list_to_search`, or -1."""
    for i, v in enumerate(list_to_search):
        if _is_same_control(v, val):
            return i
    return -1


def _takes_args_dict(control, args=None):
    """Whether to call the function `control` as `control(t, args)`.

    The alternative is the "pythonic" signature recommended by QuTiP, where
    the values in the dict `args` are passed as separate keyword arguments.
    """
    try:
        parameters = list(inspect.signature(control).parameters.values())
    except (TypeError, ValueError):  # no signature, e.g., for some builtins
        return True
    positional = [
        p
        for p in parameters
        if p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD)
    ]
    if len(positional) < 2:
        # E.g., a wrapper `f(*args, **kwargs)`
        return any(p.kind == p.VAR_POSITIONAL for p in parameters)
    second = positional[1]
    # The dict may have any name, as in `lambda t, _: 1.0`. If the second
    # parameter is required, but there is no value for it in `args`, then
    # passing the dict is the only possibility.
    return second.name == 'args' or (
        second.default is second.empty and second.name not in (args or {})
    )


def _str_as_coefficient(control, args):
    """Convert the string `control` to a `qutip.Coefficient`."""
    try:
        return qutip.coefficient(control, args=(args or {}))
    except Exception as exc_info:
        # QuTiP raises a generic "Invalid string coefficient". The underlying
        # exception has the details, e.g., the name of a missing parameter.
        msg = "Cannot evaluate the control %r: %s" % (
            control,
            exc_info.__cause__ or exc_info,
        )
        raise ValueError(msg) from exc_info


def _discard_rounding_errors(values):
    """Convert the complex `values` of a control to real numbers.

    If there is an imaginary part that is not just a rounding error, return
    `values` unchanged.
    """
    array = np.array(values)
    # The comparison must be with the largest value: where a control crosses
    # zero, the real part may be as small as the rounding error.
    limit = 1e-12 * np.max(np.abs(array))
    if np.any(np.abs(array.imag) > limit):
        return values
    return array.real


def _bind_args(control, args):
    """Convert `control` to a function of only the time `t`.

    A `control` that is an array is returned unchanged. The result for a string
    is a `qutip.Coefficient`.
    """
    if isinstance(control, str):
        control = _str_as_coefficient(control, args)
    if isinstance(control, qutip.Coefficient):
        return control.replace_arguments(args) if args else control
    if not callable(control):
        return control
    if _takes_args_dict(control, args):
        return lambda t: control(t, args)
    kwargs = args or {}
    parameters = inspect.signature(control).parameters.values()
    if not any(p.kind == p.VAR_KEYWORD for p in parameters):
        # `args` may contain the parameters of other controls
        names = [p.name for p in parameters]
        kwargs = {key: val for (key, val) in kwargs.items() if key in names}
    return lambda t: control(t, **kwargs)


def _pulses_for_propagation(H, controls, tlist, args):
    """Convert the `controls` to pulses on the intervals of `tlist`.

    This is for the propagation of a single `H`, as a nested list.
    """
    parameterized = [
        item[1].control
        for item in H
        if isinstance(item, list)
        and isinstance(item[1], ParameterizedAmplitude)
    ]
    pulses = []
    for control in controls:
        func = _bind_args(control, args)
        if callable(func) and _find_in_list(control, parameterized) >= 0:
            # The control may change rapidly where the amplitude is close to a
            # limit. Then, `control_onto_interval` is numerically unstable.
            times = _tlist_midpoints(tlist)
            times[0], times[-1] = tlist[0], tlist[-1]
            pulses.append(discretize(func, times, args=()))
        else:
            control = discretize(func, tlist, args=())
            pulses.append(control_onto_interval(control))
    return pulses


def _as_float_array(values):
    """Convert the iterable `values` to an array of floats.

    Complex values raise a `TypeError` or a `ComplexWarning` (as an exception).
    """
    with warnings.catch_warnings():
        # see https://stackoverflow.com/q/54814133/152544
        warnings.simplefilter("error", np.exceptions.ComplexWarning)
        return np.array([float(value) for value in values], dtype=np.float64)


def discretize(control, tlist, args=(None,), kwargs=None, via_midpoints=False):
    """Discretize the given `control` onto the `tlist` time grid.

    If `control` is a callable, return an array of values for `control`
    evaluated for all points in `tlist`. If `control` is already discretized,
    check that the discretization matches `tlist` (by size).

    Arguments:

    - `control` (callable or {class}`numpy.ndarray`): Control to be
      discretized. If callable, must take time value `t` as its first argument.
      This includes `qutip.Coefficient` objects. Use {func}`qutip.coefficient`
      to convert a control that is a string. For a
      {class}`.ParameterizedAmplitude`, the underlying control is discretized,
      and the result contains the values of the physical amplitude.
    - `tlist` ({class}`numpy.ndarray`): Time grid to discretize onto
    - `args` (`tuple` or `list`): If `control` is a callable, further
      positional arguments to pass to `control`. The default passes a single
      value `None`, to match the requirements for a callable control function
      in QuTiP.
    - `kwargs` (`None` or `dict`): If `control` is callable, further keyword
      arguments to pass to `control`. If `None`, no keyword arguments will be
      passed.
    - `via_midpoints` (`bool`): If `True`, sample `control` at the midpoints of
      `tlist` (except for the initial and final values, which are evaluated at
      `tlist[0]` and `tlist[-1]` to preserve exact boundary conditions) and
      then un-average via {func}`.pulse_onto_tlist` to fit onto `tlist`. If
      `False`, evaluate directly on `tlist`.

    Returns a discretized array ({class}`numpy.ndarray`) of real `control`
    values, of the same length as `tlist`.

    Raises:

    - `TypeError`: If `control` is not a function that takes two arguments
      (`t`, `args`), or a numpy array
    - `ValueError`: If `control` is a numpy array of incorrect size

    :::{note}
    If `via_midpoints=True`, the discretized values are generally not *exactly*
    the result of evaluating `control` at the values of `tlist`. Instead, the
    values are adjusted slightly to guarantee numerical stability when
    converting between a sampling on the time grid and a sampling on the
    midpoints of the time grid intervals, as required by Krotov's method, see
    {ref}`time-discretization`.
    :::
    """
    if isinstance(control, ParameterizedAmplitude):
        u_vals = discretize(
            control.control,
            tlist,
            args=args,
            kwargs=kwargs,
            via_midpoints=via_midpoints,
        )
        return control.parameterization.epsilon_of_u(u_vals)
    if callable(control):
        if kwargs is None:
            kwargs = {}
        if via_midpoints:
            tlist_midpoints = (tlist + 0.5 * (tlist[1] - tlist[0]))[:-1]
            tlist_midpoints[0] = tlist[0]
            tlist_midpoints[-1] = tlist[-1]
            pulse_on_midpoints = discretize(
                control,
                tlist_midpoints,
                args=args,
                kwargs=kwargs,
                via_midpoints=False,
            )
            return pulse_onto_tlist(pulse_on_midpoints)
        elif isinstance(control, qutip.Coefficient):
            # Most coefficients return complex numbers, even for a real
            # control. In particular, QuTiP compiles strings with complex
            # arithmetic if Cython is installed.
            values = [control(t, *args, **kwargs) for t in tlist]
            return _as_float_array(_discard_rounding_errors(values))
        else:
            # This must be a generator, not a list: the `control` may reuse the
            # same array for all of its return values, and a complex value may
            # also be discarded inside of the `control`.
            return _as_float_array(control(t, *args, **kwargs) for t in tlist)
    elif isinstance(control, (np.ndarray, list)):
        control = _as_float_array(control)
        if len(control) != len(tlist):
            raise ValueError(
                "If control is an array, it must of the same length as tlist"
            )
        return control
    else:
        raise TypeError(
            "control must be either a callable func(t, args) or a numpy array"
        )


def extract_controls(objectives):
    """Extract a list of (unique) controls from the `objectives`.

    Two controls are the same if they are the same object, cf. Python's
    [`is` keyword](https://docs.python.org/3/reference/expressions.html#is), if
    they are the same method of the same object, or if they are equal strings.
    For a {class}`.ParameterizedAmplitude`, the control is the underlying
    {attr}`.ParameterizedAmplitude.control`.

    Arguments:

    - `objectives` (`list`): List of {class}`.Objective` instances

    Returns a list of the controls in `objectives`.

    See {func}`.extract_controls_mapping` for an example.
    """
    controls = []
    for i_obj, objective in enumerate(objectives):
        for i_ham, ham in enumerate(objective.H):
            if isinstance(ham, list):
                assert len(ham) == 2
                control = _get_control(ham[1])
                if _find_in_list(control, controls) < 0:
                    controls.append(control)
    return controls


def _control_indices_in_nested_list(nested_list, control):
    """Return the list of indices in `nested_list` that contain `control`.

    The `nested_list` is a QuTiP Hamiltonian.
    """
    result = []
    for i, item in enumerate(nested_list):
        if isinstance(item, list):
            assert len(item) == 2
            if _is_same_control(_get_control(item[1]), control):
                result.append(i)
    return result


def extract_controls_mapping(objectives, controls):
    """Extract a map of where `controls` are used in `objectives`.

    The result is a nested list where the first index relates to the
    `objectives`, the second index relates to the Hamiltonian (0) or the
    `c_ops` (1...), and the third index relates to the `controls`.

    Example:

    ```python
    >>> import qutip
    >>> import krotov
    >>> X, Y, Z = qutip.Qobj(), qutip.Qobj(), qutip.Qobj() # dummy Hams
    >>> u1, u2 = np.array([]), np.array([])                # dummy controls
    >>> psi0, psi_tgt = qutip.Qobj(), qutip.Qobj()         # dummy states

    >>> H1 = [X, [Y, u1], [Z, u1]]  # ham for first objective
    >>> H2 = [X, [Y, u2]]           # ham for second objective
    >>> c_ops = [[[X, u1]], [[Y, u2]]]
    >>> objectives = [
    ...     krotov.Objective(
    ...         initial_state=psi0,
    ...         target=psi_tgt,
    ...         H=H1,
    ...         c_ops=c_ops
    ...     ),
    ...     krotov.Objective(
    ...         initial_state=psi0,
    ...         target=psi_tgt,
    ...         H=H2,
    ...         c_ops=c_ops
    ...     )
    ... ]
    >>> controls = extract_controls(objectives)
    >>> assert controls == [u1, u2]

    >>> controls_mapping = extract_controls_mapping(objectives, controls)
    >>> controls_mapping
    [[[[1, 2], []], [[0], []], [[], [0]]], [[[], [1]], [[0], []], [[], [0]]]]

    ```

    The structure should be read as follows:

    - For the first objective (0), in the Hamiltonian (0), where is the first
      pulse (0) used? (answer: in `H1[1]` and `H1[2]`)

      ```python
      >>> controls_mapping[0][0][0]
      [1, 2]

      ```

    - For the second objective (1), in the second `c_ops` (2), where is the
      second pulse (1) used? (answer: in `c_ops[1][0]`)

      ```python
      >>> controls_mapping[1][2][1]
      [0]

      ```

    - For the second objective (1), in the Hamiltonian (0), where is the first
      pulse (0) used? (answer: nowhere)

      ```python
      >>> controls_mapping[1][0][0]
      []

      ```
    """
    controls_mapping = []
    for objective in objectives:
        controls_mapping.append([])
        controls_mapping[-1].append(
            [
                _control_indices_in_nested_list(objective.H, control)
                for control in controls
            ]
        )
        for c_op in objective.c_ops:
            controls_mapping[-1].append(
                [
                    _control_indices_in_nested_list(c_op, control)
                    for control in controls
                ]
            )
    return controls_mapping


def pulse_options_dict_to_list(pulse_options, controls):
    """Convert `pulse_options` into a list.

    Given a dict `pulse_options` that contains an options-dict for every
    control in `controls` (cf. {func}`.optimize_pulses`), return a list of the
    options-dicts in the same order as `controls`.

    Raises:

    - `ValueError`: If `pulse_options` does not contain all of the `controls`
    """
    logger = logging.getLogger('krotov')
    if len(pulse_options) > len(controls):
        logger.warning(
            "pulse_options contains extra elements that are not in `controls`"
        )
    pulse_options_list = []
    for control in controls:
        try:
            try:
                opts = pulse_options[control]
            except (TypeError, KeyError):
                # An array is not hashable. For a `qutip.Coefficient`, this
                # depends on the version of QuTiP.
                opts = pulse_options[id(control)]
            pulse_options_list.append(opts)
        except KeyError:
            msg = (
                "The control %s does not have any associated pulse options. "
                "The key must be the control, or `id(control)` if the control "
                "is an array. For a ParameterizedAmplitude, use its `control` "
                "as the key" % str(control)
            )
            raise ValueError(msg)
    return pulse_options_list


def plug_in_pulse_values(H, pulses, mapping, time_index, conjugate=False):
    """Plug pulse values into `H`.

    Arguments:

    - `H` (`list`): Nested list for a QuTiP time-dependent operator
    - `pulses` (`list`): List of pulses in array format
    - `mapping` (`list`): Nested list: for each pulse, a list of indices in `H`
      where the pulse value should be inserted
    - `time_index` (`int`): Index of the value of each pulse that should be
      plugged in
    - `conjugate` (`bool`): If `True`, use conjugate complex pulse values

    Returns a list with the same structure as `H` that contains the same
    {class}`qutip.Qobj` operators as `H`, but where every time dependency is
    replaced by the value of the appropriate pulse at `time_index`. A
    {class}`.ParameterizedAmplitude` in `H` is replaced by the value of the
    physical amplitude.

    Example:

    ```python
    >>> X, Y, Z = 'X', 'Y', 'Z' # dummy Hams, these would normally be Qobjs
    >>> u1, u2 = [0, 10, 0], [0, 20, 0]
    >>> H = [X, [X, u1], [Y, u1], [Z, u2]]
    >>> pulses = [u1, u2]
    >>> mapping = [[1, 2], [3]]  # u1 is in H[1] and H[2], u2 is in H[3]
    >>> plug_in_pulse_values(H, pulses, mapping, time_index=1)
    ['X', ['X', 10], ['Y', 10], ['Z', 20]]

    ```

    :::{note}
    It is of no consequence whether `H` contains the `pulses`, as long as it
    has the right structure (including any {class}`.ParameterizedAmplitude`):

    ```python
    >>> H = [X, [X, None], [Y, None], [Z, None]]
    >>> plug_in_pulse_values(H, pulses, mapping, time_index=1)
    ['X', ['X', 10], ['Y', 10], ['Z', 20]]

    ```
    :::
    """
    H = _nested_list_shallow_copy(H)
    for pulse, pulse_mapping in zip(pulses, mapping):
        for i in pulse_mapping:
            value = pulse[time_index]
            parameterization = _get_parameterization(H[i][1])
            if parameterization is not None:
                value = parameterization.epsilon_of_u(value)
            H[i][1] = np.conjugate(value) if conjugate else value
    return H


def control_onto_interval(control):
    """Convert control on time grid to control on time grid intervals.

    Arguments:

    - `control` ({class}`numpy.ndarray`): Values of the control on the time
      grid

    Returns the pulse ({class}`numpy.ndarray`) defined on the intervals of the
    time grid.

    The value for the first and last interval will be identical to the values
    at `control[0]` and `control[-1]` to ensure proper boundary conditions. All
    other intervals are calculated such that the original values in `control`
    are the average of the interval-values before and after that point in time.

    The {func}`.pulse_onto_tlist` function calculates the inverse to this
    transformation.

    :::{note}
    For a callable `control`, call {func}`.discretize` first.
    :::
    """
    if isinstance(control, np.ndarray):
        assert len(control.shape) == 1  # must be 1D array
        pulse = np.zeros(len(control) - 1, dtype=control.dtype.type)
        pulse[0] = control[0]
        for i in range(1, len(control) - 1):
            pulse[i] = 2.0 * control[i] - pulse[i - 1]
        pulse[-1] = control[-1]
        return pulse
    else:
        raise ValueError(
            "Not implemented: control type %s" % control.__class__.__name__
        )


def pulse_onto_tlist(pulse):
    """Convert `pulse` from time-grid intervals to time-grid points.

    Arguments:

    - `pulse` ({class}`numpy.ndarray`): Values defined on the intervals of a
      time grid

    Returns the values ({class}`numpy.ndarray`) of the control defined directly
    on the time grid points. The size of the returned array is one greater than
    the size of `pulse`.

    This is the inverse of {func}`.control_onto_interval`.

    The first and last value are also the first and last value of the returned
    control field. For all other points, the value is the average of the input
    values before and after the point.
    """
    control = np.zeros(len(pulse) + 1, dtype=pulse.dtype.type)
    control[0] = pulse[0]
    for i in range(1, len(control) - 1):
        control[i] = 0.5 * (pulse[i - 1] + pulse[i])
    control[-1] = pulse[-1]
    return control
