"""Test of structural conversions"""

import logging
import warnings
from functools import partial

import numpy as np
import pytest
import qutip

import krotov
from krotov.conversions import (
    discretize,
    extract_controls,
    extract_controls_mapping,
    pulse_options_dict_to_list,
)
from krotov.shapes import qutip_callback


def test_conversion_control_pulse_inverse():
    """Test that `controls_onto_interval` and `pulses_onto_tlist` are
    inverses"""
    tlist = np.linspace(0, 10, 20)

    blackman = qutip_callback(krotov.shapes.blackman, t_start=0, t_stop=10)

    pulse_orig = krotov.conversions.control_onto_interval(
        discretize(blackman, tlist)
    )

    control = krotov.conversions.pulse_onto_tlist(pulse_orig)
    pulse = krotov.conversions.control_onto_interval(control)

    assert np.max(np.abs(pulse - pulse_orig)) < 1e-14


def test_discretize():
    """Test the `discretize` routine"""
    tlist = np.linspace(0, 10, 20)

    control = partial(krotov.shapes.blackman, t_start=0, t_stop=10)
    with pytest.raises(TypeError):
        discretize(control, tlist)

    with pytest.raises(TypeError):
        discretize('sin(t)', tlist)

    control = qutip_callback(krotov.shapes.blackman, t_start=0, t_stop=10)

    with pytest.raises(ValueError):
        discretize(np.array([control(t, None) for t in tlist[:-1]]), tlist)

    control_array = discretize(control, tlist)
    assert len(control_array) == len(tlist)
    assert abs(control_array[0]) < 1e-15
    assert abs(control_array[-1]) < 1e-15

    control = np.array([control(t, None) for t in tlist])
    assert np.max(np.abs((control - control_array))) < 1e-15

    control_array2 = discretize(control, tlist)
    assert np.max(np.abs((control_array2 - control_array))) < 1e-15


def test_discretize_keeps_warning_filters():
    """Test that discarding an imaginary part is an exception in `discretize`,
    but not in any code that runs later."""
    tlist = np.linspace(0, 1, 11)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        discretize(lambda t, args: 0.5, tlist)
        discretize(np.zeros(11), tlist)
        for control in (
            np.full(11, 0.5j),
            lambda t, args: np.complex128(1j),
            lambda t, args: np.array([1j * t]).astype(float)[0],
        ):
            with pytest.raises(np.exceptions.ComplexWarning):
                discretize(control, tlist)
        assert len(caught) == 0
        np.array([1j]).astype(float)
        assert len(caught) == 1
        assert caught[0].category is np.exceptions.ComplexWarning


def test_discretize_reused_array():
    """Test a control that returns the same array for every point in time."""
    buffer = np.zeros(())

    def control(t, args):
        buffer[...] = t
        return buffer

    tlist = np.linspace(0, 1, 11)
    assert np.all(discretize(control, tlist) == tlist)


def test_discretization_as_float():
    """Test that a control function that returns an int still gets discretized
    as a float (#41)"""
    H = [qutip.Qobj(), [qutip.Qobj(), lambda t, args: 0]]
    u = H[1][1]
    objectives = [
        krotov.Objective(initial_state=qutip.Qobj(), target=None, H=H)
    ]
    tlist = np.linspace(0, 10, 100)

    res = krotov.optimize._initialize_krotov_controls(
        objectives, {u: dict(lambda_a=1, update_shape=lambda t: 0)}, tlist
    )

    guess_controls = res[0]
    assert guess_controls[0].dtype == np.float64
    guess_pulses = res[1]
    assert guess_pulses[0].dtype == np.float64
    shape_arrays = res[4]
    assert shape_arrays[0].dtype == np.float64


def test_initialize_krotov_controls():
    """Check that pulses and controls are initialized while preserving the
    correct boundary conditions.

    This is the point that the section "Time Discretization Schemes" in the
    documentation is making.

    Tests the resolution of #20.
    """

    T = 10
    blackman = qutip_callback(krotov.shapes.blackman, t_start=0, t_stop=T)
    H = ['H0', ['H1', blackman]]
    tlist = np.linspace(0, T, 10)
    pulse_options = {blackman: dict(lambda_a=1.0, update_shape=1)}

    objectives = [
        krotov.Objective(initial_state=qutip.Qobj(), target=None, H=H)
    ]

    assert abs(blackman(0, None)) < 1e-15
    assert abs(blackman(T, None)) < 1e-15

    (
        guess_controls,
        guess_pulses,
        pulses_mapping,
        lambda_vals,
        shape_arrays,
    ) = krotov.optimize._initialize_krotov_controls(
        objectives, pulse_options, tlist
    )

    assert isinstance(guess_controls[0], np.ndarray)
    assert len(guess_controls[0]) == len(tlist)
    assert abs(guess_controls[0][0]) < 1e-15
    assert abs(guess_controls[0][-1]) < 1e-15

    assert isinstance(guess_pulses[0], np.ndarray)
    assert len(guess_pulses[0]) == len(tlist) - 1
    assert abs(guess_pulses[0][0]) < 1e-15
    assert abs(guess_pulses[0][-1]) < 1e-15

    assert len(pulse_options) == 1

    assert len(pulses_mapping) == 1
    assert len(pulses_mapping[0]) == 1
    assert len(pulses_mapping[0][0]) == 1
    assert len(pulses_mapping[0][0][0]) == 1
    assert pulses_mapping[0][0][0][0] == 1

    assert len(lambda_vals) == 1
    assert lambda_vals[0] == 1.0

    assert len(shape_arrays) == 1
    assert isinstance(shape_arrays[0], np.ndarray)
    assert len(shape_arrays[0]) == len(tlist) - 1


def test_extract_controls_with_arrays():
    """Test extract_controls for controls that are numpy arrays"""
    X, Y, Z = qutip.Qobj(), qutip.Qobj(), qutip.Qobj()  # dummy Hamiltonians
    u1, u2 = np.array([]), np.array([])  # dummy controls
    psi0, psi_tgt = qutip.Qobj(), qutip.Qobj()  # dummy states

    assert X is not Y
    assert Y is not Z
    assert u1 is not u2
    assert psi0 is not psi_tgt

    H1 = [X, [Y, u1], [Z, u2]]  # ham for first objective
    H2 = [X, [Y, u2]]  # ham for second objective
    objectives = [
        krotov.Objective(initial_state=psi0, target=psi_tgt, H=H1),
        krotov.Objective(initial_state=psi0, target=psi_tgt, H=H2),
    ]

    controls = extract_controls(objectives)
    control_map = extract_controls_mapping(objectives, controls)

    assert controls == [u1, u2]
    assert control_map[0] == [[[1], [2]]]
    assert control_map[1] == [[[], [1]]]


def test_extract_controls():
    """Check that we can extract a list of controls from a list of
    objectives"""

    # dummy objects
    X = qutip.Qobj()
    Y = qutip.Qobj()
    f = lambda t: 0
    g = lambda t: 0
    h = lambda t: 0
    d = lambda t: 0

    # all of these dummy objects should be distinguishable
    assert f is not g
    assert g is not h
    assert h is not d
    assert X is not Y

    H1 = [X, [X, f], [X, g]]
    H2 = [X, [X, f], [X, h]]
    H3 = [X, [X, d], X]

    # check same Hamiltonian occuring in multiple objectives
    objectives = [
        krotov.Objective(initial_state=X, target=Y, H=H1),
        krotov.Objective(initial_state=Y, target=X, H=H1),
    ]
    controls = extract_controls(objectives)
    maps = extract_controls_mapping(objectives, controls)
    assert len(controls) == 2
    assert f in controls
    assert g in controls
    assert len(maps) == len(objectives)
    assert maps == [[[[1], [2]]], [[[1], [2]]]]

    # check same control occuring in multiple Hamiltonians
    objectives = [
        krotov.Objective(initial_state=X, target=Y, H=H1),
        krotov.Objective(initial_state=Y, target=X, H=H2),
        krotov.Objective(initial_state=Y, target=X, H=H3),
    ]
    controls = extract_controls(objectives)
    assert len(controls) == 4
    for c in (f, g, h, d):
        assert c in controls
    maps = extract_controls_mapping(objectives, controls)
    assert maps[0] == [[[1], [2], [], []]]
    assert maps[1] == [[[1], [], [2], []]]
    assert maps[2] == [[[], [], [], [1]]]


def test_pulse_options_dict_to_list(caplog):
    """Test conversion of pulse_options"""

    u1, u2, u3 = np.array([]), np.array([]), np.array([])  # dummy controls
    controls = [u1, u2]

    assert u1 is not u2
    assert u2 is not u3

    pulse_options = {
        id(u1): dict(lambda_a=1.0, update_shape=1),
        id(u2): dict(lambda_a=2.0, update_shape=1),
    }

    pulse_options_list = pulse_options_dict_to_list(pulse_options, controls)
    assert len(pulse_options_list) == 2
    assert pulse_options_list[0] == pulse_options[id(u1)]
    assert pulse_options_list[1] == pulse_options[id(u2)]

    # check error for missing pulse options
    pulse_options = {id(u1): dict(lambda_a=1.0, update_shape=1)}
    with pytest.raises(ValueError) as exc_info:
        pulse_options_dict_to_list(pulse_options, controls)
    assert 'does not have any associated pulse options' in str(exc_info.value)

    # check warning message for extra pulse options
    pulse_options = {
        id(u1): dict(lambda_a=1.0, update_shape=1),
        id(u2): dict(lambda_a=1.0, update_shape=1),
        id(u3): dict(lambda_a=1.0, update_shape=1),
    }
    with caplog.at_level(logging.WARNING):
        pulse_options_dict_to_list(pulse_options, controls)
    assert 'extra elements' in caplog.text


def test_control_tlist_calculation():
    """Test calculation of tlist_midpoints for non-equidistant time grid"""
    tlist = np.array([0, 1.0, 2.0, 2.2])
    midpoints = krotov.conversions._tlist_midpoints(tlist)
    assert len(midpoints) == len(tlist) - 1
    assert midpoints[0] == 0.5
    assert midpoints[1] == 1.5
    assert midpoints[2] == 2.1


def _passthrough(func):
    """Decorator that hides the signature of `func`."""

    def wrapper(*args, **kwargs):
        return func(*args, **kwargs)

    return wrapper


@pytest.mark.parametrize(
    'control',
    [
        lambda t, args: args['E0'] * t,
        lambda t, args, E1=1.0: args['E0'] * E1 * t,
        lambda t, params, E1=1.0: params['E0'] * E1 * t,
        partial(lambda t, args, E1: args['E0'] * E1 * t, E1=1.0),
        lambda *args: args[1]['E0'] * args[0],
        _passthrough(lambda t, args: args['E0'] * t),
        np.vectorize(lambda t, args: args['E0'] * t),
        lambda t, params: params['E0'] * t,
        lambda t, E0: E0 * t,
        lambda t, **kwargs: kwargs['E0'] * t,
        lambda t, E0=0.0, E1=1.0: E0 * E1 * t,
        partial(lambda t, E0, E1: E0 * E1 * t, E1=1.0),
        'E0 * t',
        qutip.coefficient('E0 * t', args={'E0': 1.0}),
    ],
)
def test_control_signatures(control):
    """Test that controls can have the signature `f(t, args)`, or receive the
    parameters as separate keyword arguments."""
    args = {'E0': 2.0, 'other': 3.0}  # "other" may be for another control
    assert krotov.conversions._bind_args(control, args)(1.5) == 3.0

    H = [qutip.sigmaz(), [qutip.sigmax(), control]]
    tlist = np.linspace(0, 1, 11)
    obj = krotov.Objective(
        initial_state=qutip.basis(2, 0), target=qutip.basis(2, 1), H=H
    )
    H_const = [qutip.sigmaz(), [qutip.sigmax(), 2.0 * tlist]]
    obj_array = krotov.Objective(
        initial_state=obj.initial_state, target=obj.target, H=H_const
    )
    psi = obj.propagate(
        tlist, propagator=krotov.propagators.expm, args=args
    ).states[-1]
    psi_expected = obj_array.propagate(
        tlist, propagator=krotov.propagators.expm
    ).states[-1]
    assert (psi - psi_expected).norm() < 1e-12
    psi = obj.mesolve(tlist, args=args).states[-1]
    assert abs(abs(psi.overlap(psi_expected)) - 1) < 1e-3


def test_bind_args_no_args():
    """Test controls that do not depend on any args."""
    _bind_args = krotov.conversions._bind_args
    assert _bind_args(lambda t: 2 * t, None)(1.0) == 2.0
    assert _bind_args(lambda t, args: args, None)(1.0) is None
    assert _bind_args(lambda t, args=None: args, None)(1.0) is None
    assert _bind_args(lambda t, E0=3.0: E0, None)(1.0) == 3.0
    array = np.zeros(3)
    assert _bind_args(array, None) is array


@pytest.mark.parametrize('use_method', [False, True])
def test_extract_controls_mixed(use_method):
    """Test that a control function is recognized in several terms, if there
    are also arrays, or if it is the method of an object."""

    class Pulse:
        def eps(self, t, args):
            return 0.2

    pulse = Pulse()
    func = pulse.eps if use_method else (lambda t, args: 0.2)
    array = np.zeros(11)
    X, Y, Z = qutip.sigmax(), qutip.sigmay(), qutip.sigmaz()
    # A method is a new object every time it is accessed
    func2 = pulse.eps if use_method else func
    assert (func2 is func) is (not use_method)
    objective = krotov.Objective(
        initial_state=qutip.basis(2, 0),
        target=qutip.basis(2, 1),
        H=[Z, [X, array], [X, func], [Y, func2], [Y, array]],
    )
    controls = extract_controls([objective])
    assert len(controls) == 2
    assert controls[0] is array
    assert controls[1] is func
    mapping = extract_controls_mapping([objective], controls)
    assert mapping == [[[[1, 4], [2, 3]]]]


@pytest.mark.parametrize('kind', ['callable', 'method', 'list', 'array'])
def test_extract_controls_equal(kind):
    """Test that two controls with the same values are independent, even if
    they compare as equal."""

    class Pulse:
        def __call__(self, t, args):
            return 0.2

        def __eq__(self, other):  # like a `dataclass`
            return isinstance(other, Pulse)

    if kind == 'callable':
        controls = [Pulse(), Pulse()]
        assert controls[0] == controls[1]
    elif kind == 'method':
        controls = [Pulse().__call__, Pulse().__call__]
    elif kind == 'list':
        controls = [[0.2] * 11, [0.2] * 11]
    else:
        controls = [np.full(11, 0.2), np.full(11, 0.2)]
    X, Y, Z = qutip.sigmax(), qutip.sigmay(), qutip.sigmaz()
    objective = krotov.Objective(
        initial_state=qutip.basis(2, 0),
        target=qutip.basis(2, 1),
        H=[Z, [X, controls[0]], [Y, controls[1]]],
    )
    result = extract_controls([objective])
    assert len(result) == 2
    assert all(a is b for (a, b) in zip(result, controls))
    mapping = extract_controls_mapping([objective], result)
    assert mapping == [[[[1], [2]]]]


def test_extract_controls_strings():
    """Test that equal strings are the same control, whether or not they are
    the same Python object."""
    eps = '0.2 * sin(t)'
    eps2 = ''.join(['0.2 * ', 'sin(t)'])
    assert eps2 == eps and eps2 is not eps
    X, Y, Z = qutip.sigmax(), qutip.sigmay(), qutip.sigmaz()
    array = np.zeros(11)
    objectives = [
        krotov.Objective(
            initial_state=qutip.basis(2, 0), target=qutip.basis(2, 1), H=H
        )
        for H in (
            [Z, [X, array], [X, eps], [Y, eps2]],
            [Z, [X, eps2], [Y, '0.2 * cos(t)']],
        )
    ]
    controls = extract_controls(objectives)
    assert len(controls) == 3
    assert controls[0] is array
    assert controls[1:] == [eps, '0.2 * cos(t)']
    mapping = extract_controls_mapping(objectives, controls)
    assert mapping == [[[[1], [2, 3], []]], [[[], [1], [2]]]]


def test_bind_args_coefficient():
    """Test the evaluation of strings and `Coefficient` objects."""
    _bind_args = krotov.conversions._bind_args
    args = {'E0': 2.0, 'other': 3.0}  # "other" may be for another control
    for control in (
        'E0 * t',
        qutip.coefficient('E0 * t', args={'E0': 1.0}),
        qutip.coefficient(lambda t, E0: E0 * t, args={'E0': 1.0}),
    ):
        assert _bind_args(control, args)(1.5) == 3.0
    coeff = qutip.coefficient('E0 * t', args={'E0': 1.0})
    assert _bind_args(coeff, None)(1.5) == 1.5  # keep the original args
    _bind_args(coeff, args)
    assert coeff(1.5) == 1.5  # not modified
    tlist = np.linspace(0, 1, 11)
    coeff = qutip.coefficient(2 * tlist, tlist=tlist)
    values = discretize(_bind_args(coeff, None), tlist, args=())
    assert values.dtype == np.float64
    assert np.max(np.abs(values - 2 * tlist)) < 1e-14


@pytest.mark.parametrize('via_midpoints', [False, True])
@pytest.mark.parametrize('scale', [1e-9, 1.0, 1e9])
def test_discretize_coefficient_rounding_errors(scale, via_midpoints):
    """Test that the imaginary part of a `Coefficient` is discarded if it is a
    rounding error.

    This emulates a string that QuTiP compiles with Cython, for which the value
    is the result of complex arithmetic.
    """
    tlist = np.linspace(0, 10, 101)

    def control(t):  # crosses zero at t = 2 and t = 8
        return scale * ((t - 5) ** 2 - 9)

    def discretize_with_error(error):
        coeff = qutip.coefficient(lambda t: control(t) + 1j * scale * error)
        return discretize(coeff, tlist, args=(), via_midpoints=via_midpoints)

    expected = discretize(control, tlist, args=(), via_midpoints=via_midpoints)
    values = discretize_with_error(1e-15)
    assert values.dtype == np.float64
    assert np.all(values == expected)
    # A small imaginary part that is not a rounding error is not discarded
    with pytest.raises((TypeError, np.exceptions.ComplexWarning)):
        discretize_with_error(1e-6)


def test_bind_args_invalid_string():
    """Test that the error for an invalid string contains the reason."""
    with pytest.raises(ValueError) as exc_info:
        krotov.conversions._bind_args('E0 * sin(t)', None)
    msg = str(exc_info.value)
    assert "Cannot evaluate the control 'E0 * sin(t)'" in msg
    assert "'E0' is not defined" in msg
