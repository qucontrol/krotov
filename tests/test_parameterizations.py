"""Tests for krotov.parameterizations"""

import copy
import pickle
from dataclasses import dataclass
from functools import partial

import numpy as np
import pytest
import qutip
from scipy.linalg import expm

import krotov
from krotov.conversions import (
    control_onto_interval,
    discretize,
    extract_controls,
    extract_controls_mapping,
    plug_in_pulse_values,
    pulse_onto_tlist,
)
from krotov.parameterizations import (
    LogisticParameterization,
    LogisticSqParameterization,
    ParameterizedAmplitude,
    PulseParameterization,
    SquareParameterization,
    TanhParameterization,
    TanhSqParameterization,
)

T = 5.0
SZ, SX = qutip.sigmaz(), qutip.sigmax()

PARAMETERIZATIONS = [  # with the lower and upper limits
    (SquareParameterization(), 0.0, np.inf),
    (TanhParameterization(-0.5, 0.7), -0.5, 0.7),
    (TanhSqParameterization(0.7), 0.0, 0.7),
    (LogisticParameterization(-0.5, 0.7, k=3.0), -0.5, 0.7),
    (LogisticSqParameterization(0.7, k=3.0), 0.0, 0.7),
]
ids = [type(p[0]).__name__ for p in PARAMETERIZATIONS]
each_parameterization = pytest.mark.parametrize(
    'parameterization, eps_min, eps_max', PARAMETERIZATIONS, ids=ids
)


def S(t):
    return krotov.shapes.flattop(t, 0, T, t_rise=0.5, func='blackman')


def guess(t, args):
    return 0.2 * S(t)


def objective(*terms, rho=False, c_ops=None):
    """State-to-state transfer under `H₀` and the given `terms`"""
    psi0, psi1 = qutip.basis(2, 0), qutip.basis(2, 1)
    if rho:
        psi0, psi1 = psi0.proj(), psi1.proj()
    return krotov.Objective(
        initial_state=psi0,
        target=psi1,
        H=[-0.5 * SZ, *[list(term) for term in terms]],
        c_ops=c_ops,
    )


def J_T_re(fw_states_T, objectives, **_):
    overlaps = [
        krotov.second_order._overlap(obj.target, state)
        for (obj, state) in zip(objectives, fw_states_T)
    ]
    return 1 - np.mean(np.real(overlaps))


def optimize(objectives, control, *, propagator='auto', lambda_a=1.0, **kw):
    kwargs = dict(
        tlist=np.linspace(0, T, 101),
        chi_constructor=krotov.functionals.chis_re,
        info_hook=lambda **args: J_T_re(**args),
        iter_stop=5,
    )
    kwargs.update(kw)
    key = id(control) if isinstance(control, np.ndarray) else control
    options = dict(lambda_a=lambda_a, update_shape=S)
    return krotov.optimize_pulses(
        objectives, {key: options}, propagator=propagator, **kwargs
    )


# The functions ϵ(u)


@each_parameterization
def test_derivative(parameterization, eps_min, eps_max):
    """The derivative matches a finite difference"""
    u = np.linspace(-3, 3, 50)
    h = 1e-5
    f = parameterization.epsilon_of_u
    expected = (f(u + h) - f(u - h)) / (2 * h)
    np.testing.assert_allclose(
        parameterization.derivative(u), expected, atol=1e-8
    )
    for i in [0, 10, 49]:  # scalar
        assert np.ndim(parameterization.derivative(float(u[i]))) == 0
        assert parameterization.derivative(u[i]) == pytest.approx(
            expected[i], abs=1e-8
        )


@each_parameterization
def test_range(parameterization, eps_min, eps_max):
    """The limits hold for any u, without numerical warnings"""
    u = np.array([-1e4, -400.0, -20.0, -1.0, 0.0, 0.3, 19.0, 400.0, 1e4])
    with np.errstate(all='raise', under='ignore'):
        epsilon = parameterization.epsilon_of_u(u)
        assert np.all(np.isfinite(parameterization.derivative(u)))
    assert np.all((eps_min <= epsilon) & (epsilon <= eps_max))


@each_parameterization
def test_u_of_epsilon(parameterization, eps_min, eps_max, recwarn):
    """u_of_epsilon is the inverse, and finite at the limits"""
    upper = min(eps_max, 2.0)
    epsilon = np.linspace(eps_min, upper, 20)
    u = parameterization.u_of_epsilon(epsilon)
    assert np.all(np.isfinite(u))
    np.testing.assert_allclose(
        parameterization.epsilon_of_u(u), epsilon, atol=1e-12
    )
    u_scalar = parameterization.u_of_epsilon(float(epsilon[3]))
    assert np.ndim(u_scalar) == 0
    assert u_scalar == pytest.approx(u[3])
    # a rounding error is not worth a warning
    assert np.isfinite(parameterization.u_of_epsilon(eps_min - 1e-17))
    assert len(recwarn) == 0
    with pytest.warns(UserWarning, match="clipped"):
        clipped = parameterization.u_of_epsilon(eps_min - 0.1)
    assert parameterization.epsilon_of_u(clipped) == pytest.approx(eps_min)


def test_logistic_formula():
    """The implementation via tanh matches the definition"""
    u = np.linspace(-3, 3, 7)
    logistic = 1 / (1 + np.exp(-3 * u))
    np.testing.assert_allclose(
        LogisticParameterization(-1, 2, k=3).epsilon_of_u(u), 3 * logistic - 1
    )
    np.testing.assert_allclose(
        LogisticSqParameterization(2, k=3).epsilon_of_u(u),
        2 * (2 * logistic - 1) ** 2,
        atol=1e-15,
    )


def test_invalid_parameters():
    for args in [(1, 1), (1, 0), (0, np.inf), (np.nan, 1)]:
        with pytest.raises(ValueError, match="limits"):
            TanhParameterization(*args)
        with pytest.raises(ValueError, match="limits"):
            LogisticParameterization(*args)
    for cls in [TanhSqParameterization, LogisticSqParameterization]:
        with pytest.raises(ValueError, match="limits"):
            cls(0.0)
    for k in [0, -1, np.inf]:
        with pytest.raises(ValueError, match="steepness"):
            LogisticParameterization(0, 1, k=k)
        with pytest.raises(ValueError, match="steepness"):
            LogisticSqParameterization(1, k=k)


@dataclass(frozen=True)
class Cubic(PulseParameterization):
    """Without the optional u_of_epsilon"""

    def epsilon_of_u(self, u):
        return u + u**3

    def derivative(self, u):
        return 1 + 3 * u**2


# ParameterizedAmplitude


def test_invalid_amplitude():
    ampl = ParameterizedAmplitude(guess, SquareParameterization())
    with pytest.raises(TypeError, match="must not be"):
        ParameterizedAmplitude(ampl, SquareParameterization())
    with pytest.raises(TypeError, match="PulseParameterization instance"):
        ParameterizedAmplitude(guess, SquareParameterization)
    with pytest.raises(TypeError, match="function or an array"):
        ParameterizedAmplitude.from_epsilon('t', SquareParameterization())
    with pytest.raises(NotImplementedError, match="Cubic"):
        ParameterizedAmplitude.from_epsilon(np.ones(3), Cubic())
    assert "SquareParameterization()" in repr(ampl)


@each_parameterization
def test_from_epsilon(parameterization, eps_min, eps_max):
    tlist = np.linspace(0, T, 50)
    ampl = ParameterizedAmplitude.from_epsilon(guess, parameterization)
    np.testing.assert_allclose(
        discretize(ampl, tlist), discretize(guess, tlist), atol=1e-12
    )
    # For an array, the values on the intervals are exact. This includes an
    # array that is not smooth, such as the result of an optimization
    rng = np.random.default_rng(1)
    pulse = 0.2 + 0.1 * rng.uniform(-1, 1, size=49)
    epsilon = pulse_onto_tlist(pulse)
    for array in [epsilon, list(epsilon)]:
        ampl = ParameterizedAmplitude.from_epsilon(array, parameterization)
        u = control_onto_interval(ampl.control)
        np.testing.assert_allclose(
            parameterization.epsilon_of_u(u), pulse, atol=1e-12
        )


@pytest.mark.parametrize(
    'func',
    [
        lambda t, args: args['E0'] * t,
        lambda t, E0: E0 * t,
        partial(lambda t, E0, a: a * E0 * t, a=1.0),
    ],
)
def test_from_epsilon_args(func):
    """The `args` work for any signature of the guess function"""
    tlist = np.linspace(0, T, 50)
    ampl = ParameterizedAmplitude.from_epsilon(func, SquareParameterization())
    obj = objective((SX, ampl))
    args = {'E0': 0.1}
    res = krotov.optimize_pulses(
        [obj],
        {ampl.control: dict(lambda_a=1, update_shape=S, args=args)},
        tlist,
        propagator='auto',
        chi_constructor=krotov.functionals.chis_re,
        iter_stop=0,
    )
    np.testing.assert_allclose(
        res.guess_controls[0] ** 2, 0.1 * tlist, atol=1e-2
    )
    psi = obj.propagate(tlist, propagator='auto', args=args).states[-1]
    psi2 = obj.mesolve(tlist, args=args).states[-1]
    assert abs(psi.overlap(psi2)) == pytest.approx(1, abs=1e-3)


# Conversions


def test_extract_and_plug_in():
    """Several amplitudes for the same control"""
    u1 = lambda t, args: 1.0
    u2 = np.ones(5)
    square = SquareParameterization()
    H = [
        SZ,
        [SX, ParameterizedAmplitude(u1, square)],
        [SZ, u1],
        [SX, ParameterizedAmplitude(u2, square)],
        [SZ, ParameterizedAmplitude(u1, Cubic())],
    ]
    c_ops = [[[SX, ParameterizedAmplitude(u2, square)]]]
    obj = objective(*H[1:], c_ops=c_ops)
    controls = extract_controls([obj])
    assert len(controls) == 2
    assert controls[0] is u1
    assert controls[1] is u2
    mapping = extract_controls_mapping([obj], controls)
    assert mapping == [[[[1, 2, 4], [3]], [[], [0]]]]
    pulses = [np.array([0.0, 2.0]), np.array([0.0, 3.0])]
    for conjugate in [True, False]:
        res = plug_in_pulse_values(
            obj.H, pulses, mapping[0][0], 1, conjugate=conjugate
        )
        assert [item[1] for item in res[1:]] == [4.0, 2.0, 9.0, 10.0]


def test_amplitude_as_pulse_options_key():
    ampl = ParameterizedAmplitude(guess, SquareParameterization())
    with pytest.raises(ValueError, match="use its `control` as the key"):
        optimize([objective((SX, ampl))], ampl)


# Optimization


def several_terms(u, **kwargs):
    """Objective with the control `u` in three terms"""
    return objective(
        (SX, ParameterizedAmplitude(u, TanhParameterization(-0.5, 1.0))),
        (0.3 * SZ, ParameterizedAmplitude(u, SquareParameterization())),
        (0.2 * SX, u),
        **kwargs,
    )


def hamiltonian_for_several_terms(u):
    """The Hamiltonian of `several_terms`, for a number `u`"""
    return (
        -0.5 * SZ + (0.25 + 0.75 * np.tanh(u) + 0.2 * u) * SX + 0.3 * u**2 * SZ
    )


@pytest.mark.parametrize('rho', [False, True], ids=['ket', 'rho'])
@pytest.mark.parametrize(
    'propagator', ['expm', krotov.propagators.expm], ids=['method', 'function']
)
def test_update_is_gradient(rho, propagator):
    """For a large λₐ, the update is proportional to the gradient ∂J_T/∂u"""
    tlist = np.linspace(0, T, 501)
    dt = tlist[1] - tlist[0]
    u = 0.3 + 0.2 * np.sin(tlist)
    c_ops = [np.sqrt(0.05) * qutip.sigmam()] if rho else []
    obj = several_terms(u, rho=rho)
    if rho:
        obj.H = krotov.objectives.liouvillian(obj.H, c_ops)
    lambda_a = 1e6
    res = optimize(
        [obj],
        u,
        lambda_a=lambda_a,
        tlist=tlist,
        propagator=propagator,
        store_all_pulses=True,
        iter_stop=1,
    )
    (pulse0,), (pulse1,) = res.all_pulses

    def J_T(pulse):
        vecs = [obj.initial_state, obj.target]
        if rho:
            vecs = [qutip.operator_to_vector(state) for state in vecs]
        state, target = [vec.full() for vec in vecs]
        for u_val in pulse:
            H = hamiltonian_for_several_terms(u_val)
            gen = qutip.liouvillian(H, c_ops) if rho else -1j * H
            state = expm(dt * gen.full()) @ state
        return 1 - np.real(np.vdot(target, state))

    assert J_T(pulse0) == pytest.approx(res.info_vals[0], abs=1e-8)
    for n in [100, 250, 400]:  # where S(t) = 1
        h = 1e-3
        plus, minus = pulse0.copy(), pulse0.copy()
        plus[n] += h
        minus[n] -= h
        gradient = (J_T(plus) - J_T(minus)) / (2 * h * dt)
        update = lambda_a * (pulse1[n] - pulse0[n])
        assert abs(gradient) > 1e-2
        # The boundary condition for `chis_re` is χ = target / 2
        assert update == pytest.approx(-gradient / 2, rel=3e-2)


@each_parameterization
def test_optimization(parameterization, eps_min, eps_max):
    """All propagators agree, J_T decreases, and the limits hold"""
    ampl = ParameterizedAmplitude.from_epsilon(guess, parameterization)
    objectives = [objective((SX, ampl))]
    tlist = np.linspace(0, T, 101)
    results = [
        optimize(
            objectives,
            ampl.control,
            propagator=propagator,
            lambda_a=1.0,
            iter_stop=5,
        )
        for propagator in ['expm', 'cheby', 'taylor', krotov.propagators.expm]
    ]
    res = results[0]
    for other in results[1:]:
        np.testing.assert_allclose(
            res.optimized_controls[0], other.optimized_controls[0], atol=1e-7
        )
    assert np.all(np.diff(res.info_vals) < 0)
    assert res.info_vals[-1] < 0.8 * res.info_vals[0]

    (obj,) = res.optimized_objectives
    ampl = obj.H[1][1]
    assert isinstance(ampl, ParameterizedAmplitude)
    assert ampl.control is res.optimized_controls[0]
    assert ampl.parameterization == parameterization
    epsilon = discretize(ampl, tlist)
    assert np.all((eps_min <= epsilon) & (epsilon <= eps_max))
    assert np.max(np.abs(epsilon - discretize(guess, tlist))) > 0.05
    # the amplitude in the `objectives` is unchanged
    assert callable(objectives[0].H[1][1].control)

    dynamics = obj.propagate(tlist, propagator='expm')
    assert J_T_re([dynamics.states[-1]], [obj]) == pytest.approx(
        res.info_vals[-1], abs=1e-6
    )
    dynamics = obj.mesolve(tlist)
    assert J_T_re([dynamics.states[-1]], [obj]) == pytest.approx(
        res.info_vals[-1], abs=1e-2
    )


def test_custom_mu_and_propagator():
    """Compare with a parameterization that is hidden from `krotov`, as
    suggested in #23."""
    u = lambda t, args: np.sqrt(0.2) * S(t)

    def propagator(
        H, state, dt, c_ops=None, backwards=False, initialize=False
    ):
        H = [H[0], [H[1][0], H[1][1] ** 2]]
        return krotov.propagators.expm(
            H, state, dt, c_ops, backwards, initialize
        )

    def mu(objectives, i_objective, pulses, mapping, i_pulse, time_index):
        return 2 * pulses[i_pulse][time_index] * SX

    expected = optimize([objective((SX, u))], u, propagator=propagator, mu=mu)
    ampl = ParameterizedAmplitude(u, SquareParameterization())
    res = optimize([objective((SX, ampl))], u)
    np.testing.assert_allclose(
        res.optimized_controls[0], expected.optimized_controls[0], atol=1e-10
    )


class ConstantSigma(krotov.second_order.Sigma):
    def __call__(self, t):
        return -0.5

    def refresh(self, **kwargs):
        pass


def test_second_order():
    u = lambda t, args: 0.3 * S(t)
    results = [
        optimize(
            [several_terms(u)], u, propagator=propagator, sigma=ConstantSigma()
        )
        for propagator in ['expm', krotov.propagators.expm]
    ]
    np.testing.assert_allclose(
        results[0].optimized_controls[0],
        results[1].optimized_controls[0],
        atol=1e-10,
    )


def test_liouvillian():
    """A Liouvillian is equivalent to a Hamiltonian with `c_ops`"""
    u = lambda t, args: 0.3 * S(t)
    c_ops = [np.sqrt(0.05) * qutip.sigmam()]
    obj1 = several_terms(u, rho=True, c_ops=c_ops)
    obj2 = several_terms(u, rho=True)
    obj2.H = krotov.objectives.liouvillian(obj2.H, c_ops)
    results = [
        optimize([obj], u, propagator=propagator, iter_stop=2)
        for (obj, propagator) in [
            (obj1, 'taylor'),
            (obj2, 'taylor'),
            (obj2, krotov.propagators.expm),
        ]
    ]
    for res in results[1:]:
        np.testing.assert_allclose(
            res.optimized_controls[0],
            results[0].optimized_controls[0],
            atol=1e-8,
        )


def test_multiple_objectives():
    """An ensemble, and gate objectives, share the control"""
    u = lambda t, args: 0.3 * S(t)
    obj = several_terms(u)
    H2 = copy.copy(obj).H
    H2[0] = -0.4 * SZ
    objectives = krotov.ensemble_objectives([obj], [H2])
    res1 = optimize(objectives, u)
    res2 = optimize(objectives, u, propagator=krotov.propagators.expm)
    assert len(res1.guess_controls) == 1
    np.testing.assert_allclose(
        res1.optimized_controls[0], res2.optimized_controls[0], atol=1e-10
    )
    objectives = krotov.gate_objectives(
        [qutip.basis(2, 0), qutip.basis(2, 1)], SX, obj.H
    )
    assert len(extract_controls(objectives)) == 1


@pytest.mark.parametrize('propagator', ['expm', krotov.propagators.expm])
def test_parallel_map(propagator):
    # For a propagator function, the objectives have to be pickled. This starts
    # new processes in every time step, so we can only use very few of them.
    n_points = 101 if propagator == 'expm' else 5
    kwargs = dict(
        tlist=np.linspace(0, T, n_points), iter_stop=1, propagator=propagator
    )
    u = ParameterizedAmplitude.from_epsilon(
        guess, TanhParameterization(-0.5, 0.5)
    ).control
    objectives = [several_terms(u), several_terms(u)]
    res1 = optimize(objectives, u, **kwargs)
    res2 = optimize(
        objectives,
        u,
        parallel_map=krotov.parallelization.parallel_map,
        **kwargs,
    )
    np.testing.assert_allclose(
        res1.optimized_controls[0], res2.optimized_controls[0], atol=1e-12
    )


@pytest.mark.parametrize('propagator', ['expm', krotov.propagators.expm])
def test_string_control(propagator):
    """The control u(t) can be a string or a qutip.Coefficient"""
    tlist = np.linspace(0, T, 101)
    string = 'sqrt(E0) * sin(pi * t / 5)'
    func = lambda t, E0: np.sqrt(E0) * np.sin(np.pi * t / 5)
    args = {'E0': 0.2}
    coeff = qutip.coefficient(string, args=args)
    results = []
    final_states = []
    for u in [func, string, coeff]:
        ampl = ParameterizedAmplitude(u, SquareParameterization())
        obj = objective((SX, ampl))
        final_states.append(obj.mesolve(tlist, args=args).states[-1])
        key = id(u) if u is coeff else u
        res = krotov.optimize_pulses(
            [obj],
            {key: dict(lambda_a=1, update_shape=S, args=args)},
            tlist,
            propagator=propagator,
            chi_constructor=krotov.functionals.chis_re,
            iter_stop=2,
        )
        results.append(res.optimized_controls[0])
    for control, state in zip(results[1:], final_states[1:]):
        np.testing.assert_allclose(control, results[0], atol=1e-10)
        assert abs(state.overlap(final_states[0])) == pytest.approx(1)


def test_mesolve_complex_control():
    coeff = qutip.coefficient(lambda t: 1j * t)
    ampl = ParameterizedAmplitude(coeff, SquareParameterization())
    with pytest.raises(ValueError, match="must be real-valued"):
        objective((SX, ampl)).mesolve(np.linspace(0, T, 11))


# Objectives and results


def test_copy_and_compare_objectives():
    u = np.linspace(0, 1, 11)
    obj = several_terms(u)
    assert copy.copy(obj) == obj
    clone = copy.deepcopy(obj)
    assert clone == obj
    # the terms still share a control
    (control,) = extract_controls([clone])
    assert control is not u
    clone.H[1][1].control[0] = 1.0
    assert clone != obj
    assert u[0] == 0.0
    other = copy.copy(obj)
    other.H[1][1] = ParameterizedAmplitude(u, TanhParameterization(-0.5, 2.0))
    assert other != obj


def test_summarize():
    u = lambda t, args: 1.0
    obj = several_terms(u)
    krotov.Objective.reset_symbol_counters()
    assert str(obj) == (
        "|Ψ₀(2)⟩ to |Ψ₁(2)⟩ via [H₀[2,2], [H₁[2,2], ϵ(u₁(t))], "
        "[H₂[2,2], ϵ(u₁(t))], [H₃[2,2], u₁(t)]]"
    )
    assert "[H1[2,2], eps(u1(t))]" in obj.summarize(use_unicode=False)


@pytest.mark.parametrize('as_array', [False, True])
def test_dump_and_continue(as_array, tmp_path, caplog):
    """The parameterization survives a dump, and the optimization can be
    continued from the loaded result"""
    u = lambda t, args: 0.3 * S(t)
    if as_array:
        u = discretize(u, np.linspace(0, T, 101), via_midpoints=True)
    objectives = [several_terms(u)]
    expected = optimize(objectives, u, iter_stop=4)
    filename = str(tmp_path / 'result.dump')
    optimize(objectives, u, iter_stop=2).dump(filename)

    res = krotov.result.Result.load(filename)
    assert ('placeholders' in caplog.text) is not as_array
    assert res.objectives[0].H[2][1].parameterization == (
        SquareParameterization()
    )
    (obj,) = res.optimized_objectives
    assert obj.H[1][1].control is res.optimized_controls[0]
    if not as_array:
        res = krotov.result.Result.load(filename, objectives=objectives)
    res = optimize(objectives, u, iter_stop=4, continue_from=res)
    assert res.iters == [0, 1, 2, 3, 4]
    np.testing.assert_allclose(
        res.optimized_controls[0], expected.optimized_controls[0], atol=1e-10
    )


def test_pickle_amplitude():
    ampl = ParameterizedAmplitude(np.ones(3), LogisticParameterization(0, 1))
    clone = pickle.loads(pickle.dumps(ampl))
    assert clone.parameterization == ampl.parameterization
    np.testing.assert_array_equal(clone.control, ampl.control)


def test_init_prop():
    """Propagation with the parameters modified between steps"""
    u = np.full(11, 0.5)
    propagator = krotov.propagators.init_prop(
        qutip.basis(2, 0), several_terms(u).H, np.linspace(0, 1, 11)
    )
    assert len(propagator.parameters) == 1
    propagator.parameters[0][3] = 0.9
    for n, u_val in [(0, 0.5), (3, 0.9)]:
        H = hamiltonian_for_several_terms(u_val)
        np.testing.assert_allclose(
            propagator.get_generator(n).toarray(), -1j * H.full(), atol=1e-14
        )


# Guess at the limits


@pytest.mark.parametrize('as_array', [False, True], ids=['func', 'array'])
@pytest.mark.parametrize('via_midpoints', [False, True])
@pytest.mark.parametrize(
    'parameterization, ampl0',
    [
        (SquareParameterization(), 0.2),
        (TanhParameterization(0, 0.5), 0.2),  # touches the lower limit
        (TanhParameterization(-0.5, 0.2), 0.2),  # touches the upper limit
        (TanhParameterization(0, 0.2), 0.2),  # touches both limits
        (TanhSqParameterization(0.2), 0.2),
        (LogisticParameterization(0, 0.5), 0.2),
        (LogisticSqParameterization(0.2), 0.2),
    ],
    ids=str,
)
def test_guess_at_limit(
    parameterization, ampl0, as_array, via_midpoints, recwarn
):
    """A guess that touches a limit results in the correct dynamics"""
    tlist = np.linspace(0, T, 501)
    epsilon = lambda t, args: ampl0 * S(t)
    expected = objective((SX, epsilon)).mesolve(tlist).states[-1]
    if as_array:
        epsilon = discretize(epsilon, tlist, via_midpoints=via_midpoints)
    ampl = ParameterizedAmplitude.from_epsilon(epsilon, parameterization)
    obj = objective((SX, ampl))
    res = optimize([obj], ampl.control, tlist=tlist, iter_stop=0)
    states = [
        res.states[0],
        obj.propagate(tlist, propagator='expm').states[-1],
        obj.propagate(tlist, propagator=krotov.propagators.expm).states[-1],
        obj.mesolve(tlist).states[-1],
    ]
    for state in states:
        assert (state - expected).norm() < 1e-3
    (opt_obj,) = res.optimized_objectives
    for values in [
        discretize(ampl, tlist),
        discretize(opt_obj.H[1][1], tlist),
    ]:
        np.testing.assert_allclose(
            values, [ampl0 * S(t) for t in tlist], atol=5e-3
        )
    assert not any("clipped" in str(w.message) for w in recwarn)


@pytest.mark.parametrize('propagator', ['expm', krotov.propagators.expm])
def test_propagate_non_uniform_grid(propagator):
    tlist = T * np.linspace(0, 1, 501) ** 2
    ampl = ParameterizedAmplitude.from_epsilon(
        guess, TanhParameterization(0, 0.5)
    )
    state, expected = [
        objective((SX, control)).propagate(tlist, propagator=propagator)
        for control in [ampl, guess]
    ]
    assert (state.states[-1] - expected.states[-1]).norm() < 1e-3


def test_guess_at_limit_optimization():
    """The optimization is the same for a function and for an array"""
    tlist = np.linspace(0, T, 501)
    results = []
    for epsilon in [guess, discretize(guess, tlist)]:
        ampl = ParameterizedAmplitude.from_epsilon(
            epsilon, TanhParameterization(0, 1)
        )
        res = optimize([objective((SX, ampl))], ampl.control, tlist=tlist)
        results.append(res.info_vals)
    assert results[0][-1] < 0.9 * results[0][0]
    np.testing.assert_allclose(results[0], results[1], atol=1e-2)


def test_from_epsilon_step_array():
    """The values of an array with discontinuities stay within its range"""
    tlist = np.linspace(0, T, 101)
    epsilon = np.where((tlist > 1) & (tlist < 4), 0.4, 0.1)
    ampl = ParameterizedAmplitude.from_epsilon(
        epsilon, TanhParameterization(0.1, 0.5)
    )
    pulse = ampl.parameterization.epsilon_of_u(
        control_onto_interval(ampl.control)
    )
    assert np.min(pulse) >= 0.1 - 1e-12
    assert np.max(pulse) <= 0.4 + 1e-12


# Invalid input, and properties of the control from `from_epsilon`


class Phase(PulseParameterization):
    def epsilon_of_u(self, u):
        return np.exp(1j * u)

    def derivative(self, u):
        return 1j * np.exp(1j * u)


@pytest.mark.parametrize('propagator', ['expm', krotov.propagators.expm])
def test_complex_parameterization(propagator):
    obj = objective((SX, ParameterizedAmplitude(guess, Phase())))
    with pytest.raises(ValueError, match="must be real-valued"):
        optimize([obj], guess, propagator=propagator)


def test_from_epsilon_complex():
    epsilon = np.array([0.1 + 0.3j, 0.2])
    with pytest.raises(ValueError, match="must be real-valued"):
        ParameterizedAmplitude.from_epsilon(epsilon, SquareParameterization())


def test_invalid_control():
    for control in [5.0, None]:
        with pytest.raises(TypeError, match="control must be"):
            ParameterizedAmplitude(control, SquareParameterization())
    ampl = ParameterizedAmplitude([0.1, 0.2], SquareParameterization())
    assert isinstance(ampl.control, np.ndarray)


def test_guess_as_pulse_options_key():
    """Using the guess for ϵ(t) as the key shows what the key must be"""
    ampl = ParameterizedAmplitude.from_epsilon(guess, SquareParameterization())
    with pytest.raises(ValueError, match="use its `control` as the key"):
        optimize([objective((SX, ampl))], guess)


def test_control_from_epsilon_is_like_function():
    ampl = ParameterizedAmplitude.from_epsilon(guess, SquareParameterization())
    obj = objective((SX, ampl))
    assert copy.deepcopy(obj) == obj
    assert copy.deepcopy(obj).H[1][1].control is ampl.control
    clone = pickle.loads(pickle.dumps(ampl))
    assert clone.control(1.0, None) == ampl.control(1.0, None)
    assert "u₁(t)" in obj.summarize(reset_symbol_counters=True)


def test_single_warning_for_function(recwarn):
    """Clipping a function does not show a warning for every time step"""
    ampl = ParameterizedAmplitude.from_epsilon(
        lambda t, args: np.sin(t), TanhParameterization(0, 0.5)
    )
    assert len(recwarn) == 0
    with pytest.warns(UserWarning, match="clipped") as record:
        discretize(ampl, np.linspace(0, T, 101))
    assert len({str(w.message) for w in record}) == 1


class Polynomial(PulseParameterization):
    """Parameterization with an array, and without an `__eq__`"""

    def __init__(self, coeffs):
        self.coeffs = np.array(coeffs)

    def epsilon_of_u(self, u):
        return np.polyval(self.coeffs, u)

    def derivative(self, u):
        return np.polyval(np.polyder(self.coeffs), u)


def test_parameterization_with_array():
    u = lambda t, args: 0.3 * S(t)

    def make_objective(*coeffs):
        return objective(
            (SX, ParameterizedAmplitude(u, Polynomial(coeffs))),
            (0.3 * SZ, ParameterizedAmplitude(u, Polynomial([1.0, 0.0, 0.0]))),
        )

    obj = make_objective(0.5, 1.0, 0.0)
    res1 = optimize([obj], u)
    res2 = optimize([obj], u, propagator=krotov.propagators.expm)
    np.testing.assert_allclose(
        res1.optimized_controls[0], res2.optimized_controls[0], atol=1e-10
    )
    assert make_objective(0.5, 1.0, 0.0) == obj
    assert make_objective(0.6, 1.0, 0.0) != obj
