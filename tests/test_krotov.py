"""High-level tests for `krotov` package."""

import io
import logging
import os
from copy import deepcopy
from shutil import copyfile

import numpy as np
import pytest
import qutip
from packaging.version import parse as parse_version

import krotov


def test_valid_version():
    """Check that the package defines a valid __version__"""
    assert parse_version(krotov.__version__) >= parse_version("0.1.0")


def test_complex_control_rejection():
    """Test that complex controls are rejected"""
    H0 = qutip.Qobj(0.5 * np.diag([-1, 1]))
    H1 = qutip.Qobj(np.array([[1, 2], [3, 4]]))

    psi0 = qutip.Qobj(np.array([1, 0]))
    psi1 = qutip.Qobj(np.array([0, 1]))

    def eps0(t, args):
        return 0.2 * np.exp(1j * t)

    def S(t):
        """Shape function for the field update"""
        return krotov.shapes.flattop(
            t, t_start=0, t_stop=5, t_rise=0.3, t_fall=0.3, func='sinsq'
        )

    H = [H0, [H1, eps0]]

    objectives = [krotov.Objective(initial_state=psi0, target=psi1, H=H)]

    pulse_options = {H[1][1]: dict(lambda_a=5, update_shape=S)}

    tlist = np.linspace(0, 5, 500)

    with pytest.raises(ValueError) as exc_info:
        krotov.optimize_pulses(
            objectives,
            pulse_options,
            tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            iter_stop=0,
        )
    assert 'all controls must be real-valued' in str(exc_info.value)

    def S2(t):
        """Shape function for the field update"""
        return 2.0 * krotov.shapes.flattop(
            t, t_start=0, t_stop=5, t_rise=0.3, t_fall=0.3, func='sinsq'
        )


def test_reject_invalid_shapes():
    """Test that invalid control shapes are rejected"""
    H0 = qutip.Qobj(0.5 * np.diag([-1, 1]))
    H1 = qutip.Qobj(np.array([[1, 2], [3, 4]]))

    psi0 = qutip.Qobj(np.array([1, 0]))
    psi1 = qutip.Qobj(np.array([0, 1]))

    def eps0(t, args):
        return 0.2

    H = [H0, [H1, eps0]]

    objectives = [krotov.Objective(initial_state=psi0, target=psi1, H=H)]

    tlist = np.linspace(0, 5, 500)

    def S_complex(t):
        """Shape function for the field update"""
        return 1j * krotov.shapes.flattop(
            t, t_start=0, t_stop=5, t_rise=0.3, t_fall=0.3, func='sinsq'
        )

    def S_negative(t):
        """Shape function for the field update"""
        return -1 * krotov.shapes.flattop(
            t, t_start=0, t_stop=5, t_rise=0.3, t_fall=0.3, func='sinsq'
        )

    def S_large(t):
        """Shape function for the field update"""
        return 2 * krotov.shapes.flattop(
            t, t_start=0, t_stop=5, t_rise=0.3, t_fall=0.3, func='sinsq'
        )

    with pytest.raises(ValueError) as exc_info:
        pulse_options = {H[1][1]: dict(lambda_a=5, update_shape=S_complex)}
        krotov.optimize_pulses(
            objectives,
            pulse_options,
            tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            iter_stop=0,
        )
    assert 'must be real-valued' in str(exc_info.value)

    with pytest.raises(ValueError) as exc_info:
        pulse_options = {H[1][1]: dict(lambda_a=5, update_shape=S_negative)}
        krotov.optimize_pulses(
            objectives,
            pulse_options,
            tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            iter_stop=0,
        )
    assert 'must have values in the range [0, 1]' in str(exc_info.value)

    with pytest.raises(ValueError) as exc_info:
        pulse_options = {H[1][1]: dict(lambda_a=5, update_shape=S_large)}
        krotov.optimize_pulses(
            objectives,
            pulse_options,
            tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            iter_stop=0,
        )
    assert 'must have values in the range [0, 1]' in str(exc_info.value)


@pytest.fixture
def simple_state_to_state_system():
    """System from 01_example_simple_state_to_state.ipynb"""
    omega = 1.0
    ampl0 = 0.2

    H0 = -0.5 * omega * qutip.operators.sigmaz()
    H1 = qutip.operators.sigmax()
    eps0 = lambda t, args: ampl0
    H = [H0, [H1, eps0]]

    psi0 = qutip.ket('0')
    psi1 = qutip.ket('1')

    objectives = [krotov.Objective(initial_state=psi0, target=psi1, H=H)]

    def S(t):
        """Shape function for the field update"""
        return krotov.shapes.flattop(
            t, t_start=0, t_stop=5, t_rise=0.3, t_fall=0.3, func='sinsq'
        )

    pulse_options = {H[1][1]: dict(lambda_a=5, update_shape=S)}

    tlist = np.linspace(0, 5, 500)

    return objectives, pulse_options, tlist


@pytest.mark.parametrize('iter_stop', [0, -1])
def test_zero_iterations(iter_stop, simple_state_to_state_system):
    objectives, pulse_options, tlist = simple_state_to_state_system

    with io.StringIO() as log_fh:

        result = krotov.optimize_pulses(
            objectives,
            pulse_options=pulse_options,
            tlist=tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            store_all_pulses=True,
            info_hook=krotov.info_hooks.print_table(
                J_T=krotov.functionals.J_T_re, out=log_fh
            ),
            iter_stop=iter_stop,
            skip_initial_forward_propagation=True,
        )

        log = log_fh.getvalue()

    assert len(log.splitlines()) == 2
    assert result.message == 'Reached 0 iterations'
    assert len(result.guess_controls) == 1  # one control field
    assert len(result.guess_controls) == len(result.optimized_controls)
    assert len(result.guess_controls[0]) == len(result.tlist)
    assert len(result.optimized_controls[0]) == len(result.tlist)
    for c1, c2 in zip(result.guess_controls, result.optimized_controls):
        assert np.all(c1 == c2)
    for pulses_for_iteration in result.all_pulses:
        for pulse in pulses_for_iteration:
            # the pulses are defined on the *intervals* of tlist
            assert len(pulse) == len(result.tlist) - 1


def test_continue_optimization(
    simple_state_to_state_system, request, tmpdir, caplog
):
    """Big integration test for a simple optimization, with various
    uses of `continue_from`. This covers a lot of edge cases not covered by the
    example notebooks.
    """
    objectives, pulse_options, tlist = simple_state_to_state_system

    dumpfile = str(tmpdir.join("oct_result_{iter:03d}.dump"))
    logfile = str(tmpdir.join("oct.log"))
    testdir = os.path.splitext(request.module.__file__)[0]
    logfile_expected = os.path.join(testdir, 'oct.log')

    with open(logfile, 'w', encoding='utf8') as log_fh:

        # initial optimization
        with caplog.at_level(logging.WARNING):
            oct_result1 = krotov.optimize_pulses(
                objectives,
                pulse_options=pulse_options,
                tlist=tlist,
                propagator=krotov.propagators.expm,
                chi_constructor=krotov.functionals.chis_re,
                store_all_pulses=True,
                info_hook=krotov.info_hooks.print_table(
                    J_T=krotov.functionals.J_T_re, out=log_fh
                ),
                check_convergence=krotov.convergence.Or(
                    krotov.convergence.check_monotonic_error,
                    krotov.convergence.dump_result(dumpfile, every=2),
                ),
                iter_stop=3,
                skip_initial_forward_propagation=True,
                # not officially supported, but should work in this case
            )
        assert (
            "You should not use `skip_initial_forward_propagation`"
            in caplog.text
        )

        # fmt: off
        assert len(oct_result1.iters) == 4  # 0 ... 3
        assert len(oct_result1.iter_seconds) == 4
        assert len(oct_result1.info_vals) == 4
        assert len(oct_result1.all_pulses) == 4
        assert len(oct_result1.states) == 1
        assert len(oct_result1.guess_controls) == 1  # one control field
        assert len(oct_result1.guess_controls) == len(oct_result1.optimized_controls)
        assert len(oct_result1.guess_controls[0]) == len(oct_result1.tlist)
        assert len(oct_result1.optimized_controls[0]) == len(oct_result1.tlist)
        for pulses_for_iteration in oct_result1.all_pulses:
            for pulse in pulses_for_iteration:
                # the pulses are defined on the *intervals* of tlist
                assert len(pulse) == len(oct_result1.tlist) - 1
        assert "3 iterations" in oct_result1.message
        # fmt: on

        # repeating the same optimization only propagates the guess pulse
        # (we'll check this later while verifying the output of the log file)
        krotov.optimize_pulses(
            objectives,
            pulse_options=pulse_options,
            tlist=tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            store_all_pulses=True,
            info_hook=krotov.info_hooks.print_table(
                J_T=krotov.functionals.J_T_re, out=log_fh
            ),
            check_convergence=krotov.convergence.Or(
                krotov.convergence.check_monotonic_error,
                krotov.convergence.dump_result(dumpfile, every=2),
            ),
            continue_from=oct_result1,
            iter_stop=3,
        )

        # another 2 iterations
        oct_result2 = krotov.optimize_pulses(
            objectives,
            pulse_options=pulse_options,
            tlist=tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            store_all_pulses=True,
            info_hook=krotov.info_hooks.print_table(
                J_T=krotov.functionals.J_T_re, out=log_fh
            ),
            check_convergence=krotov.convergence.Or(
                krotov.convergence.check_monotonic_error,
                krotov.convergence.dump_result(dumpfile, every=2),
            ),
            continue_from=oct_result1,
            iter_stop=5,
        )

        assert len(oct_result2.iters) == 6  # 0 ... 5
        assert len(oct_result2.iter_seconds) == 6
        assert len(oct_result2.info_vals) == 6
        assert len(oct_result2.all_pulses) == 6
        assert len(oct_result2.states) == 1
        assert "5 iterations" in oct_result2.message

        # and 2 more (skipping initial propagation)
        oct_result3 = krotov.optimize_pulses(
            objectives,
            pulse_options=pulse_options,
            tlist=tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            store_all_pulses=True,
            info_hook=krotov.info_hooks.print_table(
                J_T=krotov.functionals.J_T_re, out=log_fh
            ),
            check_convergence=krotov.convergence.Or(
                krotov.convergence.check_monotonic_error,
                krotov.convergence.dump_result(dumpfile, every=2),
            ),
            continue_from=oct_result2,
            iter_stop=7,
            skip_initial_forward_propagation=True,
        )

        assert len(oct_result3.iters) == 8  # 0 ... 7
        assert len(oct_result3.iter_seconds) == 8
        assert len(oct_result3.info_vals) == 8
        assert len(oct_result3.all_pulses) == 8
        assert len(oct_result3.states) == 1
        assert "7 iterations" in oct_result3.message

        # no-op: already anough iterations
        oct_result4 = krotov.optimize_pulses(
            objectives,
            pulse_options=pulse_options,
            tlist=tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            store_all_pulses=True,
            info_hook=krotov.info_hooks.print_table(
                J_T=krotov.functionals.J_T_re, out=log_fh
            ),
            check_convergence=krotov.convergence.Or(
                krotov.convergence.check_monotonic_error,
                krotov.convergence.dump_result(dumpfile, every=2),
            ),
            continue_from=oct_result3,
            iter_stop=5,  # < 7  in oct_result3
            skip_initial_forward_propagation=True,
        )

        assert len(oct_result4.iters) == 8  # 0 ... 7
        assert len(oct_result4.iter_seconds) == 8
        assert len(oct_result4.info_vals) == 8
        assert len(oct_result4.all_pulses) == 8
        assert len(oct_result4.states) == 1
        assert "7 iterations" in oct_result4.message

        assert (
            oct_result4.start_local_time_str
            == oct_result3.start_local_time_str
        )
        assert oct_result4.iters == oct_result3.iters
        assert oct_result4.message == oct_result3.message

    # fmt: off
    # check the combined log file
    if not os.path.isfile(logfile_expected):
        copyfile(logfile, logfile_expected)
    with open(logfile, encoding='utf8') as fh1, open(logfile_expected, encoding='utf8') as fh2:
        for line1 in fh1:
            line2 = next(fh2)
            assert line1[:63] == line2[:63]
    # fmt: on

    # continue from an incomplete dump file

    with caplog.at_level(logging.WARNING):
        result = krotov.result.Result.load(
            str(tmpdir.join("oct_result_004.dump"))
        )
    assert 'Result.objectives contains control placeholders' in caplog.text
    with pytest.raises(ValueError) as exc_info:
        oct_result5 = krotov.optimize_pulses(
            objectives,
            pulse_options=pulse_options,
            tlist=tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            store_all_pulses=True,
            check_convergence=krotov.convergence.Or(
                krotov.convergence.check_monotonic_error,
                krotov.convergence.dump_result(dumpfile, every=2),
            ),
            continue_from=result,
            iter_stop=7,
            skip_initial_forward_propagation=True,
        )
    assert "objectives must remain unchanged" in str(exc_info.value)
    result = krotov.result.Result.load(
        str(tmpdir.join("oct_result_004.dump")), objectives=objectives
    )
    assert result.iters[-1] == 4
    oct_result5 = krotov.optimize_pulses(
        objectives,
        pulse_options=pulse_options,
        tlist=tlist,
        propagator=krotov.propagators.expm,
        chi_constructor=krotov.functionals.chis_re,
        store_all_pulses=True,
        info_hook=krotov.functionals.J_T_re,
        check_convergence=krotov.convergence.Or(
            krotov.convergence.check_monotonic_error,
            krotov.convergence.dump_result(dumpfile, every=2),
        ),
        continue_from=result,
        iter_stop=7,
        skip_initial_forward_propagation=True,
    )
    assert oct_result5.iters == oct_result3.iters
    assert len(oct_result5.iter_seconds) == 8
    assert len(oct_result5.info_vals) == 8
    assert len(oct_result5.all_pulses) == 8
    assert "7 iterations" in oct_result5.message
    Δ = np.max(
        np.abs(
            oct_result5.optimized_controls[-1]
            - oct_result3.optimized_controls[-1]
        )
    )
    assert Δ < 1e-10

    # broken continuation: different number of objectives
    result_with_extra_objective = deepcopy(result)
    result_with_extra_objective.objectives.append(
        deepcopy(result.objectives[0])
    )
    with pytest.raises(ValueError) as exc_info:
        krotov.optimize_pulses(
            objectives,
            pulse_options=pulse_options,
            tlist=tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            continue_from=result_with_extra_objective,
        )
    assert "number of objectives must be the same" in str(exc_info.value)

    # broken continuation: different value for store_all_pulses
    with pytest.raises(ValueError) as exc_info:
        krotov.optimize_pulses(
            objectives,
            pulse_options=pulse_options,
            tlist=tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            continue_from=result,
            store_all_pulses=False,
        )
    assert "store_all_pulses parameter cannot be changed" in str(
        exc_info.value
    )

    # broken continuation: different time units
    result_with_scaled_tlist = deepcopy(result)
    result_with_scaled_tlist.objectives = result.objectives
    result_with_scaled_tlist.tlist *= 2
    with pytest.raises(ValueError) as exc_info:
        krotov.optimize_pulses(
            objectives,
            pulse_options=pulse_options,
            tlist=tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            continue_from=result_with_scaled_tlist,
            store_all_pulses=True,
        )
    assert "same time grid" in str(exc_info.value)

    # broken continuation: changed nt
    result_with_changed_nt = deepcopy(result)
    result_with_changed_nt.objectives = result.objectives
    result_with_changed_nt.tlist = np.linspace(0, 5, 1000)
    with pytest.raises(ValueError) as exc_info:
        krotov.optimize_pulses(
            objectives,
            pulse_options=pulse_options,
            tlist=tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            continue_from=result_with_changed_nt,
            store_all_pulses=True,
        )
    assert "same time grid" in str(exc_info.value)

    # incongruent controls
    result_with_incongruent_pulse = deepcopy(result)
    result_with_incongruent_pulse.objectives = result.objectives
    result_with_incongruent_pulse.optimized_controls[0] = np.stack(
        [result.optimized_controls[0], result.optimized_controls[0]]
    ).flatten()
    with pytest.raises(ValueError) as exc_info:
        krotov.optimize_pulses(
            objectives,
            pulse_options=pulse_options,
            tlist=tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            continue_from=result_with_incongruent_pulse,
            store_all_pulses=True,
        )
    assert "optimized_controls and tlist are incongruent" in str(
        exc_info.value
    )

    # passing complete garbage to `continue_from`
    with pytest.raises(ValueError) as exc_info:
        krotov.optimize_pulses(
            objectives,
            pulse_options=pulse_options,
            tlist=tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            continue_from=result.objectives[0],
            store_all_pulses=True,
        )
    assert "only possible from a Result object" in str(exc_info.value)


@pytest.mark.parametrize('propagator', ['auto', krotov.propagators.expm])
def test_zero_chi_state(propagator, caplog):
    """Test an optimization where some or all of the states for the backward
    propagation are zero."""
    X, Z = qutip.sigmax(), qutip.sigmaz()
    psi0, psi1 = qutip.basis(2, 0), qutip.basis(2, 1)
    eps = lambda t, args: 0.0  # psi0 never leaves the orthogonal subspace
    orthogonal = krotov.Objective(
        initial_state=psi0, target=psi1, H=[Z, [X, eps]]
    )
    other = krotov.Objective(
        initial_state=(psi0 + 1j * psi1).unit(), target=psi0, H=[Z, [X, eps]]
    )

    def optimize(objectives):
        with caplog.at_level(logging.WARNING):
            return krotov.optimize_pulses(
                objectives,
                {eps: dict(lambda_a=1.0, update_shape=1)},
                np.linspace(0, 1, 11),
                propagator=propagator,
                chi_constructor=krotov.functionals.chis_ss,
                info_hook=krotov.functionals.J_T_ss,
                iter_stop=3,
            )

    result = optimize([orthogonal, other])
    assert np.all(np.isfinite(result.optimized_controls[0]))
    assert np.all(np.diff(result.info_vals) < 0)
    assert "cannot be updated" not in caplog.text
    result = optimize([orthogonal])
    assert np.all(result.optimized_controls[0] == 0.0)
    assert "cannot be updated" in caplog.text


@pytest.mark.parametrize('propagator', ['auto', krotov.propagators.expm])
@pytest.mark.parametrize('use_coefficient', [False, True])
def test_string_controls(use_coefficient, propagator, tmp_path):
    """Test that the optimization for a control that is a string or a
    `Coefficient` is the same as for the equivalent function."""
    tlist = np.linspace(0, 5, 51)
    ket0, ket1 = qutip.basis(2, 0), qutip.basis(2, 1)
    X, Y, Z = qutip.sigmax(), qutip.sigmay(), qutip.sigmaz()
    options = dict(lambda_a=5, update_shape=1, args={'E0': 0.2})

    def optimize(eps, key, eps_y=None, **kwargs):
        H = [-0.5 * Z, [X, eps], [Y, eps if eps_y is None else eps_y]]
        objective = krotov.Objective(initial_state=ket0, target=ket1, H=H)
        return krotov.optimize_pulses(
            [objective],
            pulse_options={key: options},
            tlist=tlist,
            propagator=propagator,
            chi_constructor=krotov.functionals.chis_ss,
            info_hook=lambda **kws: krotov.functionals.J_T_ss(**kws),
            **kwargs,
        )

    def func(t, E0):
        return E0 * np.sin(t) ** 2

    expected = optimize(func, func, iter_stop=3)
    assert expected.info_vals[-1] < 0.9 * expected.info_vals[0]

    if use_coefficient:
        eps = qutip.coefficient('E0 * sin(t)**2', args={'E0': 1.0})
        result = optimize(eps, id(eps), iter_stop=3)
    else:
        eps = 'E0 * sin(t)**2'
        eps_y = ''.join(['E0 * ', 'sin(t)**2'])
        assert eps_y is not eps
        result = optimize(eps, eps, eps_y, iter_stop=3)
    assert len(result.optimized_controls) == 1
    for name in ('guess_controls', 'optimized_controls'):
        control = getattr(result, name)[0]
        control_expected = getattr(expected, name)[0]
        assert np.max(np.abs(control - control_expected)) < 1e-12

    if not use_coefficient:
        # Unlike functions, strings are preserved in a dump file
        filename = str(tmp_path / 'result.dump')
        result.dump(filename)
        result = krotov.result.Result.load(filename)
        assert result.objectives[0].H[1][1] == eps
        result = optimize(eps, eps, continue_from=result, iter_stop=4)
        expected = optimize(func, func, iter_stop=4)
        delta = result.optimized_controls[0] - expected.optimized_controls[0]
        assert np.max(np.abs(delta)) < 1e-12


def test_complex_string_control_rejection():
    """Test that a string is rejected if it is not real-valued."""
    eps = '0.2 * exp(1j * t)'
    objective = krotov.Objective(
        initial_state=qutip.basis(2, 0),
        target=qutip.basis(2, 1),
        H=[qutip.sigmaz(), [qutip.sigmax(), eps]],
    )
    with pytest.raises(ValueError) as exc_info:
        krotov.optimize_pulses(
            [objective],
            pulse_options={eps: dict(lambda_a=5, update_shape=1)},
            tlist=np.linspace(0, 5, 51),
            propagator='auto',
            chi_constructor=krotov.functionals.chis_re,
            iter_stop=0,
        )
    assert 'all controls must be real-valued' in str(exc_info.value)


class _RaiseInIteration:
    """Propagator that raises an exception inside of the given iteration, in
    the middle of the forward propagation with the pulse update."""

    def __init__(self, iteration, nt, exc, cause=None):
        # Before `iteration`, there is the initial propagation, and a backward
        # and a forward propagation in every iteration.
        self.countdown = (2 * iteration) * (nt - 1) + nt // 2
        self.exc = exc
        self.cause = cause

    def __call__(self, *args, **kwargs):
        self.countdown -= 1
        if self.countdown == 0:
            if self.cause is None:
                raise self.exc  # unlike `from None`, keep the `__context__`
            raise self.exc from self.cause
        return krotov.propagators.expm(*args, **kwargs)

    def __deepcopy__(self, memo):
        return self


@pytest.fixture
def optimize(simple_state_to_state_system):
    """Function for running an optimization of a simple system."""
    objectives, pulse_options, _ = simple_state_to_state_system
    tlist = np.linspace(0, 5, 50)

    def _optimize(**kwargs):
        options = dict(
            pulse_options=pulse_options,
            tlist=tlist,
            propagator=krotov.propagators.expm,
            chi_constructor=krotov.functionals.chis_re,
            info_hook=lambda **args: args['iteration'],
            store_all_pulses=True,
        )
        options.update(kwargs)
        return krotov.optimize_pulses(objectives, **options)

    return _optimize


@pytest.mark.parametrize(
    'exc, cause',
    [
        (KeyboardInterrupt(), None),
        # like `scipy.integrate.ode`
        (ValueError("must not return a tuple"), KeyboardInterrupt()),
    ],
)
def test_interrupt(exc, cause, optimize, caplog):
    """Test that an interrupt in the middle of a pulse update returns the
    result of the last completed iteration, and that it can be continued."""
    expected = optimize(iter_stop=2)
    result = optimize(
        propagator=_RaiseInIteration(3, 50, exc, cause), iter_stop=5
    )
    assert "interrupted" in caplog.text
    assert result.end_local_time is not None
    assert result.iters == [0, 1, 2]
    _assert_same_result(result, expected)

    continued = optimize(continue_from=result, iter_stop=4)
    expected = optimize(iter_stop=4)
    assert continued.iters == [0, 1, 2, 3, 4]
    assert continued.message == "Reached 4 iterations"
    assert np.allclose(
        continued.optimized_controls, expected.optimized_controls
    )


def _assert_same_result(result, expected):
    """Check that an interrupted `result` is the same as the `expected` result
    of an optimization that was not interrupted."""
    n = len(expected.iters)
    assert result.message == "Interrupted by user"
    assert result.iters == expected.iters
    assert result.info_vals == expected.info_vals
    assert len(result.iter_seconds) == n
    assert np.array_equal(result.tau_vals, expected.tau_vals)
    assert np.array_equal(result.all_pulses, expected.all_pulses)
    assert len(result.all_pulses) == n
    assert np.array_equal(
        result.optimized_controls, expected.optimized_controls
    )
    assert result.states == expected.states


class _Sigma(krotov.second_order.Sigma):
    """Constant σ(t), optionally with an interrupt in `refresh`."""

    def __init__(self, interrupt_in=None):
        self.interrupt_in = interrupt_in

    def __call__(self, t):
        return -0.1

    def refresh(self, *, result, **kwargs):
        if result.iters[-1] == self.interrupt_in:
            raise KeyboardInterrupt


@pytest.mark.parametrize(
    'where, last_iter',
    [
        ('info_hook', 2),
        ('check_convergence', 3),
        ('refresh', 3),
    ],
)
@pytest.mark.parametrize('use_continue_from', [False, True])
def test_interrupt_in_callback(where, last_iter, use_continue_from, optimize):
    """Test an interrupt in iteration 3, outside of the propagation, for a
    second-order optimization with a stateful propagator."""

    def info_hook(**args):
        if where == 'info_hook' and args['iteration'] == 3:
            raise KeyboardInterrupt
        return args['iteration']

    def check_convergence(result):
        if where == 'check_convergence' and result.iters[-1] == 3:
            raise KeyboardInterrupt

    def _optimize(**kwargs):
        return optimize(propagator='auto', **kwargs)

    options = {}
    if use_continue_from:
        options['continue_from'] = _optimize(sigma=_Sigma(), iter_stop=1)
    expected = _optimize(sigma=_Sigma(), iter_stop=last_iter, **options)
    result = _optimize(
        sigma=_Sigma(3 if where == 'refresh' else None),
        info_hook=info_hook,
        check_convergence=check_convergence,
        **options,
    )
    _assert_same_result(result, expected)


@pytest.mark.parametrize('name', ['optimized_controls', 'states'])
def test_interrupt_while_updating_result(name, optimize, monkeypatch):
    """Test an interrupt when some of the attributes of the result are already
    updated for the current iteration."""
    expected = optimize(iter_stop=2)

    class _Result(krotov.result.Result):
        def __setattr__(self, key, value):
            if key == name and self.iters[-1:] == [3] and not self._raised:
                self.__dict__['_raised'] = True
                raise KeyboardInterrupt
            super().__setattr__(key, value)

        _raised = False

    monkeypatch.setattr(krotov.optimize, 'Result', _Result)
    result = optimize()
    assert result._raised
    _assert_same_result(result, expected)


@pytest.mark.parametrize(
    'exc, cause',
    [
        (KeyboardInterrupt(), None),
        (ValueError("must not return a tuple"), KeyboardInterrupt()),
    ],
)
def test_interrupt_without_result(exc, cause, optimize):
    """Test that an interrupt in the initial propagation is raised."""
    with pytest.raises(KeyboardInterrupt):
        optimize(propagator=_RaiseInIteration(0, 50, exc, cause))


def test_exception_is_not_interrupt(optimize):
    """Test that other exceptions are raised, including when the optimization
    runs while a `KeyboardInterrupt` is being handled."""
    with pytest.raises(ValueError, match="invalid"):
        optimize(propagator=_RaiseInIteration(2, 50, ValueError("invalid")))
    try:
        raise KeyboardInterrupt
    except KeyboardInterrupt:
        with pytest.raises(ValueError, match="invalid"):
            optimize(
                propagator=_RaiseInIteration(2, 50, ValueError("invalid"))
            )


def test_exception_while_handling_interrupt(optimize):
    """Test that an error is raised if it occurs in user code that handles an
    interrupt."""

    def info_hook(**args):
        if args['iteration'] == 2:
            try:
                raise KeyboardInterrupt
            except KeyboardInterrupt:
                raise OSError("cannot write file")

    with pytest.raises(OSError, match="cannot write file"):
        optimize(info_hook=info_hook)


def test_circular_exception_chain(optimize):
    """Test that an exception that is its own cause is raised."""
    exc = ValueError("invalid")
    with pytest.raises(ValueError, match="invalid"):
        optimize(propagator=_RaiseInIteration(2, 50, exc, cause=exc))


@pytest.mark.parametrize('iteration', [0, 2])
@pytest.mark.parametrize('exc', [KeyboardInterrupt(), ValueError("invalid")])
def test_restore_thread_limits(iteration, exc, optimize, monkeypatch):
    """Test that the thread limits are removed after an exception."""
    limits = []

    class _ThreadpoolLimits:
        def __init__(self, limits):
            self.limits = limits
            self.active = True

        def unregister(self):
            self.active = False

    def threadpool_limits(**kwargs):
        limits.append(_ThreadpoolLimits(**kwargs))
        return limits[-1]

    monkeypatch.setattr(
        krotov.optimize.threadpoolctl, 'threadpool_limits', threadpool_limits
    )
    try:
        optimize(
            propagator=_RaiseInIteration(iteration, 50, exc),
            limit_thread_pool=True,
        )
    except (KeyboardInterrupt, ValueError):
        pass
    assert [limit.active for limit in limits] == [False]
