"""Tests for `krotov.propagators`."""

import io
import pickle
from functools import partial

import numpy as np
import pytest
import qutip
import scipy.sparse.linalg
import threadpoolctl

import krotov


@pytest.mark.parametrize(
    # Without `reentrant`, the integrator reuses its history from before the
    # control value changed, so it is only exact for a constant control.
    'reentrant, slope',
    [(False, 0.0), (True, 0.1)],
)
@pytest.mark.parametrize('dtype', ['csr', 'dense'])
def test_density_matrix_ode_propagator(reentrant, slope, dtype):
    """Test that the DensityMatrixODEPropagator matches the exact dynamics."""
    a = qutip.destroy(5)
    L = krotov.objectives.liouvillian(
        [0.5 * a.dag() * a, [a + a.dag(), None]], [0.3 * a]
    )
    H = [L[0].to(dtype), [L[1][0].to(dtype), 0.1]]
    propagator = krotov.propagators.DensityMatrixODEPropagator(
        atol=1e-12, rtol=1e-10, reentrant=reentrant
    )
    rho = rho_expm = qutip.fock_dm(5, 1)
    for step in range(5):
        H[1][1] = 0.1 + slope * step
        rho = propagator(H, rho, 0.1, initialize=(step == 0))
        rho_expm = krotov.propagators.expm(H, rho_expm, 0.1)
    assert np.max(np.abs((rho - rho_expm).full())) < 1e-9


def test_expm_scans_libraries_once(monkeypatch):
    """Test that `expm` does not search for thread pools in every step."""
    scans = []
    load_libraries = threadpoolctl.ThreadpoolController._load_libraries

    def _load_libraries(self):
        scans.append(self)
        return load_libraries(self)

    monkeypatch.setattr(
        threadpoolctl.ThreadpoolController, '_load_libraries', _load_libraries
    )
    krotov.propagators._threadpool_controller.cache_clear()
    psi = qutip.basis(2, 0)
    for _ in range(3):
        psi = krotov.propagators.expm([qutip.sigmax()], psi, 0.1)
    assert abs(psi.norm() - 1) < 1e-12
    assert len(scans) == 1


def _system(kind, N=4):
    """Initial state, `H`, and `c_ops` for a driven oscillator."""
    a = qutip.destroy(N)
    H = [
        1.3 * a.dag() * a + 0.2 * a.dag() ** 2 * a**2,
        [a + a.dag(), lambda t, args: 0.7 * np.sin(t)],
        [1j * (a - a.dag()), lambda t, args: -0.4 * np.cos(t)],
    ]
    if kind == 'hermitian':
        return qutip.rand_ket(N, seed=1), H, []
    if kind == 'non-hermitian':
        H[0] = H[0] - 0.1j * a.dag() * a
        return qutip.rand_ket(N, seed=1), H, []
    rho = qutip.rand_dm(N, seed=1)
    if kind == 'density matrix':
        return rho, H, []
    if kind == 'c_ops':
        return rho, H, [0.2 * a]
    assert kind == 'liouvillian'
    return rho, krotov.objectives.liouvillian(H, [0.2 * a]), []


def _exact(state, H, c_ops, tlist, backward):
    """Propagate with a separate matrix exponential for each time step."""
    is_super = isinstance(H[0], qutip.Qobj) and H[0].issuper
    intervals = range(len(tlist) - 1)
    if backward:
        intervals = reversed(intervals)
    controls = [
        krotov.conversions.control_onto_interval(
            np.array([eps(t, {}) for t in tlist])
        )
        for (_, eps) in H[1:]
    ]
    for n in intervals:
        op = H[0] + sum(u[n] * H1 for (u, (H1, _)) in zip(controls, H[1:]))
        dt = tlist[n + 1] - tlist[n]
        if state.isket:
            state = ((1j if backward else -1j) * op * dt).expm() * state
        else:
            L = op if is_super else qutip.liouvillian(op, c_ops)
            if backward and not is_super:
                L = L.dag()
            state = (L * dt).expm()(state)
    return state


@pytest.mark.parametrize('backward', [False, True])
@pytest.mark.parametrize(
    'kind, method',
    [
        (kind, method)
        for kind in (
            'hermitian',
            'non-hermitian',
            'density matrix',
            'c_ops',
            'liouvillian',
        )
        for method in ('auto', 'cheby', 'taylor', 'expm', 'qutip')
        if (method != 'cheby' or kind == 'hermitian')
    ],
)
def test_init_prop(kind, method, backward):
    """Test all propagation methods against the exact dynamics, for a
    non-uniform time grid."""
    state, H, c_ops = _system(kind)
    tlist = np.linspace(0, 2, 21) ** 2
    options = dict(atol=1e-12, rtol=1e-10) if method == 'qutip' else {}
    propagator = krotov.propagators.init_prop(
        state,
        H,
        tlist,
        method=method,
        c_ops=c_ops,
        backward=backward,
        **options,
    )
    assert propagator.t == (tlist[-1] if backward else tlist[0])
    assert propagator.state == state
    steps = 0
    while propagator.prop_step() is not None:
        steps += 1
    assert steps == len(tlist) - 1
    assert propagator.t == (tlist[0] if backward else tlist[-1])
    result = propagator.state
    assert result.dims == state.dims
    expected = _exact(state, H, c_ops, tlist, backward)
    limit = 1e-7 if method == 'qutip' else 1e-10
    assert np.max(np.abs((result - expected).full())) < limit
    # Starting over gives the same result, also from a copy
    for prop in (propagator, pickle.loads(pickle.dumps(propagator))):
        prop.reinit_prop()
        assert prop.state == state
        while prop.prop_step() is not None:
            pass
        assert np.max(np.abs((prop.state - result).full())) < 1e-12


@pytest.mark.parametrize('method', ['cheby', 'taylor', 'expm', 'qutip'])
def test_prop_step_parameters(method):
    """Test that changing `parameters` takes effect in the next step."""
    tlist = np.linspace(0, 1, 11)
    H = [qutip.sigmaz(), [qutip.sigmax(), np.zeros(11)]]
    psi = qutip.basis(2, 0)
    options = dict(atol=1e-12, rtol=1e-10) if method == 'qutip' else {}
    propagator = krotov.propagators.init_prop(
        psi, H, tlist, method=method, **options
    )
    for n in range(10):
        propagator.parameters[0][n] = 0.5 * n
        U = (-1j * 0.1 * (qutip.sigmaz() + 0.5 * n * qutip.sigmax())).expm()
        psi = U * psi
        returned = propagator.prop_step()
        assert np.max(np.abs((returned - psi).full())) < 1e-8
    propagator.set_state(qutip.basis(2, 1))
    assert propagator.state == qutip.basis(2, 1)
    assert propagator.t == 1.0


def test_large_time_step():
    """Test the propagation methods if many matrix-vector products are
    required in every time step."""
    state, H, _ = _system('hermitian', N=12)
    tlist = np.linspace(0, 50, 6)
    expected = _exact(state, H, [], tlist, False)
    for method in ['cheby', 'taylor']:
        prop = krotov.propagators.init_prop(state, H, tlist, method=method)
        while prop.prop_step() is not None:
            pass
        assert np.max(np.abs((prop.state - expected).full())) < 1e-9


def test_large_system():
    """Test the propagation methods for a system where the spectral range is
    estimated without full diagonalization."""
    H0 = qutip.rand_herm(250, density=0.02, seed=1)
    H1 = qutip.rand_herm(250, density=0.02, seed=2)
    H = [H0, [H1, lambda t, args: np.sin(t)]]
    tlist = np.linspace(0, 2, 5)
    results = []
    for method in ['expm', 'cheby', 'taylor']:
        prop = krotov.propagators.init_prop(
            qutip.basis(250, 0), H, tlist, method=method
        )
        while prop.prop_step() is not None:
            pass
        results.append(prop.state.full())
    for result in results[1:]:
        assert np.max(np.abs(result - results[0])) < 1e-10


def _run(propagator):
    """Propagate to the end, and return the final state."""
    while propagator.prop_step() is not None:
        pass
    return propagator.state


def _max_diff(a, b):
    return np.max(np.abs((a - b).full()))


def _coupled_transmons(N=15):
    """Drift and control Hamiltonian. The drift conserves the number of
    excitations, so that the lowest eigenvalue is exactly zero."""
    a = qutip.tensor(qutip.destroy(N), qutip.qeye(N))
    b = qutip.tensor(qutip.qeye(N), qutip.destroy(N))
    H0 = 0.03 * (a.dag() * b + a * b.dag())
    for op, w, alpha in [(a, 27.5, -1.32), (b, 29.0, -1.35)]:
        H0 += w * op.dag() * op + 0.5 * alpha * op.dag() ** 2 * op**2
    return H0, a + a.dag()


@pytest.mark.parametrize('scale', [1.0, -1.0, 1e-9, 1e9])
def test_spectral_range(scale):
    """Test that the estimated spectral range encloses all eigenvalues, in
    particular if one of the limits is exactly zero."""
    qubits = [qutip.qeye(2)] * 7
    for op in [
        *_coupled_transmons(),
        qutip.tensor(qutip.fock_dm(2, 1), *qubits),
        qutip.tensor(qutip.sigmay(), *qubits),
        qutip.qeye(250),
        qutip.qzero(250),
        qutip.num(250) + 1000,
    ]:
        array = krotov.propagators._as_sparse_array(scale * op)
        lower, upper = krotov.propagators._spectral_range(array)
        values = np.linalg.eigvalsh(array.toarray())
        eps = 1e-13 * np.max(np.abs(values))
        width = values[-1] - values[0]
        assert values[0] - 0.05 * width - eps <= lower <= values[0] + eps
        assert values[-1] - eps <= upper <= values[-1] + 0.05 * width + eps


def test_cheby_zero_eigenvalue():
    """Test a large system where the ground state has an eigenvalue of zero."""
    H0, H1 = _coupled_transmons()
    tlist = np.linspace(0, 5, 11)
    H = [H0, [H1, 0.5 * np.sin(tlist)]]
    psi = qutip.basis([15, 15], [0, 0])
    result = _run(krotov.propagators.init_prop(psi, H, tlist, method='cheby'))
    expected = _run(krotov.propagators.init_prop(psi, H, tlist, method='expm'))
    assert _max_diff(result, expected) < 1e-9


def test_cheby_wrong_spectral_range(monkeypatch):
    """Test that an underestimated spectral range raises an exception."""
    monkeypatch.setattr(
        krotov.propagators, '_spectral_range', lambda op: (-0.1, 0.1)
    )
    state, H, _ = _system('hermitian')
    propagator = krotov.propagators.init_prop(
        state, H, np.linspace(0, 2, 5), method='cheby'
    )
    with pytest.raises(RuntimeError, match="did not preserve the norm"):
        _run(propagator)


def test_cheby_limit():
    """Test that a modified `limit` takes effect."""
    state, H, _ = _system('hermitian')
    tlist = np.linspace(0, 2, 5)
    expected = _exact(state, H, [], tlist, False)
    propagator = krotov.propagators.init_prop(
        state, H, tlist, method='cheby', limit=1e-2
    )
    assert 1e-6 < _max_diff(_run(propagator), expected) < 1e-1
    propagator.limit = 1e-14
    propagator.reinit_prop()
    assert _max_diff(_run(propagator), expected) < 1e-12


def test_cheby_very_long_time_step():
    """Test an expansion where all coefficients are smaller than `limit`, and
    that the rounding errors with very many terms are not rejected."""
    psi = qutip.rand_ket(4, seed=1)
    for radius, limit in [(1e5, 0.1), (1e5, 1e-12), (1e6, 1e-12)]:
        H = qutip.num(4) * (radius / 1.5)
        tlist = np.array([0.0, 1.0])
        propagator = krotov.propagators.init_prop(
            psi, H, tlist, method='cheby', limit=limit
        )
        expected = _exact(psi, [H], [], tlist, False)
        assert _max_diff(_run(propagator), expected) < 1e-7


@pytest.mark.parametrize('method', ['auto', 'taylor', 'expm'])
def test_small_decay_rate(method):
    """Test a non-Hermitian Hamiltonian in units where the decay rate has a
    very small numerical value."""
    n = qutip.num(4)
    for H in [1e-9 * n - 0.5j * 1e-13 * n, [1e-9 * n, -0.5j * 1e-13 * n]]:
        propagator = krotov.propagators.init_prop(
            qutip.basis(4, 1), H, np.linspace(0, 1e13, 3), method=method
        )
        assert abs(_run(propagator).norm() - np.exp(-0.5)) < 1e-10


@pytest.mark.parametrize('method', ['auto', 'expm'])
def test_strong_dissipation(method):
    """Test a decay that is much faster than the time step."""
    propagator = krotov.propagators.init_prop(
        qutip.fock_dm(4, 3),
        qutip.num(4),
        np.array([0.0, 1.0]),
        method=method,
        c_ops=[np.sqrt(2000) * qutip.destroy(4)],
    )
    assert _max_diff(_run(propagator), qutip.fock_dm(4, 0)) < 1e-10


@pytest.mark.parametrize('kind', ['hermitian', 'density matrix'])
def test_backward_inverts(kind):
    """Test that a backward propagation returns to the initial state."""
    state, H, _ = _system(kind)
    tlist = np.linspace(0, 2, 11)
    final = _run(krotov.propagators.init_prop(state, H, tlist))
    assert _max_diff(final, state) > 0.1
    propagator = krotov.propagators.init_prop(final, H, tlist, backward=True)
    assert _max_diff(_run(propagator), state) < 1e-10


@pytest.mark.parametrize('method', ['auto', 'taylor', 'expm', 'qutip'])
def test_operator_ket(method):
    """Test that a vectorized density matrix can be propagated."""
    rho, L, _ = _system('liouvillian')
    tlist = np.linspace(0, 1, 11)
    options = dict(atol=1e-12, rtol=1e-10) if method == 'qutip' else {}
    vec = qutip.operator_to_vector(rho)
    result = _run(
        krotov.propagators.init_prop(vec, L, tlist, method=method, **options)
    )
    assert result.dims == vec.dims
    expected = _exact(rho, L, [], tlist, False)
    assert _max_diff(qutip.vector_to_operator(result), expected) < 1e-7


def test_complex_parameters():
    """Test that complex parameters do not give wrong results."""
    tlist = np.linspace(0, 1, 3)
    H = [qutip.sigmaz(), [qutip.sigmax(), np.zeros(3)]]
    psi = qutip.basis(2, 0)
    op = qutip.sigmaz() + (0.5 + 0.3j) * qutip.sigmax()
    expected = (-1j * op).expm() * psi
    for method in ['taylor', 'expm', 'cheby']:
        propagator = krotov.propagators.init_prop(psi, H, tlist, method=method)
        propagator.parameters[0] = np.full(2, 0.5 + 0.3j)
        if method == 'cheby':
            with pytest.raises(ValueError, match="real parameters"):
                propagator.prop_step()
        else:
            assert _max_diff(_run(propagator), expected) < 1e-10


def test_propagator_options():
    """Test setting options with `functools.partial`."""
    psi, H, _ = _system('hermitian')
    tlist = np.linspace(0, 5, 51)
    QutipPropagator = krotov.propagators.QutipPropagator
    propagator = partial(QutipPropagator, integrator='vern7', atol=1e-10)
    prop = krotov.propagators.init_prop(
        psi, H, tlist, method='qutip', integrator='vern7'
    )
    assert prop._solver.options['method'] == 'vern7'
    objective = krotov.Objective(
        initial_state=qutip.basis(4, 0), target=qutip.basis(4, 1), H=H
    )
    state = objective.propagate(tlist, propagator=propagator).states[-1]
    expected = _exact(objective.initial_state, H, [], tlist, False)
    assert _max_diff(state, expected) < 1e-5
    controls = [H[1][1], H[2][1]]
    result = _optimize([objective], controls, propagator=propagator)
    reference = _optimize([objective], controls, propagator='auto')
    delta = np.subtract(
        result.optimized_controls, reference.optimized_controls
    )
    assert np.max(np.abs(delta)) < 1e-5

    class SubPropagator(QutipPropagator):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, method='vern7', **kwargs)

    for invalid, msg in [
        (SubPropagator, "no option 'method'"),
        (partial(QutipPropagator, method='vern7'), "no option 'method'"),
        (partial(QutipPropagator, 1e-3), "must be keyword arguments"),
        (prop, "not an instance of QutipPropagator"),
        (None, "not None"),
        (('auto', 'auto'), r"not \('auto', 'auto'\)"),
    ]:
        with pytest.raises(TypeError, match=msg):
            objective.propagate(tlist, propagator=invalid)
        with pytest.raises(TypeError, match=msg):
            _optimize([objective], controls, propagator=invalid)


def test_init_prop_errors():
    """Test the error messages for invalid input."""
    init_prop = krotov.propagators.init_prop
    tlist = np.linspace(0, 1, 11)
    psi, H, _ = _system('hermitian')
    rho, _, c_ops = _system('c_ops')
    with pytest.raises(ValueError, match="Unknown propagation method 'xxx'"):
        init_prop(psi, H, tlist, method='xxx')
    with pytest.raises(ValueError, match="must be a density matrix"):
        init_prop(psi, H, tlist, c_ops=c_ops)
    with pytest.raises(ValueError, match="requires a ket and a Hermitian"):
        init_prop(rho, H, tlist, method='cheby')
    with pytest.raises(ValueError, match="not Hermitian within a relative"):
        init_prop(psi, H[0] - 0.1j * qutip.num(4), tlist, method='cheby')
    with pytest.raises(ValueError, match="incompatible"):
        init_prop(qutip.basis(3, 0), H, tlist)
    with pytest.raises(TypeError, match="must be a qutip.Qobj"):
        init_prop(psi.full(), H, tlist)
    with pytest.raises(NotImplementedError, match="Time-dependent collapse"):
        init_prop(rho, H, tlist, c_ops=[[c_ops[0], H[1][1]]])
    with pytest.raises(ValueError, match="shape of the state"):
        init_prop(psi, H, tlist).set_state(qutip.basis(3, 0))
    for invalid in (None, qutip.QobjEvo(H[0]), [None, H[1]]):
        with pytest.raises(TypeError, match="H must be a qutip.Qobj"):
            init_prop(psi, invalid, tlist)
    for invalid in (tlist[::-1], np.array([0.0, 0.5, 0.5, 1.0])):
        with pytest.raises(ValueError, match="strictly increasing"):
            init_prop(psi, H[0], invalid)
    for method in ('cheby', 'taylor'):
        for limit in (0.0, 2):
            with pytest.raises(ValueError, match="between 0 and 1"):
                init_prop(psi, H, tlist, method=method, limit=limit)


class _KrylovPropagator(krotov.propagators.PWCPropagator):
    """Minimal custom propagator."""

    def step_vec(self, vec, n, dt):
        G = self.get_generator(n)
        return scipy.sparse.linalg.expm_multiply(G * dt, vec)


def _optimize(objectives, controls, **kwargs):
    tlist = np.linspace(0, 5, 51)

    def S(t):
        return krotov.shapes.flattop(t, 0, 5, 1)

    return krotov.optimize_pulses(
        objectives,
        {eps: dict(lambda_a=1.0, update_shape=S) for eps in controls},
        tlist,
        iter_stop=3,
        **{'chi_constructor': krotov.functionals.chis_sm, **kwargs},
    )


class _Sigma(krotov.second_order.Sigma):
    def __init__(self):
        self.A = 0.2

    def __call__(self, t):
        return -self.A

    def refresh(
        self, forward_states, forward_states0, chi_states, chi_norms, **kwargs
    ):
        self.A = krotov.second_order.numerical_estimate_A(
            forward_states, forward_states0, chi_states, chi_norms, 0.01
        )


@pytest.mark.parametrize('kind', ['hermitian', 'non-hermitian', 'liouvillian'])
def test_optimize_with_stepping_propagators(kind):
    """Test that an optimization gives the same result with all types of
    propagators and customizations."""
    _, H, _ = _system(kind)
    controls = [H[1][1], H[2][1]]
    basis = [qutip.basis(4, 0), qutip.basis(4, 1)]
    if kind == 'liouvillian':
        basis = [psi.proj() for psi in basis]
    objectives = [
        krotov.Objective(initial_state=basis[0], target=basis[1], H=H),
        krotov.Objective(initial_state=basis[1], target=basis[0], H=H),
    ]
    expm = krotov.propagators.expm
    parallel_map = krotov.parallelization.parallel_map
    taylor = partial(krotov.propagators.TaylorPropagator, limit=1e-14)
    reference = _optimize(objectives, controls, propagator=expm)
    for kwargs in [
        dict(propagator='auto'),
        dict(propagator=['taylor', 'expm']),
        dict(propagator=taylor),
        dict(propagator=_KrylovPropagator),
        dict(propagator='auto', mu=krotov.mu.derivative_wrt_pulse),
        dict(propagator='auto', overlap=krotov.second_order._overlap),
        dict(propagator='auto', storage=lambda n: [None] * n),
        dict(
            propagator='taylor',
            parallel_map=(parallel_map, parallel_map, qutip.serial_map),
        ),
    ]:
        result = _optimize(objectives, controls, **kwargs)
        for u, u_ref in zip(
            result.optimized_controls, reference.optimized_controls
        ):
            assert np.max(np.abs(u - u_ref)) < 1e-9
        assert np.max(np.abs(result.tau_vals[-1] - reference.tau_vals[-1])) < (
            1e-9
        )
    # second order
    reference2 = _optimize(
        objectives, controls, propagator=expm, sigma=_Sigma()
    )
    delta = np.subtract(
        reference2.optimized_controls, reference.optimized_controls
    )
    assert np.max(np.abs(delta)) > 1e-4
    for kwargs in [{}, dict(storage=lambda n: [None] * n)]:
        result = _optimize(
            objectives, controls, propagator='auto', sigma=_Sigma(), **kwargs
        )
        for u, u_ref in zip(
            result.optimized_controls, reference2.optimized_controls
        ):
            assert np.max(np.abs(u - u_ref)) < 1e-9


def test_storage_is_incremental():
    """Test that a custom `storage` receives each state before the next one is
    calculated, so that it can be used to reduce the required memory."""
    events = []

    class LoggingPropagator(krotov.propagators.TaylorPropagator):
        def step_vec(self, vec, n, dt):
            events.append('step')
            return super().step_vec(vec, n, dt)

    class Container(dict):
        def __setitem__(self, index, state):
            assert isinstance(state, qutip.Qobj)
            events.append('store')
            super().__setitem__(index, state)

    _, H, _ = _system('hermitian')
    objective = krotov.Objective(
        initial_state=qutip.basis(4, 0), target=qutip.basis(4, 1), H=H
    )

    def info_hook(**kwargs):
        n_propagations = 1 if kwargs['iteration'] == 0 else 2
        assert events == (['store'] + 50 * ['step', 'store']) * n_propagations
        events.clear()

    class Sigma(_Sigma):
        def refresh(self, **kwargs):
            pass

    class ContainerWithEnd(Container):
        def __getitem__(self, index):
            return super().__getitem__(index % 51)

    _optimize(
        [objective],
        [H[1][1], H[2][1]],
        propagator=LoggingPropagator,
        storage=lambda n: ContainerWithEnd(),
        sigma=Sigma(),
        info_hook=info_hook,
    )


def test_state_storage_is_array_like():
    """Test that an `info_hook` can use the propagated states like a numpy
    array of objects."""
    _, H, _ = _system('hermitian')
    objective = krotov.Objective(
        initial_state=qutip.basis(4, 0), target=qutip.basis(4, 1), H=H
    )

    def info_hook(**kwargs):
        states = kwargs['backward_states']
        if states is None:
            return
        states = states[0]
        assert len(states) == 51
        assert states.shape == np.asarray(states).shape == (51,)
        assert states[-1] == states[np.int64(50)] == list(states)[50]
        assert states[[0, 50]][1] == states[-1]
        assert (states[:3] - states[1:4])[2] == states[2] - states[3]
        states[1] = states[0]
        assert states[1] == states[0]
        with pytest.raises(TypeError, match="single state"):
            states[:2] = states[2:4]

    _optimize(
        [objective],
        [H[1][1], H[2][1]],
        propagator='auto',
        info_hook=info_hook,
    )


@pytest.mark.parametrize('kind', ['ket', 'density matrix'])
def test_second_order_composite_system(kind):
    """Test that the second-order update works for a tensor product space."""
    identity = qutip.qeye(2)
    X, Z = qutip.sigmax(), qutip.sigmaz()
    eps = lambda t, args: 0.2
    H = [qutip.tensor(Z, identity), [qutip.tensor(X, X), eps]]
    states = [qutip.basis([2, 2], [0, 0]), qutip.basis([2, 2], [1, 1])]
    if kind == 'density matrix':
        H = krotov.objectives.liouvillian(H, [0.1 * H[0]])
        states = [psi.proj() for psi in states]
    objective = krotov.Objective(
        initial_state=states[0], target=states[1], H=H
    )
    results = [
        _optimize(
            [objective],
            [eps],
            propagator=propagator,
            chi_constructor=krotov.functionals.chis_re,
            sigma=_Sigma(),
        )
        for propagator in ('auto', krotov.propagators.expm)
    ]
    delta = results[0].optimized_controls[0] - results[1].optimized_controls[0]
    assert np.max(np.abs(delta)) < 1e-9


def test_optimize_c_ops():
    """Test that an optimization with `c_ops` is equivalent to using a
    Liouvillian."""
    _, H, c_ops = _system('c_ops')
    controls = [H[1][1], H[2][1]]
    L = krotov.objectives.liouvillian(H, c_ops)
    states = dict(
        initial_state=qutip.fock_dm(4, 0), target=qutip.fock_dm(4, 1)
    )
    results = [
        _optimize([objective], controls, propagator='auto', mu=mu)
        for objective in [
            krotov.Objective(H=L, **states),
            krotov.Objective(H=H, c_ops=c_ops, **states),
        ]
        for mu in [None, krotov.mu.derivative_wrt_pulse]
    ]
    for result in results[1:]:
        for u, u_ref in zip(
            result.optimized_controls, results[0].optimized_controls
        ):
            assert np.max(np.abs(u - u_ref)) < 1e-10


def test_optimize_mixed_propagators():
    """Test the error for combining the two types of propagators."""
    psi, H, _ = _system('hermitian')
    objective = krotov.Objective(initial_state=psi, target=psi, H=H)
    with pytest.raises(ValueError, match="must not combine"):
        _optimize(
            [objective, objective],
            [H[1][1], H[2][1]],
            propagator=['auto', krotov.propagators.expm],
        )


def test_objective_propagate_method():
    """Test passing a propagation method to `Objective.propagate`."""
    rho, H, c_ops = _system('c_ops')
    objective = krotov.Objective(
        initial_state=rho, target=None, H=H, c_ops=c_ops
    )
    n_op = qutip.num(4)
    tlist = np.linspace(0, 2, 11)
    result = objective.propagate(tlist, propagator='auto', e_ops=[n_op])
    expected = _exact(rho, H, c_ops, tlist, False)
    assert len(result.expect[0]) == 11
    assert abs(result.expect[0][-1] - qutip.expect(n_op, expected)) < 1e-10
    assert result.solver == 'auto'


def test_debug_information_propagator_names():
    """Test the names of propagators in the debug output."""
    psi, H, _ = _system('hermitian')
    objective = krotov.Objective(initial_state=psi, target=psi, H=H)
    out = io.StringIO()
    _optimize(
        [objective, objective],
        [H[1][1], H[2][1]],
        propagator=[
            'auto',
            partial(krotov.propagators.ChebyPropagator, limit=1e-14),
        ],
        info_hook=partial(krotov.info_hooks.print_debug_information, out=out),
    )
    assert "propagator: (auto, ChebyPropagator)" in out.getvalue()
