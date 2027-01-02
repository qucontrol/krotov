"""Tests for krotov.Objective in isolation"""

import copy
import copyreg
import inspect
import io
import os
import pickle
import warnings
from collections import OrderedDict
from functools import partial
from itertools import product

import numpy as np
import pytest
import qutip
import qutip.core.gates as qutip_gates
import scipy
from qutip import identity, ket, sigmam, sigmap, sigmax, sigmay, sigmaz, tensor
from scipy.interpolate import CubicSpline, interp1d

import krotov


@pytest.fixture
def transmon_ham_and_states(Ec=0.386, EjEc=45, nstates=2, ng=0.0, T=10.0):
    """Transmon Hamiltonian"""
    Ej = EjEc * Ec
    n = np.arange(-nstates, nstates + 1)
    up = np.diag(np.ones(2 * nstates), k=-1)
    do = up.T
    H0 = qutip.Qobj(np.diag(4 * Ec * (n - ng) ** 2) - Ej * (up + do) / 2.0)
    H1 = qutip.Qobj(-2 * np.diag(n))

    eigenvals, eigenvecs = scipy.linalg.eig(H0.full())
    ndx = np.argsort(eigenvals.real)
    E = eigenvals[ndx].real
    V = eigenvecs[:, ndx]
    w01 = E[1] - E[0]  # Transition energy between states

    psi0 = qutip.Qobj(V[:, 0])
    psi1 = qutip.Qobj(V[:, 1])

    profile = lambda t: np.exp(-40.0 * (t / T - 0.5) ** 2)
    eps0 = lambda t, args: 0.5 * profile(t) * np.cos(8 * np.pi * w01 * t)
    return ([H0, [H1, eps0]], psi0, psi1)


@pytest.fixture
def objective_with_c_ops():
    u1 = lambda t, args: 1.0
    u2 = lambda t, args: 1.0
    a1 = np.random.random(100) + 1j * np.random.random(100)
    a2 = np.random.random(100) + 1j * np.random.random(100)
    H = [
        tensor(sigmaz(), identity(2)) + tensor(identity(2), sigmaz()),
        [tensor(sigmax(), identity(2)), u1],
        [tensor(identity(2), sigmax()), u2],
    ]
    C1 = [[tensor(identity(2), sigmap()), a1]]
    C2 = [[tensor(sigmap(), identity(2)), a2]]
    ket00 = ket((0, 0))
    ket11 = ket((1, 1))
    obj = krotov.Objective(
        initial_state=ket00, target=ket11, H=H, c_ops=[C1, C2]
    )
    return obj


@pytest.fixture
def objective_liouville():
    a1 = np.random.random(100) + 1j * np.random.random(100)
    a2 = np.random.random(100) + 1j * np.random.random(100)
    H = [
        tensor(sigmaz(), identity(2)) + tensor(identity(2), sigmaz()),
        [tensor(sigmax(), identity(2)), a1],
        [tensor(identity(2), sigmax()), a2],
    ]
    L = krotov.objectives.liouvillian(H, c_ops=[])
    ket00 = ket((0, 0))
    ket11 = ket((1, 1))
    obj = krotov.Objective(
        initial_state=qutip.ket2dm(ket00), target=qutip.ket2dm(ket11), H=L
    )
    return obj


def test_krotov_objective_initialization(transmon_ham_and_states):
    """Test basic instantiation of a krotov.Objective with qutip objects"""
    H, psi0, psi1 = transmon_ham_and_states
    obj = krotov.Objective(initial_state=psi0, target=psi1, H=H)
    assert obj.H == H
    assert obj.initial_state == psi0
    assert obj.target == psi1
    assert obj == krotov.Objective(H=H, initial_state=psi0, target=psi1)


def test_objective_copy(transmon_ham_and_states):
    """Test that copy.copy(objective) produces the expected equalities by value
    and by reference"""
    H, psi0, psi1 = transmon_ham_and_states
    c1 = H[1].copy()  # we just need something structurally sound ...
    c2 = H[1].copy()  # ... It doesn't need to make sense physically
    assert c1 == c2  # equal by value
    assert c1 is not c2  # not equal by reference

    target1 = krotov.Objective(
        initial_state=psi0, target=psi1, H=H, c_ops=[c1, c2]
    )
    target2 = copy.copy(target1)
    assert target1 == target2
    assert target1 is not target2
    assert target1.H == target2.H
    assert target1.H is not target2.H
    assert target1.H[0] is target2.H[0]
    assert target1.H[1] is not target2.H[1]
    assert target1.H[1][0] is target2.H[1][0]
    assert target1.H[1][1] is target2.H[1][1]
    assert target1.c_ops[0] == target2.c_ops[0]
    assert target1.c_ops[0] is not target2.c_ops[0]
    assert target1.c_ops[0][0] is target2.c_ops[0][0]
    assert target1.c_ops[0][1] is target2.c_ops[0][1]

    target1.weight = 0.5
    target1.xxx = 'something'
    target2 = copy.copy(target1)
    assert hasattr(target2, 'weight')
    assert hasattr(target2, 'xxx')
    assert target1 == target2


def test_adoint_objective(transmon_ham_and_states, objective_with_c_ops):
    """Test taking the adjoint of an objective"""
    H, psi0, psi1 = transmon_ham_and_states
    target = krotov.Objective(initial_state=psi0, target=psi1, H=H)
    adjoint_target = target.adjoint()
    assert isinstance(adjoint_target.H, list)
    assert isinstance(adjoint_target.H[0], qutip.Qobj)
    assert isinstance(adjoint_target.H[1], list)
    assert isinstance(adjoint_target.H[1][0], qutip.Qobj)
    assert (adjoint_target.H[0] - target.H[0]).norm('max') < 1e-12
    assert (adjoint_target.H[1][0] - target.H[1][0]).norm('max') < 1e-12
    assert adjoint_target.H[1][1] == target.H[1][1]
    assert adjoint_target.initial_state.isbra
    assert adjoint_target.target.isbra

    # also try something that has numpy arrays
    obj = objective_with_c_ops
    obj_dag = obj.adjoint()
    δ = (obj_dag.c_ops[0][0][0].dag() - obj.c_ops[0][0][0]).norm('max')
    assert δ < 1e-12
    assert isinstance(obj_dag.c_ops[0][0][1], np.ndarray)
    assert np.array_equal(obj_dag.c_ops[0][0][1], obj.c_ops[0][0][1])


def test_adoint_objective_with_no_target(transmon_ham_and_states):
    """Test taking the adjoint of an objective if target is None"""
    H, psi0, _ = transmon_ham_and_states
    target = krotov.Objective(initial_state=psi0, target=None, H=H)
    adjoint_target = target.adjoint()
    assert (adjoint_target.H[0] - target.H[0]).norm() < 1e-12
    assert (adjoint_target.H[1][0] - target.H[1][0]).norm() < 1e-12
    assert adjoint_target.H[1][1] == target.H[1][1]
    assert adjoint_target.initial_state.isbra
    assert adjoint_target.target is None


def test_objective_custom_target(objective_liouville):
    """Test setting a non-standard object (like a dict) as target"""
    krotov.objectives.Objective.reset_symbol_counters()
    obj = copy.deepcopy(objective_liouville)
    obj.target = OrderedDict([('func', 'PE'), ('val', 1)])
    obj_dag = obj.adjoint()
    assert obj_dag.target == obj.target
    with pytest.raises(ValueError):
        krotov.objectives._adjoint(obj.target, ignore_errors=False)

    res = obj.summarize()
    expected = [
        "ρ₀[2⊗2,2⊗2] to OrderedDict([('func', 'PE'), ('val', 1)… via [𝓛₀[[2⊗2,2⊗2],[2⊗2,2⊗2]], [𝓛₁[[2⊗2,2⊗2],[2⊗2,2⊗2]], a₀[100]], [𝓛₂[[2⊗2,2⊗2],[2⊗2,2⊗2]], a₁[100]]]",
        "ρ₀[2⊗2,2⊗2] to OrderedDict({'func': 'PE', 'val': 1}) via [𝓛₀[[2⊗2,2⊗2],[2⊗2,2⊗2]], [𝓛₁[[2⊗2,2⊗2],[2⊗2,2⊗2]], a₀[100]], [𝓛₂[[2⊗2,2⊗2],[2⊗2,2⊗2]], a₁[100]]]",
    ]
    assert res in expected

    res = obj.summarize(use_unicode=False)
    expected = [
        "rho0[2*2,2*2] to OrderedDict([('func', 'PE'), ('val', ... via [Lv0[[2*2,2*2],[2*2,2*2]], [Lv1[[2*2,2*2],[2*2,2*2]], a0[100]], [Lv2[[2*2,2*2],[2*2,2*2]], a1[100]]]",
        "rho0[2*2,2*2] to OrderedDict({'func': 'PE', 'val': 1}) via [Lv0[[2*2,2*2],[2*2,2*2]], [Lv1[[2*2,2*2],[2*2,2*2]], a0[100]], [Lv2[[2*2,2*2],[2*2,2*2]], a1[100]]]",
    ]
    assert res in expected
    krotov.objectives.Objective.reset_symbol_counters()


def test_adjoint_of_invalid_nested_list():
    H = ['H0', ['H1', lambda t, args: 1], ['H2', 'H3', lambda t, args: 1]]
    with pytest.raises(ValueError) as exc_info:
        krotov.objectives._adjoint(H, ignore_errors=False)
    assert "expected format" in str(exc_info.value)
    assert krotov.objectives._adjoint(H, ignore_errors=True) == H


def test_invalid_objective(transmon_ham_and_states):
    """Test that invalid objectives raise a ValueError"""
    H, psi0, psi1 = transmon_ham_and_states
    with pytest.raises(ValueError) as exc_info:
        krotov.Objective(initial_state=psi0.full, target=psi1, H=H)
    assert "Invalid initial_state" in str(exc_info.value)
    with pytest.raises(ValueError) as exc_info:
        krotov.Objective(initial_state=None, target=psi1, H=H)
    assert "Invalid initial_state" in str(exc_info.value)
    with pytest.raises(ValueError) as exc_info:
        krotov.Objective(initial_state=psi0, target=psi1, H=tuple(H))
    assert "Invalid H" in str(exc_info.value)
    with pytest.raises(ValueError) as exc_info:
        krotov.Objective(initial_state=psi0, target=psi1, H=None)
    assert "Invalid H" in str(exc_info.value)
    with pytest.raises(ValueError) as exc_info:
        krotov.Objective(initial_state=psi0, target=psi1, H=H[0].full)
    assert "Invalid H" in str(exc_info.value)
    with pytest.raises(ValueError) as exc_info:
        krotov.Objective(initial_state=psi0, target=psi1, H=H, c_ops=H[0])
    assert "Invalid c_ops" in str(exc_info.value)


@pytest.fixture
def tlist_control(request):
    testdir = os.path.splitext(request.module.__file__)[0]
    tlist, control = np.genfromtxt(
        os.path.join(testdir, 'pulse.dat'), unpack=True
    )
    return tlist, control


def test_objective_mesolve_propagate(transmon_ham_and_states, tlist_control):
    """Test propagation method of objective"""
    tlist, control = tlist_control
    H, psi0, psi1 = transmon_ham_and_states
    H = copy.deepcopy(H)
    T = tlist[-1]
    nt = len(tlist)
    H[1][1] = lambda t, args: (
        0
        if (t > float(T))
        else control[int(round(float(nt - 1) * (t / float(T))))]
    )
    target = krotov.Objective(initial_state=psi0, target=psi1, H=H)

    assert len(tlist) == len(control) > 0

    res1 = target.mesolve(tlist)
    res2 = target.propagate(tlist, propagator=krotov.propagators.expm)
    assert len(res1.states) == len(res2.states) == len(tlist)
    assert (1 - np.abs(res1.states[-1].overlap(res2.states[-1]))) < 1e-4

    P0 = psi0 * psi0.dag()
    P1 = psi1 * psi1.dag()
    e_ops = [P0, P1]

    res1 = target.mesolve(tlist, e_ops=e_ops)
    res2 = target.propagate(
        tlist, e_ops=e_ops, propagator=krotov.propagators.expm
    )

    assert len(res1.states) == len(res2.states) == 0
    assert len(res1.expect) == len(res2.expect) == 2
    assert len(res1.expect[0]) == len(res2.expect[0]) == len(tlist)
    assert len(res1.expect[1]) == len(res2.expect[1]) == len(tlist)
    assert abs(res1.expect[0][-1] - res2.expect[0][-1]) < 1e-2
    assert abs(res1.expect[1][-1] - res2.expect[1][-1]) < 1e-2
    # Expected values from piecewise-constant matrix exponentials
    assert abs(res1.expect[0][-1] - 0.1927445) < 1e-4
    assert abs(res1.expect[1][-1] - 0.7594110) < 1e-4


def test_mesolve_time_dependent_c_ops():
    """Test that the formats `[L, control]` and `[[L, control]]` for a
    time-dependent collapse operator are equivalent."""
    tlist = np.linspace(0, 5, 51)
    array = np.random.default_rng(seed=1).random(len(tlist))
    L = sigmam()
    for control in (array, lambda t, args: args['g'] * np.sin(t)):
        values = []
        for c_op in ([L, control], [[L, control]]):
            obj = krotov.Objective(
                initial_state=qutip.fock_dm(2, 0),
                target=None,
                H=[sigmaz()],
                c_ops=[c_op],
            )
            result = obj.mesolve(
                tlist,
                e_ops=[sigmaz()],
                args={'g': 0.3},
                options=dict(atol=1e-10, rtol=1e-8),
            )
            values.append(result.expect[0][-1])
        assert abs(values[0] - values[1]) < 1e-10
        if control is array:
            # The array value applies between the midpoints of the time grid
            dt = tlist[1] - tlist[0]
            weights = np.full(len(tlist), dt)
            weights[[0, -1]] = dt / 2
            population = np.exp(-np.sum(weights * array**2))
            assert abs(values[0] - (2 * population - 1)) < 1e-4


# The ODE solver may evaluate a control slightly after the final time
_TLIST_INTERP = np.linspace(0, 2, 2001)


class _CallableControl:
    def __call__(self, t, E0):
        return E0 * np.sin(t)


@pytest.mark.parametrize(
    'control',
    [
        lambda t, args: args['E0'] * np.sin(t),
        lambda t, E0: E0 * np.sin(t),
        np.vectorize(lambda t, args: args['E0'] * np.sin(t)),
        partial(lambda t, args, k: k * args['E0'] * np.sin(t), k=1.0),
        partial(lambda t, E0, k: k * E0 * np.sin(t), k=1.0),
        _CallableControl(),
        interp1d(_TLIST_INTERP, 0.5 * np.sin(_TLIST_INTERP)),
        CubicSpline(_TLIST_INTERP, 0.5 * np.sin(_TLIST_INTERP)),
    ],
)
def test_mesolve_dissipative_callables(control):
    """Test different types of callables in combination with `c_ops`."""
    H = [sigmaz(), [sigmax(), control]]
    args = {'E0': 0.5, 'other': 1.0}
    if not isinstance(control, CubicSpline):
        # Depending on the version of Python, QuTiP 5 fails for other callables
        converted = krotov.objectives._plug_in_qutip_coefficients(
            H, None, args
        )
        assert inspect.isfunction(converted[1][1])
    tlist = np.linspace(0, 1, 101)
    obj = krotov.Objective(
        initial_state=qutip.fock_dm(2, 0),
        target=None,
        H=H,
        c_ops=[0.5 * sigmam()],
    )
    state = obj.mesolve(tlist, args=args).states[-1]
    liouvillian = krotov.objectives.liouvillian(H, obj.c_ops)
    expected = krotov.Objective(
        initial_state=obj.initial_state, target=None, H=liouvillian
    ).propagate(tlist, propagator=krotov.propagators.expm, args=args)
    assert (state - expected.states[-1]).norm() < 1e-4


def test_mesolve_coefficient_formats():
    """Test that `mesolve` supports string coefficients and arbitrary names of
    parameters."""
    tlist = np.linspace(0, 5, 51)
    values = []
    for control in (
        lambda t, args: np.sin(args['func'] * t),
        'sin(func*t)',
        qutip.coefficient(lambda t, func: np.sin(func * t), args={'func': 1}),
    ):
        obj = krotov.Objective(
            initial_state=qutip.basis(2, 0),
            target=None,
            H=[sigmaz(), [sigmax(), control]],
        )
        result = obj.mesolve(tlist, e_ops=[sigmaz()], args={'func': 0.7})
        values.append(result.expect[0][-1])
    assert np.ptp(values) < 1e-6


@pytest.mark.parametrize('use_density_matrix', [False, True])
def test_mesolve_coefficient_args(use_density_matrix):
    """Test that `args` override the original args of a `Coefficient`, in the
    same way for `mesolve` and `propagate`."""
    tlist = np.linspace(0, 5, 201)
    state = ket('0').proj() if use_density_matrix else ket('0')
    coeff = qutip.coefficient('E0 * sin(t)**2', args={'E0': 1.0})
    objective = krotov.Objective(
        initial_state=state,
        target=state,
        H=[-0.5 * sigmaz(), [sigmax(), coeff]],
    )
    args = {'E0': 0.2}
    psi1 = objective.mesolve(tlist, args=args).states[-1]
    psi2 = objective.propagate(tlist, propagator='auto', args=args).states[-1]
    P0 = ket('0').proj()
    assert abs(qutip.expect(P0, psi1) - qutip.expect(P0, psi2)) < 1e-3
    psi3 = objective.mesolve(tlist).states[-1]  # with the original args
    assert abs(qutip.expect(P0, psi1) - qutip.expect(P0, psi3)) > 0.1


def test_propagate_result_pickle():
    """Test that the result of `propagate` with `e_ops` can be pickled."""
    obj = krotov.Objective(
        initial_state=qutip.basis(2, 0),
        target=None,
        H=[sigmaz(), [sigmax(), np.ones(11)]],
    )
    result = obj.propagate(
        np.linspace(0, 1, 11),
        propagator=krotov.propagators.expm,
        e_ops=[sigmaz()],
    )
    loaded = pickle.loads(pickle.dumps(result))
    assert np.all(loaded.expect[0] == result.expect[0])


def test_plug_in_qutip_coefficients():
    """Test that array controls are converted to coefficients that switch
    between the points in tlist, and that functions `f(t, args)` are converted
    to the signature required by QuTiP."""
    rng = np.random.default_rng(seed=1)
    nt = 4
    T = 5.0
    u1 = rng.random(nt)
    tlist = np.linspace(0, T, nt)
    dt = tlist[1] - tlist[0]

    def u2(t, args):
        return args['E0'] * t

    def u3(t, E0):
        return E0 * t

    X = sigmax()
    H = [X, [X, u1], [X, u2], [X, u3]]
    H_qutip = krotov.objectives._plug_in_qutip_coefficients(
        H, tlist, args={'E0': 2.0}
    )
    assert H[1][1] is u1  # H is unchanged
    assert H[2][1] is u2

    coeff1 = H_qutip[1][1]
    assert isinstance(coeff1, qutip.Coefficient)
    assert coeff1(0) == u1[0]
    assert coeff1(T) == u1[-1]
    assert coeff1(tlist[2] + 0.4 * dt) == u1[2]
    assert coeff1(tlist[2] + 0.6 * dt) == u1[3]

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        coeff2 = qutip.coefficient(H_qutip[2][1], args={'E0': 2.0})
    assert coeff2(1.5) == 3.0

    assert H_qutip[3][1] is u3


def test_mesolve_array_control(transmon_ham_and_states, tlist_control):
    """Test that an array control is equivalent to the corresponding
    piecewise-constant function in mesolve."""
    tlist, control = tlist_control
    H, psi0, psi1 = transmon_ham_and_states
    T = tlist[-1]
    nt = len(tlist)

    def control_func(t, args):
        return control[min(int(round((nt - 1) * t / T)), nt - 1)]

    H_func = [H[0], [H[1][0], control_func]]
    H_array = [H[0], [H[1][0], control]]
    res_func = krotov.Objective(
        initial_state=psi0, target=psi1, H=H_func
    ).mesolve(tlist)
    res_array = krotov.Objective(
        initial_state=psi0, target=psi1, H=H_array
    ).mesolve(tlist)
    overlap = res_func.states[-1].overlap(res_array.states[-1])
    assert abs(1 - abs(overlap)) < 1e-4


def test_gate_objectives_single_qubit_gate():
    """Test initialization of objectives for simple single-qubit gate"""
    basis = [ket([0]), ket([1])]
    gate = sigmay()  # = -i|0⟩⟨1| + i|1⟩⟨0|
    H = [sigmaz(), [sigmax(), lambda t, args: 1.0]]
    objectives = krotov.objectives.gate_objectives(basis, gate, H)
    assert objectives == [
        krotov.Objective(initial_state=basis[0], target=(1j * basis[1]), H=H),
        krotov.Objective(initial_state=basis[1], target=(-1j * basis[0]), H=H),
    ]


def test_gate_objectives_shape_error():
    """Test that trying to construct gate objectives with a gate whose shape
    mismatches the basis throws an exception"""
    basis = [qutip.ket([0]), qutip.ket([1])]
    gate = qutip.tensor(qutip.operators.sigmay(), qutip.identity(2))
    H = [
        qutip.operators.sigmaz(),
        [qutip.operators.sigmax(), lambda t, args: 1.0],
    ]
    with pytest.raises(ValueError) as exc_info:
        krotov.objectives.gate_objectives(basis, gate, H)
    assert "same dimension as the number of basis" in str(exc_info.value)


def test_ensemble_objectives(transmon_ham_and_states):
    """Test creation of ensemble objectives"""
    H, psi0, psi1 = transmon_ham_and_states
    objectives = [
        krotov.Objective(initial_state=psi0, target=psi1, H=H),
        krotov.Objective(initial_state=psi1, target=psi0, H=H),
    ]
    H0, (H1, eps) = H
    Hs = [[H0, [mu * H1, eps]] for mu in [0.95, 0.99, 1.01, 1.05]]
    ensemble_objectives = krotov.ensemble_objectives(objectives, Hs)
    assert len(ensemble_objectives) == 10
    assert ensemble_objectives[0] == objectives[0]
    assert ensemble_objectives[1] == objectives[1]
    assert (ensemble_objectives[2].H[1][0] - (0.95 * H1)).norm() < 1e-15
    assert (ensemble_objectives[9].H[1][0] - (1.05 * H1)).norm() < 1e-15


def test_ensemble_objectives_custom_attributes():
    """Test that the objectives for an ensemble have the same `weight` as the
    original objectives."""
    X, Y, Z = qutip.sigmax(), qutip.sigmay(), qutip.sigmaz()
    psi0, psi1 = qutip.basis(2, 0), qutip.basis(2, 1)
    objectives = [
        krotov.Objective(initial_state=psi0, target=psi1, H=X),
        krotov.Objective(initial_state=psi1, target=psi0, H=X),
    ]
    objectives[0].weight = 0.5
    ensemble = krotov.objectives.ensemble_objectives(objectives, [Y, Z])
    assert [obj.H for obj in ensemble] == [X, X, Y, Y, Z, Z]
    weights = [getattr(obj, 'weight', None) for obj in ensemble]
    assert weights == [0.5, None] * 3
    ensemble = krotov.objectives.ensemble_objectives(
        objectives, [Y, Z], keep_original_objectives=False
    )
    assert [getattr(obj, 'weight', None) for obj in ensemble] == [
        0.5,
        None,
    ] * 2


def test_optimized_objectives_custom_attributes():
    """Test that the objectives with the optimized controls have the same
    `weight` as the original objectives."""
    eps = lambda t, args: 0.2
    H = [qutip.sigmaz(), [qutip.sigmax(), eps]]
    psi0, psi1 = qutip.basis(2, 0), qutip.basis(2, 1)
    objectives = [
        krotov.Objective(initial_state=psi0, target=psi1, H=H),
        krotov.Objective(initial_state=psi1, target=psi0, H=H),
    ]
    objectives[0].weight = 0.5
    result = krotov.optimize_pulses(
        objectives,
        {eps: dict(lambda_a=1.0, update_shape=1)},
        np.linspace(0, 1, 11),
        propagator='auto',
        chi_constructor=krotov.functionals.chis_re,
        iter_stop=1,
    )
    for new_objectives in (
        result.optimized_objectives,
        result.objectives_with_controls(result.guess_controls),
    ):
        weights = [getattr(obj, 'weight', None) for obj in new_objectives]
        assert weights == [0.5, None]


def test_gate_objectives_pe():
    """Test gate objectives for a PE optimization"""
    from qutip import identity, ket, sigmax, sigmaz, tensor
    from weylchamber import bell_basis

    basis = [ket(n) for n in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    H = [
        tensor(sigmaz(), identity(2)) + tensor(identity(2), sigmaz()),
        [tensor(sigmax(), identity(2)), lambda t, args: 1.0],
        [tensor(identity(2), sigmax()), lambda t, args: 1.0],
    ]
    objectives = krotov.gate_objectives(basis, 'PE', H)
    assert len(objectives) == 4
    bell_basis_states = bell_basis(basis)
    for state in bell_basis_states:
        assert isinstance(state, qutip.Qobj)
    for i in range(4):
        expected_objective = krotov.Objective(
            initial_state=bell_basis_states[i], target='PE', H=H
        )
        assert objectives[i] == expected_objective
    assert krotov.gate_objectives(basis, 'perfect_entangler', H) == objectives
    assert krotov.gate_objectives(basis, 'perfect entangler', H) == objectives
    assert krotov.gate_objectives(basis, 'Perfect Entangler', H) == objectives
    with pytest.raises(ValueError):
        krotov.gate_objectives(basis, 'prefect(!) entanglers', H)


def test_liouvillian():
    """Test conversion of Hamiltonian/Lindblad operators into a Liouvillian"""
    H = [
        tensor(sigmaz(), identity(2)) + tensor(identity(2), sigmaz()),
        [tensor(sigmax(), identity(2)), lambda t, args: 1.0],
        [tensor(identity(2), sigmax()), lambda t, args: 1.0],
    ]
    c_ops = [tensor(sigmam(), identity(2)), tensor(identity(2), sigmam())]

    assert (
        krotov.objectives.liouvillian(H[0], c_ops)
        - qutip.liouvillian(H[0], c_ops)
    ).norm('max') < 1e-15

    L = krotov.objectives.liouvillian(H, c_ops)
    assert isinstance(L, list)
    assert len(L) == 3
    assert (L[0] - qutip.liouvillian(H[0], c_ops)).norm('max') < 1e-15
    assert (L[1][0] - qutip.liouvillian(H[1][0])).norm('max') < 1e-15
    assert (L[2][0] - qutip.liouvillian(H[2][0])).norm('max') < 1e-15
    assert L[1][1] is H[1][1]
    assert L[2][1] is H[2][1]

    with pytest.raises(ValueError):
        krotov.objectives.liouvillian(tuple(H), c_ops)


@pytest.fixture
def two_qubit_liouvillian():
    H = [
        tensor(sigmaz(), identity(2)) + tensor(identity(2), sigmaz()),
        [tensor(sigmax(), identity(2)), lambda t, args: 1.0],
        [tensor(identity(2), sigmax()), lambda t, args: 1.0],
    ]
    c_ops = [tensor(sigmam(), identity(2)), tensor(identity(2), sigmam())]
    return krotov.objectives.liouvillian(H, c_ops)


def test_gate_objectives_3states(two_qubit_liouvillian):
    """Test the initialization of the "3states" objectives"""
    L = two_qubit_liouvillian
    basis = [qutip.ket(n) for n in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    CNOT = qutip_gates.cnot()
    objectives = krotov.objectives.gate_objectives(
        basis, CNOT, L, liouville_states_set='3states'
    )

    assert len(objectives) == 3

    dims = [[2, 2], [2, 2]]
    rho_1 = qutip.Qobj(np.diag([(0.1 * (4 - i)) for i in range(4)]), dims=dims)
    rho_2 = qutip.Qobj(np.full((4, 4), 1 / 4), dims=dims)
    rho_3 = qutip.Qobj(np.diag([1 / 4, 1 / 4, 1 / 4, 1 / 4]), dims=dims)

    tgt_1 = CNOT * rho_1 * CNOT.dag()
    tgt_2 = CNOT * rho_2 * CNOT.dag()
    tgt_3 = CNOT * rho_3 * CNOT.dag()

    assert (objectives[0].initial_state - rho_1).norm('max') < 1e-14
    assert (objectives[1].initial_state - rho_2).norm('max') < 1e-14
    assert (objectives[2].initial_state - rho_3).norm('max') < 1e-14

    assert (objectives[0].target - tgt_1).norm('max') < 1e-14
    assert (objectives[1].target - tgt_2).norm('max') < 1e-14
    assert (objectives[2].target - tgt_3).norm('max') < 1e-14

    for obj in objectives:
        assert not hasattr(obj, 'weight')

    objectives = krotov.objectives.gate_objectives(
        basis, CNOT, L, liouville_states_set='3states', weights=[1, 0, 2]
    )
    assert len(objectives) == 2
    assert (objectives[0].initial_state - rho_1).norm('max') < 1e-14
    assert (objectives[1].initial_state - rho_3).norm('max') < 1e-14
    for obj in objectives:
        assert isinstance(obj.weight, float)
    assert objectives[0].weight == 1
    assert objectives[1].weight == 2

    with pytest.raises(ValueError):
        krotov.objectives.gate_objectives(
            basis, CNOT, L, liouville_states_set='3states', weights=[1, 2]
        )
    with pytest.raises(ValueError):
        krotov.objectives.gate_objectives(
            basis, CNOT, L, liouville_states_set='3states', weights=[1, 1, -1]
        )


def test_gate_objectives_5states(two_qubit_liouvillian):
    """Test the initialization of the "d + 1" objectives"""
    L = two_qubit_liouvillian
    basis = [qutip.ket(n) for n in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    CNOT = qutip_gates.cnot()
    objectives = krotov.objectives.gate_objectives(
        basis, CNOT, L, liouville_states_set='d+1'
    )

    assert len(objectives) == 5

    rho_1 = basis[0] * basis[0].dag()
    rho_2 = basis[1] * basis[1].dag()
    rho_3 = basis[2] * basis[2].dag()
    rho_4 = basis[3] * basis[3].dag()
    rho_5 = qutip.Qobj(np.full((4, 4), 1 / 4), dims=[[2, 2], [2, 2]])

    tgt_1 = CNOT * rho_1 * CNOT.dag()
    tgt_2 = CNOT * rho_2 * CNOT.dag()
    tgt_3 = CNOT * rho_3 * CNOT.dag()
    tgt_4 = CNOT * rho_4 * CNOT.dag()
    tgt_5 = CNOT * rho_5 * CNOT.dag()

    assert (objectives[0].initial_state - rho_1).norm('max') < 1e-14
    assert (objectives[1].initial_state - rho_2).norm('max') < 1e-14
    assert (objectives[2].initial_state - rho_3).norm('max') < 1e-14
    assert (objectives[3].initial_state - rho_4).norm('max') < 1e-14
    assert (objectives[4].initial_state - rho_5).norm('max') < 1e-14

    assert (objectives[0].target - tgt_1).norm('max') < 1e-14
    assert (objectives[1].target - tgt_2).norm('max') < 1e-14
    assert (objectives[2].target - tgt_3).norm('max') < 1e-14
    assert (objectives[3].target - tgt_4).norm('max') < 1e-14
    assert (objectives[4].target - tgt_5).norm('max') < 1e-14


def test_gate_objectives_16states(two_qubit_liouvillian):
    """Test the initialization of the "full" objectives"""
    L = two_qubit_liouvillian
    basis = [qutip.ket(n) for n in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    CNOT = qutip_gates.cnot()
    objectives = krotov.objectives.gate_objectives(
        basis, CNOT, L, liouville_states_set='full'
    )

    assert len(objectives) == 16

    initial_states = [
        basis[0] * basis[0].dag(),
        basis[0] * basis[1].dag(),
        basis[0] * basis[2].dag(),
        basis[0] * basis[3].dag(),
        basis[1] * basis[0].dag(),
        basis[1] * basis[1].dag(),
        basis[1] * basis[2].dag(),
        basis[1] * basis[3].dag(),
        basis[2] * basis[0].dag(),
        basis[2] * basis[1].dag(),
        basis[2] * basis[2].dag(),
        basis[2] * basis[3].dag(),
        basis[3] * basis[0].dag(),
        basis[3] * basis[1].dag(),
        basis[3] * basis[2].dag(),
        basis[3] * basis[3].dag(),
    ]

    target_states = [CNOT * rho * CNOT.dag() for rho in initial_states]

    for i, obj in enumerate(objectives):
        assert (obj.initial_state - initial_states[i]).norm('max') < 1e-14

    for i, obj in enumerate(objectives):
        assert (obj.target - target_states[i]).norm('max') < 1e-14


def test_transmon_3states_objectives():
    L = qutip.Qobj()  # dummy Liouvillian (won't be used)
    n_qubit = 3
    ket00 = qutip.ket((0, 0), dim=[n_qubit, n_qubit])
    ket01 = qutip.ket((0, 1), dim=[n_qubit, n_qubit])
    ket10 = qutip.ket((1, 0), dim=[n_qubit, n_qubit])
    ket11 = qutip.ket((1, 1), dim=[n_qubit, n_qubit])
    basis = [ket00, ket01, ket10, ket11]
    weights = [20, 1, 1]
    objectives = krotov.gate_objectives(
        basis,
        qutip_gates.sqrtiswap(),
        L,
        liouville_states_set='3states',
        weights=weights,
    )

    rho1_tgt = (
        0.4 * ket00 * ket00.dag()
        + (0.5 / 2) * ket01 * ket01.dag()
        - (0.1j / 2) * ket01 * ket10.dag()
        + (0.1j / 2) * ket10 * ket01.dag()
        + (0.5 / 2) * ket10 * ket10.dag()
        + 0.1 * ket11 * ket11.dag()
    )

    ket00_tgt = ket00
    ket01_tgt = (ket01 + 1j * ket10) / np.sqrt(2)
    ket10_tgt = (1j * ket01 + ket10) / np.sqrt(2)
    ket11_tgt = ket11
    target_basis = [ket00_tgt, ket01_tgt, ket10_tgt, ket11_tgt]
    rho2_tgt = 0.25 * sum(
        [psi * phi.dag() for (psi, phi) in product(target_basis, target_basis)]
    )

    rho3_tgt = 0.25 * (
        ket00 * ket00.dag()
        + ket01 * ket01.dag()
        + ket10 * ket10.dag()
        + ket11 * ket11.dag()
    )
    assert (objectives[0].target - rho1_tgt).norm('max') < 1e-14
    assert (objectives[1].target - rho2_tgt).norm('max') < 1e-14
    assert (objectives[2].target - rho3_tgt).norm('max') < 1e-14

    assert objectives[0].weight == 60.0 / 22.0
    assert objectives[1].weight == 3.0 / 22.0
    assert objectives[2].weight == 3.0 / 22.0


def test_summarize_objective_with_c_ops(objective_with_c_ops):
    obj = objective_with_c_ops
    obj.reset_symbol_counters()

    res = obj.summarize()
    expected = '|Ψ₀(2⊗2)⟩ to |Ψ₁(2⊗2)⟩ via {H:[H₀[2⊗2,2⊗2], [H₁[2⊗2,2⊗2], u₁(t)], [H₂[2⊗2,2⊗2], u₂(t)]], c_ops:([[L₀[2⊗2,2⊗2], a₀[100]]],[[L₁[2⊗2,2⊗2], a₁[100]]])}'
    assert res == expected

    res = obj.summarize(use_unicode=False)
    expected = '|Psi0(2*2)> to |Psi1(2*2)> via {H:[H0[2*2,2*2], [H1[2*2,2*2], u1(t)], [H2[2*2,2*2], u2(t)]], c_ops:([[L0[2*2,2*2], a0[100]]],[[L1[2*2,2*2], a1[100]]])}'
    assert res == expected

    obj_dag = obj.adjoint()

    res = obj_dag.summarize()
    expected = '⟨Ψ₀(2⊗2)| to ⟨Ψ₁(2⊗2)| via {H:[H₃[2⊗2,2⊗2], [H₄[2⊗2,2⊗2], u₁(t)], [H₅[2⊗2,2⊗2], u₂(t)]], c_ops:([[L₂[2⊗2,2⊗2], a₀[100]]],[[L₃[2⊗2,2⊗2], a₁[100]]])}'
    assert res == expected

    res = obj_dag.summarize(use_unicode=False)
    expected = '<Psi0(2*2)| to <Psi1(2*2)| via {H:[H3[2*2,2*2], [H4[2*2,2*2], u1(t)], [H5[2*2,2*2], u2(t)]], c_ops:([[L2[2*2,2*2], a0[100]]],[[L3[2*2,2*2], a1[100]]])}'
    assert res == expected

    obj.reset_symbol_counters()


def test_summarize_liouville_objective(objective_liouville):
    obj = objective_liouville
    obj.reset_symbol_counters()

    res = obj.summarize()
    expected = 'ρ₀[2⊗2,2⊗2] to ρ₁[2⊗2,2⊗2] via [𝓛₀[[2⊗2,2⊗2],[2⊗2,2⊗2]], [𝓛₁[[2⊗2,2⊗2],[2⊗2,2⊗2]], a₀[100]], [𝓛₂[[2⊗2,2⊗2],[2⊗2,2⊗2]], a₁[100]]]'
    assert res == expected

    res = obj.summarize(use_unicode=False)
    expected = 'rho0[2*2,2*2] to rho1[2*2,2*2] via [Lv0[[2*2,2*2],[2*2,2*2]], [Lv1[[2*2,2*2],[2*2,2*2]], a0[100]], [Lv2[[2*2,2*2],[2*2,2*2]], a1[100]]]'
    assert res == expected

    obj_dag = obj.adjoint()

    res = obj_dag.summarize()
    expected = 'ρ₂[2⊗2,2⊗2] to ρ₃[2⊗2,2⊗2] via [𝓛₃[[2⊗2,2⊗2],[2⊗2,2⊗2]], [𝓛₄[[2⊗2,2⊗2],[2⊗2,2⊗2]], a₀[100]], [𝓛₅[[2⊗2,2⊗2],[2⊗2,2⊗2]], a₁[100]]]'
    assert res == expected

    res = obj_dag.summarize(use_unicode=False)
    expected = 'rho2[2*2,2*2] to rho3[2*2,2*2] via [Lv3[[2*2,2*2],[2*2,2*2]], [Lv4[[2*2,2*2],[2*2,2*2]], a0[100]], [Lv5[[2*2,2*2],[2*2,2*2]], a1[100]]]'
    assert res == expected

    obj.reset_symbol_counters()


def test_summarize_component_direct():
    krotov.objectives.Objective.reset_symbol_counters()

    H = ['H0', ['H1', 2j]]
    res = krotov.objectives._summarize_component(H, 'op')
    expected = '[H0, [H1, 2j]]'
    assert res == expected

    with pytest.raises(ValueError):
        krotov.objectives._summarize_component(H, 'invalid')

    ket0 = qutip.ket('0')
    ket1 = qutip.ket('1')
    ket2 = copy.deepcopy(ket0)
    assert krotov.objectives._summarize_component(ket0, 'state') == '|Ψ₀(2)⟩'
    assert krotov.objectives._summarize_component(ket1, 'state') == '|Ψ₁(2)⟩'
    assert krotov.objectives._summarize_component(ket2, 'state') == '|Ψ₂(2)⟩'
    krotov.objectives.Objective.reset_symbol_counters()
    assert krotov.objectives._summarize_component(ket2, 'state') == '|Ψ₀(2)⟩'

    H = qutip.sigmaz()
    assert krotov.objectives._summarize_component(H, 'op') == 'H₀[2,2]'
    assert krotov.objectives._summarize_component(H, 'lindblad') == 'L₀[2,2]'

    krotov.objectives.Objective.reset_symbol_counters()


def test_deepcopy_objective(objective_with_c_ops):
    """Test doing a deepcopy, in particular that callable controls are
    preserved (unlike pickling/unpickling)"""
    obj1 = objective_with_c_ops
    obj2 = copy.deepcopy(obj1)
    assert obj2 is not obj1
    assert obj1 == obj2
    assert obj2.initial_state is not obj1.initial_state
    assert obj2.initial_state == obj1.initial_state
    assert obj2.target is not obj1.target
    assert obj2.target == obj1.target
    assert obj2.H[0] is not obj1.H[0]
    assert obj2.H[0] == obj1.H[0]
    # function references are left unchanged by deepcopy
    assert obj2.H[1][1] is obj1.H[1][1]
    # however, numpy-arrays as controls are not
    assert obj2.c_ops[0][0][1] is not obj1.c_ops[0][0][1]
    assert isinstance(obj2.c_ops[0][0][1], np.ndarray)
    assert np.all(obj2.c_ops[0][0][1] == obj1.c_ops[0][0][1])

    obj2.weight = 0.5
    obj2.xxx = 'something'
    obj3 = copy.deepcopy(obj2)
    assert hasattr(obj3, 'weight')
    assert hasattr(obj3, 'xxx')
    assert obj3 == obj2


def test_objective_pickle(objective_with_c_ops):
    """Test that pickling and unpickling acts like a deepcopy, except that
    callable controls (which are not pickleable) are replaced by a
    placeholder"""
    obj1 = objective_with_c_ops
    with io.BytesIO() as buffer:
        pickler = pickle.Pickler(buffer)
        pickler.dispatch_table = copyreg.dispatch_table.copy()
        pickler.dispatch_table[krotov.objectives.Objective] = (
            krotov.objectives._Objective_reduce
        )
        pickler.dump(obj1)
        buffer.seek(0)
        obj2 = pickle.load(buffer)
    assert obj2 is not obj1
    assert obj2 != obj1
    assert str(obj2) != str(obj1)
    assert repr(obj2) != repr(obj1)
    assert obj2.initial_state is not obj1.initial_state
    assert obj2.initial_state == obj1.initial_state
    assert obj2.target is not obj1.target
    assert obj2.target == obj1.target
    assert obj2.H[0] is not obj1.H[0]
    assert obj2.H[0] == obj1.H[0]
    # function references cannot be pickled
    assert isinstance(obj2.H[1][1], krotov.objectives._ControlPlaceholder)
    assert repr(obj2.H[1][1]).startswith('_ControlPlaceholder(')
    # numpy-arrays are pickled without problems
    assert obj2.c_ops[0][0][1] is not obj1.c_ops[0][0][1]
    assert isinstance(obj2.c_ops[0][0][1], np.ndarray)
    assert np.all(obj2.c_ops[0][0][1] == obj1.c_ops[0][0][1])

    obj2.weight = 0.5
    obj2.xxx = 'something'
    with io.BytesIO() as buffer:
        pickler = pickle.Pickler(buffer)
        pickler.dispatch_table = copyreg.dispatch_table.copy()
        pickler.dispatch_table[krotov.objectives.Objective] = (
            krotov.objectives._Objective_reduce
        )
        pickler.dump(obj2)
        buffer.seek(0)
        obj3 = pickle.load(buffer)
    assert hasattr(obj3, 'weight')
    assert hasattr(obj3, 'xxx')
    assert obj3 == obj2


def test_objective_eq_with_extra_attribs(objective_with_c_ops):
    obj1 = copy.deepcopy(objective_with_c_ops)
    obj2 = copy.deepcopy(obj1)
    assert obj1 == obj2

    obj1.weight = 0.5
    assert obj1 != obj2

    obj2.weight = 0.5
    assert obj1 == obj2

    obj2.xxx = 'something'
    assert obj1 != obj2


def test_recursive_eq_dict():
    d1 = {1: np.array([1, 2j]), 2: 'value'}
    d2 = {1: np.array([1, 2j]), 2: 'value'}
    with pytest.raises(ValueError):
        d1 == d2
    assert krotov.objectives._recursive_eq(d1, d2)


def test_propagate_custom_expect():
    """Test that `propagate` uses a custom `expect` function, which makes it
    possible to use states and operators that are not QuTiP objects."""
    H = [np.diag([0.5, -0.5]), [np.array([[0, 1], [1, 0]]), lambda t: 1.0]]
    psi0 = np.array([1.0, 0.0], dtype=complex)
    proj = [np.diag([1.0, 0.0]), np.diag([0.0, 1.0])]

    def expm(H, state, dt, c_ops=None, backwards=False, initialize=False):
        return scipy.linalg.expm(-1j * dt * (H[0] + H[1][1] * H[1][0])) @ state

    def expect(oper, state):
        return np.vdot(state, oper @ state).real

    tlist = np.linspace(0, 1, 11)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(krotov.Objective, 'type_checking', False)
        obj = krotov.Objective(initial_state=psi0, target=None, H=H)
        result = obj.propagate(
            tlist, propagator=expm, e_ops=proj, expect=expect
        )
        states = obj.propagate(tlist, propagator=expm).states
    assert len(result.expect) == 2
    assert len(result.states) == 0
    populations = np.abs(np.array(states)) ** 2
    assert np.max(np.abs(np.array(result.expect).T - populations)) < 1e-14
