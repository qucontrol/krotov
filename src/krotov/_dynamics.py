"""The time propagation inside of `optimize_pulses`.

The classes `SteppingDynamics` and `CallableDynamics` have the same interface.
The former is for propagators that hold their own state
(`krotov.propagators.PWCPropagator`), and the latter is for functions (or
`krotov.propagators.Propagator` objects) that propagate a given state by a
single time step.
"""

import logging
from collections.abc import Sequence

import numpy as np

from .conversions import plug_in_pulse_values
from .propagators import _as_column, _Generator, _init_prop, _multiply

__all__ = []
__private__ = ['StateStorage', 'SteppingDynamics', 'CallableDynamics']


class StateStorage(Sequence):
    """Sequence of states that is stored as a single numpy array.

    The states are converted to QuTiP objects only when they are accessed.
    Otherwise, this behaves like a one-dimensional numpy array of objects.
    """

    ndim = 1
    dtype = np.dtype(object)

    def __init__(self, vecs, generator):
        self.vecs = vecs
        self._generator = generator

    def __len__(self):
        return len(self.vecs)

    @property
    def shape(self):
        return (len(self.vecs),)

    def __getitem__(self, index):
        if isinstance(index, (int, np.integer)):
            return self._generator.to_state(self.vecs[index])
        return self._as_object_array(self.vecs[index])

    def __setitem__(self, index, state):
        if not isinstance(index, (int, np.integer)):
            raise TypeError("Only a single state can be set at a time")
        self.vecs[index] = self._generator.to_vec(state)

    def __array__(self, dtype=None, copy=None):
        return self._as_object_array(self.vecs)

    def _as_object_array(self, vecs):
        result = np.empty(len(vecs), dtype=object)
        for i, vec in enumerate(vecs):
            result[i] = self._generator.to_state(vec)
        return result


class SteppingDynamics:
    """Dynamics of all objectives with stateful propagators.

    There is one forward and one backward propagator for each objective. All
    of the forward propagators directly use the array of optimized pulses. Thus
    a pulse update affects the subsequent time step without any conversions.
    """

    def __init__(
        self,
        objectives,
        pulses,
        pulses_mapping,
        tlist,
        *,
        methods,
        storage,
        parallel_map,
        mu,
        overlap,
        store_forward,
    ):
        self.objectives = objectives
        self.pulses_mapping = pulses_mapping
        self.nt = len(tlist)
        self.storage = storage  # None for StateStorage
        self.parallel_map = parallel_map
        self.mu = mu  # None for ∂H/∂u from the terms of the generator
        self.overlap = overlap  # None for np.vdot
        self.store_forward = store_forward
        self.generators = []
        self.fw_propagators = []
        self.bw_propagators = []
        for obj, mapping, (method, kwargs) in zip(
            objectives, pulses_mapping, methods
        ):
            H = obj.H if isinstance(obj.H, list) else [obj.H]
            generator = _Generator(
                obj.initial_state, H, pulses, mapping, obj.c_ops
            )
            self.generators.append(generator)
            for propagators, gen, backward in [
                (self.fw_propagators, generator, False),
                (self.bw_propagators, generator.adjoint(), True),
            ]:
                propagators.append(
                    _init_prop(
                        obj.initial_state,
                        gen,
                        tlist,
                        method=method,
                        backward=backward,
                        **kwargs,
                    )
                )
        self._mu_ops = [gen.derivative_operators() for gen in self.generators]
        self._mu_psi = [
            np.zeros(gen.size, dtype=complex) for gen in self.generators
        ]
        self._mu_psi_columns = [_as_column(vec) for vec in self._mu_psi]
        self.backward_states = None
        self.forward_states = None
        self.forward_states0 = None

    @property
    def fw_states(self):
        """The current forward-propagated states."""
        return [propagator.state for propagator in self.fw_propagators]

    def propagate_initial(self, pulses):
        """Propagate the initial states with the guess pulses.

        Return a list of containers with the propagated states for each
        objective. If not `store_forward`, these only contain the final state.
        """
        result = self._propagate(
            self.parallel_map[0],
            self.fw_propagators,
            pulses,
            store=self.store_forward,
        )
        if self.store_forward:
            return result
        return [[gen.to_state(v)] for (gen, v) in zip(self.generators, result)]

    def propagate_backward(self, chi_states, pulses):
        """Propagate the `chi_states` backward with the guess pulses."""
        for propagator, chi in zip(self.bw_propagators, chi_states):
            propagator.reinit_prop(chi)
        self.backward_states = self._propagate(
            self.parallel_map[1], self.bw_propagators, pulses, store=True
        )
        return self.backward_states

    def start_forward(self, pulses, forward_states0=None):
        """Prepare for `step`, where `pulses` are the arrays of optimized
        pulses that will be updated between steps.

        The `forward_states0` are the states that were propagated with the
        guess pulses, and are required for `delta_overlap`.
        """
        self.forward_states0 = forward_states0
        for propagator in self.fw_propagators:
            propagator.parameters = pulses
            propagator.reinit_prop()
        self._delta_phis = None
        if self.store_forward:
            self.forward_states = [
                _new_container(self.storage, self.nt, gen)
                for gen in self.generators
            ]
            for i in range(len(self.generators)):
                self._store(i, 0)
            self._delta_phis = [
                np.zeros(gen.size, dtype=complex) for gen in self.generators
            ]
        self._psi_columns = [
            _as_column(propagator._vec) for propagator in self.fw_propagators
        ]

    def finish_forward(self):
        """Return the storage of forward-propagated states (or `None`), after
        the last step."""
        return self.forward_states

    def overlaps(self, i_obj, pulses, i_pulse, n):
        """Return ⟨χ|μ|Ψ⟩ and ⟨Δϕ|μ|Ψ⟩ for the time interval `n`.

        The latter is zero if not `store_forward`.
        """
        generator = self.generators[i_obj]
        mu_psi = self._mu_psi[i_obj]
        if self.mu is None:
            terms = self._mu_ops[i_obj][i_pulse]
            if len(terms) == 0:
                return 0.0, 0.0
            mu_psi.fill(0.0)
            for parameterization, factor, op in terms:
                if parameterization is not None:
                    u = pulses[i_pulse][n]
                    factor = factor * parameterization.derivative(u)
                _multiply(
                    op,
                    self._psi_columns[i_obj],
                    factor,
                    self._mu_psi_columns[i_obj],
                )
        else:
            mu = self.mu(
                self.objectives, i_obj, pulses, self.pulses_mapping, i_pulse, n
            )
            psi = self.fw_propagators[i_obj].state
            mu_psi[:] = generator.to_vec(mu(psi))
        chi = self._get_vec(self.backward_states, i_obj, n)
        if self.overlap is None:
            result = np.vdot(chi, mu_psi)
            if self._delta_phis is None:
                return result, 0.0
            return result, np.vdot(self._delta_phis[i_obj], mu_psi)
        mu_psi = generator.to_state(mu_psi)
        result = self.overlap(generator.to_state(chi), mu_psi)
        if self._delta_phis is None:
            return result, 0.0
        delta_phi = generator.to_state(self._delta_phis[i_obj])
        return result, self.overlap(delta_phi, mu_psi)

    def step(self, n):
        """Propagate all states forward over the time interval `n`."""
        for i, propagator in enumerate(self.fw_propagators):
            propagator._advance()
            vec = propagator._vec
            self._psi_columns[i] = _as_column(vec)
            if self.store_forward:
                self._store(i, n + 1)
                vec0 = self._get_vec(self.forward_states0, i, n + 1)
                self._delta_phis[i] = vec - vec0

    def _store(self, i_obj, index):
        """Store the current forward-propagated state."""
        states = self.forward_states[i_obj]
        propagator = self.fw_propagators[i_obj]
        if isinstance(states, StateStorage):
            states.vecs[index] = propagator._vec
        else:
            states[index] = propagator.state

    def _propagate(self, parallel_map, propagators, pulses, store):
        result = parallel_map(
            _propagate_grid,
            list(range(len(propagators))),
            (propagators, pulses, self.storage, store),
        )
        if store and self.storage is None:
            return [
                StateStorage(vecs, generator)
                for (vecs, generator) in zip(result, self.generators)
            ]
        return result

    def _get_vec(self, states, i_obj, index):
        states = states[i_obj]
        if isinstance(states, StateStorage):
            return states.vecs[index]
        return self.generators[i_obj].to_vec(states[index])


def _new_container(storage, nt, generator):
    """An empty container for `nt` states."""
    if storage is None:
        vecs = np.empty((nt, generator.size), dtype=complex)
        return StateStorage(vecs, generator)
    return storage(nt)


def _propagate_grid(i, propagators, pulses, storage, store):
    """Run `propagators[i]` over the entire time grid.

    Return the final vector, or a container with all of the states if `store`.
    If `storage` is `None`, that container is an array of vectors.

    This returns data, instead of relying on the state of the propagator, as it
    may run in a different process.
    """
    propagator = propagators[i]
    propagator.parameters = pulses
    if not store:
        propagator._propagate()
        return propagator._vec
    nt = len(propagator.tlist)
    container = _new_container(storage, nt, propagator._generator)
    if isinstance(container, StateStorage):
        container = container.vecs
    propagator._propagate(container)
    return container


class CallableDynamics:
    """Dynamics of all objectives with functions that propagate a given state
    by a single time step."""

    def __init__(
        self,
        objectives,
        adjoint_objectives,
        pulses_mapping,
        tlist,
        *,
        propagators,
        storage,
        parallel_map,
        mu,
        overlap,
        store_forward,
    ):
        self.objectives = objectives
        self.adjoint_objectives = adjoint_objectives
        self.pulses_mapping = pulses_mapping
        self.tlist = tlist
        self.propagators = propagators
        self.storage = storage
        self.parallel_map = parallel_map
        self.mu = mu
        self.overlap = overlap
        self.store_forward = store_forward
        self.indices = list(range(len(objectives)))
        self.fw_states = None
        self.backward_states = None
        self.forward_states = None
        self.forward_states0 = None

    def propagate_initial(self, pulses):
        """Propagate the initial states with the guess pulses."""
        return self.parallel_map[0](
            _forward_propagation,
            self.indices,
            (
                self.objectives,
                pulses,
                self.pulses_mapping,
                self.tlist,
                self.propagators,
                self.storage,
            ),
        )

    def propagate_backward(self, chi_states, pulses):
        """Propagate the `chi_states` backward with the guess pulses."""
        self.backward_states = self.parallel_map[1](
            _backward_propagation,
            self.indices,
            (
                chi_states,
                self.adjoint_objectives,
                pulses,
                self.pulses_mapping,
                self.tlist,
                self.propagators,
                self.storage,
            ),
        )
        return self.backward_states

    def start_forward(self, pulses, forward_states0=None):
        """Prepare for `step`, where `pulses` are the arrays of optimized
        pulses that will be updated between steps."""
        self.pulses = pulses
        self.fw_states = [obj.initial_state for obj in self.objectives]
        self.forward_states0 = forward_states0
        self.forward_states = None
        self._delta_phis = None
        if self.store_forward:
            self.forward_states = [
                self.storage(len(self.tlist)) for _ in self.indices
            ]
            for i, state in enumerate(self.fw_states):
                self.forward_states[i][0] = state
            # In the update for the pulses in the first time interval, we use
            # the states at t=0. Hence, Δϕ(t=0) = 0
            self._delta_phis = [0.0 * state for state in self.fw_states]

    def finish_forward(self):
        """Return the storage of forward-propagated states (or `None`), after
        the last step."""
        return self.forward_states

    def overlaps(self, i_obj, pulses, i_pulse, n):
        """Return ⟨χ|μ|Ψ⟩ and ⟨Δϕ|μ|Ψ⟩ for the time interval `n`."""
        χ = self.backward_states[i_obj][n]
        μ = self.mu(
            self.objectives, i_obj, pulses, self.pulses_mapping, i_pulse, n
        )
        Ψ = self.fw_states[i_obj]
        result = self.overlap(χ, μ(Ψ))
        if self._delta_phis is None:
            return result, 0.0
        return result, self.overlap(self._delta_phis[i_obj], μ(Ψ))

    def step(self, n):
        """Propagate all states forward over the time interval `n`."""
        self.fw_states = self.parallel_map[2](
            _forward_propagation_step,
            self.indices,
            (
                self.fw_states,
                self.objectives,
                self.pulses,
                self.pulses_mapping,
                self.tlist,
                n,
                self.propagators,
            ),
        )
        if self.store_forward:
            # Δϕ(t + dt), to be used for the update in the next interval
            self._delta_phis = [
                self.fw_states[i] - self.forward_states0[i][n + 1]
                for i in self.indices
            ]
            for i in self.indices:
                self.forward_states[i][n + 1] = self.fw_states[i]


def _forward_propagation(
    i_objective,
    objectives,
    pulses,
    pulses_mapping,
    tlist,
    propagators,
    storage,
    store_all=True,
):
    """Forward-propagate the initial state of a single objective.

    The propagation is over the entire `tlist`.
    """
    logger = logging.getLogger('krotov')
    logger.info(
        "Started initial forward propagation of objective %d", i_objective
    )
    obj = objectives[i_objective]
    state = obj.initial_state
    if store_all:
        storage_array = storage(len(tlist))
        storage_array[0] = state
    mapping = pulses_mapping[i_objective]
    for time_index in range(len(tlist) - 1):  # index over intervals
        H = plug_in_pulse_values(obj.H, pulses, mapping[0], time_index)
        c_ops = [
            plug_in_pulse_values(c_op, pulses, mapping[ic + 1], time_index)
            for (ic, c_op) in enumerate(obj.c_ops)
        ]
        dt = tlist[time_index + 1] - tlist[time_index]
        state = propagators[i_objective](
            H, state, dt, c_ops, initialize=(time_index == 0)
        )
        if store_all:
            storage_array[time_index + 1] = state
    logger.info(
        "Finished initial forward propagation of objective %d", i_objective
    )
    if store_all:
        return storage_array
    else:
        return state


def _backward_propagation(
    i_state,
    chi_states,
    adjoint_objectives,
    pulses,
    pulses_mapping,
    tlist,
    propagators,
    storage,
):
    """Backward-propagate `chi_states[i_state]` over the entire `tlist`."""
    logger = logging.getLogger('krotov')
    logger.info("Started backward propagation of state %d", i_state)
    state = chi_states[i_state]
    obj = adjoint_objectives[i_state]
    storage_array = storage(len(tlist))
    storage_array[-1] = state
    mapping = pulses_mapping[i_state]
    for time_index in range(len(tlist) - 2, -1, -1):  # index bw over intervals
        H = plug_in_pulse_values(
            obj.H, pulses, mapping[0], time_index, conjugate=True
        )
        c_ops = [
            plug_in_pulse_values(c_op, pulses, mapping[ic + 1], time_index)
            for (ic, c_op) in enumerate(obj.c_ops)
        ]
        dt = tlist[time_index + 1] - tlist[time_index]
        state = propagators[i_state](
            H,
            state,
            dt,
            c_ops,
            backwards=True,
            initialize=(time_index == len(tlist) - 2),
        )
        storage_array[time_index] = state
    logger.info("Finished backward propagation of state %d", i_state)
    return storage_array


def _forward_propagation_step(
    i_state,
    states,
    objectives,
    pulses,
    pulses_mapping,
    tlist,
    time_index,
    propagators,
):
    """Forward-propagate `states[i_state]` by a single time step."""
    state = states[i_state]
    obj = objectives[i_state]
    mapping = pulses_mapping[i_state]
    H = plug_in_pulse_values(obj.H, pulses, mapping[0], time_index)
    c_ops = [
        plug_in_pulse_values(c_op, pulses, mapping[ic + 1], time_index)
        for (ic, c_op) in enumerate(obj.c_ops)
    ]
    dt = tlist[time_index + 1] - tlist[time_index]
    return propagators[i_state](
        H, state, dt, c_ops, initialize=(time_index == 0)
    )
