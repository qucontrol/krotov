(using-krotov-with-qutip)=
# Using Krotov with QuTiP

The {mod}`krotov` package is designed around [QuTiP](https://qutip.org), the "Quantum Toolbox in Python". This means that all operators and states are expressed as {class}`qutip.Qobj` quantum objects. The {func}`.optimize_pulses` interface for Krotov's optimization method is closely linked to the interface of QuTiP's central {func}`~qutip.mesolve` routine for simulating the system dynamics of a closed or open quantum system. In particular, when setting up an optimization, the (time-dependent) system Hamiltonian should be represented by a nested list. That is, a Hamiltonian of the form $\Op{H} = \Op{H}_0 + \epsilon(t) \Op{H}_1$ is represented as `H = [H0, [H1, eps]]` where `H0` and `H1` are {class}`~qutip.Qobj` operators, and `eps` is a function with signature `eps(t, args)` or `eps(t, **kwargs)`, or an array of control values with the length of the time grid (`tlist` parameter in {func}`~qutip.mesolve`). The operator can depend on multiple controls, resulting in expressions of the form `H = [H0, [H1, eps1], [H2, eps2], ...]`.

The central routine provided by the {mod}`krotov` package is {func}`.optimize_pulses`. It takes as input a list of objectives, each of which is an instance of {class}`.Objective`. Each objective has an {attr}`~.Objective.initial_state`, which is a {class}`qutip.Qobj` representing a Hilbert space state or density matrix, a {attr}`~.Objective.target` (usually the target state that the {attr}`~.Objective.initial_state` should evolve into when the objective is fulfilled), and a Hamiltonian {attr}`~.Objective.H` in the nested-list format described above. For dissipative dynamics, {attr}`~.Objective.H` should be a Liouvillian, which can be obtained from the Hamiltonian and a set of Lindblad operators via {func}`krotov.objectives.liouvillian`. The Liouvillian again is in nested list format to express time dependencies. Alternatively, each objective could also directly include a list {attr}`~.Objective.c_ops` of collapse (Lindblad) operators, where each collapse operator is a {class}`~qutip.Qobj` operator. However, this only makes sense if the time propagation routine takes the collapse operators into account explicitly, such as in the Monte Carlo {func}`~qutip.mcsolve`. Otherwise, the use of {attr}`~.Objective.c_ops` is strongly discouraged.

If the control function (`eps` in the above example) relies on static parameters, a dict `args` with the values of these parameters can be specified via the `pulse_options` argument in {func}`.optimize_pulses`. See {ref}`howto-use-args`.

The control may also be in QuTiP's string format, or any other `qutip.Coefficient`, see [QuTiP's documentation on time dependence](https://qutip.readthedocs.io/en/stable/guide/dynamics/dynamics-time.html). This allows optimizing an existing system without rewriting its Hamiltonian. The string is also the key for the `pulse_options`:

```python
>>> import numpy as np
>>> import qutip
>>> import krotov
>>> eps = 'E0 * sin(pi * t / 5)**2'
>>> H = [-0.5 * qutip.sigmaz(), [qutip.sigmax(), eps]]
>>> objective = krotov.Objective(
...     initial_state=qutip.basis(2, 0), target=qutip.basis(2, 1), H=H
... )
>>> result = krotov.optimize_pulses(
...     [objective],
...     pulse_options={
...         eps: dict(lambda_a=5, update_shape=1, args={'E0': 0.2})
...     },
...     tlist=np.linspace(0, 5, 100),
...     propagator='auto',
...     chi_constructor=krotov.functionals.chis_ss,
...     iter_stop=1,
... )

```

If the same string occurs more than once in the Hamiltonian, or in the Hamiltonians of different objectives, it is a single control. For independent controls with the same guess, convert the string with {func}`qutip.coefficient`, separately for each control. As for an array, the key for a `qutip.Coefficient` in the `pulse_options` is `id(eps)`.

In order to simulate the dynamics of the guess control, you can use {meth}`.Objective.mesolve`, which delegates to {func}`qutip.mesolve`. There is also a related method {meth}`.Objective.propagate` that uses a different sampling of the control values, see {mod}`krotov.propagators`.

The optimization routine will automatically extract all controls that it can find in the objectives, and iteratively calculate updates to all controls in order to meet all `objectives` simultaneously. The result of the optimization will be in the returned {class}`.Result` object, with a list of the optimized controls in {attr}`~.Result.optimized_controls`. The {obj}`~.Result.optimized_objectives` property contains a copy of the objectives with the {attr}`~.Result.optimized_controls` plugged into the Hamiltonian or Liouvillian and/or collapse operators. The dynamics under the optimized controls can then again be simulated through {meth}`.Objective.mesolve`.

While the guess controls that are in the `objectives` on input may be functions, strings, or an array of control values on the time grid, the output {attr}`~.Result.optimized_controls` will always be an array of control values.
