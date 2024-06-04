# How-Tos

(howto-gate-optimization)=
## How to optimize towards a quantum gate

To optimize towards a quantum gate $\Op{O}$ in a *closed* quantum system, set one {class}`.Objective` for each state in the logical basis, with the basis state $\ket{\phi_k}$ as the {attr}`~.Objective.initial_state` and $\Op{O} \ket{\phi_k}$ as the {attr}`~.Objective.target`.

You may use {func}`krotov.gate_objectives() <krotov.objectives.gate_objectives>` to construct the appropriate list of objectives. See the notebook [Optimization of an X-Gate for a Transmon Qubit](notebooks/05_example_transmon_xgate.ipynb) for an example. For more advanced gate optimizations, also see {ref}`howto-li-optimization`, {ref}`howto-pe-optimization`, {ref}`howto-dissipative-optimization`, and {ref}`howto-robust-optimization`.

## How to optimize complex-valued control fields

This implementation of Krotov's method requires real-valued control fields. You must rewrite your Hamiltonian to contain the real part and the imaginary part of the field as two independent controls. This is always possible. For example, for a driven harmonic oscillator in the rotating wave approximation, the interaction Hamiltonian is given by

$$
\Op{H}_\text{int}
= \epsilon^*(t) \Op{a} + \epsilon(t) \Op{a}^\dagger
=  \epsilon_{\text{re}}(t) (\Op{a} + \Op{a}^\dagger) + \epsilon_{\text{im}}(t) (i \Op{a}^\dagger - i \Op{a})\,,
$$

where $\epsilon_{\text{re}}(t)= \Re[\epsilon(t)]$ and $\epsilon_{\text{im}}(t) = \Im[\epsilon(t)]$ are considered as two independent (real-valued) controls.

See the notebook [Optimization of a State-to-State Transfer in a Lambda System in the RWA](notebooks/02_example_lambda_system_rwa_complex_pulse.ipynb) for an example.

(howto-use-args)=
## How to use `args` in time-dependent control fields

The functions that express time dependencies may depend on static parameters in addition to the time `t`. There are two possible signatures. With `func(t, args)`, the second argument is a dict containing the values of all parameters. Alternatively, `func(t, E0, sigma)` receives each parameter as a separate keyword argument; this is the signature that QuTiP recommends since version 5, see [QuTiP's documentation on time dependence](https://qutip.readthedocs.io/en/stable/guide/dynamics/dynamics-time.html). If the dict has a default value, its name must be `args`, as in `func(t, args=None)`; any other parameter with a default value is a separate keyword argument. A wrapper with the generic signature `func(*args, **kwargs)`, e.g., from a decorator, is called as `func(t, args)`. Define it with {func}`functools.wraps` to keep the signature of the wrapped function. A control in QuTiP's string format, such as `'E0 * sin(t)'`, can use the name of any parameter. Most of the {mod}`krotov` package's {ref}`krotov-example-notebooks` use closures or hardcoded values instead of `args`. For example, in the notebook [Optimization of a State-to-State Transfer in a Two-Level-System](notebooks/01_example_simple_state_to_state.ipynb), the Hamiltonian is defined as:

```python
def hamiltonian(omega=1.0, ampl0=0.2):
    """Two-level-system Hamiltonian

    Args:
        omega (float): energy separation of the qubit levels
        ampl0 (float): constant amplitude of the driving field
    """
    H0 = -0.5 * omega * qutip.operators.sigmaz()
    H1 = qutip.operators.sigmax()

    def guess_control(t, args):
        return ampl0 * krotov.shapes.flattop(
            t, t_start=0, t_stop=5, t_rise=0.3, func="blackman"
        )

    return [H0, [H1, guess_control]]
```

Note how `ampl0` is used in `guess_control` as a [closure](https://www.learnpython.org/en/Closures) from the surrounding `hamiltonian` scope, `t_stop` and `t_rise` are hardcoded, and `args` is not used at all. The function could be rewritten as:

```python
def guess_control(t, args):
    """Initial control amplitude.

    Args:
        t (float): Time value at which to evaluate the control.
        args (dict): Dictionary containing the value "ampl0" with the
            amplitude of the driving field, "t_stop" with the time at which
            the control shape ends, and "t_rise" for the duration of the
            switch-on/switch-off time.
    """
    return args["ampl0"] * krotov.shapes.flattop(
        t,
        t_start=0,
        t_stop=args["t_stop"],
        t_rise=args["t_rise"],
        func="blackman",
    )


def hamiltonian(omega=1.0):
    """Two-level-system Hamiltonian

    Args:
        omega (float): energy separation of the qubit levels
    """
    H0 = -0.5 * omega * qutip.operators.sigmaz()
    H1 = qutip.operators.sigmax()

    return [H0, [H1, guess_control]]


ARGS = dict(ampl0=0.2, t_stop=5, t_rise=0.3)
```

The `ARGS` must be passed to {func}`.optimize_pulses` via the `pulse_options` parameter:

```python
pulse_options = {
    guess_control: dict(lambda_a=5, update_shape=S, args=ARGS)
}
```

Both {meth}`.Objective.mesolve` and {meth}`.Objective.propagate` also take an optional `args` dict.

The `args` in `pulse_options` are used automatically when evaluating the respective initial guess. Note that the use of `args` does not extend to `update_shape`, which is always a function of `t` only. Any other parameters in the `update_shape` are best set via {func}`functools.partial`, see the notebook [Optimization of a Dissipative State-to-State Transfer in a Lambda System](notebooks/03_example_lambda_system_rwa_non_hermitian.ipynb).

Compare that example to the notebook [Optimization of a State-to-State Transfer in a Lambda System in the RWA](notebooks/02_example_lambda_system_rwa_complex_pulse.ipynb). In the latter, the values for the parameters in the control fields and the Hamiltonian are hardcoded, while in the former, all parameters are centrally defined in a dict which is passed to the optimization and propagation routines.

## How to stop the optimization when the error crosses some threshold

By default, an optimization stops after a predefined number of iterations (`iter_stop` parameter in {func}`.optimize_pulses`). However, through the interplay of the `info_hook` and the `check_convergence` routine passed to {func}`.optimize_pulses`, the optimization can be stopped based on the optimization success or the rate of convergence: The `info_hook` routine should return the value of the optimization functional or error, which is accessible to `check_convergence` via the {attr}`.Result.info_vals` attribute, see {mod}`krotov.convergence` for details.

Generally, you should use the {func}`krotov.info_hooks.print_table` function as an `info_hook`, which receives a function to evaluate the optimization functional $J_T$ as a parameter. Then, use {func}`krotov.convergence.value_below` as a `check_convergence` routine to stop the optimization when $J_T$ falls below some given threshold.

See the notebook [Optimization of a State-to-State Transfer in a Lambda System in the RWA](notebooks/02_example_lambda_system_rwa_complex_pulse.ipynb) for an example.

## How to exclude a control from the optimization

In order to force the optimization to leave any particular control field unchanged, set its update shape to {func}`krotov.shapes.zero_shape` in the `pulse_options` that you pass to {func}`.optimize_pulses`.

## How to define a new optimization functional

In order to define a new optimization functional $J_T$:

- Decide on what should go in {attr}`.Objective.target` to best describe the *physical* control target. If the control target is reached when the {attr}`.Objective.initial_state` evolves to a specific target state under the optimal control fields, that target state should be included in {attr}`~.Objective.target`.

- Define a function `chi_constructor` that calculates the boundary condition for the backward-propagation in Krotov's method,

  $$
  \ket{\chi_k(T)} \equiv - \left. \frac{\partial J_T}{\partial \bra{\phi_k(T)}} \right\vert_{\ket{\phi_k(T)}}\,,
  $$

  or the equivalent expression in Liouville space. This function should calculate the states $\ket{\chi_k}$ based on the forward-propagated states $\ket{\phi_k(T)}$ and the list of objectives. For convenience, when {attr}`~.Objective.target` contains a target state, `chi_constructor` will also receive `tau_vals` containing the overlaps $\tau_k = \Braket{\phi_k^{\tgt}}{\phi_k(T)}$. See {func}`.chis_re` for an example.

- Optionally, define a function that can be used as an `info_hook` in {func}`.optimize_pulses` which returns the value $J_T$. This is not required to run an optimization since the functional is entirely implicit in `chi_constructor`. However, calculating the value of the functional is useful for convergence analysis (`check_convergence` in {func}`.optimize_pulses`).

See {mod}`krotov.functionals` for some standard functionals. An example for a more advanced functional is the notebook [Optimization towards a Perfect Entangler](notebooks/07_example_PE.ipynb).

## How to penalize population in a forbidden subspace

In principle, Krotov's method allows for a state-dependent constraint, see {ref}`krotovs-method`. However, such a constraint results in an inhomogeneous equation of motion, which is currently not implemented in {func}`.optimize_pulses`.

The recommended workaround is to place artificially high dissipation on the levels in the forbidden subspace. A non-Hermitian Hamiltonian is usually a good way to realize this. See the notebook [Optimization of a Dissipative State-to-State Transfer in a Lambda System](notebooks/03_example_lambda_system_rwa_non_hermitian.ipynb) for an example.

(howto-li-optimization)=
## How to optimize towards a two-qubit gate up to single-qubit corrections

On many quantum computing platforms, applying arbitrary single-qubit gates is easy compared to entangling two-qubit gates. A specific entangling gate like CNOT is combined with single-qubit gates to form a universal set of gates. For a given physical system, it can be hard to know a priori which entangling gates are easy or even possible to realize. For example, trapped neutral atoms only allow for the realization of diagonal two-qubit gates {cite}`JakschPRL2000,GoerzNJP2014` like CPHASE. However, the CPHASE gate is "locally equivalent" to CNOT: only additional single-qubit operations are required to obtain one from the other. A "local-invariants functional" {cite}`MullerPRA11` defines an optimization with respect to such a local equivalence class, and thus is free to find the specific realization of a two-qubit gate that is easiest to realize.

Use {func}`krotov.objectives.gate_objectives` with `local_invariants=True` in order to construct a list of objectives suitable for an optimization using the local-invariant functional {cite}`MullerPRA11`. This optimizes towards a point in the [Weyl chamber](https://weylchamber.readthedocs.io/en/latest/tutorial.html).

The [`weylchamber` package](https://github.com/qucontrol/weylchamber) contains the suitable `chi_constructor` routines to pass to {func}`.optimize_pulses`.

The optimization towards a local equivalence class may require use of the second-order update equation, see {ref}`second-order-update`.

(howto-pe-optimization)=
## How to optimize towards an arbitrary perfect entangler

The relevant property of a gate is often its entangling power, and the requirement for a two-qubit gate in a universal set of gates is that it is a "perfect entangler". A perfect entangler can produce a maximally entangled state from a separable input state. Since 85% of all two-qubit gates are perfect entanglers {cite}`WattsE2013,MuszPRA2013`, a functional that targets an arbitrary perfect entangler {cite}`WattsPRA2015,GoerzPRA2015` solves the control problem with the least constraints.

The optimization towards an arbitrary perfect entangler is closely related to an optimization towards a point in the Weyl chamber ({ref}`howto-li-optimization`): It turns out that in the geometric representation of the [Weyl chamber](https://weylchamber.readthedocs.io/en/latest/tutorial.html), all the perfect entanglers lie within a polyhedron, and we can simply minimize the geometric distance to the surface of this polyhedron.

Use {func}`krotov.objectives.gate_objectives` with `gate='PE'` in order to construct a list of objectives suitable for an optimization using the perfect entanglers functional {cite}`WattsPRA2015,GoerzPRA2015`. This is illustrated in the notebook [Optimization towards a Perfect Entangler](notebooks/07_example_PE.ipynb).

Again, the `chi_constructor` is available in the [`weylchamber` package](https://github.com/qucontrol/weylchamber).

Both the optimization towards a local equivalence class and an arbitrary perfect entangler may require use of the second-order update equation, see {ref}`second-order-update`.

(howto-dissipative-optimization)=
## How to optimize in a dissipative system

To optimize a dissipative system, it is sufficient to set an {class}`.Objective` with a density matrix for the {attr}`~.Objective.initial_state` and {attr}`~.Objective.target`, and a Liouvillian in {attr}`.Objective.H`. See the notebook [Optimization of Dissipative Qubit Reset](notebooks/04_example_dissipative_qubit_reset.ipynb) for an example.

Instead of a Liouvillian, it is also possible to set {attr}`.Objective.H` to the system Hamiltonian, and {attr}`.Objective.c_ops` to the appropriate Lindblad operators. However, it is generally much more efficient to use {func}`krotov.objectives.liouvillian` to convert a time-dependent Hamiltonian and a list of Lindblad operators into a time-dependent Liouvillian. In either case, the `propagator` routine passed to {func}`~krotov.optimize.optimize_pulses` must be aware of and compatible with the convention for the objectives.

Specifically for gate optimization, the routine {func}`~krotov.objectives.gate_objectives` can be used to automatically set appropriate objectives for an optimization in Liouville space. The parameter `liouville_states_set` indicates that the system dynamics are in Liouville space and sets an appropriate choice of matrices that track the optimization according to Ref. {cite}`GoerzNJP2014`. See the notebook [Optimization of a Dissipative Quantum Gate](notebooks/06_example_3states.ipynb) for an example.

For weak dissipation, it may also be possible to avoid the use of density matrices altogether, and to instead use a non-Hermitian Hamiltonian. For example, you may use the effective Hamiltonian from the MCWF method {cite}`PlenioRMP1998`,

$$
\Op{H}_{\text{eff}} = \Op{H} - \frac{i}{2} \sum_k \Op{L}_k^\dagger \Op{L}_k\,,
$$

for the Hermitian Hamiltonian $\Op{H}$ and the Lindblad operators $\Op{L}_k$. Propagating $\Op{H}_{\text{eff}}$ (without quantum jumps) will lead to a decay in the norm of the state corresponding to how much dissipation the state is subjected to. Numerically, this will usually increase the value of the optimization functional (that is, the error). Thus, the optimization can be pushed towards avoiding decoherence, without explicitly performing the optimization in Liouville space. See the notebook [Optimization of a Dissipative State-to-State Transfer in a Lambda System](notebooks/03_example_lambda_system_rwa_non_hermitian.ipynb) for an example.

(howto-robust-optimization)=
## How to optimize for robust pulses

Control fields can be made robust with respect to variations in the system by performing an "ensemble optimization" {cite}`GoerzPRA2014`. The idea is to sample a representative selection of possible system Hamiltonians, and to optimize over an average of the entire ensemble. In the functional, Eq. {eq}`functional`, respectively the update Eq. {eq}`krotov_first_order_update`, the index $k$ now numbers not only the states, but also different ensemble Hamiltonians: $\Op{H}(\{\epsilon_l(t)\}) \rightarrow \{\Op{H}_k(\{\epsilon_l(t)\})\}$.

The example considered in Ref. {cite}`GoerzPRA2014` is that of a CPHASE two-qubit gate on trapped Rydberg atoms. Two classical fluctuations contribute significantly to the gate error: deviations in the pulse amplitude ($\Omega = 1$ ideally), and fluctuations in the energy of the Rydberg level ($\Delta_{\text{ryd}} = 0$ ideally). Starting from a set of objectives for the unperturbed system, see {ref}`howto-gate-optimization`, the function {func}`~krotov.objectives.ensemble_objectives` creates an extended set of objectives that duplicates the original objectives once for each Hamiltonian from a set of perturbed Hamiltonians $\Op{H}(\Omega \neq 1, \Delta_{\text{ryd}} \neq 0)$. As shown in Ref. {cite}`GoerzPRA2014`, an optimization over the average of all these objectives results in controls that are robust over a wide range of system perturbations.

A simpler example of an ensemble optimization is [Ensemble Optimization for Robust Pulses](notebooks/08_example_ensemble.ipynb), which considers a state-to-state transition in a Lambda system with a dissipative intermediary state.

(howto-spectral-constraints)=
## How to apply spectral constraints

In principle, Krotov's method can include spectral constraints while maintaining the guarantee for monotonic convergence {cite}`ReichJMO14`. However, the calculation of the pulse update with such spectral constraints requires solving a Fredholm equation of the second kind, which has not yet been implemented numerically. Thus, the `krotov` package does not support this approach (and no such support is planned).

A "cheap" alternative that usually yields good results is to apply a spectral filter to the optimized pulses after each iteration. The {func}`.optimize_pulses` function allows this via the `modify_params_after_iter` argument.

For example, the following function restricts the spectrum of each pulse to a given range:

```python
def apply_spectral_filter(tlist, w0, w1):
    """Spectral filter for real-valued pulses.

    The resulting filter function performs a Fast-Fourier-Transform (FFT) of
    each optimized pulse, and sets spectral components for angular
    frequencies below `w0` or above `w1` to zero. The filtered pulse is then
    the result of the inverse FFT, and multiplying again with the update
    shape for the pulse, to ensure that the filtered pulse still fulfills
    the required boundary conditions.

    Args:
        tlist (numpy.ndarray): Array of time grid values. All pulses must be
            defined on the intervals of this time grid
        w0 (float): The lowest allowed (angular) frequency
        w1 (float): The highest allowed (angular) frequency

    Returns:
        callable: A function that can be passed to
        `modify_params_after_iter` to apply the spectral filter.
    """

    dt = tlist[1] - tlist[0]  # assume equidistant time grid

    n = len(tlist) - 1  # = len(pulse)
    # remember that pulses are defined on intervals of tlist

    w = np.abs(np.fft.fftfreq(n, d=dt / (2.0 * np.pi)))
    # the normalization factor 2π means that w0 and w1 are angular
    # frequencies, corresponding directly to energies in the Hamiltonian
    # (ħ = 1).

    flt = (w0 <= w) * (w <= w1)
    # flt is the (boolean) filter array, equivalent to an array of values 0
    # and 1

    def _filter(**kwargs):
        # same interface as an `info_hook` function
        pulses = kwargs['optimized_pulses']
        shape_arrays = kwargs['shape_arrays']
        for (pulse, shape) in zip(pulses, shape_arrays):
            spectrum = np.fft.fft(pulse)
            # apply the filter by element-wise multiplication
            spectrum[:] *= flt[:]
            # after the inverse fft, we should also multiply with the
            # update shape function. Otherwise, there is no guarantee that
            # the filtered pulse will be zero at t=0 and t=T (assuming that
            # is what the update shape is supposed to enforce). Also, it is
            # important that we overwrite `pulse` in-place (pulse[:] = ...)
            pulse[:] = np.fft.ifft(spectrum).real * shape

    return _filter
```

This function is passed to {func}`.optimize_pulses` as, e.g.,

```python
modify_params_after_iter=apply_spectral_filter(tlist, 0, 7)
```

to constrain the spectrum of the pulse to angular frequencies $\omega \in [0, 7]$. You may want to explore how such a filter behaves in the example of the notebook [Optimization of an X-Gate for a Transmon Qubit](notebooks/05_example_transmon_xgate.ipynb).

Modifying the optimized pulses "manually" through a `modify_params_after_iter` function means that we lose all guarantees of monotonic convergence. If the optimization with a spectral filter does not converge, you should increase the value of $\lambda_a$ in the `pulse_options` that are passed to {func}`.optimize_pulses`. A larger value of $\lambda_a$ results in smaller updates in each iteration. This should also translate into the filtered pulses being closer to the unfiltered pulses, increasing the probability that the changes due to the filter do not undo the monotonic convergence. You may also find that the optimization fails if the control problem physically cannot be solved with controls in the desired spectral range. Without a good physical intuition, trial and error may be required.

(howto-limit-amplitude)=
## How to limit the amplitude of the controls

Amplitude constraints on the control can be realized indirectly through parameterization {cite}`MuellerPRA2011`. For example, consider the physical Hamiltonian $\Op{H} = \Op{H}_0 + \epsilon(t) \Op{H}_1$. The amplitude $\epsilon(t)$ is expressed in terms of an unconstrained control $u(t)$, and Krotov's method calculates the update $\Delta u(t)$ in each iteration. The {mod}`krotov.parameterizations` module provides several functions $\epsilon(u)$:

- For $\epsilon(t) \ge 0$, {class}`.SquareParameterization`:

  $$
  \epsilon(t) = u^2(t)
  $$

- For $0 \le \epsilon(t) < \epsilon_{\max}$, {class}`.TanhSqParameterization`, or the similar {class}`.LogisticSqParameterization`:

  $$
  \epsilon(t) = \epsilon_{\max} \tanh^2\left(u(t)\right)
  $$

- For $\epsilon_{\min} < \epsilon(t) < \epsilon_{\max}$, {class}`.TanhParameterization`, or the similar {class}`.LogisticParameterization`:

  $$
  \epsilon(t)
     = \frac{\epsilon_{\max} - \epsilon_{\min}}{2}
          \tanh\left(u(t)\right)
        + \frac{\epsilon_{\max} + \epsilon_{\min}}{2}
  $$

In the Hamiltonian, use a {class}`.ParameterizedAmplitude` instead of the control. Usually, the easiest way to construct it is from a guess for the physical amplitude $\epsilon(t)$:

```python
>>> import numpy as np
>>> import qutip
>>> import krotov
>>> from krotov.parameterizations import (
...     ParameterizedAmplitude, TanhParameterization
... )
>>> def guess(t, args):
...     return 0.2 * np.sin(np.pi * t / 5)
>>> ampl = ParameterizedAmplitude.from_epsilon(
...     guess, TanhParameterization(-0.5, 0.5)
... )
>>> H = [-0.5 * qutip.sigmaz(), [qutip.sigmax(), ampl]]
>>> objective = krotov.Objective(
...     initial_state=qutip.basis(2, 0), target=qutip.basis(2, 1), H=H
... )

```

The control for the optimization is $u(t)$, which is the `control` attribute of the amplitude. This is the key for the `pulse_options`:

```python
>>> tlist = np.linspace(0, 5, 100)
>>> result = krotov.optimize_pulses(
...     [objective],
...     pulse_options={ampl.control: dict(lambda_a=0.5, update_shape=1)},
...     tlist=tlist,
...     propagator='auto',
...     chi_constructor=krotov.functionals.chis_ss,
...     iter_stop=5,
... )

```

Accordingly, `result.optimized_controls` contains the values of $u(t)$, and the reported $\int g_a(t) \dd t$ is for the update $\Delta u(t)$. The {attr}`.Result.optimized_objectives` contain the amplitude for the optimized $u(t)$, so that their {meth}`~.Objective.mesolve` and {meth}`~.Objective.propagate` methods simulate the dynamics for the physical amplitude. Use {func}`.discretize` to obtain the values of $\epsilon(t)$:

```python
>>> opt_ampl = result.optimized_objectives[0].H[1][1]
>>> epsilon = krotov.conversions.discretize(opt_ampl, tlist)
>>> assert np.all(np.abs(epsilon) < 0.5)

```

See the notebook [Optimization with Amplitude Constraints](notebooks/10_example_amplitude_constraints.ipynb) for a full example.

There are two caveats. First, in the update equation {eq}`krotov_first_order_update`, we now have the term

$$
\Bigg(
      \left.\frac{\partial \Op{H}}{\partial u}\right\vert_{{\scriptsize \begin{matrix}\phi^{(i+1)}(t)\\u^{(i+1)}(t)\end{matrix}}}
\Bigg)
=
\Bigg(
      \left.\frac{\partial \epsilon}{\partial u}\frac{\partial \Op{H}}{\partial \epsilon}\right\vert_{{\scriptsize \begin{matrix}\phi^{(i+1)}(t)\\u^{(i+1)}(t)\end{matrix}}}
\Bigg)
$$

on the right-hand side. As the dependence of $\epsilon(t)$ on $u(t)$ is non-linear, we are left with a dependency on the unknown updated control $u^{(i+1)}(t)$. We resolve this by approximating $u^{(i+1)}(t) \approx u^{(i)}(t)$. This requires a sufficiently small update $\Delta u(t)$, and thus a sufficiently large value of $\lambda_a$. If the value of the functional increases in any iteration, increase $\lambda_a$. Note that a suitable value may be very different from that for optimizing $\epsilon(t)$ directly, as $\lambda_a$ now applies to $u(t)$.

Second, the update is proportional to $\partial\epsilon/\partial u$, and thus vanishes where that derivative is zero. This is the case where $\epsilon(t)$ reaches $\epsilon_{\min}$ or $\epsilon_{\max}$, and also where $u(t) = 0$ for the parameterizations that are quadratic in $u$ around zero ({class}`.SquareParameterization`, {class}`.TanhSqParameterization`, and {class}`.LogisticSqParameterization`). The optimization cannot change the control at these points, so the guess should avoid them, except where it has to be zero, e.g., at the beginning and end of the pulse.

The same mechanism can describe a physical coupling that is non-linear in the control. For example, with a control function `u`, the Hamiltonian

```python
>>> from krotov.parameterizations import SquareParameterization
>>> def u(t, args):
...     return 0.2 * np.sin(np.pi * t / 5)
>>> u_squared = ParameterizedAmplitude(u, SquareParameterization())
>>> H = [-0.5 * qutip.sigmaz(), [qutip.sigmax(), u], [qutip.sigmaz(), u_squared]]

```

has a single control $u(t)$ that couples both linearly to $\Op{\sigma}_x$ and quadratically to $\Op{\sigma}_z$. For functions other than the predefined ones, subclass {class}`.PulseParameterization`.

## How to parallelize the optimization

Krotov's method is inherently parallel across different objectives. See {mod}`krotov.parallelization`.

It is exceedingly important to ensure that you do not use any accidental nested parallelization. The {mod}`numpy` library is often eager to run in a multi-threaded mode that does not combine well with the process-based parallelization in {mod}`krotov.parallelization`. See {ref}`howto-limit-threadpool`.

(howto-limit-threadpool)=
## How to avoid over-subscribing the CPU when using parallelization

A common caveat of parallelization is that the number of numerically intensive threads or processes should not be larger than the number of CPUs on the machine. "Oversubscribing" the CPUs can make a parallelized program run slower by orders of magnitude compared to a serial program!

One consequence of this realization is that *nested parallelization* must be tightly controlled: If your program uses process-based parallelization (and assuming each process can tax a CPU core at 100%), then you must prevent multiple threads within each process. Depending on how they were compiled, some of Python's low-level numerical libraries ({mod}`numpy` in particular) are eager to run in a multi-threaded mode, and it can be surprisingly difficult to convince them not to do this. In general, you can [set environment variables to force low-level numerical code into single-threaded mode](https://stackoverflow.com/questions/30791550/limit-number-of-threads-in-numpy/31622299#31622299):

```shell
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export OMP_NUM_THREADS=1
```

It may be a good idea to set these variables in your `.bashrc` (or the equivalent for whatever shell you are using), and only change their values when you specifically want to enable multi-threaded execution. You can sometimes set these variables inside a Python script or notebook, but you must do so before importing {mod}`numpy`.

The [threadpoolctl](https://github.com/joblib/threadpoolctl) Python package is another option for eliminating unexpected multi-threading. The functions in {mod}`krotov.parallelization` use this package internally to suppress low-level threads. For example, when using {func}`krotov.parallelization.parallel_map`, you can expect the execution to be limited to the given `num_cpus`. Also, {func}`.optimize_pulses` by default limits multi-threading, cf. the `limit_thread_pool` argument. Lastly, {func}`krotov.propagators.expm` ensures that the matrix exponentiation is calculated in a single thread.

Always monitor your processes in a tool like [htop](https://htop.dev) to watch out for unexpected CPU usage.

(howto-store-result)=
## How to prevent losing an optimization result

Optimizations usually take several hundred to several thousand iterations to fully converge. Thus, the {func}`.optimize_pulses` routine may require significant runtime (often multiple days for large problems). Once an optimization has completed, you are strongly encouraged to store the result to disk, using {meth}`.Result.dump`. You may also consider using {func}`.dump_result` during the `check_convergence` step to dump the current state of the optimization to disk at regular intervals. This protects you from losing work if the optimization is interrupted in any way, like an unexpected crash.

In order to continue after such a crash, you can restore a {class}`.Result` object containing the recent state of the optimization using {meth}`.Result.load` (with the original `objectives` and `finalize=True` if the dump file originates from {func}`.dump_result`). You may then call {func}`.optimize_pulses` and pass the loaded {class}`.Result` object as `continue_from`. The new optimization will start from the most recent optimized controls as a guess, and continue to count iterations from the previous result. See {ref}`howto-continue-optimization` for further details.

You can also end an optimization early on purpose, with `Ctrl-C` in a terminal, or with "Interrupt Kernel" in a Jupyter notebook. In this case, {func}`.optimize_pulses` returns the {class}`.Result` from the last completed iteration, with `"Interrupted by user"` as the {attr}`~.Result.message`. You can analyze or store that result as usual, and pass it as `continue_from` to resume the optimization. Only an interrupt before the end of the initial forward propagation raises a {exc}`KeyboardInterrupt`.

Note that the interrupt does not stop the code that follows the optimization. In a notebook, "Run All" continues with the next cell. Similarly, a script that runs several optimizations in a loop continues with the next one, unless you check the result:

```python
if result.message.startswith("Interrupted"):
    break
```

(howto-continue-optimization)=
## How to continue from a previous optimization

See {ref}`howto-store-result` for how to continue from an optimization that ended (crashed) prematurely. Even when an optimization has completed normally, you may still want to continue with further iterations, either because you find that the original `iter_stop` was insufficient to reach full convergence, or because you would like to modify some parameters, like the $\lambda_a$ values for each control. In this case, you can again call {func}`.optimize_pulses` and pass the {class}`.Result` object from the previous optimization as `continue_from`. Note that while you are free to change the `pulse_options` between the two optimizations, the `objectives` must remain the same. The functional (`chi_constructor`) and the `info_hook` should also remain the same (otherwise, you may end up with inconsistencies in your {class}`.Result`). The {class}`.Result` object returned by the second optimization will include all the data from the first optimization.

## How to maximize numerical efficiency

For systems of non-trivial size, the main numerical effort should be in the simulation of the system dynamics. Every iteration of Krotov's method requires a full backward propagation and a full forward propagation of the states associated with each objective, see {mod}`krotov.propagators`. Therefore, the numerical efficiency depends on the `propagator` that is passed to {func}`~krotov.optimize.optimize_pulses`.

Use `propagator='auto'`, or one of the specific methods listed in {func}`krotov.propagators.init_prop`. With these, the propagation works directly on preallocated arrays. In contrast, if `propagator` is a function such as {func}`krotov.propagators.expm`, every time step has to create new QuTiP objects. For small and medium-sized systems, this overhead is much larger than the effort for the actual propagation.

To compare the methods for a particular system, time them with {func}`krotov.propagators.init_prop`, or with a small number of iterations of the optimization. The following guidelines apply:

- The effort of `'cheby'` and `'taylor'` is proportional to the number of matrix-vector products in each time step. This number grows with the norm of the Hamiltonian or Liouvillian multiplied by the time step. Thus, use a rotating frame, and avoid large constant energies that do not affect the dynamics.
- Both methods take advantage of sparse operators.
- A function for `mu`, `overlap`, or `storage` adds the overhead of converting the states to QuTiP objects. Do not set these options unless you need to.

If none of the available methods are a good fit, you can implement your own as a subclass of {class}`krotov.propagators.PWCPropagator`.

## How to deal with the optimization running out of memory

Krotov's method requires the storage of at least one set of propagated states over the entire time grid, for each objective. For the second-order update equation, up to three sets of stored states per objective may be required. In particular, for larger systems and dynamics in Liouville space, the memory required for storing these states may be prohibitively expensive.

The {func}`~krotov.optimize.optimize_pulses` function accepts a `storage` parameter to which a constructor for an array-like container can be passed wherein the propagated states will be stored. It is possible to pass custom out-of-memory storage objects, such as [Dask](https://docs.dask.org/en/latest/) arrays. This may carry a significant penalty in runtime, however, as states will have to be read from disk, or across the network.

## How to avoid the overhead of QuTiP objects

If you know what you are doing, it is possible to set up an {class}`.Objective` without any {class}`qutip.Qobj` instances, using arbitrary low-level objects instead. See the notebook [Optimization with numpy Arrays](notebooks/09_example_numpy.ipynb) for an example.
