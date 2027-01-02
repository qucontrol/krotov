r"""Routines for `mu` in {func}`.optimize_pulses`.

The first-order Krotov update equation is usually written as

$$
\Delta \epsilon(t) \propto \Im
\Bigg\langle
  \chi_k^{(i)}(t)
\Bigg\vert
  \Bigg(
     \left.\frac{\partial \Op{H}}{\partial \epsilon}\right\vert_{
         {\scriptsize \begin{matrix}
             \phi^{(i+1)}(t)\\\epsilon^{(i+1)}(t)
         \end{matrix}}}
  \Bigg)
\Bigg\vert
  \phi_k^{(i+1)}(t)
\Bigg\rangle\,,
$$

where $\ket{\chi_k}$ are states backward-propagated from a boundary condition
determined by the functional, $\ket{\phi_k}$ are forward-propagated from the
initial states, and $\frac{\partial \Op{H}}{\partial \epsilon}$ is the
derivative of the Hamiltonian with respect to the field. However, this is true
only for Hilbert-space states evolving under a Schrödinger equation.

More generally (e.g., when the states $\chi_k$ and $\phi_k$ are density
matrices and the equation of motion is the master equation in Lindblad form),
the correct formulation is

$$
\frac{\partial \Op{H}}{\partial \epsilon}
\rightarrow
\mu = \frac{\partial H}{\partial \epsilon}\,,
$$

where $H$ is now the abstract operator appearing in the equation of motion of
the abstract state

$$
\dot\phi_k(t) = -i H \phi_k(t)\,.
$$

For density matrices, we have

$$
\frac{\partial}{\partial t}\Op{\rho}_k(t) = \Liouville \Op{\rho}_k(t)\,,
$$

and thus $H = i \Liouville$.

To allow for arbitrary equations of motion, a routine `mu` may be passed to
{func}`.optimize_pulses` that returns the abstract operator $\mu$ as a
{class}`qutip.Qobj`, or alternatively as a callable that takes $\phi_k$ as its
argument and evaluates $\mu \phi_k$. The default `mu` is
{func}`.derivative_wrt_pulse`, which covers the most common equations of
motion:

- standard Schrödinger equation
- master equation, where either the `H` attribute of the objective contains a
  Hamiltonian and there are Lindblad operators in `c_ops`, or the `H` attribute
  contains a super-operator $\Liouville$ directly (the case discussed above).

Any operator that is used as a state is assumed to be a density matrix. Thus,
propagating an operator $\Op{U}$ with the equation of motion
$\dot{\Op{U}} = -i \Op{H} \Op{U}$ requires a custom `mu`.

Alternative implementations of `mu` must have the same signature as
{func}`.derivative_wrt_pulse`, but should only be required in rare
circumstances, such as when the derivative depends on the states (or if you can
provide a more efficient problem-specific implementation).

If the Hamiltonian or Liouvillian contains a {class}`.ParameterizedAmplitude`
$\epsilon(u(t))$, the `pulses` are the values of $u(t)$, and `mu` is the
derivative with respect to $u$,

$$
\mu
= \frac{\partial H}{\partial u}
= \frac{\partial \epsilon}{\partial u}
  \frac{\partial H}{\partial \epsilon}\,.
$$

The default `mu` takes this into account. An alternative implementation must
include the factor $\partial \epsilon / \partial u$, cf.
{meth}`.PulseParameterization.derivative`.
"""

import qutip

from .parameterizations import _get_parameterization

__all__ = ['derivative_wrt_pulse']
__private__ = []


def derivative_wrt_pulse(
    objectives, i_objective, pulses, pulses_mapping, i_pulse, time_index
):
    r"""Calculate ∂H/∂ϵ for the standard equations of motion.

    Arguments:

    - `objectives` (`list`): List of {class}`.Objective` instances
    - `i_objective` (`int`): The index of the objective in `objectives` for
      whose equation of motion the derivative should be calculated.
    - `pulses` (`list`): The list of pulses occurring in `objectives`
    - `pulses_mapping` (`list`): The mapping of elements of `pulses` to the
      components of `objectives`, as returned by
      {func}`.extract_controls_mapping`
    - `i_pulse` (`int`): The index of the pulse in `pulses` for which to
      calculate the derivative
    - `time_index` (`int`): The index of the value in `pulses[i_pulse]` that
      should be plugged in to ∂H/∂ϵ. This matters only if `objectives` contain
      a {class}`.ParameterizedAmplitude`, see {mod}`krotov.mu`. Otherwise, the
      equation of motion is linear in the controls.

    Returns the quantum operator or super-operator that represents ∂H/∂ϵ, or
    ∂H/∂u for the control u(t) of a {class}`.ParameterizedAmplitude`
    (`callable`). In general, the return type can be any callable `mu` so that
    `mu(state)` calculates the result of applying ∂H/∂ϵ to `state`. In most
    cases, a {class}`qutip.Qobj` will be returned, which is just the most
    convenient example of an appropriate callable.

    This function covers the following cases:

    - the {attr}`.Objective.H` attribute of the objective contains a
      Hamiltonian, and there are no {attr}`.Objective.c_ops` (Schrödinger
      equation: the abstract H in ∂H/∂ϵ is the Hamiltonian directly). If the
      states are density matrices, the abstract H is the commutator with the
      Hamiltonian, i.e., $i \Liouville$ as below without any $\Op{L}_i$.

    - the {attr}`.Objective.H` attribute of the objective contains a
      Hamiltonian $\Op{H}$, and there are Lindblad operators $\Op{L}_i$ in
      {attr}`.Objective.c_ops` (master equation in Lindblad form). The abstract
      H is $i \Liouville$ for the Liouvillian defined as

      $$
      \Liouville[\Op{\rho}] =
      -i[\Op{H},\Op{\rho}]+\sum_{i} \left(
          \Op{L}_i \Op{\rho} \Op{L}_i^\dagger -
          \frac{1}{2} \left\{
              \Op{L}_i^\dagger \Op{L}_i, \Op{\rho}\right\} \right)
      $$

    - the {attr}`.Objective.H` attribute of the objective contains a
      super-operator $\Liouville$, and there are no {attr}`.Objective.c_ops`
      (general master equation). The abstract H is again $i \Liouville$.
    """
    objective = objectives[i_objective]
    ham_mapping = pulses_mapping[i_objective][0][i_pulse]
    eqm_factor = -1j  # the factor in front of objective.H in the eqm
    if len(ham_mapping) == 0:
        return lambda state: 0 * state
    else:
        terms = []
        for i in ham_mapping:
            op, ampl = objective.H[i]
            parameterization = _get_parameterization(ampl)
            if parameterization is not None:
                u = pulses[i_pulse][time_index]
                op = float(parameterization.derivative(u)) * op
            terms.append(op)
        mu = terms[0]
        if mu.type == 'super':
            eqm_factor = 1
            mu *= 1j
        for op in terms[1:]:
            mu += (1j * eqm_factor) * op
    for i_c_op in range(len(objective.c_ops)):
        if len(pulses_mapping[i_objective][i_c_op + 1][i_pulse]) != 0:
            raise NotImplementedError(
                "Time-dependent collapse operators not implemented"
            )
    if mu.type == 'oper':
        state_type = getattr(objective.initial_state, 'type', None)
        if state_type == 'oper':
            # ∂(iL)/∂ϵ is the commutator with ∂H/∂ϵ
            return 1j * qutip.liouvillian(mu)
    return mu
