r"""Parameterized control amplitudes, e.g., to limit the values of a control.

Krotov's method places no limits on the values of the optimized controls. A
constraint such as $\epsilon(t) \ge 0$ can be realized indirectly, by
expressing the physical amplitude $\epsilon(t)$ through an unconstrained
control $u(t)$. For example, $\epsilon(t) = u^2(t)$ is never negative.

To optimize $u(t)$, use a {class}`.ParameterizedAmplitude` instead of a control
in the Hamiltonian or Liouvillian:

```python
>>> import qutip
>>> from krotov.parameterizations import (
...     ParameterizedAmplitude, SquareParameterization
... )
>>> u = lambda t, args: 0.5
>>> ampl = ParameterizedAmplitude(u, SquareParameterization())
>>> H = [qutip.sigmaz(), [qutip.sigmax(), ampl]]

```

The control is now `u`, which is the key for the `pulse_options` in
{func}`.optimize_pulses`. Likewise, all controls and pulses in the
{class}`.Result` are values of $u(t)$. To get the values of the physical
amplitude, use {func}`.discretize`:

```python
>>> import numpy as np
>>> from krotov.conversions import discretize
>>> print(discretize(ampl, tlist=np.linspace(0, 10, 3)))
[0.25 0.25 0.25]

```

The same control may occur in several terms of the Hamiltonian, both directly
and with different parameterizations. This allows for couplings that are
non-linear in the control.

| Parameterization                     | Limits                             |
| ------------------------------------ | ---------------------------------- |
| {class}`.SquareParameterization`     | $0$, $\infty$                      |
| {class}`.TanhParameterization`       | $\epsilon_{\min}$, $\epsilon_{\max}$ |
| {class}`.TanhSqParameterization`     | $0$, $\epsilon_{\max}$             |
| {class}`.LogisticParameterization`   | $\epsilon_{\min}$, $\epsilon_{\max}$ |
| {class}`.LogisticSqParameterization` | $0$, $\epsilon_{\max}$             |

For any other function $\epsilon(u)$, define a subclass of
{class}`.PulseParameterization`.

See {ref}`howto-limit-amplitude` for how to use these in an optimization.
"""

import copy
import inspect
import sys
import warnings
from abc import ABC, abstractmethod
from dataclasses import dataclass

import numpy as np
import qutip

__all__ = [
    'ParameterizedAmplitude',
    'PulseParameterization',
    'SquareParameterization',
    'TanhParameterization',
    'TanhSqParameterization',
    'LogisticParameterization',
    'LogisticSqParameterization',
]
__private__ = []


class PulseParameterization(ABC):
    r"""Abstract base class for a function $\epsilon(u)$.

    The function must be real-valued, and must not depend explicitly on time.
    All methods must accept both a number and an array of values.

    For example, for a term that is cubic in the control:

    ```python
    >>> from dataclasses import dataclass
    >>> @dataclass(frozen=True)
    ... class CubicParameterization(PulseParameterization):
    ...     def epsilon_of_u(self, u):
    ...         return u**3
    ...     def derivative(self, u):
    ...         return 3 * u**2
    >>> CubicParameterization().epsilon_of_u(2.0)
    8.0

    ```

    Two instances of the same class with equal attributes are considered the
    same function. Thus, all parameters of the function must be attributes, and
    they must not change after the instantiation.
    """

    @abstractmethod
    def epsilon_of_u(self, u):
        r"""The physical amplitude $\epsilon(u)$."""

    @abstractmethod
    def derivative(self, u):
        r"""The derivative $\partial\epsilon/\partial u$, as a function of $u$
        (not $\epsilon$)."""

    def u_of_epsilon(self, epsilon):
        r"""A value $u$ for the given amplitude $\epsilon(u)$.

        This is used only for {meth}`.ParameterizedAmplitude.from_epsilon`, and
        does not have to be implemented otherwise.
        """
        msg = "%s does not implement u_of_epsilon" % self.__class__.__name__
        raise NotImplementedError(msg)


@dataclass(frozen=True)
class SquareParameterization(PulseParameterization):
    r"""The parameterization $\epsilon(u) = u^2$, for $\epsilon \ge 0$.

    Since $\partial\epsilon/\partial u = 0$ for $u=0$, the optimization cannot
    change a control where it is exactly zero.
    """

    def epsilon_of_u(self, u):
        return u**2

    def derivative(self, u):
        return 2 * u

    def u_of_epsilon(self, epsilon):
        return np.sqrt(_clip(epsilon, 0.0, np.inf, self))


@dataclass(frozen=True)
class TanhParameterization(PulseParameterization):
    r"""A parameterization for $\epsilon_{\min} < \epsilon < \epsilon_{\max}$.

    $$
    \epsilon(u)
    = \frac{\epsilon_{\max} - \epsilon_{\min}}{2} \tanh(u)
      + \frac{\epsilon_{\max} + \epsilon_{\min}}{2}
    $$

    The derivative $\partial\epsilon/\partial u$ vanishes as $\epsilon$
    approaches one of the limits. Thus, a guess should not be too close to
    them.

    Arguments:

    - `eps_min` (`float`): value for {attr}`eps_min`
    - `eps_max` (`float`): value for {attr}`eps_max`
    """

    eps_min: float
    r"""The lower limit $\epsilon_{\min}$"""

    eps_max: float
    r"""The upper limit $\epsilon_{\max}$"""

    def __post_init__(self):
        _check_limits(self.eps_min, self.eps_max)

    def epsilon_of_u(self, u):
        return _tanh(u, self.eps_min, self.eps_max)

    def derivative(self, u):
        return 0.5 * (self.eps_max - self.eps_min) * _sech_sq(u)

    def u_of_epsilon(self, epsilon):
        epsilon = _clip(epsilon, self.eps_min, self.eps_max, self)
        return _arctanh(epsilon, self.eps_min, self.eps_max)


@dataclass(frozen=True)
class TanhSqParameterization(PulseParameterization):
    r"""A parameterization for $0 \le \epsilon < \epsilon_{\max}$.

    $$
    \epsilon(u) = \epsilon_{\max} \tanh^2(u)
    $$

    Since $\partial\epsilon/\partial u = 0$ for $u=0$, the optimization cannot
    change a control where it is exactly zero. The derivative also vanishes as
    $\epsilon$ approaches $\epsilon_{\max}$.

    Arguments:

    - `eps_max` (`float`): value for {attr}`eps_max`
    """

    eps_max: float
    r"""The upper limit $\epsilon_{\max}$"""

    def __post_init__(self):
        _check_limits(0.0, self.eps_max)

    def epsilon_of_u(self, u):
        return self.eps_max * np.tanh(u) ** 2

    def derivative(self, u):
        return 2 * self.eps_max * np.tanh(u) * _sech_sq(u)

    def u_of_epsilon(self, epsilon):
        epsilon = _clip(epsilon, 0.0, self.eps_max, self)
        return _arctanh_sqrt(epsilon, self.eps_max)


@dataclass(frozen=True)
class LogisticParameterization(PulseParameterization):
    r"""A parameterization for $\epsilon_{\min} < \epsilon < \epsilon_{\max}$.

    $$
    \epsilon(u)
    = \frac{\epsilon_{\max} - \epsilon_{\min}}{1 + e^{-k u}} + \epsilon_{\min}
    $$

    This is the {class}`.TanhParameterization` with $u$ scaled by $k/2$. Like
    for that function, a guess should not be too close to the limits.

    Arguments:

    - `eps_min` (`float`): value for {attr}`eps_min`
    - `eps_max` (`float`): value for {attr}`eps_max`
    - `k` (`float`): value for {attr}`k`
    """

    eps_min: float
    r"""The lower limit $\epsilon_{\min}$"""

    eps_max: float
    r"""The upper limit $\epsilon_{\max}$"""

    k: float = 1.0
    """The steepness $k$"""

    def __post_init__(self):
        _check_limits(self.eps_min, self.eps_max)
        _check_steepness(self.k)

    def epsilon_of_u(self, u):
        return _tanh(0.5 * self.k * u, self.eps_min, self.eps_max)

    def derivative(self, u):
        factor = 0.25 * self.k * (self.eps_max - self.eps_min)
        return factor * _sech_sq(0.5 * self.k * u)

    def u_of_epsilon(self, epsilon):
        epsilon = _clip(epsilon, self.eps_min, self.eps_max, self)
        return 2 * _arctanh(epsilon, self.eps_min, self.eps_max) / self.k


@dataclass(frozen=True)
class LogisticSqParameterization(PulseParameterization):
    r"""A parameterization for $0 \le \epsilon < \epsilon_{\max}$.

    $$
    \epsilon(u)
    = \epsilon_{\max} \left( \frac{2}{1 + e^{-k u}} - 1 \right)^2
    $$

    This is the {class}`.TanhSqParameterization` with $u$ scaled by $k/2$. Like
    for that function, the optimization cannot change a control where it is
    exactly zero.

    Arguments:

    - `eps_max` (`float`): value for {attr}`eps_max`
    - `k` (`float`): value for {attr}`k`
    """

    eps_max: float
    r"""The upper limit $\epsilon_{\max}$"""

    k: float = 1.0
    """The steepness $k$"""

    def __post_init__(self):
        _check_limits(0.0, self.eps_max)
        _check_steepness(self.k)

    def epsilon_of_u(self, u):
        return self.eps_max * np.tanh(0.5 * self.k * u) ** 2

    def derivative(self, u):
        x = 0.5 * self.k * u
        return self.k * self.eps_max * np.tanh(x) * _sech_sq(x)

    def u_of_epsilon(self, epsilon):
        epsilon = _clip(epsilon, 0.0, self.eps_max, self)
        return 2 * _arctanh_sqrt(epsilon, self.eps_max) / self.k


class ParameterizedAmplitude:
    r"""The amplitude $\epsilon(t) = \epsilon(u(t))$ for a control $u(t)$.

    Use this instead of a control in the nested list for a Hamiltonian or
    Liouvillian. The solvers in QuTiP do not support such a Hamiltonian
    directly. Use {meth}`.Objective.mesolve` instead.

    Arguments:

    - `control` (`callable`, `numpy.ndarray`, or `str`): value for
      {attr}`control`
    - `parameterization` ({class}`.PulseParameterization`): value for
      {attr}`parameterization`

    Two amplitudes with the same `control` are not independent: the
    optimization takes into account how each of them depends on $u(t)$.
    """

    control: object
    """The control $u(t)$, in any of the formats for a control that is used
    directly."""

    parameterization: PulseParameterization
    r"""The function $\epsilon(u)$"""

    def __init__(self, control, parameterization):
        if isinstance(control, ParameterizedAmplitude):
            msg = "The control must not be a ParameterizedAmplitude"
            raise TypeError(msg)
        if not isinstance(parameterization, PulseParameterization):
            msg = (
                "The parameterization must be a PulseParameterization "
                "instance, not %r" % (parameterization,)
            )
            raise TypeError(msg)
        if isinstance(control, list):
            control = np.array(control)
        if not (callable(control) or isinstance(control, (np.ndarray, str))):
            msg = (
                "The control must be a function, an array, a string, or a "
                "qutip.Coefficient, not %r" % (control,)
            )
            raise TypeError(msg)
        self.control = control
        self.parameterization = parameterization

    @classmethod
    def from_epsilon(cls, epsilon, parameterization):
        r"""Construct the amplitude from a guess for $\epsilon(t)$.

        Arguments:

        - `epsilon` (`callable` or `numpy.ndarray`): The physical amplitude, as
          a function or an array of values on the time grid. Any value outside
          of the range of the `parameterization` is clipped, with a warning.
          For a function, this happens when the control is evaluated.
        - `parameterization` ({class}`.PulseParameterization`): The function
          $\epsilon(u)$

        Returns a {class}`.ParameterizedAmplitude` with a new
        {attr}`control` that is a function with the same signature as
        `epsilon`, respectively an array.

        For an array, the conversion to $u(t)$ is for the values on the
        intervals of the time grid, see {func}`.control_onto_interval`. Thus,
        the elements of {attr}`control` are not exactly the $u(t)$ for the
        corresponding elements of `epsilon`.

        Raises:

        - {exc}`TypeError`: If `epsilon` is a string or a `qutip.Coefficient`
        - {exc}`ValueError`: If `epsilon` is an array with complex values

        ```python
        >>> guess = lambda t, E0: E0 * t
        >>> ampl = ParameterizedAmplitude.from_epsilon(
        ...     guess, TanhParameterization(-1.0, 1.0)
        ... )
        >>> print("%.3f" % ampl.control(0.5, E0=1.0))  # arctanh(0.5)
        0.549

        ```
        """
        if isinstance(epsilon, (str, qutip.Coefficient)):
            msg = (
                "epsilon must be a function or an array, not a string or a "
                "qutip.Coefficient. Instantiate ParameterizedAmplitude "
                "directly, with a string for the control u(t)"
            )
            raise TypeError(msg)
        if callable(epsilon):
            control = _ControlFromEpsilon(epsilon, parameterization)
        else:
            if np.iscomplexobj(epsilon):
                raise ValueError("The values of epsilon must be real-valued")
            values = np.asarray(epsilon, dtype=np.float64)
            control = _array_from_epsilon(values, parameterization)
        return cls(control, parameterization)

    def with_control(self, control):
        """A new amplitude with the same {attr}`parameterization`, but a
        different `control`."""
        return self.__class__(control, self.parameterization)

    def __repr__(self):
        return "%s(%r, %r)" % (
            self.__class__.__name__,
            self.control,
            self.parameterization,
        )


class _ControlFromEpsilon:
    """The control $u(t)$ for a function `epsilon`.

    This is a class instead of a closure so that it can be pickled. Otherwise,
    it behaves like a function: a copy is the same object, and thus still the
    same control.
    """

    def __init__(self, epsilon, parameterization):
        self.epsilon = epsilon
        self.parameterization = parameterization

    @property
    def __signature__(self):
        # Required for passing any `args` to `epsilon`
        try:
            return inspect.signature(self.epsilon)
        except (TypeError, ValueError) as exc_info:
            raise AttributeError("No signature") from exc_info

    def __call__(self, *args, **kwargs):
        epsilon = self.epsilon(*args, **kwargs)
        return self.parameterization.u_of_epsilon(epsilon)

    def __copy__(self):
        return self

    def __deepcopy__(self, memo):
        return self

    def __repr__(self):
        return "<control for epsilon=%r>" % (self.epsilon,)


def _array_from_epsilon(epsilon, parameterization):
    """The control $u(t)$ for an array `epsilon` of values on the time grid.

    The optimization converts the control to a pulse on the intervals of the
    time grid with `control_onto_interval`. That conversion is numerically
    stable only if the values are smooth: after any jump, the pulse alternates
    between two values. Near the limits of the `parameterization`, $u$ changes
    rapidly even if `epsilon` is smooth. Therefore, we have to calculate $u$
    from the pulse for `epsilon`.
    """
    # `conversions` depends on this module
    from .conversions import control_onto_interval, pulse_onto_tlist

    f = parameterization
    u = f.u_of_epsilon(epsilon)  # may show a warning
    epsilon = f.epsilon_of_u(u)
    pulse = control_onto_interval(epsilon)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        u = f.u_of_epsilon(pulse)
        tolerance = 1e-8 * np.max(np.abs(epsilon))
        if np.any(np.abs(f.epsilon_of_u(u) - pulse) > tolerance):
            # The pulse may exceed the limits even if `epsilon` does not. The
            # average of neighboring points is always within the limits.
            pulse[1:-1] = 0.5 * (epsilon[1:-2] + epsilon[2:-1])
            u = f.u_of_epsilon(pulse)
    return pulse_onto_tlist(u)


def _is_same_parameterization(a, b):
    """Whether `a` and `b` (which may be `None`) are the same function."""
    # A dataclass with an array as an attribute does not support `==`
    return a is b or (
        type(a) is type(b) and _is_equal(a.__getstate__(), b.__getstate__())
    )


def _is_equal(a, b):
    """Compare attributes that may contain numpy arrays."""
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return len(a) == len(b) and all(map(_is_equal, a, b))
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(_is_equal(a[k], b[k]) for k in a)
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        return np.array_equal(a, b)
    return a is b or bool(a == b)


def _check_real(ampl, u):
    """Raise a `ValueError` if the amplitude is complex for the values `u`."""
    f = ampl.parameterization
    if np.iscomplexobj(f.epsilon_of_u(u)) or np.iscomplexobj(f.derivative(u)):
        msg = (
            "The amplitude %r must be real-valued. Use separate amplitudes "
            "with the same control for the real and imaginary part" % (ampl,)
        )
        raise ValueError(msg)


def _get_control(item):
    """The control for a time-dependent coefficient in a Hamiltonian."""
    if isinstance(item, ParameterizedAmplitude):
        return item.control
    return item


def _get_parameterization(item):
    """The parameterization for a coefficient, or `None` if the coefficient is
    the control itself."""
    if isinstance(item, ParameterizedAmplitude):
        return item.parameterization
    return None


def _replace_control(item, control):
    """Replace the control in a time-dependent coefficient."""
    if isinstance(item, ParameterizedAmplitude):
        # The `control` may be a placeholder, which `__init__` would reject
        item = copy.copy(item)
        item.control = control
        return item
    return control


_EPS = sys.float_info.epsilon


def _check_limits(eps_min, eps_max):
    if not (np.isfinite([eps_min, eps_max]).all() and eps_min < eps_max):
        msg = "The limits must be finite, with %r < %r" % (eps_min, eps_max)
        raise ValueError(msg)


def _check_steepness(k):
    if not (np.isfinite(k) and k > 0):
        raise ValueError("The steepness k must be positive, not %r" % k)


def _clip(epsilon, eps_min, eps_max, parameterization):
    """Clip `epsilon` to the given limits.

    Must be called directly from `u_of_epsilon`, for the `stacklevel`.
    """
    # Shape functions may have rounding errors around zero
    tolerance = 1e-10
    if np.isfinite(eps_max):
        tolerance *= eps_max - eps_min
    elif np.ndim(epsilon) > 0:
        tolerance *= np.max(np.abs(epsilon))
    if np.any(epsilon < eps_min - tolerance) or np.any(
        epsilon > eps_max + tolerance
    ):
        # A function is evaluated separately for every point in time. Python
        # shows the warning only once if the message is always the same.
        msg = "Values outside the range of %r are clipped" % parameterization
        warnings.warn(msg, stacklevel=4)
    return np.clip(epsilon, eps_min, eps_max)


def _tanh(x, eps_min, eps_max):
    values = eps_min + 0.5 * (eps_max - eps_min) * (1 + np.tanh(x))
    return np.clip(values, eps_min, eps_max)  # eliminate rounding errors


def _arctanh(epsilon, eps_min, eps_max):
    val = 2 * (epsilon - eps_min) / (eps_max - eps_min) - 1
    return np.arctanh(np.clip(val, -1 + _EPS, 1 - _EPS))  # finite


def _arctanh_sqrt(epsilon, eps_max):
    return np.arctanh(np.sqrt(np.clip(epsilon / eps_max, 0.0, 1 - _EPS)))


def _sech_sq(x):
    # The limit of 300 avoids an overflow
    return 1 / np.cosh(np.clip(x, -300, 300)) ** 2
