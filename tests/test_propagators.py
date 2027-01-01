"""Tests for `krotov.propagators`."""

import numpy as np
import pytest
import qutip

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
