import math
import pytest

from benchmarks.SP10_BM03.sp10_bm03 import (
    certify, differentiated_residual, exact_coefficients,
    primal_residual, run_grid, sensitivity_defect_forcing,
    sensitivity_error, state_error,
)


def test_initial_representation_error_is_nonzero():
    assert state_error(0.0, 0.3) == pytest.approx(math.sqrt(0.15**2+0.1**2+0.2**2))


def test_primal_residual_is_nonzero_and_multimode():
    r = primal_residual(0.2, 0.9)
    assert sum(x*x for x in r) > 0
    assert r[0] != 0 and r[1] != 0
    assert r[2] == 0  # omitted mode has no reduced coefficient


def test_differentiated_residual_and_sensitivity_forcing_identity():
    q = differentiated_residual(0.17, 0.8)
    forcing = sensitivity_defect_forcing(0.17, 0.8)
    u = exact_coefficients(0.17, 0.8)
    expected = tuple( k*k*x for k,x in zip((1,2,4),u))
    assert forcing == pytest.approx(expected)
    assert q[0] != 0 and q[1] != 0


def test_analytic_bounds_dominate_dense_grid():
    cert = certify()
    grid = run_grid(mu_intervals=240, t_intervals=480)
    assert grid["grid_state_max"] <= cert["state_bound"] + 1e-12
    assert grid["grid_sensitivity_max"] <= cert["sensitivity_bound"] + 1e-12
    assert cert["initial_state_error"] > 0


def test_sensitivity_error_has_nonzero_initial_derivative_later():
    assert sensitivity_error(0.0, 0.4) == 0.0
    assert sensitivity_error(0.2, 0.4) > 0.0


def test_invalid_interval_rejected():
    with pytest.raises(ValueError):
        certify(mu_min=1.0, mu_max=0.0)
