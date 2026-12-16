import math

import pytest

from benchmarks.SP10_BM07.sp10_bm07 import (
    certify_coupled_linear,
    derive_coupled_bounds,
)


def test_zero_logarithmic_norm_reduces_to_polynomial_convolution():
    bounds = derive_coupled_bounds(
        horizon=2.0,
        log_norm_bound=0.0,
        initial_state_error=1.0,
        initial_sensitivity_error=0.5,
        residual_bound=3.0,
        differentiated_residual_bound=4.0,
        coupling_bound=5.0,
    )
    assert bounds["state_upper_bound"] == pytest.approx(7.0)
    # D0 + Q*T + C*(E0*T + R*T^2/2)
    assert bounds["sensitivity_upper_bound"] == pytest.approx(0.5 + 8.0 + 5.0 * 8.0)
    assert bounds["phi1"] == pytest.approx(2.0)
    assert bounds["phi2"] == pytest.approx(2.0)


def test_positive_logarithmic_norm_matches_closed_form():
    T = 0.7
    omega = 0.4
    E0, D0, R, Q, C = 0.2, 0.1, 0.3, 0.5, 0.6
    bounds = derive_coupled_bounds(T, omega, E0, D0, R, Q, C)
    growth = math.exp(omega * T)
    phi1 = math.expm1(omega * T) / omega
    phi2 = (growth * (omega * T - 1.0) + 1.0) / omega**2
    assert bounds["state_upper_bound"] == pytest.approx(growth * E0 + R * phi1)
    assert bounds["sensitivity_upper_bound"] == pytest.approx(
        growth * D0 + Q * phi1 + C * (E0 * T * growth + R * phi2)
    )


def test_negative_logarithmic_norm_is_supported():
    bounds = derive_coupled_bounds(
        horizon=1.0,
        log_norm_bound=-0.5,
        initial_state_error=1.0,
        initial_sensitivity_error=0.0,
        residual_bound=0.2,
        differentiated_residual_bound=0.1,
        coupling_bound=0.3,
    )
    assert 0.0 < bounds["growth_factor"] < 1.0
    assert bounds["state_upper_bound"] > 0.0
    assert bounds["sensitivity_upper_bound"] > 0.0


def test_certificate_uses_bm04_contract_and_abstains_without_lower_bound():
    cert = certify_coupled_linear(
        horizon=1.0,
        log_norm_bound=0.0,
        initial_state_error=0.1,
        initial_sensitivity_error=0.0,
        residual_bound=0.1,
        differentiated_residual_bound=0.1,
        coupling_bound=0.2,
        state_tolerance=1.0,
        sensitivity_tolerance=1.0,
    )
    assert cert.overall_verdict is cert.overall_verdict.PASS
    assert cert.state_lower_bound is None
    assert cert.sensitivity_lower_bound is None


@pytest.mark.parametrize("kwargs", [
    {"horizon": -1.0},
    {"initial_state_error": -0.1},
    {"residual_bound": -0.1},
    {"coupling_bound": -0.1},
    {"log_norm_bound": math.inf},
])
def test_invalid_inputs_are_rejected(kwargs):
    params = dict(
        horizon=1.0,
        log_norm_bound=0.0,
        initial_state_error=0.1,
        initial_sensitivity_error=0.0,
        residual_bound=0.1,
        differentiated_residual_bound=0.1,
        coupling_bound=0.2,
    )
    params.update(kwargs)
    with pytest.raises(ValueError):
        derive_coupled_bounds(**params)


def test_zero_horizon_returns_initial_errors():
    bounds = derive_coupled_bounds(0.0, 2.0, 0.3, 0.4, 10.0, 20.0, 30.0)
    assert bounds["state_upper_bound"] == pytest.approx(0.3)
    assert bounds["sensitivity_upper_bound"] == pytest.approx(0.4)
