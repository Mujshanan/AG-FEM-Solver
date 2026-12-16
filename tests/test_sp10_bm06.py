import pytest

from benchmarks.SP10_BM05.sp10_bm05 import run_comparison as run_bm05
from benchmarks.SP10_BM06.sp10_bm06 import (
    certify_modewise,
    derive_modewise_bounds,
    run_comparison,
)


def test_modewise_bounds_dominate_grid_diagnostics():
    result = run_comparison(mu_intervals=160, t_intervals=320)
    assert result["state_certificate_upper_bound"] >= result["grid_state_error_max"]
    assert (result["sensitivity_certificate_upper_bound"]
            >= result["grid_sensitivity_error_max"])


def test_modewise_convolution_is_tighter_than_bm05_scalar_gronwall():
    sharp = run_comparison(mu_intervals=100, t_intervals=200)
    coarse = run_bm05(mu_intervals=100, t_intervals=200)
    assert (sharp["state_certificate_upper_bound"]
            < coarse["state_certificate_upper_bound"])
    assert (sharp["sensitivity_certificate_upper_bound"]
            < coarse["sensitivity_certificate_upper_bound"])


def test_zero_horizon_has_zero_sensitivity_and_initial_state_bound():
    bounds = derive_modewise_bounds(horizon=0.0)
    assert bounds["sensitivity_upper_bound"] == 0.0
    assert bounds["state_upper_bound"] == pytest.approx(0.2692582403567252)


def test_zero_parameter_slope_has_zero_sensitivity_bound():
    bounds = derive_modewise_bounds(c=0.0)
    assert bounds["sensitivity_upper_bound"] == 0.0


def test_modewise_certificate_uses_bm04_verdict_contract():
    cert = certify_modewise(state_tolerance=1.0, sensitivity_tolerance=1.0)
    assert cert.state_verdict.value == "PASS"
    assert cert.sensitivity_verdict.value == "PASS"
    assert cert.overall_verdict.value == "PASS"
    assert cert.state_lower_bound is None
    assert cert.sensitivity_lower_bound is None


@pytest.mark.parametrize("kwargs", [
    {"nu0": 0.0},
    {"mu_min": 1.0, "mu_max": 0.0},
    {"mu_ref": 2.0},
    {"horizon": -1.0},
    {"sensitivity_tolerance": -1.0},
])
def test_invalid_inputs_rejected(kwargs):
    with pytest.raises(ValueError):
        certify_modewise(**kwargs)
