import math

import pytest

from benchmarks.SP10_BM05.sp10_bm05 import (
    derive_certificate_input,
    run_comparison,
)
from benchmarks.SP10_BM03.sp10_bm03 import (
    EXACT_AMPLITUDES,
    REDUCED_AMPLITUDES,
    MODES,
)


def test_independently_derived_certificate_inputs():
    data = derive_certificate_input()
    expected_e0 = math.sqrt(sum((a-b)**2 for a, b in zip(
        EXACT_AMPLITUDES, REDUCED_AMPLITUDES)))
    expected_r = math.sqrt(sum(
        (abs(b) * k*k*0.5)**2
        for k, b in zip(MODES, REDUCED_AMPLITUDES)
    ))
    expected_q = math.sqrt(sum(
        (abs(b) * k*k)**2
        for k, b in zip(MODES, REDUCED_AMPLITUDES)
    ))
    assert data.state_initial_error == pytest.approx(expected_e0)
    assert data.state_residual_bound == pytest.approx(expected_r)
    assert data.differentiated_residual_bound == pytest.approx(expected_q)
    assert data.state_to_sensitivity_coupling == 16.0
    assert data.sensitivity_initial_error == 0.0
    assert data.state_growth_bound == 0.0
    assert data.sensitivity_growth_bound == 0.0


def test_certificate_dominates_exact_grid_diagnostics():
    result = run_comparison(mu_intervals=100, t_intervals=200)
    assert result["state_certificate_upper_bound"] >= result["grid_state_error_max"]
    assert (result["sensitivity_certificate_upper_bound"]
            >= result["grid_sensitivity_error_max"])
    assert result["state_residual_bound"] > 0.0
    assert result["differentiated_residual_bound"] > 0.0


def test_zero_parameter_slope_has_zero_sensitivity_certificate():
    result = run_comparison(c=0.0)
    assert result["differentiated_residual_bound"] == 0.0
    assert result["sensitivity_certificate_upper_bound"] == 0.0
    assert result["grid_sensitivity_error_max"] == 0.0


def test_custom_parameter_interval_is_supported():
    data = derive_certificate_input(mu_min=0.2, mu_max=0.8, mu_ref=0.4)
    assert data.state_residual_bound > 0.0


@pytest.mark.parametrize("kwargs", [
    {"nu0": 0.0},
    {"mu_min": 1.0, "mu_max": 0.0},
    {"mu_min": 0.0, "mu_max": 1.0, "mu_ref": 2.0},
    {"horizon": -1.0},
    {"state_tolerance": -1.0},
])
def test_invalid_inputs_rejected(kwargs):
    with pytest.raises(ValueError):
        derive_certificate_input(**kwargs)
