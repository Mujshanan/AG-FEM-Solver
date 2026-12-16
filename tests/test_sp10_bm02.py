import math

import pytest

from benchmarks.SP10_BM02.sp10_bm02 import (
    certify, differentiated_residual, exact_coefficient,
    primal_residual, rate, run_grid, sensitivity_defect_forcing,
    sensitivity_error, state_error,
)


def test_nonzero_residual_and_sensitivity_are_bounded():
    cert = certify()
    grid = run_grid()
    assert grid["grid_primal_residual_max"] > 0.0
    assert grid["grid_state_max"] > 0.0
    assert grid["grid_sensitivity_max"] > 0.0
    assert grid["grid_state_max"] <= cert["state_bound"] + 1e-12
    assert grid["grid_sensitivity_max"] <= cert["sensitivity_bound"] + 1e-12


def test_differentiated_defect_includes_operator_dependence():
    for mu in (0.0, 0.25, 0.5, 0.75, 1.0):
        for t in (0.0, 0.1, 0.3, 0.8):
            forcing = sensitivity_defect_forcing(t, mu)
            expected = 9.0 * exact_coefficient(t, mu)
            assert forcing == pytest.approx(expected, rel=1e-12, abs=1e-12)


def test_residual_is_the_full_equation_defect():
    for mu in (0.0, 0.2, 0.8, 1.0):
        lam_diff = rate(mu, 3) - rate(0.5, 3)
        for t in (0.0, 0.2, 0.6):
            assert primal_residual(t, mu) == pytest.approx(
                lam_diff * 0.7 * math.exp(-rate(0.5, 3) * t)
            )


def test_bounds_include_exact_parameter_sensitivity_maximizer():
    cert = certify()
    expected = 0.7 * 9.0 / (4.5 * math.e)
    assert cert["sensitivity_bound"] == pytest.approx(expected)
    assert cert["kernel_maximizer_time"] == pytest.approx(1.0 / 4.5)


def test_invalid_inputs_are_rejected():
    with pytest.raises(ValueError):
        certify(mu_min=-1.0, mu_max=1.0)
    with pytest.raises(ValueError):
        run_grid(mu_intervals=0)
