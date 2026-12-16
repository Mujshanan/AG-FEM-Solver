import math

import pytest

from benchmarks.SP10_BM01.sp10_bm01 import (
    SENSITIVITY_BOUND,
    STATE_BOUND,
    exact_mode_coefficient,
    finite_difference_check,
    run_grid,
    sensitivity_error_norm,
    state_error_norm,
)


def test_state_error_is_exact_discarded_fourier_tail():
    assert state_error_norm(0.0, 0.0) == pytest.approx(STATE_BOUND)
    assert state_error_norm(0.7, 0.4) == pytest.approx(
        0.2 * math.exp(-16.0 * 0.9 * 0.7)
    )


def test_sensitivity_error_has_sharp_global_maximum():
    assert sensitivity_error_norm(0.125, 0.0) == pytest.approx(SENSITIVITY_BOUND)
    assert sensitivity_error_norm(0.0, 0.0) == 0.0


def test_grid_respects_analytic_bounds_and_includes_maximizer():
    result = run_grid(mu_intervals=100, t_intervals=200)
    assert result["grid_state_max"] <= STATE_BOUND + 1e-14
    assert result["grid_sensitivity_max"] == pytest.approx(SENSITIVITY_BOUND)


def test_finite_difference_matches_analytic_sensitivity():
    result = finite_difference_check(1e-5)
    assert result["fd_worst_absolute_error"] < 1e-8
    assert result["fd_worst_relative_error"] < 1e-7


def test_retained_and_discarded_mode_coefficients():
    assert exact_mode_coefficient(1, 0.0, 0.0) == pytest.approx(1.0)
    assert exact_mode_coefficient(4, 0.0, 0.0) == pytest.approx(0.2)


def test_invalid_grid_and_difference_step_rejected():
    with pytest.raises(ValueError):
        run_grid(mu_intervals=0)
    from benchmarks.SP10_BM01.sp10_bm01 import finite_difference_sensitivity_error_norm
    with pytest.raises(ValueError):
        finite_difference_sensitivity_error_norm(0.1, 0.5, 0.0)
