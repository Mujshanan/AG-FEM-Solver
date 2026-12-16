from benchmarks.SP10_BM08.sp10_bm08 import (
    derive_operator_constants,
    run_benchmark,
)


def test_derived_constants_are_uniform_and_non_normal_case_is_stable():
    data = derive_operator_constants()
    assert data["log_norm_bound"] < 0.0
    assert data["coupling_bound"] == 0.3
    assert data["residual_bound"] > 0.0
    assert data["differentiated_residual_bound"] > 0.0
    assert data["reduced_trajectory_bound"] > 0.0


def test_operator_derived_certificate_dominates_independent_rk4_grid():
    result = run_benchmark(mu_intervals=60, time_steps=600)
    assert result["state_certificate_upper_bound"] >= result["grid_state_error_max"]
    assert (
        result["sensitivity_certificate_upper_bound"]
        >= result["grid_sensitivity_error_max"]
    )


def test_zero_parameter_slope_gives_zero_defects():
    result = run_benchmark(gamma1=0.0, mu_intervals=4, time_steps=20)
    assert result["state_certificate_upper_bound"] == 0.0
    assert result["sensitivity_certificate_upper_bound"] == 0.0
    assert result["grid_state_error_max"] < 1e-12
    assert result["grid_sensitivity_error_max"] < 1e-12


def test_reference_parameter_at_endpoint_is_supported():
    result = run_benchmark(mu_ref=0.0, mu_intervals=20, time_steps=200)
    assert result["state_certificate_upper_bound"] >= result["grid_state_error_max"]
    assert (
        result["sensitivity_certificate_upper_bound"]
        >= result["grid_sensitivity_error_max"]
    )
