import pytest

from benchmarks.SP10_BM09.sp10_bm09 import (
    assemble_p1_matrices,
    derive_fem_constants,
    run_benchmark,
    _generalized_eigenvalues,
)


def test_p1_assembly_and_generalized_stiffness_spectrum():
    mass, stiffness, advection = assemble_p1_matrices()
    assert mass[0][0] == pytest.approx(2.0/9.0)
    assert mass[0][1] == pytest.approx(1.0/18.0)
    assert stiffness[0][0] == pytest.approx(6.0)
    assert advection[0][1] == pytest.approx(0.5)
    assert advection[1][0] == pytest.approx(-0.5)
    assert advection[0][1] == pytest.approx(-advection[1][0])
    assert _generalized_eigenvalues(stiffness, mass) == pytest.approx((10.8, 54.0))


def test_mass_weighted_logarithmic_norm_and_operator_derivative_are_derived():
    data = derive_fem_constants()
    assert data["log_norm_bound"] == pytest.approx(-10.8)
    assert data["reference_log_norm"] < data["log_norm_bound"]
    assert data["operator_derivative_norm"] == pytest.approx(13.5)
    assert data["residual_bound"] > 0.0
    assert data["differentiated_residual_bound"] > 0.0
    assert data["coupling_bound"] == pytest.approx(13.5)


def test_certificate_dominates_independent_mass_norm_rk4_grid():
    result = run_benchmark(mu_intervals=50, time_steps=1000)
    assert result["state_upper_bound"] >= result["grid_state_error_max"]
    assert result["sensitivity_upper_bound"] >= result["grid_sensitivity_error_max"]


def test_skew_advection_does_not_change_mass_logarithmic_norm():
    a = derive_fem_constants(beta=0.0)
    b = derive_fem_constants(beta=4.0)
    assert a["log_norm_bound"] == pytest.approx(b["log_norm_bound"])
    assert a["operator_derivative_norm"] == pytest.approx(
        b["operator_derivative_norm"]
    )


def test_zero_diffusivity_slope_has_zero_state_and_sensitivity_defects():
    result = run_benchmark(nu1=0.0, mu_intervals=5, time_steps=100)
    assert result["state_upper_bound"] == pytest.approx(0.0)
    assert result["sensitivity_upper_bound"] == pytest.approx(0.0)
    assert result["grid_state_error_max"] < 1e-12
    assert result["grid_sensitivity_error_max"] < 1e-12


def test_nonunit_domain_length_is_supported():
    data = derive_fem_constants(length=2.0)
    assert data["mass_determinant"] > 0.0
    assert data["lambda_min_stiffness_mass"] > 0.0


@pytest.mark.parametrize("kwargs", [
    {"nu0": 0.0},
    {"nu1": -0.1},
    {"mu_min": 1.0, "mu_max": 0.0},
    {"mu_ref": 2.0},
    {"horizon": -1.0},
])
def test_invalid_parameters_are_rejected(kwargs):
    args = dict(
        nu0=1.0, nu1=0.25, beta=0.4,
        mu_min=0.0, mu_max=1.0, mu_ref=0.5,
        horizon=1.0,
    )
    args.update(kwargs)
    with pytest.raises(ValueError):
        derive_fem_constants(**args)
