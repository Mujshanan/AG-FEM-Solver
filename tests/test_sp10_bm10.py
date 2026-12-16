import math

import pytest

from benchmarks.SP10_BM09.sp10_bm09 import derive_fem_constants as bm09_constants
from benchmarks.SP10_BM10.sp10_bm10 import (
    derive_fem_constants,
    generalized_stiffness_eigenvalue_bounds,
    run_benchmark,
)


def test_closed_form_generalized_eigenvalue_extrema_match_bm09_two_dof_case():
    assert generalized_stiffness_eigenvalue_bounds(2) == pytest.approx((10.8,54.0))


@pytest.mark.parametrize("n",[1,2,3,5,10,25])
def test_eigenvalue_bounds_are_positive_and_ordered_for_refined_meshes(n):
    low,high=generalized_stiffness_eigenvalue_bounds(n)
    assert 0.0<low<=high\n    if n>1:\n        assert low<high


def test_n_equals_two_reproduces_bm09_operator_constants():
    initial=(1.0,0.5)
    old=bm09_constants(initial=initial)
    new=derive_fem_constants(n=2,initial=initial)
    for key in (
        "lambda_min_stiffness_mass","lambda_max_stiffness_mass",
        "log_norm_bound","operator_derivative_norm",
        "residual_bound","differentiated_residual_bound",
        "coupling_bound","state_upper_bound","sensitivity_upper_bound",
    ):
        assert new[key] == pytest.approx(old[key])


@pytest.mark.parametrize("n",[1,2,4,7])
def test_certificate_dominates_independent_mass_norm_rk4_grid(n):
    result=run_benchmark(n=n,mu_intervals=20,time_steps=250)
    assert result["state_upper_bound"]>=result["grid_state_error_max"]
    assert result["sensitivity_upper_bound"]>=result["grid_sensitivity_error_max"]


def test_zero_parameter_slope_gives_zero_certified_defects():
    result=run_benchmark(n=5,nu1=0.0,mu_intervals=4,time_steps=100)
    assert result["state_upper_bound"]==pytest.approx(0.0)
    assert result["sensitivity_upper_bound"]==pytest.approx(0.0)
    assert result["grid_state_error_max"]<1e-12
    assert result["grid_sensitivity_error_max"]<1e-12


def test_mesh_refinement_increases_stiffness_spectral_extremes():
    coarse=generalized_stiffness_eigenvalue_bounds(2)
    fine=generalized_stiffness_eigenvalue_bounds(8)
    assert fine[0]<coarse[0]
    assert fine[1]>coarse[1]


def test_initial_vector_dimension_is_checked():
    with pytest.raises(ValueError):
        derive_fem_constants(n=3,initial=(1.0,2.0))


@pytest.mark.parametrize("kwargs",[
    {"n":0},
    {"nu0":0.0},
    {"nu1":-0.1},
    {"mu_min":1.0,"mu_max":0.0},
    {"mu_ref":2.0},
    {"horizon":-1.0},
])
def test_invalid_parameters_are_rejected(kwargs):
    args=dict(n=2,nu0=1.0,nu1=0.25,beta=0.4,
              mu_min=0.0,mu_max=1.0,mu_ref=0.5,horizon=1.0)
    args.update(kwargs)
    with pytest.raises(ValueError):
        derive_fem_constants(**args)
