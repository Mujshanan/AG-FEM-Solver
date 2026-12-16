from decimal import Decimal as D
import pytest

from benchmarks.SP10_BM11.sp10_bm11 import Interval, certify_fem_bounds


def test_interval_operations_enclose_exact_decimal_values():
    a=Interval.bounds("1.1","1.2")
    b=Interval.bounds("2.0","2.1")
    c=a.mul(b)
    assert c.lo <= D("2.2") and c.hi >= D("2.52")
    q=c.div(b)
    assert q.lo <= a.lo and q.hi >= a.hi


def test_zero_decay_limit_is_finite_and_exact():
    out=certify_fem_bounds(
        horizon="1",nu0="1",nu1="0",mu_min="0",mu_max="1",mu_ref="0.5",
        lambda_min=Interval.bounds("1","1.0000000000000000001"),
        lambda_max=Interval.bounds("2","2.0000000000000000001"),
        initial_mass_norm=Interval.bounds("0.9","0.9000000000000000001"),
        state_tolerance="0",sensitivity_tolerance="0")
    assert out["state_upper_bound"].hi == 0
    assert out["sensitivity_upper_bound"].hi == 0
    assert out["verdict"] == "PASS"


def test_positive_parameter_slope_returns_enclosed_finite_bounds():
    out=certify_fem_bounds(
        horizon="1",nu0="1",nu1="0.25",mu_min="0",mu_max="1",mu_ref="0.5",
        lambda_min=Interval.bounds("10.79","10.81"),
        lambda_max=Interval.bounds("53.9","54.1"),
        initial_mass_norm=Interval.bounds("0.5","0.500000000000000001"),
        state_tolerance="100",sensitivity_tolerance="100")
    for key in ("state_upper_bound","sensitivity_upper_bound"):
        assert out[key].lo >= 0 and out[key].hi.is_finite()
    assert out["verdict"] == "PASS"


def test_tight_tolerance_never_gets_false_pass():
    out=certify_fem_bounds(
        horizon="1",nu0="1",nu1="0.25",mu_min="0",mu_max="1",mu_ref="0.5",
        lambda_min=Interval.bounds("10.79","10.81"),
        lambda_max=Interval.bounds("53.9","54.1"),
        initial_mass_norm=Interval.bounds("0.5","0.500000000000000001"),
        state_tolerance="0.0000000000000000000001",
        sensitivity_tolerance="0.0000000000000000000001")
    assert out["verdict"] == "ABSTAIN"


def test_invalid_intervals_and_domains_are_rejected():
    with pytest.raises(ValueError):
        Interval.bounds("2","1")
    with pytest.raises(ValueError):
        certify_fem_bounds(
            horizon="1",nu0="1",nu1="0.2",mu_min="0",mu_max="1",mu_ref="0.5",
            lambda_min=Interval.bounds("-1","2"),
            lambda_max=Interval.bounds("3","4"),
            initial_mass_norm=Interval.bounds("1","2"),
            state_tolerance="1",sensitivity_tolerance="1")
