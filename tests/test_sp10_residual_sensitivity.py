import math
import pytest
from certification.sp10_residual_sensitivity import CertificateInput, Verdict, certify

def make(**kw):
    p = dict(horizon=1., state_initial_error=.1, sensitivity_initial_error=.02,
             state_residual_bound=.03, differentiated_residual_bound=.04,
             state_growth_bound=.2, sensitivity_growth_bound=.3,
             state_to_sensitivity_coupling=.5, state_tolerance=1.,
             sensitivity_tolerance=1.)
    p.update(kw)
    return CertificateInput(**p)

def test_zero_growth():
    c=certify(make(state_growth_bound=0., sensitivity_growth_bound=0.))
    assert c.state_upper_bound == pytest.approx(.13)
    assert c.sensitivity_upper_bound == pytest.approx(.125)

def test_gronwall_bounds():
    c=certify(make())
    e=math.exp(.2)*.1+.03*math.expm1(.2)/.2
    d=math.exp(.3)*.02+(.04+.5*e)*math.expm1(.3)/.3
    assert c.state_upper_bound == pytest.approx(e)
    assert c.sensitivity_upper_bound == pytest.approx(d)

def test_pass_requires_both():
    assert certify(make(state_tolerance=.2,sensitivity_tolerance=.3)).overall_verdict is Verdict.PASS

def test_fail_requires_lower_witness():
    c=certify(make(state_tolerance=.01,state_error_lower_bound=.02))
    assert c.state_verdict is Verdict.FAIL
    assert c.overall_verdict is Verdict.FAIL

def test_unresolved_is_abstain():
    assert certify(make(state_tolerance=.01)).overall_verdict is Verdict.ABSTAIN

def test_zero_horizon():
    c=certify(make(horizon=0.))
    assert c.state_upper_bound == pytest.approx(.1)
    assert c.sensitivity_upper_bound == pytest.approx(.02)

@pytest.mark.parametrize("field", ["horizon","state_initial_error",
 "sensitivity_initial_error","state_residual_bound","differentiated_residual_bound",
 "state_growth_bound","sensitivity_growth_bound","state_to_sensitivity_coupling",
 "state_tolerance","sensitivity_tolerance"])
def test_negative_values_rejected(field):
    p=dict(horizon=1.,state_initial_error=.1,sensitivity_initial_error=.02,
      state_residual_bound=.03,differentiated_residual_bound=.04,
      state_growth_bound=.2,sensitivity_growth_bound=.3,
      state_to_sensitivity_coupling=.5,state_tolerance=1.,sensitivity_tolerance=1.)
    p[field]=-1.
    with pytest.raises(ValueError): certify(CertificateInput(**p))


def test_inconsistent_lower_bound_rejected():
    with pytest.raises(ValueError):
        certify(make(state_error_lower_bound=10.0))
