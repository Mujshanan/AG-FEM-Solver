from fractions import Fraction as F
import math
import pytest
from benchmarks.SP10_BM12.sp10_bm12 import (
    pi_enclosure, _cos_point, certify_uniform_p1_validated
)


def test_machin_pi_enclosure_is_tight_and_correctly_located():
    lo,hi=pi_enclosure(120)
    assert F("3.14159") < lo < hi < F("3.14160")
    assert hi-lo < F(1,10**150)


def test_cosine_taylor_enclosure_contains_higher_order_enclosure():
    for x in (F(0),F(1),F(2),F(3)):
        lo,hi=_cos_point(x)
        p=sum(((-1)**k*x**(2*k)/math.factorial(2*k)
               for k in range(18)),F(0))
        rem=x**36/F(math.factorial(36))
        assert lo <= p+rem and hi >= p-rem


def test_validated_spectral_enclosures_contain_float_diagnostics():
    for n in (1,2,3,8):
        out=certify_uniform_p1_validated(
            n=n,length="2.3",nu0="1",nu1="0.25",mu_min="0",
            mu_max="1",mu_ref="0.5",horizon="1",
            initial=tuple("0.5" for _ in range(n)),
            state_tolerance="1e20",sensitivity_tolerance="1e20")
        h=2.3/(n+1)
        vals=[6*(1-math.cos(j*math.pi/(n+1)))/(h*h*(2+math.cos(j*math.pi/(n+1))))
              for j in range(1,n+1)]
        eps=F("1e-12")  # libm comparison is diagnostic, not part of the proof
        assert F(out["lambda_min_lower"])-eps <= F(str(min(vals))) <= F(out["lambda_min_upper"])+eps
        assert F(out["lambda_max_lower"])-eps <= F(str(max(vals))) <= F(out["lambda_max_upper"])+eps


def test_mass_norm_and_error_bounds_are_decimal_enclosures():
    out=certify_uniform_p1_validated(
        n=3,length="1",nu0="1",nu1="0.25",mu_min="0",mu_max="1",
        mu_ref="0.5",horizon="1",initial=("1","-0.25","0.75"),
        state_tolerance="100",sensitivity_tolerance="1000")
    assert F(out["initial_mass_norm_upper"]) > 0
    assert F(out["state_error_upper"]) >= 0
    assert F(out["sensitivity_error_upper"]) >= 0
    assert out["verdict"]=="PASS"
    # The original 100-unit sensitivity tolerance is too tight for this case;
    # the certificate must abstain rather than force a false PASS.
    tighter=certify_uniform_p1_validated(
        n=3,length="1",nu0="1",nu1="0.25",mu_min="0",mu_max="1",
        mu_ref="0.5",horizon="1",initial=("1","-0.25","0.75"),
        state_tolerance="100",sensitivity_tolerance="100")
    assert tighter["verdict"]=="ABSTAIN"


def test_zero_slope_yields_exact_zero_defects():
    out=certify_uniform_p1_validated(
        n=2,length="1",nu0="1",nu1="0",mu_min="0",mu_max="1",
        mu_ref="0.5",horizon="1",initial=("1","1"),
        state_tolerance="0",sensitivity_tolerance="0")
    assert F(out["state_error_upper"])==0
    assert F(out["sensitivity_error_upper"])==0
    assert out["verdict"]=="PASS"


def test_float_inputs_rejected_to_avoid_ambiguous_binary_semantics():
    with pytest.raises(ValueError):
        certify_uniform_p1_validated(
            n=1,length=1.0,nu0="1",nu1="0",mu_min="0",mu_max="1",
            mu_ref="0.5",horizon="1",initial=("1",),
            state_tolerance="1",sensitivity_tolerance="1")
