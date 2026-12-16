from decimal import Decimal, localcontext
import math
import pytest
from benchmarks.SP10_BM11.sp10_bm11 import certify_uniform_p1


def test_spectral_enclosures_cover_independent_formula():
    for n in (1,2,3,8,20):
        r=certify_uniform_p1(n=n,length=2.3)
        h=2.3/(n+1)
        vals=[]
        for j in range(1,n+1):
            t=j*math.pi/(n+1)
            vals.append(6*(1-math.cos(t))/(h*h*(2+math.cos(t))))
        assert float(r["spectral_lambda_min_lower"]) <= min(vals)+1e-12
        assert float(r["spectral_lambda_max_upper"]) >= max(vals)-1e-10


def test_mass_norm_upper_dominates_high_precision_decimal_evaluation():
    x=(1.0,-0.25,0.75,0.125)
    r=certify_uniform_p1(n=4,length=1.0,initial=x,precision=100)
    with localcontext() as c:
        c.prec=90
        h=Decimal(1)/Decimal(5)
        z=[Decimal(str(v)) for v in x]
        q=h/Decimal(6)*(Decimal(4)*sum(v*v for v in z)
             +Decimal(2)*sum(z[i]*z[i+1] for i in range(3)))
        exact=q.sqrt()
    assert Decimal(r["initial_mass_norm"]["upper"])>=exact


def test_zero_slope_gives_zero_bounds_and_pass_at_zero_tolerance():
    r=certify_uniform_p1(n=5,nu1=0.0,state_tolerance=0,
                         sensitivity_tolerance=0)
    assert r["verdict"]=="PASS"
    assert Decimal(r["state_error"]["upper"])==0
    assert Decimal(r["sensitivity_error"]["upper"])==0


def test_pass_requires_both_upper_bounds_to_meet_tolerances():
    assert certify_uniform_p1(state_tolerance=1e6,
           sensitivity_tolerance=1e6)["verdict"]=="PASS"
    assert certify_uniform_p1(state_tolerance=0,
           sensitivity_tolerance=0)["verdict"]=="ABSTAIN"


@pytest.mark.parametrize("kwargs",[
    {"n":0},{"length":0.0},{"nu0":0.0},{"nu1":-0.1},
    {"horizon":-1.0},{"mu_min":2.0,"mu_max":1.0},
    {"initial":(1.0,)},{"precision":20},{"state_tolerance":-1.0}
])
def test_invalid_inputs(kwargs):
    with pytest.raises(ValueError):
        certify_uniform_p1(**kwargs)


def test_decimal_digits_are_retained():
    r=certify_uniform_p1(precision=100)
    assert len(r["sensitivity_error"]["upper"].replace(".",""))>=50
