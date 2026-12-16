"""SP-10-BM11: end-to-end outward-rounded scalar bounds for uniform 1D P1 FEM."""
from __future__ import annotations
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import math


def _d(x):
    if isinstance(x,float) and not math.isfinite(x):
        raise ValueError("inputs must be finite")
    return Decimal(str(x))


def _op(a,b,fn,rounding,p):
    with localcontext() as c:
        c.prec=p
        c.rounding=rounding
        return +fn(a,b)


def _add(a,b,p): return _op(a,b,lambda x,y:x+y,ROUND_CEILING,p)
def _mul(a,b,p): return _op(a,b,lambda x,y:x*y,ROUND_CEILING,p)
def _mul_down(a,b,p): return _op(a,b,lambda x,y:x*y,ROUND_FLOOR,p)
def _div_up(a,b,p):
    if b<=0: raise ValueError("positive denominator required")
    return _op(a,b,lambda x,y:x/y,ROUND_CEILING,p)
def _div_down(a,b,p):
    if b<=0: raise ValueError("positive denominator required")
    return _op(a,b,lambda x,y:x/y,ROUND_FLOOR,p)


def certify_uniform_p1(n=2,length=1.0,nu0=1.0,nu1=0.25,
                       mu_min=0.0,mu_max=1.0,mu_ref=0.5,horizon=1.0,
                       initial=None,state_tolerance=1.0,
                       sensitivity_tolerance=1.0,precision=80):
    """Compute outward-rounded upper bounds for the BM10 zero-defect case.

    For N interior P1 DOFs, h=L/(N+1), analytic enclosures are
    lambda_min >= 4/L^2 and lambda_max <= 12*(N+1)^2/L^2.
    The logarithmic norm is nonpositive since nu(mu)>=nu0>0 and centered
    advection is skew in the consistent-mass inner product. Thus ||S(t)||<=1.
    Every positive arithmetic operation is rounded toward +infinity.
    """
    if isinstance(n,bool) or not isinstance(n,int) or n<1:
        raise ValueError("n must be a positive integer")
    values=(length,nu0,nu1,mu_min,mu_max,mu_ref,horizon,
            state_tolerance,sensitivity_tolerance)
    if not all(math.isfinite(x) for x in values):
        raise ValueError("inputs must be finite")
    if length<=0 or nu0<=0 or nu1<0 or horizon<0:
        raise ValueError("require length>0, nu0>0, nu1>=0, horizon>=0")
    if mu_min>mu_max or not mu_min<=mu_ref<=mu_max:
        raise ValueError("invalid parameter interval/reference")
    if state_tolerance<0 or sensitivity_tolerance<0 or precision<30:
        raise ValueError("tolerances must be nonnegative and precision >= 30")
    if initial is None:
        initial=tuple(math.sin(math.pi*j/(n+1)) for j in range(1,n+1))
    if len(initial)!=n or not all(math.isfinite(x) for x in initial):
        raise ValueError("initial must contain n finite entries")

    p=precision
    L,nu1d,T=map(_d,(length,nu1,horizon))
    h_upper=_div_up(L,Decimal(n+1),p)
    L2_upper=_mul(L,L,p)
    L2_lower=_mul_down(L,L,p)
    lambda_min_lower=_div_down(Decimal(4),L2_upper,p)
    numerator=_mul(Decimal(12),Decimal((n+1)*(n+1)),p)
    lambda_max_upper=_div_up(numerator,L2_lower,p)

    # x'Mx <= h/6*(4 sum |x_i|^2 + 2 sum |x_i x_(i+1)|).
    x=tuple(_d(v) for v in initial)
    diagonal=Decimal(0)
    for v in x:
        diagonal=_add(diagonal,_mul(Decimal(4),_mul(abs(v),abs(v),p),p),p)
    offdiag=Decimal(0)
    for i in range(n-1):
        offdiag=_add(offdiag,_mul(Decimal(2),_mul(abs(x[i]),abs(x[i+1]),p),p),p)
    mass_square_upper=_div_up(_mul(h_upper,_add(diagonal,offdiag,p),p),Decimal(6),p)
    with localcontext() as c:
        c.prec=p
        # Decimal.sqrt is correctly rounded to nearest, independent of
        # context rounding; advance one ulp to guarantee an upper endpoint.
        root=mass_square_upper.sqrt()
        mass_norm_upper=root.next_plus(c) if root else Decimal(0)

    delta=max(abs(_d(mu_min)-_d(mu_ref)),abs(_d(mu_max)-_d(mu_ref)))
    derivative_upper=_mul(nu1d,lambda_max_upper,p)
    trajectory_upper=mass_norm_upper
    residual_upper=_mul(_mul(delta,derivative_upper,p),trajectory_upper,p)
    differentiated_upper=_mul(derivative_upper,trajectory_upper,p)
    state_upper=_mul(residual_upper,T,p)
    t2=_mul(T,T,p)
    half_rt2=_div_up(_mul(residual_upper,t2,p),Decimal(2),p)
    coupling_term=_mul(derivative_upper,half_rt2,p)
    sensitivity_upper=_add(_mul(differentiated_upper,T,p),coupling_term,p)

    state_pass=state_upper<=_d(state_tolerance)
    sensitivity_pass=sensitivity_upper<=_d(sensitivity_tolerance)
    enc=lambda z: {"lower":"0","upper":str(z)}
    return {
        "method":"Decimal directed-rounding upper enclosures",
        "precision_digits":p,
        "verdict":"PASS" if state_pass and sensitivity_pass else "ABSTAIN",
        "state_verdict":"PASS" if state_pass else "ABSTAIN",
        "sensitivity_verdict":"PASS" if sensitivity_pass else "ABSTAIN",
        "spectral_lambda_min_lower":str(lambda_min_lower),
        "spectral_lambda_max_upper":str(lambda_max_upper),
        "initial_mass_norm":enc(mass_norm_upper),
        "operator_derivative_norm":enc(derivative_upper),
        "trajectory_norm":enc(trajectory_upper),
        "residual":enc(residual_upper),
        "differentiated_residual":enc(differentiated_upper),
        "state_error":enc(state_upper),
        "sensitivity_error":enc(sensitivity_upper),
        "state_tolerance":str(_d(state_tolerance)),
        "sensitivity_tolerance":str(_d(sensitivity_tolerance)),
        "assumptions":[
            "uniform one-dimensional P1 mesh",
            "consistent mass and centered skew advection",
            "affine diffusivity nu0+nu1*mu with nu0>0 and nu1>=0",
            "zero initial state and sensitivity defects",
            "inputs interpreted as decimal strings; initial vector is the supplied finite data"
        ]
    }
