"""SP-10-BM12: rationally validated FEM spectral and mass-norm enclosures.

No platform libm trigonometry is used. Pi is enclosed by Machin's formula
with alternating-series remainders; cosine is enclosed by its Taylor series
with an explicit next-term remainder. All certificate arithmetic thereafter
is exact Fraction arithmetic. Inputs are decimal strings (or integers).
"""
from __future__ import annotations
from fractions import Fraction as F
from math import factorial, isqrt


def _q(x):
    if isinstance(x, bool) or isinstance(x, float):
        raise ValueError("use decimal strings or integers, not binary floats")
    return F(str(x))


def _atan_inv(q: int, terms: int = 120) -> tuple[F, F]:
    """Enclose atan(1/q) by an alternating series and its next-term bound."""
    if q <= 1 or terms < 1:
        raise ValueError("invalid arctangent series arguments")
    s = sum(((-1)**k * F(1, (2*k+1)*q**(2*k+1))
             for k in range(terms)), F(0))
    nxt = F(1, (2*terms+1)*q**(2*terms+1))
    return (s-nxt, s) if terms % 2 == 1 else (s, s+nxt)


def pi_enclosure(terms: int = 120) -> tuple[F, F]:
    """Machin: pi=16 atan(1/5)-4 atan(1/239), interval propagated exactly."""
    a,b = _atan_inv(5,terms)
    c,d = _atan_inv(239,terms)
    return 16*a-4*d, 16*b-4*c


def _cos_point(x: F) -> tuple[F,F]:
    """Cosine enclosure for 0<=x<=22/7; Taylor remainder bounded absolutely."""
    if x < 0 or x > F(22,7):
        raise ValueError("cosine argument outside certified range")
    # P_12(x)=sum_{k=0}^{12} (-1)^k x^(2k)/(2k)!.
    p = sum(((-1)**k*x**(2*k)/factorial(2*k) for k in range(13)),F(0))
    # Alternating tail decreases from this term onward; bound by first omitted.
    rem = x**26/F(factorial(26))
    return p-rem,p+rem


def _cos_interval(lo: F, hi: F) -> tuple[F,F]:
    # cos is decreasing on [0,pi], so extrema occur at opposite endpoints.
    lower = _cos_point(hi)[0]
    upper = _cos_point(lo)[1]
    return lower,upper


def _mul(a,b):
    vals=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1])
    return min(vals),max(vals)


def _div_pos(a,b):
    if b[0] <= 0:
        raise ValueError("denominator enclosure must be strictly positive")
    return _mul(a,(1/b[1],1/b[0]))


def _sqrt_upper(x: F, digits: int = 80) -> F:
    if x < 0 or digits < 1:
        raise ValueError("invalid square-root input")
    scale=10**digits
    n=(x.numerator*scale*scale)//x.denominator
    k=isqrt(n)
    if k*k*x.denominator < x.numerator*scale*scale:
        k+=1
    return F(k,scale)


def _ceil_decimal(q: F, digits: int = 70) -> str:
    scale=10**digits
    n=(q.numerator*scale + q.denominator-1)//q.denominator
    s=str(n).rjust(digits+1,"0")
    return s[:-digits]+"."+s[-digits:]


def _floor_decimal(q: F, digits: int = 70) -> str:
    scale=10**digits
    n=(q.numerator*scale)//q.denominator
    s=str(n).rjust(digits+1,"0")
    return s[:-digits]+"."+s[-digits:]


def certify_uniform_p1_validated(*, n: int, length: str, nu0: str,
        nu1: str, mu_min: str, mu_max: str, mu_ref: str, horizon: str,
        initial: tuple[str,...], state_tolerance: str,
        sensitivity_tolerance: str, pi_terms: int = 120,
        sqrt_digits: int = 80) -> dict:
    """End-to-end rational enclosure for the BM10 uniform 1D P1 model.

    Assumes zero initial state/sensitivity defects, affine nondecreasing
    diffusivity, centered skew advection, and exact decimal input data.
    """
    if not isinstance(n,int) or isinstance(n,bool) or n<1 or len(initial)!=n:
        raise ValueError("n must be positive and initial must have length n")
    L, a, b, m0, m1, mr, T, etol, dtol = map(
        _q,(length,nu0,nu1,mu_min,mu_max,mu_ref,horizon,
            state_tolerance,sensitivity_tolerance))
    if L<=0 or a<=0 or b<0 or T<0 or m0>m1 or not m0<=mr<=m1:
        raise ValueError("invalid physical or parameter domain")
    if etol<0 or dtol<0:
        raise ValueError("tolerances must be nonnegative")
    x=tuple(map(_q,initial))
    pi_lo,pi_hi=pi_enclosure(pi_terms)
    # theta_1 in [pi_lo/(n+1),pi_hi/(n+1)].
    # theta_n in [n*pi_lo/(n+1),n*pi_hi/(n+1)].
    theta1=(pi_lo/(n+1),pi_hi/(n+1))
    thetan=(n*pi_lo/(n+1),n*pi_hi/(n+1))
    cmin,cmax=_cos_interval(*thetan)[0],_cos_interval(*theta1)[1]
    h=L/(n+1)
    h2=(h*h,h*h)
    one_minus_c=(1-cmax,1-cmin)
    two_plus_c=(2+cmin,2+cmax)
    lam_min=_div_pos((6*one_minus_c[0],6*one_minus_c[1]),_mul(h2,(1,1)))
    lam_max=_div_pos((6*one_minus_c[0],6*one_minus_c[1]),_mul(h2,(1,1)))
    # The extrema are distinct: use c(theta_1) for lambda_min and c(theta_n)
    # for lambda_max, retaining endpoint-specific cosine enclosures.
    c1lo,c1hi=_cos_interval(*theta1)
    cnlo,cnhi=_cos_interval(*thetan)
    lam_min=_div_pos((6*(1-c1hi),6*(1-c1lo)),(h*h*(2+c1hi),h*h*(2+c1lo)))
    lam_max=_div_pos((6*(1-cnhi),6*(1-cnlo)),(h*h*(2+cnhi),h*h*(2+cnlo)))
    # Exact consistent-mass quadratic form x^T M x.
    qmass=h/F(6)*(4*sum(v*v for v in x)+2*sum(x[i]*x[i+1] for i in range(n-1)))
    if qmass<0:
        raise ValueError("mass quadratic form unexpectedly negative")
    mass_upper=_sqrt_upper(qmass,sqrt_digits)
    nu_min=a+b*m0
    delta=max(abs(m0-mr),abs(m1-mr))
    C=b*lam_max[1]
    V=mass_upper  # semigroup contraction: logarithmic norm <= 0
    R=delta*C*V
    Q=C*V
    E=R*T
    D=Q*T+C*R*T*T/2
    verdict="PASS" if E<=etol and D<=dtol else "ABSTAIN"
    return {
        "method":"exact rational interval propagation; Machin pi + Taylor cosine",
        "pi_lower":_floor_decimal(pi_lo),"pi_upper":_ceil_decimal(pi_hi),
        "lambda_min_lower":_floor_decimal(lam_min[0]),
        "lambda_min_upper":_ceil_decimal(lam_min[1]),
        "lambda_max_lower":_floor_decimal(lam_max[0]),
        "lambda_max_upper":_ceil_decimal(lam_max[1]),
        "initial_mass_norm_upper":_ceil_decimal(mass_upper),
        "operator_derivative_norm_upper":_ceil_decimal(C),
        "residual_upper":_ceil_decimal(R),
        "differentiated_residual_upper":_ceil_decimal(Q),
        "state_error_upper":_ceil_decimal(E),
        "sensitivity_error_upper":_ceil_decimal(D),
        "verdict":verdict,
        "proof_obligations_assumed":[
            "uniform 1D P1 consistent mass and stiffness matrices",
            "centered advection is skew-symmetric in the mass inner product",
            "nu(mu)=nu0+nu1*mu with nu0>0 and nu1>=0",
            "zero initial state and sensitivity defects",
            "the supplied decimal strings denote exact model inputs"
        ],
        "limitations":[
            "not Lean-verified",
            "Taylor/Machin rational enclosure code remains in the trusted computing base",
            "does not cover nonuniform meshes, higher-order elements, or multidimensional FEM"
        ]
    }
