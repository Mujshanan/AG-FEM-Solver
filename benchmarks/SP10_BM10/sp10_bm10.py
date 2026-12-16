"""SP-10-BM10: arbitrary-size uniform 1D P1 FEM certificate.

The consistent mass and diffusion stiffness matrices are tridiagonal Toeplitz.
Their generalized eigenvalues are available in closed form through the
discrete sine basis, so the logarithmic-norm and derivative bounds scale to
any number of interior degrees of freedom without numerical eigensolvers.
"""
from __future__ import annotations

import math

from benchmarks.SP10_BM07.sp10_bm07 import certify_coupled_linear

Vector = tuple[float, ...]


def _initial_vector(n: int) -> Vector:
    return tuple(math.sin(math.pi*j/(n+1)) for j in range(1,n+1))


def _validate(
    n: int, nu0: float, nu1: float, beta: float,
    mu_min: float, mu_max: float, mu_ref: float,
    horizon: float, initial: Vector | None,
    mu_intervals: int, time_steps: int,
) -> Vector:
    if not isinstance(n, int) or n < 1:
        raise ValueError("n must be a positive integer")
    vals = (nu0,nu1,beta,mu_min,mu_max,mu_ref,horizon)
    if not all(math.isfinite(x) for x in vals):
        raise ValueError("all scalar inputs must be finite")
    if nu0 <= 0.0 or nu1 < 0.0:
        raise ValueError("require nu0 > 0 and nu1 >= 0")
    if mu_min > mu_max or not mu_min <= mu_ref <= mu_max:
        raise ValueError("invalid parameter interval or reference")
    if horizon < 0.0:
        raise ValueError("horizon must be nonnegative")
    if mu_intervals < 1 or time_steps < 1:
        raise ValueError("grid resolutions must be positive integers")
    u0 = _initial_vector(n) if initial is None else tuple(initial)
    if len(u0) != n or not all(math.isfinite(x) for x in u0):
        raise ValueError("initial vector must contain n finite entries")
    return u0


def generalized_stiffness_eigenvalue_bounds(n: int, length: float = 1.0) -> tuple[float,float]:
    """Exact extrema of eigenvalues K z = lambda M z on a uniform P1 mesh.

    theta_j=j*pi/(n+1), lambda_j=6(1-cos(theta_j))/(h^2(2+cos(theta_j))).
    The expression is increasing in theta on (0,pi).
    """
    if not isinstance(n,int) or n < 1:
        raise ValueError("n must be a positive integer")
    if not math.isfinite(length) or length <= 0.0:
        raise ValueError("length must be finite and positive")
    h=length/(n+1)
    theta_min=math.pi/(n+1)
    theta_max=n*math.pi/(n+1)
    def lam(theta: float) -> float:
        c=math.cos(theta)
        return 6.0*(1.0-c)/(h*h*(2.0+c))
    return lam(theta_min),lam(theta_max)


def _mass_norm(x: Vector, h: float) -> float:
    # x^T M x with M diagonal 2h/3 and off-diagonal h/6.
    value=0.0
    for i,xi in enumerate(x):
        value += (2.0*h/3.0)*xi*xi
        if i+1<len(x):
            value += (h/3.0)*xi*x[i+1]
    return math.sqrt(max(0.0,value))


def _mass_solve(rhs: Vector, h: float) -> Vector:
    """Thomas solve for M z=rhs, M=(h/6) tridiag(1,4,1)."""
    n=len(rhs)
    diag=[4.0]*(n)
    b=[(6.0/h)*x for x in rhs]
    upper=[1.0]*max(0,n-1)
    lower=[1.0]*max(0,n-1)
    for i in range(1,n):
        factor=lower[i-1]/diag[i-1]
        diag[i]-=factor*upper[i-1]
        b[i]-=factor*b[i-1]
    x=[0.0]*n
    x[-1]=b[-1]/diag[-1]
    for i in range(n-2,-1,-1):
        x[i]=(b[i]-upper[i]*x[i+1])/diag[i]
    return tuple(x)


def _stiffness_apply(x: Vector, h: float) -> Vector:
    n=len(x)
    return tuple(
        (2.0*x[i]-(x[i-1] if i else 0.0)-(x[i+1] if i+1<n else 0.0))/h
        for i in range(n)
    )


def _advection_apply(x: Vector) -> Vector:
    n=len(x)
    return tuple(
        (0.5*x[i+1] if i+1<n else 0.0)
        -(0.5*x[i-1] if i else 0.0)
        for i in range(n)
    )


def _operator_apply(
    x: Vector, nu: float, beta: float, h: float,
) -> Vector:
    kx=_stiffness_apply(x,h)
    cx=_advection_apply(x)
    return _mass_solve(tuple(-nu*k-beta*c for k,c in zip(kx,cx)),h)


def _operator_derivative_apply(x: Vector, nu1: float, h: float) -> Vector:
    kx=_stiffness_apply(x,h)
    return _mass_solve(tuple(-nu1*k for k in kx),h)


def derive_fem_constants(
    n: int = 2,
    nu0: float = 1.0,
    nu1: float = 0.25,
    beta: float = 0.4,
    mu_min: float = 0.0,
    mu_max: float = 1.0,
    mu_ref: float = 0.5,
    horizon: float = 1.0,
    initial: Vector | None = None,
    length: float = 1.0,
) -> dict[str,float]:
    """Derive BM07 inputs for any uniform P1 mesh with n interior DOFs."""
    u0=_validate(n,nu0,nu1,beta,mu_min,mu_max,mu_ref,horizon,initial,1,1)
    if not math.isfinite(length) or length<=0.0:
        raise ValueError("length must be finite and positive")
    h=length/(n+1)
    lam_min,lam_max=generalized_stiffness_eigenvalue_bounds(n,length)
    nu_min=nu0+nu1*mu_min
    nu_ref=nu0+nu1*mu_ref
    omega=-nu_min*lam_min
    omega_ref=-nu_ref*lam_min
    u0norm=_mass_norm(u0,h)
    v_bound=u0norm*math.exp(max(0.0,omega_ref*horizon))
    delta_mu=max(abs(mu_min-mu_ref),abs(mu_max-mu_ref))
    derivative_norm=nu1*lam_max
    residual=delta_mu*derivative_norm*v_bound
    q_bound=derivative_norm*v_bound
    cert=certify_coupled_linear(
        horizon=horizon,log_norm_bound=omega,
        initial_state_error=0.0,initial_sensitivity_error=0.0,
        residual_bound=residual,differentiated_residual_bound=q_bound,
        coupling_bound=derivative_norm,
        state_tolerance=1.0,sensitivity_tolerance=1.0,
    )
    return {
        "interior_dofs":float(n),
        "mesh_elements":float(n+1),
        "mesh_size":h,
        "lambda_min_stiffness_mass":lam_min,
        "lambda_max_stiffness_mass":lam_max,
        "log_norm_bound":omega,
        "reference_log_norm":omega_ref,
        "operator_derivative_norm":derivative_norm,
        "initial_mass_norm":u0norm,
        "reduced_trajectory_bound":v_bound,
        "parameter_distance":delta_mu,
        "residual_bound":residual,
        "differentiated_residual_bound":q_bound,
        "coupling_bound":derivative_norm,
        "state_upper_bound":cert.state_upper_bound,
        "sensitivity_upper_bound":cert.sensitivity_upper_bound,
    }


def _rhs(
    y: tuple[Vector,Vector,Vector],
    nu: float,nu1: float,beta: float,h: float,
) -> tuple[Vector,Vector,Vector]:
    u,d,v=y
    au=_operator_apply(u,nu,beta,h)
    ad=_operator_apply(d,nu,beta,h)
    amu=_operator_derivative_apply(u,nu1,h)
    av=_operator_apply(v,nu,beta,h)
    return au,tuple(a+b for a,b in zip(ad,amu)),av


def _add_scaled(a: tuple[Vector,Vector,Vector],
                b: tuple[Vector,Vector,Vector],scale: float):
    return tuple(tuple(x+scale*y for x,y in zip(ax,bx)) for ax,bx in zip(a,b))


def _rk4(y,dt,nu,nu1,beta,h):
    k1=_rhs(y,nu,nu1,beta,h)
    k2=_rhs(_add_scaled(y,k1,0.5*dt),nu,nu1,beta,h)
    k3=_rhs(_add_scaled(y,k2,0.5*dt),nu,nu1,beta,h)
    k4=_rhs(_add_scaled(y,k3,dt),nu,nu1,beta,h)
    out=[]
    for block, a,b,c,d in zip(y,k1,k2,k3,k4):
        out.append(tuple(
            x+dt*(p+2.0*q+2.0*r+s)/6.0
            for x,p,q,r,s in zip(block,a,b,c,d)
        ))
    return tuple(out)


def run_benchmark(
    n: int = 2,
    nu0: float = 1.0,
    nu1: float = 0.25,
    beta: float = 0.4,
    mu_min: float = 0.0,
    mu_max: float = 1.0,
    mu_ref: float = 0.5,
    horizon: float = 1.0,
    initial: Vector | None = None,
    length: float = 1.0,
    mu_intervals: int = 30,
    time_steps: int = 400,
) -> dict[str,float]:
    u0=_validate(n,nu0,nu1,beta,mu_min,mu_max,mu_ref,horizon,initial,mu_intervals,time_steps)
    if not math.isfinite(length) or length<=0.0:
        raise ValueError("length must be finite and positive")
    h=length/(n+1)
    constants=derive_fem_constants(n,nu0,nu1,beta,mu_min,mu_max,mu_ref,horizon,u0,length)
    max_e=0.0
    max_d=0.0
    # Keep the independent RK4 diagnostic inside a conservative stability\n    # regime as the largest FEM eigenvalue grows like h^{-2}.\n    nu_max=nu0+nu1*mu_max\n    lam_max=constants["lambda_max_stiffness_mass"]\n    stable_steps=max(time_steps, int(math.ceil(horizon*nu_max*lam_max/1.5)))\n    dt=horizon/stable_steps\n    for j in range(mu_intervals+1):
        mu=mu_min+(mu_max-mu_min)*j/mu_intervals
        nu=nu0+nu1*mu
        y=(u0,tuple(0.0 for _ in range(n)),u0)
        for step in range(stable_steps+1):
            u,d,v=y
            e=tuple(a-b for a,b in zip(u,v))
            max_e=max(max_e,_mass_norm(e,h))
            max_d=max(max_d,_mass_norm(d,h))
            if step<stable_steps:
                y=_rk4(y,dt,nu,nu1,beta,h)
    return {
        **constants,
        "grid_state_error_max":max_e,
        "grid_sensitivity_error_max":max_d,\n        "diagnostic_time_steps":float(stable_steps),
    }
