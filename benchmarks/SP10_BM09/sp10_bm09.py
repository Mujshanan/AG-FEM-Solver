"""SP-10-BM09: mass-weighted certificate for a 1D P1 finite-element system.

Two interior degrees of freedom on a uniform three-element mesh are used so
all operator norms and generalized eigenvalues can be derived without a
numerical linear-algebra dependency.
"""
from __future__ import annotations

import math

from benchmarks.SP10_BM07.sp10_bm07 import certify_coupled_linear


Matrix = tuple[tuple[float, float], tuple[float, float]]
Vector = tuple[float, float]


def _validate(
    nu0: float, nu1: float, beta: float,
    mu_min: float, mu_max: float, mu_ref: float,
    horizon: float, initial: Vector, mu_intervals: int, time_steps: int,
) -> None:
    vals = (nu0, nu1, beta, mu_min, mu_max, mu_ref, horizon, *initial)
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


def assemble_p1_matrices(length: float = 1.0) -> tuple[Matrix, Matrix, Matrix]:
    """Assemble consistent mass, diffusion stiffness, and advection matrices.

    Uniform mesh: three elements, two interior P1 degrees of freedom,
    homogeneous Dirichlet boundary conditions.
    """
    if not math.isfinite(length) or length <= 0.0:
        raise ValueError("length must be finite and positive")
    h = length / 3.0
    mass: Matrix = ((2.0*h/3.0, h/6.0), (h/6.0, 2.0*h/3.0))
    stiffness: Matrix = ((2.0/h, -1.0/h), (-1.0/h, 2.0/h))
    advection: Matrix = ((0.0, 0.5), (-0.5, 0.0))
    return mass, stiffness, advection


def _det(a: Matrix) -> float:
    return a[0][0]*a[1][1] - a[0][1]*a[1][0]


def _generalized_eigenvalues(k: Matrix, m: Matrix) -> tuple[float, float]:
    """Eigenvalues of K z = lambda M z for symmetric 2x2 K,M."""
    aa = _det(m)
    bb = -(k[0][0]*m[1][1] + k[1][1]*m[0][0]
           - 2.0*k[0][1]*m[0][1])
    cc = _det(k)
    disc = bb*bb - 4.0*aa*cc
    if aa <= 0.0 or disc < 0.0:
        raise ValueError("mass matrix must be SPD and generalized spectrum real")
    root = math.sqrt(max(0.0, disc))
    vals = ((-bb-root)/(2.0*aa), (-bb+root)/(2.0*aa))
    return min(vals), max(vals)


def _m_inner(x: Vector, y: Vector, m: Matrix) -> float:
    my0 = m[0][0]*y[0] + m[0][1]*y[1]
    my1 = m[1][0]*y[0] + m[1][1]*y[1]
    return x[0]*my0 + x[1]*my1


def _m_norm(x: Vector, m: Matrix) -> float:
    return math.sqrt(max(0.0, _m_inner(x, x, m)))


def _mat_vec(a: Matrix, x: Vector) -> Vector:
    return (
        a[0][0]*x[0] + a[0][1]*x[1],
        a[1][0]*x[0] + a[1][1]*x[1],
    )


def _inverse_mass_times(k: Matrix, m: Matrix) -> Matrix:
    detm = _det(m)
    invm = ((m[1][1]/detm, -m[0][1]/detm),
            (-m[1][0]/detm, m[0][0]/detm))
    return (
        (invm[0][0]*k[0][0] + invm[0][1]*k[1][0],
         invm[0][0]*k[0][1] + invm[0][1]*k[1][1]),
        (invm[1][0]*k[0][0] + invm[1][1]*k[1][0],
         invm[1][0]*k[0][1] + invm[1][1]*k[1][1]),
    )


def _operator(nu: float, beta: float, m: Matrix, k: Matrix, c: Matrix) -> Matrix:
    total: Matrix = (
        (nu*k[0][0] + beta*c[0][0], nu*k[0][1] + beta*c[0][1]),
        (nu*k[1][0] + beta*c[1][0], nu*k[1][1] + beta*c[1][1]),
    )
    z = _inverse_mass_times(total, m)
    return ((-z[0][0], -z[0][1]), (-z[1][0], -z[1][1]))


def derive_fem_constants(
    nu0: float = 1.0,
    nu1: float = 0.25,
    beta: float = 0.4,
    mu_min: float = 0.0,
    mu_max: float = 1.0,
    mu_ref: float = 0.5,
    horizon: float = 1.0,
    initial: Vector = (1.0, 0.5),
    length: float = 1.0,
) -> dict[str, float]:
    """Derive uniform BM07 inputs in the consistent-mass norm.

    The semidiscrete system is M u' + (nu(mu) K + beta C)u = 0,
    nu(mu)=nu0+nu1*mu. C is skew-symmetric under homogeneous Dirichlet
    boundary conditions, so it contributes zero to the M-logarithmic norm.
    """
    _validate(nu0, nu1, beta, mu_min, mu_max, mu_ref, horizon, initial, 1, 1)
    m, k, c = assemble_p1_matrices(length)
    lam_min, lam_max = _generalized_eigenvalues(k, m)
    nu_min = nu0 + nu1*mu_min
    nu_ref = nu0 + nu1*mu_ref
    omega = -nu_min*lam_min
    omega_ref = -nu_ref*lam_min
    initial_norm = _m_norm(initial, m)
    v_bound = initial_norm * math.exp(max(0.0, omega_ref*horizon))
    delta_mu = max(abs(mu_min-mu_ref), abs(mu_max-mu_ref))
    operator_derivative_norm = nu1*lam_max
    residual = delta_mu*operator_derivative_norm*v_bound
    q_bound = operator_derivative_norm*v_bound
    coupling = operator_derivative_norm
    cert = certify_coupled_linear(
        horizon=horizon,
        log_norm_bound=omega,
        initial_state_error=0.0,
        initial_sensitivity_error=0.0,
        residual_bound=residual,
        differentiated_residual_bound=q_bound,
        coupling_bound=coupling,
        state_tolerance=1.0,
        sensitivity_tolerance=1.0,
    )
    return {
        "mesh_elements": 3.0,
        "interior_dofs": 2.0,
        "mass_determinant": _det(m),
        "lambda_min_stiffness_mass": lam_min,
        "lambda_max_stiffness_mass": lam_max,
        "log_norm_bound": omega,
        "reference_log_norm": omega_ref,
        "operator_derivative_norm": operator_derivative_norm,
        "reduced_trajectory_bound": v_bound,
        "parameter_distance": delta_mu,
        "residual_bound": residual,
        "differentiated_residual_bound": q_bound,
        "coupling_bound": coupling,
        "state_upper_bound": cert.state_upper_bound,
        "sensitivity_upper_bound": cert.sensitivity_upper_bound,
    }


def _rhs(
    y: tuple[float, float, float, float, float, float],
    a: Matrix, a_mu: Matrix, a_ref: Matrix,
) -> tuple[float, float, float, float, float, float]:
    u: Vector = (y[0], y[1])
    d: Vector = (y[2], y[3])
    v: Vector = (y[4], y[5])
    au = _mat_vec(a, u)
    ad = _mat_vec(a, d)
    amu = _mat_vec(a_mu, u)
    av = _mat_vec(a_ref, v)
    return (au[0], au[1], ad[0]+amu[0], ad[1]+amu[1], av[0], av[1])


def _rk4(
    y: tuple[float, float, float, float, float, float],
    dt: float, a: Matrix, a_mu: Matrix, a_ref: Matrix,
) -> tuple[float, float, float, float, float, float]:
    k1 = _rhs(y, a, a_mu, a_ref)
    y2 = tuple(x+0.5*dt*k for x,k in zip(y,k1))
    k2 = _rhs(y2,a,a_mu,a_ref)
    y3 = tuple(x+0.5*dt*k for x,k in zip(y,k2))
    k3 = _rhs(y3,a,a_mu,a_ref)
    y4 = tuple(x+dt*k for x,k in zip(y,k3))
    k4 = _rhs(y4,a,a_mu,a_ref)
    return tuple(
        x+dt*(p+2*q+2*r+s)/6.0
        for x,p,q,r,s in zip(y,k1,k2,k3,k4)
    )


def run_benchmark(
    nu0: float = 1.0,
    nu1: float = 0.25,
    beta: float = 0.4,
    mu_min: float = 0.0,
    mu_max: float = 1.0,
    mu_ref: float = 0.5,
    horizon: float = 1.0,
    initial: Vector = (1.0, 0.5),
    length: float = 1.0,
    mu_intervals: int = 40,
    time_steps: int = 400,
) -> dict[str, float]:
    """Compare mass-norm certificate against independent RK4 grid diagnostics."""
    _validate(nu0,nu1,beta,mu_min,mu_max,mu_ref,horizon,initial,mu_intervals,time_steps)
    if not math.isfinite(length) or length <= 0.0:
        raise ValueError("length must be finite and positive")
    m,k,c = assemble_p1_matrices(length)
    constants = derive_fem_constants(
        nu0,nu1,beta,mu_min,mu_max,mu_ref,horizon,initial,length
    )
    nu_derivative = nu1
    a_mu = _operator(nu_derivative,beta*0.0,m,k,c)
    a_ref = _operator(nu0+nu1*mu_ref,beta,m,k,c)
    dt = horizon/time_steps if time_steps else 0.0
    max_e = 0.0
    max_d = 0.0
    for j in range(mu_intervals+1):
        mu = mu_min+(mu_max-mu_min)*j/mu_intervals
        a = _operator(nu0+nu1*mu,beta,m,k,c)
        y = (*initial,0.0,0.0,*initial)
        for n in range(time_steps+1):
            u: Vector = (y[0],y[1])
            d: Vector = (y[2],y[3])
            v: Vector = (y[4],y[5])
            e = (u[0]-v[0],u[1]-v[1])
            max_e = max(max_e,_m_norm(e,m))
            max_d = max(max_d,_m_norm(d,m))
            if n < time_steps:
                y = _rk4(y,dt,a,a_mu,a_ref)
    return {
        **constants,
        "grid_state_error_max": max_e,
        "grid_sensitivity_error_max": max_d,
    }
