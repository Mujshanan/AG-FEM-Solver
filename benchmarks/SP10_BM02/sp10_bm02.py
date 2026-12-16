"""SP-10-BM02: nonzero-residual and sensitivity-error heat benchmark."""
from __future__ import annotations

import math


def _validate(a, k, nu0, c, mu_min, mu_max, mu_ref, horizon):
    if k <= 0 or a < 0 or c < 0 or horizon < 0:
        raise ValueError("require k>0, a>=0, c>=0, and horizon>=0")
    if mu_min > mu_max or not (mu_min <= mu_ref <= mu_max):
        raise ValueError("invalid parameter interval or reference parameter")
    if nu0 + c * mu_min <= 0:
        raise ValueError("diffusivity must remain positive")


def rate(mu: float, k: int, nu0: float = 0.5, c: float = 1.0) -> float:
    return k * k * (nu0 + c * mu)


def exact_coefficient(t: float, mu: float, a: float = 0.7, k: int = 3,
                      nu0: float = 0.5, c: float = 1.0) -> float:
    return a * math.exp(-rate(mu, k, nu0, c) * t)


def reduced_coefficient(t: float, mu_ref: float = 0.5, a: float = 0.7,
                        k: int = 3, nu0: float = 0.5,
                        c: float = 1.0) -> float:
    """Parameter-frozen trajectory; mu is intentionally absent."""
    return a * math.exp(-rate(mu_ref, k, nu0, c) * t)


def state_error(t: float, mu: float, a: float = 0.7, k: int = 3,
                nu0: float = 0.5, c: float = 1.0,
                mu_ref: float = 0.5) -> float:
    return abs(exact_coefficient(t, mu, a, k, nu0, c)
               - reduced_coefficient(t, mu_ref, a, k, nu0, c))


def sensitivity_error(t: float, mu: float, a: float = 0.7, k: int = 3,
                      nu0: float = 0.5, c: float = 1.0) -> float:
    """Norm of D_mu(u-v); the frozen reduced trajectory has zero derivative."""
    lam = rate(mu, k, nu0, c)
    return abs(a * c * k * k * t * math.exp(-lam * t))


def primal_residual(t: float, mu: float, a: float = 0.7, k: int = 3,
                    nu0: float = 0.5, c: float = 1.0,
                    mu_ref: float = 0.5) -> float:
    lam = rate(mu, k, nu0, c)
    lam_ref = rate(mu_ref, k, nu0, c)
    return (lam - lam_ref) * reduced_coefficient(t, mu_ref, a, k, nu0, c)


def differentiated_residual(t: float, mu: float, a: float = 0.7,
                             k: int = 3, nu0: float = 0.5,
                             c: float = 1.0,
                             mu_ref: float = 0.5) -> float:
    """D_mu of the full-equation residual of the frozen trajectory."""
    return c * k * k * reduced_coefficient(t, mu_ref, a, k, nu0, c)


def sensitivity_defect_forcing(t: float, mu: float, a: float = 0.7,
                               k: int = 3, nu0: float = 0.5,
                               c: float = 1.0,
                               mu_ref: float = 0.5) -> float:
    """D_mu r + lambda' e; equals c*k^2*u exactly."""
    return (differentiated_residual(t, mu, a, k, nu0, c, mu_ref)
            + c * k * k * (
                exact_coefficient(t, mu, a, k, nu0, c)
                - reduced_coefficient(t, mu_ref, a, k, nu0, c)
            ))


def _max_t_exp(rate_min: float, horizon: float) -> float:
    t_star = min(horizon, 1.0 / rate_min)
    return t_star * math.exp(-rate_min * t_star)


def certify(a: float = 0.7, k: int = 3, nu0: float = 0.5,
            c: float = 1.0, mu_min: float = 0.0,
            mu_max: float = 1.0, mu_ref: float = 0.5,
            horizon: float = 1.0) -> dict[str, float]:
    """Return uniform state/sensitivity bounds from analytic semigroup estimates."""
    _validate(a, k, nu0, c, mu_min, mu_max, mu_ref, horizon)
    lam_min = rate(mu_min, k, nu0, c)
    lam_ref = rate(mu_ref, k, nu0, c)
    delta_lam = max(abs(rate(mu_min, k, nu0, c) - lam_ref),
                    abs(rate(mu_max, k, nu0, c) - lam_ref))
    max_kernel = _max_t_exp(lam_min, horizon)
    t_star = min(horizon, 1.0 / lam_min)
    return {
        "state_bound": a * delta_lam * max_kernel,
        "sensitivity_bound": a * c * k * k * max_kernel,
        "lambda_min": lam_min,
        "delta_lambda": delta_lam,
        "kernel_maximizer_time": t_star,
        "primal_initial_error": 0.0,
        "sensitivity_initial_error": 0.0,
    }


def run_grid(mu_intervals: int = 200, t_intervals: int = 400,
             **params) -> dict[str, float]:
    if mu_intervals < 1 or t_intervals < 1:
        raise ValueError("grid interval counts must be positive")
    a = params.get("a", 0.7)
    k = params.get("k", 3)
    nu0 = params.get("nu0", 0.5)
    c = params.get("c", 1.0)
    mu_min = params.get("mu_min", 0.0)
    mu_max = params.get("mu_max", 1.0)
    mu_ref = params.get("mu_ref", 0.5)
    horizon = params.get("horizon", 1.0)
    _validate(a, k, nu0, c, mu_min, mu_max, mu_ref, horizon)
    max_state = max_sens = max_residual = 0.0
    for i in range(mu_intervals + 1):
        mu = mu_min + (mu_max - mu_min) * i / mu_intervals
        for j in range(t_intervals + 1):
            t = horizon * j / t_intervals
            max_state = max(max_state, state_error(t, mu, a, k, nu0, c, mu_ref))
            max_sens = max(max_sens, sensitivity_error(t, mu, a, k, nu0, c))
            max_residual = max(max_residual, abs(primal_residual(
                t, mu, a, k, nu0, c, mu_ref)))
    return {
        "grid_state_max": max_state,
        "grid_sensitivity_max": max_sens,
        "grid_primal_residual_max": max_residual,
    }
