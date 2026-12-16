"""SP-10-BM03: multi-mode heat benchmark with initial and residual defects.

All modes are orthonormal. The reduced trajectory retains two modes with
parameter-frozen coefficients; the third exact mode is omitted.
"""
from __future__ import annotations

import math

MODES = (1, 2, 4)
EXACT_AMPLITUDES = (1.0, 0.4, 0.2)
REDUCED_AMPLITUDES = (0.85, 0.5, 0.0)
RETAINED = (0, 1)


def _validate(nu0, c, mu_min, mu_max, mu_ref, horizon):
    if nu0 <= 0 or c < 0 or horizon < 0:
        raise ValueError("require nu0>0, c>=0, and horizon>=0")
    if mu_min > mu_max or not mu_min <= mu_ref <= mu_max:
        raise ValueError("invalid parameter interval or reference parameter")
    if nu0 + c * mu_min <= 0:
        raise ValueError("diffusivity must remain positive")


def rate(k: int, mu: float, nu0: float = 0.5, c: float = 1.0) -> float:
    return k * k * (nu0 + c * mu)


def exact_coefficients(t: float, mu: float, nu0: float = 0.5,
                       c: float = 1.0) -> tuple[float, ...]:
    return tuple(a * math.exp(-rate(k, mu, nu0, c) * t)
                 for k, a in zip(MODES, EXACT_AMPLITUDES))


def reduced_coefficients(t: float, mu_ref: float = 0.5,
                         nu0: float = 0.5, c: float = 1.0
                         ) -> tuple[float, ...]:
    return tuple(b * math.exp(-rate(k, mu_ref, nu0, c) * t)
                 for k, b in zip(MODES, REDUCED_AMPLITUDES))


def state_error(t: float, mu: float, nu0: float = 0.5, c: float = 1.0,
                mu_ref: float = 0.5) -> float:
    u, v = exact_coefficients(t, mu, nu0, c), reduced_coefficients(t, mu_ref, nu0, c)
    return math.sqrt(sum((x-y)**2 for x, y in zip(u, v)))


def sensitivity_error(t: float, mu: float, nu0: float = 0.5,
                      c: float = 1.0) -> float:
    # The frozen reduced trajectory has zero parameter derivative.
    vals = tuple(a * c * k*k * t * math.exp(-rate(k, mu, nu0, c)*t)
                 for k, a in zip(MODES, EXACT_AMPLITUDES))
    return math.sqrt(sum(x*x for x in vals))


def primal_residual(t: float, mu: float, nu0: float = 0.5, c: float = 1.0,
                    mu_ref: float = 0.5) -> tuple[float, ...]:
    v = reduced_coefficients(t, mu_ref, nu0, c)
    return tuple((rate(k, mu, nu0, c)-rate(k, mu_ref, nu0, c))*v[i]
                 for i, k in enumerate(MODES))


def differentiated_residual(t: float, mu: float, nu0: float = 0.5,
                            c: float = 1.0, mu_ref: float = 0.5
                            ) -> tuple[float, ...]:
    v = reduced_coefficients(t, mu_ref, nu0, c)
    return tuple(c*k*k*v[i] for i, k in enumerate(MODES))


def sensitivity_defect_forcing(t: float, mu: float, nu0: float = 0.5,
                               c: float = 1.0, mu_ref: float = 0.5
                               ) -> tuple[float, ...]:
    """q + lambda' e; retained entries equal lambda' u, omitted too."""
    u = exact_coefficients(t, mu, nu0, c)
    q = differentiated_residual(t, mu, nu0, c, mu_ref)
    v = reduced_coefficients(t, mu_ref, nu0, c)
    return tuple(q[i] + c*k*k*(u[i]-v[i])
                 for i, k in enumerate(MODES))


def _kernel_max(lam_min: float, horizon: float) -> tuple[float, float]:
    if horizon == 0:
        return 0.0, 0.0
    t_star = min(horizon, 1.0/lam_min)
    return t_star*math.exp(-lam_min*t_star), t_star


def certify(nu0: float = 0.5, c: float = 1.0, mu_min: float = 0.0,
            mu_max: float = 1.0, mu_ref: float = 0.5,
            horizon: float = 1.0) -> dict[str, float]:
    """Conservative uniform L2 bounds, combining orthogonal modal bounds."""
    _validate(nu0, c, mu_min, mu_max, mu_ref, horizon)
    state_sq = sensitivity_sq = 0.0
    for i, k in enumerate(MODES):
        a, b = EXACT_AMPLITUDES[i], REDUCED_AMPLITUDES[i]
        lam_min = rate(k, mu_min, nu0, c)
        lam_ref = rate(k, mu_ref, nu0, c)
        delta = max(abs(rate(k, mu_min, nu0, c)-lam_ref),
                    abs(rate(k, mu_max, nu0, c)-lam_ref))
        kernel, _ = _kernel_max(lam_min, horizon)
        # Initial mismatch decays; the residual convolution is bounded by
        # |b|*|lambda-lambda_ref|*t*exp(-lambda_min*t).
        if i in RETAINED:
            modal_state = abs(a-b) + abs(b)*delta*kernel
        else:
            modal_state = abs(a)
        state_sq += modal_state**2
        sensitivity_sq += (abs(a)*c*k*k*kernel)**2
    lam_min_all = min(rate(k, mu_min, nu0, c) for k in MODES)
    kernel_all, t_star = _kernel_max(lam_min_all, horizon)
    return {
        "state_bound": math.sqrt(state_sq),
        "sensitivity_bound": math.sqrt(sensitivity_sq),
        "initial_state_error": math.sqrt(sum((a-b)**2 for a,b in zip(
            EXACT_AMPLITUDES, REDUCED_AMPLITUDES))),
        "initial_sensitivity_error": 0.0,
        "kernel_maximizer_time_for_slowest_mode": t_star,
        "slowest_rate": lam_min_all,
        "slowest_kernel_max": kernel_all,
    }


def run_grid(mu_intervals: int = 200, t_intervals: int = 400,
             **params) -> dict[str, float]:
    if mu_intervals < 1 or t_intervals < 1:
        raise ValueError("grid interval counts must be positive")
    p = dict(nu0=0.5, c=1.0, mu_min=0.0, mu_max=1.0,
             mu_ref=0.5, horizon=1.0)
    p.update(params)
    _validate(**{k:p[k] for k in ("nu0","c","mu_min","mu_max","mu_ref","horizon")})
    maxima = [0.0, 0.0, 0.0]
    for i in range(mu_intervals+1):
        mu = p["mu_min"]+(p["mu_max"]-p["mu_min"])*i/mu_intervals
        for j in range(t_intervals+1):
            t = p["horizon"]*j/t_intervals
            maxima[0] = max(maxima[0], state_error(t,mu,p["nu0"],p["c"],p["mu_ref"]))
            maxima[1] = max(maxima[1], sensitivity_error(t,mu,p["nu0"],p["c"]))
            rr = primal_residual(t,mu,p["nu0"],p["c"],p["mu_ref"])
            maxima[2] = max(maxima[2], math.sqrt(sum(x*x for x in rr)))
    return {"grid_state_max": maxima[0], "grid_sensitivity_max": maxima[1],
            "grid_primal_residual_max": maxima[2]}
