"""SP-10-BM07: coupled linear error certificate via logarithmic norms.

The caller supplies a uniform logarithmic-norm upper bound and residual/
coupling bounds justified independently for the operator family.
"""
from __future__ import annotations

import math

from certification.sp10_residual_sensitivity import Certificate, Verdict


def _validate(
    horizon: float,
    log_norm_bound: float,
    initial_state_error: float,
    initial_sensitivity_error: float,
    residual_bound: float,
    differentiated_residual_bound: float,
    coupling_bound: float,
    state_tolerance: float,
    sensitivity_tolerance: float,
) -> None:
    values = {
        "horizon": horizon,
        "log_norm_bound": log_norm_bound,
        "initial_state_error": initial_state_error,
        "initial_sensitivity_error": initial_sensitivity_error,
        "residual_bound": residual_bound,
        "differentiated_residual_bound": differentiated_residual_bound,
        "coupling_bound": coupling_bound,
        "state_tolerance": state_tolerance,
        "sensitivity_tolerance": sensitivity_tolerance,
    }
    for name, value in values.items():
        if not math.isfinite(value):
            raise ValueError(f"{name} must be finite")
    if horizon < 0.0:
        raise ValueError("horizon must be nonnegative")
    for name in (
        "initial_state_error", "initial_sensitivity_error",
        "residual_bound", "differentiated_residual_bound",
        "coupling_bound", "state_tolerance", "sensitivity_tolerance",
    ):
        if values[name] < 0.0:
            raise ValueError(f"{name} must be nonnegative")


def _phi1(omega: float, horizon: float) -> float:
    """Integral_0^T exp(omega*s) ds, evaluated stably near omega*T=0."""
    x = omega * horizon
    if abs(x) < 1e-4:
        # T * sum_{n>=0} x^n / (n! (n+1)).
        term = 1.0
        total = 1.0
        for n in range(1, 12):
            term *= x / n
            total += term / (n + 1)
        return horizon * total
    return math.expm1(x) / omega


def _phi2(omega: float, horizon: float) -> float:
    """Integral_0^T s*exp(omega*s) ds, evaluated stably near zero."""
    x = omega * horizon
    if abs(x) < 1e-3:
        # T^2 * sum_{n>=0} x^n / (n! (n+2)).
        term = 1.0
        total = 0.5
        for n in range(1, 14):
            term *= x / n
            total += term / (n + 2)
        return horizon * horizon * total
    return (math.exp(x) * (x - 1.0) + 1.0) / (omega * omega)


def derive_coupled_bounds(
    horizon: float,
    log_norm_bound: float,
    initial_state_error: float,
    initial_sensitivity_error: float,
    residual_bound: float,
    differentiated_residual_bound: float,
    coupling_bound: float,
) -> dict[str, float]:
    """Derive uniform state and sensitivity bounds from logarithmic norms.

    Assumptions, uniform over the parameter set:
      mu_2(A(mu)) <= log_norm_bound,
      ||f(t,mu)|| <= residual_bound,
      ||G(t,mu)|| <= coupling_bound,
      ||q(t,mu)|| <= differentiated_residual_bound.

    For e' = A e + f and d' = A d + G e + q, variation of constants
    gives the stated estimates. No diagonalizability or normality is needed.
    """
    _validate(
        horizon, log_norm_bound, initial_state_error,
        initial_sensitivity_error, residual_bound,
        differentiated_residual_bound, coupling_bound, 0.0, 0.0,
    )
    x = log_norm_bound * horizon
    try:
        growth = math.exp(x)
        phi1 = _phi1(log_norm_bound, horizon)
        phi2 = _phi2(log_norm_bound, horizon)
        state = growth * initial_state_error + residual_bound * phi1
        sensitivity = (
            growth * initial_sensitivity_error
            + differentiated_residual_bound * phi1
            + coupling_bound * (
                initial_state_error * horizon * growth
                + residual_bound * phi2
            )
        )
    except OverflowError as exc:
        raise ValueError("computed bound overflowed") from exc

    if not all(math.isfinite(v) for v in (state, sensitivity)):
        raise ValueError("computed bound is non-finite")
    return {
        "state_upper_bound": state,
        "sensitivity_upper_bound": sensitivity,
        "growth_factor": growth,
        "phi1": phi1,
        "phi2": phi2,
    }


def certify_coupled_linear(
    horizon: float,
    log_norm_bound: float,
    initial_state_error: float,
    initial_sensitivity_error: float,
    residual_bound: float,
    differentiated_residual_bound: float,
    coupling_bound: float,
    state_tolerance: float,
    sensitivity_tolerance: float,
) -> Certificate:
    """Return a BM04-compatible certificate from explicit operator bounds."""
    bounds = derive_coupled_bounds(
        horizon=horizon,
        log_norm_bound=log_norm_bound,
        initial_state_error=initial_state_error,
        initial_sensitivity_error=initial_sensitivity_error,
        residual_bound=residual_bound,
        differentiated_residual_bound=differentiated_residual_bound,
        coupling_bound=coupling_bound,
    )
    _validate(
        horizon, log_norm_bound, initial_state_error,
        initial_sensitivity_error, residual_bound,
        differentiated_residual_bound, coupling_bound,
        state_tolerance, sensitivity_tolerance,
    )
    state_verdict = (
        Verdict.PASS if bounds["state_upper_bound"] <= state_tolerance
        else Verdict.ABSTAIN
    )
    sensitivity_verdict = (
        Verdict.PASS
        if bounds["sensitivity_upper_bound"] <= sensitivity_tolerance
        else Verdict.ABSTAIN
    )
    overall = (
        Verdict.PASS
        if state_verdict is Verdict.PASS and sensitivity_verdict is Verdict.PASS
        else Verdict.ABSTAIN
    )
    return Certificate(
        state_upper_bound=bounds["state_upper_bound"],
        sensitivity_upper_bound=bounds["sensitivity_upper_bound"],
        state_lower_bound=None,
        sensitivity_lower_bound=None,
        state_verdict=state_verdict,
        sensitivity_verdict=sensitivity_verdict,
        overall_verdict=overall,
    )
