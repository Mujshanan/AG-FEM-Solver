"""SP-10-BM06: modewise semigroup-convolution certificate for BM03.

Unlike BM05's scalar Gronwall relaxation, this adapter preserves the diagonal
heat semigroup mode by mode and computes continuous-time modal suprema.
"""
from __future__ import annotations

import math

from benchmarks.SP10_BM03.sp10_bm03 import (
    MODES,
    EXACT_AMPLITUDES,
    REDUCED_AMPLITUDES,
    _validate,
    rate,
    run_grid,
)
from certification.sp10_residual_sensitivity import Certificate, Verdict


def _state_mode_supremum(
    k: int,
    a: float,
    b: float,
    nu0: float,
    c: float,
    mu_min: float,
    mu_max: float,
    mu_ref: float,
    horizon: float,
) -> float:
    """Exact sup_t,mu |a exp(-lambda(mu)t)-b exp(-lambda_ref t)|.

    For fixed t, the expression before absolute value is monotone in lambda
    because a >= 0. Its absolute maximum over the lambda interval is therefore
    attained at one of the two parameter endpoints. For either endpoint the
    only interior time critical point is given by the derivative equation.
    """
    lam_ref = rate(k, mu_ref, nu0, c)
    candidates: list[float] = []
    for mu in (mu_min, mu_max):
        lam = rate(k, mu, nu0, c)

        def defect(t: float) -> float:
            return a * math.exp(-lam * t) - b * math.exp(-lam_ref * t)

        times = [0.0, horizon]
        if a > 0.0 and b > 0.0 and lam > 0.0 and lam_ref > 0.0:
            if abs(lam - lam_ref) > 1e-14:
                t_star = math.log((a * lam) / (b * lam_ref)) / (lam - lam_ref)
                if 0.0 < t_star < horizon:
                    times.append(t_star)
        candidates.extend(abs(defect(t)) for t in times)
    return max(candidates, default=0.0)


def derive_modewise_bounds(
    nu0: float = 0.5,
    c: float = 1.0,
    mu_min: float = 0.0,
    mu_max: float = 1.0,
    mu_ref: float = 0.5,
    horizon: float = 1.0,
) -> dict[str, float]:
    """Derive continuous-time state/sensitivity bounds by modal convolution."""
    _validate(nu0, c, mu_min, mu_max, mu_ref, horizon)
    state_sq = 0.0
    sensitivity_sq = 0.0
    for k, a, b in zip(MODES, EXACT_AMPLITUDES, REDUCED_AMPLITUDES):
        state_k = _state_mode_supremum(
            k, a, b, nu0, c, mu_min, mu_max, mu_ref, horizon
        )
        state_sq += state_k * state_k

        lam_min = rate(k, mu_min, nu0, c)
        if horizon == 0.0 or c == 0.0:
            sensitivity_k = 0.0
        else:
            t_star = min(horizon, 1.0 / lam_min)
            sensitivity_k = abs(a) * c * k * k * t_star * math.exp(-lam_min * t_star)
        sensitivity_sq += sensitivity_k * sensitivity_k

    state_bound = math.sqrt(state_sq)
    sensitivity_bound = math.sqrt(sensitivity_sq)
    if not math.isfinite(state_bound) or not math.isfinite(sensitivity_bound):
        raise ValueError("computed modewise bound is non-finite")
    return {
        "state_upper_bound": state_bound,
        "sensitivity_upper_bound": sensitivity_bound,
    }


def _decision(upper: float, tolerance: float) -> Verdict:
    return Verdict.PASS if upper <= tolerance else Verdict.ABSTAIN


def certify_modewise(
    nu0: float = 0.5,
    c: float = 1.0,
    mu_min: float = 0.0,
    mu_max: float = 1.0,
    mu_ref: float = 0.5,
    horizon: float = 1.0,
    state_tolerance: float = 1.0,
    sensitivity_tolerance: float = 1.0,
) -> Certificate:
    """Return the BM04-compatible certificate record using sharper bounds.

    This shares BM04's Certificate/Verdict contract. It does not call BM04's
    scalar-Grönwall certify function because its inputs are modewise
    semigroup-convolution bounds rather than scalar residual constants.
    """
    for name, value in (
        ("state_tolerance", state_tolerance),
        ("sensitivity_tolerance", sensitivity_tolerance),
    ):
        if not math.isfinite(value) or value < 0.0:
            raise ValueError(f"{name} must be finite and nonnegative")
    bounds = derive_modewise_bounds(
        nu0=nu0, c=c, mu_min=mu_min, mu_max=mu_max,
        mu_ref=mu_ref, horizon=horizon,
    )
    state_verdict = _decision(bounds["state_upper_bound"], state_tolerance)
    sensitivity_verdict = _decision(
        bounds["sensitivity_upper_bound"], sensitivity_tolerance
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


def run_comparison(
    mu_intervals: int = 200,
    t_intervals: int = 400,
    **params,
) -> dict[str, float | str]:
    """Compare modewise continuous bounds with BM03 grid diagnostics."""
    cert = certify_modewise(**params)
    grid = run_grid(
        mu_intervals=mu_intervals,
        t_intervals=t_intervals,
        nu0=params.get("nu0", 0.5),
        c=params.get("c", 1.0),
        mu_min=params.get("mu_min", 0.0),
        mu_max=params.get("mu_max", 1.0),
        mu_ref=params.get("mu_ref", 0.5),
        horizon=params.get("horizon", 1.0),
    )
    return {
        "state_certificate_upper_bound": cert.state_upper_bound,
        "sensitivity_certificate_upper_bound": cert.sensitivity_upper_bound,
        "grid_state_error_max": grid["grid_state_max"],
        "grid_sensitivity_error_max": grid["grid_sensitivity_max"],
        "state_verdict": cert.state_verdict.value,
        "sensitivity_verdict": cert.sensitivity_verdict.value,
        "overall_verdict": cert.overall_verdict.value,
    }
