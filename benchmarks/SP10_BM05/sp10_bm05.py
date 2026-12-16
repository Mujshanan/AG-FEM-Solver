"""SP-10-BM05: integrate BM03 with the generic BM04 certificate.

The certificate inputs are derived from coefficientwise uniform bounds, never
from BM03's exact state or sensitivity errors. Grid maxima are diagnostics.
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
from certification.sp10_residual_sensitivity import (
    Certificate,
    CertificateInput,
    certify,
)


def derive_certificate_input(
    nu0: float = 0.5,
    c: float = 1.0,
    mu_min: float = 0.0,
    mu_max: float = 1.0,
    mu_ref: float = 0.5,
    horizon: float = 1.0,
    state_tolerance: float = 1.0,
    sensitivity_tolerance: float = 1.0,
) -> CertificateInput:
    """Build BM04 inputs from independent uniform modal coefficient bounds.

    For each mode, |v_k(t)| <= |b_k| and
    |lambda_k(mu)-lambda_k(mu_ref)| <= Delta_k. Thus
    ||r|| <= R and ||D_mu r|| <= Q uniformly in (mu,t).
    The diagonal parameter derivative has operator norm C.
    """
    _validate(nu0, c, mu_min, mu_max, mu_ref, horizon)
    if (not math.isfinite(state_tolerance) or state_tolerance < 0
            or not math.isfinite(sensitivity_tolerance)
            or sensitivity_tolerance < 0):
        raise ValueError("tolerances must be finite and nonnegative")

    initial_state_sq = 0.0
    residual_sq = 0.0
    differentiated_residual_sq = 0.0
    coupling = 0.0

    for k, a0, b0 in zip(MODES, EXACT_AMPLITUDES, REDUCED_AMPLITUDES):
        initial_state_sq += (a0 - b0) ** 2
        lam_ref = rate(k, mu_ref, nu0, c)
        delta = max(
            abs(rate(k, mu_min, nu0, c) - lam_ref),
            abs(rate(k, mu_max, nu0, c) - lam_ref),
        )
        residual_sq += (abs(b0) * delta) ** 2
        differentiated_residual_sq += (abs(b0) * c * k * k) ** 2
        coupling = max(coupling, c * k * k)

    return CertificateInput(
        horizon=horizon,
        state_initial_error=math.sqrt(initial_state_sq),
        sensitivity_initial_error=0.0,
        state_residual_bound=math.sqrt(residual_sq),
        differentiated_residual_bound=math.sqrt(differentiated_residual_sq),
        state_growth_bound=0.0,
        sensitivity_growth_bound=0.0,
        state_to_sensitivity_coupling=coupling,
        state_tolerance=state_tolerance,
        sensitivity_tolerance=sensitivity_tolerance,
    )


def run_comparison(
    mu_intervals: int = 200,
    t_intervals: int = 400,
    **params,
) -> dict[str, float | str]:
    """Return BM04 bounds and BM03 grid diagnostics for comparison."""
    data = derive_certificate_input(**params)
    certificate: Certificate = certify(data)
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
        "state_certificate_upper_bound": certificate.state_upper_bound,
        "sensitivity_certificate_upper_bound": certificate.sensitivity_upper_bound,
        "grid_state_error_max": grid["grid_state_max"],
        "grid_sensitivity_error_max": grid["grid_sensitivity_max"],
        "grid_primal_residual_max": grid["grid_primal_residual_max"],
        "state_verdict": certificate.state_verdict.value,
        "sensitivity_verdict": certificate.sensitivity_verdict.value,
        "overall_verdict": certificate.overall_verdict.value,
        "state_residual_bound": data.state_residual_bound,
        "differentiated_residual_bound": data.differentiated_residual_bound,
        "state_to_sensitivity_coupling": data.state_to_sensitivity_coupling,
    }
