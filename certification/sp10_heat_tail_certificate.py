"""Independent modal energy certificate for SP-10-BM01.

This module does not call the benchmark's error-norm functions. It derives
bounds from the discarded-mode initial defect and the differentiated
parameter equation, using the exact heat semigroup on that mode.
"""
from __future__ import annotations

from dataclasses import dataclass
import math


@dataclass(frozen=True)
class HeatTailCertificate:
    state_bound: float
    sensitivity_bound: float
    discarded_initial_norm: float
    primal_residual_bound: float
    sensitivity_initial_norm: float
    sensitivity_forcing_mode: int
    maximizer_mu: float
    maximizer_time: float


def certify_single_discarded_mode(
    amplitude: float,
    wave_number: int,
    mu_min: float,
    mu_max: float,
    time_horizon: float,
    diffusivity_offset: float = 0.5,
    diffusivity_slope: float = 1.0,
) -> HeatTailCertificate:
    """Certify one omitted orthonormal Fourier mode for affine diffusivity.

    The retained approximation has zero full-PDE residual because every
    retained Fourier mode solves its scalar heat equation exactly. The
    omitted mode is represented by its initial defect. Its sensitivity is
    bounded by the exact differentiated semigroup response.
    """
    if amplitude < 0.0 or wave_number <= 0:
        raise ValueError("amplitude must be nonnegative and wave_number positive")
    if mu_min > mu_max or time_horizon < 0.0:
        raise ValueError("invalid parameter interval or time horizon")
    if diffusivity_slope < 0.0:
        raise ValueError("diffusivity_slope must be nonnegative")

    k2 = float(wave_number * wave_number)
    nu_min = diffusivity_offset + diffusivity_slope * mu_min
    if nu_min <= 0.0:
        raise ValueError("diffusivity must remain positive")

    # L2 contraction gives the initial-tail bound, attained at t=0.
    state_bound = amplitude
    primal_residual_bound = 0.0
    sensitivity_initial_norm = 0.0

    # For the omitted mode, differentiating exp(-nu(mu) k^2 t)
    # gives |a| |nu'| k^2 t exp(-nu k^2 t).
    # Its unconstrained maximizer is t*=1/(nu k^2).
    t_star = 1.0 / (nu_min * k2)
    t_eval = min(t_star, time_horizon)
    sensitivity_bound = (
        amplitude
        * diffusivity_slope
        * k2
        * t_eval
        * math.exp(-nu_min * k2 * t_eval)
    )

    return HeatTailCertificate(
        state_bound=state_bound,
        sensitivity_bound=sensitivity_bound,
        discarded_initial_norm=amplitude,
        primal_residual_bound=primal_residual_bound,
        sensitivity_initial_norm=sensitivity_initial_norm,
        sensitivity_forcing_mode=wave_number,
        maximizer_mu=mu_min,
        maximizer_time=t_eval,
    )
