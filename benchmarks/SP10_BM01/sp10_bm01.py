"""Reproducible SP-10-BM01 periodic heat-equation benchmark.

Uses only the Python standard library. The single-mode Fourier tail makes the
state and parameter-sensitivity errors available in closed form.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path

AMPLITUDES = {1: 1.0, 2: 0.4, 4: 0.2}
RETAINED_MODES = (1, 2)
ALL_MODES = (1, 2, 4)
MU_MIN, MU_MAX = 0.0, 1.0
T_MIN, T_MAX = 0.0, 1.0
STATE_BOUND = 0.2
SENSITIVITY_BOUND = 0.4 / math.e


def diffusivity(mu: float) -> float:
    """Parameter-dependent diffusion coefficient."""
    return 0.5 + mu


def exact_mode_coefficient(k: int, t: float, mu: float) -> float:
    """Coefficient multiplying the normalized mode phi_k."""
    return AMPLITUDES[k] * math.exp(-diffusivity(mu) * k * k * t)


def reduced_mode_coefficient(k: int, t: float, mu: float) -> float:
    """Reduced coefficient; the k=4 mode is absent."""
    if k not in RETAINED_MODES:
        return 0.0
    return exact_mode_coefficient(k, t, mu)


def state_error_norm(t: float, mu: float) -> float:
    """Exact L2 state-error norm, using orthonormal Fourier modes."""
    return 0.2 * math.exp(-16.0 * diffusivity(mu) * t)


def sensitivity_error_norm(t: float, mu: float) -> float:
    """Exact L2 norm of the parameter derivative of the state error."""
    return 3.2 * t * math.exp(-16.0 * diffusivity(mu) * t)


def finite_difference_sensitivity_error_norm(t: float, mu: float, h: float) -> float:
    """Central-difference estimate of d/dmu of the discarded coefficient."""
    if h <= 0:
        raise ValueError("finite-difference step h must be positive")
    plus = state_error_norm(t, mu + h)
    minus = state_error_norm(t, mu - h)
    return abs((plus - minus) / (2.0 * h))


def run_grid(mu_intervals: int = 1000, t_intervals: int = 2000) -> dict[str, float]:
    """Evaluate error norms on a rectangular grid plus the exact maximizer."""
    if mu_intervals < 1 or t_intervals < 1:
        raise ValueError("grid interval counts must be positive")

    max_state = 0.0
    max_sensitivity = 0.0
    for i in range(mu_intervals + 1):
        mu = MU_MIN + (MU_MAX - MU_MIN) * i / mu_intervals
        for j in range(t_intervals + 1):
            t = T_MIN + (T_MAX - T_MIN) * j / t_intervals
            max_state = max(max_state, state_error_norm(t, mu))
            max_sensitivity = max(max_sensitivity, sensitivity_error_norm(t, mu))

    # Explicitly include (mu,t)=(0,1/8), the exact sensitivity maximizer.
    max_sensitivity = max(max_sensitivity, sensitivity_error_norm(0.125, 0.0))
    return {"grid_state_max": max_state, "grid_sensitivity_max": max_sensitivity}


def finite_difference_check(h: float = 1e-5) -> dict[str, float]:
    """Compare finite differences against the analytic derivative at test points."""
    points = ((0.2, 0.2), (0.5, 0.125), (0.8, 0.05), (1.0, 0.3))
    worst_abs = 0.0
    worst_rel = 0.0
    for mu, t in points:
        fd = finite_difference_sensitivity_error_norm(t, mu, h)
        exact = sensitivity_error_norm(t, mu)
        worst_abs = max(worst_abs, abs(fd - exact))
        if exact > 1e-14:
            worst_rel = max(worst_rel, abs(fd - exact) / exact)
    return {"fd_worst_absolute_error": worst_abs, "fd_worst_relative_error": worst_rel}


def build_report(mu_intervals: int = 1000, t_intervals: int = 2000,
                 fd_step: float = 1e-5) -> str:
    grid = run_grid(mu_intervals, t_intervals)
    fd = finite_difference_check(fd_step)
    lines = [
        "SP-10-BM01 verification report",
        "================================",
        "Problem: periodic heat equation; nu(mu)=0.5+mu; mu in [0,1]; t in [0,1].",
        "Exact modes: k=1,2,4 with amplitudes 1.0, 0.4, 0.2.",
        "Reduced modes: k=1,2; discarded mode: k=4.",
        "",
        f"Parameter grid intervals: {mu_intervals}",
        f"Time grid intervals: {t_intervals}",
        f"Finite-difference step: {fd_step:.3e}",
        "",
        f"Analytic uniform state-error bound: {STATE_BOUND:.12f}",
        f"Computed grid state-error maximum: {grid['grid_state_max']:.12f}",
        f"Analytic uniform sensitivity-error bound: {SENSITIVITY_BOUND:.12f}",
        f"Computed grid sensitivity-error maximum (including exact maximizer): {grid['grid_sensitivity_max']:.12f}",
        "Exact sensitivity maximizer: mu=0, t=0.125",
        "",
        f"Finite-difference worst absolute discrepancy: {fd['fd_worst_absolute_error']:.6e}",
        f"Finite-difference worst relative discrepancy: {fd['fd_worst_relative_error']:.6e}",
        "",
        "Scope: analytic Fourier-tail state and parameter-sensitivity errors only.",
        "Not tested: nonlinear residuals, aliasing, interval arithmetic, FEM, or Navier-Stokes.",
    ]
    return "\n".join(lines) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mu-intervals", type=int, default=1000)
    parser.add_argument("--t-intervals", type=int, default=2000)
    parser.add_argument("--fd-step", type=float, default=1e-5)
    parser.add_argument("--report", type=Path, default=Path("reports/SP10-BM01-report.txt"))
    args = parser.parse_args()

    grid = run_grid(args.mu_intervals, args.t_intervals)
    fd = finite_difference_check(args.fd_step)
    tolerance = 1e-12
    if grid["grid_state_max"] > STATE_BOUND + tolerance:
        raise SystemExit("state-error bound check failed")
    if grid["grid_sensitivity_max"] > SENSITIVITY_BOUND + tolerance:
        raise SystemExit("sensitivity-error bound check failed")
    if fd["fd_worst_absolute_error"] > 1e-8:
        raise SystemExit("finite-difference sensitivity check failed")

    report = build_report(args.mu_intervals, args.t_intervals, args.fd_step)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(report, encoding="utf-8")
    print(report, end="")
    print(f"PASS: report written to {args.report}")


if __name__ == "__main__":
    main()
