"""Equation-independent residual-to-sensitivity a posteriori bound."""
from __future__ import annotations
from dataclasses import dataclass
from enum import Enum
import math

class Verdict(str, Enum):
    PASS = "PASS"
    FAIL = "FAIL"
    ABSTAIN = "ABSTAIN"

@dataclass(frozen=True)
class CertificateInput:
    horizon: float
    state_initial_error: float
    sensitivity_initial_error: float
    state_residual_bound: float
    differentiated_residual_bound: float
    state_growth_bound: float
    sensitivity_growth_bound: float
    state_to_sensitivity_coupling: float
    state_tolerance: float
    sensitivity_tolerance: float
    state_error_lower_bound: float | None = None
    sensitivity_error_lower_bound: float | None = None

@dataclass(frozen=True)
class Certificate:
    state_upper_bound: float
    sensitivity_upper_bound: float
    state_lower_bound: float | None
    sensitivity_lower_bound: float | None
    state_verdict: Verdict
    sensitivity_verdict: Verdict
    overall_verdict: Verdict

def _check(name: str, value: float) -> None:
    if not math.isfinite(value) or value < 0:
        raise ValueError(f"{name} must be finite and nonnegative")

def _phi(growth: float, horizon: float) -> float:
    if abs(growth) < 1e-12:
        return horizon
    return math.expm1(growth*horizon)/growth

def certify(data: CertificateInput) -> Certificate:
    """Assume ||e||' <= a||e||+R and ||d||' <= b||d||+Q+C||e||."""
    names = ("horizon", "state_initial_error", "sensitivity_initial_error",
             "state_residual_bound", "differentiated_residual_bound",
             "state_growth_bound", "sensitivity_growth_bound",
             "state_to_sensitivity_coupling", "state_tolerance",
             "sensitivity_tolerance")
    for name in names:
        _check(name, getattr(data, name))
    for name in ("state_error_lower_bound", "sensitivity_error_lower_bound"):
        value = getattr(data, name)
        if value is not None:
            _check(name, value)

    T, a, b = data.horizon, data.state_growth_bound, data.sensitivity_growth_bound
    R, Q, C = (data.state_residual_bound, data.differentiated_residual_bound,
               data.state_to_sensitivity_coupling)
    E = math.exp(a*T)*data.state_initial_error + R*_phi(a, T)
    D = (math.exp(b*T)*data.sensitivity_initial_error
         + (Q+C*E)*_phi(b, T))
    if not math.isfinite(E) or not math.isfinite(D):
        raise ValueError("computed upper bounds overflow; rescale the certificate")
    if data.state_error_lower_bound is not None and data.state_error_lower_bound > E:
        raise ValueError("state lower bound exceeds the computed upper bound")
    if (data.sensitivity_error_lower_bound is not None
            and data.sensitivity_error_lower_bound > D):
        raise ValueError("sensitivity lower bound exceeds the computed upper bound")

    def decision(upper, lower, tol):
        if upper <= tol:
            return Verdict.PASS
        if lower is not None and lower > tol:
            return Verdict.FAIL
        return Verdict.ABSTAIN

    sv = decision(E, data.state_error_lower_bound, data.state_tolerance)
    dv = decision(D, data.sensitivity_error_lower_bound, data.sensitivity_tolerance)
    overall = (Verdict.FAIL if Verdict.FAIL in (sv,dv) else
               Verdict.PASS if sv is Verdict.PASS and dv is Verdict.PASS else
               Verdict.ABSTAIN)
    return Certificate(E, D, data.state_error_lower_bound,
                       data.sensitivity_error_lower_bound, sv, dv, overall)
