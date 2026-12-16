"""SP-10-BM11: outward-rounded interval bounds for the BM07 FEM certificate.

The spectral extrema and initial mass norm enter as caller-supplied enclosing
intervals. This module certifies all subsequent scalar bound arithmetic; it
does not itself prove that those input intervals enclose the exact FEM values.
"""
from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING

PRECISION = 80
D = Decimal


def _op(a: Decimal, b: Decimal, fn, rounding: str) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PRECISION
        ctx.rounding = rounding
        return fn(a, b)


@dataclass(frozen=True)
class Interval:
    lo: Decimal
    hi: Decimal

    def __post_init__(self):
        if not self.lo.is_finite() or not self.hi.is_finite() or self.lo > self.hi:
            raise ValueError("invalid finite interval")

    @classmethod
    def point(cls, x: str | int | Decimal) -> "Interval":
        v = D(x)
        return cls(v, v)

    @classmethod
    def bounds(cls, lo: str, hi: str) -> "Interval":
        return cls(D(lo), D(hi))

    def add(self, other: "Interval") -> "Interval":
        return Interval(_op(self.lo, other.lo, lambda a,b:a+b, ROUND_FLOOR),
                        _op(self.hi, other.hi, lambda a,b:a+b, ROUND_CEILING))

    def neg(self) -> "Interval":
        return Interval(-self.hi, -self.lo)

    def sub(self, other: "Interval") -> "Interval":
        return self.add(other.neg())

    def mul(self, other: "Interval") -> "Interval":
        lows = [_op(a,b,lambda x,y:x*y,ROUND_FLOOR)
                for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        highs = [_op(a,b,lambda x,y:x*y,ROUND_CEILING)
                 for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return Interval(min(lows), max(highs))

    def div(self, other: "Interval") -> "Interval":
        if other.lo <= 0 <= other.hi:
            raise ValueError("interval division by a set containing zero")
        lows = [_op(a,b,lambda x,y:x/y,ROUND_FLOOR)
                for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        highs = [_op(a,b,lambda x,y:x/y,ROUND_CEILING)
                 for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return Interval(min(lows), max(highs))

    def exp(self) -> "Interval":
        # Decimal.exp is correctly rounded; widen one representable unit.
        with localcontext() as ctx:
            ctx.prec = PRECISION
            l = self.lo.exp()
            h = self.hi.exp()
            return Interval(l.next_minus(ctx), h.next_plus(ctx))

    def upper_float(self) -> float:
        return float(self.hi)


def _nonnegative(name: str, x: Interval) -> None:
    if x.lo < 0:
        raise ValueError(f"{name} interval must be nonnegative")


def _phi(omega: Interval, horizon: Decimal) -> tuple[Interval, Interval, Interval]:
    """Enclose exp(omega*T), phi1 and phi2 for omega <= 0.

    phi1=integral exp(omega*s) ds; phi2=integral s exp(omega*s) ds.
    Monotonicity in omega permits endpoint evaluation. The formulas use
    interval operations, including near zero (wide precision limits cancellation).
    """
    if omega.hi > 0 or horizon < 0:
        raise ValueError("require omega <= 0 and horizon >= 0")
    T = Interval.point(horizon)
    x = omega.mul(T)
    growth = x.exp()
    if horizon == 0:
        z = Interval.point(0)
        return growth, z, z
    if omega.lo == omega.hi == 0:
        return growth, T, T.mul(T).div(Interval.point(2))

    # Monotonicity: evaluate each scalar function at omega endpoints.
    def at(w: Decimal) -> tuple[Decimal, Decimal, Decimal]:
        xx = w * horizon
        with localcontext() as ctx:
            ctx.prec = PRECISION
            ex = xx.exp()
            # Exact zero is handled above. Directed widening below covers
            # Decimal's correctly-rounded exp and subsequent finite arithmetic.
            phi1 = (ex - 1) / w
            phi2 = (ex * (xx - 1) + 1) / (w * w)
            return ex, phi1, phi2

    vals_lo = at(omega.lo)
    vals_hi = at(omega.hi)
    with localcontext() as ctx:
        ctx.prec = PRECISION
        # Widen results by several ulps to cover rounded intermediate operations.
        def down(v):
            for _ in range(4): v = v.next_minus(ctx)
            return max(D(0), v)
        def up(v):
            for _ in range(4): v = v.next_plus(ctx)
            return v
        g = Interval(down(min(vals_lo[0], vals_hi[0])), up(max(vals_lo[0], vals_hi[0])))
        p1 = Interval(down(min(vals_lo[1], vals_hi[1])), up(max(vals_lo[1], vals_hi[1])))
        p2 = Interval(down(min(vals_lo[2], vals_hi[2])), up(max(vals_lo[2], vals_hi[2])))
    return g, p1, p2


def certify_fem_bounds(
    *, horizon: str,
    nu0: str,
    nu1: str,
    mu_min: str,
    mu_max: str,
    mu_ref: str,
    lambda_min: Interval,
    lambda_max: Interval,
    initial_mass_norm: Interval,
    state_tolerance: str,
    sensitivity_tolerance: str,
) -> dict[str, object]:
    """Return interval-enclosed state/sensitivity bounds and a safe verdict."""
    _nonnegative("lambda_min", lambda_min)
    _nonnegative("lambda_max", lambda_max)
    _nonnegative("initial_mass_norm", initial_mass_norm)
    T, n0, n1 = map(D, (horizon, nu0, nu1))
    m0, m1, mr = map(D, (mu_min, mu_max, mu_ref))
    st, dtol = D(state_tolerance), D(sensitivity_tolerance)
    if T < 0 or n0 <= 0 or n1 < 0 or m0 > m1 or not m0 <= mr <= m1:
        raise ValueError("invalid FEM parameter domain")
    if st < 0 or dtol < 0:
        raise ValueError("tolerances must be nonnegative")
    nu_min = n0 + n1*m0
    nu_ref = n0 + n1*mr
    delta = max(abs(m0-mr), abs(m1-mr))
    omega = lambda_min.mul(Interval.point(nu_min)).neg()
    omega_ref = lambda_min.mul(Interval.point(nu_ref)).neg()
    growth_ref = omega_ref.mul(Interval.point(T)).exp()
    v = initial_mass_norm.mul(growth_ref)
    c = lambda_max.mul(Interval.point(n1))
    residual = c.mul(Interval.point(delta)).mul(v)
    q = c.mul(v)
    growth, phi1, phi2 = _phi(omega, T)
    e0 = Interval.point(0)
    d0 = Interval.point(0)
    state = growth.mul(e0).add(residual.mul(phi1))
    sensitivity = (growth.mul(d0).add(q.mul(phi1))
                   .add(c.mul(residual.mul(phi2))))
    verdict = "PASS" if state.hi <= st and sensitivity.hi <= dtol else "ABSTAIN"
    return {
        "omega": omega, "growth_factor": growth, "phi1": phi1, "phi2": phi2,
        "initial_trajectory_bound": v, "residual_bound": residual,
        "differentiated_residual_bound": q, "coupling_bound": c,
        "state_upper_bound": state, "sensitivity_upper_bound": sensitivity,
        "verdict": verdict,
        "arithmetic": f"Decimal outward-rounded interval operations (precision={PRECISION})",
    }
