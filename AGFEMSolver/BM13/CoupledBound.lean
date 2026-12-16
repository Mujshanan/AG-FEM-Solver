import Mathlib

/-!
# SP-10-BM13: abstract coupled state/sensitivity bound

This module proves the algebraic propagation step once the integral envelope
has been established. It does not yet prove the integral comparison itself,
nor does it connect BM12's Python output to these hypotheses.
-/

namespace AGFEMSolver.BM13

/-- The sensitivity estimate follows from an upper bound on the integral
    of the state-error envelope. I represents that interval integral. -/
theorem coupled_bound_from_integral_enclosure
    {E D R Q C T I : ℝ}
    (hT : 0 ≤ T)
    (hR : 0 ≤ R)
    (hQ : 0 ≤ Q)
    (hC : 0 ≤ C)
    (hState : E ≤ R * T)
    (hIntegral : I ≤ R * T ^ 2 / 2)
    (hSensitivity : D ≤ Q * T + C * I) :
    E ≤ R * T ∧ D ≤ Q * T + C * R * T ^ 2 / 2 := by
  constructor
  · exact hState
  · have hmul : 0 ≤ C * (R * T ^ 2 / 2 - I) :=
      mul_nonneg hC (sub_nonneg.mpr hIntegral)
    constructor
    · exact hState
    · nlinarith

end AGFEMSolver.BM13
