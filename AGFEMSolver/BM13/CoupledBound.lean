import Mathlib

open MeasureTheory intervalIntegral

/-!
# SP-10-BM13: abstract coupled state/sensitivity bound

This module proves the continuous-time integral comparison for a continuous
state-error envelope, then propagates that enclosure into the sensitivity
bound. The FEM-specific logarithmic-norm and operator-derivative estimates,
and the BM12 Python-to-Lean data bridge, remain separate obligations.
-/

namespace AGFEMSolver.BM13

/-- Integrating the pointwise envelope e(s) ≤ R*s on [0,T] gives
    the triangular-area bound R*T^2/2. -/
theorem integral_state_envelope_bound
    {e : ℝ → ℝ} {R T : ℝ}
    (hT : 0 ≤ T)
    (he_cont : Continuous e)
    (he_upper : ∀ s ∈ Set.Icc (0 : ℝ) T, e s ≤ R * s) :
    (∫ s in (0 : ℝ)..T, e s) ≤ R * T ^ 2 / 2 := by
  have he_int : IntervalIntegrable e volume 0 T :=
    he_cont.intervalIntegrable 0 T
  have hlinear_cont : Continuous (fun s : ℝ => R * s) :=
    continuous_const.mul continuous_id
  have hlinear_int : IntervalIntegrable (fun s : ℝ => R * s) volume 0 T :=
    hlinear_cont.intervalIntegrable 0 T
  have hmono :
      (∫ s in (0 : ℝ)..T, e s) ≤
        ∫ s in (0 : ℝ)..T, R * s :=
    intervalIntegral.integral_mono_on hT he_int hlinear_int he_upper
  have hlinear_eval :
      (∫ s in (0 : ℝ)..T, R * s) = R * T ^ 2 / 2 := by
    rw [intervalIntegral.integral_const_mul, integral_id]
    ring
  exact le_trans hmono (le_of_eq hlinear_eval)

/-- A state-error envelope represented as the time integral of a
    continuous error-production rate bounded above by R is itself bounded
    by R*T. -/
theorem state_envelope_from_rate_bound
    {g : ℝ → ℝ} {stateError R T : ℝ}
    (hT : 0 ≤ T)
    (hg_cont : Continuous g)
    (hg_upper : ∀ s ∈ Set.Icc (0 : ℝ) T, g s ≤ R)
    (hRepresentation : stateError = (∫ s in (0 : ℝ)..T, g s)) :
    stateError ≤ R * T := by
  rw [hRepresentation]
  have hg_int : IntervalIntegrable g volume 0 T :=
    hg_cont.intervalIntegrable 0 T
  have hconst_cont : Continuous (fun _ : ℝ => R) := continuous_const
  have hconst_int : IntervalIntegrable (fun _ : ℝ => R) volume 0 T :=
    hconst_cont.intervalIntegrable 0 T
  have hmono :
      (∫ s in (0 : ℝ)..T, g s) ≤
        ∫ s in (0 : ℝ)..T, (fun _ : ℝ => R) s :=
    intervalIntegral.integral_mono_on hT hg_int hconst_int hg_upper
  have hconst_eval :
      (∫ s in (0 : ℝ)..T, (fun _ : ℝ => R) s) = R * T := by
    calc
      (∫ s in (0 : ℝ)..T, (fun _ : ℝ => R) s) = T * R := by simp
      _ = R * T := by ring
  exact le_trans hmono (le_of_eq hconst_eval)

/-- Algebraic propagation from an already established integral enclosure. -/
theorem coupled_bound_from_integral_enclosure
    {E D R Q C T I : ℝ}
    (_hT : 0 ≤ T)
    (_hR : 0 ≤ R)
    (_hQ : 0 ≤ Q)
    (hC : 0 ≤ C)
    (hState : E ≤ R * T)
    (hIntegral : I ≤ R * T ^ 2 / 2)
    (hSensitivity : D ≤ Q * T + C * I) :
    E ≤ R * T ∧ D ≤ Q * T + C * R * T ^ 2 / 2 := by
  refine ⟨hState, ?_⟩
  have hmul : 0 ≤ C * (R * T ^ 2 / 2 - I) :=
    mul_nonneg hC (sub_nonneg.mpr hIntegral)
  nlinarith

/-- Coupled estimate when the state error is supplied as an accumulated
    production rate, rather than as a pre-proved endpoint bound. -/
theorem coupled_bound_from_rate
    {stateError D R Q C T : ℝ} {g e : ℝ → ℝ}
    (hT : 0 ≤ T)
    (hR : 0 ≤ R)
    (hQ : 0 ≤ Q)
    (hC : 0 ≤ C)
    (hg_cont : Continuous g)
    (hg_upper : ∀ s ∈ Set.Icc (0 : ℝ) T, g s ≤ R)
    (hStateRepresentation :
      stateError = (∫ s in (0 : ℝ)..T, g s))
    (he_cont : Continuous e)
    (he_upper : ∀ s ∈ Set.Icc (0 : ℝ) T, e s ≤ R * s)
    (hSensitivity :
      D ≤ Q * T + C * (∫ s in (0 : ℝ)..T, e s)) :
    stateError ≤ R * T ∧
      D ≤ Q * T + C * R * T ^ 2 / 2 := by
  have hState := state_envelope_from_rate_bound
    hT hg_cont hg_upper hStateRepresentation
  have hIntegral := integral_state_envelope_bound hT he_cont he_upper
  exact coupled_bound_from_integral_enclosure
    hT hR hQ hC hState hIntegral hSensitivity

/-- Coupled state/sensitivity estimate under the stated envelope hypotheses.
    The pointwise state envelope and the sensitivity integral inequality are
    assumptions supplied by the evolution analysis; their PDE/FEM derivation
    is not proved in this module. -/
theorem coupled_bound
    {stateError D R Q C T : ℝ} {e : ℝ → ℝ}
    (hT : 0 ≤ T)
    (hR : 0 ≤ R)
    (hQ : 0 ≤ Q)
    (hC : 0 ≤ C)
    (hState : stateError ≤ R * T)
    (he_cont : Continuous e)
    (he_upper : ∀ s ∈ Set.Icc (0 : ℝ) T, e s ≤ R * s)
    (hSensitivity :
      D ≤ Q * T + C * (∫ s in (0 : ℝ)..T, e s)) :
    stateError ≤ R * T ∧ D ≤ Q * T + C * R * T ^ 2 / 2 := by
  have hIntegral := integral_state_envelope_bound hT he_cont he_upper
  exact coupled_bound_from_integral_enclosure
    hT hR hQ hC hState hIntegral hSensitivity

end AGFEMSolver.BM13
