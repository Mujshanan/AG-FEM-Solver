import Mathlib

open MeasureTheory intervalIntegral

/-!
# SP-10-BM13: abstract coupled state/sensitivity bound

This module proves the continuous-time integral comparison for a continuous
state-error envelope, then propagates that enclosure into the sensitivity
bound. The finite-dimensional dissipative evolution estimate and the FEM
operator-derivative estimates remain separate obligations.
-/

namespace AGFEMSolver.BM13


/-- Pointwise energy-rate estimate from a dissipative linear term and
    a bounded forcing term. The forcing estimate is stated in dual-pairing
    form; the norm-based Cauchy-Schwarz estimate can be supplied separately. -/
theorem dissipative_energy_rate
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {x a r v : H} {R : ℝ}
    (hvelocity : v = a + r)
    (hdissipative : inner ℝ x a ≤ 0)
    (hforcing : inner ℝ x r ≤ R * ‖x‖) :
    inner ℝ x v ≤ R * ‖x‖ := by
  calc
    inner ℝ x v = inner ℝ x (a + r) := by rw [hvelocity]
    _ = inner ℝ x a + inner ℝ x r := by rw [inner_add_right]
    _ ≤ 0 + R * ‖x‖ := add_le_add hdissipative hforcing
    _ = R * ‖x‖ := by ring

/-- Squared-energy derivative bound for a dissipative evolution.
    The hypotheses identify the velocity with A*x+r, require the
    dissipative pairing to be nonpositive, and bound the forcing pairing. -/
theorem dissipative_energy_sq_rate
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {e : ℝ → H} {v a r : H} {R t : ℝ}
    (he : HasDerivAt e v t)
    (hvelocity : v = a + r)
    (hdissipative : inner ℝ (e t) a ≤ 0)
    (hforcing : inner ℝ (e t) r ≤ R * ‖e t‖) :
    deriv (fun s => ‖e s‖ ^ 2) t ≤ 2 * R * ‖e t‖ := by
  rw [energy_sq_derivative he]
  have hpair := dissipative_energy_rate hvelocity hdissipative hforcing
  nlinarith


/-- Energy identity for a differentiable Hilbert-space trajectory:
    the derivative of the squared norm is twice the inner product
    of the state with its velocity. This is the analytic starting
    point for the dissipative state estimate. -/
theorem energy_sq_hasDerivAt
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {e : ℝ → H} {v : H} {t : ℝ}
    (he : HasDerivAt e v t) :
    HasDerivAt (fun s => ‖e s‖ ^ 2) (2 * inner ℝ (e t) v) t := by
  simpa using he.norm_sq

/-- Derivative form of the Hilbert-space energy identity. -/
theorem energy_sq_derivative
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {e : ℝ → H} {v : H} {t : ℝ}
    (he : HasDerivAt e v t) :
    deriv (fun s => ‖e s‖ ^ 2) t = 2 * inner ℝ (e t) v :=
  (energy_sq_hasDerivAt he).deriv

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

/-- Integrating a continuous scalar production rate bounded above by R
    gives an endpoint error bounded above by R*T. -/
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

/-- Scalar differential comparison: if a differentiable scalar error
    magnitude starts at zero and its derivative is bounded above by R,
    then its value at T is at most R*T.

    This is the scalar comparison lemma needed after proving the norm-rate
    inequality from a dissipative vector evolution. It does not itself
    establish that vector-to-scalar step. -/
theorem scalar_rate_comparison
    {m : ℝ → ℝ} {R T : ℝ}
    (hT : 0 ≤ T)
    (hm_cont : ContinuousOn m (Set.Icc 0 T))
    (hm_diff : DifferentiableOn ℝ m (Set.Ioo (0 : ℝ) T))
    (hm_rate : ∀ t ∈ Set.Ioo (0 : ℝ) T, deriv m t ≤ R)
    (hm_zero : m 0 = 0) :
    m T ≤ R * T := by
  by_cases hTzero : T = 0
  · subst T
    simpa [hm_zero]
  · have hTpos : 0 < T := lt_of_le_of_ne hT (Ne.symm hTzero)
    obtain ⟨c, hc, hderiv⟩ :=
      exists_deriv_eq_slope m hTpos hm_cont hm_diff
    have hrate := hm_rate c hc
    rw [hderiv] at hrate
    rw [hm_zero] at hrate
    have hdenom : 0 < T - 0 := by linarith
    have hmul := (div_le_iff₀ hdenom).mp hrate
    nlinarith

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
    The pointwise state envelope and the sensitivity integral inequality
    remain hypotheses supplied by the evolution analysis. -/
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
