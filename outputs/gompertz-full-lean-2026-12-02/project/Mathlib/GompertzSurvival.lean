import Mathlib.GompertzPoissonLimit
import Mathlib.GompertzODE

/-!
# Exact Poisson survival: rare-channel limit and a finite-system survival floor
-/

noncomputable section

open Filter Set
open scoped Topology
open GompertzQuantitative

namespace GompertzSurvival

/-- A nonnegative-clock Poisson threshold survival is at most one. -/
theorem thresholdSurvival_le_one (r : ℕ) (u : ℝ) (hu : 0 ≤ u) :
    thresholdSurvival r u ≤ 1 := by
  calc
    _ ≤ Real.exp (-u) * Real.exp u :=
      mul_le_mul_of_nonneg_left (partialExp_le_exp r u hu) (Real.exp_pos _).le
    _ = 1 := by rw [← Real.exp_add, neg_add_cancel, Real.exp_zero]

/-- The Poisson survival converges to Weibull survival in exposure under rare-channel scaling.
The small-clock expansion is derived, not assumed in this statement. -/
theorem rare_poisson_survival (a : ℕ → ℝ) (r : ℕ) (U : ℝ)
    (hU : 0 ≤ U) (ha : ∀ n, 0 < a n) (ha0 : Tendsto a atTop (𝓝 0))
    (hscale : Tendsto (fun n : ℕ ↦ (n : ℝ) * (a n) ^ (r + 1)) atTop (𝓝 1)) :
    Tendsto (fun n ↦ thresholdSurvival r (a n * U) ^ n) atTop
      (𝓝 (Real.exp (-(U ^ (r + 1) / ((r + 1).factorial : ℝ))))) := by
  by_cases hUz : U = 0
  · simp only [hUz, mul_zero, GompertzPoissonLimit.thresholdSurvival_zero, one_pow,
      zero_pow (Nat.succ_ne_zero r), zero_div, neg_zero, Real.exp_zero]
    exact tendsto_const_nhds
  have hUp : 0 < U := lt_of_le_of_ne hU (Ne.symm hUz)
  have hclock : Tendsto (fun n ↦ a n * U) atTop (𝓝[>] (0 : ℝ)) := by
    apply tendsto_nhdsWithin_iff.2
    exact ⟨by simpa using ha0.mul_const U,
      Eventually.of_forall (fun n ↦ mul_pos (ha n) hUp)⟩
  have hlocal := (GompertzPoissonLimit.poisson_failure_small_clock r).comp hclock
  have hh := GompertzAudit.rare_clock_fpt_survival a
    (fun n ↦ 1 - thresholdSurvival r (a n * U)) U
    (1 / ((r + 1).factorial : ℝ)) (r + 1) (by omega) hUp ha
    (fun n ↦ sub_nonneg.mpr (thresholdSurvival_le_one r _ (mul_pos (ha n) hUp).le))
    ha0 hscale hlocal
  simpa only [sub_sub_cancel, one_div_mul_eq_div] using hh

/-- The finite-system cumulative hazard never exceeds the Weibull exposure exponent. -/
theorem threshold_survival_floor (r : ℕ) (u : ℝ) (hu : 0 ≤ u) :
    Real.exp (-(u ^ (r + 1) / ((r + 1).factorial : ℝ))) ≤ thresholdSurvival r u := by
  let F : ℝ → ℝ := fun v ↦ Real.log (thresholdSurvival r v) +
    v ^ (r + 1) / ((r + 1).factorial : ℝ)
  let d : ℝ → ℝ := fun v ↦ v ^ r / (r.factorial : ℝ) * (1 - 1 / partialExp r v)
  have hF : ∀ v, 0 ≤ v → HasDerivWithinAt F (d v) (Ici 0) v := by
    intro v hv
    have hQ := (thresholdSurvival_pos r v hv).ne'
    have hP := (lt_of_lt_of_le zero_lt_one (partialExp_ge_one r v hv)).ne'
    have hh := ((thresholdSurvival_hasDerivAt r v).log hQ).add
      (((hasDerivAt_id v).pow (r + 1)).div_const ((r + 1).factorial : ℝ))
    convert hh.hasDerivWithinAt using 1
    dsimp [d]
    simp only [Nat.add_sub_cancel, thresholdSurvival, Nat.factorial_succ,
      Nat.cast_mul, Nat.cast_add, Nat.cast_one]
    field_simp [hP, Real.exp_ne_zero]
    ring
  have hd : ∀ v, 0 ≤ v → 0 ≤ d v := by
    intro v hv
    have hP := partialExp_ge_one r v hv
    have hPinv : 1 / partialExp r v ≤ 1 :=
      (div_le_iff₀ (lt_of_lt_of_le zero_lt_one hP)).2 (by simpa using hP)
    dsimp [d]
    exact mul_nonneg (div_nonneg (pow_nonneg hv _) (by positivity)) (by linarith)
  have hm := GompertzUniversality.monotoneOn_of_nonnegative_derivative F d hF hd
  have h0 : F 0 = 0 := by simp [F, GompertzPoissonLimit.thresholdSurvival_zero]
  have hh : F 0 ≤ F u := hm (by simp) hu hu
  rw [h0] at hh
  have hl : -(u ^ (r + 1) / ((r + 1).factorial : ℝ)) ≤
      Real.log (thresholdSurvival r u) := by dsimp [F] at hh; linarith
  have he := Real.exp_le_exp.mpr hl
  simpa only [Real.exp_log (thresholdSurvival_pos r u hu)] using he

/-- The hazard limit is proved separately from survival convergence. -/
theorem normalized_hazard_limit (a : ℕ → ℝ) (r : ℕ) (U d : ℝ)
    (ha0 : Tendsto a atTop (𝓝 0)) :
    Tendsto (fun n ↦ U ^ r * d / ((r.factorial : ℝ) * partialExp r (a n * U)))
      atTop (𝓝 (U ^ r * d / (r.factorial : ℝ))) := by
  have hP0 : partialExp r 0 = 1 := by
    simpa only [thresholdSurvival, neg_zero, Real.exp_zero, one_mul] using
      GompertzPoissonLimit.thresholdSurvival_zero r
  have hh := (partialExp_hasDerivAt r 0).continuousAt.tendsto.comp
    (by simpa using ha0.mul_const U : Tendsto (fun n ↦ a n * U) atTop (𝓝 0))
  rw [hP0] at hh
  simpa using (tendsto_const_nhds (x := U ^ r * d)).div
    (hh.const_mul (r.factorial : ℝ)) (by positivity)

end GompertzSurvival
