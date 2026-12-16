import Mathlib.GompertzSurvival

/-!
# Finite-channel survival floors and the observability certificate
-/

noncomputable section

namespace GompertzSurvivalFloor

/-- Normalization converts the one-channel bound into the finite-system survival floor. -/
theorem finite_survival_floor (n r : ℕ) (a U : ℝ) (ha : 0 ≤ a) (hU : 0 ≤ U)
    (hscale : (n : ℝ) * a ^ (r + 1) = 1) :
    Real.exp (-(U ^ (r + 1) / ((r + 1).factorial : ℝ))) ≤
      GompertzQuantitative.thresholdSurvival r (a * U) ^ n := by
  have hh := pow_le_pow_left₀ (Real.exp_pos _).le
    (GompertzSurvival.threshold_survival_floor r (a * U) (mul_nonneg ha hU)) n
  rw [← Real.exp_nat_mul] at hh
  have heq : (n : ℝ) * (-((a * U) ^ (r + 1) / ((r + 1).factorial : ℝ))) =
      -(U ^ (r + 1) / ((r + 1).factorial : ℝ)) := by
    calc
      _ = -(((n : ℝ) * a ^ (r + 1)) * U ^ (r + 1) / ((r + 1).factorial : ℝ)) := by
        rw [mul_pow]
        ring
      _ = _ := by rw [hscale, one_mul]
  rw [heq] at hh
  exact hh

/-- The report's computable cumulative-hazard certificate ensures a survival floor. -/
theorem observable_survival (n r : ℕ) (a U Ubar s₀ : ℝ)
    (ha : 0 ≤ a) (hU : 0 ≤ U) (hUbar : U ≤ Ubar) (hs : 0 < s₀)
    (hscale : (n : ℝ) * a ^ (r + 1) = 1)
    (hcert : Ubar ^ (r + 1) / ((r + 1).factorial : ℝ) ≤ -Real.log s₀) :
    s₀ ≤ GompertzQuantitative.thresholdSurvival r (a * U) ^ n := by
  have hp := div_le_div_of_nonneg_right (pow_le_pow_left₀ hU hUbar (r + 1))
    (show (0 : ℝ) ≤ ((r + 1).factorial : ℝ) by positivity)
  have he : s₀ ≤ Real.exp (-(U ^ (r + 1) / ((r + 1).factorial : ℝ))) := by
    rw [← Real.exp_log hs]
    apply Real.exp_le_exp.mpr
    linarith
  exact he.trans (finite_survival_floor n r a U ha hU hscale)

end GompertzSurvivalFloor
