import Mathlib.GompertzConservativeWindow
import Mathlib.GompertzSurvivalFloor

/-!
# Exact rational certificates for the report's synthetic example

All exponential bounds use proved Taylor bounds; no floating-point evaluation
or native decision procedure is used in the proof terms.
-/

noncomputable section

namespace GompertzNumericalCertificate

/-- Positive Taylor terms give a rational lower bound at the window's early endpoint. -/
theorem exp_early_lower : (1215104 / 10000 : ℝ) ≤ Real.exp (24 / 5) := by
  have hh := Real.sum_le_exp_of_nonneg (by norm_num : (0 : ℝ) ≤ 24 / 5) 24
  have hsum : (1215104 / 10000 : ℝ) ≤
      ∑ j ∈ Finset.range 24, (24 / 5 : ℝ) ^ j / (j.factorial : ℝ) := by
    norm_num [Finset.sum_range_succ]
  exact hsum.trans hh

/-- A small-argument Taylor bound, raised to an integer power, controls the late endpoint. -/
theorem exp_late_upper : Real.exp (48 / 5) ≤ (14764782 / 1000 : ℝ) := by
  have hh := Real.exp_bound' (x := (3 / 5 : ℝ)) (by norm_num) (by norm_num)
    (n := 12) (by decide)
  have hr : Real.exp (3 / 5 : ℝ) ≤ 1822118801 / 1000000000 := by
    apply hh.trans
    norm_num [Finset.sum_range_succ]
  have hp := pow_le_pow_left₀ (Real.exp_pos _).le hr 16
  rw [← Real.exp_nat_mul] at hp
  norm_num at hp
  exact hp.trans (by norm_num)

/-- Exact upper exponential bound for the finite-channel local clock. -/
theorem exp_clock_upper : Real.exp (21179 / 1000000) ≤ (510703 / 500000 : ℝ) := by
  have hh := Real.exp_bound' (x := (21179 / 1000000 : ℝ)) (by norm_num) (by norm_num)
    (n := 8) (by decide)
  apply hh.trans
  norm_num [Finset.sum_range_succ]

/-- Exact bound for the reciprocal survival exponent in the example. -/
theorem exp_survival_upper : Real.exp ((21179 / 10000 : ℝ) ^ 2 / 2) ≤ 377 / 40 := by
  let v : ℝ := ((21179 / 10000 : ℝ) ^ 2 / 2) / 4
  have hh := Real.exp_bound' (x := v) (by norm_num [v]) (by norm_num [v])
    (n := 12) (by decide)
  have hr : Real.exp v ≤ (219 / 125 : ℝ) := by
    apply hh.trans
    norm_num [v, Finset.sum_range_succ]
  have hp := pow_le_pow_left₀ (Real.exp_pos _).le hr 4
  rw [← Real.exp_nat_mul] at hp
  norm_num [v] at hp ⊢
  exact hp.trans (by norm_num)

/-- The parameter-only endpoint bounds are certified using exact rational arithmetic. -/
theorem endpoint_certificate :
    (1 + (4 / 5 : ℝ) * (71 / 40) * 6 / (333 / 40)) / Real.exp (24 / 5) ≤
        16653 / 1000000 ∧
    ((71 / 40 : ℝ) / (333 / 40)) / Real.exp (24 / 5) ≤ 1755 / 1000000 ∧
    (1 / 100000 : ℝ) * ((459 / 40) / (4 / 5) * (Real.exp (48 / 5) - 1) +
      (71 / 40) * 12) ≤ 21179 / 10000 := by
  have he := exp_early_lower
  have hl := exp_late_upper
  refine ⟨?_, ?_, ?_⟩
  · apply (div_le_iff₀ (Real.exp_pos _)).2
    norm_num at *
    linarith
  · apply (div_le_iff₀ (Real.exp_pos _)).2
    norm_num at *
    linarith
  · norm_num at *
    linarith

/-- The outward-rounded bounds stated in the report follow from the rational certificates. -/
theorem rounded_mortality_certificate :
    (9610 / 10000 : ℝ) < (1 - 16653 / 1000000) * (1 - 1755 / 1000000) *
        Real.exp (-(21179 / 1000000)) ∧
    (1 + 16653 / 1000000 : ℝ) * (1 + 1755 / 1000000) < 10185 / 10000 ∧
    (1061 / 10000 : ℝ) < Real.exp (-((21179 / 10000 : ℝ) ^ 2 / 2)) := by
  have hc := one_div_le_one_div_of_le (Real.exp_pos _) exp_clock_upper
  have hs := one_div_le_one_div_of_le (Real.exp_pos _) exp_survival_upper
  simp only [one_div, ← Real.exp_neg] at hc hs
  refine ⟨?_, by norm_num, ?_⟩
  · norm_num at hc ⊢
    linarith
  · norm_num at hs ⊢
    linarith

end GompertzNumericalCertificate
