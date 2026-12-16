import Mathlib.GompertzSurvival
import Mathlib.GompertzLimits
import Mathlib.GompertzPowerExposure

/-!
# Fixed finite-channel mortality tails differ from the rare-channel limit
-/

noncomputable section

open Filter Set
open scoped Topology BigOperators
open GompertzQuantitative

namespace GompertzFiniteTail

/-- The leading term of the finite exponential polynomial dominates at infinity. -/
theorem partialExp_leading (r : ℕ) :
    Tendsto (fun u ↦ partialExp r u / u ^ r) atTop (𝓝 (1 / (r.factorial : ℝ))) := by
  let P : ℝ → ℝ := fun v ↦ ∑ j ∈ Finset.range (r + 1), v ^ (r - j) / (j.factorial : ℝ)
  have hP : Continuous P := by dsimp [P]; fun_prop
  have hP0 : P 0 = 1 / (r.factorial : ℝ) := by
    dsimp [P]
    rw [Finset.sum_eq_single r]
    · simp
    · intro j hj hjr
      have hjlt := Finset.mem_range.mp hj
      have hne : r - j ≠ 0 := by omega
      simp [zero_pow hne]
    · intro hn
      exact (hn (by simp)).elim
  have hh := hP.continuousAt.tendsto.comp
    (tendsto_inv_atTop_zero : Tendsto (fun u : ℝ ↦ u⁻¹) atTop (𝓝 0))
  rw [hP0] at hh
  apply hh.congr'
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with u hu
  dsimp [P, partialExp]
  rw [Finset.sum_div]
  apply Finset.sum_congr rfl
  intro j hj
  have hjle : j ≤ r := by have hh := Finset.mem_range.mp hj; omega
  have hp : u ^ j * u ^ (r - j) = u ^ r := by
    rw [← pow_add, Nat.add_sub_of_le hjle]
  rw [inv_pow]
  field_simp [hu.ne']
  nlinarith [hp]

/-- The clock hazard of a fixed threshold tends to one at large clock time. -/
theorem threshold_clock_hazard_limit (r : ℕ) :
    Tendsto (fun u ↦ u ^ r / ((r.factorial : ℝ) * partialExp r u)) atTop (𝓝 1) := by
  have hlim := (tendsto_const_nhds (x := (1 : ℝ))).div
    ((partialExp_leading r).const_mul (r.factorial : ℝ)) (by positivity)
  have hfact : (r.factorial : ℝ) ≠ 0 := by positivity
  have hlim' : Tendsto (fun u ↦ 1 / ((r.factorial : ℝ) * (partialExp r u / u ^ r)))
      atTop (𝓝 1) := by
    convert hlim using 1
    simp [hfact]
  apply hlim'.congr'
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with u hu
  field_simp

/-- The logarithmic survival of one fixed threshold is asymptotic to minus clock time. -/
theorem threshold_log_tail (r : ℕ) :
    Tendsto (fun u ↦ -Real.log (thresholdSurvival r u) / u) atTop (𝓝 1) := by
  have hd : ∀ u, 0 < u → HasDerivAt (fun v ↦ Real.log (thresholdSurvival r v))
      (-(u ^ r / ((r.factorial : ℝ) * partialExp r u))) u := by
    intro u hu
    have hQ := (thresholdSurvival_pos r u hu.le).ne'
    have hP := (lt_of_lt_of_le zero_lt_one (partialExp_ge_one r u hu.le)).ne'
    convert (thresholdSurvival_hasDerivAt r u).log hQ using 1
    dsimp [thresholdSurvival]
    field_simp [hP, Real.exp_ne_zero]
  have hl := GompertzLimits.derivative_cesaro
    (fun u ↦ Real.log (thresholdSurvival r u))
    (fun u ↦ -(u ^ r / ((r.factorial : ℝ) * partialExp r u))) (-1) hd
    ((threshold_clock_hazard_limit r).neg)
  simpa only [neg_neg, neg_div] using hl.neg

/-- For a fixed number of channels the cumulative mortality has the exposure exponent `q`.
In contrast the rare-channel limit has exponent `m*q`. -/
theorem finite_cumulative_power (U : ℝ → ℝ) (D q a : ℝ) (n r : ℕ)
    (ha : 0 < a) (hUi : Tendsto U atTop atTop)
    (hU : Tendsto (fun t ↦ U t / t ^ q) atTop (𝓝 D)) :
    Tendsto (fun t ↦ -Real.log (thresholdSurvival r (a * U t) ^ n) / t ^ q) atTop
      (𝓝 ((n : ℝ) * a * D)) := by
  have hclock := hUi.const_mul_atTop ha
  have hlog := (threshold_log_tail r).comp hclock
  have hh := ((hlog.mul hU).const_mul ((n : ℝ) * a))
  have hh' : Tendsto (fun t ↦ ((n : ℝ) * a) *
      ((-Real.log (thresholdSurvival r (a * U t)) / (a * U t)) * (U t / t ^ q)))
      atTop (𝓝 ((n : ℝ) * a * D)) := by simpa using hh
  apply hh'.congr'
  filter_upwards [hUi.eventually_gt_atTop 0, eventually_gt_atTop (0 : ℝ)] with t hUt ht
  rw [Real.log_pow]
  field_simp [ha.ne', hUt.ne', (Real.rpow_pos_of_pos ht q).ne']

end GompertzFiniteTail
