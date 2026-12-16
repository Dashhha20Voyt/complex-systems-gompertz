import Mathlib.GompertzWeibull
import Mathlib.GompertzFiniteTail
import Mathlib.GompertzWindow

/-!
# Hazard asymptotics are proved independently of survival limits
-/

noncomputable section

open Filter Set
open scoped Topology

namespace GompertzPowerHazard

/-- Power-law damage yields the limiting FPT hazard exponent and coefficient. -/
theorem limiting_hazard_power (x U : ℝ → ℝ) (κ A p : ℝ) (r : ℕ) (hp : 0 ≤ p)
    (hx : Tendsto (fun t ↦ x t / t ^ p) atTop (𝓝 A))
    (hU : ∀ t, 0 < t → HasDerivAt U (κ * x t) t) :
    Tendsto (fun t ↦ (U t ^ r * (κ * x t) / (r.factorial : ℝ)) /
      t ^ ((r + 1 : ℝ) * (p + 1) - 1)) atTop
      (𝓝 ((κ * A / (p + 1)) ^ r * (κ * A) / (r.factorial : ℝ))) := by
  have hclock := GompertzPowerExposure.exposure_power_law x U κ A p hp hx hU
  have hh := ((hclock.pow r).mul (hx.const_mul κ)).div_const (r.factorial : ℝ)
  apply hh.congr'
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
  have hden : t ^ ((r + 1 : ℝ) * (p + 1) - 1) = (t ^ (p + 1)) ^ r * t ^ p := by
    rw [show (r + 1 : ℝ) * (p + 1) - 1 = (p + 1) * (r : ℝ) + p by ring,
      Real.rpow_add ht, Real.rpow_mul ht.le, Real.rpow_natCast]
  rw [hden, div_pow]
  ring

/-- For a fixed finite population the late hazard has the damage exponent `p`.
It therefore differs from the rare-channel limiting exponent when the threshold exceeds one. -/
theorem finite_hazard_power (x U : ℝ → ℝ) (κ A p a : ℝ) (r : ℕ)
    (ha : 0 < a) (hUi : Tendsto U atTop atTop)
    (hx : Tendsto (fun t ↦ x t / t ^ p) atTop (𝓝 A)) :
    Tendsto (fun t ↦ GompertzWindow.finiteHazard r a κ x U t / t ^ p) atTop
      (𝓝 (κ * A / a ^ r)) := by
  have hc := (GompertzFiniteTail.threshold_clock_hazard_limit r).comp
    (hUi.const_mul_atTop ha)
  have hh := ((hc.mul hx).const_mul (κ / a ^ r))
  have hh' : Tendsto (fun t ↦ (κ / a ^ r) *
      (((a * U t) ^ r / ((r.factorial : ℝ) * GompertzQuantitative.partialExp r (a * U t))) *
        (x t / t ^ p))) atTop (𝓝 (κ * A / a ^ r)) := by
    convert hh using 1 <;> ring
  apply hh'.congr'
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
  dsimp [GompertzWindow.finiteHazard]
  rw [mul_pow]
  field_simp [ha.ne']

end GompertzPowerHazard
