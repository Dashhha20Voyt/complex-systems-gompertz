import Mathlib.GompertzPowerExposure

/-!
# Power-law damage and the limiting FPT cumulative mortality exponent
-/

noncomputable section

open Filter Set
open scoped Topology

namespace GompertzWeibull

/-- Limiting multihit FPT survival as a function of exposure. -/
def survival (m : ℕ) (U : ℝ → ℝ) (t : ℝ) : ℝ :=
  Real.exp (-(U t ^ m / (m.factorial : ℝ)))

/-- A power-law exposure gives the Weibull-type exponent of cumulative mortality. -/
theorem cumulative_power (U : ℝ → ℝ) (D q : ℝ) (m : ℕ)
    (hU : Tendsto (fun t ↦ U t / t ^ q) atTop (𝓝 D)) :
    Tendsto (fun t ↦ -Real.log (survival m U t) / t ^ ((m : ℝ) * q)) atTop
      (𝓝 (D ^ m / (m.factorial : ℝ))) := by
  have hh := (hU.pow m).div_const (m.factorial : ℝ)
  apply hh.congr'
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
  dsimp [survival]
  rw [Real.log_exp, neg_neg, div_pow,
    show (m : ℝ) * q = q * (m : ℝ) by ring,
    Real.rpow_mul ht.le, Real.rpow_natCast]
  ring

/-- Full transfer from damage asymptotics and the exposure ODE to the FPT exponent.
For `p = 0, 1/2, 1` this yields `m, 3m/2, 2m`, respectively. -/
theorem damage_to_weibull (x U : ℝ → ℝ) (κ A p : ℝ) (m : ℕ) (hp : 0 ≤ p)
    (hx : Tendsto (fun t ↦ x t / t ^ p) atTop (𝓝 A))
    (hU : ∀ t, 0 < t → HasDerivAt U (κ * x t) t) :
    Tendsto (fun t ↦ -Real.log (survival m U t) / t ^ ((m : ℝ) * (p + 1))) atTop
      (𝓝 ((κ * A / (p + 1)) ^ m / (m.factorial : ℝ))) :=
  cumulative_power U (κ * A / (p + 1)) (p + 1) m
    (GompertzPowerExposure.exposure_power_law x U κ A p hp hx hU)

end GompertzWeibull
