import Mathlib.GompertzGrowth

/-!
# Exposure exists for every continuous forward damage trajectory
-/

noncomputable section

open Set MeasureTheory
open scoped Topology

namespace GompertzExposure

/-- Constructing the clock by a continuous extension and the fundamental theorem of calculus. -/
theorem exists_exposure (x : ℝ → ℝ) (κ : ℝ) (hx : ContinuousOn x (Ici 0)) :
    ∃ U : ℝ → ℝ, U 0 = 0 ∧
      ∀ t, 0 ≤ t → HasDerivWithinAt U (κ * x t) (Ici 0) t := by
  let f : ℝ → ℝ := fun t ↦ κ * x (max 0 t)
  have hxc : Continuous (fun t : ℝ ↦ x (max 0 t)) :=
    hx.comp_continuous (continuous_const.max continuous_id)
      (fun t ↦ show (0 : ℝ) ≤ max 0 t from le_max_left 0 t)
  have hfc : Continuous f := continuous_const.mul hxc
  let U : ℝ → ℝ := fun t ↦ ∫ v in (0 : ℝ)..t, f v
  refine ⟨U, by simp [U], ?_⟩
  intro t ht
  have hd := intervalIntegral.integral_hasDerivAt_right (hfc.intervalIntegrable 0 t)
    (hfc.stronglyMeasurableAtFilter volume (𝓝 t)) hfc.continuousAt
  simpa only [f, max_eq_right ht] using hd.hasDerivWithinAt

end GompertzExposure
