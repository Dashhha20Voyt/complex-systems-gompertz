import Mathlib.GompertzWindow

/-!
# The hazard used in the window theorem is the derivative of actual finite survival
-/

noncomputable section

namespace GompertzFiniteHazard

/-- Differentiating the exact finite survival yields the normalized hazard in the main theorem. -/
theorem finite_hazard_from_survival (r N : ℕ) (a κ t : ℝ) (x U : ℝ → ℝ)
    (hu : 0 ≤ a * U t) (hscale : (N + 1 : ℝ) * a ^ (r + 1) = 1)
    (hU : HasDerivAt U (κ * x t) t) :
    -deriv (fun v ↦ GompertzQuantitative.thresholdSurvival r (a * U v) ^ (N + 1)) t /
        GompertzQuantitative.thresholdSurvival r (a * U t) ^ (N + 1) =
      GompertzWindow.finiteHazard r a κ x U t := by
  rw [(GompertzQuantitative.finite_survival_hasDerivAt r N U a t (κ * x t) hU).deriv,
    GompertzQuantitative.finite_hazard_quotient r N (a * U t) a (κ * x t) hu]
  exact congrArg (fun z : ℝ ↦ z /
    ((r.factorial : ℝ) * GompertzQuantitative.partialExp r (a * U t)))
    (GompertzQuantitative.normalized_hazard r (N + 1 : ℝ) a (U t) (κ * x t) hscale)

end GompertzFiniteHazard
