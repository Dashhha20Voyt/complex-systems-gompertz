import Mathlib.GompertzCritical
import Mathlib.GompertzStable
import Mathlib.GompertzPositive

/-!
# Critical equilibrium convergence from the damage-repair equations

The positive-resource lower bound is obtained from the Lyapunov energy and the
resource equation, rather than supplied as a convergence hypothesis.
-/

noncomputable section

open Filter Set
open scoped Topology

namespace GompertzCriticalLimit

/-- Positive critical trajectories converge; boundedness of damage and a positive lower
resource bound are derived from the equations and the Lyapunov energy. -/
theorem critical_stable_of_positive_resource (x E : ℝ → ℝ) (s a μ c k xe Ee M : ℝ)
    (hμ : 0 < μ) (hc : 0 < c) (hk : 0 < k) (hxe : 0 < xe) (hEe : 0 < Ee)
    (heq₁ : s = k * xe * Ee) (heq₂ : a = Ee * (μ + c * k * xe))
    (hxpos : ∀ t, 0 ≤ t → 0 ≤ x t)
    (hEpos : ∀ t, 0 ≤ t → 0 < E t) (hEupper : ∀ t, 0 ≤ t → E t ≤ M)
    (hx : ∀ t, 0 ≤ t → HasDerivWithinAt x (s - k * x t * E t) (Ici 0) t)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E (a - (μ + c * k * x t) * E t) (Ici 0) t) :
    Tendsto x atTop (𝓝 xe) ∧ Tendsto E atTop (𝓝 Ee) := by
  let w : ℝ → ℝ := fun t ↦ x t - E t / c
  let we := xe - Ee / c
  have ha : 0 < a := by rw [heq₂]; positivity
  have hM : 0 ≤ M := (hEpos 0 le_rfl).le.trans (hEupper 0 le_rfl)
  have heq : a = Ee * (μ + c * k * we + k * Ee) := by
    rw [heq₂]
    dsimp [we]
    field_simp
    ring
  have hw : ∀ t, 0 ≤ t → HasDerivWithinAt w (μ / c * (E t - Ee)) (Ici 0) t := by
    intro t ht
    convert (hx t ht).sub ((hE t ht).div_const c) using 1
    rw [heq₁, heq₂]
    field_simp
    ring
  have hEw : ∀ t, 0 ≤ t → HasDerivWithinAt E
      (a - μ * E t - c * k * w t * E t - k * E t ^ 2) (Ici 0) t := by
    intro t ht
    convert hE t ht using 1
    dsimp [w]
    field_simp
    ring
  let V₀ := GompertzCritical.criticalEnergy μ c k we Ee (w 0) (E 0)
  have hV : ∀ t, 0 ≤ t →
      GompertzCritical.criticalEnergy μ c k we Ee (w t) (E t) ≤ V₀ := by
    intro t ht
    exact GompertzCritical.criticalEnergy_le_initial w E μ c k a we Ee
      hμ hc hk ha hEe heq hEpos hw hEw t ht
  have hwbound : ∀ t, 0 ≤ t → |w t - we| ≤ Real.sqrt (2 * V₀) := by
    intro t ht
    exact GompertzCritical.budget_coordinate_bound μ c k we Ee (w t) (E t) V₀
      hμ.le hc.ne' hk hEe (hEpos t ht) (hV t ht)
  let X := |we| + Real.sqrt (2 * V₀) + M / c
  have hXnonneg : 0 ≤ X := by dsimp [X]; positivity
  have hX : ∀ t, 0 ≤ t → x t ≤ X := by
    intro t ht
    have hh := (abs_le.mp (hwbound t ht)).2
    have hd := div_le_div_of_nonneg_right (hEupper t ht) hc.le
    dsimp [w] at hh
    dsimp [X]
    linarith [le_abs_self we]
  let L := μ + c * k * X
  have hL : 0 < L := by dsimp [L]; positivity
  have hlower : ∀ t, 0 ≤ t → min (E 0) (a / L) ≤ E t := by
    apply GompertzPositive.resource_lower_bound E (fun t ↦ μ + c * k * x t) a L hL
      (hEpos 0 le_rfl).le ha.le (fun t ht ↦ (hEpos t ht).le) ?_ hE
    intro t ht
    dsimp [L]
    exact add_le_add_left (mul_le_mul_of_nonneg_left (hX t ht) (by positivity)) μ
  have hmin : 0 < min (E 0) (a / L) := lt_min (hEpos 0 le_rfl) (div_pos ha hL)
  exact GompertzStable.critical_converges_of_resource_bounds x E s a μ c k xe Ee
    (min (E 0) (a / L)) M hμ hc hk hxe hmin heq₁ heq₂
    (fun t ht ↦ ⟨hlower t ht, hEupper t ht⟩) hx hE

end GompertzCriticalLimit
