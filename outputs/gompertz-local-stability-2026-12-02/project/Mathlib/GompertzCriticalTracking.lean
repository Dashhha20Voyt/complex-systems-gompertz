import Mathlib.GompertzTracking
import Mathlib.GompertzLimits

/-!
# Fast repair tracking is derived from critical damage dynamics
-/

noncomputable section

open Filter Set
open scoped Topology

namespace GompertzCriticalTracking

/-- Bounded shifted resource and escaping damage imply the fast-repair tracking law. -/
theorem critical_tracking (x E : ℝ → ℝ) (s a μ c k M : ℝ)
    (hμ : 0 < μ) (hc : 0 < c) (hk : 0 < k) (hM : 0 ≤ M)
    (hxpos : ∀ t, 0 ≤ t → 0 ≤ x t) (hEb : ∀ t, 0 ≤ t → |E t| ≤ M)
    (hxi : Tendsto x atTop atTop)
    (hx : ∀ t, 0 < t → HasDerivAt x (s - k * x t * E t) t)
    (hE : ∀ t, 0 < t → HasDerivAt E (a - (μ + c * k * x t) * E t) t) :
    Tendsto E atTop (𝓝 0) ∧ Tendsto (fun t ↦ x t * E t) atTop (𝓝 (a / (c * k))) := by
  let lam : ℝ → ℝ := fun t ↦ μ + c * k * x t
  let dlam : ℝ → ℝ := fun t ↦ c * k * (s - k * x t * E t)
  have hlower : ∀ t, 0 < t → μ ≤ lam t := by
    intro t ht
    dsimp [lam]
    have hh := hxpos t ht.le
    exact le_add_of_nonneg_right (by positivity)
  have hli : Tendsto lam atTop atTop := by
    exact tendsto_atTop_add_const_left atTop μ
      (hxi.const_mul_atTop (mul_pos hc hk))
  have hi : Tendsto (fun t ↦ (lam t)⁻¹) atTop (𝓝 0) :=
    tendsto_inv_atTop_zero.comp hli
  have hbound : ∀ t, 0 < t →
      |dlam t / (lam t) ^ 2| ≤ c * k * |s| * (lam t)⁻¹ ^ 2 + k * M * (lam t)⁻¹ := by
    intro t ht
    have hl : 0 < lam t := hμ.trans_le (hlower t ht)
    have hxp := hxpos t ht.le
    have hEabs := hEb t ht.le
    have hprod : |k * x t * E t| ≤ k * x t * M := by
      rw [abs_mul, abs_mul, abs_of_pos hk, abs_of_nonneg hxp]
      exact mul_le_mul_of_nonneg_left hEabs (mul_nonneg hk.le hxp)
    have hnum : |dlam t| ≤ c * k * (|s| + k * x t * M) := by
      dsimp [dlam]
      rw [abs_mul, abs_of_pos (mul_pos hc hk)]
      exact mul_le_mul_of_nonneg_left ((abs_sub _ _).trans
        (add_le_add_left hprod _)) (mul_pos hc hk).le
    rw [abs_div, abs_of_pos (sq_pos_of_pos hl)]
    apply (div_le_iff₀ (sq_pos_of_pos hl)).2
    calc
      _ ≤ c * k * (|s| + k * x t * M) := hnum
      _ ≤ (c * k * |s| * (lam t)⁻¹ ^ 2 + k * M * (lam t)⁻¹) * (lam t) ^ 2 := by
        have hμM : 0 ≤ k * M * μ := by positivity
        dsimp [lam]
        field_simp [hl.ne']
        nlinarith
  have hslow : Tendsto (fun t ↦ dlam t / (lam t) ^ 2) atTop (𝓝 0) := by
    rw [tendsto_zero_iff_abs_tendsto_zero]
    apply squeeze_zero' (g := fun t ↦
      c * k * |s| * (lam t)⁻¹ ^ 2 + k * M * (lam t)⁻¹)
      (Eventually.of_forall (fun _ ↦ abs_nonneg _)) ?_ ?_
    · filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
      exact hbound t ht
    · simpa using ((hi.pow 2).const_mul (c * k * |s|)).add (hi.const_mul (k * M))
  have hld : ∀ t, 0 < t → HasDerivAt lam (dlam t) t := by
    intro t ht
    exact ((hx t ht).const_mul (c * k)).const_add μ
  have htrack := GompertzTracking.fast_linear_tracking E lam dlam a μ hμ
    hlower hE hld hslow
  have hEn : Tendsto E atTop (𝓝 0) := by
    have hh := htrack.mul hi
    simp only [mul_zero] at hh
    apply hh.congr'
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
    field_simp [(hμ.trans_le (hlower t ht)).ne']
  have hratio : Tendsto (fun t ↦ x t / lam t) atTop (𝓝 (1 / (c * k))) := by
    have hh : Tendsto (fun t ↦ (1 - μ * (lam t)⁻¹) / (c * k))
        atTop (𝓝 (1 / (c * k))) := by
      simpa using ((tendsto_const_nhds (x := (1 : ℝ))).sub
        (hi.const_mul μ)).div_const (c * k)
    apply hh.congr'
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
    have hlne := (hμ.trans_le (hlower t ht)).ne'
    dsimp [lam] at *
    field_simp [hlne, hc.ne', hk.ne']
    ring
  have hxE := hratio.mul htrack
  have hxE' : Tendsto (fun t ↦ x t * E t) atTop (𝓝 (a / (c * k))) := by
    have hh : (fun t ↦ x t / lam t * (lam t * E t)) =ᶠ[atTop]
        (fun t ↦ x t * E t) := by
      filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
      field_simp [(hμ.trans_le (hlower t ht)).ne']
    have hhlim : Tendsto (fun t ↦ x t / lam t * (lam t * E t)) atTop
        (𝓝 (a / (c * k))) := by simpa only [one_div_mul_eq_div] using hxE
    exact hhlim.congr' hh
  exact ⟨hEn, hxE'⟩

/-- In the escaping critical branch, the linear slope follows from tracking and the ODE. -/
theorem critical_linear_slope (x E : ℝ → ℝ) (s a μ c k Δ M : ℝ)
    (hμ : 0 < μ) (hc : 0 < c) (hk : 0 < k) (hM : 0 ≤ M)
    (hrel : a = c * s + Δ)
    (hxpos : ∀ t, 0 ≤ t → 0 ≤ x t) (hEb : ∀ t, 0 ≤ t → |E t| ≤ M)
    (hxi : Tendsto x atTop atTop)
    (hx : ∀ t, 0 < t → HasDerivAt x (s - k * x t * E t) t)
    (hE : ∀ t, 0 < t → HasDerivAt E (a - (μ + c * k * x t) * E t) t) :
    Tendsto (fun t ↦ x t / t) atTop (𝓝 (-Δ / c)) := by
  have htrack := (critical_tracking x E s a μ c k M hμ hc hk hM hxpos hEb hxi hx hE).2
  have hderiv : Tendsto (fun t ↦ s - k * x t * E t) atTop (𝓝 (-Δ / c)) := by
    have hh := (tendsto_const_nhds (x := s)).sub (htrack.const_mul k)
    have heq : s - k * (a / (c * k)) = -Δ / c := by
      rw [hrel]
      field_simp [hc.ne', hk.ne']
      ring
    simpa only [heq, mul_assoc] using hh
  exact GompertzLimits.derivative_cesaro x (fun t ↦ s - k * x t * E t) (-Δ / c) hx hderiv

end GompertzCriticalTracking
