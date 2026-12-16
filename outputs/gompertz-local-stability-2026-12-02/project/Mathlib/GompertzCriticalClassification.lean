import Mathlib.GompertzCriticalSquareRoot
import Mathlib.GompertzRepair

/-!
# Critical affine classification, including initially negative shifted resource
-/

noncomputable section

open Filter Set
open scoped Topology

namespace GompertzCriticalClassification

/-- Removing a finite time shift preserves divergence to infinity. -/
theorem unshift_atTop (f : ℝ → ℝ) (T : ℝ)
    (h : Tendsto (fun u ↦ f (T + u)) atTop atTop) : Tendsto f atTop atTop := by
  have hh := h.comp (tendsto_atTop_add_const_right atTop (-T) tendsto_id)
  convert hh using 1
  ext t
  congr 1
  dsimp
  ring

/-- A positive derivative lower envelope implies escape. -/
theorem escape_of_linear_lower (f d : ℝ → ℝ) (v : ℝ) (hv : 0 < v)
    (hf : ∀ t, 0 ≤ t → HasDerivWithinAt f (d t) (Ici 0) t)
    (hd : ∀ t, 0 ≤ t → v ≤ d t) : Tendsto f atTop atTop := by
  apply tendsto_atTop_mono' atTop ?_
    (tendsto_atTop_add_const_left atTop (f 0) (tendsto_id.const_mul_atTop hv))
  filter_upwards [eventually_ge_atTop (0 : ℝ)] with t ht
  exact GompertzCriticalTrajectory.linear_lower_bound f d v t ht hf hd

/-- For negative surplus and nonnegative shifted resource the budget gives linear escape. -/
theorem escape_nonnegative_resource (x E : ℝ → ℝ) (s a μ c k Δ : ℝ)
    (hμ : 0 < μ) (hc : 0 < c) (hΔ : Δ < 0) (hrel : a = c * s + Δ)
    (hEpos : ∀ t, 0 ≤ t → 0 ≤ E t)
    (hx : ∀ t, 0 ≤ t → HasDerivWithinAt x (s - k * x t * E t) (Ici 0) t)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E (a - (μ + c * k * x t) * E t)
      (Ici 0) t) : Tendsto x atTop atTop := by
  let y : ℝ → ℝ := fun t ↦ x t - E t / c
  let d : ℝ → ℝ := fun t ↦ (μ * E t - Δ) / c
  have hy : ∀ t, 0 ≤ t → HasDerivWithinAt y (d t) (Ici 0) t := by
    intro t ht
    convert (hx t ht).sub ((hE t ht).div_const c) using 1
    dsimp [d]
    rw [hrel]
    field_simp [hc.ne']
    ring
  have hyinf := escape_of_linear_lower y d (-Δ / c) (div_pos (by linarith) hc) hy (by
    intro t ht
    dsimp [d]
    exact (div_le_div_iff_of_pos_right hc).2 (by
      have hh := mul_nonneg hμ.le (hEpos t ht)
      linarith))
  apply tendsto_atTop_mono' atTop ?_ hyinf
  filter_upwards [eventually_ge_atTop (0 : ℝ)] with t ht
  have hh := div_nonneg (hEpos t ht) hc.le
  dsimp [y]
  linarith

/-- Negative surplus forces escape for every sign of the constant repair source. -/
theorem critical_escape (x E : ℝ → ℝ) (s a μ c k Δ M : ℝ)
    (hs : 0 < s) (hμ : 0 < μ) (hc : 0 < c) (hk : 0 < k) (hΔ : Δ < 0)
    (hrel : a = c * s + Δ)
    (hxpos : ∀ t, 0 ≤ t → 0 ≤ x t) (hEupper : ∀ t, 0 ≤ t → E t ≤ M)
    (hx : ∀ t, 0 ≤ t → HasDerivWithinAt x (s - k * x t * E t) (Ici 0) t)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E (a - (μ + c * k * x t) * E t)
      (Ici 0) t) : Tendsto x atTop atTop := by
  by_cases ha : 0 < a
  · obtain ⟨T, hT, hpositive⟩ := GompertzPositive.eventually_positive_resource E
      (fun t ↦ μ + c * k * x t) a ha
      (fun t ht ↦ by have hh := hxpos t ht; positivity) hE
    apply unshift_atTop x T
    exact GompertzCriticalTrajectory.critical_escape_positive_resource
      (fun u ↦ x (T + u)) (fun u ↦ E (T + u)) s a μ c k Δ M hμ hc hk ha hΔ.le hrel
      (fun u hu ↦ hxpos (T + u) (add_nonneg hT.le hu))
      (fun u hu ↦ hpositive (T + u) (by linarith))
      (fun u hu ↦ hEupper (T + u) (add_nonneg hT.le hu))
      (GompertzPositive.shift_derivative x _ T hT.le hx)
      (GompertzPositive.shift_derivative E _ T hT.le hE)
  · have hanonpos : a ≤ 0 := le_of_not_gt ha
    by_cases hnegative : ∃ T, 0 ≤ T ∧ E T ≤ 0
    · obtain ⟨T, hT, hET⟩ := hnegative
      have hEs := GompertzPositive.shift_derivative E
        (fun t ↦ a - (μ + c * k * x t) * E t) T hT hE
      have hnonpos : ∀ u, 0 ≤ u → E (T + u) ≤ 0 := by
        have hh := GompertzRepair.linear_resource_nonneg (fun u ↦ -E (T + u))
          (fun _ ↦ -a) (fun u ↦ μ + c * k * x (T + u)) (by simp; linarith)
          (fun _ _ ↦ neg_nonneg.mpr hanonpos)
          (fun u hu ↦ by have hh := hxpos (T + u) (add_nonneg hT hu); positivity)
          (by
            intro u hu
            convert (hEs u hu).neg using 1 <;> ring)
        intro u hu
        have hv := hh u hu
        linarith
      apply unshift_atTop x T
      apply escape_of_linear_lower (fun u ↦ x (T + u))
        (fun u ↦ s - k * x (T + u) * E (T + u)) s hs
        (GompertzPositive.shift_derivative x _ T hT hx)
      intro u hu
      have hp := mul_nonpos_of_nonneg_of_nonpos
        (mul_nonneg hk.le (hxpos (T + u) (add_nonneg hT hu))) (hnonpos u hu)
      linarith
    · apply escape_nonnegative_resource x E s a μ c k Δ hμ hc hΔ hrel ?_ hx hE
      intro t ht
      by_contra hn
      exact hnegative ⟨t, ht, (lt_of_not_ge hn).le⟩

/-- Negative critical surplus produces the explicit linear asymptotic slope. -/
theorem critical_linear (x E : ℝ → ℝ) (s a μ c k Δ M : ℝ)
    (hs : 0 < s) (hμ : 0 < μ) (hc : 0 < c) (hk : 0 < k) (hM : 0 ≤ M) (hΔ : Δ < 0)
    (hrel : a = c * s + Δ)
    (hxpos : ∀ t, 0 ≤ t → 0 ≤ x t) (hEb : ∀ t, 0 ≤ t → |E t| ≤ M)
    (hx : ∀ t, 0 ≤ t → HasDerivWithinAt x (s - k * x t * E t) (Ici 0) t)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E (a - (μ + c * k * x t) * E t)
      (Ici 0) t) : Tendsto (fun t ↦ x t / t) atTop (𝓝 (-Δ / c)) := by
  have hxi := critical_escape x E s a μ c k Δ M hs hμ hc hk hΔ hrel hxpos
    (fun t ht ↦ (le_abs_self _).trans (hEb t ht)) hx hE
  exact GompertzCriticalTracking.critical_linear_slope x E s a μ c k Δ M
    hμ hc hk hM hrel hxpos hEb hxi
    (fun t ht ↦ (hx t ht.le).hasDerivAt (Ici_mem_nhds ht))
    (fun t ht ↦ (hE t ht.le).hasDerivAt (Ici_mem_nhds ht))

/-- The square-root law holds without a sign restriction on the initial shifted resource. -/
theorem critical_square_root (x E : ℝ → ℝ) (s μ c k M : ℝ)
    (hs : 0 < s) (hμ : 0 < μ) (hc : 0 < c) (hk : 0 < k) (hM : 0 ≤ M)
    (hxpos : ∀ t, 0 ≤ t → 0 ≤ x t) (hEb : ∀ t, 0 ≤ t → |E t| ≤ M)
    (hx : ∀ t, 0 ≤ t → HasDerivWithinAt x (s - k * x t * E t) (Ici 0) t)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E
      (c * s - (μ + c * k * x t) * E t) (Ici 0) t) :
    Tendsto (fun t ↦ x t / Real.sqrt t) atTop (𝓝 (Real.sqrt (2 * μ * s / (c * k)))) := by
  obtain ⟨T, hT, hpositive⟩ := GompertzPositive.eventually_positive_resource E
    (fun t ↦ μ + c * k * x t) (c * s) (mul_pos hc hs)
    (fun t ht ↦ by have hh := hxpos t ht; positivity) hE
  have hshiftinf := GompertzCriticalTrajectory.critical_escape_positive_resource
    (fun u ↦ x (T + u)) (fun u ↦ E (T + u)) s (c * s) μ c k 0 M
    hμ hc hk (mul_pos hc hs) le_rfl (by ring)
    (fun u hu ↦ hxpos (T + u) (add_nonneg hT.le hu))
    (fun u hu ↦ hpositive (T + u) (by linarith))
    (fun u hu ↦ (le_abs_self _).trans (hEb (T + u) (add_nonneg hT.le hu)))
    (GompertzPositive.shift_derivative x _ T hT.le hx)
    (GompertzPositive.shift_derivative E _ T hT.le hE)
  exact GompertzCriticalSquareRoot.critical_square_root_of_escape x E s μ c k M
    hs hμ hc hk hM hxpos hEb (unshift_atTop x T hshiftinf)
    (fun t ht ↦ (hx t ht.le).hasDerivAt (Ici_mem_nhds ht))
    (fun t ht ↦ (hE t ht.le).hasDerivAt (Ici_mem_nhds ht))

end GompertzCriticalClassification
