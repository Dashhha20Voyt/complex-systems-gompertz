import Mathlib.GompertzCriticalClassification

/-!
# All three critical affine regimes in the original damage-resource coordinates
-/

noncomputable section

open Filter Set
open scoped Topology

namespace GompertzCriticalReport

/-- Translating a shifted-resource limit back to physical resource. -/
theorem resource_from_shift (R : ℝ → ℝ) (Rc l : ℝ)
    (h : Tendsto (fun t ↦ R t - Rc) atTop (𝓝 l)) :
    Tendsto R atTop (𝓝 (Rc + l)) := by
  have hh := h.add_const Rc
  simpa only [sub_add_cancel, add_comm l Rc] using hh

/-- Square root diverges to infinity. -/
theorem sqrt_atTop : Tendsto Real.sqrt atTop atTop := by
  apply tendsto_atTop.2
  intro B
  filter_upwards [eventually_ge_atTop (B ^ 2)] with t ht
  exact Real.le_sqrt_of_sq_le ht

/-- Three-way critical classification from the original affine repair equations.
No asymptotic trajectory, positive shifted initial resource, or tracking hypothesis is assumed. -/
theorem critical_affine_classification (x R : ℝ → ℝ) (s β k J₀ μ c Δ M : ℝ)
    (hs : 0 < s) (hμ : 0 < μ) (hc : 0 < c) (hk : 0 < k) (hM : 0 ≤ M)
    (hΔdef : Δ = J₀ - c * s - μ * β / k)
    (hxpos : ∀ t, 0 ≤ t → 0 ≤ x t)
    (hRbounds : ∀ t, 0 ≤ t → 0 ≤ R t ∧ R t ≤ M)
    (hx : ∀ t, 0 ≤ t → HasDerivWithinAt x
      (s + β * x t - k * R t * x t) (Ici 0) t)
    (hR : ∀ t, 0 ≤ t → HasDerivWithinAt R
      (J₀ + c * β * x t - μ * R t - c * k * R t * x t) (Ici 0) t) :
    (0 < Δ → Tendsto x atTop (𝓝 (μ * s / (k * Δ))) ∧
      Tendsto R atTop (𝓝 (β / k + Δ / μ))) ∧
    (Δ = 0 → Tendsto (fun t ↦ x t / Real.sqrt t) atTop
      (𝓝 (Real.sqrt (2 * μ * s / (c * k)))) ∧ Tendsto R atTop (𝓝 (β / k))) ∧
    (Δ < 0 → Tendsto (fun t ↦ x t / t) atTop (𝓝 (-Δ / c)) ∧
      Tendsto R atTop (𝓝 (β / k))) := by
  let E : ℝ → ℝ := fun t ↦ R t - β / k
  let N := M + |β / k|
  have hN : 0 ≤ N := by dsimp [N]; positivity
  have hEb : ∀ t, 0 ≤ t → |E t| ≤ N := by
    intro t ht
    have hr := hRbounds t ht
    calc
      _ ≤ |R t| + |β / k| := abs_sub _ _
      _ ≤ N := by rw [abs_of_nonneg hr.1]; exact add_le_add_right hr.2 _
  have hxE : ∀ t, 0 ≤ t → HasDerivWithinAt x (s - k * x t * E t) (Ici 0) t := by
    intro t ht
    convert hx t ht using 1
    dsimp [E]
    field_simp [hk.ne']
    ring
  have hJ₀ : J₀ = c * s + μ * β / k + Δ := by rw [hΔdef]; ring
  have hE : ∀ t, 0 ≤ t → HasDerivWithinAt E
      (c * s + Δ - (μ + c * k * x t) * E t) (Ici 0) t := by
    intro t ht
    convert (hR t ht).sub_const (β / k) using 1
    dsimp [E]
    rw [hJ₀]
    field_simp [hk.ne']
    ring
  have hxa : ∀ t, 0 < t → HasDerivAt x (s - k * x t * E t) t :=
    fun t ht ↦ (hxE t ht.le).hasDerivAt (Ici_mem_nhds ht)
  have hEa : ∀ t, 0 < t → HasDerivAt E
      (c * s + Δ - (μ + c * k * x t) * E t) t :=
    fun t ht ↦ (hE t ht.le).hasDerivAt (Ici_mem_nhds ht)
  have hupper : ∀ t, 0 ≤ t → E t ≤ N :=
    fun t ht ↦ (le_abs_self _).trans (hEb t ht)
  refine ⟨?_, ?_, ?_⟩
  · intro hΔ
    have hxe : 0 < μ * s / (k * Δ) := by positivity
    have hEe : 0 < Δ / μ := div_pos hΔ hμ
    have heq₁ : s = k * (μ * s / (k * Δ)) * (Δ / μ) := by
      field_simp
    have heq₂ : c * s + Δ = (Δ / μ) * (μ + c * k * (μ * s / (k * Δ))) := by
      field_simp
      ring
    obtain ⟨hxlim, hElim⟩ := GompertzCriticalTrajectory.critical_stable x E s (c * s + Δ)
      μ c k (μ * s / (k * Δ)) (Δ / μ) N hμ hc hk hxe hEe heq₁ heq₂
      hxpos hupper hxE hE
    exact ⟨hxlim, resource_from_shift R (β / k) (Δ / μ) hElim⟩
  · intro hΔ
    have hEzero : ∀ t, 0 ≤ t → HasDerivWithinAt E
        (c * s - (μ + c * k * x t) * E t) (Ici 0) t := by simpa [hΔ] using hE
    have hsq := GompertzCriticalClassification.critical_square_root x E s μ c k N
      hs hμ hc hk hN hxpos hEb hxE hEzero
    have hcoef : 0 < Real.sqrt (2 * μ * s / (c * k)) := by positivity
    have hxi : Tendsto x atTop atTop := by
      have hh := Filter.Tendsto.pos_mul_atTop hcoef hsq sqrt_atTop
      apply hh.congr'
      filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
      exact div_mul_cancel₀ _ (Real.sqrt_pos.2 ht).ne'
    have hElim := (GompertzCriticalTracking.critical_tracking x E s (c * s) μ c k N
      hμ hc hk hN hxpos hEb hxi hxa
      (fun t ht ↦ (hEzero t ht.le).hasDerivAt (Ici_mem_nhds ht))).1
    refine ⟨hsq, ?_⟩
    simpa only [add_zero] using resource_from_shift R (β / k) 0 hElim
  · intro hΔ
    have hlin := GompertzCriticalClassification.critical_linear x E s (c * s + Δ)
      μ c k Δ N hs hμ hc hk hN hΔ rfl hxpos hEb hxE hE
    have hxi := GompertzCriticalClassification.critical_escape x E s (c * s + Δ)
      μ c k Δ N hs hμ hc hk hΔ rfl hxpos hupper hxE hE
    have hElim := (GompertzCriticalTracking.critical_tracking x E s (c * s + Δ) μ c k N
      hμ hc hk hN hxpos hEb hxi hxa hEa).1
    refine ⟨hlin, ?_⟩
    simpa only [add_zero] using resource_from_shift R (β / k) 0 hElim

end GompertzCriticalReport
