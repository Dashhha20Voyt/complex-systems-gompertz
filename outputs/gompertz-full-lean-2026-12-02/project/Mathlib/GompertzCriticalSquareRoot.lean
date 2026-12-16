import Mathlib.GompertzCriticalTracking
import Mathlib.GompertzCriticalTrajectory

/-!
# Square-root critical aging

The square-root exponent and its coefficient follow from repair tracking and
the budget identity, rather than from an assumed damage asymptotic.
-/

noncomputable section

open Filter Set
open scoped Topology

namespace GompertzCriticalSquareRoot

/-- At zero budget surplus, any escaping trajectory has the explicit square-root law. -/
theorem critical_square_root_of_escape (x E : ℝ → ℝ) (s μ c k M : ℝ)
    (hs : 0 < s) (hμ : 0 < μ) (hc : 0 < c) (hk : 0 < k) (hM : 0 ≤ M)
    (hxpos : ∀ t, 0 ≤ t → 0 ≤ x t) (hEb : ∀ t, 0 ≤ t → |E t| ≤ M)
    (hxi : Tendsto x atTop atTop)
    (hx : ∀ t, 0 < t → HasDerivAt x (s - k * x t * E t) t)
    (hE : ∀ t, 0 < t → HasDerivAt E (c * s - (μ + c * k * x t) * E t) t) :
    Tendsto (fun t ↦ x t / Real.sqrt t) atTop (𝓝 (Real.sqrt (2 * μ * s / (c * k)))) := by
  obtain ⟨hElim, hxElim⟩ := GompertzCriticalTracking.critical_tracking x E s (c * s)
    μ c k M hμ hc hk hM hxpos hEb hxi hx hE
  let y : ℝ → ℝ := fun t ↦ x t - E t / c
  have hy : ∀ t, 0 < t → HasDerivAt y (μ * E t / c) t := by
    intro t ht
    convert (hx t ht).sub ((hE t ht).div_const c) using 1
    field_simp [hc.ne']
    ring
  have hyE : Tendsto (fun t ↦ y t * E t) atTop (𝓝 (s / k)) := by
    have hh := hxElim.sub ((hElim.pow 2).div_const c)
    have hcoeff : c * s / (c * k) = s / k := by field_simp [hc.ne']
    simp only [zero_pow (by decide : 2 ≠ 0), zero_div, sub_zero, hcoeff] at hh
    convert hh using 1
    ext t
    dsimp [y]
    ring
  have hyd : ∀ t, 0 < t → HasDerivAt (fun u ↦ y u ^ 2)
      (2 * μ / c * (y t * E t)) t := by
    intro t ht
    convert (hy t ht).pow 2 using 1 <;> ring
  have hdlim : Tendsto (fun t ↦ 2 * μ / c * (y t * E t)) atTop
      (𝓝 (2 * μ * s / (c * k))) := by
    convert hyE.const_mul (2 * μ / c) using 1 <;> ring
  have hsq := GompertzLimits.derivative_cesaro (fun t ↦ y t ^ 2)
    (fun t ↦ 2 * μ / c * (y t * E t)) (2 * μ * s / (c * k)) hyd hdlim
  have hypos : ∀ᶠ t in atTop, 0 ≤ y t := by
    filter_upwards [hxi.eventually_ge_atTop (M / c), eventually_ge_atTop (0 : ℝ)]
      with t hxt ht
    have hEu := (le_abs_self (E t)).trans (hEb t ht)
    have hh := div_le_div_of_nonneg_right hEu hc.le
    dsimp [y]
    linarith
  have hyratio : Tendsto (fun t ↦ y t / Real.sqrt t) atTop
      (𝓝 (Real.sqrt (2 * μ * s / (c * k)))) := by
    have hh := Real.continuous_sqrt.continuousAt.tendsto.comp hsq
    apply hh.congr'
    filter_upwards [hypos, eventually_gt_atTop (0 : ℝ)] with t hyt ht
    change Real.sqrt (y t ^ 2 / t) = _
    rw [Real.sqrt_div (sq_nonneg _), Real.sqrt_sq_eq_abs, abs_of_nonneg hyt]
  have hisqrt : Tendsto (fun t : ℝ ↦ (Real.sqrt t)⁻¹) atTop (𝓝 0) :=
    by
      have hh := Real.continuous_sqrt.continuousAt.tendsto.comp
        (tendsto_inv_atTop_zero : Tendsto (fun t : ℝ ↦ t⁻¹) atTop (𝓝 0))
      simpa only [Function.comp_def, Real.sqrt_inv, Real.sqrt_zero] using hh
  have hcort := (hElim.div_const c).mul hisqrt
  have hh := hyratio.add hcort
  simp only [zero_div, zero_mul, add_zero] at hh
  convert hh using 1
  ext t
  dsimp [y]
  ring

/-- With positive shifted resource, the ODE itself supplies the escape hypothesis. -/
theorem critical_square_root (x E : ℝ → ℝ) (s μ c k M : ℝ)
    (hs : 0 < s) (hμ : 0 < μ) (hc : 0 < c) (hk : 0 < k) (hM : 0 ≤ M)
    (hxpos : ∀ t, 0 ≤ t → 0 ≤ x t)
    (hEpos : ∀ t, 0 ≤ t → 0 < E t) (hEb : ∀ t, 0 ≤ t → |E t| ≤ M)
    (hx : ∀ t, 0 ≤ t → HasDerivWithinAt x (s - k * x t * E t) (Ici 0) t)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E
      (c * s - (μ + c * k * x t) * E t) (Ici 0) t) :
    Tendsto (fun t ↦ x t / Real.sqrt t) atTop (𝓝 (Real.sqrt (2 * μ * s / (c * k)))) := by
  have hxi := GompertzCriticalTrajectory.critical_escape_positive_resource x E s (c * s)
    μ c k 0 M hμ hc hk (mul_pos hc hs) le_rfl (by ring) hxpos hEpos
    (fun t ht ↦ (le_abs_self _).trans (hEb t ht)) hx hE
  exact critical_square_root_of_escape x E s μ c k M hs hμ hc hk hM hxpos hEb hxi
    (fun t ht ↦ (hx t ht.le).hasDerivAt (Ici_mem_nhds ht))
    (fun t ht ↦ (hE t ht.le).hasDerivAt (Ici_mem_nhds ht))

end GompertzCriticalSquareRoot
