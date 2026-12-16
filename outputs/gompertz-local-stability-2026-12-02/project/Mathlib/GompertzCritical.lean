import Mathlib.GompertzQuantitative
import Mathlib.Analysis.SpecialFunctions.Sqrt

/-!
# Critical repair dynamics by a direct Lyapunov method

The energy used here replaces the informal planar-limit-set argument. It is derived
from the critical equations in the coordinates `w = x - E / c`, `E = R - beta / k`.
Only proved differential and energy statements are included in this module.
-/

noncomputable section

open Filter Set
open scoped Topology

namespace GompertzCritical

/-- Relative-entropy potential for a positive resource deviation. -/
def resourcePotential (Ee E : ℝ) : ℝ := E - Ee - Ee * (Real.log E - Real.log Ee)

/-- The critical Lyapunov energy is quadratic in the budget coordinate. -/
def criticalEnergy (μ c k we Ee w E : ℝ) : ℝ :=
  (w - we) ^ 2 / 2 + μ / (c ^ 2 * k) * resourcePotential Ee E

/-- The resource potential is nonnegative, with its minimum at the equilibrium resource. -/
theorem resourcePotential_nonneg (Ee E : ℝ) (hEe : 0 < Ee) (hE : 0 < E) :
    0 ≤ resourcePotential Ee E := by
  have hl := Real.log_le_sub_one_of_pos (div_pos hE hEe)
  rw [Real.log_div hE.ne' hEe.ne'] at hl
  have hh := mul_le_mul_of_nonneg_left hl hEe.le
  have he : Ee * (E / Ee - 1) = E - Ee := by field_simp
  rw [he] at hh
  dsimp [resourcePotential]
  linarith

/-- Exact energy differentiation from the critical ODE, without a convergence premise. -/
theorem criticalEnergy_hasDerivWithinAt (w E : ℝ → ℝ) (μ c k a we Ee t : ℝ)
    (hc : c ≠ 0) (hk : k ≠ 0) (hEe : Ee ≠ 0) (hEt : E t ≠ 0)
    (heq : a = Ee * (μ + c * k * we + k * Ee))
    (hw : HasDerivWithinAt w (μ / c * (E t - Ee)) (Ici 0) t)
    (hE : HasDerivWithinAt E (a - μ * E t - c * k * w t * E t - k * E t ^ 2)
      (Ici 0) t) :
    HasDerivWithinAt (fun u ↦ criticalEnergy μ c k we Ee (w u) (E u))
      (-(μ / (c ^ 2 * k)) * (a / (E t * Ee) + k) * (E t - Ee) ^ 2) (Ici 0) t := by
  have hpot := (hE.sub_const Ee).sub
    (((hE.log hEt).sub_const (Real.log Ee)).const_mul Ee)
  have htotal := ((hw.sub_const we).pow 2).div_const 2 |>.add
    (hpot.const_mul (μ / (c ^ 2 * k)))
  convert htotal using 1
  rw [heq]
  norm_num
  field_simp [hc, hk, hEe, hEt]
  ring

/-- Along positive critical trajectories the energy never increases. -/
theorem criticalEnergy_le_initial (w E : ℝ → ℝ) (μ c k a we Ee : ℝ)
    (hμ : 0 < μ) (hc : 0 < c) (hk : 0 < k) (ha : 0 < a) (hEe : 0 < Ee)
    (heq : a = Ee * (μ + c * k * we + k * Ee))
    (hEpos : ∀ t, 0 ≤ t → 0 < E t)
    (hw : ∀ t, 0 ≤ t → HasDerivWithinAt w (μ / c * (E t - Ee)) (Ici 0) t)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E
      (a - μ * E t - c * k * w t * E t - k * E t ^ 2) (Ici 0) t)
    (t : ℝ) (ht : 0 ≤ t) :
    criticalEnergy μ c k we Ee (w t) (E t) ≤
      criticalEnergy μ c k we Ee (w 0) (E 0) := by
  let V : ℝ → ℝ := fun u ↦ criticalEnergy μ c k we Ee (w u) (E u)
  let d : ℝ → ℝ := fun u ↦
    -(μ / (c ^ 2 * k)) * (a / (E u * Ee) + k) * (E u - Ee) ^ 2
  have hd : ∀ u, 0 ≤ u → HasDerivWithinAt V (d u) (Ici 0) u := by
    intro u hu
    exact criticalEnergy_hasDerivWithinAt w E μ c k a we Ee u
      hc.ne' hk.ne' hEe.ne' (hEpos u hu).ne' heq (hw u hu) (hE u hu)
  have hsign : ∀ u, 0 ≤ u → d u ≤ 0 := by
    intro u hu
    dsimp [d]
    have hp : 0 ≤ μ / (c ^ 2 * k) := by positivity
    have hEt := hEpos u hu
    have hq : 0 ≤ a / (E u * Ee) + k := by positivity
    exact mul_nonpos_of_nonpos_of_nonneg
      (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hp) hq) (sq_nonneg _)
  have hm := GompertzUniversality.monotoneOn_of_nonnegative_derivative
    (fun u ↦ -V u) (fun u ↦ -d u) (fun u hu ↦ (hd u hu).neg)
    (fun u hu ↦ neg_nonneg.mpr (hsign u hu))
  have hh := hm (by simp) ht ht
  dsimp [V] at hh
  linarith

/-- The entropy term prevents the quadratic budget coordinate from escaping. -/
theorem budget_coordinate_bound (μ c k we Ee w E V₀ : ℝ)
    (hμ : 0 ≤ μ) (hc : c ≠ 0) (hk : 0 < k) (hEe : 0 < Ee) (hE : 0 < E)
    (hV : criticalEnergy μ c k we Ee w E ≤ V₀) :
    |w - we| ≤ Real.sqrt (2 * V₀) := by
  have hp := resourcePotential_nonneg Ee E hEe hE
  have hcoeff : 0 ≤ μ / (c ^ 2 * k) := by positivity
  have hprod := mul_nonneg hcoeff hp
  dsimp [criticalEnergy] at hV
  apply Real.le_sqrt_of_sq_le
  rw [sq_abs]
  nlinarith

/-- Critical coordinates reduce the affine damage-resource equations exactly. -/
theorem critical_coordinate_derivatives (x E : ℝ → ℝ) (s μ c k Δ t : ℝ) (hc : c ≠ 0)
    (hx : HasDerivWithinAt x (s - k * x t * E t) (Ici 0) t)
    (hE : HasDerivWithinAt E (c * s + Δ - (μ + c * k * x t) * E t) (Ici 0) t) :
    HasDerivWithinAt (fun u ↦ x u - E u / c) ((μ * E t - Δ) / c) (Ici 0) t := by
  convert hx.sub (hE.div_const c) using 1
  field_simp [hc]
  ring

end GompertzCritical
