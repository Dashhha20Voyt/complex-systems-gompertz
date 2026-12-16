import Mathlib.GompertzTracking
import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-!
# Power-law damage implies a power-law exposure clock
-/

noncomputable section

open Filter Set
open scoped Topology

namespace GompertzPowerExposure

/-- Integrating `x(t) ~ A*t^p` gives the exposure coefficient `κ*A/(p+1)`.
The proof uses logarithmic time and the proved scalar tracking theorem. -/
theorem exposure_power_law (x U : ℝ → ℝ) (κ A p : ℝ) (hp : 0 ≤ p)
    (hx : Tendsto (fun t ↦ x t / t ^ p) atTop (𝓝 A))
    (hU : ∀ t, 0 < t → HasDerivAt U (κ * x t) t) :
    Tendsto (fun t ↦ U t / t ^ (p + 1)) atTop (𝓝 (κ * A / (p + 1))) := by
  let q := p + 1
  have hq : 0 < q := by dsimp [q]; linarith
  let K := κ * A / q
  let w : ℝ → ℝ := fun u ↦ Real.exp (-q * u) * U (Real.exp u) - K
  let f : ℝ → ℝ := fun u ↦ κ * (Real.exp (-p * u) * x (Real.exp u) - A)
  have hxlog : Tendsto (fun u ↦ Real.exp (-p * u) * x (Real.exp u)) atTop (𝓝 A) := by
    have hh := hx.comp Real.tendsto_exp_atTop
    convert hh using 1
    ext u
    change Real.exp (-p * u) * x (Real.exp u) = x (Real.exp u) / (Real.exp u) ^ p
    rw [Real.rpow_def_of_pos (Real.exp_pos _), Real.log_exp]
    rw [show -p * u = -(u * p) by ring, Real.exp_neg]
    ring
  have hflim : Tendsto f atTop (𝓝 0) := by
    simpa [f] using (hxlog.sub_const A).const_mul κ
  have hw : ∀ u, 0 < u → HasDerivAt w (-q * w u + f u) u := by
    intro u hu
    have he := ((hasDerivAt_id u).const_mul (-q)).exp
    have hcomp := (hU (Real.exp u) (Real.exp_pos u)).comp u (Real.hasDerivAt_exp u)
    convert ((he.mul hcomp).sub_const K) using 1
    have hexp : Real.exp (-q * u) * Real.exp u = Real.exp (-p * u) := by
      rw [← Real.exp_add]
      congr 1
      dsimp [q]
      ring
    dsimp [w, K, f]
    field_simp [hq.ne']
    have hm := congrArg (fun z : ℝ ↦ κ * x (Real.exp u) * z) hexp
    ring_nf at hm ⊢
    nlinarith [hm]
  have hwlim := GompertzTracking.decay_of_relative_forcing w (fun _ ↦ q) f q hq hw
    (Eventually.of_forall (fun _ ↦ le_rfl)) (by simpa using hflim.div_const q)
  have hh : Tendsto (fun t ↦ w (Real.log t) + K) atTop (𝓝 K) := by
    have hl := (hwlim.add_const K).comp Real.tendsto_log_atTop
    change Tendsto ((fun u ↦ w u + K) ∘ Real.log) atTop (𝓝 K)
    simpa only [zero_add] using hl
  apply hh.congr'
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
  dsimp [w]
  rw [Real.exp_log ht, Real.rpow_def_of_pos ht,
    show -q * Real.log t = -(Real.log t * (p + 1)) by dsimp [q]; ring, Real.exp_neg]
  ring

end GompertzPowerExposure
