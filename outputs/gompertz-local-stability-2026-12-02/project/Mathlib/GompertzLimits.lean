import Mathlib.GompertzTracking
import Mathlib.Analysis.SpecialFunctions.Log.Deriv

/-!
# Differential asymptotics by logarithmic time

A scalar Cesàro lemma is proved by changing variables `t = exp u` and using the
proved damped tracking theorem. No l'Hôpital theorem at infinity is assumed.
-/

noncomputable section

open Filter Set
open scoped Topology

namespace GompertzLimits

/-- If the derivative tends to a finite limit, the function divided by time tends
to the same limit. Only positive-time differentiability is required. -/
theorem derivative_cesaro (f d : ℝ → ℝ) (l : ℝ)
    (hf : ∀ t, 0 < t → HasDerivAt f (d t) t)
    (hd : Tendsto d atTop (𝓝 l)) : Tendsto (fun t ↦ f t / t) atTop (𝓝 l) := by
  let w : ℝ → ℝ := fun u ↦ Real.exp (-u) * f (Real.exp u) - l
  have hw : ∀ u, 0 < u → HasDerivAt w
      (-(1 : ℝ) * w u + (d (Real.exp u) - l)) u := by
    intro u hu
    have he := ((hasDerivAt_id u).neg).exp
    have hcomp := (hf (Real.exp u) (Real.exp_pos u)).comp u (Real.hasDerivAt_exp u)
    convert ((he.mul hcomp).sub_const l) using 1
    dsimp [w]
    have heq : Real.exp (-u) * Real.exp u = 1 := by
      rw [← Real.exp_add, neg_add_cancel, Real.exp_zero]
    nlinarith [congrArg (fun z : ℝ ↦ z * d (Real.exp u)) heq]
  have hforce : Tendsto (fun u ↦ (d (Real.exp u) - l) / (1 : ℝ)) atTop (𝓝 0) := by
    simpa using (hd.comp Real.tendsto_exp_atTop).sub_const l
  have hwlim := GompertzTracking.decay_of_relative_forcing w (fun _ ↦ 1)
    (fun u ↦ d (Real.exp u) - l) 1 zero_lt_one hw
    (Eventually.of_forall (fun _ ↦ le_rfl)) hforce
  have hh := (hwlim.add_const l).comp Real.tendsto_log_atTop
  have heq : (fun t ↦ w (Real.log t) + l) =ᶠ[atTop] (fun t ↦ f t / t) := by
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
    dsimp [w]
    rw [Real.exp_log ht, Real.exp_neg, Real.exp_log ht]
    ring
  have hh' : Tendsto (fun t ↦ w (Real.log t) + l) atTop (𝓝 l) := by
    change Tendsto ((fun u ↦ w u + l) ∘ Real.log) atTop (𝓝 l)
    simpa only [zero_add] using hh
  exact hh'.congr' heq

end GompertzLimits
