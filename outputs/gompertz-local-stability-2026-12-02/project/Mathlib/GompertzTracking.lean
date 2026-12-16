import Mathlib.GompertzODE

/-!
# Nonautonomous scalar tracking

The fast-repair tracking lemma is proved by explicit moving barriers. The derivative
and coefficient hypotheses are stated separately from the limit to be proved.
-/

noncomputable section

open Filter Set
open scoped Topology

namespace GompertzTracking

/-- Vanishing forcing relative to a uniformly positive damping coefficient implies decay. -/
theorem decay_of_relative_forcing (w A f : ℝ → ℝ) (α : ℝ) (hα : 0 < α)
    (hw : ∀ t, 0 < t → HasDerivAt w (-A t * w t + f t) t)
    (hA : ∀ᶠ t in atTop, α ≤ A t)
    (hratio : Tendsto (fun t ↦ f t / A t) atTop (𝓝 0)) :
    Tendsto w atTop (𝓝 0) := by
  apply Metric.tendsto_atTop.mpr
  intro ε hε
  have hrsmall : ∀ᶠ t in atTop, |f t / A t| < ε / 4 :=
    (hratio.abs.eventually (gt_mem_nhds (by simpa using div_pos hε (by norm_num : (0 : ℝ) < 4))))
  obtain ⟨T, hT⟩ := eventually_atTop.mp
    ((hA.and hrsmall).and (eventually_ge_atTop (1 : ℝ)))
  have hTpos : 0 < T := by have hh := (hT T le_rfl).2; linarith
  have hsmall : ∀ u, 0 ≤ u → |f (T + u)| ≤ ε / 4 * A (T + u) := by
    intro u hu
    have hh := hT (T + u) (by linarith)
    have hAp : 0 < A (T + u) := lt_of_lt_of_le hα hh.1.1
    have hr := hh.1.2.le
    rw [abs_div, abs_of_pos hAp] at hr
    exact (div_le_iff₀ hAp).mp hr
  let W : ℝ → ℝ := fun u ↦ w (T + u)
  let P : ℝ → ℝ := fun u ↦ (|w T| + 1) * Real.exp (-α * u)
  let B : ℝ → ℝ := fun u ↦ ε / 2 + P u
  have hP : ∀ u, HasDerivAt P (-α * P u) u := by
    intro u
    have he := (((hasDerivAt_id u).const_mul (-α)).exp).const_mul (|w T| + 1)
    convert he using 1 <;> dsimp [P] <;> ring
  have hB : ∀ u, HasDerivAt B (-α * P u) u := by
    intro u
    exact (hP u).const_add (ε / 2)
  have hW : ∀ u, 0 ≤ u → HasDerivWithinAt W
      (-A (T + u) * W u + f (T + u)) (Ici 0) u := by
    intro u hu
    have hh := (hw (T + u) (by linarith)).comp u ((hasDerivAt_id u).const_add T)
    simpa [W] using hh.hasDerivWithinAt
  have hPnonneg : ∀ u, 0 ≤ P u := by intro u; dsimp [P]; positivity
  have hbound : ∀ u, 0 ≤ u → |W u| ≤ B u := by
    intro u hu
    have hinit : W 0 - B 0 ≤ 0 ∧ -W 0 - B 0 ≤ 0 := by
      dsimp [W, B, P]
      simp only [add_zero, mul_zero, Real.exp_zero, mul_one]
      constructor <;> linarith [le_abs_self (w T), neg_le_abs (w T)]
    have hpos := GompertzODE.upper_barrier (fun v ↦ W v - B v)
      (fun v ↦ -A (T + v) * W v + f (T + v) + α * P v) 0 u hu hinit.1
      (by
        intro v hv
        convert (hW v hv).sub (hB v).hasDerivWithinAt using 1 <;> ring)
      (by
        intro v hv he
        have hAv := (hT (T + v) (by linarith)).1.1
        have hf := (abs_le.mp (hsmall v hv)).2
        have hPv := hPnonneg v
        have hAP := mul_nonneg (sub_nonneg.mpr hAv) hPv
        have hAE := mul_pos (lt_of_lt_of_le hα hAv) hε
        dsimp [B] at he
        nlinarith)
    have hneg := GompertzODE.upper_barrier (fun v ↦ -W v - B v)
      (fun v ↦ A (T + v) * W v - f (T + v) + α * P v) 0 u hu hinit.2
      (by
        intro v hv
        convert (hW v hv).neg.sub (hB v).hasDerivWithinAt using 1 <;> ring)
      (by
        intro v hv he
        have hAv := (hT (T + v) (by linarith)).1.1
        have hf := (abs_le.mp (hsmall v hv)).1
        have hPv := hPnonneg v
        have hAP := mul_nonneg (sub_nonneg.mpr hAv) hPv
        have hAE := mul_pos (lt_of_lt_of_le hα hAv) hε
        dsimp [B] at he
        nlinarith)
    exact abs_le.mpr ⟨by linarith, by linarith⟩
  have he : Tendsto (fun u : ℝ ↦ Real.exp (-α * u)) atTop (𝓝 0) := by
    have hh : Tendsto (fun u : ℝ ↦ α * u) atTop atTop :=
      Filter.Tendsto.const_mul_atTop hα tendsto_id
    simpa only [neg_mul] using Real.tendsto_exp_neg_atTop_nhds_zero.comp hh
  have hBlim : Tendsto B atTop (𝓝 (ε / 2)) := by
    simpa [B, P] using (he.const_mul (|w T| + 1)).const_add (ε / 2)
  obtain ⟨N, hN⟩ := eventually_atTop.mp
    (hBlim.eventually (gt_mem_nhds (by linarith : ε / 2 < ε)))
  refine ⟨T + max N 0, fun t ht ↦ ?_⟩
  have hu : 0 ≤ t - T := by linarith [le_max_right N (0 : ℝ)]
  have huN : N ≤ t - T := by linarith [le_max_left N (0 : ℝ)]
  have hh := (hbound (t - T) hu).trans_lt (hN (t - T) huN)
  simpa [W, Real.dist_eq, show T + (t - T) = t by ring] using hh

/-- Exact change of variable for a fast linear resource equation. -/
theorem tracking_residual_derivative (E lam : ℝ → ℝ) (a t dlam : ℝ)
    (hlam : lam t ≠ 0) (hE : HasDerivAt E (a - lam t * E t) t)
    (hdlam : HasDerivAt lam dlam t) :
    HasDerivAt (fun u ↦ lam u * E u - a)
      (-(lam t * (1 - dlam / (lam t) ^ 2)) * (lam t * E t - a) +
        a * lam t * (dlam / (lam t) ^ 2)) t := by
  convert (hdlam.mul hE).sub_const a using 1
  field_simp [hlam]
  ring

/-- Fast linear repair tracks its instantaneous equilibrium even without bounded coefficients. -/
theorem fast_linear_tracking (E lam dlam : ℝ → ℝ) (a lam₀ : ℝ) (hlam₀ : 0 < lam₀)
    (hlower : ∀ t, 0 < t → lam₀ ≤ lam t)
    (hE : ∀ t, 0 < t → HasDerivAt E (a - lam t * E t) t)
    (hlam : ∀ t, 0 < t → HasDerivAt lam (dlam t) t)
    (hslow : Tendsto (fun t ↦ dlam t / (lam t) ^ 2) atTop (𝓝 0)) :
    Tendsto (fun t ↦ lam t * E t) atTop (𝓝 a) := by
  let δ : ℝ → ℝ := fun t ↦ dlam t / (lam t) ^ 2
  let A : ℝ → ℝ := fun t ↦ lam t * (1 - δ t)
  let f : ℝ → ℝ := fun t ↦ a * lam t * δ t
  have hδ : Tendsto δ atTop (𝓝 0) := hslow
  have hδhalf : ∀ᶠ t in atTop, δ t < 1 / 2 :=
    hδ.eventually (gt_mem_nhds (by norm_num : (0 : ℝ) < 1 / 2))
  have hA : ∀ᶠ t in atTop, lam₀ / 2 ≤ A t := by
    filter_upwards [hδhalf, eventually_gt_atTop (0 : ℝ)] with t ht ht0
    have hl := hlower t ht0
    have hp : 0 ≤ lam t := by linarith
    have hh := mul_nonneg hp (show 0 ≤ 1 / 2 - δ t by linarith)
    dsimp [A]
    nlinarith
  have hratio : Tendsto (fun t ↦ f t / A t) atTop (𝓝 0) := by
    have hh : Tendsto (fun t ↦ a * δ t / (1 - δ t)) atTop (𝓝 0) := by
      simpa using (hδ.const_mul a).div (tendsto_const_nhds.sub hδ) (by norm_num)
    apply hh.congr'
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
    have hne : lam t ≠ 0 := (lt_of_lt_of_le hlam₀ (hlower t ht)).ne'
    dsimp [f, A]
    field_simp [hne]
  have hw : ∀ t, 0 < t → HasDerivAt (fun u ↦ lam u * E u - a)
      (-A t * (lam t * E t - a) + f t) t := by
    intro t ht
    exact tracking_residual_derivative E lam a t (dlam t)
      (lt_of_lt_of_le hlam₀ (hlower t ht)).ne' (hE t ht) (hlam t ht)
  have hdecay := decay_of_relative_forcing (fun t ↦ lam t * E t - a) A f
    (lam₀ / 2) (by linarith) hw hA hratio
  simpa using hdecay.add_const a

end GompertzTracking
