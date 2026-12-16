import Mathlib.GompertzNumericalCertificate

/-!
# The synthetic example is certified on the entire continuous age interval
-/

noncomputable section

open Set

namespace GompertzNumericalInterval

/-- The transient envelope decreases when its linear coefficient does not exceed its decay. -/
theorem transient_antitone (A b : ℝ) (hA : 0 ≤ A) (hb : 0 ≤ b) (hAb : A ≤ b) :
    AntitoneOn (fun t : ℝ ↦ (1 + A * t) * Real.exp (-b * t)) (Ici 0) := by
  let f : ℝ → ℝ := fun t ↦ -((1 + A * t) * Real.exp (-b * t))
  let d : ℝ → ℝ := fun t ↦ -(Real.exp (-b * t) * (A - b - A * b * t))
  have hf : ∀ t, 0 ≤ t → HasDerivWithinAt f (d t) (Ici 0) t := by
    intro t ht
    have hlin := ((hasDerivAt_id t).const_mul A).const_add 1
    have he := ((hasDerivAt_id t).const_mul (-b)).exp
    convert (hlin.mul he).neg.hasDerivWithinAt using 1
    dsimp [d]
    ring
  have hd : ∀ t, 0 ≤ t → 0 ≤ d t := by
    intro t ht
    have hp : 0 ≤ A * b * t := by positivity
    have he : A - b - A * b * t ≤ 0 := by linarith
    dsimp [d]
    exact neg_nonneg.mpr (mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos _).le he)
  have hm := GompertzUniversality.monotoneOn_of_nonnegative_derivative f d hf hd
  intro u hu v hv huv
  have hh := hm hu hv huv
  dsimp [f] at hh
  linarith

/-- Uniform transient and exposure bounds for every real age between six and twelve. -/
theorem continuous_interval_certificate (t : ℝ) (hlo : 6 ≤ t) (hhi : t ≤ 12) :
    (1 + (4 / 5 : ℝ) * (71 / 40) * t / (333 / 40)) * Real.exp (-(4 / 5) * t) ≤
        16653 / 1000000 ∧
    ((71 / 40 : ℝ) / (333 / 40)) * Real.exp (-(4 / 5) * t) ≤ 1755 / 1000000 ∧
    (1 / 100000 : ℝ) * ((459 / 40) / (4 / 5) * (Real.exp ((4 / 5) * t) - 1) +
      (71 / 40) * t) ≤ 21179 / 10000 := by
  obtain ⟨hη, hζ, hU⟩ := GompertzNumericalCertificate.endpoint_certificate
  have hm := transient_antitone ((4 / 5 : ℝ) * (71 / 40) / (333 / 40)) (4 / 5)
    (by norm_num) (by norm_num) (by norm_num)
  have hηt := hm (show (6 : ℝ) ∈ Ici 0 by norm_num) (show (0 : ℝ) ≤ t by linarith) hlo
  have hη₆ : (1 + (4 / 5 : ℝ) * (71 / 40) / (333 / 40) * 6) *
      Real.exp (-(4 / 5) * 6) ≤ 16653 / 1000000 := by
    norm_num [Real.exp_neg] at hη ⊢
    exact hη
  have hηall : (1 + (4 / 5 : ℝ) * (71 / 40) * t / (333 / 40)) *
      Real.exp (-(4 / 5) * t) ≤ 16653 / 1000000 := by
    convert hηt.trans hη₆ using 1 <;> ring
  have hζexp : Real.exp (-(4 / 5 : ℝ) * t) ≤ Real.exp (-(4 / 5) * 6) :=
    Real.exp_le_exp.mpr (by linarith)
  have hζt := mul_le_mul_of_nonneg_left hζexp
    (show (0 : ℝ) ≤ (71 / 40) / (333 / 40) by norm_num)
  have hζ₆ : ((71 / 40 : ℝ) / (333 / 40)) * Real.exp (-(4 / 5) * 6) ≤
      1755 / 1000000 := by
    norm_num [Real.exp_neg] at hζ ⊢
    exact hζ
  have hUexp : Real.exp ((4 / 5 : ℝ) * t) ≤ Real.exp (48 / 5) :=
    Real.exp_le_exp.mpr (by linarith)
  have hUt : (1 / 100000 : ℝ) * ((459 / 40) / (4 / 5) *
      (Real.exp ((4 / 5) * t) - 1) + (71 / 40) * t) ≤
      (1 / 100000 : ℝ) * ((459 / 40) / (4 / 5) *
        (Real.exp (48 / 5) - 1) + (71 / 40) * 12) := by
    linarith
  exact ⟨hηall, hζt.trans hζ₆, hUt.trans hU⟩

end GompertzNumericalInterval
