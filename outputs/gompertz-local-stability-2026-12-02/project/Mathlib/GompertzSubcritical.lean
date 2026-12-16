import Mathlib.GompertzGrowth

/-!
# Stable budget modes remain bounded under bounded forcing
-/

noncomputable section

open Set

namespace GompertzSubcritical

/-- A negative budget exponent prevents unbounded growth under bounded additive forcing. -/
theorem bounded_stable_forcing (y g : ℝ → ℝ) (b G : ℝ) (hb : b < 0) (hG : 0 ≤ G)
    (hy : ∀ t, 0 ≤ t → HasDerivWithinAt y (b * y t + g t) (Ici 0) t)
    (hg : ∀ t, 0 ≤ t → |g t| ≤ G) :
    ∀ t, 0 ≤ t → |y t| ≤ max |y 0| (G / (-b)) := by
  intro t ht
  let M := max |y 0| (G / (-b))
  have he0 : 0 ≤ Real.exp (b * t) := (Real.exp_pos _).le
  have he1 : Real.exp (b * t) ≤ 1 := Real.exp_le_one_iff.mpr (mul_nonpos_of_nonpos_of_nonneg hb.le ht)
  have hM0 : |y 0| ≤ M := le_max_left _ _
  have hMG : G / (-b) ≤ M := le_max_right _ _
  have hp := GompertzODE.scalar_comparison y (fun t ↦ b * y t + g t) b G t ht hy (by
    intro u hu
    have hh := (abs_le.mp (hg u hu)).2
    linarith)
  have hn := GompertzODE.scalar_comparison (fun u ↦ -y u)
    (fun u ↦ -(b * y u + g u)) b G t ht (fun u hu ↦ (hy u hu).neg) (by
      intro u hu
      have hh := (abs_le.mp (hg u hu)).1
      dsimp
      nlinarith)
  rw [gronwallBound_of_K_ne_0 hb.ne] at hp hn
  have hdiv : G / b = -(G / (-b)) := by ring
  rw [hdiv] at hp hn
  have ha := mul_nonneg (sub_nonneg.mpr (hMG)) (sub_nonneg.mpr he1)
  have hi := mul_nonneg (sub_nonneg.mpr hM0) he0
  have hy0a := (abs_le.mp hM0)
  have him := mul_le_mul_of_nonneg_right hy0a.1 he0
  have hip := mul_le_mul_of_nonneg_right hy0a.2 he0
  change |y t| ≤ M
  dsimp only at hp hn
  exact abs_le.mpr ⟨by nlinarith, by nlinarith⟩

/-- A bounded resource correction transfers stable budget boundedness to physical damage. -/
theorem stable_budget_damage_bound (x R g : ℝ → ℝ) (b G M c : ℝ)
    (hb : b < 0) (hG : 0 ≤ G) (hc : 0 < c)
    (hR : ∀ t, 0 ≤ t → R t ≤ M)
    (hy : ∀ t, 0 ≤ t → HasDerivWithinAt (fun u ↦ x u - R u / c)
      (b * (x t - R t / c) + g t) (Ici 0) t)
    (hg : ∀ t, 0 ≤ t → |g t| ≤ G) :
    ∀ t, 0 ≤ t → x t ≤ M / c + max |x 0 - R 0 / c| (G / (-b)) := by
  intro t ht
  have hh := bounded_stable_forcing (fun u ↦ x u - R u / c) g b G hb hG hy hg t ht
  have hd := div_le_div_of_nonneg_right (hR t ht) hc.le
  have hu := (abs_le.mp hh).2
  linarith

end GompertzSubcritical
