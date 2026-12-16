import Mathlib.GompertzClippedExistence
import Mathlib.GompertzClippedBounds

/-!
# Existence on every finite forward window for inward repair fields
-/

noncomputable section

open Set
open scoped Topology

namespace GompertzForwardWindow

/-- Geometric field conditions on the nonnegative strip, independent of the truncation size. -/
structure InwardField (F : (ℝ × ℝ) → (ℝ × ℝ)) (s β M : ℝ) : Prop where
  damage : ∀ z, 0 ≤ z.1 → 0 ≤ z.2 → z.2 ≤ M → z.1 = 0 → 0 < (F z).1
  bottom : ∀ z, 0 ≤ z.1 → 0 ≤ z.2 → z.2 ≤ M → z.2 = 0 → 0 ≤ (F z).2
  top : ∀ z, 0 ≤ z.1 → 0 ≤ z.2 → z.2 ≤ M → z.2 = M → (F z).2 ≤ 0
  linear : ∀ z, 0 ≤ z.1 → 0 ≤ z.2 → z.2 ≤ M → (F z).1 ≤ s + β * z.1

/-- Original, untruncated solutions exist on arbitrarily long finite windows. -/
theorem exists_forward_window (F : (ℝ × ℝ) → (ℝ × ℝ)) (s β M : ℝ)
    (hF : LocallyLipschitz F) (hs : 0 < s) (hβ : 0 < β) (hM : 0 ≤ M)
    (hinward : InwardField F s β M) (z₀ : ℝ × ℝ)
    (hx0 : 0 ≤ z₀.1) (hR0 : 0 ≤ z₀.2) (hR0M : z₀.2 ≤ M)
    (T : ℝ) (hT : 0 < T) :
    ∃ γ : ℝ → ℝ × ℝ, γ 0 = z₀ ∧
      (∀ t ∈ Icc 0 T, HasDerivAt γ (F (γ t)) t) ∧
      ∀ t ∈ Icc 0 T, 0 ≤ (γ t).1 ∧ 0 ≤ (γ t).2 ∧ (γ t).2 ≤ M := by
  let A := z₀.1 + 1 + (z₀.1 + s / β) * Real.exp (β * T)
  have hA : 0 ≤ A := by dsimp [A]; positivity
  obtain ⟨γ, h0, hγ⟩ := GompertzClippedExistence.exists_clipped_solution F hF A M hA hM z₀
  have hb := GompertzClippedBounds.clipped_bounds F γ s β A M hβ.le hA hM
    (by simpa only [h0] using hx0) (by simpa only [h0] using hR0)
    (by simpa only [h0] using hR0M)
    (fun z hz ↦ hinward.damage z hz.1.1 hz.1.2 hz.2.2)
    (fun z hz ↦ hinward.bottom z hz.1.1 hz.1.2 hz.2.2)
    (fun z hz ↦ hinward.top z hz.1.1 hz.1.2 hz.2.2)
    (fun z hz ↦ hinward.linear z hz.1.1 hz.1.2 hz.2.2) hγ
  have hinside : ∀ t ∈ Icc 0 T, γ t ∈ Icc (0, 0) (A, M) := by
    intro t ht
    obtain ⟨hxp, hRp, hRM, hxB⟩ := hb t ht.1
    refine ⟨⟨hxp, hRp⟩, ?_, hRM⟩
    rw [h0, gronwallBound_of_K_ne_0 hβ.ne'] at hxB
    have hexp : Real.exp (β * t) ≤ Real.exp (β * T) :=
      Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left ht.2 hβ.le)
    have hcoef : 0 ≤ z₀.1 + s / β := by positivity
    have hh := mul_le_mul_of_nonneg_left hexp hcoef
    dsimp [A]
    nlinarith [div_pos hs hβ]
  refine ⟨γ, h0, ?_, fun t ht ↦ ⟨(hb t ht.1).1, (hb t ht.1).2.1, (hb t ht.1).2.2.1⟩⟩
  intro t ht
  have hh := hγ t
  rw [GompertzTruncation.clip_eq_self A M (γ t) (hinside t ht)] at hh
  exact hh

end GompertzForwardWindow
