import Mathlib.GompertzTruncation
import Mathlib.GompertzWeakBarrier

/-!
# Uniform forward bounds for clipped damage-repair fields
-/

noncomputable section

open Set

namespace GompertzClippedBounds

/-- Inward boundary signs and a linear damage bound control every clipped trajectory. -/
theorem clipped_bounds (F : (ℝ × ℝ) → (ℝ × ℝ)) (γ : ℝ → ℝ × ℝ)
    (s β A M : ℝ) (hβ : 0 ≤ β) (hA : 0 ≤ A) (hM : 0 ≤ M)
    (hx0 : 0 ≤ (γ 0).1) (hR0 : 0 ≤ (γ 0).2) (hR0M : (γ 0).2 ≤ M)
    (hdamage : ∀ z ∈ Icc (0, 0) (A, M), z.1 = 0 → 0 < (F z).1)
    (hbottom : ∀ z ∈ Icc (0, 0) (A, M), z.2 = 0 → 0 ≤ (F z).2)
    (htop : ∀ z ∈ Icc (0, 0) (A, M), z.2 = M → (F z).2 ≤ 0)
    (hlinear : ∀ z ∈ Icc (0, 0) (A, M), (F z).1 ≤ s + β * z.1)
    (hγ : ∀ t, HasDerivAt γ (F (GompertzTruncation.clip A M (γ t))) t) :
    ∀ t, 0 ≤ t → 0 ≤ (γ t).1 ∧ 0 ≤ (γ t).2 ∧ (γ t).2 ≤ M ∧
      (γ t).1 ≤ gronwallBound (γ 0).1 β s t := by
  let x : ℝ → ℝ := fun t ↦ (γ t).1
  let R : ℝ → ℝ := fun t ↦ (γ t).2
  let d : ℝ → ℝ := fun t ↦ (F (GompertzTruncation.clip A M (γ t))).1
  let e : ℝ → ℝ := fun t ↦ (F (GompertzTruncation.clip A M (γ t))).2
  have hx : ∀ t, 0 ≤ t → HasDerivWithinAt x (d t) (Ici 0) t :=
    fun t _ ↦ by simpa using (HasFDerivAt.hasDerivAt (hγ t).fst).hasDerivWithinAt
  have hR : ∀ t, 0 ≤ t → HasDerivWithinAt R (e t) (Ici 0) t :=
    fun t _ ↦ by simpa using (HasFDerivAt.hasDerivAt (hγ t).snd).hasDerivWithinAt
  have hmem : ∀ t, GompertzTruncation.clip A M (γ t) ∈ Icc (0, 0) (A, M) :=
    fun t ↦ GompertzTruncation.clip_mem A M hA hM (γ t)
  have hxpos : ∀ t, 0 ≤ t → 0 ≤ x t := by
    intro t ht
    have hh := GompertzODE.upper_barrier (fun u ↦ -x u) (fun u ↦ -d u) 0 t ht
      (by dsimp [x]; linarith) (fun u hu ↦ (hx u hu).neg) (by
        intro u hu he
        have hxu : (γ u).1 = 0 := by dsimp [x] at he; linarith
        have hcl : (GompertzTruncation.clip A M (γ u)).1 = 0 := by
          simp only [GompertzTruncation.clip, hxu, min_eq_left hA, max_self]
        exact neg_neg_of_pos (hdamage _ (hmem u) hcl))
    linarith
  have hRpos : ∀ t, 0 ≤ t → 0 ≤ R t := by
    apply GompertzWeakBarrier.nonnegative_of_inward_outside R e hR0 hR
    intro t ht hRt
    have hcl : (GompertzTruncation.clip A M (γ t)).2 = 0 := by
      exact max_eq_left ((min_le_left _ _).trans hRt)
    exact hbottom _ (hmem t) hcl
  have hRupper : ∀ t, 0 ≤ t → R t ≤ M := by
    have hh := GompertzWeakBarrier.nonnegative_of_inward_outside
      (fun t ↦ M - R t) (fun t ↦ -e t) (by dsimp [R]; linarith)
      (fun t ht ↦ by simpa using (hR t ht).const_sub M) (by
        intro t ht hRt
        have hRge : M ≤ (γ t).2 := by dsimp [R] at hRt; linarith
        have hcl : (GompertzTruncation.clip A M (γ t)).2 = M := by
          exact (congrArg (max 0) (min_eq_right hRge)).trans (max_eq_right hM)
        exact neg_nonneg.mpr (htop _ (hmem t) hcl))
    intro t ht
    have hv := hh t ht
    linarith
  intro t ht
  refine ⟨hxpos t ht, hRpos t ht, hRupper t ht, ?_⟩
  apply GompertzODE.scalar_comparison x d β s t ht hx
  intro u hu
  have hh := hlinear _ (hmem u)
  have hcl : (GompertzTruncation.clip A M (γ u)).1 ≤ x u :=
    max_le (hxpos u hu) (min_le_left _ _)
  have hm := mul_le_mul_of_nonneg_left hcl hβ
  dsimp [d]
  linarith

end GompertzClippedBounds
