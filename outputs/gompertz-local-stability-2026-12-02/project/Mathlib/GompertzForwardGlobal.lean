import Mathlib.GompertzForwardWindow

/-!
# Global forward existence and uniqueness for locally Lipschitz inward fields

Arbitrarily long finite-window solutions are glued by local Lipschitz uniqueness.
The original unbounded field is used in the resulting differential equation.
-/

noncomputable section

open Set Filter
open scoped Topology NNReal

namespace GompertzForwardGlobal

/-- Locally Lipschitz fields give uniqueness on a compact forward time interval. -/
theorem local_unique_Icc (F : (ℝ × ℝ) → (ℝ × ℝ)) (hF : LocallyLipschitz F)
    (f g : ℝ → ℝ × ℝ) (T : ℝ)
    (hf : ∀ t ∈ Icc 0 T, HasDerivAt f (F (f t)) t)
    (hg : ∀ t ∈ Icc 0 T, HasDerivAt g (F (g t)) t)
    (h0 : f 0 = g 0) : EqOn f g (Icc 0 T) := by
  let S := (f '' Icc 0 T) ∪ (g '' Icc 0 T)
  have hfc : ContinuousOn f (Icc 0 T) := fun t ht ↦ (hf t ht).continuousAt.continuousWithinAt
  have hgc : ContinuousOn g (Icc 0 T) := fun t ht ↦ (hg t ht).continuousAt.continuousWithinAt
  have hS : IsCompact S := (isCompact_Icc.image_of_continuousOn hfc).union
    (isCompact_Icc.image_of_continuousOn hgc)
  obtain ⟨H, hH⟩ := hS.bddAbove_image hF.continuous.norm.continuousOn
  have hb : ∀ z ∈ S, ‖F z‖ ≤ max H 0 := by
    intro z hz
    exact (hH ⟨z, hz, rfl⟩).trans (le_max_left _ _)
  obtain ⟨K, hK⟩ := GompertzCompact.lipschitz_on_compact F S hS (max H 0)
    (le_max_right _ _) hF.locallyLipschitzOn hb
  apply ODE_solution_unique_of_mem_Icc_right (v := fun _ ↦ F) (s := fun _ ↦ S)
    (K := K) (fun _ _ ↦ hK) hfc ?_ ?_ hgc ?_ ?_ h0
  · intro t ht
    exact (hf t ⟨ht.1, ht.2.le⟩).hasDerivWithinAt
  · intro t ht
    exact Or.inl ⟨t, ⟨ht.1, ht.2.le⟩, rfl⟩
  · intro t ht
    exact (hg t ⟨ht.1, ht.2.le⟩).hasDerivWithinAt
  · intro t ht
    exact Or.inr ⟨t, ⟨ht.1, ht.2.le⟩, rfl⟩

/-- Full global forward existence for the original locally Lipschitz field. -/
theorem exists_forward_global (F : (ℝ × ℝ) → (ℝ × ℝ)) (s β M : ℝ)
    (hF : LocallyLipschitz F) (hs : 0 < s) (hβ : 0 < β) (hM : 0 ≤ M)
    (hinward : GompertzForwardWindow.InwardField F s β M) (z₀ : ℝ × ℝ)
    (hx0 : 0 ≤ z₀.1) (hR0 : 0 ≤ z₀.2) (hR0M : z₀.2 ≤ M) :
    ∃ γ : ℝ → ℝ × ℝ, γ 0 = z₀ ∧
      (∀ t, 0 ≤ t → HasDerivWithinAt γ (F (γ t)) (Ici 0) t) ∧
      ∀ t, 0 ≤ t → 0 ≤ (γ t).1 ∧ 0 ≤ (γ t).2 ∧ (γ t).2 ≤ M := by
  classical
  choose γ h0 hD hB using GompertzForwardWindow.exists_forward_window F s β M
    hF hs hβ hM hinward z₀ hx0 hR0 hR0M
  let curve : ℝ → ℝ × ℝ := fun t ↦ γ (|t| + 1) (by linarith [abs_nonneg t]) t
  have heq : ∀ T (hT : 0 < T), EqOn curve (γ T hT) (Icc 0 T) := by
    intro T hT t ht
    have hself : t ≤ |t| + 1 := by linarith [le_abs_self t]
    apply local_unique_Icc F hF
      (γ (|t| + 1) (by linarith [abs_nonneg t])) (γ T hT) t ?_ ?_
      (by rw [h0, h0]) ⟨ht.1, le_rfl⟩
    · intro u hu
      exact hD _ _ u ⟨hu.1, hu.2.trans hself⟩
    · intro u hu
      exact hD T hT u ⟨hu.1, hu.2.trans ht.2⟩
  refine ⟨curve, ?_, ?_, ?_⟩
  · dsimp [curve]
    exact h0 _ _
  · intro t ht
    let T := t + 1
    have hT : 0 < T := by dsimp [T]; linarith
    have htT : t ∈ Icc 0 T := ⟨ht, by dsimp [T]; linarith⟩
    have hloc : curve =ᶠ[𝓝[Ici 0] t] γ T hT := by
      filter_upwards [self_mem_nhdsWithin,
        mem_nhdsWithin_of_mem_nhds (Iio_mem_nhds (by dsimp [T]; linarith : t < T))]
        with u hu huT
      exact heq T hT ⟨hu, huT.le⟩
    have hd := (hD T hT t htT).hasDerivWithinAt.congr_of_eventuallyEq hloc (heq T hT htT)
    rw [← heq T hT htT] at hd
    exact hd
  · intro t ht
    let T := t + 1
    have hT : 0 < T := by dsimp [T]; linarith
    have htT : t ∈ Icc 0 T := ⟨ht, by dsimp [T]; linarith⟩
    rw [heq T hT htT]
    exact hB T hT t htT

end GompertzForwardGlobal
