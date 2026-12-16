import Mathlib.GompertzTruncation
import Mathlib.GompertzWeakBarrier

/-!
# Global solutions for clipped locally Lipschitz fields
-/

noncomputable section

open Set Metric Filter
open scoped Topology NNReal

namespace GompertzClippedExistence

/-- Compactness supplies a bound and a uniform Lipschitz constant for any clipped field. -/
theorem clipped_field_bounded_lipschitz (F : (ℝ × ℝ) → (ℝ × ℝ))
    (hF : LocallyLipschitz F) (A B : ℝ) (hA : 0 ≤ A) (hB : 0 ≤ B) :
    ∃ L K : ℝ≥0, LipschitzWith K (fun z ↦ F (GompertzTruncation.clip A B z)) ∧
      ∀ z, ‖F (GompertzTruncation.clip A B z)‖ ≤ L := by
  let S : Set (ℝ × ℝ) := Icc (0, 0) (A, B)
  have hS : IsCompact S := isCompact_Icc
  obtain ⟨H, hH⟩ := hS.bddAbove_image hF.continuous.norm.continuousOn
  let L : ℝ≥0 := ⟨max H 0, le_max_right _ _⟩
  have hb : ∀ z ∈ S, ‖F z‖ ≤ L := by
    intro z hz
    exact (hH ⟨z, hz, rfl⟩).trans (le_max_left _ _)
  obtain ⟨K, hK⟩ := GompertzCompact.lipschitz_on_compact F S hS L L.coe_nonneg
    hF.locallyLipschitzOn hb
  refine ⟨L, K, ?_, fun z ↦ hb _ (GompertzTruncation.clip_mem A B hA hB z)⟩
  apply LipschitzWith.of_dist_le_mul
  intro z w
  have hh := hK.dist_le_mul _ (GompertzTruncation.clip_mem A B hA hB z)
    _ (GompertzTruncation.clip_mem A B hA hB w)
  exact hh.trans (by
    simpa only [NNReal.coe_one, one_mul] using mul_le_mul_of_nonneg_left
      ((GompertzTruncation.clip_lipschitz A B).dist_le_mul z w) K.coe_nonneg)

/-- No trajectory is assumed: the clipped field has a global solution. -/
theorem exists_clipped_solution (F : (ℝ × ℝ) → (ℝ × ℝ))
    (hF : LocallyLipschitz F) (A B : ℝ) (hA : 0 ≤ A) (hB : 0 ≤ B) (z₀ : ℝ × ℝ) :
    ∃ γ : ℝ → ℝ × ℝ, γ 0 = z₀ ∧ ∀ t, HasDerivAt γ
      (F (GompertzTruncation.clip A B (γ t))) t := by
  obtain ⟨L, K, hLip, hb⟩ := clipped_field_bounded_lipschitz F hF A B hA hB
  exact GompertzExistence.exists_global_of_bounded_lipschitz
    (fun z ↦ F (GompertzTruncation.clip A B z)) z₀ L K hLip hb

end GompertzClippedExistence
