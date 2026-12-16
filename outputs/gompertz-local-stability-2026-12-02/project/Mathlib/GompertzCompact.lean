import Mathlib.Analysis.ODE.PicardLindelof
import Mathlib.Topology.MetricSpace.Lipschitz

/-!
# Uniform Lipschitz bounds on compact state regions

Local Lipschitz continuity is converted into one Lipschitz constant on a compact
state region. This is used to construct bounded truncations without assuming a
globally Lipschitz damage-repair field.
-/

noncomputable section

open Set Metric
open scoped Topology BigOperators NNReal

namespace GompertzCompact

variable {X Y : Type*} [PseudoMetricSpace X] [NormedAddCommGroup Y]

/-- Compactness turns local Lipschitz estimates and a uniform image bound into one estimate. -/
theorem compact_lipschitz_of_local [CompactSpace X] (f : X → Y) (M : ℝ) (hM : 0 ≤ M)
    (hf : LocallyLipschitz f) (hbound : ∀ x, ‖f x‖ ≤ M) :
    ∃ K : ℝ≥0, LipschitzWith K f := by
  classical
  choose K U hU hLip using hf
  obtain ⟨s, hs⟩ := isCompact_univ.elim_finite_subcover
    (fun x ↦ interior (U x)) (fun _ ↦ isOpen_interior) (by
      intro x _
      exact mem_iUnion.mpr ⟨x, mem_interior_iff_mem_nhds.mpr (hU x)⟩)
  let V : s → Set X := fun i ↦ interior (U i)
  have hcover : (univ : Set X) ⊆ ⋃ i, V i := by
    intro x hx
    obtain ⟨i, hi, hxi⟩ := mem_iUnion₂.mp (hs hx)
    exact mem_iUnion.mpr ⟨⟨i, hi⟩, hxi⟩
  obtain ⟨δ, hδ, hballs⟩ := lebesgue_number_lemma_of_metric isCompact_univ
    (fun i : s ↦ isOpen_interior (s := U i)) hcover
  let Ksum : ℝ≥0 := ∑ i ∈ s, K i
  let L : ℝ≥0 := ⟨(Ksum : ℝ) + 2 * M / δ, by positivity⟩
  refine ⟨L, LipschitzWith.of_dist_le_mul fun x y ↦ ?_⟩
  by_cases hnear : dist x y < δ
  · obtain ⟨i, hi⟩ := hballs x (mem_univ x)
    have hx : x ∈ U i := interior_subset (hi (mem_ball_self hδ))
    have hy : y ∈ U i := interior_subset (hi (by simpa [dist_comm] using hnear))
    have hh := (lipschitzOnWith_iff_dist_le_mul.mp (hLip i)) x hx y hy
    have hKi : K i ≤ Ksum := Finset.single_le_sum (fun j _ ↦ zero_le (K j)) i.2
    have hKr : (K i : ℝ) ≤ L := by
      have hreal : (K i : ℝ) ≤ Ksum := by exact_mod_cast hKi
      dsimp [L]
      linarith [div_nonneg (by positivity : 0 ≤ 2 * M) hδ.le]
    exact hh.trans (mul_le_mul_of_nonneg_right hKr dist_nonneg)
  · have hd : δ ≤ dist x y := le_of_not_gt hnear
    have hnorm : dist (f x) (f y) ≤ 2 * M := by
      calc
        _ = ‖f x - f y‖ := dist_eq_norm _ _
        _ ≤ ‖f x‖ + ‖f y‖ := norm_sub_le _ _
        _ ≤ 2 * M := by linarith [hbound x, hbound y]
    have hfrac : 2 * M ≤ (2 * M / δ) * dist x y := by
      have hh := mul_le_mul_of_nonneg_left hd (div_nonneg (by positivity : 0 ≤ 2 * M) hδ.le)
      simpa only [div_mul_cancel₀ _ hδ.ne'] using hh
    have hcoef : 2 * M / δ ≤ (L : ℝ) := by
      dsimp [L]
      exact le_add_of_nonneg_left Ksum.coe_nonneg
    exact hnorm.trans (hfrac.trans (mul_le_mul_of_nonneg_right hcoef dist_nonneg))

/-- Restricting to a compact subset gives a Lipschitz estimate on that subset. -/
theorem lipschitz_on_compact (f : X → Y) (S : Set X) (hS : IsCompact S) (M : ℝ)
    (hM : 0 ≤ M) (hf : LocallyLipschitzOn S f) (hbound : ∀ x ∈ S, ‖f x‖ ≤ M) :
    ∃ K : ℝ≥0, LipschitzOnWith K f S := by
  have : CompactSpace S := isCompact_iff_compactSpace.mp hS
  obtain ⟨K, hK⟩ := compact_lipschitz_of_local (S.restrict f) M hM hf.restrict
    (fun x ↦ hbound x x.2)
  exact ⟨K, lipschitzOnWith_iff_restrict.mpr hK⟩

end GompertzCompact
