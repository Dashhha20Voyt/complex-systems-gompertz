import Mathlib.Analysis.ODE.PicardLindelof
import Mathlib.Analysis.ODE.Gronwall

/-!
# Global existence from bounded Lipschitz vector fields

This is the continuation primitive used for truncated repair fields. Existence is obtained
from Picard-Lindelöf on every bounded time interval and compatibility by ODE uniqueness.
-/

noncomputable section

open Set Metric Filter
open scoped Topology NNReal

namespace GompertzExistence

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]

/-- A globally bounded Lipschitz vector field has solutions on every prescribed time window. -/
theorem exists_on_window (F : E → E) (x₀ : E) (L K : ℝ≥0)
    (hF : LipschitzWith K F) (hbound : ∀ x, ‖F x‖ ≤ L) (T : ℝ) (hT : 0 < T) :
    ∃ γ : ℝ → E, γ 0 = x₀ ∧ ∀ t ∈ Ioo (-T) T, HasDerivAt γ (F (γ t)) t := by
  let t₀ : Icc (-T) T := ⟨0, by constructor <;> linarith⟩
  let a : ℝ≥0 := ⟨(L : ℝ) * T, mul_nonneg L.coe_nonneg hT.le⟩
  have hm : (L : ℝ) * max (T - (t₀ : ℝ)) ((t₀ : ℝ) - -T) ≤ a - (0 : ℝ≥0) := by
    simp [t₀, a]
  have hPL := IsPicardLindelof.of_time_independent (t₀ := t₀) (x₀ := x₀)
    (a := a) (r := 0) (L := L) (K := K) (fun x _ ↦ hbound x)
    hF.lipschitzOnWith hm
  obtain ⟨γ, h0, hγ⟩ := hPL.exists_eq_forall_mem_Icc_hasDerivWithinAt₀
  refine ⟨γ, h0, fun t ht ↦ ?_⟩
  exact (hγ t ⟨ht.1.le, ht.2.le⟩).hasDerivAt (Icc_mem_nhds ht.1 ht.2)

/-- Solutions on overlapping windows agree, by the Lipschitz uniqueness theorem. -/
theorem windows_compatible (F : E → E) (K : ℝ≥0) (hF : LipschitzWith K F)
    (γ₁ γ₂ : ℝ → E) (T₁ T₂ : ℝ) (hT₁ : 0 < T₁) (hT₂ : 0 < T₂)
    (h₁ : ∀ t ∈ Ioo (-T₁) T₁, HasDerivAt γ₁ (F (γ₁ t)) t)
    (h₂ : ∀ t ∈ Ioo (-T₂) T₂, HasDerivAt γ₂ (F (γ₂ t)) t)
    (h0 : γ₁ 0 = γ₂ 0) : EqOn γ₁ γ₂ (Ioo (-(min T₁ T₂)) (min T₁ T₂)) := by
  apply ODE_solution_unique_of_mem_Ioo
    (v := fun _ ↦ F) (s := fun _ ↦ univ) (K := K)
    (fun _ _ ↦ hF.lipschitzOnWith) (t₀ := 0)
    (show (0 : ℝ) ∈ Ioo (-(min T₁ T₂)) (min T₁ T₂) by
      constructor <;> linarith [lt_min hT₁ hT₂])
  · intro t ht
    exact ⟨h₁ t ⟨(neg_le_neg (min_le_left T₁ T₂)).trans_lt ht.1,
      lt_of_lt_of_le ht.2 (min_le_left T₁ T₂)⟩, mem_univ _⟩
  · intro t ht
    exact ⟨h₂ t ⟨(neg_le_neg (min_le_right T₁ T₂)).trans_lt ht.1,
      lt_of_lt_of_le ht.2 (min_le_right T₁ T₂)⟩, mem_univ _⟩
  · exact h0

/-- Full global existence for bounded Lipschitz fields, with no supplied trajectory. -/
theorem exists_global_of_bounded_lipschitz (F : E → E) (x₀ : E) (L K : ℝ≥0)
    (hF : LipschitzWith K F) (hbound : ∀ x, ‖F x‖ ≤ L) :
    ∃ γ : ℝ → E, γ 0 = x₀ ∧ ∀ t, HasDerivAt γ (F (γ t)) t := by
  classical
  choose γ hγ0 hγ using exists_on_window F x₀ L K hF hbound
  let curve : ℝ → E := fun t ↦ γ (|t| + 1) (by linarith [abs_nonneg t]) t
  have heq : ∀ T (hT : 0 < T), EqOn curve (γ T hT) (Ioo (-T) T) := by
    intro T hT t ht
    apply windows_compatible F K hF
      (γ (|t| + 1) (by linarith [abs_nonneg t])) (γ T hT)
      (|t| + 1) T (by linarith [abs_nonneg t]) hT
      (hγ _ _) (hγ T hT) (by rw [hγ0, hγ0])
    have hself : |t| < |t| + 1 := by linarith
    have hother : |t| < T := abs_lt.mpr ht
    exact abs_lt.mp (lt_min hself hother)
  refine ⟨curve, ?_, ?_⟩
  · dsimp [curve]
    exact hγ0 _ _
  · intro t
    let T := |t| + 1
    have hT : 0 < T := by dsimp [T]; linarith [abs_nonneg t]
    have ht : t ∈ Ioo (-T) T := abs_lt.mp (by dsimp [T]; linarith)
    have hloc : curve =ᶠ[𝓝 t] γ T hT :=
      Filter.mem_of_superset (Ioo_mem_nhds ht.1 ht.2) (fun u hu ↦ heq T hT hu)
    have hd := (hγ T hT t ht).congr_of_eventuallyEq hloc
    rw [← heq T hT ht] at hd
    exact hd

end GompertzExistence
