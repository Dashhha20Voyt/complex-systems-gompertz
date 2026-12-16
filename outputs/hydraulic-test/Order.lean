import Mathlib.Data.Real.Basic
import Mathlib.Data.Finset.Max
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith

/-! Finite reserve order. No probability assumptions are needed here.
For a stratum with comparable exposure, z is reserve and p the true risk. -/
namespace ReserveOrder
open Finset
variable {ι : Type*}

theorem feasible [Fintype ι] (z p : ι → ℝ) (ε : ℝ) :
    (∃ g : ι → ℝ, (∀ i j, z i ≤ z j → g j ≤ g i) ∧
        ∀ i, p i - ε ≤ g i ∧ g i ≤ p i + ε) ↔
    (∀ i j, z i ≤ z j → p j - p i ≤ 2 * ε) := by
  classical
  constructor
  · rintro ⟨g, mono, err⟩ i j h
    linarith [(err i).2, (err j).1, mono i j h]
  · intro h
    let A := fun i => univ.filter (fun j => z i ≤ z j)
    have mem (i) : i ∈ A i := by simp [A]
    have ne (i) : (A i).Nonempty := ⟨i, mem i⟩
    let f := fun j => p j - ε
    refine ⟨fun i => (A i).sup' (ne i) f, ?_, ?_⟩
    · intro i j hij
      apply Finset.sup'_le
      intro k hk
      have hjk : z j ≤ z k := (mem_filter.mp hk).2
      exact Finset.le_sup' f (show k ∈ A i from
        mem_filter.mpr ⟨mem_univ _, hij.trans hjk⟩)
    · intro i
      refine ⟨Finset.le_sup' f (mem i), ?_⟩
      apply Finset.sup'_le
      intro j hj
      have t := h i j (mem_filter.mp hj).2
      dsimp [f]
      linarith

theorem weighted (s : Finset ι) (w young old : ι → ℝ) (ε : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hs : ∑ i ∈ s, w i = 1)
    (h : ∀ i ∈ s, old i - young i ≤ 2 * ε) :
    ∑ i ∈ s, w i * (old i - young i) ≤ 2 * ε := by
  calc
    _ ≤ ∑ i ∈ s, w i * (2 * ε) :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hw i hi)
    _ = _ := by rw [← sum_mul, hs, one_mul]

#print axioms feasible
#print axioms weighted
end ReserveOrder

