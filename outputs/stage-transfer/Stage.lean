import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Finset.Max
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Stage
open Finset
variable {ι : Type*} (I : Finset ι)

/-- One moment constraint. Nonnegativity on every singleton at zero
and every pair balancing opposite signs implies it for every mixture. -/
theorem two_point (p x y : ι → ℝ)
    (hp : ∀ i ∈ I, 0 ≤ p i) (hx : ∑ i ∈ I, p i * x i = 0)
    (single : ∀ i ∈ I, x i = 0 → 0 ≤ y i)
    (pair : ∀ i ∈ I, ∀ j ∈ I, x i < 0 → 0 < x j →
      x i * y j ≤ x j * y i) :
    0 ≤ ∑ i ∈ I, p i * y i := by
  classical
  by_cases h : (I.filter fun j => 0 < x j).Nonempty
  · obtain ⟨j,hj,hmin⟩ := exists_min_image _ (fun j => y j / x j) h
    obtain ⟨hj,hpos⟩ := mem_filter.mp hj
    have hl : ∀ i ∈ I, x i * (y j / x j) ≤ y i := by
      intro i hi
      rcases lt_trichotomy (x i) 0 with hn|hz|hu
      · rw [← mul_div_assoc, div_le_iff₀ hpos, mul_comm (y i)]
        exact pair i hi j hj hn hpos
      · simpa [hz] using single i hi hz
      · rw [mul_comm]
        exact (le_div_iff₀ hu).mp (hmin i (mem_filter.mpr ⟨hi,hu⟩))
    calc
      0 = (∑ i ∈ I, p i * x i) * (y j / x j) := by rw [hx,zero_mul]
      _ ≤ _ := by
        rw [sum_mul]
        exact sum_le_sum fun i hi => by rw [mul_assoc]; exact mul_le_mul_of_nonneg_left (hl i hi) (hp i hi)
  · have hn : ∀ i ∈ I, x i ≤ 0 := by
      intro i hi
      exact le_of_not_gt fun hpos => h ⟨i,mem_filter.mpr ⟨hi,hpos⟩⟩
    apply sum_nonneg
    intro i hi
    have hi0 : 0 ≤ p i * x i := by
      have hh := single_le_sum (f := fun k => -(p k * x k))
        (fun k hk => neg_nonneg.mpr (mul_nonpos_of_nonneg_of_nonpos (hp k hk) (hn k hk))) hi
      rw [sum_neg_distrib,hx] at hh
      linarith
    rcases (hp i hi).eq_or_lt with he|hg
    · rw [← he,zero_mul]
    · have hzero : x i = 0 := le_antisymm (hn i hi)
        (nonneg_of_mul_nonneg_right hi0 hg)
      exact mul_nonneg (hp i hi) (single i hi hzero)

/-- Apply the pair certificate to a survival-weighted risk at a fixed
initial mean m. Use y or its negative for lower or upper bounds. -/
theorem risk_bound (p d a e : ι → ℝ) (m L : ℝ)
    (hp : ∀ i ∈ I, 0 ≤ p i) (hn : ∑ i ∈ I, p i = 1)
    (hm : ∑ i ∈ I, p i * d i = m)
    (ha : 0 < ∑ i ∈ I, p i * a i)
    (hs : ∀ i ∈ I, d i - m = 0 → 0 ≤ a i * (e i - (m+L)))
    (hb : ∀ i ∈ I, ∀ j ∈ I, d i - m < 0 → 0 < d j - m →
       (d i - m) * (a j * (e j - (m+L))) ≤ (d j - m) * (a i * (e i - (m+L)))) :
    L ≤ (∑ i ∈ I, p i * (a i * e i)) / (∑ i ∈ I, p i * a i) - m := by
  have hx : ∑ i ∈ I, p i * (d i - m) = 0 := by
    simp only [mul_sub,sum_sub_distrib,← sum_mul,hm,hn,one_mul,sub_self]
  have h := two_point I p (fun i => d i - m) (fun i => a i * (e i - (m+L))) hp hx hs hb
  simp only [mul_sub,sum_sub_distrib,← mul_assoc,← sum_mul] at h
  rw [le_sub_iff_add_le, le_div_iff₀ ha]
  simp only [← mul_assoc]
  linarith

/-- If two pure starts and their equal mixture fit the same quadratic
survival power (constant annual hazard) within eps at year 2,
their first-year survivals cannot be far apart. -/
theorem gap (x z u v eps : ℝ) (h1 : x^2 - eps ≤ u)
    (h2 : z^2 - eps ≤ v) (h3 : (u+v)/2 ≤ ((x+z)/2)^2 + eps) :
    (x-z)^2 ≤ 8*eps := by nlinarith
#print axioms two_point
#print axioms risk_bound
#print axioms gap
end Stage
