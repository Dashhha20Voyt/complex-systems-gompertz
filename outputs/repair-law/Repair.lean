import Mathlib.Data.Real.Basic
import Mathlib.Data.Finset.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite cut combinatorics and algebra for the first-failure bounds.
The stochastic comparison, semigroup estimates and limits are in the report. -/
namespace Repair
open Finset
variable {α : Type*} [DecidableEq α]

/-- A bad configuration contains an entire minimal cut. -/
def Bad (F : Finset (Finset α)) (X : Finset α) := ∃ C ∈ F, C ⊆ X

/-- Which single faults are lethal given the current set of faults? -/
theorem pivotal {F : Finset (Finset α)} {X : Finset α} (live : ¬ Bad F X) (i : α) :
    Bad F (insert i X) ↔ ∃ C ∈ F, i ∈ C ∧ C.erase i ⊆ X := by
  constructor
  · rintro ⟨C,hC,h⟩
    refine ⟨C,hC,?_,subset_insert_iff.mp h⟩
    by_contra hn
    exact live ⟨C,hC,(subset_insert_iff_of_notMem hn).mp h⟩
  · rintro ⟨C,hC,_,h⟩
    exact ⟨C,hC,subset_insert_iff.mpr h⟩

/-- Deleting a marked member from a minimal cut gives a live state. -/
theorem precursor {F : Finset (Finset α)}
    (anti : ∀ D ∈ F, ∀ C ∈ F, D ⊆ C → D = C)
    {C : Finset α} (hc : C ∈ F) {i : α} (hi : i ∈ C) :
    ¬ Bad F (C.erase i) ∧ Bad F (insert i (C.erase i)) := by
  constructor
  · rintro ⟨D,hd,h⟩
    have e := anti D hd C hc (fun _ hx => erase_subset i C (h hx))
    subst D
    exact notMem_erase i C (h hi)
  · rw [insert_erase hi]
    exact ⟨C,hc,fun _ h => h⟩

/-- Distinct cuts ending with the same marked fault have distinct precursors. -/
theorem no_double_count {C D : Finset α} {i : α} (h : i ∈ C) (k : i ∈ D)
    (e : C.erase i = D.erase i) : C = D := by
  calc
    C = insert i (C.erase i) := (insert_erase h).symm
    _ = insert i (D.erase i) := congrArg (insert i) e
    _ = D := insert_erase k

/-- Correlation induction step for two ordered slices. -/
theorem association_step (p a b c d u v : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1)
    (hab : a ≤ b) (hcd : c ≤ d) (hu : a*c ≤ u) (hv : b*d ≤ v) :
    ((1-p)*a+p*b)*((1-p)*c+p*d) ≤ (1-p)*u+p*v := by
  have t := mul_nonneg (mul_nonneg hp (sub_nonneg.mpr hp'))
    (mul_nonneg (sub_nonneg.mpr hab) (sub_nonneg.mpr hcd))
  linarith [mul_nonneg (sub_nonneg.mpr hp') (sub_nonneg.mpr hu),
    mul_nonneg hp (sub_nonneg.mpr hv)]

/-- Contraction of a bounded test function for a coupled pair of laws. -/
theorem coupling_bound {ι : Type*} (I : Finset ι) (w f g mismatch : ι → ℝ)
    (K : ℝ) (hw : ∀ i ∈ I, 0 ≤ w i)
    (hf : ∀ i ∈ I, f i - g i ≤ K * mismatch i) :
    (∑ i ∈ I, w i * f i) - (∑ i ∈ I, w i * g i) ≤
       K * ∑ i ∈ I, w i * mismatch i := by
  rw [← sum_sub_distrib,mul_sum]
  apply sum_le_sum
  intro i hi
  rw [← mul_sub,mul_left_comm K]
  exact mul_le_mul_of_nonneg_left (hf i hi) (hw i hi)

/-- Transfer the combinatorial lower bound to the conditional intensity. -/
theorem lower (h free B L cost factor : ℝ) (hL : factor * B ≤ L)
    (hf : L ≤ free) (he : free - h ≤ cost * B) :
    (factor - cost) * B ≤ h := by linarith

/-- A lower envelope after the transient bounds any later risk ratio. -/
theorem bulk (ha hb B c : ℝ) (hc : 0 < c)
    (ha' : c * B ≤ ha) (hb' : hb ≤ B) :
    c * hb ≤ ha := (mul_le_mul_of_nonneg_left hb' hc.le).trans ha'

/-- A model with multiplicative fitting factor F and rise R cannot
grow by more than F squared divided by the certified floor c. -/
theorem growth_cap (ha hb base R F c : ℝ)
    (hb0 : 0 < base) (hf : 0 ≤ F) (hc : 0 ≤ c)
    (h : c*hb ≤ ha) (left : ha ≤ F*base) (right : R*base ≤ F*hb) :
    c*R ≤ F^2 := by
  apply le_of_mul_le_mul_right _ hb0
  linarith [mul_le_mul_of_nonneg_left right hc,
    mul_le_mul_of_nonneg_left h hf, mul_le_mul_of_nonneg_left left hf]

/-- The parallel block has stationary fault probability p and instantaneous
unrestricted flux (1-q) B. Convert a variation estimate into a relative one. -/
theorem relative_block (p q B h J : ℝ) (hp : p < 1) (hq : q ≤ p)
    (hb : 0 ≤ B) (hj : 0 ≤ J)
    (e : |h - (1-q)*B| ≤ J*B) :
    (1-p)*|h - (1-q)*B| ≤ J*((1-q)*B) := by
  have h₁ := mul_le_mul_of_nonneg_left e (sub_nonneg.mpr hp.le)
  have h₂ := mul_nonneg (sub_nonneg.mpr hq) (mul_nonneg hj hb)
  linarith

/-- Local change in the power base. z = exp(-t), w = exp(-x/b),
and b is the local log slope of the power of order m. -/
theorem tangent_identity (m b z w : ℝ) (h : b*(1-z) = m*z) :
    m*(1-z*w) = (1-z)*(m+b*(1-w)) := by
  linarith [congrArg (fun v : ℝ => v*w) h]

#print axioms relative_block
#print axioms tangent_identity

#print axioms pivotal
#print axioms precursor
#print axioms no_double_count
#print axioms association_step
#print axioms coupling_bound
#print axioms lower
#print axioms bulk
#print axioms growth_cap
end Repair
