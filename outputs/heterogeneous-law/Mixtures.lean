import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-! Finite algebraic steps. See the accompanying report for probability, integration,
asymptotics and the independent rational verifier for tabular data. -/
namespace Mixtures
open Finset
variable {ι : Type*} (F : Finset ι)

/-- Truncating a local weight before averaging. A random variable on [0,s]
has E[min(1,X)] >= min(1,s) E[X]/s. -/
theorem trunc (s x : ℝ) (hx : 0 ≤ x) (le : x ≤ s) :
    min 1 s * x ≤ s * min 1 x := by
  rcases le_total s 1 with h|h
  · rw [min_eq_right h, min_eq_right (le.trans h)]
  · rw [min_eq_left h, one_mul]
    rcases le_total x 1 with k|k
    · rw [min_eq_right k]
      nlinarith
    · simpa [min_eq_left k] using le

/-- Distinct weights on competing completions. -/
theorem duplicate (s : ℕ) :
    2 * (s - (if 0 < s then 1 else 0)) ≥ (if 2 ≤ s then s else 0) := by
  split_ifs <;> omega

/-- Quadratic form contributed by one exponential atom sampled on a grid. -/
theorem atom (v : ℕ → ℝ) (I : Finset ℕ) (u z : ℝ) (hu : 0 ≤ u) :
    0 ≤ ∑ i ∈ I, ∑ j ∈ I, v i*v j*(u*z^(i+j)) := by
  have eqn : (∑ i ∈ I, ∑ j ∈ I, v i*v j*(u*z^(i+j))) =
      u*(∑ i ∈ I, v i*z^i)^2 := by
    rw [sq, Finset.sum_mul, Finset.mul_sum]
    apply sum_congr rfl
    intro i _
    rw [Finset.mul_sum, Finset.mul_sum]
    apply sum_congr rfl
    intro j _
    rw [pow_add]
    ring
  rw [eqn]
  exact mul_nonneg hu (sq_nonneg _)

/-- Box separation test after grouping positive and negative coefficients. -/
theorem separation (a b p n k : ℝ) (hk : 0 < k)
    (psd : n ≤ p) (pos : p ≤ k*a) (neg : b ≤ k*n) : b ≤ k^2*a := by
  calc b ≤ k*n := neg
       _ ≤ k*(k*a) := mul_le_mul_of_nonneg_left (psd.trans pos) hk.le
       _ = _ := by ring

/-- Finite weighted variance identity used in the slope criterion. -/
theorem variance (w b : ι → ℝ) (norm : ∑ i ∈ F, w i = 1)
    (m : ℝ) (mean : ∑ i ∈ F, w i*b i = m) :
    ∑ i ∈ F, w i*(b i-m)^2 = (∑ i ∈ F, w i*b i^2)-m^2 := by
  calc
    _ = ∑ i ∈ F, (w i*b i^2 - (w i*b i)*(2*m) + w i*m^2) := by
      apply sum_congr rfl
      intro i _
      ring
    _ = _ := by
      rw [sum_add_distrib, sum_sub_distrib, ← sum_mul, ← sum_mul, norm, mean]
      ring

/-- The arithmetic bound underlying Kantorovich's inequality. -/
theorem chord (l u x : ℝ) (hl : 0 < l) (a : l ≤ x) (b : x ≤ u) :
    x + l*u/x ≤ l+u := by
  have hx := lt_of_lt_of_le hl a
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr a) (sub_nonneg.mpr b)]

/-- Bounds the product of means of forward and backward ratios.
The y contribution of each positive component is at most 1/x. -/
theorem spread (w x y : ι → ℝ) (l u : ℝ) (hl : 0 < l) (hu : 0 < u)
    (norm : ∑ i ∈ F, w i = 1)
    (hw : ∀ i ∈ F, 0 ≤ w i)
    (lo : ∀ i ∈ F, l ≤ x i) (hi : ∀ i ∈ F, x i ≤ u)
    (hy : ∀ i ∈ F, y i ≤ 1 / x i) (yn : ∀ i ∈ F, 0 ≤ y i) :
    4*l*u*(∑ i ∈ F, w i*x i)*(∑ i ∈ F, w i*y i) ≤ (l+u)^2 := by
  have z : (∑ i ∈ F, w i*x i) + l*u*(∑ i ∈ F, w i*y i) ≤ l+u := by
    rw [mul_sum, ← sum_add_distrib]
    calc
      _ ≤ ∑ i ∈ F, w i*(l+u) := by
        apply sum_le_sum
        intro i fi
        have h := mul_le_mul_of_nonneg_left (hy i fi) (mul_pos hl hu).le
        have c := chord l u (x i) hl (lo i fi) (hi i fi)
        rw [mul_one_div] at h
        have r := mul_le_mul_of_nonneg_left
          (show x i+l*u*y i ≤ l+u from by linarith) (hw i fi)
        linarith
      _ = _ := by rw [← sum_mul, norm, one_mul]
  have xn : 0 ≤ ∑ i ∈ F, w i*x i := sum_nonneg fun i h =>
    mul_nonneg (hw i h) (hl.le.trans (lo i h))
  have yy : 0 ≤ ∑ i ∈ F, w i*y i := sum_nonneg fun i h =>
    mul_nonneg (hw i h) (yn i h)
  have nn := add_nonneg xn (mul_nonneg (mul_pos hl hu).le yy)
  have sqle := mul_le_mul z z nn (add_pos hl hu).le
  nlinarith [sq_nonneg ((∑ i ∈ F, w i*x i) - l*u*(∑ i ∈ F, w i*y i))]
/-- The explicit five-age witness applied to a geometric progression. -/
theorem five (z : ℝ) :
    0 ≤ 36 - 408*z + 1492*z^2 - 1904*z^3 + 784*z^4 := by
  have h : 36 - 408*z + 1492*z^2 - 1904*z^3 + 784*z^4 =
      (6 - 34*z + 28*z^2)^2 := by ring
  rw [h]
  exact sq_nonneg _

def lowerLog (q : ℚ) := q + q^2/2
def upperLog (q : ℚ) := q + q^2/(2*(1-q))
/-- SSA 2022 male ages 30,40,50,60,70. Half-unit rounding in the
most favourable direction for the model. The link to the annual hazards
and to log bounds is proved in the report. -/
theorem exclude_six :
    (1.02:ℚ)^2*(36*upperLog 0.0023325/30^5 +
      1492*upperLog 0.0056665/50^5 + 784*upperLog 0.0248285/70^5) <
    408*lowerLog 0.0033525/40^5 + 1904*lowerLog 0.0124575/60^5 := by
  norm_num [lowerLog,upperLog]
end Mixtures
#print axioms Mixtures.five
#print axioms Mixtures.exclude_six
#print axioms Mixtures.trunc
#print axioms Mixtures.duplicate
#print axioms Mixtures.atom
#print axioms Mixtures.separation
#print axioms Mixtures.variance
#print axioms Mixtures.chord
#print axioms Mixtures.spread

