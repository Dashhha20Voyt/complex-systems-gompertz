import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-! Finite incidence accounting, comparison certificates, and numerical obstructions.
The stochastic limit, positive association and analytic comparison are proved in the note. -/
namespace Overlap
open Finset
variable {ι κ : Type*}

/-- Incidence count for a greedy collection of groups.
Rows are cores, columns are removed cuts. -/
theorem incidence (J : Finset ι) (C : Finset κ) (w : ι → κ → ℝ)
    (d b : ℝ) (rows : ∀ i ∈ J, d ≤ ∑ j ∈ C, w i j)
    (cols : ∀ j ∈ C, (∑ i ∈ J, w i j) ≤ b) :
    (J.card : ℝ) * d ≤ (C.card : ℝ) * b := by
  calc
    _ = ∑ _i ∈ J, d := by simp
    _ ≤ ∑ i ∈ J, ∑ j ∈ C, w i j := sum_le_sum rows
    _ = ∑ j ∈ C, ∑ i ∈ J, w i j := sum_comm
    _ ≤ ∑ _j ∈ C, b := sum_le_sum cols
    _ = _ := by simp

/-- At one outcome, simultaneous completions save at least as much
overcount as they would if all earlier completions were ignored. -/
theorem duplicate_saving (earlier snapshot : ℕ) (h : snapshot ≤ earlier) :
    snapshot - 1 ≤ earlier - 1 := Nat.sub_le_sub_right h 1

/-- Loss when replacing a group hit by the sum of hits. -/
theorem saving_identity (p u v : ℝ) (n : ℕ) :
    (n:ℝ)*(p*u) - p*(1-v) = p*((n:ℝ)*u-1+v) := by ring

/-- Upper comparison function Z = V exp(-c V). -/
theorem upper_residual {V P : ℝ → ℝ} {e m c t : ℝ}
    (hv : HasDerivAt V (e-m*V t) t)
    (hp : HasDerivAt P (-c*(e-m*V t)*P t) t) :
    HasDerivAt (fun s => V s * P s)
      (e*P t-(m+c*e)*(V t*P t) + m*c*(V t)^2*P t) t := by
  convert hv.mul hp using 1
  ring

/-- Lower comparison function Z / (1 + c V). -/
theorem lower_residual {V P : ℝ → ℝ} {e m c t : ℝ}
    (hv : HasDerivAt V (e-m*V t) t)
    (hp : HasDerivAt P (-c*(e-m*V t)*P t) t) (h : 1+c*V t ≠ 0) :
    HasDerivAt (fun s => V s * P s / (1+c*V s))
      (e*P t - (m+c*e)*(V t*P t/(1+c*V t)) -
       P t*(c*V t)*(e-m*V t)*(2+c*V t)/(1+c*V t)^2) t := by
  convert (hv.mul hp).div ((hv.const_mul c).const_add 1) h using 1
  simp only [Pi.mul_apply]
  field_simp
  ring

/-- Polynomial certificate for (1+x)exp(x) >= 1+4x^2. -/
theorem cubic (x : ℝ) (hx : 0 ≤ x) :
    1+4*x^2 ≤ (1+x)*(1+x+x^2/2+x^3/6) := by
  have hh : 0 ≤ 12-15*x+4*x^2+x^3 := by
    nlinarith [mul_nonneg hx (sq_nonneg (x-1)), sq_nonneg (3*x-4)]
  nlinarith [mul_nonneg hx hh]

theorem barrier_ratio (x p : ℝ) (hx : 0 ≤ x) (hp : 0 ≤ p)
    (he : p*(1+x+x^2/2+x^3/6) ≤ 1) :
    4*(1+(x-1)*p) ≤ 5*(1-p/(1+x)) := by
  have h : 0 < 1+x := by linarith
  have a := mul_le_mul_of_nonneg_left (cubic x hx) hp
  have b := mul_le_mul_of_nonneg_left he h.le
  field_simp
  nlinarith

/-- Three-bin inequality under the pointwise envelope. -/
theorem bin_ratio (x y z X Y Z : ℝ) (hx : 0 ≤ x) (hz : 0 ≤ z)
    (hy : 0 ≤ Y) (a : x ≤ X) (b : 4*Y ≤ 5*y) (c : z ≤ Z)
    (mid : X*Z ≤ Y^2) : 16*x*z ≤ 25*y^2 := by
  have h := mul_le_mul a c hz (hx.trans a)
  have s := mul_le_mul b b (by linarith : 0 ≤ 4*Y) (by linarith : 0 ≤ 5*y)
  nlinarith

/-- Rational tests use q <= -log(1-q) <= q/(1-q), including rounding.
Positive alpha: triples aged (20,50,80) or (2,6,10). -/
theorem positive_tests :
    (25:ℚ)*(0.0056665/(1-0.0056665))^2 < 16*0.0013005*0.0606595 ∧
    (25:ℚ)*(0.0034075/(1-0.0034075))^2 < 16*0.0004955*0.0441555 ∧
    (25:ℚ)*(0.0335/(1-0.0335))^2 < 16*0.0155*0.1335 := by
  norm_num

/-- Nonpositive alpha: pairs aged (20,80) or (3,13). -/
theorem nonpositive_tests :
    (0.0606595 : ℚ) > 8*(0.0013015/(1-0.0013015)) ∧
    (0.0441555 : ℚ) > 8*(0.0004965/(1-0.0004965)) ∧
    (0.3355 : ℚ) > (26/3)*(0.0175/(1-0.0175)) := by norm_num
/-- Greedy packing removes a fixed fraction. Each selected core initially
has >= 2L incidences, and fewer than L remain. Every removed cut
can account for at most b different cores. -/
theorem packing (J : Finset ι) (C : Finset κ) (w : ι → κ → ℝ)
    (initial left : ι → ℝ) (L b : ℝ)
    (hi : ∀ i ∈ J, 2*L ≤ initial i)
    (hl : ∀ i ∈ J, left i ≤ L)
    (account : ∀ i ∈ J, initial i - left i = ∑ j ∈ C, w i j)
    (cols : ∀ j ∈ C, (∑ i ∈ J, w i j) ≤ b) :
    (∑ i ∈ J, initial i) ≤ 2*((C.card : ℝ)*b) := by
  have h : (∑ i ∈ J, initial i) ≤ ∑ i ∈ J, 2 * (∑ j ∈ C, w i j) := by
    apply sum_le_sum
    intro i hi'
    rw [← account i hi']
    linarith [hi i hi', hl i hi']
  rw [← Finset.mul_sum, sum_comm] at h
  have hb : (∑ j ∈ C, ∑ i ∈ J, w i j) ≤ ∑ _j ∈ C, b := sum_le_sum cols
  simp only [sum_const, nsmul_eq_mul] at hb
  linarith
end Overlap
#print axioms Overlap.packing
#print axioms Overlap.incidence
#print axioms Overlap.duplicate_saving
#print axioms Overlap.saving_identity
#print axioms Overlap.upper_residual
#print axioms Overlap.lower_residual
#print axioms Overlap.cubic
#print axioms Overlap.barrier_ratio
#print axioms Overlap.bin_ratio
#print axioms Overlap.positive_tests
#print axioms Overlap.nonpositive_tests

