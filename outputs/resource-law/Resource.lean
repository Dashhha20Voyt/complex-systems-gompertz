import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

/-! Algebraic components of the resource-network proof. Graph existence,
path decomposition and stochastic estimates are justified in the report. -/
namespace Resource
open Finset Real

/-- Integrated balance over a set of supply nodes. -/
theorem cut_budget (deliver inside outside supply incoming outgoing stock
    initial outsideCap : ℝ)
    (balance : inside + outgoing + stock = supply + incoming + initial)
    (total : deliver = inside + outside)
    (cap : outside ≤ outsideCap) (out0 : 0 ≤ outgoing) (s0 : 0 ≤ stock) :
    deliver ≤ initial + supply + incoming + outsideCap := by linarith

/-- A deficient cut limits the duration of complete replacement. -/
theorem deadline (B d c t : ℝ) (h : c < d) :
    d*t ≤ B + c*t ↔ t ≤ B/(d-c) := by
  rw [le_div_iff₀ (sub_pos.mpr h)]
  constructor <;> intro H <;> linarith

/-- Moving flow from a higher normalized extraction rate to a lower
one strictly reduces the quadratic objective for a small transfer. -/
theorem exchange (x y b d e : ℝ) (hb : 0 < b) (hd : 0 < d)
    (he : 0 < e) (small : e*(1/b+1/d) < 2*(y/d-x/b)) :
    (x+e)^2/b + (y-e)^2/d < x^2/b+y^2/d := by
  have H := mul_lt_mul_of_pos_left small he
  field_simp at H ⊢
  linarith [mul_lt_mul_of_pos_left H he]

/-- At each horizon a cut separating exhausted stores from the running
sources certifies the same schedule against every competitor. -/
theorem simultaneous {ι : Type*} (I : Finset ι) (stock rate : ι → ℝ)
    (base t alternative capacity : ℝ)
    (tight : capacity = base +
      ∑ i ∈ I, if t*rate i ≤ stock i then rate i else 0)
    (upper : alternative ≤ t*capacity +
      ∑ i ∈ I, if t*rate i ≤ stock i then 0 else stock i) :
    alternative ≤ t*base + ∑ i ∈ I, min (t*rate i) (stock i) := by
  rw [tight, mul_add, add_assoc, mul_sum, ← sum_add_distrib] at upper
  refine upper.trans (add_le_add le_rfl ?_)
  apply sum_le_sum
  intro i hi
  by_cases h : t*rate i ≤ stock i
  · simp [h]
  · simp [h,min_eq_right (not_le.mp h).le]

/-- Active slopes of a lower envelope of affine functions decrease. -/
theorem slope_order (s t a b u v : ℝ) (hst : s < t)
    (first : a+u*s ≤ b+v*s) (second : b+v*t ≤ a+u*t) :
    v ≤ u := by
  by_contra! h
  nlinarith [mul_pos (sub_pos.mpr h) (sub_pos.mpr hst)]

/-- A locally active cut gives the exact multiplicative change in hazard. -/
theorem hazard_ratio (nu R w D B C s t : ℝ) :
    nu * exp (-R + w*(D*t-(B+C*t))) =
    nu * exp (-R + w*(D*s-(B+C*s))) * exp (w*(D-C)*(t-s)) := by
  rw [mul_assoc, ← exp_add]
  congr 2
  ring

/-- At fixed losses, higher cumulative service reduces the hazard. -/
theorem hazard_order (nu R w losses a b : ℝ) (hn : 0 ≤ nu)
    (hw : 0 ≤ w) (h : a ≤ b) :
    nu * exp (-R + w*(losses-b)) ≤ nu * exp (-R + w*(losses-a)) := by
  exact mul_le_mul_of_nonneg_left (exp_le_exp.mpr
    (add_le_add le_rfl (mul_le_mul_of_nonneg_left (by linarith) hw))) hn

/-- A lower envelope of affine deliveries implies a convex logarithmic risk. -/
theorem middle (a b c B C t d R w D : ℝ)
    (ha : a ≤ B+C*(t-d)) (hb : b = B+C*t)
    (hc : c ≤ B+C*(t+d)) (hw : 0 ≤ w) :
    2*(-R+w*(D*t-b)) ≤
      (-R+w*(D*(t-d)-a))+(-R+w*(D*(t+d)-c)) := by
  have H : 0 ≤ 2*b-a-c := by linarith
  linarith [mul_nonneg hw H]

/-- Relative error after conditioning on survival, using a covariance bound. -/
theorem selection (m S V z lo hi : ℝ) (hs : 0 < S)
    (hm : lo ≤ m ∧ m ≤ hi) (hv : |V-m*S| ≤ z) :
    lo-z/S ≤ V/S ∧ V/S ≤ hi+z/S := by
  obtain ⟨hl,hu⟩ := abs_le.mp hv
  constructor
  · rw [← mul_div_cancel_right₀ lo hs.ne', ← sub_div, div_le_div_iff_of_pos_right hs]
    linarith [mul_le_mul_of_nonneg_right hm.1 hs.le]
  · rw [← mul_div_cancel_right₀ hi hs.ne', ← add_div, div_le_div_iff_of_pos_right hs]
    linarith [mul_le_mul_of_nonneg_right hm.2 hs.le]

/-- Under quadratic wear and background losses, the sign of the
reserve drift reduces to a quadratic polynomial. -/
theorem load_balance (x a b k : ℝ) (hx : 0 < x) :
    4*a*x*(b-a*x-k/x) = b^2-4*a*k-(2*a*x-b)^2 := by
  field_simp
  ring

theorem insufficient_supply (x a b k : ℝ) (hx : 0 < x) (ha : 0 < a)
    (h : b^2 < 4*a*k) : b-a*x-k/x < 0 := by
  have hprod : 4*a*x*(b-a*x-k/x) < 0 := by
    rw [load_balance x a b k hx]
    linarith [sq_nonneg (2*a*x-b)]
  exact neg_of_mul_neg_right hprod (by positivity)

/-- Numerical transfer of the finite-channel estimates to a uniform
relative bound over the worked time interval. -/
theorem finite_certificate (S V m z : ℝ) (hs : 0.35 ≤ S)
    (hm : 0.99999 ≤ m ∧ m ≤ 1.0026)
    (hz : z ≤ 0.0102*1.026) (hv : |V-m*S| ≤ z) :
    0.966 ≤ V/S ∧ V/S ≤ 1.034 := by
  have hp : 0 < S := by linarith
  have h := selection m S V z 0.99999 1.0026 hp hm hv
  have bound : z/S ≤ 0.03 := (div_le_iff₀ hp).mpr (by linarith)
  constructor <;> linarith [h.1,h.2]

#print axioms load_balance
#print axioms insufficient_supply
#print axioms finite_certificate
#print axioms cut_budget
#print axioms deadline
#print axioms exchange
#print axioms simultaneous
#print axioms slope_order
#print axioms hazard_ratio
#print axioms hazard_order
#print axioms middle
#print axioms selection
end Resource
