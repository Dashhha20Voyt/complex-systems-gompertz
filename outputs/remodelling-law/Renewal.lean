import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp

/-! Algebra and order arguments for dynamic reliability.
Expectations below are abstract. The stochastic construction and the
association and integrability of its variables are justified in the report. -/
namespace Renewal
open Real

theorem exp_drop (x y : ℝ) (hx : 0 ≤ x) (h : x ≤ y) :
    exp (-x) - exp (-y) ≤ y - x := by
  have a : exp (-x) ≤ 1 := by simpa using exp_le_exp.mpr (neg_nonpos.mpr hx)
  have b := mul_le_mul_of_nonneg_left (add_one_le_exp (x-y)) (exp_pos (-x)).le
  rw [← exp_add, show -x+(x-y) = -y by ring] at b
  nlinarith [mul_le_mul_of_nonneg_right a (sub_nonneg.mpr h)]

theorem increasing_compensation (x y : ℝ) (hx : 0 ≤ x) (h : x ≤ y) :
    exp (-x)+x ≤ exp (-y)+y := by linarith [exp_drop x y hx h]

/-- Covariance inequalities follow by applying association to two
monotone test functions of the nonnegative exposure. -/
theorem cov_sandwich {Ω : Type*} (E : (Ω → ℝ) → ℝ) (k H : Ω → ℝ)
    (add : ∀ f g, E (fun i => f i + g i) = E f + E g)
    (neg : ∀ f, E (fun i => -f i) = -E f)
    (assoc : ∀ f : ℝ → ℝ, (∀ x y, 0 ≤ x → x ≤ y → f x ≤ f y) →
       E k * E (fun i => f (H i)) ≤ E (fun i => k i * f (H i))) :
    0 ≤ E k * E (fun i => exp (-H i)) - E (fun i => k i * exp (-H i)) ∧
    E k * E (fun i => exp (-H i)) - E (fun i => k i * exp (-H i)) ≤
      E (fun i => k i * H i) - E k * E H := by
  have a := assoc (fun x => -exp (-x)) (by
    intro x y _ h
    exact neg_le_neg (exp_le_exp.mpr (neg_le_neg h)))
  simp only [mul_neg,neg] at a
  have b := assoc (fun x => exp (-x)+x) increasing_compensation
  simp only [mul_add,add] at b
  constructor <;> linarith

/-- Turn the covariance sandwich and Jensen lower bound into hazard bounds. -/
theorem hazard (S V m M C : ℝ) (hs : exp (-M) ≤ S)
    (h : 0 ≤ m*S-V ∧ m*S-V ≤ C) :
    m - exp M * C ≤ V/S ∧ V/S ≤ m := by
  have sp := lt_of_lt_of_le (exp_pos _) hs
  have he : 1 ≤ exp M * S := by
    have q := mul_le_mul_of_nonneg_left hs (exp_pos M).le
    simpa [← exp_add] using q
  have hc : 0 ≤ C := h.1.trans h.2
  constructor
  · rw [le_div_iff₀ sp]
    nlinarith [mul_le_mul_of_nonneg_right he hc,h.2]
  · rw [div_le_iff₀ sp]
    linarith [h.1]

/-- Failure probability is affine in a single module's unavailability.
The logarithmic weight is between zero and one. -/
theorem pivotal_weight (z a b : ℝ) (hz : 0 ≤ z) (ha : 0 ≤ a)
    (hab : a ≤ b) (hp : 0 < (1-z)*a+z*b) :
    0 ≤ z*(b-a)/((1-z)*a+z*b) ∧ z*(b-a)/((1-z)*a+z*b) ≤ 1 := by
  refine ⟨div_nonneg (mul_nonneg hz (sub_nonneg.mpr hab)) hp.le, ?_⟩
  rw [div_le_iff₀ hp]; linarith

/-- The probability of a joint miss when a Poisson cohort is shared. -/
theorem joint_exponent (x y c : ℝ) :
    exp (-x-y+c) = exp (-x)*exp (-y)*exp c := by
  rw [sub_eq_add_neg, exp_add, exp_add]

/-- A uniform two-time bound used in the worked example. -/
theorem memory_number (M R : ℝ) (hm : 0 ≤ M) (hm1 : M ≤ 1)
    (hr : 0 ≤ R) (hr5 : R ≤ 5) (hprod : M*R ≤ 1) :
    exp M * M * (exp (R/64)-1) < 0.0461 := by
  have h := exp_bound_div_one_sub_of_interval (x:=R/64) (by linarith) (by linarith)
  have k := (le_div_iff₀ (show 0 < 1-R/64 by linarith)).mp h
  have a : 1 ≤ exp (R/64) := by
    simpa using exp_le_exp.mpr (show 0 ≤ R/64 by linarith)
  have b : exp (R/64)-1 ≤ R/59 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hr5) (sub_nonneg.mpr a)]
  have c := mul_le_mul_of_nonneg_left b hm
  have d : M*(exp (R/64)-1) ≤ 1/59 := by linarith
  have e := mul_le_mul_of_nonneg_left d (exp_pos M).le
  linarith [(exp_le_exp.mpr hm1).trans exp_one_lt_d9.le]

/-- Log curvature numerator for two positive exponential contributions.
The second derivative times the sum minus the squared first derivative. -/
theorem two_rates (a b u v : ℝ) :
    (a^2*u+b^2*v)*(u+v)-(a*u+b*v)^2 = u*v*(a-b)^2 := by ring

/-- In a serial pair, replacing one module by a working module helps
only when the other module is available. -/
theorem series_decomposition (x y : ℝ) :
    (1-(1-x)*(1-y))-y = x*(1-y) := by ring

/-- Compare risks at two ages using the lower bound at the later age
and the upper bound at the earlier age. -/
theorem certified_increase (a b ha hb e : ℝ) (u : ha ≤ a)
    (l : (1-e)*b ≤ hb) (gap : a < (1-e)*b) : ha < hb :=
  lt_of_le_of_lt u (lt_of_lt_of_le gap l)

/-- Conditional failure at a later test is largest after a miss.
Joint miss probability is z, marginal miss probabilities are x and y. -/
theorem ordered_misses (x y z : ℝ) (hx : 0 < x) (hx1 : x < 1)
    (h : x*y ≤ z) : (y-z)/(1-x) ≤ z/x := by
  rw [div_le_div_iff₀ (sub_pos.mpr hx1) hx]
  linarith

/-- Three equally spaced ages. If a geometric progression fits all
three hazards within a factor F, the middle hazard cannot be too low. -/
theorem three_ages (a b c x y z F : ℝ)
    (hc : 0 ≤ c) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hf : 0 ≤ F) (geo : y^2 = x*z)
    (left : a ≤ F*x) (mid : y ≤ F*b) (right : c ≤ F*z) :
    a*c ≤ F^4*b^2 := by
  have h := mul_le_mul left right hc (mul_nonneg hf hx)
  have q := mul_self_le_mul_self hy mid
  calc
    a*c ≤ F*x*(F*z) := h
    _ = F^2*y^2 := by rw [geo]; ring
    _ ≤ F^2*((F*b)*(F*b)) := by
      rw [sq y]
      exact mul_le_mul_of_nonneg_left q (sq_nonneg _)
    _ = F^4*b^2 := by ring

#print axioms three_ages
#print axioms two_rates
#print axioms series_decomposition
#print axioms certified_increase
#print axioms ordered_misses
#print axioms exp_drop
#print axioms increasing_compensation
#print axioms cov_sandwich
#print axioms hazard
#print axioms pivotal_weight
#print axioms joint_exponent
#print axioms memory_number
end Renewal
