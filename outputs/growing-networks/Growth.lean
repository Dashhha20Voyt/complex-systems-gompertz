import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
/-! Local differential implications and checks, conditional on the probabilistic limit.
No axioms about that limit are introduced. -/
namespace Growth
variable {E V : ℝ → ℝ} {a m t : ℝ}

/-- Logarithmic slope of a limiting hazard, n=r-1. -/
theorem slope (n : ℕ) (c : ℝ)
    (he : HasDerivAt E (a * E t) t)
    (hv : HasDerivAt V (E t - m * V t) t) (v : V t ≠ 0) :
    HasDerivAt (fun s => c * E s * V s ^ n)
      (c * E t * V t ^ n * (a + (n : ℝ) * (E t / V t - m))) t := by
  convert (he.const_mul c).mul (hv.pow n) using 1
  cases n with
  | zero => simp; ring
  | succ k =>
    simp only [Pi.pow_apply, Nat.succ_sub_one, pow_succ, Nat.cast_succ]
    field_simp

/-- W = exp(-m*t), E - (a+m)V = W. -/
theorem curvature (n W : ℝ)
    (he : HasDerivAt E (a * E t) t)
    (hv : HasDerivAt V (E t - m * V t) t)
    (v : V t ≠ 0) (idn : E t - (a+m)*V t = W) :
    HasDerivAt (fun s => a + n * (E s / V s - m))
      (-(n * E t * W) / V t ^ 2) t := by
  subst W
  convert (((he.div hv v).sub_const m).const_mul n).const_add a using 1
  ring

theorem curvature_sign (n e w v : ℝ) (hn : 0 ≤ n) (he : 0 < e)
    (hw : 0 < w) : -(n*e*w)/v^2 ≤ 0 :=
  div_nonpos_of_nonpos_of_nonneg
    (neg_nonpos.mpr (mul_nonneg (mul_nonneg hn he.le) hw.le)) (sq_nonneg _)

/-- Two additive hazards. x,y are their levels, a,b slopes, u,v slope derivatives. -/
theorem two_causes (x y a b u v : ℝ) (h : x+y ≠ 0) :
    ((x*(u+a^2)+y*(v+b^2))*(x+y)-(x*a+y*b)^2)/(x+y)^2 =
    (x*u+y*v)/(x+y)+x*y*(a-b)^2/(x+y)^2 := by
  field_simp
  ring

/-- A three-point obstruction gives a lower bound on multiplicative error. -/
theorem obstruction (x y z X Y Z k : ℝ)
    (hx : 0 ≤ x) (hz : 0 ≤ z) (hy : 0 ≤ Y)
    (h1 : x ≤ k*X) (h2 : z ≤ k*Z) (h3 : Y ≤ k*y)
    (shape : X*Z ≤ Y^2) : x*z ≤ k^4*y^2 := by
  have hh : 0 ≤ k*X := hx.trans h1
  calc x*z ≤ (k*X)*(k*Z) := mul_le_mul h1 h2 hz hh
       _ = k^2*(X*Z) := by ring
       _ ≤ k^2*Y^2 := mul_le_mul_of_nonneg_left shape (sq_nonneg _)
       _ ≤ k^2*(k*y)^2 := mul_le_mul_of_nonneg_left
          (by simpa only [sq] using mul_le_mul h3 h3 hy (hy.trans h3)) (sq_nonneg _)
       _ = k^4*y^2 := by ring

/-- Rational certificates, also allowing half a rounding unit at every point.
For q in (0,1), q ≤ -log(1-q) ≤ q/(1-q). See report. -/
theorem men : (0.0056665 / (1-0.0056665) : ℚ)^2 <
    0.0013005 * 0.0606595 := by norm_num
theorem women : (0.0034075 / (1-0.0034075) : ℚ)^2 <
    0.0004955 * 0.0441555 := by norm_num
theorem dogs : (0.0335 / (1-0.0335) : ℚ)^2 <
    0.0155 * 0.1335 := by norm_num
end Growth
#print axioms Growth.slope
#print axioms Growth.curvature
#print axioms Growth.curvature_sign
#print axioms Growth.two_causes
#print axioms Growth.obstruction
#print axioms Growth.men
#print axioms Growth.women
#print axioms Growth.dogs


