import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Algebraic identities for positive service X and demand Y.
Derivatives and the stochastic shock model are justified in the report. -/
namespace Allocation
noncomputable section

def critical (c a d u v r : ℝ) : ℝ := (c/r + d - a)/(v + u*r)
def slope (c a d u v p r : ℝ) : ℝ := c/r + d - a - p*(v + u*r)

theorem ratio_rate (X Y c a d u v p : ℝ) (hx : 0 < X) (hy : 0 < Y) :
    (c*X + (d-v*p)*Y)/Y - (a*X+u*p*Y)/X = slope c a d u v p (Y/X) := by
  unfold slope
  field_simp
  ring

theorem split (c a d u v p r : ℝ) (hw : 0 < v + u*r) :
    slope c a d u v p r = (critical c a d u v r - p)*(v + u*r) := by
  unfold slope critical
  rw [sub_mul, div_mul_cancel₀ _ (ne_of_gt hw)]

theorem falling (c a d u v p r : ℝ) (hw : 0 < v + u*r) :
    slope c a d u v p r < 0 ↔ critical c a d u v r < p := by
  rw [split c a d u v p r hw]
  constructor
  · intro h
    by_contra hn
    exact (not_lt_of_ge (mul_nonneg (sub_nonneg.mpr (le_of_not_gt hn)) hw.le)) h
  · intro h
    exact mul_neg_of_neg_of_pos (sub_neg.mpr h) hw

theorem envelope (c a d u v p r L U : ℝ)
    (hc : 0 ≤ c) (hb : 0 ≤ u*p) (hL : 0 < L)
    (hl : L ≤ r) (hu : r ≤ U) :
    slope c a d u v p U ≤ slope c a d u v p r ∧
    slope c a d u v p r ≤ slope c a d u v p L := by
  unfold slope
  have hr := lt_of_lt_of_le hL hl
  have h1 := div_le_div_of_nonneg_left hc hr hu
  have h2 := div_le_div_of_nonneg_left hc hL hl
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left hu hb]
  · nlinarith [mul_le_mul_of_nonneg_left hl hb]

#print axioms ratio_rate
#print axioms split
#print axioms falling
#print axioms envelope
end
end Allocation
