import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Algebraic components of the reliability note. The probabilistic assumptions and
the asymptotic passage are stated and proved separately in the accompanying text. -/
namespace Reliability

/-- Single-step loss and replacement give a threshold comparing rates. -/
theorem single_factor (p a r : ℝ) (hp : 0 < p) :
    a * (1 / p - 1) + r * (p - 1) = (1 - p) * (a / p - r) := by
  field_simp
  ring

theorem single_growth (p a r : ℝ) (hp : 0 < p) (h1 : p < 1) :
    0 < a * (1 / p - 1) + r * (p - 1) ↔ r < a / p := by
  rw [single_factor p a r hp, mul_pos_iff_of_pos_left (sub_pos.mpr h1), sub_pos]

/-- At the same mean loss rate, pairs contribute more to the reference slope. -/
theorem paired_excess (p a : ℝ) (hp : 0 < p) :
    a * (1 / p ^ 2 - 1) - 2 * a * (1 / p - 1) = a * (1 / p - 1) ^ 2 := by
  field_simp
  ring

/-- One shared gate with failure probability c changes the conditional failure rate. -/
theorem common_gate (lam c z : ℝ) :
    lam * (1 - (1 - c) * (1 - z)) = lam * c + lam * (1 - c) * z := by ring

/-- A bound for the relative hazard given numerator and survival estimates. -/
theorem window (g m s e u : ℝ) (hg : 0 < g) (hs : 0 < 1 - u)
    (hl : 1 - u ≤ s) (hu : s ≤ 1) (hm : 0 ≤ m)
    (hlo : (1 - e) * g ≤ m) (hhi : m ≤ g) :
    1 - e ≤ m / s / g ∧ m / s / g ≤ 1 / (1 - u) := by
  have sp := lt_of_lt_of_le hs hl
  constructor
  · apply (le_div_iff₀ hg).2
    exact hlo.trans ((le_div_iff₀ sp).2 (by nlinarith [mul_le_mul_of_nonneg_left hu hm]))
  · rw [div_div]
    apply (div_le_div_iff₀ (mul_pos sp hg) hs).2
    nlinarith [mul_le_mul_of_nonneg_right hhi hs.le,
      mul_le_mul_of_nonneg_right hl hg.le]

variable {ι : Type*} (F : Finset ι)

/-- Sum of the forward equations after normalization by survival.
Here flow i is incoming minus outgoing probability per unit time from internal jumps.
The inputs are the normalized forward equation and the product rule for the mean. -/
theorem conditional_drift (w dw d dd flow : ι → ℝ) (h dh : ℝ)
    (mean : ∑ i ∈ F, w i * d i = h)
    (forward : ∀ i ∈ F, dw i = flow i - w i * d i + h * w i)
    (product : dh = ∑ i ∈ F, (dw i * d i + w i * dd i)) :
    dh = (∑ i ∈ F, (flow i * d i + w i * dd i)) -
      ((∑ i ∈ F, w i * d i ^ 2) - h ^ 2) := by
  have aux : ∑ i ∈ F, (dw i * d i + w i * dd i) =
      ∑ i ∈ F, ((flow i * d i + w i * dd i) - w i * d i ^ 2 + h * (w i * d i)) := by
    refine Finset.sum_congr rfl fun i hi ↦ ?_
    rw [forward i hi]
    ring
  rw [product, aux, Finset.sum_add_distrib, Finset.sum_sub_distrib,
    ← Finset.mul_sum, mean]
  ring

/-- A local upper drift inequality passes to the mean without division by d. -/
theorem average_upper (w d drift : ι → ℝ) (b : ℝ)
    (hw : ∀ i ∈ F, 0 ≤ w i) (hd : ∀ i ∈ F, drift i ≤ b * d i) :
    (∑ i ∈ F, w i * drift i) ≤ b * ∑ i ∈ F, w i * d i := by
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun i hi ↦ ?_
  nlinarith [mul_le_mul_of_nonneg_left (hd i hi) (hw i hi)]

/-- Averaging the pointwise range inequality bounds the variance contribution. -/
theorem range_moment (w d : ι → ℝ) (a b : ℝ)
    (hw : ∀ i ∈ F, 0 ≤ w i) (hs : ∑ i ∈ F, w i = 1)
    (ha : ∀ i ∈ F, a ≤ d i) (hb : ∀ i ∈ F, d i ≤ b) :
    ∑ i ∈ F, w i * d i ^ 2 ≤
      (a + b) * (∑ i ∈ F, w i * d i) - a * b := by
  have h : ∑ i ∈ F, w i * d i ^ 2 ≤
      ∑ i ∈ F, ((a + b) * (w i * d i) - a * b * w i) := by
    refine Finset.sum_le_sum fun i hi ↦ ?_
    nlinarith [mul_nonneg (hw i hi)
      (mul_nonneg (sub_nonneg.mpr (ha i hi)) (sub_nonneg.mpr (hb i hi)))]
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, hs, mul_one] at h
  exact h

theorem selection_bound (x y h m : ℝ) (hh : 0 < h)
    (hm : m ≤ (x ^ 2 + y ^ 2) * h - x ^ 2 * y ^ 2) :
    (m - h ^ 2) / h ≤ (y - x) ^ 2 := by
  apply (div_le_iff₀ hh).2
  nlinarith [sq_nonneg (h - x * y)]

/-- Consequence of the exact drift-minus-variance identity. -/
theorem slope_bounds (h dh meanDrift variance lo hi bound : ℝ)
    (hh : 0 < h) (identity : dh = meanDrift - variance)
    (hlo : lo * h ≤ meanDrift) (hhi : meanDrift ≤ hi * h)
    (hv : 0 ≤ variance) (hb : variance / h ≤ bound) :
    lo - bound ≤ dh / h ∧ dh / h ≤ hi := by
  rw [div_le_iff₀ hh] at hb
  constructor
  · apply (le_div_iff₀ hh).2
    nlinarith
  · apply (div_le_iff₀ hh).2
    linarith

/-- Sign of the first variation for a single transition. -/
theorem repair_integrand (prob gain after before : ℝ)
    (hp : 0 ≤ prob) (hg : 0 ≤ gain) (h : before ≤ after) :
    0 ≤ prob * gain * (after - before) :=
  mul_nonneg (mul_nonneg hp hg) (sub_nonneg.mpr h)

end Reliability
#print axioms Reliability.single_factor
#print axioms Reliability.single_growth
#print axioms Reliability.paired_excess
#print axioms Reliability.common_gate
#print axioms Reliability.window
#print axioms Reliability.conditional_drift
#print axioms Reliability.average_upper
#print axioms Reliability.range_moment
#print axioms Reliability.selection_bound
#print axioms Reliability.slope_bounds
#print axioms Reliability.repair_integrand

