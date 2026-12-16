import Mathlib.GompertzUniversality

/-!
# Audit of resource feedback and threshold first passage models

This file supplements the unchanged earlier modules. It verifies the analytic rare-clock
product limit, threshold-survival differentiation, resource-balance identities, and the
local determinant criterion. It does not construct stochastic paths, prove a planar
global stability theorem, or establish applicability to empirical complex systems.
-/

open Filter
open scoped Topology BigOperators

namespace GompertzAudit

open FirstPassageGompertz

/-- Vanishing individual FPT probabilities follow from their small-clock expansion. -/
theorem small_clock_failure_vanishes (a p : ℕ → ℝ) (U C : ℝ) (m : ℕ)
    (hm : 0 < m) (hU : 0 < U) (ha : ∀ n, 0 < a n)
    (ha0 : Tendsto a atTop (𝓝 0))
    (hlocal : Tendsto (fun n ↦ p n / (a n * U) ^ m) atTop (𝓝 C)) :
    Tendsto p atTop (𝓝 0) := by
  have hz : Tendsto (fun n ↦ (a n * U) ^ m) atTop (𝓝 0) := by
    simpa [zero_pow hm.ne'] using (ha0.mul_const U).pow m
  have h := hz.mul hlocal
  simpa only [zero_mul] using h.congr' (Filter.Eventually.of_forall fun n ↦ by
    have hn : (a n * U) ^ m ≠ 0 := pow_ne_zero _ (mul_pos (ha n) hU).ne'
    exact mul_div_cancel₀ (p n) hn)

/-- The aggregate FPT exponent follows from the individual small-clock coefficient. -/
theorem small_clock_failure_sum (a p : ℕ → ℝ) (U C : ℝ) (m : ℕ)
    (hU : 0 < U) (ha : ∀ n, 0 < a n)
    (hscale : Tendsto (fun n : ℕ ↦ (n : ℝ) * (a n) ^ m) atTop (𝓝 1))
    (hlocal : Tendsto (fun n ↦ p n / (a n * U) ^ m) atTop (𝓝 C)) :
    Tendsto (fun n : ℕ ↦ (n : ℝ) * p n) atTop (𝓝 (C * U ^ m)) := by
  have h := (hscale.mul_const (U ^ m)).mul hlocal
  have heq : (fun n : ℕ ↦ ((n : ℝ) * (a n) ^ m * U ^ m) *
      (p n / (a n * U) ^ m)) = (fun n : ℕ ↦ (n : ℝ) * p n) := by
    funext n
    rw [mul_pow]
    field_simp [(ha n).ne', hU.ne']
  simpa only [heq, one_mul, mul_comm (U ^ m) C] using h

/-- Rare independent FPTs in a common clock converge to Weibull survival in that clock. -/
theorem rare_clock_fpt_survival (a p : ℕ → ℝ) (U C : ℝ) (m : ℕ)
    (hm : 0 < m) (hU : 0 < U) (ha : ∀ n, 0 < a n) (hp : ∀ n, 0 ≤ p n)
    (ha0 : Tendsto a atTop (𝓝 0))
    (hscale : Tendsto (fun n : ℕ ↦ (n : ℝ) * (a n) ^ m) atTop (𝓝 1))
    (hlocal : Tendsto (fun n ↦ p n / (a n * U) ^ m) atTop (𝓝 C)) :
    Tendsto (fun n ↦ (1 - p n) ^ n) atTop (𝓝 (Real.exp (-(C * U ^ m)))) := by
  have hz := small_clock_failure_vanishes a p U C m hm hU ha ha0 hlocal
  have hs := small_clock_failure_sum a p U C m hU ha hscale hlocal
  have h := rare_events_product_limit (fun n _i ↦ p n) p (C * U ^ m)
    (fun n _i ↦ hp n) (fun _ _ ↦ le_rfl) hz (by simpa using hs)
  simpa using h

/-- Derivative of the limiting threshold survival, rather than an assumed mortality law. -/
theorem threshold_survival_hasDerivAt (U : ℝ → ℝ) (K t d : ℝ) (m : ℕ)
    (hU : HasDerivAt U d t) :
    HasDerivAt (fun z ↦ Real.exp (-K * (U z) ^ m))
      (-K * (m : ℝ) * (U t) ^ (m - 1) * d * Real.exp (-K * (U t) ^ m)) t := by
  convert ((hU.pow m).const_mul (-K)).exp using 1
  simp only [Pi.pow_apply]
  ring

/-- The hazard is obtained by dividing the negative survival derivative by survival. -/
theorem threshold_hazard (K U d : ℝ) (m : ℕ) :
    -(-K * (m : ℝ) * U ^ (m - 1) * d * Real.exp (-K * U ^ m)) /
      Real.exp (-K * U ^ m) = K * (m : ℝ) * U ^ (m - 1) * d := by
  field_simp [(Real.exp_pos (-K * U ^ m)).ne']

/-- A fresh multihit element has zero initial hazard under a finite clock derivative. -/
theorem fresh_multihit_hazard_zero (K d : ℝ) (m : ℕ) (hm : 2 ≤ m) :
    K * (m : ℝ) * (0 : ℝ) ^ (m - 1) * d = 0 := by
  have hn : m - 1 ≠ 0 := by omega
  simp [zero_pow hn]

/-- Equality of the two survival laws is exactly equality of their cumulative exponents. -/
theorem inverse_clock_exponent (K U U₀ A b t : ℝ) (m : ℕ) :
    Real.exp (-K * (U ^ m - U₀ ^ m)) = Real.exp (-A * (Real.exp (b * t) - 1)) ↔
      K * (U ^ m - U₀ ^ m) = A * (Real.exp (b * t) - 1) := by
  rw [Real.exp_eq_exp]
  constructor <;> intro h <;> linarith

/-- Exact cancellation of the repair flux exposes the adaptive resource budget. -/
theorem adaptive_budget_transform (s β k R x J₀ q μ c : ℝ) (hc : c ≠ 0) :
    (s + β * x - k * R * x) - (J₀ + q * x - μ * R - c * k * R * x) / c =
      (β - q / c) * (x - R / c) + s - J₀ / c + (β - q / c + μ) * R / c := by
  field_simp [hc]
  ring

/-- Stationary resource requirements reduce to an explicit quadratic equation. -/
theorem stationary_affine_budget (s β k R x J₀ q μ c : ℝ)
    (hd : s + β * x - k * R * x = 0)
    (hr : J₀ + q * x - μ * R - c * k * R * x = 0) :
    k * J₀ * x = c * k * s * x + μ * β * x + (c * β - q) * k * x ^ 2 + μ * s := by
  linear_combination k * x * hr - (μ + c * k * x) * hd

/-- A positive stationary root requires a nonnegative discriminant. -/
theorem stationary_budget_discriminant (a B D x : ℝ) (hx : 0 < x)
    (h : D * x = a * x ^ 2 + B) :
    4 * a * B ≤ D ^ 2 := by
  have he := congrArg (fun z : ℝ ↦ z ^ 2) h
  have hi : 0 ≤ (D ^ 2 - 4 * a * B) * x ^ 2 := by
    nlinarith [sq_nonneg (a * x ^ 2 - B)]
  by_contra hn
  have hl : D ^ 2 - 4 * a * B < 0 := by linarith
  have hm := mul_neg_of_neg_of_pos hl (sq_pos_of_pos hx)
  linarith

/-- The determinant at a stationary point equals k*x times the nullcline derivative. -/
theorem local_stability_determinant (s x k L Jx c R : ℝ) (hx : x ≠ 0)
    (hk : k ≠ 0) :
    (-s / x) * (-L) - (-k * x) * (Jx - c * k * R) =
      k * x * (Jx - c * k * R + L * s / (k * x ^ 2)) := by
  field_simp [hx, hk]
  ring

/-- Nonnegative residual repair bounds the possible Gompertz exponent. -/
theorem gompertz_rate_bound (γ α β k R : ℝ) (hα : 0 < α) (hk : 0 ≤ k)
    (hR : 0 ≤ R) (h : γ = α * (β - k * R)) : γ ≤ α * β := by
  nlinarith [mul_nonneg hk hR]

/-- A positive Gompertz exponent implies an insufficient adaptive resource slope. -/
theorem adaptive_slope_below_threshold (γ α β k R c q : ℝ)
    (hγ : 0 < γ) (hα : 0 < α) (hc : 0 < c)
    (h : γ = α * (β - k * R)) (hq : q = c * k * R) : q < c * β := by
  have hb : 0 < β - k * R := by nlinarith
  nlinarith

#print axioms rare_clock_fpt_survival
#print axioms threshold_survival_hasDerivAt
#print axioms adaptive_budget_transform
#print axioms stationary_budget_discriminant
#print axioms local_stability_determinant
#print axioms adaptive_slope_below_threshold

end GompertzAudit
