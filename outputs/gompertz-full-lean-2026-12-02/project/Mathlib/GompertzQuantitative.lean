import Mathlib.GompertzAudit
import Mathlib.Analysis.Complex.Exponential

/-!
# Quantitative first-passage mortality bounds

New declarations for a Poisson threshold of `r + 1` hits. The module checks the
finite exponential sum, its derivative, exact finite-population survival differentiation,
the relative Gompertz error bound, and algebraic resource identities.
It does not formalize global existence, planar convergence, or the critical ODE asymptotics.
These are proved separately in the accompanying analytical report.
The local mathlib version is v4.24.0, before its module-header migration.
-/

open scoped BigOperators

noncomputable section

namespace GompertzQuantitative

/-- Exponential polynomial for a threshold of `r + 1` Poisson hits. -/
def partialExp (r : ℕ) (u : ℝ) : ℝ :=
  ∑ j ∈ Finset.range (r + 1), u ^ j / (j.factorial : ℝ)

/-- Survival of a single fresh Poisson threshold in its deterministic clock. -/
def thresholdSurvival (r : ℕ) (u : ℝ) : ℝ := Real.exp (-u) * partialExp r u

/-- The constant term bounds the exponential polynomial below. -/
theorem partialExp_ge_one (r : ℕ) (u : ℝ) (hu : 0 ≤ u) : 1 ≤ partialExp r u := by
  have h := Finset.single_le_sum (f := fun j : ℕ ↦ u ^ j / (j.factorial : ℝ))
    (s := Finset.range (r + 1)) (a := 0)
    (fun j _ ↦ div_nonneg (pow_nonneg hu j) (Nat.cast_nonneg _))
    (by simp)
  simpa [partialExp] using h

/-- The polynomial is bounded above by the exponential for a nonnegative clock. -/
theorem partialExp_le_exp (r : ℕ) (u : ℝ) (hu : 0 ≤ u) :
    partialExp r u ≤ Real.exp u := by
  exact Real.sum_le_exp_of_nonneg hu (r + 1)

/-- Adding the next threshold adds one term of the exponential series. -/
theorem partialExp_succ (r : ℕ) (u : ℝ) :
    partialExp (r + 1) u = partialExp r u + u ^ (r + 1) / ((r + 1).factorial : ℝ) := by
  simp only [partialExp, Finset.sum_range_succ]

/-- Differentiation of the finite exponential polynomial, including the zero-order case. -/
theorem partialExp_hasDerivAt (r : ℕ) (u : ℝ) :
    HasDerivAt (partialExp r) (partialExp r u - u ^ r / (r.factorial : ℝ)) u := by
  induction r with
  | zero =>
      have hfun : partialExp 0 = fun _ ↦ (1 : ℝ) := by
        funext v
        simp [partialExp]
      rw [hfun]
      simpa using (hasDerivAt_const u (1 : ℝ))
  | succ r ih =>
      have hterm := ((hasDerivAt_id u).pow (r + 1)).div_const
        (((r + 1).factorial : ℝ))
      have hcoef : ((r + 1 : ℕ) : ℝ) * u ^ r / ((r + 1).factorial : ℝ) =
          u ^ r / (r.factorial : ℝ) := by
        rw [Nat.factorial_succ, Nat.cast_mul, Nat.cast_add, Nat.cast_one]
        field_simp
      have hh := ih.add hterm
      convert hh using 1
      · funext v
        exact partialExp_succ r v
      · simp only [Nat.add_sub_cancel, mul_one] at *
        simp only [id_eq] at hh
        rw [partialExp_succ]
        simp only [id_eq]
        rw [hcoef]
        linarith

/-- Single-threshold survival stays strictly positive for every finite clock. -/
theorem thresholdSurvival_pos (r : ℕ) (u : ℝ) (hu : 0 ≤ u) :
    0 < thresholdSurvival r u := by
  exact mul_pos (Real.exp_pos _) (lt_of_lt_of_le zero_lt_one (partialExp_ge_one r u hu))

/-- The clock derivative of the Poisson threshold survival is its negative Erlang density. -/
theorem thresholdSurvival_hasDerivAt (r : ℕ) (u : ℝ) :
    HasDerivAt (thresholdSurvival r)
      (-Real.exp (-u) * u ^ r / (r.factorial : ℝ)) u := by
  have he : HasDerivAt (fun v : ℝ ↦ Real.exp (-v)) (-Real.exp (-u)) u := by
    simpa using ((hasDerivAt_id u).neg).exp
  convert he.mul (partialExp_hasDerivAt r u) using 1
  ring

/-- Exact differentiation of the survival of the first of `N + 1` independent thresholds. -/
theorem finite_survival_hasDerivAt (r N : ℕ) (U : ℝ → ℝ) (a t d : ℝ)
    (hU : HasDerivAt U d t) :
    HasDerivAt (fun v ↦ thresholdSurvival r (a * U v) ^ (N + 1))
      (-(N + 1 : ℝ) * thresholdSurvival r (a * U t) ^ N *
        Real.exp (-(a * U t)) * (a * U t) ^ r * a * d / (r.factorial : ℝ)) t := by
  have hh := ((thresholdSurvival_hasDerivAt r (a * U t)).comp t
    (hU.const_mul a)).pow (N + 1)
  convert hh using 1
  simp only [Nat.add_sub_cancel, Function.comp_apply, Nat.cast_add, Nat.cast_one]
  ring

/-- Cancellation of the finite-survival derivative gives the exact hazard polynomial. -/
theorem finite_hazard_quotient (r N : ℕ) (u a d : ℝ) (hu : 0 ≤ u) :
    -(-(N + 1 : ℝ) * thresholdSurvival r u ^ N * Real.exp (-u) * u ^ r * a * d /
        (r.factorial : ℝ)) / thresholdSurvival r u ^ (N + 1) =
      (N + 1 : ℝ) * a * u ^ r * d / ((r.factorial : ℝ) * partialExp r u) := by
  have hQ := (thresholdSurvival_pos r u hu).ne'
  have hE := (lt_of_lt_of_le zero_lt_one (partialExp_ge_one r u hu)).ne'
  have hf : (r.factorial : ℝ) ≠ 0 := by positivity
  rw [pow_succ]
  field_simp [hQ, hE, hf]
  simp only [thresholdSurvival]
  ring

/-- The rare-channel normalization removes all explicit population factors from the numerator. -/
theorem normalized_hazard (r : ℕ) (n a U d : ℝ) (hscale : n * a ^ (r + 1) = 1) :
    n * a * (a * U) ^ r * d = U ^ r * d := by
  calc
    n * a * (a * U) ^ r * d = (n * a ^ (r + 1)) * U ^ r * d := by
      rw [mul_pow, pow_succ]
      ring
    _ = U ^ r * d := by rw [hscale, one_mul]

/-- Error bound for the exact finite-population Gompertz ratio.
Here `z` is the decaying initial transient and `u` is the local clock. -/
theorem finite_gompertz_error (r : ℕ) (u z : ℝ) (hu : 0 ≤ u)
    (hz : 0 ≤ z) (hz1 : z ≤ 1) :
    0 ≤ 1 - (1 - z) ^ r / partialExp r u ∧
      1 - (1 - z) ^ r / partialExp r u ≤ (r : ℝ) * z + u := by
  have hE := partialExp_ge_one r u hu
  have hEp : 0 < partialExp r u := by linarith
  have hp0 : 0 ≤ (1 - z) ^ r := pow_nonneg (by linarith) r
  have hp1 : (1 - z) ^ r ≤ 1 := pow_le_one₀ (by linarith) (by linarith)
  have hB := one_add_mul_le_pow (a := -z) (by linarith : (-2 : ℝ) ≤ -z) r
  have hBern : 1 - (r : ℝ) * z ≤ (1 - z) ^ r := by
    simpa [sub_eq_add_neg, mul_neg] using hB
  have hinv : Real.exp (-u) ≤ 1 / partialExp r u := by
    apply (le_div_iff₀ hEp).2
    calc
      Real.exp (-u) * partialExp r u ≤ Real.exp (-u) * Real.exp u :=
        mul_le_mul_of_nonneg_left (partialExp_le_exp r u hu) (Real.exp_pos _).le
      _ = 1 := by rw [← Real.exp_add]; simp
  have hexp : 1 - u ≤ Real.exp (-u) := by
    have hh := Real.add_one_le_exp (-u)
    linarith
  have hlo : (1 - z) ^ r - u ≤ (1 - z) ^ r / partialExp r u := by
    calc
      (1 - z) ^ r - u ≤ (1 - z) ^ r * (1 - u) := by nlinarith
      _ ≤ (1 - z) ^ r * Real.exp (-u) := mul_le_mul_of_nonneg_left hexp hp0
      _ ≤ (1 - z) ^ r * (1 / partialExp r u) := mul_le_mul_of_nonneg_left hinv hp0
      _ = (1 - z) ^ r / partialExp r u := by ring
  constructor
  · have hh : (1 - z) ^ r / partialExp r u ≤ 1 := (div_le_one hEp).2 (by linarith)
    linarith
  · linarith

/-- Generic propagation of clock and activity envelopes into finite-population hazard bounds. -/
theorem hazard_envelope (r : ℕ) (u v w η ζ : ℝ) (hu : 0 ≤ u)
    (hη : η < 1) (hζ : ζ < 1) (hv : 1 - η ≤ v) (hv' : v ≤ 1 + η)
    (hw : 1 - ζ ≤ w) (hw' : w ≤ 1 + ζ) :
    (1 - η) ^ r * (1 - ζ) * Real.exp (-u) ≤ v ^ r * w / partialExp r u ∧
      v ^ r * w / partialExp r u ≤ (1 + η) ^ r * (1 + ζ) := by
  have hv0 : 0 ≤ v := by linarith
  have hw0 : 0 ≤ w := by linarith
  have hE := partialExp_ge_one r u hu
  have hEp : 0 < partialExp r u := by linarith
  have hlo : (1 - η) ^ r * (1 - ζ) ≤ v ^ r * w :=
    mul_le_mul (pow_le_pow_left₀ (by linarith) hv r) hw (by linarith)
      (pow_nonneg (by linarith) r)
  have hhi : v ^ r * w ≤ (1 + η) ^ r * (1 + ζ) :=
    mul_le_mul (pow_le_pow_left₀ hv0 hv' r) hw' hw0 (pow_nonneg (by linarith) r)
  have hinv : Real.exp (-u) * partialExp r u ≤ 1 := by
    calc
      _ ≤ Real.exp (-u) * Real.exp u :=
        mul_le_mul_of_nonneg_left (partialExp_le_exp r u hu) (Real.exp_pos _).le
      _ = 1 := by rw [← Real.exp_add]; simp
  constructor
  · apply (le_div_iff₀ hEp).2
    calc
      _ = ((1 - η) ^ r * (1 - ζ)) * (Real.exp (-u) * partialExp r u) := by ring
      _ ≤ ((1 - η) ^ r * (1 - ζ)) * 1 :=
        mul_le_mul_of_nonneg_left hinv (mul_nonneg (pow_nonneg (by linarith) r)
          (by linarith))
      _ ≤ v ^ r * w := by simpa using hlo
  · apply le_trans ((div_le_iff₀ hEp).2 ?_) hhi
    exact le_mul_of_one_le_right (mul_nonneg (pow_nonneg hv0 r) hw0) hE

/-- A bounded nonlinear perturbation enters the resource budget additively. -/
theorem nonlinear_budget (s β k R x J₀ q μ c e : ℝ) (hc : c ≠ 0) :
    (s + β * x - k * R * x) - (J₀ + q * x + e - μ * R - c * k * R * x) / c =
      (β - q / c) * (x - R / c) + s - J₀ / c +
        (β - q / c + μ) * R / c - e / c := by
  field_simp [hc]
  ring

/-- At the critical adaptive slope, subtracting the critical resource gives a triangular forcing. -/
theorem critical_shift (s β k R x μ c Δ : ℝ) (hk : k ≠ 0) :
    c * s + μ * β / k + Δ + c * β * x - μ * R - c * k * R * x =
      c * s + Δ - (μ + c * k * x) * (R - β / k) := by
  field_simp [hk]
  ring

/-- The critical budget derivative includes the resource loss term. -/
theorem critical_budget (s x k E μ c Δ : ℝ) (hc : c ≠ 0) :
    (s - k * x * E) - (c * s + Δ - (μ + c * k * x) * E) / c =
      (-Δ + μ * E) / c := by
  field_simp [hc]
  ring

/-- At a zero damage derivative on or below the critical boundary, curvature is positive. -/
theorem critical_curvature (s x k E μ c Δ : ℝ)
    (hstationary : s - k * x * E = 0) :
    -k * x * (c * s + Δ - (μ + c * k * x) * E) = μ * s - k * x * Δ := by
  have he : k * x * E = s := by linarith
  nlinarith [congrArg (fun z : ℝ ↦ μ * z) he,
    congrArg (fun z : ℝ ↦ (c * k * x) * z) he]

/-- A positive stationary damage value at the critical slope requires positive excess supply. -/
theorem critical_stationary_root (s x k E μ c Δ : ℝ)
    (hx : s - k * x * E = 0)
    (hE : c * s + Δ - (μ + c * k * x) * E = 0) :
    k * x * Δ = μ * s := by
  linear_combination k * x * hE - (μ + c * k * x) * hx

end GompertzQuantitative
