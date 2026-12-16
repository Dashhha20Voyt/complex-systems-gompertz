import Mathlib.GompertzODE

/-!
# From forward repair trajectories to exponential damage and mortality windows

Theorems in this module derive the exponential amplitude from the actual budget ODE.
They do not postulate exponential damage as an input. Forward trajectory existence is
kept separate from these a priori estimates.
-/

noncomputable section

open Filter Set
open scoped Topology

namespace GompertzGrowth

/-- A bounded resource correction transfers the budget-mode error to actual damage. -/
theorem transfer_resource_error (x R : ℝ → ℝ) (C b G M c : ℝ) (hc : 0 < c)
    (hR : ∀ t, 0 ≤ t → 0 ≤ R t ∧ R t ≤ M)
    (he : ∀ t, 0 ≤ t → |x t - R t / c - C * Real.exp (b * t)| ≤ G) :
    ∀ t, 0 ≤ t → |x t - C * Real.exp (b * t)| ≤ G + M / c := by
  intro t ht
  have hr := hR t ht
  have hd : 0 ≤ R t / c := div_nonneg hr.1 hc.le
  calc
    _ = |(x t - R t / c - C * Real.exp (b * t)) + R t / c| := by congr 1; ring
    _ ≤ |x t - R t / c - C * Real.exp (b * t)| + |R t / c| := abs_add_le _ _
    _ ≤ G + M / c := by
      rw [abs_of_nonneg hd]
      exact add_le_add (he t ht) (div_le_div_of_nonneg_right hr.2 hc.le)

/-- The full budget equation yields a nonnegative exponential amplitude and a uniform error. -/
theorem growth_from_budget (x R g : ℝ → ℝ) (b G M c : ℝ) (hb : 0 < b)
    (hG : 0 ≤ G) (hc : 0 < c) (hg : ContinuousOn g (Ici 0))
    (hx : ∀ t, 0 ≤ t → 0 ≤ x t)
    (hR : ∀ t, 0 ≤ t → 0 ≤ R t ∧ R t ≤ M)
    (hy : ∀ t, 0 ≤ t → HasDerivWithinAt (fun u ↦ x u - R u / c)
      (b * (x t - R t / c) + g t) (Ici 0) t)
    (hbound : ∀ t, 0 ≤ t → |g t| ≤ G) :
    ∃ C : ℝ, 0 ≤ C ∧ |C - (x 0 - R 0 / c)| ≤ G / b ∧
      ∀ t, 0 ≤ t → |x t - C * Real.exp (b * t)| ≤ G / b + M / c := by
  obtain ⟨C, hlim, hC, herr⟩ :=
    GompertzODE.bounded_forcing_exponential_amplitude
      (fun t ↦ x t - R t / c) g b G hb hG hg hy hbound
  have hactual := transfer_resource_error x R C b (G / b) M c hc hR herr
  exact ⟨C, GompertzODE.amplitude_nonneg x C b (G / b + M / c) hb hx hactual, hC,
    hactual⟩

/-- The initial-state certificate guarantees strict positivity of the derived amplitude. -/
theorem amplitude_positive_of_certificate (C x₀ R₀ c G b : ℝ)
    (hamp : |C - (x₀ - R₀ / c)| ≤ G / b)
    (hcertificate : 0 < x₀ - R₀ / c - G / b) : 0 < C := by
  have hh := (abs_le.mp hamp).1
  linarith

/-- A uniform damage error propagates through the exposure ODE with an explicit transient. -/
theorem exposure_error_from_damage (x U : ℝ → ℝ) (C b κ D L : ℝ)
    (hκ : 0 ≤ κ) (hD : 0 ≤ D) (hscale : b * D = κ * C) (hU0 : U 0 = 0)
    (hU : ∀ t, 0 ≤ t → HasDerivWithinAt U (κ * x t) (Ici 0) t)
    (hx : ∀ t, 0 ≤ t → |x t - C * Real.exp (b * t)| ≤ L) :
    ∀ t, 0 ≤ t → |U t - D * Real.exp (b * t)| ≤ D + κ * L * t := by
  let F : ℝ → ℝ := fun t ↦ U t - D * (Real.exp (b * t) - 1)
  let d : ℝ → ℝ := fun t ↦ κ * (x t - C * Real.exp (b * t))
  have hF : ∀ t, 0 ≤ t → HasDerivWithinAt F (d t) (Ici 0) t := by
    intro t ht
    have he : HasDerivAt (fun u : ℝ ↦ D * (Real.exp (b * u) - 1))
        (D * (Real.exp (b * t) * b)) t := by
      simpa using ((((hasDerivAt_id t).const_mul b).exp).sub_const 1).const_mul D
    convert (hU t ht).sub he.hasDerivWithinAt using 1
    dsimp [d]
    nlinarith [congrArg (fun z : ℝ ↦ z * Real.exp (b * t)) hscale]
  have hzero : F 0 = 0 := by simp [F, hU0]
  have hb : ∀ t, 0 ≤ t → |d t| ≤ κ * L := by
    intro t ht
    dsimp [d]
    rw [abs_mul, abs_of_nonneg hκ]
    exact mul_le_mul_of_nonneg_left (hx t ht) hκ
  intro t ht
  have hp := GompertzODE.scalar_comparison F d 0 (κ * L) t ht hF
    (fun u hu ↦ by have hh := (abs_le.mp (hb u hu)).2; simpa using hh)
  have hn := GompertzODE.scalar_comparison (fun u ↦ -F u) (fun u ↦ -d u) 0 (κ * L)
    t ht (fun u hu ↦ (hF u hu).neg)
    (fun u hu ↦ by have hh := (abs_le.mp (hb u hu)).1; dsimp; linarith)
  simp only [gronwallBound_K0, hzero, neg_zero, zero_add] at hp hn
  have habs : |F t| ≤ κ * L * t := abs_le.mpr ⟨by linarith, hp⟩
  calc
    _ = |F t - D| := by dsimp [F]; congr 1; ring
    _ ≤ |F t| + |D| := abs_sub _ _
    _ ≤ D + κ * L * t := by rw [abs_of_nonneg hD]; linarith

/-- Absolute errors imply the two relative envelopes needed by the hazard theorem. -/
theorem relative_bounds (X Y e : ℝ) (hY : 0 < Y) (he : |X - Y| ≤ e) :
    1 - e / Y ≤ X / Y ∧ X / Y ≤ 1 + e / Y := by
  have hh := abs_le.mp he
  constructor
  · apply (le_div_iff₀ hY).2
    have hd : e / Y * Y = e := div_mul_cancel₀ _ hY.ne'
    nlinarith
  · apply (div_le_iff₀ hY).2
    have hd : e / Y * Y = e := div_mul_cancel₀ _ hY.ne'
    nlinarith

end GompertzGrowth
