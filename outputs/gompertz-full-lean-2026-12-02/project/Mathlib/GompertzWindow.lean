import Mathlib.GompertzGrowth

/-!
# Quantitative mortality window derived from the damage and exposure ODEs
-/

noncomputable section

open Set Filter
open scoped Topology

namespace GompertzWindow

/-- The exact hazard after rare-channel normalization. -/
def finiteHazard (r : ℕ) (a κ : ℝ) (x U : ℝ → ℝ) (t : ℝ) : ℝ :=
  U t ^ r * (κ * x t) /
    ((r.factorial : ℝ) * GompertzQuantitative.partialExp r (a * U t))

/-- The reference hazard for the derived exponential damage mode. -/
def referenceHazard (r : ℕ) (κ C D b t : ℝ) : ℝ :=
  (D * Real.exp (b * t)) ^ r * (κ * (C * Real.exp (b * t))) / (r.factorial : ℝ)

/-- The reference hazard is exactly Gompertz, with logarithmic slope `(r+1)*b`. -/
theorem reference_is_gompertz (r : ℕ) (κ C D b t : ℝ) :
    referenceHazard r κ C D b t =
      (D ^ r * κ * C / (r.factorial : ℝ)) * Real.exp ((r + 1 : ℝ) * b * t) := by
  have he : Real.exp ((r + 1 : ℝ) * b * t) = Real.exp (b * t) ^ (r + 1) := by
    rw [show (r + 1 : ℝ) * b * t = ((r + 1 : ℕ) : ℝ) * (b * t) by push_cast; ring]
    rw [Real.exp_nat_mul]
  dsimp [referenceHazard]
  rw [he, mul_pow, pow_succ]
  ring

/-- The actual hazard/reference ratio is the product of the two relative trajectory errors
and the exact finite-channel correction. -/
theorem hazard_ratio_identity (r : ℕ) (a κ C D b t : ℝ) (x U : ℝ → ℝ)
    (hκ : 0 < κ) (hC : 0 < C) (hD : 0 < D) (hu : 0 ≤ a * U t) :
    finiteHazard r a κ x U t / referenceHazard r κ C D b t =
      (U t / (D * Real.exp (b * t))) ^ r * (x t / (C * Real.exp (b * t))) /
        GompertzQuantitative.partialExp r (a * U t) := by
  have hP : GompertzQuantitative.partialExp r (a * U t) ≠ 0 :=
    (lt_of_lt_of_le zero_lt_one (GompertzQuantitative.partialExp_ge_one r _ hu)).ne'
  have hfact : (r.factorial : ℝ) ≠ 0 := by positivity
  dsimp [finiteHazard, referenceHazard]
  rw [div_pow]
  field_simp [hP, hfact, hκ.ne', hC.ne', hD.ne', Real.exp_ne_zero]

/-- An all-time absolute damage error implies a finite-time Gompertz hazard envelope.
The exposure error is derived by integrating its differential equation. -/
theorem damage_to_hazard_window (x U : ℝ → ℝ) (r : ℕ) (a κ C D b L : ℝ)
    (ha : 0 ≤ a) (hκ : 0 < κ) (hC : 0 < C) (hD : 0 < D)
    (hscale : b * D = κ * C) (hU0 : U 0 = 0)
    (hxpos : ∀ t, 0 ≤ t → 0 ≤ x t)
    (hU : ∀ t, 0 ≤ t → HasDerivWithinAt U (κ * x t) (Ici 0) t)
    (hxerr : ∀ t, 0 ≤ t → |x t - C * Real.exp (b * t)| ≤ L)
    (t : ℝ) (ht : 0 ≤ t)
    (hη : (D + κ * L * t) / (D * Real.exp (b * t)) < 1)
    (hζ : L / (C * Real.exp (b * t)) < 1) :
    let η := (D + κ * L * t) / (D * Real.exp (b * t))
    let ζ := L / (C * Real.exp (b * t))
    (1 - η) ^ r * (1 - ζ) * Real.exp (-(a * U t)) ≤
      finiteHazard r a κ x U t / referenceHazard r κ C D b t ∧
    finiteHazard r a κ x U t / referenceHazard r κ C D b t ≤
      (1 + η) ^ r * (1 + ζ) := by
  dsimp only
  have hUerr := GompertzGrowth.exposure_error_from_damage x U C b κ D L
    hκ.le hD.le hscale hU0 hU hxerr t ht
  have hUrelative := GompertzGrowth.relative_bounds (U t) (D * Real.exp (b * t))
    (D + κ * L * t) (mul_pos hD (Real.exp_pos _)) hUerr
  have hxrelative := GompertzGrowth.relative_bounds (x t) (C * Real.exp (b * t)) L
    (mul_pos hC (Real.exp_pos _)) (hxerr t ht)
  have hUmono := GompertzUniversality.monotoneOn_of_nonnegative_derivative U
    (fun t ↦ κ * x t) hU (fun t ht ↦ mul_nonneg hκ.le (hxpos t ht))
  have hUpos : 0 ≤ U t := by
    have hh : U 0 ≤ U t := hUmono (by simp) ht ht
    simpa only [hU0] using hh
  have hu := mul_nonneg ha hUpos
  rw [hazard_ratio_identity r a κ C D b t x U hκ hC hD hu]
  exact GompertzQuantitative.hazard_envelope r (a * U t)
    (U t / (D * Real.exp (b * t))) (x t / (C * Real.exp (b * t)))
    ((D + κ * L * t) / (D * Real.exp (b * t))) (L / (C * Real.exp (b * t)))
    hu hη hζ hUrelative.1 hUrelative.2 hxrelative.1 hxrelative.2

end GompertzWindow
