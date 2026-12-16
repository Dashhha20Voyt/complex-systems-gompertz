import Mathlib.GompertzWindow

/-!
# Observable Gompertz-window bounds using only amplitude certificates
-/

noncomputable section

open Set

namespace GompertzConservativeWindow

/-- Integrating an upper exponential damage envelope gives the computable exposure upper bound. -/
theorem exposure_upper (x U : ℝ → ℝ) (κ C b L : ℝ) (hκ : 0 ≤ κ) (hb : b ≠ 0)
    (hU0 : U 0 = 0)
    (hU : ∀ t, 0 ≤ t → HasDerivWithinAt U (κ * x t) (Ici 0) t)
    (hx : ∀ t, 0 ≤ t → x t ≤ C * Real.exp (b * t) + L) :
    ∀ t, 0 ≤ t → U t ≤ κ * (C / b * (Real.exp (b * t) - 1) + L * t) := by
  let D := κ * C / b
  let F : ℝ → ℝ := fun t ↦ U t - D * (Real.exp (b * t) - 1)
  let d : ℝ → ℝ := fun t ↦ κ * (x t - C * Real.exp (b * t))
  have hF : ∀ t, 0 ≤ t → HasDerivWithinAt F (d t) (Ici 0) t := by
    intro t ht
    have he := ((((hasDerivAt_id t).const_mul b).exp).sub_const 1).const_mul D
    convert (hU t ht).sub he.hasDerivWithinAt using 1
    dsimp [d, D]
    field_simp [hb]
  have h0 : F 0 = 0 := by simp [F, hU0]
  intro t ht
  have hh := GompertzODE.scalar_comparison F d 0 (κ * L) t ht hF (by
    intro u hu
    have hm := mul_le_mul_of_nonneg_left (hx u hu) hκ
    dsimp [d]
    nlinarith)
  simp only [gronwallBound_K0, h0, zero_add] at hh
  dsimp [F, D] at hh
  rw [show κ * (C / b * (Real.exp (b * t) - 1) + L * t) =
      κ * C / b * (Real.exp (b * t) - 1) + κ * L * t by ring]
  linarith

/-- Conservative amplitude bounds imply the report's computable hazard envelope.
The unknown amplitude appears only in the reference hazard, not in the error bounds. -/
theorem conservative_window (x U : ℝ → ℝ) (r : ℕ) (a κ C Cmin Cmax b L t : ℝ)
    (ha : 0 ≤ a) (hκ : 0 < κ) (hCmin : 0 < Cmin) (hClo : Cmin ≤ C)
    (hChi : C ≤ Cmax) (hb : 0 < b) (hL : 0 ≤ L) (ht : 0 ≤ t)
    (hU0 : U 0 = 0) (hxpos : ∀ u, 0 ≤ u → 0 ≤ x u)
    (hU : ∀ u, 0 ≤ u → HasDerivWithinAt U (κ * x u) (Ici 0) u)
    (hxerr : ∀ u, 0 ≤ u → |x u - C * Real.exp (b * u)| ≤ L)
    (hη : (1 + b * L * t / Cmin) / Real.exp (b * t) < 1)
    (hζ : L / (Cmin * Real.exp (b * t)) < 1) :
    let D := κ * C / b
    let η := (1 + b * L * t / Cmin) / Real.exp (b * t)
    let ζ := L / (Cmin * Real.exp (b * t))
    let Ubar := κ * (Cmax / b * (Real.exp (b * t) - 1) + L * t)
    U t ≤ Ubar ∧
    ((1 - η) ^ r * (1 - ζ) * Real.exp (-(a * Ubar)) ≤
      GompertzWindow.finiteHazard r a κ x U t / GompertzWindow.referenceHazard r κ C D b t ∧
    GompertzWindow.finiteHazard r a κ x U t / GompertzWindow.referenceHazard r κ C D b t ≤
      (1 + η) ^ r * (1 + ζ)) := by
  dsimp only
  have hC : 0 < C := hCmin.trans_le hClo
  have hD : 0 < κ * C / b := div_pos (mul_pos hκ hC) hb
  have hscale : b * (κ * C / b) = κ * C := by field_simp
  have hxupper : ∀ u, 0 ≤ u → x u ≤ Cmax * Real.exp (b * u) + L := by
    intro u hu
    have hh := (abs_le.mp (hxerr u hu)).2
    have hm := mul_le_mul_of_nonneg_right hChi (Real.exp_pos (b * u)).le
    linarith
  have hUb := exposure_upper x U κ Cmax b L hκ.le hb.ne' hU0 hU hxupper t ht
  have hUerr := GompertzGrowth.exposure_error_from_damage x U C b κ (κ * C / b) L
    hκ.le hD.le hscale hU0 hU hxerr t ht
  have hUr := GompertzGrowth.relative_bounds (U t) ((κ * C / b) * Real.exp (b * t))
    (κ * C / b + κ * L * t) (mul_pos hD (Real.exp_pos _)) hUerr
  have hxr := GompertzGrowth.relative_bounds (x t) (C * Real.exp (b * t)) L
    (mul_pos hC (Real.exp_pos _)) (hxerr t ht)
  have hζle : L / (C * Real.exp (b * t)) ≤ L / (Cmin * Real.exp (b * t)) :=
    div_le_div_of_nonneg_left hL (mul_pos hCmin (Real.exp_pos _))
      (mul_le_mul_of_nonneg_right hClo (Real.exp_pos _).le)
  have hηeq : (κ * C / b + κ * L * t) / ((κ * C / b) * Real.exp (b * t)) =
      (1 + b * L * t / C) / Real.exp (b * t) := by
    field_simp [hb.ne', hκ.ne', hC.ne']
  have hηle : (κ * C / b + κ * L * t) / ((κ * C / b) * Real.exp (b * t)) ≤
      (1 + b * L * t / Cmin) / Real.exp (b * t) := by
    rw [hηeq]
    exact div_le_div_of_nonneg_right (add_le_add_left
      (div_le_div_of_nonneg_left (by positivity) hCmin hClo) 1) (Real.exp_pos _).le
  have hm := GompertzUniversality.monotoneOn_of_nonnegative_derivative U
    (fun u ↦ κ * x u) hU (fun u hu ↦ mul_nonneg hκ.le (hxpos u hu))
  have hUp : 0 ≤ U t := by
    have hh : U 0 ≤ U t := hm (by simp) ht ht
    simpa only [hU0] using hh
  have hu := mul_nonneg ha hUp
  have hh := GompertzQuantitative.hazard_envelope r (a * U t)
    (U t / ((κ * C / b) * Real.exp (b * t))) (x t / (C * Real.exp (b * t)))
    ((1 + b * L * t / Cmin) / Real.exp (b * t)) (L / (Cmin * Real.exp (b * t)))
    hu hη hζ (by linarith [hUr.1]) (by linarith [hUr.2])
    (by linarith [hxr.1]) (by linarith [hxr.2])
  rw [← GompertzWindow.hazard_ratio_identity r a κ C (κ * C / b) b t x U hκ hC hD hu]
    at hh
  refine ⟨hUb, ?_, hh.2⟩
  apply le_trans ?_ hh.1
  apply mul_le_mul_of_nonneg_left ?_ (mul_nonneg
    (pow_nonneg (by linarith : 0 ≤ 1 - (1 + b * L * t / Cmin) / Real.exp (b * t)) r)
    (by linarith))
  exact Real.exp_le_exp.mpr (neg_le_neg (mul_le_mul_of_nonneg_left hUb ha))

end GompertzConservativeWindow
