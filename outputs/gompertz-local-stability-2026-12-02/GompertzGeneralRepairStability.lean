import Mathlib.GompertzLocalStability
import Mathlib.GompertzRepairField
import Mathlib.Analysis.Calculus.Deriv.Inv

/-!
# Nonlinear local stability for arbitrary replenishment

The derivative along the damage nullcline and the trace are sufficient for local
exponential stability. No affine form or global source-growth bound is assumed.
-/

noncomputable section

open GompertzLocalQuadratic GompertzLocalLinearization GompertzLocalStability

namespace GompertzGeneralRepairStability

def row (Jx JR : ℝ) : (ℝ × ℝ) →L[ℝ] ℝ :=
  Jx • ContinuousLinearMap.fst ℝ ℝ ℝ + JR • ContinuousLinearMap.snd ℝ ℝ ℝ

def damageNullcline (s β k x : ℝ) : ℝ := (β + s / x) / k

def balance (J : (ℝ × ℝ) → ℝ) (s β k μ c x : ℝ) : ℝ :=
  J (x, damageNullcline s β k x) - (μ + c * k * x) * damageNullcline s β k x

/-- Full Frechet derivative of the nonlinear damage-repair field. -/
theorem field_hasFDerivAt (J : (ℝ × ℝ) → ℝ) (s β k μ c Jx JR : ℝ)
    (ze : ℝ × ℝ) (hJ : HasFDerivAt J (row Jx JR) ze) :
    HasFDerivAt (GompertzRepairField.field J s β k μ c)
      (matrix (β - k * ze.2) (-k * ze.1)
        (Jx - c * k * ze.2) (JR - μ - c * k * ze.1)) ze := by
  have hx := (ContinuousLinearMap.fst ℝ ℝ ℝ).hasFDerivAt (x := ze)
  have hR := (ContinuousLinearMap.snd ℝ ℝ ℝ).hasFDerivAt (x := ze)
  have h₁ := ((hasFDerivAt_const s ze).add (hx.const_mul β)).sub ((hR.mul hx).const_mul k)
  have h₂ := (hJ.sub (hR.const_mul μ)).sub ((hR.mul hx).const_mul (c * k))
  convert h₁.prodMk h₂ using 1
  · ext z <;> dsimp [GompertzRepairField.field] <;> ring
  · ext z <;> simp [matrix, row] <;> ring

/-- The derivative of the actual nullcline balance is obtained by the chain rule. -/
theorem balance_hasDerivAt (J : (ℝ × ℝ) → ℝ) (s β k μ c xe Re Jx JR : ℝ)
    (hxe : xe ≠ 0) (hk : k ≠ 0)
    (hstat : s + β * xe - k * Re * xe = 0)
    (hJ : HasFDerivAt J (row Jx JR) (xe, Re)) :
    HasDerivAt (balance J s β k μ c)
      (Jx - c * k * Re + (JR - μ - c * k * xe) * (-s / (k * xe ^ 2))) xe := by
  have hRe : damageNullcline s β k xe = Re := by
    dsimp [damageNullcline]
    field_simp [hk, hxe]
    nlinarith [hstat]
  have hρ : HasDerivAt (damageNullcline s β k) (-s / (k * xe ^ 2)) xe := by
    convert ((((hasDerivAt_id xe).inv hxe).const_mul s).const_add β).div_const k using 1
    dsimp only [id_eq]
    ring
  have hJ' : HasFDerivAt J (row Jx JR) (xe, damageNullcline s β k xe) := by
    simpa only [hRe] using hJ
  have hc := hJ'.comp_hasDerivAt xe ((hasDerivAt_id xe).prodMk hρ)
  have hp := (((hasDerivAt_id xe).const_mul (c * k)).const_add μ).mul hρ
  convert hc.sub hp using 1
  dsimp [row]
  rw [hRe]
  ring

/-- The report's nullcline and trace criterion proves stability of the nonlinear ODE.
It also constructs forward solutions and controls every solution with sufficiently
small initial displacement. The conditions are sufficient, not claimed necessary. -/
theorem arbitrary_repair_local_stability (J : (ℝ × ℝ) → ℝ)
    (s β k μ c xe Re Jx JR : ℝ)
    (hLip : LocallyLipschitz J) (hxe : 0 < xe) (hk : 0 < k)
    (hxstat : s + β * xe - k * Re * xe = 0)
    (hRstat : J (xe, Re) - μ * Re - c * k * Re * xe = 0)
    (hJ : HasFDerivAt J (row Jx JR) (xe, Re))
    (hPhi : 0 < deriv (balance J s β k μ c) xe)
    (htrace : -s / xe - μ - c * k * xe + JR < 0) :
    LocalExpStable (GompertzRepairField.field J s β k μ c) (xe, Re) := by
  let a := β - k * Re
  let b := -k * xe
  let C := Jx - c * k * Re
  let d := JR - μ - c * k * xe
  have ha : a = -s / xe := by
    dsimp [a]
    field_simp [hxe.ne']
    nlinarith [hxstat]
  have hPhiD := (balance_hasDerivAt J s β k μ c xe Re Jx JR hxe.ne' hk.ne' hxstat hJ).deriv
  have hdet : det a b C d = k * xe * deriv (balance J s β k μ c) xe := by
    rw [hPhiD]
    dsimp [det]
    rw [ha]
    dsimp [b, C, d]
    field_simp [hxe.ne', hk.ne']
    ring
  have htr : a + d < 0 := by
    rw [ha]
    dsimp [d]
    linarith
  have hD : 0 < det a b C d := by rw [hdet]; positivity
  have hzero : GompertzRepairField.field J s β k μ c (xe, Re) = 0 := by
    ext <;> dsimp [GompertzRepairField.field] <;> assumption
  exact hurwitz_local_exp_stable (GompertzRepairField.field J s β k μ c)
    (xe, Re) a b C d (GompertzRepairField.field_locally_lipschitz J s β k μ c hLip)
    hzero (field_hasFDerivAt J s β k μ c Jx JR (xe, Re) hJ) hD htr

end GompertzGeneralRepairStability
