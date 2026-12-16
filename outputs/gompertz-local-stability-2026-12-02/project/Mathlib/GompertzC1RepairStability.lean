import Mathlib.GompertzGeneralRepairStability

noncomputable section

open GompertzGeneralRepairStability GompertzLocalStability

namespace GompertzC1RepairStability

/-- A real linear functional on the plane is reconstructed from its two partial derivatives. -/
theorem row_reconstruct (L : (ℝ × ℝ) →L[ℝ] ℝ) :
    L = row (L (1, 0)) (L (0, 1)) := by
  apply ContinuousLinearMap.ext
  intro z
  have hz : z = z.1 • ((1, 0) : ℝ × ℝ) + z.2 • ((0, 1) : ℝ × ℝ) := by
    ext <;> simp
  change L z = L (1, 0) * z.1 + L (0, 1) * z.2
  calc
    _ = L (z.1 • ((1, 0) : ℝ × ℝ) + z.2 • ((0, 1) : ℝ × ℝ)) := congrArg L hz
    _ = z.1 * L (1, 0) + z.2 * L (0, 1) := by
      rw [L.map_add, L.map_smul, L.map_smul]
      rfl
    _ = _ := by ring

/-- Public criterion for arbitrary continuously differentiable replenishment.
The partial derivative in the trace and the derivative of the nullcline balance
are computed from `J` itself. No derivative matrix is supplied as an assumption. -/
theorem c1_repair_local_stability (J : (ℝ × ℝ) → ℝ)
    (s β k μ c xe Re : ℝ) (hJ : ContDiff ℝ 1 J)
    (hxe : 0 < xe) (hk : 0 < k)
    (hxstat : s + β * xe - k * Re * xe = 0)
    (hRstat : J (xe, Re) - μ * Re - c * k * Re * xe = 0)
    (hPhi : 0 < deriv (balance J s β k μ c) xe)
    (htrace : -s / xe - μ - c * k * xe + (fderiv ℝ J (xe, Re)) (0, 1) < 0) :
    LocalExpStable (GompertzRepairField.field J s β k μ c) (xe, Re) := by
  have hd := (hJ.differentiable_one (xe, Re)).hasFDerivAt
  rw [row_reconstruct (fderiv ℝ J (xe, Re))] at hd
  exact arbitrary_repair_local_stability J s β k μ c xe Re
    ((fderiv ℝ J (xe, Re)) (1, 0)) ((fderiv ℝ J (xe, Re)) (0, 1))
    hJ.locallyLipschitz hxe hk hxstat hRstat hd hPhi htrace

end GompertzC1RepairStability
