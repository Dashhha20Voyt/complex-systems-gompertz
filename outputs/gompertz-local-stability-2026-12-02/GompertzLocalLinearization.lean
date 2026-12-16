import Mathlib.GompertzLocalDissipation
import Mathlib.Analysis.Calculus.FDeriv.Basic

noncomputable section

open Set Filter Metric
open scoped Topology
open GompertzLocalQuadratic GompertzLocalDissipation

namespace GompertzLocalLinearization

/-- The continuous linear map represented by a real two by two matrix. -/
def matrix (a b c d : ℝ) : (ℝ × ℝ) →L[ℝ] (ℝ × ℝ) :=
  (a • ContinuousLinearMap.fst ℝ ℝ ℝ + b • ContinuousLinearMap.snd ℝ ℝ ℝ).prod
    (c • ContinuousLinearMap.fst ℝ ℝ ℝ + d • ContinuousLinearMap.snd ℝ ℝ ℝ)

theorem matrix_apply (a b c d : ℝ) (z : ℝ × ℝ) :
    matrix a b c d z = (a * z.1 + b * z.2, c * z.1 + d * z.2) := by
  rfl

/-- Differentiability at an equilibrium gives a genuine nonlinear Lyapunov neighborhood. -/
theorem local_decay_from_derivative (F : (ℝ × ℝ) → ℝ × ℝ) (ze : ℝ × ℝ)
    (a b c d : ℝ) (h0 : F ze = 0) (hd : HasFDerivAt F (matrix a b c d) ze)
    (hD : 0 < det a b c d) (htr : a + d < 0) :
    ∃ ρ α : ℝ, 0 < ρ ∧ 0 < α ∧ ∀ z, ‖z‖ < ρ →
      energyDeriv a b c d z (F (ze + z)) ≤ -α * energy a b c d z := by
  let ε := (-(a + d) * det a b c d) / (2 * H a b c d)
  let α := (-(a + d) * det a b c d) / upper a b c d
  have hH := H_pos a b c d hD
  have hK := upper_pos a b c d hD
  have htrace : 0 < -(a + d) := neg_pos.mpr htr
  have hε : 0 < ε := by dsimp [ε]; positivity
  have hα : 0 < α := by dsimp [α]; positivity
  have hr := (hasFDerivAt_iff_isLittleO_nhds_zero.mp hd).bound hε
  have hevent : ∀ᶠ z in 𝓝 (0 : ℝ × ℝ),
      ‖F (ze + z) - matrix a b c d z‖ ≤ ε * ‖z‖ := by
    simpa only [h0, sub_zero] using hr
  obtain ⟨ρ, hρ, hball⟩ := Metric.mem_nhds_iff.1 hevent
  refine ⟨ρ, α, hρ, hα, ?_⟩
  intro z hz
  have he := hball (show z ∈ Metric.ball 0 ρ by simpa only [mem_ball, dist_zero_right] using hz)
  have hsmall : 2 * H a b c d * ε ≤ -(a + d) * det a b c d := by
    dsimp [ε]
    field_simp [hH.ne']
    exact le_rfl
  have hrate : α * upper a b c d ≤ -(a + d) * det a b c d := by
    dsimp [α]
    rw [div_mul_cancel₀ _ hK.ne']
  have hh := nonlinear_dissipation a b c d ε α z
    (F (ze + z) - matrix a b c d z) hD htr hε.le hα.le hsmall hrate he
  have heq :
      (a * z.1 + b * z.2 + (F (ze + z) - matrix a b c d z).1,
        c * z.1 + d * z.2 + (F (ze + z) - matrix a b c d z).2) = F (ze + z) := by
    ext <;> simp [matrix_apply, Prod.sub_def] <;> ring
  rw [heq] at hh
  exact hh

end GompertzLocalLinearization
