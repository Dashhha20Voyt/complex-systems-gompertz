import Mathlib.GompertzLocalLinearization
import Mathlib.GompertzLocalBootstrap
import Mathlib.GompertzForwardGlobal

/-!
# Nonvacuous local exponential stability for nonlinear planar fields

Solutions are written as displacements from the equilibrium. Existence for each
nearby initial displacement and the estimate for every such forward solution are
both required. Thus absence of solutions cannot make the property vacuously true.
-/

noncomputable section

open Set Filter
open scoped Topology
open GompertzLocalQuadratic GompertzLocalLinearization

namespace GompertzLocalStability

def ForwardSolution (F : (ℝ × ℝ) → ℝ × ℝ) (ze z₀ : ℝ × ℝ)
    (z : ℝ → ℝ × ℝ) : Prop :=
  z 0 = z₀ ∧ ∀ t, 0 ≤ t → HasDerivAt z (F (ze + z t)) t

/-- Squared-norm formulation of local exponential stability, with forward existence. -/
def LocalExpStable (F : (ℝ × ℝ) → ℝ × ℝ) (ze : ℝ × ℝ) : Prop :=
  ∃ δ K α : ℝ, 0 < δ ∧ 0 < K ∧ 0 < α ∧ ∀ z₀ : ℝ × ℝ, ‖z₀‖ < δ →
    (∃ z, ForwardSolution F ze z₀ z) ∧
      ∀ z, ForwardSolution F ze z₀ z → ∀ t, 0 ≤ t →
        ‖z t‖ ^ 2 ≤ K * ‖z₀‖ ^ 2 * Real.exp (-α * t)

/-- A Hurwitz derivative at an equilibrium implies nonlinear local exponential stability.
Only local Lipschitz continuity and differentiability at the equilibrium are used. -/
theorem hurwitz_local_exp_stable (F : (ℝ × ℝ) → ℝ × ℝ) (ze : ℝ × ℝ)
    (a b c d : ℝ) (hF : LocallyLipschitz F) (h0 : F ze = 0)
    (hd : HasFDerivAt F (matrix a b c d) ze)
    (hD : 0 < det a b c d) (htr : a + d < 0) : LocalExpStable F ze := by
  obtain ⟨R, α, hR, hα, hdecay⟩ := local_decay_from_derivative F ze a b c d h0 hd hD htr
  obtain ⟨δ, hδ, hfamily⟩ := GompertzLocalBootstrap.local_lyapunov_solutions
    F ze hF a b c d R α hD hR hα hdecay
  have htrans : ContDiff ℝ 1 (fun z : ℝ × ℝ ↦ ze + z) := by fun_prop
  have hshift : LocallyLipschitz (fun z ↦ F (ze + z)) := hF.comp htrans.locallyLipschitz
  refine ⟨δ, 2 * upper a b c d / det a b c d, α, hδ,
    div_pos (mul_pos (by norm_num) (upper_pos a b c d hD)) hD, hα, ?_⟩
  intro z₀ hz₀
  obtain ⟨z, hz0, hsol, hbound⟩ := hfamily z₀ hz₀
  refine ⟨⟨z, hz0, hsol⟩, ?_⟩
  intro y hy t ht
  have heq := GompertzForwardGlobal.local_unique_Icc (fun z ↦ F (ze + z)) hshift y z t
    (fun u hu ↦ hy.2 u hu.1) (fun u hu ↦ hsol u hu.1) (hy.1.trans hz0.symm)
    ⟨ht, le_rfl⟩
  rw [heq]
  calc
    ‖z t‖ ^ 2 ≤ (2 * upper a b c d * ‖z₀‖ ^ 2 * Real.exp (-α * t)) / det a b c d :=
      (le_div_iff₀ hD).2 (by simpa only [mul_comm (‖z t‖ ^ 2)] using hbound t ht)
    _ = _ := by ring

/-- The quantitative stability property includes convergence of every nearby forward solution. -/
theorem local_exp_stable_attracts (F : (ℝ × ℝ) → ℝ × ℝ) (ze : ℝ × ℝ)
    (h : LocalExpStable F ze) :
    ∃ δ > 0, ∀ z₀ : ℝ × ℝ, ‖z₀‖ < δ → ∀ z,
      ForwardSolution F ze z₀ z → Tendsto z atTop (𝓝 0) := by
  obtain ⟨δ, K, α, hδ, hK, hα, hfamily⟩ := h
  refine ⟨δ, hδ, ?_⟩
  intro z₀ hz₀ z hz
  have he := Real.tendsto_exp_neg_atTop_nhds_zero.comp (tendsto_id.const_mul_atTop hα)
  have hup : Tendsto (fun t ↦ K * ‖z₀‖ ^ 2 * Real.exp (-α * t)) atTop (𝓝 0) := by
    simpa only [neg_mul, mul_zero] using he.const_mul (K * ‖z₀‖ ^ 2)
  have hs : Tendsto (fun t ↦ ‖z t‖ ^ 2) atTop (𝓝 0) :=
    squeeze_zero' (Eventually.of_forall (fun _ ↦ sq_nonneg _)) (by
      filter_upwards [eventually_ge_atTop (0 : ℝ)] with t ht
      exact (hfamily z₀ hz₀).2 z hz t ht) hup
  have hn : Tendsto (fun t ↦ ‖z t‖) atTop (𝓝 0) := by
    have hh := Real.continuous_sqrt.continuousAt.tendsto.comp hs
    simpa only [Function.comp_def, Real.sqrt_sq_eq_abs, abs_of_nonneg (norm_nonneg _),
      Real.sqrt_zero] using hh
  rw [tendsto_zero_iff_norm_tendsto_zero]
  exact hn

end GompertzLocalStability
