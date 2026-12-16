import Mathlib.GompertzLocalQuadratic
import Mathlib.GompertzClippedExistence
import Mathlib.Analysis.Calculus.ContDiff.RCLike

noncomputable section

open Set Metric Filter
open scoped Topology
open GompertzLocalQuadratic

namespace GompertzLocalBootstrap

/-- Coercivity converts an energy sublevel into a closed norm ball. -/
theorem energy_sublevel (a b c d ρ : ℝ) (hD : 0 < det a b c d) (hρ : 0 < ρ)
    (z : ℝ × ℝ) (hz : energy a b c d z ≤ det a b c d * ρ ^ 2) : ‖z‖ ≤ ρ := by
  have hs : ‖z‖ ^ 2 ≤ ρ ^ 2 := (mul_le_mul_left hD).mp ((energy_lower a b c d hD z).trans hz)
  nlinarith [norm_nonneg z]

/-- A centered norm ball is contained in the corresponding clipping rectangle. -/
theorem centered_clip_identity (ρ : ℝ) (hρ : 0 < ρ) (z : ℝ × ℝ)
    (hz : ‖z - (ρ, ρ)‖ ≤ ρ) : GompertzTruncation.clip (2 * ρ) (2 * ρ) z = z := by
  have hx := (norm_fst_le (z - (ρ, ρ))).trans hz
  have hy := (norm_snd_le (z - (ρ, ρ))).trans hz
  change |z.1 - ρ| ≤ ρ at hx
  change |z.2 - ρ| ≤ ρ at hy
  rcases abs_le.mp hx with ⟨hx₁, hx₂⟩
  rcases abs_le.mp hy with ⟨hy₁, hy₂⟩
  exact GompertzTruncation.clip_eq_self _ _ z
    ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩

/-- Local Lyapunov decay supplies actual global forward solutions of the original field.
Clipping is used only to construct a trajectory, then eliminated by the sublevel barrier. -/
theorem local_lyapunov_solutions (F : (ℝ × ℝ) → ℝ × ℝ) (ze : ℝ × ℝ)
    (hF : LocallyLipschitz F) (a b c d R α : ℝ)
    (hD : 0 < det a b c d) (hR : 0 < R) (hα : 0 < α)
    (hdecay : ∀ z, ‖z‖ < R → energyDeriv a b c d z (F (ze + z)) ≤ -α * energy a b c d z) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ z₀ : ℝ × ℝ, ‖z₀‖ < δ →
      ∃ z : ℝ → ℝ × ℝ, z 0 = z₀ ∧
        (∀ t, 0 ≤ t → HasDerivAt z (F (ze + z t)) t) ∧
        ∀ t, 0 ≤ t → det a b c d * ‖z t‖ ^ 2 ≤
          2 * upper a b c d * ‖z₀‖ ^ 2 * Real.exp (-α * t) := by
  let ρ := R / 2
  have hρ : 0 < ρ := by dsimp [ρ]; positivity
  have hρR : ρ < R := by dsimp [ρ]; linarith
  let level := det a b c d * ρ ^ 2
  have hlevel : 0 < level := mul_pos hD (sq_pos_of_pos hρ)
  have hVcont : Continuous (fun z : ℝ × ℝ ↦ energy a b c d z) := by
    dsimp [energy]
    fun_prop
  have hVzero : energy a b c d (0 : ℝ × ℝ) = 0 := by simp [energy]
  have hneigh : ∀ᶠ z in 𝓝 (0 : ℝ × ℝ), energy a b c d z < level :=
    hVcont.continuousAt.eventually (gt_mem_nhds (by simpa only [hVzero] using hlevel))
  obtain ⟨δ, hδ, hball⟩ := Metric.mem_nhds_iff.1 hneigh
  refine ⟨δ, hδ, ?_⟩
  intro z₀ hz₀
  have hV₀ : energy a b c d z₀ < level :=
    hball (by simpa only [mem_ball, dist_zero_right] using hz₀)
  let G : (ℝ × ℝ) → ℝ × ℝ := fun y ↦ F (ze + y - (ρ, ρ))
  have htrans : ContDiff ℝ 1 (fun y : ℝ × ℝ ↦ ze + y - (ρ, ρ)) := by fun_prop
  have hG : LocallyLipschitz G := hF.comp htrans.locallyLipschitz
  obtain ⟨ψ, hψ₀, hψ⟩ := GompertzClippedExistence.exists_clipped_solution G hG
    (2 * ρ) (2 * ρ) (by positivity) (by positivity) (z₀ + (ρ, ρ))
  let z : ℝ → ℝ × ℝ := fun t ↦ ψ t - (ρ, ρ)
  let v : ℝ → ℝ × ℝ := fun t ↦ G (GompertzTruncation.clip (2 * ρ) (2 * ρ) (ψ t))
  have hz : ∀ t, HasDerivAt z (v t) t := fun t ↦ (hψ t).sub_const (ρ, ρ)
  have hz₀eq : z 0 = z₀ := by simp [z, hψ₀]
  let V : ℝ → ℝ := fun t ↦ energy a b c d (z t)
  let D : ℝ → ℝ := fun t ↦ energyDeriv a b c d (z t) (v t)
  have hV : ∀ t, 0 ≤ t → HasDerivWithinAt V (D t) (Ici 0) t :=
    fun t _ ↦ (energy_hasDerivAt a b c d t z (v t) (hz t)).hasDerivWithinAt
  have hactual : ∀ t, ‖z t‖ ≤ ρ → v t = F (ze + z t) := by
    intro t ht
    have hclip := centered_clip_identity ρ hρ (ψ t) ht
    dsimp [v, G]
    rw [hclip]
    congr 1
    dsimp [z]
    abel
  have hbound : ∀ t, 0 ≤ t → V t ≤ level := by
    intro t ht
    apply GompertzODE.upper_barrier V D level t ht (by simpa [V, hz₀eq] using hV₀.le) hV
    intro u hu he
    have hnorm := energy_sublevel a b c d ρ hD hρ (z u) he.le
    have hact := hactual u hnorm
    have hd := hdecay (z u) (hnorm.trans_lt hρR)
    change energyDeriv a b c d (z u) (v u) < 0
    rw [hact]
    apply lt_of_le_of_lt hd
    change -α * V u < 0
    rw [he]
    exact mul_neg_of_neg_of_pos (neg_neg_of_pos hα) hlevel
  have hnorm : ∀ t, 0 ≤ t → ‖z t‖ ≤ ρ :=
    fun t ht ↦ energy_sublevel a b c d ρ hD hρ (z t) (hbound t ht)
  have hsol : ∀ t, 0 ≤ t → HasDerivAt z (F (ze + z t)) t := by
    intro t ht
    rw [← hactual t (hnorm t ht)]
    exact hz t
  have hVdecay : ∀ t, 0 ≤ t → D t ≤ (-α) * V t + 0 := by
    intro t ht
    dsimp [D, V]
    rw [hactual t (hnorm t ht), add_zero]
    exact hdecay (z t) ((hnorm t ht).trans_lt hρR)
  refine ⟨z, hz₀eq, hsol, ?_⟩
  intro t ht
  have hh := GompertzODE.scalar_comparison V D (-α) 0 t ht hV hVdecay
  rw [gronwallBound_of_K_ne_0 (neg_ne_zero.mpr hα.ne')] at hh
  simp only [zero_div, zero_mul, add_zero] at hh
  have hupper : V 0 ≤ 2 * upper a b c d * ‖z₀‖ ^ 2 := by
    simpa only [V, hz₀eq] using energy_upper_norm a b c d hD z₀
  exact (energy_lower a b c d hD (z t)).trans (hh.trans
    (mul_le_mul_of_nonneg_right hupper (Real.exp_pos _).le))

end GompertzLocalBootstrap
