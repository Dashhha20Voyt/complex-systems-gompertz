import Mathlib.GompertzForwardGlobal
import Mathlib.Analysis.Calculus.ContDiff.RCLike

/-!
# Global existence for the original nonlinear damage-repair field
-/

noncomputable section

open Set
open scoped Topology

namespace GompertzRepairField

/-- Nonlinear damage-repair vector field, with arbitrary locally Lipschitz replenishment. -/
def field (J : (ℝ × ℝ) → ℝ) (s β k μ c : ℝ) (z : ℝ × ℝ) : ℝ × ℝ :=
  (s + β * z.1 - k * z.2 * z.1, J z - μ * z.2 - c * k * z.2 * z.1)

/-- Local Lipschitz continuity of replenishment suffices for the full vector field. -/
theorem field_locally_lipschitz (J : (ℝ × ℝ) → ℝ) (s β k μ c : ℝ)
    (hJ : LocallyLipschitz J) : LocallyLipschitz (field J s β k μ c) := by
  let P : (ℝ × ℝ) → ℝ × ℝ := fun z ↦
    (s + β * z.1 - k * z.2 * z.1, -μ * z.2 - c * k * z.2 * z.1)
  have hP : ContDiff ℝ 1 P := by dsimp [P]; fun_prop
  have hzero : LocallyLipschitz (fun _ : ℝ × ℝ ↦ (0 : ℝ)) :=
    (LipschitzWith.const 0).locallyLipschitz
  convert hP.locallyLipschitz.add (hzero.prodMk hJ) using 1
  ext z <;> simp only [field, P, Prod.add_def, add_zero] <;> ring

/-- Affine source domination gives inward signs at both resource boundaries. -/
theorem field_inward (J : (ℝ × ℝ) → ℝ) (s β k μ c J₀ q B M : ℝ)
    (hs : 0 < s) (hk : 0 ≤ k)
    (hbase : J₀ + B ≤ μ * M) (hslope : q ≤ c * k * M)
    (hJpos : ∀ z, 0 ≤ z.1 → 0 ≤ z.2 → 0 ≤ J z)
    (hJbound : ∀ z, 0 ≤ z.1 → 0 ≤ z.2 → J z ≤ J₀ + q * z.1 + B) :
    GompertzForwardWindow.InwardField (field J s β k μ c) s β M := by
  constructor
  · intro z _ _ _ hz
    simpa only [field, hz, mul_zero, add_zero, sub_zero] using hs
  · intro z hx hR _ hz
    simpa only [field, hz, mul_zero, zero_mul, sub_zero] using hJpos z hx hR
  · intro z hx hR _ hz
    have hh := hJbound z hx hR
    have hm := mul_le_mul_of_nonneg_right hslope hx
    dsimp [field]
    rw [hz]
    nlinarith
  · intro z hx hR _
    have hh := mul_nonneg (mul_nonneg hk hR) hx
    dsimp [field]
    linarith

/-- Global nonnegative solutions exist for the original field under the report's source bounds.
Only initial values and properties of `J` are inputs; no trajectory is supplied. -/
theorem exists_damage_repair_global (J : (ℝ × ℝ) → ℝ)
    (s β k μ c J₀ q B M : ℝ) (z₀ : ℝ × ℝ)
    (hJ : LocallyLipschitz J) (hs : 0 < s) (hβ : 0 < β) (hk : 0 ≤ k) (hM : 0 ≤ M)
    (hx0 : 0 ≤ z₀.1) (hR0 : 0 ≤ z₀.2) (hR0M : z₀.2 ≤ M)
    (hbase : J₀ + B ≤ μ * M) (hslope : q ≤ c * k * M)
    (hJpos : ∀ z, 0 ≤ z.1 → 0 ≤ z.2 → 0 ≤ J z)
    (hJbound : ∀ z, 0 ≤ z.1 → 0 ≤ z.2 → J z ≤ J₀ + q * z.1 + B) :
    ∃ γ : ℝ → ℝ × ℝ, γ 0 = z₀ ∧
      (∀ t, 0 ≤ t → HasDerivWithinAt γ (field J s β k μ c (γ t)) (Ici 0) t) ∧
      ∀ t, 0 ≤ t → 0 ≤ (γ t).1 ∧ 0 ≤ (γ t).2 ∧ (γ t).2 ≤ M := by
  exact GompertzForwardGlobal.exists_forward_global (field J s β k μ c) s β M
    (field_locally_lipschitz J s β k μ c hJ) hs hβ hM
    (field_inward J s β k μ c J₀ q B M hs hk hbase hslope hJpos hJbound)
    z₀ hx0 hR0 hR0M

end GompertzRepairField
