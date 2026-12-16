import Mathlib.GompertzRepairField
import Mathlib.GompertzRepair
import Mathlib.GompertzExposure
import Mathlib.GompertzWindow
import Mathlib.GompertzHittingTime
import Mathlib.GompertzSurvival

/-!
# Nonlinear repair dynamics imply a quantitative Gompertz mortality window

This theorem starts with the replenishment field and the initial state. It supplies
the global trajectory, the exposure clock, and the positive exponential amplitude.
The initial-state certificate is sufficient, not claimed necessary.
The stochastic interpretation is given by `poisson_first_passage_survival` and
the exact hazard differentiation in `GompertzQuantitative`.
-/

noncomputable section

open Set Filter
open scoped Topology

namespace GompertzMain

/-- Full deterministic implication from a nonlinear repair field to a finite-channel
Gompertz window. No exponential trajectory or global solution is supplied as input. -/
theorem exists_gompertz_window (J : (ℝ × ℝ) → ℝ)
    (s β k μ c J₀ q B M κ b G L : ℝ) (z₀ : ℝ × ℝ)
    (hJ : LocallyLipschitz J) (hs : 0 < s) (hβ : 0 < β) (hk : 0 ≤ k)
    (hμ : 0 < μ) (hc : 0 < c) (hB : 0 ≤ B) (hM : 0 ≤ M) (hκ : 0 < κ)
    (hx0 : 0 ≤ z₀.1) (hR0 : 0 ≤ z₀.2) (hR0M : z₀.2 ≤ M)
    (hbase : J₀ + B ≤ μ * M) (hslope : q ≤ c * k * M)
    (hJpos : ∀ z, 0 ≤ z.1 → 0 ≤ z.2 → 0 ≤ J z)
    (hJremainder : ∀ z, 0 ≤ z.1 → 0 ≤ z.2 → |J z - J₀ - q * z.1| ≤ B)
    (hbdef : b = β - q / c) (hb : 0 < b)
    (hGdef : G = |s - J₀ / c| + (b + μ) * M / c + B / c)
    (hLdef : L = G / b + M / c)
    (hcertificate : 0 < z₀.1 - z₀.2 / c - G / b) :
    ∃ (γ : ℝ → ℝ × ℝ) (U : ℝ → ℝ) (C : ℝ),
      γ 0 = z₀ ∧
      (∀ t, 0 ≤ t → HasDerivWithinAt γ
        (GompertzRepairField.field J s β k μ c (γ t)) (Ici 0) t) ∧
      (∀ t, 0 ≤ t → 0 ≤ (γ t).1 ∧ 0 ≤ (γ t).2 ∧ (γ t).2 ≤ M) ∧
      U 0 = 0 ∧
      (∀ t, 0 ≤ t → HasDerivWithinAt U (κ * (γ t).1) (Ici 0) t) ∧
      0 < C ∧ |C - (z₀.1 - z₀.2 / c)| ≤ G / b ∧
      (∀ t, 0 ≤ t → |(γ t).1 - C * Real.exp (b * t)| ≤ L) ∧
      (∀ t, 0 ≤ t → |U t - (κ * C / b) * Real.exp (b * t)| ≤
        κ * C / b + κ * L * t) ∧
      ∀ (r : ℕ) (a t : ℝ), 0 ≤ a → 0 ≤ t →
        let D := κ * C / b
        let η := (D + κ * L * t) / (D * Real.exp (b * t))
        let ζ := L / (C * Real.exp (b * t))
        η < 1 → ζ < 1 →
        (1 - η) ^ r * (1 - ζ) * Real.exp (-(a * U t)) ≤
          GompertzWindow.finiteHazard r a κ (fun u ↦ (γ u).1) U t /
            GompertzWindow.referenceHazard r κ C D b t ∧
        GompertzWindow.finiteHazard r a κ (fun u ↦ (γ u).1) U t /
            GompertzWindow.referenceHazard r κ C D b t ≤ (1 + η) ^ r * (1 + ζ) := by
  have hJupper : ∀ z, 0 ≤ z.1 → 0 ≤ z.2 → J z ≤ J₀ + q * z.1 + B := by
    intro z hx hR
    have hh := (abs_le.mp (hJremainder z hx hR)).2
    linarith
  obtain ⟨γ, h0, hγ, hquad⟩ := GompertzRepairField.exists_damage_repair_global J
    s β k μ c J₀ q B M z₀ hJ hs hβ hk hM hx0 hR0 hR0M hbase hslope hJpos hJupper
  let x : ℝ → ℝ := fun t ↦ (γ t).1
  let R : ℝ → ℝ := fun t ↦ (γ t).2
  let e : ℝ → ℝ := fun t ↦ J (γ t) - J₀ - q * x t
  have hx : ∀ t, 0 ≤ t → HasDerivWithinAt x
      (s + β * x t - k * R t * x t) (Ici 0) t := by
    intro t ht
    simpa [GompertzRepairField.field, x, R] using
      (HasFDerivWithinAt.hasDerivWithinAt (hγ t ht).fst)
  have hR : ∀ t, 0 ≤ t → HasDerivWithinAt R
      (J₀ + q * x t + e t - μ * R t - c * k * R t * x t) (Ici 0) t := by
    intro t ht
    have hh := HasFDerivWithinAt.hasDerivWithinAt (hγ t ht).snd
    have heq : J₀ + q * x t + e t = J (γ t) := by dsimp [e]; ring
    rw [heq]
    simpa [GompertzRepairField.field, x, R] using hh
  have hγcont : ContinuousOn γ (Ici 0) := fun t ht ↦ (hγ t ht).continuousWithinAt
  have hxcont : ContinuousOn x (Ici 0) := fun t ht ↦ (hx t ht).continuousWithinAt
  have hecont : ContinuousOn e (Ici 0) :=
    ((hJ.continuous.comp_continuousOn hγcont).sub continuousOn_const).sub
      (continuousOn_const.mul hxcont)
  have heb : ∀ t, 0 ≤ t → |e t| ≤ B :=
    fun t ht ↦ hJremainder (γ t) (hquad t ht).1 (hquad t ht).2.1
  have hsource : ∀ t, 0 ≤ t → 0 ≤ J₀ + q * x t + e t := by
    intro t ht
    have hh := hJpos (γ t) (hquad t ht).1 (hquad t ht).2.1
    dsimp [e]
    linarith
  obtain ⟨C, hCnonneg, hCbound, hxerr⟩ := GompertzRepair.repair_exponential_mode x R e
    s β k J₀ q μ c B M hs hμ hc hk hB hM
    (by simpa [x, h0] using hx0) (by simpa [R, h0] using hR0)
    (by simpa [R, h0] using hR0M) hbase hslope (by simpa only [← hbdef] using hb)
    hecont heb hsource hx hR
  have hCb : |C - (z₀.1 - z₀.2 / c)| ≤ G / b := by
    simpa only [← hbdef, ← hGdef, x, R, h0] using hCbound
  have hCpos := GompertzGrowth.amplitude_positive_of_certificate C z₀.1 z₀.2 c G b
    hCb hcertificate
  have hxerror : ∀ t, 0 ≤ t → |x t - C * Real.exp (b * t)| ≤ L := by
    simpa only [← hbdef, ← hGdef, ← hLdef] using hxerr
  obtain ⟨U, hU0, hU⟩ := GompertzExposure.exists_exposure x κ hxcont
  have hD : 0 < κ * C / b := div_pos (mul_pos hκ hCpos) hb
  have hscale : b * (κ * C / b) = κ * C := by field_simp
  have hUerror := GompertzGrowth.exposure_error_from_damage x U C b κ (κ * C / b) L
    hκ.le hD.le hscale hU0 hU hxerror
  refine ⟨γ, U, C, h0, hγ, hquad, hU0, hU, hCpos, hCb, hxerror, hUerror, ?_⟩
  intro r a t ha ht
  dsimp only
  intro hη hζ
  exact GompertzWindow.damage_to_hazard_window x U r a κ C (κ * C / b) b L
    ha hκ hCpos hD hscale hU0 (fun u hu ↦ (hquad u hu).1) hU hxerror t ht hη hζ

end GompertzMain
