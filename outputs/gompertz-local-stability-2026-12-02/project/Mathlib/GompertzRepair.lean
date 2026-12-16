import Mathlib.GompertzGrowth

/-!
# Nonlinear repair budget: exponential mode from the differential equations

The replenishment signal is `J₀ + q*x + e`. It is nonnegative along the supplied
forward trajectory, and its nonlinear remainder `e` is continuous and bounded.
Exponential growth is a conclusion, not a hypothesis.
-/

noncomputable section

open Set Filter
open scoped Topology

namespace GompertzRepair

/-- Nonnegative source and damping preserve resource nonnegativity, including a zero source. -/
theorem linear_resource_nonneg (R j lam : ℝ → ℝ) (h0 : 0 ≤ R 0)
    (hj : ∀ t, 0 ≤ t → 0 ≤ j t) (hlam : ∀ t, 0 ≤ t → 0 ≤ lam t)
    (hR : ∀ t, 0 ≤ t → HasDerivWithinAt R (j t - lam t * R t) (Ici 0) t) :
    ∀ t, 0 ≤ t → 0 ≤ R t := by
  intro t ht
  have hbound : ∀ ε > 0, -R t ≤ ε * Real.exp t := by
    intro ε hε
    let F : ℝ → ℝ := fun u ↦ -R u - ε * Real.exp u
    let d : ℝ → ℝ := fun u ↦ -(j u - lam u * R u) - ε * Real.exp u
    have hF : ∀ u, 0 ≤ u → HasDerivWithinAt F (d u) (Ici 0) u := by
      intro u hu
      exact (hR u hu).neg.sub (((Real.hasDerivAt_exp u).const_mul ε).hasDerivWithinAt)
    have hh := GompertzODE.upper_barrier F d 0 t ht
      (by dsimp [F]; simp only [Real.exp_zero, mul_one]; linarith) hF (by
        intro u hu he
        have hRneg : R u ≤ 0 := by
          dsimp [F] at he
          have hepos := mul_pos hε (Real.exp_pos u)
          linarith
        have hprod := mul_nonpos_of_nonneg_of_nonpos (hlam u hu) hRneg
        have hjpos := hj u hu
        have hexppos := mul_pos hε (Real.exp_pos u)
        dsimp [d]
        linarith)
    dsimp [F] at hh
    linarith
  have hh : -R t ≤ 0 := by
    apply le_of_forall_pos_le_add
    intro ε hε
    have hv := hbound (ε / Real.exp t) (div_pos hε (Real.exp_pos t))
    simpa only [div_mul_cancel₀ _ (Real.exp_ne_zero t), zero_add] using hv
  linarith

/-- The repair equations and a bounded nonlinear remainder produce an exponential mode,
with an all-time error and an initial-state certificate for its amplitude. -/
theorem repair_exponential_mode (x R e : ℝ → ℝ) (s β k J₀ q μ c B M : ℝ)
    (hs : 0 < s) (hμ : 0 < μ) (hc : 0 < c) (hk : 0 ≤ k) (hB : 0 ≤ B)
    (hM : 0 ≤ M) (hx0 : 0 ≤ x 0) (hR0 : 0 ≤ R 0) (hR0M : R 0 ≤ M)
    (hbase : J₀ + B ≤ μ * M) (hslope : q ≤ c * k * M)
    (hb : 0 < β - q / c) (heCont : ContinuousOn e (Ici 0))
    (he : ∀ t, 0 ≤ t → |e t| ≤ B)
    (hsource : ∀ t, 0 ≤ t → 0 ≤ J₀ + q * x t + e t)
    (hx : ∀ t, 0 ≤ t → HasDerivWithinAt x
      (s + β * x t - k * R t * x t) (Ici 0) t)
    (hR : ∀ t, 0 ≤ t → HasDerivWithinAt R
      (J₀ + q * x t + e t - μ * R t - c * k * R t * x t) (Ici 0) t) :
    let b := β - q / c
    let G := |s - J₀ / c| + (b + μ) * M / c + B / c
    ∃ C : ℝ, 0 ≤ C ∧ |C - (x 0 - R 0 / c)| ≤ G / b ∧
      ∀ t, 0 ≤ t → |x t - C * Real.exp (b * t)| ≤ G / b + M / c := by
  dsimp only
  let b := β - q / c
  let g : ℝ → ℝ := fun t ↦ s - J₀ / c + (b + μ) * R t / c - e t / c
  let G := |s - J₀ / c| + (b + μ) * M / c + B / c
  have hxpos : ∀ t, 0 ≤ t → 0 ≤ x t :=
    fun t ht ↦ GompertzODE.damage_nonneg x R s β k t hs ht hx0 hx
  have hRlin : ∀ t, 0 ≤ t → HasDerivWithinAt R
      ((J₀ + q * x t + e t) - (μ + c * k * x t) * R t) (Ici 0) t := by
    intro t ht
    convert hR t ht using 1 <;> ring
  have hRpos := linear_resource_nonneg R (fun t ↦ J₀ + q * x t + e t)
    (fun t ↦ μ + c * k * x t) hR0 hsource
    (fun t ht ↦ by have hh := hxpos t ht; positivity) hRlin
  have hRupper : ∀ t, 0 ≤ t → R t ≤ M := by
    intro t ht
    apply GompertzODE.resource_upper_bound x R (fun t ↦ J₀ + q * x t + e t)
      J₀ q B μ c k M t hμ hc.le hk hM ht hR0M hbase hslope hxpos ?_ hR
    intro u hu _
    have hh := (abs_le.mp (he u hu)).2
    dsimp
    linarith
  have hg : ContinuousOn g (Ici 0) := by
    exact ((continuousOn_const.add
      ((continuousOn_const.mul (fun t ht ↦ (hR t ht).continuousWithinAt)).div_const c)).sub
      (heCont.div_const c))
  have hG : 0 ≤ G := by dsimp [G, b]; positivity
  have hgBound : ∀ t, 0 ≤ t → |g t| ≤ G := by
    intro t ht
    have hbμ : 0 ≤ b + μ := by dsimp [b]; linarith
    have hterm : 0 ≤ (b + μ) * R t / c := div_nonneg
      (mul_nonneg hbμ (hRpos t ht)) hc.le
    calc
      _ ≤ |s - J₀ / c| + |(b + μ) * R t / c| + |e t / c| := by
        exact (abs_sub _ _).trans (add_le_add_right (abs_add_le _ _) _)
      _ ≤ G := by
        rw [abs_of_nonneg hterm, abs_div, abs_of_pos hc]
        have hmul := div_le_div_of_nonneg_right
          (mul_le_mul_of_nonneg_left (hRupper t ht) hbμ) hc.le
        have hediv := div_le_div_of_nonneg_right (he t ht) hc.le
        dsimp [G]
        linarith
  have hy : ∀ t, 0 ≤ t → HasDerivWithinAt (fun u ↦ x u - R u / c)
      (b * (x t - R t / c) + g t) (Ici 0) t := by
    intro t ht
    convert (hx t ht).sub ((hR t ht).div_const c) using 1
    dsimp [b, g]
    field_simp [hc.ne']
    ring
  exact GompertzGrowth.growth_from_budget x R g b G M c hb hG hc hg hxpos
    (fun t ht ↦ ⟨hRpos t ht, hRupper t ht⟩) hy hgBound

end GompertzRepair
