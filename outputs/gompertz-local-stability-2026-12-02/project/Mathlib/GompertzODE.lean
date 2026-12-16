import Mathlib.GompertzQuantitative
import Mathlib.Analysis.ODE.Gronwall
import Mathlib.MeasureTheory.Integral.IntegralEqImproper

/-!
# Global analytical estimates for damage and repair dynamics

This module extends the previous checked algebra. Declarations below prove their stated
conclusions from differential equations and explicit analytic hypotheses. Global existence
and the full critical classification are separate obligations, never encoded as certificates
containing the desired conclusions.
-/

noncomputable section

open Filter Set MeasureTheory
open scoped Topology

namespace GompertzODE

/-- Scalar differential comparison on the forward half-line, with arbitrary real coefficients. -/
theorem scalar_comparison (f d : ℝ → ℝ) (a e t : ℝ) (ht : 0 ≤ t)
    (hf : ∀ u, 0 ≤ u → HasDerivWithinAt f (d u) (Ici 0) u)
    (hd : ∀ u, 0 ≤ u → d u ≤ a * f u + e) :
    f t ≤ gronwallBound (f 0) a e t := by
  have hc : ContinuousOn f (Icc 0 t) := fun u hu ↦
    (hf u hu.1).continuousWithinAt.mono Icc_subset_Ici_self
  have hh := le_gronwallBound_of_liminf_deriv_right_le
    (f := f) (f' := d) (δ := f 0) (K := a) (ε := e) hc
    (fun u hu r hr ↦ ((hf u hu.1).mono (Ici_subset_Ici.mpr hu.1)).liminf_right_slope_le hr)
    (le_refl _) (fun u hu ↦ hd u hu.1) t ⟨ht, le_rfl⟩
  simpa using hh

/-- Differentiating the integrating factor does not assume the eventual exponential behavior. -/
theorem rescaled_hasDerivWithinAt (y g : ℝ → ℝ) (b t : ℝ)
    (hy : HasDerivWithinAt y (b * y t + g t) (Ici 0) t) :
    HasDerivWithinAt (fun u ↦ Real.exp (-b * u) * y u)
      (Real.exp (-b * t) * g t) (Ici 0) t := by
  have he : HasDerivAt (fun u : ℝ ↦ Real.exp (-b * u))
      (Real.exp (-b * t) * (-b)) t := by
    simpa using ((hasDerivAt_id t).const_mul (-b)).exp
  convert he.hasDerivWithinAt.mul hy using 1
  ring

/-- Exponentially weighted bounded continuous forcing is integrable on any forward tail. -/
theorem weighted_forcing_integrable (g : ℝ → ℝ) (b G t : ℝ) (hb : 0 < b)
    (ht : 0 ≤ t) (hg : ContinuousOn g (Ici 0))
    (hbound : ∀ u, 0 ≤ u → |g u| ≤ G) :
    IntegrableOn (fun u ↦ Real.exp (-b * u) * g u) (Ioi t) := by
  have he := (integrableOn_exp_mul_Ioi (a := -b) (by linarith) t).const_mul G
  apply he.mono' ?_ ?_
  · exact ((Real.continuous_exp.comp (continuous_const.mul continuous_id)).continuousOn.mul
      (hg.mono (fun u hu ↦ le_trans ht hu.le))).aestronglyMeasurable measurableSet_Ioi
  · filter_upwards [self_mem_ae_restrict measurableSet_Ioi] with u hu
    simp only [Real.norm_eq_abs, abs_mul, abs_of_pos (Real.exp_pos _)]
    exact (mul_le_mul_of_nonneg_left (hbound u (le_trans ht hu.le))
      (Real.exp_pos _).le).trans_eq (mul_comm _ _)

/-- A bounded additive perturbation has a finite asymptotic exponential amplitude,
and the error from this amplitude is uniformly bounded for all forward times. -/
theorem bounded_forcing_exponential_amplitude (y g : ℝ → ℝ) (b G : ℝ) (hb : 0 < b)
    (hG : 0 ≤ G) (hg : ContinuousOn g (Ici 0))
    (hy : ∀ t, 0 ≤ t → HasDerivWithinAt y (b * y t + g t) (Ici 0) t)
    (hbound : ∀ t, 0 ≤ t → |g t| ≤ G) :
    ∃ C : ℝ, Tendsto (fun t ↦ Real.exp (-b * t) * y t) atTop (𝓝 C) ∧
      |C - y 0| ≤ G / b ∧ ∀ t, 0 ≤ t → |y t - C * Real.exp (b * t)| ≤ G / b := by
  let z : ℝ → ℝ := fun t ↦ Real.exp (-b * t) * y t
  let v : ℝ → ℝ := fun t ↦ Real.exp (-b * t) * g t
  have hz : ∀ t, 0 ≤ t → HasDerivWithinAt z (v t) (Ici 0) t :=
    fun t ht ↦ rescaled_hasDerivWithinAt y g b t (hy t ht)
  have hza : ∀ t ∈ Ioi (0 : ℝ), HasDerivAt z (v t) t :=
    fun t ht ↦ (hz t ht.le).hasDerivAt (Ici_mem_nhds ht)
  have hi : IntegrableOn v (Ioi 0) :=
    weighted_forcing_integrable g b G 0 hb le_rfl hg hbound
  have hlim := tendsto_limUnder_of_hasDerivAt_of_integrableOn_Ioi hza hi
  let C := limUnder atTop z
  have htail : ∀ t, 0 ≤ t → |C - z t| ≤ G / b * Real.exp (-b * t) := by
    intro t ht
    have hit : IntegrableOn v (Ioi t) :=
      weighted_forcing_integrable g b G t hb ht hg hbound
    have he := (integrableOn_exp_mul_Ioi (a := -b) (by linarith) t).const_mul G
    have hFTC : ∫ u in Ioi t, v u = C - z t :=
      integral_Ioi_of_hasDerivAt_of_tendsto
        ((hz t ht).continuousWithinAt.mono (Ici_subset_Ici.mpr ht))
        (fun u hu ↦ (hz u (le_trans ht hu.le)).hasDerivAt
          (Ici_mem_nhds (lt_of_le_of_lt ht hu))) hit hlim
    rw [← hFTC, ← Real.norm_eq_abs]
    calc
      ‖∫ u in Ioi t, v u‖ ≤ ∫ u in Ioi t, ‖v u‖ := norm_integral_le_integral_norm _
      _ ≤ ∫ u in Ioi t, G * Real.exp (-b * u) := by
        apply integral_mono_ae hit.norm he
        filter_upwards [self_mem_ae_restrict measurableSet_Ioi] with u hu
        dsimp [v]
        simp only [Real.norm_eq_abs, abs_mul, abs_of_pos (Real.exp_pos _)]
        exact (mul_le_mul_of_nonneg_left (hbound u (le_trans ht hu.le))
          (Real.exp_pos _).le).trans_eq (mul_comm _ _)
      _ = G / b * Real.exp (-b * t) := by
        rw [integral_const_mul, integral_exp_mul_Ioi (by linarith : -b < 0)]
        field_simp
  refine ⟨C, hlim, ?_, ?_⟩
  · simpa [z] using htail 0 le_rfl
  · intro t ht
    have hh := mul_le_mul_of_nonneg_right (htail t ht) (Real.exp_pos (b * t)).le
    have he : Real.exp (-b * t) * Real.exp (b * t) = 1 := by
      rw [← Real.exp_add]
      ring_nf
      exact Real.exp_zero
    have heq : |C - z t| * Real.exp (b * t) = |y t - C * Real.exp (b * t)| := by
      have hh' : (C - Real.exp (-b * t) * y t) * Real.exp (b * t) =
          -(y t - C * Real.exp (b * t)) := by
        calc
          _ = C * Real.exp (b * t) - y t *
              (Real.exp (-b * t) * Real.exp (b * t)) := by ring
          _ = _ := by rw [he]; ring
      calc
        _ = |(C - z t) * Real.exp (b * t)| := by
          rw [abs_mul, abs_of_pos (Real.exp_pos _)]
        _ = _ := by dsimp [z]; rw [hh', abs_neg]
    rw [heq, mul_assoc, he, mul_one] at hh
    exact hh

/-- A strict inward vector field at a constant upper boundary prevents forward escape. -/
theorem upper_barrier (f d : ℝ → ℝ) (M t : ℝ) (ht : 0 ≤ t) (h0 : f 0 ≤ M)
    (hf : ∀ u, 0 ≤ u → HasDerivWithinAt f (d u) (Ici 0) u)
    (hboundary : ∀ u, 0 ≤ u → f u = M → d u < 0) : f t ≤ M := by
  have hh := image_le_of_deriv_right_lt_deriv_boundary
    (f := f) (f' := d) (B := fun _ ↦ M) (B' := fun _ ↦ (0 : ℝ))
    (a := 0) (b := t)
    (fun u hu ↦ (hf u hu.1).continuousWithinAt.mono Icc_subset_Ici_self)
    (fun u hu ↦ (hf u hu.1).mono (Ici_subset_Ici.mpr hu.1)) h0
    (fun u ↦ hasDerivAt_const u M) (fun u hu he ↦ hboundary u hu.1 he)
  exact hh ⟨ht, le_rfl⟩

/-- Positive basal damage prevents a solution from crossing into negative damage. -/
theorem damage_nonneg (x R : ℝ → ℝ) (s β k t : ℝ) (hs : 0 < s) (ht : 0 ≤ t)
    (h0 : 0 ≤ x 0)
    (hx : ∀ u, 0 ≤ u → HasDerivWithinAt x (s + β * x u - k * R u * x u)
      (Ici 0) u) : 0 ≤ x t := by
  have hh := upper_barrier (fun u ↦ -x u)
    (fun u ↦ -(s + β * x u - k * R u * x u)) 0 t ht (by linarith)
    (fun u hu ↦ (hx u hu).neg) (by
      intro u hu he
      have hz : x u = 0 := by linarith
      simp only [hz, mul_zero, add_zero, sub_zero]
      linarith)
  linarith

/-- An upper resource bound follows from damage nonnegativity and the source bound,
without assuming the upper bound as a trajectory property. -/
theorem resource_upper_bound (x R j : ℝ → ℝ) (J₀ q B μ c k M t : ℝ)
    (hμ : 0 < μ) (hc : 0 ≤ c) (hk : 0 ≤ k) (hM : 0 ≤ M) (ht : 0 ≤ t)
    (h0 : R 0 ≤ M) (hbase : J₀ + B ≤ μ * M) (hslope : q ≤ c * k * M)
    (hx : ∀ u, 0 ≤ u → 0 ≤ x u)
    (hj : ∀ u, 0 ≤ u → 0 ≤ R u → j u ≤ J₀ + q * x u + B)
    (hR : ∀ u, 0 ≤ u → HasDerivWithinAt R
      (j u - μ * R u - c * k * R u * x u) (Ici 0) u) : R t ≤ M := by
  apply le_of_forall_pos_le_add
  intro ε hε
  apply upper_barrier R (fun u ↦ j u - μ * R u - c * k * R u * x u)
    (M + ε) t ht (by linarith) hR
  intro u hu he
  have hxu := hx u hu
  have hRu : 0 ≤ R u := by linarith
  have hjv := hj u hu hRu
  have hs1 := mul_nonneg (sub_nonneg.mpr hslope) hxu
  have hs2 := mul_nonneg (mul_nonneg (mul_nonneg hc hk) hε.le) hxu
  have hm := mul_pos hμ hε
  rw [he]
  nlinarith

/-- A nonnegative trajectory cannot be uniformly close to a negative exponential amplitude. -/
theorem amplitude_nonneg (x : ℝ → ℝ) (C b L : ℝ) (hb : 0 < b)
    (hx : ∀ t, 0 ≤ t → 0 ≤ x t)
    (he : ∀ t, 0 ≤ t → |x t - C * Real.exp (b * t)| ≤ L) : 0 ≤ C := by
  by_contra hn
  have hC : 0 < -C := by linarith
  obtain ⟨t, ht, hlarge⟩ :=
    GompertzUniversality.exponential_rate_exceeds_bound (-C) b L hC hb
  have hh := (le_abs_self (x t - C * Real.exp (b * t))).trans (he t ht)
  have hp := hx t ht
  nlinarith

end GompertzODE
