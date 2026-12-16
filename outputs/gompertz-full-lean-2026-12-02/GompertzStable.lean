import Mathlib.GompertzODE
import Mathlib.Analysis.SpecialFunctions.Sqrt

/-!
# Uniform contraction for the critical repair error equations

Smooth approximations to absolute value prove a weighted L1 contraction. This avoids
assuming differentiability of absolute value at zero and avoids planar dynamical theorems.
-/

noncomputable section

open Filter Set
open scoped Topology

namespace GompertzStable

/-- Smooth absolute value; the regularization parameter is later sent to zero. -/
def softAbs (ε x : ℝ) : ℝ := Real.sqrt (x ^ 2 + ε ^ 2)

/-- Elementary bounds used to control the smoothing error. -/
theorem softAbs_properties (ε x : ℝ) (hε : 0 < ε) :
    0 < softAbs ε x ∧ |x| ≤ softAbs ε x ∧ ε ≤ softAbs ε x ∧
      (softAbs ε x) ^ 2 = x ^ 2 + ε ^ 2 := by
  have hp : 0 < x ^ 2 + ε ^ 2 := by nlinarith [sq_nonneg x, sq_pos_of_pos hε]
  refine ⟨Real.sqrt_pos.mpr hp, ?_, ?_, Real.sq_sqrt hp.le⟩
  · apply Real.le_sqrt_of_sq_le
    rw [sq_abs]
    nlinarith [sq_nonneg ε]
  · exact Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg x])

/-- The derivative of the softened absolute value is well-defined even at a zero state. -/
theorem softAbs_hasDerivWithinAt (u : ℝ → ℝ) (ε t du : ℝ) (hε : 0 < ε)
    (hu : HasDerivWithinAt u du (Ici 0) t) :
    HasDerivWithinAt (fun v ↦ softAbs ε (u v))
      (u t * du / softAbs ε (u t)) (Ici 0) t := by
  have hp := softAbs_properties ε (u t) hε
  have hh := ((hu.pow 2).add_const (ε ^ 2)).sqrt
    (by nlinarith [sq_nonneg (u t), sq_pos_of_pos hε] : u t ^ 2 + ε ^ 2 ≠ 0)
  convert hh using 1
  norm_num
  dsimp [softAbs]
  ring

/-- A purely algebraic differential estimate for the weighted smoothed norm. -/
theorem softened_decay_estimate (u v ε a a₀ a₁ P c B D η : ℝ)
    (hε : 0 < ε) (ha₀ : 0 ≤ a₀) (ha : a₀ ≤ a) (ha₁ : a ≤ a₁)
    (hP : 0 ≤ P) (hc : 0 ≤ c) (hPc : c ≤ P) (hB : 0 ≤ B) (hD : 0 ≤ D)
    (hr₁ : η * P ≤ (P - c) * a₀) (hr₂ : η ≤ D - P * B) :
    P * (u * (-a * u + B * v) / softAbs ε u) +
        v * (c * a * u - D * v) / softAbs ε v ≤
      -η * (P * softAbs ε u + softAbs ε v) + ε * (P * a₁ + D) := by
  let p := softAbs ε u
  let q := softAbs ε v
  have hp := softAbs_properties ε u hε
  have hq := softAbs_properties ε v hε
  have hp0 : 0 < p := hp.1
  have hq0 : 0 < q := hq.1
  have hpε : ε ≤ p := hp.2.2.1
  have hqε : ε ≤ q := hq.2.2.1
  have hpsq : p ^ 2 = u ^ 2 + ε ^ 2 := hp.2.2.2
  have hqsq : q ^ 2 = v ^ 2 + ε ^ 2 := hq.2.2.2
  have hprod : u * v ≤ p * q := by
    calc
      _ ≤ |u * v| := le_abs_self _
      _ = |u| * |v| := abs_mul _ _
      _ ≤ p * q := mul_le_mul hp.2.1 hq.2.1 (abs_nonneg _) hp0.le
  have ha0 : 0 ≤ a := ha₀.trans ha
  have hfirst : u * (-a * u + B * v) / p ≤ -a * p + B * q + a * ε := by
    apply (div_le_iff₀ hp0).2
    have h1 := mul_nonneg ha0 (mul_nonneg hε.le (sub_nonneg.mpr hpε))
    have h2 := mul_nonneg hB (sub_nonneg.mpr hprod)
    nlinarith
  have hsecond : v * (c * a * u - D * v) / q ≤ c * a * p - D * q + D * ε := by
    apply (div_le_iff₀ hq0).2
    have h1 := mul_nonneg hD (mul_nonneg hε.le (sub_nonneg.mpr hqε))
    have h2 := mul_nonneg (mul_nonneg hc ha0) (sub_nonneg.mpr hprod)
    nlinarith
  have hsum := add_le_add (mul_le_mul_of_nonneg_left hfirst hP) hsecond
  have h₁ := mul_nonneg (mul_nonneg (sub_nonneg.mpr hPc) (sub_nonneg.mpr ha)) hp0.le
  have h₂ := mul_nonneg (sub_nonneg.mpr hr₁) hp0.le
  have h₃ := mul_nonneg (sub_nonneg.mpr hr₂) hq0.le
  have h₄ := mul_nonneg (mul_nonneg hε.le hP) (sub_nonneg.mpr ha₁)
  change P * (u * (-a * u + B * v) / p) + v * (c * a * u - D * v) / q ≤ _
  change _ ≤ -η * (P * p + q) + ε * (P * a₁ + D)
  nlinarith

/-- A whole-trajectory exponential contraction for the cooperative error system. -/
theorem weighted_error_contraction (u v a : ℝ → ℝ) (a₀ a₁ P c B D η : ℝ)
    (ha₀ : 0 ≤ a₀) (hP : 0 ≤ P) (hc : 0 ≤ c) (hPc : c ≤ P)
    (hB : 0 ≤ B) (hD : 0 ≤ D) (hη : 0 < η)
    (hr₁ : η * P ≤ (P - c) * a₀) (hr₂ : η ≤ D - P * B)
    (ha : ∀ t, 0 ≤ t → a₀ ≤ a t ∧ a t ≤ a₁)
    (hu : ∀ t, 0 ≤ t → HasDerivWithinAt u (-a t * u t + B * v t) (Ici 0) t)
    (hv : ∀ t, 0 ≤ t → HasDerivWithinAt v (c * a t * u t - D * v t) (Ici 0) t)
    (t : ℝ) (ht : 0 ≤ t) :
    P * |u t| + |v t| ≤ (P * |u 0| + |v 0|) * Real.exp (-η * t) := by
  let V : ℝ → ℝ → ℝ := fun ε z ↦ P * softAbs ε (u z) + softAbs ε (v z)
  have hs : ∀ ε, 0 < ε → V ε t ≤ V ε 0 * Real.exp (-η * t) +
      (ε * (P * a₁ + D)) / (-η) * (Real.exp (-η * t) - 1) := by
    intro ε hε
    let d : ℝ → ℝ := fun z ↦ P *
      (u z * (-a z * u z + B * v z) / softAbs ε (u z)) +
      v z * (c * a z * u z - D * v z) / softAbs ε (v z)
    have hV : ∀ z, 0 ≤ z → HasDerivWithinAt (V ε) (d z) (Ici 0) z := by
      intro z hz
      exact ((softAbs_hasDerivWithinAt u ε z _ hε (hu z hz)).const_mul P).add
        (softAbs_hasDerivWithinAt v ε z _ hε (hv z hz))
    have hd : ∀ z, 0 ≤ z → d z ≤ -η * V ε z + ε * (P * a₁ + D) := by
      intro z hz
      exact softened_decay_estimate (u z) (v z) ε (a z) a₀ a₁ P c B D η
        hε ha₀ (ha z hz).1 (ha z hz).2 hP hc hPc hB hD hr₁ hr₂
    have hh := GompertzODE.scalar_comparison (V ε) d (-η) (ε * (P * a₁ + D)) t ht hV hd
    simpa only [gronwallBound_of_K_ne_0 (neg_ne_zero.mpr hη.ne')] using hh
  have hVc : ∀ z, Continuous fun ε ↦ V ε z := by
    intro z
    dsimp [V, softAbs]
    fun_prop
  have hL : Tendsto (fun ε ↦ V ε t) (𝓝[>] 0) (𝓝 (P * |u t| + |v t|)) := by
    have hh : Tendsto (fun ε ↦ V ε t) (𝓝[>] 0) (𝓝 (V 0 t)) :=
      ((hVc t).tendsto 0).mono_left nhdsWithin_le_nhds
    simpa [V, softAbs, Real.sqrt_sq_eq_abs] using hh
  have hR : Tendsto (fun ε ↦ V ε 0 * Real.exp (-η * t) +
      (ε * (P * a₁ + D)) / (-η) * (Real.exp (-η * t) - 1))
      (𝓝[>] 0) (𝓝 ((P * |u 0| + |v 0|) * Real.exp (-η * t))) := by
    have hh : ContinuousAt (fun ε ↦ V ε 0 * Real.exp (-η * t) +
        (ε * (P * a₁ + D)) / (-η) * (Real.exp (-η * t) - 1)) 0 := by
      exact ((hVc 0).continuousAt.mul continuousAt_const).add
        (((continuousAt_id.mul continuousAt_const).div_const _).mul continuousAt_const)
    simpa [V, softAbs, Real.sqrt_sq_eq_abs] using hh.tendsto.mono_left nhdsWithin_le_nhds
  apply le_of_tendsto_of_tendsto hL hR
  filter_upwards [self_mem_nhdsWithin] with ε hε
  exact hs ε hε

/-- An eventual exponential envelope implies convergence without a separate limit premise. -/
theorem tendsto_zero_of_exponential_bound (u : ℝ → ℝ) (K η : ℝ) (hη : 0 < η)
    (hbound : ∀ t, 0 ≤ t → |u t| ≤ K * Real.exp (-η * t)) :
    Tendsto u atTop (𝓝 0) := by
  have he : Tendsto (fun t : ℝ ↦ Real.exp (-η * t)) atTop (𝓝 0) := by
    have hh : Tendsto (fun t : ℝ ↦ η * t) atTop atTop :=
      Filter.Tendsto.const_mul_atTop hη tendsto_id
    simpa only [neg_mul] using Real.tendsto_exp_neg_atTop_nhds_zero.comp hh
  have ha : Tendsto (fun t ↦ |u t|) atTop (𝓝 0) := by
    apply squeeze_zero' (Eventually.of_forall fun _ ↦ abs_nonneg _) ?_
      (by simpa using he.const_mul K)
    filter_upwards [eventually_ge_atTop (0 : ℝ)] with t ht
    simpa only [neg_mul] using hbound t ht
  rw [tendsto_zero_iff_abs_tendsto_zero]
  exact ha

/-- Positive weights transfer weighted contraction to convergence of each error coordinate. -/
theorem weighted_errors_tendsto_zero (u v : ℝ → ℝ) (P η : ℝ) (hP : 0 < P) (hη : 0 < η)
    (hbound : ∀ t, 0 ≤ t →
      P * |u t| + |v t| ≤ (P * |u 0| + |v 0|) * Real.exp (-η * t)) :
    Tendsto u atTop (𝓝 0) ∧ Tendsto v atTop (𝓝 0) := by
  constructor
  · apply tendsto_zero_of_exponential_bound u ((P * |u 0| + |v 0|) / P) η hη
    intro t ht
    have hh := hbound t ht
    have hd : P * |u t| ≤ (P * |u 0| + |v 0|) * Real.exp (-η * t) := by
      linarith [abs_nonneg (v t)]
    have hx := (le_div_iff₀ hP).mpr (by simpa [mul_comm] using hd)
    convert hx using 1 <;> ring
  · apply tendsto_zero_of_exponential_bound v (P * |u 0| + |v 0|) η hη
    intro t ht
    have hh := hbound t ht
    have hu := mul_nonneg hP.le (abs_nonneg (u t))
    linarith

/-- The critical affine equations converge under explicit positive resource bounds;
convergence is a conclusion and is not one of the trajectory hypotheses. -/
theorem critical_converges_of_resource_bounds (x E : ℝ → ℝ)
    (s a μ c k xe Ee Emin Emax : ℝ)
    (hμ : 0 < μ) (hc : 0 < c) (hk : 0 < k) (hxe : 0 < xe) (hEmin : 0 < Emin)
    (heq₁ : s = k * xe * Ee) (heq₂ : a = Ee * (μ + c * k * xe))
    (hbounds : ∀ t, 0 ≤ t → Emin ≤ E t ∧ E t ≤ Emax)
    (hx : ∀ t, 0 ≤ t → HasDerivWithinAt x (s - k * x t * E t) (Ici 0) t)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E (a - (μ + c * k * x t) * E t) (Ici 0) t) :
    Tendsto x atTop (𝓝 xe) ∧ Tendsto E atTop (𝓝 Ee) := by
  let B := k * xe
  let D := μ + c * B
  let P := c + μ / (2 * B)
  have hB : 0 < B := mul_pos hk hxe
  have hP : 0 < P := by dsimp [P]; positivity
  have hPc : c < P := by
    dsimp [P]
    exact lt_add_of_pos_right c (div_pos hμ (by positivity))
  have hD : 0 ≤ D := by dsimp [D]; positivity
  have hPB : D - P * B = μ / 2 := by dsimp [D, P]; field_simp; ring
  let η := min ((P - c) * (k * Emin) / P) (μ / 2)
  have hη : 0 < η := lt_min (div_pos (mul_pos (sub_pos.mpr hPc) (mul_pos hk hEmin)) hP)
    (half_pos hμ)
  have hη₁ : η * P ≤ (P - c) * (k * Emin) := by
    exact (le_div_iff₀ hP).mp (min_le_left _ _)
  have hη₂ : η ≤ D - P * B := by rw [hPB]; exact min_le_right _ _
  let u := fun t ↦ x t - xe
  let v := fun t ↦ Ee - E t
  have hu : ∀ t, 0 ≤ t → HasDerivWithinAt u
      (-(k * E t) * u t + B * v t) (Ici 0) t := by
    intro t ht
    convert (hx t ht).sub_const xe using 1
    dsimp [u, v, B]
    rw [heq₁]
    ring
  have hv : ∀ t, 0 ≤ t → HasDerivWithinAt v
      (c * (k * E t) * u t - D * v t) (Ici 0) t := by
    intro t ht
    convert (hE t ht).const_sub Ee using 1
    dsimp [u, v, D, B]
    rw [heq₂]
    ring
  have hh : ∀ t, 0 ≤ t → P * |u t| + |v t| ≤
      (P * |u 0| + |v 0|) * Real.exp (-η * t) := by
    intro t ht
    exact weighted_error_contraction u v (fun z ↦ k * E z) (k * Emin) (k * Emax)
      P c B D η (mul_pos hk hEmin).le hP.le hc.le hPc.le hB.le hD hη hη₁ hη₂
      (fun z hz ↦ ⟨mul_le_mul_of_nonneg_left (hbounds z hz).1 hk.le,
        mul_le_mul_of_nonneg_left (hbounds z hz).2 hk.le⟩) hu hv t ht
  obtain ⟨hxu, hEv⟩ := weighted_errors_tendsto_zero u v P η hP hη hh
  constructor
  · simpa [u] using hxu.add_const xe
  · have hh := (tendsto_const_nhds (x := Ee)).sub hEv
    simpa [v] using hh

end GompertzStable
