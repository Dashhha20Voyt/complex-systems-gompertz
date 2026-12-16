import Mathlib.GompertzODE
import Mathlib.Analysis.Calculus.LocalExtr.Basic

/-!
# Entry into positive repair and quantitative lower bounds
-/

noncomputable section

open Filter Set
open scoped Topology

namespace GompertzPositive

/-- Translation preserves the right-half-line differential equation. -/
theorem shift_derivative (f d : ℝ → ℝ) (T : ℝ) (hT : 0 ≤ T)
    (hf : ∀ t, 0 ≤ t → HasDerivWithinAt f (d t) (Ici 0) t) :
    ∀ u, 0 ≤ u → HasDerivWithinAt (fun v ↦ f (T + v)) (d (T + u)) (Ici 0) u := by
  intro u hu
  have hh := (hf (T + u) (add_nonneg hT hu)).scomp u
    ((hasDerivWithinAt_id u (Ici 0)).const_add T)
    (show MapsTo (fun v : ℝ ↦ T + v) (Ici 0) (Ici 0) by
      intro v hv
      exact add_nonneg hT hv)
  simpa only [Function.comp_def, one_smul] using hh

/-- A strictly positive source eventually makes a linear resource strictly positive forever. -/
theorem eventually_positive_resource (E lam : ℝ → ℝ) (a : ℝ) (ha : 0 < a)
    (hlam : ∀ t, 0 ≤ t → 0 ≤ lam t)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E (a - lam t * E t) (Ici 0) t) :
    ∃ T : ℝ, 0 < T ∧ ∀ t, T ≤ t → 0 < E t := by
  have hex : ∃ T : ℝ, 0 ≤ T ∧ 0 < E T := by
    by_contra hn
    have hnonpos : ∀ t, 0 ≤ t → E t ≤ 0 := by
      intro t ht
      by_contra h
      exact hn ⟨t, ht, lt_of_not_ge h⟩
    let t := (|E 0| + 1) / a
    have ht : 0 ≤ t := div_nonneg (by positivity) ha.le
    have hh := GompertzODE.scalar_comparison (fun u ↦ -E u)
      (fun u ↦ -(a - lam u * E u)) 0 (-a) t ht (fun u hu ↦ (hE u hu).neg)
      (by
        intro u hu
        have hprod := mul_nonpos_of_nonneg_of_nonpos (hlam u hu) (hnonpos u hu)
        dsimp
        linarith)
    simp only [gronwallBound_K0] at hh
    have hcancel : a * t = |E 0| + 1 := by dsimp [t]; field_simp
    have hx := hnonpos t ht
    nlinarith [neg_le_abs (E 0)]
  obtain ⟨T, hT, hET⟩ := hex
  have hshift := shift_derivative E (fun t ↦ a - lam t * E t) T hT hE
  have hnonneg : ∀ u, 0 ≤ u → 0 ≤ E (T + u) := by
    intro u hu
    have hh := GompertzODE.upper_barrier (fun v ↦ -E (T + v))
      (fun v ↦ -(a - lam (T + v) * E (T + v))) 0 u hu
      (by simpa using neg_nonpos.mpr hET.le) (fun v hv ↦ (hshift v hv).neg) (by
        intro v hv he
        have he0 : E (T + v) = 0 := by linarith
        simp only [he0, mul_zero, sub_zero]
        linarith)
    linarith
  refine ⟨T + 1, by linarith, ?_⟩
  intro t ht
  have htt : T < t := by linarith
  have hEt : 0 ≤ E t := by
    have hh := hnonneg (t - T) (by linarith)
    simpa using hh
  by_contra hn
  have he0 : E t = 0 := le_antisymm (le_of_not_gt hn) hEt
  have hmin : IsLocalMin E t := by
    change ∀ᶠ z in 𝓝 t, E t ≤ E z
    filter_upwards [Ioi_mem_nhds htt] with z hz
    rw [he0]
    have hh := hnonneg (z - T) (le_of_lt (sub_pos.mpr hz))
    simpa using hh
  have hd := (hE t (by linarith)).hasDerivAt (Ici_mem_nhds (by linarith))
  have hz := hmin.hasDerivAt_eq_zero hd
  rw [he0, mul_zero, sub_zero] at hz
  linarith

/-- A positive bounded damping gives a uniform lower resource bound. -/
theorem resource_lower_bound (E lam : ℝ → ℝ) (a L : ℝ) (hL : 0 < L)
    (hE0 : 0 ≤ E 0) (ha : 0 ≤ a)
    (hpos : ∀ t, 0 ≤ t → 0 ≤ E t)
    (hlam : ∀ t, 0 ≤ t → lam t ≤ L)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E (a - lam t * E t) (Ici 0) t) :
    ∀ t, 0 ≤ t → min (E 0) (a / L) ≤ E t := by
  intro t ht
  have hh := GompertzODE.scalar_comparison (fun u ↦ -E u)
    (fun u ↦ -(a - lam u * E u)) (-L) (-a) t ht (fun u hu ↦ (hE u hu).neg) (by
      intro u hu
      have hmul := mul_le_mul_of_nonneg_right (hlam u hu) (hpos u hu)
      nlinarith)
  rw [gronwallBound_of_K_ne_0 (neg_ne_zero.mpr hL.ne')] at hh
  have he0 := (Real.exp_pos (-L * t)).le
  have he1 : Real.exp (-L * t) ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith)
  have hmin0 := min_le_left (E 0) (a / L)
  have hmin1 := min_le_right (E 0) (a / L)
  have hm0 := mul_nonneg (sub_nonneg.mpr hmin0) he0
  have hm1 := mul_nonneg (sub_nonneg.mpr hmin1) (sub_nonneg.mpr he1)
  have hd : -a / -L = a / L := by ring
  rw [hd] at hh
  nlinarith

end GompertzPositive
