import Mathlib.GompertzCriticalLimit

/-!
# Critical trajectories: convergence or escape from the equations

These are a priori theorems for forward solutions. Existence of the forward
solution is a separate theorem, not hidden in the differential hypotheses.
-/

noncomputable section

open Filter Set
open scoped Topology

namespace GompertzCriticalTrajectory

/-- A derivative lower bound gives a linear lower envelope on the whole half-line. -/
theorem linear_lower_bound (f d : ℝ → ℝ) (v t : ℝ) (ht : 0 ≤ t)
    (hf : ∀ u, 0 ≤ u → HasDerivWithinAt f (d u) (Ici 0) u)
    (hd : ∀ u, 0 ≤ u → v ≤ d u) : f 0 + v * t ≤ f t := by
  have hh := GompertzODE.scalar_comparison (fun u ↦ -f u) (fun u ↦ -d u)
    0 (-v) t ht (fun u hu ↦ (hf u hu).neg) (by
      intro u hu
      have h := hd u hu
      dsimp
      linarith)
  simp only [gronwallBound_K0] at hh
  linarith

/-- Removing a finite time shift does not change a limit at infinity. -/
theorem unshift_limit (f : ℝ → ℝ) (T l : ℝ)
    (h : Tendsto (fun u ↦ f (T + u)) atTop (𝓝 l)) : Tendsto f atTop (𝓝 l) := by
  have hh := h.comp (tendsto_atTop_add_const_right atTop (-T) tendsto_id)
  convert hh using 1
  ext t
  congr 1
  dsimp
  ring

/-- The stable critical branch converges even when the initial shifted resource is negative. -/
theorem critical_stable (x E : ℝ → ℝ) (s a μ c k xe Ee M : ℝ)
    (hμ : 0 < μ) (hc : 0 < c) (hk : 0 < k) (hxe : 0 < xe) (hEe : 0 < Ee)
    (heq₁ : s = k * xe * Ee) (heq₂ : a = Ee * (μ + c * k * xe))
    (hxpos : ∀ t, 0 ≤ t → 0 ≤ x t) (hEupper : ∀ t, 0 ≤ t → E t ≤ M)
    (hx : ∀ t, 0 ≤ t → HasDerivWithinAt x (s - k * x t * E t) (Ici 0) t)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E (a - (μ + c * k * x t) * E t)
      (Ici 0) t) : Tendsto x atTop (𝓝 xe) ∧ Tendsto E atTop (𝓝 Ee) := by
  have ha : 0 < a := by rw [heq₂]; positivity
  obtain ⟨T, hT, hpositive⟩ := GompertzPositive.eventually_positive_resource E
    (fun t ↦ μ + c * k * x t) a ha (fun t ht ↦ by have hh := hxpos t ht; positivity) hE
  have hxs := GompertzPositive.shift_derivative x
    (fun t ↦ s - k * x t * E t) T hT.le hx
  have hEs := GompertzPositive.shift_derivative E
    (fun t ↦ a - (μ + c * k * x t) * E t) T hT.le hE
  obtain ⟨hxlim, hElim⟩ :=
    GompertzCriticalLimit.critical_stable_of_positive_resource
      (fun u ↦ x (T + u)) (fun u ↦ E (T + u)) s a μ c k xe Ee M
      hμ hc hk hxe hEe heq₁ heq₂
      (fun u hu ↦ hxpos (T + u) (add_nonneg hT.le hu))
      (fun u hu ↦ hpositive (T + u) (by linarith))
      (fun u hu ↦ hEupper (T + u) (add_nonneg hT.le hu)) hxs hEs
  exact ⟨unshift_limit x T xe hxlim, unshift_limit E T Ee hElim⟩

/-- Nonpositive budget surplus and positive repair source force unbounded damage.
The claim is deduced from the equations and an upper resource bound. -/
theorem critical_escape_positive_resource (x E : ℝ → ℝ) (s a μ c k Δ M : ℝ)
    (hμ : 0 < μ) (hc : 0 < c) (hk : 0 < k) (ha : 0 < a) (hΔ : Δ ≤ 0)
    (hrel : a = c * s + Δ)
    (hxpos : ∀ t, 0 ≤ t → 0 ≤ x t)
    (hEpos : ∀ t, 0 ≤ t → 0 < E t) (hEupper : ∀ t, 0 ≤ t → E t ≤ M)
    (hx : ∀ t, 0 ≤ t → HasDerivWithinAt x (s - k * x t * E t) (Ici 0) t)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E (a - (μ + c * k * x t) * E t)
      (Ici 0) t) : Tendsto x atTop atTop := by
  classical
  let y : ℝ → ℝ := fun t ↦ x t - E t / c
  let d : ℝ → ℝ := fun t ↦ (μ * E t - Δ) / c
  have hy : ∀ t, 0 ≤ t → HasDerivWithinAt y (d t) (Ici 0) t := by
    intro t ht
    convert (hx t ht).sub ((hE t ht).div_const c) using 1
    dsimp [d]
    rw [hrel]
    field_simp
    ring
  have hdpos : ∀ t, 0 ≤ t → 0 ≤ d t := by
    intro t ht
    dsimp [d]
    exact div_nonneg (by have hh := mul_pos hμ (hEpos t ht); linarith) hc.le
  have hmono := GompertzUniversality.monotoneOn_of_nonnegative_derivative y d hy hdpos
  have hnotbounded : ¬ ∃ B : ℝ, ∀ t, 0 ≤ t → y t ≤ B := by
    rintro ⟨B, hB⟩
    let L := max 1 (μ + c * k * (B + M / c))
    have hL : 0 < L := lt_of_lt_of_le zero_lt_one (le_max_left _ _)
    have hlam : ∀ t, 0 ≤ t → μ + c * k * x t ≤ L := by
      intro t ht
      have hdiv := div_le_div_of_nonneg_right (hEupper t ht) hc.le
      have hyt := hB t ht
      dsimp [y] at hyt
      have hxb : x t ≤ B + M / c := by linarith
      exact (add_le_add_left (mul_le_mul_of_nonneg_left hxb (by positivity)) μ).trans
        (le_max_right _ _)
    let e := min (E 0) (a / L)
    have he : 0 < e := lt_min (hEpos 0 le_rfl) (div_pos ha hL)
    have hlower := GompertzPositive.resource_lower_bound E (fun t ↦ μ + c * k * x t)
      a L hL (hEpos 0 le_rfl).le ha.le (fun t ht ↦ (hEpos t ht).le) hlam hE
    have hd : ∀ t, 0 ≤ t → μ * e / c ≤ d t := by
      intro t ht
      apply (div_le_div_iff_of_pos_right hc).2
      have hh := mul_le_mul_of_nonneg_left (hlower t ht) hμ.le
      dsimp [d, e] at *
      linarith
    let v := μ * e / c
    have hv : 0 < v := div_pos (mul_pos hμ he) hc
    let t := (|B| + |y 0| + 1) / v
    have ht : 0 ≤ t := div_nonneg (by positivity) hv.le
    have hh := linear_lower_bound y d v t ht hy hd
    have hBt := hB t ht
    have hcancel : v * t = |B| + |y 0| + 1 := by dsimp [t]; field_simp
    nlinarith [le_abs_self B, neg_le_abs (y 0)]
  have hyinf : Tendsto y atTop atTop := by
    apply tendsto_atTop.2
    intro B
    have hex : ∃ t, 0 ≤ t ∧ B ≤ y t := by
      by_contra hn
      apply hnotbounded
      refine ⟨B, ?_⟩
      intro t ht
      by_contra hgt
      exact hn ⟨t, ht, (lt_of_not_ge hgt).le⟩
    obtain ⟨T, hT, hBT⟩ := hex
    exact eventually_atTop.2 ⟨T, fun t ht ↦ hBT.trans (hmono hT (hT.trans ht) ht)⟩
  apply tendsto_atTop.2
  intro B
  filter_upwards [hyinf.eventually_ge_atTop B, eventually_ge_atTop (0 : ℝ)] with t hBt ht
  have hdiv := div_nonneg (hEpos t ht).le hc.le
  dsimp [y] at hBt
  linarith

end GompertzCriticalTrajectory
