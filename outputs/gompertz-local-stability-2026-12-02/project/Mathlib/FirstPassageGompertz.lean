import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Mathlib.MeasureTheory.Function.ConvergenceInMeasure
import Mathlib.MeasureTheory.Integral.DominatedConvergence
import Mathlib.MeasureTheory.Measure.Real
import Mathlib.Probability.Independence.Basic
import Mathlib.Tactic

/-!
# Rare first-passage events and Gompertz survival

The analytic theorem `rare_events_product_limit` uses nonnegative probabilities, a vanishing
common upper bound, and convergence of their sum. It does not claim that arbitrary first-passage
times are Gumbel. `rare_events_gompertz` specializes the sum limit to an explicit exponential
function of time. The final declarations identify conditional minimum-Gumbel survival and
differentiate Gompertz survival. No conclusion about hazard convergence follows from weak
convergence alone.
-/

open Filter
open scoped Topology BigOperators

namespace FirstPassageGompertz

open MeasureTheory ProbabilityTheory

/-- Independent passage times give the finite-product survival formula. The event on the left
is survival past `t` of the earliest passage. Measurability and independence are explicit. -/
theorem independent_fpt_survival {Ω : Type*} [MeasurableSpace Ω]
    (μ : Measure Ω) [IsProbabilityMeasure μ] {n : ℕ}
    (τ : Fin n → Ω → ℝ) (hτ : ∀ i, Measurable (τ i)) (hi : iIndepFun τ μ) (t : ℝ) :
    μ.real {ω | ∀ i, t < τ i ω} = ∏ i : Fin n, (1 - μ.real {ω | τ i ω ≤ t}) := by
  have hsets : {ω | ∀ i, t < τ i ω} = ⋂ i, (τ i) ⁻¹' Set.Ioi t := by
    ext ω
    simp
  have hprob : μ (⋂ i, (τ i) ⁻¹' Set.Ioi t) = ∏ i, μ ((τ i) ⁻¹' Set.Ioi t) :=
    hi.meas_iInter (fun i ↦ ⟨Set.Ioi t, measurableSet_Ioi, rfl⟩)
  rw [hsets, measureReal_def, hprob, ENNReal.toReal_prod]
  apply Finset.prod_congr rfl
  intro i _
  have hcompl : (τ i) ⁻¹' Set.Ioi t = {ω | τ i ω ≤ t}ᶜ := by
    ext ω
    simp
  change μ.real ((τ i) ⁻¹' Set.Ioi t) = _
  rw [hcompl, measureReal_compl (measurableSet_le (hτ i) measurable_const)]
  simp

/-- Elementary logarithm bounds for a probability below a common upper bound. -/
theorem log_one_sub_bounds {p m : ℝ} (hp : 0 ≤ p) (hpm : p ≤ m) (hm : m < 1) :
    -(p / (1 - m)) ≤ Real.log (1 - p) ∧ Real.log (1 - p) ≤ -p := by
  have hpos : 0 < 1 - p := sub_pos.mpr (lt_of_le_of_lt hpm hm)
  constructor
  · have hlog := Real.one_sub_inv_le_log_of_pos hpos
    have heq : 1 - (1 - p)⁻¹ = -(p / (1 - p)) := by
      field_simp [ne_of_gt hpos]
      ring
    rw [heq] at hlog
    have hdiv : p / (1 - p) ≤ p / (1 - m) :=
      div_le_div_of_nonneg_left hp (sub_pos.mpr hm) (by linarith)
    exact (neg_le_neg hdiv).trans hlog
  · have hlog := Real.log_le_sub_one_of_pos hpos
    linarith

/-- Law of small numbers, stated directly for finite products of survival probabilities. -/
theorem rare_events_product_limit
    (p : (n : ℕ) → Fin n → ℝ) (m : ℕ → ℝ) (L : ℝ)
    (hp : ∀ n i, 0 ≤ p n i) (hpm : ∀ n i, p n i ≤ m n)
    (hm : Tendsto m atTop (𝓝 0))
    (hs : Tendsto (fun n ↦ ∑ i : Fin n, p n i) atTop (𝓝 L)) :
    Tendsto (fun n ↦ ∏ i : Fin n, (1 - p n i)) atTop (𝓝 (Real.exp (-L))) := by
  have hm1 : ∀ᶠ n in atTop, m n < 1 := hm.eventually (gt_mem_nhds (by norm_num))
  have hbounds : ∀ᶠ n in atTop,
      -(∑ i : Fin n, p n i) / (1 - m n) ≤ ∑ i : Fin n, Real.log (1 - p n i) ∧
      (∑ i : Fin n, Real.log (1 - p n i)) ≤ -(∑ i : Fin n, p n i) := by
    filter_upwards [hm1] with n hn
    constructor
    · simpa only [Finset.sum_neg_distrib, Finset.sum_div, neg_div] using
        Finset.sum_le_sum (s := Finset.univ)
          (fun i _ ↦ (log_one_sub_bounds (hp n i) (hpm n i) hn).1)
    · simpa only [Finset.sum_neg_distrib] using
        Finset.sum_le_sum (s := Finset.univ)
          (fun i _ ↦ (log_one_sub_bounds (hp n i) (hpm n i) hn).2)
  have hlow : Tendsto (fun n ↦ -(∑ i : Fin n, p n i) / (1 - m n)) atTop (𝓝 (-L)) := by
    simpa using hs.neg.div (tendsto_const_nhds.sub hm) (by norm_num : (1 : ℝ) - 0 ≠ 0)
  have hlogs : Tendsto (fun n ↦ ∑ i : Fin n, Real.log (1 - p n i)) atTop (𝓝 (-L)) :=
    tendsto_of_tendsto_of_tendsto_of_le_of_le' hlow hs.neg
      (hbounds.mono fun _ h ↦ h.1) (hbounds.mono fun _ h ↦ h.2)
  have heq : ∀ᶠ n in atTop,
      Real.exp (∑ i : Fin n, Real.log (1 - p n i)) = ∏ i : Fin n, (1 - p n i) := by
    filter_upwards [hm1] with n hn
    rw [Real.exp_sum]
    apply Finset.prod_congr rfl
    intro i _
    exact Real.exp_log (sub_pos.mpr (lt_of_le_of_lt (hpm n i) hn))
  exact (Real.continuous_exp.tendsto (-L) |>.comp hlogs).congr' heq

/-- With convergence of summed nonnegative densities, the corresponding sums of component
hazards converge as well. This is an additional theorem, not a consequence of weak convergence. -/
theorem rare_events_hazard_sum_limit
    (p f : (n : ℕ) → Fin n → ℝ) (m : ℕ → ℝ) (H : ℝ)
    (hp : ∀ n i, 0 ≤ p n i) (hf : ∀ n i, 0 ≤ f n i)
    (hpm : ∀ n i, p n i ≤ m n) (hm : Tendsto m atTop (𝓝 0))
    (hs : Tendsto (fun n ↦ ∑ i : Fin n, f n i) atTop (𝓝 H)) :
    Tendsto (fun n ↦ ∑ i : Fin n, f n i / (1 - p n i)) atTop (𝓝 H) := by
  have hm1 : ∀ᶠ n in atTop, m n < 1 := hm.eventually (gt_mem_nhds (by norm_num))
  have hbounds : ∀ᶠ n in atTop,
      (∑ i : Fin n, f n i) ≤ ∑ i : Fin n, f n i / (1 - p n i) ∧
      (∑ i : Fin n, f n i / (1 - p n i)) ≤ (∑ i : Fin n, f n i) / (1 - m n) := by
    filter_upwards [hm1] with n hn
    constructor
    · apply Finset.sum_le_sum
      intro i _
      apply (le_div_iff₀ (sub_pos.mpr (lt_of_le_of_lt (hpm n i) hn))).2
      nlinarith [mul_nonneg (hf n i) (hp n i)]
    · rw [Finset.sum_div]
      apply Finset.sum_le_sum
      intro i _
      exact div_le_div_of_nonneg_left (hf n i) (sub_pos.mpr hn) (by linarith [hpm n i])
  have hupper : Tendsto (fun n ↦ (∑ i : Fin n, f n i) / (1 - m n)) atTop (𝓝 H) := by
    simpa using hs.div (tendsto_const_nhds.sub hm) (by norm_num : (1 : ℝ) - 0 ≠ 0)
  exact tendsto_of_tendsto_of_tendsto_of_le_of_le' hs hupper
    (hbounds.mono fun _ h ↦ h.1) (hbounds.mono fun _ h ↦ h.2)

/-- Gompertz survival in parameters `c = A / B` and `b = B`. -/
noncomputable def gompertzSurvival (c b t : ℝ) : ℝ :=
  Real.exp (-c * (Real.exp (b * t) - 1))

/-- An exponential limit of accumulated rare first-passage probabilities gives Gompertz survival.
The time coordinate is the one in the hypotheses; no hidden nonlinear time change is used. -/
theorem rare_events_gompertz
    (p : (n : ℕ) → Fin n → ℝ → ℝ) (m : ℕ → ℝ → ℝ)
    (c b : ℝ) (_hc : 0 < c) (_hb : 0 < b)
    (hp : ∀ n i t, 0 ≤ t → 0 ≤ p n i t)
    (hpm : ∀ n i t, 0 ≤ t → p n i t ≤ m n t)
    (hm : ∀ t, 0 ≤ t → Tendsto (fun n ↦ m n t) atTop (𝓝 0))
    (hs : ∀ t, 0 ≤ t → Tendsto (fun n ↦ ∑ i : Fin n, p n i t) atTop
      (𝓝 (c * (Real.exp (b * t) - 1)))) :
    ∀ t, 0 ≤ t → Tendsto (fun n ↦ ∏ i : Fin n, (1 - p n i t)) atTop
      (𝓝 (gompertzSurvival c b t)) := by
  intro t ht
  simpa [gompertzSurvival, neg_mul] using
    rare_events_product_limit (fun n i ↦ p n i t) (fun n ↦ m n t)
      (c * (Real.exp (b * t) - 1)) (fun n i ↦ hp n i t ht)
      (fun n i ↦ hpm n i t ht) (hm t ht) (hs t ht)

/-- Probability-level Gompertz limit for the earliest of independent real-valued passage times.
This is a distributional theorem: passage times are inputs, not constructed from process paths. -/
theorem independent_fpt_gompertz {Ω : Type*} [MeasurableSpace Ω]
    (μ : Measure Ω) [IsProbabilityMeasure μ]
    (τ : (n : ℕ) → Fin n → Ω → ℝ)
    (hτ : ∀ n i, Measurable (τ n i)) (hi : ∀ n, iIndepFun (τ n) μ)
    (m : ℕ → ℝ → ℝ) (c b : ℝ) (hc : 0 < c) (hb : 0 < b)
    (hpm : ∀ n i t, 0 ≤ t → μ.real {ω | τ n i ω ≤ t} ≤ m n t)
    (hm : ∀ t, 0 ≤ t → Tendsto (fun n ↦ m n t) atTop (𝓝 0))
    (hs : ∀ t, 0 ≤ t → Tendsto (fun n ↦ ∑ i : Fin n, μ.real {ω | τ n i ω ≤ t})
      atTop (𝓝 (c * (Real.exp (b * t) - 1)))) :
    ∀ t, 0 ≤ t → Tendsto (fun n ↦ μ.real {ω | ∀ i, t < τ n i ω}) atTop
      (𝓝 (gompertzSurvival c b t)) := by
  intro t ht
  have heq : (fun n ↦ μ.real {ω | ∀ i, t < τ n i ω}) =
      (fun n ↦ ∏ i : Fin n, (1 - μ.real {ω | τ n i ω ≤ t})) :=
    funext fun n ↦ independent_fpt_survival μ (τ n) (hτ n) (hi n) t
  rw [heq]
  exact rare_events_gompertz (fun n i u ↦ μ.real {ω | τ n i ω ≤ u}) m c b hc hb
    (fun _ _ _ _ ↦ measureReal_nonneg) hpm hm hs t ht

/-- Minimum-Gumbel survival on the whole real line. -/
noncomputable def minGumbelSurvival (c b t : ℝ) : ℝ :=
  Real.exp (-c * Real.exp (b * t))

/-- Conditioning minimum-Gumbel survival on survival to zero gives Gompertz survival. -/
theorem conditional_gumbel_eq_gompertz (c b t : ℝ) :
    minGumbelSurvival c b t / minGumbelSurvival c b 0 = gompertzSurvival c b t := by
  simp only [minGumbelSurvival, gompertzSurvival, mul_zero, Real.exp_zero, mul_one]
  rw [← Real.exp_sub]
  congr 1
  ring

/-- The derivative needed for the Gompertz hazard calculation. -/
theorem gompertz_hasDerivAt (c b t : ℝ) :
    HasDerivAt (gompertzSurvival c b)
      (-(c * b * Real.exp (b * t)) * gompertzSurvival c b t) t := by
  have hinner : HasDerivAt (fun x : ℝ ↦ -c * (Real.exp (b * x) - 1))
      (-c * (Real.exp (b * t) * b)) t := by
    simpa using (((hasDerivAt_id t).const_mul b).exp.sub_const 1).const_mul (-c)
  convert hinner.exp using 1
  simp only [gompertzSurvival]
  ring

/-- The hazard of the limiting distribution is exactly exponential. -/
theorem gompertz_hazard (c b t : ℝ) :
    -deriv (gompertzSurvival c b) t / gompertzSurvival c b t =
      c * b * Real.exp (b * t) := by
  rw [(gompertz_hasDerivAt c b t).deriv]
  have hne : gompertzSurvival c b t ≠ 0 := Real.exp_ne_zero _
  field_simp

end FirstPassageGompertz

#print axioms FirstPassageGompertz.rare_events_product_limit
#print axioms FirstPassageGompertz.rare_events_hazard_sum_limit
#print axioms FirstPassageGompertz.rare_events_gompertz
#print axioms FirstPassageGompertz.independent_fpt_gompertz
#print axioms FirstPassageGompertz.conditional_gumbel_eq_gompertz
#print axioms FirstPassageGompertz.gompertz_hazard

/-!
# Marked branching dynamics

For one initial particle with birth rate `b` and independent lethal marking probability `e`,
the backward branching equation is `q' = b * ((1-e) * q^2 - q)`, with `q(0)=1`.
This section derives the solution, the rare-event sum limit, and Gompertz survival from this
equation. Derivatives are within the nonnegative half-line, including the initial endpoint.
The probabilistic derivation of the backward equation and a pathwise CTMC construction are
not formalized here; the backward equation is the explicit mathematical dynamics contract.
-/

namespace MarkedBranchingGompertz

open FirstPassageGompertz

/-- The unique positive solution of the backward branching equation. -/
theorem branching_survival_from_dynamics (q : ℝ → ℝ) (b e : ℝ)
    (h0 : q 0 = 1) (hpos : ∀ t, 0 ≤ t → 0 < q t)
    (hode : ∀ t, 0 ≤ t → HasDerivWithinAt q
      (b * ((1 - e) * (q t) ^ 2 - q t)) (Set.Ici 0) t)
    (t : ℝ) (ht : 0 ≤ t) :
    q t = 1 / (1 + e * (Real.exp (b * t) - 1)) := by
  let F : ℝ → ℝ := fun x ↦ Real.exp (-b * x) * ((q x)⁻¹ - (1 - e))
  have hF : ∀ x, 0 ≤ x → HasDerivWithinAt F 0 (Set.Ici 0) x := by
    intro x hx
    have hqne : q x ≠ 0 := ne_of_gt (hpos x hx)
    have he : HasDerivAt (fun u : ℝ ↦ Real.exp (-b * u))
        (Real.exp (-b * x) * (-b)) x := by
      simpa using ((hasDerivAt_id x).const_mul (-b)).exp
    have hd := he.hasDerivWithinAt.mul ((hode x hx).inv hqne |>.sub_const (1 - e))
    convert hd using 1
    dsimp
    field_simp [hqne]
    ring
  have hbound : ‖F t - F 0‖ ≤ (0 : ℝ) * ‖t - 0‖ :=
    Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
      (fun x hx ↦ hF x hx) (fun _ _ ↦ by simp) (convex_Ici 0) (by simp) ht
  have hconst : F t = F 0 := sub_eq_zero.mp
    (norm_eq_zero.mp (le_antisymm (by simpa using hbound) (norm_nonneg _)))
  have hfirst : Real.exp (-b * t) * ((q t)⁻¹ - (1 - e)) = e := by
    simpa [F, h0] using hconst
  have hexp : Real.exp (b * t) * Real.exp (-b * t) = 1 := by
    rw [← Real.exp_add, show b * t + -b * t = 0 by ring, Real.exp_zero]
  have hinv : (q t)⁻¹ = 1 + e * (Real.exp (b * t) - 1) := by
    have hmul := congrArg (fun z : ℝ ↦ Real.exp (b * t) * z) hfirst
    dsimp only at hmul
    rw [← mul_assoc, hexp, one_mul] at hmul
    nlinarith
  calc
    q t = ((q t)⁻¹)⁻¹ := (inv_inv _).symm
    _ = 1 / (1 + e * (Real.exp (b * t) - 1)) := by rw [hinv, one_div]

/-- A marking probability that is valid in every row, with asymptotic scale `c/n`. -/
noncomputable def markProbability (c : ℝ) (n : ℕ) : ℝ := c / ((n : ℝ) + c)

/-- One-lineage failure probability, now derived from a branching dynamics model. -/
noncomputable def branchingFailure (c b : ℝ) (n : ℕ) (t : ℝ) : ℝ :=
  c * (Real.exp (b * t) - 1) / ((n : ℝ) + c * Real.exp (b * t))

theorem branching_denominator_pos {c : ℝ} (hc : 0 < c) (b : ℝ) (n : ℕ) (t : ℝ) :
    0 < (n : ℝ) + c * Real.exp (b * t) :=
  add_pos_of_nonneg_of_pos (Nat.cast_nonneg _) (mul_pos hc (Real.exp_pos _))

theorem markProbability_bounds {c : ℝ} (hc : 0 < c) (n : ℕ) :
    0 < markProbability c n ∧ markProbability c n ≤ 1 := by
  have hd : 0 < (n : ℝ) + c := add_pos_of_nonneg_of_pos (Nat.cast_nonneg _) hc
  constructor
  · exact div_pos hc hd
  · exact (div_le_one hd).2 (by linarith [Nat.cast_nonneg (α := ℝ) n])

/-- Closed-form failure probability obtained from the solution of the branching equation. -/
theorem one_sub_branching_solution {c : ℝ} (hc : 0 < c) (b : ℝ) (n : ℕ) (t : ℝ) :
    1 - 1 / (1 + markProbability c n * (Real.exp (b * t) - 1)) =
      branchingFailure c b n t := by
  have hd : (n : ℝ) + c ≠ 0 :=
    ne_of_gt (add_pos_of_nonneg_of_pos (Nat.cast_nonneg _) hc)
  have he := ne_of_gt (branching_denominator_pos hc b n t)
  unfold markProbability branchingFailure
  have hden : 1 + c / ((n : ℝ) + c) * (Real.exp (b * t) - 1) =
      ((n : ℝ) + c * Real.exp (b * t)) / ((n : ℝ) + c) := by
    field_simp [hd]
    ring
  rw [hden]
  field_simp [hd, he]
  ring

theorem branchingFailure_nonneg {c b t : ℝ} (hc : 0 < c) (hb : 0 ≤ b)
    (ht : 0 ≤ t) (n : ℕ) : 0 ≤ branchingFailure c b n t := by
  apply div_nonneg
  · exact mul_nonneg hc.le (sub_nonneg.mpr (Real.one_le_exp_iff.mpr (mul_nonneg hb ht)))
  · exact (branching_denominator_pos hc b n t).le

/-- The individual failure probability vanishes; no assumption about this limit is made. -/
theorem branchingFailure_tendsto_zero {c : ℝ} (hc : 0 < c) (b t : ℝ) :
    Tendsto (fun n ↦ branchingFailure c b n t) atTop (𝓝 0) := by
  let D := c * Real.exp (b * t)
  let C := c * (Real.exp (b * t) - 1)
  have hD : D ≠ 0 := ne_of_gt (mul_pos hc (Real.exp_pos _))
  have hlim : Tendsto (fun n : ℕ ↦ C / D * (1 - (n : ℝ) / (n + D))) atTop (𝓝 0) := by
    convert tendsto_const_nhds.mul
      (tendsto_const_nhds.sub (tendsto_natCast_div_add_atTop (𝕜 := ℝ) D)) using 1
    norm_num
  apply hlim.congr'
  filter_upwards [] with n
  dsimp [C, D, branchingFailure]
  field_simp [hD, ne_of_gt (branching_denominator_pos hc b n t)]
  ring

/-- This is the formerly assumed exponential sum limit, derived from branching dynamics. -/
theorem branching_failure_sum_limit (c b t : ℝ) :
    Tendsto (fun n ↦ ∑ _i : Fin n, branchingFailure c b n t) atTop
      (𝓝 (c * (Real.exp (b * t) - 1))) := by
  have hlim := (tendsto_natCast_div_add_atTop (𝕜 := ℝ) (c * Real.exp (b * t))).const_mul
    (c * (Real.exp (b * t) - 1))
  convert hlim using 1
  · funext n
    simp [branchingFailure, mul_div_assoc]
    ring
  · simp

/-- Gompertz survival from branching-derived component probabilities. -/
theorem branching_gompertz_limit {c b : ℝ} (hc : 0 < c) (hb : 0 < b)
    (t : ℝ) (ht : 0 ≤ t) :
    Tendsto (fun n ↦ (1 - branchingFailure c b n t) ^ n) atTop
      (𝓝 (gompertzSurvival c b t)) := by
  have h := rare_events_product_limit (fun n _i ↦ branchingFailure c b n t)
    (fun n ↦ branchingFailure c b n t) (c * (Real.exp (b * t) - 1))
    (fun n _i ↦ branchingFailure_nonneg hc hb.le ht n) (fun _ _ ↦ le_rfl)
    (branchingFailure_tendsto_zero hc b t) (branching_failure_sum_limit c b t)
  simpa [gompertzSurvival, neg_mul] using h

/-- Main dynamics-to-Gompertz theorem. The hypotheses are a constant-coefficient backward
branching equation, initial survival one, and positivity. No exponential sum limit is assumed. -/
theorem gompertz_from_branching_dynamics {c b : ℝ} (hc : 0 < c) (hb : 0 < b)
    (q : ℕ → ℝ → ℝ) (h0 : ∀ n, q n 0 = 1)
    (hpos : ∀ n t, 0 ≤ t → 0 < q n t)
    (hode : ∀ n t, 0 ≤ t → HasDerivWithinAt (q n)
      (b * ((1 - markProbability c n) * (q n t) ^ 2 - q n t)) (Set.Ici 0) t)
    (t : ℝ) (ht : 0 ≤ t) :
    Tendsto (fun n ↦ (q n t) ^ n) atTop (𝓝 (gompertzSurvival c b t)) := by
  have heq : ∀ n, q n t = 1 - branchingFailure c b n t := by
    intro n
    have hq := branching_survival_from_dynamics (q n) b (markProbability c n)
      (h0 n) (hpos n) (hode n) t ht
    have hp := one_sub_branching_solution hc b n t
    linarith
  simpa only [heq] using branching_gompertz_limit hc hb t ht

/-- Probability-level dynamics theorem: independent passage times with a common within-row
survival governed by the backward branching equation have a Gompertz earliest-passage limit. -/
theorem independent_fpt_from_branching_dynamics {Ω : Type*} [MeasurableSpace Ω]
    (μ : MeasureTheory.Measure Ω) [MeasureTheory.IsProbabilityMeasure μ]
    (τ : (n : ℕ) → Fin n → Ω → ℝ)
    (hτ : ∀ n i, Measurable (τ n i))
    (hi : ∀ n, ProbabilityTheory.iIndepFun (τ n) μ)
    {c b : ℝ} (hc : 0 < c) (hb : 0 < b)
    (q : ℕ → ℝ → ℝ)
    (hqprob : ∀ n i t, 0 ≤ t → μ.real {ω | t < τ n i ω} = q n t)
    (h0 : ∀ n, q n 0 = 1) (hpos : ∀ n t, 0 ≤ t → 0 < q n t)
    (hode : ∀ n t, 0 ≤ t → HasDerivWithinAt (q n)
      (b * ((1 - markProbability c n) * (q n t) ^ 2 - q n t)) (Set.Ici 0) t)
    (t : ℝ) (ht : 0 ≤ t) :
    Tendsto (fun n ↦ μ.real {ω | ∀ i, t < τ n i ω}) atTop
      (𝓝 (gompertzSurvival c b t)) := by
  have heq : ∀ n, μ.real {ω | ∀ i, t < τ n i ω} = (q n t) ^ n := by
    intro n
    rw [independent_fpt_survival μ (τ n) (hτ n) (hi n) t]
    have hcomponent : ∀ i : Fin n, 1 - μ.real {ω | τ n i ω ≤ t} = q n t := by
      intro i
      have hcompl : {ω | t < τ n i ω} = {ω | τ n i ω ≤ t}ᶜ := by
        ext ω
        simp
      have hprob := hqprob n i t ht
      rw [hcompl, MeasureTheory.measureReal_compl
        (measurableSet_le (hτ n i) measurable_const)] at hprob
      simpa using hprob
    simp only [hcomponent, Finset.prod_const, Finset.card_univ, Fintype.card_fin]
  simpa only [heq] using gompertz_from_branching_dynamics hc hb q h0 hpos hode t ht

end MarkedBranchingGompertz

#print axioms MarkedBranchingGompertz.branching_survival_from_dynamics
#print axioms MarkedBranchingGompertz.branching_failure_sum_limit
#print axioms MarkedBranchingGompertz.gompertz_from_branching_dynamics
#print axioms MarkedBranchingGompertz.independent_fpt_from_branching_dynamics

/-!
# Universality under rare independent marking

`K n` may be any measurable random event count: dependence, non-Markov dynamics and memory
are allowed. The integral of `(1-e n)^(K n)` is the survival representation obtained by
marking potential events independently with probability `e n`, independently of the count path.
The count process itself and the construction of independent marks are not built here.
The new theorem proves convergence in probability of accumulated exposure is sufficient,
and admits random limiting exposures, yielding mixtures instead of requiring Gompertz.
-/

namespace RareMarkingUniversality

open MeasureTheory FirstPassageGompertz

/-- Universal scalar limit; the count is arbitrary and need not equal the sequence index. -/
theorem count_survival_limit (e : ℕ → ℝ) (k : ℕ → ℕ) (H : ℝ)
    (he : ∀ n, 0 ≤ e n ∧ e n ≤ 1) (he0 : Tendsto e atTop (𝓝 0))
    (hH : Tendsto (fun n ↦ (k n : ℝ) * e n) atTop (𝓝 H)) :
    Tendsto (fun n ↦ (1 - e n) ^ k n) atTop (𝓝 (Real.exp (-H))) := by
  have he1 : ∀ᶠ n in atTop, e n < 1 := he0.eventually (gt_mem_nhds (by norm_num))
  have hbounds : ∀ᶠ n in atTop,
      -((k n : ℝ) * e n) / (1 - e n) ≤ (k n : ℝ) * Real.log (1 - e n) ∧
      (k n : ℝ) * Real.log (1 - e n) ≤ -((k n : ℝ) * e n) := by
    filter_upwards [he1] with n hn
    have h := log_one_sub_bounds (he n).1 le_rfl hn
    constructor
    · simpa only [mul_neg, mul_div_assoc, neg_div] using
        mul_le_mul_of_nonneg_left h.1 (Nat.cast_nonneg (α := ℝ) (k n))
    · simpa only [mul_neg] using
        mul_le_mul_of_nonneg_left h.2 (Nat.cast_nonneg (α := ℝ) (k n))
  have hlo : Tendsto (fun n ↦ -((k n : ℝ) * e n) / (1 - e n)) atTop (𝓝 (-H)) := by
    simpa using hH.neg.div (tendsto_const_nhds.sub he0) (by norm_num : (1 : ℝ) - 0 ≠ 0)
  have hl : Tendsto (fun n ↦ (k n : ℝ) * Real.log (1 - e n)) atTop (𝓝 (-H)) :=
    tendsto_of_tendsto_of_tendsto_of_le_of_le' hlo hH.neg
      (hbounds.mono fun _ h ↦ h.1) (hbounds.mono fun _ h ↦ h.2)
  have heq : ∀ᶠ n in atTop,
      Real.exp ((k n : ℝ) * Real.log (1 - e n)) = (1 - e n) ^ k n := by
    filter_upwards [he1] with n hn
    rw [Real.exp_nat_mul, Real.exp_log (sub_pos.mpr hn)]
  exact (Real.continuous_exp.tendsto (-H) |>.comp hl).congr' heq

/-- Expected no-mark probability converges to the Laplace transform of an a.e. limiting exposure. -/
theorem marking_limit_ae {Ω : Type*} [MeasurableSpace Ω]
    (μ : Measure Ω) [IsProbabilityMeasure μ]
    (e : ℕ → ℝ) (K : ℕ → Ω → ℕ) (H : Ω → ℝ)
    (he : ∀ n, 0 ≤ e n ∧ e n ≤ 1) (he0 : Tendsto e atTop (𝓝 0))
    (hK : ∀ n, Measurable (K n))
    (hH : ∀ᵐ ω ∂μ, Tendsto (fun n ↦ (K n ω : ℝ) * e n) atTop (𝓝 (H ω))) :
    Tendsto (fun n ↦ ∫ ω, (1 - e n) ^ K n ω ∂μ) atTop
      (𝓝 (∫ ω, Real.exp (-H ω) ∂μ)) := by
  apply tendsto_integral_of_dominated_convergence (fun _ ↦ (1 : ℝ))
  · intro n
    exact ((measurable_of_countable (fun k : ℕ ↦ (1 - e n) ^ k)).comp
      (hK n)).aestronglyMeasurable
  · exact integrable_const _
  · intro n
    filter_upwards [] with ω
    rw [Real.norm_eq_abs, abs_of_nonneg (pow_nonneg (sub_nonneg.mpr (he n).2) _)]
    exact pow_le_one₀ (sub_nonneg.mpr (he n).2) (by linarith [(he n).1])
  · filter_upwards [hH] with ω hω
    exact count_survival_limit e (fun n ↦ K n ω) (H ω) he he0 hω

/-- Main universality theorem: convergence in probability of exposure suffices. The event
counts need not be independent, identically distributed, Markov, or generated by branching. -/
theorem marking_limit_in_probability {Ω : Type*} [MeasurableSpace Ω]
    (μ : Measure Ω) [IsProbabilityMeasure μ]
    (e : ℕ → ℝ) (K : ℕ → Ω → ℕ) (H : Ω → ℝ)
    (he : ∀ n, 0 ≤ e n ∧ e n ≤ 1) (he0 : Tendsto e atTop (𝓝 0))
    (hK : ∀ n, Measurable (K n))
    (hH : TendstoInMeasure μ (fun n ω ↦ (K n ω : ℝ) * e n) atTop H) :
    Tendsto (fun n ↦ ∫ ω, (1 - e n) ^ K n ω ∂μ) atTop
      (𝓝 (∫ ω, Real.exp (-H ω) ∂μ)) := by
  refine tendsto_of_subseq_tendsto fun ns hns ↦ ?_
  obtain ⟨ms, hms, hconv⟩ := (hH.comp hns).exists_seq_tendsto_ae
  refine ⟨ms, ?_⟩
  exact marking_limit_ae μ (fun n ↦ e (ns (ms n))) (fun n ↦ K (ns (ms n))) H
    (fun n ↦ he (ns (ms n))) (he0.comp (hns.comp hms.tendsto_atTop))
    (fun n ↦ hK (ns (ms n))) hconv

/-- Self-averaging exposure gives a deterministic survival limit. -/
theorem deterministic_exposure_limit {Ω : Type*} [MeasurableSpace Ω]
    (μ : Measure Ω) [IsProbabilityMeasure μ]
    (e : ℕ → ℝ) (K : ℕ → Ω → ℕ) (L : ℝ)
    (he : ∀ n, 0 ≤ e n ∧ e n ≤ 1) (he0 : Tendsto e atTop (𝓝 0))
    (hK : ∀ n, Measurable (K n))
    (hL : TendstoInMeasure μ (fun n ω ↦ (K n ω : ℝ) * e n) atTop (fun _ ↦ L)) :
    Tendsto (fun n ↦ ∫ ω, (1 - e n) ^ K n ω ∂μ) atTop (𝓝 (Real.exp (-L))) := by
  simpa using marking_limit_in_probability μ e K (fun _ ↦ L) he he0 hK hL

/-- Exact characterization within the deterministic-exposure class, in the given time coordinate. -/
theorem gompertz_iff_exponential_exposure (L c b t : ℝ) :
    Real.exp (-L) = gompertzSurvival c b t ↔ L = c * (Real.exp (b * t) - 1) := by
  unfold gompertzSurvival
  constructor
  · intro h
    have hh := Real.exp_injective h
    linarith
  · intro h
    congr 1
    linarith

/-- A zero derivative on the nonnegative half-line fixes the initial value. -/
theorem eq_initial_of_zero_derivative (F : ℝ → ℝ)
    (hF : ∀ t, 0 ≤ t → HasDerivWithinAt F 0 (Set.Ici 0) t)
    (t : ℝ) (ht : 0 ≤ t) : F t = F 0 := by
  have hbound : ‖F t - F 0‖ ≤ (0 : ℝ) * ‖t - 0‖ :=
    Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
      (fun x hx ↦ hF x hx) (fun _ _ ↦ by simp) (convex_Ici 0) (by simp) ht
  exact sub_eq_zero.mp
    (norm_eq_zero.mp (le_antisymm (by simpa using hbound) (norm_nonneg _)))

/-- Constant per-capita growth of limiting event activity forces an exponential activity profile. -/
theorem activity_from_linear_growth (r : ℝ → ℝ) (A b : ℝ) (h0 : r 0 = A)
    (hr : ∀ t, 0 ≤ t → HasDerivWithinAt r (b * r t) (Set.Ici 0) t)
    (t : ℝ) (ht : 0 ≤ t) : r t = A * Real.exp (b * t) := by
  let F : ℝ → ℝ := fun x ↦ Real.exp (-b * x) * r x
  have hF : ∀ x, 0 ≤ x → HasDerivWithinAt F 0 (Set.Ici 0) x := by
    intro x hx
    have he : HasDerivAt (fun u : ℝ ↦ Real.exp (-b * u))
        (Real.exp (-b * x) * (-b)) x := by
      simpa using ((hasDerivAt_id x).const_mul (-b)).exp
    convert he.hasDerivWithinAt.mul (hr x hx) using 1
    ring
  have hconst : Real.exp (-b * t) * r t = A := by
    simpa [F, h0] using eq_initial_of_zero_derivative F hF t ht
  have hexp : Real.exp (b * t) * Real.exp (-b * t) = 1 := by
    rw [← Real.exp_add, show b * t + -b * t = 0 by ring, Real.exp_zero]
  have hm := congrArg (fun z : ℝ ↦ Real.exp (b * t) * z) hconst
  dsimp only at hm
  rw [← mul_assoc, hexp, one_mul] at hm
  nlinarith

/-- The exposure shape is derived from linear growth of activity, not postulated as a CDF. -/
theorem exposure_from_activity_growth (H r : ℝ → ℝ) (A b : ℝ) (hb : b ≠ 0)
    (hH0 : H 0 = 0) (hr0 : r 0 = A)
    (hH : ∀ t, 0 ≤ t → HasDerivWithinAt H (r t) (Set.Ici 0) t)
    (hr : ∀ t, 0 ≤ t → HasDerivWithinAt r (b * r t) (Set.Ici 0) t)
    (t : ℝ) (ht : 0 ≤ t) : H t = A / b * (Real.exp (b * t) - 1) := by
  let F : ℝ → ℝ := fun x ↦ H x - A / b * (Real.exp (b * x) - 1)
  have hF : ∀ x, 0 ≤ x → HasDerivWithinAt F 0 (Set.Ici 0) x := by
    intro x hx
    have he : HasDerivAt (fun u : ℝ ↦ Real.exp (b * u))
        (Real.exp (b * x) * b) x := by
      simpa using ((hasDerivAt_id x).const_mul b).exp
    convert (hH x hx).sub ((he.hasDerivWithinAt.sub_const 1).const_mul (A / b)) using 1
    rw [activity_from_linear_growth r A b hr0 hr x hx]
    field_simp [hb]
    ring
  have hconst := eq_initial_of_zero_derivative F hF t ht
  dsimp [F] at hconst
  simp only [mul_zero, Real.exp_zero, sub_self, mul_zero, hH0] at hconst
  linarith

/-- Universality from a self-averaging event count and a growing limiting activity. -/
theorem gompertz_from_count_dynamics {Ω : Type*} [MeasurableSpace Ω]
    (μ : Measure Ω) [IsProbabilityMeasure μ]
    (e : ℕ → ℝ) (K : ℕ → ℝ → Ω → ℕ) (H r : ℝ → ℝ)
    (A b : ℝ) (_hA : 0 < A) (hb : 0 < b)
    (he : ∀ n, 0 ≤ e n ∧ e n ≤ 1) (he0 : Tendsto e atTop (𝓝 0))
    (hK : ∀ n t, Measurable (K n t))
    (hcount : ∀ t, 0 ≤ t → TendstoInMeasure μ
      (fun n ω ↦ (K n t ω : ℝ) * e n) atTop (fun _ ↦ H t))
    (hH0 : H 0 = 0) (hr0 : r 0 = A)
    (hH : ∀ t, 0 ≤ t → HasDerivWithinAt H (r t) (Set.Ici 0) t)
    (hr : ∀ t, 0 ≤ t → HasDerivWithinAt r (b * r t) (Set.Ici 0) t)
    (t : ℝ) (ht : 0 ≤ t) :
    Tendsto (fun n ↦ ∫ ω, (1 - e n) ^ K n t ω ∂μ) atTop
      (𝓝 (gompertzSurvival (A / b) b t)) := by
  have h := deterministic_exposure_limit μ e (fun n ↦ K n t) (H t) he he0
    (fun n ↦ hK n t) (hcount t ht)
  rw [exposure_from_activity_growth H r A b hb.ne' hH0 hr0 hH hr t ht] at h
  simpa [gompertzSurvival, neg_mul] using h

/-- A multiplicative bound on deterministic exposure gives an explicit survival bracket. -/
theorem survival_stability_bracket (H G η : ℝ)
    (hlo : (1 - η) * G ≤ H) (hhi : H ≤ (1 + η) * G) :
    Real.exp (-((1 + η) * G)) ≤ Real.exp (-H) ∧
      Real.exp (-H) ≤ Real.exp (-((1 - η) * G)) :=
  ⟨Real.exp_le_exp.mpr (neg_le_neg hhi), Real.exp_le_exp.mpr (neg_le_neg hlo)⟩

/-- A unit-rate exponential common frailty changes exp(-H) into 1/(1+H). The integrand
contains the exponential density, so this is a distribution-level mixture, not an analogy. -/
theorem exponential_frailty_mixture (H : ℝ) (hH : 0 ≤ H) :
    (∫ w : ℝ in Set.Ioi 0, Real.exp (-w * H) * Real.exp (-w)) = 1 / (1 + H) := by
  have hfun : (fun w : ℝ ↦ Real.exp (-w * H) * Real.exp (-w)) =
      (fun w : ℝ ↦ Real.exp (-(1 + H) * w)) := by
    funext w
    rw [← Real.exp_add]
    congr 1
    ring
  rw [hfun, integral_exp_mul_Ioi (by linarith : -(1 + H) < 0) 0]
  simp only [mul_zero, Real.exp_zero, neg_div_neg_eq]

/-- With this exponential frailty, the Gompertz exposure e^(bt)-1 yields constant-hazard
exponential survival. This explicitly leaves the increasing-Gompertz class. -/
theorem mixed_gompertz_exposure_is_exponential (b t : ℝ) :
    1 / (1 + (Real.exp (b * t) - 1)) = Real.exp (-b * t) := by
  rw [show 1 + (Real.exp (b * t) - 1) = Real.exp (b * t) by ring,
    one_div, ← Real.exp_neg]
  congr 1
  ring

/-- No exponential survival function is a positive-slope Gompertz survival on the half-line.
The proof uses only values at times 1 and 2, so no unproved hazard limit is involved. -/
theorem exponential_not_increasing_gompertz (rate c b : ℝ) (hc : 0 < c) (hb : 0 < b) :
    ¬ (∀ t : ℝ, 0 ≤ t → Real.exp (-rate * t) = gompertzSurvival c b t) := by
  intro h
  have h1 : -rate = -c * (Real.exp b - 1) := by
    apply Real.exp_injective
    simpa [gompertzSurvival] using h 1 (by norm_num)
  have h2 : -rate * 2 = -c * (Real.exp (b * 2) - 1) := by
    apply Real.exp_injective
    exact h 2 (by norm_num)
  have he2 : Real.exp (b * 2) = (Real.exp b) ^ 2 := by
    rw [mul_two, Real.exp_add, pow_two]
  rw [he2] at h2
  have hpos : 0 < c * (Real.exp b - 1) ^ 2 :=
    mul_pos hc (sq_pos_of_pos (sub_pos.mpr (Real.one_lt_exp_iff.mpr hb)))
  nlinarith

end RareMarkingUniversality

#print axioms RareMarkingUniversality.marking_limit_in_probability
#print axioms RareMarkingUniversality.gompertz_iff_exponential_exposure
#print axioms RareMarkingUniversality.gompertz_from_count_dynamics
#print axioms RareMarkingUniversality.exponential_frailty_mixture
#print axioms RareMarkingUniversality.exponential_not_increasing_gompertz
