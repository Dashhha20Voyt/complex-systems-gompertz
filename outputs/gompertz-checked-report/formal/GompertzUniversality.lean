import Mathlib.FirstPassageGompertz

/-!
# Network feedback and the limits of Gompertz universality

This module adds two structural results to the rare-marking theorem.
Linear network feedback produces an exponential weighted activity when the observation
weights form a left eigenvector. Conversely, a finite conditional mixture of bounded
state-specific death rates cannot be an increasing Gompertz hazard for all ages.
The hypotheses are explicit; neither a universal claim about all complex systems nor
a construction of a continuous-time Markov chain is assumed or asserted here.
-/

open Filter
open scoped Topology BigOperators

namespace GompertzUniversality

open MeasureTheory FirstPassageGompertz RareMarkingUniversality

/-- A conditional average of state-specific rates inherits their common upper bound. -/
theorem finite_weighted_rate_le {ι : Type*} [Fintype ι]
    (p rate : ι → ℝ) (R : ℝ)
    (hp : ∀ i, 0 ≤ p i) (hsum : ∑ i, p i = 1) (hrate : ∀ i, rate i ≤ R) :
    ∑ i, p i * rate i ≤ R := by
  calc
    ∑ i, p i * rate i ≤ ∑ i, p i * R :=
      Finset.sum_le_sum fun i _ ↦ mul_le_mul_of_nonneg_left (hrate i) (hp i)
    _ = R := by rw [← Finset.sum_mul, hsum, one_mul]

/-- An increasing exponential exceeds every finite bound at a nonnegative age. -/
theorem exponential_rate_exceeds_bound (A b R : ℝ) (hA : 0 < A) (hb : 0 < b) :
    ∃ t : ℝ, 0 ≤ t ∧ R < A * Real.exp (b * t) := by
  let u : ℝ := max R 0 / A
  have hu : 0 ≤ u := div_nonneg (le_max_right R 0) hA.le
  refine ⟨u / b, div_nonneg hu hb.le, ?_⟩
  have hbt : b * (u / b) = u := by field_simp
  rw [hbt]
  have he := mul_le_mul_of_nonneg_left (Real.add_one_le_exp u) hA.le
  have hAu : A * u = max R 0 := by dsimp [u]; field_simp
  have hR : R ≤ max R 0 := le_max_left R 0
  nlinarith

/-- A globally bounded hazard cannot equal an increasing Gompertz hazard at every age. -/
theorem bounded_rate_not_gompertz (h : ℝ → ℝ) (R : ℝ)
    (hbound : ∀ t, 0 ≤ t → h t ≤ R) (A b : ℝ) (hA : 0 < A) (hb : 0 < b) :
    ¬ (∀ t, 0 ≤ t → h t = A * Real.exp (b * t)) := by
  intro hgompertz
  obtain ⟨t, ht, hlarge⟩ := exponential_rate_exceeds_bound A b R hA hb
  have hsmall := hbound t ht
  rw [hgompertz t ht] at hsmall
  exact (not_lt_of_ge hsmall) hlarge

/-- This is the analytic finite-state obstruction for any number of interacting states.
The weights are the distribution conditional on survival, not the unconditional law. -/
theorem finite_state_rate_not_gompertz {ι : Type*} [Fintype ι]
    (p : ℝ → ι → ℝ) (rate : ι → ℝ) (R : ℝ)
    (hp : ∀ t, 0 ≤ t → ∀ i, 0 ≤ p t i)
    (hsum : ∀ t, 0 ≤ t → ∑ i, p t i = 1)
    (hrate : ∀ i, rate i ≤ R) (A b : ℝ) (hA : 0 < A) (hb : 0 < b) :
    ¬ (∀ t, 0 ≤ t → ∑ i, p t i * rate i = A * Real.exp (b * t)) := by
  apply bounded_rate_not_gompertz (fun t ↦ ∑ i, p t i * rate i) R
      (fun t ht ↦ finite_weighted_rate_le (p t) rate R (hp t ht) (hsum t ht) hrate)
      A b hA hb

/-- A finite collection of finite real rates always has a common finite upper bound. -/
theorem finite_rates_have_bound {ι : Type*} [Fintype ι] (rate : ι → ℝ) :
    ∃ R : ℝ, ∀ i, rate i ≤ R := by
  refine ⟨∑ j, |rate j|, fun i ↦ ?_⟩
  exact (le_abs_self (rate i)).trans
    (Finset.single_le_sum (fun j _ ↦ abs_nonneg (rate j)) (Finset.mem_univ i))

/-- The finite-state obstruction needs no separately postulated bound on the rates. -/
theorem finite_state_no_global_gompertz {ι : Type*} [Fintype ι]
    (p : ℝ → ι → ℝ) (rate : ι → ℝ)
    (hp : ∀ t, 0 ≤ t → ∀ i, 0 ≤ p t i)
    (hsum : ∀ t, 0 ≤ t → ∑ i, p t i = 1)
    (A b : ℝ) (hA : 0 < A) (hb : 0 < b) :
    ¬ (∀ t, 0 ≤ t → ∑ i, p t i * rate i = A * Real.exp (b * t)) := by
  obtain ⟨R, hR⟩ := finite_rates_have_bound rate
  exact finite_state_rate_not_gompertz p rate R hp hsum hR A b hA hb

/-- A common state-specific death rate remains constant under arbitrary changes of weights. -/
theorem common_rate_is_constant {ι : Type*} [Fintype ι]
    (p : ι → ℝ) (rate : ℝ) (hsum : ∑ i, p i = 1) :
    ∑ i, p i * rate = rate := by
  rw [← Finset.sum_mul, hsum, one_mul]

/-- Left eigenvector weights turn an arbitrary finite linear feedback network into a
closed scalar activity. No network dimension or particular matrix entries are fixed. -/
theorem weighted_generator_identity {ι : Type*} [Fintype ι]
    (B : ι → ι → ℝ) (w z : ι → ℝ) (b : ℝ)
    (hleft : ∀ j, ∑ i, w i * B i j = b * w j) :
    ∑ i, w i * (∑ j, B i j * z j) = b * ∑ j, w j * z j := by
  calc
    ∑ i, w i * (∑ j, B i j * z j) = ∑ j, (∑ i, w i * B i j) * z j := by
      simp_rw [Finset.mul_sum, Finset.sum_mul]
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro j _
      apply Finset.sum_congr rfl
      intro i _
      ring
    _ = ∑ j, (b * w j) * z j := by simp_rw [hleft]
    _ = b * ∑ j, w j * z j := by
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro j _
      ring

/-- Differentiating weighted network activity gives scalar exponential-growth dynamics. -/
theorem weighted_activity_hasDerivWithinAt {ι : Type*} [Fintype ι]
    (B : ι → ι → ℝ) (w : ι → ℝ) (x : ι → ℝ → ℝ) (b : ℝ)
    (hleft : ∀ j, ∑ i, w i * B i j = b * w j)
    (hx : ∀ i t, 0 ≤ t → HasDerivWithinAt (x i)
      (∑ j, B i j * x j t) (Set.Ici 0) t)
    (t : ℝ) (ht : 0 ≤ t) :
    HasDerivWithinAt (fun u ↦ ∑ i, w i * x i u)
      (b * ∑ i, w i * x i t) (Set.Ici 0) t := by
  have h := HasDerivWithinAt.fun_sum (u := Finset.univ)
    (fun i _ ↦ (hx i t ht).const_mul (w i))
  rw [weighted_generator_identity B w (fun i ↦ x i t) b hleft] at h
  exact h

/-- Exponential activity is a consequence of the linear network and its observation weights. -/
theorem linear_network_activity {ι : Type*} [Fintype ι]
    (B : ι → ι → ℝ) (w : ι → ℝ) (x : ι → ℝ → ℝ) (b : ℝ)
    (hleft : ∀ j, ∑ i, w i * B i j = b * w j)
    (hx : ∀ i t, 0 ≤ t → HasDerivWithinAt (x i)
      (∑ j, B i j * x j t) (Set.Ici 0) t)
    (t : ℝ) (ht : 0 ≤ t) :
    ∑ i, w i * x i t = (∑ i, w i * x i 0) * Real.exp (b * t) := by
  exact activity_from_linear_growth (fun t ↦ ∑ i, w i * x i t)
    (∑ i, w i * x i 0) b rfl
    (fun t ht ↦ weighted_activity_hasDerivWithinAt B w x b hleft hx t ht) t ht

/-- Any network with a common column sum has an exponentially growing total activity.
Internal mixing is arbitrary; the common column sum is the net growth rate. -/
theorem constant_column_sum_activity {ι : Type*} [Fintype ι]
    (B : ι → ι → ℝ) (x : ι → ℝ → ℝ) (b : ℝ)
    (hcolumn : ∀ j, ∑ i, B i j = b)
    (hx : ∀ i t, 0 ≤ t → HasDerivWithinAt (x i)
      (∑ j, B i j * x j t) (Set.Ici 0) t)
    (t : ℝ) (ht : 0 ≤ t) :
    ∑ i, x i t = (∑ i, x i 0) * Real.exp (b * t) := by
  simpa using linear_network_activity B (fun _ ↦ 1) x b
    (by intro j; simpa using hcolumn j) hx t ht

/-- A nonnegative derivative on the half-line yields monotonicity there. -/
theorem monotoneOn_of_nonnegative_derivative (f d : ℝ → ℝ)
    (hf : ∀ t, 0 ≤ t → HasDerivWithinAt f (d t) (Set.Ici 0) t)
    (hd : ∀ t, 0 ≤ t → 0 ≤ d t) : MonotoneOn f (Set.Ici 0) := by
  apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
  · exact fun t ht ↦ (hf t ht).continuousWithinAt
  · exact fun t ht ↦ (hf t (interior_subset ht)).mono interior_subset
  · exact fun t ht ↦ hd t (interior_subset ht)

/-- An integrating-factor proof of a lower exponential envelope for perturbed growth. -/
theorem lower_exponential_envelope (r d : ℝ → ℝ) (a : ℝ)
    (hr : ∀ t, 0 ≤ t → HasDerivWithinAt r (d t) (Set.Ici 0) t)
    (hlo : ∀ t, 0 ≤ t → a * r t ≤ d t)
    (t : ℝ) (ht : 0 ≤ t) : r 0 * Real.exp (a * t) ≤ r t := by
  let F : ℝ → ℝ := fun u ↦ Real.exp (-a * u) * r u
  have hF : ∀ u, 0 ≤ u → HasDerivWithinAt F
      (Real.exp (-a * u) * (d u - a * r u)) (Set.Ici 0) u := by
    intro u hu
    have he : HasDerivAt (fun s : ℝ ↦ Real.exp (-a * s))
        (Real.exp (-a * u) * (-a)) u := by
      simpa using ((hasDerivAt_id u).const_mul (-a)).exp
    convert he.hasDerivWithinAt.mul (hr u hu) using 1
    ring
  have hm := monotoneOn_of_nonnegative_derivative F
    (fun u ↦ Real.exp (-a * u) * (d u - a * r u)) hF
    (fun u hu ↦ mul_nonneg (Real.exp_pos _).le (sub_nonneg.mpr (hlo u hu)))
  have h := mul_le_mul_of_nonneg_left (hm (by simp) ht ht) (Real.exp_pos (a * t)).le
  have hexp : Real.exp (a * t) * Real.exp (-a * t) = 1 := by
    rw [← Real.exp_add, show a * t + -a * t = 0 by ring, Real.exp_zero]
  dsimp [F] at h
  simp only [mul_zero, Real.exp_zero, one_mul] at h
  rw [← mul_assoc, hexp, one_mul] at h
  nlinarith

/-- Two-sided relative derivative bounds yield explicit exponential envelopes. -/
theorem perturbed_growth_envelopes (r d : ℝ → ℝ) (b δ : ℝ)
    (hr : ∀ t, 0 ≤ t → HasDerivWithinAt r (d t) (Set.Ici 0) t)
    (hlo : ∀ t, 0 ≤ t → (b - δ) * r t ≤ d t)
    (hhi : ∀ t, 0 ≤ t → d t ≤ (b + δ) * r t)
    (t : ℝ) (ht : 0 ≤ t) :
    r 0 * Real.exp ((b - δ) * t) ≤ r t ∧
      r t ≤ r 0 * Real.exp ((b + δ) * t) := by
  constructor
  · exact lower_exponential_envelope r d (b - δ) hr hlo t ht
  · have h := lower_exponential_envelope (fun t ↦ -r t) (fun t ↦ -d t)
      (b + δ) (fun t ht ↦ (hr t ht).neg)
      (fun t ht ↦ by linarith [hhi t ht]) t ht
    dsimp only at h
    nlinarith

/-- Network dynamics determines the cumulative exposure without assuming its Gompertz form. -/
theorem linear_network_exposure {ι : Type*} [Fintype ι]
    (B : ι → ι → ℝ) (w : ι → ℝ) (x : ι → ℝ → ℝ) (H : ℝ → ℝ) (b : ℝ)
    (hb : b ≠ 0) (hleft : ∀ j, ∑ i, w i * B i j = b * w j)
    (hx : ∀ i t, 0 ≤ t → HasDerivWithinAt (x i)
      (∑ j, B i j * x j t) (Set.Ici 0) t)
    (hH0 : H 0 = 0)
    (hH : ∀ t, 0 ≤ t → HasDerivWithinAt H (∑ i, w i * x i t) (Set.Ici 0) t)
    (t : ℝ) (ht : 0 ≤ t) :
    H t = (∑ i, w i * x i 0) / b * (Real.exp (b * t) - 1) := by
  exact exposure_from_activity_growth H (fun t ↦ ∑ i, w i * x i t)
    (∑ i, w i * x i 0) b hb hH0 rfl hH
    (fun t ht ↦ weighted_activity_hasDerivWithinAt B w x b hleft hx t ht) t ht

/-- A class of arbitrary finite linear feedback networks yields Gompertz under rare marking
and self-averaging. Existence of eigenvector weights and the count limit remain explicit. -/
theorem gompertz_from_linear_network {ι Ω : Type*} [Fintype ι] [MeasurableSpace Ω]
    (μ : Measure Ω) [IsProbabilityMeasure μ]
    (e : ℕ → ℝ) (K : ℕ → ℝ → Ω → ℕ)
    (B : ι → ι → ℝ) (w : ι → ℝ) (x : ι → ℝ → ℝ) (H : ℝ → ℝ) (b : ℝ)
    (hA : 0 < ∑ i, w i * x i 0) (hb : 0 < b)
    (hleft : ∀ j, ∑ i, w i * B i j = b * w j)
    (hx : ∀ i t, 0 ≤ t → HasDerivWithinAt (x i)
      (∑ j, B i j * x j t) (Set.Ici 0) t)
    (he : ∀ n, 0 ≤ e n ∧ e n ≤ 1) (he0 : Tendsto e atTop (𝓝 0))
    (hK : ∀ n t, Measurable (K n t))
    (hcount : ∀ t, 0 ≤ t → TendstoInMeasure μ
      (fun n ω ↦ (K n t ω : ℝ) * e n) atTop (fun _ ↦ H t))
    (hH0 : H 0 = 0)
    (hH : ∀ t, 0 ≤ t → HasDerivWithinAt H (∑ i, w i * x i t) (Set.Ici 0) t)
    (t : ℝ) (ht : 0 ≤ t) :
    Tendsto (fun n ↦ ∫ ω, (1 - e n) ^ K n t ω ∂μ) atTop
      (𝓝 (gompertzSurvival ((∑ i, w i * x i 0) / b) b t)) := by
  exact gompertz_from_count_dynamics μ e K H (fun t ↦ ∑ i, w i * x i t)
    (∑ i, w i * x i 0) b hA hb he he0 hK hcount hH0 rfl hH
    (fun t ht ↦ weighted_activity_hasDerivWithinAt B w x b hleft hx t ht) t ht

end GompertzUniversality

#print axioms GompertzUniversality.finite_state_rate_not_gompertz
#print axioms GompertzUniversality.finite_state_no_global_gompertz
#print axioms GompertzUniversality.linear_network_activity
#print axioms GompertzUniversality.gompertz_from_linear_network
#print axioms GompertzUniversality.constant_column_sum_activity
#print axioms GompertzUniversality.perturbed_growth_envelopes
