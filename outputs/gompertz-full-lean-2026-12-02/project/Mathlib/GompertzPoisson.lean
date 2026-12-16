import Mathlib.GompertzQuantitative
import Mathlib.Probability.Distributions.Poisson

/-!
# Poisson law and the finite first-failure survival formula

The exponential polynomial is derived from the actual Poisson probability measure.
Independent channel counts then give the finite-system survival probability.
-/

noncomputable section

open Set MeasureTheory ProbabilityTheory
open scoped BigOperators ENNReal NNReal

namespace GompertzPoisson

/-- A singleton Poisson probability has its usual real-valued pmf. -/
theorem poisson_singleton_real (u : ℝ≥0) (j : ℕ) :
    (poissonMeasure u).real {j} = poissonPMFReal u j := by
  rw [measureReal_def, poissonMeasure, PMF.toMeasure_apply_singleton _ _ (measurableSet_singleton j)]
  change (ENNReal.ofReal (poissonPMFReal u j)).toReal = poissonPMFReal u j
  exact ENNReal.toReal_ofReal poissonPMFReal_nonneg

/-- A threshold survival probability follows from the Poisson measure, not an assumed hazard. -/
theorem poisson_below_threshold (u : ℝ≥0) (r : ℕ) :
    (poissonMeasure u).real (Iio (r + 1)) =
      GompertzQuantitative.thresholdSurvival r (u : ℝ) := by
  have hset : Iio (r + 1) = ((Finset.range (r + 1) : Finset ℕ) : Set ℕ) := by
    ext j
    simp
  rw [hset, ← sum_measureReal_singleton]
  simp_rw [poisson_singleton_real, poissonPMFReal]
  dsimp [GompertzQuantitative.thresholdSurvival, GompertzQuantitative.partialExp]
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j hj
  ring

/-- The Poisson distribution of each independent channel gives the exact finite survival. -/
theorem independent_poisson_threshold_survival {Ω : Type*} [MeasurableSpace Ω]
    (μ : Measure Ω) [IsProbabilityMeasure μ] {n : ℕ} (Z : Fin n → Ω → ℕ)
    (hZ : ∀ i, Measurable (Z i)) (hi : iIndepFun Z μ) (u : ℝ≥0)
    (hlaw : ∀ i, Measure.map (Z i) μ = poissonMeasure u) (r : ℕ) :
    μ.real {ω | ∀ i, Z i ω < r + 1} =
      GompertzQuantitative.thresholdSurvival r (u : ℝ) ^ n := by
  have hevents : {ω | ∀ i, Z i ω < r + 1} = ⋂ i, (Z i) ⁻¹' Iio (r + 1) := by
    ext ω
    simp
  have hprod := hi.meas_iInter (fun i ↦ ⟨Iio (r + 1), measurableSet_Iio, rfl⟩)
  rw [hevents, measureReal_def, hprod, ENNReal.toReal_prod]
  have hsingle : ∀ i, μ.real ((Z i) ⁻¹' Iio (r + 1)) =
      GompertzQuantitative.thresholdSurvival r (u : ℝ) := by
    intro i
    have hm := Measure.map_apply (μ := μ) (s := Iio (r + 1)) (hZ i) measurableSet_Iio
    rw [hlaw i] at hm
    rw [measureReal_def, ← hm]
    exact poisson_below_threshold u r
  have heq : ∏ i : Fin n, (μ ((Z i) ⁻¹' Iio (r + 1))).toReal =
      ∏ _i : Fin n, GompertzQuantitative.thresholdSurvival r (u : ℝ) := by
    apply Finset.prod_congr rfl
    intro i hi'
    exact hsingle i
  rw [heq]
  simp

end GompertzPoisson
