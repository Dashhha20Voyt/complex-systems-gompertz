import Mathlib.GompertzPoisson
import Mathlib.Analysis.Calculus.LHopital

/-!
# The Poisson threshold small-clock expansion is proved

The order `r+1` is obtained from the exact density and l'Hôpital's theorem;
it is not supplied as a rare-event asymptotic assumption.
-/

noncomputable section

open Filter Set
open scoped Topology
open GompertzQuantitative

namespace GompertzPoissonLimit

/-- At zero exposure every positive Poisson threshold survives. -/
theorem thresholdSurvival_zero (r : ℕ) : thresholdSurvival r 0 = 1 := by
  simp only [thresholdSurvival, neg_zero, Real.exp_zero, one_mul, partialExp]
  rw [Finset.sum_eq_single 0]
  · norm_num
  · intro j _ hj
    rw [zero_pow hj]
    simp
  · intro hn
    exact (hn (by simp)).elim

/-- The first nonzero threshold failure term is `u^(r+1)/(r+1)!`. -/
theorem poisson_failure_small_clock (r : ℕ) :
    Tendsto (fun u ↦ (1 - thresholdSurvival r u) / u ^ (r + 1))
      (𝓝[>] (0 : ℝ)) (𝓝 (1 / ((r + 1).factorial : ℝ))) := by
  let f : ℝ → ℝ := fun u ↦ 1 - thresholdSurvival r u
  let df : ℝ → ℝ := fun u ↦ Real.exp (-u) * u ^ r / (r.factorial : ℝ)
  let g : ℝ → ℝ := fun u ↦ u ^ (r + 1)
  let dg : ℝ → ℝ := fun u ↦ (r + 1 : ℝ) * u ^ r
  have hf : ∀ u, HasDerivAt f (df u) u := by
    intro u
    convert (thresholdSurvival_hasDerivAt r u).const_sub 1 using 1 <;> ring
  have hg : ∀ u, HasDerivAt g (dg u) u := by
    intro u
    simpa [g, dg] using (hasDerivAt_id u).pow (r + 1)
  have hdf : Tendsto (fun u ↦ df u / dg u) (𝓝[>] (0 : ℝ))
      (𝓝 (1 / ((r + 1).factorial : ℝ))) := by
    have hh : Tendsto (fun u : ℝ ↦ Real.exp (-u) / ((r + 1).factorial : ℝ))
        (𝓝[>] 0) (𝓝 (1 / ((r + 1).factorial : ℝ))) := by
      have hcont : Continuous (fun u : ℝ ↦ Real.exp (-u) / ((r + 1).factorial : ℝ)) :=
        (Real.continuous_exp.comp continuous_neg).div_const _
      simpa using (hcont.continuousAt (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
    apply hh.congr'
    filter_upwards [self_mem_nhdsWithin] with u hu
    have hu0 : u ≠ 0 := (show 0 < u from hu).ne'
    dsimp [df, dg]
    rw [Nat.factorial_succ, Nat.cast_mul, Nat.cast_add, Nat.cast_one]
    field_simp [hu0]
  have hf0 : Tendsto f (𝓝[>] (0 : ℝ)) (𝓝 0) := by
    have hh := ((hf 0).continuousAt.tendsto).mono_left
      (nhdsWithin_le_nhds (s := Ioi (0 : ℝ)))
    simpa [f, thresholdSurvival_zero] using hh
  have hg0 : Tendsto g (𝓝[>] (0 : ℝ)) (𝓝 0) := by
    have hh := ((hg 0).continuousAt.tendsto).mono_left
      (nhdsWithin_le_nhds (s := Ioi (0 : ℝ)))
    simpa [g] using hh
  exact HasDerivAt.lhopital_zero_nhdsGT
    (Eventually.of_forall hf) (Eventually.of_forall hg)
    (by
      filter_upwards [self_mem_nhdsWithin] with u hu
      dsimp [dg]
      exact mul_ne_zero (by positivity) (pow_ne_zero _ (show u ≠ 0 from ne_of_gt hu)))
    hf0 hg0 hdf

end GompertzPoissonLimit
