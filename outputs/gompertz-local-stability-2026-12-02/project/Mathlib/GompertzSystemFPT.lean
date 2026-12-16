import Mathlib.GompertzHittingTime
import Mathlib.Data.Finset.Lattice.Fold

/-!
# First passage of the maximum channel count
-/

noncomputable section

open Set MeasureTheory ProbabilityTheory

namespace GompertzSystemFPT

/-- Maximum of the finitely many local counts. -/
def systemCount {n : ℕ} (N : Fin n → ℝ → ℕ) (t : ℝ) : ℕ :=
  Finset.univ.sup (fun i ↦ N i t)

/-- Monotonicity passes from channel paths to their maximum. -/
theorem systemCount_monotone {n : ℕ} (N : Fin n → ℝ → ℕ)
    (hN : ∀ i, MonotoneOn (N i) (Ici 0)) : MonotoneOn (systemCount N) (Ici 0) := by
  intro t ht u hu htu
  apply Finset.sup_le_iff.2
  intro i hi
  exact (hN i ht hu htu).trans (Finset.le_sup (f := fun i ↦ N i u) hi)

/-- Finitely many right counting paths have a common right interval of constancy. -/
theorem systemCount_right {n : ℕ} (hn : 0 < n) (N : Fin n → ℝ → ℕ)
    (hN : ∀ i, GompertzHittingTime.RightCountingPath (N i)) :
    GompertzHittingTime.RightCountingPath (systemCount N) := by
  classical
  letI : NeZero n := ⟨by omega⟩
  intro t ht
  choose ε hε hlocal using fun i ↦ hN i t ht
  let δ := Finset.univ.inf' (Finset.univ_nonempty : (Finset.univ : Finset (Fin n)).Nonempty) ε
  have hδ : 0 < δ := (Finset.lt_inf'_iff Finset.univ_nonempty).2 (fun i _ ↦ hε i)
  refine ⟨δ, hδ, ?_⟩
  intro u htu hu
  apply Finset.sup_congr rfl
  intro i hi
  apply hlocal i u htu
  have hh : δ ≤ ε i := Finset.inf'_le ε (Finset.mem_univ i)
  linarith

/-- The system's actual maximum-count first passage has the finite Poisson survival formula. -/
theorem system_first_passage_survival {Ω : Type*} [MeasurableSpace Ω]
    (μ : Measure Ω) [IsProbabilityMeasure μ] {n : ℕ} (hn : 0 < n)
    (N : Fin n → Ω → ℝ → ℕ)
    (hmono : ∀ i ω, MonotoneOn (N i ω) (Ici 0))
    (hright : ∀ i ω, GompertzHittingTime.RightCountingPath (N i ω))
    (t : ℝ) (ht : 0 ≤ t) (u : NNReal) (r : ℕ)
    (hMeas : ∀ i, Measurable (fun ω ↦ N i ω t))
    (hind : iIndepFun (fun i ω ↦ N i ω t) μ)
    (hlaw : ∀ i, Measure.map (fun ω ↦ N i ω t) μ = poissonMeasure u) :
    μ.real {ω | (t : WithTop ℝ) < GompertzHittingTime.firstPassage
      (systemCount (fun i ↦ N i ω)) (r + 1)} =
      GompertzQuantitative.thresholdSurvival r (u : ℝ) ^ n := by
  have hevents : {ω | (t : WithTop ℝ) < GompertzHittingTime.firstPassage
      (systemCount (fun i ↦ N i ω)) (r + 1)} = {ω | ∀ i, N i ω t < r + 1} := by
    ext ω
    simp only [mem_setOf_eq]
    rw [GompertzHittingTime.firstPassage_gt_iff _ _
      (systemCount_monotone _ (fun i ↦ hmono i ω))
      (systemCount_right hn _ (fun i ↦ hright i ω)) t ht]
    simp only [systemCount, Finset.sup_lt_iff (show (0 : ℕ) < r + 1 by omega),
      Finset.mem_univ, forall_const]
  rw [hevents]
  exact GompertzPoisson.independent_poisson_threshold_survival μ
    (fun i ω ↦ N i ω t) hMeas hind u hlaw r

end GompertzSystemFPT
