import Mathlib.GompertzPoisson
import Mathlib.Topology.Order.Monotone

/-!
# First passage is a pathwise threshold event

The hitting time takes values in `WithTop ℝ`; `⊤` means that the threshold is never
reached. Monotonicity and right local constancy are explicit path assumptions.
They hold for nonexplosive counting paths. No survival law is assumed here.
-/

noncomputable section

open Set Filter MeasureTheory ProbabilityTheory
open scoped Topology

namespace GompertzHittingTime

/-- Right local constancy on the physical time half-line. -/
def RightCountingPath (N : ℝ → ℕ) : Prop :=
  ∀ t, 0 ≤ t → ∃ ε > 0, ∀ u, t ≤ u → u < t + ε → N u = N t

/-- First threshold time, including the possibility of never reaching it. -/
def firstPassage (N : ℝ → ℕ) (m : ℕ) : WithTop ℝ :=
  by
    classical
    exact if ({t | 0 ≤ t ∧ m ≤ N t} : Set ℝ).Nonempty then
      ↑(sInf {t | 0 ≤ t ∧ m ≤ N t}) else ⊤

/-- Monotone, right locally constant paths have closed threshold sets. -/
theorem threshold_set_closed (N : ℝ → ℕ) (m : ℕ)
    (hmono : MonotoneOn N (Ici 0)) (hright : RightCountingPath N) :
    IsClosed {t | 0 ≤ t ∧ m ≤ N t} := by
  rw [← isOpen_compl_iff, isOpen_iff_mem_nhds]
  intro t ht
  by_cases ht0 : 0 ≤ t
  · have hsmall : N t < m := by
      by_contra hn
      exact ht ⟨ht0, le_of_not_gt hn⟩
    obtain ⟨ε, hε, hlocal⟩ := hright t ht0
    apply mem_of_superset (Iio_mem_nhds (show t < t + ε by linarith))
    intro u hu hhit
    have hNu : N u < m := by
      by_cases hut : u < t
      · exact lt_of_le_of_lt (hmono hhit.1 ht0 hut.le) hsmall
      · rw [hlocal u (le_of_not_gt hut) hu]
        exact hsmall
    exact (not_le_of_gt hNu) hhit.2
  · apply mem_of_superset (Iio_mem_nhds (lt_of_not_ge ht0))
    intro u hu hhit
    exact (not_le_of_gt hu) hhit.1

/-- Exact pathwise equivalence between survival past `t` and a subthreshold count. -/
theorem firstPassage_gt_iff (N : ℝ → ℕ) (m : ℕ)
    (hmono : MonotoneOn N (Ici 0)) (hright : RightCountingPath N)
    (t : ℝ) (ht : 0 ≤ t) : (t : WithTop ℝ) < firstPassage N m ↔ N t < m := by
  classical
  let S : Set ℝ := {u | 0 ≤ u ∧ m ≤ N u}
  have hbounded : BddBelow S := ⟨0, fun u hu ↦ hu.1⟩
  by_cases hS : S.Nonempty
  · have hmem : sInf S ∈ S := (threshold_set_closed N m hmono hright).csInf_mem hS hbounded
    change (t : WithTop ℝ) <
      (if S.Nonempty then (↑(sInf S) : WithTop ℝ) else ⊤) ↔ _
    rw [if_pos hS, WithTop.coe_lt_coe]
    constructor
    · intro hlt
      by_contra hn
      have hts : t ∈ S := ⟨ht, le_of_not_gt hn⟩
      exact (not_le_of_gt hlt) (csInf_le hbounded hts)
    · intro hsmall
      by_contra hn
      have hle : sInf S ≤ t := le_of_not_gt hn
      have hN := hmono hmem.1 ht hle
      exact (not_le_of_gt hsmall) (hmem.2.trans hN)
  · change (t : WithTop ℝ) <
      (if S.Nonempty then (↑(sInf S) : WithTop ℝ) else ⊤) ↔ _
    rw [if_neg hS]
    constructor
    · intro _
      by_contra hn
      exact hS ⟨t, ht, le_of_not_gt hn⟩
    · intro _
      exact WithTop.coe_lt_top t

/-- Finite independent Poisson channels give a first-passage survival probability.
The FPT event is derived from paths, and its probability from the Poisson laws. -/
theorem poisson_first_passage_survival {Ω : Type*} [MeasurableSpace Ω]
    (μ : Measure Ω) [IsProbabilityMeasure μ] {n : ℕ} (N : Fin n → Ω → ℝ → ℕ)
    (hmono : ∀ i ω, MonotoneOn (N i ω) (Ici 0))
    (hright : ∀ i ω, RightCountingPath (N i ω))
    (t : ℝ) (ht : 0 ≤ t) (u : NNReal) (r : ℕ)
    (hMeas : ∀ i, Measurable (fun ω ↦ N i ω t))
    (hind : iIndepFun (fun i ω ↦ N i ω t) μ)
    (hlaw : ∀ i, Measure.map (fun ω ↦ N i ω t) μ = poissonMeasure u) :
    μ.real {ω | ∀ i, (t : WithTop ℝ) < firstPassage (N i ω) (r + 1)} =
      GompertzQuantitative.thresholdSurvival r (u : ℝ) ^ n := by
  have hevents : {ω | ∀ i, (t : WithTop ℝ) < firstPassage (N i ω) (r + 1)} =
      {ω | ∀ i, N i ω t < r + 1} := by
    ext ω
    exact forall_congr' (fun i ↦ firstPassage_gt_iff (N i ω) (r + 1)
      (hmono i ω) (hright i ω) t ht)
  rw [hevents]
  exact GompertzPoisson.independent_poisson_threshold_survival μ
    (fun i ω ↦ N i ω t) hMeas hind u hlaw r

end GompertzHittingTime
