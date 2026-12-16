import Mathlib.GompertzCompact
import Mathlib.GompertzExistence
import Mathlib.Analysis.Normed.Group.Uniform

/-!
# Bounded Lipschitz truncations of locally Lipschitz repair fields
-/

noncomputable section

open Set Metric
open scoped NNReal

namespace GompertzTruncation

variable {X : Type*} [PseudoMetricSpace X]

/-- Multiplication of bounded real Lipschitz functions is Lipschitz. -/
theorem bounded_product_lipschitz (f g : X → ℝ) (Kf Kg A B : ℝ≥0)
    (hf : LipschitzWith Kf f) (hg : LipschitzWith Kg g)
    (hfb : ∀ x, |f x| ≤ A) (hgb : ∀ x, |g x| ≤ B) :
    LipschitzWith (A * Kg + B * Kf) (fun x ↦ f x * g x) := by
  apply LipschitzWith.of_dist_le_mul
  intro x y
  have hfd := hf.dist_le_mul x y
  have hgd := hg.dist_le_mul x y
  simp only [Real.dist_eq] at *
  calc
    _ = |f x * (g x - g y) + g y * (f x - f y)| := by congr 1; ring
    _ ≤ |f x * (g x - g y)| + |g y * (f x - f y)| := abs_add_le _ _
    _ = |f x| * |g x - g y| + |g y| * |f x - f y| := by rw [abs_mul, abs_mul]
    _ ≤ A * (Kg * dist x y) + B * (Kf * dist x y) :=
      add_le_add (mul_le_mul (hfb x) hgd (abs_nonneg _) A.coe_nonneg)
        (mul_le_mul (hgb y) hfd (abs_nonneg _) B.coe_nonneg)
    _ = _ := by push_cast; ring

/-- Coordinate clipping onto a nonnegative rectangle. -/
def clip (A B : ℝ) (z : ℝ × ℝ) : ℝ × ℝ :=
  (max 0 (min z.1 A), max 0 (min z.2 B))

/-- Clipping is globally 1-Lipschitz. -/
theorem clip_lipschitz (A B : ℝ) : LipschitzWith 1 (clip A B) := by
  have hx : LipschitzWith 1 (fun z : ℝ × ℝ ↦ max 0 (min z.1 A)) :=
    (LipschitzWith.prod_fst.min_const A).const_max 0
  have hy : LipschitzWith 1 (fun z : ℝ × ℝ ↦ max 0 (min z.2 B)) :=
    (LipschitzWith.prod_snd.min_const B).const_max 0
  simpa only [max_self] using hx.prodMk hy

/-- The clipped point belongs to the rectangle. -/
theorem clip_mem (A B : ℝ) (hA : 0 ≤ A) (hB : 0 ≤ B) (z : ℝ × ℝ) :
    clip A B z ∈ Icc (0, 0) (A, B) := by
  constructor
  · exact ⟨le_max_left _ _, le_max_left _ _⟩
  · exact ⟨max_le hA (min_le_right _ _), max_le hB (min_le_right _ _)⟩

/-- Clipping is the identity on the rectangle. -/
theorem clip_eq_self (A B : ℝ) (z : ℝ × ℝ) (hz : z ∈ Icc (0, 0) (A, B)) :
    clip A B z = z := by
  ext <;> simp only [clip, min_eq_left hz.2.1, min_eq_left hz.2.2,
    max_eq_right hz.1.1, max_eq_right hz.1.2]

/-- A locally Lipschitz source becomes globally Lipschitz after clipping. -/
theorem clipped_source (J : (ℝ × ℝ) → ℝ) (A B H : ℝ)
    (hA : 0 ≤ A) (hB : 0 ≤ B) (hH : 0 ≤ H) (hJ : LocallyLipschitz J)
    (hbound : ∀ z ∈ Icc (0, 0) (A, B), |J z| ≤ H) :
    ∃ K : ℝ≥0, LipschitzWith K (fun z ↦ J (clip A B z)) ∧
      ∀ z, |J (clip A B z)| ≤ H := by
  obtain ⟨K, hK⟩ := GompertzCompact.lipschitz_on_compact J (Icc (0, 0) (A, B))
    isCompact_Icc H hH hJ.locallyLipschitzOn (by
      intro z hz
      simpa only [Real.norm_eq_abs] using hbound z hz)
  refine ⟨K, ?_, fun z ↦ hbound _ (clip_mem A B hA hB z)⟩
  apply LipschitzWith.of_dist_le_mul
  intro z w
  have hh := hK.dist_le_mul _ (clip_mem A B hA hB z) _ (clip_mem A B hA hB w)
  exact hh.trans (by
    simpa only [NNReal.coe_one, one_mul] using mul_le_mul_of_nonneg_left
      ((clip_lipschitz A B).dist_le_mul z w) K.coe_nonneg)

end GompertzTruncation
