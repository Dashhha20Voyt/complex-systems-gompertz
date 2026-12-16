import Mathlib.GompertzODE
import Mathlib.Analysis.Calculus.Deriv.Prod

/-!
# Explicit planar Lyapunov form for every Hurwitz matrix

The form is the squared norm of the adjugate applied to the displacement, plus
the determinant times the squared Euclidean norm. Its linear derivative is
twice trace times determinant times the squared Euclidean norm.
-/

noncomputable section

namespace GompertzLocalQuadratic

def det (a b c d : ℝ) : ℝ := a * d - b * c

def energy (a b c d : ℝ) (z : ℝ × ℝ) : ℝ :=
  (d * z.1 - b * z.2) ^ 2 + (a * z.2 - c * z.1) ^ 2 +
    det a b c d * (z.1 ^ 2 + z.2 ^ 2)

def energyDeriv (a b c d : ℝ) (z v : ℝ × ℝ) : ℝ :=
  2 * (d * z.1 - b * z.2) * (d * v.1 - b * v.2) +
    2 * (a * z.2 - c * z.1) * (a * v.2 - c * v.1) +
    2 * det a b c d * (z.1 * v.1 + z.2 * v.2)

def upper (a b c d : ℝ) : ℝ := 2 * (a ^ 2 + b ^ 2 + c ^ 2 + d ^ 2) + det a b c d

/-- Sup-norm squared is at most the sum of coordinate squares. -/
theorem norm_sq_le_sum (z : ℝ × ℝ) : ‖z‖ ^ 2 ≤ z.1 ^ 2 + z.2 ^ 2 := by
  rw [Prod.norm_def, Real.norm_eq_abs, Real.norm_eq_abs]
  rcases le_total |z.1| |z.2| with h | h
  · rw [max_eq_right h, sq_abs]
    nlinarith [sq_nonneg z.1]
  · rw [max_eq_left h, sq_abs]
    nlinarith [sq_nonneg z.2]

/-- The sum of coordinate squares is at most twice sup-norm squared. -/
theorem sum_sq_le_norm (z : ℝ × ℝ) : z.1 ^ 2 + z.2 ^ 2 ≤ 2 * ‖z‖ ^ 2 := by
  have hx : |z.1| ≤ ‖z‖ := norm_fst_le z
  have hy : |z.2| ≤ ‖z‖ := norm_snd_le z
  have hhx := sq_le_sq₀ (abs_nonneg z.1) (norm_nonneg z) |>.2 hx
  have hhy := sq_le_sq₀ (abs_nonneg z.2) (norm_nonneg z) |>.2 hy
  simp only [sq_abs] at hhx hhy
  linarith

/-- Coercivity follows solely from a positive determinant. -/
theorem energy_lower (a b c d : ℝ) (hD : 0 < det a b c d) (z : ℝ × ℝ) :
    det a b c d * ‖z‖ ^ 2 ≤ energy a b c d z := by
  have hh := mul_le_mul_of_nonneg_left (norm_sq_le_sum z) hD.le
  dsimp [energy]
  nlinarith [sq_nonneg (d * z.1 - b * z.2), sq_nonneg (a * z.2 - c * z.1)]

/-- An explicit finite upper bound on the quadratic form. -/
theorem energy_upper_sum (a b c d : ℝ) (z : ℝ × ℝ) :
    energy a b c d z ≤ upper a b c d * (z.1 ^ 2 + z.2 ^ 2) := by
  have h₁ := sq_nonneg (d * z.1 + b * z.2)
  have h₂ := sq_nonneg (a * z.2 + c * z.1)
  have h₃ : 0 ≤ (a ^ 2 + b ^ 2) * z.1 ^ 2 := mul_nonneg (by positivity) (sq_nonneg _)
  have h₄ : 0 ≤ (c ^ 2 + d ^ 2) * z.2 ^ 2 := mul_nonneg (by positivity) (sq_nonneg _)
  dsimp [energy, upper]
  nlinarith

/-- The upper coefficient is strictly positive for positive determinant. -/
theorem upper_pos (a b c d : ℝ) (hD : 0 < det a b c d) : 0 < upper a b c d := by
  dsimp [upper]
  positivity

/-- Quadratic energy is bounded by an explicit multiple of squared sup-norm. -/
theorem energy_upper_norm (a b c d : ℝ) (hD : 0 < det a b c d) (z : ℝ × ℝ) :
    energy a b c d z ≤ 2 * upper a b c d * ‖z‖ ^ 2 := by
  exact (energy_upper_sum a b c d z).trans (by
    have hh := mul_le_mul_of_nonneg_left (sum_sq_le_norm z) (upper_pos a b c d hD).le
    nlinarith)

/-- Exact Lyapunov identity for the linear planar system. -/
theorem linear_identity (a b c d : ℝ) (z : ℝ × ℝ) :
    energyDeriv a b c d z (a * z.1 + b * z.2, c * z.1 + d * z.2) =
      2 * (a + d) * det a b c d * (z.1 ^ 2 + z.2 ^ 2) := by
  dsimp [energyDeriv, det]
  ring

/-- The derivative along an arbitrary differentiable curve is computed exactly. -/
theorem energy_hasDerivAt (a b c d t : ℝ) (z : ℝ → ℝ × ℝ) (v : ℝ × ℝ)
    (hz : HasDerivAt z v t) :
    HasDerivAt (fun u ↦ energy a b c d (z u)) (energyDeriv a b c d (z t) v) t := by
  have hx : HasDerivAt (fun u ↦ (z u).1) v.1 t := by
    simpa using HasFDerivAt.hasDerivAt hz.fst
  have hy : HasDerivAt (fun u ↦ (z u).2) v.2 t := by
    simpa using HasFDerivAt.hasDerivAt hz.snd
  convert (((hx.const_mul d).sub (hy.const_mul b)).pow 2).add
    ((((hy.const_mul a).sub (hx.const_mul c)).pow 2).add
      (((hx.pow 2).add (hy.pow 2)).const_mul (det a b c d))) using 1
  · ext u
    dsimp [energy]
    ring
  · dsimp [energyDeriv]
    ring

end GompertzLocalQuadratic
