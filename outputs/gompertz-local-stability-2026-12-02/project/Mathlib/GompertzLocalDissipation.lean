import Mathlib.GompertzLocalQuadratic

noncomputable section

open GompertzLocalQuadratic

namespace GompertzLocalDissipation

def p (a b c d : ℝ) : ℝ := d ^ 2 + c ^ 2 + det a b c d
def q (a b c d : ℝ) : ℝ := -(b * d + a * c)
def r (a b c d : ℝ) : ℝ := b ^ 2 + a ^ 2 + det a b c d
def H (a b c d : ℝ) : ℝ := |p a b c d| + 2 * |q a b c d| + |r a b c d|

/-- Positive determinant gives a strictly positive perturbation bound coefficient. -/
theorem H_pos (a b c d : ℝ) (hD : 0 < det a b c d) : 0 < H a b c d := by
  have hp : 0 < p a b c d := by dsimp [p]; positivity
  dsimp [H]
  have hh := abs_nonneg (q a b c d)
  have hr := abs_nonneg (r a b c d)
  rw [abs_of_pos hp]
  linarith

/-- Linear forms are bounded by the sup-norm with an explicit coefficient. -/
theorem linear_form_bound (P Q : ℝ) (z : ℝ × ℝ) :
    |P * z.1 + Q * z.2| ≤ (|P| + |Q|) * ‖z‖ := by
  calc
    _ ≤ |P * z.1| + |Q * z.2| := abs_add_le _ _
    _ = |P| * |z.1| + |Q| * |z.2| := by rw [abs_mul, abs_mul]
    _ ≤ |P| * ‖z‖ + |Q| * ‖z‖ := add_le_add
      (mul_le_mul_of_nonneg_left (norm_fst_le z) (abs_nonneg P))
      (mul_le_mul_of_nonneg_left (norm_snd_le z) (abs_nonneg Q))
    _ = _ := by ring

/-- Exact separation of linear dissipation and nonlinear remainders. -/
theorem derivative_split (a b c d : ℝ) (z e : ℝ × ℝ) :
    energyDeriv a b c d z (a * z.1 + b * z.2 + e.1, c * z.1 + d * z.2 + e.2) =
      2 * (a + d) * det a b c d * (z.1 ^ 2 + z.2 ^ 2) +
      2 * (p a b c d * z.1 + q a b c d * z.2) * e.1 +
      2 * (q a b c d * z.1 + r a b c d * z.2) * e.2 := by
  dsimp [energyDeriv, p, q, r, det]
  ring

/-- Remainders small relative to displacement give a quadratic perturbation bound. -/
theorem remainder_bound (a b c d ε : ℝ) (z e : ℝ × ℝ) (hε : 0 ≤ ε)
    (he : ‖e‖ ≤ ε * ‖z‖) :
    2 * (p a b c d * z.1 + q a b c d * z.2) * e.1 +
      2 * (q a b c d * z.1 + r a b c d * z.2) * e.2 ≤
      2 * H a b c d * ε * ‖z‖ ^ 2 := by
  have h₁ := linear_form_bound (p a b c d) (q a b c d) z
  have h₂ := linear_form_bound (q a b c d) (r a b c d) z
  have he₁ : |e.1| ≤ ε * ‖z‖ := (norm_fst_le e).trans he
  have he₂ : |e.2| ≤ ε * ‖z‖ := (norm_snd_le e).trans he
  have hm₁ := mul_le_mul h₁ he₁ (abs_nonneg e.1) (by positivity)
  have hm₂ := mul_le_mul h₂ he₂ (abs_nonneg e.2) (by positivity)
  have ha₁ := le_abs_self ((p a b c d * z.1 + q a b c d * z.2) * e.1)
  have ha₂ := le_abs_self ((q a b c d * z.1 + r a b c d * z.2) * e.2)
  rw [abs_mul] at ha₁ ha₂
  dsimp [H]
  nlinarith

/-- The nonlinear Lyapunov inequality follows from explicit remainder bounds. -/
theorem nonlinear_dissipation (a b c d ε α : ℝ) (z e : ℝ × ℝ)
    (hD : 0 < det a b c d) (htr : a + d < 0) (hε : 0 ≤ ε) (hα : 0 ≤ α)
    (hsmall : 2 * H a b c d * ε ≤ -(a + d) * det a b c d)
    (hrate : α * upper a b c d ≤ -(a + d) * det a b c d)
    (he : ‖e‖ ≤ ε * ‖z‖) :
    energyDeriv a b c d z (a * z.1 + b * z.2 + e.1, c * z.1 + d * z.2 + e.2) ≤
      -α * energy a b c d z := by
  have hrem := remainder_bound a b c d ε z e hε he
  have hN := norm_sq_le_sum z
  have hT : 0 ≤ -(a + d) * det a b c d := mul_nonneg (neg_nonneg.mpr htr.le) hD.le
  have hm := mul_le_mul_of_nonneg_right hsmall (sq_nonneg ‖z‖)
  have hn := mul_le_mul_of_nonneg_left hN hT
  have hv := mul_le_mul_of_nonneg_left (energy_upper_sum a b c d z) hα
  have hr := mul_le_mul_of_nonneg_right hrate (add_nonneg (sq_nonneg z.1) (sq_nonneg z.2))
  rw [derivative_split]
  nlinarith

end GompertzLocalDissipation
