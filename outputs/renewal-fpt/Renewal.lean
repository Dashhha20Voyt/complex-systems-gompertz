import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Local differential identities. No stochastic process or spectral limit is assumed proved. -/
namespace Renewal
noncomputable section

theorem fraction {C K : ℝ → ℝ} {t b d g p : ℝ} (hk : 0 < K t)
    (hc : HasDerivAt C ((K t - C t)*b - d*C t + p*g*K t) t)
    (hg : HasDerivAt K (g*K t) t) :
    HasDerivAt (fun s ↦ C s / K s)
      ((1-C t/K t)*b - (d+g)*(C t/K t) + p*g) t := by
  convert hc.div hg hk.ne' using 1
  field_simp
  ring

theorem reserve {A D : ℝ → ℝ} {t a d : ℝ}
    (ha : HasDerivAt A a t) (hd : HasDerivAt D d t)
    (hA : 0 < A t) (hD : 0 < D t) :
    HasDerivAt (fun s ↦ Real.log (A s / D s)) (a / A t - d / D t) t := by
  convert (ha.div hd hD.ne').log (div_pos hA hD).ne' using 1
  simp only [Pi.div_apply]
  field_simp

theorem slope {R F N : ℝ → ℝ} {t r f n : ℝ}
    (hr : HasDerivAt R r t) (hf : HasDerivAt F f (R t)) (hn : HasDerivAt N n t)
    (hR : 0 < R t) (hF : 0 < F (R t)) (hN : 0 < N t) :
    HasDerivAt (fun s ↦ Real.log (N s * F (R s)))
      (n / N t - (-R t*f/F (R t)) * (r/R t)) t := by
  convert (hn.mul (hf.comp t hr)).log (mul_pos hN hF).ne' using 1
  simp only [Pi.mul_apply, Function.comp_apply]
  field_simp
  ring

theorem ray (b d v l z : ℝ) (hv : b - d*v = l*v) :
    (1-z*v)*(z*b) - d*(z*v) = v*(l*z - b*z^2) := by
  linear_combination z * hv

theorem inverseRate {x : ℝ → ℝ} {t l b : ℝ} (hx : 0 < x t)
    (h : HasDerivAt x (l*x t - b*x t^2) t) :
    HasDerivAt (fun s ↦ (x s)⁻¹) (b - l*(x t)⁻¹) t := by
  convert h.inv hx.ne' using 1
  field_simp
  ring

#print axioms fraction
#print axioms reserve
#print axioms slope
#print axioms ray
#print axioms inverseRate
end
end Renewal

