import Mathlib.GompertzODE

/-!
# Weak inward barriers for clipped fields
-/

noncomputable section

open Set

namespace GompertzWeakBarrier

/-- A nonnegative derivative whenever the coordinate is nonpositive prevents negative escape.
The proof uses positive moving barriers and then lets their amplitude tend to zero. -/
theorem nonnegative_of_inward_outside (f d : ℝ → ℝ) (h0 : 0 ≤ f 0)
    (hf : ∀ t, 0 ≤ t → HasDerivWithinAt f (d t) (Ici 0) t)
    (hd : ∀ t, 0 ≤ t → f t ≤ 0 → 0 ≤ d t) : ∀ t, 0 ≤ t → 0 ≤ f t := by
  intro t ht
  have hbound : ∀ ε > 0, -f t ≤ ε * Real.exp t := by
    intro ε hε
    let F : ℝ → ℝ := fun u ↦ -f u - ε * Real.exp u
    let D : ℝ → ℝ := fun u ↦ -d u - ε * Real.exp u
    have hF : ∀ u, 0 ≤ u → HasDerivWithinAt F (D u) (Ici 0) u := by
      intro u hu
      exact (hf u hu).neg.sub (((Real.hasDerivAt_exp u).const_mul ε).hasDerivWithinAt)
    have hh := GompertzODE.upper_barrier F D 0 t ht
      (by dsimp [F]; simp only [Real.exp_zero, mul_one]; linarith) hF (by
        intro u hu he
        have hfneg : f u ≤ 0 := by
          dsimp [F] at he
          have hepos := mul_pos hε (Real.exp_pos u)
          linarith
        have hdp := hd u hu hfneg
        have hexppos := mul_pos hε (Real.exp_pos u)
        dsimp [D]
        linarith)
    dsimp [F] at hh
    linarith
  have hh : -f t ≤ 0 := by
    apply le_of_forall_pos_le_add
    intro ε hε
    have hv := hbound (ε / Real.exp t) (div_pos hε (Real.exp_pos t))
    simpa only [div_mul_cancel₀ _ (Real.exp_ne_zero t), zero_add] using hv
  linarith

end GompertzWeakBarrier
