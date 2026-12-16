import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Ring

/-! Finite tests for equality of all survival horizons, and a certified
error bound for replacing a state space by a smaller one. -/
open Finset Module
namespace Reserve

section Orbit
variable {E : Type*} [AddCommGroup E] [Module ℝ E]

/-- First n elements of the orbit, closed under linear combinations. -/
def prefixSpan (v : ℕ → E) (n : ℕ) : Submodule ℝ E :=
  Submodule.span ℝ {x | ∃ i < n, v i = x}

theorem inPrefix (v : ℕ → E) {i n : ℕ} (h : i < n) :
    v i ∈ prefixSpan v n :=
  Submodule.subset_span ⟨i, h, rfl⟩

theorem prefixStep (v : ℕ → E) (n : ℕ) :
    prefixSpan v n ≤ prefixSpan v (n+1) := by
  apply Submodule.span_le.mpr
  rintro _ ⟨i, hi, rfl⟩
  exact inPrefix v (by omega)

variable [FiniteDimensional ℝ E]

/-- A chain of orbit spans stabilizes at least once by the dimension bound. -/
theorem plateau (v : ℕ → E) :
    ∃ n ≤ finrank ℝ E, prefixSpan v n = prefixSpan v (n+1) := by
  by_contra h
  have grow (n : ℕ) (hn : n ≤ finrank ℝ E) :
      finrank ℝ (prefixSpan v n) < finrank ℝ (prefixSpan v (n+1)) := by
    apply lt_of_not_ge
    intro hle
    exact h ⟨n, hn, Submodule.eq_of_le_of_finrank_le (prefixStep v n) hle⟩
  have bound (n : ℕ) (hn : n ≤ finrank ℝ E + 1) :
      n ≤ finrank ℝ (prefixSpan v n) := by
    induction n with
    | zero => exact Nat.zero_le _
    | succ n ih =>
      have a := ih (by omega)
      have b := grow n (by omega)
      omega
  have a := bound (finrank ℝ E + 1) le_rfl
  have b := (prefixSpan v (finrank ℝ E + 1)).finrank_le
  omega

/-- A linear observation of an orbit vanishes identically iff it vanishes
on its first dim(E) terms. The dynamics must be time homogeneous. -/
theorem finiteOrbitTest (T : E →ₗ[ℝ] E) (v : ℕ → E)
    (step : ∀ i, v (i+1) = T (v i)) (f : E →ₗ[ℝ] ℝ) :
    (∀ i, f (v i) = 0) ↔ (∀ i < finrank ℝ E, f (v i) = 0) := by
  refine ⟨fun h i _ => h i, ?_⟩
  intro h
  obtain ⟨n, hn, he⟩ := plateau v
  have stable : prefixSpan v n ≤ (prefixSpan v n).comap T := by
    apply Submodule.span_le.mpr
    rintro _ ⟨i, hi, rfl⟩
    change T (v i) ∈ prefixSpan v n
    rw [← step, he]
    exact inPrefix v (by omega)
  have covers (i : ℕ) : v i ∈ prefixSpan v n := by
    induction i with
    | zero =>
      rw [he]
      exact inPrefix v (by omega)
    | succ i ih =>
      rw [step]
      exact stable ih
  have vanishes : prefixSpan v n ≤ LinearMap.ker f := by
    apply Submodule.span_le.mpr
    rintro _ ⟨i, hi, rfl⟩
    exact LinearMap.mem_ker.mpr (h i (by omega))
  intro i
  exact LinearMap.mem_ker.mp (vanishes (covers i))
end Orbit

variable {X : Type*} [Fintype X]

/-- For survival vectors v(n+1)=T v(n), equality at two states can be
decided by checking horizons 0 through card(X)-1. -/
theorem finiteSurvivalTest (T : (X → ℝ) →ₗ[ℝ] (X → ℝ))
    (v : ℕ → X → ℝ) (step : ∀ i, v (i+1) = T (v i)) (x y : X) :
    (∀ i, v i x = v i y) ↔ (∀ i < Fintype.card X, v i x = v i y) := by
  let f : (X → ℝ) →ₗ[ℝ] ℝ :=
    { toFun := fun w => w x - w y
      map_add' := by intro a b; simp; ring
      map_smul' := by intro a b; simp; ring }
  simpa [f, finrank_pi, sub_eq_zero] using finiteOrbitTest T v step f

/-- A substochastic kernel cannot increase a uniform absolute error. -/
theorem contraction (P : X → X → ℝ)
    (pos : ∀ x y, 0 ≤ P x y) (mass : ∀ x, ∑ y, P x y ≤ 1)
    (a b : X → ℝ) (d : ℝ) (hd : 0 ≤ d)
    (h : ∀ y, |a y - b y| ≤ d) (x : X) :
    |(∑ y, P x y * a y) - ∑ y, P x y * b y| ≤ d := by
  rw [← sum_sub_distrib]
  calc
    _ ≤ ∑ y, |P x y * a y - P x y * b y| := abs_sum_le_sum_abs _ _
    _ ≤ ∑ y, P x y * d := by
      apply sum_le_sum
      intro y _
      rw [← mul_sub, abs_mul, abs_of_nonneg (pos x y)]
      exact mul_le_mul_of_nonneg_left (h y) (pos x y)
    _ ≤ d := by
      rw [← sum_mul]
      exact (mul_le_mul_of_nonneg_right (mass x) hd).trans_eq (one_mul d)

/-- If a lifted reduced survival curve w has one-step residual at most
eps at every state and starts at the same value as v, its absolute
survival error at horizon n is bounded by n * eps. -/
theorem compressionError (P : X → X → ℝ)
    (pos : ∀ x y, 0 ≤ P x y) (mass : ∀ x, ∑ y, P x y ≤ 1)
    (v w : ℕ → X → ℝ) (start : ∀ x, v 0 x = w 0 x)
    (step : ∀ n x, v (n+1) x = ∑ y, P x y * v n y)
    (eps : ℝ) (he : 0 ≤ eps)
    (defect : ∀ n x, |(∑ y, P x y * w n y) - w (n+1) x| ≤ eps)
    (n : ℕ) (x : X) : |v n x - w n x| ≤ n * eps := by
  induction n generalizing x with
  | zero => simp [start]
  | succ n ih =>
    rw [step, Nat.cast_succ, add_mul, one_mul]
    have h := contraction P pos mass (v n) (w n) (n * eps)
      (mul_nonneg (Nat.cast_nonneg _) he) ih x
    exact (abs_sub_le _ (∑ y, P x y * w n y) _).trans (add_le_add h (defect n x))

#print axioms finiteSurvivalTest
#print axioms compressionError
end Reserve

