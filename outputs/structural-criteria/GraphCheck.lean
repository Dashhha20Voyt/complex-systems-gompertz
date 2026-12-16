import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/-! Algebra and exhaustive Boolean evaluation for two networks.
The link to the killed continuous-time Markov chain is proved in the note. -/
namespace GraphCheck
set_option maxHeartbeats 4000000
set_option maxRecDepth 8192

/-- Bit i indicates availability of the edge numbered i in check_graphs.py. -/
def netA (x : Nat) : Bool :=
  let b := x.testBit
  (b 0 && b 1) || (b 2 && b 3 && (b 4 || (b 5 && b 6 && b 7)))

def netB (x : Nat) : Bool :=
  let b := x.testBit
  (b 0 && b 1 && b 2 && b 3) || (b 4 && (b 5 || (b 6 && b 7)))

def count (f : Nat → Bool) : Nat :=
  (List.range 8).foldl (fun k i ↦ if f i then k+1 else k) 0

def row (f : Nat → Bool) (x : Nat) : Nat × Nat × Nat :=
  if f x then
    let k := count x.testBit
    let b := count (fun i ↦ x.testBit i && !(f (x ^^^ (2^i))))
    let w := 13^k * 7^(8-k)
    (w,w*b,w*b*((k-b)*49+(8-k)*169))
  else (0,0,0)

def totals (f : Nat → Bool) : Nat × Nat × Nat :=
  (List.range 256).foldl (fun s x ↦
    let t := row f x
    (s.1+t.1,s.2.1+t.2.1,s.2.2+t.2.2)) (0,0,0)

theorem totals_A : totals netA = (15476436781,28879911788,16154859938490) := by
  decide +kernel

theorem totals_B : totals netB = (15476436781,28879911788,16053545331824) := by
  decide +kernel

/-- Equality of the two series-parallel reliability polynomials. -/
theorem same_reliability (p : ℝ) :
    1 - (1-p^2)*(1-p^2*(1-(1-p)*(1-p^3))) =
    1 - (1-p^4)*(1-p*(1-(1-p)*(1-p^2))) := by ring

/-- Initial slope from the incoming probability weights for unit flip rates. -/
def slope (s : Nat × Nat × Nat) : ℚ :=
  let w : ℚ := s.1
  let h : ℚ := (s.2.1 : ℚ) / w
  (s.2.2 : ℚ)/(91*w) - 8*h + h^2

theorem opposite_signs : 0 < slope (totals netA) ∧ slope (totals netB) < 0 := by
  rw [totals_A, totals_B]
  norm_num [slope]

variable {ι : Type*} (F : Finset ι)

/-- Exact aggregation given the drift-minus-variance identity and the statewise
count of ordered dangerous pairs P and rescue pairs R. -/
theorem cohort (w b P R : ι → ℝ) (δ μ dh : ℝ)
    (balance : dh =
      (∑ i ∈ F, w i * (δ * (δ * P i - μ * R i))) -
      ((∑ i ∈ F, w i * (δ * b i)^2) - (∑ i ∈ F, w i * (δ * b i))^2)) :
    dh = δ^2 * ((∑ i ∈ F, w i * P i) -
      ((∑ i ∈ F, w i * b i^2) - (∑ i ∈ F, w i * b i)^2)) -
      δ * μ * (∑ i ∈ F, w i * R i) := by
  have one : ∑ i ∈ F, w i * (δ * (δ * P i - μ * R i)) =
      δ^2 * (∑ i ∈ F, w i * P i) - δ*μ * (∑ i ∈ F, w i * R i) := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ ↦ ?_
    ring
  have two : ∑ i ∈ F, w i * (δ * b i)^2 = δ^2 * ∑ i ∈ F, w i * b i^2 := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ ↦ ?_
    ring
  have three : ∑ i ∈ F, w i * (δ * b i) = δ * ∑ i ∈ F, w i * b i := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ ↦ ?_
    ring
  rw [balance,one,two,three]
  ring

theorem growth_threshold (δ μ D R V : ℝ) (hd : 0 < δ) (hr : 0 < R) :
    0 < δ^2 * (2*D-V) - δ*μ*R ↔ μ < δ*(2*D-V)/R := by
  rw [lt_div_iff₀ hr]
  have h : δ^2 * (2*D-V) - δ*μ*R = δ*(δ*(2*D-V)-μ*R) := by ring
  rw [h, mul_pos_iff_of_pos_left hd, sub_pos]

/-- Under a product start, m is the conditional mean critical count,
mp its derivative w.r.t. availability. -/
theorem product_slope (p δ μ D R V mp : ℝ) (hp : 0 < p)
    (pairs : p*R = (1-p)*(2*D)) (deriv : p*mp = V-2*D) :
    δ^2*(2*D-V)-δ*μ*R =
    δ*((μ*(1-p)-δ*p)*mp-μ*(1-p)/p*V) := by
  field_simp
  linear_combination -δ*μ*pairs - δ*(μ*(1-p)-δ*p)*deriv

end GraphCheck
#print axioms GraphCheck.totals_A
#print axioms GraphCheck.totals_B
#print axioms GraphCheck.same_reliability
#print axioms GraphCheck.opposite_signs
#print axioms GraphCheck.cohort
#print axioms GraphCheck.growth_threshold
#print axioms GraphCheck.product_slope

