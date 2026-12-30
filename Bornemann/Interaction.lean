import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Field.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
The pair term directly below (9) in edge-contour.md §5. We prove the
polynomial identity and the cancellation of the diagonal contribution.
The contour integration by parts itself is not a hypothesis or a conclusion.
-/

namespace Bornemann

open Finset

section Ring

variable {R : Type*} [CommRing R]

/-- Odd exponents l = 1,3,...,2r-1 for k = 2r+1. -/
def oddPair (x y : R) (r : ℕ) : R :=
  ∑ i ∈ range r, x ^ (2*i+1) * y ^ (2*(r-1-i)+1)

private theorem oddPair_succ (x y : R) (r : ℕ) :
    oddPair x y (r+1) = x^2 * oddPair x y r + x * y^(2*r+1) := by
  unfold oddPair
  rw [sum_range_succ', mul_sum]
  congr 1
  · refine sum_congr rfl fun i _ => ?_
    rw [show 2*(i+1)+1 = 2+(2*i+1) by omega,
      show r+1-1-(i+1) = r-1-i by omega, pow_add, mul_assoc]
  · simp

/-- Cross-multiplied identity, valid also on both diagonals. -/
theorem oddPair_telescopes (x y : R) (r : ℕ) :
    (x-y)*(x+y)*oddPair x y r = x^(2*r+1)*y - x*y^(2*r+1) := by
  induction r with
  | zero => simp [oddPair, mul_comm]
  | succ r ih =>
    rw [oddPair_succ, show 2*(r+1)+1 = (2*r+1)+2 by omega, pow_add, pow_add y]
    calc
      _ = x^2 * ((x-y)*(x+y)*oddPair x y r) + (x-y)*(x+y)*(x*y^(2*r+1)) := by ring
      _ = _ := by rw [ih]; ring

variable {ι : Type*} [DecidableEq ι] (S : Finset ι) (x : ι → R)

def powerSum (a : ℕ) : R := ∑ i ∈ S, x i ^ a

private theorem product_split (a b : ℕ) :
    powerSum S x a * powerSum S x b =
      (∑ i ∈ S, ∑ j ∈ S.erase i, x i ^ a * x j ^ b) + powerSum S x (a+b) := by
  unfold powerSum
  rw [sum_mul, ← sum_add_distrib]
  refine sum_congr rfl fun i hi => ?_
  rw [mul_sum, pow_add]
  exact (sum_erase_add _ _ hi).symm

/-- The diagonal correction (k-1)P_(k-1) cancels exactly. Summing over
ordered distinct pairs includes both orientations of each pair. -/
theorem interaction_balance (r : ℕ) :
    (∑ i ∈ S, ∑ j ∈ S.erase i, 2 * oddPair (x i) (x j) r) +
      (2 : R) * r * powerSum S x (2*r) =
    2 * ∑ a ∈ range r, powerSum S x (2*a+1) * powerSum S x (2*(r-1-a)+1) := by
  have he : (∑ a ∈ range r, powerSum S x (2*a+1) * powerSum S x (2*(r-1-a)+1)) =
      (∑ i ∈ S, ∑ j ∈ S.erase i, oddPair (x i) (x j) r) + r * powerSum S x (2*r) := by
    unfold oddPair
    have swap : (∑ i ∈ S, ∑ j ∈ S.erase i, ∑ a ∈ range r,
        x i ^ (2*a+1) * x j ^ (2*(r-1-a)+1)) =
        ∑ a ∈ range r, ∑ i ∈ S, ∑ j ∈ S.erase i,
          x i ^ (2*a+1) * x j ^ (2*(r-1-a)+1) := by
      conv_lhs => arg 2; ext i; rw [sum_comm]
      rw [sum_comm]
    rw [swap, show (r : R) * powerSum S x (2*r) =
        ∑ _a ∈ range r, powerSum S x (2*r) by simp [nsmul_eq_mul],
      ← sum_add_distrib]
    refine sum_congr rfl fun a ha => ?_
    have h := mem_range.mp ha
    rw [product_split, show 2*a+1+(2*(r-1-a)+1) = 2*r by omega]
  rw [he, mul_add, ← mul_assoc]
  simp only [mul_sum]

end Ring

/-- The rational expression in §5 off both diagonals, for every positive odd k. -/
theorem pair_interaction {F : Type*} [Field F] (x y : F) (r : ℕ)
    (hm : x-y ≠ 0) (hp : x+y ≠ 0) :
    (x^(2*r+1)-y^(2*r+1))/(x-y) - (x^(2*r+1)+y^(2*r+1))/(x+y) =
      2 * oddPair x y r := by
  apply mul_left_cancel₀ (mul_ne_zero hm hp)
  calc
    _ = 2 * (x^(2*r+1)*y - x*y^(2*r+1)) := by field_simp; ring
    _ = _ := by rw [← oddPair_telescopes]; ring

/-- The rational pair sum plus the single term below (9) in edge-contour.md.
Both orientations occur in this ordered sum. Exclude coincidences and
opposite arguments only here, where the quotients require it. -/
theorem contour_pairs {F ι : Type*} [Field F] [DecidableEq ι]
    (S : Finset ι) (x : ι → F) (r : ℕ)
    (h : ∀ i ∈ S, ∀ j ∈ S.erase i, x i - x j ≠ 0 ∧ x i + x j ≠ 0) :
    (∑ i ∈ S, ∑ j ∈ S.erase i,
      ((x i^(2*r+1)-x j^(2*r+1))/(x i-x j) - (x i^(2*r+1)+x j^(2*r+1))/(x i+x j))) +
      (2 : F) * r * powerSum S x (2*r) =
    2 * ∑ a ∈ range r, powerSum S x (2*a+1) * powerSum S x (2*(r-1-a)+1) := by
  refine Eq.trans ?_ (interaction_balance S x r)
  congr 1
  refine sum_congr rfl fun i hi => sum_congr rfl fun j hj => ?_
  exact pair_interaction (x i) (x j) r (h i hi j hj).1 (h i hi j hj).2

end Bornemann
