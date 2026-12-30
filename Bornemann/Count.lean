import Bornemann.Ordered
import Mathlib.Algebra.Field.Basic
import Mathlib.Tactic.FieldSimp

/-!
Finite count algebra in edge-count.md §1. Bornemann III, Lemma 3.1,
(3.4) and (3.5a), with z = 1 - ξ and w² = 1 - z². The support may
have gaps. We never assume positivity, normalization or a limiting law.
-/

namespace Bornemann

open Finset

section Ring

variable {R : Type*} [CommRing R] (S : Finset ℕ) (p : ℕ → R)

/-- Ordinary count polynomial, evaluated at z. -/
def ordinary (z : R) : R := ∑ k ∈ S, p k * z ^ k

/-- Average the actual alternating rank products from edge-ordered.md (1). -/
def auxiliary (w : R) : R := ∑ k ∈ S, p k * weight w k

/-- The sum of both parity classes with the count divided by two. -/
def paired (t : R) : R := ∑ k ∈ S, p k * t ^ (k / 2)

/-- The odd class only. No division at the branch point. -/
def oddPart (t : R) : R :=
  ∑ k ∈ S, if k % 2 = 1 then p k * t ^ (k / 2) else 0

/-- At fixed squared parameter, the signed branch is affine in w. -/
theorem auxiliary_split (w : R) :
    auxiliary S p w = paired S p (1 - w ^ 2) - w * oddPart S p (1 - w ^ 2) := by
  unfold auxiliary paired oddPart
  rw [mul_sum, ← sum_sub_distrib]
  refine sum_congr rfl fun k _ => ?_
  rw [weight_parity]
  rcases (show k % 2 = 0 ∨ k % 2 = 1 by omega) with h | h
  · simp [h]
  · simp only [h, if_true, pow_one]
    ring

/-- The symmetric part already contains one copy of the odd term. -/
theorem ordinary_split (z : R) :
    ordinary S p z = paired S p (z ^ 2) + (z - 1) * oddPart S p (z ^ 2) := by
  unfold ordinary paired oddPart
  rw [mul_sum, ← sum_add_distrib]
  refine sum_congr rfl fun k _ => ?_
  have hz : z ^ k = (z ^ 2) ^ (k / 2) * z ^ (k % 2) := by
    rw [← pow_mul, ← pow_add, Nat.div_add_mod]
  rw [hz]
  rcases (show k % 2 = 0 ∨ k % 2 = 1 by omega) with h | h
  · simp [h]
  · simp only [h, if_true, pow_one]
    ring

/-- The signed difference factors before cancellation, even at w = 0. -/
theorem branch_difference (w : R) :
    auxiliary S p (-w) - auxiliary S p w = 2 * w * oddPart S p (1 - w ^ 2) := by
  rw [auxiliary_split, auxiliary_split, neg_sq]
  ring

/-- Division-free form of the corrected finite identity. When w vanishes
the odd polynomial is available from the count weights, not from two
identical branch values alone. -/
theorem reconstruct_regular (z w : R) (h : w ^ 2 = 1 - z ^ 2) :
    2 * ordinary S p z = auxiliary S p w + auxiliary S p (-w) +
      2 * (z - 1) * oddPart S p (z ^ 2) := by
  rw [ordinary_split, auxiliary_split, auxiliary_split, neg_sq,
    show 1 - w ^ 2 = z ^ 2 by rw [h]; ring]
  ring

end Ring

section Field

variable {F : Type*} [Field F] [NeZero (2 : F)] (S : Finset ℕ) (p : ℕ → F)

/-- Error of any proposed numerator c. In particular c = z overcounts
by precisely the odd polynomial for every finite count law. -/
theorem numerator_error (z w c : F) (h : w ^ 2 = 1 - z ^ 2) (hw : w ≠ 0) :
    (auxiliary S p w + auxiliary S p (-w)) / 2 +
      c / (2 * w) * (auxiliary S p (-w) - auxiliary S p w) =
    ordinary S p z + (c - (z - 1)) * oddPart S p (z ^ 2) := by
  have hd := branch_difference S p w
  rw [show 1 - w ^ 2 = z ^ 2 by rw [h]; ring] at hd
  have hs : auxiliary S p w + auxiliary S p (-w) =
      2 * ordinary S p z - 2 * (z - 1) * oddPart S p (z ^ 2) :=
    eq_sub_of_add_eq (reconstruct_regular S p z w h).symm
  rw [hs, hd]
  have h₂ : (2 : F) ≠ 0 := NeZero.ne _
  field_simp
  ring

/-- Exact finite counterpart of edge-count.md (1), for either nonzero root. -/
theorem reconstruct (z w : F) (h : w ^ 2 = 1 - z ^ 2) (hw : w ≠ 0) :
    ordinary S p z = (auxiliary S p w + auxiliary S p (-w)) / 2 +
      (z - 1) / (2 * w) * (auxiliary S p (-w) - auxiliary S p w) := by
  simpa using (numerator_error S p z w (z - 1) h hw).symm

end Field

end Bornemann
