import Bornemann.Series

/-!
The bilinear invariant in wave-symbol.md §2 after removing the Airy
exponential. Two solutions are allowed. The constant term is calculated,
not assumed to be normalized.
-/

noncomputable section

namespace Bornemann.Profile.Wave

open Finset Coordinate

variable {K : Type*} [Field K]

local infixl:70 " ⊙ " => prodS

def System (d a b c x y : Series K) : Prop :=
  d ⊙ dz x = a ⊙ x + b ⊙ y ∧ d ⊙ dz y = c ⊙ x + a ⊙ y

structure EvenSpeed (d a b c : Series K) : Prop where
  speed : reflect d = d
  diag : reflect a = a
  upper : reflect b = b
  lower : reflect c = c
  start : d 0 = 0
  next : d 1 = (2 : K) • unit

def pairing (x y u v : Series K) := y ⊙ reflect u + x ⊙ reflect v

def atZero (x : Series K) (n : ℕ) := x n 0

variable {d a b c x y u v : Series K}

private theorem reversed_row (hd : reflect d = d) (ha : reflect a = a)
    (hb : reflect b = b) (he : d ⊙ dz x = a ⊙ x + b ⊙ y) :
    d ⊙ dz (reflect x) = -(a ⊙ reflect x + b ⊙ reflect y) := by
  have H := congrArg reflect he
  rw [reflect_add, reflect_prod, reflect_prod, reflect_prod, hd, ha, hb] at H
  rw [dz_reflect, inner_neg, H]

private theorem commute3 (a x y : Series K) : a ⊙ x ⊙ y = x ⊙ (a ⊙ y) := by
  rw [Wave.swap a, regroup]

private theorem split_prod (d x y : Series K) :
    d ⊙ dz (x ⊙ y) = (d ⊙ dz x) ⊙ y + x ⊙ (d ⊙ dz y) := by
  rw [dz_prod, inner_add, ← regroup, ← regroup d x, commute3 d x]

/-- Reflection reverses the sign of the derivative. The two diagonal
entries must agree, but the off-diagonal entries can be unrelated. -/
theorem weighted_pairing (hd : reflect d = d) (ha : reflect a = a)
    (hb : reflect b = b) (hc : reflect c = c)
    (h : System d a b c x y) (k : System d a b c u v) :
    d ⊙ dz (pairing x y u v) = 0 := by
  rw [pairing, dz_add, inner_add, split_prod, split_prod, h.1, h.2,
    reversed_row hd ha hb k.1, reversed_row hd ha hc (k.2.trans (add_comm _ _))]
  simp only [outer_add, inner_neg, inner_add, commute3]
  funext n i
  simp only [Pi.add_apply, Pi.neg_apply, Pi.zero_apply]
  ring

theorem pairing_zero (x y u v : Series K) :
    atZero (pairing x y u v) = conv (atZero y) (atZero u) + conv (atZero x) (atZero v) := by
  funext n
  simp [pairing, prodS, atZero, sum_apply, reflect, conv]

/-- The diagonal in the skew-division proof uses (-1)^j in the second slot. -/
theorem pairing_diagonal (q f : Series K) (n m : ℕ) :
    pairing f q f q n m = diagonal (symmetricRow q f n) m 0 := by
  rw [pairing, Wave.swap f, diagonal_formula]
  have h (i : ℕ) : conv (q i) (reflect f (n-i)) = conv (reflect f (n-i)) (q i) :=
    Coordinate.comm _ _
  simp only [prodS, Pi.add_apply, sum_apply, h, conv, reflect, symmetricRow, tensorRow,
    zero_add, mul_add, mul_sum, sum_add_distrib]
  congr 1 <;> rw [sum_comm] <;> apply sum_congr rfl <;> intro i _ <;>
    apply sum_congr rfl <;> intro j _ <;> ring

variable [CharZero K]

/-- Formal Lagrange identity. Cancellation of d is justified by its two
lowest h coefficients. -/
theorem constant_pairing (s : EvenSpeed d a b c)
    (h : System d a b c x y) (k : System d a b c u v) (n m : ℕ) :
    pairing x y u v n (m+1) = 0 := by
  have hh := cancel_speed s.start s.next
    (weighted_pairing s.speed s.diag s.upper s.lower h k)
  have he := congrFun (congrFun hh n) m
  change ((↑(m+1) : K) • pairing x y u v n (m+1)) = 0 at he
  exact (smul_eq_zero.mp he).resolve_left (Nat.cast_ne_zero.mpr (by omega))

omit [CharZero K] in
theorem diagonal_value (x y : Series K) (n : ℕ) :
    diagonal (symmetricRow y x n) 0 0 = 2 * conv (atZero y) (atZero x) n := by
  rw [← pairing_diagonal]
  change atZero (pairing x y x y) n = _
  rw [pairing_zero, Coordinate.comm (atZero x), Pi.add_apply, two_mul]

/-- All positive h rows pass the skew division checks exactly when the
z-constant coefficients are reciprocal ordinary h series. -/
theorem mixed_iff (s : EvenSpeed d a b c) (h : System d a b c x y)
    (hx : x 0 = unit) (hy : y 0 = unit) :
    Mixed y x ↔ conv (atZero y) (atZero x) = unit := by
  constructor
  · intro hm
    funext n
    cases n with
    | zero => simp [conv, atZero, hx, hy, unit]
    | succ n =>
      have e := hm (n+1) (by omega) 0
      rw [diagonal_value] at e
      exact (mul_eq_zero.mp e).resolve_left two_ne_zero
  · intro hc n hn m
    cases m with
    | zero =>
      rw [diagonal_value, hc]
      cases n with
      | zero => omega
      | succ n => rw [unit, mul_zero]
    | succ m =>
      rw [← pairing_diagonal]
      exact constant_pairing s h h n m

end Bornemann.Profile.Wave
