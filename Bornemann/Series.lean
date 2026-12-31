import Bornemann.Mixed

/-!
Two ordinary series indices. The outer degree is h and the inner degree
is z. Reflection only changes z. No finite support assumptions.
-/

noncomputable section

namespace Bornemann.Profile.Wave

open Finset Coordinate Flow

abbrev Series (K : Type*) := ℕ → Sym K

variable {K : Type*} [Field K]

def prodS (x y : Series K) (n : ℕ) :=
  ∑ i ∈ range (n+1), conv (x i) (y (n-i))

local infixl:70 " ⊙ " => prodS

def reflect (x : Series K) (n j : ℕ) := (-1 : K)^j * x n j

def dz (x : Series K) (n : ℕ) := deriv K (x n)

theorem swap (x y : Series K) : x ⊙ y = y ⊙ x := by
  funext n
  rw [prodS, prodS, reverseSum]
  apply sum_congr rfl
  intro i hi
  rw [Nat.sub_sub_self (Nat.le_of_lt_succ (mem_range.mp hi)), Coordinate.comm]

private theorem conv_sum (n : ℕ) (x : ℕ → Sym K) (u : Sym K) :
    conv (∑ i ∈ range n, x i) u = ∑ i ∈ range n, conv (x i) u := by
  induction n with
  | zero => simp [zero_left]
  | succ n ih => rw [sum_range_succ, distribute, ih, sum_range_succ]

theorem regroup (x y z : Series K) : x ⊙ y ⊙ z = x ⊙ (y ⊙ z) := by
  funext n
  have sumR (m : ℕ) (u : Sym K) (f : ℕ → Sym K) :
      conv u (∑ i ∈ range m, f i) = ∑ i ∈ range m, conv u (f i) := by
    rw [Coordinate.comm, conv_sum]
    exact sum_congr rfl (fun i _ => Coordinate.comm _ _)
  simp only [prodS, conv_sum, sumR, assoc]
  rw [triangle n (fun i j => conv (x i) (conv (y j) (z (n-i-j))))]
  apply sum_congr rfl
  intro m _
  apply sum_congr rfl
  intro i hi
  have := mem_range.mp hi
  rw [show n-i-(m-i) = n-m by omega]

theorem outer_add (x y z : Series K) : (x+y) ⊙ z = x ⊙ z + y ⊙ z := by
  funext n
  simp only [prodS, Pi.add_apply, distribute, sum_add_distrib]

theorem inner_add (x y z : Series K) : x ⊙ (y+z) = x ⊙ y + x ⊙ z := by
  rw [swap, outer_add, swap y, swap z]

theorem inner_neg (x y : Series K) : x ⊙ (-y) = -(x ⊙ y) := by
  funext n j
  simp [prodS, sum_apply, conv, sum_neg_distrib]

theorem reflect_add (x y : Series K) : reflect (x+y) = reflect x + reflect y := by
  funext n j
  simp [reflect, mul_add]

theorem reflect_prod (x y : Series K) :
    reflect (x ⊙ y) = reflect x ⊙ reflect y := by
  funext n j
  simp only [prodS, sum_apply, reflect, conv, mul_sum]
  apply sum_congr rfl
  intro i _
  apply sum_congr rfl
  intro k hk
  have h : (-1 : K)^j = (-1 : K)^k * (-1 : K)^(j-k) := by
    rw [← pow_add, Nat.add_sub_of_le (Nat.le_of_lt_succ (mem_range.mp hk))]
  rw [h]
  ring

theorem dz_reflect (x : Series K) : dz (reflect x) = -reflect (dz x) := by
  funext n j
  simp [dz, reflect, deriv, pow_succ]
  ring

theorem dz_add (x y : Series K) : dz (x+y) = dz x + dz y := by
  funext n j
  simp [dz, deriv, mul_add]

theorem dz_prod (x y : Series K) : dz (x ⊙ y) = dz x ⊙ y + x ⊙ dz y := by
  funext n j
  simp only [dz, prodS, Pi.add_apply, sum_apply, deriv, smul_sum, ← sum_add_distrib]
  apply sum_congr rfl
  intro i _
  exact congrFun (derivative (x i) (y (n-i))) j

/-- h⁰ coefficient vanishes, h¹ coefficient is 2. Cancel without inverting h. -/
theorem cancel_speed [CharZero K] {d x : Series K} (h0 : d 0 = 0)
    (h1 : d 1 = (2 : K) • unit) (he : d ⊙ x = 0) : x = 0 := by
  funext n
  change x n = 0
  induction n using Nat.strong_induction_on with
  | h n ih =>
    have H := congrFun he (n+1)
    rw [prodS, sum_range_succ', h0, zero_left, add_zero, sum_range_succ', h1,
      Nat.succ_sub_succ_eq_sub, Nat.sub_zero] at H
    have hz : (∑ i ∈ range n, conv (d (i+1+1)) (x (n+1-(i+1+1)))) = 0 := by
      apply sum_eq_zero
      intro i hi
      have := mem_range.mp hi
      rw [ih _ (by omega), Coordinate.comm, zero_left]
    rw [hz, zero_add] at H
    have hs : conv ((2 : K) • unit) (x n) = (2 : K) • x n := by
      funext j
      simp [conv, sum_range_succ', unit]
    rw [hs] at H
    exact (smul_eq_zero.mp H).resolve_left two_ne_zero

end Bornemann.Profile.Wave
