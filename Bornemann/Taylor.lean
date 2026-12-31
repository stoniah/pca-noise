import Bornemann.TaylorFlow
import Mathlib.Data.Nat.Factorial.Basic

/-!
Taylor substitution in the Airy basis, including the factorials and the
Jacobian. No differential equation for a profile is assumed. The formula
works at each finite order, even without finite support in z.
-/

noncomputable section

namespace Bornemann.Profile.Taylor

open Finset Coordinate Flow

variable {K : Type*} [Field K]

/-- Ordinary convolution powers. -/
def powers (b : Sym K) : ℕ → Sym K
  | 0 => unit
  | k+1 => conv b (powers b k)

theorem scale_conv (c : K) (a b : Sym K) : conv a (c • b) = c • conv a b := by
  funext n
  simp [conv, mul_sum, mul_left_comm]

theorem powers_deriv (b : Sym K) (k : ℕ) :
    deriv K (powers b (k+1)) = (↑(k+1) : K) • conv (deriv K b) (powers b k) := by
  induction k with
  | zero =>
    have e : powers b 1 = b := by rw [powers, powers, Coordinate.comm, unit_left]
    rw [e, powers, Coordinate.comm, unit_left]
    simp
  | succ k ih =>
    change deriv K (conv b (powers b (k+1))) = _
    rw [derivative, ih, scale_conv, ← assoc b, Coordinate.comm b (deriv K b),
      assoc, ← powers, Nat.cast_succ (k+1), add_smul, one_smul, add_comm]

/-- [X^j] (φ(X)-1)^k / k! at row j. -/
def divided (φ : Sym K) (k : ℕ) : Sym K :=
  ((k.factorial : K)⁻¹) • powers (φ-unit) k

theorem divided_zero (φ : Sym K) : divided φ 0 = unit := by
  simp [divided, powers]

theorem divided_start {φ : Sym K} (hp : φ 0 = 1) (k : ℕ) :
    divided φ (k+1) 0 = 0 := by
  simp [divided, powers, conv, unit, hp]

variable [CharZero K]

theorem divided_deriv (φ : Sym K) (k : ℕ) :
    deriv K (divided φ (k+1)) = conv (deriv K φ) (divided φ k) := by
  have e (c : K) (a : Sym K) : deriv K (c • a) = c • deriv K a := by
    funext j
    simp [deriv, mul_left_comm]
  have h : deriv K (φ-unit) = deriv K φ := by
    funext j
    simp [deriv, unit]
  rw [divided, e, powers_deriv, h, smul_smul, Nat.factorial_succ, Nat.cast_mul,
      mul_inv_rev, mul_assoc, inv_mul_cancel₀ (Nat.cast_ne_zero.mpr (by omega)), mul_one,
      divided, scale_conv]

def jet (a : Sym K) : ℕ → Sym K
  | 0 => a
  | k+1 => jet (shift a) k

/-- The kth Taylor term. The order of M and z in this formula matters. -/
def term (φ a : Sym K) (k : ℕ) : Rows K :=
  mulX k (divided φ k) (fixed (jet a k))

def partialSum (φ a : Sym K) (l : ℕ) : Rows K :=
  ∑ k ∈ range (l+1), term φ a k

omit [CharZero K] in
theorem term_zero (φ a : Sym K) : term φ a 0 = fixed a := by
  rw [term, divided_zero, one, jet]

omit [CharZero K] in
theorem term_start {φ : Sym K} (hp : φ 0 = 1) (a : Sym K) (k : ℕ) :
    term φ a (k+1) 0 = 0 := by
  simp [term, expand, divided_start hp]

theorem term_time (φ a : Sym K) (k : ℕ) :
    deriv K (term φ a (k+1)) = mulX 2 (deriv K φ) (term φ (shift a) k) := by
  rw [term, time, fixed_time, divided_deriv, term, compose, jet,
    show k+1+1 = 2+k by omega]
  have hz (r : ℕ) (b : Sym K) : mulX r b (0 : Rows K) = 0 := by
    funext n
    simp [expand]
  rw [hz, add_zero]

omit [CharZero K] in
theorem partial_start {φ : Sym K} (hp : φ 0 = 1) (a : Sym K) (l : ℕ) :
    partialSum φ a l 0 = a := by
  rw [partialSum, sum_range_succ']
  simp [sum_apply, term_start hp, term_zero, fixed]

theorem partial_time (φ a : Sym K) (l : ℕ) :
    deriv K (partialSum φ a (l+1)) = mulX 2 (deriv K φ) (partialSum φ (shift a) l) := by
  have h (n : ℕ) (f : ℕ → Rows K) :
      deriv K (∑ i ∈ range n, f i) = ∑ i ∈ range n, deriv K (f i) := by
    funext j
    simp [deriv, sum_apply, smul_sum]
  have e (n : ℕ) (f : ℕ → Rows K) :
      mulX 2 (deriv K φ) (∑ i ∈ range n, f i) =
      ∑ i ∈ range n, mulX 2 (deriv K φ) (f i) := by
    induction n with
    | zero => funext j; simp [expand]
    | succ n ih => rw [sum_range_succ, mulX_add, ih, sum_range_succ]
  rw [partialSum, h, sum_range_succ', term_zero, fixed_time, add_zero, partialSum, e]
  exact sum_congr rfl fun k _ => term_time φ a k

theorem value_taylor {φ : Sym K} (hp : φ 0 = 1) (a : Sym K) (n l : ℕ) (hl : n ≤ l) :
    value φ a n = partialSum φ a l n := by
  induction n using Nat.strong_induction_on generalizing l a with
  | h n ih =>
    cases n with
    | zero => rw [value_zero, partial_start hp]
    | succ n =>
      cases l with
      | zero => omega
      | succ l =>
        have e : deriv K (value φ a) n = deriv K (partialSum φ a (l+1)) n := by
          rw [value_time hp, partial_time, expand, expand]
          apply sum_congr rfl
          intro i _
          rw [ih (n-i) (by omega) (shift a) l (by omega)]
        rw [deriv, deriv] at e
        exact (smul_right_injective _ (Nat.cast_ne_zero.mpr (Nat.succ_ne_zero n) :
          (↑(n+1) : K) ≠ 0)) e

/-- Literal coefficient formula for the substitution f(h,x φ(hx)). -/
def substitute (φ : Sym K) (f : Rows K) (n : ℕ) : Sym K :=
  ∑ j ∈ range (n+1), ∑ k ∈ range (n-j+1),
    divided φ k (n-j) • powX (jet (f j) k) (n-j+k)

omit [CharZero K] in
theorem term_formula (φ a : Sym K) (k n : ℕ) :
    term φ a k n = divided φ k n • powX (jet a k) (n+k) := by
  rw [term, expand, sum_range_succ, Nat.sub_self]
  have e : (∑ i ∈ range n, divided φ k i • power (i+k) (fixed (jet a k) (n-i))) = 0 := by
    apply sum_eq_zero
    intro i hi
    have := mem_range.mp hi
    simp [fixed, show n-i ≠ 0 by omega]
  rw [e, zero_add]
  simp [power, fixed]

theorem scalar_taylor {φ : Sym K} (hp : φ 0 = 1) (f : Rows K) :
    scalar φ f = substitute φ f := by
  funext n
  rw [collect, substitute]
  apply sum_congr rfl
  intro j _
  rw [value_taylor hp _ _ _ (le_refl _), partialSum, sum_apply]
  exact sum_congr rfl fun k _ => term_formula _ _ _ _

theorem density_taylor {φ : Sym K} (hp : φ 0 = 1) (f : Rows K) :
    pullback generator φ f = mulX 0 (jac φ) (substitute φ f) := by
  rw [← scalar_taylor hp, jacobian hp]

theorem chain_rule {φ : Sym K} (hp : φ 0 = 1) (f : Rows K) :
    dx (substitute φ f) = mulX 0 (jac φ) (substitute φ (dx f)) := by
  rw [← scalar_taylor hp, ← scalar_taylor hp, dx_scalar hp]

end Bornemann.Profile.Taylor
