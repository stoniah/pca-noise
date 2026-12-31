import Bornemann.Pairing

/-!
Scalar Laguerre recursion in wave-symbol.md §4. Algebraic elimination
gives both components of §2 (4) even at τ = 0. The second component here
is g times the normalized profile.
-/

noncomputable section

namespace Bornemann.Profile.Wave

variable {K : Type*} [Field K]

def H (x : Series K) : Series K
  | 0 => 0
  | n+1 => x n

def Z (x : Series K) (n : ℕ) := shift (shift (x n))
def z (x : Series K) (n : ℕ) := shift (x n)
def M (x : Series K) (n : ℕ) := spatial (x n)

theorem M_eq (x : Series K) : M x = Z x - dz x := by
  funext n i
  simp [M, Z, spatial, diff, dz, Flow.deriv]

private theorem H_lin (x y : Series K) (a : K) :
    H (x+y) = H x + H y ∧ H (x-y) = H x - H y ∧ H (a • x) = a • H x := by
  refine ⟨?_, ?_, ?_⟩ <;> funext n <;> cases n <;> simp [H]

private theorem Z_lin (x y : Series K) (a : K) :
    Z (x+y) = Z x + Z y ∧ Z (x-y) = Z x - Z y ∧ Z (a • x) = a • Z x := by
  refine ⟨?_, ?_, ?_⟩ <;> funext n i <;> match i with
  | 0 | 1 | _+2 => simp [Z, shift]

private theorem M_lin (x y : Series K) (a : K) :
    M (x+y) = M x + M y ∧ M (x-y) = M x - M y ∧ M (a • x) = a • M x := by
  refine ⟨?_, ?_, ?_⟩ <;> funext n i <;> match i with
  | 0 | 1 | _+2 => simp [M, spatial, shift, diff] <;> ring

theorem H_add (x y : Series K) : H (x+y) = H x + H y := (H_lin x y 1).1
theorem H_sub (x y : Series K) : H (x-y) = H x - H y := (H_lin x y 1).2.1
theorem H_smul (a : K) (x : Series K) : H (a • x) = a • H x := (H_lin x x a).2.2
theorem Z_add (x y : Series K) : Z (x+y) = Z x + Z y := (Z_lin x y 1).1
theorem Z_sub (x y : Series K) : Z (x-y) = Z x - Z y := (Z_lin x y 1).2.1
theorem Z_smul (a : K) (x : Series K) : Z (a • x) = a • Z x := (Z_lin x x a).2.2
theorem M_add (x y : Series K) : M (x+y) = M x + M y := (M_lin x y 1).1
theorem M_sub (x y : Series K) : M (x-y) = M x - M y := (M_lin x y 1).2.1
theorem M_smul (a : K) (x : Series K) : M (a • x) = a • M x := (M_lin x x a).2.2

theorem ZH (x : Series K) : Z (H x) = H (Z x) := by
  funext n i
  cases n with
  | zero => match i with
    | 0 | 1 | _+2 => simp [Z, H, shift]
  | succ => rfl

private theorem MH (x : Series K) : M (H x) = H (M x) := by
  funext n i
  cases n with
  | zero => match i with
    | 0 | 1 | _+2 => simp [M, H, spatial, shift, diff]
  | succ => rfl

theorem commute_MZ (x : Series K) : Z (M x) = M (Z x) + (2 : K) • z x := by
  funext n i
  match i with
  | 0 | 1 | _+2 => simp [M, Z, z, spatial, shift, diff] <;> ring

/-- h^j component of the two lower-order sources in the manuscript. -/
def sourceS (τ : K) (x : Series K) :=
  H (M (M x) - (2*τ) • M (Z x) - (2*τ) • z x) -
  τ^2 • H (H (M (M (Z x)) + (2 : K) • M (z x) + (1/4 : K) • x))

def defect (τ : K) (x : Series K) :=
  M x - Z x + H (M (M x) - τ • (M (Z x) + Z (M x))) -
    τ^2 • H (H (M (Z (M x)) + (1/4 : K) • x))

theorem defect_eq (τ : K) (x : Series K) :
    defect τ x = sourceS τ x - dz x := by
  have he : M x - Z x = -dz x := by rw [M_eq]; module
  simp only [defect, sourceS, he, commute_MZ, M_add, M_smul, H_add, H_sub, H_smul]
  module

/-- First row of the transform, applied to either component. -/
def transfer (τ : K) (x : Series K) :=
  x - (2*τ) • H (Z x) + (2 : K) • H (M x) - (2*τ^2) • H (H (Z (M x)))

def lower (τ : K) (x : Series K) :=
  x + (4*(1-τ)) • H (Z x) + τ^2 • H (H (H x)) - τ^4 • H (H (H (H (Z x))))

def multiplier (τ : K) (x y : Series K) :=
  y + τ • H (M y) - (x + (2-τ) • H (M x) + (τ^3/2) • H (H (H x)))

theorem H_zero : H (0 : Series K) = 0 := by
  funext n
  cases n <;> rfl

theorem Z_zero : Z (0 : Series K) = 0 := by
  funext n i
  match i with
  | 0 | 1 | _+2 => simp [Z, shift]

theorem H_cancel {x : Series K} (h : H x = 0) : x = 0 := by
  funext n
  exact congrFun h (n+1)

variable [CharZero K]

theorem multiplier_residual (τ : K) (x : Series K) :
    multiplier τ x (transfer τ x) = (2*τ) • H (defect τ x) := by
  simp only [multiplier, transfer, defect, M_add, M_sub, M_smul, MH, H_add, H_sub, H_smul]
  module

theorem square_residual (τ : K) (x : Series K) :
    transfer τ (transfer τ x) - lower τ x =
      (4 : K) • H (defect τ x - τ^2 • H (Z (defect τ x))) := by
  simp only [transfer, lower, defect, M_add, M_sub, M_smul, MH, Z_add, Z_sub, Z_smul, ZH, H_add, H_sub, H_smul]
  module

theorem scalar_square (τ : K) (x : Series K) :
    dz x = sourceS τ x ↔ transfer τ (transfer τ x) = lower τ x := by
  rw [← sub_eq_zero (a := transfer _ _), square_residual]
  constructor
  · intro hx
    rw [defect_eq, hx, sub_self, Z_zero, H_zero, smul_zero, sub_self, H_zero, smul_zero]
  · intro he
    have hh := H_cancel ((smul_eq_zero.mp he).resolve_left (by norm_num))
    have hr := sub_eq_zero.mp hh
    have hz : defect τ x = 0 := by
      funext n
      change defect τ x n = 0
      induction n with
      | zero => rw [hr]; simp [H]
      | succ n ih =>
        rw [hr, Pi.smul_apply, H]
        change τ^2 • shift (shift (defect τ x n)) = 0
        rw [ih]
        exact (show τ^2 • Z (0 : Series K) n = 0 by rw [Z_zero]; simp)
    rw [defect_eq, sub_eq_zero] at hz
    exact hz.symm

theorem transfer_iff {τ : K} {x : Series K} (hx : dz x = sourceS τ x) (y : Series K) :
    multiplier τ x y = 0 ↔ y = transfer τ x := by
  have ht := multiplier_residual τ x
  rw [defect_eq, hx, sub_self, H_zero, smul_zero, multiplier, sub_eq_zero] at ht
  rw [multiplier, sub_eq_zero, ← ht]
  constructor
  · intro h
    funext n
    induction n with
    | zero => simpa [H] using congrFun h 0
    | succ n ih =>
      have he := congrFun h (n+1)
      simp only [Pi.add_apply, Pi.smul_apply, H, M, ih] at he
      exact add_right_cancel he
  · intro h; rw [h]

end Bornemann.Profile.Wave
