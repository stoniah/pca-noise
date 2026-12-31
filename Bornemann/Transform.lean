import Bornemann.Laguerre

/-!
Connect the scalar elimination to the two-component pairing. The constant
in the conserved identity is twice the product of the two values at z = 0.
-/

noncomputable section

namespace Bornemann.Profile.Wave

open Finset Coordinate

variable {K : Type*} [Field K]

local infixl:70 " ⊙ " => prodS

def oneS : Series K
  | 0 => unit
  | _+1 => 0

theorem one_prod (x : Series K) : oneS ⊙ x = x := by
  funext n
  rw [prodS, sum_range_succ']
  simp [oneS, zero_left, unit_left]

theorem H_prod (x y : Series K) : H x ⊙ y = H (x ⊙ y) := by
  funext n
  cases n with
  | zero => simp [prodS, H, zero_left]
  | succ n =>
    rw [prodS, sum_range_succ', H, H, prodS]
    simp [H, zero_left]

theorem z_prod (x y : Series K) : z x ⊙ y = z (x ⊙ y) := by
  funext n i
  cases i with
  | zero => simp [prodS, sum_apply, z, conv, shift]
  | succ i =>
    simp only [prodS, z, shift, sum_apply]
    apply sum_congr rfl
    intro k _
    rw [conv, conv, sum_range_succ']
    simp [shift]

theorem Z_prod (x y : Series K) : Z x ⊙ y = Z (x ⊙ y) := by
  change z (z x) ⊙ y = z (z (x ⊙ y))
  rw [z_prod, z_prod]

theorem smul_prod (r : K) (x y : Series K) : (r • x) ⊙ y = r • (x ⊙ y) := by
  funext n i
  simp [prodS, conv, sum_apply, mul_sum, mul_assoc]

theorem neg_prod (x y : Series K) : (-x) ⊙ y = -(x ⊙ y) := by
  rw [Wave.swap, inner_neg, Wave.swap]

theorem sub_prod (x y z : Series K) : (x-y) ⊙ z = x ⊙ z - y ⊙ z := by
  rw [sub_eq_add_neg, outer_add, neg_prod, sub_eq_add_neg]

private theorem reflect_one : reflect (oneS : Series K) = oneS := by
  funext n i
  cases n <;> cases i <;> simp [reflect, oneS, unit]

private theorem reflect_H (x : Series K) : reflect (H x) = H (reflect x) := by
  funext n i
  cases n <;> simp [reflect, H]

private theorem reflect_Z (x : Series K) : reflect (Z x) = Z (reflect x) := by
  funext n i
  match i with
  | 0 | 1 | _+2 => simp [reflect, Z, shift, pow_succ]

private theorem reflect_smul (r : K) (x : Series K) : reflect (r • x) = r • reflect x := by
  funext n i
  simp [reflect, mul_left_comm]

private theorem reflect_neg (x : Series K) : reflect (-x) = -reflect x := by
  funext n i
  simp [reflect]

private theorem reflect_sub (x y : Series K) : reflect (x-y) = reflect x - reflect y := by
  funext n i
  simp [reflect, mul_sub]

def speedS (τ : K) : Series K := (2 : K) • H oneS - (2*τ^2) • H (H (Z oneS))

def diagS (τ : K) : Series K := oneS - (2*τ) • H (Z oneS) + Z (speedS τ)

theorem laguerre_even (τ : K) :
    EvenSpeed (speedS τ) (diagS τ) (-oneS) (-lower τ oneS) := by
  constructor
  · simp only [speedS, reflect_sub, reflect_smul, reflect_H, reflect_Z, reflect_one]
  · simp only [diagS, speedS, reflect_sub, reflect_add, reflect_smul,
      reflect_H, reflect_Z, reflect_one]
  · rw [reflect_neg, reflect_one]
  · simp only [lower, reflect_neg, reflect_sub, reflect_add, reflect_smul,
      reflect_H, reflect_Z, reflect_one]
  · simp [speedS, H]
  · simp [speedS, H, oneS]

theorem transfer_row (τ : K) (x : Series K) :
    speedS τ ⊙ dz x = diagS τ ⊙ x - transfer τ x := by
  simp only [diagS, speedS, transfer, M_eq, outer_add, sub_prod, smul_prod, Z_prod,
    H_prod, one_prod, Z_sub, H_sub, Z_smul, ZH]
  module

theorem lower_prod (τ : K) (x : Series K) : lower τ oneS ⊙ x = lower τ x := by
  simp only [lower, sub_prod, outer_add, smul_prod, H_prod, Z_prod, one_prod]

variable [CharZero K]

/-- Equivalence, including the direction from the reflected system back to
the scalar equation. The multiplier is imposed only on the scalar side. -/
theorem system_iff (τ : K) (x y : Series K) :
    System (speedS τ) (diagS τ) (-oneS) (-lower τ oneS) x y ↔
      dz x = sourceS τ x ∧ multiplier τ x y = 0 := by
  rw [System, transfer_row, transfer_row, neg_prod, one_prod, neg_prod, lower_prod,
      add_comm (-(lower τ x)), ← sub_eq_add_neg, ← sub_eq_add_neg, sub_right_inj,
      sub_right_inj]
  constructor
  · rintro ⟨he, he'⟩
    rw [← he] at he'
    have h := (scalar_square τ x).mpr he'
    exact ⟨h, (transfer_iff h y).mpr he.symm⟩
  · rintro ⟨h, h'⟩
    have e := (transfer_iff h y).mp h'
    exact ⟨e.symm, by rw [e, (scalar_square τ x).mp h]⟩

end Bornemann.Profile.Wave
