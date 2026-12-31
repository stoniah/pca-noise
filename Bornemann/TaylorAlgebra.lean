import Bornemann.Taylor
import Bornemann.WaveDegree

/-! Linearity over the parameter and substitution of the spatial variable. -/

noncomputable section

namespace Bornemann.Profile.Taylor

open Finset Coordinate Flow Wave

variable {K : Type*} [Field K]

def jetOp (k : ℕ) : Module.End K (Sym K) where
  toFun a := jet a k
  map_add' a b := by
    change jet (a+b) k = jet a k + jet b k
    induction k generalizing a b with
    | zero => rfl
    | succ k ih =>
      rw [jet, jet, jet, show shift (a+b) = shift a + shift b from
        map_add (generator 0) _ _, ih]
  map_smul' c a := by
    change jet (c • a) k = c • jet a k
    induction k generalizing a with
    | zero => rfl
    | succ k ih =>
      rw [jet, jet, show shift (c • a) = c • shift a from map_smul (generator 0) _ _, ih]

def row (φ : Sym K) (m : ℕ) : Module.End K (Sym K) :=
  ∑ k ∈ range (m+1), divided φ k m • (power (m+k) * jetOp k)

theorem sub_row (φ : Sym K) (f : Rows K) (n : ℕ) :
    substitute φ f n = ∑ j ∈ range (n+1), row φ (n-j) (f j) := by
  simp only [substitute, row, LinearMap.sum_apply, LinearMap.smul_apply, Module.End.mul_apply]
  rfl

theorem sub_add (φ : Sym K) (f g : Rows K) :
    substitute φ (f + g) = substitute φ f + substitute φ g := by
  funext n
  simp [sub_row, sum_add_distrib]

theorem sub_sub (φ : Sym K) (f g : Rows K) :
    substitute φ (f - g) = substitute φ f - substitute φ g := by
  funext n
  simp [sub_row, sum_sub_distrib]

theorem sub_scale (φ : Sym K) (c : K) (f : Rows K) :
    substitute φ (c • f) = c • substitute φ f := by
  funext n
  simp [sub_row, smul_sum]

theorem sub_zero (φ : Sym K) : substitute φ 0 = 0 := by
  funext n
  simp [sub_row]

theorem sub_H (φ : Sym K) (f : Rows K) :
    substitute φ (H f) = H (substitute φ f) := by
  funext n
  cases n with
  | zero => simp [sub_row, H]
  | succ n => simp [sub_row, H, sum_range_succ']

theorem sub_lift (φ a : Sym K) (f : Rows K) :
    substitute φ (prodS (liftS a) f) = prodS (liftS a) (substitute φ f) := by
  have e (b : Rows K) (n : ℕ) :
      prodS (liftS a) b n = ∑ i ∈ range (n+1), a i • b (n-i) := by
    funext j
    simp [lift_prod, sum_apply]
  funext n
  simp only [sub_row, e, map_sum, map_smul, smul_sum]
  rw [triangle n (fun i j => a i • row φ (n-i-j) (f j))]
  apply sum_congr rfl
  intro j _
  apply sum_congr rfl
  intro i hi
  have := mem_range.mp hi
  rw [show n-i-(j-i) = n-j by omega]

theorem mulX_H (r : ℕ) (b : Sym K) (f : Rows K) :
    mulX r b (H f) = H (mulX r b f) := by
  funext n
  cases n with
  | zero => simp [expand, H]
  | succ n =>
    rw [H, expand, expand, sum_range_succ, Nat.sub_self, H, map_zero, smul_zero, add_zero]
    apply sum_congr rfl
    intro i hi
    have := mem_range.mp hi
    rw [show n+1-i = n-i+1 by omega, H]

variable [CharZero K] {φ : Sym K}

theorem row_value (hp : φ 0 = 1) (a : Sym K) (n : ℕ) :
    value φ a n = row φ n a := by
  rw [value, scalar_taylor hp, sub_row, sum_range_succ']
  simp [fixed]

/-- Covariance under multiplication by x, first for a fixed input. -/
theorem value_M (hp : φ 0 = 1) (a : Sym K) (n : ℕ) :
    value φ (spatial a) n = mulX 1 φ (value φ a) n := by
  induction n using Nat.strong_induction_on generalizing a with
  | h n ih =>
    cases n with
    | zero => simp [value_zero, expand, hp, power, powX]
    | succ n =>
      have e : deriv K (value φ (spatial a)) n = deriv K (mulX 1 φ (value φ a)) n := by
        have hshift : shift (spatial a) = spatial (shift a) + a := by
          funext i
          simp [spatial_shift]
        have eadd (b c : Sym K) : value φ (b+c) = value φ b + value φ c := by
          funext j
          simp only [Pi.add_apply, row_value hp, map_add]
        have hh : mulX 1 φ (mulX 2 (deriv K φ) (value φ (shift a))) =
            mulX 2 (deriv K φ) (mulX 1 φ (value φ (shift a))) := by
          rw [compose, compose, Coordinate.comm]
        rw [value_time hp, hshift, eadd, mulX_add, time, value_time hp, hh]
        rw [add_comm]
        simp only [Pi.add_apply]
        congr 1
        rw [expand, expand]
        apply sum_congr rfl
        intro i _
        rw [ih (n-i) (by omega)]
      rw [deriv, deriv] at e
      exact (smul_right_injective _ (Nat.cast_ne_zero.mpr (Nat.succ_ne_zero n) :
        (↑(n+1) : K) ≠ 0)) e

theorem sub_M (hp : φ 0 = 1) (f : Rows K) :
    substitute φ (M f) = mulX 1 φ (substitute φ f) := by
  funext n
  rw [sub_row, expand]
  simp only [sub_row, map_sum, smul_sum]
  rw [Flow.swap]
  apply sum_congr rfl
  intro j _
  rw [← row_value hp, M, value_M hp, expand]
  apply sum_congr rfl
  intro i _
  rw [Nat.sub_right_comm, row_value hp]

end Bornemann.Profile.Taylor
