import Bornemann.TaylorAlgebra

/-!
Turning equation (6) of edge-exterior.md after clearing units and removing
the factor x. Work with the unweighted substituted wave to avoid a square
root of the Jacobian. The resulting equation retains a first derivative.
-/

noncomputable section

namespace Bornemann.Profile.Taylor

open Finset Coordinate Flow Wave

variable {K : Type*} [Field K]

/-- 1 + c X φ(X). -/
def factor (c : K) (φ : Sym K) : Sym K
  | 0 => 1
  | n+1 => c * φ n

structure Turning (τ : K) (φ : Sym K) : Prop where
  start : φ 0 = 1
  equation : conv (conv (jac φ) (jac φ)) (conv φ (factor 1 φ)) =
    conv (factor τ φ) (factor τ φ)

theorem factor_apply (c : K) (φ : Sym K) (f : Rows K) :
    mulX 0 (factor c φ) f = f + c • H (mulX 1 φ f) := by
  funext n
  cases n with
  | zero => simp [expand, factor, H, power, powX]
  | succ n =>
    rw [expand, sum_range_succ', Pi.add_apply, Pi.smul_apply, H, expand, smul_sum,
      Nat.sub_zero, factor, one_smul, add_comm]
    congr 1
    apply sum_congr rfl
    intro i _
    rw [factor, Nat.succ_sub_succ_eq_sub, smul_smul, Nat.add_zero]

theorem unit_spatial (f : Rows K) : mulX 1 unit f = M f := by
  funext n
  rw [expand, sum_range_succ']
  simp [unit, M, power, powX]

theorem factor_unit (c : K) (f : Rows K) :
    mulX 0 (factor c unit) f = f + c • H (M f) := by
  rw [factor_apply, unit_spatial]

theorem mulX_sub (r : ℕ) (b : Sym K) (f g : Rows K) :
    mulX r b (f-g) = mulX r b f - mulX r b g := by
  funext n
  simp [expand, smul_sub, sum_sub_distrib]

theorem mulX_scale (r : ℕ) (b : Sym K) (c : K) (f : Rows K) :
    mulX r b (c • f) = c • mulX r b f := by
  funext n
  simp [expand, smul_sum, smul_comm (b _) c]

theorem mulX_inv {b : Sym K} (hb : b 0 = 1) (f : Rows K) :
    mulX 0 (inverse b) (mulX 0 b f) = f := by
  rw [compose, Coordinate.comm, invert hb, one]

theorem mulX_swap (r s : ℕ) (a b : Sym K) (f : Rows K) :
    mulX r a (mulX s b f) = mulX s b (mulX r a f) := by
  rw [compose, compose, Coordinate.comm, Nat.add_comm]

/-- The spatial product rule including the h factor on coefficients a(hx). -/
theorem space_zero (b : Sym K) (f : Rows K) :
    dx (mulX 0 b f) = mulX 0 b (dx f) + H (mulX 0 (deriv K b) f) := by
  have e (i : ℕ) (g : Sym K) :
      generator 0 (b (i+1) • power (i+1) g) =
      b (i+1) • power (i+1) (shift g) + deriv K b i • power i g := by
    rw [map_smul]
    funext j
    change b (i+1) * shift (powX g (i+1)) j =
      b (i+1) * powX (shift g) (i+1) j + _ * powX g i j
    rw [pow_shift, Nat.succ_sub_one, deriv, smul_eq_mul]
    ring
  funext n
  change generator 0 (mulX 0 b f n) = _
  cases n with
  | zero =>
    simp only [expand, Nat.zero_add, sum_range_one, map_smul, Pi.add_apply, H, add_zero]
    rfl
  | succ n =>
    simp only [expand, Nat.add_zero, map_sum, Pi.add_apply, H, dx]
    rw [sum_range_succ', sum_range_succ' (fun i => b i • power i (shift (f (n+1-i)))),
      map_smul]
    simp only [e, Nat.succ_sub_succ_eq_sub, sum_add_distrib]
    rw [add_right_comm]
    rfl

variable [CharZero K] {φ : Sym K} {τ : K}

theorem sub_factor (hp : φ 0 = 1) (c : K) (f : Rows K) :
    substitute φ (mulX 0 (factor c unit) f) = mulX 0 (factor c φ) (substitute φ f) := by
  rw [factor_unit, sub_add, sub_scale, sub_H, sub_M hp, factor_apply]

theorem second_chain (hp : φ 0 = 1) (f : Rows K) :
    Z (substitute φ f) =
    mulX 0 (jac φ) (mulX 0 (jac φ) (substitute φ (Z f))) +
    H (mulX 0 (deriv K (jac φ)) (substitute φ (z f))) := by
  change dx (dx (substitute φ f)) = _
  rw [chain_rule hp, space_zero, chain_rule hp]
  rfl

/-- Cleared scalar Laguerre equation in the original spatial variable. -/
theorem raw (τ : K) (f : Rows K) (he : dz f = sourceS τ f) :
    mulX 0 (factor τ unit) (mulX 0 (factor τ unit) (Z f)) =
      M (mulX 0 (factor 1 unit) f) - (2*τ) • H (mulX 0 (factor τ unit) (z f))
        - (τ^2/4) • H (H f) := by
  have mh (g : Rows K) : M (H g) = H (M g) := by
    rw [← unit_spatial, mulX_H, unit_spatial]
  have h : M f - Z f = -sourceS τ f := by rw [M_eq, he]; module
  simp only [sourceS, H_add, H_sub, H_smul] at h
  simp only [factor_unit, one_smul, M_add, M_smul, mh, H_add, H_smul]
  conv =>
    rhs
    lhs
    lhs
    lhs
    rw [sub_eq_iff_eq_add.mp h]
  module

omit [CharZero K] in
theorem Turning.leading (t : Turning τ φ) (F : Rows K) :
    mulX 0 (jac φ) (mulX 0 (jac φ) (mulX 1 φ (mulX 0 (factor 1 φ) F))) =
    mulX 0 (factor τ φ) (mulX 0 (factor τ φ) (M F)) := by
  simp only [← unit_spatial, compose, Nat.zero_add, Nat.add_zero]
  rw [← assoc, t.equation, ← assoc, Coordinate.comm _ unit, unit_left]

end Bornemann.Profile.Taylor
