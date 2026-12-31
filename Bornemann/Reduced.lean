import Bornemann.Turning

/-! The exact transformed equation before integrating in the Airy symbol. -/

noncomputable section

namespace Bornemann.Profile.Taylor

open Coordinate Flow Wave

variable {K : Type*} [Field K]

def twice (b : Sym K) (f : Rows K) := mulX 0 b (mulX 0 b f)

theorem twice_eq (b : Sym K) (f : Rows K) :
    twice b f = mulX 0 (conv b b) f := by rw [twice, compose]

theorem twice_swap (a b : Sym K) (f : Rows K) : twice a (twice b f) = twice b (twice a f) := by
  simp only [twice_eq]
  rw [mulX_swap]

theorem twice_inv {a : Sym K} (ha : a 0 = 1) (f : Rows K) :
    twice (inverse a) (twice a f) = f := by
  rw [twice, twice, mulX_inv ha, mulX_inv ha]

/-- First derivative and lower order terms after removing the shared h.
The derivative argument is the substituted derivative, before multiplying by J. -/
def remainder (τ : K) (φ : Sym K) (F G : Rows K) :=
  twice (factor τ φ) (mulX 0 (deriv K (jac φ)) G) -
  (2*τ) • twice (jac φ) (mulX 0 (factor τ φ) G) -
  (τ^2/4) • H (twice (jac φ) F)

variable [CharZero K] {φ : Sym K} {τ : K}

theorem changed (hp : φ 0 = 1) {f : Rows K} (he : dz f = sourceS τ f) :
    twice (factor τ φ) (substitute φ (Z f)) =
      mulX 1 φ (mulX 0 (factor 1 φ) (substitute φ f)) -
        (2*τ) • H (mulX 0 (factor τ φ) (substitute φ (z f))) -
        (τ^2/4) • H (H (substitute φ f)) := by
  have h := congrArg (substitute φ) (raw τ f he)
  simpa only [sub_sub, sub_scale, sub_H, sub_factor hp, sub_M hp, twice] using h

/-- After (6), the only derivative left in the source is first order.
The coefficient of that derivative has a factor h. -/
theorem Turning.reduced (t : Turning τ φ) {f : Rows K} (he : dz f = sourceS τ f) :
    twice (factor τ φ) (dz (substitute φ f)) =
      H (remainder τ φ (substitute φ f) (substitute φ (z f))) := by
  have e : dz (substitute φ f) = Z (substitute φ f) - M (substitute φ f) := by
    rw [M_eq]; module
  have chain : Z (substitute φ f) = twice (jac φ) (substitute φ (Z f)) +
      H (mulX 0 (deriv K (jac φ)) (substitute φ (z f))) := second_chain t.start _
  have add (a : Sym K) (x y : Rows K) :
      twice a (x+y) = twice a x + twice a y := by simp only [twice_eq, mulX_add]
  have sub (a : Sym K) (x y : Rows K) :
      twice a (x-y) = twice a x - twice a y := by simp only [twice_eq, mulX_sub]
  rw [e, sub, chain, add, twice_swap, changed t.start he, sub, sub]
  have lead : twice (jac φ) (mulX 1 φ (mulX 0 (factor 1 φ) (substitute φ f))) =
      twice (factor τ φ) (M (substitute φ f)) := t.leading _
  rw [lead]
  simp only [twice_eq, mulX_H, mulX_scale, remainder, H_sub, H_smul]
  module

theorem Turning.solve (t : Turning τ φ) {f : Rows K} (he : dz f = sourceS τ f) :
    dz (substitute φ f) =
    H (twice (inverse (factor τ φ)) (remainder τ φ (substitute φ f)
      (mulX 0 (inverse (jac φ)) (dx (substitute φ f))))) := by
  have hj : jac φ 0 = 1 := by simp [jac, euler, t.start]
  have ha : factor τ φ 0 = 1 := rfl
  have e := congrArg (twice (inverse (factor τ φ))) (t.reduced he)
  rw [twice_inv ha] at e
  rw [chain_rule t.start, mulX_inv hj, e, twice_eq, mulX_H, twice_eq]
  rfl

end Bornemann.Profile.Taylor
