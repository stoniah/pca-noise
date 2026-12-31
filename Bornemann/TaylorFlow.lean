import Bornemann.Multiplier

/-!
The scalar pullback of a fixed profile satisfies the substitution ODE.
The derivative of the Jacobian cancels before any Taylor expansion.
-/

noncomputable section

namespace Bornemann.Profile.Taylor

open Finset Coordinate Flow

variable {K : Type*} [Field K]

def fixed (a : Sym K) : Rows K := fun n => if n = 0 then a else 0

def value (φ a : Sym K) := scalar φ (fixed a)

theorem fixed_dx (a : Sym K) : dx (fixed a) = fixed (shift a) := by
  funext n i
  cases n <;> cases i <;> simp [dx, fixed, shift]

theorem fixed_time (a : Sym K) : deriv K (fixed a) = 0 := by
  funext n
  simp [deriv, fixed]

theorem value_zero (φ a : Sym K) : value φ a 0 = a := by
  rw [value, scalar_eq, expand]
  simp [inverse, power, powX, pullback_zero, fixed]

theorem velocity (φ : Sym K) (f : Rows K) :
    applyS (drift generator φ) f = dx (mulX 2 (speed φ) f) := by
  funext n
  change _ = generator 0 (mulX 2 (speed φ) f n)
  simp only [applyS, drift, LinearMap.smul_apply, expand, map_sum, map_smul]
  rfl

variable [CharZero K] {φ : Sym K}

theorem evolve_zero (V : Ops K (Sym K)) : evolve V 0 = 0 := by
  have he : deriv K (0 : Rows K) = applyS V 0 := by
    funext n
    simp [deriv, applyS]
  exact (determined he).symm

theorem pulled_fixed (φ a : Sym K) :
    pullback generator φ (fixed a) = evolve (drift generator φ) a := by
  funext n
  rw [pullback, pull, sum_range_succ']
  simp [fixed, evolve_zero]

theorem value_dx (hp : φ 0 = 1) (a : Sym K) :
    dx (value φ a) = mulX 0 (jac φ) (value φ (shift a)) := by
  rw [value, dx_scalar hp, fixed_dx, value]

/-- ∂h a(ψ) = x² φ'(hx) a'(ψ) for the scalar obtained from density transport. -/
theorem value_time (hp : φ 0 = 1) (a : Sym K) :
    deriv K (value φ a) = mulX 2 (deriv K φ) (value φ (shift a)) := by
  have hj : jac φ 0 = 1 := by simp [jac, euler, hp]
  have h : deriv K (mulX 0 (jac φ) (value φ a)) =
      dx (mulX 2 (speed φ) (mulX 0 (jac φ) (value φ a))) := by
    rw [value, jacobian hp, pulled_fixed, evolves, velocity]
  rw [time, compose, speed_eq hp, space 1, value_dx hp, jac_deriv] at h
  have hu : mulX 0 (jac φ) (deriv K (value φ a)) =
      mulX 2 (deriv K φ) (mulX 0 (jac φ) (value φ (shift a))) := by
    rw [add_comm] at h
    simpa [one_add_one_eq_two] using h
  have e := congrArg (mulX 0 (inverse (jac φ))) hu
  simp only [compose, comm (inverse (jac φ)) (jac φ), invert hj, one] at e
  rw [← assoc, exchange, comm (inverse (jac φ)), invert hj, unit_left] at e
  simpa only [Nat.add_zero, Nat.zero_add, one] using e

/-- Each h-dependent input row is held fixed during its own pullback. -/
theorem collect (φ : Sym K) (f : Rows K) (n : ℕ) :
    scalar φ f n = ∑ j ∈ range (n+1), value φ (f j) (n-j) := by
  simp only [value, scalar_eq, pulled_fixed, expand]
  rw [pullback, pull_sum_aux]
where
  pull_sum_aux (V : Ops K (Sym K)) (c : Sym K) :
      (∑ i ∈ range (n+1), c i • power (i+0) (pull V f (n-i))) =
      ∑ j ∈ range (n+1), ∑ i ∈ range (n-j+1),
        c i • power (i+0) (evolve V (f j) (n-j-i)) := by
    simp only [pull, map_sum, smul_sum]
    rw [Flow.swap]
    apply sum_congr rfl
    intro j _
    apply sum_congr rfl
    intro i _
    rw [Nat.sub_right_comm]

end Bornemann.Profile.Taylor
