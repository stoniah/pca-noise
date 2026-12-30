import Bornemann.Flow

/-!
For ψ(x)=x φ(hx), u=1/ψ' and ∂h ψ/ψ'=x² v(hx), derive the scalar
coefficient identity which transports spatial translation. No assumption
on the turning-point equation (6) other than φ(0)=1.
-/

noncomputable section

namespace Bornemann.Profile.Coordinate

open Finset Flow

variable {K : Type*} [Field K]

def conv (a b : ℕ → K) (n : ℕ) := ∑ i ∈ range (n+1), a i * b (n-i)

local infixl:70 " ⋆ " => conv

theorem comm (a b : ℕ → K) : a ⋆ b = b ⋆ a := by
  funext n
  rw [conv, conv, reverseSum]
  apply sum_congr rfl
  intro i hi
  rw [Nat.sub_sub_self (Nat.le_of_lt_succ (mem_range.mp hi)), mul_comm]

theorem assoc (a b c : ℕ → K) : (a ⋆ b) ⋆ c = a ⋆ (b ⋆ c) := by
  funext n
  simp only [conv, sum_mul, mul_sum, mul_assoc]
  rw [triangle n (fun i j => a i * (b j * c (n-i-j)))]
  apply sum_congr rfl
  intro m _
  apply sum_congr rfl
  intro i hi
  have := mem_range.mp hi
  rw [show n-i-(m-i) = n-m by omega]

theorem exchange (a b c : ℕ → K) : (a ⋆ b) ⋆ c = (a ⋆ c) ⋆ b := by
  rw [assoc, comm b, assoc]

theorem distribute (a b c : ℕ → K) : (a+b) ⋆ c = a ⋆ c + b ⋆ c := by
  funext n
  simp [conv, add_mul, sum_add_distrib]

theorem zero_left (a : ℕ → K) : (0 : ℕ → K) ⋆ a = 0 := by
  funext n
  simp [conv]

theorem unit_left (a : ℕ → K) : unit ⋆ a = a := by
  funext n
  rw [conv, sum_range_succ']
  simp [unit]

def inverse (a : ℕ → K) : ℕ → K
  | 0 => 1
  | n+1 => -∑ i ∈ range (n+1), a (i+1) *
      (if _h : n-i < n+1 then inverse a (n-i) else 0)
termination_by n => n

theorem invert {a : ℕ → K} (ha : a 0 = 1) : a ⋆ inverse a = unit := by
  funext n
  cases n with
  | zero => simp [conv, inverse, unit, ha]
  | succ n =>
    rw [conv, sum_range_succ', ha, one_mul, Nat.sub_zero, inverse, unit, ← sub_eq_add_neg,
      sub_eq_zero]
    apply sum_congr rfl
    intro i _
    rw [dif_pos (by omega : n-i < n+1), Nat.succ_sub_succ_eq_sub]

private def timesOp (a : ℕ → K) : Ops K K := fun i => a i • LinearMap.id

theorem derivative (a b : ℕ → K) :
    deriv K (a ⋆ b) = (deriv K a) ⋆ b + a ⋆ (deriv K b) := by
  have h : deriv K (timesOp a) = timesOp (deriv K a) := by
    funext n
    simp [deriv, timesOp, smul_smul]
  have e (x y : ℕ → K) : applyS (timesOp x) y = x ⋆ y := by
    funext n
    simp [applyS, conv, timesOp]
  simpa only [h, e] using product (timesOp a) b

/-- X∂X + k, the coefficient multiplier for a spatial factor x^k. -/
def euler (k : K) (a : ℕ → K) (n : ℕ) := ((n : K)+k)*a n

theorem euler_prod (k : K) (a b : ℕ → K) :
    euler k (a ⋆ b) = euler k a ⋆ b + a ⋆ euler 0 b := by
  funext n
  simp only [euler, conv, Pi.add_apply, mul_sum, ← sum_add_distrib]
  apply sum_congr rfl
  intro i hi
  rw [Nat.cast_sub (Nat.le_of_lt_succ (mem_range.mp hi))]
  ring

def jac (φ : ℕ → K) := euler 1 φ

def speed (φ : ℕ → K) := deriv K φ ⋆ inverse (jac φ)

theorem jac_deriv (φ : ℕ → K) : deriv K (jac φ) = euler 2 (deriv K φ) := by
  funext n
  simp [deriv, euler, jac]
  ring

theorem inverse_deriv {a : ℕ → K} (ha : a 0 = 1) :
    deriv K (inverse a) = -((deriv K a ⋆ inverse a) ⋆ inverse a) := by
  have hu : deriv K (unit : ℕ → K) = 0 := by
    funext n
    simp [deriv, unit]
  have h := derivative a (inverse a)
  rw [invert ha, hu] at h
  have e := congrArg (fun x => x ⋆ inverse a) h
  simp only [zero_left, distribute, exchange a (deriv K (inverse a)), invert ha, unit_left] at e
  exact eq_neg_of_add_eq_zero_right e.symm

/-- u' = v X u' - (X v' + 2v) u. The two mixed terms cancel. -/
theorem reciprocal {φ : ℕ → K} (h : φ 0 = 1) :
    deriv K (inverse (jac φ)) =
    speed φ ⋆ euler 0 (inverse (jac φ)) - euler 2 (speed φ) ⋆ inverse (jac φ) := by
  have hj : jac φ 0 = 1 := by simp [jac, euler, h]
  rw [inverse_deriv hj, jac_deriv, speed, euler_prod, distribute,
    exchange (deriv K φ) (euler 0 (inverse (jac φ))) (inverse (jac φ))]
  rw [add_comm, sub_add_cancel_left]

theorem speed_eq {φ : ℕ → K} (h : φ 0 = 1) : speed φ ⋆ jac φ = deriv K φ := by
  have hj : jac φ 0 = 1 := by simp [jac, euler, h]
  rw [speed, assoc, comm (inverse _), invert hj, comm, unit_left]

theorem velocity_law {φ : ℕ → K} (h : φ 0 = 1) (n : ℕ) :
    (↑(n+1) : K) * inverse (jac φ) (n+1) =
    ∑ i ∈ range (n+1), (speed φ i * inverse (jac φ) (n-i)) *
      ((↑(n-i) : K) - ↑(i+2)) := by
  have e := congrFun (reciprocal h) n
  simp only [deriv, smul_eq_mul, Pi.sub_apply, conv, ← sum_sub_distrib, euler] at e
  rw [e]
  apply sum_congr rfl
  intro i _
  push_cast
  ring

end Bornemann.Profile.Coordinate
