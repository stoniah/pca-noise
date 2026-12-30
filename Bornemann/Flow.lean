import Bornemann.Density
import Mathlib.Algebra.Module.End

/-!
Ordinary formal series of linear operators. Along a time-dependent density
flow an operator satisfying U' = [V,U] is transported from its value at
time zero. Input rows can themselves depend on time.
-/

noncomputable section

namespace Bornemann.Profile.Flow

open Finset

variable {K E : Type*} [Field K] [AddCommGroup E] [Module K E]

theorem reverseSum (n : ℕ) (f : ℕ → E) :
    ∑ i ∈ range (n+1), f i = ∑ i ∈ range (n+1), f (n-i) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih, sum_range_succ' (fun i => f (n+1-i))]
    simp

/-- Split the same triangle into columns or diagonals. -/
theorem triangle (n : ℕ) (f : ℕ → ℕ → E) :
    ∑ i ∈ range (n+1), ∑ j ∈ range (n-i+1), f i j =
      ∑ m ∈ range (n+1), ∑ i ∈ range (m+1), f i (m-i) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, sum_range_succ (fun m => ∑ i ∈ range (m+1), f i (m-i)),
      sum_range_succ (fun i => f i (n+1-i)), ← ih, ← add_assoc, ← sum_add_distrib]
    congr 1
    · apply sum_congr rfl
      intro i hi
      have := mem_range.mp hi
      rw [show n+1-i = n-i+1 by omega, sum_range_succ]
    · simp

theorem swap (n : ℕ) (f : ℕ → ℕ → E) :
    ∑ i ∈ range (n+1), ∑ j ∈ range (n-i+1), f i j =
      ∑ j ∈ range (n+1), ∑ i ∈ range (n-j+1), f i j := by
  rw [triangle, triangle]
  apply sum_congr rfl
  intro m _
  rw [reverseSum]
  apply sum_congr rfl
  intro i hi
  rw [Nat.sub_sub_self (Nat.le_of_lt_succ (mem_range.mp hi))]

abbrev Ops (K E : Type*) [Field K] [AddCommGroup E] [Module K E] :=
  ℕ → Module.End K E

def applyS (A : Ops K E) (x : ℕ → E) (n : ℕ) :=
  ∑ i ∈ range (n+1), A i (x (n-i))

def deriv (K : Type*) [Field K] {F : Type*} [AddCommGroup F] [Module K F]
    (x : ℕ → F) (n : ℕ) := ((n+1 : ℕ) : K) • x (n+1)

theorem product (A : Ops K E) (x : ℕ → E) :
    deriv K (applyS A x) = applyS (deriv K A) x + applyS A (deriv K x) := by
  funext n
  let f (i : ℕ) := A i (x (n+1-i))
  have split : deriv K (applyS A x) n =
      (∑ i ∈ range (n+1+1), (i : K) • f i) +
      (∑ i ∈ range (n+1+1), (↑(n+1-i) : K) • f i) := by
    rw [deriv, applyS, smul_sum, ← sum_add_distrib]
    apply sum_congr rfl
    intro i hi
    have := mem_range.mp hi
    rw [← add_smul, ← Nat.cast_add, Nat.add_sub_of_le (by omega)]
  rw [split, sum_range_succ', sum_range_succ (fun i => (↑(n+1-i) : K) • f i)]
  simp only [Nat.cast_zero, Nat.sub_self, zero_smul, add_zero, Pi.add_apply, applyS]
  congr 1
  · apply sum_congr rfl
    intro i _
    simp [deriv, f]
  · apply sum_congr rfl
    intro i hi
    have := mem_range.mp hi
    simp only [f, show n+1-i = n-i+1 by omega, deriv, map_smul]

def bracket (V U : Ops K E) (n : ℕ) : Module.End K E :=
  ∑ i ∈ range (n+1), (V i * U (n-i) - U (n-i) * V i)

theorem bracket_apply (V U : Ops K E) (x : ℕ → E) :
    applyS (bracket V U) x = applyS V (applyS U x) - applyS U (applyS V x) := by
  funext n
  simp only [applyS, bracket, LinearMap.sum_apply, LinearMap.sub_apply,
    Module.End.mul_apply, Pi.sub_apply, map_sum, sum_sub_distrib]
  rw [swap n (fun j i => U j (V i (x (n-j-i))))]
  rw [triangle n (fun i j => V i (U j (x (n-i-j)))),
      triangle n (fun i j => U j (V i (x (n-j-i))))]
  congr 1 <;> apply sum_congr rfl <;> intro m hm <;> apply sum_congr rfl <;>
    intro i hi <;> have := mem_range.mp hi <;>
    simp only [show n-i-(m-i) = n-m by omega, show n-(m-i)-i = n-m by omega]

variable [CharZero K]

def evolve (V : Ops K E) (a : E) : ℕ → E
  | 0 => a
  | n+1 => ((↑(n+1) : K)⁻¹) •
      ∑ i ∈ range (n+1), V i (if _h : n-i < n+1 then evolve V a (n-i) else 0)
termination_by n => n

theorem evolves (V : Ops K E) (a : E) : deriv K (evolve V a) = applyS V (evolve V a) := by
  funext n
  rw [deriv, evolve, smul_smul, mul_inv_cancel₀ (Nat.cast_ne_zero.mpr (by omega)), one_smul,
    applyS]
  apply sum_congr rfl
  intro i _
  rw [dif_pos (by omega : n-i < n+1)]

theorem determined {V : Ops K E} {x : ℕ → E} (h : deriv K x = applyS V x) :
    x = evolve V (x 0) := by
  funext n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    cases n with
    | zero => rw [evolve]
    | succ n =>
      have he := congrFun h n
      rw [deriv, applyS] at he
      rw [evolve]
      conv => lhs; rw [← inv_smul_smul₀ (Nat.cast_ne_zero.mpr (Nat.succ_ne_zero n) :
        (↑(n+1) : K) ≠ 0) (x (n+1)), he]
      congr 1
      apply sum_congr rfl
      intro i _
      rw [dif_pos (by omega : n-i < n+1), ih (n-i) (by omega)]

/-- Transport the translation of one fixed input, without dividing a symbol. -/
theorem transport {V U : Ops K E} (h : deriv K U = bracket V U) (a : E) :
    applyS U (evolve V a) = evolve V (U 0 a) := by
  have he : deriv K (applyS U (evolve V a)) = applyS V (applyS U (evolve V a)) := by
    rw [product, h, bracket_apply, evolves, sub_add_cancel]
  rw [determined he]
  simp [applyS, evolve]

/-- Pull back each original coefficient separately, then collect like powers. -/
def pull (V : Ops K E) (x : ℕ → E) (n : ℕ) :=
  ∑ j ∈ range (n+1), evolve V (x j) (n-j)

theorem intertwine {V U : Ops K E} (h : deriv K U = bracket V U) (x : ℕ → E) :
    applyS U (pull V x) = pull V (fun j => U 0 (x j)) := by
  funext n
  simp only [applyS, pull, map_sum]
  rw [swap]
  apply sum_congr rfl
  intro j _
  rw [← transport h, applyS]
  apply sum_congr rfl
  intro i _
  rw [Nat.sub_right_comm]

end Bornemann.Profile.Flow
