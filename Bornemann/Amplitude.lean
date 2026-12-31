import Bornemann.Extreme

/-!
Square-root identity in exterior-principal.md §3, using only coefficients.
No division by the shape, an edge coefficient, or a proposed square root.
-/

noncomputable section

namespace Bornemann.Profile.Taylor.Extreme

open Finset Coordinate Flow Wave

variable {K : Type*} [Field K] {A J P F : Sym K}

local infixl:70 " ⋆ " => conv

local instance : Std.Associative (conv (K := K)) := ⟨Coordinate.assoc⟩
local instance : Std.Commutative (conv (K := K)) := ⟨Coordinate.comm⟩

theorem rearrange (a b c : Sym K) : a ⋆ (b ⋆ c) = b ⋆ (a ⋆ c) := by
  rw [← assoc, Coordinate.comm a b, assoc]

theorem remove (ha : A 0 = 1) (x : Sym K) : A ⋆ (inverse A ⋆ x) = x := by
  rw [← assoc, invert ha, unit_left]

theorem remove' (ha : A 0 = 1) (x : Sym K) : inverse A ⋆ (A ⋆ x) = x := by
  rw [rearrange, remove ha]

theorem scale_left (c : K) (a b : Sym K) : (c • a) ⋆ b = c • (a ⋆ b) := by
  rw [Coordinate.comm, scale_conv, Coordinate.comm b]

theorem right_sub (a b c : Sym K) : a ⋆ (b-c) = a ⋆ b - a ⋆ c := by
  funext n
  simp [conv, mul_sub, sum_sub_distrib]

theorem neg_first (a b : Sym K) : (-a) ⋆ b = -(a ⋆ b) := by
  funext n
  simp [conv, sum_neg_distrib]

theorem factor_deriv (τ : K) (φ : Sym K) :
    deriv K (factor τ φ) = τ • jac φ := by
  funext n
  simp [deriv, factor, jac, euler]
  ring

/-- Absorb the two transport terms by differentiating A F. -/
theorem absorb {τ : K} (ha : A 0 = 1) (hj : J 0 = 1) (da : deriv K A = τ • J)
    (e : (2 : K) • deriv K F =
      inverse A ⋆ (inverse A ⋆
        (A ⋆ (A ⋆ (deriv K J ⋆ (inverse J ⋆ F))) -
          (2*τ) • (J ⋆ (J ⋆ (A ⋆ (inverse J ⋆ F))))))) :
    (2 : K) • deriv K (A ⋆ F) = deriv K J ⋆ (inverse J ⋆ (A ⋆ F)) := by
  have aux : inverse A ⋆ (J ⋆ (J ⋆ (A ⋆ (inverse J ⋆ F)))) = J ⋆ F := by
    rw [rearrange (inverse A) J, rearrange (inverse A) J,
      remove' ha, remove hj]
  rw [derivative, da, scale_left, smul_add, smul_smul, ← scale_conv (2 : K) A, e, remove ha,
    right_sub, remove' ha, scale_conv, aux, add_comm, sub_add_cancel, rearrange A (deriv K J),
    rearrange A (inverse J)]

theorem square_equation (h : (2 : K) • deriv K P = deriv K J ⋆ (inverse J ⋆ P)) :
    deriv K (P ⋆ P) = deriv K J ⋆ (inverse J ⋆ (P ⋆ P)) := by
  rw [derivative, Coordinate.comm P (deriv K P), ← two_smul K, ← scale_left, h,
    assoc, assoc]

theorem quotient_constant (hj : J 0 = 1)
    (h : deriv K F = deriv K J ⋆ (inverse J ⋆ F)) :
    deriv K (inverse J ⋆ F) = 0 := by
  rw [derivative, inverse_deriv hj, h, neg_first, neg_add_eq_zero]
  ac_rfl

variable [CharZero K]

theorem initial_one (h : deriv K F = 0) (e : F 0 = 1) : F = unit := by
  funext n
  cases n with
  | zero => exact e
  | succ n =>
    have d := congrFun h n
    change (↑(n+1) : K) * F (n+1) = 0 at d
    exact (mul_eq_zero.mp d).resolve_left (Nat.cast_ne_zero.mpr (Nat.succ_ne_zero n))

theorem square_root (hj : J 0 = 1) (hp : P 0 = 1)
    (h : (2 : K) • deriv K P = deriv K J ⋆ (inverse J ⋆ P)) : P ⋆ P = J := by
  have q := quotient_constant hj (square_equation h)
  have e := initial_one q (by simp [conv, inverse, hp])
  rw [← remove hj (P ⋆ P), e, Coordinate.comm, unit_left]

/-- The selected sign of the formal square root is unique. -/
theorem root_unique {Q : Sym K} (hp : P 0 = 1) (hq : Q 0 = 1)
    (hs : P ⋆ P = Q ⋆ Q) : P = Q := by
  funext n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    cases n with
    | zero => exact hp.trans hq.symm
    | succ n =>
      have e : Agree (n+1) P Q := ih
      have d := e.delta e hp hp
      rw [hs, sub_self, ← two_mul] at d
      exact sub_eq_zero.mp ((mul_eq_zero.mp d.symm).resolve_left two_ne_zero)

theorem scalar_start {τ : K} {φ : Sym K} (t : Turning τ φ) :
    edge 0 (substitute φ (primary τ)) 0 = 1 := by
  rw [← scalar_taylor t.start, edge, scalar]
  simp [pullback_zero, inverse, powX, primary, unit]

/-- The extreme scalar series has square J/A², including the initial value.
Its defining Airy rows are the canonical solution, not free input variables. -/
theorem primary_amplitude {τ : K} {φ : Sym K} (t : Turning τ φ) :
    let P := factor τ φ ⋆ edge 0 (substitute φ (primary τ))
    P 0 = 1 ∧ P ⋆ P = jac φ := by
  have hj : jac φ 0 = 1 := by simp [jac, euler, t.start]
  have ha : factor τ φ 0 = 1 := rfl
  have h := absorb ha hj (factor_deriv τ φ) (top_equation t (primary_solves τ))
  have p : (factor τ φ ⋆ edge 0 (substitute φ (primary τ))) 0 = 1 := by
    simp [conv, ha, scalar_start t]
  exact ⟨p, square_root hj p h⟩

end Bornemann.Profile.Taylor.Extreme
