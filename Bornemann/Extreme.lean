import Bornemann.TurningSeries

/-!
Extreme coefficients of the transformed scalar equation (R) in turning-formal.md.
The top weight is taken after substitution on the actual canonical profiles.
-/

noncomputable section

namespace Bornemann.Profile.Taylor.Extreme

open Finset Coordinate Flow Wave

variable {K : Type*} [Field K] {b : ℕ} {f g : Rows K}

local infixl:70 " ⋆ " => conv

def edge (b : ℕ) (f : Rows K) (n : ℕ) : K := f n (2*n+b)

def Bounded (b : ℕ) (f : Rows K) : Prop := ∀ N, Within b N f

theorem Bounded.mult (h : Bounded b f) (a : Sym K) : Bounded b (mulX 0 a f) :=
  fun N => (h N).mult a

theorem Bounded.square (h : Bounded b f) (a : Sym K) : Bounded b (twice a f) :=
  fun N => (h N).square a

theorem Bounded.derivX (h : Bounded 0 f) : Bounded 1 (dx f) :=
  fun N => (h N).derivative

theorem edge_mult (h : Bounded b f) (a : Sym K) :
    edge b (mulX 0 a f) = a ⋆ edge b f := by
  funext n
  rw [edge, expand, sum_apply, conv]
  refine sum_congr rfl ?_
  intro i hi
  have hn := mem_range.mp hi
  change a i * powX (f (n-i)) (i+0) (2*n+b) = a i * f (n-i) (2*(n-i)+b)
  rw [Nat.add_zero, show 2*n+b = 2*(n-i)+b+2*i by omega,
    (h n (n-i) (by omega)).pow_top i]

theorem edge_twice (h : Bounded b f) (a : Sym K) :
    edge b (twice a f) = a ⋆ (a ⋆ edge b f) := by
  rw [twice, edge_mult (h.mult _), edge_mult h]

theorem edge_dx (f : Rows K) : edge 1 (dx f) = edge 0 f := by
  funext n
  simp [edge, dx, shift]

theorem edge_delay (h : Bounded b f) : edge b (H f) = 0 := by
  funext n
  cases n with
  | zero => rfl
  | succ n => exact h n n le_rfl _ (by omega)

theorem edge_lift (h : Bounded b f) {a : Sym K} (ha : a 0 = 1) :
    edge b (prodS (liftS a) f) = edge b f := by
  funext n
  rw [edge, lift_prod, sum_range_succ', ha, one_mul, Nat.sub_zero]
  rw [sum_eq_zero, zero_add]
  · rfl
  intro i hi
  have := mem_range.mp hi
  rw [h n (n-(i+1)) (by omega) (2*n+b) (by omega), mul_zero]

theorem edge_add (b : ℕ) (f g : Rows K) :
    edge b (f+g) = edge b f + edge b g := rfl

theorem edge_sub (b : ℕ) (f g : Rows K) :
    edge b (f-g) = edge b f - edge b g := rfl

theorem edge_smul (b : ℕ) (c : K) (f : Rows K) :
    edge b (c • f) = c • edge b f := rfl

/-- Differentiate z^(2n+2), then remove a power of h. -/
theorem edge_dz {r : Rows K} (e : dz f = H r) :
    (2 : K) • deriv K (edge 0 f) = edge 1 r := by
  funext n
  have q := congrFun (congrFun e (n+1)) (2*n+1)
  change (↑(2*n+1+1) : K) * f (n+1) (2*n+1+1) = r n (2*n+1) at q
  rw [edge, ← q, show 2*n+1+1 = 2*(n+1) by omega]
  simp only [Pi.smul_apply, deriv, smul_eq_mul, edge, Nat.add_zero, Nat.cast_mul,
    Nat.cast_ofNat, mul_assoc]

theorem edge_remainder {τ : K} {φ : Sym K} (h : Bounded 0 f) (d : Bounded 1 g) :
    edge 1 (remainder τ φ f g) =
      factor τ φ ⋆ (factor τ φ ⋆ (deriv K (jac φ) ⋆ edge 1 g)) -
      (2*τ) • (jac φ ⋆ (jac φ ⋆ (factor τ φ ⋆ edge 1 g))) := by
  have hs : Bounded 1 (twice (jac φ) f) := fun N => ((h N).square _).weaken
  rw [remainder, edge_sub, edge_smul, edge_delay hs, smul_zero, _root_.sub_zero, edge_sub,
    edge_smul, edge_twice (d.mult _), edge_twice (d.mult _), edge_mult d, edge_mult d]

variable [CharZero K] {τ : K} {φ : Sym K}

/-- The exact extreme-coefficient equation of (R), before cancellation. -/
theorem top_equation (t : Turning τ φ) (he : dz f = sourceS τ f) :
    let F := edge 0 (substitute φ f)
    let A := factor τ φ
    let J := jac φ
    let G := inverse J ⋆ F
    (2 : K) • deriv K F =
      inverse A ⋆ (inverse A ⋆
        (A ⋆ (A ⋆ (deriv K J ⋆ G)) - (2*τ) • (J ⋆ (J ⋆ (A ⋆ G))))) := by
  dsimp only
  have h : Bounded 0 (substitute φ f) := fun _ n _ => t.profile he n
  have d := h.derivX.mult (inverse (jac φ))
  have p : Bounded 1 (remainder τ φ (substitute φ f)
      (mulX 0 (inverse (jac φ)) (dx (substitute φ f)))) := fun N =>
    ((((d N).mult _).square _).sub ((((d N).mult _).square _).scale _)).sub
      (((h N).weaken.square _).delay.scale _)
  rw [edge_dz (t.solve he), edge_twice p, edge_remainder h d,
    edge_mult h.derivX, edge_dx]

end Bornemann.Profile.Taylor.Extreme
