import Bornemann.Transform

/-!
Canonical solution of the scalar symbol recursion in wave-symbol.md §4
with no positive-order integration constants. No analytic existence claim.
-/

noncomputable section

namespace Bornemann.Profile.Wave

open Coordinate Flow Finset

variable {K : Type*} [Field K]

def integrate (v : Sym K) : Sym K
  | 0 => 0
  | i+1 => v i / (↑(i+1) : K)

def first (τ : K) (u : Sym K) :=
  spatial (spatial u) - (2*τ) • spatial (shift (shift u)) - (2*τ) • shift u

def second (τ : K) (v : Sym K) :=
  τ^2 • (spatial (spatial (shift (shift v))) + (2 : K) • spatial (shift v) + (1/4 : K) • v)

def primary (τ : K) : Series K
  | 0 => unit
  | 1 => integrate (first τ unit)
  | n+2 => integrate (first τ (primary τ (n+1)) - second τ (primary τ n))

theorem source_zero (τ : K) (x : Series K) : sourceS τ x 0 = 0 := by
  simp [sourceS, H]

theorem source_one (τ : K) (x : Series K) : sourceS τ x 1 = first τ (x 0) := by
  simp [sourceS, first, H, M, Z, z]

theorem source_succ (τ : K) (x : Series K) (n : ℕ) :
    sourceS τ x (n+2) = first τ (x (n+1)) - second τ (x n) := by
  rfl

theorem primary_constant (τ : K) : atZero (primary τ) = unit := by
  funext n
  match n with
  | 0 | 1 | _+2 => simp [atZero, primary, integrate, unit]

variable [CharZero K]

theorem integrate_deriv (v : Sym K) : deriv K (integrate v) = v := by
  funext i
  rw [deriv, integrate, smul_eq_mul, mul_div_cancel₀ _ (Nat.cast_ne_zero.mpr (by omega))]

theorem primary_solves (τ : K) : dz (primary τ) = sourceS τ (primary τ) := by
  funext n
  rw [dz]
  match n with
  | 0 =>
    rw [source_zero, primary]
    funext j
    simp [deriv, unit]
  | 1 => rw [source_one, primary, primary, integrate_deriv]
  | n+2 => rw [source_succ, primary, integrate_deriv]

private theorem determined {x y : Sym K} (h : x 0 = y 0) (e : deriv K x = deriv K y) :
    x = y := by
  funext i
  cases i with
  | zero => exact h
  | succ i =>
    have he := congrFun e i
    simp only [deriv, smul_eq_mul] at he
    exact mul_left_cancel₀ (Nat.cast_ne_zero.mpr (by omega)) he

/-- Two series with the same z-constant series obeying the scalar
equation coincide. No prior degree bound is needed. -/
theorem scalar_unique {τ : K} {x y : Series K} (hx : dz x = sourceS τ x)
    (hy : dz y = sourceS τ y) (hc : atZero x = atZero y) : x = y := by
  funext n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    apply Wave.determined (congrFun hc n)
    change dz x n = dz y n
    rw [hx, hy]
    match n with
    | 0 => rw [source_zero, source_zero]
    | 1 => rw [source_one, source_one, ih 0 (by omega)]
    | n+2 => rw [source_succ, source_succ, ih n (by omega), ih (n+1) (by omega)]

end Bornemann.Profile.Wave
