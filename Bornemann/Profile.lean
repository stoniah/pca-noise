import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Field.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
Airy symbol calculation in edge-exterior.md §5, after the turning-point
substitution (6). A symbol is an arbitrary coefficient sequence. Finiteness
of each resulting row is proved from the recurrence.
-/

noncomputable section

namespace Bornemann.Profile

open Finset

abbrev Sym (K : Type*) := ℕ → K

variable {K : Type*} [Field K]

/-- With one other index of weight p held fixed. -/
def Fits (d : ℕ) (f : Sym K) (p : ℕ := 0) : Prop :=
  ∀ i, d < i + p → f i = 0

def shift (f : Sym K) : Sym K
  | 0 => 0
  | i+1 => f i

def diff (f : Sym K) (i : ℕ) : K := ((i : K)+1) * f (i+1)

/-- Multiplication by the spatial variable x acts by z² - ∂z. -/
def spatial (f : Sym K) (i : ℕ) : K := shift (shift f) i - diff f i

def powX (f : Sym K) : ℕ → Sym K
  | 0 => f
  | r+1 => spatial (powX f r)

def move (r : ℕ) (f : Sym K) := shift (powX f r)

variable {d p : ℕ} {f : Sym K}

theorem Fits.shift_bound (h : Fits d f p) : Fits (d+1) (shift f) p := by
  intro i hi
  cases i with
  | zero => rfl
  | succ i => exact h i (by omega)

theorem Fits.spatial_bound (h : Fits d f p) : Fits (d+2) (spatial f) p := by
  intro i hi
  rw [spatial, h.shift_bound.shift_bound i hi, diff, h (i+1) (by omega), mul_zero, sub_zero]

theorem Fits.pow_bound (h : Fits d f p) (r : ℕ) : Fits (d+2*r) (powX f r) p := by
  induction r with
  | zero => simpa [powX]
  | succ r ih =>
    rw [powX, show d+2*(r+1) = d+2*r+2 by omega]
    exact ih.spatial_bound

theorem Fits.move_bound (h : Fits d f p) (r : ℕ) :
    Fits (d+2*r+1) (move r f) p := (h.pow_bound r).shift_bound

/-- No cancellation is possible at the largest allowed degree. -/
theorem Fits.pow_top (h : Fits d f) (r : ℕ) : powX f r (d+2*r) = f d := by
  induction r with
  | zero => simp [powX]
  | succ r ih =>
    rw [powX, show d+2*(r+1) = d+2*r+2 by omega, spatial, diff,
      h.pow_bound r _ (by omega), mul_zero, sub_zero, shift, shift, ih]

/-- At h^(j+2), the source for ∂z Y is the convolution of b*(h x)
with the already computed rows, with x represented by the operator above. -/
def source (b : ℕ → K) (Y : ℕ → Sym K) (j i : ℕ) :=
  ∑ r ∈ range (j+1), b r * powX (Y (j-r)) r i

structure Airy (b : ℕ → K) (Y : ℕ → Sym K) : Prop where
  start : ∀ i, diff (Y 0) i = 0
  first : ∀ i, diff (Y 1) i = 0
  step : ∀ j i, diff (Y (j+2)) i = source b Y j i

variable [CharZero K] {b : ℕ → K} {Y : ℕ → Sym K}

private theorem index_ne (i : ℕ) : (i : K)+1 ≠ 0 := by
  exact_mod_cast Nat.succ_ne_zero i

private theorem from_diff (i : ℕ) (h : diff f i = 0) : f (i+1) = 0 :=
  (mul_eq_zero.mp h).resolve_left (index_ne i)

private theorem constant_bound (h : ∀ i, diff f i = 0) : Fits 0 f := by
  rintro (_|i) hi
  · omega
  · exact from_diff i (h i)

/-- The sharper bound max(2j-3,0) includes the two integration constants. -/
theorem Airy.bound (h : Airy b Y) (j : ℕ) : Fits (2*j-3) (Y j) := by
  induction j using Nat.strong_induction_on with
  | h j ih =>
    match j with
    | 0 => exact constant_bound h.start
    | 1 => exact constant_bound h.first
    | j+2 =>
      rintro (_|i) hi
      · omega
      apply from_diff
      rw [h.step, source]
      apply sum_eq_zero
      intro r hr
      have hr' := mem_range.mp hr
      rw [(ih (j-r) (by omega)).pow_bound r i (by omega), mul_zero]

/-- At order j+2 the extreme coefficient depends only on the jth
potential coefficient and the initial value. -/
theorem Airy.top (h : Airy b Y) (j : ℕ) :
    ((2*j : ℕ) + 1 : K) * Y (j+2) (2*j+1) = b j * Y 0 0 := by
  change diff (Y (j+2)) (2*j) = _
  rw [h.step, source, sum_eq_single_of_mem j (mem_range.mpr (by omega))]
  · rw [Nat.sub_self]
    have ht := (constant_bound h.start).pow_top j
    rw [zero_add] at ht
    rw [ht]
  intro r hr hne
  have hr' := mem_range.mp hr
  rw [(h.bound (j-r)).pow_bound r (2*j) (by omega), mul_zero]

/-- Multiplier of h^r is an arbitrary polynomial of degree at most r in x.
This includes the scalar shape series and the reciprocal Jacobian. -/
def dress (a : ℕ → ℕ → K) (Y : ℕ → Sym K) (j i : ℕ) :=
  ∑ r ∈ range (j+1), ∑ k ∈ range (r+1), a r k * powX (Y (j-r)) k i

theorem Airy.dress_bound (h : Airy b Y) (a : ℕ → ℕ → K) (j : ℕ) :
    Fits (2*j) (dress a Y j) := by
  intro i hi
  apply sum_eq_zero
  intro r hr
  apply sum_eq_zero
  intro k hk
  have hr' := mem_range.mp hr
  have hk' := mem_range.mp hk
  rw [(h.bound (j-r)).pow_bound k i (by omega), mul_zero]

theorem Airy.dress_top (h : Airy b Y) (a : ℕ → ℕ → K) (j : ℕ) :
    dress a Y j (2*j) = a j j * Y 0 0 := by
  rw [dress, sum_eq_single_of_mem j (mem_range.mpr (by omega))]
  · rw [sum_eq_single_of_mem j (mem_range.mpr (by omega)), Nat.sub_self]
    · have ht := (constant_bound h.start).pow_top j
      rw [zero_add] at ht
      rw [ht]
    intro k hk hne
    have hk' := mem_range.mp hk
    rw [Nat.sub_self, (constant_bound h.start).pow_bound k (2*j) (by omega), mul_zero]
  intro r hr hne
  apply sum_eq_zero
  intro k hk
  have hr' := mem_range.mp hr
  have hk' := mem_range.mp hk
  rw [(h.bound (j-r)).pow_bound k (2*j) (by omega), mul_zero]

/-- Integrate a coefficient row, specifying the one free constant. -/
def primitive (c : K) (f : Sym K) : Sym K
  | 0 => c
  | i+1 => f i / ((i : K)+1)

theorem primitive_diff (c : K) (i : ℕ) : diff (primitive c f) i = f i := by
  rw [diff, primitive, mul_div_cancel₀ _ (index_ne i)]

/-- Construct the profile for every source series and every sequence of
constants, including independently specified constants at orders 0 and 1. -/
def rows (b c : ℕ → K) : ℕ → Sym K
  | 0 => primitive (c 0) 0
  | 1 => primitive (c 1) 0
  | j+2 => primitive (c (j+2)) fun i =>
      ∑ r ∈ range (j+1), b r * powX (rows b c (j-r)) r i
termination_by j => j
decreasing_by omega

theorem rows_solve (b c : ℕ → K) : Airy b (rows b c) ∧ ∀ j, rows b c j 0 = c j := by
  constructor
  · constructor
    · intro i
      rw [rows, primitive_diff]
      rfl
    · intro i
      rw [rows, primitive_diff]
      rfl
    intro j i
    rw [rows, primitive_diff]
    rfl
  intro j
  match j with
  | 0 | 1 | _+2 => rw [rows, primitive]

theorem Airy.unique {T : ℕ → Sym K} (h : Airy b Y) (k : Airy b T)
    (hc : ∀ j, Y j 0 = T j 0) : Y = T := by
  funext j
  induction j using Nat.strong_induction_on with
  | h j ih =>
    funext i
    cases i with
    | zero => exact hc j
    | succ i =>
      apply mul_left_cancel₀ (index_ne (K := K) i)
      change diff (Y j) i = diff (T j) i
      match j with
      | 0 => rw [h.start, k.start]
      | 1 => rw [h.first, k.first]
      | j+2 =>
        rw [h.step, k.step, source, source]
        apply sum_congr rfl
        intro r _
        rw [ih (j-r) (by omega)]

theorem profile_exists_unique (b c : ℕ → K) :
    ∃! Y : ℕ → Sym K, Airy b Y ∧ ∀ j, Y j 0 = c j := by
  obtain ⟨h, hc⟩ := rows_solve b c
  exact ⟨rows b c, ⟨h, hc⟩, fun _ k => k.1.unique h fun j => (k.2 j).trans (hc j).symm⟩

end Bornemann.Profile
