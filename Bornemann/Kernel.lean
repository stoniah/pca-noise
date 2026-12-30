import Bornemann.Skew

/-!
Weight induction for the kernel after (7) of edge-exterior.md. The notation
unit and shift unit stands for the Airy symbols 1 and z. baseWave fixes
the numerator in (2), before the previous-order term is added.
-/

noncomputable section

namespace Bornemann.Profile

open Finset

variable {K : Type*} [Field K]

def unit : Sym K
  | 0 => 1
  | _+1 => 0

theorem unit_bound : Fits 0 (unit (K := K)) := by
  rintro (_|i) hi
  · omega
  · rfl

def baseWave (r : ℕ) : Bi K :=
  wedge (move r unit) (shift unit) + wedge unit (move r (shift unit))

def Base (W : ℕ → Bi K) :=
  ∀ r, nabla (W r) = baseWave r + (r : K) • W (r-1)

variable {W : ℕ → Bi K}

theorem baseWave_bound (r : ℕ) : Weight (2*r+2) (baseWave (K := K) r) := by
  have ha := unit_bound (K := K)
  exact ((wedge_bound (ha.move_bound r) ha.shift_bound).weaken (by omega)).add
    ((wedge_bound ha (ha.shift_bound.move_bound r)).weaken (by omega))

theorem Base.bound (h : Base W) (r : ℕ) : Weight (2*r+1) (W r) := by
  induction r with
  | zero =>
    apply Weight.lower
    rw [h, Nat.cast_zero, zero_smul, add_zero]
    exact baseWave_bound 0
  | succ r ih =>
    apply Weight.lower
    rw [h, Nat.succ_sub_one]
    exact (baseWave_bound _).add ((ih.weaken (by omega)).scale _)

theorem Base.unique {V : ℕ → Bi K} (h : Base W) (k : Base V) : W = V := by
  funext r
  induction r with
  | zero =>
    apply nabla_injective
    rw [h, k, Nat.cast_zero, zero_smul, zero_smul]
  | succ r ih =>
    apply nabla_injective
    rw [h, k, Nat.succ_sub_one, ih]

theorem Base.skew (h : Base W) (r : ℕ) : Skew (W r) := by
  induction r with
  | zero =>
    apply skew_lower
    rw [h, Nat.cast_zero, zero_smul, add_zero]
    intro i j
    simp only [baseWave, Pi.add_apply]
    rw [wedge_skew _ _ i j, wedge_skew unit _ i j]
    ring
  | succ r ih =>
    apply skew_lower
    rw [h, Nat.succ_sub_one]
    intro i j
    simp only [baseWave, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
    rw [wedge_skew _ _ i j, wedge_skew unit _ i j, ih i j]
    ring

/-- At the level of symbols [M,z] = -1. -/
theorem spatial_shift (f : Sym K) (i : ℕ) :
    spatial (shift f) i = shift (spatial f) i - f i := by
  cases i <;> simp [spatial, shift, diff]
  ring

private theorem spatial_sub_mul (a : K) (f g : Sym K) (i : ℕ) :
    spatial (fun j => f j - a * g j) i = spatial f i - a * spatial g i := by
  match i with
  | 0 | 1 | _+2 => simp [spatial, diff, shift]; ring

theorem pow_shift (f : Sym K) (r i : ℕ) :
    powX (shift f) r i = shift (powX f r) i - (r : K) * powX f (r-1) i := by
  induction r generalizing i with
  | zero => simp [powX]
  | succ r ih =>
    cases r with
    | zero => simp [powX, spatial_shift]
    | succ r =>
      rw [powX, Nat.succ_sub_one, funext ih, Nat.succ_sub_one, spatial_sub_mul, spatial_shift]
      change shift (powX f (r+1+1)) i - powX f (r+1) i -
        (↑(r+1) : K) * powX f (r+1) i = _
      push_cast
      ring

/-- The zero row controls the border in the augmented skew matrix. -/
theorem Base.border (h : Base W) (r i : ℕ) : W r 0 i = move r unit i := by
  induction r generalizing i with
  | zero =>
    have he := congrFun (congrFun (h 0) 0) (i+1)
    simpa [nabla, baseWave, wedge, move, shift, unit, powX] using he
  | succ r ih =>
    have he := congrFun (congrFun (h (r+1)) 0) (i+1)
    simp only [nabla, Nat.succ_sub_one, Pi.add_apply, Pi.smul_apply, smul_eq_mul,
      baseWave, wedge, ih, move, shift, unit, zero_add, zero_mul, one_mul, sub_zero] at he
    rw [pow_shift, Nat.succ_sub_one, sub_add_cancel] at he
    exact he

/-- The right hand side of (7). q and g are the symbols of the second
pulled density and the first pulled density divided by the Jacobian. -/
def flux (q g : ℕ → Sym K) (j : ℕ) : Bi K :=
  ∑ r ∈ range (j+1), wedge (q r) (shift (g (j-r)))

/-- Move every positive velocity order to the right. At order j+1 the
r=j+1 term acts on the undisturbed data, hence the separate W term. -/
def forcing (W D : ℕ → Bi K) (v : ℕ → K) (q g : ℕ → Sym K) (j : ℕ) : Bi K :=
  flux q g (j+1) - v (j+1) • W (j+1) -
    ∑ i ∈ range j, v (i+1) • act (i+1) (D (j-i))

def Pulled (W D : ℕ → Bi K) (v : ℕ → K) (q g : ℕ → Sym K) :=
  ∀ j, nabla (D (j+1)) = forcing W D v q g j

variable {D : ℕ → Bi K} {q g : ℕ → Sym K} {v : ℕ → K}

theorem flux_bound (hq : ∀ i, Fits (2*i) (q i)) (hg : ∀ i, Fits (2*i) (g i))
    (j : ℕ) : Weight (2*j+1) (flux q g j) := by
  apply weight_sum
  intro r hr
  have hr' := mem_range.mp hr
  exact (wedge_bound (hq r) (hg (j-r)).shift_bound).weaken (by omega)

/-- There is no assumption on D 0, which never occurs in the recurrence. -/
theorem Pulled.bound (h : Pulled W D v q g) (hw : Base W)
    (hq : ∀ i, Fits (2*i) (q i)) (hg : ∀ i, Fits (2*i) (g i)) (j : ℕ) (hj : 0 < j) :
    Weight (2*j) (D j) := by
  induction j using Nat.strong_induction_on with
  | h j ih =>
    cases j with
    | zero => omega
    | succ j =>
      apply Weight.lower
      rw [h, forcing]
      apply ((flux_bound hq hg _).sub ((hw.bound _).scale _)).sub
      apply weight_sum
      intro i hi
      have hi' := mem_range.mp hi
      exact (((ih (j-i) (by omega) (by omega)).act_bound (i+1)).weaken (by omega)).scale _

theorem Pulled.unique {T : ℕ → Bi K} (h : Pulled W D v q g) (k : Pulled W T v q g)
    (j : ℕ) (hj : 0 < j) : D j = T j := by
  induction j using Nat.strong_induction_on with
  | h j ih =>
    cases j with
    | zero => omega
    | succ j =>
      apply nabla_injective
      rw [h, k, forcing, forcing]
      congr 1
      apply sum_congr rfl
      intro i hi
      have hi' := mem_range.mp hi
      rw [ih (j-i) (by omega) (by omega)]

variable [CharZero K]

/-- Joint implication from the scalar potential and both exact symbol
recurrences. No bound on a profile or kernel is assumed. -/
theorem kernel_weight {Y : ℕ → Sym K} {b : ℕ → K}
    (hy : Airy b Y) (hw : Base W) {a c : ℕ → ℕ → K}
    (hd : Pulled W D v (dress a Y) (dress c Y)) (j : ℕ) (hj : 0 < j) :
    Weight (2*j) (D j) :=
  hd.bound hw (hy.dress_bound a) (hy.dress_bound c) j hj

end Bornemann.Profile
