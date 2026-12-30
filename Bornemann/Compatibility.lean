import Bornemann.Border

/-!
Test the missing divisibilities in (7) without guessing the unknown D.
Generate rows by triangular division, even if a test will fail. Testing at
all positive orders is still necessary for an all-orders conclusion.
-/

noncomputable section

namespace Bornemann.Profile

open Finset

variable {K : Type*} [Field K]

def candidate (W : ℕ → Bi K) (v : ℕ → K) (q g : ℕ → Sym K) : ℕ → Bi K
  | 0 => 0
  | j+1 => divide (forcing W
      (fun i => if _h : i < j+1 then candidate W v q g i else 0) v q g j)
termination_by j => j

variable {W D T : ℕ → Bi K} {v : ℕ → K} {q g : ℕ → Sym K}

theorem forcing_ext (j : ℕ) (h : ∀ i, 0 < i → i ≤ j → D i = T i) :
    forcing W D v q g j = forcing W T v q g j := by
  rw [forcing, forcing]
  congr 1
  apply sum_congr rfl
  intro i hi
  have hi' := mem_range.mp hi
  rw [h (j-i) (by omega) (by omega)]

def residual (W : ℕ → Bi K) (v : ℕ → K) (q g : ℕ → Sym K) (j : ℕ) :=
  forcing W (candidate W v q g) v q g j

theorem candidate_step (j : ℕ) :
    candidate W v q g (j+1) = divide (residual W v q g j) := by
  rw [candidate, residual]
  apply congrArg divide
  apply forcing_ext
  intro i _ hi
  rw [dif_pos (by omega : i < j+1)]

/-- Bound on the numerator before the exact divisibility test. -/
theorem residual_bound (hw : Base W) (hq : ∀ i, Fits (2*i) (q i))
    (hg : ∀ i, Fits (2*i) (g i)) (j : ℕ) :
    Weight (2*(j+1)+1) (residual W v q g j) := by
  induction j using Nat.strong_induction_on with
  | h j ih =>
    rw [residual, forcing]
    apply ((flux_bound hq hg _).sub ((hw.bound _).scale _)).sub
    apply weight_sum
    intro i hi
    have hi' := mem_range.mp hi
    have e : j-i = j-i-1+1 := by omega
    rw [e, candidate_step]
    exact (((ih (j-i-1) (by omega)).divide_bound.act_bound (i+1)).weaken (by omega)).scale _

/-- At step j+1, the coefficient of z^k after v = -z must vanish.
Only the range 0 through 2(j+1)+1 is tested, inclusive. -/
def Passes (W : ℕ → Bi K) (v : ℕ → K) (q g : ℕ → Sym K) (j : ℕ) :=
  ∀ k ≤ 2*(j+1)+1, diagonal (residual W v q g j) k 0 = 0

theorem step_iff (hw : Base W) (hq : ∀ i, Fits (2*i) (q i))
    (hg : ∀ i, Fits (2*i) (g i)) (j : ℕ) :
    nabla (candidate W v q g (j+1)) = residual W v q g j ↔ Passes W v q g j := by
  constructor
  · intro h k _
    rw [← h]
    exact nabla_compatible _ k
  intro h
  rw [candidate_step]
  apply Compatible.recover
  intro k
  by_cases hk : k ≤ 2*(j+1)+1
  · exact h k hk
  exact (residual_bound hw hq hg j).diagonal_zero k 0 (by omega)

/-- A solution through order N must agree with the triangular construction
at every positive order ≤ N, with no hypothesis on its zeroth row. -/
theorem forced {N : ℕ} (h : ∀ j < N, nabla (D (j+1)) = forcing W D v q g j)
    (j : ℕ) (hj : 0 < j) (hn : j ≤ N) : D j = candidate W v q g j := by
  induction j using Nat.strong_induction_on with
  | h j ih =>
    cases j with
    | zero => omega
    | succ j =>
      rw [candidate_step, residual, ← divide_nabla (D (j+1)), h j (by omega)]
      apply congrArg divide
      exact forcing_ext j fun i hi hi' => ih i (by omega) hi (by omega)

theorem finite_iff (hw : Base W) (hq : ∀ i, Fits (2*i) (q i))
    (hg : ∀ i, Fits (2*i) (g i)) (N : ℕ) :
    (∃ D, ∀ j < N, nabla (D (j+1)) = forcing W D v q g j) ↔
      ∀ j < N, Passes W v q g j := by
  constructor
  · rintro ⟨D, h⟩ j hj
    apply (step_iff hw hq hg j).mp
    rw [← forced h (j+1) (by omega) (by omega), h j hj]
    exact forcing_ext j fun i hi hi' => forced h i hi (by omega)
  intro h
  exact ⟨candidate W v q g, fun j hj => (step_iff hw hq hg j).mpr (h j hj)⟩

theorem all_iff (hw : Base W) (hq : ∀ i, Fits (2*i) (q i))
    (hg : ∀ i, Fits (2*i) (g i)) :
    (∃ D, Pulled W D v q g) ↔ ∀ j, Passes W v q g j := by
  constructor
  · rintro ⟨D, h⟩ j
    exact (finite_iff hw hq hg (v := v) (j+1)).mp ⟨D, fun i _ => h i⟩ j (by omega)
  intro h
  exact ⟨candidate W v q g, fun j => (step_iff hw hq hg j).mpr (h j)⟩

/-- Given coefficient tests at every order and the two normalization
relations, construct a solution of (7) with its weight, skewness and border. -/
theorem checked_kernel [CharZero K] {Y : ℕ → Sym K} {b : ℕ → K}
    (hy : Airy b Y) {a c : ℕ → ℕ → K} {f : ℕ → Sym K}
    (tests : ∀ j, Passes variation v (dress a Y) (dress c Y) j)
    (hq : ∀ i, dress a Y i 0 = unit i) (hf : Multiplies v f (dress c Y)) :
    ∃ D, Pulled variation D v (dress a Y) (dress c Y) ∧
      ∀ j, 0 < j → Weight (2*j) (D j) ∧ Skew (D j) ∧ D j 0 = f j := by
  obtain ⟨D, h⟩ := (all_iff variation_base (hy.dress_bound a) (hy.dress_bound c)).mpr tests
  exact ⟨D, h, fun j hj => ⟨kernel_weight hy variation_base h j hj,
    h.skew variation_base j hj, h.border variation_base hq hf j hj⟩⟩

end Bornemann.Profile
