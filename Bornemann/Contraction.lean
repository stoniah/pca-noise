import Bornemann.Modes

/-! Exterior contraction on arbitrary powers of a finite bivector.
See exterior-principal.md §4. -/

noncomputable section

namespace Bornemann.Neutral.Fock

open Exterior Finset Profile

def column (i : ℕ) (T : Bi ℚ) (b : ℕ) : Space :=
  ∑ j ∈ range (b+1), T i j • e j

theorem contract_pair (i j k : ℕ) (x : Space) :
    I i (e j * e k * x) =
      (if j = i then e k * x else 0) - (if k = i then e j * x else 0)
      + e j * e k * I i x := by
  rw [mul_assoc, mul_assoc]
  have h := EI j i (E k x)
  rw [eq_sub_of_add_eq' (EI k i x), map_sub] at h
  simp only [E_apply] at h
  rw [eq_sub_of_add_eq' h]
  rw [apply_ite (fun y => e j * y), mul_zero]
  abel

variable {T : Bi ℚ} {b i : ℕ}

theorem contract_biv (h : ∀ j k, T j k = -T k j) (hi : i ≤ b) (x : Space) :
    I i (biv e T b * x) = column i T b * x + biv e T b * I i x := by
  let a := range (b+1)
  have he : i ∈ a := mem_range.mpr (by omega)
  let f (j k : ℕ) := if j = i then if j < k then T i k • (e k * x) else 0 else 0
  let g (j k : ℕ) := if k = i then if j < k then T i j • (e j * x) else 0 else 0
  have hw (j k : ℕ) :
      I i ((if j < k then T j k • (e j * e k) else 0) * x) =
      (f j k + g j k) + (if j < k then T j k • (e j * e k) else 0) * I i x := by
    unfold f g
    by_cases hj : j = i
    · subst j
      by_cases hl : i < k
      · simp [hl, hl.ne', smul_mul_assoc, contract_pair, smul_add]
      · simp [hl]
    by_cases hk : k = i
    · subst k
      by_cases hl : j < i
      · simp only [if_pos hl, if_neg hj, if_true, smul_mul_assoc, map_smul,
          contract_pair, zero_sub, smul_add, smul_neg, zero_add]
        rw [← neg_smul, ← h]
      · simp [hl, hj]
    by_cases hl : j < k <;> simp [hl, hj, hk, smul_mul_assoc, contract_pair]
  simp only [biv, sum_mul, map_sum, hw, sum_add_distrib]
  congr 1
  rw [sum_comm (f := f)]
  simp only [f, g, sum_ite_eq', if_pos (show i ∈ range (b+1) from he)]
  rw [← sum_add_distrib, column, sum_mul]
  refine sum_congr rfl fun j _ => ?_
  rw [smul_mul_assoc]
  rcases lt_trichotomy i j with hl|rfl|hl
  · simp [hl, not_lt.mpr hl.le]
  · have hh : T i i = 0 := by linarith [h i i]
    simp [hh]
  · simp [hl, not_lt.mpr hl.le]

theorem column_comm (T : Bi ℚ) (b i : ℕ) :
    biv e T b * column i T b = column i T b * biv e T b := by
  simp only [column, mul_sum, sum_mul]
  refine sum_congr rfl fun j _ => ?_
  rw [mul_smul_comm, smul_mul_assoc]
  congr 1
  simp only [biv, mul_sum, sum_mul]
  refine sum_congr rfl fun k _ => sum_congr rfl fun l _ => ?_
  split
  · rw [smul_mul_assoc, mul_smul_comm, mul_assoc, eq_neg_of_add_eq_zero_left (swap l j),
      mul_neg, ← mul_assoc, eq_neg_of_add_eq_zero_left (swap k j), neg_mul, neg_neg, mul_assoc]
  · simp

theorem contract_pow (h : ∀ j k, T j k = -T k j) (hi : i ≤ b) (n : ℕ) :
    I i (biv e T b ^ (n+1)) =
      ((n : ℚ)+1) • (column i T b * biv e T b ^ n) := by
  induction n with
  | zero => rw [pow_succ', contract_biv h hi, pow_zero, I_one]; simp
  | succ n ih =>
    rw [pow_succ' _ (n+1), contract_biv h hi, ih, mul_smul_comm,
      ← mul_assoc, column_comm, mul_assoc, ← pow_succ', Nat.cast_succ]
    module

end Bornemann.Neutral.Fock
