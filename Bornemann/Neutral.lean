import Mathlib.Algebra.Module.End
import Mathlib.Data.Int.Interval
import Mathlib.Tactic.Module
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Intervals

/-!
Neutral fermions for edge-exterior.md §4. Use the full integer line and
stabilize on each vector. No projection onto a top weight is made.
-/

noncomputable section

namespace Bornemann.Neutral

open Finset

def sign (i : ℤ) : ℚ := if i % 2 = 0 then -1 else 1

theorem sign_neg (i : ℤ) : sign (-i) = sign i := by
  unfold sign
  split_ifs <;> first | rfl | omega

theorem sign_shift {m : ℤ} (hm : Odd m) (i : ℤ) : sign (i - m) = -sign i := by
  rw [Int.odd_iff] at hm
  unfold sign
  split_ifs <;> first | omega | norm_num

theorem sign_sq (i : ℤ) : sign i * sign i = 1 := by
  unfold sign
  split <;> norm_num

variable {V : Type*} [AddCommGroup V] [Module ℚ V]

/-- Local annihilation is vector by vector, with no global lower cutoff. -/
structure System (V : Type*) [AddCommGroup V] [Module ℚ V] where
  ψ : ℤ → Module.End ℚ V
  car : ∀ i j x, ψ i (ψ j x) + ψ j (ψ i x) =
    if i + j = 0 then (sign i / 2) • x else 0
  finite : ∀ x, ∃ L : ℤ, ∀ i ≤ L, ψ i x = 0

namespace System

variable (S : System V)

def term (m j : ℤ) : Module.End ℚ V :=
  sign j • (S.ψ (m+j) * S.ψ (-j))

theorem term_apply (m j : ℤ) (x : V) :
    S.term m j x = sign j • S.ψ (m+j) (S.ψ (-j) x) := rfl

/-- The extra diagonal when m = 0 supplies the central term. -/
theorem tails (m : ℤ) (x : V) : ∃ L : ℤ,
    (∀ j ≤ -L, S.term m j x = if m = 0 then (1/2 : ℚ) • x else 0) ∧
    (∀ j ≥ L, S.term m j x = 0) := by
  obtain ⟨k, hk⟩ := S.finite x
  refine ⟨max (-k) (m-k), ?_, ?_⟩
  · intro j hj
    have h := S.car (m+j) (-j) x
    rw [hk _ (by omega : m+j ≤ k), map_zero, add_zero, show m+j+ -j = m by omega] at h
    rw [term_apply, h]
    by_cases hm : m = 0
    · subst m
      simp only [if_true, zero_add, ← mul_smul, ← mul_div_assoc, sign_sq]
    · simp [hm]
  · intro j hj
    rw [term_apply, hk _ (by omega : -j ≤ k), map_zero, smul_zero]

def cut (m n : ℤ) : Module.End ℚ V := ∑ j ∈ Ico (-n) n, S.term m j

theorem stable {m : ℤ} (hm : Odd m) (x : V) :
    ∃ v : V, ∃ L : ℤ, ∀ n ≥ L, S.cut m n x = v := by
  obtain ⟨L, hl, hr⟩ := S.tails m x
  refine ⟨S.cut m L x, L, fun n hn => ?_⟩
  simp only [cut, LinearMap.sum_apply]
  symm
  refine sum_subset (fun j hj => ?_) (fun j _ hj => ?_)
  · simp only [mem_Ico] at *
    omega
  · rw [mem_Ico] at hj
    by_cases h : L ≤ j
    · exact hr _ h
    · have h0 : m ≠ 0 := by rw [Int.odd_iff] at hm; omega
      rw [hl _ (by omega), if_neg h0]

def value (m : ℤ) (hm : Odd m) (x : V) : V := (S.stable hm x).choose

theorem value_spec (m : ℤ) (hm : Odd m) (x : V) :
    ∃ L : ℤ, ∀ n ≥ L, S.cut m n x = S.value m hm x :=
  (S.stable hm x).choose_spec

def mode (m : ℤ) (hm : Odd m) : Module.End ℚ V where
  toFun := S.value m hm
  map_add' x y := by
    obtain ⟨a, ha⟩ := S.value_spec m hm x
    obtain ⟨b, hb⟩ := S.value_spec m hm y
    obtain ⟨c, hc⟩ := S.value_spec m hm (x+y)
    let n := max a (max b c)
    rw [← ha n (by unfold n; omega), ← hb n (by unfold n; omega),
      ← hc n (by unfold n; omega), map_add]
  map_smul' t x := by
    obtain ⟨a, ha⟩ := S.value_spec m hm x
    obtain ⟨b, hb⟩ := S.value_spec m hm (t • x)
    rw [← ha (max a b) (le_max_left _ _), ← hb (max a b) (le_max_right _ _),
      map_smul, RingHom.id_apply]

theorem mode_spec (m : ℤ) (hm : Odd m) (x : V) :
    ∃ L : ℤ, ∀ n ≥ L, S.cut m n x = S.mode m hm x :=
  S.value_spec m hm x

theorem term_comm {m : ℤ} (hm : Odd m) (i j : ℤ) (z : Module.End ℚ V)
    (hz : ∀ l y, z (S.ψ l y) + S.ψ l (z y) =
      if i+l = 0 then (sign i / 2) • y else 0) (x : V) :
    S.term m j (z x) - z (S.term m j x) =
    (if j = i then (1/2 : ℚ) • S.ψ (m+i) x else 0) +
    (if j = -i-m then (1/2 : ℚ) • S.ψ (m+i) x else 0) := by
  rw [term_apply, term_apply, map_smul, ← smul_sub]
  have h : S.ψ (m+j) (S.ψ (-j) (z x)) - z (S.ψ (m+j) (S.ψ (-j) x)) =
      S.ψ (m+j) (z (S.ψ (-j) x) + S.ψ (-j) (z x)) -
      (z (S.ψ (m+j) (S.ψ (-j) x)) + S.ψ (m+j) (z (S.ψ (-j) x))) := by
    rw [map_add]
    abel
  rw [h, hz (-j), hz (m+j), smul_sub, sub_eq_add_neg]
  congr 1
  · simp only [show i+ -j = 0 ↔ j = i by omega]
    split
    · subst j
      rw [map_smul, ← mul_smul, ← mul_div_assoc, sign_sq]
    · simp
  · simp only [show i+(m+j) = 0 ↔ j = -i-m by omega]
    split
    · subst j
      rw [show -(-i-m) = m+i by omega, sign_shift hm, sign_neg,
        ← mul_smul, ← mul_div_assoc, neg_mul, sign_sq, neg_div, neg_smul, neg_neg]
    · simp

/-- Both signs of the odd shift, including crossings and hits at zero. -/
theorem shift_of (m : ℤ) (hm : Odd m) (i : ℤ) (z : Module.End ℚ V)
    (hz : ∀ l y, z (S.ψ l y) + S.ψ l (z y) =
      if i+l = 0 then (sign i / 2) • y else 0) (x : V) :
    S.mode m hm (z x) - z (S.mode m hm x) = S.ψ (m+i) x := by
  obtain ⟨a, ha⟩ := S.mode_spec m hm x
  obtain ⟨b, hb⟩ := S.mode_spec m hm (z x)
  let n := max a (max b (max (max i (-i)) (max (-i-m) (i+m)) + 1))
  have hi : i ∈ Ico (-n) n := by rw [mem_Ico]; unfold n; omega
  have hj : -i-m ∈ Ico (-n) n := by rw [mem_Ico]; unfold n; omega
  rw [← hb n (by unfold n; omega), ← ha n (by unfold n; omega)]
  simp only [cut, LinearMap.sum_apply, map_sum, ← sum_sub_distrib, term_comm S hm i _ z hz,
    sum_add_distrib, sum_ite_eq', if_pos hi, if_pos hj]
  module

theorem shift (m : ℤ) (hm : Odd m) (i : ℤ) (x : V) :
    S.mode m hm (S.ψ i x) - S.ψ i (S.mode m hm x) = S.ψ (m+i) x :=
  S.shift_of m hm i (S.ψ i) (S.car i) x

theorem shift_apply (m : ℤ) (hm : Odd m) (i : ℤ) (x : V) :
    S.mode m hm (S.ψ i x) = S.ψ (m+i) x + S.ψ i (S.mode m hm x) :=
  sub_eq_iff_eq_add.mp (S.shift m hm i x)

theorem difference (m : ℤ) (hm : Odd m) (t j : ℤ) (x : V) :
    S.term t j (S.mode m hm x) - S.mode m hm (S.term t j x) =
    S.term (t+m) (j-m) x - S.term (t+m) j x := by
  simp only [term_apply, map_smul, shift_apply, map_add, sign_shift hm,
    show t+m+(j-m) = t+j by omega, show -(j-m) = m+ -j by omega,
    show m+(t+j) = t+m+j by omega, neg_smul, smul_add]
  abel

omit [Module ℚ V] in
private theorem join (f : ℤ → V) {a b c : ℤ} (hab : a ≤ b) (hbc : b ≤ c) :
    (∑ j ∈ Ico a c, f j) = (∑ j ∈ Ico a b, f j) + ∑ j ∈ Ico b c, f j := by
  rw [← Ico_union_Ico_eq_Ico hab hbc, sum_union (Ico_disjoint_Ico_consecutive _ _ _)]

/-- A translated window adds its left boundary and loses its right boundary. -/
theorem ends (f : ℤ → V) (w : V) {L n m : ℤ} (hm : 0 ≤ m) (hn : m ≤ n)
    (hL : L+m ≤ n) (hl : ∀ j ≤ -L, f j = w) (hr : ∀ j ≥ L, f j = 0) :
    ∑ j ∈ Ico (-n) n, (f (j-m) - f j) = (m : ℚ) • w := by
  rw [sum_sub_distrib]
  simp only [sub_eq_add_neg, sum_Ico_add']
  rw [join f (show -n + -m ≤ -n by omega) (show -n ≤ n + -m by omega),
    join f (show -n ≤ n + -m by omega) (show n + -m ≤ n by omega)]
  have l : ∑ j ∈ Ico (-n + -m) (-n), f j = (m : ℚ) • w := by
    refine (sum_congr rfl (g := fun _ => w) (fun j hj => hl _ ?_)).trans ?_
    · rw [mem_Ico] at hj; omega
    rw [sum_const, Int.card_Ico, show -n - (-n + -m) = m by omega,
      ← Nat.cast_smul_eq_nsmul ℚ, ← Int.cast_natCast, Int.toNat_of_nonneg hm]
  have r : ∑ j ∈ Ico (n + -m) n, f j = 0 := by
    refine sum_eq_zero (fun j hj => hr _ ?_)
    rw [mem_Ico] at hj
    omega
  rw [l, r, add_zero, add_neg_cancel_right]

/-- Positive inner shift m and arbitrary odd outer shift t. The diagonal
commutator is the actual boundary sum, with no vacuum scalar assumed. -/
theorem heisenberg (t m : ℤ) (ht : Odd t) (hm : Odd m) (hp : 0 ≤ m) (x : V) :
    S.mode t ht (S.mode m hm x) - S.mode m hm (S.mode t ht x) =
      if t+m = 0 then ((m : ℚ)/2) • x else 0 := by
  obtain ⟨a, ha⟩ := S.mode_spec t ht (S.mode m hm x)
  obtain ⟨b, hb⟩ := S.mode_spec t ht x
  obtain ⟨L, hl, hr⟩ := S.tails (t+m) x
  let n := max a (max b (max m (L+m)))
  rw [← ha n (by unfold n; omega), ← hb n (by unfold n; omega)]
  simp only [cut, LinearMap.sum_apply, map_sum, ← sum_sub_distrib, difference S m hm]
  rw [ends (fun j => S.term (t+m) j x) _ hp (show m ≤ n by unfold n; omega)
    (by unfold n; omega) hl hr]
  split <;> simp [← mul_smul, div_eq_mul_inv]

end System
end Bornemann.Neutral
