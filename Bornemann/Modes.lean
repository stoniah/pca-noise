import Bornemann.Fock
import Bornemann.Letters

/-!
Comparison with the actual letter formula in edge-exterior.md (4).
In particular, the border coefficient is 1, not 2. The lowering
operator is constructed algebraically, without assuming adjointness.
-/

noncomputable section

namespace Bornemann.Neutral.Fock

open Finset Exterior

def freq (r : ℕ) : ℤ := 2*r+1

theorem freq_odd (r : ℕ) : Odd (freq r) := ⟨r, rfl⟩
theorem freq_pos (r : ℕ) : 0 < freq r := by unfold freq; omega

def up (r : ℕ) := model.mode (freq r) (freq_odd r)
def down (r : ℕ) := model.mode (-freq r) (freq_odd r).neg

theorem up_comm (r s : ℕ) (x : Space) : up r (up s x) = up s (up r x) := by
  have h := model.heisenberg _ _ (freq_odd r) (freq_odd s) (freq_pos s).le x
  rw [if_neg (by have := freq_pos r; have := freq_pos s; omega)] at h
  exact sub_eq_zero.mp h

theorem down_up (r s : ℕ) (x : Space) :
    down r (up s x) - up s (down r x) =
    if r = s then (((2*s+1 : ℕ) : ℚ)/2) • x else 0 := by
  have h := model.heisenberg _ _ (freq_odd r).neg (freq_odd s) (freq_pos s).le x
  simp only [show -freq r + freq s = 0 ↔ r = s by unfold freq; omega] at h
  simpa only [down, up, freq, Int.cast_add, Int.cast_mul, Int.cast_ofNat, Int.cast_natCast, Int.cast_one,
    Nat.cast_add, Nat.cast_mul, Nat.cast_ofNat, Nat.cast_one] using h

/-- This includes creation at the auxiliary index zero. -/
theorem up_E (r i : ℕ) (x : Space) :
    up r (e i * x) = e (i+2*r+1) * x + e i * up r x := by
  have h := model.shift_of (freq r) (freq_odd r) i (E i) (E_car i) x
  change _ - _ = ψ (freq r + i) x at h
  rw [pos (show 0 < freq r + i by have := freq_pos r; omega),
    show (freq r + i).toNat = i+2*r+1 by unfold freq; omega] at h
  exact sub_eq_iff_eq_add.mp h

theorem kill {j : ℤ} (hj : j < 0) : ψ j 1 = 0 := by
  rw [neg hj, LinearMap.smul_apply, I_one, smul_zero]

theorem outside {m j : ℤ} (hm : m ≠ 0) (h : 0 < j ∨ m+j < 0) :
    model.term m j 1 = 0 := by
  change sign j • ψ (m+j) (ψ (-j) 1) = 0
  rcases h with h | h
  · rw [kill (show -j < 0 by omega), map_zero, smul_zero]
  · have t := car (m+j) (-j) 1
    rw [kill h, map_zero, add_zero, if_neg (by omega)] at t
    rw [t, smul_zero]

theorem down_one (r : ℕ) : down r 1 = 0 := by
  obtain ⟨n, hn⟩ := model.mode_spec _ (freq_odd r).neg 1
  unfold down
  rw [← hn n le_rfl, System.cut, LinearMap.sum_apply]
  have := freq_pos r
  exact sum_eq_zero fun j _ => outside (by omega) (by omega)

def piece (r i : ℕ) : Space := model.term (freq r) (-(i : ℤ)) 1

theorem up_sum (r : ℕ) : up r 1 = ∑ i ∈ range (2*r+1+1), piece r i := by
  obtain ⟨a, ha⟩ := model.mode_spec _ (freq_odd r) 1
  let n := max a (freq r)
  have := freq_pos r
  unfold up
  rw [← ha n (le_max_left _ _), System.cut, LinearMap.sum_apply]
  trans ∑ j ∈ Ico (-freq r) 1, model.term (freq r) j 1
  · symm
    refine sum_subset (fun j hj => ?_) (fun j _ hj => ?_)
    · rw [mem_Ico] at hj ⊢
      unfold n; omega
    · rw [mem_Ico] at hj
      exact outside this.ne' (by omega)
  symm
  refine sum_bij' (fun i _ => -(i : ℤ)) (fun j _ => (-j).toNat)
    ?_ ?_ ?_ ?_ (fun _ _ => rfl)
  all_goals
    intro i hi
    simp only [mem_Ico, mem_range, freq] at hi ⊢
    omega

theorem piece_swap {r i j : ℕ} (h : i+j = 2*r+1) : piece r i = piece r j := by
  have h' : (i : ℤ)+j = freq r := by unfold freq; omega
  have hs : sign (-(j : ℤ)) = -sign (-(i : ℤ)) := by
    rw [show -(j : ℤ) = i - freq r by omega, sign_shift (freq_odd r), sign_neg]
  simp only [piece, System.term_apply, show freq r + -(i : ℤ) = j by omega,
    show freq r + -(j : ℤ) = i by omega, neg_neg, hs]
  have t := model.car j i 1
  rw [if_neg (by omega)] at t
  rw [eq_neg_of_add_eq_zero_left t, smul_neg, neg_smul]

theorem sign_nat (i : ℕ) : sign i = -(-1 : ℚ)^i := by
  unfold sign
  split
  · rw [(show Even i by rw [Nat.even_iff]; omega).neg_one_pow]
  · rw [(show Odd i by rw [Nat.odd_iff]; omega).neg_one_pow, neg_neg]

theorem piece_pair {r i j : ℕ} (h : i+j = 2*r+1) (lt : i < j) :
    piece r i + piece r j = leading (K := ℚ) r i j • (e i * e j) := by
  rw [piece_swap h]
  have hj : 0 < (j : ℤ) := by omega
  have hj' : sign (-(j : ℤ)) = (-1 : ℚ)^i := by
    rw [show -(j : ℤ) = i - freq r by unfold freq; omega, sign_shift (freq_odd r),
      sign_nat, neg_neg]
  have t : piece r j = (-1 : ℚ)^i • ψ i (e j) := by
    change sign (-(j : ℤ)) • ψ (freq r + -(j : ℤ)) (ψ (- -(j : ℤ)) 1) = _
    rw [hj', show freq r + -(j : ℤ) = i by unfold freq; omega, neg_neg, pos hj,
      Int.toNat_natCast, E_apply, mul_one]
  rw [t, leading, if_pos h]
  by_cases hi : i = 0
  · subst i
    have iz : I 0 (e j) = 0 := by
      have hh := EI j 0 1
      rw [I_one, map_zero, zero_add, E_apply, mul_one, if_neg (by omega)] at hh
      exact hh
    rw [if_pos rfl, Nat.cast_zero, zero, iz, sub_zero, E_apply, pow_zero]
    module
  · rw [if_neg hi, pos (show 0 < (i : ℤ) by omega), Int.toNat_natCast, E_apply]
    module


private def pair (r i : ℕ) : Space :=
  let j := 2*r+1-i
  if i < j then leading (K := ℚ) r i j • (e i * e j) else 0

private theorem pair_flip {r i j : ℕ} (h : i+j = 2*r+1) :
    pair r i + pair r j = piece r i + piece r j := by
  simp only [pair, show 2*r+1-i = j by omega, show 2*r+1-j = i by omega]
  by_cases lt : i < j
  · rw [if_pos lt, if_neg (by omega : ¬ j < i), add_zero, piece_pair h lt]
  · have gt : j < i := by omega
    rw [if_neg lt, if_pos gt, zero_add, add_comm (piece r i),
      piece_pair (show j+i = 2*r+1 by omega) gt]

private theorem pairs_eq (r : ℕ) :
    ∑ i ∈ range (2*r+1+1), pair r i = up r 1 := by
  rw [up_sum]
  have h (f : ℕ → Space) :
      ∑ i ∈ range (2*r+1+1), f i =
        (1/2 : ℚ) • ∑ i ∈ range (2*r+1+1), (f i + f (2*r+1-i)) := by
    have t := sum_range_reflect f (2*r+1+1)
    rw [Nat.add_sub_cancel] at t
    rw [sum_add_distrib, t]
    module
  rw [h (pair r), h (piece r)]
  congr 1
  refine sum_congr rfl fun i hi => pair_flip ?_
  rw [mem_range] at hi
  omega

theorem up_one (r : ℕ) : up r 1 = biv e (leading (K := ℚ) r) (2*r+1) := by
  rw [← pairs_eq, biv]
  refine sum_congr rfl fun i hi => ?_
  rw [mem_range] at hi
  rw [sum_eq_single_of_mem (2*r+1-i) (by rw [mem_range]; omega)]
  · rfl
  · intro j _ hj
    have h : i+j ≠ 2*r+1 := by omega
    simp [leading, h]

theorem biv_comm (r i : ℕ) (x : Space) :
    up r 1 * (e i * x) = e i * (up r 1 * x) := by
  rw [up_one, biv]
  simp only [sum_mul, mul_sum]
  refine sum_congr rfl fun a _ => sum_congr rfl fun b _ => ?_
  split
  · rw [smul_mul_assoc, smul_mul_assoc, mul_smul_comm]
    have h : e a * e b * e i = e i * (e a * e b) := by
      rw [mul_assoc, eq_neg_of_add_eq_zero_left (swap b i), mul_neg, ← mul_assoc,
        eq_neg_of_add_eq_zero_left (swap a i), neg_mul, neg_neg, mul_assoc]
    rw [← mul_assoc, h, mul_assoc]
  · simp

private theorem word_append (u v : Pairs) :
    word e (u ++ v) = word e u * word e v := by
  induction u with
  | nil => simp [word]
  | cons a u ih =>
    obtain ⟨i,j⟩ := a
    simp [word, ih, mul_assoc]

private theorem hit_one (i r : ℕ) (g : ℕ → Space) :
    ∑ l ∈ range (i+2*r+2), jump (K := ℚ) r i l • g l = g (i+2*r+1) := by
  rw [sum_eq_single_of_mem (i+2*r+1) (by rw [mem_range]; omega)]
  · simp [jump, basis]
  · intro l _ hl
    simp [jump, basis, hl]

theorem up_hits (r : ℕ) (u w : Pairs) :
    word e u * up r (word e w) = word e u * (up r 1 * word e w) +
      hits e r (jump (K := ℚ) r) u w := by
  induction w generalizing u with
  | nil => simp [word, hits]
  | cons a w ih =>
    obtain ⟨i,j⟩ := a
    have h := ih (u ++ [(i,j)])
    rw [word_append, word, word, mul_one] at h
    rw [hits, hit_one, hit_one, word_append, word_append, word, word, word]
    rw [mul_assoc (e i) (e j), up_E, up_E, biv_comm, biv_comm]
    simp only [mul_add, ← mul_assoc] at h ⊢
    rw [h]
    abel

/-- Discharges Letters.top for the concrete leading action, including
unsorted words, repeated indices and zero. -/
theorem letter_top (r : ℕ) (w : Pairs) :
    up r (word e w) = letter e r (leading (K := ℚ) r) (jump r) w := by
  simpa only [letter, up_one, word, one_mul] using up_hits r [] w

end Bornemann.Neutral.Fock
