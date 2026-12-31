import Bornemann.Endpoint

/-! Support after inverse endpoint substitution, including both sloping
boundaries of the region in (derivative order, polynomial degree). -/

noncomputable section

namespace Bornemann.Endpoint

open Finset Profile Profile.Taylor Profile.Coordinate

variable {K : Type*} [Field K] {φ : Sym K} {D : Op K} {P R : ℕ → Op K}
  {k p n m i : ℕ}

def Region (n : ℕ) (D : Op K) : Prop :=
  ∀ k p, D k p ≠ 0 → p+2*k ≤ 4*n ∧ p ≤ n+k ∧ (k = 0 → n = 0)

def Input (P : ℕ → Op K) : Prop :=
  P 0 = vacuum ∧ ∀ n, 0 < n → Tight (2*n) (P n)

theorem Input.region (h : Input P) (n : ℕ) : Region n (P n) := by
  intro k p e
  cases n with
  | zero =>
    simp [h.1, vacuum] at e
    omega
  | succ n =>
    have := h.2 (n+1) (by omega) k p e
    omega

theorem transfer_region (hd : Region i D) (hm : 0 < m)
    (h : transfer φ m D k p ≠ 0) :
    p + 2*k ≤ 4*(i+m) ∧ p ≤ i+m+k ∧ 0 < k ∧ k ≤ 2*i+m := by
  obtain ⟨a,b,c,l,hl,ha,hm',hc,hk,hp,e⟩ := transfer_source hm h
  have := hd _ _ e
  omega

theorem restore_region (φ : Sym K) (h : Input P) (n : ℕ) :
    Region n (restore φ P n) := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro k p e
    rw [restore_eq] at e
    by_cases hn : P n k p = 0
    · have hne : (∑ i ∈ range n, transfer φ (n-i) (restore φ P i)) k p ≠ 0 := by
        intro z
        simp only [Pi.sub_apply, hn, z, sub_self, ne_eq, not_true_eq_false] at e
      obtain ⟨i, hi, t⟩ := sum_source hne
      have := transfer_region (ih i hi) (by omega) t
      omega
    · exact h.region _ _ _ hn

theorem restore_bound (φ : Sym K) (h : Input P)
    (e : restore φ P n k p ≠ 0) (hn : 0 < n) :
    0 < k ∧ k ≤ 2*n ∧ p ≤ n+k ∧ p ≤ 2*(2*n-k) := by
  have := restore_region φ h n k p e
  omega

theorem restore_principal (φ : Sym K) (h : Input P) (n p : ℕ) :
    restore φ P n (2*n) p = P n (2*n) p := by
  rw [restore_eq, Pi.sub_apply, Pi.sub_apply]
  suffices (∑ i ∈ range n, transfer φ (n-i) (restore φ P i)) (2*n) p = 0 by
    rw [this, _root_.sub_zero]
  by_contra ht
  obtain ⟨i,hi,e⟩ := sum_source ht
  have := transfer_region (restore_region φ h i) (by omega) e
  omega

theorem powers_short {b : Sym K} (hb : b 0 = 0) (h : n < k) : powers b k n = 0 := by
  induction k generalizing n with
  | zero => omega
  | succ k ih =>
    rw [powers, conv]
    apply sum_eq_zero
    intro i hi
    have := mem_range.mp hi
    cases i with
    | zero => rw [hb, zero_mul]
    | succ i =>
      rw [ih (show n-(i+1) < k by omega), mul_zero]

theorem powers_diagonal {b : Sym K} (hb : b 0 = 0) (k : ℕ) :
    powers b k k = (b 1)^k := by
  induction k with
  | zero => simp [powers, unit]
  | succ k ih =>
    rw [powers, conv, sum_eq_single_of_mem 1 (mem_range.mpr (by omega))]
    · rw [Nat.add_sub_cancel, ih, pow_succ']
    · intro i hmem hi
      have := mem_range.mp hmem
      cases i with
      | zero => rw [hb, zero_mul]
      | succ i =>
        rw [powers_short hb (show k+1-(i+1) < k by omega), mul_zero]

theorem divided_short (hφ : φ 0 = 1) (h : n < k) : divided φ k n = 0 := by
  simp [divided, powers_short (b := φ-unit) (by simp [unit, hφ]) h]

def expRow (c : K) (k : ℕ) := (k.factorial : K)⁻¹ * c^k

theorem diagonal (hφ : φ 0 = 1) (k : ℕ) : divided φ k k = expRow (φ 1) k := by
  have hz : (φ - unit : Sym K) 0 = 0 := by simp [unit, hφ]
  simp [divided, powers_diagonal hz, expRow, unit]

/-- At the outer edge only the derivative acting on F can survive. -/
theorem jets_boundary (hd : Region i D) (l k p : ℕ) (he : p+2*k = 4*i+2*l) :
    jets D l k p = if l ≤ k then D (k-l) p else 0 := by
  induction l generalizing k p with
  | zero => simp [jets]
  | succ l ih =>
    have gone : jets D l k (p+1) = 0 := by
      by_contra h
      obtain ⟨a,b,c,ha,hk,hp,e⟩ := jets_source h
      have := hd b c e
      omega
    rw [jets, grad, gone, mul_zero, zero_add]
    cases k with
    | zero => simp [shift]
    | succ k =>
      rw [shift, ih k p (by omega)]
      simp

theorem transfer_boundary (hφ : φ 0 = 1) (hd : Region i D)
    (he : p+2*k = 4*(i+m)) :
    transfer φ m D k p =
      if 2*m ≤ p ∧ m ≤ k then expRow (φ 1) m * D (k-m) (p-2*m) else 0 := by
  simp only [transfer, sum_apply, Pi.smul_apply, smul_eq_mul]
  rw [sum_eq_single_of_mem m (mem_range.mpr (by omega))]
  · rw [diagonal hφ, timesX]
    split
    next t =>
      rw [jets_boundary hd _ _ _ (by omega), show m+m = 2*m by omega]
      split <;> split <;> first | rfl | omega | simp
    next t => simp [show ¬ 2*m ≤ p by omega]
  · intro l hl hne
    have := mem_range.mp hl
    apply mul_eq_zero_of_right
    by_contra h
    obtain ⟨v, hv, t⟩ := timesX_source h
    obtain ⟨a,b,c,ha,hk,hp,e⟩ := jets_source t
    have := hd b c e
    omega

end Bornemann.Endpoint
