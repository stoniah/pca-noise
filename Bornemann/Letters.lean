import Bornemann.Reduction

/-!
Derive the two filtration conditions from the actual monomial formulas
of edge-exterior.md (2)–(4). The zero generator is retained.
-/

noncomputable section

namespace Bornemann.Exterior

open Finset Profile Endpoint

variable {K A : Type*} [Field K] [Ring A] [Algebra K A]
  {e : ℕ → A} {B Q : ℕ → Module.End K A} {d : ℕ} {x y : A}

def Match (K : Type*) [Field K] {A : Type*} [Ring A] [Algebra K A]
    (e : ℕ → A) (d : ℕ) (x y : A) :=
  Span K (Positive e d) x ∧ Span K (Below e d) (x-y)

theorem Match.zero : Match K e d 0 0 :=
  ⟨.zero, by rw [sub_self]; exact .zero⟩

theorem Match.add {u v : A} (h : Match K e d x y) (t : Match K e d u v) :
    Match K e d (x+u) (y+v) :=
  ⟨.add h.1 t.1, by rw [add_sub_add_comm]; exact .add h.2 t.2⟩

theorem Match.sum {ι : Type*} {s : Finset ι} {f g : ι → A}
    (h : ∀ i ∈ s, Match K e d (f i) (g i)) :
    Match K e d (∑ i ∈ s, f i) (∑ i ∈ s, g i) := by
  refine ⟨Span.sum s f (fun i hi => (h i hi).1), ?_⟩
  rw [← sum_sub_distrib]
  exact Span.sum s _ (fun i hi => (h i hi).2)

theorem Match.term {a b : K} {w : Pairs} (hw : w ≠ []) (hd : mass w ≤ d)
    (ht : mass w = d → a = b) :
    Match K e d (a • word e w) (b • word e w) := by
  refine ⟨.scale _ (.basic ⟨w, hw, hd, rfl⟩), ?_⟩
  rcases hd.eq_or_lt with h | h
  · rw [ht h, sub_self]; exact .zero
  · rw [← sub_smul]
    exact .scale _ (.basic ⟨w, hw, h, rfl⟩)

def basis (i : ℕ) : Sym K := fun a => if a = i then 1 else 0

def jump (r i : ℕ) : Sym K := basis (i+2*r+1)
def drift (r i : ℕ) : Sym K := move r (basis i)

theorem basis_bound (i : ℕ) : Fits i (basis (K := K) i) := by
  intro a ha
  simp [basis, show a ≠ i by omega]

theorem drift_bound (r i : ℕ) : Fits (i+2*r+1) (drift (K := K) r i) :=
  (basis_bound i).move_bound r

theorem drift_top (r i : ℕ) :
    jump (K := K) r i (i+2*r+1) = drift r i (i+2*r+1) := by
  rw [drift, move, shift, (basis_bound i).pow_top]
  simp [jump, basis]

/-- Upper triangle of (4), with a single copy at the border. -/
def leading (r : ℕ) : Bi K := fun i j =>
  if i+j = 2*r+1 then if i = 0 then 1 else 2*(-1 : K)^i else 0

theorem leading_eq {r i j : ℕ} (h : i < j) (t : i+j = 2*r+1) :
    leading (K := K) r i j = variation r i j := by
  rw [leading, if_pos t]
  cases i with
  | zero =>
    rw [show j = 2*r+1 by omega, variation_base.leading_zero]
    simp
  | succ i =>
    rw [show j = 2*r-i by omega, variation_base.leading r i (by omega)]
    simp

/-- Apply the symbol to each letter in turn, retaining all other slots. -/
def hits (e : ℕ → A) (r : ℕ) (a : Bi K) (u : Pairs) : Pairs → A
  | [] => 0
  | (i,j) :: w =>
    (∑ l ∈ range (i+2*r+2), a i l • word e (u ++ (l,j) :: w)) +
    (∑ l ∈ range (j+2*r+2), a j l • word e (u ++ (i,l) :: w)) +
    hits e r a (u ++ [(i,j)]) w

theorem mass_append (u v : Pairs) : mass (u ++ v) = mass u + mass v := by
  induction u with
  | nil => simp [mass]
  | cons a u ih =>
    obtain ⟨i,j⟩ := a
    simp [mass, ih, add_assoc]

theorem hits_match (e : ℕ → A) (r : ℕ) (u w : Pairs) :
    Match K e (2*r+1+mass u+mass w)
      (hits e r (jump (K := K) r) u w) (hits e r (drift (K := K) r) u w) := by
  induction w generalizing u with
  | nil => exact .zero
  | cons a w ih =>
    obtain ⟨i,j⟩ := a
    rw [hits, hits, mass]
    refine Match.add (Match.add (Match.sum ?_) (Match.sum ?_)) ?_
    · intro l hl
      have := mem_range.mp hl
      apply Match.term (by simp) (by rw [mass_append, mass]; omega)
      intro he
      rw [mass_append, mass] at he
      rw [show l = i+2*r+1 by omega]
      exact drift_top _ _
    · intro l hl
      have := mem_range.mp hl
      apply Match.term (by simp) (by rw [mass_append, mass]; omega)
      intro he
      rw [mass_append, mass] at he
      rw [show l = j+2*r+1 by omega]
      exact drift_top _ _
    · have h := ih (u ++ [(i,j)])
      rw [mass_append, mass, mass] at h
      convert h using 1
      omega

def letter (e : ℕ → A) (r : ℕ) (t a : Bi K) (w : Pairs) :=
  biv e t (2*r+1) * word e w + hits e r a [] w

theorem letter_match (e : ℕ → A) (r : ℕ) (w : Pairs) :
    Match K e (2*r+1+mass w)
      (letter e r (leading (K := K) r) (jump r) w)
      (letter e r (variation (K := K) r) (drift r) w) := by
  apply Match.add
  · simp only [biv, sum_mul]
    apply Match.sum
    intro i _
    apply Match.sum
    intro j _
    by_cases h : i < j
    · simp only [if_pos h, smul_mul_assoc]
      by_cases t : 2*r+1 < i+j
      · rw [variation_base.bound r i j t, leading, if_neg (by omega), zero_smul]
        exact .zero
      · apply Match.term (w := (i,j)::w) (by simp) (by rw [mass]; omega)
        intro ht
        rw [mass] at ht
        exact leading_eq h (by omega)
    · simp only [if_neg h, zero_mul]
      exact .zero
  · simpa only [mass, Nat.add_zero] using hits_match (K := K) e r [] w

/-- Single-letter identities on pair words, not bounds on products. -/
structure Letters (e : ℕ → A) (B Q : ℕ → Module.End K A) : Prop where
  top : ∀ r w, B r (word e w) = letter e r (leading (K := K) r) (jump r) w
  full : ∀ r w, Q r (word e w) = letter e r (variation (K := K) r) (drift r) w

theorem Letters.filtered (h : Letters e B Q) : Filtered e B Q where
  upper r w := by rw [h.top]; exact (letter_match (K := K) e r w).1
  loss r w := by
    rw [LinearMap.sub_apply, h.top, h.full]
    exact (letter_match (K := K) e r w).2

variable {rep : A → Op K → Prop} [CharZero K]

/-- End-to-end conditional theorem. The spanning hypothesis concerns
only the exact leading layer. The filtration is proved from the displayed
letter formulas. The principal coefficients are left symbolic. -/
theorem from_letters (τ : K) (ops : Letters e B Q) (b : Leads e B)
    (h : Rules Q rep) :
    ∃ R : ℕ → Op K, R 0 = vacuum ∧
      (∀ n, rep (exponential e τ n) (pull (Taylor.coordinate τ) R n)) ∧
      (∀ n k p, 0 < n → R n k p ≠ 0 →
        0 < k ∧ k ≤ 2*n ∧ p ≤ n+k ∧ p ≤ 2*(2*n-k)) ∧
      (∀ j r, R (j+r) (2*j+r) (2*r) = R j (2*j) 0 * expRow ((1-2*τ)/5) r) :=
  reduction τ b ops.filtered h

omit [CharZero K] in
/-- If the principal sequence is identified separately then the whole
boundary in edge-contour.md (2) follows, including the zero at τ = 1/2. -/
theorem boundary (τ : K) {R : ℕ → Op K}
    (ht : ∀ j r, R (j+r) (2*j+r) (2*r) = R j (2*j) 0 * expRow ((1-2*τ)/5) r)
    (hp : ∀ j, R j (2*j) 0 = expRow ((τ-3)/5) j) (n r : ℕ) (hr : r ≤ n) :
    R n (2*n-r) (2*r) = ((1-2*τ)/5)^r * ((τ-3)/5)^(n-r) /
      ((r.factorial : K) * ((n-r).factorial : K)) := by
  have t := ht (n-r) r
  rw [show 2*(n-r)+r = 2*n-r by omega, Nat.sub_add_cancel hr, hp] at t
  simp only [t, expRow, div_eq_mul_inv, mul_inv_rev]
  ring

end Bornemann.Exterior
