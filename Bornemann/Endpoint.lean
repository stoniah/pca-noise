import Bornemann.TurningSeries

/-!
Scalar endpoint operators. Undo the triangular Taylor pullback in
edge-exterior.md §5 without assuming an inverse series has been supplied.
Entries are indexed by derivative order, then by endpoint exponent.
-/

noncomputable section

namespace Bornemann.Endpoint

open Finset Profile Profile.Taylor

abbrev Op (K : Type*) := ℕ → ℕ → K

variable {K : Type*} [Field K] {D E : Op K} {k p n d : ℕ}

def vacuum : Op K := fun k p => if k = 0 ∧ p = 0 then 1 else 0

/-- Left differentiation, including the derivative of the coefficient. -/
def grad (D : Op K) : Op K :=
  fun k p => ((p : K)+1)*D k (p+1) + shift (fun l => D l p) k

def timesX (r : ℕ) (D : Op K) : Op K :=
  fun k p => if r ≤ p then D k (p-r) else 0

def jets (D : Op K) : ℕ → Op K
  | 0 => D
  | l+1 => grad (jets D l)

theorem grad_source (h : grad D k p ≠ 0) :
    D k (p+1) ≠ 0 ∨ ∃ l, k = l+1 ∧ D l p ≠ 0 := by
  by_cases e : D k (p+1) = 0
  · right
    cases k with
    | zero => simp [grad, shift, e] at h
    | succ k => exact ⟨k, rfl, by simpa [grad, shift, e] using h⟩
  · exact .inl e

theorem timesX_source {r : ℕ} (h : timesX r D k p ≠ 0) :
    ∃ b, p = b+r ∧ D k b ≠ 0 := by
  by_cases e : r ≤ p
  · exact ⟨p-r, by omega, by simpa [timesX, e] using h⟩
  · simp [timesX, e] at h

theorem jets_source {l : ℕ} (h : jets D l k p ≠ 0) :
    ∃ a b c, a ≤ l ∧ k = b+a ∧ p+l = c+a ∧ D b c ≠ 0 := by
  induction l generalizing k p with
  | zero => exact ⟨0, k, p, by omega, rfl, rfl, h⟩
  | succ l ih =>
    rw [jets] at h
    rcases grad_source h with t | ⟨i, rfl, t⟩
    · obtain ⟨a, b, c, ha, hb, hc, e⟩ := ih t
      exact ⟨a, b, c, by omega, hb, by omega, e⟩
    · obtain ⟨a, b, c, ha, hb, hc, e⟩ := ih t
      exact ⟨a+1, b, c, by omega, by omega, by omega, e⟩

/-- Normal form of s^r times a left derivative, iterated in word order. -/
def action (K : Type*) [Field K] : List ℕ → Op K
  | [] => vacuum
  | r :: w => timesX r (grad (action K w))

def cost : List ℕ → ℕ
  | [] => 0
  | r :: w => 2*r+1+cost w

/-- Transformed endpoint before restoring the coordinate. -/
def Tight (d : ℕ) (D : Op K) := ∀ k p, D k p ≠ 0 → 0 < k ∧ 2*p + k ≤ d

theorem action_bound (w : List ℕ) (h : action K w k p ≠ 0) :
    2*p + k ≤ cost w ∧ (k = 0 → w = [] ∧ p = 0) := by
  induction w generalizing k p with
  | nil =>
    simp [action, vacuum] at h
    simp [h.1, h.2, cost]
  | cons r w ih =>
    rw [action] at h
    obtain ⟨b, rfl, t⟩ := timesX_source h
    rw [cost]
    rcases grad_source t with u | ⟨l, rfl, u⟩
    · have a := ih u
      exact ⟨by omega, fun hk => by have := (a.2 hk).2; omega⟩
    · have a := ih u
      exact ⟨by omega, by omega⟩

theorem action_tight {w : List ℕ} (hw : w ≠ []) (hc : cost w ≤ d) :
    Tight d (action K w) := by
  intro k p h
  have t := action_bound w h
  exact ⟨Nat.pos_of_ne_zero (fun e => hw (t.2 e).1), t.1.trans hc⟩

theorem Tight.add (h : Tight d D) (g : Tight d E) : Tight d (D+E) := by
  intro k p e
  by_cases t : D k p = 0
  · exact g k p (by simpa [t] using e)
  · exact h k p t

theorem Tight.scale (h : Tight d D) (a : K) : Tight d (a • D) := by
  intro k p e
  exact h k p (fun z => by simp [z] at e)

theorem Tight.widen {b : ℕ} (h : Tight d D) (g : d ≤ b) : Tight b D := by
  intro k p e
  obtain ⟨t, u⟩ := h k p e
  exact ⟨t, u.trans g⟩

/-- Order m of D(F) evaluated at s φ(hs). The k-th summand includes
the factorial in Taylor.divided and differentiates the whole operator. -/
def transfer (φ : Sym K) (m : ℕ) (D : Op K) : Op K :=
  ∑ l ∈ range (m+1), divided φ l m • timesX (m+l) (jets D l)

theorem transfer_zero (φ : Sym K) (D : Op K) : transfer φ 0 D = D := by
  funext k p
  simp [transfer, divided_zero, unit, jets, timesX]

theorem sum_source {m : ℕ} {u : ℕ → Op K} (h : (∑ i ∈ range m, u i) k p ≠ 0) :
    ∃ i, i < m ∧ u i k p ≠ 0 := by
  by_contra! e
  simp only [sum_apply] at h
  exact h (sum_eq_zero fun i hi => e i (mem_range.mp hi))

theorem transfer_source {φ : Sym K} {m : ℕ} (hm : 0 < m)
    (h : transfer φ m D k p ≠ 0) :
    ∃ a b c l, 0 < l ∧ a ≤ l ∧ l ≤ m ∧ l ≤ c+a ∧
      k = b+a ∧ p = c+m+a ∧ D b c ≠ 0 := by
  obtain ⟨l, hl, e⟩ := sum_source h
  have hpos : 0 < l := by
    by_contra! t
    have := Nat.eq_zero_of_le_zero t
    subst l
    cases m with
    | zero => omega
    | succ m => simp [divided_zero, unit] at e
  have hx : timesX (m+l) (jets D l) k p ≠ 0 := by
    intro ht
    simp [ht] at e
  obtain ⟨v, hv, hne⟩ := timesX_source hx
  obtain ⟨a,b,c,ha,hb,hc,hd⟩ := jets_source hne
  exact ⟨a,b,c,l,hpos,ha,by omega,by omega,hb,by omega,hd⟩

def pull (φ : Sym K) (R : ℕ → Op K) (n : ℕ) : Op K :=
  ∑ i ∈ range (n+1), transfer φ (n-i) (R i)

/-- Solve the lower triangular equations directly. -/
def restore (φ : Sym K) (P : ℕ → Op K) (n : ℕ) : Op K :=
  P n - ∑ i ∈ range n, if _h : i < n then transfer φ (n-i) (restore φ P i) else 0
termination_by n

theorem restore_eq (φ : Sym K) (P : ℕ → Op K) (n : ℕ) :
    restore φ P n = P n - ∑ i ∈ range n, transfer φ (n-i) (restore φ P i) := by
  rw [restore]
  congr 1
  apply sum_congr rfl
  intro i hi
  rw [dif_pos (mem_range.mp hi)]

theorem pull_restore (φ : Sym K) (P : ℕ → Op K) : pull φ (restore φ P) = P := by
  funext n
  rw [pull, sum_range_succ, Nat.sub_self, transfer_zero, restore_eq φ P n, add_sub_cancel]

theorem restore_pull (φ : Sym K) (R : ℕ → Op K) : restore φ (pull φ R) = R := by
  funext n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    rw [restore_eq]
    have e : (∑ i ∈ range n, transfer φ (n-i) (restore φ (pull φ R) i)) =
        ∑ i ∈ range n, transfer φ (n-i) (R i) :=
      sum_congr rfl fun i hi => by rw [ih i (mem_range.mp hi)]
    rw [e, pull, sum_range_succ, Nat.sub_self, transfer_zero, add_sub_cancel_left]

end Bornemann.Endpoint
