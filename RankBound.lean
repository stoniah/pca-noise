import Std

/-! A finite majorization certificate for the sign-flip bounds.
Weights can be exact counts of successful Monte Carlo draw tuples.
All ranks in the code start at zero. -/

namespace RankBound

def total (a : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n+1 => total a n + a n

def score (a w : Nat → Nat) (n : Nat) : Nat :=
  total (fun i => a i * w i) n

def front (cap len i : Nat) : Nat := if i < len then cap else 0

theorem front_total (cap len n : Nat) :
    total (front cap len) n = min n len * cap := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    rw [total, ih]
    by_cases h : n < len
    · rw [Nat.min_eq_left (by omega : n ≤ len),
          Nat.min_eq_left (by omega : n+1 ≤ len), Nat.succ_mul]
      simp [front, h]
    · rw [Nat.min_eq_right (by omega : len ≤ n),
          Nat.min_eq_right (by omega : len ≤ n+1)]
      simp [front, h]

theorem total_le_cap (a : Nat → Nat) (n cap : Nat)
    (h : ∀ i < n, a i ≤ cap) : total a n ≤ n * cap := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    rw [total, Nat.succ_mul]
    exact Nat.add_le_add (ih (fun i hi => h i (by omega))) (h n (by omega))

theorem total_mono (a : Nat → Nat) {i j : Nat} (h : i ≤ j) :
    total a i ≤ total a j := by
  induction h with
  | refl => exact Nat.le_refl _
  | step _ ih => rw [total]; omega

/-- Summation by parts. Prefix dominance controls every decreasing payoff. -/
theorem weighted (a b w : Nat → Nat) (n : Nat)
    (hp : ∀ i ≤ n, total a i ≤ total b i)
    (hw : ∀ i < n, w (i+1) ≤ w i) :
    score a w n + total b n * w n ≤ score b w n + total a n * w n := by
  induction n with
  | zero => simp [score, total]
  | succ n ih =>
    have prev := ih (fun i hi => hp i (by omega)) (fun i hi => hw i (by omega))
    obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_le (hw n (by omega))
    have step := Nat.mul_le_mul_right d (hp (n+1) (by omega))
    simp only [total, Nat.add_mul] at step
    rw [hd, Nat.mul_add, Nat.mul_add (total a n)] at prev
    simp only [score, total, Nat.add_mul] at prev ⊢
    rw [hd, Nat.mul_add (a n), Nat.mul_add (b n)]
    omega

/-- With total mass len * cap and a pointwise cap, the first len ranks
    at capacity maximize every nonincreasing natural-valued payoff. -/
theorem sharp (a w : Nat → Nat) (n len cap : Nat)
    (hl : len ≤ n) (hm : total a n = len * cap)
    (hc : ∀ i < n, a i ≤ cap) (hw : ∀ i < n, w (i+1) ≤ w i) :
    score a w n ≤ score (front cap len) w n := by
  have hp : ∀ i ≤ n, total a i ≤ total (front cap len) i := by
    intro i hi
    rw [front_total]
    by_cases h : i ≤ len
    · rw [Nat.min_eq_left h]
      exact total_le_cap a i cap (fun j hj => hc j (by omega))
    · rw [Nat.min_eq_right (by omega : len ≤ i), ← hm]
      exact total_mono a hi
  have hs := weighted a (front cap len) w n hp hw
  rw [hm, front_total, Nat.min_eq_right hl] at hs
  exact Nat.le_of_add_le_add_right hs

/-- The non-randomized test rejects at most k switching classes. -/
theorem exact_count (a : Nat → Nat) (n len cap k : Nat) (hk : k ≤ n)
    (hm : total a n = len * cap) (hc : ∀ i < n, a i ≤ cap) :
    total a k ≤ min k len * cap := by
  by_cases h : k ≤ len
  · rw [Nat.min_eq_left h]
    exact total_le_cap a k cap (fun i hi => hc i (by omega))
  · rw [Nat.min_eq_right (by omega : len ≤ k), ← hm]
    exact total_mono a hk

#print axioms sharp
#print axioms exact_count

end RankBound
