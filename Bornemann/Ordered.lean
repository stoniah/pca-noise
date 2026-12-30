import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring

/-!
The finite selection argument in edge-ordered.md, §1, equation (1) and the
signs before and after (4). Indices start at zero, ranks at one. No density,
Pfaffian, differentiability or limit assumption enters these identities.
-/

namespace Bornemann

open Finset

/-- Sum of the one-based ranks of the selected columns. -/
def ranks (s : Finset ℕ) : ℕ := ∑ j ∈ s, (j + 1)

/-- Inversions of the stable move to the front. Each selected j crosses
exactly the unselected positions strictly before j. -/
def crossings (s : Finset ℕ) : ℕ := ∑ j ∈ s, (range j \ s).card

private theorem omit_later (s : Finset ℕ) {j a : ℕ} (hj : j ≤ a) :
    range j \ insert a s = range j \ s := by
  ext i
  simp only [mem_sdiff, mem_range, mem_insert]
  by_cases h : i < j
  · simp [h, ne_of_lt (lt_of_lt_of_le h hj)]
  · simp [h]

/-- Twice the rank sum equals twice the inversion count plus m(m+1).
This form has no truncated subtraction or division. -/
theorem rank_balance (s : Finset ℕ) :
    2 * ranks s = 2 * crossings s + s.card * (s.card + 1) := by
  refine induction_on_max s (by simp [ranks, crossings]) ?_
  intro a t ha ih
  have hn : a ∉ t := fun h => lt_irrefl a (ha a h)
  have ht : t ⊆ range a := fun i hi => mem_range.mpr (ha i hi)
  have hc : t.card ≤ a := by simpa using card_le_card ht
  have hcross : crossings (insert a t) = a - t.card + crossings t := by
    unfold crossings
    rw [sum_insert hn, omit_later t (le_refl a), card_sdiff ht, card_range]
    exact congrArg (fun x => a - t.card + x)
      (sum_congr rfl fun j hj => congrArg card (omit_later t (ha j hj).le))
  have hr : ranks (insert a t) = a + 1 + ranks t := by
    simp only [ranks, sum_insert hn]
  rw [hr, hcross, card_insert_of_not_mem hn, show
    (t.card + 1) * (t.card + 1 + 1) = t.card * (t.card + 1) + 2 * (t.card + 1) by ring]
  omega

variable {R : Type*} [CommRing R]

/-- The factor on either side of the expectation in edge-ordered.md (1). -/
def weight (w : R) (k : ℕ) : R :=
  ∏ j ∈ range k, (1 + (-1 : R) ^ (j + 1) * w)

private theorem sign_twice (k : ℕ) : (-1 : R) ^ (2 * k) = 1 := by
  rw [pow_mul]
  simp

/-- Adjacent factors have opposite signs for either starting parity. -/
theorem weight_pair (w : R) (k : ℕ) :
    weight w (k + 2) = weight w k * (1 - w ^ 2) := by
  have hs : ((-1 : R) ^ (k + 1)) ^ 2 = 1 := by
    rw [← pow_mul, Nat.mul_comm]
    exact sign_twice _
  unfold weight
  rw [prod_range_succ, prod_range_succ, mul_assoc, pow_succ (-1 : R) (k + 1)]
  congr 1
  calc
    _ = 1 - ((-1 : R) ^ (k + 1)) ^ 2 * w ^ 2 := by ring
    _ = _ := by rw [hs, one_mul]

theorem weight_parity (w : R) : ∀ k : ℕ,
    weight w k = (1 - w ^ 2) ^ (k / 2) * (1 - w) ^ (k % 2)
  | 0 => by simp [weight]
  | 1 => by simp [weight, sub_eq_add_neg]
  | k + 2 => by
    rw [weight_pair, weight_parity w k, show (k + 2) / 2 = k / 2 + 1 by omega,
      show (k + 2) % 2 = k % 2 by omega, pow_succ]
    ring

/-- Full signed-subset expansion, for every count and every commutative ring. -/
theorem weight_subsets (w : R) (k : ℕ) :
    weight w k = ∑ s ∈ (range k).powerset, (-1 : R) ^ ranks s * w ^ s.card := by
  unfold weight
  rw [prod_one_add]
  refine sum_congr rfl fun s _ => ?_
  rw [prod_mul_distrib, prod_pow_eq_pow_sum, prod_const]
  rfl

/-- The triangular exponent has the parity of the number of skew pairs,
including the border for odd m. -/
theorem triangular_sign : ∀ m : ℕ,
    (-1 : R) ^ (m * (m + 1) / 2) = (-1 : R) ^ ((m + m % 2) / 2)
  | 0 => by rfl
  | 1 => by rfl
  | m + 2 => by
    have e : (m + 2) * (m + 2 + 1) = m * (m + 1) + 2 * (2 * (m + 1) + 1) := by ring
    rw [e, show (m * (m + 1) + 2 * (2 * (m + 1) + 1)) / 2 =
        m * (m + 1) / 2 + (2 * (m + 1) + 1) by omega,
      show (m + 2 + (m + 2) % 2) / 2 = (m + m % 2) / 2 + 1 by omega,
      pow_add, triangular_sign m, pow_add (-1 : R) (2 * (m + 1)) 1,
      sign_twice, one_mul, pow_add]

/-- The subset sign times the stable move sign is exactly the sign
appearing on the right of (4), for both even and odd subset sizes. -/
theorem selection_sign (s : Finset ℕ) :
    (-1 : R) ^ ranks s * (-1 : R) ^ crossings s =
      (-1 : R) ^ ((s.card + s.card % 2) / 2) := by
  have h := rank_balance s
  rw [← pow_add, show ranks s + crossings s =
    2 * crossings s + s.card * (s.card + 1) / 2 by omega, pow_add,
    sign_twice, one_mul, triangular_sign]

end Bornemann
