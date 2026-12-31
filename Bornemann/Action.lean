import Bornemann.Completeness

/-!
The full letters of edge-exterior.md §3 and the reduction in §5.
Build the derivation by locally finite sums of creation-contraction pairs.
The bracket in (5) is a separate analytic issue.
-/

noncomputable section

namespace Bornemann.Neutral.Fock

open Exterior Finset Endpoint Profile

def trunc (r n : ℕ) : Module.End ℚ Space :=
  ∑ i ∈ range n, ∑ l ∈ range (i+2*r+2), drift (K := ℚ) r i l • (E l * I i)

theorem trunc_stable (r : ℕ) (x : Space) :
    ∃ v : Space, ∃ a : ℕ, ∀ n ≥ a, trunc r n x = v := by
  obtain ⟨a,ha⟩ := finite_I x
  refine ⟨trunc r a x, a, fun n hn => ?_⟩
  simp only [trunc, LinearMap.sum_apply]
  symm
  apply sum_subset (range_mono hn)
  intro i _ hi
  rw [mem_range] at hi
  simp only [LinearMap.smul_apply, Module.End.mul_apply, ha i (by omega), map_zero,
    smul_zero, sum_const_zero]

def limit (r : ℕ) (x : Space) := (trunc_stable r x).choose

theorem limit_spec (r : ℕ) (x : Space) :
    ∃ a : ℕ, ∀ n ≥ a, trunc r n x = limit r x :=
  (trunc_stable r x).choose_spec

def delta (r : ℕ) : Module.End ℚ Space where
  toFun := limit r
  map_add' x y := by
    obtain ⟨a,ha⟩ := limit_spec r x
    obtain ⟨b,hb⟩ := limit_spec r y
    obtain ⟨c,hc⟩ := limit_spec r (x+y)
    let n := a+b+c
    rw [← ha n (by unfold n; omega), ← hb n (by unfold n; omega),
      ← hc n (by unfold n; omega), map_add]
  map_smul' t x := by
    obtain ⟨a,ha⟩ := limit_spec r x
    obtain ⟨b,hb⟩ := limit_spec r (t • x)
    rw [← ha (a+b) (by omega), ← hb (a+b) (by omega), map_smul, RingHom.id_apply]

theorem delta_spec (r : ℕ) (x : Space) :
    ∃ a : ℕ, ∀ n ≥ a, trunc r n x = delta r x := limit_spec r x

theorem delta_one (r : ℕ) : delta r 1 = 0 := by
  obtain ⟨a,ha⟩ := delta_spec r 1
  rw [← ha a le_rfl]
  simp only [trunc, LinearMap.sum_apply, LinearMap.smul_apply, Module.End.mul_apply,
    I_one, map_zero, smul_zero, sum_const_zero]

theorem matrix_unit (i j l : ℕ) (x : Space) :
    E l (I i (E j x)) - E j (E l (I i x)) = if j = i then E l x else 0 := by
  rw [eq_neg_of_add_eq_zero_left (EE j l (I i x)), sub_neg_eq_add, add_comm,
    ← map_add, EI]
  split <;> simp

/-- All replacement coefficients, including the terms below the top degree. -/
theorem delta_E (r j : ℕ) (x : Space) :
    delta r (e j * x) =
    (∑ l ∈ range (j+2*r+2), drift (K := ℚ) r j l • (e l * x)) + e j * delta r x := by
  obtain ⟨a,ha⟩ := delta_spec r (E j x)
  obtain ⟨b,hb⟩ := delta_spec r x
  let n := a+b+j+1
  change delta r (E j x) = _ + E j (delta r x)
  rw [← ha n (by unfold n; omega), ← hb n (by unfold n; omega),
    ← sub_eq_iff_eq_add]
  simp only [trunc, LinearMap.sum_apply, LinearMap.smul_apply, Module.End.mul_apply,
    map_sum, map_smul, ← sum_sub_distrib, ← smul_sub, matrix_unit]
  rw [sum_eq_single_of_mem j (mem_range.mpr (by unfold n; omega))]
  · simp only [if_true, E_apply]
  · intro i _ hi
    simp [Ne.symm hi]

private theorem append_pair (u v : Pairs) :
    word e (u ++ v) = word e u * word e v := by
  induction u with
  | nil => simp [word]
  | cons a u ih =>
    obtain ⟨i,j⟩ := a
    simp [word, ih, mul_assoc]

theorem delta_hits (r : ℕ) (u w : Pairs) :
    word e u * delta r (word e w) = hits e r (drift (K := ℚ) r) u w := by
  induction w generalizing u with
  | nil => rw [word, delta_one, mul_zero, hits]
  | cons a w ih =>
    obtain ⟨i,j⟩ := a
    rw [hits, ← ih, word, mul_assoc (e i) (e j), delta_E, delta_E]
    simp only [append_pair, word, mul_one, mul_add, mul_sum, mul_smul_comm, mul_assoc, add_assoc]

def full (r : ℕ) : Module.End ℚ Space :=
  Algebra.lmul ℚ Space (biv e (variation (K := ℚ) r) (2*r+1)) + delta r

theorem letter_full (r : ℕ) (w : Pairs) :
    full r (word e w) = letter e r (variation (K := ℚ) r) (drift r) w := by
  have t := delta_hits r [] w
  rw [word, one_mul] at t
  change _ * _ + delta r (word e w) = _
  rw [t, letter]

theorem letters : Letters e up full := ⟨letter_top, letter_full⟩

end Bornemann.Neutral.Fock
