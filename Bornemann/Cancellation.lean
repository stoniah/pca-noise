import Mathlib.Algebra.MvPolynomial.Funext
import Mathlib.Tactic.Ring

/-!
Power sums after (8) in edge-contour.md §4. The variable X i stands for P_(i+1).
We assume a single stable polynomial over a characteristic-zero field. Cancellation
is tested on actual lists of nodes. No independence of their power sums is assumed.
-/

noncomputable section

namespace Bornemann.Cancellation

open MvPolynomial

variable {K : Type*} [Field K]

abbrev Point (K : Type*) := ℕ → K

/-- Translation with arbitrary multiplicity a. -/
def line {ι : Type*} (x v : ι → K) (a : K) : ι → K := fun i => x i + a * v i

/-- Power sums of one node, with a fixed coordinate multiplier. -/
def curve (d : Point K) (t : K) : Point K := fun i => d i * t^(i+1)

private def Moves (S : Point K → Prop) (v : Point K) : Prop :=
  ∀ x, S x → ∀ a : K, S (line x v a)

private theorem difference {S : Point K → Prop} {v w : Point K}
    (hv : Moves S v) (hw : Moves S w) (b : K) :
    Moves S (fun i => v i - b * w i) := by
  intro x hx a
  have he : line x (fun i => v i - b * w i) a = line (line x v a) w (-(a*b)) := by
    funext i
    simp only [line]
    ring
  rw [he]
  exact hw _ (hv _ hx _) _

variable [CharZero K]

private theorem distinct (i j : ℕ) (hne : i ≠ j) :
    (2 : K)^(i+1) ≠ 2^(j+1) := by
  intro he
  have h : ((2^(i+1) : ℕ) : K) = ((2^(j+1) : ℕ) : K) := by
    simpa only [Nat.cast_pow, Nat.cast_ofNat] using he
  exact hne (Nat.succ.inj (Nat.pow_right_injective (by decide : 2 ≤ 2)
    (Nat.cast_injective h)))

/-- Form a direction with a pivot at i, annihilating the other specified coordinates.
Each subtraction uses one more geometric sample. -/
private theorem pivot (S : Point K → Prop) (i : ℕ) (s : Finset ℕ) (hi : i ∉ s)
    (d : Point K) (hd : d i ≠ 0)
    (hm : ∀ k : ℕ, k ≤ s.card → Moves S (curve d (2^k))) :
    ∃ v, Moves S v ∧ v i ≠ 0 ∧ (∀ j ∈ s, v j = 0) ∧ (∀ j, d j = 0 → v j = 0) := by
  induction s using Finset.induction_on generalizing d with
  | empty =>
    refine ⟨curve d (2^0), hm 0 (Nat.zero_le _), ?_, by simp, ?_⟩
    · simpa [curve] using hd
    · intro j hj
      simp [curve, hj]
  | @insert j s hj ih =>
    rw [Finset.card_insert_of_not_mem hj] at hm
    simp only [Finset.mem_insert, not_or] at hi
    let e : Point K := fun l => d l * (2^(l+1) - 2^(j+1))
    have he : e i ≠ 0 := mul_ne_zero hd (sub_ne_zero.mpr (distinct _ _ hi.1))
    have hstep : ∀ k : ℕ, k ≤ s.card → Moves S (curve e (2^k)) := by
      intro k hk
      have hh := difference (hm (k+1) (by omega)) (hm k (by omega)) (2^(j+1))
      have heq : curve e (2^k) =
          fun l => curve d (2^(k+1)) l - 2^(j+1) * curve d (2^k) l := by
        funext l
        simp only [curve, e, pow_succ (2 : K) k, mul_pow]
        ring
      rw [heq]
      exact hh
    obtain ⟨v, hmv, hvi, hvs, hvz⟩ := ih hi.2 e he hstep
    refine ⟨v, hmv, hvi, ?_, ?_⟩
    · intro l hl
      rcases Finset.mem_insert.mp hl with rfl | hl
      · exact hvz _ (by simp [e])
      · exact hvs _ hl
    · intro l hl
      exact hvz _ (by simp [e, hl])

private theorem reach {S : Point K → Prop} (d x y : Point K) (hx : S x)
    (s : Finset ℕ) (hd : ∀ i ∈ s, d i ≠ 0)
    (hm : ∀ k : ℕ, k < s.card → Moves S (curve d (2^k))) :
    ∃ z, S z ∧ (∀ i ∈ s, z i = y i) ∧ (∀ i, d i = 0 → z i = x i) := by
  induction s using Finset.induction_on with
  | empty => exact ⟨x, hx, by simp, by simp⟩
  | @insert i s hi ih =>
    rw [Finset.card_insert_of_not_mem hi] at hm
    obtain ⟨z, hz, hzs, hzz⟩ := ih (fun j hj => hd j (Finset.mem_insert_of_mem hj))
      (fun k hk => hm k (by omega))
    obtain ⟨v, hv, hvi, hvs, hvz⟩ := pivot S i s hi d (hd i (Finset.mem_insert_self _ _))
      (fun k hk => hm k (by omega))
    refine ⟨_, hv z hz ((y i - z i) / v i), ?_, ?_⟩
    · intro j hj
      rcases Finset.mem_insert.mp hj with rfl | hj
      · simp only [line, div_mul_cancel₀ _ hvi]
        ring
      · simp [line, hvs j hj, hzs j hj]
    · intro j hj
      simp [line, hvz j hj, hzz j hj]

def restrictLine {ι : Type*} (p : MvPolynomial ι K) (x v : ι → K) : Polynomial K :=
  eval₂Hom Polynomial.C (fun i =>
    Polynomial.C (x i) + Polynomial.X * Polynomial.C (v i)) p

omit [CharZero K] in
theorem line_eval {ι : Type*} (p : MvPolynomial ι K) (x v : ι → K) (t : K) :
    Polynomial.eval t (restrictLine p x v) = eval (line x v t) p := by
  unfold restrictLine
  induction p using MvPolynomial.induction_on with
  | C r => simp
  | add f g hf hg => simp only [map_add, Polynomial.eval_add, hf, hg]
  | mul_X f i hf =>
    rw [map_mul, Polynomial.eval_mul, hf, map_mul, eval_X]
    simp [line]
    exact Or.inl (mul_comm _ _)

omit [CharZero K] in
theorem line_degree {ι : Type*} (p : MvPolynomial ι K) (x v : ι → K) :
    (restrictLine p x v).natDegree ≤ p.totalDegree := by
  unfold restrictLine
  conv_lhs => rw [as_sum p, map_sum]
  apply Polynomial.natDegree_sum_le_of_forall_le
  intro m hm
  rw [monomial_eq, map_mul, eval₂Hom_C]
  refine Polynomial.natDegree_mul_le.trans ?_
  rw [Polynomial.natDegree_C, zero_add]
  simp only [Finsupp.prod, map_prod, map_pow, eval₂Hom_X']
  refine (Polynomial.natDegree_prod_le _ _).trans (le_trans ?_ (le_totalDegree hm))
  apply Finset.sum_le_sum
  intro i _
  refine Polynomial.natDegree_pow_le.trans ?_
  have hn : (Polynomial.C (x i) + Polynomial.X * Polynomial.C (v i)).natDegree ≤ 1 := by
    refine (Polynomial.natDegree_add_le _ _).trans (max_le ?_ ?_)
    · simp
    · exact Polynomial.natDegree_mul_le.trans (by simp)
  simpa only [mul_one] using Nat.mul_le_mul_left (m i) hn

/-- Equality on integer multiples of one direction extends to the whole line. -/
private theorem line_const (p : MvPolynomial ℕ K) (x v : Point K) (c : K)
    (h : ∀ n : ℕ, eval (line x v n) p = c) (a : K) :
    eval (line x v a) p = c := by
  have he : restrictLine p x v = Polynomial.C c := by
    apply Polynomial.eq_of_infinite_eval_eq
    refine (Set.infinite_range_of_injective (Nat.cast_injective (R := K))).mono ?_
    rintro _ ⟨n, rfl⟩
    exact (line_eval _ _ _ _).trans ((h n).trans Polynomial.eval_C.symm)
  rw [← line_eval, he, Polynomial.eval_C]

open scoped Classical

/-- The active indices of a finite polynomial for a given moment curve. -/
def active (p : MvPolynomial ℕ K) (d : Point K) : Finset ℕ :=
  p.vars.filter fun i => d i ≠ 0

/-- A polynomial constant on the sums of a finite set of directions is constant
on the entire corresponding coordinate slice. Repetitions are essential. -/
private theorem extend (p : MvPolynomial ℕ K) (d x y : Point K) (c : K)
    (hy : ∀ i, d i = 0 → y i = x i)
    (h : ∀ ks : List (Fin (active p d).card),
      eval (x + (ks.map fun k => curve d (2^k.val)).sum) p = c) : eval y p = c := by
  let dir := fun k : Fin (active p d).card => curve d (2^k.val)
  let S := fun z : Point K => ∀ ks : List (Fin (active p d).card),
    eval (z + (ks.map dir).sum) p = c
  have hm : ∀ k : ℕ, k < (active p d).card → Moves S (curve d (2^k)) := by
    intro k hk z hz a ks
    let v := dir ⟨k, hk⟩
    have line_eq : line z (curve d (2^k)) a + (ks.map dir).sum =
        line (z + (ks.map dir).sum) v a := by
      funext i
      simp only [line, Pi.add_apply, v, dir, add_right_comm]
    rw [line_eq]
    refine line_const p _ _ c (fun n => ?_) a
    have aux := hz (ks ++ List.replicate n ⟨k,hk⟩)
    rw [List.map_append, List.sum_append, List.map_replicate, List.sum_replicate,
      ← add_assoc] at aux
    have hs : line (z + (ks.map dir).sum) v n =
        z + (ks.map dir).sum + n • dir ⟨k, hk⟩ := by
      funext i
      simp [line, v, nsmul_eq_mul]
    rw [hs]
    exact aux
  obtain ⟨z, hz, hzs, hzz⟩ := reach (S := S) d x y h (active p d)
    (by simp [active]) hm
  have he : eval y p = eval z p := by
    apply eval₂Hom_congr' rfl _ rfl
    intro i hi _
    by_cases hdi : d i = 0
    · exact (hy i hdi).trans (hzz i hdi).symm
    · exact (hzs i (Finset.mem_filter.mpr ⟨hi,hdi⟩)).symm
  rw [he]
  simpa using hz []

/-- Coordinate i is the positive power sum P_(i+1), with no P_0. -/
def moments (xs : List K) : Point K := (xs.map (curve (fun _ => 1))).sum

omit [CharZero K] in
theorem moments_apply (xs : List K) (i : ℕ) :
    moments xs i = (xs.map fun t => t^(i+1)).sum := by
  induction xs with
  | nil => simp [moments]
  | cons a xs ih =>
    simp [moments, curve] at ih ⊢
    exact ih

/-- Lists of nodes separate polynomials in the formal power sums. -/
theorem moments_injective (p q : MvPolynomial ℕ K)
    (h : ∀ xs : List K, eval (moments xs) p = eval (moments xs) q) : p = q := by
  letI : Infinite K := Infinite.of_injective _ (Nat.cast_injective (R := K))
  apply MvPolynomial.funext
  intro y
  rw [← sub_eq_zero, ← map_sub]
  apply extend (p-q) (fun _ => 1) 0 y 0 (by simp)
  intro ks
  have hh := h (ks.map fun k => (2 : K)^k.val)
  simp only [moments, List.map_map, Function.comp_def] at hh
  rw [zero_add, map_sub, sub_eq_zero]
  exact hh

/-- Odd numerical indices stand for even exponents. -/
def mask (K : Type*) [Field K] : Point K := fun i => if i % 2 = 0 then 0 else 2

def tests (p : MvPolynomial ℕ K) : ℕ := (active p (mask K)).card

theorem tests_eq (p : MvPolynomial ℕ K) :
    tests p = (p.vars.filter fun i => i % 2 = 1).card := by
  unfold tests active
  congr 1
  ext i
  by_cases hi : i % 2 = 0
  · simp [mask, hi]
  · have hi' : i % 2 = 1 := by omega
    simp [mask, hi', two_ne_zero]

omit [CharZero K] in
private theorem append_pair (xs : List K) (u : K) :
    moments (u :: -u :: xs) = moments xs + curve (mask K) u := by
  funext i
  simp only [moments_apply, List.map_cons, List.sum_cons, Pi.add_apply, curve, mask]
  by_cases hi : i % 2 = 0
  · have hn : (-u)^(i+1) = -(u^(i+1)) := by
      rw [show i+1 = 2*(i/2)+1 by omega, pow_succ, pow_mul, neg_sq, ← pow_mul, mul_neg, ← pow_succ]
    rw [if_pos hi, hn]
    ring
  · have hn : (-u)^(i+1) = u^(i+1) := by
      rw [show i+1 = 2*((i+1)/2) by omega, pow_mul, neg_sq, pow_mul]
    rw [if_neg hi, hn]
    ring

/-- Use k = 0,...,tests(p)-1. Base lists are arbitrary here, bounded in FiniteCheck. -/
def Sampled (p : MvPolynomial ℕ K) : Prop :=
  ∀ (xs : List K) (k : ℕ), k < tests p →
    eval (moments ((2:K)^k :: -(2:K)^k :: xs)) p = eval (moments xs) p

def Cancels (p : MvPolynomial ℕ K) : Prop :=
  ∀ (xs : List K) (u : K),
    eval (moments (u :: -u :: xs)) p = eval (moments xs) p

/-- Delete even power sums and reindex P_(2r+1) by r as in Descent.Word. -/
def oddPart (p : MvPolynomial ℕ K) : MvPolynomial ℕ K :=
  eval₂Hom C (fun i => if i % 2 = 0 then X (i/2) else 0) p

omit [CharZero K] in
theorem oddPart_eval (p : MvPolynomial ℕ K) (x : Point K) :
    eval x (oddPart p) = eval (fun i => if i % 2 = 0 then x (i/2) else 0) p := by
  unfold oddPart
  induction p using MvPolynomial.induction_on with
  | C r => simp
  | add f g hf hg => simp only [map_add, hf, hg]
  | mul_X f i hf =>
    rw [map_mul, map_mul, hf, eval₂Hom_X', map_mul, eval_X]
    split <;> simp

/-- Sampled cancellation suffices for arbitrary changes to every even moment.
The starting point is still required to be a genuine list of nodes here. -/
theorem arbitrary_even (p : MvPolynomial ℕ K) (h : Sampled p)
    (xs : List K) (y : Point K) (hy : ∀ i, i % 2 = 0 → y i = moments xs i) :
    eval y p = eval (moments xs) p := by
  refine extend p (mask K) (moments xs) y _ ?_ ?_
  · intro i hi
    apply hy
    by_contra hn
    simp [mask, hn, two_ne_zero] at hi
  · intro ks
    clear hy
    induction ks generalizing xs with
    | nil => simp
    | cons k ks ih =>
      have hk := h xs k.val k.isLt
      rw [List.map_cons, List.sum_cons, ← add_assoc, ← append_pair]
      exact (ih _).trans hk

/-- Exact polynomial identity, including all coefficients. -/
theorem sampled_reduction (p : MvPolynomial ℕ K) (h : Sampled p) :
    p = rename (fun r : ℕ => 2*r) (oddPart p) := by
  apply moments_injective
  intro xs
  rw [eval_rename, oddPart_eval]
  symm
  apply arbitrary_even p h
  intro i hi
  simp [hi, show 2*(i/2) = i by omega]

omit [CharZero K] in
theorem odd_cancels (q : MvPolynomial ℕ K) :
    Cancels (rename (fun r : ℕ => 2*r) q) := by
  intro xs u
  rw [eval_rename, eval_rename, append_pair]
  congr 2
  funext i
  simp [curve, mask]

omit [CharZero K] in
theorem sampled_of_cancels {p : MvPolynomial ℕ K} (h : Cancels p) : Sampled p :=
  fun xs k _ => h xs (2^k)

theorem cancellation_iff (p : MvPolynomial ℕ K) :
    Cancels p ↔ Sampled p := by
  refine ⟨sampled_of_cancels, fun h => ?_⟩
  rw [sampled_reduction p h]
  exact odd_cancels _

theorem odd_representation (p : MvPolynomial ℕ K) (h : Cancels p) :
    ∃! q : MvPolynomial ℕ K, p = rename (fun r : ℕ => 2*r) q := by
  refine ⟨oddPart p, sampled_reduction p (sampled_of_cancels h), fun q hq => ?_⟩
  apply rename_injective (fun r : ℕ => 2*r) (by intro i j hij; dsimp at hij; omega)
  exact hq.symm.trans (sampled_reduction p (sampled_of_cancels h))

/-! A genuinely finite version. For each of the first n powers of two
we can put between 0 and D copies of that node in the base list. -/

/-- Cartesian grid of attainable moments, formed from multiplicities. -/
def grid (D : ℕ) (E : Point K → Prop) : ℕ → Point K → Prop
  | 0, x => E x
  | n+1, x => ∀ m : Fin (D+1), grid D E n (line x (curve (fun _ => 1) (2^n)) m.val)

/-- At the given base moments x the shift u is invisible. -/
def agrees (p : MvPolynomial ℕ K) (u x : Point K) : Prop :=
  eval (x + u) p = eval x p

private theorem grid_extend (p : MvPolynomial ℕ K) (u : Point K) (n : ℕ)
    (x v : Point K)
    (h : ∀ m : Fin (p.totalDegree+1), grid p.totalDegree (agrees p u) n (line x v m.val))
    (a : K) : grid p.totalDegree (agrees p u) n (line x v a) := by
  induction n generalizing x with
  | zero =>
    simp only [grid, agrees] at h ⊢
    have swap (t : K) : line x v t + u = line (x+u) v t := by
      funext i
      simp only [line, Pi.add_apply, add_right_comm]
    have he : restrictLine p (x+u) v - restrictLine p x v = 0 := by
      apply Polynomial.eq_zero_of_natDegree_lt_card_of_eval_eq_zero _
        (f := fun m : Fin (p.totalDegree+1) => (m.val : K))
      · exact fun _ _ he => Fin.ext (Nat.cast_injective he)
      · intro m
        rw [Polynomial.eval_sub, line_eval, line_eval, ← swap, h m, sub_self]
      · rw [Fintype.card_fin]
        exact Nat.lt_succ_of_le ((Polynomial.natDegree_sub_le _ _).trans
          (max_le (line_degree _ _ _) (line_degree _ _ _)))
    rw [swap, ← line_eval, ← line_eval, sub_eq_zero.mp he]
  | succ n ih =>
    intro m
    have swap (t : K) : line (line x v t) (curve (fun _ => 1) (2^n)) m.val =
        line (line x (curve (fun _ => 1) (2^n)) m.val) v t := by
      funext i
      simp only [line, add_right_comm]
    rw [swap]
    apply ih
    intro l
    rw [← swap]
    exact h l m

private theorem grid_moves (p : MvPolynomial ℕ K) (u : Point K) (n k : ℕ)
    (hk : k < n) :
    Moves (grid p.totalDegree (agrees p u) n) (curve (fun _ => 1) (2^k)) := by
  induction n with
  | zero => omega
  | succ n ih =>
    intro x hx a m
    by_cases hn : k = n
    · subst k
      have he : line (line x (curve (fun _ => 1) (2^n)) a) (curve (fun _ => 1) (2^n)) m.val =
          line x (curve (fun _ => 1) (2^n)) (a + m.val) := by
        funext i
        simp only [line, add_mul, add_assoc]
      rw [he]
      exact grid_extend p u n x _ hx _
    · have he : line (line x (curve (fun _ => 1) (2^k)) a) (curve (fun _ => 1) (2^n)) m.val =
          line (line x (curve (fun _ => 1) (2^n)) m.val) (curve (fun _ => 1) (2^k)) a := by
        funext i
        simp only [line, add_right_comm]
      rw [he]
      exact ih (by omega) _ (hx m) _

omit [CharZero K] in
private theorem grid_zero {E : Point K → Prop} {x : Point K} {D n : ℕ}
    (h : grid D E n x) : E x := by
  induction n with
  | zero => exact h
  | succ n ih =>
    apply ih
    have he : line x (curve (fun _ => 1) (2^n)) (↑(0 : Fin (D+1)).val) = x := by
      funext i
      simp [line]
    exact he ▸ h 0

/-- At most tests(p) * (totalDegree(p)+1)^|vars(p)| field equalities. -/
def FiniteCheck (p : MvPolynomial ℕ K) : Prop :=
  ∀ k : Fin (tests p), grid p.totalDegree (agrees p (curve (mask K) (2^k.val))) p.vars.card 0

theorem finite_suffices (p : MvPolynomial ℕ K) (h : FiniteCheck p) : Sampled p := by
  intro xs k hk
  let u := curve (mask K) (2^k)
  obtain ⟨z, hz, he, _⟩ := reach (S := grid p.totalDegree (agrees p u) p.vars.card)
    (fun _ => 1) 0 (moments xs) (h ⟨k, hk⟩) p.vars (by simp) (grid_moves p u p.vars.card)
  rw [append_pair]
  have h₁ : eval (moments xs + u) p = eval (z + u) p := by
    apply eval₂Hom_congr' rfl _ rfl
    intro i hi _
    simp [he i hi]
  have h₂ : eval z p = eval (moments xs) p :=
    eval₂Hom_congr' rfl (fun i hi _ => he i hi) rfl
  exact h₁.trans ((grid_zero hz).trans h₂)

theorem finite_iff (p : MvPolynomial ℕ K) : FiniteCheck p ↔ Cancels p := by
  refine ⟨fun h => (cancellation_iff p).mpr (finite_suffices p h), fun h k => ?_⟩
  let t := (2 : K)^k.val
  have all (n : ℕ) (xs : List K) :
      grid p.totalDegree (agrees p (curve (mask K) t)) n (moments xs) := by
    induction n generalizing xs with
    | zero =>
      rw [grid, agrees, ← append_pair]
      exact h xs t
    | succ n ih =>
      intro m
      have he : line (moments xs) (curve (fun _ => 1) (2^n)) m.val =
          moments (xs ++ List.replicate m.val (2^n : K)) := by
        funext i
        simp [moments, line, List.sum_replicate, nsmul_eq_mul]
      rw [he]
      exact ih _
  simpa only [moments, List.map_nil, List.sum_nil] using all p.vars.card []

end Bornemann.Cancellation
