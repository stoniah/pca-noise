import Bornemann.Cancellation
import Bornemann.Leading

/-!
Bridge from (8) to the input words and derivative bound of (9).
Assume one stable polynomial, sampled pair cancellation, the degree pattern
on dilating actual lists of nodes and the value on the empty list.
-/

noncomputable section

namespace Bornemann.Cancellation

open MvPolynomial
open Descent (Word weight Output operator Slot)

variable {K : Type*} [Field K]

abbrev Powers := ℕ →₀ ℕ

/-- Weight before eliminating any variables. X i represents P_(i+1). -/
def degreeOf (m : Powers) : ℕ := m.sum fun i e => (i+1)*e

/-- Dilation of an insertion on each finite node list has only the powers
2l, 2l-3, ... . No condition on the support in formal power sums is imposed. -/
def Dilates (p : MvPolynomial ℕ K) (l : ℕ) : Prop :=
  ∀ xs : List K, ∃ f : Polynomial K,
    (∀ t : K, Polynomial.eval t f = eval (moments (xs.map (t * ·))) p) ∧
    ∀ n : ℕ, f.coeff n ≠ 0 → ∃ b : ℕ, n + 3*b = 2*l

private def radial (p : MvPolynomial ℕ K) (xs : List K) : Polynomial K :=
  ∑ m ∈ p.support, Polynomial.monomial (degreeOf m)
    (coeff m p * ∏ i ∈ m.support, moments xs i ^ m i)

private theorem radial_eval (p : MvPolynomial ℕ K) (xs : List K) (t : K) :
    Polynomial.eval t (radial p xs) = eval (moments (xs.map (t * ·))) p := by
  have he (i : ℕ) : moments (xs.map (t * ·)) i = t^(i+1) * moments xs i := by
    simp only [moments_apply, List.map_map, Function.comp_def, mul_pow, List.sum_map_mul_left]
  rw [radial, Polynomial.eval_finset_sum, eval_eq]
  refine Finset.sum_congr rfl fun m _ => ?_
  simp only [he, Polynomial.eval_monomial, mul_pow, Finset.prod_mul_distrib,
    ← pow_mul, Finset.prod_pow_eq_pow_sum, degreeOf, Finsupp.sum]
  ring

private def slice (p : MvPolynomial ℕ K) (n : ℕ) : MvPolynomial ℕ K :=
  ∑ m ∈ p.support.filter (fun m => degreeOf m = n), monomial m (coeff m p)

private theorem slice_eval (p : MvPolynomial ℕ K) (xs : List K) (n : ℕ) :
    eval (moments xs) (slice p n) = (radial p xs).coeff n := by
  rw [slice, map_sum, radial, Polynomial.finset_sum_coeff, Finset.sum_filter]
  simp only [Polynomial.coeff_monomial, eval_monomial, Finsupp.prod]

variable [CharZero K]

/-- Passing from dilation on actual nodes to formal support cannot introduce
a new degree by cancellation. -/
theorem degree_support {p : MvPolynomial ℕ K} {l : ℕ} (h : Dilates p l)
    {m : Powers} (hm : m ∈ p.support) : ∃ b : ℕ, degreeOf m + 3*b = 2*l := by
  letI : Infinite K := Infinite.of_injective _ (Nat.cast_injective (R := K))
  by_contra hb
  have hs : slice p (degreeOf m) = 0 := by
    apply moments_injective
    intro xs
    obtain ⟨f, hf, hs⟩ := h xs
    have hr : radial p xs = f :=
      Polynomial.funext fun t => (radial_eval p xs t).trans (hf t).symm
    rw [slice_eval, map_zero, hr]
    exact of_not_not fun hne => hb (hs _ hne)
  have hc := congrArg (coeff m) hs
  rw [coeff_zero, slice, coeff_sum] at hc
  simp only [coeff_monomial, Finset.sum_ite_eq', Finset.mem_filter, hm,
    true_and, if_true] at hc
  exact mem_support_iff.mp hm hc

/-- Expand positive multiplicities to an ordinary list with repetitions.
The enumeration order is irrelevant to a symmetric functional. -/
def word (m : Powers) : Word :=
  m.support.toList.flatMap fun i => List.replicate (m i) i

theorem word_eval {V : Type*} [CommMonoid V] (m : Powers) (z : ℕ → V) :
    ((word m).map z).prod = ∏ i ∈ m.support, z i ^ m i := by
  rw [word, List.map_flatMap]
  simp only [List.map_replicate, List.flatMap_def,
    List.prod_flatten, List.map_map, Function.comp_def, List.prod_replicate,
    Finset.prod_map_toList]

theorem word_nil (m : Powers) : word m = [] ↔ m = 0 := by
  constructor
  · intro hn
    rw [word, List.flatMap_eq_nil_iff] at hn
    ext i
    by_contra hi
    have hm : i ∈ m.support := Finsupp.mem_support_iff.mpr hi
    exact hi ((List.replicate_eq_nil_iff _).mp (hn i (Finset.mem_toList.mpr hm)))
  · rintro rfl
    simp [word]

private theorem double_injective : Function.Injective (fun i : ℕ => 2*i) := by
  intro i j h
  dsimp at h
  omega

theorem word_weight (m : Powers) :
    weight (word m) = degreeOf (m.mapDomain (fun i => 2*i)) := by
  rw [degreeOf, Finsupp.sum_mapDomain_index_inj double_injective]
  rw [weight, word, List.length_flatMap]
  simp only [List.length_replicate, List.flatMap_def,
    List.sum_flatten, List.map_map, Function.comp_def, List.sum_replicate, smul_eq_mul,
    Finset.sum_map_toList, Finsupp.sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  ring

/-- The order-l assumptions on the stable polynomial. At zero order the
empty word is allowed. At positive orders the empty list must give zero. -/
structure Insertion (p : MvPolynomial ℕ K) (l : ℕ) : Prop where
  cancel : Sampled p
  dilation : Dilates p l
  empty : 0 < l → eval (moments []) p = 0

theorem inserted_support {p : MvPolynomial ℕ K} {l : ℕ} (h : Insertion p l)
    {m : Powers} (hm : m ∈ (oddPart p).support) :
    (∃ b : ℕ, weight (word m) + 3*b = 2*l) ∧ (word m = [] → l = 0) := by
  have hm' : m.mapDomain (fun i => 2*i) ∈ p.support := by
    rw [sampled_reduction p h.cancel, mem_support_iff,
      coeff_rename_mapDomain _ double_injective]
    exact mem_support_iff.mp hm
  constructor
  · rw [word_weight]
    exact degree_support h.dilation hm'
  · intro hn
    by_contra hl
    have hz : moments ([] : List K) = 0 := by simp [moments]
    have hc := h.empty (Nat.pos_of_ne_zero hl)
    rw [hz, eval_zero, constantCoeff_eq] at hc
    rw [(word_nil m).mp hn, Finsupp.mapDomain_zero, mem_support_iff] at hm'
    exact hm' hc

/-- Composition of the dilation, cancellation and Taylor support theorems.
No differential equations are needed for this statement about the output list. -/
theorem insertion_bound {p : MvPolynomial ℕ K} {l : ℕ} (h : Insertion p l)
    {m : Powers} (hm : m ∈ (oddPart p).support)
    {u : Output} (hu : u ∈ operator (word m))
    {x y : Word} {j a k : ℕ} (ht : Slot l u x y j a k) (hj : 0 < j) :
    0 < k ∧ k ≤ 2*j ∧ a ≤ 2*(2*j-k) ∧ (2*a+k) % 3 = (2*j) % 3 := by
  obtain ⟨⟨b, hb⟩, hn⟩ := inserted_support h hm
  exact Descent.taylor_support hu hb ht hj hn

/-- A word uses only the variables representing odd powers. -/
def asPoly (K : Type*) [Field K] (w : Word) : MvPolynomial ℕ K :=
  (w.map fun i => X (2*i)).prod

/-- Reassemble the original polynomial from the actual words used by the
recurrence. This equality also identifies their coefficients. -/
theorem insertion_sum {p : MvPolynomial ℕ K} (h : Sampled p) :
    p = ∑ m ∈ (oddPart p).support, coeff m (oddPart p) • asPoly K (word m) := by
  refine (sampled_reduction p h).trans ?_
  refine (congrArg (rename (fun r : ℕ => 2*r)) (as_sum (oddPart p))).trans ?_
  rw [map_sum]
  refine Finset.sum_congr rfl fun m _ => ?_
  rw [monomial_eq, map_mul, rename_C, MvPolynomial.smul_eq_C_mul, asPoly, word_eval]
  simp only [Finsupp.prod, map_prod, map_pow, rename_X]

/-- Evaluation of the full insertion for a linear functional satisfying (9)
on the odd words. The contour hypotheses only enter through Law. -/
theorem insertion_operator {p : MvPolynomial ℕ K} (h : Sampled p)
    (I : MvPolynomial ℕ K →ₗ[K] K) {s : K} {D : ℕ → K}
    (law : Descent.Law s (fun w => I (asPoly K w)) D) :
    I p = ∑ m ∈ (oddPart p).support, coeff m (oddPart p) *
      Descent.eval s D (operator (word m)) := by
  conv_lhs => rw [insertion_sum h, map_sum]
  refine Finset.sum_congr rfl fun m _ => ?_
  rw [map_smul, smul_eq_mul, Descent.operator_correct law]

end Bornemann.Cancellation
