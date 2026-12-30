import Bornemann.Stability

/-!
Test the second identity of edge-contour.md (8) at a single total size.
Symmetry removes the linear term in an opposite pair, so the remaining
degree in the base nodes drops by two. All tests use finite grids.
-/

noncomputable section

namespace Bornemann.Cancellation

open MvPolynomial Finset

variable {K : Type*} [Field K] {n d l : ℕ} {F : List K → K}

/-- Twice the cancellation defect for a symmetric family. -/
def defect (F : List K → K) (u : K) (xs : List K) : K :=
  F (u :: -u :: xs) + F (-u :: u :: xs) - 2*F xs

private def factor (u : K) (a b : ℕ) : K :=
  u^a * (-u)^b + (-u)^a * u^b - 2 * (0^a * 0^b)

private theorem factor_vanish (u : K) (a b : ℕ) (h : a+b < 2) :
    factor u a b = 0 := by
  rcases (show (a = 0 ∧ b = 0) ∨ (a = 1 ∧ b = 0) ∨ (a = 0 ∧ b = 1) by omega)
    with ⟨rfl,rfl⟩ | ⟨rfl,rfl⟩ | ⟨rfl,rfl⟩ <;> simp [factor]
  ring

private def dropPair (f : MvPolynomial (Fin (n+2)) K) (u : K) : MvPolynomial (Fin n) K :=
  ∑ m ∈ f.support, C (coeff m f * factor u (m 0) (m (Fin.succ 0))) *
    ∏ i : Fin n, X i ^ m i.succ.succ

private theorem drop_degree (f : MvPolynomial (Fin (n+2)) K) (u : K)
    (hd : f.totalDegree ≤ d) : (dropPair f u).totalDegree ≤ d-2 := by
  refine (totalDegree_finset_sum _ _).trans (Finset.sup_le ?_)
  intro m hm
  by_cases h : m 0 + m (Fin.succ 0) < 2
  · rw [factor_vanish u _ _ h, mul_zero, map_zero, zero_mul, totalDegree_zero]
    exact Nat.zero_le _
  refine (totalDegree_mul _ _).trans ?_
  rw [totalDegree_C, zero_add]
  refine (totalDegree_finset_prod _ _).trans ?_
  have hdeg := (le_totalDegree hm).trans hd
  rw [Finsupp.sum_of_support_subset m (Finset.subset_univ _) _ (by simp),
    Fin.sum_univ_succ, Fin.sum_univ_succ] at hdeg
  refine le_trans (b := ∑ i : Fin n, m i.succ.succ) ?_ (by omega)
  exact Finset.sum_le_sum fun i _ =>
    (totalDegree_pow (X i : MvPolynomial (Fin n) K) _).trans (by simp)

private theorem two_eval (f : MvPolynomial (Fin (n+2)) K)
    (x : Fin n → K) (a b : K) :
    eval (Fin.cons a (Fin.cons b x)) f =
    ∑ m ∈ f.support, coeff m f * (a^(m 0) * (b^(m (Fin.succ 0)) *
      ∏ i : Fin n, x i ^ m i.succ.succ)) := by
  rw [eval_eq]
  refine Finset.sum_congr rfl fun m _ => ?_
  have e := Finsupp.prod_of_support_subset m (Finset.subset_univ _)
    (fun i r => (Fin.cons a (Fin.cons b x) : Fin (n+2) → K) i^r) (by simp)
  rw [Finsupp.prod] at e
  rw [e, Fin.prod_univ_succ, Fin.prod_univ_succ]
  simp

private theorem drop_eval (f : MvPolynomial (Fin (n+2)) K)
    (hf : ∀ x, eval x f = F (List.ofFn x)) (u : K) (x : Fin n → K)
    (hz : ∀ xs, F (0 :: xs) = F xs) :
    eval x (dropPair f u) = defect F u (List.ofFn x) := by
  have he (a b : K) := (hf (Fin.cons a (Fin.cons b x))).symm.trans (two_eval f x a b)
  simp only [List.ofFn_cons] at he
  have h0 := he 0 0
  rw [hz, hz] at h0
  rw [defect, he, he, h0, Finset.mul_sum, ← Finset.sum_add_distrib,
    ← Finset.sum_sub_distrib, dropPair, map_sum]
  refine Finset.sum_congr rfl fun m _ => ?_
  simp only [map_mul, eval_C, map_prod, map_pow, eval_X, factor]
  ring

variable [CharZero K]

private theorem defect_invariant (h : Compatible F d) (u : K)
    {xs ys : List K} (he : moments xs = moments ys) :
    defect F u xs = defect F u ys := by
  have he' (a b : K) : F (a :: b :: xs) = F (a :: b :: ys) := by
    apply h.moment_eq
    simp only [moments, List.map_cons, List.sum_cons] at he ⊢
    rw [he]
  rw [defect, defect, he', he', h.moment_eq he]

/-- The two-degree drop holds for every pair, with no division by the
radius and without assuming cancellation. -/
theorem compatible_defect (h : Compatible F d) (u : K) :
    Compatible (defect F u) (d-2) := by
  refine ⟨fun xs => defect_invariant h u ?_, fun m => ?_⟩
  · funext i
    simp [moments_apply]
  obtain ⟨f, _, hd, he⟩ := h.nodes (m+2)
  refine ⟨dropPair f u, ?_, drop_degree f u hd, fun x => drop_eval f he u x h.erase⟩
  intro e
  letI : Infinite K := Infinite.of_injective _ (Nat.cast_injective (R := K))
  apply MvPolynomial.funext
  intro x
  rw [eval_rename, drop_eval f he u _ h.erase, drop_eval f he u _ h.erase]
  apply defect_invariant h
  funext i
  simp only [moments_apply, List.map_ofFn, List.sum_ofFn, Function.comp_apply]
  exact Equiv.sum_comp e (fun j => (x j)^(i+1))

theorem defect_zero (h : Compatible F d) (u : K) (xs : List K) :
    defect F u xs = 0 ↔ F (u :: -u :: xs) = F xs := by
  have he : F (-u :: u :: xs) = F (u :: -u :: xs) := by
    apply h.moment_eq
    funext i
    simp [moments_apply, add_left_comm]
  rw [defect, he, ← two_mul, ← mul_sub, mul_eq_zero, or_iff_right two_ne_zero, sub_eq_zero]

private theorem grid_nodes (p : MvPolynomial (Fin n) K) (hd : p.totalDegree ≤ d)
    (test : ∀ y : Fin n → Fin (d+1), eval (fun i => ((y i).val : K)) p = 0)
    (x : Fin n → K) : eval x p = 0 := by
  classical
  have ext_grid (s : Finset (Fin n)) :
      ∀ z : Fin n → K, (∀ i ∉ s, ∃ a : Fin (d+1), z i = (a.val : K)) → eval z p = 0 := by
    induction s using Finset.induction_on with
    | empty =>
      intro z hz
      choose y hy using fun i => hz i (by simp)
      rw [funext hy]
      exact test y
    | @insert i s _ ih =>
      intro z hz
      let v : Fin n → K := fun j => if j = i then 1 else 0
      have hh : restrictLine p z v = 0 := by
        apply Polynomial.eq_zero_of_natDegree_lt_card_of_eval_eq_zero _
          (f := fun a : Fin (d+1) => (a.val : K) - z i)
        · exact fun _ _ e => Fin.ext (Nat.cast_injective (sub_left_inj.mp e))
        · intro a
          rw [line_eval]
          unfold line
          apply ih
          intro j hj
          by_cases hji : j = i
          · exact ⟨a, by simp [v, hji]⟩
          · obtain ⟨b, hb⟩ := hz j (by simp [hji, hj])
            exact ⟨b, by simp [v, hji, hb]⟩
        · rw [Fintype.card_fin]
          exact Nat.lt_succ_of_le ((line_degree _ _ _).trans hd)
      have he : line z v 0 = z := by funext j; simp [line]
      simpa [hh, he] using (line_eval p z v 0).symm
  exact ext_grid univ x (by simp)

private theorem zero_everywhere (hc : Compatible F d)
    (test : ∀ y : Fin d → Fin (d+1), F (List.ofFn fun i => ((y i).val : K)) = 0) :
    ∀ xs, F xs = 0 := by
  have h0 : Compatible (fun _ : List K => (0 : K)) d := by
    refine ⟨fun _ => rfl, fun m => ⟨0, fun e => map_zero _, by simp, fun x => map_zero _⟩⟩
  apply congrFun (determined hc h0 ?_)
  intro x
  obtain ⟨f, _, hd, he⟩ := hc.nodes d
  rw [← he]
  exact grid_nodes f hd (fun y => (he _).trans (test y)) x

/-- Only the values at positive integer radii, at one base length. -/
def PairGrid (F : List K → K) (l : ℕ) : Prop :=
  ∀ r : Fin l, ∀ y : Fin (2*l-2) → Fin (2*l-2+1),
    let u : K := (r.val : K) + 1
    let xs := List.ofFn fun i => ((y i).val : K)
    F (u :: -u :: xs) = F xs

private theorem interpolate_pair (h : Compatible F (2*l)) (x : Fin n → K)
    (test : ∀ r : Fin l, F (((r.val : K)+1) :: -((r.val : K)+1) :: List.ofFn x) =
      F (List.ofFn x)) (u : K) :
    F (u :: -u :: List.ofFn x) = F (List.ofFn x) := by
  obtain ⟨p, _, hd, he⟩ := h.nodes (n+2)
  let a : Fin (n+2) → K := Fin.cons 0 (Fin.cons 0 x)
  let v : Fin (n+2) → K := Fin.cons 1 (Fin.cons (-1) (fun _ => 0))
  let q := restrictLine p a v - Polynomial.C (F (List.ofFn x))
  have ev (t : K) : Polynomial.eval t q = F (t :: -t :: List.ofFn x) - F (List.ofFn x) := by
    have e : line a v t = Fin.cons t (Fin.cons (-t) x) := by
      unfold line
      funext i
      refine Fin.cases ?_ (fun j => Fin.cases ?_ (fun k => ?_) j) i <;> simp [a, v]
    unfold q
    rw [Polynomial.eval_sub, line_eval, e, he,
      List.ofFn_cons, List.ofFn_cons, Polynomial.eval_C]
  have at_nat (j : ℕ) (hj : j ≤ l) :
      F ((j : K) :: -(j : K) :: List.ofFn x) = F (List.ofFn x) := by
    cases j with
    | zero => simp [h.erase]
    | succ i => simpa only [Nat.cast_succ] using test ⟨i, hj⟩
  have hq : q = 0 := by
    apply Polynomial.eq_zero_of_natDegree_lt_card_of_eval_eq_zero _
      (f := fun i : Fin (2*l+1) => (i.val : K) - (l : K))
    · exact fun _ _ e => Fin.ext (Nat.cast_injective (sub_left_inj.mp e))
    · intro i
      rw [ev, sub_eq_zero]
      by_cases hl : l ≤ i.val
      · rw [← Nat.cast_sub hl]
        exact at_nat _ (by omega)
      · have hi : (i.val : K) - l = -((l-i.val : ℕ) : K) := by
          rw [Nat.cast_sub (le_of_not_ge hl), neg_sub]
        rw [hi, neg_neg]
        refine Eq.trans (h.moment_eq ?_) (at_nat (l-i.val) (by omega))
        funext j
        simp [moments_apply, add_left_comm]
    · rw [Fintype.card_fin]
      exact Nat.lt_succ_of_le ((Polynomial.natDegree_sub_le _ _).trans
        (max_le ((line_degree _ _ _).trans hd) (by simp)))
  exact sub_eq_zero.mp ((ev u).symm.trans (by rw [hq, Polynomial.eval_zero]))

/-- For degree at most 2l the second identity of (8) at every size is
equivalent to finitely many checks on at most 2l nodes apiece. -/
theorem pair_grid_iff (h : Compatible F (2*l)) :
    PairGrid F l ↔ ∀ (xs : List K) (u : K), F (u :: -u :: xs) = F xs := by
  refine ⟨fun test xs u => ?_, fun h' _ _ => h' _ _⟩
  have hall (r : Fin l) (ys : List K) :
      F (((r.val : K)+1) :: -((r.val : K)+1) :: ys) = F ys := by
    apply (defect_zero h _ _).mp
    exact zero_everywhere (compatible_defect h _) (fun y =>
      (defect_zero h _ _).mpr (test r y)) ys
  simpa only [List.ofFn_get] using interpolate_pair h xs.get (fun r => hall r _) u

/-- For each grid list, fit the allowed powers at just 2l+1 dilation points.
The degree bound makes the interpolant unique. -/
def DilationGrid (F : List K → K) (l : ℕ) : Prop :=
  ∀ y : Fin (2*l) → Fin (2*l+1),
    let xs := List.ofFn fun i => ((y i).val : K)
    ∃ f : Polynomial K, (∀ n, f.coeff n ≠ 0 → ∃ b : ℕ, n + 3*b = 2*l) ∧
      ∀ t : Fin (2*l+1), Polynomial.eval (t.val : K) f = F (xs.map ((t.val : K) * ·))

private theorem compatible_slice (hc : Compatible F d) {p : MvPolynomial ℕ K}
    (hp : ∀ xs, eval (moments xs) p = F xs) (i : ℕ) :
    Compatible (fun xs => (radial p xs).coeff i) d := by
  have hcut : cut Nat.succ d (slice p i) = slice p i := by
    have H : (slice p i).support ⊆ p.support := by
      intro m hm
      obtain ⟨a, ha, he⟩ := Finset.mem_biUnion.mp (support_sum hm)
      have e := Finset.mem_singleton.mp (support_monomial_subset he)
      rw [e]
      exact (Finset.mem_filter.mp ha).1
    change (∑ m ∈ (slice p i).support.filter (fun m => degreeOf m ≤ d),
      monomial m (coeff m (slice p i))) = _
    rw [Finset.filter_true_of_mem (fun m hm => stable_weight hc hp (H hm)), ← as_sum]
  have e : (fun xs => (radial p xs).coeff i) =
      fun xs => eval (moments xs) (cut Nat.succ d (slice p i)) := by
    funext xs
    rw [hcut, slice_eval]
  rw [e]
  exact compatible_cut _ _

/-- Dilation testing needs no lists longer than the node degree bound. -/
theorem dilation_grid_iff (h : Compatible F (2*l)) {p : MvPolynomial ℕ K}
    (hp : ∀ xs, eval (moments xs) p = F xs) :
    DilationGrid F l ↔ Dilates p l := by
  constructor
  · intro test xs
    refine ⟨radial p xs, radial_eval p xs, fun i hi => ?_⟩
    by_contra hb
    apply hi
    refine zero_everywhere (compatible_slice h hp i) ?_ xs
    intro y
    let ys := List.ofFn fun j => ((y j).val : K)
    obtain ⟨f, hf, he⟩ := test y
    have hf' : f.natDegree ≤ 2*l := by
      rw [Polynomial.natDegree_le_iff_coeff_eq_zero]
      intro n hn
      by_contra ne
      obtain ⟨b, hbi⟩ := hf n ne
      omega
    have hr : (radial p ys).natDegree ≤ 2*l :=
      Polynomial.natDegree_sum_le_of_forall_le _ _ fun m hm =>
        (Polynomial.natDegree_monomial_le _).trans (stable_weight h hp hm)
    have hzero : radial p ys - f = 0 := by
      apply Polynomial.eq_zero_of_natDegree_lt_card_of_eval_eq_zero _
        (f := fun a : Fin (2*l+1) => (a.val : K))
      · exact fun _ _ e => Fin.ext (Nat.cast_injective e)
      · intro t
        rw [Polynomial.eval_sub, radial_eval, hp, he t]
        exact sub_self _
      · rw [Fintype.card_fin]
        exact Nat.lt_succ_of_le ((Polynomial.natDegree_sub_le _ _).trans (max_le hr hf'))
    change (radial p ys).coeff i = 0
    rw [sub_eq_zero.mp hzero]
    exact of_not_not fun hne => hb (hf i hne)
  · intro hd y
    obtain ⟨f, he, hf⟩ := hd (List.ofFn fun i => ((y i).val : K))
    exact ⟨f, hf, fun t => (he _).trans (hp _)⟩

/-- The two finite grids and the empty value supply every hypothesis of
Insertion from finite-size polynomiality, symmetry and zero stability. -/
theorem grid_insertion (h : Compatible F (2*l)) (pair : PairGrid F l)
    (dil : DilationGrid F l) (empty : 0 < l → F [] = 0) :
    ∃! p : MvPolynomial ℕ K, (∀ xs, eval (moments xs) p = F xs) ∧ Insertion p l := by
  obtain ⟨p, hp, uniq⟩ := stable_representation h
  have hc : Cancels p := by
    intro xs u
    rw [hp, hp, (pair_grid_iff h).mp pair]
  exact ⟨p, ⟨hp, sampled_of_cancels hc, (dilation_grid_iff h hp).mp dil,
    fun hl => (hp []).trans (empty hl)⟩, fun q hq => uniq q hq.1⟩

open Descent (Word Output operator Slot)

/-- One odd polynomial for all arities, together with the contour derivative
bound on every term of the earlier recurrence after endpoint substitution. -/
theorem grid_derivative (h : Compatible F (2*l)) (pair : PairGrid F l)
    (dil : DilationGrid F l) (empty : 0 < l → F [] = 0) :
    ∃! q : MvPolynomial ℕ K,
      (∀ xs, eval (fun r => moments xs (2*r)) q = F xs) ∧
      ∀ m ∈ q.support, ∀ u ∈ operator (word m), ∀ (x y : Word) (j a k : ℕ),
        Slot l u x y j a k → 0 < j →
        0 < k ∧ k ≤ 2*j ∧ a ≤ 2*(2*j-k) ∧ (2*a+k) % 3 = (2*j) % 3 := by
  obtain ⟨p, ⟨hp, hi⟩, _⟩ := grid_insertion h pair dil empty
  have he := sampled_reduction p hi.cancel
  refine ⟨oddPart p, ⟨fun xs => ?_, fun _ hm _ hu _ _ _ _ _ ht hj =>
    insertion_bound hi hm hu ht hj⟩, fun q hq => ?_⟩
  · conv_rhs => rw [← hp, he, eval_rename]
    rfl
  · apply rename_injective (fun i : ℕ => 2*i) (by intro i j e; dsimp at e; omega)
    rw [← he]
    apply moments_injective
    intro xs
    rw [eval_rename, hp]
    exact hq.1 xs

end Bornemann.Cancellation
