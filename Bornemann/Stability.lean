import Bornemann.Insertion
import Mathlib.RingTheory.MvPolynomial.Symmetric.FundamentalTheorem
import Mathlib.RingTheory.MvPolynomial.Symmetric.NewtonIdentities

/-!
After (8) in edge-contour.md §4. From a family of bounded degree with symmetry
and zero insertion, construct one polynomial in the power sums for every size.
Only the size equal to the degree bound is needed to extract the polynomial.
-/

noncomputable section

namespace Bornemann.Cancellation

open MvPolynomial Finset

variable {K : Type*} [Field K] {n d : ℕ}

/-- Interpret X i as the positive power sum P_(i+1) on n nodes. -/
def realize (K : Type*) [Field K] (n : ℕ) :
    MvPolynomial ℕ K →ₐ[K] MvPolynomial (Fin n) K :=
  aeval (fun i => psum (Fin n) K (i+1))

theorem eval_realize (p : MvPolynomial ℕ K) (x : Fin n → K) :
    eval x (realize K n p) = eval (moments (List.ofFn x)) p := by
  induction p using MvPolynomial.induction_on with
  | C r => simp [realize, algebraMap_eq]
  | add p q hp hq => rw [map_add, map_add, hp, hq, map_add]
  | mul_X p i hp =>
    rw [map_mul, map_mul, hp, map_mul, eval_X, realize, aeval_X]
    simp [psum, moments_apply, List.map_ofFn, List.sum_ofFn]

variable [CharZero K]

private theorem elementary (n k : ℕ) : esymm (Fin n) K k ∈ (realize K n).range := by
  let S := (realize K n).range
  change _ ∈ S
  induction k using Nat.strong_induction_on with
  | h k ih =>
    by_cases hz : k = 0
    · rw [hz, esymm_zero]; exact S.one_mem
    have hn : (k : K) ≠ 0 := Nat.cast_ne_zero.mpr hz
    have hm : (k : MvPolynomial (Fin n) K) * esymm (Fin n) K k ∈ S := by
      rw [mul_esymm_eq_sum]
      apply S.mul_mem (S.pow_mem (S.neg_mem S.one_mem) _)
      apply S.sum_mem
      intro a ha
      obtain ⟨ha, hk⟩ := Finset.mem_filter.mp ha
      apply S.mul_mem (S.mul_mem (S.pow_mem (S.neg_mem S.one_mem) _) (ih a.1 hk))
      rw [Finset.mem_antidiagonal] at ha
      refine ⟨X (a.2-1), ?_⟩
      change realize K n (X (a.2-1)) = _
      rw [realize, aeval_X, show a.2-1+1 = a.2 by omega]
    have hc := S.mul_mem (S.algebraMap_mem (k : K)⁻¹) hm
    rw [algebraMap_eq, ← mul_assoc, ← map_natCast (C : K →+* MvPolynomial (Fin n) K),
        ← map_mul, inv_mul_cancel₀ hn, map_one, one_mul] at hc
    exact hc

/-- Finite-size surjectivity via the fundamental theorem and Newton's identities.
The representative at this stage need not have bounded formal weight. -/
theorem finite_realization (f : MvPolynomial (Fin n) K) (hf : f.IsSymmetric) :
    ∃ p, realize K n p = f := by
  rw [← AlgHom.mem_range]
  let S := (realize K n).range
  obtain ⟨q, hq⟩ := esymmAlgHom_fin_surjective K (le_refl n) ⟨f, hf⟩
  change f ∈ S
  rw [← show ↑(esymmAlgHom (Fin n) K n q) = f from congrArg Subtype.val hq]
  clear hq
  induction q using MvPolynomial.induction_on with
  | C r =>
    rw [← algebraMap_eq, AlgHom.commutes]
    exact S.algebraMap_mem _
  | add p q hp hq => rw [map_add]; exact S.add_mem hp hq
  | mul_X p i hp =>
    rw [map_mul]
    apply S.mul_mem hp
    rw [esymmAlgHom, aeval_X]
    exact elementary (K := K) n (i.val+1)

section Truncation

variable {ι : Type*}

private def wt (w : ι → ℕ) (m : ι →₀ ℕ) := m.sum fun i e => w i * e

/-- Truncate at a specified weighted degree. -/
def cut (w : ι → ℕ) (d : ℕ) (p : MvPolynomial ι K) : MvPolynomial ι K :=
  ∑ m ∈ p.support.filter (fun m => wt w m ≤ d), monomial m (coeff m p)

private def ray (w : ι → ℕ) (p : MvPolynomial ι K) (x : ι → K) : Polynomial K :=
  ∑ m ∈ p.support, Polynomial.monomial (wt w m)
    (coeff m p * ∏ i ∈ m.support, x i ^ m i)

omit [CharZero K] in
private theorem ray_eval (w : ι → ℕ) (p : MvPolynomial ι K) (x : ι → K) (t : K) :
    Polynomial.eval t (ray w p x) = eval (fun i => t^(w i) * x i) p := by
  rw [ray, Polynomial.eval_finset_sum, eval_eq]
  refine Finset.sum_congr rfl fun m _ => ?_
  simp only [Polynomial.eval_monomial, mul_pow, Finset.prod_mul_distrib,
    ← pow_mul, Finset.prod_pow_eq_pow_sum, wt, Finsupp.sum]
  ring

omit [CharZero K] in
private theorem cut_eval (w : ι → ℕ) (p : MvPolynomial ι K) (x : ι → K) (d : ℕ) :
    eval x (cut w d p) = ∑ j ∈ range (d+1), (ray w p x).coeff j := by
  rw [cut, map_sum, Finset.sum_filter, ray]
  simp only [eval_monomial, Finsupp.prod, Polynomial.finset_sum_coeff, Polynomial.coeff_monomial]
  rw [Finset.sum_comm (s := range (d+1))]
  simp only [Finset.sum_ite_eq, Finset.mem_range, Nat.lt_succ_iff]

omit [CharZero K] in
private theorem cut_total (f : MvPolynomial ι K) (h : f.totalDegree ≤ d) :
    cut (fun _ => 1) d f = f := by
  have he : f.support.filter (fun m => wt (fun _ => 1) m ≤ d) = f.support := by
    refine Finset.filter_true_of_mem fun m hm => ?_
    simpa [wt] using (le_totalDegree hm).trans h
  rw [cut, he, ← as_sum]

/-- At one fixed size discard every term whose formal weight exceeds the
node degree bound. High weights could cancel at that size. -/
theorem cut_realize (p : MvPolynomial ℕ K) (f : MvPolynomial (Fin n) K)
    (he : realize K n p = f) (hd : f.totalDegree ≤ d) :
    realize K n (cut Nat.succ d p) = f := by
  letI : Infinite K := Infinite.of_injective _ (Nat.cast_injective (R := K))
  apply MvPolynomial.funext
  intro x
  have hr : ray Nat.succ p (moments (List.ofFn x)) = ray (fun _ => 1) f x := by
    apply Polynomial.funext
    intro t
    rw [ray_eval, ray_eval, ← he, eval_realize]
    congr 2
    funext i
    simp [moments_apply, List.map_ofFn, List.sum_ofFn, mul_pow, Finset.mul_sum]
  rw [eval_realize, cut_eval, hr, ← cut_eval, cut_total _ hd]

omit [CharZero K] in
private theorem psum_degree (n r : ℕ) :
    (psum (Fin n) K r).totalDegree ≤ r := by
  refine (totalDegree_finset_sum _ _).trans (Finset.sup_le ?_)
  intro i _
  exact (totalDegree_pow (X i : MvPolynomial (Fin n) K) r).trans (by simp)

omit [CharZero K] in
theorem realize_cut_degree (p : MvPolynomial ℕ K) (n d : ℕ) :
    (realize K n (cut Nat.succ d p)).totalDegree ≤ d := by
  rw [cut, map_sum]
  refine (totalDegree_finset_sum _ _).trans (Finset.sup_le ?_)
  intro m hm
  rw [realize, aeval_monomial, algebraMap_eq, Finsupp.prod]
  refine (totalDegree_mul _ _).trans ?_
  rw [totalDegree_C, zero_add]
  refine (totalDegree_finset_prod _ _).trans (le_trans ?_ (Finset.mem_filter.mp hm).2)
  rw [wt, Finsupp.sum]
  refine Finset.sum_le_sum fun i _ => ?_
  refine (totalDegree_pow _ _).trans ?_
  rw [mul_comm (Nat.succ i)]
  exact Nat.mul_le_mul_left _ (psum_degree _ _)

end Truncation

/-- If a monomial is missing a coordinate, its coefficient can be read from
the restriction to the corresponding coordinate hyperplane. -/
private theorem missing {f : MvPolynomial (Fin n) K} (i : Fin n)
    (h : ∀ x : Fin n → K, x i = 0 → eval x f = 0)
    {m : Fin n →₀ ℕ} (hm : m ∈ f.support) (hi : m i = 0) : False := by
  letI : Infinite K := Infinite.of_injective _ (Nat.cast_injective (R := K))
  let g := ∑ a ∈ f.support.filter (fun a => a i = 0), monomial a (coeff a f)
  have hg : g = 0 := by
    apply MvPolynomial.funext
    intro x
    let y : Fin n → K := fun j => if j = i then 0 else x j
    rw [map_zero, ← h y (by simp [y]), eval_eq y f]
    unfold g
    rw [map_sum, Finset.sum_filter]
    refine Finset.sum_congr rfl fun a _ => ?_
    by_cases ha : a i = 0
    · rw [if_pos ha, eval_monomial, Finsupp.prod]
      congr 1
      refine Finset.prod_congr rfl fun j hj => ?_
      have hji : j ≠ i := by
        rintro rfl
        exact Finsupp.mem_support_iff.mp hj ha
      simp [y, hji]
    · rw [if_neg ha, Finset.prod_eq_zero (Finsupp.mem_support_iff.mpr ha), mul_zero]
      simp [y, ha]
  have hc := congrArg (coeff m) hg
  simp only [g, coeff_sum, coeff_monomial, Finset.sum_ite_eq', Finset.mem_filter,
    hm, hi, true_and, if_true, coeff_zero] at hc
  exact mem_support_iff.mp hm hc

/-- Bounded degree below the dimension makes the union of the coordinate
hyperplanes a uniqueness set. The polynomials need not be symmetric. -/
theorem hyperplanes {f : MvPolynomial (Fin n) K} (hd : f.totalDegree < n)
    (h : ∀ x : Fin n → K, ∀ i, x i = 0 → eval x f = 0) : f = 0 := by
  by_contra hf
  obtain ⟨m, hm⟩ := Finset.nonempty_iff_ne_empty.mpr (support_eq_empty.not.mpr hf)
  have hp : ∀ i : Fin n, 1 ≤ m i := by
    intro i
    exact Nat.pos_of_ne_zero (fun e => missing i (fun x => h x i) hm e)
  have hu : m.support = Finset.univ := by
    ext i
    simp [Finsupp.mem_support_iff, Nat.ne_of_gt (hp i)]
  have he := le_totalDegree hm
  rw [Finsupp.sum, hu] at he
  have hn := (Finset.sum_le_sum (s := Finset.univ) (fun i _ => hp i)).trans he
  exact (not_le.mpr hd) (by simpa using hn)

/-- Assumptions only on finite lists. Each size can have its own polynomial.
The bound is on total degree in the nodes, not on the number of nodes. -/
structure Compatible (F : List K → K) (d : ℕ) : Prop where
  erase : ∀ xs, F (0 :: xs) = F xs
  nodes : ∀ n : ℕ, ∃ f : MvPolynomial (Fin n) K, f.IsSymmetric ∧ f.totalDegree ≤ d ∧
    ∀ x : Fin n → K, eval x f = F (List.ofFn x)

variable {F G : List K → K}

omit [CharZero K] in
private theorem Compatible.sub (h : Compatible F d) (k : Compatible G d) :
    Compatible (fun xs => F xs - G xs) d := by
  refine ⟨fun xs => by rw [h.erase, k.erase], fun m => ?_⟩
  obtain ⟨p, hp, dp, ep⟩ := h.nodes m
  obtain ⟨q, hq, dq, eq⟩ := k.nodes m
  exact ⟨p-q, fun e => by rw [map_sub, hp e, hq e],
    (totalDegree_sub p q).trans (max_le dp dq), fun x => by rw [map_sub, ep, eq]⟩

private theorem next_size (h : Compatible F d) (hn : d ≤ n)
    (ih : ∀ x : Fin n → K, F (List.ofFn x) = 0) :
    ∀ x : Fin (n+1) → K, F (List.ofFn x) = 0 := by
  obtain ⟨p, hp, dp, ep⟩ := h.nodes (n+1)
  have hz : p = 0 := by
    refine hyperplanes (lt_of_le_of_lt dp (Nat.lt_succ_of_le hn)) ?_
    intro x i hi
    have e : eval x p = eval (x ∘ Equiv.swap 0 i) p := by
      rw [← eval_rename, hp]
    rw [e, ep, List.ofFn_succ]
    simp only [Function.comp_apply, Equiv.swap_apply_left, hi, h.erase, ih]
  intro x
  rw [← ep, hz, map_zero]

/-- At the single size d the restriction is injective, including d = 0. -/
theorem determined (h : Compatible F d) (k : Compatible G d)
    (same : ∀ x : Fin d → K, F (List.ofFn x) = G (List.ofFn x)) : F = G := by
  let H := fun xs => F xs - G xs
  have hc : Compatible H d := h.sub k
  let Z := fun n => ∀ x : Fin n → K, H (List.ofFn x) = 0
  have hd : Z d := fun x => sub_eq_zero.mpr (same x)
  have all : ∀ n, Z n := by
    intro m
    rcases le_total d m with hm | hm
    · exact Nat.le_induction (P := fun i _ => Z i) hd (fun _ hi => next_size hc hi) m hm
    · refine Nat.decreasingInduction (motive := fun i _ => Z i) ?_ hd hm
      intro i _ ih x
      have hh := ih (Fin.cons 0 x)
      rwa [List.ofFn_cons, hc.erase] at hh
  funext xs
  have ha := all xs.length xs.get
  rw [List.ofFn_get] at ha
  exact sub_eq_zero.mp ha

omit [CharZero K] in
theorem compatible_cut (p : MvPolynomial ℕ K) (d : ℕ) :
    Compatible (fun xs => eval (moments xs) (cut Nat.succ d p)) d := by
  refine ⟨fun xs => ?_, fun n => ⟨_, ?_, realize_cut_degree p n d, eval_realize _⟩⟩
  · have he : moments (0 :: xs) = moments xs := by
      funext i
      simp [moments_apply]
    rw [he]
  · intro e
    generalize cut Nat.succ d p = q
    induction q using MvPolynomial.induction_on with
    | C r => simp [realize, algebraMap_eq]
    | add f g hf hg => rw [map_add, map_add, hf, hg]
    | mul_X f i hf =>
      rw [map_mul, map_mul, hf]
      simp only [realize, aeval_X, rename_psum]

/-- The stable representation asserted after (8), as a polynomial identity
characterized by all its evaluations on genuine node lists. -/
theorem stable_representation (h : Compatible F d) :
    ∃! p : MvPolynomial ℕ K, ∀ xs, eval (moments xs) p = F xs := by
  obtain ⟨f, hf, hd, he⟩ := h.nodes d
  obtain ⟨p, hp⟩ := finite_realization f hf
  have eq : (fun xs => eval (moments xs) (cut Nat.succ d p)) = F := by
    apply determined (compatible_cut p d) h
    intro x
    rw [← eval_realize, cut_realize p f hp hd, he]
  refine ⟨cut Nat.succ d p, congrFun eq, fun q hq => ?_⟩
  exact moments_injective _ _ (fun xs => (hq xs).trans (congrFun eq xs).symm)

/-- The representative is automatically supported on weights at most d. -/
theorem stable_weight (h : Compatible F d) {p : MvPolynomial ℕ K}
    (hp : ∀ xs, eval (moments xs) p = F xs) {m : Powers} (hm : m ∈ p.support) :
    degreeOf m ≤ d := by
  obtain ⟨f, _, hd, he⟩ := h.nodes d
  letI : Infinite K := Infinite.of_injective _ (Nat.cast_injective (R := K))
  have hs : realize K d p = f := by
    apply MvPolynomial.funext
    intro x
    rw [eval_realize, hp, he]
  have hc : (fun xs => eval (moments xs) (cut Nat.succ d p)) = F := by
    apply determined (compatible_cut p d) h
    intro x
    rw [← eval_realize, cut_realize p f hs hd, he]
  have eq := moments_injective (cut Nat.succ d p) p (fun xs =>
    (congrFun hc xs).trans (hp xs).symm)
  by_contra hn
  have hw : ¬wt Nat.succ m ≤ d := hn
  have hx := congrArg (coeff m) eq
  simp only [cut, coeff_sum, coeff_monomial, Finset.sum_ite_eq', Finset.mem_filter,
    hw, and_false, if_false] at hx
  exact mem_support_iff.mp hm hx.symm

theorem Compatible.moment_eq (h : Compatible F d) {xs ys : List K}
    (he : moments xs = moments ys) : F xs = F ys := by
  obtain ⟨p, hp, _⟩ := stable_representation h
  rw [← hp, ← hp ys, he]

end Bornemann.Cancellation
