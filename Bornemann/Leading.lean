import Bornemann.Descent

/-!
Top-weight terms of (9) and the equality case of the polynomial degree
bound in edge-contour.md (2). All statements are about the finite algebra.
-/

namespace Bornemann.Descent

def top (w : Word) (u : Output) : Bool :=
  decide (2*u.p + u.arg = weight w)

private theorem discard_lower {w : Word} {r : ℕ} {xs : Word}
    (h : pick w = some (r, xs)) (fuel : ℕ) (ts : List Step)
    (hts : ∀ t ∈ ts, t ∈ steps r xs ∧ t.p = 0) :
    ((ts.flatMap fun t => (expand fuel t.arg).map (extend t)).filter (top w)) = [] := by
  apply List.filter_eq_nil_iff.mpr
  intro u hu
  obtain ⟨t, ht, hm⟩ := List.mem_flatMap.mp hu
  obtain ⟨v, hv, rfl⟩ := List.mem_map.mp hm
  obtain ⟨hs, hp⟩ := hts t ht
  obtain ⟨_, _, hcase⟩ := step_descent h hs
  obtain ⟨_, d, he, _, _⟩ := expand_support hv
  simp only [top, extend, decide_eq_true_eq]
  omega

private theorem top_expand {fuel : ℕ} {w : Word} (hf : w.sum < fuel) :
    (expand fuel w).filter (top w) = [⟨(-1)^w.length, w.sum, w.length⟩] := by
  induction fuel generalizing w with
  | zero => omega
  | succ fuel ih =>
    rw [expand]
    cases he : pick w with
    | none =>
      have hz := congrArg List.sum (pick_none he)
      have hs : w.sum = 0 := by simpa using hz
      simp [top, weight, hs]
    | some z =>
      obtain ⟨r, xs⟩ := z
      have hp := pick_some he
      have hl := hp.length_eq
      have hs := hp.sum_eq
      simp only [List.length_cons, List.sum_cons] at hl hs
      let shift : Step := ⟨1, 1, r :: xs⟩
      have htop : top w ∘ extend shift = top (r :: xs) := by
        funext u
        simp only [Function.comp_apply, top, extend, shift, weight, List.sum_cons,
          List.length_cons, hl, hs, decide_eq_decide]
        omega
      simp only [steps, List.flatMap_cons, List.filter_append, List.filter_map]
      rw [discard_lower he fuel _ ?_, List.append_nil]
      · rw [htop, ih (w := r :: xs) (by rw [List.sum_cons]; omega)]
        simp only [List.map_cons, List.map_nil, extend, one_mul, List.length_cons,
          List.sum_cons, hl, hs]
        congr 2
        omega
      · intro t ht
        refine ⟨List.mem_cons_of_mem _ ht, ?_⟩
        rcases List.mem_append.mp ht with h | h <;>
          obtain ⟨_, _, rfl⟩ := List.mem_map.mp h <;> rfl

/-- Exactly one uncollected top-weight summand survives. Thus the principal
symbol replaces each P_(2r+1) by -s^r times a formal derivative. -/
theorem principal (w : Word) :
    (operator w).filter (top w) = [⟨(-1)^w.length, w.sum, w.length⟩] :=
  top_expand (Nat.lt_succ_self _)

theorem principal_mem (w : Word) :
    (⟨(-1)^w.length, w.sum, w.length⟩ : Output) ∈ operator w := by
  have ht : (⟨(-1)^w.length, w.sum, w.length⟩ : Output) ∈
      (operator w).filter (top w) := by rw [principal]; simp
  exact (List.mem_filter.mp ht).1

theorem principal_unique {w : Word} {u : Output} (hu : u ∈ operator w)
    (ht : 2*u.p + u.arg = weight w) :
    u = ⟨(-1)^w.length, w.sum, w.length⟩ := by
  have hm := List.mem_filter.mpr (And.intro hu (show top w u = true by simp [top, ht]))
  rw [principal] at hm
  exact List.mem_singleton.mp hm

/-- For χ(s) = Σ γᵢ hⁱ s^(i+1), γ₀ = 1, record a choice in the product
χ^u.p (χ-s)^a. The list x selects orders in the first factor, y selects
orders minus one in the second, so a = y.length. No coefficients are
assumed to be nonzero. -/
structure Slot (l : ℕ) (u : Output) (x y : Word) (j p k : ℕ) : Prop where
  slots : x.length = u.p
  order : j = l + x.sum + y.length + y.sum
  degree : p = x.length + x.sum + 2*y.length + y.sum
  deriv : k = u.arg + y.length

private theorem sum_zero (xs : Word) (h : xs.sum = 0) :
    xs = List.replicate xs.length 0 := by
  induction xs with
  | nil => rfl
  | cons a xs ih =>
    rw [List.sum_cons] at h
    rw [List.length_cons, List.replicate_succ, ← ih (by omega), show a = 0 by omega]

private theorem even_sign {n l : ℕ} (h : n = 2*l) : (-1 : ℤ)^n = 1 := by
  rw [h, pow_mul]
  simp

section Taylor

variable {w x y : Word} {u : Output} {j l b p k r : ℕ}

/-- The degree, congruence and positive derivative bounds for a term of
positive order. A constant word is allowed as input only at order zero. -/
theorem taylor_support (hu : u ∈ operator w) (hw : weight w + 3*b = 2*l)
    (ht : Slot l u x y j p k) (hj : 0 < j) (hn : w = [] → l = 0) :
    0 < k ∧ k ≤ 2*j ∧ p ≤ 2*(2*j-k) ∧ (2*p+k) % 3 = (2*j) % 3 := by
  obtain ⟨hs, ho, hp, hk⟩ := ht
  have ha : l + y.length ≤ j := by omega
  have hpos : 0 < w.length ∨ 0 < y.length := by
    by_cases h : w.length = 0
    · have hnil := List.length_eq_zero_iff.mp h
      have hz := hn hnil
      have hsum : w.sum = 0 := by simp [hnil]
      obtain ⟨_, d, _, hd, _⟩ := expand_support hu
      have hx := List.length_eq_zero_iff.mp (show x.length = 0 by omega)
      have hxs : x.sum = 0 := by simp [hx]
      by_cases hy : y.length = 0
      · have hys : y.sum = 0 := by simp [List.length_eq_zero_iff.mp hy]
        omega
      · omega
    · omega
  have h := endpoint_support hu hw ha hpos
  dsimp only at h
  omega

/-- Equality in (2) is possible in just one kind of slot. The converse
is termwise, before multiplying by scalar coefficients or collecting. -/
theorem extremal_iff (hu : u ∈ operator w) (hw : weight w + 3*b = 2*l)
    (ht : Slot l u x y j p k) (hr : k + r = 2*j) :
    p = 2*r ↔ l + r = j ∧ b = 0 ∧ w = List.replicate (2*l) 0 ∧
      u = ⟨1, 0, 2*l⟩ ∧ x = [] ∧ y = List.replicate r 0 := by
  obtain ⟨hs, ho, hp, hk⟩ := ht
  obtain ⟨d, hl, hh, hk', hp'⟩ :=
    endpoint_deficit hu hw (show l + y.length ≤ j by omega)
  constructor
  · intro he
    have hz : w.sum = 0 := by omega
    have hlen : w.length = 2*l := by unfold weight at hw; omega
    have hu' := principal_unique hu (by omega)
    have hx : x.length = 0 := by omega
    have hy : y.length = r := by omega
    refine ⟨by omega, by omega, ?_, ?_, List.length_eq_zero_iff.mp hx, ?_⟩
    · exact (sum_zero w hz).trans (by rw [hlen])
    · rw [hu', even_sign hlen, hz, hlen]
    · exact (sum_zero y (by omega)).trans (by rw [hy])
  · rintro ⟨_, _, _, _, rfl, rfl⟩
    simpa [two_mul] using hp

/-- For the first three derivatives the only remaining possibility is one
P₃ factor, no change of endpoint and a single s with positive sign. -/
theorem near_top (hu : u ∈ operator w) (hw : weight w + 3*b = 2*l)
    (ht : Slot l u x y j p k) (hr : k + r = 2*j) (hr2 : r ≤ 2) (he : p ≠ 2*r) :
    r = 2 ∧ p = 1 ∧ l = j ∧ b = 0 ∧ w.sum = 1 ∧
      u = ⟨1, 1, k⟩ ∧ x = [0] ∧ y = [] := by
  obtain ⟨hs, ho, hp, hk⟩ := ht
  obtain ⟨d, hl, hh, hk', hp'⟩ :=
    endpoint_deficit hu hw (show l + y.length ≤ j by omega)
  have hgap : r = y.length + 2*(x.sum + y.sum) + 2*u.p + 3*(b+d) := by omega
  clear hk' hp'
  have hxy : 0 < x.length + y.length := by
    by_contra! h
    have hx : x.length = 0 := by omega
    have hy : y.length = 0 := by omega
    have hx' : x.sum = 0 := by simp [List.length_eq_zero_iff.mp hx]
    have hy' : y.sum = 0 := by simp [List.length_eq_zero_iff.mp hy]
    omega
  have hx : x.length = 1 := by omega
  have hwt : 2*u.p + u.arg = weight w := by omega
  have hlen : w.length = k := by unfold weight at *; omega
  have hsign := even_sign (show w.length = 2*(j-1) by omega)
  have hz : w.sum = 1 := by omega
  refine ⟨by omega, by omega, by omega, by omega, hz, ?_, ?_,
    List.length_eq_zero_iff.mp (by omega)⟩
  · rw [principal_unique hu hwt, hsign, hz, hlen]
  · exact (sum_zero x (by omega)).trans (by rw [hx]; rfl)

end Taylor

end Bornemann.Descent
