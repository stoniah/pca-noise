import Bornemann.Wedge
import Bornemann.Front

/-!
Filtered basis transfer and operator reduction for edge-exterior.md `4–5.
The leading spanning assertion, the action bounds and the bracket identities
are separate, explicit hypotheses. No independence of functions is used.
-/

noncomputable section

namespace Bornemann.Exterior

open Finset Endpoint Profile.Taylor

variable {K A : Type*} [Field K] [Ring A] [Algebra K A]
  {e : ℕ → A} {B Q : ℕ → Module.End K A} {d : ℕ} {x : A}

def states (Q : ℕ → Module.End K A) : List ℕ → A
  | [] => 1
  | r :: w => Q r (states Q w)

def Below (e : ℕ → A) (d : ℕ) (x : A) :=
  ∃ w : Pairs, w ≠ [] ∧ mass w < d ∧ x = word e w

/-- Only the leading products must span exact weight. -/
def Leads (e : ℕ → A) (B : ℕ → Module.End K A) :=
  ∀ w : Pairs, w ≠ [] →
    Span K (fun x => ∃ u, u ≠ [] ∧ cost u = mass w ∧ x = states B u) (word e w)

/-- Bounds for single letters on arbitrary even monomials, including 1.
Both output spaces exclude the empty word. -/
structure Filtered (e : ℕ → A) (B Q : ℕ → Module.End K A) : Prop where
  upper : ∀ (r : ℕ) (w : Pairs),
    Span K (Positive e (2*r+1+mass w)) (B r (word e w))
  loss : ∀ (r : ℕ) (w : Pairs),
    Span K (Below e (2*r+1+mass w)) ((B r - Q r) (word e w))

theorem Span.image {D G : A → Prop} (f : Module.End K A)
    (h : Span K D x) (t : ∀ y, D y → Span K G (f y)) :
    Span K G (f x) := by
  induction h with
  | zero => rw [map_zero]; exact .zero
  | basic e => exact t _ e
  | add _ _ u v => rw [map_add]; exact .add u v
  | scale a _ ih => rw [map_smul]; exact .scale a ih

theorem Span.extend {D G : A → Prop} (h : Span K D x) (t : ∀ y, D y → G y) :
    Span K G x := by
  induction h with
  | zero => exact .zero
  | basic e => exact .basic (t _ e)
  | add _ _ u v => exact .add u v
  | scale a _ ih => exact .scale a ih

theorem Span.sub {D : A → Prop} {y : A}
    (h : Span K D x) (g : Span K D y) : Span K D (x-y) := by
  rw [sub_eq_add_neg, ← neg_one_smul K y]
  exact .add h (.scale _ g)

theorem Filtered.full (f : Filtered e B Q) (r : ℕ) (w : Pairs) :
    Span K (Positive e (2*r+1+mass w)) (Q r (word e w)) := by
  have t := (f.upper r w).sub ((f.loss r w).extend (G := Positive e (2*r+1+mass w))
    (fun y ⟨v,hv,hd,he⟩ => ⟨v,hv,hd.le,he⟩))
  simpa only [LinearMap.sub_apply, sub_sub_cancel] using t

theorem Filtered.states_bound (f : Filtered e B Q) (u : List ℕ) (hu : u ≠ []) :
    Span K (Positive e (cost u)) (states B u) := by
  induction u with
  | nil => contradiction
  | cons r u ih =>
    cases u with
    | nil => exact f.upper r []
    | cons l u =>
      apply (ih (by simp)).image (B r)
      rintro _ ⟨w,_,hd,rfl⟩
      apply (f.upper r w).extend
      rintro _ ⟨v,hv,t,rfl⟩
      exact ⟨v,hv, by rw [cost]; omega,rfl⟩

/-- Replacing every B by Q leaves a strictly smaller positive remainder. -/
theorem Filtered.products (f : Filtered e B Q) (u : List ℕ) :
    Span K (Below e (cost u)) (states B u - states Q u) := by
  induction u with
  | nil => rw [states, states, sub_self]; exact .zero
  | cons r u ih =>
    have small : Span K (Below e (cost (r :: u))) ((B r - Q r) (states B u)) := by
      by_cases h : u = []
      · subst u; exact f.loss r []
      · apply (f.states_bound u h).image
        rintro _ ⟨w,_,hd,rfl⟩
        apply (f.loss r w).extend
        rintro _ ⟨v,hv,t,rfl⟩
        exact ⟨v,hv, by rw [cost]; omega,rfl⟩
    have rest : Span K (Below e (cost (r :: u))) (Q r (states B u - states Q u)) := by
      apply ih.image
      rintro _ ⟨w,_,hd,rfl⟩
      apply (f.full r w).extend
      rintro _ ⟨v,hv,t,rfl⟩
      exact ⟨v,hv, by rw [cost]; omega,rfl⟩
    rw [states, states]
    simpa only [LinearMap.sub_apply, map_sub, sub_add_sub_cancel] using small.add rest

/-- The relation means "x has bracket represented by operator D".
It need not be single valued. The step rule is equation (5). -/
structure Rules (Q : ℕ → Module.End K A) (rep : A → Op K → Prop) : Prop where
  zero : rep 0 0
  base : rep 1 vacuum
  add : ∀ {x y D E}, rep x D → rep y E → rep (x+y) (D+E)
  scale : ∀ (c : K) {x D}, rep x D → rep (c • x) (c • D)
  step : ∀ (r : ℕ) {x D}, rep x D → rep (Q r x) (timesX r (grad D))

variable {rep : A → Op K → Prop}

theorem Rules.eval (h : Rules Q rep) (u : List ℕ) :
    rep (states Q u) (action K u) := by
  induction u with
  | nil => exact h.base
  | cons r u ih => exact h.step r ih

theorem Rules.combine (h : Rules Q rep) {D : A → Prop} (t : Span K D x)
    (ht : ∀ y, D y → ∃ U, rep y U ∧ Tight d U) :
    ∃ U, rep x U ∧ Tight d U := by
  induction t with
  | zero => exact ⟨0,h.zero,fun k p hn => (hn rfl).elim⟩
  | basic e => exact ht _ e
  | add _ _ a b =>
    obtain ⟨_,u,v⟩ := a
    obtain ⟨_,s,t⟩ := b
    exact ⟨_,h.add u s,v.add t⟩
  | scale c _ ih =>
    obtain ⟨_,u,v⟩ := ih
    exact ⟨_,h.scale c u,v.scale c⟩

/-- The induction is on weight, not on the number of factors. -/
theorem reduce_word (b : Leads e B) (f : Filtered e B Q) (h : Rules Q rep)
    (w : Pairs) (hw : w ≠ []) :
    ∃ U, rep (word e w) U ∧ Tight (mass w) U := by
  suffices ∀ d, ∀ v : Pairs, v ≠ [] → mass v = d →
      ∃ U, rep (word e v) U ∧ Tight d U from this _ w hw rfl
  intro d
  induction d using Nat.strong_induction_on with
  | h d ih =>
    rintro v hv rfl
    apply h.combine (b v hv)
    rintro _ ⟨u,hu,he,rfl⟩
    have low : ∃ U, rep (states B u - states Q u) U ∧ Tight (mass v) U := by
      apply h.combine (f.products u)
      rintro _ ⟨a,ha,hd,rfl⟩
      have t : mass a < mass v := hd.trans_eq he
      obtain ⟨U,hU,hT⟩ := ih (mass a) t a ha rfl
      exact ⟨U,hU,hT.widen t.le⟩
    obtain ⟨U,hU,hT⟩ := low
    refine ⟨U + action K u, ?_, hT.add (action_tight hu he.le)⟩
    simpa only [sub_add_cancel] using h.add hU (h.eval u)

variable [CharZero K]

theorem reduce_exp (τ : K) (b : Leads e B) (f : Filtered e B Q) (h : Rules Q rep) :
    ∃ P : ℕ → Op K, Input P ∧ ∀ n, rep (exponential e τ n) (P n) := by
  have pos (j : ℕ) : ∃ U, rep (exponential e τ (j+1)) U ∧ Tight (2*(j+1)) U := by
    apply h.combine (exponential_weight e τ (j+1) (by omega))
    rintro _ ⟨w,hw,hd,rfl⟩
    obtain ⟨U,hU,hT⟩ := reduce_word b f h w hw
    exact ⟨U,hU,hT.widen hd⟩
  choose D hD hT using pos
  let P : ℕ → Op K := fun n => Nat.casesOn n vacuum D
  refine ⟨P, ⟨rfl, ?_⟩, ?_⟩
  · rintro (_|n) hn
    · omega
    · exact hT n
  · rintro (_|n)
    · rw [exponential_zero]; exact h.base
    · exact hD n

theorem first_coefficient (τ : K) : -coordinate τ 1 = (1-2*τ)/5 := by
  simp [coordinate, approx, error, Profile.Coordinate.conv, sum_range_succ,
    Profile.Coordinate.jac, Profile.Coordinate.euler, factor, Profile.unit]
  ring

/-- Operator form of the final paragraph of §5. The left side of the
bracket relation uses actual canonical skew rows at every positive order.
The right side pulls the restored operators to the turned endpoint. -/
theorem reduction (τ : K) (b : Leads e B) (f : Filtered e B Q) (h : Rules Q rep) :
    ∃ R : ℕ → Op K, R 0 = vacuum ∧
      (∀ n, rep (exponential e τ n) (pull (coordinate τ) R n)) ∧
      (∀ n k p, 0 < n → R n k p ≠ 0 →
        0 < k ∧ k ≤ 2*n ∧ p ≤ n+k ∧ p ≤ 2*(2*n-k)) ∧
      (∀ j r, R (j+r) (2*j+r) (2*r) = R j (2*j) 0 * expRow ((1-2*τ)/5) r) := by
  obtain ⟨P,hP,t⟩ := reduce_exp τ b f h
  refine ⟨restore (coordinate τ) P, ?_, ?_, ?_, ?_⟩
  · rw [restore_eq]; simp [hP.1]
  · rw [pull_restore]; exact t
  · exact fun _ _ _ hn hnz => restore_bound _ hP hnz hn
  · intro j r
    rw [restore_front (turning τ).start hP, restore_principal _ hP, first_coefficient]

end Bornemann.Exterior
