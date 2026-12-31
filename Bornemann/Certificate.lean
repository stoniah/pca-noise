import Bornemann.Action

/-!
Shared finite coefficients for the exterior states and endpoint operators.
The same sorted words work before choosing any interpretation of the bracket.
See edge-exterior.md §4–5.
-/

noncomputable section

namespace Bornemann.Neutral.Fock

open Exterior Endpoint

/-- A positive-order generator uses a nonempty ordered word of cost at most d. -/
def generators (d : ℕ) : Set (Space × Op ℚ) :=
  {z | ∃ u : Ordered, u.val ≠ [] ∧ cost u.val ≤ d ∧
    z = (states full u.val, action ℚ u.val)}

def Cert (d : ℕ) (x : Space) (D : Op ℚ) : Prop :=
  (x,D) ∈ Submodule.span ℚ (generators d)

variable {d b : ℕ} {x : Space} {D : Op ℚ}

theorem Cert.widen (c : Cert b x D) (h : b ≤ d) : Cert d x D := by
  refine Submodule.span_mono ?_ c
  rintro _ ⟨u,hu,hc,rfl⟩
  exact ⟨u,hu,hc.trans h,rfl⟩

theorem Cert.tight (c : Cert d x D) : Tight d D := by
  refine Submodule.span_induction (p := fun z _ => Tight d z.2) ?_ ?_ ?_ ?_ c
  · rintro _ ⟨u,hu,hc,rfl⟩
    exact action_tight hu hc
  · exact fun _ _ h => (h rfl).elim
  · exact fun _ _ _ _ a b => a.add b
  · exact fun t _ _ a => a.scale t

/-- This implication, and only the interpretation, requires a bracket law. -/
theorem Cert.eval (c : Cert d x D) {rep : Space → Op ℚ → Prop}
    (h : Rules full rep) : rep x D := by
  refine Submodule.span_induction (p := fun z _ => rep z.1 z.2) ?_ ?_ ?_ ?_ c
  · rintro _ ⟨u,_,_,rfl⟩
    exact h.eval u.val
  · exact h.zero
  · exact fun _ _ _ _ a b => h.add a b
  · exact fun t _ _ a => h.scale t a

theorem combine_cert {P : Space → Prop} (h : Span ℚ P x)
    (t : ∀ y, P y → ∃ U, Cert d y U) :
    ∃ U, Cert d x U := by
  induction h with
  | zero => exact ⟨0, Submodule.zero_mem _⟩
  | basic h => exact t _ h
  | add _ _ u v =>
    obtain ⟨U,hU⟩ := u
    obtain ⟨V,hV⟩ := v
    exact ⟨U+V, Submodule.add_mem _ hU hV⟩
  | scale a _ h =>
    obtain ⟨U,hU⟩ := h
    exact ⟨a • U, Submodule.smul_mem _ a hU⟩

/-- Sorting is done in the leading layer only. No commutation of full
operators is assumed. The residual is smaller in weight, not necessarily
in the number of generators. -/
theorem word_cert (w : Pairs) (hw : w ≠ []) : ∃ U, Cert (mass w) (word e w) U := by
  suffices ∀ d, ∀ v : Pairs, v ≠ [] → mass v = d →
      ∃ U, Cert d (word e v) U from this _ w hw rfl
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    rintro v hv rfl
    apply combine_cert (leads_sorted v hv)
    rintro _ ⟨u,hu,he,rfl⟩
    have low : ∃ U, Cert (mass v) (states up u.val - states full u.val) U := by
      apply combine_cert (letters.filtered.products u.val)
      rintro _ ⟨a,ha,hd,rfl⟩
      have t : mass a < mass v := hd.trans_eq he
      obtain ⟨U,hU⟩ := ih (mass a) t a ha rfl
      exact ⟨U,hU.widen t.le⟩
    obtain ⟨U,hU⟩ := low
    have main : Cert (mass v) (states full u.val) (action ℚ u.val) :=
      Submodule.subset_span ⟨u,hu,he.le,rfl⟩
    refine ⟨U + action ℚ u.val, ?_⟩
    have t : Cert (mass v) (states up u.val - states full u.val + states full u.val)
        (U + action ℚ u.val) := Submodule.add_mem _ hU main
    rwa [sub_add_cancel] at t

theorem exp_cert (τ : ℚ) (n : ℕ) (hn : 0 < n) :
    ∃ D, Cert (2*n) (exponential e τ n) D := by
  apply combine_cert (exponential_weight e τ n hn)
  rintro _ ⟨w,hw,hd,rfl⟩
  obtain ⟨D,hD⟩ := word_cert w hw
  exact ⟨D,hD.widen hd⟩

/-- Unconditional rational algebraic reduction. The exponential and the
pulled operator are obtained with exactly the same finite coefficients.
There is no claim of an analytic identity or a remainder bound here. -/
theorem certified (τ : ℚ) :
    ∃ R : ℕ → Op ℚ, R 0 = vacuum ∧
      (∀ n, 0 < n → Cert (2*n) (exponential e τ n)
        (pull (Profile.Taylor.coordinate τ) R n)) ∧
      (∀ n k p, 0 < n → R n k p ≠ 0 →
        0 < k ∧ k ≤ 2*n ∧ p ≤ n+k ∧ p ≤ 2*(2*n-k)) ∧
      (∀ j r, R (j+r) (2*j+r) (2*r) = R j (2*j) 0 * expRow ((1-2*τ)/5) r) := by
  choose D hD using fun j => exp_cert τ (j+1) (by omega)
  let P : ℕ → Op ℚ := fun n => Nat.casesOn n vacuum D
  have hp : Input P := by
    refine ⟨rfl, ?_⟩
    rintro (_|n) hn
    · omega
    · exact (hD n).tight
  refine ⟨restore (Profile.Taylor.coordinate τ) P, ?_, ?_, ?_, ?_⟩
  · rw [restore_eq]; simp [hp.1]
  · rw [pull_restore]
    rintro (_|n) hn
    · omega
    · exact hD n
  · exact fun _ _ _ hn hnz => restore_bound _ hp hnz hn
  · intro j r
    rw [restore_front (Profile.Taylor.turning τ).start hp, restore_principal _ hp,
      first_coefficient]

end Bornemann.Neutral.Fock
