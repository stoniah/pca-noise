import Bornemann.Certificate

/-!
Uniqueness for sorted certificates. The claim concerns a formal operator
array, independently of any functional identities among Airy derivatives.
-/

noncomputable section

namespace Bornemann.Neutral.Fock

open Exterior Finset Endpoint

theorem cost_perm {u v : List ℕ} (h : u.Perm v) : cost u = cost v := by
  induction h with
  | nil => rfl
  | cons i _ ih => rw [cost, cost, ih]
  | swap i j w => simp only [cost]; omega
  | trans _ _ a b => exact a.trans b

theorem below_zero {u : List ℕ} {x : Space} {b : ℕ}
    (h : Span ℚ (Below e b) x) (hb : b ≤ cost u) : test u x = 0 := by
  induction h with
  | zero => exact map_zero _
  | add _ _ h g => rw [map_add, h, g, zero_add]
  | scale c _ h => rw [map_smul, h, smul_zero]
  | basic h =>
    obtain ⟨w,hw,hd,rfl⟩ := h
    have t := leads w hw
    generalize word e w = y at t ⊢
    induction t with
    | zero => exact map_zero _
    | basic h =>
      obtain ⟨v,_,he,rfl⟩ := h
      rw [pairing, if_neg (fun hp => by have := cost_perm hp; omega)]
    | add _ _ h g => rw [map_add, h, g, zero_add]
    | scale c _ h => rw [map_smul, h, smul_zero]

def state (u : Ordered) := states full u.val
def op (u : Ordered) := action ℚ u.val

theorem triangular (u v : Ordered) (h : cost v.val ≤ cost u.val) :
    test u.val (state v) = if u = v then factor u.val else 0 := by
  have t := below_zero (letters.filtered.products v.val) h
  rw [map_sub, pairing] at t
  have hp : u.val.Perm v.val ↔ u = v :=
    ⟨fun h => Subtype.ext (List.eq_of_perm_of_sorted h u.property v.property),
      by rintro rfl; exact .refl _⟩
  simp only [hp] at t
  exact (sub_eq_zero.mp t).symm

/-- All full products in the chosen order, including the empty one. -/
theorem full_independent : LinearIndependent ℚ state := by
  classical
  rw [linearIndependent_iff]
  intro c hc
  by_contra hn
  obtain ⟨u,hu,hm⟩ := exists_max_image c.support (fun v => cost v.val)
    (Finsupp.support_nonempty_iff.mpr hn)
  have t := congrArg (test u.val) hc
  rw [Finsupp.linearCombination_apply, Finsupp.sum, map_sum, map_zero,
    sum_eq_single_of_mem u hu] at t
  · rw [map_smul, triangular u u le_rfl, if_pos rfl, smul_eq_mul] at t
    exact mul_ne_zero (Finsupp.mem_support_iff.mp hu) (factor_ne _) t
  · intro v hv h
    rw [map_smul, triangular u v (hm v hv), if_neg (Ne.symm h), smul_zero]

variable {x : Space} {D E : Op ℚ} {b d : ℕ}

/-- The two columns really do share coefficients, with finite support. -/
theorem Cert.coeffs (h : Cert d x D) :
    ∃ c : Ordered →₀ ℚ,
      Finsupp.linearCombination ℚ state c = x ∧ Finsupp.linearCombination ℚ op c = D := by
  refine Submodule.span_induction (p := fun z _ => ∃ c : Ordered →₀ ℚ,
    Finsupp.linearCombination ℚ state c = z.1 ∧ Finsupp.linearCombination ℚ op c = z.2)
    ?_ ?_ ?_ ?_ h
  · rintro _ ⟨u,_,_,rfl⟩
    exact ⟨Finsupp.single u 1, by simp [state], by simp [op]⟩
  · exact ⟨0, map_zero _, map_zero _⟩
  · rintro z w _ _ ⟨c,hc,gc⟩ ⟨f,hf,gf⟩
    exact ⟨c+f, by rw [map_add, hc, hf]; rfl, by rw [map_add, gc, gf]; rfl⟩
  · rintro a z _ ⟨c,hc,gc⟩
    exact ⟨a • c, by rw [map_smul, hc]; rfl, by rw [map_smul, gc]; rfl⟩

theorem Cert.unique (h : Cert b x D) (g : Cert d x E) : D = E := by
  obtain ⟨c,hc,rfl⟩ := h.coeffs
  obtain ⟨f,hf,rfl⟩ := g.coeffs
  have eq : c - f = 0 := linearIndependent_iff.mp full_independent _ (by
    rw [map_sub, hc, hf, sub_self])
  rw [sub_eq_zero.mp eq]

def Solution (τ : ℚ) (R : ℕ → Op ℚ) : Prop :=
  R 0 = vacuum ∧ ∀ n, 0 < n → Cert (2*n) (exponential e τ n)
    (pull (Profile.Taylor.coordinate τ) R n)

theorem solution (τ : ℚ) : ∃! R, Solution τ R := by
  obtain ⟨R,h0,hc,_⟩ := certified τ
  refine ⟨R,⟨h0,hc⟩,?_⟩
  rintro S ⟨s0,sc⟩
  have t : pull (Profile.Taylor.coordinate τ) S = pull (Profile.Taylor.coordinate τ) R := by
    funext n
    by_cases hn : 0 < n
    · exact (sc n hn).unique (hc n hn)
    · rw [show n = 0 by omega, pull, pull]
      simp [s0,h0,transfer_zero]
  exact Function.LeftInverse.injective (restore_pull (Profile.Taylor.coordinate τ)) t


/-- All solutions, hence in particular the unique sorted solution, have
the two bounds and the same diagonal propagation. -/
theorem Solution.bounds {τ : ℚ} {R : ℕ → Op ℚ} (h : Solution τ R) :
    (∀ n k p, 0 < n → R n k p ≠ 0 →
      0 < k ∧ k ≤ 2*n ∧ p ≤ n+k ∧ p ≤ 2*(2*n-k)) ∧
    (∀ j r, R (j+r) (2*j+r) (2*r) = R j (2*j) 0 * expRow ((1-2*τ)/5) r) := by
  obtain ⟨S,h0,hc,b⟩ := certified τ
  have t : R = S := (solution τ).unique h ⟨h0,hc⟩
  exact t.symm ▸ b

/-- Conditional interpretation in a relation satisfying (5). -/
theorem Solution.eval {τ : ℚ} {R : ℕ → Op ℚ} (h : Solution τ R)
    {rep : Space → Op ℚ → Prop} (law : Rules full rep) (n : ℕ) :
    rep (exponential e τ n) (pull (Profile.Taylor.coordinate τ) R n) := by
  cases n with
  | zero =>
    rw [exponential_zero, pull]
    simpa [h.1, transfer_zero] using law.base
  | succ n => exact (h.2 _ (by omega)).eval law

end Bornemann.Neutral.Fock
