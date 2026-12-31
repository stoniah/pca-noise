import Bornemann.Unique

/-!
The first frequency alone detects the principal coefficient.  Its label
is zero in the Lean word convention.  The normalization is d! / 2^d.
See exterior-principal.md and edge-contour.md (1)–(2).
-/

noncomputable section

namespace Bornemann.Neutral.Fock

open Exterior Endpoint

def singles (d : ℕ) : Ordered :=
  ⟨List.replicate d 0, (List.sorted_replicate _ _).mpr (.inr le_rfl)⟩

theorem cost_singles (d : ℕ) : cost (singles d).val = d := by
  change cost (List.replicate d 0) = d
  induction d with
  | zero => rfl
  | succ d ih => rw [List.replicate_succ, cost, ih]; omega

theorem factor_singles (d : ℕ) :
    factor (singles d).val = (d.factorial : ℚ) / 2^d := by
  change factor (List.replicate d 0) = _
  induction d with
  | zero => simp [factor]
  | succ d ih =>
    rw [List.replicate_succ, factor, List.count_cons_self, List.count_replicate, ih]
    simp only [beq_self_eq_true, if_true, κ, Nat.factorial_succ, Nat.cast_mul,
      Nat.cast_add, Nat.cast_one, Nat.cast_zero, mul_zero, zero_add, pow_succ]
    ring

/-- Unnormalized vacuum reading after d successive lowerings by one. -/
def probe (d : ℕ) : Space →ₗ[ℚ] ℚ := test (singles d).val

theorem probe_zero (x : Space) : probe 0 x = scalar x := rfl
theorem probe_succ (d : ℕ) (x : Space) : probe (d+1) x = probe d (down 0 x) := rfl

theorem action_principal (w : List ℕ) (d : ℕ) (h : cost w ≤ d) :
    action ℚ w d 0 = if w = List.replicate d 0 then 1 else 0 := by
  induction w generalizing d with
  | nil =>
    cases d with
    | zero => rfl
    | succ d => simp [action, vacuum, List.replicate_succ]
  | cons r w ih =>
    rw [cost] at h
    cases d with
    | zero => omega
    | succ d =>
      rw [List.replicate_succ, action, timesX]
      by_cases hr : r = 0
      · subst r
        have tiny : action ℚ w (d+1) 1 = 0 := by
          by_contra ht
          have := (action_bound w ht).1
          omega
        simp [grad, Profile.shift, tiny, ih d (by omega)]
      · simp [hr, show ¬ r ≤ 0 by omega]

/-- At the extreme derivative no other word can contribute, even by
hitting an endpoint monomial in a product rule. -/
theorem Cert.principal {d : ℕ} {x : Space} {D : Op ℚ} (h : Cert d x D) :
    probe d x = factor (singles d).val * D d 0 := by
  refine Submodule.span_induction
    (p := fun z _ => probe d z.1 = factor (singles d).val * z.2 d 0)
    ?_ ?_ ?_ ?_ h
  · rintro _ ⟨u,_,hc,rfl⟩
    change test (singles d).val (state u) = _ * action ℚ u.val d 0
    rw [triangular _ _ (by rw [cost_singles]; exact hc), action_principal _ d hc]
    have eq : u.val = List.replicate d 0 ↔ singles d = u :=
      ⟨fun he => Subtype.ext he.symm, by rintro rfl; rfl⟩
    simp only [eq]
    split <;> simp
  · simp
  · rintro a b _ _ ha hb
    simp only [Prod.fst_add, Prod.snd_add, map_add, Pi.add_apply, ha, hb, mul_add]
  · rintro t a _ ha
    simp only [Prod.smul_fst, Prod.smul_snd, map_smul, Pi.smul_apply, smul_eq_mul, ha]
    ring

variable {τ : ℚ} {R : ℕ → Op ℚ}

theorem Solution.input (h : Solution τ R) : Input (pull (Profile.Taylor.coordinate τ) R) := by
  refine ⟨?_, fun n hn => (h.2 n hn).tight⟩
  simp [pull, transfer_zero, h.1]

theorem Solution.principal (h : Solution τ R) (n : ℕ) :
    probe (2*n) (exponential e τ n) = ((2*n).factorial : ℚ) / 2^(2*n) * R n (2*n) 0 := by
  cases n with
  | zero =>
    rw [exponential_zero, h.1]
    simp [probe_zero, vacuum]
  | succ n =>
    have t := (h.2 (n+1) (by omega)).principal
    have q := restore_principal (Profile.Taylor.coordinate τ) h.input (n+1) 0
    rw [restore_pull] at q
    rwa [factor_singles, ← q] at t

/-- Exact evaluation of the sloping boundary with a single rational
functional on the original exterior exponential. -/
theorem Solution.edge (h : Solution τ R) (j r : ℕ) :
    R (j+r) (2*j+r) (2*r) =
      (2^(2*j) / ((2*j).factorial : ℚ)) * probe (2*j) (exponential e τ j)
        * expRow ((1-2*τ)/5) r := by
  rw [h.bounds.2, h.principal]
  have hn : ((2*j).factorial : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero _)
  field_simp
  ring

end Bornemann.Neutral.Fock
