import Bornemann.Modes

/-!
Vacuum coefficient functionals separate products indexed by odd partitions
(edge-exterior.md §4). No assertion about completeness enters independence.
-/

noncomputable section

namespace Bornemann.Neutral.Fock

open Exterior Finset

def scalar : Space →ₐ[ℚ] ℚ :=
  ExteriorAlgebra.lift ℚ ⟨(0 : Base →ₗ[ℚ] ℚ), by simp⟩

theorem scalar_e (i : ℕ) : scalar (e i) = 0 := by
  rw [scalar, e, ExteriorAlgebra.lift_ι_apply]
  rfl

theorem up_filtered : Filtered e up up where
  upper r w := by
    rw [letter_top]
    exact (letter_match (K := ℚ) e r w).1
  loss r w := by
    rw [sub_self, LinearMap.zero_apply]
    exact .zero

theorem scalar_vanish {d : ℕ} {x : Space} (h : Span ℚ (Positive e d) x) :
    scalar x = 0 := by
  induction h with
  | zero => exact map_zero _
  | basic h =>
    obtain ⟨w, hw, _, rfl⟩ := h
    cases w with
    | nil => contradiction
    | cons a w =>
      obtain ⟨i,j⟩ := a
      rw [word, map_mul, map_mul, scalar_e, zero_mul, zero_mul]
  | add _ _ u v => rw [map_add, u, v, add_zero]
  | scale _ _ ih => rw [map_smul, ih, smul_zero]

theorem reorder {u v : List ℕ} (h : u.Perm v) : states up u = states up v := by
  induction h with
  | nil => rfl
  | cons _ _ ih => rw [states, states, ih]
  | swap i j w => exact up_comm j i _
  | trans _ _ u v => exact u.trans v

def κ (r : ℕ) : ℚ := ((2*r+1 : ℕ) : ℚ)/2

theorem down_states (r : ℕ) (w : List ℕ) :
    down r (states up w) = ((w.count r : ℚ) * κ r) • states up (w.erase r) := by
  induction w with
  | nil => simp [states, down_one]
  | cons i w ih =>
    rw [states, sub_eq_iff_eq_add.mp (down_up r i _), ih, map_smul]
    by_cases h : i = r
    · subst i
      rw [if_pos rfl, List.count_cons_self, List.erase_cons_head, Nat.cast_add, Nat.cast_one]
      by_cases hr : r ∈ w
      · have hh := reorder (List.perm_cons_erase hr)
        rw [states] at hh
        rw [← hh]
        unfold κ
        module
      · rw [List.count_eq_zero_of_not_mem hr]
        simp [κ]
    · rw [if_neg (Ne.symm h), zero_add, List.erase_cons_tail (by simpa using h),
        List.count_cons_of_ne h, states]

def test : List ℕ → Space →ₗ[ℚ] ℚ
  | [] => scalar.toLinearMap
  | r :: w => (test w).comp (down r)

/-- Each new copy contributes its current multiplicity times m/2. -/
def factor : List ℕ → ℚ
  | [] => 1
  | r :: w => (((r::w).count r : ℚ) * κ r) * factor w

theorem factor_ne (w : List ℕ) : factor w ≠ 0 := by
  induction w with
  | nil => simp [factor]
  | cons r w ih =>
    rw [factor]
    exact mul_ne_zero (mul_ne_zero
      (Nat.cast_ne_zero.mpr (by rw [List.count_cons_self]; omega))
      (div_ne_zero (Nat.cast_ne_zero.mpr (by omega)) (by norm_num))) ih

theorem pairing (u v : List ℕ) :
    test u (states up v) = if u.Perm v then factor u else 0 := by
  induction u generalizing v with
  | nil =>
    cases v with
    | nil => simp [test, states, factor]
    | cons r v =>
      have h : ¬ ([] : List ℕ).Perm (r :: v) := by
        intro t
        simpa using t.length_eq
      rw [if_neg h, test, AlgHom.toLinearMap_apply]
      exact scalar_vanish (up_filtered.states_bound _ (by simp))
  | cons r u ih =>
    rw [test, LinearMap.comp_apply, down_states, map_smul, ih, smul_eq_mul]
    by_cases hv : r ∈ v
    · have hp := List.perm_cons_erase hv
      have ht : (r :: u).Perm v ↔ u.Perm (v.erase r) :=
        ⟨fun h => (h.trans hp).cons_inv, fun h => (h.cons r).trans hp.symm⟩
      by_cases h : (r :: u).Perm v
      · rw [if_pos h, if_pos (ht.mp h), ← h.count_eq r, factor]
      · rw [if_neg h, if_neg (mt ht.mpr h), mul_zero]
    · have h : ¬ (r :: u).Perm v := fun t => hv (t.mem_iff.mp (by simp))
      rw [if_neg h, List.count_eq_zero_of_not_mem hv, Nat.cast_zero, zero_mul, zero_mul]

/-- Words list r in place of each odd frequency 2r+1. -/
abbrev Ordered := {w : List ℕ // w.Sorted (· ≤ ·)}

theorem independent : LinearIndependent ℚ (fun u : Ordered => states up u.val) := by
  classical
  rw [linearIndependent_iff']
  intro s g he i hi
  have t := congrArg (test i.val) he
  rw [map_sum, map_zero, sum_eq_single_of_mem i hi] at t
  · rw [map_smul, pairing, if_pos (List.Perm.refl _), smul_eq_mul] at t
    exact (mul_eq_zero.mp t).resolve_right (factor_ne _)
  · intro j _ hj
    have h : ¬ i.val.Perm j.val := fun hp =>
      hj (Subtype.ext (List.eq_of_perm_of_sorted hp.symm j.property i.property))
    rw [map_smul, pairing, if_neg h, smul_zero]


/-- The nonempty layer used by Leads, with equality of mass. -/
def layer (d : ℕ) (x : Space) :=
  ∃ w : Pairs, w ≠ [] ∧ mass w = d ∧ x = word e w

theorem hits_exact (r : ℕ) (u w : Pairs) :
    Span ℚ (layer (2*r+1+mass u+mass w)) (hits e r (jump (K := ℚ) r) u w) := by
  induction w generalizing u with
  | nil => exact .zero
  | cons a w ih =>
    obtain ⟨i,j⟩ := a
    rw [hits, mass]
    refine .add (.add (Span.sum _ _ ?_) (Span.sum _ _ ?_)) ?_
    · intro l _
      by_cases hl : l = i+2*r+1
      · exact .scale _ (.basic ⟨u ++ (l,j)::w, by simp, by rw [mass_append, mass]; omega, rfl⟩)
      simp only [jump, basis, if_neg hl, zero_smul]
      exact .zero
    · intro l _
      by_cases hl : l = j+2*r+1
      · exact .scale _ (.basic ⟨u ++ (i,l)::w, by simp, by rw [mass_append, mass]; omega, rfl⟩)
      simp only [jump, basis, if_neg hl, zero_smul]
      exact .zero
    · have h := ih (u ++ [(i,j)])
      rw [mass_append, mass, mass] at h
      convert h using 2
      omega

theorem up_exact (r : ℕ) (w : Pairs) :
    Span ℚ (layer (2*r+1+mass w)) (up r (word e w)) := by
  rw [letter_top, letter]
  apply Span.add
  · simp only [biv, sum_mul]
    refine Span.sum _ _ fun i _ => Span.sum _ _ fun j _ => ?_
    by_cases h : i < j
    · rw [if_pos h, smul_mul_assoc]
      by_cases ht : i+j = 2*r+1
      · exact .scale _ (.basic ⟨(i,j)::w, by simp, by rw [mass, ht], rfl⟩)
      simp only [leading, if_neg ht, zero_smul]
      exact .zero
    · rw [if_neg h, zero_mul]
      exact .zero
  · simpa only [mass, Nat.add_zero] using hits_exact r [] w

theorem homogeneous (w : List ℕ) (hw : w ≠ []) :
    Span ℚ (layer (Endpoint.cost w)) (states up w) := by
  induction w with
  | nil => contradiction
  | cons r w ih =>
    cases w with
    | nil => exact up_exact r []
    | cons i w =>
      apply (ih (by simp)).image (up r)
      rintro _ ⟨t, _, ht, rfl⟩
      rw [Endpoint.cost, ← ht]
      exact up_exact r t

end Bornemann.Neutral.Fock
