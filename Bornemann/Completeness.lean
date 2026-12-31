import Bornemann.Separating
import Archive.Wiedijk100Theorems.Partition
import Mathlib.Data.Multiset.Sort
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas

/-!
The leading span in edge-exterior.md §4, in the rational exterior algebra.
An upper bound from distinct parts suffices. Euler's theorem in the
pinned Mathlib Archive counts the independent odd products.
-/

noncomputable section

namespace Bornemann.Neutral.Fock

open Exterior Endpoint

def flat : Pairs → List ℕ
  | [] => []
  | (i,j) :: w => i :: j :: flat w

def mono : List ℕ → Space
  | [] => 1
  | i :: l => e i * mono l

theorem flat_spec (w : Pairs) :
    mono (flat w) = word e w ∧ (flat w).sum = mass w ∧
    (flat w).length = 2*w.length := by
  induction w with
  | nil => simp [flat, mono, word, mass]
  | cons a w ih =>
    obtain ⟨i,j⟩ := a
    simp only [flat, mono, ih.1, word, mul_assoc, List.sum_cons, ih.2.1, mass,
      add_assoc, List.length_cons, ih.2.2]
    exact ⟨trivial, trivial, by omega⟩

/-- Sorting changes a monomial at most by a sign. -/
theorem signed {l t : List ℕ} (h : l.Perm t) :
    mono l = mono t ∨ mono l = -mono t := by
  induction h with
  | nil => exact .inl rfl
  | cons i _ ih =>
    rcases ih with a|a
    · exact .inl (by rw [mono, mono, a])
    · exact .inr (by rw [mono, mono, a, mul_neg])
  | swap i j w =>
    right
    simp only [mono, ← mul_assoc, eq_neg_of_add_eq_zero_left (swap j i), neg_mul]
  | trans _ _ a b =>
    rcases a with h|h <;> rcases b with g|g <;> simp [h,g]

theorem repeated (l : List ℕ) (h : ¬ l.Nodup) : mono l = 0 := by
  induction l with
  | nil => exact (h List.nodup_nil).elim
  | cons i l ih =>
    by_cases hi : i ∈ l
    · have h0 : mono (i :: i :: l.erase i) = 0 := by
        rw [mono, mono, ← mul_assoc, e, ExteriorAlgebra.ι_sq_zero, zero_mul]
      rcases signed ((List.perm_cons_erase hi).cons i) with t|t
      · exact t.trans h0
      · rw [t,h0,neg_zero]
    · rw [mono, ih (fun hl => h (List.nodup_cons.mpr ⟨hi,hl⟩)), mul_zero]

abbrev Strict (d : ℕ) := ↥(Nat.Partition.distincts d)
abbrev OddParts (d : ℕ) := ↥(Nat.Partition.odds d)

variable {d : ℕ}

def parts (p : Nat.Partition d) : List ℕ := p.parts.sort (· ≤ ·)

theorem restore_parts (p : Nat.Partition d) : (parts p : Multiset ℕ) = p.parts :=
  Multiset.sort_eq _ _

/-- A positive partition fixes whether an extra zero is needed for even length. -/
def pad (l : List ℕ) := if l.length % 2 = 0 then l else 0 :: l

def standard (p : Strict d) : Space := mono (pad (parts p.val))

theorem remove_zero (l : List ℕ) (he : l.length % 2 = 0) :
    l.Perm (pad (l.erase 0)) := by
  unfold pad
  by_cases h : 0 ∈ l
  · have t := List.perm_cons_erase h
    have hu := t.length_eq
    rw [List.length_cons] at hu
    rw [if_neg (by omega)]
    exact t
  · rw [List.erase_of_not_mem h, if_pos he]

theorem strict_index (l : List ℕ) (he : l.length % 2 = 0) (hn : l.Nodup)
    (hs : l.sum = d) : ∃ p : Strict d, l.Perm (pad (parts p.val)) := by
  have t := remove_zero l he
  have hsum : (l.erase 0).sum = d := by
    rw [← hs, t.sum_eq]
    unfold pad
    split <;> simp
  let p : Nat.Partition d :=
    ⟨↑(l.erase 0), fun {i} hi => Nat.pos_of_ne_zero (by
      intro hi0
      subst i
      exact hn.not_mem_erase (Multiset.mem_coe.mp hi)),
      (Multiset.sum_coe _).trans hsum⟩
  have hd : p ∈ Nat.Partition.distincts d :=
    Finset.mem_filter.mpr ⟨Finset.mem_univ _, Multiset.coe_nodup.mpr (hn.erase 0)⟩
  refine ⟨⟨p,hd⟩, t.trans ?_⟩
  have hp : (l.erase 0).Perm (parts p) := Multiset.coe_eq_coe.mp (restore_parts p).symm
  change (pad (l.erase 0)).Perm (pad (parts p))
  unfold pad
  rw [hp.length_eq]
  split
  · exact hp
  · exact hp.cons 0

/-- No independence theorem for the canonical monomials is needed. -/
theorem word_mem (w : Pairs) (hs : mass w = d) :
    word e w ∈ Submodule.span ℚ (Set.range (standard (d := d))) := by
  obtain ⟨hw,hm,hl⟩ := flat_spec w
  rw [← hw]
  by_cases h : (flat w).Nodup
  · obtain ⟨p,hp⟩ := strict_index (flat w) (by omega) h (hm.trans hs)
    have mem : standard p ∈ Submodule.span ℚ (Set.range (standard (d := d))) :=
      Submodule.subset_span (Set.mem_range_self p)
    rcases signed hp with h|h
    · rw [h]; exact mem
    · rw [h]; exact Submodule.neg_mem _ mem
  · rw [repeated _ h]
    exact Submodule.zero_mem _


/-- Replace a positive odd part m by the mode index floor(m/2). -/
def indices (p : OddParts d) : Ordered :=
  ⟨(parts p.val).map (fun i => i/2), by
    apply List.pairwise_map.mpr
    exact List.Pairwise.imp (fun {_ _} h => Nat.div_le_div_right h)
      (Multiset.sort_sorted (· ≤ ·) p.val.parts)⟩

theorem recover (p : OddParts d) :
    (indices p).val.map (fun r => 2*r+1) = parts p.val := by
  change ((parts p.val).map _).map _ = _
  rw [List.map_map]
  conv => rhs; rw [← List.map_id (parts p.val)]
  apply List.map_congr_left
  intro i hi
  have hm : i ∈ p.val.parts := by
    rw [← restore_parts]
    exact Multiset.mem_coe.mpr hi
  have hn : ¬ Even i := (Finset.mem_filter.mp p.property).2 i hm
  rw [Nat.even_iff] at hn
  change 2*(i/2)+1 = i
  omega

theorem indices_injective : Function.Injective (indices (d := d)) := by
  intro p q h
  apply Subtype.ext
  apply Nat.Partition.ext
  rw [← restore_parts p.val, ← restore_parts q.val, ← recover p, ← recover q, h]

theorem indices_cost (p : OddParts d) : cost (indices p).val = d := by
  have hc : ∀ l : List ℕ, cost l = (l.map (fun r => 2*r+1)).sum := by
    intro l
    induction l with
    | nil => rfl
    | cons r l ih => rw [cost, List.map_cons, List.sum_cons, ih]
  rw [hc, recover, ← Multiset.sum_coe, restore_parts, p.val.parts_sum]

theorem indices_ne (p : OddParts d) (hd : 0 < d) : (indices p).val ≠ [] := by
  intro h
  have t := indices_cost p
  rw [h, cost] at t
  omega

def product (p : OddParts d) := states up (indices p).val

theorem product_independent : LinearIndependent ℚ (product (d := d)) :=
  independent.comp indices indices_injective

abbrev modes (d : ℕ) := Submodule.span ℚ (Set.range (product (d := d)))
abbrev monomials (d : ℕ) := Submodule.span ℚ (Set.range (standard (d := d)))

theorem product_mem (p : OddParts d) (hd : 0 < d) :
    product p ∈ monomials d := by
  have h := homogeneous (indices p).val (indices_ne p hd)
  rw [indices_cost] at h
  unfold product
  generalize states up (indices p).val = x at h ⊢
  induction h with
  | zero => exact Submodule.zero_mem _
  | basic h =>
    obtain ⟨w,_,hw,rfl⟩ := h
    exact word_mem w hw
  | add _ _ u v => exact Submodule.add_mem _ u v
  | scale c _ u => exact Submodule.smul_mem _ c u

theorem modes_eq (hd : 0 < d) : modes d = monomials d := by
  have le : modes d ≤ monomials d := by
    apply Submodule.span_le.mpr
    rintro _ ⟨p,rfl⟩
    exact product_mem p hd
  letI : FiniteDimensional ℚ (monomials d) :=
    FiniteDimensional.span_of_finite ℚ (Set.finite_range _)
  apply Submodule.eq_of_le_of_finrank_le le
  calc
    Module.finrank ℚ (monomials d) ≤ Fintype.card (Strict d) :=
      finrank_range_le_card (R := ℚ) _
    _ = Fintype.card (OddParts d) := by
      unfold Strict OddParts
      rw [Fintype.card_coe, Fintype.card_coe, Theorems100.partition_theorem]
    _ = Module.finrank ℚ (modes d) := (finrank_span_eq_card product_independent).symm


/-- The diagonal tests determine the unique coefficient on each mode. -/
def coefficient (x : Space) (p : OddParts d) : ℚ :=
  test (indices p).val x / factor (indices p).val

theorem extract (x : Space) (c : OddParts d → ℚ)
    (hx : ∑ p, c p • product p = x) (q : OddParts d) :
    coefficient x q = c q := by
  classical
  unfold coefficient
  rw [← hx, map_sum, Finset.sum_eq_single q]
  · rw [map_smul, product, pairing, if_pos (List.Perm.refl _), smul_eq_mul,
      mul_div_cancel_right₀ _ (factor_ne _)]
  · intro p _ h
    have t : ¬ (indices q).val.Perm (indices p).val := by
      intro hp
      exact h (indices_injective (Subtype.ext
        (List.eq_of_perm_of_sorted hp.symm (indices p).property (indices q).property)))
    rw [map_smul, product, pairing, if_neg t, smul_zero]
  · simp

theorem expansion {x : Space} (hd : 0 < d) (hx : x ∈ monomials d) :
    ∑ p : OddParts d, coefficient x p • product p = x := by
  rw [← modes_eq hd] at hx
  obtain ⟨c,hc⟩ := (Submodule.mem_span_range_iff_exists_fun ℚ).mp hx
  simp only [extract x c hc]
  exact hc

theorem mass_zero (w : Pairs) (hw : w ≠ []) (hs : mass w = 0) : word e w = 0 := by
  cases w with
  | nil => contradiction
  | cons a t =>
    obtain ⟨i,j⟩ := a
    rw [mass] at hs
    rw [word, show i = 0 by omega, show j = 0 by omega, e, ExteriorAlgebra.ι_sq_zero, zero_mul]

/-- Leading spanning assertion of the filtered reduction, without a basis
hypothesis or an adjointness assumption. -/
theorem leads_sorted (w : Pairs) (hw : w ≠ []) :
    Span ℚ (fun x => ∃ u : Ordered, u.val ≠ [] ∧ cost u.val = mass w ∧
      x = states up u.val) (word e w) := by
  by_cases h : mass w = 0
  · rw [mass_zero w hw h]
    exact .zero
  have hd := Nat.pos_of_ne_zero h
  have hx := expansion hd (word_mem w rfl)
  let D : Space → Prop :=
    fun x => ∃ u : Ordered, u.val ≠ [] ∧ cost u.val = mass w ∧ x = states up u.val
  change Span ℚ D (word e w)
  rw [← hx]
  exact Span.sum _ _ fun p _ => .scale _ (.basic
    ⟨indices p, indices_ne p hd, indices_cost p, rfl⟩)

theorem leads : Leads e up := by
  intro w hw
  apply (leads_sorted w hw).extend
  rintro _ ⟨u,hu,hc,rfl⟩
  exact ⟨u.val,hu,hc,rfl⟩

end Bornemann.Neutral.Fock
