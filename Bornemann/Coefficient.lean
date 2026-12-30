import Bornemann.Leading
import Mathlib.Algebra.Field.Basic

/-!
Multiplicity and scalar factors for the top coefficients in
edge-contour.md (1)–(2), per input word. The input coefficient of that
word in the contour insertion is external to these statements.
-/

namespace Bornemann.Descent

/-- A logical filter, counting the reduction terms with a compatible Taylor
choice. The reduction itself is computable. -/
noncomputable def eligible (l j p k : ℕ) (u : Output) : Bool := by
  classical
  exact decide (∃ x y, Slot l u x y j p k)

theorem eligible_iff {l j p k : ℕ} {u : Output} :
    eligible l j p k u = true ↔ ∃ x y, Slot l u x y j p k := by
  classical
  simp [eligible]

variable {w x y : Word} {u : Output} {j l b p k r : ℕ}

/-- At the extreme degree, the entire filtered list has either zero or
one element. In the latter case the old operator is a pure derivative. -/
theorem extremal_terms (hw : weight w + 3*b = 2*l) (hr : k + r = 2*j) :
    (operator w).filter (eligible l j (2*r) k) =
    if l+r = j ∧ w = List.replicate (2*l) 0 then [⟨1, 0, 2*l⟩] else [] := by
  split
  next h =>
    obtain ⟨hl, he⟩ := h
    have hlen : w.length = 2*l := by simp [he]
    have hz : w.sum = 0 := by simp [he]
    have hsign : (-1 : ℤ)^w.length = 1 := by rw [hlen, pow_mul]; simp
    have eq : (operator w).filter (eligible l j (2*r) k) = (operator w).filter (top w) := by
      apply List.filter_congr
      intro t ht
      rw [Bool.eq_iff_iff, eligible_iff, top, decide_eq_true_eq]
      constructor
      · rintro ⟨x, y, hs⟩
        obtain ⟨_, _, _, et, _, _⟩ := (extremal_iff ht hw hs hr).mp rfl
        simp [et, weight, hz, hlen]
      · intro htop
        rw [principal_unique ht htop, hsign, hz, hlen]
        refine ⟨[], List.replicate r 0, ?_⟩
        constructor <;> simp <;> omega
    rw [eq, principal, hsign, hz, hlen]
  next h =>
    apply List.filter_eq_nil_iff.mpr
    intro t ht he
    obtain ⟨x, y, hs⟩ := eligible_iff.mp he
    obtain ⟨hl, _, hw', _⟩ := (extremal_iff ht hw hs hr).mp rfl
    exact h ⟨hl, hw'⟩

/-- Away from the extreme degree the top three derivatives have just
one possible source, with the same multiplicity statement. -/
theorem near_terms (hw : weight w + 3*b = 2*l) (hr : k + r = 2*j)
    (hr2 : r ≤ 2) (he : p ≠ 2*r) :
    (operator w).filter (eligible l j p k) =
    if r = 2 ∧ p = 1 ∧ l = j ∧ b = 0 ∧ w.sum = 1 then [⟨1, 1, k⟩] else [] := by
  split
  next h =>
    obtain ⟨hr', hp, hl, hb, hz⟩ := h
    have hlen : w.length = k := by unfold weight at hw; omega
    have hsign : (-1 : ℤ)^w.length = 1 := by
      rw [show w.length = 2*(j-1) by omega, pow_mul]; simp
    have eq : (operator w).filter (eligible l j p k) = (operator w).filter (top w) := by
      apply List.filter_congr
      intro t ht
      rw [Bool.eq_iff_iff, eligible_iff, top, decide_eq_true_eq]
      constructor
      · rintro ⟨x, y, hs⟩
        obtain ⟨_, _, _, _, _, et, _, _⟩ := near_top ht hw hs hr hr2 he
        simp only [et, weight, hlen, hz]
        omega
      · intro htop
        rw [principal_unique ht htop, hsign, hz, hlen]
        refine ⟨[0], [], ?_⟩
        constructor <;> simp [hl, hp]
    rw [eq, principal, hsign, hz, hlen]
  next h =>
    apply List.filter_eq_nil_iff.mpr
    intro t ht hs
    obtain ⟨x, y, hxy⟩ := eligible_iff.mp hs
    obtain ⟨h1, h2, h3, h4, h5, _⟩ := near_top ht hw hxy hr hr2 he
    exact h ⟨h1, h2, h3, h4, h5⟩

/-- The filter counts outputs, so separately check uniqueness of the
choice of Taylor slots for every output in these cases. -/
theorem slot_unique {x' y' : Word} (hu : u ∈ operator w) (hw : weight w + 3*b = 2*l)
    (ht : Slot l u x y j p k) (ht' : Slot l u x' y' j p k)
    (hr : k + r = 2*j) (hq : p = 2*r ∨ r ≤ 2) : x = x' ∧ y = y' := by
  by_cases he : p = 2*r
  · obtain ⟨_, _, _, _, hx, hy⟩ := (extremal_iff hu hw ht hr).mp he
    obtain ⟨_, _, _, _, hx', hy'⟩ := (extremal_iff hu hw ht' hr).mp he
    exact ⟨hx.trans hx'.symm, hy.trans hy'.symm⟩
  · have hr2 := hq.resolve_left he
    obtain ⟨_, _, _, _, _, _, hx, hy⟩ := near_top hu hw ht hr hr2 he
    obtain ⟨_, _, _, _, _, _, hx', hy'⟩ := near_top hu hw ht' hr hr2 he
    exact ⟨hx.trans hx'.symm, hy.trans hy'.symm⟩

/-- Signed coefficient from a single choice of Taylor slots, including
the factorial but excluding the old input coefficient. -/
def factor {R : Type*} [Field R] (γ : ℕ → R) (u : Output) (x y : Word) : R :=
  (u.c : R) * (x.map γ).prod * (y.map fun i => γ (i+1)).prod / (y.length.factorial : R)

theorem leading_factor {R : Type*} [Field R] [CharZero R] (γ : ℕ → R) (hγ : γ 0 = 1)
    (hu : u ∈ operator w) (hw : weight w + 3*b = 2*l) (ht : Slot l u x y j p k)
    (hr : k + r = 2*j) (hq : p = 2*r ∨ r ≤ 2) :
    factor γ u x y = if p = 2*r then (γ 1)^r / (r.factorial : R) else 1 := by
  split
  next he =>
    obtain ⟨_, _, _, et, hx, hy⟩ := (extremal_iff hu hw ht hr).mp he
    simp [factor, et, hx, hy, List.prod_replicate]
  next he =>
    obtain ⟨_, _, _, _, _, et, hx, hy⟩ := near_top hu hw ht hr (hq.resolve_left he) he
    simp [factor, et, hx, hy, hγ]

end Bornemann.Descent
