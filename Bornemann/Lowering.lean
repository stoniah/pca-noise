import Bornemann.Principal

/-!
Project the reciprocal-coordinate relation onto the frequency-one tests.
The formulas for the principal row are conditional on this extra relation.
See exterior-principal.md §§2–4.
-/

noncomputable section

namespace Bornemann.Neutral.Fock

open Exterior Finset Endpoint

theorem scalar_pos {j : ℤ} (hj : 0 < j) (x : Space) : scalar (ψ j x) = 0 := by
  rw [pos hj, E_apply, map_mul, scalar_e, zero_mul]

theorem scalar_up (r : ℕ) (x : Space) : scalar (up r x) = 0 := by
  obtain ⟨n, hn⟩ := model.mode_spec _ (freq_odd r) x
  rw [up, ← hn n le_rfl, System.cut, LinearMap.sum_apply, map_sum]
  apply sum_eq_zero
  intro j _
  change scalar (sign j • ψ (freq r+j) (ψ (-j) x)) = 0
  rw [map_smul]
  by_cases h : 0 < freq r + j
  · rw [scalar_pos h, smul_zero]
  · have := freq_pos r
    have e := car (freq r+j) (-j) x
    rw [if_neg (by omega)] at e
    rw [eq_neg_of_add_eq_zero_left e, map_neg, scalar_pos (by omega : 0 < -j),
        neg_zero, smul_zero]

theorem probe_other {r : ℕ} (hr : 0 < r) (d : ℕ) (x : Space) :
    probe d (up r x) = 0 := by
  induction d generalizing x with
  | zero => rw [probe_zero, scalar_up]
  | succ d ih =>
    rw [probe_succ, sub_eq_iff_eq_add.mp (down_up 0 r _), if_neg hr.ne, zero_add, ih]

theorem probe_up (d : ℕ) (x : Space) :
    probe (d+1) (up 0 x) = (((d : ℚ)+1)/2) * probe d x := by
  rw [probe_succ, sub_eq_iff_eq_add.mp (down_up 0 0 _), if_pos rfl, map_add, map_smul,
    smul_eq_mul]
  induction d generalizing x with
  | zero => simp [probe_zero, scalar_up]
  | succ d ih =>
    have step := ih (down 0 x)
    rw [probe_succ d (up 0 _), sub_eq_iff_eq_add.mp (down_up 0 0 _), if_pos rfl,
      map_add, map_smul, smul_eq_mul, step, probe_succ, Nat.cast_succ]
    push_cast
    ring

/-- At order n+1, the coefficient c r multiplies the creation mode of
frequency 2r+1 acting at order n-r. -/
def defect (c : ℕ → ℚ) (X : ℕ → Space) (n : ℕ) :=
  down 0 (X (n+1)) - ∑ r ∈ range (n+1), c r • up r (X (n-r))

/-- The expected formula is insensitive to arbitrary smaller
weights and to every creation mode of frequency above one. -/
theorem probe_defect (c : ℕ → ℚ) (X : ℕ → Space) (n : ℕ) :
    probe (2*n+1) (defect c X n) =
    probe (2*(n+1)) (X (n+1)) - c 0 * (((2*n : ℕ) : ℚ)+1)/2 * probe (2*n) (X n) := by
  unfold defect
  rw [map_sub, map_sum, sum_eq_single_of_mem 0 (mem_range.mpr (by omega))]
  · rw [map_smul, smul_eq_mul, Nat.sub_zero, probe_up,
        show 2*(n+1) = 2*n+1+1 by omega, probe_succ (2*n+1)]
    ring
  · intro r _ hr
    rw [map_smul, probe_other (Nat.pos_of_ne_zero hr), smul_zero]

/-- Include the empty monomial. Contraction of the 0,1 pair can
produce a scalar, even at positive order. -/
def light (d : ℕ) (x : Space) := ∃ w, mass w < d ∧ x = word e w

theorem probe_light {d : ℕ} {x : Space} (h : Span ℚ (light d) x) :
    probe d x = 0 := by
  induction h with
  | zero => exact map_zero _
  | add _ _ h g => rw [map_add, h, g, zero_add]
  | scale c _ h => rw [map_smul, h, smul_zero]
  | basic h =>
    obtain ⟨w, hw, rfl⟩ := h
    by_cases hn : w = []
    · subst w
      rw [mass] at hw
      obtain _|d := d
      · omega
      rw [word, probe_succ, down_one, map_zero]
    · exact below_zero (b := d) (.basic ⟨w, hn, hw, rfl⟩) (by rw [cost_singles])

/-- A sufficient filtered relation. Lower layers are allowed to be nonzero. -/
def LowDefect (c : ℕ → ℚ) (X : ℕ → Space) :=
  ∀ n, Span ℚ (light (2*n+1)) (defect c X n)

theorem LowDefect.vanish {c : ℕ → ℚ} {X : ℕ → Space} (h : LowDefect c X) (n : ℕ) :
    probe (2*n+1) (defect c X n) = 0 :=
  probe_light (h n)

variable {τ : ℚ} {R : ℕ → Op ℚ}

theorem Solution.defect (h : Solution τ R) (c : ℕ → ℚ) (n : ℕ) :
    probe (2*n+1) (Fock.defect c (exponential e τ) n) =
      ((2*n+1).factorial : ℚ) / 2^(2*n+1) *
        (((n : ℚ)+1) * R (n+1) (2*(n+1)) 0 - c 0 * R n (2*n) 0) := by
  rw [probe_defect, h.principal, h.principal,
      show 2*(n+1) = 2*n+1+1 by omega,
      Nat.factorial_succ (2*n+1), Nat.factorial_succ (2*n),
      pow_succ _ (2*n+1), pow_succ _ (2*n)]
  push_cast
  ring

theorem Solution.defect_iff (h : Solution τ R) (c : ℕ → ℚ) :
    (∀ n, probe (2*n+1) (Fock.defect c (exponential e τ) n) = 0) ↔
    (∀ n, R n (2*n) 0 = expRow (c 0) n) := by
  have step (n : ℕ) :
      probe (2*n+1) (Fock.defect c (exponential e τ) n) = 0 ↔
      ((n : ℚ)+1) * R (n+1) (2*(n+1)) 0 = c 0 * R n (2*n) 0 := by
    rw [h.defect]
    have hn : ((2*n+1).factorial : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero _)
    rw [mul_eq_zero, or_iff_right (div_ne_zero hn (by positivity)), sub_eq_zero]
  have nextRow (n : ℕ) :
      ((n : ℚ)+1) * expRow (c 0) (n+1) = c 0 * expRow (c 0) n := by
    simp only [expRow, Nat.factorial_succ, Nat.cast_mul, Nat.cast_succ, pow_succ]
    have hf : (n.factorial : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero _)
    field_simp
    ring
  constructor
  · intro hz n
    induction n with
    | zero => simp [h.1, vacuum, expRow]
    | succ n ih =>
      apply mul_left_cancel₀ (by positivity : (n : ℚ)+1 ≠ 0)
      rw [(step n).mp (hz n), ih, nextRow]
  · intro hp n
    rw [step, hp, hp, nextRow]

theorem Solution.boundary_of_low {c : ℕ → ℚ} (h : Solution τ R)
    (hc : c 0 = (τ-3)/5) (hl : LowDefect c (exponential e τ)) (j r : ℕ) :
    R (j+r) (2*j+r) (2*r) = expRow ((τ-3)/5) j * expRow ((1-2*τ)/5) r := by
  rw [h.bounds.2, (h.defect_iff c).mp hl.vanish, hc]

end Bornemann.Neutral.Fock
