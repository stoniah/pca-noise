import Bornemann.Neutral
import Mathlib.LinearAlgebra.CliffordAlgebra.Contraction

/-!
A concrete full exterior algebra for the normalization in edge-exterior.md §4.
The zero generator is a genuine exterior generator. All three branches of ψ
are checked, including the square of the zero mode.
-/

noncomputable section

namespace Bornemann.Neutral.Fock

abbrev Base := ℕ →₀ ℚ
abbrev Space := ExteriorAlgebra ℚ Base

def e (i : ℕ) : Space := ExteriorAlgebra.ι ℚ (Finsupp.single i 1 : Base)
def E (i : ℕ) : Module.End ℚ Space := Algebra.lmul ℚ Space (e i)
def I (i : ℕ) : Module.End ℚ Space := CliffordAlgebra.contractLeft (Finsupp.lapply i)

theorem E_apply (i : ℕ) (x : Space) : E i x = e i * x := rfl
theorem I_one (i : ℕ) : I i 1 = 0 := CliffordAlgebra.contractLeft_one _ _

theorem swap (i j : ℕ) : e i * e j + e j * e i = 0 := by
  unfold e
  apply CliffordAlgebra.ι_mul_ι_add_swap_of_isOrtho
  simp [QuadraticMap.IsOrtho]

theorem EE (i j : ℕ) (x : Space) : E i (E j x) + E j (E i x) = 0 := by
  simp only [E_apply, ← mul_assoc, ← add_mul, swap, zero_mul]

theorem II (i j : ℕ) (x : Space) : I i (I j x) + I j (I i x) = 0 := by
  unfold I
  rw [CliffordAlgebra.contractLeft_comm, neg_add_cancel]

theorem EI (i j : ℕ) (x : Space) :
    E i (I j x) + I j (E i x) = if i = j then x else 0 := by
  simp only [E_apply, e, I, CliffordAlgebra.contractLeft_ι_mul, Finsupp.lapply_apply,
    Finsupp.single_apply, add_sub_cancel]
  split <;> simp_all

theorem finite_I (x : Space) : ∃ n : ℕ, ∀ i ≥ n, I i x = 0 := by
  induction x using CliffordAlgebra.left_induction with
  | algebraMap r => exact ⟨0, fun i _ => CliffordAlgebra.contractLeft_algebraMap _ _ _⟩
  | add x y hx hy =>
    obtain ⟨a, ha⟩ := hx
    obtain ⟨b, hb⟩ := hy
    refine ⟨max a b, fun i hi => ?_⟩
    rw [map_add, ha _ (by omega), hb _ (by omega), add_zero]
  | ι_mul x v hx =>
    obtain ⟨a, ha⟩ := hx
    refine ⟨max a (v.support.sup id + 1), fun i hi => ?_⟩
    have hv : v i = 0 := by
      by_contra h
      have hh : i ≤ v.support.sup id := Finset.le_sup (f := id) (Finsupp.mem_support_iff.mpr h)
      omega
    unfold I at *
    rw [CliffordAlgebra.contractLeft_ι_mul, ha _ (by omega),
      Finsupp.lapply_apply, hv, zero_smul, mul_zero, sub_zero]

def ψ (j : ℤ) : Module.End ℚ Space :=
  if j = 0 then (1/2 : ℚ) • (E 0 - I 0)
  else if 0 < j then E j.toNat else (sign j / 2) • I (-j).toNat

theorem pos {j : ℤ} (h : 0 < j) : ψ j = E j.toNat := by
  simp only [ψ, if_neg h.ne', if_pos h]

theorem neg {j : ℤ} (h : j < 0) : ψ j = (sign j / 2) • I (-j).toNat := by
  simp only [ψ, if_neg h.ne, if_neg (not_lt.mpr h.le)]

theorem zero (x : Space) : ψ 0 x = (1/2 : ℚ) • (E 0 x - I 0 x) := by
  rw [ψ, if_pos rfl]
  rfl

theorem E_car (i : ℕ) (j : ℤ) (x : Space) :
    E i (ψ j x) + ψ j (E i x) =
    if (i : ℤ) + j = 0 then (sign i / 2) • x else 0 := by
  rcases lt_trichotomy j 0 with h|h|h
  · rw [neg h, LinearMap.smul_apply, LinearMap.smul_apply, map_smul,
      ← smul_add, EI]
    split_ifs with a b b
    · rw [show j = -(i : ℤ) by omega, sign_neg]
    · omega
    · omega
    · exact smul_zero _
  · subst j
    rw [zero, zero, map_smul, map_sub, ← smul_add, sub_add_sub_comm, EE, EI]
    by_cases hi : i = 0
    · subst i; norm_num [sign]
    · simp [hi]
  · rw [pos h, EE, if_neg (by omega : (i : ℤ)+j ≠ 0)]

theorem I_car (i : ℕ) (j : ℤ) (x : Space) :
    I i (ψ j x) + ψ j (I i x) =
    if j = (i : ℤ) then (if i = 0 then (1/2 : ℚ) • x else x) else 0 := by
  rcases lt_trichotomy j 0 with h|h|h
  · rw [neg h, LinearMap.smul_apply, LinearMap.smul_apply, map_smul,
      ← smul_add, II, smul_zero, if_neg (by omega : j ≠ (i : ℤ))]
  · subst j
    rw [zero, zero, map_smul, map_sub, ← smul_add, sub_add_sub_comm, II,
      add_comm (I i (E 0 x)), EI]
    by_cases hi : i = 0
    · subst i; simp
    · simp [hi, Ne.symm hi, show (0 : ℤ) ≠ i by omega]
  · rw [pos h, add_comm, EI]
    split_ifs <;> first | rfl | omega

theorem car (i j : ℤ) (x : Space) :
    ψ i (ψ j x) + ψ j (ψ i x) = if i+j = 0 then (sign i / 2) • x else 0 := by
  rcases lt_trichotomy i 0 with h|h|h
  · rw [neg h, LinearMap.smul_apply, LinearMap.smul_apply, map_smul, ← smul_add,
      I_car, if_neg (show (-i).toNat ≠ 0 by omega)]
    split_ifs <;> first | rfl | omega | exact smul_zero _
  · subst i
    rw [zero, zero, map_smul, map_sub, ← smul_add, sub_add_sub_comm, E_car, I_car]
    by_cases hj : j = 0
    · subst j
      norm_num [sign]
      module
    · simp [hj]
  · rw [pos h, E_car, Int.toNat_of_nonneg h.le]

def model : System Space where
  ψ := ψ
  car := car
  finite x := by
    obtain ⟨n, hn⟩ := finite_I x
    refine ⟨-(n : ℤ)-1, fun i hi => ?_⟩
    rw [neg (by omega : i < 0), LinearMap.smul_apply, hn _ (by omega), smul_zero]

end Bornemann.Neutral.Fock
