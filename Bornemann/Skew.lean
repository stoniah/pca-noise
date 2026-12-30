import Bornemann.Profile
import Mathlib.Algebra.Module.Pi

/-!
Two-variable symbol calculus for edge-exterior.md (2) and (7). No
finiteness or skewness is built into the array type. Division by z+v
comes with a necessary and sufficient test including the constant term.
-/

noncomputable section

namespace Bornemann.Profile

open Finset

abbrev Bi (K : Type*) := ℕ → ℕ → K

variable {K : Type*} [Field K]

def Weight (d : ℕ) (F : Bi K) : Prop := ∀ i j, d < i+j → F i j = 0

def nabla (F : Bi K) (i j : ℕ) := shift (fun k => F k j) i + shift (F i) j

/-- On total degree i+j this computes the alternating sum from the v end
of the diagonal up to the entry (i,j). -/
def diagonal (F : Bi K) : ℕ → ℕ → K
  | 0, j => F 0 j
  | i+1, j => F (i+1) j - diagonal F i (j+1)

def divide (F : Bi K) (i j : ℕ) := diagonal F i (j+1)

def Compatible (F : Bi K) := ∀ i, diagonal F i 0 = 0

variable {d k : ℕ} {F G : Bi K}

theorem divide_nabla (F : Bi K) : divide (nabla F) = F := by
  funext i j
  induction i generalizing j with
  | zero => simp [divide, diagonal, nabla, shift]
  | succ i ih =>
    change nabla F (i+1) (j+1) - divide (nabla F) i (j+1) = _
    rw [ih, nabla, shift, shift, add_sub_cancel_left]

theorem nabla_injective : Function.Injective (nabla (K := K)) :=
  Function.LeftInverse.injective divide_nabla

theorem nabla_compatible (F : Bi K) : Compatible (nabla F) := by
  rintro (_|i)
  · simp [diagonal, nabla, shift]
  change nabla F (i+1) 0 - divide (nabla F) i 0 = 0
  simp [divide_nabla, nabla, shift]

theorem Compatible.recover (h : Compatible F) : nabla (divide F) = F := by
  funext i j
  cases j with
  | zero =>
    cases i with
    | zero => simpa [nabla, shift, diagonal] using (h 0).symm
    | succ i =>
      have he := sub_eq_zero.mp (show F (i+1) 0 - divide F i 0 = 0 from h (i+1))
      simpa [nabla, shift] using he.symm
  | succ j =>
    cases i with
    | zero => simp [nabla, shift, divide, diagonal]
    | succ i =>
      change divide F i (j+1) + (F (i+1) (j+1) - divide F i (j+1)) = _
      exact add_sub_cancel _ _

theorem quotient_iff (F : Bi K) : (∃! Q, nabla Q = F) ↔ Compatible F := by
  constructor
  · rintro ⟨Q, rfl, _⟩
    exact nabla_compatible Q
  intro h
  exact ⟨divide F, h.recover, fun _ hQ => nabla_injective (hQ.trans h.recover.symm)⟩

theorem Weight.diagonal_zero (h : Weight d F) (i j : ℕ) (hij : d < i+j) :
    diagonal F i j = 0 := by
  induction i generalizing j with
  | zero => exact h 0 j hij
  | succ i ih =>
    rw [diagonal, h (i+1) j hij, ih (j+1) (by omega), sub_zero]

theorem Weight.divide_bound (h : Weight (d+1) F) : Weight d (divide F) := by
  intro i j hij
  exact h.diagonal_zero i (j+1) (by omega)

theorem Weight.lower (h : Weight (d+1) (nabla F)) : Weight d F :=
  divide_nabla F ▸ h.divide_bound

theorem Weight.weaken (h : Weight d F) (hle : d ≤ k) : Weight k F :=
  fun i j hij => h i j (lt_of_le_of_lt hle hij)

theorem Weight.add (hf : Weight d F) (hg : Weight d G) : Weight d (F+G) := by
  intro i j hij
  simp only [Pi.add_apply, hf i j hij, hg i j hij, zero_add]

theorem Weight.sub (hf : Weight d F) (hg : Weight d G) : Weight d (F-G) := by
  intro i j hij
  simp only [Pi.sub_apply, hf i j hij, hg i j hij, sub_zero]

theorem Weight.scale (c : K) (hf : Weight d F) : Weight d (c • F) := by
  intro i j hij
  simp only [Pi.smul_apply, smul_eq_mul, hf i j hij, mul_zero]

theorem weight_sum {t : Finset ℕ} {u : ℕ → Bi K} (h : ∀ i ∈ t, Weight d (u i)) :
    Weight d (∑ i ∈ t, u i) := by
  induction t using Finset.induction_on with
  | empty => rw [sum_empty]; exact fun _ _ _ => rfl
  | @insert r t hr ih =>
    rw [sum_insert hr]
    exact (h r (mem_insert_self _ _)).add (ih fun i hi => h i (mem_insert_of_mem hi))

/-- Skewness of any compatible numerator descends without a degree bound. -/
def Skew (F : Bi K) := ∀ i j, F i j = -F j i

theorem skew_lower (h : Skew (nabla F)) : Skew F := by
  have he : F = fun i j => -F j i := by
    apply nabla_injective
    funext i j
    rw [h i j]
    cases i <;> cases j <;> simp [nabla, shift, add_comm]
  exact fun i j => congrFun (congrFun he i) j

def wedge (f g : Sym K) (i j : ℕ) := f i * g j - g i * f j

theorem wedge_skew (f g : Sym K) : Skew (wedge f g) := by
  intro i j
  simp [wedge, mul_comm]

theorem wedge_bound {f g : Sym K} (hf : Fits d f) (hg : Fits k g) :
    Weight (d+k) (wedge f g) := by
  intro i j hij
  have aux (a b : ℕ) (h : d+k < a+b) : f a * g b = 0 := by
    by_cases ha : d < a
    · rw [hf a (by omega), zero_mul]
    rw [hg b (by omega), mul_zero]
  rw [wedge, aux i j hij, mul_comm (g i), aux j i (by omega), sub_zero]

/-- The density generator x^r on both coordinates. -/
def act (r : ℕ) (F : Bi K) (i j : ℕ) :=
  move r (fun k => F k j) i + move r (F i) j

theorem Weight.act_bound (h : Weight d F) (r : ℕ) : Weight (d+2*r+1) (act r F) := by
  intro i j hij
  have col : Fits d (fun k => F k j) j := fun k hk => h k j hk
  have row : Fits d (F i) i := fun k hk => h i k (by omega)
  rw [act, col.move_bound r i hij, row.move_bound r j (by omega), zero_add]

theorem act_zero (F : Bi K) : act 0 F = nabla F := rfl

end Bornemann.Profile
