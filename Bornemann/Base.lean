import Bornemann.Kernel
import Mathlib.Tactic.LinearCombination

/-!
A division-free construction for (2) of edge-exterior.md. Work with
exponential coefficients in the velocity index r. The auxiliary quotient
C has numerator A(v)-A(z) and denominator z+v-t as in (3).
-/

noncomputable section

namespace Bornemann.Profile

variable {K : Type*} [Field K]

private def A (r : ℕ) : Sym K := powX unit r
private def V (r : ℕ) : Sym K := powX (shift unit) r

private theorem V_eq (r i : ℕ) :
    V r i = shift (A r) i - (r : K) * A (r-1) i :=
  pow_shift unit r i

private theorem M_unit (i : ℕ) :
    spatial (unit (K := K)) i = shift (shift unit) i := by
  simp [spatial, diff, unit]

private theorem V_shift (r i : ℕ) :
    shift (V r) i = A (r+1) i + (r : K) * V (r-1) i := by
  have he : powX (shift (shift (unit (K := K)))) r = A (r+1) := by
    induction r with
    | zero => exact (funext M_unit).symm
    | succ r ih => exact congrArg spatial ih
  have h := pow_shift (shift (unit (K := K))) r i
  rw [he] at h
  exact eq_add_of_sub_eq h.symm

private def tens (f g : Sym K) : Bi K := fun i j => f i * g j

private def leftM (F : Bi K) (i j : ℕ) := spatial (fun k => F k j) i

private theorem tens_nabla (f g : Sym K) :
    nabla (tens f g) = tens (shift f) g + tens f (shift g) := by
  funext i j
  cases i <;> cases j <;> simp [nabla, tens, shift]

private theorem tens_left (f g : Sym K) :
    leftM (tens f g) = tens (spatial f) g := by
  funext i j
  match i with
  | 0 | 1 | _+2 => simp [leftM, spatial, diff, shift, tens, sub_mul, mul_assoc]

private theorem nabla_linear (F G : Bi K) (c : K) :
    nabla (F + c • G) = nabla F + c • nabla G := by
  funext i j
  cases i <;> cases j <;> simp [nabla, shift]
  ring

private theorem left_linear (F G : Bi K) (c : K) :
    leftM (F + c • G) = leftM F + c • leftM G := by
  funext i j
  match i with
  | 0 | 1 | _+2 => simp [leftM, spatial, diff, shift]; ring

private theorem commutator (F : Bi K) :
    nabla (leftM F) = leftM (nabla F) + F := by
  funext i j
  have h := spatial_shift (fun k => F k j) i
  cases j with
  | zero =>
    simp [nabla, leftM, shift] at *
    exact (sub_add_cancel _ _).symm.trans (congrArg (· + F i 0) h.symm)
  | succ j =>
    have hl := left_linear (fun k _ => shift (fun m => F m (j+1)) k)
      (fun k _ => F k j) (1 : K)
    simp only [one_smul] at hl
    have hh := congrFun (congrFun hl i) 0
    simp only [leftM, Pi.add_apply] at hh
    change shift (spatial fun k => F k (j+1)) i + spatial (fun k => F k j) i =
      spatial (fun k => shift (fun m => F m (j+1)) k + F k j) i + F i (j+1)
    rw [hh, h]
    ring

private def forcingC (r : ℕ) : Bi K :=
  tens unit (V r) + (-1 : K) • tens (shift unit) (A r)

private def gap (r : ℕ) : Bi K :=
  tens unit (A r) + (-1 : K) • tens (A r) unit

private theorem forcingC_step (r : ℕ) :
    leftM (gap r) + nabla (forcingC (K := K) r) =
    gap (r+1) + (r : K) • forcingC (r-1) := by
  rw [gap, forcingC, left_linear, tens_left, tens_left, nabla_linear, tens_nabla, tens_nabla]
  funext i j
  simp only [gap, forcingC, Pi.add_apply, Pi.smul_apply, smul_eq_mul, tens,
    M_unit, V_shift, show spatial (A r) = A (K := K) (r+1) from rfl]
  rw [V_eq r j]
  ring

private def bridge : ℕ → Bi K
  | 0 => 0
  | r+1 => leftM (bridge r) + forcingC r

private theorem bridge_div (r : ℕ) :
    nabla (bridge (K := K) r) = gap r + (r : K) • bridge (r-1) := by
  induction r with
  | zero =>
    funext i j
    cases i <;> cases j <;> simp [bridge, nabla, shift, gap, A, powX, tens]
  | succ r ih =>
    rw [Nat.succ_sub_one, bridge, ← one_smul K (forcingC r), nabla_linear,
      one_smul, commutator, ih, left_linear]
    have h := forcingC_step (K := K) r
    have hb : (r : K) • (leftM (bridge (K := K) (r-1)) + forcingC (r-1)) =
        (r : K) • bridge r := by
      cases r with
      | zero => simp
      | succ r =>
        rw [Nat.succ_sub_one, bridge]
    funext i j
    have h1 := congrFun (congrFun h i) j
    have h2 := congrFun (congrFun hb i) j
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, Pi.sub_apply, Nat.cast_succ] at *
    linear_combination h1 + h2

/-- In generating functions this is v A(v) - z A(z) - 2 z v C(z,v). -/
def variation (r : ℕ) : Bi K
  | 0, 0 => 0
  | 0, j+1 => A r j
  | i+1, 0 => -A r i
  | i+1, j+1 => -2 * bridge r i j

private theorem variation_interior (r i j : ℕ) :
    nabla (variation r) (i+1) (j+1) =
    unit i * A r j - A r i * unit j - 2 * nabla (bridge (K := K) r) i j := by
  cases i <;> cases j <;> simp [nabla, variation, unit, shift] <;> ring

/-- In particular the divisibility required by (2) holds for every r. -/
theorem variation_base : Base (variation (K := K)) := by
  intro r
  funext i j
  cases i <;> cases j
  · simp [nabla, shift, variation, baseWave, wedge, move]
  · rename_i j
    simp only [nabla, shift, variation, Pi.add_apply, Pi.smul_apply, smul_eq_mul,
      baseWave, wedge, move, unit, zero_add, sub_zero, zero_mul, one_mul]
    have e := V_eq (K := K) r j
    unfold V at e
    rw [e, sub_add_cancel]
    cases j <;> rfl
  · rename_i i
    simp only [nabla, shift, variation, Pi.add_apply, Pi.smul_apply, smul_eq_mul,
      baseWave, wedge, move, unit, add_zero, zero_mul, mul_zero, one_mul, zero_sub]
    have e := V_eq (K := K) r i
    unfold V at e
    rw [e]
    cases i <;> simp [shift]
    ring
  · rw [variation_interior, bridge_div]
    simp only [baseWave, wedge, move, shift, unit, gap, tens, Pi.add_apply, Pi.smul_apply,
      smul_eq_mul, variation, zero_mul, mul_zero, A]
    ring

theorem base_exists_unique : ∃! W : ℕ → Bi K, Base W :=
  ⟨variation, variation_base, fun _ h => h.unique variation_base⟩

variable {W : ℕ → Bi K}

private theorem wave_top (r : ℕ) : powX (unit (K := K)) r (2*r) = 1 := by
  simpa [unit] using (unit_bound (K := K)).pow_top r

/-- Row zero of the weight 2r+1 component in (4) has coefficient 1. -/
theorem Base.leading_zero (h : Base W) (r : ℕ) : W r 0 (2*r+1) = 1 := by
  rw [h.border, move, shift, wave_top]

/-- Every remaining coefficient in the strict upper triangle of (4). -/
theorem Base.leading (h : Base W) (r i : ℕ) (hi : i+1 ≤ r) :
    W r (i+1) (2*r-i) = 2 * (-1 : K)^(i+1) := by
  induction i with
  | zero =>
    have he := congrFun (congrFun (h r) 1) (2*r+1)
    have hu : unit (K := K) (2*r) = 0 := unit_bound _ (by omega)
    have hw := h.bound (r-1) 1 (2*r+1) (by omega)
    simp only [nabla, shift, baseWave, wedge, move, Pi.add_apply, Pi.smul_apply,
      smul_eq_mul, h.leading_zero, hw, hu, unit, wave_top] at he
    rw [Nat.sub_zero, pow_one]
    simp only [unit] at hu
    rw [hu] at he
    linear_combination he
  | succ i ih =>
    have he := congrFun (congrFun (h r) (i+1+1)) (2*r-(i+1)+1)
    have hu : unit (K := K) (2*r-(i+1)) = 0 := unit_bound _ (by omega)
    have hw := h.bound (r-1) (i+1+1) (2*r-(i+1)+1) (by omega)
    simp only [nabla, shift, baseWave, wedge, move, Pi.add_apply, Pi.smul_apply,
      smul_eq_mul, hw, hu, unit, mul_zero, zero_mul, sub_zero, add_zero] at he
    rw [show 2*r-(i+1)+1 = 2*r-i by omega, ih (by omega)] at he
    rw [pow_succ]
    simp only [unit] at hu
    rw [hu] at he
    linear_combination he

end Bornemann.Profile
