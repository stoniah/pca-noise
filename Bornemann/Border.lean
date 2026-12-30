import Bornemann.Base

/-!
The degree bound in Kernel.lean does not by itself identify the border
of the pulled skew matrix. Here we retain the constant-symbol normalization
of q and prove the exact border relation. We also test the need for the
compatibility requirement by a degree-bounded obstruction at first order.
-/

noncomputable section

namespace Bornemann.Profile

open Finset

variable {K : Type*} [Field K]

private theorem at_sum (t : Finset ℕ) (u : ℕ → Bi K) (i j : ℕ) :
    (∑ k ∈ t, u k) i j = ∑ k ∈ t, u k i j := by
  induction t using Finset.induction_on with
  | empty => simp
  | @insert k s hk ih => rw [sum_insert hk, sum_insert hk, Pi.add_apply, Pi.add_apply, ih]

private theorem move_neg (r : ℕ) (f : Sym K) : move r (-f) = -move r f := by
  have hp (s : ℕ) : powX (-f) s = -powX f s := by
    induction s with
    | zero => rfl
    | succ s ih =>
      rw [powX, ih, powX]
      funext i
      match i with
      | 0 | 1 => simp [spatial, shift, diff]
      | _+2 => simp [spatial, shift, diff]; ring
  funext i
  cases i <;> simp [move, shift, hp]

variable {F G : Bi K}

theorem Skew.act_skew (h : Skew F) (r : ℕ) : Skew (act r F) := by
  intro i j
  have he (k : ℕ) : (fun a => F a k) = -F k := funext (fun a => h a k)
  rw [act, act, he, he, move_neg, move_neg, Pi.neg_apply, Pi.neg_apply]
  ring

private theorem Skew.sub (h : Skew F) (k : Skew G) : Skew (F - G) := by
  intro i j
  simp only [Pi.sub_apply, h i j, k i j]
  ring

private theorem Skew.scale (h : Skew F) (c : K) : Skew (c • F) := by
  intro i j
  simp only [Pi.smul_apply, smul_eq_mul, h i j, mul_neg]

private theorem skew_sum {t : Finset ℕ} {u : ℕ → Bi K} (h : ∀ i ∈ t, Skew (u i)) :
    Skew (∑ i ∈ t, u i) := by
  intro i j
  rw [at_sum, at_sum, ← sum_neg_distrib]
  exact sum_congr rfl fun r hr => h r hr i j

variable {W D : ℕ → Bi K} {v : ℕ → K} {q g f : ℕ → Sym K}

theorem Pulled.skew (h : Pulled W D v q g) (hw : Base W) (j : ℕ) (hj : 0 < j) :
    Skew (D j) := by
  induction j using Nat.strong_induction_on with
  | h j ih =>
    cases j with
    | zero => omega
    | succ j =>
      apply skew_lower
      rw [h, forcing, flux]
      apply Skew.sub
      · exact (skew_sum fun _ _ => wedge_skew _ _).sub ((hw.skew _).scale _)
      apply skew_sum
      intro i hi
      have hi' := mem_range.mp hi
      exact ((ih (j-i) (by omega) (by omega)).act_skew _).scale _

/-- Positive orders of g = v f, with reciprocal Jacobian v and f_0 = 1.
The constant coefficient of v is encoded as 1, so only v_1,v_2,... occur. -/
def Multiplies (v : ℕ → K) (f g : ℕ → Sym K) :=
  f 0 = unit ∧ ∀ j k, g (j+1) k = f (j+1) k + v (j+1) * powX (f 0) (j+1) k +
    ∑ i ∈ range j, v (i+1) * powX (f (j-i)) (i+1) k

private theorem flux_border (hq : ∀ i, q i 0 = unit i) (j k : ℕ) :
    flux q g j 0 (k+1) = g j k := by
  rw [flux, at_sum, sum_eq_single_of_mem 0 (mem_range.mpr (by omega))]
  · simp [wedge, shift, hq, unit]
  rintro (_|i) _ hi
  · contradiction
  · simp [wedge, shift, hq, unit]

/-- Row zero of every positive-order correction is exactly f. -/
theorem Pulled.border (h : Pulled W D v q g) (hw : Base W)
    (hq : ∀ i, q i 0 = unit i) (hf : Multiplies v f g)
    (j : ℕ) (hj : 0 < j) : D j 0 = f j := by
  induction j using Nat.strong_induction_on with
  | h j ih =>
    cases j with
    | zero => omega
    | succ j =>
      funext k
      have he := congrFun (congrFun (h j) 0) (k+1)
      simp only [nabla, forcing, at_sum, Pi.sub_apply, Pi.smul_apply, smul_eq_mul,
        hw.border, act, move, shift, zero_add] at he
      have ht : (∑ i ∈ range j, v (i+1) * powX (D (j-i) 0) (i+1) k) =
          ∑ i ∈ range j, v (i+1) * powX (f (j-i)) (i+1) k := by
        apply sum_congr rfl
        intro i hi
        have hi' := mem_range.mp hi
        rw [ih (j-i) (by omega) (by omega)]
      rw [he, ht, flux_border hq, hf.2, hf.1]
      ring

/-- First-order normalized test. q_1=z², g_1=0 and the velocity has
no correction. All have allowed weight. The wedge z² v - z v² does
not admit a quotient by z+v in characteristic zero. -/
theorem obstruction [CharZero K] :
    ¬ ∃ F : Bi K, nabla F = wedge (shift (shift unit)) (shift unit) := by
  rintro ⟨F, he⟩
  have hc := nabla_compatible F
  rw [he] at hc
  have hh := hc 3
  simp [diagonal, wedge, unit, shift] at hh
  norm_num at hh

end Bornemann.Profile
