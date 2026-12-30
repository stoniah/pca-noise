import Bornemann.Coordinate

/-!
The density pullback for edge-exterior.md §5. Transport of translation
for arbitrary input series, followed by extraction of the positive
coefficients of (7). No division test is assumed.
-/

noncomputable section

namespace Bornemann.Profile

open Finset Flow Coordinate

variable {K E : Type*} [Field K] [AddCommGroup E] [Module K E]

def Lie (A : Ops K E) := ∀ r s x, A r (A s x) - A s (A r x) =
  ((s : K)-r) • A (r+s-1) x

def drift (A : Ops K E) (φ : ℕ → K) : Ops K E :=
  fun i => speed φ i • A (i+2)

def translation (A : Ops K E) (φ : ℕ → K) : Ops K E :=
  fun i => inverse (jac φ) i • A i

variable {A : Ops K E} {φ : ℕ → K}

theorem sum_scale {F : Type*} [AddCommGroup F] [Module K F] (t : Finset ℕ) (f : ℕ → K)
    (x : F) : (∑ i ∈ t, f i) • x = ∑ i ∈ t, f i • x := by
  induction t using Finset.induction_on with
  | empty => simp
  | @insert i t hi ih => rw [sum_insert hi, sum_insert hi, add_smul, ih]

theorem Lie.change (h : Lie A) (hp : φ 0 = 1) :
    deriv K (translation A φ) = bracket (drift A φ) (translation A φ) := by
  funext n
  rw [deriv, translation, smul_smul, velocity_law hp, sum_scale, bracket]
  apply sum_congr rfl
  intro i hi
  have := mem_range.mp hi
  apply LinearMap.ext
  intro x
  simp only [drift, translation, Module.End.mul_apply, LinearMap.sub_apply, LinearMap.smul_apply, map_smul]
  have e := h (i+2) (n-i) x
  rw [show i+2+(n-i)-1 = n+1 by omega] at e
  rw [sub_eq_iff_eq_add.mp e]
  module

def pullback (A : Ops K E) (φ : ℕ → K) := pull (drift A φ)

theorem Lie.pull_translation [CharZero K] (h : Lie A) (hp : φ 0 = 1) (X : ℕ → E) :
    applyS (translation A φ) (pullback A φ X) = pullback A φ (fun i => A 0 (X i)) := by
  have he : translation A φ 0 = A 0 := by rw [translation, inverse, one_smul]
  rw [pullback, intertwine (h.change hp), he]

theorem pullback_zero (A : Ops K E) (φ : ℕ → K) (X : ℕ → E) :
    pullback A φ X 0 = X 0 := by simp [pullback, pull, evolve]

variable {W : ℕ → Bi K}

theorem Base.lie (hw : Base W) : Lie (augmented W) := hw.augmented_bracket

theorem generator_lie : Lie (generator (K := K)) := move_bracket

theorem density_lie : Lie (density (K := K)) := density_bracket

theorem first_unchanged (X : ℕ → Data K) (n : ℕ) :
    (pullback (augmented W) φ X n).1 = (X n).1 := by
  have e (x : Data K) (m : ℕ) : (evolve (drift (augmented W) φ) x (m+1)).1 = 0 := by
    rw [evolve, Prod.smul_fst, Prod.fst_sum]
    simp [drift, augmented]
  rw [pullback, pull, Prod.fst_sum, sum_range_succ, Nat.sub_self, evolve]
  rw [sum_eq_zero, zero_add]
  intro j hj
  have := mem_range.mp hj
  rw [show n-j = n-j-1+1 by omega, e]

/-- Initial data have one copy of the base and only symbols at positive orders. -/
def initial (D : ℕ → Bi K) (n : ℕ) : Data K := (unit n, D n)

def transformed (W : ℕ → Bi K) (φ : ℕ → K) (D : ℕ → Bi K) (n : ℕ) :=
  (pullback (augmented W) φ (initial D) n).2

def original (W : ℕ → Bi K) (D : ℕ → Bi K) (n : ℕ) :=
  augmented W 0 (initial D n)

/-- At the final summand only the base variation contributes. -/
theorem extract [CharZero K] (hw : Base W) (hp : φ 0 = 1) {D : ℕ → Bi K}
    (hd : D 0 = 0) {q g : ℕ → Sym K}
    (src : ∀ n, (pullback (augmented W) φ (original W D) n).2 = flux q g n) :
    Pulled W (transformed W φ D) (inverse (jac φ)) q g := by
  intro n
  let X := pullback (augmented W) φ (initial D)
  let u := inverse (jac φ)
  have he := congrFun (hw.lie.pull_translation hp (initial D)) (n+1)
  have target : (applyS (translation (augmented W) φ) X (n+1)).2 = flux q g (n+1) :=
    (congrArg Prod.snd he).trans (src _)
  have e (r m : ℕ) :
      (translation (augmented W) φ r (X m)).2 =
        u r • ((unit m : K) • W r + density r (X m).2) := by
    change u r • ((X m).1 • W r + density r (X m).2) = _
    rw [show (X m).1 = unit m from first_unchanged (initial D) m]
  have e₀ : (X 0).2 = 0 := by simp [X, pullback_zero, initial, hd]
  have hu : u 0 = 1 := by rw [show u = inverse (jac φ) from rfl, inverse]
  rw [applyS, Prod.snd_sum, sum_range_succ', sum_range_succ, e, e, Nat.sub_self, Nat.sub_zero,
    e₀, map_zero, hu, unit, unit, one_smul, zero_smul, one_smul, add_zero, zero_add] at target
  have hs : (∑ i ∈ range n, (translation (augmented W) φ (i+1) (X (n+1-(i+1)))).2) =
      ∑ i ∈ range n, u (i+1) • act (i+1) (transformed W φ D (n-i)) := by
    apply sum_congr rfl
    intro i hi
    have := mem_range.mp hi
    rw [e, Nat.succ_sub_succ_eq_sub]
    have hz : (unit (n-i) : K) = 0 := by rw [show n-i = n-i-1+1 by omega, unit]
    rw [hz, zero_smul, zero_add]
    rfl
  rw [hs] at target
  rw [forcing, ← target]
  change density 0 (X (n+1)).2 = _
  module

end Bornemann.Profile
