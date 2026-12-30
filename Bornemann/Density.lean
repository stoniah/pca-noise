import Bornemann.Compatibility
import Mathlib.Algebra.Module.Prod
import Mathlib.Algebra.Module.LinearMap.Basic
import Mathlib.Tactic.Module

/-!
The density generators in sections 3 and 5 of edge-exterior.md, including the action
on the undisturbed non-polynomial kernel via its variations W. The bracket
proof uses only (2) and injectivity of simultaneous differentiation.
-/

noncomputable section

namespace Bornemann.Profile

variable {K : Type*} [Field K]

private theorem pow_linear (r : ℕ) (f g : Sym K) (c : K) :
    powX (f + c • g) r = powX f r + c • powX g r := by
  induction r with
  | zero => rfl
  | succ r ih =>
    rw [powX, ih, powX, powX]
    funext i
    match i with
    | 0 | 1 | _+2 => simp [spatial, shift, diff]; ring

private theorem move_linear (r : ℕ) (f g : Sym K) (c : K) :
    move r (f + c • g) = move r f + c • move r g := by
  funext i
  cases i <;> simp [move, shift, pow_linear]

def generator (r : ℕ) : Sym K →ₗ[K] Sym K where
  toFun := move r
  map_add' f g := by simpa using move_linear r f g (1 : K)
  map_smul' c f := by
    have hz : move r (0 : Sym K) = 0 := by
      simpa using (move_linear r 0 0 (1 : K)).symm
    simpa [hz] using move_linear r 0 f c

private theorem powers (f : Sym K) (r s : ℕ) :
    powX (powX f s) r = powX f (r+s) := by
  induction r with
  | zero => simp [powX]
  | succ r ih => rw [Nat.succ_add, powX, ih, powX]

private theorem composed (f : Sym K) (r s i : ℕ) :
    move r (move s f) (i+1) = move (r+s) f i - (r : K) * powX f (r+s-1) i := by
  change powX (shift (powX f s)) r i = _
  rw [pow_shift, powers, powers]
  cases r with
  | zero => simp [move]
  | succ r => rw [Nat.succ_sub_one, Nat.succ_add, Nat.succ_sub_one]; rfl

theorem move_bracket (r s : ℕ) (f : Sym K) :
    move r (move s f) - move s (move r f) = ((s : K)-r) • move (r+s-1) f := by
  funext i
  cases i with
  | zero => simp [move, shift]
  | succ i =>
    simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, composed, add_comm s r]
    rw [move, move, shift]
    ring

private def flipBi (F : Bi K) : Bi K := fun i j => F j i

private theorem cross (T : Sym K →ₗ[K] Sym K) (F : Bi K) (r i j : ℕ) :
    powX (fun k => T (F k) j) r i = T (fun k => powX (flipBi F k) r i) j := by
  induction r generalizing i with
  | zero => rfl
  | succ r ih =>
    rw [powX, show (fun k => powX (flipBi F k) (r+1) i) =
      fun k => spatial (powX (flipBi F k) r) i from rfl]
    have h (a : ℕ) := ih a
    match i with
    | 0 =>
      simp only [spatial, diff, shift, zero_sub, h]
      change _ = T (-(((↑(0 : ℕ) : K)+1) • (fun k => powX (flipBi F k) r 1))) j
      rw [map_neg, map_smul]; rfl
    | 1 =>
      simp only [spatial, diff, shift, zero_sub, h]
      change _ = T (-(((↑(1 : ℕ) : K)+1) • (fun k => powX (flipBi F k) r 2))) j
      rw [map_neg, map_smul]; rfl
    | i+2 =>
      simp only [spatial, diff, shift, h]
      change _ = T ((fun k => powX (flipBi F k) r i) -
        ((↑(i+2) : K)+1) • (fun k => powX (flipBi F k) r (i+3))) j
      rw [map_sub, map_smul]; rfl

private theorem mixed (F : Bi K) (r s i j : ℕ) :
    move r (fun k => move s (F k) j) i = move s (fun k => move r (flipBi F k) i) j := by
  cases i with
  | zero =>
    change 0 = generator s (0 : Sym K) j
    rw [map_zero]; rfl
  | succ i => exact cross (generator s) F r i j

def density (r : ℕ) : Bi K →ₗ[K] Bi K where
  toFun := act r
  map_add' F G := by
    funext i j
    change generator r (flipBi F j + flipBi G j) i + generator r (F i + G i) j = _
    rw [map_add, map_add]
    simp only [Pi.add_apply]
    exact add_add_add_comm _ _ _ _
  map_smul' c F := by
    funext i j
    change generator r (c • flipBi F j) i + generator r (c • F i) j = _
    rw [map_smul, map_smul]
    exact (mul_add c _ _).symm

theorem density_bracket (r s : ℕ) (F : Bi K) :
    density r (density s F) - density s (density r F) =
      ((s : K)-r) • density (r+s-1) F := by
  have aux (a b i j : ℕ) : density a (density b F) i j =
      move a (move b (flipBi F j)) i + move b (fun k => move a (flipBi F k) i) j +
      (move a (fun k => move b (flipBi F k) i) j + move a (move b (F i)) j) := by
    change generator a (move b (flipBi F j) + fun k => move b (F k) j) i +
      generator a ((fun k => move b (flipBi F k) i) + move b (F i)) j = _
    rw [map_add, map_add, Pi.add_apply, Pi.add_apply]
    rw [show generator a (fun k => move b (F k) j) i = _ from mixed F a b i j]
    rfl
  funext i j
  change density r (density s F) i j - density s (density r F) i j =
    ((s : K)-r) * (move (r+s-1) (flipBi F j) i + move (r+s-1) (F i) j)
  rw [aux, aux, mul_add]
  have hi := congrFun (move_bracket r s (flipBi F j)) i
  have hj := congrFun (move_bracket r s (F i)) j
  simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul] at hi hj
  rw [← hi, ← hj]
  ring

theorem density_wedge (r : ℕ) (f g : Sym K) :
    density r (wedge f g) = wedge (move r f) g + wedge f (move r g) := by
  funext i j
  have hc : flipBi (wedge f g) j = g j • f - f j • g := by
    funext k
    simp [flipBi, wedge, mul_comm]
  change generator r (flipBi (wedge f g) j) i + generator r (f i • g - g i • f) j = _
  rw [hc, map_sub, map_sub, map_smul, map_smul, map_smul, map_smul]
  simp only [Pi.sub_apply, Pi.add_apply, Pi.smul_apply, smul_eq_mul, wedge]
  change g j * move r f i - f j * move r g i + (f i * move r g j - g i * move r f j) = _
  ring

variable {W : ℕ → Bi K}

theorem Base.origin (h : Base W) : W 0 = wedge unit (shift unit) := by
  apply nabla_injective
  rw [h, Nat.cast_zero, zero_smul, add_zero]
  exact (density_wedge 0 unit (shift unit)).symm

theorem Base.translation (h : Base W) (s : ℕ) :
    density 0 (W s) = density s (W 0) + (s : K) • W (s-1) := by
  change nabla (W s) = _
  rw [h s, h.origin, density_wedge]
  rfl

private theorem commute_zero (r : ℕ) (F : Bi K) :
    density 0 (density r F) = density r (density 0 F) + (r : K) • density (r-1) F := by
  rw [← sub_eq_iff_eq_add', density_bracket]
  simp

/-- The non-polynomial base has the same bracket as the polynomial part. -/
theorem Base.cocycle (h : Base W) (r s : ℕ) :
    density r (W s) - density s (W r) = ((s : K)-r) • W (r+s-1) := by
  induction r generalizing s with
  | zero =>
    rw [h.translation, add_sub_cancel_left]
    simp
  | succ r ihr =>
    induction s with
    | zero =>
      rw [h.translation, sub_add_cancel_left]
      simp
      module
    | succ s ihs =>
      apply nabla_injective
      change density 0 _ = density 0 _
      rw [map_sub, map_smul, commute_zero, commute_zero, h.translation (s+1),
        h.translation (r+1), h.translation (r+1+(s+1)-1), map_add, map_add, map_smul, map_smul]
      have h₀ := density_bracket (r+1) (s+1) (W 0)
      have h₁ := ihr (s+1)
      have h₂ := ihs
      rw [show r+1+(s+1)-1 = r+s+1 by omega, Nat.succ_sub_one, Nat.succ_sub_one]
      rw [show r+1+(s+1)-1 = r+s+1 by omega] at h₀
      rw [show r+(s+1)-1 = r+s by omega] at h₁
      rw [show r+1+s-1 = r+s by omega] at h₂
      rw [sub_eq_iff_eq_add.mp h₀, sub_eq_iff_eq_add.mp h₁, sub_eq_iff_eq_add.mp h₂]
      push_cast
      module

/-- (c,F) represents c times the undisturbed kernel plus a symbol F. -/
abbrev Data (K : Type*) := K × Bi K

def augmented (W : ℕ → Bi K) (r : ℕ) : Data K →ₗ[K] Data K where
  toFun X := (0, X.1 • W r + density r X.2)
  map_add' X Y := by
    simp [map_add, add_smul]
    module
  map_smul' c X := by
    simp [smul_add, smul_smul]

theorem Base.augmented_bracket (h : Base W) (r s : ℕ) (X : Data K) :
    augmented W r (augmented W s X) - augmented W s (augmented W r X) =
      ((s : K)-r) • augmented W (r+s-1) X := by
  change ((0 : K) - 0, (0 : K) • W r + density r (X.1 • W s + density s X.2) -
    ((0 : K) • W s + density s (X.1 • W r + density r X.2))) =
    (((s : K)-r) * 0, ((s : K)-r) • (X.1 • W (r+s-1) + density (r+s-1) X.2))
  rw [map_add, map_add, map_smul, map_smul, sub_zero, mul_zero,
    sub_eq_iff_eq_add.mp (h.cocycle r s), sub_eq_iff_eq_add.mp (density_bracket r s X.2)]
  congr 1
  module

end Bornemann.Profile
