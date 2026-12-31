import Bornemann.DensityEdge

/-!
Top homogeneous part of (7) of edge-exterior.md, in two free variables.
Evaluate at any two field elements, without division by their sum.
-/

noncomputable section

namespace Bornemann.Profile.Taylor.Extreme

open Finset Coordinate Flow Wave

variable {K : Type*} [Field K] {F G : Bi K} {d p i j : ℕ} {f g : Sym K}

def hom (d : ℕ) (x y : K) (F : Bi K) :=
  ∑ i ∈ range (d+1), F i (d-i) * x^i * y^(d-i)

theorem hom_add (d : ℕ) (x y : K) (F G : Bi K) :
    hom d x y (F+G) = hom d x y F + hom d x y G := by
  simp [hom, add_mul, sum_add_distrib]

theorem hom_sub (d : ℕ) (x y : K) (F G : Bi K) :
    hom d x y (F-G) = hom d x y F - hom d x y G := by
  simp [hom, sub_mul, sum_sub_distrib]

theorem hom_smul (d : ℕ) (x y c : K) (F : Bi K) :
    hom d x y (c • F) = c * hom d x y F := by
  simp [hom, mul_sum, mul_assoc]

theorem hom_sum (d : ℕ) (x y : K) (t : Finset ℕ) (u : ℕ → Bi K) :
    hom d x y (∑ i ∈ t, u i) = ∑ i ∈ t, hom d x y (u i) := by
  simp only [hom, sum_apply, sum_mul]
  rw [sum_comm]

theorem hom_vanish (h : Weight p F) (e : p < d) (x y : K) :
    hom d x y F = 0 := by
  apply sum_eq_zero
  intro i hi
  have := mem_range.mp hi
  rw [h i (d-i) (by omega), zero_mul, zero_mul]

theorem hom_tensor (hf : Fits d f) (hg : Fits p g) (x y : K) :
    hom (d+p) x y (fun i j => f i * g j) = f d * g p * x^d * y^p := by
  rw [hom, sum_eq_single_of_mem d (mem_range.mpr (by omega))]
  · rw [Nat.add_sub_cancel_left]
  intro i hi hne
  by_cases e : d < i
  · rw [hf i (by omega), zero_mul, zero_mul, zero_mul]
  rw [hg _ (by omega), mul_zero, zero_mul, zero_mul]

theorem hom_wedge (hf : Fits d f) (hg : Fits p g) (x y : K) :
    hom (d+p) x y (wedge f g) = f d * g p * (x^d * y^p - x^p * y^d) := by
  change hom (d+p) x y ((fun i j => f i * g j) - (fun i j => g i * f j)) = _
  rw [hom_sub, hom_tensor hf hg, Nat.add_comm d p, hom_tensor hg hf]
  ring

/-- At the extreme degree the -∂z part of each spatial factor is absent.
If the held index already exceeds the budget, the entire column vanishes. -/
theorem move_hit (hf : Fits d f p) (r : ℕ) (e : i+p = d+2*r+1) :
    move r f i = if 2*r+1 ≤ i then f (i-(2*r+1)) else 0 := by
  split
  next h =>
    have h' : Fits (i-(2*r+1)) f := fun k hk => hf k (by omega)
    rw [move, show i = (i-(2*r+1)+2*r)+1 by omega, shift, h'.pow_top]
    congr 1
    omega
  next h =>
    have h0 : f = 0 := funext (fun k => hf k (by omega))
    rw [h0]
    exact congrFun (map_zero (generator r)) i

private theorem left_sum (d m : ℕ) (F : Bi K) (x y : K) :
    (∑ i ∈ range (d+m+1), (if m ≤ i then F (i-m) (d+m-i) else 0) *
        x^i * y^(d+m-i)) = x^m * hom d x y F := by
  rw [show d+m+1 = m+(d+1) by omega, sum_range_add, sum_eq_zero, zero_add,
    hom, mul_sum]
  · apply sum_congr rfl
    intro i hi
    rw [if_pos (by omega : m ≤ m+i), Nat.add_sub_cancel_left, pow_add,
      show d+m-(m+i) = d-i by omega]
    ring
  intro i hi
  rw [if_neg (not_le.mpr (mem_range.mp hi)), zero_mul, zero_mul]

private theorem right_sum (d m : ℕ) (F : Bi K) (x y : K) :
    (∑ i ∈ range (d+m+1), (if m ≤ d+m-i then F i (d+m-i-m) else 0) *
        x^i * y^(d+m-i)) = y^m * hom d x y F := by
  rw [show d+m+1 = d+1+m by omega, sum_range_add]
  have zero : (∑ i ∈ range m, (if m ≤ d+m-(d+1+i) then
      F (d+1+i) (d+m-(d+1+i)-m) else 0) * x^(d+1+i) * y^(d+m-(d+1+i))) = 0 := by
    apply sum_eq_zero
    intro i hi
    have := mem_range.mp hi
    rw [if_neg (by omega : ¬ m ≤ d+m-(d+1+i)), zero_mul, zero_mul]
  rw [zero, add_zero, hom, mul_sum]
  apply sum_congr rfl
  intro i hi
  have := mem_range.mp hi
  rw [if_pos (by omega : m ≤ d+m-i), show d+m-i-m = d-i by omega,
    show d+m-i = m+(d-i) by omega, pow_add]
  ring

theorem hom_act (h : Weight d F) (r : ℕ) (x y : K) :
    hom (d+2*r+1) x y (act r F) = (x^(2*r+1)+y^(2*r+1)) * hom d x y F := by
  rw [add_mul, ← left_sum, ← right_sum, ← sum_add_distrib, hom, Nat.add_assoc d (2*r) 1]
  apply sum_congr rfl
  intro i hi
  have := mem_range.mp hi
  let j := d+(2*r+1)-i
  have col : Fits d (fun k => F k j) j := fun k hk => h k j hk
  have row : Fits d (F i) i := fun k hk => h i k (by omega)
  rw [act, move_hit col r (i := i) (by dsimp [j]; omega),
    move_hit row r (i := j) (by dsimp [j]; omega), add_mul, add_mul]

theorem hom_nabla (h : Weight d F) (x y : K) :
    hom (d+1) x y (nabla F) = (x+y) * hom d x y F := by
  simpa only [act_zero, Nat.mul_zero, Nat.add_zero, Nat.zero_add, pow_one]
    using hom_act h 0 x y

end Bornemann.Profile.Taylor.Extreme
