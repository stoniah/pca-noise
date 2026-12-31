import Bornemann.Lowering

/-!
The lowering operator on every finite exterior word, the two-node
identity in a field, and a sufficient top-layer criterion. None
assumes a truncation of the exterior algebra itself.
See exterior-principal.md §§3–4.
-/

noncomputable section

namespace Bornemann.Neutral.Fock

open Exterior Finset Endpoint

def clipped (N : ℕ) : Module.End ℚ Space :=
  ∑ j ∈ range N, ψ j * I (j+1)

theorem clip_term (i j : ℕ) (x : Space) :
    ψ j (I (j+1) (E i x)) - E i (ψ j (I (j+1) x)) =
    (if j+1 = i then ψ j x else 0) +
    (if j = 0 then if i = 0 then (1/2 : ℚ) • I 1 x else 0 else 0) := by
  have t := E_car i j (I (j+1) x)
  have h := EI i (j+1) x
  rw [eq_sub_of_add_eq' h, map_sub, sub_sub, add_comm (ψ _ (E _ _)), t]
  split_ifs <;> first | omega | (subst_vars; norm_num [sign])

theorem clipped_comm {i N : ℕ} (hi : i ≤ N) (hn : 0 < N) (x : Space) :
    clipped N (E i x) - E i (clipped N x) = ψ (-freq 0 + i) x := by
  simp only [clipped, LinearMap.sum_apply, Module.End.mul_apply, map_sum,
    ← sum_sub_distrib, clip_term, sum_add_distrib]
  rw [sum_ite_eq' _ 0, if_pos (mem_range.mpr hn)]
  cases i with
  | zero =>
    simp [freq, neg (show (-1 : ℤ) < 0 by decide), sign]
  | succ i =>
    simp only [Nat.succ_ne_zero, if_false, sum_const_zero, add_zero,
      Nat.succ.injEq, sum_ite_eq', if_pos (mem_range.mpr (by omega : i < N))]
    rw [show -freq 0 + ↑(i+1) = (i : ℤ) by unfold freq; omega]

def wedgeList : List ℕ → Space
  | [] => 1
  | i :: w => E i (wedgeList w)

/-- The cutoff may equal the largest index. The zero summand includes
both the half shift and the double contraction. -/
theorem down_word (N : ℕ) (hn : 0 < N) (w : List ℕ) (hw : ∀ i ∈ w, i ≤ N) :
    down 0 (wedgeList w) = clipped N (wedgeList w) := by
  induction w with
  | nil =>
    simp [wedgeList, down_one, clipped, LinearMap.sum_apply, I_one]
  | cons i w ih =>
    have h := model.shift_of (-freq 0) (freq_odd 0).neg i (E i) (E_car i) (wedgeList w)
    change down 0 _ - E i (down 0 _) = ψ (-freq 0 + i) (wedgeList w) at h
    rw [ih (fun j hj => hw j (by simp [hj])), ← clipped_comm (hw i (by simp)) hn] at h
    exact sub_left_inj.mp h

/-- Only the displayed rational algebra. This does not construct
the normalized coordinate or the formal series. -/
theorem two_nodes {K : Type*} [Field K] [CharZero K] (z v u w a b : K)
    (hz : z ≠ 0) (hv : v ≠ 0) (hu : u ≠ 0) (hw : w ≠ 0)
    (hs : z+v ≠ 0) (ht : u+w ≠ 0) :
    let L := a*b*((w-u)/(u+w))
    let P := L - (v-z)/(z+v)
    (P - (b-1))/z + (P + (a-1))/v -
      (a*(2/v-2*b/w) - (2/z-2*a/u)*b)/2 =
      (1/z+1/v-1/u-1/w)*L := by
  dsimp only
  have pair (x y : K) (hx : x ≠ 0) (hy : y ≠ 0) (h : x+y ≠ 0) :
      (1/x+1/y)*((y-x)/(x+y)) = 1/x-1/y := by
    rw [← mul_div_assoc, div_eq_iff h]
    field_simp [hx, hy]
    ring
  linear_combination a*b * pair u w hu hw ht - pair z v hz hv hs

/-- It is sufficient to check an exact lowering relation on any
representatives of the highest masses. The full exponential need
not satisfy this relation at all. -/
theorem Solution.boundary_of_top {τ : ℚ} {R : ℕ → Op ℚ} {c : ℕ → ℚ} {Y : ℕ → Space}
    (h : Solution τ R) (hc : c 0 = (τ-3)/5)
    (ht : ∀ n, Span ℚ (light (2*n)) (exponential e τ n - Y n))
    (hl : ∀ n, Fock.defect c Y n = 0) (j r : ℕ) :
    R (j+r) (2*j+r) (2*r) = expRow ((τ-3)/5) j * expRow ((1-2*τ)/5) r := by
  have same (n : ℕ) : probe (2*n) (exponential e τ n) = probe (2*n) (Y n) := by
    have t := probe_light (ht n)
    rwa [map_sub, sub_eq_zero] at t
  have hzero (n : ℕ) : probe (2*n+1) (Fock.defect c (exponential e τ) n) = 0 := by
    rw [probe_defect, same, same, ← probe_defect, hl, map_zero]
  rw [h.bounds.2, (h.defect_iff c).mp hzero, hc]

end Bornemann.Neutral.Fock
