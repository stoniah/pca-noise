import Bornemann.Homogeneous

/-!
Top bivariate equation of exterior-principal.md §3. The velocity is
applied to the correction and to the original Airy kernel separately.
The final equation is cleared of the denominator x + y.
-/

noncomputable section

namespace Bornemann.Profile.Taylor.Extreme

open Finset Coordinate Flow Wave

variable {K : Type*} [Field K]

local infixl:70 " ⋆ " => conv

theorem hom_base (x y : K) (r : ℕ) :
    (x+y) * hom (2*r+1) x y (variation r) =
    (x^(2*r+1)+y^(2*r+1)) * (y-x) := by
  have h : Base (variation (K := K)) := variation_base
  have ht := unit_bound (K := K)
  have he (f : Sym K) (d : ℕ) (hf : Fits d f) :
      move r f (d+2*r+1) = f d := by rw [move, shift, hf.pow_top]
  rw [← hom_nabla (h.bound r), h r, hom_add, hom_smul,
    hom_vanish (h.bound (r-1)) (by omega), mul_zero, add_zero, baseWave, hom_add]
  have l := hom_wedge (ht.move_bound r) ht.shift_bound x y
  have u := hom_wedge ht (ht.shift_bound.move_bound r) x y
  rw [he _ _ ht] at l
  rw [he _ _ ht.shift_bound] at u
  rw [show 0+(0+1+2*r+1) = 2*r+1+1 by omega] at u
  rw [show 0+2*r+1+(0+1) = 2*r+1+1 by omega] at l
  rw [l, u]
  simp only [Nat.zero_add, shift, unit, pow_zero, pow_one,
    show 1+2*r+1 = 2*r+1+1 by omega, pow_succ x (2*r+1), pow_succ y (2*r+1)]
  ring

def evenAt (x : K) (a : Sym K) (n : ℕ) := x^(2*n) * a n

def oddAt (x : K) (a : Sym K) (n : ℕ) := x^(2*n+1) * a n

def transport (x y : K) (a : Sym K) := oddAt x a + oddAt y a

def crossFlux (x y : K) (Q F : Sym K) :=
  evenAt x Q ⋆ oddAt y F - evenAt y Q ⋆ oddAt x F

theorem hom_flux (x y : K) {q f : Rows K} (hq : Bounded 0 q) (hf : Bounded 0 f)
    (n : ℕ) :
    hom (2*n+1) x y (flux q f n) =
    crossFlux x y (edge 0 q) (edge 0 f) n := by
  rw [flux, hom_sum, crossFlux, Pi.sub_apply, conv, conv, ← sum_sub_distrib]
  apply sum_congr rfl
  intro i hi
  have := mem_range.mp hi
  have e := hom_wedge (hq n i (by omega)) (hf n (n-i) (by omega)).shift_bound x y
  rw [show 2*i+0+(2*(n-i)+0+1) = 2*n+1 by omega] at e
  rw [e, shift]
  simp only [edge, Nat.add_zero, evenAt, oddAt]
  ring

def kernelEdge (τ x y : K) (n : ℕ) := hom (2*n) x y (skewRows τ n)

theorem kernel_zero (τ x y : K) [CharZero K] : kernelEdge τ x y 0 = 0 := by
  simp [kernelEdge, (canonical_rows τ).1, hom]

theorem expand_speed {v D : Sym K} (hv : v 0 = 1) (hd : D 0 = 0)
    (x y : K) (n : ℕ) :
    (transport x y v ⋆ D) (n+1) =
      (x+y)*D (n+1) + ∑ i ∈ range n, v (i+1) *
        ((x^(2*(i+1)+1)+y^(2*(i+1)+1)) * D (n-i)) := by
  rw [conv, sum_range_succ', sum_range_succ, Nat.sub_zero,
    Nat.sub_self, hd, mul_zero, add_zero, add_comm]
  congr 1
  · simp [transport, oddAt, hv]
  apply sum_congr rfl
  intro i hi
  simp only [transport, Pi.add_apply, oddAt, Nat.succ_sub_succ_eq_sub]
  ring

def velocity (τ : K) := inverse (jac (coordinate τ))

def densityFlux (τ x y : K) := crossFlux x y (secondaryEdge τ) (primaryEdge τ)

variable [CharZero K]

/-- At each positive order, the correction alone leaves a base term. -/
theorem correction (τ x y : K) (n : ℕ) :
    (transport x y (velocity τ) ⋆ kernelEdge τ x y) (n+1) =
      densityFlux τ x y (n+1) -
      velocity τ (n+1) * hom (2*(n+1)+1) x y (variation (n+1)) := by
  have h := canonical_rows τ
  have hw (i : ℕ) (hi : 0 < i) := (h.2.2 i hi).1
  have hv : velocity τ 0 = 1 := by rw [velocity, inverse]
  have ea : (x+y) * kernelEdge τ x y (n+1) =
      hom (2*(n+1)+1) x y (forcing variation (skewRows τ) (velocity τ)
        (secondRow τ) (unweighted τ) n) := by
    rw [kernelEdge, ← hom_nabla (hw (n+1) (by omega)), h.2.1 n]
    rfl
  rw [expand_speed hv (kernel_zero τ x y), ea, forcing, hom_sub, hom_sub,
    hom_flux x y (second_bound τ) (scalar_bound τ), hom_smul, hom_sum]
  have cancel (a b c : K) (e : b = c) : a - b + c = a := by rw [e, sub_add_cancel]
  apply cancel
  apply sum_congr rfl
  intro i hi
  have := mem_range.mp hi
  rw [hom_smul, show 2*(n+1)+1 = 2*(n-i)+2*(i+1)+1 by omega,
    hom_act (hw (n-i) (by omega))]
  rfl

/-- Cleared equation for the complete homogeneous series including the
undisturbed kernel. No hypothesis that x+y or either node is nonzero. -/
theorem skew_equation (τ x y : K) :
    let V := transport x y (velocity τ)
    (x+y) • (V ⋆ kernelEdge τ x y) + (y-x) • V =
      (x+y) • densityFlux τ x y := by
  dsimp only
  funext n
  cases n with
  | zero =>
    have hv : velocity τ 0 = 1 := by rw [velocity, inverse]
    have hp : primaryEdge τ 0 = 1 := scalar_start (turning τ)
    have hq : secondaryEdge τ 0 = 1 := by
      have e := congrFun (secondary_eq τ) 0
      simpa [conv, factor, (density_square τ).1] using e
    simp [conv, kernel_zero, densityFlux, crossFlux, transport, evenAt, oddAt, hp, hq, hv]
    ring
  | succ n =>
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, correction]
    have e := hom_base x y (n+1)
    simp only [transport, Pi.add_apply, oddAt]
    linear_combination -(velocity τ (n+1)) * e

end Bornemann.Profile.Taylor.Extreme
