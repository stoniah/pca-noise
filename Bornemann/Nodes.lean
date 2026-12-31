import Bornemann.TopRecursion
import Mathlib.RingTheory.PowerSeries.Inverse

/-!
Evaluate the one-variable series at h x². The indeterminate of Mathlib's
power series is h. The node x is an arbitrary element of the base field.
-/

noncomputable section

namespace Bornemann.Profile.Taylor.Extreme

open Coordinate PowerSeries

variable {K : Type*} [Field K]

local infixl:70 " ⋆ " => conv

theorem series_prod (a b : Sym K) : mk (a ⋆ b) = mk a * mk b := by
  apply PowerSeries.ext
  intro n
  rw [coeff_mk, coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  simp only [coeff_mk, conv]

theorem series_add (a b : Sym K) : mk (a+b) = mk a + mk b := by
  ext n
  simp [coeff_mk]

theorem series_sub (a b : Sym K) : mk (a-b) = mk a - mk b := by
  ext n
  simp [coeff_mk]

theorem series_scale (c : K) (a : Sym K) : mk (c • a) = C K c * mk a := by
  apply PowerSeries.ext
  intro n
  rw [coeff_mk, coeff_C_mul, coeff_mk, Pi.smul_apply, smul_eq_mul]

def node (x : K) (a : Sym K) := mk (evenAt x a)

theorem node_prod (x : K) (a b : Sym K) :
    node x (a ⋆ b) = node x a * node x b := by
  rw [node, node, node, ← series_prod]
  apply congrArg (PowerSeries.mk (R := K))
  funext n
  rw [evenAt, conv, conv, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i hi
  have := Finset.mem_range.mp hi
  rw [show 2*n = 2*i+2*(n-i) by omega, pow_add, evenAt, evenAt]
  ring

theorem node_zero (x : K) (a : Sym K) : constantCoeff K (node x a) = a 0 := by
  simp [node, constantCoeff_mk, evenAt]

theorem node_unit (x : K) {a : Sym K} (ha : a 0 = 1) : IsUnit (node x a) := by
  rw [isUnit_iff_constantCoeff, node_zero, ha]
  exact isUnit_one

theorem node_inverse (x : K) {a : Sym K} (ha : a 0 = 1) :
    node x a * node x (inverse a) = 1 := by
  rw [← node_prod, invert ha]
  apply PowerSeries.ext
  intro n
  cases n <;> simp [node, coeff_mk, evenAt, unit, coeff_one]

theorem node_factor (x c : K) (φ : Sym K) :
    node x (factor c φ) = 1 + X * (C K c * (C K (x^2) * node x φ)) := by
  apply PowerSeries.ext
  intro n
  cases n with
  | zero => rw [map_add, coeff_zero_X_mul, add_zero, coeff_one, node, coeff_mk]
            simp [factor, evenAt]
  | succ n =>
    rw [map_add, coeff_succ_X_mul, coeff_C_mul, coeff_C_mul, node, node,
      coeff_mk, coeff_mk, coeff_one]
    simp only [Nat.succ_ne_zero, if_false, zero_add, evenAt, factor, Nat.mul_succ, pow_add]
    ring

theorem node_odd (x : K) (a : Sym K) : mk (oddAt x a) = C K x * node x a := by
  apply PowerSeries.ext
  intro n
  rw [coeff_mk, coeff_C_mul, node, coeff_mk, oddAt, evenAt, pow_succ]
  ring

theorem node_neg (x : K) (a : Sym K) : node (-x) a = node x a := by
  unfold node
  apply congrArg (PowerSeries.mk (R := K))
  funext n
  rw [evenAt, evenAt, pow_mul, pow_mul, neg_sq]

def rho (τ x : K) := C K x * node x (velocity τ)
def amp (τ x : K) := node x (densityEdge τ)
def ell (τ x : K) := node x (factor (2-τ) (coordinate τ)) *
  node x (inverse (factor τ (coordinate τ)))
def spectral (τ x : K) := rho τ x * node x (factor τ (coordinate τ)) *
  node x (inverse (factor 1 (coordinate τ)))

theorem rho_zero (τ x : K) : constantCoeff K (rho τ x) = x := by
  rw [rho, map_mul, constantCoeff_C, node_zero, velocity, inverse, mul_one]

theorem spectral_neg (τ x : K) : spectral τ (-x) = -spectral τ x := by
  simp only [spectral, rho, node_neg, map_neg, neg_mul]

variable [CharZero K]

theorem jac_base (τ : K) : jac (coordinate τ) 0 = 1 := by
  simp [jac, euler, (turning τ).start]

theorem scalar_node (τ x : K) :
    mk (oddAt x (primaryEdge τ)) = rho τ x * amp τ x := by
  rw [node_odd, rho, amp, density_eq, node_prod, mul_assoc,
    ← mul_assoc (node x (velocity τ)), mul_comm (node x (velocity τ)), velocity,
    node_inverse x (jac_base τ), one_mul]

theorem secondary_node (τ x : K) :
    node x (secondaryEdge τ) = ell τ x * amp τ x := by
  have h := congrArg (node x) (secondary_eq τ)
  rw [node_prod, node_prod] at h
  have e := node_inverse x (show factor τ (coordinate τ) 0 = 1 from rfl)
  unfold ell amp
  calc
    _ = (node x (factor τ (coordinate τ)) * node x (inverse (factor τ (coordinate τ)))) *
        node x (secondaryEdge τ) := by rw [e, one_mul]
    _ = _ := by linear_combination node x (inverse (factor τ (coordinate τ))) * h

theorem raw_kernel (τ x y : K) :
    (rho τ x + rho τ y) *
      ((C K x + C K y) * mk (kernelEdge τ x y) + (C K y - C K x)) =
    (C K x + C K y) * (amp τ x * amp τ y) *
      (ell τ x * rho τ y - ell τ y * rho τ x) := by
  have e := congrArg mk (skew_equation τ x y)
  dsimp only [densityFlux, crossFlux, transport] at e
  simp only [series_add, series_sub, series_scale, series_prod, scalar_node,
    map_add, map_sub] at e
  simp only [node_odd] at e
  change (C K x + C K y) * ((rho τ x + rho τ y) * mk (kernelEdge τ x y)) +
    (C K y - C K x) * (rho τ x + rho τ y) =
    (C K x + C K y) * (node x (secondaryEdge τ) * (rho τ y * amp τ y) -
      node y (secondaryEdge τ) * (rho τ x * amp τ x)) at e
  rw [secondary_node, secondary_node] at e
  linear_combination e

end Bornemann.Profile.Taylor.Extreme
