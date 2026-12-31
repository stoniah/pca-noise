import Bornemann.Nodes

/-!
Derive the two-node formula (4) of exterior-principal.md from the
actual skew recursion, including the base variation. The formula is
in formal power series over any characteristic-zero field.
-/

noncomputable section

namespace Bornemann.Profile.Taylor.Extreme

open Coordinate PowerSeries

section Algebra

variable {R : Type*} [CommRing R]

private theorem mixed {j b c p r t x : R} (hc : IsUnit c)
    (e : j*j*(p*c) = b*b) (hr : j*r = x) (ht : c*t = r*b) :
    r*t*b = x^2*p := by
  apply hc.mul_left_cancel
  linear_combination r*b * ht - r^2 * e + (j*r+x)*p*c * hr

private theorem nodes_identity {a b r s t u m : R}
    (ht : t*(a+1) = 2*r) (hu : u*(b+1) = 2*s)
    (ha : a-1 = m*r*t) (hb : b-1 = m*s*u) :
    (a*s-b*r)*(t+u) = (r+s)*(u-t) := by
  linear_combination s * ht - r * hu + (s*u) * ha - (r*t) * hb

end Algebra

variable {K : Type*} [Field K] [CharZero K]

/-- t is the odd coordinate x sqrt(φ/C). The next two equations keep
the signs and apply at x = 0 as well as at the exceptional shapes. -/
theorem spectral_identities (τ x : K) :
    let t := spectral τ x
    let r := rho τ x
    let l := ell τ x
    let φ := coordinate τ
    t^2 * node x (factor 1 φ) = (C K x)^2 * node x φ ∧
    t*(l+1) = 2*r ∧ l-1 = (2*(1-C K τ)*X)*r*t := by
  let φ := coordinate τ
  let j := node x (jac φ)
  let b := node x (factor τ φ)
  let c := node x (factor 1 φ)
  let d := node x (factor (2-τ) φ)
  let p := node x φ
  let r := rho τ x
  let t := spectral τ x
  let l := ell τ x
  have hc : IsUnit c := node_unit x (show factor 1 φ 0 = 1 from rfl)
  have hb : IsUnit b := node_unit x (show factor τ φ 0 = 1 from rfl)
  have eq : j*j*(p*c) = b*b := by
    have e := congrArg (node x) (turning τ).equation
    simp only [node_prod] at e
    exact e
  have hr : j*r = C K x := by
    change node x (jac (coordinate τ)) * (C K x * node x (inverse (jac (coordinate τ)))) = _
    rw [mul_left_comm, node_inverse x (jac_base τ), mul_one]
  have ht : c*t = r*b := by
    change c * (r*b*node x (inverse (factor 1 φ))) = _
    rw [mul_left_comm]
    have hi : c * node x (inverse (factor 1 φ)) = 1 :=
      node_inverse x (show factor 1 φ 0 = 1 from rfl)
    rw [hi, mul_one]
  have hl : b*l = d := by
    change b * (d*node x (inverse (factor τ φ))) = _
    rw [mul_left_comm]
    have hi : b * node x (inverse (factor τ φ)) = 1 :=
      node_inverse x (show factor τ φ 0 = 1 from rfl)
    rw [hi, mul_one]
  have hm := mixed hc eq hr ht
  have hsum : d+b = 2*c := by
    dsimp only [d, b, c]
    rw [node_factor, node_factor, node_factor, map_sub, map_ofNat, map_one]
    ring
  have hdiff : d-b = (2*(1-C K τ)*X)*((C K x)^2*p) := by
    dsimp only [d, b, p]
    rw [node_factor, node_factor, map_sub, map_ofNat, map_pow]
    ring
  change t^2 * c = (C K x)^2*p ∧ t*(l+1) = 2*r ∧ l-1 = (2*(1-C K τ)*X)*r*t
  constructor
  · linear_combination t * ht + hm
  constructor
  · apply hb.mul_left_cancel
    linear_combination t * hl + t * hsum + 2 * ht
  · apply hb.mul_left_cancel
    linear_combination hl + hdiff - (2*(1-C K τ)*X) * hm

omit [CharZero K] in
theorem spectral_start (τ x : K) : constantCoeff K (spectral τ x) = x := by
  rw [spectral, map_mul, map_mul, rho_zero, node_zero, node_zero, inverse, factor,
    mul_one, mul_one]

/-- Cleared version of the top skew formula. The kernelEdge series
is computed by the original recursion and has constant term zero. -/
theorem spectral_kernel (τ x y : K) :
    ((C K x + C K y) * mk (kernelEdge τ x y) + (C K y - C K x)) *
        (spectral τ x + spectral τ y) =
      (C K x + C K y) * (amp τ x * amp τ y) * (spectral τ y - spectral τ x) := by
  by_cases he : x+y = 0
  · have hy : y = -x := eq_neg_of_add_eq_zero_left ((add_comm y x).trans he)
    rw [hy, spectral_neg, map_neg, add_neg_cancel, add_neg_cancel, zero_mul,
      zero_mul, zero_mul, mul_zero]
  have h : IsUnit (rho τ x + rho τ y) := by
    rw [isUnit_iff_constantCoeff, map_add, rho_zero, rho_zero]
    exact isUnit_iff_ne_zero.mpr he
  have hx := (spectral_identities τ x).2
  have hy := (spectral_identities τ y).2
  have e := nodes_identity hx.1 hy.1 hx.2 hy.2
  apply h.mul_left_cancel
  rw [← mul_assoc, raw_kernel, mul_assoc ((C K x+C K y)*(amp τ x*amp τ y)), e]
  ring

end Bornemann.Profile.Taylor.Extreme
