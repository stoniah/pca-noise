import Bornemann.Normalization

/-!
Degree before the turning-point change. Both formal symbols have the
same coefficient of z^(5j), including when it vanishes. Connect the
normalized recursion directly to the division tests after the change.
-/

noncomputable section

namespace Bornemann.Profile.Wave

open Finset Coordinate

variable {K : Type*} [Field K] {u : Sym K} {d : ℕ}

private theorem first_bound (τ : K) (h : Fits d u) : Fits (d+4) (first τ u) := by
  intro i hi
  simp only [first, Pi.sub_apply, Pi.smul_apply, h.spatial_bound.spatial_bound i (by omega),
    h.shift_bound.shift_bound.spatial_bound i (by omega), h.shift_bound i (by omega),
    smul_zero, sub_zero]

private theorem second_bound (τ : K) (h : Fits d u) : Fits (d+6) (second τ u) := by
  intro i hi
  simp only [second, Pi.add_apply, Pi.smul_apply,
    h.shift_bound.shift_bound.spatial_bound.spatial_bound i (by omega),
    h.shift_bound.spatial_bound i (by omega), h i (by omega), smul_zero, add_zero]

private theorem top_step (h : Fits d u) : spatial u (d+2) = u d := by
  rw [spatial, shift, shift, diff, h (d+2+1) (by omega), mul_zero, sub_zero]

private theorem first_top (τ : K) (h : Fits d u) :
    first τ u (d+4) = (1-2*τ)*u d := by
  simp only [first, Pi.sub_apply, Pi.smul_apply, top_step h.spatial_bound, top_step h,
    top_step h.shift_bound.shift_bound, h.shift_bound (d+4) (by omega), smul_eq_mul]
  rw [shift, shift]
  ring

theorem primary_bound (τ : K) (n : ℕ) : Fits (5*n) (primary τ n) := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    match n with
    | 0 => rw [primary]; exact unit_bound
    | 1 =>
      rintro (_|i) hi
      · omega
      rw [primary, integrate, first_bound τ unit_bound i (by omega), zero_div]
    | n+2 =>
      rintro (_|i) hi
      · omega
      rw [primary, integrate, Pi.sub_apply, first_bound τ (ih (n+1) (by omega)) i (by omega),
        second_bound τ (ih n (by omega)) i (by omega), sub_zero, zero_div]

theorem primary_top [CharZero K] (τ : K) (n : ℕ) :
    (↑(5*(n+1)) : K) * primary τ (n+1) (5*(n+1)) =
      (1-2*τ)*primary τ n (5*n) := by
  have he := congrFun (congrFun (primary_solves τ) (n+1)) (5*n+4)
  simp only [dz, Flow.deriv, smul_eq_mul] at he
  rw [show 5*(n+1) = 5*n+4+1 by omega, he]
  cases n with
  | zero => rw [source_one, first_top τ (primary_bound τ 0)]
  | succ n =>
    rw [source_succ, Pi.sub_apply, second_bound τ (primary_bound τ n) _ (by omega),
      sub_zero, first_top τ (primary_bound τ (n+1))]

private theorem transfer_high (τ : K) (n i : ℕ) (hi : 5*n ≤ i) :
    transfer τ (primary τ) n i = primary τ n i := by
  match n with
  | 0 => rw [transfer_base]
  | 1 =>
    simp only [transfer, Pi.sub_apply, Pi.add_apply, Pi.smul_apply, H, M, Z,
      (primary_bound τ 0).shift_bound.shift_bound i (by omega),
      (primary_bound τ 0).spatial_bound i (by omega), Pi.zero_apply, smul_zero,
      sub_zero, add_zero]
  | n+2 =>
    simp only [transfer, Pi.sub_apply, Pi.add_apply, Pi.smul_apply, H, M, Z,
      (primary_bound τ (n+1)).shift_bound.shift_bound i (by omega),
      (primary_bound τ (n+1)).spatial_bound i (by omega),
      (primary_bound τ n).spatial_bound.shift_bound.shift_bound i (by omega),
      smul_zero, sub_zero, add_zero]

theorem secondary_high (τ : K) (n i : ℕ) (hi : 5*n ≤ i) :
    secondary τ n i = primary τ n i := by
  rw [secondary, lift_prod, sum_range_succ', Nat.sub_zero, inverse, one_mul,
    transfer_high τ n i hi]
  have hz : (∑ j ∈ range n, inverse (gamma τ) (j+1) *
      transfer τ (primary τ) (n-(j+1)) i) = 0 := by
    apply sum_eq_zero
    intro j hj
    have := mem_range.mp hj
    rw [transfer_high τ _ _ (by omega), primary_bound τ _ _ (by omega), mul_zero]
  rw [hz, zero_add]

theorem secondary_bound (τ : K) (n : ℕ) : Fits (5*n) (secondary τ n) := by
  intro i hi
  rw [secondary_high _ _ _ (by omega), primary_bound τ _ _ hi]

variable [CharZero K] {φ : Sym K}

/-- All transformed division tests hold for the canonical input, without
an extra assumption on either profile's mixed identity or degree. -/
theorem wave_compatible (τ : K) (hp : φ 0 = 1) (j : ℕ) :
    Compatible (residual variation (inverse (jac φ))
      (pullback generator φ (secondary τ)) (scalar φ (primary τ)) j) :=
  mixed_compatible hp (secondary_base τ) (by rw [primary]) (wave_mixed τ) j

theorem wave_kernel (τ : K) (hp : φ 0 = 1)
    (bq : ∀ i, Fits (2*i) (pullback generator φ (secondary τ) i))
    (bf : ∀ i, Fits (2*i) (scalar φ (primary τ) i)) :
    ∃ T, Pulled variation T (inverse (jac φ))
      (pullback generator φ (secondary τ)) (scalar φ (primary τ)) ∧
      ∀ j, 0 < j → Weight (2*j) (T j) ∧ Skew (T j) ∧
        T j 0 = pullback generator φ (primary τ) j :=
  mixed_to_kernel hp (secondary_base τ) (by rw [primary]) (wave_mixed τ)
    (congrFun (secondary_constant τ)) bq bf

end Bornemann.Profile.Wave
