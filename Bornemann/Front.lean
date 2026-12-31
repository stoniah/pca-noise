import Bornemann.Restoration

/-! Exact transport at equality p + 2 k = 4 n, for the full arrays
of coefficients. Inverting the one-dimensional exponential convolution
requires no hypotheses on the lower-order Taylor coefficients. -/

noncomputable section

namespace Bornemann.Endpoint

open Finset Profile Profile.Flow Profile.Coordinate

variable {K : Type*} [Field K] {φ : Sym K} {P R : ℕ → Op K}

/-- Line with fixed n-r = j, k = 2 n - r and p = 2 r. -/
def front (P : ℕ → Op K) (j r : ℕ) := P (j+r) (2*j+r) (2*r)

theorem pull_front (hφ : φ 0 = 1) (hr : ∀ i, Region i (R i)) (j : ℕ) :
    front (pull φ R) j = conv (expRow (φ 1)) (front R j) := by
  funext r
  simp only [front, pull, sum_apply, conv]
  rw [reverseSum (j+r)]
  have form (i : ℕ) (hi : i < j+r+1) :
      transfer φ (j+r-(j+r-i)) (R (j+r-i)) (2*j+r) (2*r) =
        if i ≤ r then expRow (φ 1) i * R (j+(r-i)) (2*j+(r-i)) (2*(r-i)) else 0 := by
    rw [show j+r-(j+r-i) = i by omega,
      transfer_boundary hφ (hr (j+r-i)) (by omega)]
    by_cases h : i ≤ r
    · rw [if_pos (by omega), if_pos h, show j+r-i = j+(r-i) by omega,
        show 2*j+r-i = 2*j+(r-i) by omega, show 2*r-2*i = 2*(r-i) by omega]
    · rw [if_neg (by omega), if_neg h]
  symm
  trans ∑ i ∈ range (r+1),
      transfer φ (j+r-(j+r-i)) (R (j+r-i)) (2*j+r) (2*r)
  · apply sum_congr rfl
    intro i hi
    have := mem_range.mp hi
    rw [form i (by omega), if_pos (by omega)]
  · apply sum_subset (range_mono (by omega))
    intro i hi hn
    simp only [mem_range] at hi hn
    rw [form i hi, if_neg (by omega)]

theorem input_front (hp : Input P) (j : ℕ) :
    front P j = P j (2*j) 0 • unit := by
  funext r
  cases r with
  | zero => simp [front, unit]
  | succ r =>
    simp [front, unit]
    by_contra e
    have := hp.2 (j+r.succ) (by omega) _ _ e
    omega

variable [CharZero K]

theorem expRow_deriv (c : K) : deriv K (expRow c) = c • expRow c := by
  funext i
  have t : ((↑(i+1) : K)) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  simp only [deriv, expRow, Pi.smul_apply, smul_eq_mul, Nat.factorial_succ,
    Nat.cast_mul, mul_inv_rev, pow_succ]
  calc
    _ = ((↑(i+1) : K) * (↑(i+1) : K)⁻¹) * (c * ((i.factorial : K)⁻¹ * c^i)) := by ring
    _ = _ := by rw [mul_inv_cancel₀ t, one_mul]

theorem expRow_inverse (c : K) :
    conv (expRow (-c)) (expRow c) = unit := by
  have h : deriv K (conv (expRow (-c)) (expRow c)) = 0 := by
    rw [derivative, expRow_deriv, expRow_deriv, Taylor.scale_conv, comm (_ • _),
      Taylor.scale_conv, comm (expRow c), neg_smul, neg_add_cancel]
  funext r
  cases r with
  | zero => simp [conv, unit, expRow]
  | succ i =>
    have e := congrFun h i
    simp only [deriv, smul_eq_mul, Pi.zero_apply] at e
    exact (mul_eq_zero.mp e).resolve_left (Nat.cast_ne_zero.mpr (by omega))

theorem restore_front (hφ : φ 0 = 1) (hp : Input P) (j r : ℕ) :
    restore φ P (j+r) (2*j+r) (2*r) =
      P j (2*j) 0 * expRow (-φ 1) r := by
  have e := pull_front hφ (R := restore φ P) (restore_region φ hp) j
  rw [pull_restore, input_front hp] at e
  have t := congrArg (conv (expRow (-φ 1))) e
  simp only [Taylor.scale_conv, ← assoc, expRow_inverse, unit_left] at t
  rw [comm _ unit, unit_left] at t
  exact congrFun t.symm r

end Bornemann.Endpoint
