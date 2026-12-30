import Bornemann.Pullback

/-!
From the mixed normalization in wave-symbol.md (2) to the transported
kernel equation. No bound on the untransformed symbols is required.
-/

noncomputable section

namespace Bornemann.Profile

open Finset Coordinate

variable {K : Type*} [Field K]

/-- Coefficient n of q(z) f(v). -/
def tensorRow (q f : ℕ → Sym K) (n i j : ℕ) :=
  ∑ r ∈ range (n+1), q r i * f (n-r) j

def symmetricRow (q f : ℕ → Sym K) (n i j : ℕ) :=
  tensorRow q f n i j + tensorRow q f n j i

/-- The positive h coefficients of q(z) f(-z) + q(-z) f(z) vanish. -/
def Mixed (q f : ℕ → Sym K) := ∀ n, 0 < n → Compatible (symmetricRow q f n)

theorem diagonal_formula (F : Bi K) (m k : ℕ) :
    diagonal F m k = ∑ j ∈ range (m+1), (-1 : K)^j * F (m-j) (k+j) := by
  induction m generalizing k with
  | zero => simp [diagonal]
  | succ m ih =>
    rw [diagonal, sum_range_succ', ih]
    rw [sub_eq_add_neg, add_comm, ← sum_neg_distrib, pow_zero, one_mul, Nat.sub_zero,
      Nat.add_zero]
    congr 1
    apply sum_congr rfl
    intro i _
    rw [pow_succ, mul_neg_one, neg_mul, Nat.succ_sub_succ_eq_sub,
      show k+(i+1) = k+1+i by omega]

variable {q f : ℕ → Sym K}

private theorem flux_succ (n i j : ℕ) :
    flux q f n (i+1) (j+1) = tensorRow q f n (i+1) j - tensorRow q f n (j+1) i := by
  simp only [flux, sum_apply, wedge, shift, tensorRow, sum_sub_distrib]
  simp [mul_comm]

private theorem flux_axis (n i : ℕ) :
    flux q f n (i+1) 0 = -tensorRow q f n 0 i := by
  simp [flux, sum_apply, wedge, shift, tensorRow, mul_comm, sum_neg_distrib]

private theorem flux_first (n j : ℕ) :
    flux q f n 0 (j+1) = tensorRow q f n 0 j := by
  simp [flux, sum_apply, wedge, shift, tensorRow]

/-- The interior entries telescope before specialization to v = -z. -/
theorem flux_diagonal (n m k : ℕ) :
    diagonal (flux q f n) (m+1) k =
      shift (tensorRow q f n (m+1)) k - diagonal (symmetricRow q f n) m k := by
  induction m generalizing k with
  | zero =>
    simp only [diagonal, flux_first, symmetricRow]
    cases k with
    | zero => rw [flux_axis, shift]; ring
    | succ k => rw [flux_succ, shift]; ring
  | succ m ih =>
    rw [diagonal, ih (k+1), shift]
    change _ = _ - (symmetricRow q f n (m+1) k - diagonal (symmetricRow q f n) m (k+1))
    rw [symmetricRow]
    cases k with
    | zero => rw [flux_axis, shift]; ring
    | succ k => rw [flux_succ, shift]; ring

theorem mixed_iff_flux (n : ℕ) :
    Compatible (symmetricRow q f n) ↔ Compatible (flux q f n) := by
  constructor
  · intro h m
    cases m with
    | zero => simp [diagonal, flux, sum_apply, wedge, shift]
    | succ m => rw [flux_diagonal, shift, h, sub_zero]
  · intro h m
    have e := h (m+1)
    rw [flux_diagonal, shift, zero_sub, neg_eq_zero] at e
    exact e

/-- Mixed normalization is necessary and sufficient for all untransformed
corrections, with the Airy base stored outside the zeroth symbol row. -/
theorem raw_iff (hq : q 0 = unit) (hf : f 0 = unit) :
    Mixed q f ↔ ∃ D, D 0 = 0 ∧ ∀ n, (original variation D n).2 = flux q f n := by
  have pos (D : ℕ → Bi K) (n : ℕ) :
      (original variation D (n+1)).2 = nabla (D (n+1)) := by
    change (0 : K) • variation 0 + density 0 (D (n+1)) = _
    rw [zero_smul, zero_add]
    rfl
  constructor
  · intro h
    let D : ℕ → Bi K := fun n => if n = 0 then 0 else divide (flux q f n)
    refine ⟨D, by simp [D], ?_⟩
    rintro (_|n)
    · change (1 : K) • variation 0 + density 0 (D 0) = _
      rw [show D 0 = 0 by simp [D], map_zero, add_zero, one_smul, variation_base.origin]
      simp [flux, hq, hf]
    · rw [pos, show D (n+1) = divide (flux q f (n+1)) by simp [D]]
      exact ((mixed_iff_flux _).mp (h _ (by omega))).recover
  · rintro ⟨D, _, hd⟩ (_|n) hn
    · omega
    apply (mixed_iff_flux _).mpr
    rw [← hd, pos]
    exact nabla_compatible _

/-- Every transformed numerator vanishes on the whole opposite diagonal.
Neither the profile degree bounds nor positive-order constant terms enter. -/
theorem mixed_compatible [CharZero K] {φ : ℕ → K} (hp : φ 0 = 1)
    (hq : q 0 = unit) (hf : f 0 = unit) (hm : Mixed q f) (j : ℕ) :
    Compatible (residual variation (inverse (jac φ)) (pullback generator φ q) (scalar φ f) j) := by
  obtain ⟨D, hd, raw⟩ := (raw_iff hq hf).mp hm
  have he := pullback_equation variation_base hp hd raw
  have eqn := forced (N := j+1) (fun i _ => he i)
  have hc := nabla_compatible (transformed variation φ D (j+1))
  rw [he j, forcing_ext j (fun i hi hi' => eqn i hi (by omega))] at hc
  exact hc

/-- Bounds and normalization give the weight and border of the solution
obtained from the original mixed identity. -/
theorem mixed_to_kernel [CharZero K] {φ : ℕ → K} (hp : φ 0 = 1)
    (hq : q 0 = unit) (hf : f 0 = unit) (hm : Mixed q f)
    (hn : ∀ n, q n 0 = unit n)
    (bq : ∀ i, Fits (2*i) (pullback generator φ q i))
    (bg : ∀ i, Fits (2*i) (scalar φ f i)) :
    ∃ T, Pulled variation T (inverse (jac φ)) (pullback generator φ q) (scalar φ f) ∧
      ∀ j, 0 < j → Weight (2*j) (T j) ∧ Skew (T j) ∧ T j 0 = pullback generator φ f j := by
  obtain ⟨D, hd, raw⟩ := (raw_iff hq hf).mp hm
  exact ⟨_, pullback_equation variation_base hp hd raw, pullback_kernel hp hd raw hn hf bq bg⟩

end Bornemann.Profile
