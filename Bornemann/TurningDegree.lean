import Bornemann.Reduced

/-! Discharge the two degree assumptions in Wave.wave_kernel under (6). -/

noncomputable section

namespace Bornemann.Profile.Taylor

open Finset Coordinate Flow Wave

variable {K : Type*} [Field K] {N b : ℕ} {f g : Rows K}

def Within (b N : ℕ) (f : Rows K) : Prop :=
  ∀ n, n ≤ N → Fits (2*n+b) (f n)

theorem Within.weaken (h : Within 0 N f) : Within 1 N f := by
  intro n hn j hj
  exact h n hn j (by omega)

theorem Within.add (hf : Within b N f) (hg : Within b N g) : Within b N (f+g) := by
  intro n hn j hj
  simp [hf n hn j hj, hg n hn j hj]

theorem Within.sub (hf : Within b N f) (hg : Within b N g) : Within b N (f-g) := by
  intro n hn j hj
  simp [hf n hn j hj, hg n hn j hj]

theorem Within.scale (h : Within b N f) (c : K) : Within b N (c • f) := by
  intro n hn j hj
  simp [h n hn j hj]

theorem Within.delay (h : Within b N f) : Within b N (H f) := by
  intro n hn j hj
  cases n with
  | zero => rfl
  | succ n => exact h n (by omega) j (by omega)

theorem Within.mult (h : Within b N f) (a : Sym K) : Within b N (mulX 0 a f) := by
  intro n hn j hj
  rw [expand, sum_apply]
  apply sum_eq_zero
  intro i hi
  have := mem_range.mp hi
  change a i * powX (f (n-i)) (i+0) j = 0
  rw [(h (n-i) (by omega)).pow_bound (i+0) j (by omega), mul_zero]

theorem Within.square (h : Within b N f) (a : Sym K) : Within b N (twice a f) :=
  (h.mult a).mult a

theorem Within.lift (h : Within b N f) (a : Sym K) : Within b N (prodS (liftS a) f) := by
  intro n hn j hj
  rw [lift_prod]
  apply sum_eq_zero
  intro i _
  rw [h (n-i) (by omega) j (by omega), mul_zero]

theorem Within.derivative (h : Within 0 N f) : Within 1 N (dx f) := by
  intro n hn
  exact (h n hn).shift_bound

theorem Within.lower (h : Within 0 N f) (τ : K) (φ : Sym K) :
    Within 1 N (twice (inverse (factor τ φ))
      (remainder τ φ f (mulX 0 (inverse (jac φ)) (dx f)))) := by
  have d := h.derivative.mult (inverse (jac φ))
  exact ((((d.mult _).square _).sub (((d.mult _).square _).scale _)).sub
    ((h.weaken.square _).delay.scale _)).square _

variable [CharZero K] {τ : K} {φ : Sym K}

/-- The transformed scalar bound follows directly with a first derivative
term, without normalizing the wave by a square root of the Jacobian. -/
theorem Turning.profile (t : Turning τ φ) (he : dz f = sourceS τ f) (n : ℕ) :
    Fits (2*n) (substitute φ f n) := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    rintro (_|i) hi
    · omega
    apply mul_left_cancel₀ (Nat.cast_ne_zero.mpr (Nat.succ_ne_zero i) : (↑(i+1) : K) ≠ 0)
    rw [mul_zero]
    change dz (substitute φ f) n i = 0
    rw [t.solve he]
    cases n with
    | zero => rfl
    | succ n =>
      have h : Within 0 n (substitute φ f) := fun j hj => ih j (by omega)
      exact h.lower τ φ n le_rfl i (by omega)

theorem Turning.primary_bound (t : Turning τ φ) (n : ℕ) :
    Fits (2*n) (substitute φ (primary τ) n) :=
  t.profile (primary_solves _) n

/-- Transport the multiplier equation with its scalar normalization intact. -/
theorem Turning.multiplier (t : Turning τ φ) :
    substitute φ (transfer τ (primary τ)) =
      mulX 0 (inverse (factor τ φ))
        (mulX 0 (factor (2-τ) φ) (substitute φ (primary τ)) +
          (τ^3/2) • H (H (H (substitute φ (primary τ))))) := by
  have e := wave_multiplier τ
  rw [Wave.multiplier, scaled_secondary, sub_eq_zero, ← factor_unit, ← factor_unit] at e
  have h := congrArg (substitute φ) e
  rw [sub_factor t.start, sub_add, sub_factor t.start, sub_scale, sub_H, sub_H, sub_H] at h
  rw [← h, mulX_inv (show factor τ φ 0 = 1 from rfl)]

theorem Turning.secondary_bound (t : Turning τ φ) (n : ℕ) :
    Fits (2*n) (substitute φ (secondary τ) n) := by
  have hp : Within 0 n (substitute φ (primary τ)) := fun j _ => t.primary_bound j
  rw [secondary, sub_lift, t.multiplier]
  exact ((((hp.mult _).add (hp.delay.delay.delay.scale _)).mult _).lift _) n le_rfl

theorem Turning.density_bound (t : Turning τ φ) (n : ℕ) :
    Fits (2*n) (pullback generator φ (secondary τ) n) := by
  have h : Within 0 n (substitute φ (secondary τ)) := fun j _ => t.secondary_bound j
  rw [density_taylor t.start]
  exact h.mult _ n le_rfl

/-- For the canonical Laguerre symbols, (6) alone now suffices to
construct all the weighted skew rows, their flux and the border of (7). -/
theorem Turning.kernel (t : Turning τ φ) :
    ∃ T, Pulled variation T (inverse (jac φ))
      (mulX 0 (jac φ) (substitute φ (secondary τ))) (substitute φ (primary τ)) ∧
      ∀ j, 0 < j → Weight (2*j) (T j) ∧ Skew (T j) ∧
        T j 0 = mulX 0 (jac φ) (substitute φ (primary τ)) j := by
  have h : ∀ i, Fits (2*i) (scalar φ (primary τ) i) := by
    rw [scalar_taylor t.start]
    exact t.primary_bound
  have e := wave_kernel τ t.start t.density_bound h
  simpa only [density_taylor t.start, scalar_taylor t.start] using e

end Bornemann.Profile.Taylor
