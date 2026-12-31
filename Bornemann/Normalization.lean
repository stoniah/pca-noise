import Bornemann.WaveSolution

/-!
Scalar normalization and the mixed identity (2) of wave-symbol.md.
The canonical series is computed directly from the scalar equation.
-/

noncomputable section

namespace Bornemann.Profile.Wave

open Finset Coordinate

variable {K : Type*} [Field K]

local infixl:70 " ⊙ " => prodS

def liftS (g : Sym K) (n : ℕ) := g n • (unit : Sym K)

theorem lift_prod (g : Sym K) (x : Series K) (n m : ℕ) :
    (liftS g ⊙ x) n m = ∑ i ∈ range (n+1), g i * x (n-i) m := by
  simp only [prodS, liftS, sum_apply]
  apply sum_congr rfl
  intro i _
  simp [conv, sum_range_succ', unit]

theorem lift_conv (g b : Sym K) : liftS g ⊙ liftS b = liftS (conv g b) := by
  funext n m
  rw [lift_prod]
  simp [liftS, conv, sum_mul, mul_assoc]

theorem lift_unit : liftS (unit : Sym K) = oneS := by
  funext n
  cases n <;> simp [liftS, oneS, unit]

theorem lift_reflect (g : Sym K) : reflect (liftS g) = liftS g := by
  funext n m
  cases m <;> simp [reflect, liftS, unit]

theorem lift_zero (g : Sym K) (x : Series K) :
    atZero (liftS g ⊙ x) = conv g (atZero x) := by
  funext n
  exact lift_prod g x n 0

theorem pairing_scale (g : Sym K) (x y : Series K) :
    pairing x (liftS g ⊙ y) x (liftS g ⊙ y) = liftS g ⊙ pairing x y x y := by
  rw [pairing, pairing, reflect_prod, lift_reflect, inner_add, regroup,
    ← regroup x (liftS g), Wave.swap x (liftS g), regroup]

def gamma (τ : K) := atZero (transfer τ (primary τ))

def secondary (τ : K) := liftS (inverse (gamma τ)) ⊙ transfer τ (primary τ)

theorem transfer_base (τ : K) (x : Series K) : transfer τ x 0 = x 0 := by
  simp [transfer, H]

theorem gamma_base (τ : K) : gamma τ 0 = 1 := by
  rw [gamma, atZero, transfer_base, primary, unit]

theorem secondary_base (τ : K) : secondary τ 0 = unit := by
  funext i
  simp [secondary, lift_prod, inverse, transfer_base, primary]

theorem secondary_constant (τ : K) : atZero (secondary τ) = unit := by
  rw [secondary, lift_zero, Coordinate.comm]
  exact invert (gamma_base τ)

theorem scaled_secondary (τ : K) :
    liftS (gamma τ) ⊙ secondary τ = transfer τ (primary τ) := by
  rw [secondary, ← regroup, lift_conv, invert (gamma_base τ), lift_unit, one_prod]

variable [CharZero K]

theorem wave_system (τ : K) :
    System (speedS τ) (diagS τ) (-oneS) (-lower τ oneS)
      (primary τ) (transfer τ (primary τ)) := by
  rw [system_iff]
  exact ⟨primary_solves τ, (transfer_iff (primary_solves τ) _).mpr rfl⟩

/-- Formal normalization in wave-symbol.md (2). The scalar ODE solution
and the normalization series are computed at arbitrary order. -/
theorem wave_mixed (τ : K) : Mixed (secondary τ) (primary τ) := by
  intro n hn m
  rw [← pairing_diagonal]
  cases m with
  | zero =>
    change atZero (pairing _ _ _ _) n = _
    rw [pairing_zero, secondary_constant, primary_constant, unit_left, Pi.add_apply]
    cases n with
    | zero => omega
    | succ n => simp [unit]
  | succ m =>
    rw [secondary, pairing_scale, lift_prod]
    apply sum_eq_zero
    intro i _
    rw [constant_pairing (laguerre_even τ) (wave_system τ) (wave_system τ), mul_zero]

/-- Every solution of the scalar recursion and multiplier with the two
prescribed z-constant series equals this canonical triple. -/
theorem identify {τ : K} {x y : Series K} {g : Sym K}
    (hx : dz x = sourceS τ x) (hm : multiplier τ x (liftS g ⊙ y) = 0)
    (cx : atZero x = unit) (cy : atZero y = unit) :
    x = primary τ ∧ g = gamma τ ∧ y = secondary τ := by
  have he := scalar_unique hx (primary_solves τ) (cx.trans (primary_constant τ).symm)
  subst x
  have hw := (transfer_iff hx _).mp hm
  have hg := congrArg atZero hw
  rw [lift_zero, cy, Coordinate.comm, unit_left] at hg
  change g = gamma τ at hg
  subst g
  refine ⟨rfl, rfl, ?_⟩
  rw [secondary, ← hw, ← regroup, lift_conv, Coordinate.comm, invert (gamma_base τ),
      lift_unit, one_prod]

omit [CharZero K] in
private theorem normalized {p q : Sym K} (hp : p 0 = 1) (he : conv p q = p) :
    q = unit := by
  have hh := congrArg (fun z => conv z (inverse p)) he
  simp only [exchange p q, invert hp, unit_left] at hh
  exact hh

/-- Only the algebra after (6) in wave-symbol.md. The positive-tilt
asymptotics giving the two parity comparisons are separate inputs. -/
theorem parity_identify {τ : K} {x y : Series K} {g : Sym K}
    (hx : dz x = sourceS τ x) (hm : multiplier τ x (liftS g ⊙ y) = 0)
    (hx0 : x 0 0 = 1) (hy0 : y 0 0 = 1)
    (odd : conv (atZero x) (atZero y) = atZero y)
    (even : conv (atZero x) (atZero y) = atZero x) :
    x = primary τ ∧ g = gamma τ ∧ y = secondary τ := by
  rw [Coordinate.comm] at odd
  exact identify hx hm (normalized (p := atZero y) hy0 odd)
    (normalized (p := atZero x) hx0 even)

theorem wave_multiplier (τ : K) :
    multiplier τ (primary τ) (liftS (gamma τ) ⊙ secondary τ) = 0 :=
  (transfer_iff (primary_solves τ) _).mpr (scaled_secondary τ)

/-- Full identity including the constant 2 at h = z = 0. -/
theorem normalized_pairing (τ : K) :
    pairing (primary τ) (secondary τ) (primary τ) (secondary τ) = (2 : K) • oneS := by
  funext n m
  cases n with
  | zero =>
    simp only [pairing, prodS, zero_add, range_one, sum_singleton, Nat.sub_zero,
      Pi.add_apply, Pi.smul_apply, oneS, secondary_base, show primary τ 0 = unit by rfl,
      unit_left, reflect]
    cases m <;> simp [unit]
    ring
  | succ n =>
    rw [pairing_diagonal, wave_mixed τ (n+1) (by omega) m]
    simp [oneS]

/-- Both signed Cauchy sums explicitly, including h = z = 0. -/
theorem pairing_coeff (τ : K) (n i : ℕ) :
    (∑ j ∈ range (n+1), ∑ k ∈ range (i+1),
      (secondary τ j k * ((-1 : K)^(i-k)*primary τ (n-j) (i-k)) +
      primary τ j k * ((-1 : K)^(i-k)*secondary τ (n-j) (i-k)))) =
    if n = 0 ∧ i = 0 then 2 else 0 := by
  have he := congrFun (congrFun (normalized_pairing τ) n) i
  simp only [pairing, prodS, Pi.add_apply, Pi.smul_apply, sum_apply,
    reflect, Coordinate.conv] at he
  simp only [sum_add_distrib]
  rw [he]
  cases n <;> cases i <;> simp [oneS, unit]

end Bornemann.Profile.Wave
