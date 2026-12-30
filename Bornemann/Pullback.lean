import Bornemann.PairFlow

/-!
Derive (7) of edge-exterior.md from the untransformed simultaneous
derivative. The pullbacks here are defined by the density flow. The source
equation on the original symbols is explicit, and no tests on the new
symbols are assumed.
-/

noncomputable section

namespace Bornemann.Profile

open Finset Flow Coordinate

variable {K : Type*} [Field K]

def exteriorPair : Sym K →ₗ[K] Sym K →ₗ[K] Data K where
  toFun x := {
    toFun := fun y => (0, wedge x y)
    map_add' := by
      intro y z
      apply Prod.ext
      · simp
      · funext i j
        simp [wedge]
        ring
    map_smul' := by
      intro c y
      apply Prod.ext
      · simp
      · funext i j
        simp [wedge]
        ring }
  map_add' x y := by
    apply LinearMap.ext
    intro z
    apply Prod.ext
    · simp
    · funext i j
      simp [wedge]
      ring
  map_smul' c x := by
    apply LinearMap.ext
    intro z
    apply Prod.ext
    · simp
    · funext i j
      simp [wedge]
      ring

variable {φ : ℕ → K} {W D : ℕ → Bi K} {q f : ℕ → Sym K}

theorem wedge_respects : Respects (drift (augmented W) φ) (drift generator φ) exteriorPair := by
  intro i x y
  let c := speed φ i
  apply Prod.ext
  · change c * 0 = 0 + 0
    simp
  change c • ((0 : K) • W (i+2) + density (i+2) (wedge x y)) =
    wedge (c • move (i+2) x) y + wedge x (c • move (i+2) y)
  rw [zero_smul, zero_add, density_wedge]
  funext j k
  simp [wedge]
  ring

/-- Scalar symbol g = (1/ψ') times the transported first density. -/
def scalar (φ : ℕ → K) (f : ℕ → Sym K) (n k : ℕ) :=
  ∑ r ∈ range (n+1), inverse (jac φ) r * powX (pullback generator φ f (n-r)) r k

theorem scalar_multiplies (hf : f 0 = unit) :
    Multiplies (inverse (jac φ)) (pullback generator φ f) (scalar φ f) := by
  refine ⟨(pullback_zero _ _ _).trans hf, ?_⟩
  intro n k
  rw [scalar, sum_range_succ', sum_range_succ, Nat.sub_self, Nat.sub_zero]
  simp only [Nat.succ_sub_succ_eq_sub, show inverse (jac φ) 0 = 1 by rw [inverse],
    one_mul, powX]
  ring

theorem constant_preserved (φ : ℕ → K) (q : ℕ → Sym K) (n : ℕ) :
    pullback generator φ q n 0 = q n 0 := by
  have e (x : Sym K) (m : ℕ) : evolve (drift generator φ) x (m+1) 0 = 0 := by
    rw [evolve, Pi.smul_apply, sum_apply]
    simp [drift, generator, move, shift]
  rw [pullback, pull, sum_apply, sum_range_succ, Nat.sub_self, evolve]
  rw [sum_eq_zero, zero_add]
  intro j hj
  have := mem_range.mp hj
  rw [show n-j = n-j-1+1 by omega, e]

variable [CharZero K]

theorem scalar_derivative (hp : φ 0 = 1) (f : ℕ → Sym K) :
    pullback generator φ (fun i => shift (f i)) = fun i => shift (scalar φ f i) := by
  rw [show (fun i => shift (f i)) = (fun i => generator 0 (f i)) from rfl,
    ← generator_lie.pull_translation hp]
  funext n k
  cases k <;> simp [applyS, translation, sum_apply, generator, move, shift, scalar]

theorem pulled_source (hp : φ 0 = 1)
    (raw : ∀ n, (original W D n).2 = flux q f n) (n : ℕ) :
    (pullback (augmented W) φ (original W D) n).2 =
      flux (pullback generator φ q) (scalar φ f) n := by
  have e : original W D = pairS exteriorPair q (fun i => shift (f i)) := by
    funext j
    apply Prod.ext
    · rw [pairS, Prod.fst_sum, sum_eq_zero]
      · rfl
      · exact fun _ _ => rfl
    · rw [pairS, Prod.snd_sum, raw]
      rfl
  rw [e, pullback, wedge_respects.pull_pair]
  change (pairS exteriorPair (pullback generator φ q)
    (pullback generator φ (fun i => shift (f i))) n).2 = _
  rw [scalar_derivative hp, pairS, Prod.snd_sum]
  rfl

/-- All orders, any near-identity φ. Only the original equation is input. -/
theorem pullback_equation (hw : Base W) (hp : φ 0 = 1) (hd : D 0 = 0)
    (raw : ∀ n, (original W D n).2 = flux q f n) :
    Pulled W (transformed W φ D) (inverse (jac φ)) (pullback generator φ q) (scalar φ f) :=
  extract hw hp hd (pulled_source hp raw)

/-- The formal flow solves every diagonal test once the pulled profiles
satisfy the specified bounds. No degree assumption on D is needed. -/
theorem pullback_tests (hw : Base W) (hp : φ 0 = 1) (hd : D 0 = 0)
    (raw : ∀ n, (original W D n).2 = flux q f n)
    (hq : ∀ i, Fits (2*i) (pullback generator φ q i))
    (hg : ∀ i, Fits (2*i) (scalar φ f i)) :
    ∀ j, Passes W (inverse (jac φ)) (pullback generator φ q) (scalar φ f) j :=
  (all_iff hw hq hg).mp ⟨_, pullback_equation hw hp hd raw⟩

theorem pullback_kernel (hp : φ 0 = 1) (hd : D 0 = 0)
    (raw : ∀ n, (original variation D n).2 = flux q f n)
    (hn : ∀ n, q n 0 = unit n) (hf : f 0 = unit)
    (hq : ∀ i, Fits (2*i) (pullback generator φ q i))
    (hg : ∀ i, Fits (2*i) (scalar φ f i)) (j : ℕ) (hj : 0 < j) :
    Weight (2*j) (transformed variation φ D j) ∧ Skew (transformed variation φ D j) ∧
      transformed variation φ D j 0 = pullback generator φ f j := by
  have h := pullback_equation variation_base hp hd raw
  exact ⟨h.bound variation_base hq hg j hj, h.skew variation_base j hj,
    h.border variation_base (fun i => (constant_preserved φ q i).trans (hn i))
      (scalar_multiplies hf) j hj⟩

end Bornemann.Profile
