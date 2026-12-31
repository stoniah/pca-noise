import Bornemann.Pullback

/-!
Scalar multiplication by x^r a(hx) on series of Airy symbols.
The h derivative and the spatial derivative are distinct. These
identities will identify the flow in edge-exterior.md §5 with Taylor
substitution in the same coefficient model.
-/

noncomputable section

namespace Bornemann.Profile.Taylor

open Finset Coordinate Flow

abbrev Rows (K : Type*) := ℕ → Sym K

variable {K : Type*} [Field K]

def power (r : ℕ) : Module.End K (Sym K) where
  toFun f := powX f r
  map_add' f g := by
    funext i
    exact congrFun (map_add (generator r) f g) (i+1)
  map_smul' c f := by
    funext i
    exact congrFun (map_smul (generator r) c f) (i+1)

theorem power_add (r s : ℕ) (f : Sym K) : power r (power s f) = power (r+s) f := by
  change powX (powX f s) r = powX f (r+s)
  induction r with
  | zero => simp [powX]
  | succ r ih => rw [Nat.succ_add, powX, ih, powX]

def terms (r : ℕ) (a : Sym K) : Ops K (Sym K) := fun i => a i • power (i+r)

/-- Multiplication by x^r a(hx). -/
def mulX (r : ℕ) (a : Sym K) := applyS (terms r a)

theorem expand (r : ℕ) (a : Sym K) (f : Rows K) (n : ℕ) :
    mulX r a f n = ∑ i ∈ range (n+1), a i • power (i+r) (f (n-i)) := by
  simp only [mulX, applyS, terms, LinearMap.smul_apply]

theorem compose (r s : ℕ) (a b : Sym K) (f : Rows K) :
    mulX r a (mulX s b f) = mulX (r+s) (conv a b) f := by
  funext n
  simp only [expand, map_sum, map_smul, smul_sum, smul_smul, power_add, conv, sum_scale]
  rw [triangle]
  apply sum_congr rfl
  intro j hj
  apply sum_congr rfl
  intro i hi
  have := mem_range.mp hi
  rw [show i+r+(j-i+s) = j+(r+s) by omega, show n-i-(j-i) = n-j by omega]

theorem one (f : Rows K) : mulX 0 unit f = f := by
  funext n
  rw [expand, sum_range_succ']
  simp [unit, power, powX]

theorem mulX_add (r : ℕ) (a : Sym K) (f g : Rows K) :
    mulX r a (f+g) = mulX r a f + mulX r a g := by
  funext n
  simp [expand, smul_add, sum_add_distrib]

theorem time (r : ℕ) (a : Sym K) (f : Rows K) :
    deriv K (mulX r a f) =
    mulX (r+1) (deriv K a) f + mulX r a (deriv K f) := by
  have e : deriv K (terms r a) = terms (r+1) (deriv K a) := by
    funext i
    simp only [deriv, terms, smul_smul, smul_eq_mul, show i+1+r = i+(r+1) by omega]
  rw [mulX, product, e]
  rfl

/-- Spatial differentiation, represented by multiplication by z. -/
def dx (f : Rows K) : Rows K := fun n => shift (f n)

theorem space (r : ℕ) (a : Sym K) (f : Rows K) :
    dx (mulX (r+1) a f) =
    mulX (r+1) a (dx f) + mulX r (euler ((r : K)+1) a) f := by
  have e (i : ℕ) (g : Sym K) :
      generator 0 (a i • power (i+(r+1)) g) =
      a i • power (i+(r+1)) (shift g) + euler ((r : K)+1) a i • power (i+r) g := by
    rw [map_smul]
    funext j
    change a i * shift (powX g (i+(r+1))) j =
      a i * powX (shift g) (i+(r+1)) j + _ * powX g (i+r) j
    rw [pow_shift, show i+(r+1)-1 = i+r by omega, euler]
    push_cast
    ring
  funext n
  change generator 0 (mulX (r+1) a f n) = _
  simp only [expand, map_sum, e, Pi.add_apply, sum_add_distrib, dx]

theorem scalar_eq (φ : Sym K) (f : Rows K) :
    scalar φ f = mulX 0 (inverse (jac φ)) (pullback generator φ f) := by
  funext n i
  simp [scalar, expand, sum_apply, power]

theorem jacobian {φ : Sym K} (hp : φ 0 = 1) (f : Rows K) :
    mulX 0 (jac φ) (scalar φ f) = pullback generator φ f := by
  have hj : jac φ 0 = 1 := by simp [jac, euler, hp]
  rw [scalar_eq, compose, invert hj, one]

theorem dx_scalar [CharZero K] {φ : Sym K} (hp : φ 0 = 1) (f : Rows K) :
    dx (scalar φ f) = mulX 0 (jac φ) (scalar φ (dx f)) := by
  rw [jacobian hp]
  exact (scalar_derivative hp f).symm

end Bornemann.Profile.Taylor
