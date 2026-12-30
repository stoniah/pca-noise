import Bornemann.Descent

/-!
One-variable consistency of (9), independently of any contour or decay
argument. For m = 1 every word collapses to a single monomial. The formal
jet of a function satisfying D³f = s Df is a model of the recurrence.
-/

namespace Bornemann.Descent

theorem weight_cons (a : ℕ) (xs : Word) :
    weight (a :: xs) = 2*a + 1 + weight xs := by
  simp only [weight, List.length_cons, List.sum_cons]
  omega

theorem weight_exponents (w : Word) :
    weight w = (w.map fun a => 2*a+1).sum := by
  induction w with
  | nil => simp [weight]
  | cons a xs ih => rw [weight_cons, ih, List.map_cons, List.sum_cons]

variable {R : Type*} [CommRing R]

/-- Initial data are f, -Df and D²f. The output encodes (-D)^n f.
This is a formal sequence with three free initial values. -/
def signedJet (s a b c : R) : ℕ → R
  | 0 => a
  | 1 => b
  | 2 => c
  | n+3 => s * signedJet s a b c (n+1) - (n : R) * signedJet s a b c n

private theorem hit_total (r : ℕ) (xs : Word) (F : ℕ → R) :
    ((hits r xs).map fun z => (z.1 : R) * F (weight z.2)).sum =
      (weight xs : R) * F (weight xs + 2*r) := by
  induction xs generalizing F with
  | nil => simp [hits, weight]
  | cons a xs ih =>
    simp only [hits, List.map_cons, List.sum_cons, List.map_map, Function.comp_def, weight_cons]
    have h := ih (fun n => F (2*a+1+n))
    rw [h, show 2*(a+r)+1+weight xs = 2*a+1+weight xs+2*r by omega,
      show 2*a+1+(weight xs+2*r) = 2*a+1+weight xs+2*r by omega]
    push_cast
    ring

private theorem pair_total (r : ℕ) (xs : Word) (F : ℕ → R) :
    ((List.range r).map fun i => F (weight (splitPair r xs i))).sum =
      (r : R) * F (2*r + weight xs) := by
  have he : ((List.range r).map fun i => F (weight (splitPair r xs i))) =
      (List.range r).map (fun _ => F (2*r + weight xs)) := by
    refine List.map_congr_left fun i hi => ?_
    have := List.mem_range.mp hi
    simp only [splitPair, weight_cons]
    exact congrArg F (by omega)
  rw [he]
  simp [nsmul_eq_mul]

/-- For arbitrary initial data every word reduces consistently to the jet
indexed by its weight. No analytic existence result is needed. -/
theorem single_law (s a b c : R) :
    Law s (fun w => signedJet s a b c (weight w))
      (fun n => (-1 : R)^n * signedJet s a b c n) where
  symmetry := by
    intro w v hp
    simp only [weight, hp.length_eq, hp.sum_eq]
  terminal := by
    intro n
    rw [← mul_assoc, ← mul_pow]
    simp [weight]
  recurrence := by
    intro r xs
    rw [hit_total r xs (signedJet s a b c), pair_total r xs (signedJet s a b c),
      weight_cons, weight_cons,
      show 2*(r+1)+1+weight xs = 2*r+weight xs+3 by omega,
      show 2*r+1+weight xs = 2*r+weight xs+1 by omega,
      Nat.add_comm (weight xs) (2*r), signedJet]
    push_cast
    ring

theorem single_correct (s a b c : R) (w : Word) :
    eval s (fun n => (-1 : R)^n * signedJet s a b c n) (operator w) =
      signedJet s a b c (weight w) :=
  operator_correct (single_law s a b c) w

/-- The single-variable model determines both scalar multipliers.
Test P₃P₁ and P₅ with different initial data, keeping s arbitrary. -/
theorem forced_coefficients (s hit pair : R)
    (h : ∀ (a b c : R) (r : ℕ) (xs : Word),
      let I := fun w => signedJet s a b c (weight w)
      I ((r+1) :: xs) = s * I (r :: xs) +
        hit * ((hits r xs).map fun z => (z.1 : R) * I z.2).sum +
        pair * ((List.range r).map fun i => I (splitPair r xs i)).sum) :
    hit = -1 ∧ pair = -2 := by
  constructor
  · have hh := h 0 1 0 0 [0]
    simpa [weight, hits, signedJet] using hh.symm
  · have hp := h 0 0 1 1 []
    simpa [weight, hits, signedJet, splitPair, List.range_succ] using hp.symm

end Bornemann.Descent
