import Mathlib.Algebra.BigOperators.Group.List.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring

/-!
Executable operator reduction for edge-contour.md §§5–6.
A list [a,b,...] denotes P_(2a+1) P_(2b+1) ... . Its sum is the
excess above the terminal all-ones case, measured in pairs of degrees.
The support theorems are unconditional. Evaluation requires (9) and the
terminal derivative formula, both stated explicitly below.
-/

namespace Bornemann.Descent

abbrev Word := List ℕ

def weight (w : Word) : ℕ := w.length + 2 * w.sum

/-- A summand c s^p times either a word or an ordinary derivative. -/
structure Term (α : Type) where
  c : ℤ
  p : ℕ
  arg : α
  deriving Repr, DecidableEq

abbrev Step := Term Word
abbrev Output := Term ℕ

/-- Select the first factor of exponent at least 3. -/
def pick : Word → Option (ℕ × Word)
  | [] => none
  | (r+1) :: xs => some (r, xs)
  | 0 :: xs => (pick xs).map fun (r, ys) => (r, 0 :: ys)

theorem pick_some {w : Word} {r : ℕ} {xs : Word} (h : pick w = some (r, xs)) :
    w.Perm ((r+1) :: xs) := by
  induction w generalizing xs with
  | nil => simp [pick] at h
  | cons a w ih =>
    cases a with
    | succ a =>
      simp only [pick, Option.some.injEq, Prod.mk.injEq] at h
      obtain ⟨rfl, rfl⟩ := h
      exact List.Perm.refl _
    | zero =>
      cases he : pick w with
      | none => simp [pick, he] at h
      | some z =>
        obtain ⟨t, ys⟩ := z
        simp only [pick, he, Option.map, Option.some.injEq, Prod.mk.injEq] at h
        obtain ⟨rfl, rfl⟩ := h
        exact (List.Perm.cons _ (ih he)).trans (List.Perm.swap _ _ _)

theorem pick_none {w : Word} (h : pick w = none) :
    w = List.replicate w.length 0 := by
  induction w with
  | nil => rfl
  | cons a w ih =>
    cases a with
    | succ => simp [pick] at h
    | zero =>
      simp [pick] at h
      rw [List.length_cons, List.replicate_succ, ← ih h]

/-- δ_(2r+1) on a product. Hit each occurrence, including repeats. -/
def hits (r : ℕ) : Word → List (ℕ × Word)
  | [] => []
  | a :: xs => (2*a+1, (a+r) :: xs) ::
      (hits r xs).map (fun (l, ys) => (l, a :: ys))

/-- The two new odd exponents in the last sum of (9). -/
def splitPair (r : ℕ) (xs : Word) (i : ℕ) : Word :=
  i :: (r-1-i) :: xs

def steps (r : ℕ) (xs : Word) : List Step :=
  ⟨1, 1, r :: xs⟩ ::
    ((hits r xs).map (fun z => ⟨-(z.1 : ℤ), 0, z.2⟩) ++
     (List.range r).map (fun i => ⟨-2, 0, splitPair r xs i⟩))

private theorem hit_size {r : ℕ} {xs : Word} {z : ℕ × Word} (h : z ∈ hits r xs) :
    z.2.length = xs.length ∧ z.2.sum = xs.sum + r ∧ 0 < xs.length := by
  induction xs generalizing z with
  | nil => simp [hits] at h
  | cons a xs ih =>
    rw [hits, List.mem_cons] at h
    rcases h with rfl | h
    · simp only [List.length_cons, List.sum_cons, true_and]
      omega
    · obtain ⟨⟨l, ys⟩, hy, rfl⟩ := List.mem_map.mp h
      have hh := ih hy
      simp only [List.length_cons, List.sum_cons] at *
      omega

/-- A shift uses one unit of excess and two units of weight.
A hit or split uses one or two of excess and three of weight. -/
theorem step_descent {w : Word} {r : ℕ} {xs : Word} {t : Step}
    (h : pick w = some (r, xs)) (ht : t ∈ steps r xs) :
    t.arg.sum < w.sum ∧ 0 < t.arg.length ∧
    ((t.p = 1 ∧ weight w = weight t.arg + 2 ∧ w.sum = t.arg.sum + 1) ∨
     (t.p = 0 ∧ weight w = weight t.arg + 3 ∧ w.sum ≤ t.arg.sum + 2)) := by
  have hp := pick_some h
  have hl := hp.length_eq
  have hs := hp.sum_eq
  simp only [List.length_cons, List.sum_cons] at hl hs
  rw [steps, List.mem_cons, List.mem_append] at ht
  rcases ht with rfl | ht | ht
  · simp only [weight, List.length_cons, List.sum_cons, true_and]
    omega
  · obtain ⟨z, hz, rfl⟩ := List.mem_map.mp ht
    have hh := hit_size hz
    simp only [weight, true_and]
    omega
  · obtain ⟨i, hi, rfl⟩ := List.mem_map.mp ht
    have := List.mem_range.mp hi
    simp only [weight, splitPair, List.length_cons, List.sum_cons, true_and]
    omega

def extend (t : Step) (u : Output) : Output :=
  ⟨t.c * u.c, t.p + u.p, u.arg⟩

/-- Uncollected summands. A word of excess e needs at most e+1 levels. -/
def expand : ℕ → Word → List Output
  | 0, _ => []
  | fuel+1, w =>
    match pick w with
    | none => [⟨(-1)^w.length, 0, w.length⟩]
    | some (r, xs) =>
      (steps r xs).flatMap fun t => (expand fuel t.arg).map (extend t)

def operator (w : Word) := expand (w.sum + 1) w

private theorem terminal_sum {w : Word} (h : pick w = none) : w.sum = 0 := by
  have he := congrArg List.sum (pick_none h)
  simpa using he

/-- Count the steps other than s-shifts by d. Hits and splits each cost
three degrees. Splitting removes two units of excess, all other moves one. -/
theorem expand_support {fuel : ℕ} {w : Word} {u : Output} (hu : u ∈ expand fuel w) :
    (0 < w.length → 0 < u.arg) ∧
    ∃ d : ℕ, weight w = 2*u.p + u.arg + 3*d ∧
      u.p + d ≤ w.sum ∧ w.sum ≤ u.p + 2*d := by
  induction fuel generalizing w u with
  | zero => simp [expand] at hu
  | succ fuel ih =>
    rw [expand] at hu
    cases he : pick w with
    | none =>
      rw [he] at hu
      simp only [List.mem_singleton] at hu
      subst u
      exact ⟨fun h => h, 0, by simp [weight, terminal_sum he]⟩
    | some z =>
      obtain ⟨r, xs⟩ := z
      rw [he] at hu
      obtain ⟨t, ht, hmem⟩ := List.mem_flatMap.mp hu
      obtain ⟨v, hv, rfl⟩ := List.mem_map.mp hmem
      obtain ⟨hpos, d, hw, hlow, hhigh⟩ := ih hv
      obtain ⟨hlt, hn, hcase⟩ := step_descent he ht
      refine ⟨fun _ => hpos hn, ?_⟩
      simp only [extend]
      rcases hcase with hshift | hother
      · exact ⟨d, by omega⟩
      · exact ⟨d+1, by omega⟩

/-- Before the endpoint change a derivative cannot lose just one order.
Equality at full weight requires only P₁ factors. A loss of two requires
one P₃ and otherwise P₁ factors, encoded by sum equal to one. -/
theorem derivative_support {w : Word} {u : Output} (hu : u ∈ operator w) :
    (0 < w.length → 0 < u.arg) ∧ 2*u.p + u.arg ≤ weight w ∧
    (2*u.p + u.arg) % 3 = weight w % 3 ∧
    u.arg + 1 ≠ weight w ∧
    (u.arg = weight w ↔ w.sum = 0) ∧
    (u.arg + 2 = weight w → u.p = 1 ∧ w.sum = 1) := by
  obtain ⟨hp, d, hw, hl, hh⟩ := expand_support hu
  exact ⟨hp, by omega⟩

/-- Taylor substitution of the endpoint. At order j let the old order be l,
the gain in derivatives a, and the old input weight 2l - 3b.
The shortfall from the degree bound is an explicit multiple of three. -/
theorem endpoint_deficit {w : Word} {u : Output} {j l a b : ℕ}
    (hu : u ∈ operator w) (hw : weight w + 3*b = 2*l) (ha : l + a ≤ j) :
    ∃ d : ℕ, u.p + d ≤ w.sum ∧ w.sum ≤ u.p + 2*d ∧
      u.arg + a + (j-l) + (j-l-a) + 2*u.p + 3*(b+d) = 2*j ∧
      (u.p + (j-l) + a) + 3*(u.p + (j-l-a) + 2*(b+d)) =
        2*(2*j - (u.arg + a)) := by
  obtain ⟨_, d, he, hl, hh⟩ := expand_support hu
  exact ⟨d, hl, hh, by omega⟩

/-- Order and polynomial degree bounds after substitution. Equality in the
degree bound forces a top-weight pure P₁ input and maximal Taylor gain. -/
theorem endpoint_support {w : Word} {u : Output} {j l a b : ℕ}
    (hu : u ∈ operator w) (hw : weight w + 3*b = 2*l) (ha : l + a ≤ j)
    (hpos : 0 < w.length ∨ 0 < a) :
    let k := u.arg + a
    let p := u.p + (j-l) + a
    0 < k ∧ k ≤ 2*j ∧ p ≤ 2*(2*j-k) ∧ (2*p+k) % 3 = (2*j) % 3 ∧
    (p = 2*(2*j-k) ↔ b = 0 ∧ w.sum = 0 ∧ l + a = j) := by
  obtain ⟨d, hl, hh, hk, hp⟩ := endpoint_deficit hu hw ha
  have hn := (derivative_support hu).1
  dsimp only
  omega

section Evaluation

variable {R : Type*} [CommRing R]

/-- Leibniz rule on a word. X a represents P_(2a+1). -/
def tangent (X V : ℕ → R) : Word → R
  | [] => 0
  | a :: xs => V a * (xs.map X).prod + X a * tangent X V xs

/-- The list of hits evaluates to δ_(2r+1), with the coefficient of a
factor of exponent l equal to l for every occurrence. -/
theorem hits_product (X : ℕ → R) (r : ℕ) (xs : Word) :
    ((hits r xs).map fun z => (z.1 : R) * (z.2.map X).prod).sum =
      tangent X (fun a => ((2*a+1 : ℕ) : R) * X (a+r)) xs := by
  induction xs with
  | nil => simp [hits, tangent]
  | cons a xs ih =>
    simp only [hits, tangent, List.map_cons, List.sum_cons, List.map_map,
      Function.comp_def, List.prod_cons]
    rw [← ih, ← List.sum_map_mul_left]
    congr 1
    · ring
    · exact congrArg List.sum (List.map_congr_left fun z _ => by ring)

/-- Evaluate a list of summands, counting all occurrences. -/
def eval {α : Type} (s : R) (F : α → R) (ts : List (Term α)) : R :=
  (ts.map fun t => (t.c : R) * s^t.p * F t.arg).sum

/-- The three analytical inputs for a functional I on products.
D n represents the ordinary nth derivative of the uninserted integral.
This structure assumes neither a weight bound nor existence of an operator. -/
structure Law (s : R) (I : Word → R) (D : ℕ → R) : Prop where
  symmetry : ∀ {w v : Word}, w.Perm v → I w = I v
  terminal : ∀ n : ℕ, I (List.replicate n 0) = (-1 : R)^n * D n
  recurrence : ∀ (r : ℕ) (xs : Word), I ((r+1) :: xs) =
    s * I (r :: xs) -
    ((hits r xs).map fun z => (z.1 : R) * I z.2).sum -
    2 * ((List.range r).map fun i => I (splitPair r xs i)).sum

private theorem negative_hits (s : R) (I : Word → R) (hs : List (ℕ × Word)) :
    eval s I (hs.map fun z => ⟨-(z.1 : ℤ), 0, z.2⟩) =
      -(hs.map fun z => (z.1 : R) * I z.2).sum := by
  induction hs with
  | nil => simp [eval]
  | cons z zs ih =>
    simp only [eval, List.map_cons, List.sum_cons, Int.cast_neg, Int.cast_natCast, pow_zero,
      mul_one] at *
    rw [ih]
    ring

private theorem negative_pairs (s : R) (I : Word → R) (r : ℕ) (xs : Word) (is : List ℕ) :
    eval s I (is.map fun i => ⟨-2, 0, splitPair r xs i⟩) =
      -(2 * (is.map fun i => I (splitPair r xs i)).sum) := by
  induction is with
  | nil => simp [eval]
  | cons i is ih =>
    simp only [eval, List.map_cons, List.sum_cons, Int.cast_neg, Int.cast_ofNat, pow_zero,
      mul_one] at *
    rw [ih]
    ring

theorem one_step {s : R} {I : Word → R} {D : ℕ → R} (H : Law s I D)
    {w : Word} {r : ℕ} {xs : Word} (h : pick w = some (r, xs)) :
    I w = eval s I (steps r xs) := by
  rw [H.symmetry (pick_some h), H.recurrence]
  have hh := negative_hits s I (hits r xs)
  have hp := negative_pairs s I r xs (List.range r)
  simp only [steps, eval, List.map_cons, List.sum_cons, List.map_append,
    List.sum_append, Int.cast_one, pow_one, one_mul] at *
  rw [hh, hp]
  ring

private theorem eval_extend (s : R) (D : ℕ → R) (t : Step) (us : List Output) :
    eval s D (us.map (extend t)) = (t.c : R) * s^t.p * eval s D us := by
  induction us with
  | nil => simp [eval]
  | cons u us ih =>
    simp only [eval, List.map_cons, List.sum_cons, extend, Int.cast_mul, pow_add] at *
    rw [ih]
    ring

private theorem eval_flatMap (s : R) (D : ℕ → R) (ts : List Step) (f : Word → List Output) :
    eval s D (ts.flatMap fun t => (f t.arg).map (extend t)) =
      eval s (fun w => eval s D (f w)) ts := by
  induction ts with
  | nil => simp [eval]
  | cons t ts ih =>
    have he := eval_extend s D t (f t.arg)
    simp only [eval, List.flatMap_cons, List.map_append, List.sum_append,
      List.map_cons, List.sum_cons] at *
    rw [he, ih]

/-- Correct for any strictly sufficient fuel. In particular reaching the
fallback empty list at fuel zero cannot affect the operator. -/
theorem expand_correct {s : R} {I : Word → R} {D : ℕ → R} (H : Law s I D)
    {fuel : ℕ} {w : Word} (hf : w.sum < fuel) :
    eval s D (expand fuel w) = I w := by
  induction fuel generalizing w with
  | zero => omega
  | succ fuel ih =>
    rw [expand]
    cases he : pick w with
    | none =>
      have heq := congrArg I (pick_none he)
      rw [heq, H.terminal]
      simp [eval]
    | some z =>
      obtain ⟨r, xs⟩ := z
      rw [eval_flatMap, one_step H he]
      unfold eval
      apply congrArg List.sum
      refine List.map_congr_left fun t ht => ?_
      have hs := (step_descent he ht).1
      exact congrArg (fun v => (t.c : R) * s^t.p * v) (ih (w := t.arg) (by omega))

/-- One operator works for every symmetric functional satisfying (9) with
the specified terminal values, over any commutative ring. -/
theorem operator_correct {s : R} {I : Word → R} {D : ℕ → R} (H : Law s I D)
    (w : Word) : eval s D (operator w) = I w :=
  expand_correct H (Nat.lt_succ_self _)

end Evaluation

end Bornemann.Descent
