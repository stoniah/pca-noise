import Bornemann.TurningSeries

/-!
Weight filtration for the exterior exponential in edge-exterior.md §5.
We can check it before quotienting by the alternating relations, so the
same proof works in any associative algebra and for any list of generators.
-/

noncomputable section

namespace Bornemann.Exterior

open Finset Profile Profile.Taylor

variable {K A : Type*} [Field K] [Ring A] [Algebra K A]

abbrev Pairs := List (ℕ × ℕ)

def mass : Pairs → ℕ
  | [] => 0
  | (i,j) :: w => i + j + mass w

def word (e : ℕ → A) : Pairs → A
  | [] => 1
  | (i,j) :: w => e i * e j * word e w

/-- Finite linear combinations. The scalar field is explicit. -/
inductive Span (K : Type*) [Field K] {A : Type*} [Ring A] [Algebra K A]
    (P : A → Prop) : A → Prop
  | zero : Span K P 0
  | basic {x} : P x → Span K P x
  | add {x y} : Span K P x → Span K P y → Span K P (x+y)
  | scale (a : K) {x} : Span K P x → Span K P (a • x)

variable {P : A → Prop}

theorem Span.sum {ι : Type*} (s : Finset ι) (f : ι → A)
    (h : ∀ i ∈ s, Span K P (f i)) : Span K P (∑ i ∈ s, f i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using (Span.zero (K := K) (P := P))
  | @insert a s ha ih =>
    rw [sum_insert ha]
    exact .add (h a (by simp)) (ih fun i hi => h i (by simp [hi]))

def Layer (e : ℕ → A) (q d : ℕ) (x : A) :=
  ∃ w : Pairs, w.length = q ∧ mass w ≤ d ∧ x = word e w

variable {e : ℕ → A} {q d i j : ℕ} {x : A}

theorem prepend (h : Span K (Layer e q d) x) (i j : ℕ) :
    Span K (Layer e (q+1) (i+j+d)) (e i * e j * x) := by
  induction h with
  | zero => rw [mul_zero]; exact .zero
  | basic hx =>
    obtain ⟨w, hw, hd, rfl⟩ := hx
    exact .basic ⟨(i,j) :: w, by simp [hw], by simp [mass, hd], rfl⟩
  | add _ _ h₁ h₂ => rw [mul_add]; exact .add h₁ h₂
  | scale a _ ih => rw [mul_smul_comm]; exact .scale a ih

theorem widen {D : ℕ} (h : Span K (Layer e q d) x) (hd : d ≤ D) :
    Span K (Layer e q D) x := by
  induction h with
  | zero => exact .zero
  | basic hx =>
    obtain ⟨w, hw, hu, rfl⟩ := hx
    exact .basic ⟨w, hw, hu.trans hd, rfl⟩
  | add _ _ h₁ h₂ => exact .add h₁ h₂
  | scale a _ ih => exact .scale a ih

/-- Use the upper half of the two-variable skew symbol exactly once. -/
def biv (e : ℕ → A) (T : Bi K) (b : ℕ) : A :=
  ∑ i ∈ range (b+1), ∑ j ∈ range (b+1),
    if i < j then T i j • (e i * e j) else 0

theorem biv_stable (e : ℕ → A) {T : Bi K} (h : Weight d T) {b : ℕ} (hb : d ≤ b) :
    biv e T d = biv e T b := by
  have sub : range (d+1) ⊆ range (b+1) := range_mono (by omega)
  unfold biv
  trans ∑ i ∈ range (d+1), ∑ j ∈ range (b+1),
    if i < j then T i j • (e i * e j) else 0
  · apply sum_congr rfl
    intro a _
    apply sum_subset sub
    intro c _ hc
    simp only [mem_range] at hc
    simp [h a c (by omega)]
  · apply sum_subset sub
    intro a _ ha
    simp only [mem_range] at ha
    apply sum_eq_zero
    intro c _
    simp [h a c (by omega)]

theorem biv_mul {T : Bi K} {b : ℕ} (ht : Weight b T)
    (h : Span K (Layer e q d) x) :
    Span K (Layer e (q+1) (b+d)) (biv e T b * x) := by
  simp only [biv, sum_mul]
  apply Span.sum
  intro a _
  apply Span.sum
  intro c _
  split
  · rw [smul_mul_assoc]
    by_cases hac : b < a+c
    · rw [ht a c hac, zero_smul]; exact .zero
    · exact .scale _ (widen (prepend h a c) (by omega))
  · rw [zero_mul]; exact .zero

/-- Coefficient n of the qth power of a series with zero constant term. -/
def power (v : ℕ → A) : ℕ → ℕ → A
  | 0, n => if n = 0 then 1 else 0
  | _+1, 0 => 0
  | k+1, n+1 => ∑ i ∈ range (n+1), v (i+1) * power v k (n-i)

theorem power_short (v : ℕ → A) {n k : ℕ} (h : n < k) : power v k n = 0 := by
  induction k generalizing n with
  | zero => omega
  | succ k ih =>
    cases n with
    | zero => rfl
    | succ n =>
      rw [power]
      apply sum_eq_zero
      intro i _
      rw [ih (show n-i < k by omega), mul_zero]

variable [CharZero K]

def row (e : ℕ → A) (τ : K) (n : ℕ) := biv e (skewRows τ n) (2*n)

theorem row_zero (e : ℕ → A) (τ : K) : row e τ 0 = 0 := by
  simp [row, biv, (canonical_rows τ).1]

theorem weighted_power (e : ℕ → A) (τ : K) (k n : ℕ) :
    Span K (Layer e k (2*n)) (power (row e τ) k n) := by
  induction k generalizing n with
  | zero =>
    rw [power]
    split
    · exact .basic ⟨[], rfl, Nat.zero_le _, rfl⟩
    · exact .zero
  | succ k ih =>
    cases n with
    | zero => exact .zero
    | succ n =>
      rw [power]
      apply Span.sum
      intro i hi
      have := mem_range.mp hi
      exact widen (biv_mul ((canonical_rows τ).2.2 (i+1) (by omega)).1
        (ih (n-i))) (by omega)

def exponential (e : ℕ → A) (τ : K) (n : ℕ) : A :=
  ∑ k ∈ range (n+1), (k.factorial : K)⁻¹ • power (row e τ) k n

omit [CharZero K] in
theorem exponential_zero (e : ℕ → A) (τ : K) : exponential e τ 0 = 1 := by
  simp [exponential, power]

def Positive (e : ℕ → A) (d : ℕ) (x : A) :=
  ∃ w : Pairs, w ≠ [] ∧ mass w ≤ d ∧ x = word e w

omit [CharZero K] in
theorem positive_of_layer {k : ℕ} (h : Span K (Layer e (k+1) d) x) :
    Span K (Positive e d) x := by
  induction h with
  | zero => exact .zero
  | basic hx =>
    obtain ⟨w, hw, hd, rfl⟩ := hx
    exact .basic ⟨w, fun h => by simp [h] at hw, hd, rfl⟩
  | add _ _ h₁ h₂ => exact .add h₁ h₂
  | scale a _ ih => exact .scale a ih

theorem exponential_weight (e : ℕ → A) (τ : K) (n : ℕ) (hn : 0 < n) :
    Span K (Positive e (2*n)) (exponential e τ n) := by
  apply Span.sum
  intro k _
  apply Span.scale
  cases k with
  | zero =>
    rw [power, if_neg (by omega)]
    exact .zero
  | succ k => exact positive_of_layer (weighted_power e τ (k+1) n)

end Bornemann.Exterior
