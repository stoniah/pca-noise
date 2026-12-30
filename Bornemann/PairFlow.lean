import Bornemann.Transport

/-!
A bilinear operation intertwining infinitesimal actions also intertwines
the formal pullbacks of two independently varying input series.
-/

noncomputable section

namespace Bornemann.Profile.Flow

open Finset

variable {K E F : Type*} [Field K] [AddCommGroup E] [Module K E]
  [AddCommGroup F] [Module K F]

def pairS (B : E →ₗ[K] E →ₗ[K] F) (x y : ℕ → E) (n : ℕ) :=
  ∑ i ∈ range (n+1), B (x i) (y (n-i))

theorem pair_deriv (B : E →ₗ[K] E →ₗ[K] F) (x y : ℕ → E) :
    deriv K (pairS B x y) = pairS B (deriv K x) y + pairS B x (deriv K y) := by
  funext n
  let f (i : ℕ) := B (x i) (y (n+1-i))
  have split : deriv K (pairS B x y) n =
      (∑ i ∈ range (n+1+1), (i : K) • f i) +
      (∑ i ∈ range (n+1+1), (↑(n+1-i) : K) • f i) := by
    rw [deriv, pairS, smul_sum, ← sum_add_distrib]
    apply sum_congr rfl
    intro i hi
    have := mem_range.mp hi
    rw [← add_smul, ← Nat.cast_add, Nat.add_sub_of_le (by omega)]
  rw [split, sum_range_succ', sum_range_succ (fun i => (↑(n+1-i) : K) • f i)]
  simp only [Nat.cast_zero, Nat.sub_self, zero_smul, add_zero, Pi.add_apply, pairS]
  congr 1
  · apply sum_congr rfl
    intro i _
    simp [deriv, f]
  · apply sum_congr rfl
    intro i hi
    have := mem_range.mp hi
    simp only [f, show n+1-i = n-i+1 by omega, deriv, map_smul]

variable {B : E →ₗ[K] E →ₗ[K] F} {V : Ops K E} {U : Ops K F}

def Respects (U : Ops K F) (V : Ops K E) (B : E →ₗ[K] E →ₗ[K] F) :=
  ∀ i x y, U i (B x y) = B (V i x) y + B x (V i y)

theorem Respects.distribute (h : Respects U V B) (x y : ℕ → E) :
    applyS U (pairS B x y) = pairS B (applyS V x) y + pairS B x (applyS V y) := by
  funext n
  unfold Respects at h
  simp only [applyS, pairS, map_sum, LinearMap.sum_apply, h, sum_add_distrib, Pi.add_apply]
  congr 1
  · rw [triangle n (fun i j => B (V i (x j)) (y (n-i-j)))]
    apply sum_congr rfl
    intro m _
    apply sum_congr rfl
    intro i hi
    have := mem_range.mp hi
    rw [show n-i-(m-i) = n-m by omega]
  · rw [swap]
    apply sum_congr rfl
    intro i _
    apply sum_congr rfl
    intro j _
    rw [Nat.sub_right_comm]

variable [CharZero K]

theorem Respects.evolve_pair (h : Respects U V B) (a b : E) :
    evolve U (B a b) = pairS B (evolve V a) (evolve V b) := by
  have he : deriv K (pairS B (evolve V a) (evolve V b)) =
      applyS U (pairS B (evolve V a) (evolve V b)) := by
    rw [pair_deriv, h.distribute, evolves, evolves]
  simpa only [pairS, zero_add, range_one, sum_singleton, Nat.sub_zero, evolve]
    using (determined he).symm

theorem evolve_sum (U : Ops K F) (s : Finset ℕ) (f : ℕ → F) (n : ℕ) :
    evolve U (∑ i ∈ s, f i) n = ∑ i ∈ s, evolve U (f i) n := by
  let z (m : ℕ) := ∑ i ∈ s, evolve U (f i) m
  have hz : deriv K z = applyS U z := by
    funext m
    rw [deriv, applyS]
    simp only [z, smul_sum, map_sum]
    rw [sum_comm (s := range (m+1))]
    exact sum_congr rfl fun i _ => congrFun (evolves U (f i)) m
  have e : z 0 = ∑ i ∈ s, f i := by simp [z, evolve]
  rw [← e, ← determined hz]

/-- Repartition four ordinary indices summing to n. Group the two input
orders together on the left and each input with its flow order on the right. -/
theorem regroup (n : ℕ) (f : ℕ → ℕ → ℕ → ℕ → F) :
    (∑ m ∈ range (n+1), ∑ i ∈ range (m+1),
      ∑ j ∈ range (n-m+1), f i (m-i) j (n-m-j)) =
    ∑ m ∈ range (n+1), ∑ i ∈ range (m+1),
      ∑ j ∈ range (n-m+1), f i j (m-i) (n-m-j) := by
  have aux (g : ℕ → ℕ → ℕ → ℕ → F) :
      (∑ m ∈ range (n+1), ∑ i ∈ range (m+1),
        ∑ j ∈ range (n-m+1), g i (m-i) j (n-m-j)) =
      ∑ i ∈ range (n+1), ∑ k ∈ range (n-i+1),
        ∑ j ∈ range (n-i-k+1), g i k j (n-i-k-j) := by
    rw [triangle n (fun i k => ∑ j ∈ range (n-i-k+1), g i k j (n-i-k-j))]
    apply sum_congr rfl
    intro m _
    apply sum_congr rfl
    intro i hi
    have := mem_range.mp hi
    rw [show n-i-(m-i) = n-m by omega]
  rw [aux f, aux (fun i k j l => f i j k l)]
  apply sum_congr rfl
  intro i _
  rw [swap]
  apply sum_congr rfl
  intro j _
  apply sum_congr rfl
  intro k _
  rw [Nat.sub_right_comm (n-i)]

theorem Respects.pull_pair (h : Respects U V B) (x y : ℕ → E) :
    pull U (pairS B x y) = pairS B (pull V x) (pull V y) := by
  funext n
  simp only [pull, pairS, evolve_sum, h.evolve_pair, map_sum, LinearMap.sum_apply]
  have e := regroup n (fun i k j l => B (evolve V (x i) j) (evolve V (y k) l))
  rw [e]
  exact sum_congr rfl fun _ _ => sum_comm

end Bornemann.Profile.Flow
