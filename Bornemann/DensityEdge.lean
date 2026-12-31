import Bornemann.Amplitude

/-!
Top coefficients of both canonical densities. For the primary density the
positive formal square root is specified by its constant term one, with
no ordered-field assumption. For the secondary we keep the scalar
normalization until its vanishing on the extreme diagonal is proved.
-/

noncomputable section

namespace Bornemann.Profile.Taylor.Extreme

open Coordinate Flow Wave

variable {K : Type*} [Field K]

local infixl:70 " ⋆ " => conv

def primaryEdge (τ : K) := edge 0 (unweighted τ)
def densityEdge (τ : K) := edge 0 (borderRow τ)
def secondaryEdge (τ : K) := edge 0 (secondRow τ)

variable [CharZero K]

theorem scalar_bound (τ : K) : Bounded 0 (unweighted τ) :=
  fun _ n _ => (turning τ).primary_bound n

theorem second_bound (τ : K) : Bounded 0 (secondRow τ) :=
  fun N => (show Within 0 N (substitute (coordinate τ) (secondary τ)) from
    fun n _ => (turning τ).secondary_bound n).mult _

theorem density_eq (τ : K) :
    densityEdge τ = jac (coordinate τ) ⋆ primaryEdge τ :=
  edge_mult (scalar_bound τ) _

/-- The factor 1 + τ X φ times the unweighted extreme series is the
unique square root of the Jacobian with constant coefficient one. -/
theorem canonical_root (τ : K) :
    let A := factor τ (coordinate τ)
    let J := jac (coordinate τ)
    let P := A ⋆ primaryEdge τ
    P 0 = 1 ∧ P ⋆ P = J ∧ ∀ Q : Sym K, Q 0 = 1 → Q ⋆ Q = J → Q = P := by
  obtain ⟨hp, hsq⟩ := primary_amplitude (turning τ)
  exact ⟨hp, hsq, fun _ hq he => root_unique hq hp (he.trans hsq.symm)⟩

/-- A² times the square of the canonical border series is J³. -/
theorem density_square (τ : K) :
    let A := factor τ (coordinate τ)
    let J := jac (coordinate τ)
    let B := densityEdge τ
    B 0 = 1 ∧ (A ⋆ B) ⋆ (A ⋆ B) = J ⋆ (J ⋆ J) := by
  have hj : jac (coordinate τ) 0 = 1 := by simp [jac, euler, (turning τ).start]
  have hf : primaryEdge τ 0 = 1 := scalar_start (turning τ)
  have e := (canonical_root τ).2.1
  dsimp only
  rw [density_eq]
  constructor
  · simp [conv, hj, hf]
  rw [rearrange (factor τ _) (jac _)]
  rw [assoc, rearrange (factor τ _ ⋆ primaryEdge τ) (jac _), e]

/-- At each positive order this is the (0,2n) entry of the actual kernel. -/
theorem border_value (τ : K) (n : ℕ) (hn : 0 < n) :
    skewRows τ n 0 (2*n) = densityEdge τ n :=
  congrFun ((canonical_rows τ).2.2 n hn).2.2 (2*n)

theorem scalar_secondary {τ : K} {φ : Sym K} (t : Turning τ φ) :
    edge 0 (substitute φ (secondary τ)) =
    inverse (factor τ φ) ⋆ (factor (2-τ) φ ⋆ edge 0 (substitute φ (primary τ))) := by
  have hp : Bounded 0 (substitute φ (primary τ)) := fun _ n _ => t.primary_bound n
  have hd : Bounded 0 (H (H (substitute φ (primary τ)))) := fun N => (hp N).delay.delay
  have hb : Bounded 0 (mulX 0 (factor (2-τ) φ) (substitute φ (primary τ)) +
      (τ^3/2) • H (H (H (substitute φ (primary τ))))) :=
    fun N => ((hp N).mult _).add ((hd N).delay.scale _)
  have h0 : inverse (gamma τ) 0 = 1 := by rw [inverse]
  rw [secondary, sub_lift, t.multiplier, edge_lift (hb.mult _) h0, edge_mult hb,
    edge_add, edge_smul, edge_delay hd, smul_zero, add_zero, edge_mult hp]

/-- The second top density is the first times (1+(2-τ)Xφ)/(1+τXφ). -/
theorem secondary_eq (τ : K) :
    factor τ (coordinate τ) ⋆ secondaryEdge τ =
      factor (2-τ) (coordinate τ) ⋆ densityEdge τ := by
  have hp : Bounded 0 (substitute (coordinate τ) (secondary τ)) :=
    fun _ n _ => (turning τ).secondary_bound n
  rw [secondaryEdge, secondRow, edge_mult hp, scalar_secondary (turning τ),
    rearrange (factor τ _) (jac _), remove (show factor τ (coordinate τ) 0 = 1 from rfl),
    rearrange (jac _) (factor (2-τ) _), density_eq]
  rfl

end Bornemann.Profile.Taylor.Extreme
