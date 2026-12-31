import Bornemann.TurningDegree

/-! Construct the unique turning series of (6) in a characteristic-zero field. -/

noncomputable section

namespace Bornemann.Profile.Taylor

open Finset Coordinate Wave

variable {K : Type*} [Field K] {n : ℕ} {a b c d : Sym K}

/-- Two series coincide below n, so coefficient n is the first allowed change. -/
def Agree (n : ℕ) (a b : Sym K) : Prop := ∀ j, j < n → a j = b j

theorem Agree.prod (h : Agree n a b) (e : Agree n c d) :
    Agree n (conv a c) (conv b d) := by
  intro j hj
  rw [conv, conv]
  apply sum_congr rfl
  intro i hi
  have := mem_range.mp hi
  rw [h _ (by omega), e _ (by omega)]

theorem Agree.jacobian (h : Agree n a b) : Agree n (jac a) (jac b) := by
  intro j hj
  simp [jac, euler, h j hj]

theorem Agree.factor (h : Agree n a b) (τ : K) :
    Agree (n+1) (Taylor.factor τ a) (Taylor.factor τ b) := by
  intro j hj
  cases j with
  | zero => rfl
  | succ j => simp [Taylor.factor, h j (by omega)]

omit [Field K] in
theorem Agree.less (h : Agree (n+1) a b) : Agree n a b :=
  fun i hi => h i (by omega)

theorem Agree.delta (h : Agree (n+1) a b) (e : Agree (n+1) c d)
    (ha : a 0 = 1) (hc : c 0 = 1) :
    conv a c (n+1) - conv b d (n+1) =
      (a (n+1)-b (n+1)) + (c (n+1)-d (n+1)) := by
  have hb := (h 0 (by omega)).symm.trans ha
  have hd := (e 0 (by omega)).symm.trans hc
  have mid : (∑ i ∈ range n, a (i+1) * c (n-i)) =
      ∑ i ∈ range n, b (i+1) * d (n-i) := by
    apply sum_congr rfl
    intro i hi
    have := mem_range.mp hi
    rw [h _ (by omega), e _ (by omega)]
  simp only [conv, sum_range_succ' (n := n+1), Nat.succ_sub_succ_eq_sub,
    sum_range_succ (n := n), ha, hb, hc, hd, Nat.sub_zero, Nat.sub_self, mid]
  ring

def error (τ : K) (φ : Sym K) :=
  conv (conv (jac φ) (jac φ)) (conv φ (factor 1 φ)) -
  conv (factor τ φ) (factor τ φ)

theorem slope (τ : K) (h : Agree (n+1) a b) (ha : a 0 = 1) :
    error τ a (n+1) - error τ b (n+1) =
      ((2*(n : K)+5))*(a (n+1)-b (n+1)) := by
  have hj : jac a 0 = 1 := by simp [jac, euler, ha]
  have fj : factor 1 a 0 = 1 := rfl
  have p := h.jacobian
  have q := (h.factor 1).less
  have top := (p.prod p).delta (h.prod q)
    (by simp [conv, hj]) (by simp [conv, ha, fj])
  rw [p.delta p hj hj, h.delta q ha fj, (h.factor 1) (n+1) (by omega), sub_self, add_zero] at top
  rw [error, error, Pi.sub_apply, Pi.sub_apply,
    ((h.factor τ).prod (h.factor τ)) (n+1) (by omega), sub_sub_sub_cancel_right, top]
  simp only [jac, euler, Nat.cast_succ]
  ring

def approx (τ : K) : ℕ → Sym K
  | 0 => unit
  | n+1 => fun j => if j = n+1 then
      approx τ n j - error τ (approx τ n) j / (2*(n : K)+5)
    else approx τ n j

theorem approx_start (τ : K) (n : ℕ) : approx τ n 0 = 1 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [approx, ih]

theorem stable (τ : K) (n : ℕ) : Agree (n+1) (approx τ n) (approx τ (n+1)) := by
  intro j hj
  simp [approx, show j ≠ n+1 by omega]

def coordinate (τ : K) (n : ℕ) := approx τ n n

theorem coordinate_prefix (τ : K) (n : ℕ) : Agree (n+1) (coordinate τ) (approx τ n) := by
  intro i hi
  have h : i ≤ n := by omega
  induction n, h using Nat.le_induction with
  | base => rfl
  | succ n hn ih => exact (ih (by omega)).trans (stable τ n i (by omega))

variable [CharZero K]

private theorem nonzero (n : ℕ) : (2*(n : K)+5) ≠ 0 := by
  exact_mod_cast (show 2*n+5 ≠ 0 by omega)

theorem solved (τ : K) (n : ℕ) : error τ (approx τ n) n = 0 := by
  cases n with
  | zero => simp [error, conv, approx_start, jac, euler, factor]
  | succ n =>
    have e := slope τ (stable τ n) (approx_start τ n)
    have h : approx τ (n+1) (n+1) =
        approx τ n (n+1) - error τ (approx τ n) (n+1) / (2*(n : K)+5) := by
      simp only [approx, if_true]
    rw [h, sub_sub_cancel, mul_div_cancel₀ _ (nonzero n)] at e
    exact sub_eq_self.mp e

theorem turning (τ : K) : Turning τ (coordinate τ) := by
  refine ⟨rfl, ?_⟩
  funext n
  have h := coordinate_prefix τ n
  have p := h.jacobian
  have q := (h.factor 1).less
  rw [((p.prod p).prod (h.prod q)) n (by omega),
    ((h.factor τ).prod (h.factor τ)) n (by omega)]
  exact sub_eq_zero.mp (solved τ n)

theorem Turning.unique {τ : K} {φ : Sym K} (t : Turning τ φ) : φ = coordinate τ := by
  funext n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    cases n with
    | zero => exact t.start
    | succ n =>
      have e := slope τ (show Agree (n+1) φ (coordinate τ) from ih) t.start
      rw [error, error, t.equation, (turning τ).equation, sub_self, sub_self, sub_self, eq_comm] at e
      exact sub_eq_zero.mp ((mul_eq_zero.mp e).resolve_left (nonzero n))

/-- All profiles, the coordinate and the base variations are the
constructed series. There are no input degree or division hypotheses. -/
theorem canonical_kernel (τ : K) :
    ∃ T, Pulled variation T (inverse (jac (coordinate τ)))
      (mulX 0 (jac (coordinate τ)) (substitute (coordinate τ) (secondary τ)))
      (substitute (coordinate τ) (primary τ)) ∧
      ∀ j, 0 < j → Weight (2*j) (T j) ∧ Skew (T j) ∧
        T j 0 = mulX 0 (jac (coordinate τ)) (substitute (coordinate τ) (primary τ)) j :=
  (turning τ).kernel

def borderRow (τ : K) :=
  mulX 0 (jac (coordinate τ)) (substitute (coordinate τ) (primary τ))

def secondRow (τ : K) :=
  mulX 0 (jac (coordinate τ)) (substitute (coordinate τ) (secondary τ))

def unweighted (τ : K) := substitute (coordinate τ) (primary τ)

def skewRows (τ : K) := candidate variation (inverse (jac (coordinate τ)))
  (secondRow τ) (unweighted τ)

/-- The literal triangular construction, including the zero correction at
order zero. The undisturbed Airy kernel is represented separately. -/
theorem canonical_rows (τ : K) :
    skewRows τ 0 = 0 ∧
    Pulled variation (skewRows τ) (inverse (jac (coordinate τ)))
      (secondRow τ) (unweighted τ) ∧
    ∀ j, 0 < j → Weight (2*j) (skewRows τ j) ∧ Skew (skewRows τ j) ∧
      skewRows τ j 0 = borderRow τ j := by
  obtain ⟨T, ht, hw⟩ := canonical_kernel τ
  have eq (j : ℕ) (hj : 0 < j) : T j = skewRows τ j :=
    forced (N := j) (fun i _ => ht i) j hj le_rfl
  refine ⟨by rw [skewRows, candidate], ?_, ?_⟩
  · intro j
    rw [← eq (j+1) (by omega), ht j]
    exact forcing_ext j fun i hi _ => eq i hi
  · intro j hj
    rw [← eq j hj]
    exact hw j hj

theorem canonical_unique (τ : K) {T : ℕ → Bi K} (h0 : T 0 = 0)
    (ht : Pulled variation T (inverse (jac (coordinate τ))) (secondRow τ) (unweighted τ)) :
    T = skewRows τ := by
  funext j
  cases j with
  | zero => rw [h0, (canonical_rows τ).1]
  | succ j => exact ht.unique (canonical_rows τ).2.1 _ (by omega)

end Bornemann.Profile.Taylor
