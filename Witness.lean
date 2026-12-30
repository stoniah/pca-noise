import Std

/-! Integer certificate for the 3 by 4 example, after switching the
first row and first column positive. true denotes a positive sign. -/

namespace Witness

def s (b : Bool) : Int := if b then 1 else -1

/-- Off-diagonal entries of X Xᵀ. The diagonal is 64,64,49. -/
def u (a b c : Bool) : Int := 16 * (1 + s a + s b + s c)
def v (d e f : Bool) : Int := 16 * (1 + s d + s e) + 4 * s f
def w (a b c d e f : Bool) : Int :=
  16 * (1 + s a * s d + s b * s e) + 4 * s c * s f

/-- Leading minors of tI - X Xᵀ. -/
def minor (t x : Int) : Int := (t-64)*(t-64) - x*x
def det (t x y z : Int) : Int :=
  minor t x * (t-49) - (t-64)*(y*y + z*z) - 2*x*y*z

def check (a b c d e f : Bool) : Bool :=
  let x := u a b c
  let y := v d e f
  let z := w a b c d e f
  let lo := det 160 x y z
  let hi := det 168 x y z
  decide (0 < minor 160 x) && decide (0 < minor 168 x) &&
    (if a && b && c && d && e then
       decide (lo < 0) && (if f then decide (hi < 0) else decide (0 < hi))
     else decide (0 < lo) && decide (0 < hi))

set_option maxHeartbeats 4000000 in
theorem all_signs : ∀ a b c d e f : Bool, check a b c d e f = true := by
  decide

#print axioms all_signs

end Witness
