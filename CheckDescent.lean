import Bornemann.Descent

/-! Diagnostic only. Return every signed summand from the Lean reduction.
Arguments encode odd exponents by their half-excess, joined by commas. -/

open Bornemann.Descent

def main (args : List String) : IO Unit := do
  for arg in args do
    let parts := if arg.isEmpty then [] else arg.splitOn ","
    let some w := parts.mapM String.toNat?
      | throw (IO.userError "expected nonnegative indices")
    let terms := (operator w).map fun t => s!"{t.c},{t.p},{t.arg}"
    IO.println (String.intercalate ";" terms)
