#!/bin/sh
set -eu
cd "$(dirname "$0")"
# Interpret the pinned cache helper. This also works on macOS systems that
# reject the native binary linked by the Lean 4.19 toolchain.
lake build Cache.Main
lake env lean --run .lake/packages/mathlib/Cache/Main.lean get \
    Mathlib.Algebra.BigOperators.Group.List.Basic Mathlib.Algebra.BigOperators.Ring.Finset Mathlib.Algebra.Field.Basic \
    Mathlib.Algebra.BigOperators.Group.Finset.Sigma Mathlib.Algebra.MvPolynomial.Funext Mathlib.Tactic.Ring Mathlib.Tactic.FieldSimp Mathlib.Tactic.Module \
    Mathlib.Data.Int.Interval Mathlib.Algebra.BigOperators.Intervals Mathlib.Tactic.Abel Mathlib.LinearAlgebra.CliffordAlgebra.Contraction \
    Mathlib.Data.Multiset.Sort Mathlib.LinearAlgebra.FiniteDimensional.Lemmas \
    Mathlib.Algebra.Order.Antidiag.Finsupp Mathlib.Algebra.Order.Ring.Abs Mathlib.Combinatorics.Enumerative.Partition \
    Mathlib.Data.Finset.NatAntidiagonal Mathlib.Data.Fin.Tuple.NatAntidiagonal Mathlib.RingTheory.PowerSeries.Inverse \
    Mathlib.RingTheory.PowerSeries.Order Mathlib.Tactic.ApplyFun Mathlib.Tactic.IntervalCases \
    Mathlib.Algebra.Module.End Mathlib.Algebra.Module.Prod Mathlib.Algebra.Module.LinearMap.Basic \
    Mathlib.RingTheory.MvPolynomial.Symmetric.FundamentalTheorem Mathlib.RingTheory.MvPolynomial.Symmetric.NewtonIdentities
