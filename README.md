# Noise in PCA

Research notes on random matrices, component selection and parallel analysis. The first question comes from the discussion in [Hong, Sheng and Dobriban’s paper on random sign flips](https://arxiv.org/pdf/2012.02985#page=16). How sensitive is the decision to keep the first component when a few noise entries violate sign symmetry?

[Main proof](theory.md) · [Small sign biases](bias.md) · [Calculator](bounds.py) · [Research directions](RESEARCH.md) · [Dated log and prior work](research/log/2026-12-30.md)

## The locations matter

Suppose the magnitudes are fixed. Outside a designated set the signs are independent fair coins, independent of the affected signs. Put a vertex at each row and column, then draw an edge for each affected cell.

* An entire row of affected cells leaves the usual false-positive guarantee intact. Its graph has no cycles.
* Four affected cells at the corners of a rectangle can double the bound. Their signs can look fair even when any three are examined together.
* If the four signs are independent given the magnitudes and each has probability between 40% and 60% of being positive, the multiplier falls to at most $1+0.2^4=1.0016$.

More generally, let $d$ count independent cycles of the affected graph. At nominal exhaustive level $\alpha$, the probability of selecting any component under pure noise is at most $\min(1,2^d\alpha)$. [Theorem 1](theory.md) gives the **exact discrete bound**, the corresponding formula for finitely many random flips, and constructions attaining both on any connected support. If affected signs can depend on clean signs, even a single affected cell on a cycle can matter. The theorem gives a separate count for this setting.

## A reproducible 3 × 4 example

Use eleven entries of magnitude 4 and a bottom-right entry of magnitude 1. On the eleven fours take the sign of each entry to be a random row sign times a random column sign. Use independent fair coins for the row signs, column signs and remaining entry. Every triple of entries is independent. The leading singular value nevertheless lands in one of the two highest sign classes every time.

| Test under this noise law | Probability of keeping a component |
| --- | ---: |
| Exhaustive sign-flip p-value at most 5% | 100% |
| Observed norm strictly exceeds all 19 random reference norms | 64.42% |

These are exact calculations, with the second displayed to two decimal places. They describe a worst-case example outside the independent symmetric null. The difference comes from the finite reference sample. See the [integer certificate](Witness.lean) and [full derivation](theory.md#32-a-small-witness-with-no-zero-entries).

At the exhaustive 5% cutoff, **eleven is the smallest possible affected-site count** for certain rejection under the independent-groups assumption. Under mutually independent mean-zero entries with prescribed variances the same bound is a supremum, approached using increasingly rare large observations. This distinction matters for physical noise models with tail constraints.

## Calculate a sensitivity bound

Python 3.11 with the standard library suffices. For example, take a fully observed matrix and an affected rectangle.

```python
from fractions import Fraction
from bounds import dimensions, exact_bound, mc_bound

support = {(i, j) for i in range(3) for j in range(4)}
affected = {(0, 0), (0, 1), (1, 0), (1, 1)}
r, d = dimensions(support, affected)
print(exact_bound(r, d, Fraction(1, 20)))  # 3/32
print(round(float(mc_bound(r, d, 19, 0)), 4))  # 0.0851
```

Use `adaptive=True` in `dimensions` for the second model. The same functions applied to the observed exhaustive tail or exceedance count give conservative adjusted p-values. `mc_bound` uses power sums to avoid enumerating sign classes. `fixed_tail`, `disconnected_bound` and `cactus_bound` implement the smaller exact problems described in the notes. They use enumeration and are intended for modest inputs. Supply exact rational cutoffs with `Fraction`.

## Reproduce the checks

```sh
python3 -B bounds.py
sh check.sh
```

The second command requires Lean 4.19.0, pinned in `lean-toolchain`. No Mathlib build is needed. To run just the Python checks, run `python3 -B` on each of the first three files below.

| File | What it checks |
| --- | --- |
| [verify.py](verify.py) | All 19,683 support and affected-site pairs on a 3 × 3 grid, all 4,096 signings of the example, and 1,260 direct binomial comparisons. |
| [spectral.py](spectral.py) | The integer construction in Lemma 2 on 205 connected supports spanning all six vertices of a 3 × 3 grid, using one tree and chord order per support. |
| [extensions.py](extensions.py) | Two disjoint squares, independent cycle bias, and a case with overlapping cycles. |
| [RankBound.lean](RankBound.lean) | Prefix and weighted-sum inequalities underlying the two tail bounds. |
| [Witness.lean](Witness.lean) | Signs of integer minors at both cutoffs for the 64 switched representatives of the example. |

**Research status.** Developed with OpenAI Codex. The results are drafts. The general theorems have hand proofs with partial formal verification. The literature search is provisional and the work has not received independent peer review. The analysis concerns the first decision of an entrywise sign-flip test on a specified matrix. It gives no guarantee for arbitrary centering, later components, or deterministic parallel analysis.
