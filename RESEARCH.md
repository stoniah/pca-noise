# Research directions

[Results and checks](README.md) · [Session log](research/log/)

The starting points are [Dobriban and Owen on deterministic parallel analysis](https://arxiv.org/abs/1711.04155), [Dobriban on permutations](https://arxiv.org/abs/1710.00479), and [Hong, Sheng and Dobriban on sign flips](https://arxiv.org/abs/2012.02985). The project also covers related questions in random matrices, heterogeneous noise and PCA. The following questions are open within this project. Their status in the literature needs checking separately.

| Direction | Established here | Next test |
| --- | --- | --- |
| [Rare symmetry violations](theory.md) | Sharp size for connected support, with separate models for dependence on clean signs. Exact optimization for disconnected support under exhaustive calibration. | For finite Monte Carlo samples on disconnected supports, can the best ordering of component scores be described by a merge of the component lists? Check two components of unequal cycle rank first. |
| [Small conditional biases](bias.md) | Sorted bounds are sharp for disjoint cycle edges and for [parallel paths](theta.md). The latter gives a weak-bias limit and a transition at $k^{-1/4}$ for two rows. | Try $K_{3,3}$. Generic separation of its 16 class scores leaves their possible rankings undetermined. Test whether a likelihood ordering violates a necessary spectral comparison. |
| [Dense matrices with regular tails](centering.md) | Asymptotic null calibration for fixed column count, independent mean-zero entries with bounded fourth moments and positive pairwise variance overlap, including nearly tied and separated variances. | Find finite sample error rates first for two columns, where the statistic reduces to a signed sum of cross products. Address growing dimension separately. |
| [Centering and structured noise](centering.md) | Centering already flipped residuals again breaks calibration precisely when the top average variance gap fails to vanish under the fixed-dimensional hypotheses. Restoring column lengths repairs it. | Replace centering by a regression projection. Investigate leverage, residual degrees of freedom and when the diagonal loss can be repaired by rescaling. |
| Deterministic parallel analysis | Separate starting point. The sign-flip calculations do not apply directly. | Review correlated measurement blocks, replicate observations and the effect of estimating the noise spectrum before deflation. Look for an explicit failure or a provable correction. |
| Other random matrix problems | No restriction to parallel analysis. | Check recent questions about spectral edges after variance normalization, small factors hidden by strong ones and stable selection under missingness. Track existing solutions before pursuing a claim. |

## Sessions

* [30 December 2026](research/log/2026-12-30.md) · Rare violations, sharp sign-flip bounds, integer witness, parallel paths, fixed-dimensional calibration and re-centering.

## Research record

Use dated entries with time and zone. State the question, primary sources, attempted approaches, decisions, failures, evidence, uncertainty and next test. Keep mathematical validity, experimental evidence and priority separate. Record corrections alongside superseded claims and link published work by verified revision. Keep inputs synthetic or explicitly public and reproducible.
