# Research directions

[Results and checks](README.md) · [Session log](research/log/)

The starting points are [Dobriban and Owen on deterministic parallel analysis](https://arxiv.org/abs/1711.04155), [Dobriban on permutations](https://arxiv.org/abs/1710.00479), and [Hong, Sheng and Dobriban on sign flips](https://arxiv.org/abs/2012.02985). The project also covers related questions in random matrices, heterogeneous noise and PCA. The following questions are open within this project. Their status in the literature needs checking separately.

| Direction | Established here | Next test |
| --- | --- | --- |
| [Rare symmetry violations](theory.md) | Sharp size for connected support, with separate models for dependence on clean signs. Exact optimization for disconnected support under exhaustive calibration. | For finite Monte Carlo samples on disconnected supports, can the best ordering of component scores be described by a merge of the component lists? Check two components of unequal cycle rank first. |
| [Small conditional biases](bias.md) | Sorted bounds are sharp for disjoint cycle edges and for [parallel paths](theta.md). The latter gives a weak-bias limit and a transition at $k^{-1/4}$ for two rows. | Try $K_{3,3}$. Generic separation of its 16 class scores leaves their possible rankings undetermined. Test whether a likelihood ordering violates a necessary spectral comparison. |
| [Dense matrices with regular tails](centering.md) | Asymptotic null calibration for fixed column count, independent mean-zero entries with bounded fourth moments and positive pairwise variance overlap, including nearly tied and separated variances. | Find finite sample error rates first for two columns, where the statistic reduces to a signed sum of cross products. Address growing dimension separately. |
| [Centering](centering.md) | Centering already flipped residuals again breaks calibration precisely when the top average variance gap fails to vanish under the fixed-dimensional hypotheses. Restoring column lengths repairs it. | Check the additional projection step for general regression designs, especially where the fitted rank grows. |
| [Variance from two residual columns](overlap.md) | Matching upper and lower minimax bounds over known rank-$r$ projections in $n$ rows. The normalized variance has worst-case mean squared error of order $\min(n/r^2,r^{-2/3})$. | Characterize rates for a fixed design. Can effective rank or a constrained spectrum replace the supremum over projections? Check identifiability and risk if columns have different projections. |
| [Residual sign flips](multi.md) | Joint calibration after projection for fixed column count, allowing a non-Gaussian shared diagonal. A [uniform error bound](residual-test.md) is available in two columns. | Can a growing number of columns be treated by a direct bound for standardized off-diagonals? First check what changes when the test ignores the diagonal. |
| [Power and localization](power.md) | A [capped fit](cap.md) handles deterministic shifts on the local scale without a sample split. The signed-subset mixture achieves sharp worst-case power for each fixed target. Exact simultaneous adaptation fails from three columns on. | Optimize the worst power loss between two target sizes. Does a weighted mixture of the two scores solve the problem? Quantify the cost and compare with a single spectral statistic. |
| [Noise estimation under signal](cap.md) | Uniform mean squared error $O(r^{-1/3})$ for shifts of norm $O(r^{1/4})$, including arbitrary localization. | Find the minimax rate in this shifted experiment. Try a lower bound with rare common shifts mimicking correlated variance profiles. Check the identity projection first. |
| [Direction of variance error](profile.md) | Sharp ratio $3+2\sqrt2$ for underestimation in expectation. Beyond it, cancellation and reversed inequalities both occur. | Optimize the variance discrepancy at a fixed off-diagonal mass fraction. At the critical ratio the current lower bound has quadratic order in this fraction. Is repeated block centering extremal? |
| Deterministic parallel analysis | Separate starting point. The sign-flip calculations do not apply directly. | Review correlated measurement blocks, replicate observations and the effect of estimating the noise spectrum before deflation. Look for an explicit failure or a provable correction. |
| Other random matrix problems | No restriction to parallel analysis. | Check recent questions about spectral edges after variance normalization, small factors hidden by strong ones and stable selection under missingness. Track existing solutions before pursuing a claim. |

## Sessions

* [30 December 2026](research/log/2026-12-30.md) · Rare violations, sharp sign-flip bounds, integer witness, parallel paths, centering, minimax estimation after projection, joint residual calibration, a sharp variance ratio and local power against shared factors.

## Research record

Use dated entries with time and zone. State the question, primary sources, attempted approaches, decisions, failures, evidence, uncertainty and next test. Keep mathematical validity, experimental evidence and priority separate. Record corrections alongside superseded claims and link published work by verified revision. Keep inputs synthetic or explicitly public and reproducible.
