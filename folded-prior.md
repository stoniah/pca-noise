# What the literature already gives for folded Gaussian testing

**Literature review and independent derivations · 31 December 2026**

[One factor](folded.md) · [Several factors](folded-factors.md) · [Higher-order comparison](folded-tv.md) · [Nearly singular negative equicorrelation](folded-negative.md)

**Question.** How much of the proposed total variation curve for a specified Gaussian factor model follows from results under other names? The pair experiment has a classical exact solution in the gamma literature. The latent mixture for several factors also has a direct precedent. Even the exceptional nearly singular example has a close counterpart in the probability literature on small signed sums. The main question for originality is the **uniform approximation of the whole magnitude likelihood** in growing dimension.

In this comparison each row has unit marginals and a specified correlation matrix $R$. Compare the magnitudes of $n$ independent rows against the same experiment at $R=I$. Attaching fresh independent signs to the magnitudes and stripping them off are probability kernels in opposite directions. Squaring instead of taking absolute values is an invertible change on the observed half-line. These observations lead to different search terms for the same experiment.

## 1. The classical pair calculation

Let $Y_i=X_i^2/2$. For a Gaussian pair of correlation $\rho$, the marginals are unit-rate gamma with shape $1/2$, and the joint Laplace transform is
$$
[(1+t_1)(1+t_2)-\rho^2t_1t_2]^{-1/2}.
$$
This is the equal-shape Kibble–Moran law. In [Dueck, Edelmann and Richards, §3.3, (3.10)–(3.11)](https://arxiv.org/pdf/1502.01413#page=8) the Lancaster coefficients reduce to $\lambda^j$ with $\lambda=\rho^2$, tracing the expansion to Sarmanov. Their statistic of interest is distance correlation. The likelihood series itself is exactly the one needed here.

Let $B_j$ denote the orthonormal Laguerre polynomial for that marginal. The signs cancel in $B_j(Y_1)B_j(Y_2)$ since $B_j(x^2/2)=(-1)^j\mathrm{He}_{2j}(x)/\sqrt{(2j)!}$. In particular $B_1(Y_i)=(1-X_i^2)/\sqrt2$. For $|\rho|<1$, writing $L$ for the pair likelihood and taking norms under independence gives
$$
L=\sum_{j\ge0}\rho^{2j}B_j(Y_1)B_j(Y_2),\quad
\mathbb E L^2=(1-\rho^4)^{-1},\quad
\|L-1-\rho^2 B_1(Y_1)B_1(Y_2)\|_2^2=\frac{\rho^8}{1-\rho^4}.
$$

**Direct corollary.** For any number of independent disjoint pairs, with correlations $\rho_i$ allowed to vary, put $D^2=\sum_i\rho_i^4$. At bounded $\sqrt n D$ the sum of the $n$ rows' pairwise log likelihoods has the Gaussian limit with mean $-h^2/2$ and variance $h^2$ under the null whenever $\sqrt n D\to h$. Indeed the sum of squared remainder norms is at most $nD^4/(1-D^2)=o(1)$ and the sum of the fourth moments of the leading terms is $O(nD^4)=o(1)$. Independence gives the quadratic expansion and the central limit theorem, including the degenerate case by variance. Integrating the positive part of one minus the likelihood gives $2\Phi(h/2)-1$. For $\sqrt nD\to\infty$ the sum of pair scores has alternative mean $nD^2$ and variance $O(nD^2)$ under either law by bounded marginal moments. Thus the leading curve holds here even with growing factor count. This deduction uses independent blocks. Reusing the same coordinate in many pairs destroys that independence.

The pair score, the $n^{-1/4}$ correlation scale, and the second moment in the [unknown-pair example](folded-factors.md#6-two-limits-on-interpretation) should be treated as consequences of earlier formulas. Mixing over the unknown location changes the testing problem.

## 2. A closer precedent for the factor model

For a general row the Laplace transform of $Y$ is $\det(I+R\,\mathrm{diag}(t))^{-1/2}$. Compare [Royen, (2.1)–(2.2)](https://arxiv.org/pdf/1604.06906#page=3) on the Krishnamoorthy–Parthasarathy family. If $X_i=b_i^\top F+\sqrt{d_i}e_i$ with $d_i>0$, then given $F$,
$$
\frac{2Y_i}{d_i}\ \sim\ \chi^2_1\!\left(\frac{b_i^\top FF^\top b_i}{d_i}\right)
$$
independently. The mixing matrix $FF^\top$ has one Wishart degree of freedom. This is the one-degree version of the mixture in [Royen (1995), Theorem 3.1, Corollary 1a, (3.3)](https://www3.stat.sinica.edu.tw/statistica/oldpdf/A5n123.pdf#page=9). The direct conditioning proof includes singular $FF^\top$. When $d_i=0$ the conditional observation is deterministic and dividing by $d_i$ would be invalid.

There is an important difference in terminology. [Dickhaus and Royen, Definition 6.1](https://www.wias-berlin.de/preprint/1913/wias_preprints_1913.pdf#page=16) allow a purely imaginary column in the algebraic factorization $R=D+AA^\top$. Thus negative equicorrelation can be called one-factorial. A real independent Gaussian factor in [our theorem](folded-factors.md#1-statement) gives a positive semidefinite update. With all pair correlations strictly negative, any such Gram update has rank at least $p-1$. Indeed a real linear dependence with coefficients of both signs is impossible. Moving the negative coefficients to the other side would give equal vectors with strictly negative inner product. A nullspace of dimension at least two contains a nonzero vector with zero coordinate sum, which has both signs. The terminology therefore does not extend the fixed-factor proof to the [negative example](folded-negative.md).

The mixture gives a representation. The analytic difficulty in the draft is passing to a dimension-uniform likelihood bound. With one factor and all $a_i=2/p$ the largest eigenvalue is $3-2/p$ and $D=O(1/p)$. Each signed Gaussian component has positive weight. Its own squared likelihood has infinite integral against the null for $p>2$ because the eigenvalue exceeds two. An untruncated tensor-product second-moment proof would fail on this local family. The parts to scrutinize are the exceptional coordinates, conditional truncation, control of all Hermite orders and the transfer of both directions of contiguity. A fixed-dimensional approximation alone gives no error bound along these sequences.

## 3. Other neighboring questions

| Source | Close point | Difference from the proposed comparison |
| --- | --- | --- |
| [Multivariate folded normal estimation, §3](https://www.mdpi.com/2227-7390/11/23/4860) and [rfnorm](https://github.com/yfyang86/rfnorm/tree/0b1a5a6eea78bab1d7ad36e33a06a9a6e38255e0) | Likelihood for absolute Gaussian data | Estimation of the Gaussian parameters. Our null and alternative specify their marginal variances. |
| [Hong, Sheng and Dobriban](https://arxiv.org/pdf/2012.02985#page=1) and [FlipPA.jl](https://github.com/dahong67/FlipPA.jl/blob/148ed86e06fd2eab4e129f0a98364b93d7015b31/src/FlipPA.jl#L89-L92) | The same fresh entrywise signs | Singular-value calibration also sees the original observed matrix. Here only the randomized output is observed. |
| [Feldman, Theorem 2.1](https://arxiv.org/pdf/2311.02040#page=6) and [Sparse PCA in the critical regime](https://arxiv.org/pdf/2412.21038#page=1) | Nonlinear observations and a square-root sparsity scale | Spectral behavior or recovery of an unknown direction differs from optimal testing of one given magnitude law. |
| [Choo, Han and Lee](https://arxiv.org/pdf/2612.27413#page=1) | Weak detection with entrywise and spectral statistics | Their spiked matrix experiment includes a prior on the spike. The question here fixes $R$ before observing the magnitudes. |
| [Dong, Roth and Su, §3.2](https://arxiv.org/pdf/1905.02383#page=17) | Gaussian limits for repeated testing experiments | Their Theorem 3.4 uses symmetric trade-off functions. The folded likelihood proof derives its own moment hypotheses and does not assume this symmetry. |

For a negative spike the most informative comparisons were [Perry et al., Proposition 5.11](https://arxiv.org/pdf/1807.00891#page=28) on overlaps of hidden directions and [Borgs et al., Theorem 2.2](https://arxiv.org/pdf/cond-mat/0501760#page=4) on a Poisson limit for small signed sums. The [companion calculation](folded-negative.md) separates the fixed-row corollary of the latter from the proposed growing-row result. Reusing a hidden direction across samples gives a different likelihood from refreshing it in every row.

## 4. What to claim and what to check

Searches covered folded normals, absolute and squared Gaussians, gamma correlations, Lancaster and Hermite expansions, multivariate chi squares, factorial correlation matrices, magnitude-only data, transformed spikes, negative Wishart spikes and planted Gaussian discrepancies. The comparison followed references from the gamma expansion and from the local Poisson argument and inspected public estimation and sign-flip implementations. It does not exhaust later citations, non-English sources or unpublished code.

Keep the fixed-factor theorem framed around its uniform remainder with unequal and pure loadings, the higher-order note around the signed correction **to distance from independence**, and the negative example around the product likelihood at a moving smallest eigenvalue. The determinant already contains signed triangle products, and the Gaussian testing curve itself is standard. These are distinctions in scope, with no priority claim. An independent audit of [the remainder in the higher-order comparison](folded-tv.md) and of the new collision calculation remains necessary.
