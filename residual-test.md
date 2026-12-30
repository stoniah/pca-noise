# Sign-flip PCA after fitting many nuisance effects

**Research draft · 30 December 2026**

[Variance estimator and minimax proof](overlap.md) · [Several columns](multi.md) · [Variance ratio](profile.md) · [Code](overlap.py) · [Simulation](simulate_overlap.py)

Demean two independent Gaussian noise columns **within pairs of rows**, then apply ordinary entrywise sign flips to the residuals. The nominal 5% exhaustive test keeps a component about **16.58%** of the time in the large-sample limit. Centering happens just once. The cause here is the number of fitted means growing with the sample size. The [fixed-column centering result](centering.md) with one global mean per column is consistent with this example.

We give an asymptotic formula for the unadjusted test and two calibrated alternatives. The main statistical ingredient is estimating the variance of a residual inner product. The formulas concern **two columns**, the first component and zero additive margin.

## 1. Why the reference distribution changes

Use the [residual model](overlap.md) with known orthogonal projection $P$ of rank $r\to\infty$ in $n$ dimensions. Observe $y=Px$, $z=Pw$ from independent mean-zero entries with variances $v_i,u_i\in[1/2,3/2]$ and fourth moments at most 7. Both $n$ and the fitted dimension $n-r$ may grow arbitrarily with $r$. Put $A=P\circ P$ and let $T=y^\top z$.

Sign flips leave both column lengths unchanged. For the two-column Gram matrix the largest eigenvalue is a strictly increasing function of $|T|$ at fixed diagonal. The entrywise flip comparison in [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) therefore reduces exactly to comparing $|T|$ with $|\sum_i\epsilon_i y_i z_i|$, with fresh independent fair signs $\epsilon_i$. A weak exceedance includes equality.

The true variance of $T$ is $v^\top A u=r\theta$. The conditional sign-flip variance is $\sum_i y_i^2 z_i^2$, whose expectation is $v^\top A^2 u$. Here $A^2$ is ordinary matrix multiplication. Define

$$
\kappa_n=\frac{v^\top A^2 u}{v^\top A u}.
$$

**Proposition 1.** If $\kappa_n\to\kappa>0$, the unadjusted exhaustive tail converges in law to $2\bar\Phi(|Z|/\sqrt\kappa)$, where $Z$ is standard normal and $\bar\Phi=1-\Phi$. The limiting probability of rejecting at $0<\alpha<1$ is

$$
2\bar\Phi\left(\sqrt\kappa\,\Phi^{-1}(1-\alpha/2)\right).
$$

If $\kappa_n\to0$, the exhaustive tail tends to zero in probability, giving limiting rejection probability one.

For constant variances within each column,

$$
\kappa_n=\frac{\sum_i P_{ii}^2}{r}
=1-\frac{\sum_{i\ne j}P_{ij}^2}{r}.
$$

This lies in $[r/n,1]$. Thus calibration is equivalent in this homoskedastic case to the off-diagonal squared mass being $o(r)$. Removing $o(n)$ fitted directions suffices. Large fitted rank alone is inconclusive, since deleting coordinates by a diagonal projection gives $\kappa_n=1$. Demeaning within pairs makes every residual diagonal $1/2$, so $\kappa_n=1/2$.

## 2. A correction that works even for concentrated leverage

Take any deterministic orthonormal basis $U$ of the residual space, so $P=UU^\top$. Set $q_j=(U^\top y)_j(U^\top z)_j$. Then $T=\sum_{j=1}^r q_j$. Changing to this basis preserves the observed singular values but can change the reference distribution.

Compute the clipped estimate $\widehat\theta$ from [Theorem 1](overlap.md). Two p-values are

$$
p_{\rm N}=2\bar\Phi\left(\frac{|T|}{\sqrt{r\widehat\theta}}\right),
\qquad
p_{\rm F}=\Pr_\epsilon\left(
\frac{|\sum_{j=1}^r\epsilon_j q_j|}{\sqrt{\sum_j q_j^2}}
\ge\frac{|T|}{\sqrt{r\widehat\theta}}\right).
$$

Take $p_{\rm F}=1$ if the reference denominator vanishes. The second method rescales a **scalar** sign-flip comparison. It does not require the rescaled off-diagonal to be a Gram matrix entry. Neither p-value is asserted to be finite-sample exact.

**Proposition 2.** Uniformly over the stated model, every known rank-$r$ projection and every fixed choice of its basis, both p-values satisfy

$$
\sup_{0\le t\le1}|\Pr(p\le t)-t|
\ \le\ C \min(n/r^2,r^{-2/3})^{1/3}.
$$

This is an upper bound on calibration error. We do not claim its exponent is optimal. If $B$ independent reference draws are used for $p_{\rm F}$, count weak exceedances $H$ and use $(H+1)/(B+1)$. The same bound applies to the discrepancy from $\lfloor t(B+1)\rfloor/(B+1)$ for every $B\ge1$.

## 3. Proofs

**Observation.** Conditional on $x$, $T=y^\top w$ is a sum of independent centered variables with variance $Q=\sum_i u_i y_i^2$. It has mean conditional variance $\mathbb E Q=r\theta$ and $\operatorname{Var}Q\le 7u^\top A u=O(r)$ by the quadratic-form identity in the [estimator proof](overlap.md). For any row vector $l$, independence and the fourth-moment bound give $\mathbb E(l^\top x)^4\le C\|l\|^4$ by expanding. Hence

$$
\sum_i\mathbb E|y_i|^3\le C\sum_i P_{ii}^{3/2}\le Cr .
$$

On $Q\ge r\theta/2$, the conditional Berry–Esseen bound is at most $Cr^{-3/2}\sum_i|y_i|^3$. The omitted event has probability $O(1/r)$ by Chebyshev. Replacing the normal scale $\sqrt Q$ by $\sqrt{r\theta}$ adds $O(1/\sqrt r)$ in expected Kolmogorov distance. Indeed, normal CDFs are uniformly Lipschitz in log scale since $|t|\phi(t)$ is bounded, and $Q/(r\theta)$ has standard deviation $O(1/\sqrt r)$. It follows that

$$
\sup_t|\Pr(T/\sqrt{r\theta}\le t)-\Phi(t)|=O(r^{-1/2}).
$$

Consequently $p_0=2\bar\Phi(|T|/\sqrt{r\theta})$ has uniform CDF error $O(r^{-1/2})$, including possible atoms by taking one-sided limits.

**Reference.** For either $L=P$ or $L=U^\top$, let $b_i=(Lx)_i(Lw)_i$ and $S=\sum b_i^2$. In the second case these are the $q_i$. Write $\ell_i=(LL^\top)_{ii}\le1$ with $\sum_i\ell_i=r$. Both matrices have operator norm one. The covariance of the vector of squares $(Lx)^{\circ2}$ has operator norm at most 7 because

$$
\operatorname{Var}\left(x^\top L^\top\operatorname{diag}(t)Lx\right)
\le 7\|L^\top\operatorname{diag}(t)L\|_F^2\le7\|t\|^2 .
$$

It also has trace $O(r)$ by the fourth-moment bound on each row contribution. The mean vector has squared length $O(r)$ since each coordinate is at most $3\ell_i/2$. Apply the independent bilinear variance expansion from the estimator proof with identity kernel to the two vectors of squares. This gives $\operatorname{Var}S=O(r)$. Column independence also yields $\sum_i\mathbb E b_i^4\le C\sum_i\ell_i^4\le Cr$.

For $L=P$, $\mathbb E S=r\theta\kappa_n$. For $L=U^\top$, $\ell_i=1$ and $\mathbb E S\ge r/4$ regardless of leverage. Whenever $\mathbb E S\ge cr$ with fixed $c>0$, on $S\ge cr/2$ the conditional CDF error for $\sum_i\epsilon_i b_i/\sqrt S$ versus standard normal is bounded by

$$
C\frac{\sum_i|b_i|^3}{S^{3/2}}
\le C\frac{\sqrt{\sum_i b_i^4}}{S}.
$$

This is Berry–Esseen followed by Cauchy–Schwarz. The **mean squared** conditional CDF error is $O(1/r)$, including the omitted event by Chebyshev. Passing to two-sided tails costs at most a factor of two in absolute error.

**Unadjusted comparison.** For positive limiting $\kappa$, $S/(r\theta)\to\kappa$ in probability. Apply the last two normal approximations and Slutsky's theorem. For zero limiting $\kappa$, $S/(r\theta)\to0$ by Markov's inequality. The conditional probability of beating a nonzero observed $|T|$ is at most $S/T^2$, and the limiting observed normal has no mass at zero. This proves Proposition 1.

**Adjusted comparison.** Let $R=\min(n/r^2,r^{-2/3})$. By clipping, the normal-scale Lipschitz bound and Theorem 1, $\mathbb E|p_{\rm N}-p_0|^2\le CR$. The conditional reference bound in basis coordinates gives $\mathbb E|p_{\rm F}-p_{\rm N}|^2\le C/r\le CR$. For either adjusted tail, the probability of differing from $p_0$ by more than $R^{1/3}$ is at most $CR^{1/3}$. Comparing CDFs shifted by that amount proves Proposition 2. No independence between the estimate and $T$ is needed.

For the draw count, condition on the data. The binomial CDF $\Pr(\operatorname{Bin}(B,p_{\rm F})\le h)$ is decreasing in $p_{\rm F}$ with range in $[0,1]$. Replacing $p_{\rm F}$ by a uniform variable changes its expectation by at most the Kolmogorov bound, by integrating its level sets. The uniform mixture gives the discrete uniform law on $0,\ldots,B$. $\square$

## 4. Why rotating to a basis alone can fail

Take $r$ disjoint pairs, subtract each pair's mean and use the normalized difference on each pair as an initial basis. Let raw Gaussian variances be constant within each pair. With unit variance everywhere, the difference coordinates are independent standard normals. Ordinary flips in this basis are exactly valid under sign invariance. This is the geometry behind classical residual-space transformations such as the Huh–Jhun method discussed by [Winkler et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7573815/).

Now alternate variances $1.5,0.5$ across pairs in the first column. Use either the same order or the opposite order in the second. Rotate every two adjacent difference coordinates by the orthogonal sum-and-difference matrix with entries of magnitude $1/\sqrt2$. All rotated marginal variances become one. The true $\theta$ is $1.25$ in the matched case and $0.75$ in the opposed case, while the mean unadjusted basis reference variance per coordinate is one. The reference argument in Section 3 applies with ratios $0.8$ and $4/3$ respectively. It predicts excess rejection in one case and deficient rejection in the other. The ordinary original-row reference ratio is $1/2$ throughout.

At rank 256, [simulate_overlap.py](simulate_overlap.py) used 5,000 independent Gaussian trials per design, NumPy 2.2.5, seed 20261230 and the maximum of **19** sign flips. The table gives rejection counts. For these paired projections the normalized Hadamard matrix averages within each pair, so the estimate before clipping reduces exactly to the mean squared product of the original difference coordinates. The script checks this shortcut against the dense implementation.

| Pair variances | Raw residual flips | Unadjusted basis | Adjusted basis |
| --- | ---: | ---: | ---: |
| Constant | 805 | 267 | 267 |
| Matched, rotated | 752 | 368 | 242 |
| Opposed, rotated | 752 | 148 | 262 |

For a reference variance ratio $\kappa$, the limiting maximum-of-19 rate is $\mathbb E[(2\Phi(|Z|/\sqrt\kappa)-1)^{19}]$. [Numerical integration](check_overlap.py) gives 14.92% for the raw pair procedure, 7.51% and 2.70% for the two rotated cases, and 5% after calibration. The **16.58%** figure at the top uses the exhaustive tail. Simulated proportions have sampling error and finite-rank effects.

## Use and limits

For an example with 20 disjoint pairs, use the following from the repository root.

```python
import numpy as np
from overlap import ResidualOverlap

rng = np.random.default_rng(42)
U = np.repeat(np.eye(20), 2, axis=0) / np.sqrt(2)
U[1::2] *= -1
Y = U @ (U.T @ rng.normal(size=(40, 2)))
fit = ResidualOverlap(U)
print(fit.estimate(Y[:, 0], Y[:, 1]))
print(fit.pvalues(Y[:, 0], Y[:, 1], rng=rng, draws=999))
```

[overlap.py](overlap.py) accepts an orthonormal basis and projected columns. Its conservative comparison tolerance is for floating-point arithmetic. The theorems use exact inequalities. The proof assumes a fixed projection and basis independent of both noise columns, with a specific bounded-variance class. Unknown error dependence, adaptive projections and the spectral decision for more than two columns are outside this result. This note does not advocate applying entrywise flips directly to dependent residuals.
