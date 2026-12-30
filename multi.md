# Calibrating the first residual principal component

**Research draft · 30 December 2026**

[Projection inequality](profile.md) · [Variance estimator](overlap.md) · [Two columns](residual-test.md) · [Code](multi.py) · [Simulations](simulate_multi.py)

For power against a factor, see the [separate detection rule](power.md). The [concentrated example](cap.md) explains why a successful null fit can still lead to low power.

Suppose several noise columns were regressed on the same design. Can we run sign-flip parallel analysis on the residual matrix? For a fixed number of columns the answer depends on how much squared mass the residual projection has away from its diagonal. For moderate variance ratios we get an exact asymptotic criterion, including the direction of error. For arbitrary projections we give a correction using only the design and residuals.

The challenge is that the diagonal of the Gram matrix can have non-Gaussian fluctuations. It is also shared by the observation and every sign-flipped copy. Our reference **keeps those observed diagonal entries** and adjusts only the cross products. The proof covers exact energy ties, gaps of order the fluctuation scale, and a single dominant column.

## 1. Model and results

Let $m\ge2$ be fixed. Take a known deterministic orthogonal projection $P=UU^\top$ in $n$ dimensions with $U^\top U=I_r$ and $r\to\infty$. Observe $Y=PX$. All raw entries are independent, centered, with variances $v_{ij}\in[a,b]$ and fourth moments at most $M$, for fixed $0<a\le b<\infty$ and $M<\infty$. Laws can vary with the design. Deterministic means annihilated by $P$ are harmless. Write $x_j,v_j$ for columns of $X$ and of the variance matrix. Put

$$
G=Y^\top Y,\quad A=P\circ P,\quad h_i=P_{ii},\qquad
\theta_{jk}=v_j^\top A v_k/r,\quad
\psi_{jk}=v_j^\top A^2 v_k/r,\qquad
\gamma=\frac{\sum_{i\ne l}P_{il}^2}{r}=1-\frac{\sum_i h_i^2}{r}.
$$

Each p-value is the conditional probability of a weak exceedance of $\lambda_{\max}(G)$ by a reference's largest eigenvalue. This is the first component comparison with no additive margin. For a Gram matrix it is equivalent to using the leading singular value of the underlying data.

**Theorem 1 (ordinary flips).** Use the Gram matrix of $R\circ Y$ with independent fair signs on the original residual entries. Assume $b/a\le 3+2\sqrt2$. Then the exhaustive p-value tends in distribution to uniform on $[0,1]$ **if and only if** $\gamma\to0$. More precisely, for each fixed $0<\alpha<1$,

* if $\gamma\to0$, rejection probability tends to $\alpha$,
* if $\liminf\gamma>0$, its limit inferior is strictly greater than $\alpha$,
* if $\gamma\to1$, it tends to one.

The first and third statements hold for all fixed ratios. Above the threshold, the [opposed variance construction](profile.md) gives both exact cancellation and reversal with two Gaussian columns. Thus the necessity of $\gamma\to0$ and the strict excess can both fail. For constant variance within each column the same criterion holds without a ratio restriction since $\psi_{jk}=(1-\gamma)\theta_{jk}$. Deleting rows has $\gamma=0$, global centering has $\gamma=1/n$, and subtracting a mean within each pair has $\gamma=1/2$.

**Theorem 2 (adjusted references).** For every projection and every fixed choice of basis independent of the noise, both references below give asymptotically uniform p-values. Here the variance ratio can be arbitrary. It suffices that each $\widehat\theta_{jk}-\theta_{jk}\to0$ in probability with nonnegative estimates. For a concrete uniform construction use the clipped [residual estimator](overlap.md) on every pair. That proof and [implementation](overlap.py) use $a=1/2,b=3/2,M=7$. For other fixed bounds the same upper-bound proof changes the moment constants and clips to $[a^2,b^2]$. Only the upper bound is needed here.

Keep the diagonal of $G$. For each $j<k$, use the following symmetric off-diagonals.

1. **Gaussian.** Use $\sqrt{r\widehat\theta_{jk}}\,Z_{jk}$ with independent standard normals.
2. **Adjusted signs.** Let $T=U^\top Y$, $q_{i,jk}=T_{ij}T_{ik}$ and $S_{jk}=\sum_i q_{i,jk}^2$. With one independent fair sign per cell of $T$, use
   $$
   \sqrt{r\widehat\theta_{jk}}\ \frac{\sum_i R_{ij}R_{ik} q_{i,jk}}{\sqrt{S_{jk}}}.
   $$
   Set the entry to zero for $S_{jk}=0$. All pairs use the same sign matrix within a copy.

These are symmetric reference matrices. They can be indefinite in finite samples, so use their largest **eigenvalue**. They are positive definite with probability tending to one because diagonal entries are at least $ar+O_p(\sqrt r)$ and all off-diagonals are $O_p(\sqrt r)$. The zero-denominator convention for a single edge is immaterial asymptotically. The [two-column scalar rule](residual-test.md) instead assigns p-value one when its only denominator vanishes.

In every calibrated case the count $H$ of exceedances among $B$ independent draws tends to discrete uniform on $0,\ldots,B$ for fixed $B$. Use $(H+1)/(B+1)$, giving limiting rejection $\lfloor\alpha(B+1)\rfloor/(B+1)$. For $B\to\infty$ this tends to $\alpha$. The conclusions allow arbitrary sequences of dimensions $n\ge r$ and deterministic designs. In particular with the uniform estimator, calibration error vanishes uniformly for fixed $m,a,b,M$ by the subsequence criterion. We give no rate here for $m>2$.

## 2. Decoupling the observed cross products

Write $d_j=\sum_i h_i v_{ij}$, $D_j=(G_{jj}-d_j)/\sqrt r$, $W_{jk}=G_{jk}/\sqrt r$ for $j<k$. The vector $D$ is tight. Indeed a quadratic form in independent centered entries has variance bounded by a constant times the squared Frobenius norm of its symmetric matrix, by expanding and grouping equal indices. Here $\|P\|_F^2=r$. Likewise $\operatorname{Var} W_{jk}=\theta_{jk}\in[a^2,b^2]$.

**Lemma.** For fixed real coefficients $c_j,f_{jk}$,

$$
\mathbb E \exp\big(\mathrm i c^\top D+\mathrm i\textstyle\sum_{j<k} f_{jk}W_{jk}\big)
=
\mathbb E \exp(\mathrm i c^\top D)
\exp\big(-\tfrac12\textstyle\sum_{j<k} f_{jk}^2\theta_{jk}\big)
+O(r^{-1/4}).
$$

Thus on every subsequence where $D$ and the variances converge in law and value respectively, the limiting Gaussian cross products are mutually independent and independent of the limiting diagonal. The displayed error is for fixed frequencies. It is not a bound on the error in rejection probability.

**Proof.** Extend $f$ symmetrically with diagonal zero. For $0\le t\le1$ let $H=c^\top D+t\sum_{j<k} f_{jk}W_{jk}$ and $F(t)=\mathbb E e^{\mathrm iH}$. For a fixed pair $j<k$ expand in a single coordinate $x=X_{ij}$ of column $j$. Write

$$
B_i=(Px_k)_i,\quad
L_i=2c_j\sum_{l\ne i}P_{il}X_{lj}
+t\sum_{s\ne j} f_{js}(Px_s)_i,\qquad
H=H^{(i)}+(xL_i+c_j h_i x^2)/\sqrt r .
$$

The three variables $B_i,L_i,H^{(i)}$ are jointly independent of $x$. Both $B_i,L_i$ have fourth norm $O(\sqrt{h_i})$ by independence, bounded fourth moments and $\sum_l P_{il}^2=h_i$. Since $W_{jk}=\sum_i X_{ij}B_i/\sqrt r$, expansion to first order yields, with $\mu_{ij}=\mathbb E X_{ij}^3$,

$$
\mathbb E[W_{jk}e^{\mathrm iH}]
=\frac{\mathrm i}{r}\sum_i\mathbb E\big[B_i(v_{ij} L_i+c_j h_i\mu_{ij}) e^{\mathrm iH^{(i)}}\big]
+O(r^{-1/4}).
$$

The constant term vanishes. Use $|e^{\mathrm iz}-1-\mathrm iz|\le C|z|^{3/2}$ so the largest power of $|x|$ required is four. The summed remainder is bounded by

$$
C r^{-5/4}\sum_i\mathbb E |B_i|(|L_i|^{3/2}+h_i^{3/2})
\le C r^{-5/4}\sum_i h_i^{5/4}\le C r^{-1/4}.
$$

Replacing $H^{(i)}$ by $H$ in the main term costs at most $C r^{-3/2}\sum_i h_i^{3/2}=O(r^{-1/2})$ by the first-order Lipschitz bound and Hölder.

The random coefficient $r^{-1}\sum_i B_i(v_{ij}L_i+c_j h_i\mu_{ij})$ has mean $t f_{jk}\theta_{jk}$ and variance $O(1/r)$. To see this, put $V_j=\operatorname{diag}(v_j)$. Before division by $r$ the terms involving column $s\ne j$ are multiples of $x_k^\top P V_j P x_s$. The forms have mean zero except at $s=k$, where the mean is $r\theta_{jk}$. The term involving column $j$ uses $P V_j(P-\operatorname{diag}(h))$ in a centered bilinear form. Both matrices have Frobenius norm $O(\sqrt r)$ by bounded operator norms and $\|P\|_F=\sqrt r$. The quadratic variance bound and its independent bilinear counterpart give variances $O(r)$. Finally the skew term uses a deterministic vector with squared norm at most $C\sum_i h_i^2\le Cr$ against $Px_k$. Summing finitely many terms preserves this order.

Replace the coefficient by its mean using Cauchy–Schwarz. Differentiate under the expectation, valid by finite first moments. Uniformly for $t\in[0,1]$,

$$
F'(t)=-t\big(\textstyle\sum_{j<k} f_{jk}^2\theta_{jk}\big)F(t)+O(r^{-1/4}).
$$

Integrating gives the claim. $\square$

For example, even with $P=I$, add $r^{1/4}$ times an independent centered Bernoulli of probability $1/r$ to each fair sign. The diagonal fluctuation tends to a centered Poisson of mean parameter one. The cross term between signs and jumps has variance $O(r^{-1/2})$ after normalization, while the centered sum of squared jumps is $(1-2/r)$ times the centered jump count. This explains why assuming a joint Gaussian limit for the full Gram matrix would lose admissible cases.

## 3. Reference limits

Pass to subsequences so all $\theta,\psi,\gamma$ have limits, $D$ converges in law, and take any fixed number of independent references. In units of $\sqrt r$ their off-diagonals converge to centered independent Gaussians of variances given by the limits of $\psi$ for raw flips and $\theta$ for both corrected methods. This includes independence across copies and from the observed $(D,W)$ in the limit. The diagonal remains common.

For the Gaussian reference this follows from consistency. For signs take $L=P$ or $U^\top$ and $z_{i,jk}=(Lx_j)_i(Lx_k)_i$. The [square covariance calculation in Section 3](residual-test.md) gives
$\operatorname{Var}(\sum_i z_{i,jk}^2)=O(r)$ and $\sum_i\mathbb E z_{i,jk}^4=O(r)$. The mean sum of squares is $r\psi_{jk}$ in the first case and at least $ra^2$ in the second. Reference row contributions are conditionally independent and centered. Distinct sign pairs are uncorrelated even when they share one index. For every fixed linear combination of off-diagonals the sum of conditional fourth moments after normalization is $O_p(1/r)$, since the adjusted denominators are bounded below by a constant times $\sqrt r$ with high probability. The conditional Lyapunov theorem gives characteristic function convergence in probability to the deterministic Gaussian limit. One can extract almost sure subsequences for the conditional variance and fourth-moment conditions. Zero limiting variance requires only Chebyshev. Boundedness then gives convergence in mean, proving joint independence from observed limits by conditioning.

## 4. Ranking the copies

Apply the [two gap regimes in the centering proof](centering.md) with $r$ in place of sample size. Relabel along a further subsequence so $g_j=(d_1-d_j)/\sqrt r$ are nondecreasing from zero and converge in $[0,\infty]$. Subtract $d_1 I$ and divide by $\sqrt r$ for every copy. Let $J$ be the indices with finite limiting gaps.

* For $|J|\ge2$, the limiting score is the largest eigenvalue on $J$ with diagonal $D_j^\infty-g_j^\infty$ and the corresponding Gaussian off-diagonals. The complement tends to minus infinity in largest eigenvalue, so its Schur correction is $o_p(1)$.
* For $J=\{1\}$, subtract the shared $D_1$ from the scaled top eigenvalue and multiply by $g_2$. The limiting score is $\sum_{j>1}\lim(g_2/g_j) W_{1j}^2$ with the respective limiting off-diagonals in each copy. Take a further subsequence for the ratios. The resolvent of the trailing block differs from the inverse gap diagonal by $O_p(g_2^{-2})$ since the remaining fluctuations and scaled top eigenvalue are tight. The coefficient at $j=2$ is one.

Whenever the limiting edge variances are positive the scores are continuous in distribution given the limiting diagonal. For the block case, at any fixed candidate eigenvalue the determinant is a nonzero polynomial in a vector with a density. Its top degree term is nonzero by testing the zero-diagonal matrix with all off-diagonals one. For the separated case use the nonzero weighted square.

In a calibrated comparison these limits are identically distributed and independent given the diagonal. For $k$ copies, the probability all beat the observation is the $k$th moment of the conditional tail. It tends to $1/(k+1)$ by exchangeability and absence of ties. These moments characterize uniformity. The same rank argument handles fixed draw counts, and conditional binomial variance handles growing counts. This proves Theorem 2 and the calibrated part of Theorem 1 since $|\theta_{jk}-\psi_{jk}|\le 3b^2\gamma$ by the [projection inequality](profile.md).

## 5. Direction of error for ordinary flips

Suppose $\gamma$ has positive limit. At or below the ratio threshold the [lower bound](profile.md) gives a strictly positive limiting variance loss on **every** edge, using $\sum h_i(1-h_i)^2\ge r\gamma^2$ at the endpoint. If $\gamma\to1$, $\psi_{jk}\le b^2(1-\gamma)\to0$. Every reference score collapses to the maximum limiting diagonal in the block case or zero in the separated case. The observation strictly exceeds this almost surely, by a two-by-two principal submatrix or a positive weighted square. Even the expected exhaustive tail then tends to zero.

Otherwise along a subsequence with limiting $\gamma\in(0,1)$, all reference variances have positive limits since $\psi_{jk}\ge a^2(1-\gamma)$. In the separated case the reference weighted sum has strictly smaller upper tails at every positive threshold, by coupling with the same standard normals.

**Block comparison.** For a fixed diagonal and independent centered Gaussian edges with positive variances, increasing a single edge variance strictly increases the upper tail of the top eigenvalue at every threshold $z$ above the maximum diagonal. Condition on the principal submatrix $K$ omitting one endpoint $i$. If $\lambda_{\max}(K)\ge z$ the event of staying strictly below $z$ is impossible. Otherwise that event is exactly

$$
w^\top(zI-K)^{-1} w < z-D_{ii}^*,
$$

where $D_{ii}^*$ is the fixed diagonal entry and $w$ contains the incident edges. With $M=(zI-K)^{-1}$ and $V$ the diagonal covariance of $w$, the left side has the law of a sum of independent standard normal squares weighted by the eigenvalues of $M^{1/2} V M^{1/2}$. These weights increase weakly under the variance change and at least one increases strictly by the trace. The probability below any positive bound strictly decreases by coupling the squares and using their full support. The eligible $K$ have positive probability since all their edges can be small. Iterate over edges. This argument avoids assuming pointwise monotonicity of the top eigenvalue in an individual signed entry.

In both regimes conditional score CDFs increase strictly from zero to one on the interior of their common support. For the block this follows from full support of the Gaussian edges and continuity of the eigenvalue along a path from zero edges to a single arbitrarily large edge. Let $F_*$ be the limiting reference CDF given the diagonal, $V_0$ the observed limiting score. The exhaustive tail converges in law along this subsequence to $1-F_*(V_0)$ by the same moment argument. This variable has no atoms and its probability of falling below each $\alpha\in(0,1)$ is strictly greater than $\alpha$, by the strict comparison at the reference quantile. Extracting from any subsequence approaching the limit inferior proves the asserted strict excess when $\liminf\gamma>0$. Any failure of $\gamma\to0$ contains such a subsequence. $\square$

## 6. Numerical checks and scope

[simulate_multi.py](simulate_multi.py) uses 3,000 independent trials per design, four columns, 192 pairs of rows, within-pair demeaning, and a test that beats the maximum of **19** references. Counts below are rejections at nominal 5%. The residual basis rotates adjacent normalized pair differences by sums and differences divided by $\sqrt2$. For this projection the fitted variance before clipping is the mean squared product in the original difference coordinates, checked against the dense fit.

| Noise | Raw flips | Rotated flips | Adjusted signs | Gaussian |
| --- | ---: | ---: | ---: | ---: |
| Matched Gaussian profiles | 779 | 282 | 137 | 156 |
| Skew noise with separated leading energy | 617 | 137 | 138 | 141 |
| Skew noise with rare jumps | 748 | 148 | 143 | 162 |

Gaussian variances alternate by pair between 0.5 and 1.5 in every column. The skew designs start with independent $(3B-1)/\sqrt2$, $B$ Bernoulli of probability $1/3$, on the first row of each pair and fair signs on the second. The separated design scales the two rows to column variances $(1.5,1,0.75,0.5)$. The jump design adds the independent centered jump of Section 2 to each first row. Simulations have sampling and finite-rank error. At 5% the binomial standard deviation is about 12 counts. Seed 20261230, NumPy 2.2.5. The script also compares all 64 sign draws for a dense rank-two design to a separate relative-sign enumeration.

For a small example with a fixed basis and the default variance class use

```python
import numpy as np
from multi import ResidualOverlap, pvalue

rng = np.random.default_rng(42)
U = np.linalg.qr(rng.normal(size=(80, 40)))[0]
Y = U @ (U.T @ rng.normal(size=(80, 4)))
fit = ResidualOverlap(U)
for method in ("signs", "gaussian"):
    print(pvalue(fit, Y, rng=rng, draws=999, reference=method))
```

The estimator uses dense matrices. The code counts numerical near-ties conservatively. All theoretical comparisons use exact weak inequalities. The theorems concern null calibration averaged over data. They do not prove validity conditional on realized magnitudes, power against factors, validity for growing column count or validity under adaptive regression.

[Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) motivate the sign-flip comparison. Their upper-edge consistency result uses a margin. [Wang, Su and Yao](https://arxiv.org/abs/1402.6064) give joint Gaussian limit theory for sesquilinear forms and spiked models. Our calculation needs only the off-diagonal Gaussian limit and keeps a potentially non-Gaussian diagonal. See the [literature record](research/log/2026-12-30.md) for related methods and the limits of the search.
