# When centering changes the sign-flip PCA test

[Project](README.md) · [Limit calculator](calibration.py) · [Simulation](simulate_centering.py) · [Search and checks](research/log/2026-12-30.md)

**Research draft · 30 December 2026.** The first decision of sign-flip parallel analysis can be asymptotically calibrated even for asymmetric noise. One extra centering step can also make the decision reject almost surely under Gaussian noise. This note gives a fixed-dimensional result and a two-column example.

## What gets centered?

Rows are observations. Let $P=I-\mathbf{1}\mathbf{1}^\top/n$ subtract each column mean, $Y=PX$, and $R$ be a matrix of fresh independent fair signs. We compare the largest singular value of $Y$ with that of a reference. There is no column scaling or additive margin.

| Procedure | Reference | Under the assumptions below |
| --- | --- | --- |
| Center once | $R\circ Y$ | Calibrated asymptotically |
| Center twice | $P(R\circ Y)$ | Can be severely anti-conservative |
| Center twice and restore lengths | $P(R\circ Y)$ with columns rescaled to their lengths in $Y$ | Calibrated asymptotically |
| Flip raw data, then center | $P(R\circ X)$ | Ordinary group test for sign-invariant raw data with no unknown offsets |

The last procedure is a different experiment. Under raw sign invariance it applies the same statistic $Z\mapsto\sigma_1(PZ)$ to every member of the raw sign orbit. Nonzero column offsets can invalidate that invariance. The second procedure can arise by passing already centered data through a PCA routine that centers internally on each call.

[Hong, Sheng and Dobriban, Algorithm 1](https://arxiv.org/pdf/2012.02985#page=5) and the [Julia implementation inspected](https://github.com/dahong67/FlipPA.jl/blob/148ed86e06fd2eab4e129f0a98364b93d7015b31/src/FlipPA.jl) compare singular values directly on the input and on its entrywise flips. With centered input this is the first row. The failure in the second row concerns an added preprocessing step.

For each procedure let $p_n$ be the exhaustive probability, conditional on the data, that the reference norm is **at least** the observed norm. The null decision rejects at $p_n\le\alpha$. Equivalently compare top eigenvalues of the unscaled Gram matrices. For $B$ independent reference draws with replacement, let $H$ count weak exceedances. The finite-draw value is $(1+H)/(1+B)$.

## 1. Centering once

**Theorem A.** Fix the number of columns $m\ge2$ and let $n\to\infty$. Suppose the noise entries $X_{ij}$ are independent with mean zero, variances $v_{ij}$, and uniformly bounded fourth moments. Their laws may change with $n$. Assume every pair of columns has asymptotically positive variance overlap,

$$
\liminf_n \frac1n\sum_{i=1}^{n} v_{ij}v_{ik}>0\qquad (j<k).
$$

For the uncentered comparison $X$ versus $R\circ X$, and for centering once, $p_n$ converges in law to uniform on $[0,1]$. Consequently the rejection probability at fixed level $\alpha$ tends to $\alpha$. For fixed $B$, $H$ converges to uniform on $\lbrace0,\ldots,B\rbrace$. The plus-one value gives a limiting rejection probability of $\lfloor\alpha(B+1)\rfloor/(B+1)$. For any deterministic $B_n\to\infty$ the limit is $\alpha$.

The result includes ties, local differences and arbitrarily large gaps between the expected column energies. Centering once also removes arbitrary deterministic column offsets before the comparison. The conclusion averages over noise. It need not hold conditionally on the realized absolute entries.

### Proof

**Joint replicas.** Fix any positive integer $k$ and take $k$ independent reference sign matrices. Index the observed data by $s=0$, with all signs $+1$. Work first with raw noise. Set

$$
d_j=\sum_i v_{ij},\quad
D_j=n^{-1/2}\sum_i(X_{ij}^2-v_{ij}),\quad
W^s_{j\ell}=n^{-1/2}\sum_i R^s_{ij}R^s_{i\ell}X_{ij}X_{i\ell}\quad(j<\ell).
$$

Extend $W^s$ symmetrically with diagonal zero. The Gram matrix for copy $s$ is $\operatorname{diag}(d)+\sqrt n(\operatorname{diag}(D)+W^s)$. The diagonal is identical for all copies.

The vector $D$ is tight by its bounded second moment. Pass to a subsequence on which $D$ converges in distribution and all variance overlaps converge. Every original subsequence has such a refinement. The off-diagonal entries jointly converge to independent centered Gaussians of the corresponding overlap variances, across both pairs and replicas. Indeed, row summands are independent, their cross-covariances vanish by centering or independent signs, and each unscaled product has bounded fourth moment by independence of the two entries. Lyapunov's theorem applies to each nonzero linear combination.

**Independence of the limiting diagonal.** A fourth-moment bound need not make $D$ Gaussian for triangular arrays. Here is a direct factorization. For any fixed linear combinations of $D$ and all $W^s$, let $U_i,V_i$ denote their respective row contributions, including $n^{-1/2}$. Both have zero mean, $\mathbb E U_i V_i=0$, $\|U_i\|_2=O(n^{-1/2})$, and $\|V_i\|_4=O(n^{-1/2})$. The covariance identity follows because each product has a centered factor distinct from the squared coordinate.

Expand the product of $e^{\mathrm i U_i}-1$ and $e^{\mathrm i V_i}-1$. The linear cross term vanishes in expectation. The remainder is bounded in absolute expectation by a constant times

$$
\mathbb E\big[|U_i|^{3/2}|V_i|+|U_i||V_i|^2\big]=O(n^{-5/4}).
$$

Use $|e^{\mathrm i x}-1|\le |x|$ and $|e^{\mathrm i x}-1-\mathrm i x|\le C\min(|x|,x^2)$, followed by Hölder. The product of the individual expectations of the increments is $O(n^{-2})$. Telescoping the products of the row characteristic functions therefore costs $O(n^{-1/4})$. This proves independence of the Gaussian limits from the limiting diagonal.

**Centering once.** Replacing $X$ by $PX$ changes $D_j$ by $-\sqrt n\,\bar X_j^2=o_p(1)$ in every copy. The observed off-diagonal changes by $-\sqrt n\,\bar X_j\bar X_\ell=o_p(1)$. In each flipped copy the cross terms are sample means of order $O_p(n^{-1/2})$ times tight sums $n^{-1/2}\sum_i R^s_{ij}R^s_{i\ell}X_{ij}$ or their analogues. The remaining product of means multiplies a tight normalized sum of signs. Thus the same joint limits apply. The corrected diagonal remains common **exactly**, which matters below.

**Which scale resolves the ordering?** Subtract $\max_j d_j$ times the identity and divide the Gram matrices by $\sqrt n$. Write $g_j=(\max_\ell d_\ell-d_j)/\sqrt n$. Refine the subsequence so $0=g_1\le g_2\le\cdots\le g_m$ after one fixed relabeling and every gap has a limit in $[0,\infty]$. Let $J$ be the indices with finite limits. Below $D,W^s$ include any centering corrections.

*If $|J|\ge2$*, the top eigenvalues converge jointly to those of the limiting principal blocks on $J$. To see this, the omitted block has largest eigenvalue tending to $-\infty$ in probability while the cross block is tight. The top eigenvalue stays tight by the diagonal lower bound and the operator-norm upper bound. Eliminating the omitted block by the Schur complement changes the retained block by $o_p(1)$. Interlacing gives the reverse bound. Given the limiting diagonal, these top eigenvalues are independent, identically distributed and continuous. For any fixed target value the determinant at that value is a nonzero polynomial in the Gaussian off-diagonals. Its highest-degree part is nonzero since the zero-diagonal matrix with all off-diagonals one is invertible in dimension at least two. The Gaussian vector has a density.

*If $|J|=1$*, the first-order limits all equal the same diagonal entry. Ranking those limits would give the wrong answer. Let $\lambda_s$ be the top eigenvalue after the common subtraction and scaling, $w_s$ its matrix's first off-diagonal column below the first entry, and $K_s$ the trailing block. With probability tending to one the Schur complement gives

$$
g_2(\lambda_s-D_1)=
w_s^\top\, g_2(\lambda_s I-K_s)^{-1} w_s
=\sum_{j=2}^m (g_2/g_j)(W^s_{1j})^2+o_p(1).
$$

Indeed $K_s=-\operatorname{diag}(g_2,\ldots,g_m)+O_p(1)$ and $\lambda_s=O_p(1)$. The resolvent identity bounds the unscaled inverse error by $O_p(g_2^{-2})$. Refine again so all ratios have limits. The limiting independent weighted sums of Gaussian squares are continuous since the coefficient for $j=2$ is one and its overlap variance is positive. The transformation subtracts the same random $D_1$ from every score and rescales by the same positive factor, preserving their ranks.

**From ranks to p-values.** In both cases each of the $k+1$ copies has equal probability of being smallest in the limit, with no ties. Thus $\mathbb E[p_n^k]\to1/(k+1)$ by conditional independence of the references. The argument works along every subsequence and for every fixed $k$. These moments determine the uniform distribution on $[0,1]$. The fixed-$B$ conclusion follows by the same rank argument. For growing $B_n$, conditional binomial variance gives $H/B_n-p_n\to0$ in probability. $\square$

## 2. Centering each reference again

**Theorem B.** Suppose the two columns are independent samples from $N(0,a)$ and $N(0,b)$ with $a>b>0$. Center the data once and center the flipped references again. Put $r=a/b$ and let $W,Z,W_0$ be independent standard Gaussians. Then

$$
p_n\ \Longrightarrow\ q_r(W_0^2),\qquad
q_r(x)=\Pr\lbrace W^2-(r-1)Z^2\ge x\rbrace .
$$

At every $0<\alpha<1$ the limiting exhaustive rejection probability is strictly larger than $\alpha$. It equals one precisely when

$$
r\ \ge\ \csc^2(\pi\alpha/2).
$$

At 5% the threshold is about **162.45** in variance ratio. Even a ratio of ten gives a limiting rejection probability around **17.54%**. These are exhaustive limits. For finite $B$, the limiting count is instead a binomial mixture with success parameter $q_r(W_0^2)$.

**Proof.** Write $A,D$ for the squared lengths of the two centered columns, shared by every copy before the second centering. Let $C_s$ be their inner product after the signs, with $s=0$ denoting the observation. Then $(A-D)/n\to a-b$ and the $C_s/\sqrt n$ converge jointly to independent $\sqrt{ab}\,W_s$. For $s\ge1$ put $L_{sj}=n^{-1/2}\sum_i R^s_{ij}Y_{ij}$. These converge jointly to independent normals of variances $a,b$ and are independent of all limiting inner products. This follows by the ordinary multivariate CLT on the raw rows. The covariance of a signed linear term with a cross product vanishes, and substituting centered data changes the normalized linear sums by $o_p(1)$.

For the references, the second centering subtracts $L_s L_s^\top$ from the Gram matrix. Write $L_0=0$ for the observation. Subtract the common $A$ from each top eigenvalue. The two-by-two eigenvalue formula gives

$$
\lambda_{\max,s}-A
=-L_{s1}^2+\frac{C_s^2}{n(a-b)}+o_p(1).
$$

Indeed, for cross entry $c=C_s+O_p(1)$ and diagonal gap $g=n(a-b)+o_p(n)$, the increment over the leading diagonal is $2c^2/(g+\sqrt{g^2+4c^2})$ on the event $g>0$. Multiplication by $(a-b)/(ab)$ gives $W_0^2$ for the observation and $W_s^2-(r-1)Z_s^2$ for each reference in the limit. Taking moments as in Theorem A proves the claim.

The tail $q_r$ is continuous, strictly decreasing for $x\ge0$, and strictly below $\Pr(W^2\ge x)$ for every finite $x\ge0$. At zero the uniform angular measure of the Gaussian plane gives

$$
q_r(0)=\frac{2}{\pi}\arctan\frac1{\sqrt{r-1}}
=\frac{2}{\pi}\arcsin\frac1{\sqrt r}.
$$

Thus every positive observed square has tail below $q_r(0)$. Below that maximum the limiting rejection probability is $\Pr(W_0^2\ge q_r^{-1}(\alpha))$, strictly above $\alpha$. This also proves the threshold including equality. $\square$

## 3. The general gap criterion and a repair

**Theorem C.** Under Theorem A's assumptions, let $\Delta_n$ be the gap between the largest and second-largest **average** column variances, counting multiplicities. Centering twice has an asymptotically uniform exhaustive p-value if and only if $\Delta_n\to0$. Centering twice followed by restoring each reference column to its observed length gives asymptotic uniformity regardless of the gap. If a length vanishes, use any fixed fallback on that event for the given reference.

**Proof.** Order the columns as in Theorem A. In its notation $g_2=\sqrt n\,\Delta_n$. The second centering subtracts $L_sL_s^\top$ from each reference Gram matrix, with $L_{sj}=n^{-1/2}\sum_i R^s_{ij}Y_{ij}=O_p(1)$. On the first-order scale the resulting change is $O_p(n^{-1/2})$. If $\Delta_n\to0$ this still vanishes on the finer scale multiplied by $g_2$, by the operator-norm eigenvalue inequality. The no-tie limiting rank argument in Theorem A therefore still works.

Conversely, if the gaps do not tend to zero, take a subsequence with a fixed column order, $d_j/n\to a_j$, $\Delta_n\to\Delta=a_1-a_2>0$, and $n^{-1}\sum_i v_{i1}v_{ij}\to\gamma_j>0$ for $j>1$. Bounded fourth moments ensure bounded variances. All $a_j$ are positive since each average pair product is bounded above by a constant times either average variance.

Subtract the common observed squared length of column one from every top eigenvalue of the unscaled Gram matrices. As in the separated case in Theorem A, the limiting observation is

$$
S_0=\sum_{j>1}\frac{\gamma_j}{a_1-a_j}W_{0j}^2,
$$

and the limiting references are $S_s-a_1 Z_s^2$, where $S_s$ uses independent $W_{sj}$ in the same formula. All displayed Gaussian coordinates are independent standard normals. Indeed the trailing gaps divided by $n$ tend to $a_1-a_j$, the cross entries divided by $\sqrt n$ have the same limits as before, and the leading diagonal loses $L_{s1}^2$ in a reference only. The joint CLT for the cross products and signed linear sums follows from independent rows and bounded fourth moments of these terms. The extra linear sums have zero cross-covariance with the products and each other across replicas. No diagonal CLT is required.

By the same moment argument the limiting tail is $q(S_0)$ with $q(x)=\Pr(S_1-a_1 Z_1^2\ge x)$. For every finite $x\ge0$ this is strictly less than $\Pr(S_1\ge x)$ since $S_1$ has a positive density on $(0,\infty)$. Hence the subsequential limit is strictly smaller than uniform in stochastic order. This proves necessity.

For the repair, all observed squared lengths are of order $n$ with high probability by the overlap condition and tightness of $D$. Restoring lengths multiplies the columns of a reference by $1+O_p(1/n)$ for each fixed replica. The fallback probability tends to zero. This restores the common diagonal exactly and changes the cross entries relative to centering once by only $O_p(1)$. After division by $\sqrt n$ their joint limits are unchanged. Both cases in Theorem A now apply, including its second-order calculation with a common diagonal. $\square$

## 4. Reproducible checks

Integrating out the Gaussian radius gives

$$
q_r(x)=\frac2\pi\int_0^{\arcsin(1/\sqrt r)}
\exp\left(-\frac{x}{2(1-r\sin^2\theta)}\right)d\theta .
$$

The integrand decreases with angle. [calibration.py](calibration.py) uses both endpoint sums and bisection. The numerical interval at ratio ten is approximately 0.17533 to 0.17541. The mesh bounds are mathematical bounds in exact arithmetic. Floating-point rounding is not certified.

[simulate_centering.py](simulate_centering.py) compares three procedures on the same simulated matrices and flips. With NumPy 2.2.5, seed 20261230, 5,000 experiments and **19** references each, these are counts of observations strictly beating all references. The last column centers twice and restores lengths.

| Noise | Rows | Once | Twice | Restored |
| --- | ---: | ---: | ---: | ---: |
| Two Gaussian columns, variance ratio 10 | 64 | 264 | 972 | 253 |
| Same model | 512 | 256 | 966 | 256 |
| Three centered exponential columns, equal variances | 512 | 275 | 307 | 265 |
| Same, leading variance $1+3/\sqrt n$ | 512 | 259 | 291 | 258 |
| Same, leading variance 9 | 512 | 256 | 771 | 261 |
| Three Gaussian columns plus centered rare jumps | 512 | 272 | 312 | 275 |

For the Gaussian twice-centered maximum-of-19 procedure at variance ratio ten, midpoint integration of $\mathbb E[(1-q_{10}(W_0^2))^{19}]$ gives approximately 0.18419. The independent limiting-law simulation gave 0.18535 with a standard error over 200,000 trials of about 0.00087. Sampling variation in a 5,000-trial estimate near 0.185 is about 0.0055. The jump experiment adds independent $n^{1/4}$ shocks with probability $1/n$ and subtracts their expectation. It targets the proof step where the diagonal need not have a Gaussian limit.

**Scope.** These are hand proofs with numerical checks. The dimension is fixed, the margin is zero, and the decision is the first component under pure noise. Column normalization, dependent coordinates, nonconstant unknown mean structure and growing dimension require separate analysis. [Prior work and search limits](research/log/2026-12-30.md) include asymptotic randomization theory, sign-flipped scores and earlier work on tied covariance eigenvalues.
