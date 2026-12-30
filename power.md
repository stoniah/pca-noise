# How much power can a residual factor test have?

**Research draft · 30 December 2026**

[Capped noise fit](cap.md) · [Test implementation](factor.py) · [Exact checks](check_factor.py) · [Experiments](simulate_factor.py) · [Literature log](research/log/2026-12-30.md)

Suppose a common factor appears in at least $s$ out of $m$ columns, with unknown loading signs, after removing fitted effects. How large must its loadings be, and which test has the best worst-case power?

For **fixed** $m$ and growing residual rank $r$, we derive a sharp local power curve. It is the power of a finite Gaussian mixture test on standardized cross products. It holds for arbitrary known residual projections and imposes no spread condition on the factor direction. A single residual row can carry the signal. The curve separates the cases of one and two active columns. With only one, unknown noise variances can conceal even much larger signals.

Two features are essential. A noise fit derived under the null can absorb a concentrated factor and drive power **below size**. The [capped fit](cap.md) avoids this. Also, a largest eigenvalue need not use the relevant cross products efficiently. Even after removing the diagonal and standardizing every pair, its worst-case local power is strictly suboptimal for $m\ge3$ in the experiment below.

## 1. Experiment and sharp bound

Fix $m\ge2$, $2\le s\le m$, $c>0$, $0<\alpha<1$, $0<a<b<\infty$ and a fourth-moment bound $M\ge3b^2$. The last condition includes Gaussian noise throughout the variance interval. For any deterministic sequence of known real orthogonal projections $P=UU^\top$ of rank $r\to\infty$ in $n\ge r$ rows, observe

$$
Y=PX+\mu,\qquad U^\top U=I_r .
$$

All entries of $X$ are independent and centered with unknown variances $\omega_{ij}\in[a,b]$ and fourth moments at most $M$. The laws may vary with the design. The null has $\mu=0$. The alternative has

$$
\mu=u\ell^\top,\qquad Pu=u,\quad \|u\|=1,\qquad
\#\{j:|\ell_j|\ge\sqrt c\,r^{1/4}\}\ge s .
$$

The direction $u$ and loadings $\ell$ are unknown and deterministic. There is no upper bound on the loadings. The signal is specified **after projection**. Arbitrary pre-projection means in the null space of $P$ disappear.

Index $\mathbb R^d$, $d=\binom m2$, by unordered pairs $j<k$. For each $s$-element subset $S$ and choice of signs $\varepsilon_j$ on it, define a template

$$
v_{jk}=\mathbf1_{\{j,k\in S\}}\varepsilon_j\varepsilon_k.
$$

Take signs outside $S$ to be one. Let $\mathcal V$ contain the $\binom ms 2^{s-1}$ distinct templates and $v_0$ any one of them. All have squared length $h=\binom s2$. With $\delta=c/b$ and $Z\sim N(0,I_d)$, set

$$
L(x)=\frac{1}{|\mathcal V|}\sum_{v\in\mathcal V}
\exp\{\delta v^\top x-\delta^2 h/2\},\qquad
\Pr\{L(Z)>q\}=\alpha .
$$

**Theorem.** Among all tests with asymptotic size at most $\alpha$ uniformly over the noise class, the sharp limiting worst-case power is

$$
\boxed{\displaystyle
\beta_{m,s}(\alpha,\delta)=\Pr\{L(Z+\delta v_0)>q\}.}
$$

Precisely, if $\limsup_r\sup_{H_0}\mathbb E\phi_r\le\alpha$, then
$\limsup_r\inf_{H_1}\mathbb E\phi_r\le\beta_{m,s}$. The test below has null rejection converging uniformly to $\alpha$ and $\inf_{H_1}\mathbb E\phi_r\to\beta_{m,s}$. This holds for every sequence of the specified designs. The test can depend on the target $s,c$ and the variance bounds. The theorem gives a separate optimum for each target.

**Test.** For columns $j<k$ estimate

$$
\theta_{jk}=r^{-1}\omega_j^\top(P\circ P)\omega_k,\qquad
T_{jk}=\frac{Y_j^\top Y_k}{\sqrt{r\widehat\theta_{jk}}},
$$

where $\omega_j=(\omega_{ij})_i$ and the estimates use the [capped squared residuals and regularized inverse](cap.md). Reject for $L(T)>q$. This is a factor detection rule using the Gram off-diagonals. It does not estimate the number of further components.

For $s=2$ the score is proportional to $\sum_{j<k}\cosh(\delta T_{jk})$. For $m=s=2$ the test is just the ordinary two-sided normal comparison of the standardized cross product. Then $\beta_{2,2}=\Pr(|Z_1+\delta|>\Phi^{-1}(1-\alpha/2))$.

## 2. Why equal loadings are least favorable in the Gaussian comparison

In the limit consider testing $Z$ against $Z+\xi$. The uniform mixture of shifts $\delta v$ has likelihood ratio $L$. The test is invariant under permutations of columns and under vertex sign changes $x_{jk}\mapsto e_j e_k x_{jk}$. These transformations act transitively on the templates, so rejection is equally likely at every $\delta v$.

For a uniform random template $V$,

$$
\mathbb E V=0,\qquad \mathbb E VV^\top=(h/d) I_d .
$$

Every pair is present with the same probability. Products of distinct edges have zero expectation because at least one sign occurs just once. Thus the templates span the space. The Hessian of $L$ is positive definite at every point by the positive exponential weights. The minimum occurs at zero, and $L$ tends to infinity with $\|x\|$ since $\max_v v^\top x$ is strictly positive on the compact unit sphere. Every level set has Lebesgue measure zero by strict convexity on lines. The Gaussian upper quantile is unique since the Gaussian law has full support.

**Claim.** If on some $S$ of size $s$ signs can be chosen so that $\varepsilon_j\varepsilon_k\xi_{jk}\ge\delta$ for every internal edge, then the power is at least $\beta_{m,s}$. The other edges are unrestricted.

To prove this let $A=\{L\le q\}$ and $p(x)=\Pr(Z+x\in A)$. The acceptance set is convex. By [Prékopa's marginalization theorem](https://arxiv.org/pdf/1404.5886#page=13), $p$ is log-concave, since the Gaussian density at $y-x$ times $\mathbf1_A(y)$ is jointly log-concave. By invariance, averaging the shift over any subgroup can only increase acceptance. First use the given signs to make internal edges positive. Average over permutations within $S$ and all sign flips outside it. This kills every outside and crossing edge, and replaces every internal edge by their average $t\ge\delta$. The resulting vector is $t v_0$ up to an invariant transformation. Averaging over all sign flips sends any shift to zero, so $p$ is maximal there. Log-concavity on the line segment from zero to $tv_0$ now gives

$$
p(\xi)\le p(tv_0)\le p(\delta v_0).
$$

This proves the claim. It handles uneven pair variances and extra loadings without assuming that individual coordinates of the mixture score are monotone. The simple-null versus mixture Neyman–Pearson bound gives optimality for this Gaussian comparison. Also $\alpha<\beta_{m,s}<1$ since $L$ is nonconstant and the Gaussian densities are strictly positive.

## 3. Attaining the bound from projected observations

Under the null the [joint projected cross-product limit](multi.md) and consistency of the capped fit give $T\Rightarrow Z$. We need only the marginal off-diagonal limit here. Equivalently, on any subsequence where $\theta_{jk}$ converge, the cross products of noise divided by $\sqrt r$ converge jointly to independent centered Gaussians with those variances. All $\theta_{jk}$ belong to $[a^2,b^2]$.

**Direct check of that limit.** Condition on the first $m-1$ noise columns. Any fixed linear combination of the new edges incident to column $m$ is $X_m^\top P w/\sqrt r$ with $w=\sum_{j<m} t_j X_j$. The entries of $w$ are independent and centered with bounded fourth moments. The conditional variance $w^\top P\operatorname{diag}(\omega_m)P w/r$ has expectation $\sum_{j<m} t_j^2\theta_{jm}$ and variance $O(1/r)$ by the quadratic form variance bound, since the matrix before division has squared Frobenius norm at most $b^2r$. The sum of conditional fourth moments of the independent summands has expectation at most $C r^{-2}\sum_i P_{ii}^2=O(1/r)$. For nonzero weights the conditional Lyapunov theorem gives convergence of the conditional characteristic function in probability to the deterministic Gaussian value. Boundedness gives convergence in mean, so multiplication by any earlier-edge characteristic function and averaging preserves the limit. Induct on the columns.

First consider a sequence with $\max_j|\ell_j|=O(r^{1/4})$. Then

$$
Y_j^\top Y_k=(PX_j)^\top(PX_k)+\ell_j\ell_k+
\ell_j u^\top X_k+\ell_k u^\top X_j .
$$

The last two terms divided by $\sqrt r$ vanish in mean square since $\operatorname{Var}(u^\top X_j)\le b$. By the [uniform shifted-estimator bound](cap.md) we may replace each fitted variance by its target at $o_p(1)$ cost in $T$. Pass to a subsequence so the scaled loadings, the selected subset and signs, and the variances all have limits. We get $T\Rightarrow Z+\xi$, where

$$
\xi_{jk}=\lim\frac{\ell_j\ell_k}{\sqrt{r\theta_{jk}}}.
$$

Within the selected subset the signed shifts are at least $c/b$. Section 2 gives the lower power bound. In fact this argument also works for arbitrary deterministic columns of norms $O(r^{1/4})$ in the residual space with a signed subset satisfying $\varepsilon_j\varepsilon_k\mu_j^\top\mu_k\ge c\sqrt r$. Their means need not have rank one.

Next suppose $\max_j|\ell_j|/r^{1/4}\to\infty$. Pair a largest loading with another of magnitude at least $\sqrt c\,r^{1/4}$. Their product dominates the noise cross product of order $O_p(\sqrt r)$ and both linear terms, which are $O_p(|\ell_j|+|\ell_k|)$. The variance estimate is clipped to $[a^2,b^2]$. Thus at least one standardized entry diverges in absolute value in probability, so the score diverges and power tends to one. No consistency of the noise fit under such large signals is required.

Every sequence has a subsequence of one of these two types. Applying the same argument to sequences approaching the worst rejection probabilities proves the uniform claims. The boundary power is attained by choosing $s$ equal positive threshold loadings, the rest zero, and independent Gaussian noise of variance $b$.

### Reference draws

The quantile can be replaced by a plus-one upper-tail rank from independent standard Gaussian edge vectors or from the [capped, normalized sign references](cap.md) in any fixed residual basis. For a growing number of independent draws conditional on the data, both versions attain the same limiting size and power guarantee. For bounded scaled loadings the conditional reference score CDF converges uniformly in probability to the continuous CDF of $L(Z)$. This follows from weak convergence by a finite quantile grid. Conditional binomial variance then gives the rank conclusion. For diverging loadings reference scores remain tight conditionally, uniformly over data, since each reference entry has conditional second moment at most one. For fixed $B$ draws, the limiting null rejection probability is $\lfloor\alpha(B+1)\rfloor/(B+1)$ and the power curve generally changes.

## 4. Why no other test can guarantee more

A Gaussian prior on the unobserved direction can hide the diagonal signal energy in a small change of nuisance variances. This step gives a bound for tests using the **entire** observed matrix, including all its diagonal information.

Use as null independent Gaussian noise with variance $b$. Choose a template uniformly, with its subset $S$ and a representative sign vector. Put $c_r=c+r^{-1/4}$, and draw a random vector $g\sim N(0,c_r P/\sqrt r)$. Use means $\varepsilon_j g$ on $S$ and zero elsewhere. Conditional on $g$ use independent raw Gaussian errors of variance $b-c_r/\sqrt r$ in those columns and $b$ elsewhere. For large $r$ the variances are admissible since $a<b$. These are deterministic alternatives once $g$ and the template are fixed, except that the norm requirement can fail. The failure probability vanishes because

$$
\|g\|^2/\sqrt r\ \stackrel{d}{=}\ c_r\chi_r^2/r,
\qquad \operatorname{Var}(c_r\chi_r^2/r)=2c_r^2/r .
$$

Conditioning the prior on success therefore changes the expectation of any $[0,1]$-valued test by $o(1)$.

Before conditioning, integrate out $g$. In coordinates $U^\top Y/\sqrt b$ the $r$ rows are independent normals with covariance

$$
I_m+t_r H_v,\qquad t_r=\frac{c_r}{b\sqrt r},
$$

where $H_v$ is symmetric with zero diagonal and upper triangle $v$. The normalized null rows $W_i$ have covariance $I_m$. This coordinate change loses no information on the residual space. Write $\Lambda_{r,v}$ for the likelihood ratio against the chosen null. Under the null,

$$
\begin{aligned}
\log\Lambda_{r,v}
&=-\tfrac r2\log\det(I+t_r H_v)
-\tfrac12\sum_i W_i^\top[(I+t_r H_v)^{-1}-I] W_i\\
&=\frac{c_r}{b}\,v^\top Z_r
-\tfrac{r t_r^2}4\operatorname{tr}(H_v^2)+o_p(1),\qquad
(Z_r)_{jk}=r^{-1/2}\sum_i W_{ij}W_{ik}.
\end{aligned}
$$

Indeed $\operatorname{tr}H_v=0$, $\operatorname{tr}H_v^2=2h$, and the sample quadratic sum for $H_v^2$ differs from its mean by $O_p(\sqrt r)$. The cubic remainders cost $O_p(r t_r^3)=o_p(1)$ since the matrices have fixed dimension. The multivariate CLT gives $Z_r\Rightarrow Z$. The finite mixture likelihood ratio $\Lambda_r$ therefore converges in law to $L(Z)$. As a check on integrability, direct Gaussian integration gives $\mathbb E_0\Lambda_{r,v}^2=\det(I-t_r^2 H_v^2)^{-r/2}$ for large $r$, which stays bounded.

For any test $\phi_r$ of the stated size, its worst-case power is at most the unconditioned prior average plus $o(1)$. Since $\mathbb E_0\Lambda_r=1$,

$$
\mathbb E_0[\phi_r\Lambda_r]\le
q\mathbb E_0\phi_r+1-\mathbb E_0\min(\Lambda_r,q).
$$

The minimum is bounded and continuous, so the limit superior is at most
$q\alpha+1-\mathbb E\min(L(Z),q)=\mathbb E[L(Z)\mathbf1_{\{L(Z)>q\}}]=\beta_{m,s}$.
This proves the upper bound. $\square$

**Scale and identifiability.** If the minimum required loading is $o(r^{1/4})$, the worst-case power cannot asymptotically exceed size, by taking arbitrarily small fixed $c$ in the upper bound and using convergence of the Gaussian mixture to the null in total variation. If it is $\omega(r^{1/4})$, any one fixed positive score tuning $c$ gives consistency by Section 3. If only one loading is required, use the same prior in just one column. The integrated alternative then equals the null **exactly** before conditioning. Even a required magnitude $\kappa\sqrt r$ with $\kappa^2<b-a$ can be concealed by choosing $g\sim N(0,d_0P)$ with $\kappa^2<d_0<b-a$ and noise variance $b-d_0$ in that column. The uncertainty of the variance profile matters for this conclusion.

## 5. What is lost by taking just the leading eigenvalue?

Consider the symmetric zero-diagonal matrix $H_T$ with standardized entries $T$ above the diagonal. Rejecting for a large $\lambda_{\max}(H_T)$ is a natural way to use every pair without letting column lengths decide which pairs matter. It differs from ordinary sign-flip PCA.

**Proposition.** At every $0<\alpha<1$ and $\delta>0$, the limiting worst-case power of this standardized largest-eigenvalue rule calibrated by $H_Z$ is **strictly below** $\beta_{m,s}$ for $m\ge3$. At $m=2$ the rules coincide.

The acceptance set in edge space is convex and invariant under sign switches and permutations. Thus the averaging proof in Section 2 applies, and the same boundary shifts give its worst power. The null eigenvalue has no atoms by the determinant argument in [Section 4 of the calibration proof](multi.md), and its upper quantile $z$ is positive because any nonzero edge gives a positive eigenvalue lower bound. Diverging edges give consistency by the same two-by-two comparison.

If the powers were equal, uniqueness in the Neyman–Pearson comparison with the mixture would force the rejection regions to agree almost everywhere. In particular $L$ would be constant at $q$ everywhere on the boundary $\lambda_{\max}(H_x)=z$. Scaling any such $x$ slightly up and down gives open sets on both sides, and the null has positive density everywhere.

Set $x_{12}=z,\ x_{13}=t,\ x_{23}=-t$ and all other entries zero. For $|t|<z$ the top eigenvalue stays $z$. The sum direction of the first two coordinates has that eigenvalue and the other nonzero block has diagonal $(-z,0)$ and cross entry $\sqrt2 t$. Its largest eigenvalue is below $z$. Yet $L$ is strictly convex along this line. It cannot be constant on the segment. This proves strict loss. $\square$

A different loss can occur for the [common-diagonal PCA comparison](multi.md). If $s<m$, take one noise-only column with variance $b$, all others with variance $a$ and threshold loadings on $s$ of those others. Even with oracle cross-product variances and Gaussian references the limiting rejection probability is just $\alpha$. The gap of order $r$ leaves only the first column's incident edges in the second-order score, and those edges receive no limiting shift. The local diagonal shifts and the shifts inside the lower block are of order $\sqrt r$ and vanish from that comparison.

## 6. Why the target matters

**Proposition.** Fix the same noise class, projection sequence and level. If $m\ge3$, no single sequence of tests attains the envelope for two distinct targets $(s,c)$. For $m=2$, the two-sided normal rule works at every $c$.

**Step 1. Equality forces the same Gaussian decision.** Suppose a test attains the power bound at a target. Under the null of Section 4, the slack in the likelihood ratio inequality tends to zero, since the prior power has limit inferior at least the envelope. Explicitly,

$$
\mathbb E_0\left[|\Lambda_r-q|\,|\phi_r-\mathbf1_{\{\Lambda_r>q\}}|\right]\to0 .
$$

As the limiting likelihood ratio has no atom at $q$, taking a small neighborhood of $q$ and then shrinking it gives convergence of the unweighted absolute difference to zero in mean. For two targets the null is identical and the mixture likelihood ratios converge jointly to the two scores of the **same** $Z$, by the joint expansion in Section 4. Thus the two Gaussian decisions would agree almost surely. They would have identical boundaries, by continuity, full support and strict increase of each score away from its minimum along every ray.

**Step 2. The boundary determines the target.** Write $x$ for edge 12, $y$ for edge 13, $z$ for edge 23 and, when available, $w$ for edge 34. At the positive intercept $x=x_0$ on the first axis, all other entries zero, the level surface is a smooth graph $x=f(y,z,\ldots)$ since the score derivative in $x$ is positive. Put

$$
p=\frac{s-2}{m-2},\qquad
p'=\frac{(s-2)(s-3)}{(m-2)(m-3)}\quad(m\ge4).
$$

Conditional on edge 12 being in the template, these are the inclusion probabilities of an adjacent and a disjoint edge. At the intercept the first derivatives of the graph vanish. The negative second derivatives are

$$
-f_{yz}=\delta p,\qquad
-f_{yy}=\frac{\delta}{\sinh(\delta x_0)}+\delta p\tanh(\delta x_0/2).
$$

For $-f_{ww}$ replace $p$ in the second formula by $p'$. Indeed implicit differentiation divides the corresponding second score derivatives by $L_x$. After dropping the common exponential normalization and putting $\pi=h/d$, one has $L_x=\pi\delta\sinh(\delta x_0)$ and $L_{yy}=\pi\delta^2[1+p(\cosh(\delta x_0)-1)]$. For the mixed derivative use $V_{13}V_{23}=V_{12}$ on the event that the three vertices are present, giving $L_{yz}=\pi p\delta^2\sinh(\delta x_0)$.

The boundary thus gives $k=\delta p$. If $k=0$ then $s=2$ and $\delta/\sinh(\delta x_0)$ decreases strictly in $\delta>0$. If $k>0$ and $m=3$, $p=1$ gives $\delta=k$. In the remaining case the difference of the two diagonal curvatures equals

$$
(-f_{yy})-(-f_{ww})
= k\,\frac{m-2}{m-3}(1-k/\delta)\tanh(\delta x_0/2).
$$

At fixed $k>0$ this increases strictly for $\delta\ge k$. Thus the intercept and derivatives recover $\delta$ and then $s$. This contradicts equal boundaries for distinct targets. $\square$

This rules out exact simultaneous optimality. The [adaptation note](adaptation.md) now characterizes the smallest possible maximum shortfall across these limiting power curves. For example, targeting $s=2$ is maximin when all that is guaranteed is at least two active columns. Extra active columns can increase its power even though their own envelope is higher.

## 7. Reproduction and limits

Run `python3 -B simulate_factor.py` with NumPy. For $m=4$, $\delta=1.5$ and nominal 5%, the table uses 200,000 calibration draws and 200,000 independent evaluation draws in the **limiting Gaussian experiment**, seed 314159. The two power estimates use shared evaluation draws. The last column evaluates the bounded expression at the end of Section 4 with the simulated cutoff.

| Active columns | Mixture power | Leading eigenvalue power | Paired gap SE | Mixture via null integral |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 0.1700 | 0.1479 | 0.00071 | 0.1695 |
| 3 | 0.5137 | 0.5029 | 0.00051 | 0.5108 |
| 4 | 0.8848 | 0.8689 | 0.00043 | 0.8841 |

The standard errors reflect evaluation noise conditional on the fitted thresholds. Calibration uncertainty is additional. Empirical null rates were between 0.0498 and 0.0506. Finite-rank simulations for localized loadings are in the [capped-fit note](cap.md). The [integer and rational checks](check_factor.py) verify template enumeration, the averaging map, covariance identities, a boundary comparison and the implicit derivative formulas at $\exp(\delta x_0)=2$ for the applicable sizes up to seven columns. The general theorems are hand proofs.

As a separate check, the script evaluates the exact Gaussian mixture log likelihood in Section 4 on 12,000 null Gram matrices per rank drawn by Bartlett decomposition. For $m=4,s=3$ with $t_r=1.5/\sqrt r$ the root mean squared difference from $\log L(Z_r)$ was 0.3282, 0.0855 and 0.0218 at ranks 256, 4,096 and 65,536. This holds the scaled covariance perturbation fixed to isolate the Taylor approximation. Seed 2027, NumPy 2.2.5.

**Finite projected example.** With seed 2028, take a fixed Gaussian QR basis of rank 96 in 144 rows, four columns and 39 reference draws. Raw errors are standardized centered Bernoulli variables of probability $1/3$ scaled to alternating checkerboard variances $0.5,1.5$. For $s=3,c=1.5$ at level 5%, Gaussian and sign references rejected 118 and 102 times respectively in 2,000 null trials. With direction the first basis column and loadings $\sqrt{1.5}\,96^{1/4}(1,-1,1,0)$ the counts in another 2,000 trials were 706 and 643. This uses the full fitted rule. The geometry, noise and draw count differ from the limiting table. Sampling variation and finite-rank effects both matter.

This example puts the signal in one residual coordinate and uses the default variance bounds.

```python
import numpy as np
from factor import FactorTest

rng = np.random.default_rng(42)
U = np.linalg.qr(rng.normal(size=(120, 80)))[0]
Y = U @ (U.T @ rng.normal(size=(120, 4)))
Y[:, :2] += 80**0.25 * U[:, :1]
test = FactorTest(U)
for method in ("gaussian", "signs"):
    print(test.pvalue(Y, s=2, c=1., rng=rng, draws=1999, reference=method))
```

The [code](factor.py) enumerates the [signed subsets](factor_orbit.py), uses dense linear algebra for the residual fit, and counts numerical near-ties conservatively. It is intended for small fixed $m$ and modest row counts. Choosing $s,c$ after viewing the data would require new calibration. The theorem supplies no power envelope for growing $m$, unknown projections, correlated raw noise or a known common variance. It makes no claim that the mixture score is uniformly most powerful at individual alternatives.

## 8. Related work

[Hong, Sheng and Dobriban](https://arxiv.org/pdf/2012.02985#page=8) treat rank selection with random sign flips and discuss signal localization. [Dobriban](https://arxiv.org/abs/2104.12260) studies consistency of invariance-based tests. Here even a concentrated signal is allowed, and the objective is a fixed-dimensional local maximin power curve. [Arias-Castro, Bubeck and Lugosi](https://arxiv.org/abs/1202.5536) use subset priors in detecting positive Gaussian correlations. The latent common Gaussian representation is classical. Our upper bound uses it to convert deterministic projected means with nuisance variances into a signed covariance alternative, with the variance reduction masking diagonal energy.

[Jung, Chung and Lee](https://arxiv.org/abs/2104.13517) study weak detection and spectral tests in spiked rectangular models. [Hansen, Ploberger and Tong](https://arxiv.org/abs/2609.27200) study weighted-power envelopes in proportional dimensions for dense covariance alternatives. The finite signed-subset experiment here uses fixed column count, arbitrary rank-growing projections and a uniform class of independent noise distributions. Priority remains unresolved. See the [dated search record](research/log/2026-12-30.md).
