# When does deterministic parallel analysis select a noise column?

**Research draft · 30 December 2026**

[Compression and counterexamples](dpa-compress.md) · [Local power and an optimal comparison](dpa-local.md) · [Code](dpa.py) · [Checks](check_dpa.py) · [Simulation](simulate_dpa.py)

For independent Gaussian columns, how often does the fitted noise edge fall below the largest noise eigenvalue? The answer changes with the largest column variance. For one sufficiently large isolated variance the fitted edge and observed eigenvalue share the same column-length fluctuation. At the transition the fitted edge has a deterministic shift on the scale of the deformed Tracy–Widom law. Rotating a factor changes that shift even though the sample eigenvalue law stays the same.

## 1. Rule and scope

Take $n$ independent centered real Gaussian rows of dimension $p$, with $p/n\to\gamma\in(0,\infty)$. Use the uncentered sample covariance $X^\top X/n$, top eigenvalue $\lambda_1$, and column mean squares $s_j$. We study the **first decision**, without deflation or inflation, using the full empirical variance distribution. By [Dobriban and Owen, Sections 3 and 7.1](https://arxiv.org/pdf/1711.04155), retain at least one component when

$$
\lambda_1>\widehat b,\qquad
\widehat b=\min_{q>\max s_j}\left(q+\frac1n\sum_{j=1}^p\frac{q s_j}{q-s_j}\right).
\tag{1}
$$

This is a spectral separation rule. Its uninflated threshold is not a specified significance quantile. The paper discusses margins and defines perceptibility with a fixed separation. Our calculations concern fluctuations at smaller scales. The [published code's 100-quantile approximation](dpa-compress.md) can have a different limit.

Write the covariance as $I+\theta_n vv^\top$ with $\|v\|=1$, $\theta_n\ge0$. At $v=e_1$ this is independent noise with one possibly unusual variance. The same covariance also describes a factor loading only on one coordinate, which covariance data cannot distinguish from that noise. For general $v$ write $\delta_n=1-\max_j v_j^2$. No restriction is placed on the remaining loadings.

## 2. One isolated high variance

Fix $\theta_n=\theta>\sqrt\gamma$, $t=1+\theta$, $A=1-\gamma/\theta^2$. Put $\gamma_0=(p-1)/n$, $\rho_n(s)=s+\gamma_0 s/(s-1)$, $A_n(s)=1-\gamma_0/(s-1)^2$. Relabel so $v_1^2=1-\delta_n$. Suppose $\sqrt n\,\delta_n\to c\ge0$. Then

$$
\boxed{\quad\frac{\sqrt n(\lambda_1-\widehat b)}{t\sqrt A}
\ \Rightarrow\
N\left(-2+\frac{\theta\sqrt A}{t}c,\ 2(1-A)\right).\quad}
\tag{2}
$$

In particular the uninflated **pure-noise** selection probability tends to

$$
\bar\Phi\left(\frac{\sqrt2\,\theta}{\sqrt\gamma}\right).
$$

For $\gamma=1$, $\theta=2$ this is about $0.234\%$. Taking the large-sample limit first and then $\theta\downarrow\sqrt\gamma$ gives $7.865\%$. The transition itself needs a different calculation.

### Proof of (2)

**Fitted edge.** Put $s=s_1$ and let $G(q)$ denote the expression in (1) with the first column omitted. Uniformly on a sufficiently small fixed neighborhood of $t$, for derivatives of orders zero through two,

$$
G^{(l)}(q)=\rho_n^{(l)}(q)+O_{\mathbb P}(n^{-1}).
\tag{3}
$$

Indeed the remaining population variances differ from one by nonnegative increments summing to at most $\theta$. Here their maximum increment vanishes. Chi-square concentration controls the maximum sample error. The sum of $s_j-1$ over $j\ge2$ is $O_{\mathbb P}(1)$ by its expectation and the Gaussian trace variance $2\operatorname{tr}(\Sigma_{\rm rest}^2)/n$. Also $\sum_{j\ge2}(s_j-1)^2=O_{\mathbb P}(1)$ by expectation. A Taylor expansion in $s_j$ gives (3) since all denominators stay separated from zero. The same argument applies on any compact interval a fixed distance above all remaining population variances and one.

The omitted term is $s/n+s^2/[n(q-s)]$. The derivative equation $G'(q)=s^2/[n(q-s)^2]$ and $G'(s)\to A>0$ give a minimizing gap $s/\sqrt{n A_n(s)}+O_{\mathbb P}(n^{-1})$. To localize the root, first bracket it between constant multiples of $n^{-1/2}$ using strict monotonicity of the full derivative. Taylor expansion then gives

$$
\widehat b=\rho_n(s)+2s\sqrt{A_n(s)/n}+O_{\mathbb P}(n^{-1}).
\tag{4}
$$

**Shared noise.** In coordinates with first axis $v$, the data have one independent column with variance $t$ and a white Gaussian background $Y$. Put $s_v=\|Xv\|^2/n$. In observation space the eigenvalue equals $L_n(s_v)$ where

$$
L_n(u)=\lambda_{\max}(YY^\top/n+u aa^\top),\qquad a=Xv/\|Xv\|.
$$

The direction $a$ is independent of the length and background. Conditional on any fixed unit $a$, the law of this function is identical by left rotational invariance of $Y$. In particular $L_n(t)$ has the same law if the exceptional column consists of independent fair signs times $\sqrt t$. Apply [Johnstone and Yang, Theorem 1 and equation (9)](https://arxiv.org/pdf/1810.10427) with fourth cumulant $-2t^2$. This gives

$$
\sqrt n\{L_n(t)-\rho_n(t)\}\Rightarrow N(0,2t^2 A(1-A)).
\tag{5}
$$

For every fixed $u$ near $t$ the same spiked covariance law gives $L_n(u)\to u+\gamma u/(u-1)$ in probability. Convexity of $L_n$ sandwiches the secant between $t$ and $s_v$ between the slopes from $t$ to $t\pm h$ with high probability. Let $h\downarrow0$. Thus $L_n(s_v)-L_n(t)=A(s_v-t)+o_{\mathbb P}(n^{-1/2})$ since $s_v-t=O_{\mathbb P}(n^{-1/2})$.

An independent check on (5) uses the [ordinary Gaussian spike CLT](https://arxiv.org/abs/1710.06899). Its variance is $2t^2A$. The length term in the secant expansion has limiting variance $2t^2 A^2$ and is independent of $L_n(t)$. Dividing characteristic functions recovers (5).

Finally $s_v-s=\theta\delta_n+O_{\mathbb P}(\sqrt{\delta_n/n})$. The mean follows from the covariance, and the variance is bounded by $2t^2\|vv^\top-e_1e_1^\top\|_F^2/n=4t^2\delta_n/n$. Subtract (4) and use (5) to obtain (2). In the pure-noise case the same proof works with any independent first column of squared length per row $t+O_{\mathbb P}(n^{-1/2})$, even with a deterministic direction.

### A significance correction and its limitations

With a fixed isolated variance under the null, a cutoff of asymptotic size $\alpha$ is

$$
\widehat b+\frac{s\sqrt{\widehat A}}{\sqrt n}
\left(\sqrt{2(1-\widehat A)}\,z_{1-\alpha}-2\right),
\quad
\widehat A=1-\frac{\gamma_0}{(s/\bar s_{-1}-1)^2}.
\tag{6}
$$

Here $\bar s_{-1}$ averages the other columns and $z_u=\Phi^{-1}(u)$. A common unknown multiplier of all variances cancels by homogeneity. We may choose the empirically largest column in this model since its identity is consistent. [isolated_cutoff](dpa.py) expects it first and checks the empirical ordering and transition. These checks do not certify a fixed population gap. The correction can *lower* the edge and has no uniform guarantee near the transition. A significance test and a conservative rule for retaining practically important factors have different aims.

For fixed $\theta>\sqrt\gamma$ and $\delta_n\to0$ with $\sqrt n\,\delta_n\to\infty$, the observed eigenvalue exceeds the full edge by $A\theta\delta_n(1+o_{\mathbb P}(1))$ by the same expansions. If $\liminf\delta_n>0$, evaluate (1) at any fixed $q$ strictly between $\max(1+\theta\limsup\max_j v_j^2,1+\sqrt\gamma)$ and $t$. The Taylor argument for all columns then gives a strict limiting gap below the observed outlier, since $q+\gamma q/(q-1)$ increases on that interval.

## 3. At the transition

Let $a_n=\sqrt{p/n}$, $u_n=1+a_n$, $m=(n^{-1/2}+p^{-1/2})^{-2/3}$ and $\sigma_n=a_n/m^2$. Suppose

$$
w_n=m(1-\theta_n/a_n)\to w\in\mathbb R,
\qquad m\delta_n\to d\in[0,\infty].
$$

Write $F_{1,w}$ for the real rank-one deformed soft-edge distribution in [Bloemendal and Virág, Theorem 1.3](https://arxiv.org/pdf/1109.3704), with their sign convention for the boundary parameter. Define

$$
D(b)=\min_{y>-b}\left(y^2+\frac1{y+b}\right),
\qquad D(+\infty)=0.
$$

Then

$$
\frac{\widehat b-u_n^2}{\sigma_n}\ \xrightarrow{\mathbb P}\ D(w+d),
\qquad
\Pr(\lambda_1>\widehat b)\to 1-F_{1,w}(D(w+d)).
\tag{7}
$$

For instance at $w=0$ an axis-aligned column shifts the fitted edge by $3/2^{2/3}$ fluctuation units. Spreading a fraction much larger than $n^{-1/3}$ of the loading energy outside that coordinate removes the shift. On the finer scale $\delta_n=c/\sqrt n$ the raw rule has the same limiting selection probability for all fixed $c$.

**Proof.** Set $q=u_n+a_n y/m$. For the white comparison function $F_0(q)=q+(p/n)q/(q-1)$ we have exactly

$$
F_0(q)-u_n^2=\frac{(q-u_n)^2}{q-1}.
$$

Thus after division by $\sigma_n$ the limit is $y^2$. Keep the largest *population* diagonal coordinate separate. All others have $v_j^2\le1/2$, so the remainder differs from its white expression by $O_{\mathbb P}(1/n)$ with the same bound on derivatives as in (3). The retained sample pole satisfies

$$
\frac{m(u_n-s_1)}{a_n}=w_n+(m-w_n)\delta_n+o_{\mathbb P}(1),
$$

since $m/\sqrt n\to0$. Its term divided by $\sigma_n$ tends to $1/(y+w+d)$ when $d<\infty$, using $m^3=n a_n^2/u_n^2$. Its deleted white counterpart vanishes. For $d=\infty$ the retained contribution tends to zero locally around $y=0$. These convergences hold with first derivatives in $y$ on compact subsets inside the limiting domain. The strictly convex limiting function has derivative of opposite signs at fixed points on either side of its minimizer. Bracketing the finite-sample root there proves the edge convergence. The eigenvalue limit is Theorem 1.3 by orthogonal invariance, regardless of $v$.

For clarity the rank-one limit has no atoms. In its stochastic Airy operator representation, split the driving white noise into its independent standard normal coefficient on the indicator of $[0,1]$ and the orthogonal remainder. Conditional on the remainder, increasing the coefficient strictly increases the lowest eigenvalue by the variational principle applied to the new ground state. Its mass on $[0,1]$ is positive by uniqueness of the eigenfunction initial-value equation. This also applies with Dirichlet boundary. Hence the strict comparison in (7) follows by continuity.

For $\limsup\theta_n<\sqrt\gamma$, all poles stay below $u_n$ by a fixed gap with high probability. The Taylor bound on all columns gives $\widehat b-u_n^2=O_{\mathbb P}(n^{-1})$. The ordinary real Tracy–Widom upper tail at zero is then the limiting selection probability by the same theorem with boundary $+\infty$. This includes the white null. An inflation dominating the edge fluctuation scale changes this conclusion.

### Several critical eigenvalues

For fixed $k$ replace $\theta_n vv^\top$ by $V\operatorname{diag}(\theta_{in})V^\top$ with orthonormal columns and $m(1-\theta_{in}/a_n)\to w_i$ finite. Sort the diagonal increments in descending order. For the first $k$ let $b_i$ be the limits of $m$ times one minus the increment divided by $a_n$, along a subsequence allowing $+\infty$. All later increments stay uniformly below $a_n$ by a fixed gap, by the total trace. In (7) use the rank-$k$ law with boundary eigenvalues $w_i$ and replace $D$ by

$$
\min_y\left(y^2+\sum_{i:b_i<\infty}\frac1{y+b_i}\right)
$$

over $y$ with all denominators positive. The same expansion proves this because the number of retained poles is fixed. The atom argument uses the independent scalar identity direction in the matrix white noise. The fitted shift is largest for coordinate-aligned eigenvectors. Indeed for any $q$ above the largest population variance eigenvalue the convex function $z\mapsto qz/(q-z)$ and the squared entries of an orthogonal diagonalization give a smaller or equal sum on the diagonal entries than on the eigenvalues. The diagonal also has a weakly larger optimization domain. Taking minima and applying the deterministic expansion proves the comparison.

## 4. Direct finite-sample experiment

[simulate_dpa.py](simulate_dpa.py) generates the entire matrix for each trial, fits the edges and computes the largest eigenvalue. There were 2,000 trials per row at $n=p=256$. The first three rows have independent columns. The last row has equal loadings outside the first coordinate. Corrected DPA uses (6) at 5%. The [correlation comparison](dpa-local.md) uses a prespecified first coordinate and the normal 5% cutoff with its finite null variance.

| $\theta$ | $\delta_n$ | Full DPA | 100 quantiles | Corrected | [Conditional](dpa-conditional.md) | Correlation comparison |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | 148 | 156 | — | 108 | 99 |
| 1 | 0 | 75 | 598 | — | 99 | 113 |
| 2 | 0 | 7 | 1,983 | 71 | 106 | 114 |
| 2 | 0.13125 | 321 | 1,970 | 741 | 900 | 1,126 |

The conditional comparison used 199 independent reference draws per trial at 5%. Both corrected rows had zero failed separation checks. In the isolated null row the mean largest eigenvalue was 4.505, the mean full edge 4.849 and the mean reduced edge 4.034. The corrected test was conservative here. At $\theta=2$, $c=2.1$, its limiting power is about 52.8%, well above the observed 37.1%. These discrepancies caution against treating the limits as finite-sample calibration. The reduced rule's high rejection rate under the alternative comes with almost certain rejection under independent noise.

## 5. Relation to earlier results

The fixed-spike eigenvalue CLT and the critical distribution are established results. The calculations here concern their **joint comparison with the fitted DPA edge**, including its dependence on orientation. [Dobriban and Owen](https://doi.org/10.1111/rssb.12301) already discuss Tracy–Widom fluctuations and margins. [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) study a different reference based on random sign flips. [Sample correlation eigenvalue theory](https://arxiv.org/abs/1810.10214) likewise shows the influence of normalizing by fitted lengths, for a different matrix statistic. See also [recent multiplier-bootstrap work](https://arxiv.org/abs/2607.08089) on spectral edges. The isolated column violates a no-escaping-variance assumption used in consistency results. None of these calculations refutes a separated-signal theorem. Priority for these comparisons is unresolved.
