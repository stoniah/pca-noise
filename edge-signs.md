# How random is the sign-flip reference at the PCA edge?

**Research draft · 30 December 2026**

[Normalized columns](edge-pairs.md) · [Small intervals](edge-balls.md) · [Density](edge-density.md) · [Quantitative translation](edge-translation.md) · [Raw data](edge-trace.md) · [Magnitude scores](edge_signs.py) · [Checks](check_edge_signs.py) · [Simulation](simulate_edge_signs.py)

A sign-flip reference keeps all the observed magnitudes. When the number of columns is comparable to the sample size, how much does its largest-eigenvalue distribution vary from dataset to dataset, even before Monte Carlo sampling?

For raw white Gaussian data, total energy explains the leading change. For unit columns, a smaller change comes from the overlap of their squared entries. In both cases the first-order effect on the entire CDF is a **random translation**. With unit columns its size on the Tracy–Widom scale is $n^{-5/6}$, smaller than the $n^{-1/2}$ [worst-case comparison](orbits.md) attained with two columns. The proof of the CDF statement requires a small-interval argument beyond the smooth-test calculation. A [second-order calculation](edge-triangle.md) isolates the next effect for unit columns.

## 1. Two experiments

Let $G$ have $n$ rows and $p$ columns of iid standard real Gaussians, with $\gamma_n=p/n\to\gamma\in(0,\infty)$. Write $U_j=G_j/\|G_j\|$ for the unit columns. Use either
$$
C=U^\top U\qquad\text{or}\qquad W=G^\top G/n.
$$
No sample mean is subtracted. The first experiment also applies directly to independent uniform directions after arbitrary rescaling and renormalization. Flipping entries of already centered columns in the original coordinates does not give this model.

Put
$$
b_n=(1+\sqrt{\gamma_n})^2,\quad
\sigma_n=(1+\sqrt{\gamma_n})^{4/3}\gamma_n^{-1/6},\quad
h_n=\sigma_n n^{-2/3},\quad
X_M=\frac{\lambda_{\max}(M)-b_n}{h_n}.
$$
Write $b,\sigma$ for the limits of $b_n,\sigma_n$. Let $F_M$ be the **exact unconditional finite-sample** CDF of $X_M$, and $F_M^*$ its conditional CDF after multiplying every entry of the data by an independent fair sign. Use all flips with their probabilities. These CDFs concern the first spectral comparison, with no deflation. Denote the real Tracy–Widom CDF and density by $F_1,f_1$.

The two magnitude scores are
$$
Z_n=\frac{n+2}{2\sqrt{(n-1)\binom p2}}\sum_{j<k}
\left(n\sum_i U_{ij}^2 U_{ik}^2-1\right),\qquad
Y_n=\frac{\|G\|_F^2-np}{\sqrt{2np}}.
$$
They are independent by Gaussian radial decomposition. Each is centered with variance one and tends to a standard normal, by the [pair CLT](orbit-cdf.md) for $Z_n$ and the ordinary CLT for $Y_n$.

## 2. First-order fluctuations

**Theorem.** Set $\kappa=2b/(\sigma\sqrt\gamma)$. In each row of the table,
$$
\left\|\sup_{x\in\mathbb R}
\left|n^a\{F_M^*(x)-F_M(x)\}+d\,f_1(x)V_n\right|\right\|_{L^2}
\longrightarrow 0 .
\tag{1}
$$

| Input | $M$ | $a$ | $d$ | $V_n$ |
| --- | --- | ---: | ---: | --- |
| Unit columns | $C$ | $5/6$ | $\sqrt2\,\kappa$ | $Z_n$ |
| Raw white Gaussian | $W$ | $1/3$ | $\kappa/\sqrt2$ | $Y_n$ |

The random CDF difference at distinct interior thresholds is thus driven by the same normal variable to first order. In particular
$$
n^a\mathbb E\sup_x|F_M^*(x)-F_M(x)|\longrightarrow
d\sqrt{2/\pi}\,\|f_1\|_\infty.
$$
The unconditional center in (1) matters. The deterministic finite-size error $F_M-F_1$ has not been removed by a Tracy–Widom approximation.

**Quantiles.** Let $Q_M^*(u),Q_M(u)$ denote the conditional and unconditional quantiles of the **original largest eigenvalue**, using generalized inverses. Uniformly on compact subintervals of $(0,1)$,
$$
\begin{aligned}
n^{3/2}(Q_C^*(u)-Q_C(u))&=\frac{2\sqrt2\,b}{\sqrt\gamma} Z_n+o_{\mathbb P}(1),\\
n(Q_W^*(u)-Q_W(u))&=\frac{\sqrt2\,b}{\sqrt\gamma} Y_n+o_{\mathbb P}(1).
\end{aligned}
$$
Neither expansion gives a finite-sample critical value without an unconditional reference. They quantify the part of its change attributable to the observed magnitudes. For the largest singular value the CDF comparison is identical after monotone reparametrization. The quantile formulas above are in eigenvalue units.

**Quantitative refinement for unit columns.** Let $\delta_n=2\sqrt2\,b_n Z_n/(n\sqrt p)$, the first [calculator output](edge_signs.py). The [translation proof](edge-translation.md) gives
$$
\left\|\sup_x|F_C^*(x)-F_C(x-\delta_n/h_n)|\right\|_2=O(n^{-1}),\qquad
\left\|\sup_{u\in K}|Q_C^*(u)-Q_C(u)-\delta_n|\right\|_2=O_K(n^{-5/3})
$$
for compact $K\subset(0,1)$. The use of $b_n$ and $p$ here matters if $p/n$ approaches its limit slowly. A [threshold experiment](edge-translation.md) finds substantial overprediction at moderate dimensions. The rates have no fitted finite-sample constants.

### How many randomizations would reveal the fluctuation?

With $m$ independent flips, conditional empirical CDF error is $O_{\mathbb P}(m^{-1/2})$ in supremum norm. Hence $m\gg n^{5/3}$ for $C$ and $m\gg n^{2/3}$ for $W$ suffice for it to be negligible relative to (1). At $m/n^{2a}\to\tau\in(0,\infty)$ the scaled difference from $F_M$ instead has limit
$$
-d f_1(x)Z+\tau^{-1/2}\mathbb B(F_1(x)),
$$
with $Z$ standard normal and $\mathbb B$ an independent standard Brownian bridge. Indeed sample the conditional statistic by the generalized inverse applied to independent uniforms. The uniform empirical process converges to the bridge independently of the data, and the time changes $F_M^*$ converge uniformly in probability to $F_1$. This argument includes discrete conditional distributions. These draw counts concern resolving small conditional fluctuations. Validity of a plus-one rank test under sign invariance holds at any draw count.

## 3. Proof map

1. **The normalized experiment.** Column exchangeability reduces the leading pair projection to one scalar covariance with the standardized second spectral moment. [Spherical integration by parts](edge-pairs.md) identifies it exactly for smooth functions and as a weighted measure for indicators. Its order for a smooth edge statistic is $n^{-1/3}$. Sign projection contributes the additional factor $\sqrt{2/(n+2)}$. The [three-column bound](orbit-proof.md) and [CDF argument](orbit-cdf.md) make the residual negligible uniformly in the threshold.
2. **The delicate step.** Weak convergence does not control a density on shrinking intervals. We [compare uniform spheres with uniform balls](edge-balls.md) to obtain a log-concave CDF nearby. A coarse Gaussian eigenvalue count, Haar concentration and a compression onto the upper spectral subspace control the perturbation. Matching left-tail bounds prevent an unseen spike in the derivative far to the left. The weighted identity gives local probabilities down to arbitrary fixed inverse-polynomial interval lengths. A [separate localization argument](edge-density.md) gives a continuous density converging uniformly for unit columns, removing the restriction on interval length.
3. **Raw data.** Conditional on total energy, the squared entries divided by their sum form a Dirichlet table. An [exact maximal correlation formula for its margins](edge-trace.md) lets us use the sphere estimate in both orientations. This bounds the residual after conditioning on total energy by $O_{L^2}(n^{-1/2}\log n)$ in supremum norm. Fluctuations of the total energy translate the CDF on the larger $n^{-1/3}$ scale. The [fixed-trace refinement](fixed-edge.md) identifies the next shift and gives a sharp $n^{-4/3}$ error after including it in the conditional approximation.

## 4. Numerical evidence

The [simulation](simulate_edge_signs.py) uses the smooth probe $\psi(x)=\Phi(-1-x)$, equivalent to smoothing an indicator with independent standard normal noise. The first check estimates $\mathbb E[S\psi(X_C)]$ twice, directly as a covariance and through the exact gradient identity in [the proof](edge-pairs.md). The last column replaces the gradient factor by its limiting constant, keeping the empirical mean derivative and the actual aspect ratio. The standard error is for the paired difference.

| $n$ | $p$ | Matrices | Covariance | Gradient | SE of difference | Leading approximation |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 12 | 40,000 | −.151654 | −.151564 | .001465 | −.269747 |
| 64 | 32 | 18,000 | −.144129 | −.143168 | .002259 | −.188123 |
| 128 | 64 | 9,000 | −.130659 | −.128632 | .003339 | −.151154 |
| 40 | 60 | 8,000 | −.143130 | −.140543 | .003480 | −.183107 |

The second check uses repeated independent entrywise flips of the same matrix. Regress the conditional mean of $\psi$ estimated with those draws on the corresponding observed $V_n$, with an intercept. Compare with $d n^{-a}\mathbb E\psi'(X_M)$ using the observed average slope of the probe and $\gamma_n$. The reported regression standard errors use independent matrices as units and do not account for uncertainty in this comparison value.

| Input | $n,p$ | Matrices × flips | Slope | SE | Leading approximation |
| --- | ---: | ---: | ---: | ---: | ---: |
| Unit | 32,16 | 600 × 256 | −.038142 | .001015 | −.059748 |
| Raw | 32,16 | 600 × 256 | −.174534 | .003242 | −.191950 |
| Unit | 64,32 | 600 × 256 | −.025795 | .000758 | −.033152 |
| Raw | 64,32 | 600 × 256 | −.141456 | .002221 | −.152549 |
| Unit | 128,64 | 400 × 128 | −.013798 | .001163 | −.019058 |
| Raw | 128,64 | 400 × 128 | −.120084 | .002245 | −.122789 |

The exact identity agrees closely with the direct measurement. The asymptotic coefficient overstates the observed magnitude in all six regressions, especially for normalized columns. The tables check smooth functions at moderate dimensions. They do not verify the uniform CDF or quantile limits. The [separate checks](check_edge_signs.py) cover exact beta moments, Dirichlet polynomial covariances, tangent gradients, sign averaging and generalized eigenvalue comparisons.

```python
import numpy as np
from edge_signs import modifiers, leading_shifts

g = np.random.default_rng(108).standard_normal((128, 64))
print(modifiers(g))       # Z and Y
print(leading_shifts(g))  # correlation and raw eigenvalue displacements
```

## 5. Prior work and limitations

For unit columns the [maximal correlation comparison](edge-dependence.md) asks what survives when the threshold indicator may be replaced by any test of variance one. The candidate leading constant then uses the Fisher information of the limiting location family. The CDF argument alone cannot justify that step.

[Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) and [FlipPA.jl](https://github.com/dahong67/FlipPA.jl/blob/148ed86e06fd2eab4e129f0a98364b93d7015b31/src/FlipPA.jl#L90-L92) motivate the conditional reference. [Bao, Pan and Zhou](https://arxiv.org/abs/1110.5208) and [Pillai and Yin](https://arxiv.org/abs/1112.2381) establish correlation edge laws. [Hu, Wang, Zhang and Zhou](https://arxiv.org/abs/2301.11718) include a largest-eigenvalue approximation for permutation parallel analysis. Their sampling-without-replacement framework covers data outside the spherical model used here. The present question asks for the first random difference from the exact unconditional CDF under entrywise flips.

[Klartag's random-basis averaging](https://arxiv.org/pdf/math/0312064#page=8) is an important precursor to the [sphere projection bound](orbit-proof.md). Related joint-limit work includes [linear statistics and the Wigner edge](https://arxiv.org/abs/2210.07878), [sample covariance outliers and linear statistics](https://arxiv.org/abs/2009.11010), and [extreme covariance entries and the Frobenius norm](https://arxiv.org/abs/2302.13914). Independence at leading order alone would not give the smaller covariance in (3) of [the pair calculation](edge-pairs.md).

This is a hand-proof draft. The [audit of the coupling](edge-balls.md) and [two derivations of the unit-column translation](edge-translation.md) address the whole CDF separately from the smooth probe. Later notes treat [permutation corrections](permutation-curvature.md) and [optimal translation and scale for unit columns](edge-sign-affine.md). Heterogeneous raw covariance profiles remain open here. No priority claim is made.
