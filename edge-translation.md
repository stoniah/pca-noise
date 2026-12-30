# How accurately does a single shift reproduce the sign-flip CDF?

**Hand proof · 30 December 2026**

[Main theorem](edge-signs.md) · [Edge density](edge-density.md) · [Pair coefficient](edge-pairs.md) · [Numerical probes](simulate_edge_density.py)

For independent uniform unit columns, the leading sign correction can be applied directly to the **exact fresh-direction distribution**. This yields a quantitative error bound even without a rate for its Tracy–Widom approximation.

## 1. Statement

Use $p/n\to\gamma\in(0,\infty)$ and $X=(\lambda_{\max}(U^\top U)-b_n)/h_n$ as in [the sign theorem](edge-signs.md), with CDF $F_n$ and exhaustive conditional entrywise sign CDF $F_n^*$. Put
$$
N=\binom p2,\qquad
Z_n=\frac{n+2}{2\sqrt{(n-1)N}}
\sum_{j<k}\left(n\sum_i U_{ij}^2 U_{ik}^2-1\right),\qquad
m_n=2 b_n\sqrt{p/n}.
$$
Define the shifts in standardized and eigenvalue units respectively by
$$
D_n=d_n Z_n,\qquad d_n=\frac{m_n}{h_n\sqrt{(n-1)N}},\qquad
\Delta_n=h_n D_n .
$$
Here $d_n\asymp n^{-5/6}$ and $Z_n$ has mean zero, variance one and bounded moments of each fixed order by the [Gaussian polynomial lift](orbit-cdf.md).

**Theorem.** For the whole CDF,
$$
\left\|\sup_x |F_n^*(x)-F_n(x-D_n)|\right\|_2=O(n^{-1}).
\tag{1}
$$
For generalized inverse CDFs $Q_C^*,Q_C$ of the original **eigenvalue**, and any fixed $0<\epsilon<1/2$,
$$
\left\|\sup_{\epsilon\le u\le1-\epsilon}
|Q_C^*(u)-Q_C(u)-\Delta_n|\right\|_2=O_\epsilon(n^{-5/3}).
\tag{2}
$$
The shift $\Delta_n$ has order $n^{-3/2}$ in second norm. One may use the [calculator's](edge_signs.py) expression $2\sqrt2\,b_n Z_n/(n\sqrt p)$ in its place. The ratio of the two deterministic coefficients is $\sqrt{np/((n-1)(p-1))}=1+O(n^{-1})$. For (1) divide the eigenvalue shift by $h_n$ and use the bounded density below.

These are upper bounds for the residual at comparable dimensions. The [triangle calculation](edge-triangle.md) subsequently sharpens the CDF residual to exact order $n^{-4/3}$ and identifies its leading fluctuation. Its [central quantile corollary](edge-triangle.md#central-quantiles) also sharpens (2). Sharpness with two columns for [general Gram statistics](orbit-cdf.md) does not give a lower bound here. Monte Carlo error, non-spherical noise, deflation and raw Gaussian data are outside (1)–(2).

## 2. First proof using the density

Write $f_n$ for the density of $X$ and $g_n$ for the density weighted by $M$ in [the density theorem](edge-density.md). The [pair expansion](edge-pairs.md) and its exact weighted identity give
$$
F_n^*(x)-F_n(x)=-D_n\, g_n(x)/m_n+R_n(x).
\tag{3}
$$
In fact the pair coefficient is $a_n=-c_n g_n/(h_n\sqrt N)$ with $c_n=\sqrt{(n+2)/(2(n-1))}$. The projection brings in $\sqrt{2/(n+2)}Z_n$. The [low and high degree bounds](orbit-cdf.md) split $R_n=B_n+H_n$ with
$$
\left\|\sup_x|B_n(x)|\right\|_4=O(n^{-1}),\qquad
\left\|\sup_x|H_n(x)|\right\|_2=O(n^{-3/2}\log n).
\tag{4}
$$
Here $B_n$ contains all remaining degrees through eight. The stronger fourth norm on that part will be used for quantiles.

By [density comparison](edge-density.md), $f_n$ is uniformly bounded and $g_n/m_n=f_n+O(\eta)$ uniformly with $\eta=n^{-1/2}\log n$. Further,
$$
|g_n(x)-g_n(y)|\le C n^{1/3}|x-y|^{3/4}.
$$
Indeed $g_n$ is $-h_n\sqrt N/c_n$ times $\mathbb E[S1_{\{X\le x\}}]$ at threshold $x$, with $\|S\|_4=O(1)$ for the standardized second spectral moment. Use Hölder and the bounded density. Integrating between $x-t$ and $x$ for either sign of $t$ gives
$$
\sup_x|F_n(x-t)-F_n(x)+t\,g_n(x)/m_n|
\le C(\eta |t|+n^{1/3}|t|^{7/4}).
\tag{5}
$$
For $t=D_n$ the right side is $O(n^{-9/8})$ in fourth norm. Equations (3)–(5) prove (1). In particular this compares two CDFs directly, without estimating a density from randomized samples.

## 3. A second route to (1) without a density limit for normalized columns

It is useful to isolate the dependence on [the ball argument](edge-balls.md). This proof of (1) uses its coarse Gaussian coupling through Section 3 and the Gaussian upper bounds. It needs neither a left-tail probability lower bound nor the sphere-to-ball step, the negative moments or a density for $X$.

**Coarse interval bound.** For $w=n^{-1/50}$ every interval $I$ in standardized units with length $w$ satisfies $\Pr(X\in I)\le Cw$. To see this, write $W=G^\top G/n$ with iid standard Gaussian entries in $G$. On the ordered positive cone, the joint density of the $k=\min(n,p)$ singular values $s_i$ of $G/\sqrt n$ is proportional to
$$
\exp(-n\sum_i s_i^2/2)\prod_i s_i^{|n-p|}
\prod_{i<j}(s_i-s_j)(s_i+s_j),
$$
by the [real Laguerre density, equation (1.9)](https://arxiv.org/pdf/math/0607331#page=5). It is log-concave, including at the square aspect ratio. Hence the density of $(s_1-\sqrt{b_n})/h_n$ is log-concave by [marginalization](https://arxiv.org/abs/1404.5886). Its supremum stays bounded by the nondegenerate weak limit. Indeed choose two fixed separated bounded intervals of positive limiting mass. Each contains a point with density bounded below. For any third point of high density, one of these two points is at least half the separating distance away. On half the segment from the high point the density is at least the geometric mean of the two values. Integrating bounds the high value. The weak limit here follows from the real Laguerre edge limit and the square-root transformation.

Thus $X_W=(s_1^2-b_n)/h_n$ has interval probability at most a constant times interval length for intervals inside $[-2\log n,2\log n]$, by the bounded change of variables there. On $[-\log n,\log n]$ the comparison in [equation (4) of the coupling](edge-balls.md) costs $n^{-69/100}/h_n=O(n^{-7/300})=o(w)$ in threshold and an exponentially small probability. Outside that window the normalized-column tail probabilities are superpolynomially small by the same comparison and Gaussian upper bounds. This proves the coarse bound.

Log-concavity in classical ensembles has substantial precedent, including [work on Coulomb gases and Tracy–Widom laws](https://arxiv.org/pdf/2412.15116#page=11). Using singular values here avoids a negative exponent of the squared variables in the real square case.

**Two applications of the weighted identity.** At first use just $g_n=-h_n\sqrt N a_n/c_n$ and the high-probability estimate $|M-m_n|\le C\eta$ from [the pair calculation](edge-pairs.md). On every interval $I$ of length $w$, the average of $g_n$ is bounded since $\int_I g_n=\mathbb E[M1_{\{X\in I\}}]$, $M\le p^2$ and $\Pr(X\in I)\le Cw$. The oscillation there is at most $C n^{1/3}w^{63/64}$ by $\|S\|_{64}\le C$. Hence
$$
\|g_n\|_\infty\le C n^{1/3-1/64}.
$$
On any interval $J$ of length $d_n|z|$, write $P_J=\Pr(X\in J)$. The lower bound on $M$ away from a superpolynomial exception now gives
$$
P_J\le C n^{-1/2-1/64}|z|+O_K(n^{-K})
$$
for any fixed $K$. Also the oscillation of $g_n$ there is at most $C n^{1/3}P_J^{63/64}$. On taking $J$ between $x-d_n z$ and $x$, the absolute error of replacing $P_J$ by $d_n |z|\,g_n(x)/m_n$ is at most
$$
C\eta P_J+C d_n |z|\,n^{1/3} P_J^{63/64}+O_K(n^{-K}).
$$
All bounds hold simultaneously for deterministic $x,z$. Substitute $z=Z_n$ into the resulting deterministic functions, taking $K$ large. Since $(1/2+1/64)(63/64)>1/2$, the last display is $o(n^{-1})$ in second norm uniformly over $x$. This again proves (1) by (3)–(4). The argument never conditions the law defining $P_J$ on the realized $Z_n$.

## 4. Generalized inverses in second norm

Let $E_n$ be the supremum inside (1). By (3)–(5) it is bounded by the sum of an $O_{L^4}(n^{-1})$ term and an $O_{L^2}(n^{-3/2}\log n)$ term. For fixed $\epsilon$,
$$
\Pr(E_n>\epsilon/2)=O_\epsilon(n^{-3}\log^2 n).
$$
Let $q_n,q_n^*$ be the standardized quantiles. If $E_n\le\epsilon/2$, then for $u\in[\epsilon,1-\epsilon]$,
$$
q_n(u-E_n)+D_n\le q_n^*(u)\le q_n(u+E_n)+D_n .
$$
This follows directly from the inverse definition, even when $F_n^*$ has atoms. The fresh quantiles of levels in $[\epsilon/2,1-\epsilon/2]$ lie in a fixed compact interval by weak convergence. The density there stays bounded below by [uniform density convergence](edge-density.md) and positivity of $f_1$. Thus the standardized error on this event is at most $C_\epsilon E_n$.

For the exceptional event, $\mathbb E |X|^8=O(1)$ by the [upper bounds on both tails](edge-balls.md) through $\log n$ and the polynomial range of $X$ beyond it. The eighth moment of $\sup_{\epsilon\le u\le1-\epsilon}|q_n^*(u)|$ is at most $\epsilon^{-1}\mathbb E|X|^8$. Indeed a positive conditional quantile has conditional mass at least $\epsilon$ on or above it, and analogously for a negative one. The unconditional law after sign flips equals that of $X$. The shift also has bounded eighth moment. Hölder therefore bounds the exceptional contribution to the second norm by $O_\epsilon((n^{-3}\log^2 n)^{3/8})=o(n^{-1})$. The overall bound in standardized units is $O_\epsilon(n^{-1})$. Multiplication by $h_n$ proves (2).

## 5. A finite-dimensional stress test

For fixed $x$, compare the observed and translated coefficients
$$
A(x)=-\mathbb E[Z_n F_n^*(x)],\qquad
T(x)=-\mathbb E[Z_n F_n(x-D_n)].
$$
They measure one direction of CDF error. By Cauchy–Schwarz, $|A(x)-T(x)|$ lower bounds the root mean square error in (1). These probes do not estimate the supremum.

For $A$, sign invariance of $Z_n$ gives $-\mathbb E[Z_n 1_{\{X\le x\}}]$. Average the score over a common Haar rotation given the Gram matrix. For a pair of fixed unit vectors with inner product $t$, the expected overlap of their squared entries in a random basis is $(1+2t^2)/(n+2)$ by sphere moments. Hence $\mathbb E[Z_n\mid U^\top U]=\sqrt{2/(n+2)}S$. The script uses this conditional mean and subtracts $1/2$ from the indicator. For $T$, use an independent score $Z'$ and the observation $Z'(1_{\{X\le x\}}-1_{\{X+d_n Z'\le x\}})$. Each independent pair of matrices contributes the average over the two possible role assignments. Standard errors are for the paired difference.

| $n$ | $p$ | Independent pairs | $x$ | Observed $A$ | Translated $T$ | Difference | SE |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 12 | 40,000 | -2 | 0.088130 | 0.176829 | -0.088699 | 0.001893 |
| 24 | 12 | 40,000 | -1 | 0.042667 | 0.087981 | -0.045314 | 0.001605 |
| 24 | 12 | 40,000 | 0 | 0.008144 | 0.019748 | -0.011604 | 0.000980 |
| 64 | 32 | 18,000 | -2 | 0.044657 | 0.063043 | -0.018386 | 0.001733 |
| 64 | 32 | 18,000 | -1 | 0.026194 | 0.034328 | -0.008134 | 0.001364 |
| 64 | 32 | 18,000 | 0 | 0.008597 | 0.009862 | -0.001265 | 0.000840 |
| 128 | 64 | 9,000 | -2 | 0.026737 | 0.032661 | -0.005924 | 0.001776 |
| 128 | 64 | 9,000 | -1 | 0.017696 | 0.020790 | -0.003094 | 0.001459 |
| 128 | 64 | 9,000 | 0 | 0.006670 | 0.007127 | -0.000457 | 0.000934 |
| 48 | 48 | 14,000 | -2 | 0.049030 | 0.071933 | -0.022903 | 0.002124 |
| 48 | 48 | 14,000 | -1 | 0.029506 | 0.039397 | -0.009890 | 0.001642 |
| 48 | 48 | 14,000 | 0 | 0.008486 | 0.012008 | -0.003522 | 0.001080 |
| 40 | 60 | 14,000 | -2 | 0.054140 | 0.082725 | -0.028585 | 0.002292 |
| 40 | 60 | 14,000 | -1 | 0.032138 | 0.046776 | -0.014638 | 0.001879 |
| 40 | 60 | 14,000 | 0 | 0.010284 | 0.011132 | -0.000847 | 0.001095 |

The shift overpredicts the coefficient in all 15 point estimates. At $n=24,p=12,x=-2$ it is about twice the observed value. At $n=128,p=64,x=-2$ the discrepancy is still more than three estimated standard errors. At $x=0$ in that design it is smaller than one. The three thresholds within each design are correlated. This is a warning against treating the asymptotic approximation as a finite-sample calibration. The theorem supplies neither a small explicit constant nor a lower bound for the error order at the spectral edge.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B simulate_edge_density.py
```

[Simulation source](simulate_edge_density.py) · [Algebra and scaling checks](check_edge_density.py) · [Literature comparison](edge-density.md)
