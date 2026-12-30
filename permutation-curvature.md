# The best translation of the permutation edge reference

**Hand proof · 30 December 2026**

[First shift](edge-permutation.md) · [Local signed estimate](edge-transport.md) · [Trace notation](trace-generator.md) · [Exact pair subtraction](edge-sixth.md) · [Tests](check_curvature.py) · [Experiment](simulate_curvature.py)

After shifting the largest-root distribution by the first permutation correction, the same random fourth-moment score appears a second time. This time it multiplies the derivative of the limiting density. Even optimizing the shift separately for every matrix leaves an error of order $n^{-11/3}$.

## 1. Statement

Use the [two spherical models and fourth-moment score $V$](edge-permutation.md#1-models-score-and-statement). Average independent permutations within centered unit columns in the sum-zero space of $n+1$ rows, or independent signed permutations within unit columns in $n$ rows. Directions are independent uniform on their respective spheres. Write $P$ for exhaustive averaging, $U$ for the matrix of columns, $C=U^\top U$, $t_j=\operatorname{tr} C^j$ for $j\ge1$ and
$$
g=p/n\to\gamma\in(0,\infty),\quad b=(1+\sqrt g)^2,\quad
\sigma=b^{2/3}g^{-1/6},\quad h=\sigma n^{-2/3},\quad \alpha=1/(nh).
$$
For $\lambda=\lambda_{\max}(C)$ and $X=(\lambda-b)/h$ let $F$ be the exact fresh CDF of $X$, $f_n$ its density and $F^*(x)=P1_{\{X\le x\}}$. Write $f_1$ for the real Tracy–Widom density. Define
$$
\begin{aligned}
N&=\binom p2,\quad d_4=\binom{n+3}4-\binom{n+1}2,\quad
u=\sqrt{N\frac{24(n-1)(n+1)}{n(n+2)^2(n+4)^2(n+6)}},\\
Q&=\frac1u\sum_{i<j}\left(C_{ij}^4-\frac6{n+4}C_{ij}^2+\frac3{(n+2)(n+4)}\right),\qquad P Q=V/\sqrt{d_4},\\
D&=\frac{2u\alpha b}{g^{5/2}} P Q,\qquad
a=\frac{\alpha b}{\sqrt g},\qquad
Da=e_n V,\quad e_n=\frac{2u\alpha^2 b^2}{g^3\sqrt{d_4}}.
\end{aligned}
$$
Here $Q$ is the unit fourth harmonic pair, $V$ has variance one, bounded moments of each fixed order and limit $(G^2-1)/\sqrt2$ for standard normal $G$. Equivalently $2u P Q=P t_4-\mathbb E t_4$ by [the degree cutoff](permutation-residual.md#1-statement) and the pairing below. We have $u\sim 2\sqrt3\,g/n$, $e_n\sim24\sqrt2\,b^2 n^{-11/3}/(\sigma^2 g^2)$. The deterministic coefficient of $V$ in the [earlier shift](edge_permutation.py) divided by $h$ differs from that in $D$ by a relative $O(1/n)$, immaterial here.

**Theorem.** With second norm over the original columns,
$$
\left\|\sup_x |F^*(x)-F(x-D)-e_n V f_1'(x)|\right\|_2=o(e_n).
\tag{1}
$$
In particular for the best translation and a deterministic constant $K_*$,
$$
\begin{aligned}
\mathcal R&=\inf_{t\in\mathbb R}\sup_x|F^*(x)-F(x-t)|,\qquad
K_*=\min_{c\in\mathbb R}\|f_1'+c f_1\|_\infty>0,\\
\|\mathcal R-e_n |V|K_*\|_2&=o(e_n).
\end{aligned}
\tag{2}
$$
The corresponding constant for just $D$ is $\|f_1'\|_\infty$. Both give sharp orders in expectation too. This concerns the full conditional reference with equal column lengths. A finite Monte Carlo CDF or a Tracy–Widom replacement of $F$ has its own error. The [smaller residual of order $n^{-16/3}$](edge-sixth.md) requires removing the whole population fourth-pair coefficient. A [subsequent finite Gaussian comparison](edge-normalization.md#4-a-check-on-the-whole-permutation-cdf) recovers both orders with a single Wishart density evaluated halfway through the normalization shift.

## 2. Raising the precision of the spectral projection

Use $\mathcal E$ for conditioning on the spectrum and $L=-\Delta/(2n)$ on the product of spheres. Use the centered monic Chebyshev traces $F_j$, Hermite products $W_\rho$, squared norm constants $V_\rho$ and distinct-label sums $D_\rho$ of [the trace argument, equations (4)–(7)](trace-generator.md#2-a-calculation-on-the-product-of-spheres). Here parts are at least two, $W_{(4)}=F_4$, $W_{(2,2)}=F_2^2-4g^2$, $F_2=t_2-\mathbb E t_2$. For every fixed weight $d=|\rho|$,
$$
\|\mathcal E D_\rho-W_\rho\|_2=O(n^{-1}).
\tag{3}
$$
Indeed, the unconditioned difference has norm $O(n^{-1/2})$ by trace equation (6). The component of $W_\rho$ of total harmonic degree below $2d$ has norm $O(n^{-1})$ by $\|(L-d)W_\rho\|_2=O(n^{-1})$. On each block of total degree $s\le2d$ the eigenvalue is $s/2+O_d(n^{-1})$, and degrees here are even. At degree $2d$ the difference uses fewer than $d$ active labels, since the component with $d$ labels is exactly $D_\rho$. Group by the number $k$ of active labels. Each group is a symmetric sum with a separately centered kernel, so [the reflection bound](orbit-reflection.md#1-degree-and-number-of-columns) gains $O(n^{-(d-k)/2})$ after conditioning. Since $W_\rho$ is spectral this proves (3).

Apply [the reflection identity (4)](orbit-reflection.md#3-raising-the-number-of-active-columns) to $Q$ until four or five labels are active. Before conditioning, the replacement terms have norms $O(n^{-1})$ and $O(n^{-3/2})$ respectively by orthogonality of distinct sets and the original $O(\sqrt N)$ prefactor on a unit kernel average. At four labels keep the all-quadratic part. It is a combination of $D_{(4)},D_{(2,2)}$ with coefficients $O(n^{-1})$ by [cycle spanning and the Gram bound](trace-generator.md#3-checking-the-projection-by-counting-cycles). Use (3) on it. The remaining four-label terms have degree at least ten, as do the five-label terms. Apply trace equation (7) with $d=5$ to each after normalization, giving
$$
\mathcal E Q=A_4 F_4+A_{22} W_{(2,2)}
+\sum_{|\tau|=5} B_\tau W_\tau+O_{L^2}(n^{-2}),\qquad
B_\tau=O(n^{-3/2}).
\tag{4}
$$
For four labels the projection itself gains $n^{-1/2}$ by the degree bound, and the approximation error gains $n^{-1}$. For five labels the error gains $n^{-1/2}$. These steps allow unbounded harmonic degrees after reflection.

The exact pairings with $F_4,W_{(2,2)}$ are $2u,4u$. Only the two alternating walks on a given pair in $t_4$ can supply degree four at both ends. In $F_2^2$ both ordered edges must use that pair, in four orientations. Lower terms vanish. Pair (4) with these spectral products using trace equation (5). Off-diagonal errors are $O(n^{-1})$ in the Gram matrix and the two leading squared norms are $8g^4,32g^4$ up to $O(n^{-1})$. Hence
$$
A_4=u/(4g^4)+O(n^{-2}),\qquad A_{22}=u/(8g^4)+O(n^{-2}).
\tag{5}
$$
Stopping with an $O_{L^2}(n^{-3/2})$ error in (4) would lose the effect of interest.

## 3. Recovering the full CDF

Put $a_H(x)=\mathbb E[H1_{\{X\le x\}}]$, $\partial H=\nabla H\cdot\nabla\lambda$. For either weight-four product $H$, use [the signed measure identity](trace-generator.md#4-local-signed-masses-at-the-edge)
$$
-a_{LH}(x)\,dx=(\alpha/2)\mathbb E[\partial H\,1_{\{X\in dx\}}].
$$
Convolve with the [kernel $K_w$](edge-transport.md#1-statement) at $w=n^{-1}$. On the left replace $LH$ by $4H$ at cost $O(n^{-1})$. Returning to the unsmoothed $a_H$ costs $O(w^{7/8})$ by bounded eighth moments and [bounded density](edge-density.md). On the right replace $\partial F_j$ by $c_j=4j^2 b g^{(j-1)/2}$, retaining the factor $2F_2$ for the square. By trace equation (8) and Hölder the error before multiplication by $\alpha$ is $O(n^{-1/2+1/1000+1/32})=o(\alpha)$, using the 32nd norm of the product error and $\|K_w(x-X)\|_{32/31}=O(n^{1/32})$.

The [weighted density comparison](edge-translation.md#2-first-proof-using-the-density) gives, for a choice of density version,
$$
|f_n(x+t)-f_n(x)|\le C(n^{-1/2}\log n+n^{1/3}|t|^{3/4}).
$$
Thus $K_w*f_n=f_n+o(\alpha)$. For the square use [the signed small-interval estimate (1)](edge-transport.md), which gives $\mathbb E[F_2 K_w(x-X)]=-\alpha c_2 f_1'(x)/4+o(\alpha)$. The two results are uniform,
$$
\begin{aligned}
a_{F_4}(x)&=-8\alpha b g^{3/2} f_n(x)+o(\alpha^2),\\
a_{W_{(2,2)}}(x)&=16\alpha^2 b^2 g f_1'(x)+o(\alpha^2).
\end{aligned}
$$
All the weight-five pairings are $O(\alpha)$ by trace equation (9). Their total contribution $O(n^{-3/2}\alpha)$ is $o(n^{-5/3})$. Combining (4)–(5) gives
$$
a_Q(x)=-2u\alpha b g^{-5/2} f_n(x)+2u\alpha^2 b^2 g^{-3} f_1'(x)+o(n^{-5/3}).
\tag{6}
$$
Multiply by $P Q$. The [other orbit contributions](permutation-residual.md#1-statement) cost $O(n^{-5})$ in second norm of the supremum. The density modulus bounds the uniform Taylor error for $F(x-D)$ by $C(n^{-1/2}\log n\,|D|+n^{1/3}|D|^{7/4})$, which is $o(e_n)$ in second norm. This proves (1).

One may replace $f_1'$ in (1) by $[F(x+\delta)-2F(x)+F(x-\delta)]/\delta^2$ for $\delta=n^{-1/10}$. Indeed [the Gaussian comparison](edge-transport.md#5-derivative-on-the-broader-scale) changes this by $O(n^{-1/3+10/1000}\delta^{-2})=o(1)$. For the Gaussian largest root this difference averages its density derivative with a triangular kernel on $|x|\le\log n$, and outside this interval the tail bound suffices. The resulting signed correction need not yield a monotone function.

### Optimization over all translations

The minimum defining $K_*$ exists by continuity and coercivity. It is positive since an everywhere exponential density cannot integrate to one on the line. The [derivative estimate](edge-transport.md#5-derivative-on-the-broader-scale) gives boundedness and decay. The supremum over thresholds can use rationals by right continuity, and the infimum over shifts can too by uniform continuity of $F$.

Let $R_0$ be the loss at $D$. By (1), $R_0/e_n$ is tight with uniformly integrable squares. Any shift $t$ doing at least as well has $\|F(\cdot-D)-F(\cdot-t)\|_\infty\le 2R_0$. For small enough $R_0$ this forces $|t-D|\le C R_0$ by the uniform positive density lower bound on a fixed central interval. For all such shifts uniformly,
$$
F^*(x)-F(x-t)=e_n V f_1'(x)+(t-D)f_1(x)+o_{\mathbb P}(e_n)
$$
in supremum norm, by (1), $D=o_{\mathbb P}(1)$, uniform convergence of $f_n$ and uniform continuity of $f_1$. Taking distance to the span of $f_1$ gives the lower bound. For the upper bound apply the same Taylor estimate directly at $t=D+e_n V c_*$ for a minimizer $c_*$. This proves (2) in probability after division by $e_n$. Domination by $R_0/e_n+K_*|V|$ upgrades it to second norm.

## 4. A separate variance calculation

Write $\bar\lambda=\mathbb E\lambda$, $Y=(\lambda-\bar\lambda)^2$. Without integrating any uniform CDF remainder,
$$
\mathbb E[QY]=\frac{4u b^2}{n^2 g^3}+o(n^{-3}),\qquad
P\lambda^2-(P\lambda)^2-\operatorname{Var}(\lambda)=2h^2 Da+o_{L^2}(n^{-5}).
\tag{7}
$$
Indeed $\|\lambda-\bar\lambda\|_q=O_q(h\log n)$ for fixed finite $q$ by the edge tails and operator moment bounds. For any of the trace products,
$$
\langle L W_\rho,Y\rangle=n^{-1}\mathbb E[(\lambda-\bar\lambda)\partial W_\rho].
$$
Replacing $L W_\rho$ by $|\rho|W_\rho$ costs $O(n^{-1}h^2\log^2 n)=o(n^{-2})$. The constant part of $\partial F_4$ cancels and the derivative error costs $O(n^{-3/2+1/1000}h\log n)=o(n^{-2})$, also after multiplication by $F_2$. Since $L F_2=2 F_2$ exactly, $\mathbb E[F_2\lambda]=c_2/(4n)+o(n^{-1})$. Thus $\langle F_4,Y\rangle=o(n^{-2})$ and $\langle W_{(2,2)},Y\rangle=c_2^2/(8n^2)+o(n^{-2})$. Weight-five pairings are $O(h\log n/n)$ by the same identity. The remainder in (4) costs $O(n^{-2}h^2\log^2 n)$. This proves the first assertion by (5).

For $P Y-\mathbb E Y$ the [spectral residual bound](permutation-residual.md#1-statement) costs $O(n^{-5}h^2\log^2 n)$ beyond the pair. To center at the conditional mean, the leading term of $P\lambda-\bar\lambda$ has fourth norm $O(n^{-4})$ by [the mean calculation](trace-generator.md#4-local-signed-masses-at-the-edge) and bounded moments of $V$. The residual has second norm $O(n^{-5}h\log n)$ and 16th norm $O(h\log n)$ by contraction and the same pair estimate. Interpolating with weight $3/7$ on the second norm gives a squared fourth norm $O(n^{-30/7}h^2\log^2 n)=o(n^{-5})$. Subtracting $(P\lambda-\bar\lambda)^2$ therefore proves (7).

### An exact boundary check

At $p=2$ let $T=|C_{12}|$, $\mu=\mathbb E T$ and write $L_4$ for the monic quartic inside $Q$. Then $\lambda=1+T$. For $m_j=\mathbb E T^j$, sphere integration gives $m_{j+2}=(j+1)m_j/(n+j)$. The even terms in $Y$ pair to zero, so
$$
\mathbb E[QY]=-2\mu\,\mathbb E[T L_4(T)]/u
=\frac{2\mu^2(n-1)}{u(n+2)(n+3)(n+4)}.
$$
Here $\partial Q=2(1-T^2)L_4'(T)/u$ almost surely. The same recurrence gives $\mathbb E[T\partial Q]=0$ and $\mathbb E[\partial Q]=-8\mu(n-1)/(u(n+3)(n+4))$, verifying the gradient formula below independently. Since $\sqrt n\,\mu\to\sqrt{2/\pi}$ by the Gaussian representation and bounded second moments, the ratio to the extrapolated leading term of (7) tends to $1/(3\pi)$, far from one. The positive limiting aspect ratio matters. [Rational tests](check_curvature.py) cover 101 dimensions.

## 5. How reliable is the leading variance term?

[Simulation](simulate_curvature.py) divides the first pairing in (7) by its predicted leading term. Because $-\Delta Q=8(n+2)Q$, a second estimator uses $2\operatorname{Cov}(\lambda,\partial Q)/(8(n+2))$ by spherical integration by parts (IBP). The direct estimate uses the unbiased third joint cumulant on the same independent matrices. Parentheses give estimated standard errors from the empirical influence functions, paired for the difference.

```text
n p N   IBP ratio (SE)    direct minus IBP (SE)
8 4 262144 0.078877 (0.000440) -0.000412 (0.001381)
16 8 262144 0.180640 (0.001107) 0.002088 (0.004335)
32 16 65536 0.389911 (0.004991) 0.009723 (0.025832)
64 32 32768 0.686900 (0.013692) -0.114794 (0.117245)
128 64 8192 1.084844 (0.051387) 0.634580 (0.744992)
32 32 16384 0.517761 (0.015449) 0.024840 (0.127767)
16 32 16384 0.402779 (0.012433) 0.142263 (0.102614)
```

At $16\times8$ the leading term overstates the estimate more than fivefold. At $128\times64$ the direct estimate is too noisy to resolve a moderate discrepancy. These probes test a moment, leaving the uniform asymptotics to the proof. Run `python3 -B simulate_curvature.py` with NumPy, `python3 -B check_curvature.py` for exact checks and `python3 -B -c "from check_curvature import numerical; numerical()"` for finite differences.

## 6. Comparisons and limits

[Dobriban](https://arxiv.org/abs/1710.00479) studies permutation parallel analysis. [FlipPA](https://github.com/dahong67/FlipPA.jl/blob/148ed86e06fd2eab4e129f0a98364b93d7015b31/src/FlipPA.jl#L123-L131) draws separate column permutations. [Hu, Wang, Zhang and Zhou](https://arxiv.org/pdf/2301.11718#page=4) give finite-population edge universality and comparison bounds that allow threshold displacements. [Klartag](https://arxiv.org/pdf/math/0312064#page=8) gives the single-sphere projection precedent. See also [the Gaussian transport comparison](edge-transport.md#6-independent-checks-and-limitations) and [trace fluctuations](trace-generator.md#5-checks-and-precedents). The specific question here is the first conditional distortion beyond translation of the exact spherical reference. Priority is unresolved. The proof gives no finite-dimensional accuracy guarantee and does not address heterogeneous lengths or nonspherical noise.
