# What column normalization subtracts at the spectral edge

**Hand proof · 30 December 2026**

**Later audit.** The [two-shift profile argument](edge-sign-profile.md) sharpens the normalization and conditional sign bounds. A [separate contraction estimate](edge-contraction.md) checks the global Gaussian density comparison.

[Finite averaging proof](edge-averaging.md) · [Permutation curvature](permutation-curvature.md) · [Exact checks](check_normalization.py) · [Paired experiment](simulate_normalization.py)

Normalizing every column of a white Gaussian matrix lowers the largest Gram root by $2b/(n\sqrt g)$ to first order **in mean**. The same translation works for both the CDF and the density, uniformly through the tails, to an error smaller than the first correction. The random change on a single coupled matrix need not concentrate at this value.

There is a second use for the calculation. The permutation fluctuation to two orders uses the Gaussian edge density evaluated **halfway** between the raw and normalized thresholds. This independently checks the sign and factor of the derivative term in the [best-translation calculation](permutation-curvature.md).

## 1. Statement

Let $G$ have $n$ rows and $p$ columns of independent real standard Gaussian entries. Write
$$
W=G^\top G/n,\quad D=\operatorname{diag}(W),\quad C=D^{-1/2} W D^{-1/2},
\qquad g=p/n\to\gamma\in(0,\infty).
$$
Here $D$ is a diagonal matrix. If sample means were subtracted from $n+1$ rows, take $n$ to be the remaining dimension and divide the covariance by $n$. Define
$$
\begin{gathered}
b=(1+\sqrt g)^2,\quad h=b^{2/3}g^{-1/6}n^{-2/3},\quad
\alpha=(nh)^{-1},\quad a=\alpha b/\sqrt g,\\
\lambda=\lambda_{\max}(C),\quad y_1=\lambda_{\max}(W),\qquad
X=(\lambda-b)/h,\quad Y=(y_1-b)/h.
\end{gathered}
$$
Use $F_C,f_C$ for the CDF and density of $X$ and $F_W,f_W$ for those of $Y$. The standardized displacement is $2a$, of order $n^{-1/3}$.

**Theorem.** For these two exact reference laws,
$$
\begin{aligned}
\mathbb E(\lambda-y_1)&=-2ah+O(n^{-11/10}),\\
\|F_C-F_W(\cdot+2a)\|_\infty+
\|f_C-f_W(\cdot+2a)\|_\infty&=O(n^{-11/30}).
\end{aligned}
\tag{1}
$$
The error exponents are sufficient for separation of the two orders. No optimality for those exponents is proposed. Since $f_C$ converges uniformly to the [real Tracy–Widom density](edge-density.md) $f_1$, the unshifted CDF distance is asymptotic to $2a\|f_1\|_\infty$. This also follows by integrating the translated finite density, which by (1) converges uniformly to $f_1$.

**Conditional consequence.** For the exhaustive [centered or signed permutation CDF](permutation-curvature.md#1-statement) $F^*$, use the actual centered entries in the centered model to compute
$$
S=\frac{\alpha b}{g^{5/2}}(P\operatorname{tr} C^4-\mathbb E\operatorname{tr} C^4).
$$
Here $P$ averages over the orbit. This is the earlier first shift, available from [column fourth moments](edge_permutation.py) via `trace4_change`. We have
$$
\left\|\sup_x\left|F^*(x)-F_C(x)+S f_W(x+a)\right|\right\|_2=O(n^{-37/10}).
\tag{2}
$$
The reference CDF must still be known to high accuracy. Replacing $F_C$ by the shifted $F_W$ using (1) alone introduces an error bound far larger than the conditional fluctuation of order $n^{-10/3}$. The improvement in (2) concerns the coefficient of $S$.

## 2. Averaging the generalized eigenvalue perturbation

Use $V,y,E=V^\top(D-I)V$ and the estimates in [the finite averaging argument](edge-averaging.md#2-spectral-inputs-and-a-check-of-the-weighted-inverse). The $p$ eigenvalues $y_i$ include padded zeros. Take $\epsilon=1/10000$, $\eta=n^{-2/3+\epsilon}$. High probability means failure $O_L(n^{-L})$ for each fixed $L$. In addition to the stated bounds use
$$
T=\sum y_i=p+O(n^\epsilon),\qquad \sum y_i^2=p(1+g)+O(n^\epsilon)
\tag{3}
$$
with high probability. The means are $p$ and $p(1+g+1/n)$ by Gaussian moments. For the second trace the Gaussian squared gradient is $16\operatorname{tr}W^3/n$ with bounded expectation by the Gaussian norm bound. Poincaré and fixed-degree Gaussian hypercontractivity give (3). The first trace also follows from its chi-square law.

### Excluding just the very closest pairs

Set $d=n^{-2/3-3/50}$, $\ell=n^{-2/3-\epsilon}$. Then
$$
\Pr(y_1-y_2<d)=O((d/\ell)^2).
\tag{4}
$$
Indeed, on the good event, such a pair has $|y_2-b|\le\eta/2$. Condition on all positive roots except $y_1$. With $y_1=y_2+s$ its conditional density is proportional to $s R(s)$ for $s>0$ by the [Laguerre joint density](https://arxiv.org/pdf/math/0607331#page=5). For $0<s\le2\ell$,
$$
(\log R)'(s)=\frac{|n-p|-1}{2(y_2+s)}-\frac n2+
\sum_{j=3}^k\frac1{y_2+s-y_j}\ge -C_0 n\sqrt\eta,\qquad k=\min(n,p).
$$
To justify the bound, discard all positive terms from roots above $b-4\eta$ and use [the far sum (3)](edge-averaging.md#2-spectral-inputs-and-a-check-of-the-weighted-inverse) for the other positive roots. Moving the denominator from $b$ costs $O(\eta n\eta^{-1/2})$ by shells. The leading potential cancels. These conditions on $y_2$ and the far roots can be imposed on the conditioned variables alone. They hold whenever the close pair and the original good event occur. Since $\ell n\sqrt\eta=O(1)$, $R(t)\ge c R(s)$ for $0<s<d$ and $\ell\le t\le2\ell$. Compare integrals of $s R(s)$ on these two intervals and add the negligible bad probability. This proves (4), without integrating an inverse squared gap. A [negative-moment check](edge-minor.md#3-checking-the-close-gap-estimate-at-all-small-scales) treats smaller scales and the exceptional set separately.

### Schur complement with an explicit error budget

The gap-free estimate from [the Rayleigh quotient](edge-averaging.md#3-speed-along-a-straight-path) gives $|\lambda-y_1|=O(n^{-1+14\epsilon})$ with high probability.

Work on the good event with $y_1-y_2\ge d$. Write $J=\{2,\ldots,p\}$, $B=\operatorname{diag}_J(y_1-y_i)$, $e=E_{J1}$. On the near set of $O(n^{2\epsilon})$ labels the inverse denominators are at most $1/d$, and outside it use the shell bounds. Thus
$$
\operatorname{tr} B^{-1}=O(n),\qquad
e^\top B^{-1}e=O(n^{-1+8\epsilon}).
$$
By [the block interpolation estimate (4)](edge-averaging.md#2-spectral-inputs-and-a-check-of-the-weighted-inverse),
$$
\left\|B^{-1/2}\big[(\lambda-y_1)I+\lambda E_{JJ}\big]B^{-1/2}\right\|
\lesssim n^{-1+14\epsilon}/d+n^{-0.105}=O(n^{-0.105}).
$$
Invertibility forces the top component of the eigenvector to be nonzero. Eliminate $J$ from the generalized eigenproblem to obtain
$$
\lambda-y_1=-\lambda E_{11}+\lambda^2 e^\top
[B+(\lambda-y_1)I+\lambda E_{JJ}]^{-1}e.
$$
Replacing the inverse by $B^{-1}$ costs $O(n^{-1+8\epsilon-0.105})$. Replace the outer powers of $\lambda$ by powers of $b$ at cost $O(\eta n^{-1+8\epsilon})$. The near denominators contribute at most $C_0 n^{-2+10\epsilon}/d$. Replacing $y_1$ by $b$ in the far denominators costs $O(n^{-2+8\epsilon}\eta n\eta^{-1/2})$. Consequently
$$
\lambda-y_1=-b E_{11}+b^2\sum_{i\in J:\ y_i<b-4\eta}\frac{E_{1i}^2}{b-y_i}
+O_{L^1}(n^{-11/10}).
\tag{5}
$$
The sum includes zeros. To remove the gap restriction, all three quantities on the good event are bounded individually by $O(n^{-1+14\epsilon})$, even with a close pair, using the far cutoff in (5). Multiply by (4). On the remaining exceptional set the reciprocal distances in (5) are bounded by $1/(4\eta)$, $\lambda\le p$, and $\|W\|$ has bounded fixed moments. This explains the first-norm assertion. An expansion using every inverse gap as an error bound would need different justification.

### Two Haar moments

Conditional on all roots put $\bar y=T/p$, $B_i=y_i-\bar y$, $M_2=\sum B_i^2$. For $i\ne1$, expectation over $V$ gives
$$
\begin{aligned}
\mathbb E_V E_{11}&=\bar y-1+\frac{2B_1}{p+2},\\
\mathbb E_V E_{1i}^2
&=\frac{2M_2+4(B_1^2+B_i^2)-8(B_1+B_i)^2/(p+4)}
{(p+1)(p+2)(p+6)}.
\end{aligned}
\tag{6}
$$
For a Haar row $r$ write $z_r=\sum B_i r_i^2$. The first equality follows from the fourth sphere moments. The off-diagonal entry sums $r_1r_i z_r$ over the rows. For another row $v$, condition on $r$ and use the fourth moment of a uniform vector in $r^\perp$, with projector $I-rr^\top$. This yields
$$
\mathbb E[v_1v_i z_v\mid r]=
\frac{r_1 r_i(3z_r-2(B_1+B_i))}{(p-1)(p+1)}.
$$
Set $m_l=\mathbb E[r_1^2 r_i^2 z_r^l]$. The squared row sum has expectation $p[(1+3/(p+1))m_2-2(B_1+B_i)m_1/(p+1)]$. Weighting by $r_1^2 r_i^2$ costs $1/[p(p+2)]$ and adds one to Dirichlet parameters 1 and $i$ of the squared coordinates. Hence
$$
m_1=\frac{2(B_1+B_i)}{p(p+2)(p+4)},\qquad
m_2=\frac{4(B_1+B_i)^2+2M_2+4(B_1^2+B_i^2)}{p(p+2)(p+4)(p+6)}.
$$
Substitution proves (6). In particular using just a diagonal norm bound would miss the off-diagonal contribution altogether.

### The drift and the random trace

By (3) the second moment in (6) is $2/(np)+O(n^{-3+\epsilon})$ uniformly with high probability. The far sum of inverse denominators in (5) is $n\sqrt g/(1+\sqrt g)+O(n\sqrt\eta)$ by (3) of the averaging argument **including padded zeros**. The restriction $i\in J$ is immaterial on this event. Taking conditional expectations in (5) by contraction, and using polynomial bounds off the event as before, yields
$$
\begin{aligned}
\mathbb E[\lambda-y_1\mid y]
&=-\frac b p(T-p)
+\frac1n\left[-\frac{2b(b-1)}g+\frac{2b^2}g\frac{\sqrt g}{1+\sqrt g}\right]
+O_{L^1}(n^{-11/10})\\
&=-\frac b p(T-p)-\frac{2b}{n\sqrt g}+O_{L^1}(n^{-11/10}).
\end{aligned}
\tag{7}
$$
This proves the mean formula in (1). The positive quadratic term is of the same order as the negative diagonal term. Dropping it would change the answer. The trace term survives conditioning on the roots and cannot be dropped by centering when testing against $Y$.

## 3. From smooth tests to uniform densities

For any bounded twice continuously differentiable test $u$ with bounded derivatives,
$$
|\mathbb E u(X)-\mathbb E u(Y-2a)|
\lesssim n^{-1/3-1/10}\|u'\|_\infty+
n^{-2/3+28\epsilon}\|u''\|_\infty.
\tag{8}
$$
Expand at $Y$ and use (7) for the linear part. The quadratic remainder follows from the gap-free bound on the coupling and polynomial moments on the exceptional set. For the random trace use the exact radial identity
$$
\mathbb E[(T-p)u'(Y)]=\frac{2}{nh}\mathbb E[y_1 u''(Y)].
$$
This follows by gamma integration since $T\sim\chi^2_{np}/n$ is independent of $y_1/T$. After multiplication by $b/(ph)$ this costs $O(n^{-2/3})\|u''\|_\infty$.

Apply (8) to $u(t)=K_\delta(x-t)$ of [the finite averaging lemma](edge-averaging.md#1-models-and-smoothing-claim), $\delta=n^{-1/32}$. Removing the convolutions by (2) there bounds the density error by
$$
O(n^{-2/5}+n^{-1/3-1/10+2/32}+n^{-2/3+28\epsilon+3/32})=O(n^{-89/240}).
$$
Integrate over $[-2\log n,2\log n]$. Both exterior probabilities are smaller than every inverse polynomial by [Gaussian tails](edge-balls.md#1-statement) and the coupling. Since $89/240>11/30$, this proves (1).

### An independent check from the two endpoint derivatives

One can rederive (8) and the mean displacement without computing the off-diagonal Haar variance or evaluating the far inverse sum in (7). Keep the gap and norm estimates. Let $U$ be the matrix of unit column directions and interpolate the squared lengths linearly from their observed values to one. Write
$$
l(t)=\lambda_{\max}\big(U[(1-t)D+tI]U^\top\big),\qquad
R=V^\top(D-I)^2 V .
$$
Here $l(0)=y_1$ and $l(1)=\lambda$. Endpoint simplicity holds almost surely. We claim the trapezoidal identity
$$
\lambda-y_1=\tfrac12(l'(0)+l'(1))+O_{L^1}(n^{-11/10}).
\tag{9a}
$$
This is an estimate on the endpoints, with no Taylor remainder assumed along a path with potentially small gaps.

In the generalized eigenproblem the metric along this interpolation is $V^\top D[(1-t)D+tI]^{-1}V$. Its derivatives at zero and one are $I-V^\top D^{-1}V$ and $E+R$ respectively. Thus on the good event
$$
l'(0)=-b(E_{11}-R_{11})+O(n^{-11/10}),\qquad
l'(1)=-\lambda r^\top(E+R)r
$$
where $r$ is the normalized maximizer from the averaging lemma at the original roots. For the first equation expand the inverse diagonal to second order. When $y_1-y_2\ge d$ as in Section 2,
$$
B^{1/2}r_J=-\lambda(I+K_0)^{-1} B^{-1/2}e\,r_1,\qquad
K_0=B^{-1/2}[(\lambda-y_1)I+\lambda E_{JJ}] B^{-1/2}.
$$
Hence $\|B^{1/2}r_J\|=O(n^{-1/2+4\epsilon})$, $\|r_J\|=O(n^{-0.135})$ by division by $\sqrt d$, and $r_1^2=1+O(n^{-0.27})$ by normalization. The $JJ$ contribution of $E$ is $O(n^{-1+8\epsilon-0.105})$ by the block estimate, and replacing $r^\top Rr$ by $R_{11}$ costs $O(n^{-1+2\epsilon-0.135})$. For the mixed term substitute the displayed lower equation and use $\|K_0\|=O(n^{-0.105})$. It follows that
$$
l'(1)=-b(E_{11}+R_{11})+2b^2 e^\top B^{-1} e+O(n^{-11/10}).
$$
Averaging cancels $R_{11}$ and gives exactly the Section 2 Schur expansion to this precision. On close gaps both derivatives are still $O(n^{-1+14\epsilon})$ on the good event by the first-norm estimate on $r$. Outside that event the direct interpolation bounds the derivatives by $p\|I-D\|$, with polynomial moments. This proves (9a).

At the normalized endpoint the derivative is linear in $I-D$ given $U$. The lengths are independent of $U$, so $\mathbb E[l'(1)\mid U]=0$. At the Gaussian endpoint, weighting a single Haar row by its squared first coordinate gives
$$
\mathbb E_V R_{11}=(\bar y-1)^2+
\frac{4(\bar y-1)B_1}{p+2}+
\frac{2M_2+8B_1^2}{(p+2)(p+4)}
=\frac2n+O_{L^1}(n^{-2+2\epsilon}).
$$
Consequently the deterministic part of half the mean derivative at zero is $[-2b(b-1)/g+2b]/(2n)=-2b/(n\sqrt g)$, recovering the mean. For (8) multiply (9a) by $u'(Y)/h$. In the $l'(1)$ term replace $u'(Y)$ by $u'(X)$ at cost $O(n^{-2/3+28\epsilon})\|u''\|_\infty$ after division by $h$, then condition on $U$. The remaining trace term at zero is handled by the same gamma identity. This also explains why the endpoint cancellation works for smooth tests even though $l'(1)$ need not have zero mean **given the Gaussian spectrum**.

## 4. A check on the whole permutation CDF

We give details to separate the approximations. Use $Q,u,V,d_4$ of [the fourth-pair calculation](permutation-curvature.md#1-statement), where $u$ now denotes the standard deviation of the unnormalized pair sum. Put $A_H(x)=\mathbb E[H1_{\{X\le x\}}]$, $L=-\Delta/(2n)$ on the product of spheres, $F_2,F_4$ the centered Chebyshev traces and $W_{22}=F_2^2-4g^2$. Use $c_j=4j^2 b g^{(j-1)/2}$. The projection input from [equations (4)–(5)](permutation-curvature.md#2-raising-the-precision-of-the-spectral-projection) gives
$$
A_Q=\frac{u}{4g^4}A_{F_4}+\frac{u}{8g^4}A_{W_{22}}+O(n^{-2}+n^{-3/2}\alpha)
\tag{9}
$$
uniformly. The weight-five terms cost $O(n^{-3/2}\alpha)$ by [the trace CDF bounds](trace-generator.md#4-local-signed-masses-at-the-edge). We still rely on the reflection lemma and the trace projection here.

For either weight-four product $H$, convolve the signed measure $-A_{LH}(x)\,dx=(\alpha/2)\mathbb E[\partial H\,1_{\{X\in dx\}}]$ at width $w=n^{-2}$, where $\partial H=\nabla H\cdot\nabla\lambda$. Replacing $LH$ by $4H$ costs $O(n^{-1})$ and removing the convolution on the left costs $O(w^{7/8})$ by bounded density and eighth moments. On the right replace $\partial F_j$ by $c_j$ at cost $O(n^{-1/2+\epsilon}w^{-1/32})$ before multiplying by $\alpha$, by Hölder as in [the signed calculation](permutation-curvature.md#3-recovering-the-full-cdf). The factor $2F_2$ in differentiating $W_{22}$ is retained. Use [the averaging lemma (1)](edge-averaging.md#1-models-and-smoothing-claim) on the remaining terms. Writing $m(x)=\mathbb E K_\delta(x-Y)$, we get
$$
\begin{aligned}
A_{F_4}&=-8\alpha b g^{3/2}\,m(x+2a)+O(\alpha n^{-11/30}),\\
A_{W_{22}}&=16\alpha^2 b^2 g\, m'(x)+O(\alpha n^{-2/5}).
\end{aligned}
$$
Indeed the first line uses (8). For the second,
$$
\mathbb E[F_2 K_\delta(x-X)]=-\frac{\alpha c_2}{4}m'(x)+O(n^{-2/5})
$$
by [the broad signed estimate](edge-averaging.md#check-of-the-earlier-signed-estimate), including the derivative replacement error $O(\alpha n^{-1/3+14\epsilon}\delta^{-3})$. No limiting density derivative is needed.

Combining terms in (9) yields
$$
A_Q(x)=-\frac{2u\alpha b}{g^{5/2}}
\left[m(x+2a)-a m'(x)+O(n^{-11/30})\right].
$$
The bracket is $f_W(x+a)+O(n^{-11/30})$ by $a^2\|m''\|_\infty=O(n^{-2/3}\delta^{-3})$ and the averaging lemma. Multiply by $P Q=V/\sqrt{d_4}$, of second norm $O(n^{-2})$, and add the [remaining uniform orbit error](permutation-residual.md#1-statement) of order $O(n^{-5})$. Since $u=O(n^{-1})$ this proves (2). In particular the midpoint sign uses both terms in (9).

## 5. What can be expressed using Tracy–Widom?

For $n\ne p$ with $\min(n,p)$ even, along sequences satisfying [Ma, Theorem 1 and equation (4)](https://arxiv.org/pdf/1203.0839#page=4), let $F_1$ be the real Tracy–Widom CDF. On any fixed compact interval of standardized thresholds,
$$
\begin{aligned}
F_C(x)&=F_1(x+5a/2)+O(n^{-11/30}),\\
f_C(x)&=f_1(x+5a/2)+O(n^{-11/30}),\\
F^*(x)-F_C(x)&=-S f_1(x+3a/2)+O_{L^2(\mathrm{sup})}(n^{-37/10}).
\end{aligned}
\tag{10}
$$
The last error means second norm of the supremum on that interval. Ma's real Wishart centering, divided by $n$, is $(\sqrt{n-1/2}+\sqrt{p-1/2})^2/n=b-ha/2+O(n^{-2})$, and the scale relative to $h$ is $1+O(n^{-1})$. Thus $F_W(x)=F_1(x+a/2)+O(n^{-2/3})$ on any slightly enlarged compact. Convolve the CDF difference with $K_\delta'$ at cost $O(n^{-2/3}\delta^{-1})$. The smooth limiting density incurs $O(\delta^{16})$ by moment cancellation and bounded derivatives on that compact, using the [Tracy–Widom formula](https://arxiv.org/abs/solv-int/9509007). Remove the Gaussian convolution by (2) of the averaging lemma. This gives $f_W(x)=f_1(x+a/2)+O(n^{-2/5})$. Apply (1)–(2).

To this precision the normalized center is $(\sqrt{n-5/2}+\sqrt{p-5/2})^2/n$. This is an asymptotic identity. The effective dimension here already accounts for any sample centering. We do not extrapolate Ma's rate to a moving far left tail, equal dimensions or odd smaller dimension. Neither (1) nor (2) has those restrictions. A [separate comparison of adjacent Wishart laws](edge-parity.md) now extends (10) to all comparable shapes, uniformly for thresholds above any fixed lower bound. The [global proof](edge-global.md) extends all three estimates to the entire real line.

## 6. Literature and scope

* [Bao, Pan and Zhou, Theorem 1.3](https://arxiv.org/pdf/1110.5208#page=4) give the centered Gaussian correlation edge limit for ratio below one. [Pillai and Yin, Theorem 1.1](https://arxiv.org/pdf/1112.2381#page=5) compare several edge statistics under broader entry assumptions, allowing threshold and probability errors with unspecified positive powers. The comparison here uses exact Gaussian angles, resolves the leading translation of the top root and controls the densities. [Heiny](https://arxiv.org/abs/2201.00916) treats diagonal approximation and spectral limits. [Wen et al.](https://arxiv.org/abs/1901.05166) study elliptical data. [Ma, Yu and Zhou (2.12)](https://arxiv.org/pdf/2612.24223#page=8) have a matching deterministic radial coefficient in their edge location formula. See [the precise scaling comparison](edge-sign-profile.md#6-prior-work-and-limitations).
* [Forkman, Josse and Piepho](https://doi.org/10.1007/s13253-019-00355-5) discuss the finite discrepancy after standardization, simulations and Johnstone's random radial rescaling. [RMTstat](https://github.com/cran/RMTstat/blob/6ac37dc7e63b8db91348d5b920b7377bc42ee131/R/WishartMax.R#L17-L23) contains half-unit Wishart centering. [psych](https://github.com/cran/psych/blob/f0e9e6f5beeaf5206c2b846f45a94edabb294d76/R/fa.parallel.R#L61-L81) uses correlation eigenvalues in parallel analysis. A common trace normalization is another model, studied for example by [Nadler](https://doi.org/10.1016/j.jmva.2010.10.005). It leaves the relative column lengths random.
* [Dobriban](https://arxiv.org/abs/1710.00479) motivates the permutation reference and [Hu, Wang, Zhang and Zhou](https://arxiv.org/pdf/2301.11718#page=4) provide finite-population comparison theorems. [Klartag's single-sphere projection](https://arxiv.org/pdf/math/0312064#page=8) pertains to the orbit argument behind (9). The [classical ensemble expansions](https://arxiv.org/abs/2403.07628) concern the Gaussian reference. Comparison with finite corrections to spherical models remains incomplete. No priority claim is made.

## 7. Independent checks and contrary finite evidence

[Exact tests](check_normalization.py) reproduce (6) by writing an independent Gaussian as $Zr+Rv$ in the two-row frame, with independent standard normal $Z$ and chi radius $R$ in dimension $p-1$. Expanding mixed moments solves recursively for the terms of largest degree in $v$. The checks cover 144 off-diagonal second moments, including repeated eigenvalues and padded zeros. They also verify kernel moments and exponent margins. Finite differences on 160 matrices check the linear and quadratic coefficients of the generalized eigenvalue along $I+t(D-I)$, including the $y_1 E_{11}^2$ term which is lower order in (5).

[Paired experiment](simulate_normalization.py) uses the same Gaussian matrix before and after normalizing each column. The ratio estimates $\mathbb E(y_1-\lambda)/(2ah)$. At each threshold the two estimates are $F_C(x)-F_W(x)$ and $F_C(x)-F_W(x+2a)$ in **percentage points**. Parentheses are paired Monte Carlo standard errors, with independent draws within each row.

```text
n p N   mean ratio (SE)   x=-1.25 raw, shifted   x=0 raw, shifted
16 8 262144 0.3768 (0.0014) 25.82 (0.10) -4.76 (0.07) 10.01 (0.06) 0.85 (0.03)
32 16 131072 0.5437 (0.0023) 24.35 (0.14) -3.30 (0.11) 10.24 (0.09) 0.87 (0.05)
64 32 65536 0.6811 (0.0038) 21.77 (0.19) -1.85 (0.16) 9.46 (0.12) 0.85 (0.08)
128 64 32768 0.7922 (0.0059) 18.90 (0.25) -1.12 (0.22) 8.72 (0.17) 0.69 (0.12)
256 128 8192 0.8708 (0.0125) 15.88 (0.47) -0.29 (0.41) 7.82 (0.32) 0.72 (0.25)
64 64 32768 0.7581 (0.0057) 20.42 (0.26) -1.25 (0.22) 9.27 (0.17) 1.02 (0.11)
32 64 65536 0.6908 (0.0038) 22.20 (0.19) -1.68 (0.16) 9.65 (0.12) 0.88 (0.08)
64 4 65536 0.3690 (0.0028) 25.20 (0.20) -4.77 (0.14) 9.57 (0.12) 0.58 (0.05)
```

At $16\times8$ the leading mean displacement overstates the estimate more than twofold. At the central threshold it reverses the sign of the discrepancy in every row. At $64\times64$ it leaves about one percentage point of error at $x=0$. These checks measure two thresholds and a mean, with no numerical guarantee for the density, the supremum or the smaller permutation term. For reproduction run `python3 -B check_normalization.py`, `python3 -B -c "from check_normalization import numerical; numerical()"` and `python3 -B simulate_normalization.py`. The last two use NumPy.
