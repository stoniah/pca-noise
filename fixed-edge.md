# Sharp translation error for the full sign reference at fixed trace

**Hand proof · 30 December 2026**

[Sign projections](fixed-signs.md) · [Margin formulas and weighted edge identity](edge-margins.md) · [Raw experiment](edge-trace.md) · [Calculator](edge_signs.py) · [Checks](check_fixed.py) · [Best translation and affine fit](fixed-affine.md)

Fixing the total energy of a white Gaussian matrix removes the largest random shift of the sign reference. The remaining shift is the sum of two contributions from row and column energies. The next order is detectable even by a smooth probe.

## 1. Statement

Use the notation of [the fixed-trace comparison](edge-margins.md). Thus $X$ is uniform on the Frobenius unit sphere, $J=pX^\top X$, $\lambda=\lambda_{\max}(J)$,
$$
Y=(\lambda-b_n)/h_n,\qquad
b_n=(1+\sqrt{p/n})^2,\quad h_n=\sigma_n n^{-2/3},\quad
\sigma_n=b_n^{2/3}(p/n)^{-1/6}.
$$
Assume $p/n\to\gamma\in(0,\infty)$ and write $b,\sigma$ for the limits. Let $F$ be the exact finite-dimensional CDF of $Y$, and $F_A$ its exhaustive conditional sign CDF. Put $N=np$, $S=(\operatorname{tr}[(X^\top X)^2]-\mu)/\tau$ standardized as in the margin formulas. Define
$$
m_n=2\sqrt{p/n}\, b_n,\quad
c_n=\frac{2}{p(N+2)\tau h_n},\quad
D=c_n m_n PS .
$$
Here $P$ is sign averaging and $PS$ is computed without drawing any signs by [equation (1)](fixed-signs.md). A second option is the additive shift
$$
D_+=c_n m_n(\sqrt r Z+\sqrt{r_R} Z_R)
$$
from [Section 5 of the margin calculation](edge-margins.md).

**Theorem.** For either $D_0=D$ or $D_+$,
$$
\left\|\sup_x |F_A(x)-F(x-D_0)|\right\|_2
\asymp n^{-4/3}.
\tag{1}
$$
The lower bound holds even in first norm. For the real Tracy–Widom density $f_1$,
$$
\left\|\sup_x |F_A(x)-F(x)+D_0 f_1(x)|\right\|_2=o(n^{-5/6}),
\qquad
n^{5/6}D_0\Rightarrow
N\left(0,\frac{8 b^2(1+\gamma)}{\gamma^2\sigma^2}\right).
\tag{2}
$$
In particular the $n^{-5/6}$ order is sharp for the conditional CDF itself. The accuracy in (1) refers to translating the **exact** distribution. It makes no quantitative claim about replacing that distribution by Tracy–Widom.

In the original white Gaussian experiment with $G$ unnormalized, set $R_0=\|G\|_F^2/N$ and $X=G/\|G\|_F$. For the standardized top eigenvalue of $G^\top G/n$, the same result (1) holds using
$$
F\left(\frac{x-(R_0-1)b_n/h_n}{R_0}-D_0\right)
$$
as approximation. This follows by an exact increasing change of threshold. The total energy is fixed across all sign draws.

## 2. A weighted interval estimate

Put $L_j=\operatorname{tr}J^j$, $U_j=L_j-\mathbb E L_j$ for $j=2,3,4$. For every fixed finite moment order, $Y,\lambda,U_j$ have bounded norms uniformly in dimension. For $Y,\lambda$ see [the Gaussian comparison](edge-margins.md). For $U_j$ the ambient gradient of $L_j$ is $2jpXJ^{j-1}$, with Frobenius norm at most $2jp\lambda^{j-1}$. The sphere Poincaré inequality with constant $1/(N-1)$ gives bounded variance, and fixed-degree Gaussian hypercontractivity lifts to the sphere by radial independence and homogenization. Use this same argument below for bounded-degree polynomials with bounded second norms.

We need a bound **without** a loss from Hölder at short intervals. For every interval $I$,
$$
\mathbb E[(1+\textstyle\sum_{j=2}^4 U_j^2)1_{\{Y\in I\}}]
\le K(|I|+n^{-4/3}).
\tag{3}
$$
Here is a proof by slightly changing the measure on the volume ball. Take independent radius $r_0$ with density $N r_0^{N-1}$ on $(0,1)$, and ordered singular values $s_i$ of $\sqrt p\,r_0 X$. Restrict to $s_1\le L$ for a fixed sufficiently large $L>\sqrt b+1$. Multiply the ball probability measure on these variables by the weight
$$
\exp\left[\frac n4(p-\textstyle\sum s_i^2)\right]
\left(1+\epsilon\sum_{j=2}^4
  (\textstyle\sum_i s_i^{2j}-\mathbb E L_j)^2\right).
\tag{4}
$$
This is an unnormalized measure. Its density is log-concave for small fixed $\epsilon>0$. Indeed the ordered ball density before weighting is log-concave by the [singular-value Jacobian](edge-margins.md), including in the square case. For the three-vector $u$ inside the squares, $\|\nabla u\|_{\rm op}\le K_L\sqrt p$ and each coordinate Hessian has norm at most $K_L$. The logarithm of $1+\epsilon\|u\|^2$ as a function of $u$ has gradient bounded by $\sqrt\epsilon$ and Hessian bounded above by $2\epsilon I$. After composition the upper Hessian bound is $K_L(\epsilon p+\sqrt\epsilon)I$. The exponential contributes $-nI/2$. The support is convex.

Total mass stays bounded. Write $q=-N\log r_0$, a standard exponential variable. The exponential factor is at most $e^{q/2}$ and
$|r_0^{2j} L_j-L_j|\le 2j q L_j/N$. Now use independence, $L_j\le p\lambda^j$ and the preceding moments. The marginal of $V=2\sqrt{b_n}(s_1-\sqrt{b_n})/h_n$ under (4) has bounded density. Indeed [Prékopa's theorem](https://arxiv.org/abs/1404.5886) gives log-concavity. Two fixed separated bounded intervals each have mass bounded below because the multiplier is at least one, the cutoff removes vanishing probability and the unweighted ball variable converges to Tracy–Widom. Each interval contains a point with density bounded below. For any proposed high point choose the farther such point. On half the segment from the high point the density exceeds the geometric mean of the two values. Bounded mass bounds the height.

On the event $|\lambda-b_n|\le h_n\log n$ and $0\le q\le1$, the cutoff holds and $|(s_1^2-b_n)/h_n-Y|\le K n^{-4/3}$. The squared-scale map from $V$ has derivative $s_1/\sqrt{b_n}$ bounded below there. Also $1+\sum U_j^2$ is bounded by a constant times (4) because the three trace changes are $O(p/N)$. Integrate over $0\le q\le1$, which has constant probability independently of $X$. The omitted edge event has superpolynomially small probability by [the Wishart tail bounds and trace concentration](edge-balls.md), so its weighted mass is negligible. This proves (3).

## 3. Upper bound

Global invariant harmonics of degrees six and eight have total dimension three for large dimensions. Each unit vector $Q$ of either degree is a bounded linear combination of
$$
1,\quad U_2,\quad U_3,\quad U_4,\quad U_2^2.
$$
To check the uniform bound, start at degree eight. The injective-cycle lower bound in [equation (5)](fixed-signs.md), with the factor $p^4$ and division by $(\mathbb E\chi_N^{16})^{1/2}$, bounds the two coefficients of $U_4,U_2^2$ by a constant. Subtract them using their bounded second norms and repeat in degrees six and four. The spanning assertion follows from the trace basis with $T_1=1$.

At a simple top eigenvalue, with $\nabla$ denoting spherical gradients,
$$
\langle\nabla L_j,\nabla\lambda\rangle
=4jp\lambda(\lambda^{j-1}-L_j/p).
\tag{5}
$$
Differentiate using a top unit eigenvector and subtract the radial product. The weak derivative justification is the same as in [the margin proof](edge-margins.md). Approximate $1_{\{Y\le x\}}$ by a smooth cutoff across a window of width $w=n^{-1}$ and derivative bounded by $K/w$. Spherical integration by parts divides by the eigenvalue $l(N+l-2)$ for degree $l$. On the good edge event in Section 2, the absolute inner product of $\nabla Q$ with $\nabla\lambda$ is at most $K p(1+|U_2|)$ by (5). The exceptional event costs less than any polynomial even after differentiation. Thus (3) bounds the smooth coefficient by $K p/(N h_n)=O(n^{-1/3})$. Removing the smoothing costs $O(w+n^{-4/3})$ by (3) and the displayed spanning set. Hence uniformly in $x$,
$$
|\mathbb E[Q 1_{\{Y\le x\}}]|\le K n^{-1/3}.
$$
After sign projection these three terms contribute $O(n^{-4/3})$ in second norm of the supremum by (3) of [the sign proof](fixed-signs.md). Higher degrees cost $O(n^{-3/2}\log n)$ by its grid estimate.

For the degree-four term let $M_*=\lambda(\lambda-L_2/p)$ and $g$ be the density weighted by $M_*$ in [the integration by parts identity](edge-margins.md). The degree-four contribution is exactly $-Dg(x)/m_n$. We have $\|g/m_n-f_1\|_\infty=o(1)$ and $\|M_*-m_n\|_6=O(n^{-2/3})$. Also $S=U_2/(p^2\tau)$ with $p^2\tau$ bounded away from zero. By (3) and the identity $g(x)=-\mathbb E[S1_{\{Y\le x\}}]/c_n$,
$$
|g(x)-g(y)|\le K n^{1/3}(|x-y|+n^{-4/3}).
$$
For an interval of length $t$, the error replacing the integral of $g/m_n$ by its probability is $O(n^{-2/3}(t+n^{-4/3})^{5/6})$ by Hölder. Thus replacing $-Dg(x)/m_n$ by $F(x-D)-F(x)$ costs at most
$$
K\left(t n^{1/3}(t+n^{-4/3})+n^{-2/3}(t+n^{-4/3})^{5/6}\right),\quad t=|D|.
$$
This simultaneous bound is $O(n^{-4/3})$ in second norm since all fixed moments of $n^{5/6}D$ stay bounded by the degree-four multiplier and hypercontractivity.

Finally $\|D-D_+\|_2=O(n^{-4/3})$. Indeed subtract the two marginal projections from (1) of [the sign calculation](fixed-signs.md), centering each sum. The two squared-margin sums have extra factors $1/n,1/p$ and the remaining centered sum of fourth powers of cells has second norm $O(N^{-3/2})$ by the same Dirichlet variance formula with parameter $1/2$ and $N$ cells. Divide by $\tau\asymp N^{-1}$ and multiply by $c_n m_n$. This proves the upper bound also for $D_+$ by (3). The weighted density convergence and the [joint limit of the two margin scores](edge-margins.md) give (2).

## 4. A witness for the lower bound

Let $G$ be the harmonic in (7) of [the projection proof](fixed-signs.md) and $V_3=p^3G$. Its second norm tends to $\sqrt6\,\gamma^{3/2}$ by the leading Fischer norm there. Take a smooth increasing bounded $\psi$ with bounded first two derivatives and $\mathbb E\psi'(Y_\infty)>0$ for a real Tracy–Widom variable $Y_\infty$, for example the hyperbolic tangent. On the sphere $V_3=L_3-paL_2+\mathrm{constant}$. Thus by (5)
$$
\mathbb E[V_3\psi(Y)]
=\frac{4p}{6(N+4)h_n}\mathbb E\!\left[
\psi'(Y)\lambda
\left\{3(\lambda^2-L_3/p)-2pa(\lambda-L_2/p)\right\}\right].
$$
The two normalized traces converge in second norm to $1+\gamma$ and $1+3\gamma+\gamma^2$. For the means use the Dirichlet moments of the column energies with directional factors $1,1/n,1/n^2$ in $T_3$ for one, two or three distinct indices, as in [the exact check](check_margins.py). Bounded centered moments give concentration. With $pa\to3(1+\gamma)$ the brace tends to $9\gamma$. Uniform integrability therefore gives
$$
n^{1/3}\mathbb E[V_3\psi(Y)]\to
(6 b\gamma/\sigma)\,\mathbb E\psi'(Y_\infty)>0 .
$$
In particular the degree-six signed term has second norm of order $n^{-4/3}$ by (2) of the sign proof.

Consider $P\psi(Y)-\mathbb E\psi(Y)-D_0\mathbb E\psi'(Y)$. Its degree-six component is unchanged since $D_0$ has degree at most four. The part through degree eight has first norm comparable to its second norm by hypercontractivity and interpolation. The higher tail has second norm $O(n^{-3/2})$. Replacing the two unconditioned terms by $\int\psi(y+D_0)\,dF(y)$ costs $O(\mathbb E D_0^2)=O(n^{-5/3})$ in first norm by Taylor's theorem. For each realized shift and sign law the absolute difference in smooth expectations is bounded by the total variation of the monotone function $\psi$ times the CDF supremum distance. This proves the first-norm lower bound in (1).

## 5. Scope

This concerns the first edge under uncentered white real Gaussian noise. Randomizing signs after sample centering, fitting an unknown variance profile, deflating factors and drawing only a finite number of randomizations require separate analysis. [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) motivate the sign experiment. [Hu, Wang, Zhang and Zhou](https://arxiv.org/abs/2301.11718) treat sampling without replacement. [Heterogeneous Gram matrix edge laws](https://arxiv.org/abs/2008.04166), [joint laws of extreme eigenvalues and trace](https://arxiv.org/abs/1906.09639) and [Nadler's ratio correction](https://doi.org/10.1016/j.jmva.2010.10.005) address related distributional questions. The difference here is measured relative to the exact fixed-trace law and includes a sharp error for a specified translation. The lower bound concerns two specific shifts. A [separate analysis](fixed-affine.md) optimizes over all translations and finds a strictly smaller order. Originality remains under review.
