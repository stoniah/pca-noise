# The correlation edge correction in odd and square dimensions

**Hand proof · 30 December 2026**

[One-column cancellation](edge-minor.md) · [Column normalization](edge-normalization.md) · [Exact tests](check_minor.py) · [Pfaffian check](minor_pfaffian.py)

The normalized-column Tracy–Widom correction extends to all comparable dimensions and every fixed lower threshold. The Gaussian ingredient is a comparison between adjacent matrix sizes. Although removing a column changes the largest root by a random amount of order $n^{-1/3}$ in edge units, the two CDFs with their respective centerings differ by at most $O_\varepsilon(n^{-1+\varepsilon})$. This is small enough to preserve the $n^{-2/3}$ Gaussian CDF accuracy.

## 1. Statements

Let $G$ have $n$ rows and $p$ columns of independent standard real normals with $p/n\to\gamma\in(0,\infty)$. Write $L=\lambda_{\max}(G^\top G)$ and
$$
\begin{gathered}
u=\sqrt{n-1/2},\qquad v=\sqrt{p-1/2},\qquad
\mu_{n,p}=(u+v)^2,\quad \sigma_{n,p}=(u+v)(1/u+1/v)^{1/3},\\
Z_{n,p}=(L-\mu_{n,p})/\sigma_{n,p},\qquad
H_{n,p}(x)=\Pr(Z_{n,p}\le x).
\end{gathered}
$$
$H^{(0)}$ means the CDF and $H^{(1)}$ its density. For a fixed derivative order, smoothness below is only needed for sufficiently large dimensions.

**Adjacent sizes.** For $p\le n$, fixed integer $j\ge0$, fixed $A\ge0$ and every $\varepsilon>0$,
$$
\sup_{x\in\mathbb R}e^{A|x|}
\left|H_{n,p}^{(j)}(x)-H_{n,p-1}^{(j)}(x)\right|
=O_{j,A,\varepsilon}(n^{-1+\varepsilon}).
\tag{1}
$$
For $p>n$ transpose first, thus deleting from the smaller dimension. No such restriction is made on the shape in the following consequences.

**Real Wishart.** Let $F_1$ be the real Tracy–Widom CDF and $f_1=F_1'$. For every fixed $s_0\in\mathbb R$,
$$
\begin{aligned}
\sup_{x\ge s_0} e^{x/2}|H_{n,p}(x)-F_1(x)|&=O_{s_0}(n^{-2/3}),\\
\sup_{x\ge s_0}|H_{n,p}^{(j)}(x)-F_1^{(j)}(x)|&=O_{s_0,j,\varepsilon}(n^{-2/3+\varepsilon}),\qquad j\ge1 .
\end{aligned}
\tag{2}
$$
The first line uses [Ma's Theorem 1](https://arxiv.org/pdf/1203.0839#page=4) only at unequal dimensions with even minimum. A fixed lower endpoint remains necessary for **this proof** of (2). The bound on adjacent sizes (1) is global. A [relative determinant comparison](edge-global.md) removes the restriction on the threshold. It records the analytic continuation issue at $|n-p|=1$ and bypasses that kernel endpoint by deleting up to three columns.

**Unit columns.** Set $g=p/n$, $b=(1+\sqrt g)^2$, $h=b^{2/3}g^{-1/6}n^{-2/3}$ and $a=b/(nh\sqrt g)$. Use $F_C,f_C$ for the CDF and density of the largest Gram root after normalizing each column, subtracting $b$ and dividing by $h$. Then uniformly for $x\ge s_0$,
$$
\begin{aligned}
F_C(x)&=F_1(x+5a/2)+O_{s_0}(n^{-11/30}),\\
f_C(x)&=f_1(x+5a/2)+O_{s_0}(n^{-11/30}),\\
\left\|\sup_{x\ge s_0}|F^*(x)-F_C(x)+S f_1(x+3a/2)|\right\|_2
&=O_{s_0}(n^{-37/10}).
\end{aligned}
\tag{3}
$$
The last line uses the [two exhaustive permutation models and fourth-moment shift $S$](edge-normalization.md#1-statement). The centered model starts with $n+1$ rows and uses the actual centered entries to compute $S$. The midpoint correction $3a/2$, arises by adding the Gaussian half-unit correction $a/2$ to half the normalization displacement $2a$. The much smaller permutation error concerns the conditional difference relative to the **exact** $F_C$. The first line alone cannot approximate that difference at the required precision.

## 2. A smooth direction with exactly unit speed

The smooth-test comparison in [the deletion proof](edge-minor.md#1-coupled-roots-and-statement) will lose powers if applied to a very narrow approximation of an indicator. We first establish that, for every fixed $j\ge1$, $A\ge0$ and $\varepsilon>0$,
$$
\sup_x e^{A|x|}|H_{n,p}^{(j)}(x)|\le C_{j,A,\varepsilon} n^\varepsilon.
\tag{4}
$$
It suffices by transposition and the bounded affine change of variables to work with $p\le n$, the eigenvalues $y_1>\ldots>y_p>0$ of $G^\top G/n$ and $Y=(y_1-b)/h$. This step uses no Tracy–Widom approximation.

**Tails.** For every fixed $M>0$ we have $\Pr(|Y|>t)\le C_M e^{-Mt}$ for $t\ge0$ and all sufficiently large $n$. Indeed [Ledoux and Rider, Theorem 2](https://arxiv.org/pdf/0912.5040#page=4) with Laguerre dimensions $n,p$, inverse temperature one and relative threshold $ht/b\le1$ gives $C e^{-c t^{3/2}}$ on the right and $C e^{-c t^3}$ on the left. For $ht>b$ the left tail is empty. On the right use Gaussian concentration for $\|G\|$ with mean at most $\sqrt n+\sqrt p$. The displacement is at least $c\sqrt{nht}$, giving $C e^{-c n^{1/3}t}$. This proves the claimed bound, also after the affine change for $Z_{n,p}$.

**The vector field.** Fix an arbitrarily small $\theta>0$ and set $\eta=n^{-2/3+\theta}$. Choose a smooth cutoff $\phi$ equal to one on $[-1,1]$ and zero outside $[-2,2]$. Write
$$
q(t)=h\phi((t-b)/\eta),\quad
D_q=\sum_i q(y_i)\partial_i,\qquad
D_r=\frac{h}{y_1}\sum_i y_i\partial_i.
$$
Take $\chi=\phi(2(y_1-b)/\eta)$ and $D=\chi D_q+(1-\chi)D_r$. Thus $DY=1$ everywhere in the open chamber. The radial part supplies exact speed even on the exceptional set. It is not necessary to divide by a small cutoff value.

Put $T=\sum y_i$, $\nu=(n-p-1)/2$. The divergence with respect to the [real Laguerre law](https://arxiv.org/pdf/math/0607331#page=5) is $J=\chi J_q+(1-\chi)J_r$, where
$$
\begin{aligned}
J_q&=\sum_i\left[q'(y_i)+q(y_i)(\nu/y_i-n/2)\right]
+\sum_{i<k}\frac{q(y_i)-q(y_k)}{y_i-y_k},\\
J_r&=\frac{h}{y_1}\left(\frac{np}2-1-\frac n2 T\right).
\end{aligned}
$$
There is no leftover cutoff derivative since $D_q\chi=D_r\chi$ where $\chi$ varies. For $D_q$ use the same increasing scalar deformation of every root as in [the transport proof](edge-transport.md#3-transport-on-ordered-positive-eigenvalues). It preserves order and fixes a neighborhood of zero. For $D_r$ condition on the ratios $y_i/T$. Then $T\sim\chi^2_{np}/n$ independently and $D_r$ is $hT/y_1$ times differentiation in $T$, with constant prefactor on each ray. Gamma integration gives the second line including the $-1$. These arguments give $\mathbb E[H Du]=-\mathbb E[u(DH+JH)]$, applying the two identities separately with the cutoff incorporated into the weight.

**Bounds on iterates.** Let $H_0=1$, $H_{k+1}=-(D+J)H_k$ where $J$ acts by multiplication. We claim $\|H_k\|_2\le C_{k,\varepsilon}n^\varepsilon$ for each fixed $k$. On the [spectral event](edge-minor.md#3-checking-the-close-gap-estimate-at-all-small-scales) with exponent $\theta$, $\chi$ is locally one. There $|D_q^\ell J_q|\le C_\ell n^{3\theta}$ for each fixed $\ell$. To check the dependence on the order, group the $O(n^{2\theta})$ roots above $b-4\eta$. The near divided differences and $q'$ terms are $O(h/\eta)$ even after fixed derivatives, since rescaling gives smooth functions and each derivative costs $O(h/\eta)$. Far velocities vanish. For a moving root $t$ the remaining term has the form
$$
q(t)\left[\nu/t-n/2+\sum_{y_i<b-4\eta}(t-y_i)^{-1}\right].
$$
The bracket is $O(n\sqrt\eta)$ by (7) of the deletion proof, including cancellation of the order-$n$ terms. Its $\ell$th ordinary derivative for $\ell\ge1$ is $O_\ell(n\sqrt\eta\,\eta^{-\ell})$ by shell summation. Thus the product costs $O_\ell(hn\sqrt\eta)$ per root also after transport differentiation. Summing proves the claim on $J_q$. Expansion of the recursion gives $|H_k|\lesssim_k n^{3k\theta}$ there.

Globally each fixed iterate and the finitely many derivatives needed for integration by parts are bounded by polynomials in $n,y_1,1/y_1$. Indeed the divided differences are smooth across collisions by the integral of $q'$ along the segment, and $q(t)/t$ vanishes near zero. The radial part has denominators only in $y_1$. Since $1/y_1\le p/T$, the necessary moments grow at most polynomially for large $n$. These estimates justify the scalar and radial integrations above, including the radial boundary by gamma integrability. Use Cauchy–Schwarz on the exceptional set with the fourth moment of $H_k$ and then choose $\theta$ sufficiently small. This proves the second-norm bound.

**Densities.** Iteration gives $\mathbb E u^{(k)}(Y)=\mathbb E[H_k u(Y)]$ for smooth tests with bounded derivatives including order zero. The law of $Y$ has no atoms by radial conditioning. For a compactly supported smooth $v$ take $u(t)=\int_{-\infty}^t v(s)\,ds$ in the identity with $k+1$. The density and its fixed derivatives are represented by
$$
f_Y^{(k)}(x)=(-1)^k\mathbb E[H_{k+1}1_{\{Y>x\}}].
$$
These are continuous versions by dominated convergence, initially obtained as distributional derivatives. Also $\mathbb E H_{k+1}=0$. Use the nearer tail and Cauchy–Schwarz to obtain (4).

## 3. From smooth comparison to adjacent laws

By [the signed cancellation (2)](edge-minor.md#1-coupled-roots-and-statement), the expectations of a $C^3$ test at $Y$ and $Y_-+\tau$ agree to within $n^{-1+o(1)}$ times its bounded $C^3$ norm. For the half-unit centering and scale we have
$$
\mu_{n,p}-\mu_{n,p-1}=1+\sqrt{n/p}+O(n^{-1})=1/c+O(n^{-1}),
\qquad
\sigma_{n,p-1}/\sigma_{n,p}=1+O(n^{-1}).
$$
Apply the same affine transformation taking $Y$ to $Z_{n,p}$ to the shifted minor. This changes its center relative to $Z_{n,p-1}$ by $O(n^{-4/3})$ in edge units, and the relative scaling costs $O(n^{-1})$ in first norm by bounded first moments. Hence the smooth comparison holds for $Z_{n,p},Z_{n,p-1}$.

For $t=n^{-\delta}$ use a compactly supported smooth kernel $K_t(s)=K(s/t)/t$ of integral one with vanishing moments through order $m-1$. Such kernels exist by multiplying a positive interior bump by a polynomial and solving its positive definite moment system. The smoothed CDF difference at $x$ uses the test $z\mapsto\int_{-\infty}^{x-z}K_t(s)\,ds$. For $j\ge1$ use $K_t^{(j-1)}(x-z)$. The $C^3$ cost is at most $C t^{-j-3}$ in either case. Undoing the convolution costs $O(t^m n^\zeta)$ by Taylor expansion and (4) for any $\zeta>0$. Given $\varepsilon>0$, take $\delta(j+3)<\varepsilon/4$, $m\delta>2$ and $\zeta$ small. This proves (1) with $A=0$ and arbitrarily small power loss.

To add the weight, bound the absolute difference also by $C n^\zeta e^{-M|x|}$ for any fixed $M$ by (4), or by tail probabilities for $j=0$. Interpolate with a sufficiently small positive power on this second estimate, taking $M$ large enough for that power to absorb $A$. This proves (1).

## 4. Checking dimension regimes and derivatives

[Ma, equation (4) and Theorem 1](https://arxiv.org/pdf/1203.0839#page=4) give the first line of (2) for $n\ne p$ with $\min(n,p)$ even and finite nonzero limiting ratio. In particular condition (1) of that paper allows a limiting ratio of one for the top root. Its stricter condition (5) concerns the lower edge.

After transposition to $n\ge p$ use the following table for sufficiently large dimensions.

| Starting shape | Compare with | Number of uses of (1) |
| --- | --- | ---: |
| $n>p$, $p$ even | $(n,p)$ | 0 |
| $p$ odd, including square | $(n,p-1)$ | 1 |
| $n=p$ even | $(n,p-2)$ | 2 |

Every target is unequal with even minimum. The ratio has the same limit after these bounded changes, taking subsequences by orientation if necessary. With $A=1/2$ and $\varepsilon<1/3$, (1) preserves the weighted $O(n^{-2/3})$ bound on $x\ge s_0$. Ordinary interlacing alone would leave a threshold shift of order $n^{-1/3}$.

For the derivative statement one can avoid assuming derivative bounds on the limit. Compare $H_{n,p}$ to the reference $H_{2n+1,2n}$ on $[s_0-1,\infty)$. The just-proved CDF estimate bounds their difference by $O(n^{-2/3})$. Differentiate the convolution of the difference from Section 3, at cost $O(t^{-j})$ on $[s_0,\infty)$, and remove smoothing by (4) with arbitrarily high fixed order. This bounds the difference of derivatives by $O(n^{-2/3+\varepsilon})$. The same estimate holds between references at $n$ and $2n$. Sum along $n,2n,4n,\ldots$ with $\varepsilon<2/3$ to obtain uniform convergence at the stated rate. Convergence of the CDF identifies the limits of the derivatives by testing against compactly supported smooth functions. This proves (2).

## 5. Returning to the correlation edge

Return to the original orientation and let $F_W,f_W$ be the law and density of $(L/n-b)/h$. Direct expansion gives $\mu_{n,p}/n=b-ha/2+O(n^{-2})$ and $\sigma_{n,p}/(nh)=1+O(n^{-1})$. For $s_0\le x\le\log n$ the change from the exact argument to $x+a/2$ costs $O(n^{-1}\log n)$ using (2) and the bounded limit derivatives. Beyond $\log n$ use the finite tails and (4) at both arguments before applying (2). Thus uniformly on that half-line,
$$
F_W(x)=F_1(x+a/2)+O(n^{-2/3}),\qquad
f_W(x)=f_1(x+a/2)+O_\varepsilon(n^{-2/3+\varepsilon}).
$$
Apply [the normalization and midpoint formulas (1)–(2)](edge-normalization.md#1-statement). They evaluate the raw reference at $x+2a$ for the normalized law and the raw density at $x+a$ for the permutation coefficient. Since $\|S\|_2=O(n^{-10/3})$ and $\varepsilon$ may be small, this gives (3). Equivalently, the leading correlation center is $(\sqrt{n-5/2}+\sqrt{p-5/2})^2/n$ to this accuracy. The [later proof](edge-global.md) supplies the full-line rate.

## 6. Direct finite CDF comparison

[The check](minor_pfaffian.py) evaluates both marginal laws by [Chiani's real Wishart recurrence](https://arxiv.org/pdf/1209.3394#page=5), independently of the deletion proof. For clarity let $s_i=(n-p+1)/2+i$ for $0\le i<p$, $x$ half the threshold on $L$, and $P_i=P(s_i,x)$ the regularized lower gamma function. The skew matrix begins with zero diagonal and has upper entries
$$
J_{i,j+1}=J_{ij}-P_i\frac{x^{s_j}e^{-x}}{\Gamma(s_j+1)}
+\frac{2\Gamma(s_i+s_j)P(s_i+s_j,2x)}{2^{s_i+s_j}\Gamma(s_i)\Gamma(s_j+1)}.
$$
Indeed $J_{ij}$ integrates the antisymmetrized product of two unit-rate gamma densities over $0<r<t<x$. Gamma integration by parts gives the recurrence. For odd $p$ append column $P_i$ and its negative transpose. The CDF is the Pfaffian divided by its value at infinity by the ordered determinant integral. The numerical implementation uses skew elimination. Every even leading pivot block represents a positive ordered integral. See also [Forrester, Kumar and Shen](https://arxiv.org/pdf/2411.15635#page=5) and [rootWishartHD](https://github.com/cran/rootWishartHD/blob/f3a383ccc69885df986597d3551e75dd75d7d529/src/singleWishart_experimental2.cpp#L97-L124).

Entries are **minor minus full CDF**. Corrected means both use their own $\mu,\sigma$. Common uses the full matrix threshold for both at standardized zero.

```text
n p     corrected(-1.25)  common(0)    corrected(0)   corrected(1)
8 8 -1.30635924e-03 +6.31897195e-02 +3.15131464e-04 +1.02894759e-04
16 16 -2.93841727e-04 +5.10556402e-02 +1.04330146e-04 +3.38554435e-05
32 32 -7.64462796e-05 +4.13140220e-02 +3.38398627e-05 +1.10262276e-05
63 63 -2.21123536e-05 +3.35359518e-02 +1.11704104e-05 +3.65913532e-06
64 64 -2.14966264e-05 +3.33727585e-02 +1.08854818e-05 +3.56622029e-06
16 8 -6.89113715e-04 +6.61152832e-02 +3.41724125e-04 +1.62934321e-04
32 16 -1.46415481e-04 +5.35060754e-02 +1.12099510e-04 +5.20202554e-05
64 32 -3.61781855e-05 +4.33460578e-02 +3.62040786e-05 +1.67052933e-05
128 63 -9.81278813e-06 +3.52517950e-02 +1.19382352e-05 +5.53816664e-06
128 64 -9.76056095e-06 +3.50458913e-02 +1.16188984e-05 +5.36126395e-06
```

At $64\times64$ the discrepancy at zero drops from about 0.0334 to 0.0000109. The corrected differences change sign across thresholds. Their apparent decay is faster than (1) guarantees. The table cannot settle the next exponent. A [new calculation via the gap determinant](edge-wave.md#5-sharp-adjacent-size-test) gives an order $n^{-5/3}$ asymptotic for the adjacent CDF distance.

Run `python3 -B minor_pfaffian.py` with mpmath. The two-column calculation is cross-checked by integrating over relative gap and trace. For $4\times3$ the bottom root and gaps in half-root units have joint density proportional to $e^{-3u-2v-w}vw(v+w)$. Integrate each monomial by the distribution of a sum of exponentials, with normalized mixture weights $1/3,2/3$ respectively. All table entries were compared at 110 and 160 decimal digits and agreed within $10^{-28}$. This is a numerical consistency check, with no rigorous rounding enclosure.

## 7. Priority and limitations

The half-unit centering and $n^{-2/3}$ rate are due to [Ma](https://arxiv.org/pdf/1203.0839#page=4). The real Wishart estimate also appears as [Schnelli and Xu, Theorem 1.1](https://arxiv.org/pdf/2108.02728#page=3), attributed there to Ma. [RMTstat](https://github.com/cran/RMTstat/blob/6ac37dc7e63b8db91348d5b920b7377bc42ee131/R/WishartMax.R#L17-L23) uses the half-unit parameters. The point of the argument is to check the transfer explicitly from the dimensions covered in the original theorem.

[Bornemann's soft-edge expansions](https://arxiv.org/pdf/2403.07628#page=29) and [generating functions](https://arxiv.org/pdf/2506.18673#page=15) address substantially finer terms. Their hypotheses for the orthogonal expansions matter when deciding which conclusions to take as proved. The [coupled calculation](edge-minor.md#6-checks-and-context) compares the established adjacent gamma limits. No novelty is claimed for a convergence rate already stated elsewhere. A question for further comparison is the global bound on **adjacent** laws and the signed covariance giving its cancellation. The orbit step still requires the separate spherical arguments discussed in [the normalization note](edge-normalization.md#6-literature-and-scope).
