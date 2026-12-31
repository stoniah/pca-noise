# Conditional dilation of the leading PCA spacings

**Candidate hand proof · 31 December 2026**

[Sign-flip edge](edge-signs.md) · [Affine fit to the largest root](edge-sign-affine.md) · [Exact checks](check_spacings.py) · [Numerical diagnostic](spacing_test.py)

**Later audit.** A [second derivation](spacing-audit.md) revisits (9) through reflection and raw centered traces. It identifies the triangle as the proposed sharp $n^{-2}$ residual after the exact pair and after using $a_*$ alone. It replaces the open sharpness question below with a candidate answer under review. The [orientation counterexample](spacing-audit.md#7-tests-and-failure-of-global-inversion) limits the change of variables to a high-probability region.

For the underlying **fresh** laws, a [joint shift calculation](joint-shift.md) compares normalized Gaussian gaps to ordinary white Wishart gaps. It distinguishes the marginal error from the larger error detectable with the original Gaussian frame and tail.

A common translation drops out of adjacent differences. That observation alone says little about their conditional law, since knowing individual marginal shifts does not identify a coupling. Here is a joint calculation for a fixed number of gaps under exhaustive sign flips. The proposed first change is a dilation, visible in the mean gap itself. Dividing by the next root reduces its coefficient. A different power of that root kills the coefficient.

For the residual after exact signed pair and triangle subtraction, see the [disjoint-pair audit](mixed-gaps.md). The distinction between one normalization and several already matters for two roots.

## 1. Statement

Let the $p$ columns of $U$ be independent and uniform on the real unit sphere in dimension $n$. Write $\lambda_1\ge\lambda_2\ge\cdots$ for the roots of $C=U^\top U$. Assume $g=p/n\to\gamma\in(0,\infty)$ and put
$$
b=(1+\sqrt g)^2,\quad h=b^{2/3}g^{-1/6}n^{-2/3},\quad
\mu=1+g,\quad \ell=2b-\mu=b+2\sqrt g .
$$
For fixed $d$ and $1\le i\le d$ use
$$
G_i=\frac{\lambda_i-\lambda_{i+1}}h,\qquad
V_i^{(a)}=G_i\left(\frac b{\lambda_{i+1}}\right)^a,\qquad
\eta_a=\ell-a(b-\mu).
\tag{1}
$$
Stack any fixed number $s$ of these blocks as $V\in\mathbb R^{m}$, $m=sd$. The powers may depend deterministically on $n$ and stay bounded. Denote the vector of their coefficients by $\eta$ and let $B$ be block diagonal with blocks $\eta_a I_d$.

| Statistic | Power | Coefficient |
| --- | ---: | ---: |
| Gaps in edge units | $0$ | $b+2\sqrt g$ |
| Excess of adjacent eigenvalue ratios over one, times $b/h$ | $1$ | $b$ |
| Gaps with the leading conditional dilation canceled | $a_* = 1+b/(2\sqrt g)$ | $0$ |

Let $P$ average over independent signs on **every entry** with no sample centering. Write $\nu^*$ for the random law of $V$ under this averaging and $\nu$ for its exact fresh law at the same $n,p$. Use Euclidean $W_1$ and denote by $\|\cdot\|_q$ the $L^q$ norm over the original data. The score is observable from squares,
$$
N=\binom p2,\qquad
L_n=\frac{n+2}{2(n-1)N}\sum_{j<k}
\left(n\sum_i U_{ij}^2U_{ik}^2-1\right),\qquad
Z_n=\sqrt{(n-1)N}\,L_n .
\tag{2}
$$
For square matrices, the three predicted multipliers on fresh draws are $1+6L_n$, $1+4L_n$ and $1$. The last corresponds to multiplying each standardized gap by $(4/\lambda_{i+1})^3$. The [finite check](#6-a-finite-regression-identity-and-a-stress-test) shows that the third multiplier can still miss a measurable slope in moderate samples.

The [magnitude score](orbit-cdf.md#signs) $Z_n$ has variance one and tends in law to a standard normal. It has bounded fixed moments by the Gaussian lift there. It is the first output of [modifiers](edge_signs.py) on unit columns.

**Claim.** With $\widetilde O$ allowing $n^\epsilon$ for every $\epsilon>0$,
$$
\begin{aligned}
\left\| W_1\big(\nu^*,(I+L_n B)_\#\nu\big)\right\|_2
   &=\widetilde O(n^{-11/6}),\\
\left\| W_1(\nu^*,\nu)-|L_n|\,|\eta|\,\mathbb E|G|\right\|_2
   &=\widetilde O(n^{-11/6}).
\end{aligned}
\tag{3}
$$
Here $|\cdot|$ on a vector is Euclidean length. The pushforward uses the observed $L_n$ as a constant acting on a fresh draw. One may floor each dilation factor at $1/2$ at negligible cost. In particular
$$
\big\vert PV-\mathbb EV-L_n B\,\mathbb EV\big\vert
=\widetilde O_{L^2}(n^{-11/6}).
\tag{4}
$$
When $\eta\to\eta_\infty$, the distance times $n^{3/2}$ converges in law and second moment to
$$
\frac{\sqrt 2}{\gamma}|\eta_\infty|\,M_d\,|Z|,
\qquad
M_d=\mathbb E\left(\sum_{i=1}^d(\Lambda_i-\Lambda_{i-1})^2\right)^{1/2},
\qquad Z\sim N(0,1).
\tag{5}
$$
Here $\Lambda_0<\Lambda_1<\cdots$ are the stochastic Airy eigenvalues for $\beta=1$. Thus $0<M_d<\infty$. The RMS order $n^{-3/2}$ is sharp when some limiting coefficient is nonzero. For unscaled ordinary gaps this gives $n^{-13/6}$. The bound for $a_*$ alone need not be sharp.

The dilation for $a=0$ agrees with $H$ in the [one-root affine calculation](edge-sign-affine.md#1-statement). The exponent $a_*$ changes the statistic by order at most $h$ in fixed moments, much larger than the conditional discrepancy. Its fresh reference must change too. Weak convergence to Airy gaps does not justify replacing $\nu$ by that limit at the precision of (3).

## 2. Simultaneous control of the first few roots

Write $\omega_i$ for a unit eigenvector of $C$ at $\lambda_i$. For $1\le i\le d+1$ we need
$$
\begin{split}
&\|\lambda_i-b\|_q=O_q(h),\qquad \|\lambda_i^{-1}\|_q=O_q(1),\\
&M_i=\lambda_i^2-\lambda_i\sum_j(C^2)_{jj}\omega_{ij}^2
       =\lambda_i(\lambda_i-\mu)+\widetilde O_{L^q}(n^{-1}).
\end{split}
\tag{6}
$$
All fixed finite $q\ge1$ are allowed for sufficiently large $n$. Here $\omega_{ij}$ is coordinate $j$ of $\omega_i$. The maximum diagonal error alone would cost $n^{-1/2}$, too large after division by $h$. We give the extension of the [compression argument](edge-sign-profile.md#5-from-a-deterministic-density-to-a-conditional-cdf) to these random directions. It needs no inverse gaps.

**Gaussian inputs.** Couple $W=X^\top X/n=D^{1/2} C D^{1/2}$ using independent standard normal entries and the diagonal $D$ of $W$. Write $W=Q\,\mathrm{diag}(y)\,Q^\top$ in descending order with padded zeros. Randomize eigenvector signs and the null frame so $Q$ is Haar independent of $y$. For fixed $r=d+1$, the first $r$ values $(b-y_i)/h$ tend jointly to $(\Lambda_0,\ldots,\Lambda_{r-1})$ by [Ramírez, Rider and Virág, Theorem 1.4](https://arxiv.org/pdf/math/0607331#page=5), interchanging the two dimensions before division by $n$ if necessary.

Here are moment details. The upper tail of $(y_1-b)/h$ has bounded fixed moments by [Ledoux and Rider, Theorem 2](https://arxiv.org/pdf/0912.5040#page=4) up to a fixed small displacement in $y_1$, monotonicity up to a large constant and the Gaussian norm tail beyond. For the other side use the [real bidiagonal reduction, Theorem 3.1](https://arxiv.org/pdf/math-ph/0206043#page=13). Its diagonal and subdiagonal entries are independent $\chi_{\max(n,p)-i+1}/\sqrt n$ and $\chi_{\min(n,p)-i}/\sqrt n$, the latter in position $(i+1,i)$. The squared singular values of this scaled bidiagonal matrix are the positive $y_i$.

Take $r$ intervals of length $l=\lfloor n^{1/3}\rfloor$ starting at the first site with one unused site between consecutive intervals. On each use the unit first Dirichlet sine vector $z$. Its largest entry is $O(l^{-1/2})$ and the adjacent product sum is $\cos(\pi/(l+1))$. The squared image norm has mean $b+O(l/n+l^{-2})$ by $\mathbb E\chi_k=\sqrt k+O(k^{-1/2})$. Its row contributions are independent. In each row the random linear form has mean $O(l^{-1/2})$ and centered fixed moments in norm $O_q((nl)^{-1/2})$ by Gaussian concentration. The centered square therefore costs $O_q(n^{-1/2}/l)$ in norm. Expanding any even moment of the sum, singleton indices vanish, giving cost $O_q((nl)^{-1/2})=O_q(h)$. The images have disjoint support, so min-max gives the lower tail moment bound for $y_r$.

**Changing the metric.** In the estimates below, bounds with arbitrarily small power losses hold except with probability $O_D(n^{-D})$ for every fixed $D$. Set $E=Q^\top(D-I)Q$. Use the [Gaussian entry and counting bounds](edge-averaging.md#2-spectral-inputs-and-a-check-of-the-weighted-inverse)
$$
\|E\|_{\rm op}=\widetilde O(n^{-1/2}),\quad
\max_{ij}|E_{ij}|=\widetilde O(n^{-1}),\quad
\#\{j:y_j\ge b-t\}=O(nt^{3/2})
$$
for dyadic $t$ from $\delta=n^{-2/3+\epsilon}$ to a small constant. The count also follows directly from [Bloemendal et al., Theorem 2.10](https://arxiv.org/pdf/1308.5729#page=7) on the upper part of the spectrum, rescaling by $\sqrt g$. Here and below choose the auxiliary $\epsilon$ arbitrarily small compared with the final allowed loss.

In the $Q$ coordinates the generalized eigenproblem has numerator $\mathrm{diag}(y)$ and metric $I+E$. Testing on the first $i$ axes gives $\lambda_i\ge y_i-\widetilde O(n^{-1})$ for $i\le r$. Take $I_0=\{j:y_j\ge b-4\delta\}$, $J=I_0^c$. On $J$, $T=\mathrm{diag}(\lambda_i-y_j)$ dominates a constant times $\mathrm{diag}(b-y_j)$ since $|y_r-b|\le\delta$ with the stated probability. Then $\mathrm{tr}\,T^{-1}=O(n)$ by summing shells, including zeros. Between shells of widths comparable to distances $u,v$ from $b$ the block of $T^{-1/2}E_{JJ}T^{-1/2}$ has norm at most
$$
\widetilde O\left(\min\left\{\frac{n^{-1/2}}{\sqrt{uv}},(uv)^{1/4}\right\}\right)
=\widetilde O(n^{-1/6})
$$
by the operator and entry bounds respectively. Include the far bulk as a constant-scale shell. Summing costs at most logarithms.

For the metric-unit vector $w_i=Q^\top D^{-1/2}\omega_i$ we have $\lambda_i=O(1)$ by the crude norm bound. Inverting the $J$ equation gives
$$
\|T^{1/2}w_{i,J}\|
\le C\|T^{-1/2}E_{J I_0}\|_F
=\widetilde O(n^{-1/2})
$$
by $|I_0|=O(n^{3\epsilon/2})$ and the inverse trace bound. Weighted Cauchy–Schwarz gives $\|w_i\|_1=\widetilde O(1)$ including $I_0$. This holds on the entire metric-unit sphere in the span of the first $r$ vectors by their metric orthogonality. Thus $|w^\top E w|=\widetilde O(n^{-1})$ there. Testing the ordinary quotient on the span of the first $i$ such vectors gives $y_i\ge\lambda_i-\widetilde O(n^{-1})$. This transfers the joint limit and fixed moments, since $\lambda_i\le p$ and Gaussian norm moments control exceptional events.

**Compression.** Put $\mu_0=1+(p-1)/n$, $R=\mathrm{diag}((C^2)_{jj}-\mu_0)$ and
$$
R_W=\mathrm{diag}((W^2)_{jj}-\mu_0)-(1+\mu_0)(D-I).
$$
[Equation (16)](edge-sign-profile.md#5-from-a-deterministic-density-to-a-conditional-cdf) before multiplication by $\sqrt n$ gives
$$
\|R-R_W\|_{\rm op}+\max_{jk}|(Q^\top R_W Q)_{jk}|=\widetilde O(n^{-1}).
$$
The first bound uses independence of the radii given $C$. The second conditions on $y$ and uses the Haar fourth moment and concentration on the common set where $\max |Q_{jk}|+\|R_W\|_{\rm op}=\widetilde O(n^{-1/2})$. For example the conditional diagonal means for $Q^\top R_W Q$ are
$$
\frac{\mathrm{tr}\,W^2+2y_i^2}{p+2}-\mu_0
 -(1+\mu_0)\left(\frac{\mathrm{tr}\,W+2y_i}{p+2}-1\right)
=\widetilde O(n^{-1})
$$
by the Gaussian trace estimates, and off-diagonal means vanish by column signs. On the common set, each entry has Lipschitz constant $\widetilde O(n^{-1/2})$ in Frobenius distance. To see the saving for the varying diagonal, use the Euclidean norm of the coordinatewise product of two columns of $Q$, bounded by $\max |Q_{jk}|$, against the change in that diagonal. Extend and truncate at a polynomial bound as in (16) and apply Haar concentration, treating the two determinant components separately. Flipping one column swaps the components without affecting the diagonal means or the absolute off-diagonal values, and flipping two suitable columns gives zero off-diagonal means on each component. The same argument with the diagonal of $W-I$ gives the entry estimate for $E$. Crucially these are simultaneous entry bounds before any choice of $\omega_i$. Substituting $\omega_i=D^{1/2}Qw_i$ costs $\widetilde O(n^{-1})$ for replacing the two square roots by identities against $R$. The $\ell^1$ estimate on $w_i$ finishes the compression. Changing $\mu_0$ to $\mu$ costs $1/n$.

For inverse moments, $\lambda_r$ dominates the smallest eigenvalue of the Gram matrix of the first $r$ columns. That eigenvalue is at least the determinant divided by $r^{r-1}$. Gram–Schmidt gives a product for the determinant with independent factors $\mathrm{Beta}((n-j+1)/2,(j-1)/2)$ for $2\le j\le r$, by conditioning on each preceding span. Their fixed inverse moments are bounded for large $n$. This proves (6). In particular $\|V^{(a)}-G\|_q=O_q(h)$ and $\mathbb E|G|\to M_d$.

In the proof below smoothly clip the **denominator root only** to a positive bounded range, leaving $[b/2,2b]$ unchanged. Restoring it costs less than any inverse power in fixed norms by (6), Hölder and the exceptional probability. For conditional $W_1$ use the same signs in both draws and Jensen's inequality. We retain the notation $V$ for the clipped vector.

## 3. Pair coefficient and its derivative

Define
$$
c=\sqrt{\frac{n+2}{2(n-1)}},\quad k=\frac c{\sqrt N},\quad
S=\frac{kn}{2}\big(\mathrm{tr}\,C^2-\mathbb E\,\mathrm{tr}\,C^2\big).
$$
The pair sum $S$ has variance one, $PS=\sqrt{2/(n+2)}Z_n$ and $kPS=L_n$ by (2). The arguments use smooth $\phi$ on $\mathbb R^m$ vanishing at zero with Lipschitz constant at most one. Every estimate is uniform over this class.

On the product of unit spheres, $-\Delta S=4n S$ since each pair is harmonic of degree two on both its columns. For $t_j=\mathrm{tr}\,C^j$,
$$
\langle\nabla t_j,\nabla\lambda_i\rangle
=4j\left(\lambda_i^j-\lambda_i\sum_l(C^j)_{ll}\omega_{il}^2\right),
\qquad
\frac{\langle\nabla S,\nabla\lambda_i\rangle}{4n}=k M_i .
\tag{7}
$$
Indeed the ambient derivatives on column $l$ are $2j(UU^\top)^{j-1}u_l$ and $2\omega_{il}U\omega_i$. Remove their radial components. Ordered roots are Lipschitz on this compact domain. The positive roots are simple almost surely by the discriminant of the smaller Gram matrix. For a witness with simple spectrum take a positive definite tridiagonal correlation matrix with nonzero subdiagonal on the smaller side. If $p>n$, realize the first $n$ columns and add copies of a top left eigenvector, increasing only the top root. Thus classical gradients at simple positive roots give weak derivatives almost everywhere, including when there are structural zeros, and integration by parts applies.

By (6) the spacing difference of the two weights and the denominator term satisfy
$$
\frac{M_i-M_{i+1}}{h}=\ell G_i+\widetilde O_{L^q}(n^{-1/3}),
\qquad
\frac{M_{i+1}}{\lambda_{i+1}}=b-\mu+O_{L^q}(h).
$$
In the first estimate the exact polynomial difference has factor $\lambda_i+\lambda_{i+1}-\mu$. The second estimate multiplies $-aV_i^{(a)}$ in the chain rule. Dropping this term would give the wrong answer for adjacent eigenvalue ratios. We obtain
$$
\mathbb E[S\phi(V)]
=k\,\mathbb E[\nabla\phi(V)\cdot B V]+\widetilde O(n^{-4/3}).
\tag{8}
$$

## 4. All other harmonics in the Lipschitz supremum

We show
$$
\left\|\sup_\phi\left|P\phi(V)-\mathbb E\phi(V)
           -(PS)\mathbb E[S\phi(V)]\right|\right\|_2
=\widetilde O(n^{-11/6}).
\tag{9}
$$
The test is invariant under common rotations, column permutations and independent whole-column sign changes. Its product spherical harmonic components may be grouped by unordered positive even degrees on active columns. Each fixed total degree has bounded invariant dimension independently of $n,p$ by orthogonal invariant pairings and label symmetry. Besides constants the only direction below degree six is $S$.

**Fixed degrees.** We first prove
$$
|\mathbb E H\phi(V)|=\widetilde O(n^{-5/6})
\tag{10}
$$
for any such unit invariant sum $H$ of fixed total degree $2j\ge6$. Two different improvements over plain Cauchy–Schwarz are needed here.

Use $L=-\Delta/(2n)$, $\Gamma(f,g)=\langle\nabla f,\nabla g\rangle/(2n)$. For each partition $\rho$ of $j$ into parts at least two take the Hermite product $W_\rho$ of centered monic Chebyshev traces from [the generator calculation (4)–(5)](trace-generator.md#2-a-calculation-on-the-product-of-spheres). It has bounded fixed moments and $LW_\rho=jW_\rho+O_{L^2}(n^{-1})$. For every fixed $t_l$ in this product the difference of (7) at two adjacent roots costs $\widetilde O_{L^q}(n^{-1/2})$. Indeed the diagonal entries of $C^l$ differ from their common mean by at most this much uniformly, by [the diagonal moment bounds](trace-generator.md#2-a-calculation-on-the-product-of-spheres) and taking sufficiently high moments. The common mean is bounded, and both roots differ from $b$ by $O_{L^q}(h)$.

It follows that $\|\Gamma(t_l,V_i^{(a)})\|_q=\widetilde O(n^{-5/6})$ by dividing by $nh$. The derivative on the denominator costs $O_q(1/n)$. Taking the polynomial chain rule for $W_\rho$, with bounded moments for its partial derivatives in the centered traces, gives
$$
j\,\mathbb E[W_\rho\phi(V)]
=\mathbb E\Gamma(W_\rho,\phi(V))+O(n^{-1})
=\widetilde O(n^{-5/6}).
$$

The [cycle calculation (6)](trace-generator.md#3-checking-the-projection-by-counting-cycles) says that the orthogonal projections $D_\rho$ of $W_\rho$ onto $j$ active quadratic columns span that invariant space and have uniformly nonsingular Gram matrix. The error $\|W_\rho-D_\rho\|_2=O(n^{-1/2})$ would be too large. Split it as follows.

* All degrees below $2j$ together have norm $O(n^{-1})$ by the bound on $(L-j)W_\rho$. Indeed a fixed product harmonic of total degree $2t$ has eigenvalue $t+O_j(1/n)$ for $t\le j$. There are no higher degrees.
* At total degree $2j$ the difference has a slot of degree at least four. By [the three-column rotation (6)](orbit-flow.md#3-increasing-the-number-of-active-columns), conditioning on the spectrum reduces the norm of this part by a factor $O(n^{-1/2})$, giving $O(n^{-1})$. The bound applies to each of finitely many degree patterns, after summing permutations of the labels. For a symmetric kernel with several possible locations of the high slot, split it orthogonally into ordered degree assignments first.

This proves (10) for every fixed all-quadratic sum. For a unit sum with a higher slot use the same rotation identity once **before estimating its pairing**. After spectral conditioning it is a sum of conditioned terms on one or two additional active columns. Their total norm before conditioning is $O(n^{-1/2})$, and degrees remain bounded. Those with another high slot gain a further $O(n^{-1/2})$ by conditioning. The all-quadratic ones have at least three active columns and gain $\widetilde O(n^{-5/6})$ in the pairing by the case just proved. This avoids induction to unbounded degrees and finishes (10).

**Passing to a supremum.** By [the sign projection bound (3)](edge-sign-affine.md#2-a-short-proof-for-the-high-degrees), the sign projection on common-rotation invariant components of degree $2j$ with $j\ge k_0$ has operator norm $O_{k_0}(n^{-\lceil k_0/2\rceil/2})$ for each fixed $k_0$. With $k_0=3$, (10) gives the desired order for any fixed finite range above the pair. Take the supremum on each scalar coefficient first and then the second norm of each projected direction.

For the tail choose $K=4m+6$ and cut at $j\ge4K$. Its sign projection has operator norm $O(n^{-K})$. The clipped $V$ lies in a box of side $O(n^{5/3})$ by $\lambda_1\le p$. Partition it into at most $O(n^{5m})$ cells of diameter $O(n^{-3})$. For the indicators of these cells, the sum of squared second norms after taking the tail and projecting signs is $O(n^{-2K})$, since their original squared norms sum to one. Replacing each test by its values at representatives, the second norm of the supremum for the tail is at most $O(n^2 n^{5m/2-K})$ by summing absolute values and Cauchy–Schwarz.

The within-cell errors are uniformly $O(n^{-3})$. Their full sign averages are bounded pointwise by this amount. Each coefficient of the finitely many invariant directions below the cutoff is also at most this large, and each projected direction has second norm at most one. Subtracting these terms gives the same order in second norm for the supremum of the remaining errors. This proves (9). One can use a countable dense family on compact boxes throughout and recover all Lipschitz tests by approximation.

## 5. Integrating a dilation without a second derivative

Taylor expansion with an uncontrolled Hessian cannot pass to $W_1$. Instead put $\Phi(t)=\mathbb E\phi(e^{tB}V)$ for deterministic $|t|\le1$. Apply (8) to $\phi\circ e^{tB}$, whose Lipschitz constant stays bounded. Since $B$ commutes with the flow,
$$
\Phi'(t)=k^{-1}\mathbb E[S\phi(e^{tB}V)]+\widetilde O(n^{-1/3}).
$$
The expectation on the right changes by $O(|t|)$ from its value at zero by Cauchy–Schwarz. Integrating and replacing the exponential by its linear term gives uniformly
$$
\left|\mathbb E\phi((I+tB)V)-\mathbb E\phi(V)
        -\frac{t}{k}\mathbb E[S\phi(V)]\right|
\le \widetilde O(n^{-1/3})|t|+O(nt^2).
$$
Now evaluate these deterministic functions at $t=L_n$. The two error terms cost $\widetilde O(n^{-11/6})$ and $O(n^{-2})$ in second norm. For $|L_n|>1$ bound the linear-map expression directly by $O(1+n|L_n|)$ and use arbitrarily high fixed moments of $Z_n$. There is no need to exponentiate a large score. Combine with (9), mollify Lipschitz tests subtracting their value at zero, and apply Kantorovich–Rubinstein duality. This gives the first line of (3) and hence (4).

For the second line the linear coupling costs at most $|L_n|\mathbb E|BV|$. If $|\eta|>0$, the 1-Lipschitz test
$$
v\longmapsto\sum_a \eta_a |v^{(a)}|/|\eta|
$$
with the sum over blocks gives an absolute change $|L_n|\sum_a\eta_a^2\mathbb E|V^{(a)}|/|\eta|$ whenever all dilation factors are positive. Negative factors have negligible probability and moment cost. Both bounds equal $|L_n|\,|\eta|(\mathbb E|G|+O(h))$ by (6). The zero vector of coefficients needs no lower bound. Now use the triangle inequality and $n^{3/2}/\sqrt{(n-1)N}\to\sqrt2/\gamma$ to obtain (3) and (5). In the single-block case the radial test meets the linear coupling cost exactly for a positive dilation.

## 6. A finite regression identity and a stress test

For the **unclipped** first spacing $v=V_1^{(a)}$, define the relative regression coefficient
$$
\beta_{n,a}=\frac{\mathrm{Cov}(L_n,Pv)}{\mathrm{Var}(L_n)\,\mathbb E v}
=\frac{\mathbb E[Sv]}{k\,\mathbb E v}
=\frac{\mathbb E\left[(b/\lambda_2)^a(M_1-M_2)/h-a v M_2/\lambda_2\right]}
{\mathbb E v}.
\tag{11}
$$
This identity is exact for all sufficiently large $n$. First $L_n$ is sign invariant. Under a common Haar rotation the average of $\sum_i U_{ij}^2 U_{il}^2$ is $(1+2 C_{jl}^2)/(n+2)$ by the fourth moment of a uniform row. Thus the rotational average of $L_n$ is $2kS/(n+2)$, whereas its variance is $2k^2/(n+2)$. This proves the middle formula for any integrable spectral $v$ with nonzero mean and finite second moment. Apply (7) for the last equality, regularizing $\lambda_2$ from below and passing to the limit by the inverse moments in Section 2. Formula (8) predicts $\beta_{n,a}=\eta_a+\widetilde O(n^{-1/3})$.

[The exact script](check_spacings.py) compares the score and gradient sides for two columns by 36 rational integrals, including powers of the test. The omitted denominator derivative fails for every positive exponent tested. It also enumerates relative signs for four rational unit columns in three dimensions. A separate three-root check differentiates the explicit eigenvalues along the sphere gradient using only inner products of tangent vectors. Replacing the compressed diagonal by its trace average fails for each of the three roots. These checks cover algebra and normalization only.

[The optional experiment](spacing_test.py) estimates the last ratio in (11) on independent normalized Gaussian matrices. Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B spacing_test.py` with NumPy. Approximate standard errors from the paired delta method are in parentheses.

| $n$ | $p$ | Matrices | Gap | Excess ratio | Power $a_*$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 16 | 32,000 | 3.046 (.003) | 2.503 (.004) | 1.471 (.005) |
| 48 | 48 | 10,000 | 4.399 (.006) | 3.206 (.006) | .846 (.007) |
| 128 | 128 | 3,000 | 5.190 (.009) | 3.622 (.008) | .496 (.009) |
| 96 | 48 | 8,000 | 3.447 (.004) | 2.495 (.004) | .546 (.005) |
| 48 | 96 | 4,000 | 6.763 (.012) | 4.899 (.012) | 1.084 (.013) |
| 48 | 48 | 100,000, independent repeat | 4.412 (.002) | 3.220 (.002) | .861 (.002) |

The square targets are $6,4,0$. Even at 128 the cancellation is incomplete. On the first 48 by 48 sample the direct sample covariance with $S$ differed from the gradient calculation by about $-3.4$ estimated standard errors for the gap. The other powers use the same matrices and gave similar discrepancies. On the independent larger repeat all three were within 0.32 estimated standard errors. Both samples are retained in the code. These estimates address one linear regression only. They neither measure the supremum in (9) nor validate the asymptotic remainder on small matrices.

## 7. Relationship to earlier work and limits

* [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) and [FlipPA.jl](https://github.com/dahong67/FlipPA.jl) supply the sign randomization and rank selection context. [Hu, Wang, Zhang and Zhou](https://arxiv.org/abs/2301.11718) obtain edge laws with sampling without replacement and apply them to permutation parallel analysis. Here the conditioning fixes each entry magnitude in its original position.
* [Passemier and Yao](https://arxiv.org/pdf/1110.1364#page=4) use adjacent differences in spike counting. [Ahn and Horenstein](https://onlinelibrary.wiley.com/doi/10.3982/ECTA8968) maximize an adjacent eigenvalue ratio. Both choices of statistic have precedents. A ratio of two consecutive **gaps** has a different, potentially very small denominator and falls outside (1).
* A particularly close comparison is [Dörnemann and Lopes, Section 6, Algorithm 1 and Theorem 3](https://arxiv.org/pdf/2503.23097#page=13). They give bootstrap consistency for continuous functions of a fixed vector of leading roots after normalization in the subcritical regime, using a fitted Gaussian spectrum. Their result already addresses joint statistics such as spacings. The question in (3) concerns the leading signed change under a different randomization, its root mean square size in $W_1$ and whether a deterministic power cancels it in the spherical null.

No priority claim is made. The proof uses the fixed-degree estimates linked above and needs independent review, especially the uniform passage in (9). It does not cover growing numbers of gaps, finite Monte Carlo noise, raw covariance, sample centering, or power under signals. A $W_1$ approximation alone gives no error of the same order for threshold or maximizing-index probabilities. The sharp residual after the cancellation remains open.
