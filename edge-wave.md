# Even and odd dimensions have the same Wishart edge expansion

**Hand proof · 30 December 2026**

[Finite single-wave determinant](wave-gap.md) · [Earlier left-tail comparison](edge-global.md) · [Adjacent-size experiment](edge-parity.md#6-direct-finite-cdf-comparison) · [Checks](check_wave.py) · [Numerical test](wave_test.py)

The preceding proof transferred a Gaussian result between adjacent dimensions. Its relative estimate had a parity restriction. Here a direct calculation works at both parities, including square matrices. It also explains why the finite differences in the adjacent-size experiment were so small.

The target has a clear precedent. [Bornemann, equation (4.9)](https://link.springer.com/article/10.1007/s00365-026-09741-y) formulated a self-consistent expansion hypothesis and suggested the Pfaffian route. This note gives a candidate proof of the **Laguerre case for the two combinations in his (4.6a)**, for comparable integer dimensions. The wave expansion used below is his theorem. The [counting note](edge-count.md) treats the free generating parameter, and [the variation proof](edge-linear.md) addresses the separate linear form hypothesis through order two. See [the general reduction](edge-exterior.md) for a candidate proof at every order. The Gaussian orthogonal ensemble and diverging aspect ratios are outside the claim.

**Wave audit.** An [independent derivation](wave-branch.md) obtains (4) and the multiplier expansion for polynomial degrees even at unbounded ratios. This note retains the comparable-dimension assumption for its probability estimates.

## 1. Statement

Let $n\ge N\ge2$ and $N/n$ stay in a compact subinterval of $(0,1]$. With the unscaled Gram matrix of an $n\times N$ array of independent standard real normals, let $E_\delta(t)$ denote the probability of zero roots above $t$ plus $1-\delta$ times the probability of exactly one, for $\delta=\pm1$. Use
$$
\begin{gathered}
u=\sqrt{n-1/2},\qquad v=\sqrt{N-1/2},\qquad
\mu=(u+v)^2,\quad \sigma=(u+v)(1/u+1/v)^{1/3},\\
h=\tfrac14(1/u+1/v)^{4/3},\qquad
\tau=4uv/(u+v)^2,\qquad H_\delta(s)=E_\delta(\mu+\sigma s).
\end{gathered}
$$
Here $h$ is the **expansion parameter** of order $n^{-2/3}$. It differs from the edge scale denoted by $h$ in the PCA notes. Let $F_1,F_2$ be the standard real and complex Tracy–Widom CDFs and set $F_+=F_1$, $F_-=F_2/F_1$.

**Expansion.** For every fixed integer $m\ge0$ there are smooth coefficients $A_{\delta,j}(s,\tau)$ polynomial in $\tau$, common to both parities, such that
$$
H_\delta(s)=F_\delta(s)+\sum_{j=1}^m h^j A_{\delta,j}(s,\tau)
 +O_m(h^{m+1}e^{-s_+}),\qquad -\infty<s<\infty,\quad s_+=\max(s,0).
\tag{1}
$$
On every $[s_0,\infty)$ with fixed $s_0$ the expansion holds after any fixed number of $s$ derivatives, with constants allowed to depend on $s_0$ and the derivative order. We do not assert this derivative remainder on a moving left interval here. A [separate absolute argument](edge-contraction.md) treats $m=0$ for the largest root globally. The coefficients are specified by the determinant rule below. In particular there are no intermediate $n^{-1/3}$ or $n^{-1}$ terms in these parameters.

For some $c,C>0$, both signs and **every shape above** satisfy
$$
\left|\frac{H_\delta(-r)}{F_\delta(-r)}-1\right|
\le C h\exp\!\left(C(1+r)^{3/2}\right),
\qquad 0\le r\le c(\log n)^{2/3}.
\tag{2}
$$
Take $c$ small enough that the bound vanishes uniformly. This removes the dimension restriction in [the earlier relative estimate](edge-global.md#1-statements).

**One-column consequence.** Denote the two standardized laws for dimensions $(n,N)$ and $(n,N-1)$ by $H_{\delta;n,N}$ and $H_{\delta;n,N-1}$, each with its own center and scale. For $N/n\to g\in(0,1]$, put
$$
a(g)=\tfrac14(1+g^{-1/2})^{4/3},\qquad b(g)=4\sqrt g/(1+\sqrt g)^2 .
$$
Then uniformly on the whole line,
$$
n^{5/3}\left[H_{\delta;n,N-1}(s)-H_{\delta;n,N}(s)\right]
\longrightarrow -\partial_g\big[a(g)A_{\delta,1}(s,b(g))\big].
\tag{3}
$$
This profile is nonzero for every such $g$. In particular the Kolmogorov distance for the two standardized largest roots has **exact order $n^{-5/3}$**. The result is a marginal comparison. It does not replace the [joint signed covariance calculation](edge-minor.md). For PCA, (1) at $m=0$ and its first derivative supply the Gaussian inputs to [the normalization and conditional corrections](edge-global.md#6-other-dimensions-and-the-pca-shifts) independently of the probabilistic deletion estimate. They do not give an all-orders expansion for the normalized or conditional laws.

## 2. Why only integer powers of the expansion parameter appear

Use [the finite identity (1)–(3)](wave-gap.md#1-statement) with profiles
$$
f(s)=\sigma V(\mu+\sigma s),\qquad q(s)=W(\mu+\sigma s) f(s).
$$
The exact removal of the extra derivative in [the finite calculation](wave-gap.md#4-cancellation-of-the-extra-derivative) is important. Expanding two differently centered Laguerre functions before that cancellation introduces unwanted powers of $\sqrt h$.

**The wave.** In [Bornemann II, (2.11)–(2.14)](https://arxiv.org/pdf/2503.12644#page=7), $V=\psi^\sharp_{N-1,n-1}$. Indeed the ordinary wave of degree $N-1$ is
$$
(-1)^{N-1}\sqrt{\Gamma(N)/\Gamma(n)}\,x^{(n-N)/2}e^{-x/2}L_{N-1}^{n-N}(x).
$$
Multiply it by $2\sqrt{2/x}/(\gamma_{N-1}\gamma_{n-1})$ with $\gamma_j^2=2\Gamma((j+1)/2)/\Gamma(1+j/2)$. Gamma duplication gives $2Cy$ in the finite formula, for odd and even $N$ alike. The half-unit parameters at these indices are $N-1/2,n-1/2$. By [Theorem B.2, (B.6)](https://arxiv.org/pdf/2503.12644#page=19), for $s\ge s_0$,
$$
f(s)=\sum_{j=0}^m h^j f_j(s,\tau)+O_{m,s_0}(h^{m+1}e^{-s}),
\qquad
f_0=\operatorname{Ai},\quad
f_1=-\frac{3\tau+1}{5}s\operatorname{Ai}
    -\frac{2\tau-1}{5}s^2\operatorname{Ai}'.
\tag{4}
$$
Here $f_1$ denotes a **wave coefficient**. Each $f_j$ combines the Airy function and its derivative with polynomial coefficients in $s,\tau$. For differentiated bounds use [Part I, Corollary 10.3, (10.28)](https://arxiv.org/pdf/2403.07628#page=57), which explicitly permits repeated differentiation. The extra multiplier after its leading scale is a bounded scalar times $(1+\tau hs)^{-1/2}$ by $\sigma/\mu=\tau h$. The scalar expansion is the one used in [Part II, (B.8)](https://arxiv.org/pdf/2503.12644#page=19). The multiplier and all fixed derivatives are bounded for $s\ge s_0$ and small $h$. Its Taylor remainders against the Airy coefficients have only polynomial losses in $s$, absorbed by their faster decay. This gives (4) with differentiated remainders.

**The second profile.** Directly from (1) of the finite proof,
$$
W(\mu+\sigma s)
=\frac{2uv}{D}
\left(1+\frac{2(1-\tau)hs+\tau^3 h^3/2}{1+\tau hs}\right),
\quad
D=\frac{4\Gamma((N+1)/2)\Gamma((n+1)/2)}{\Gamma(N/2)\Gamma(n/2)} .
\tag{5}
$$
Indeed $(n-N)^2/\mu=(u-v)^2$ and $1/(uv\mu)=\tau^3 h^3$. For $z=u^2/2$ or $v^2/2$, the log of $\Gamma(z+3/4)/[z^{1/2}\Gamma(z+1/4)]$ has only powers $z^{-2k}$ in its Stirling expansion. This follows from $B_j(1-x)=(-1)^jB_j(x)$ for Bernoulli polynomials in the [log gamma expansion](https://dlmf.nist.gov/5.11.E8). At each order $u^{-4k}+v^{-4k}$ equals $(64h^3)^k$ times a polynomial in $\tau$, since $u^{-1},v^{-1}$ divided by their sum have sum one and product $\tau/4$. Thus $2uv/D=1+O(h^3)$ with a full expansion in $h^3$. On $s\ge s_0$ the rational multiplier in (5) and fixed derivatives are bounded, using $\tau$ bounded away from zero. Expand it on the Airy terms as for (4). In particular $q_0=f_0$ and
$$
q_1=f_1+2(1-\tau)s f_0 .
$$
The absence of odd powers of $z^{-1}$ in the gamma ratio is needed at order $n^{-1}$.

## 3. Fixed lower endpoint, including derivatives

For profiles $f,q$ use the kernel
$$
B=\tfrac12\left[q\diamond f+f\diamond q-f\otimes Tq\right],\qquad
M_\delta(s)=
\begin{pmatrix}
I-B-\frac{\delta}2 f\otimes1&-B(\cdot,s)\\
\frac12(1-\delta Tf)&1-\frac{\delta}2 Tf(s)
\end{pmatrix}
\tag{6}
$$
on the half-line beginning at $s$ plus a scalar, with the integrals of [the finite note](wave-gap.md#1-statement). The finite determinant is $H_\delta(s)^2$. Write $M_{\delta,0}(s)$ for the substitution $f=q=\operatorname{Ai}$.

Translate by $s$ onto $[0,\infty)$ and use $L^2(e^x dx)\oplus\mathbb R$. In this paragraph shifts and derivatives act on the translated profiles. Each kernel $f(s+x+r)$ or $q(s+x+r)$, $x,r\ge0$, defines a Hilbert–Schmidt factor between the unweighted auxiliary space and the indicated space or its dual. For instance the norm is bounded by the square root of
$$
\int_0^\infty\!\int_0^\infty e^x |f(s+x+r)|^2\,dx\,dr.
$$
This is $O_{s_0}(e^{-s})$ in norm by (4), with an extra $h^{m+1}$ for its remainder. The same holds for the individual profiles, their primitives and endpoint evaluations in the corresponding vector or scalar norms. For the column $B(\cdot,s)$ use the same factor paired with the vector $f(s+r)$ or $q(s+r)$. The constant functional has finite norm. Products of two Hilbert–Schmidt factors are trace class. Leibniz's rule now gives expansions in trace norm of $M_\delta-I$ and its fixed derivatives with error $O(h^{m+1}e^{-s})$ and bounded coefficients. The only constant perturbation as $s\to+\infty$ is the lower left functional $1/2$.

The Fredholm determinant of identity plus a trace class operator is entire in the perturbation, with modulus bounded by the exponential of its trace norm. Thus the same expansions hold for the scalar determinant. More explicitly, on a bounded trace norm ball all fixed multilinear derivatives are bounded by Cauchy's formula in finitely many directions. Replace the matrix by its truncated series, then Taylor expand the determinant. Each nonconstant term contains at least one decaying factor. The chain rule gives the same conclusion for $s$ derivatives.

**Identifying the positive roots.** For $\delta=1$ the limiting determinant is $F_1^2$ by the real Wishart limit, or [the earlier calculation](edge-global.md#2-a-row-operation-before-taking-determinants) restricted to its scalar bottom range. For $\delta=-1$ continuity of the nonnegative square root already gives a limit independent of dimension ratio and parity. To identify it use [Forrester and Rains](https://arxiv.org/abs/solv-int/9907008), as written out in [Bornemann, (4.3)–(4.6)](https://arxiv.org/pdf/2403.07628#page=28). At a common physical threshold $x$, the complex Wishart largest-root CDF for $(n,N)$ equals
$$
\tfrac12[E_{+;n,N}(x) E_{-;n+1,N+1}(x)
       + E_{-;n,N}(x) E_{+;n+1,N+1}(x)].
$$
Indeed in the superposition there must be at most one point above $x$. At $x=\mu+\sigma s$ all three standardized arguments differ by $O(n^{-1/3})$ on compacts, including the unitary centering at unshifted dimensions. The determinant convergence is locally uniform. The complex limit is $F_2$, hence the second root is $F_2/F_1$. Both limits are positive and tend to one on the right, so are bounded away from zero on $[s_0,\infty)$. This justifies Taylor expansion of the square root, also with derivatives.

**Coefficient rule.** In (6) insert the series for $f,q$. Expand the determinant and take its square root with constant term $F_\delta$. The coefficient of $h^j$ is $A_{\delta,j}$ in (1). Only finitely many multilinear operations occur at each order and the leading matrix is independent of $\tau$. Hence the coefficients are polynomial in $\tau$. For example, with $M_{\delta,1}$ the coefficient at order one,
$$
A_{\delta,1}=\tfrac12 F_\delta\operatorname{tr}(M_{\delta,0}^{-1}M_{\delta,1}).
\tag{7}
$$
This proves the differentiable fixed-half-line version of (1). It does not assume that the trace in (7) reduces to a particular linear combination of derivatives of the limit.

## 4. Checking the left endpoint uniformly

No unknown constant depending on $s_0$ is used with a moving argument. Take $\ell=1+|s|$ and first consider $-c_m(\log n)^{2/3}\le s\le0$. Constants in the following estimates may depend on $m$ and the aspect bounds.

**Propagation.** With $x$ the scaled real variable, the exact Laguerre equation for $f$ reads
$$
f''+\frac{2\tau h}{1+\tau h x} f'
=\frac{x+h x^2-\tau^2 h^2/4}{(1+\tau h x)^2}f .
\tag{8}
$$
This follows by applying the [wave ODE](edge-global.md#3-extending-the-kernel-comparison-left-of-zero) to $k=N-1,d=n-N$ and using $\sigma^4/(4\mu^2)=h$. The coefficients in (4) solve the formal hierarchy from (8). To justify matching coefficients when $\tau$ varies, multiply by $(1+\tau h x)^2$, substitute the twice differentiated expansion on any fixed compact and take limits successively after dividing by $h^j$. At each step every limiting $\tau$ in $(0,1)$ is realized by a sequence with fixed positive limiting aspect ratio, so the polynomial identity holds identically before the next division.

On $[s,0]$ the residual after order $m$ is then at most $C h^{m+1}\ell^C$ by the polynomial Airy formulas and the denominator bound. At zero the value and derivative errors are $O(h^{m+1})$. For the error $w$, use the system for $(\sqrt\ell\,w,w')$, whose coefficient norm is $O(\sqrt\ell)$, and Gronwall over length at most $\ell$. Thus the function error on that interval is at most $h^{m+1}e^{C\ell^{3/2}}$. Equation (5) transfers this to $q$. On the positive axis retain the original decay.

Now use $L^2([s,\infty),e^{x_+}\,dx)\oplus\mathbb R$. By the factor bounds of [the global comparison](edge-global.md#3-extending-the-kernel-comparison-left-of-zero) and the same endpoint-vector estimate as in Section 3, the trace norm remainder in (6) is bounded by $h^{m+1}e^{C\ell^{3/2}}$. Each nonconstant coefficient has polynomial norm growth in $\ell$, since its profiles have polynomial growth on the negative axis. All these estimates apply as well to the finitely many coefficients of the polynomials in $\tau$.

**Inversion.** At order zero write $P=\operatorname{Ai}\diamond\operatorname{Ai}$, so $B_0=P-\operatorname{Ai}\otimes T\operatorname{Ai}/2$. Start with the matrix having diagonal $I-P,1$, upper right $-B_0(\cdot,s)$, and zero lower left. Its determinant is $F_2(s)$ and its inverse costs at most $e^{C\ell^{3/2}}$ in operator norm by [the Airy inverse bound and its independent verification](edge-global.md#4-inverse-of-the-limiting-matrix). Adding two rank-one operators gives $M_{\delta,0}$, since changes to the first row have range in the span of $\operatorname{Ai}$ and those to the second row in the scalar coordinate. All four factors have polynomial norm bounds. The two-dimensional determinant in the inverse formula is $F_\delta^2/F_2$. By [Baik, Buckingham and DiFranco, (16) and (18)](https://arxiv.org/pdf/0704.3636#page=3),
$$
\log F_\delta(s)=-|s|^3/24+O(\ell^{3/2}),\qquad
\log F_2(s)=-|s|^3/12+O(\ell^{3/2}).
$$
Hence that determinant is at least $e^{-C\ell^{3/2}}$ for either sign. Applying the adjugate formula and then the rank-two inverse formula as in the cited proof gives $\|M_{\delta,0}^{-1}\|\le e^{C\ell^{3/2}}$.

**Expansion relative to the limit.** Factor out $M_{\delta,0}$ before taking the determinant. The remaining matrix is $I+Z$ with $\|Z\|_1\le h e^{C\ell^{3/2}}$, uniformly small for sufficiently small $c_m$. Its order-$m$ remainder is at most $h^{m+1}e^{C_m\ell^{3/2}}$. The analytic Taylor expansion of $\sqrt{\det(I+Z)}$ at zero has bounded derivatives on a sufficiently small trace norm ball by the exterior-power bound $|\det(I+Z)-1|\le e^{\|Z\|_1}-1$. The root is chosen near one. Multiplying the resulting series by $F_\delta(s)$ gives exactly the rule in Section 3, since changing weights at fixed $s$ gives equivalent spaces. The error is bounded by
$$
C_m h^{m+1}F_\delta(s)\exp(C_m\ell^{3/2}).
$$
For $m=0$ this proves (2). For arbitrary $m$ this proves the required absolute bound, since the negative cubic dominates. The same coefficient rule gives $|A_{\delta,j}|\le F_\delta e^{C_j\ell^{3/2}}$ on the entire negative axis, also after fixed $\tau$ derivatives. For this last conclusion the coefficient estimates use only the limiting inverse and the explicit Airy profiles, without any restriction involving $n$.

**Beyond the window.** At the left endpoint $s_*=-c_m(\log n)^{2/3}$ both $H_\delta(s_*)$ are smaller than every inverse polynomial by the relative comparison. Further left $H_+$ is nondecreasing in its argument. For the other sign use
$$
H_-(s)\le 2\Pr(K(s)\le1)\le 2\Pr(K(s_*)\le1)\le2H_-(s_*),\quad s\le s_* .
$$
Here $K(s)$ counts roots above $\mu+\sigma s$. Monotonicity of $H_-$ itself would be false. The coefficient bounds cover that same tail. This finishes (1).

## 5. Sharp adjacent-size test

Take (1) through $m=2$, so the error is $O(n^{-2})$. Put $\rho=(N-1/2)/(n-1/2)$. Then $h=(n-1/2)^{-2/3}a(\rho)$ and $\tau=b(\rho)$. Deleting one column replaces $\rho$ by $\rho-1/(n-1/2)$. All fixed parameter derivatives of the first two coefficients are bounded uniformly in $s$ on compact aspect ranges by Sections 3 and 4. The order-two term therefore changes by $O(n^{-7/3})$. The first term gives (3) by Taylor expansion. This proof needs the same coefficients across parities through at least order two.

To see nonvanishing without assuming the linear form hypothesis, use (7) for large positive $s$. In the translated space of Section 3, $M_{\delta,0}$ approaches the lower triangular matrix with identity diagonal and lower left functional $1/2$. Every entry involving two waves has norm at most a polynomial in $s$ times $e^{-4s^{3/2}/3}$, by the Airy right tail and $(s+t)^{3/2}\ge s^{3/2}+3\sqrt{s}\,t/2$ for $t\ge0$. Entries with one wave have half this decay exponent. These bounds hold also for first-order coefficients and their $\tau$ derivatives. The upper right is quadratic. Thus replacing the inverse in (7) by the limiting triangular inverse, and $F_\delta$ by one, costs only a polynomial times $e^{-4s^{3/2}/3}$. The linear part of the trace comes from both diagonal entries, giving
$$
\begin{aligned}
A_{\delta,1}(s,\tau)
&=-\tfrac{\delta}2\int_s^\infty f_1(x,\tau)\,dx
   +O((1+s)^C e^{-4s^{3/2}/3})\\
&=-\tfrac{\delta}{10}\left[(3-\tau)\operatorname{Ai}'(s)
 +(2\tau-1)s^2\operatorname{Ai}(s)\right]
   +O((1+s)^C e^{-4s^{3/2}/3}).
\end{aligned}
$$
The second equality uses $\operatorname{Ai}''(s)=s\operatorname{Ai}(s)$ and integration by parts. The same error estimate applies when differentiating in $\tau$. The derivative of $a(g)(3-b(g))$ is strictly negative since $a'<0$, $b'\ge0$ for $g\le1$ and $b\le1$. The other function $s^2\operatorname{Ai}(s)$ has a different leading polynomial power from $\operatorname{Ai}'(s)$ by [the Airy asymptotics](https://dlmf.nist.gov/9.7). The profile in (3) cannot vanish identically.

## 6. Reproduction and limitations

[Exact tests](check_wave.py) use rational arithmetic. They check the two Laguerre differential identities at 132 degree and parameter choices, including $\alpha=-1,0$. They compare the two finite determinants to ordered monomial integrals at 192 combinations of size, parameter, sign and rational substitutions for the threshold and its exponential. For the minus sign, the ordered calculation takes a derivative of the squared generating function at count weight zero. This exercises the cross term and odd border. These checks complement the [earlier even-size tests](check_global.py).

A separate check bypasses the real Pfaffian entirely. Both signs computed from (6) at consecutive shapes are combined using the superposition in Section 3, at a common physical threshold $x$. Compare this with the complex Wishart CDF
$$
\det\left[\int_0^x t^{n-N+i+j}e^{-t}dt\right]_{i,j=0}^{N-1}
\Big/\prod_{i=0}^{N-1} i!(n-N+i)! .
$$
This is the Vandermonde square integral divided by its full value, the latter obtained from the monic Laguerre norms. The test uses 80 digits for that determinant. It checks signs, units and the degree shift jointly.

[The numerical test](wave_test.py) compares (6) with the [incomplete gamma Pfaffian](minor_pfaffian.py). See [Forrester, Kumar and Shen](https://arxiv.org/abs/2411.15635) for the more general conditioned gap computation. Adding twice the cross-region wedge and twice the upper border to the truncated moment matrix produces the one-count combination because higher powers of that wedge vanish. The finite calculation uses 110 decimal digits. The operator calculation uses 112 Gauss–Legendre nodes on the translated interval $[0,40]$ for the outer variable and the diamond integrals. The first coefficient in (7) is computed by a complex step in the profiles and checked against the formula
$$
\frac{(1-2\tau)s^2 F_\delta'(s)+(\tau-3)F_\delta''(s)}5
$$
suggested by [Bornemann (6.2a)](https://arxiv.org/pdf/2403.07628#page=35) and the relations in his Section 4. The independent computation differentiates the determinants of $I-\delta H_s$, where $H_s(x,y)=\operatorname{Ai}(s+x+y)$ on the positive half-line, using [Ferrari and Spohn (16), (33)](https://arxiv.org/pdf/math-ph/0505012#page=4). The agreement at selected points is numerical. A [separate algebraic argument](edge-linear.md) gives this formula and the following coefficient. The nonvanishing argument in Section 5 uses only the large-positive-$s$ trace.

```text
36 superpositions, maximum difference 4.5e-14
Airy laws and first coefficients, maximum difference 5.9e-14
192 finite comparisons, maximum difference 3.4e-14
g  n    minor minus full at s=0 times n^(5/3), plus and minus
1.0 8 +0.01008421 -0.00867957
1.0 16 +0.01059928 -0.00914665
1.0 32 +0.01091470 -0.00940751
1.0 64 +0.01114673 -0.00959257
1.0 128 +0.01131889 -0.00972854
1.0 limit +0.01170392 -0.01003361
0.5 8 +0.03028235 -0.02480500
0.5 16 +0.03471701 -0.02961540
0.5 32 +0.03615655 -0.03104053
0.5 64 +0.03707298 -0.03185314
0.5 128 +0.03777301 -0.03244280
0.5 limit +0.03952343 -0.03388289
```

The last rows use two precisions for each adjacent pair. At $128\times128$ the first comparison at 125 and 180 digits failed a $10^{-23}$ agreement test. Repeating at 210 and 260 digits passed. Elsewhere the 125 and 180 digit comparison passed. The limits are the derivatives in (3) computed from (7), using that the first coefficient is affine in $\tau$. The calculation checks dimensions where the smaller size in a pair is odd. Neither numerical approach has certified rounding errors.

Run `python3 -B check_wave.py` using standard Python and `python3 -B wave_test.py` with NumPy, SciPy and mpmath. [Bornemann's quadrature](https://arxiv.org/abs/0804.2543) and [RandomMatrices.jl](https://github.com/JuliaMath/RandomMatrices.jl/blob/0fde454787f3ccbfcef251e383c12ceb9b80380c/src/densities/TracyWidom.jl#L31-L87) are relevant numerical precedents.

**Priority and scope.** Even–odd relations, the wave expansion and the anticipated structure of the answer all have precedents. See [the finite derivation](wave-gap.md#5-what-is-inherited), [Ma's fixed-half-line estimate](https://arxiv.org/pdf/1203.0839#page=4), [Bornemann's parity treatment of level densities](https://arxiv.org/pdf/2503.12644#page=11) and [his broader generating-function hypotheses](https://arxiv.org/pdf/2506.18673#page=15). The parts to examine for duplication or gaps are the one-wave reduction for the two gap combinations, the passage from scalar expansions to a trace norm expansion, and the sharp adjacent CDF consequence. These are hand arguments subject to further review. No priority claim.
