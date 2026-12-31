# Uniform expansions for the entire edge count distribution

**Candidate hand proof · 30 December 2026**

[Ordered formula and inverse audit](edge-ordered.md) · [Wave estimates](wave-branch.md) · [Reduction to derivatives](edge-contour.md) · [Computations](ordered_test.py) · [Direct endpoint audit](edge-confluent.md)

The question is whether the count calculation survives zeros of the limiting generating function. An ordered Pfaffian series gives factorial bounds term by term. These control complex weights, every count at once and both parity classes. The argument also permits a check on the dimension restrictions and on the Gaussian limit.

There are two distinct claims. The **analytic estimate** uses the [Laguerre wave proof](wave-branch.md) and [signed ordered formula](edge-ordered.md). It is independent of the two proposed linear reductions. The **polynomial representation** additionally uses one of those reductions. All statements here concern classical reference ensembles before column normalization.

**Independent audit.** A [Gram representation and a common polynomial approximation](edge-count-tail.md) recover the summation bound without counting pairings. Under the same wave input they give a stronger error summable against $e^{\delta k^2}$ for some $\delta>0$. An independent interpolation obstruction at the last possible count prevents a higher power of $k$ uniformly, even among classical Laguerre laws of integral shape.

**Derivative audit.** The [argument from a single integrated value](branch-jets.md) checks the remainder under differentiation and tests sharpness for each fixed count in threshold interval norm. It keeps both the earlier uniform wave input for the full shape range and the separate restrictions for the continued source.

## 1. Models, centering and claims

Use the conventions of [Bornemann III, Appendix A](https://arxiv.org/pdf/2506.18673#page=17). Let $N$ be the number of levels, $\beta=1$ or $4$ the power of the absolute Vandermonde and $c_1=1/2$, $c_4=1$. The Gaussian weight on the line is $e^{-c_\beta X^2}$. The Laguerre weight on the positive half-line is $X^\alpha e^{-c_\beta X}$ for any real $\alpha>-1$. In particular the real white Wishart matrix with $n$ rows and $N$ columns has $\beta=1$ and $\alpha=(n-N-1)/2$ for the **unscaled** Gram matrix.

Put $M=N$ for $\beta=1$ and $M=2N+1$ for $\beta=4$. For Laguerre use
$$
d=\begin{cases}2\alpha+1 &\beta=1,\\ \alpha-1 &\beta=4,\end{cases}
\qquad v=\sqrt{M-1/2},\qquad u=\sqrt{M+d-1/2},
$$
$$
\mu=(u+v)^2,\quad \sigma=(u+v)(1/u+1/v)^{1/3},\quad
h=(1/u+1/v)^{4/3}/4,\quad \tau=4uv/\mu .
$$
For Gaussian use the same $v$ and
$$
\mu=\sqrt2\,v,\qquad \sigma=1/(\sqrt2\,v^{1/3}),\qquad
h=1/(4v^{4/3}),\qquad \tau=0 .
$$
Here $h\asymp N^{-2/3}$ uniformly. The symplectic parameters use the size of the **orthogonal source** for decimation. In particular $M-1/2=2N+1/2$ there.

Let $K$ count levels above $\mu+\sigma s$ and let $C_{\beta,N}(s,z)=\mathbb E z^K$. For the Airy Hankel kernel $H_s(x,y)=\operatorname{Ai}(s+x+y)$ on $[0,\infty)$ put $F(s,w)=\det(I-wH_s)$. The limiting generating functions are
$$
\begin{aligned}
C_1(s,z)&=\tfrac12[F(s,w)+F(s,-w)]
+\tfrac{z-1}{2w}[F(s,-w)-F(s,w)],\qquad w^2=1-z^2,\\
C_4(s,z)&=\tfrac12[F(s,w)+F(s,-w)],\qquad w^2=1-z .
\end{aligned}
\tag{1}
$$
The expressions are entire in $z$ with removable values at $w=0$. The coefficient $z-1$ is important in the first formula, as in [the earlier correction](edge-count.md#1-statement).

**Analytic estimate.** Fix $m,l\ge0$ integral and $s_0$ real. There are coefficients $C_{\beta,j}^*(s,z,\tau)$ entire in $z$, smooth in $s$, polynomial in $\tau$ and independent of $N$, with $C_{\beta,0}^*=C_\beta$. Define signed errors
$$
e_k(s)=[z^k]\left(C_{\beta,N}(s,z)-\sum_{j=0}^m h^j C_{\beta,j}^*(s,z,\tau)\right).
$$
For all sufficiently large $N$ and **all** $s\ge s_0$, $\alpha>-1$ and $k\ge0$,
$$
\left|\partial_s^l e_k(s)\right|
\le A h^{m+1}\,
\frac{B^{r}}{r!}\,\exp\!\left(-b\max(1,k)s_+\right),
\quad
(r,b)=
\begin{cases}
(\lfloor k/2\rfloor,1)&\beta=1,\\
(k,2)&\beta=4 ,
\end{cases}
\tag{2}
$$
where $s_+=\max(s,0)$ and $A,B$ depend only on $m,l,s_0$. The coefficient construction is in Sections 2–4. In particular for every fixed $R<\infty$ with $R\ge1$,
$$
\sum_{k\ge0}R^k|\partial_s^l e_k(s)|\le A_R h^{m+1}e^{-b s_+}.
\tag{3}
$$
This gives the expansion with any fixed number of $z$ derivatives on every compact complex disk, including at the zeros of the limiting function. For $1\le k\le N$ the CDF of the $k$th largest level is the sum of count probabilities through $k-1$. Its corresponding absolute error, also with $l$ derivatives, is bounded by the right side of (2) with a changed constant. Indeed at $z=1$ the constant law is one and all corrections vanish. Sum the errors from $k$ to infinity instead. This is a fixed lower bound on $s$, even for growing ranks. It supplies neither relative tail errors nor a bulk expansion around a moving rank.

**Linear representation under the algebraic reduction.** Using [the contour reduction](edge-contour.md) or [the exterior argument](edge-exterior.md), the coefficients at $j\ge1$ are
$$
C_{\beta,j}^*=\sum_{i=1}^{2j}P_{ji}(s,\tau)\partial_s^i C_\beta,\qquad
P_{ji}\in\mathbb Q[s,\tau]
\tag{4}
$$
with the same polynomials for both symmetries. To see the logical dependence, it suffices to establish the representation for the auxiliary function at comparable integral Laguerre dimensions and $-1<w<1$. Its coefficients from Section 2 are entire in $w$ and polynomial in $\tau$. Uniqueness by successive orders along sequences with any fixed limiting ratio identifies these coefficients. The identity theorem and polynomial equality extend to all complex $w$ and every $\tau$ including zero. The two operations in (1) commute with the operators in (4). The analytic estimate (2) is proved without this step.

## 2. Analytic estimates before changing parameters

Use $M$ orthogonal levels with Laguerre parameter $d>-1$. In [the ordered formula (3)](edge-ordered.md#1-selecting-ordered-levels) and its [kernel identity (7)](edge-ordered.md#3-a-telescoping-derivative), pass to standardized variables. The two profiles $f,q$ are exactly those in [the wave estimate (1)](wave-branch.md#1-statement), there with dimensions $(M+d,M)$. For now use $d\ge0$. Section 3 verifies what we need for $-2<d<0$, including an analytic continuation where there is no orthogonal probability measure.

Write $a_p(s)$ for the coefficient of $w^p$ in (3) of the ordered proof, including its factor $2^{-p}$. To form $a_{p,j}(s,\tau)$ substitute the series of $f,q$ into
$$
D(x,y)=\int_0^\infty \left[f'(x+t)q(y+t)-q(x+t)f'(y+t)\right]dt
$$
and take the coefficient of $h^j$ in that ordered integral. Each pair in a Pfaffian term contributes two wave factors, except that a pair containing the scalar border contributes one. Thus every product has exactly $p$ wave factors. In particular $a_0=1$, with no corrections.

Here and below the estimates for the continued data refer to the same integrals. For $p\ge1$ put $r=\lfloor p/2\rfloor$. For a constant $L$ depending only on the fixed orders and $s_0$,
$$
\begin{aligned}
|\partial_s^l a_{p,j}| &\le L^p e^{-p s_+}/r!\quad (0\le j\le m),\\
\left|\partial_s^l\left(a_p-\sum_{j=0}^m h^j a_{p,j}\right)\right|
 &\le h^{m+1} L^p e^{-p s_+}/r!.
\end{aligned}
\tag{5}
$$
To prove it, translate all arguments to $s+x_i$. The wave bounds through derivative $l+1$ give a constant times $e^{-s_+-x_i-t}$ per factor, including the factor $h^{m+1}$ for a wave remainder. Each translation integral costs $\int_0^\infty e^{-2t}dt=1/2$. Expanding both products for each skew entry costs at most $2^p$. There are at most $p^l$ assignments of derivative operations and $(m+2)^p$ choices of coefficients or remainders. Every term omitted from the order-$m$ polynomial carries at least $h^{m+1}$ since $h<1$. The ordered integral of $\prod e^{-x_i}$ is $1/p!$. The numbers of pairings divided by $p!$ are exactly $1/(2^r r!)$ at **both** $p=2r$ and $p=2r+1$. This proves (5) after enlarging $L$. It justifies the differentiations and the entire series with no square root or lower bound for a determinant. The finite integral vanishes for $p>M$, but the coefficient expansion must still be estimated there. The same product estimate does so.

**Leading term.** Put $f=q=\operatorname{Ai}$. Here is a direct check of (1)'s underlying determinant. On the upward vertical line $\Gamma$ of real part one use $d\nu_s(z)=e^{z^3/3-sz}dz/(2\pi i)$. The Airy contour for each variable turns $D$ into the pair factor $S_{ij}=(z_j-z_i)/(z_i+z_j)$ and the border into $-1$. Thus the Pfaffian in these variables is $(-1)^p\Delta_*$, where $\Delta_*=\prod_{i<j} S_{ij}$ by [Schur's identity](https://arxiv.org/pdf/1706.01029). For the odd case a final column of ones gives the same product, by sending the extra variable to infinity.

Antisymmetrizing the remaining exponentials gives $\det[e^{-z_i x_j}]/p!$. The integral of this determinant over $x_1>\ldots>x_p>0$ is $\Delta_*\prod z_i^{-1}$. Indeed its ordered pair moments are $S_{ij}/(z_i z_j)$ and the border is $1/z_i$, so de Bruijn and Schur apply again. Including $2^{-p}$ gives
$$
a_{p,0}=\frac{(-1)^p}{p!}\int_{\Gamma^p}
\det\!\left[\frac1{z_i+z_j}\right]\prod_i d\nu_s(z_i).
$$
This uses Cauchy's determinant. The right side is the Fredholm coefficient of $H_s$, by expanding the Airy kernel in the same exponentials and integrating their pairings on the half-line. The contour density has Gaussian decay in the imaginary part and all exponential vectors have the same finite $L^2$ norm. This justifies the fixed-order integrals and trace class approximation by quadratures. We have proved $\sum_{p\ge0}a_{p,0}w^p=F(s,w)$ independently of the earlier Airy block factorization.

## 3. Checking the lower endpoint in the Laguerre parameter

Two ranges require care. The orthogonal density permits $-1<d<0$. The symplectic law below will also use coefficients with $-2<d\le-1$. There we continue the integrals over **selected** levels strictly above a positive cut. We never normalize a putative orthogonal ensemble in that range.

For fixed $M\ge4$ and fixed positive physical threshold, each integral in [the ordered formula](edge-ordered.md) expressed via the two profiles is real analytic in $d>-2$. In physical variables this follows directly from (7) of that note by domination on each small complex neighborhood. The denominators in the integrals are separated from zero by the cut, the gamma factors are regular locally and the profiles decay exponentially at infinity. Integrals of order $p>M$ therefore remain zero. For the differentiated asymptotic bounds we must actually prove uniform wave estimates, since analytic continuation alone gives no uniform remainder.

Use [the chi product proof](wave-branch.md) with $N=M$ and $n=M+d$. The positive branch and its scalar comparison in Section 3 there apply unchanged. Both chi degrees are positive, $u/v\to1$ uniformly over $-2<d<0$, and $g$ stays bounded by $\sqrt{nM}/(uv)$. The exact differential equation on $X>0$, the formal equations, right-hand comparison and energy argument on $x\ge-1/(2h)$ are unchanged. The issue is the one transform used for the amplitude. For $-2<d<-1$ the ordinary integral of $V$ and the original norm $\int X V^2$ both diverge. At $d=-1$ both exist because the polynomial vanishes at zero. The ordinary transform then differs from the continued one by the endpoint term described below. An [alternative using the transform of $X V$](edge-confluent.md#2-determine-the-amplitude-using-one-extra-power-of-the-variable) avoids the subtraction on this entire range.

Fix $t_*=1/2$, $\lambda=t_*/\sigma$, $\eta=(d+1)/2$, $\delta=M^{-2}$. In the notation of [the wave proof](wave-branch.md#1-statement) write
$$
e^{\lambda X} V(X)=X^{\eta-1} P(X),\qquad
P(X)=(-1)^{M-1}2^{(1-d)/2}\frac{\Gamma((M+1)/2)}{\Gamma((M+d)/2)}
e^{-(1/2-\lambda)X} L_{M-1}^{d}(X).
$$
Replace the integral over $(0,\delta)$ before centering by
$$
P(0)\frac{\delta^\eta}{\eta}+\int_0^\delta X^{\eta-1}[P(X)-P(0)]\,dX .
\tag{6}
$$
Use the removable value at $\eta=0$ since $L_{M-1}^d(0)=\Gamma(M+d)/[\Gamma(M)\Gamma(d+1)]$ has a simple zero there. This is the ordinary integral for $d>-1$. The sum of (6) and the ordinary integral from $\delta$ to infinity, multiplied by $e^{-\mu\lambda}$, is analytic through $d=-1$. The first-transform identity [there, (4)](wave-branch.md#2-exact-separation-including-the-endpoint-defect) extends by equality on $d>0$. Its right side is real analytic by the chi integral, locally also for complex degrees with positive real part, since $|\rho|<1$ locally for large $M$. At $d=-1$ the first term in (6) has removable value $2(-1)^{M-1}$. Simply integrating the pointwise wave at that parameter omits it. See [the independent check](edge-confluent.md#2-determine-the-amplitude-using-one-extra-power-of-the-variable).

Here are explicit safeguards for the error in using this identity.

* The absolute value of (6) is polynomially bounded in $M$ uniformly. The ratio $1/[\eta\Gamma(d+1)]$ has a removable singularity and stays bounded. The coefficient of $X^k$, $k\ge1$, in the Laguerre polynomial has modulus
$$
\frac{\Gamma(M+d)}{\Gamma(M-k)\Gamma(d+k+1)k!}\le C M^{k+C}/k!
\qquad (1\le k<M)
$$
by gamma ratios and boundedness of reciprocal gamma on the positive axis. This gives a polynomial bound on $P'$ for $0\le X\le\delta$, and $\eta>-1/2$ bounds the integrated difference. Centering gains $e^{-t_*/(\tau h)}$.
* On $X\ge\delta$ one can use $\int_0^\infty X^3 V(X)^2\,dX=O(M^C)$. In fact $L_{M-1}^d=L_{M-1}^{d+2}-2L_{M-2}^{d+2}+L_{M-3}^{d+2}$. The shifted orthogonality has exponent $d+2>0$. The three squared norms after including the prefactor are polynomially bounded by gamma ratios, uniformly also as $d\downarrow-2$. Thus $\int_\delta^\infty |V|$ has a polynomial bound by Cauchy–Schwarz with $\int_\delta^\infty X^{-3}dX$. On the discarded part $x<-1/(2h)$ the centered tilt gains $e^{-t_*/(2h)}$.

Consequently the discarded contribution is smaller than every power of $h$. The same amplitude comparison as in [Section 4 of the wave proof](wave-branch.md#4-recovering-a-wave-from-one-positive-tilt) gives the differentiated expansion of $f,q$ on each fixed lower-bounded half-line. The regularization was only a way of evaluating a scalar. The kernels and all count integrals are ordinary integrals at their positive physical cuts. This proves (5) over the additional parameter range.

## 4. Count probabilities and the two symmetry classes

For $\beta=1$ the ordinary count generating function is exactly
$$
\sum_{r\ge0}\left[a_{2r}(s)+(1-z)a_{2r+1}(s)\right]\,(1-z^2)^r .
\tag{7}
$$
For each realization use (1) of [the signed proof](edge-ordered.md) to check this by replacing $w^{2r}$ by $(1-z^2)^r$ and $w^{2r+1}$ by $(1-z)(1-z^2)^r$. This reproduces $z^K$.

For $\beta=4$ the ordinary count generating function is exactly
$$
\sum_{r\ge0}a_{2r}(s)(1-z)^r .
\tag{8}
$$
For $d>-1$, use the [Forrester–Rains decimation](https://arxiv.org/abs/solv-int/9907008) in [Bornemann III (3.1)–(3.3)](https://arxiv.org/pdf/2506.18673#page=11). Keeping the even ranks of $2N+1$ orthogonal levels gives the symplectic law and replaces $K$ by $\lfloor K/2\rfloor$. Here the orthogonal weight has power $(d-1)/2$ and the symplectic power is $d+1=\alpha$. Take the even part of the auxiliary function with $w^2=1-z$. For $-2<d\le-1$ continue the equality at each fixed positive physical cut. On the left the symplectic integral is real analytic locally for $\alpha>-1$ by local domination and positivity of its normalizer. On the right use Section 3. After continuation one may evaluate at the moving cut, which is positive on the stated half-line for all sufficiently large $N$ since $\sigma/\mu=\tau h$. [A direct confluent Vandermonde proof](edge-confluent.md#1-start-with-the-symplectic-integral) gives (8) throughout $\alpha>-1$ without continuation.

Define $C_{\beta,j}^*$ by replacing $a_p$ with $a_{p,j}$ in (7) or (8). Each fixed order is polynomial in $\tau$ with degree bounded independently of $p$ since the total positive order across factors is $j$ and the leading data are independent of shape. The factorial bound proves local uniform convergence with derivatives. At order zero these combinations give (1).

To check (2), put $x=e^{-s_+}$. A coefficient at $z^{2k}$ or $z^{2k+1}$ in (7) costs at most $\binom{r}{k}$ from each contributing power with $r\ge k$. For even indices both terms contribute and for odd indices only the second. For $k\ge1$ use
$$
\sum_{r\ge k}\binom{r}{k}\frac{(L^2 x^2)^r}{r!}
=\frac{(L^2x^2)^k}{k!}\exp(L^2x^2),
$$
retaining the extra $Lx$ for the odd term. When $k=0$ the term $a_0$ has zero error. The remaining even powers gain $x^2$ and the odd powers at least $x$. For (8) the same sum applies directly to the coefficient at $z^k$, with no odd part and with the constant error gaining $x^2$. This gives (2) and (3), including all stated threshold derivatives. The tail bound for ranks follows since $\sum_{r\ge j} B^r/r!\le B^j e^B/j!$.

**Independent check at the excluded endpoint.** Fix the size and a positive physical cut. As $\alpha\downarrow-1$, one level collapses to zero and the remaining count law tends to that of $N-1$ levels with exponent $\beta-1$. Indeed multiply numerator and denominator by $\epsilon=\alpha+1$ and integrate the smallest level $y$ first. For fixed remaining levels, $\epsilon y^{\epsilon-1}dy$ on $(0,X_{N-1})$ concentrates at zero with mass tending to one. Each cross difference contributes $X_i^\beta$ in the limit. To dominate for $0<\epsilon<1$, use $(X_i-y)^\beta\le X_i^\beta$, $X_{N-1}^\epsilon\le1+X_{N-1}$, the bounded count weight at fixed size and exponential decay. This gives integrability even near zero. The normalization cancels in the ratio.

The continued ordered formula agrees exactly. Write $a=1$ for $\beta=1$ and $a=2$ for $\beta=4$. The limiting source has $d=-a$. Interchanging its dimensions gives source size $M-a$ and $d'=a$, precisely the reduced model above. In particular for the symplectic law the reduced exponent is $3$. The finite sum identity
$$
L_{M-1}^{-a}(X)=(-X)^a\frac{(M-1-a)!}{(M-1)!} L_{M-1-a}^{a}(X)
$$
and gamma duplication show that the full signed wave $V$ is unchanged. The multiplier also agrees since $\ell,\kappa,B$ are symmetric under this interchange. Thus (7) and (8) have the correct boundary values, including their signs. This tests the continuation independently of its high-dimensional estimates.

**Gaussian limit.** Keep $M$ fixed and sufficiently large. Send the larger integer dimension $n=M+d$ to infinity in the orthogonal source. The matrix $(X^\top X-nI)/\sqrt{2n}$ for a standard real Gaussian array $X$ converges by the fixed-dimensional central limit theorem to a real symmetric Gaussian matrix with diagonal variances one and off-diagonal variances $1/2$ and independent upper triangle. The standardized cut in these units tends to $\sqrt2 v+s/(\sqrt2 v^{1/3})$. The eigenvalue cut has no atoms, so the count probabilities converge to those for the stated Gaussian orthogonal weight. Decimation gives the corresponding Gaussian symplectic statement.

To pass the derivatives, apply the bounds for any fixed coefficient at orders through $l+1$ in the threshold on compact intervals, using a slightly smaller lower bound. They bound the finite probabilities and their derivatives uniformly by (2) and the coefficient estimates (5). Compactness in $C^l$ and uniqueness of the pointwise limit identify the derivative limits at fixed $M$. Pass to the limit pointwise in (2), whose constants are uniform in $n$ and $s$. This gives the entire half-line bound with the limiting $h$ and $\tau=0$. No interchange of a dimension-dependent rank with a weak limit is needed.

## 5. Numerical stress tests

Run `python3 -B ordered_test.py` and `python3 -B count_vector_test.py` with NumPy, SciPy and mpmath. These experiments use finite integrals and floating point quadratures. Precision agreement gives no certified error bound.

**Finite signs and continuation.** [The finite test](ordered_test.py) computes the ordered series in the Laguerre basis. A principal Pfaffian of the tridiagonal matrix vanishes unless the selected indices can be matched by adjacent pairs, after removing the last index if it is paired with the border. Integration of each minor uses ordered upper moments. For monomial powers starting at $\eta-1$, put
$$
m_j=\int_T^\infty y^{\eta+j-1}e^{-y/2}dy .
$$
For the descending skew moment $J_{ij}$ on $(T,\infty)$, integration by parts in the first power gives
$$
J_{i+1,j}=2(\eta+i)J_{ij}
+4\Gamma(2\eta+i+j,T)-2T^{\eta+i}e^{-T/2}m_j .
$$
Here $T>0$ is the physical cut and $\Gamma(a,T)$ is the upper incomplete gamma function. Start at the diagonal and use skewness. This recurrence is regular at $\eta=0$.

For an orthogonal cross-check the code weights each selected level by $z$ in a full de Bruijn integral, with the full moments computed from incomplete beta functions. This comparison shares the upper-moment routine. The symplectic comparison uses an independent confluent Vandermonde integral. In monomial indices $i<j$ its matrix entry is
$$
(j-i)\big[\Gamma(\alpha+i+j)+(z-1)\Gamma(\alpha+i+j,T)\big].
$$
This follows by integrating the antisymmetrized pair of evaluations and first derivatives at each point. The Gaussian version uses moments of $e^{-X^2}$ on the full line and upper interval. Divide each Pfaffian by its value at $z=1$.

At $z=-1+2i$, the maximum absolute discrepancy in 20 orthogonal and 28 symplectic comparisons was below $7\cdot10^{-92}$ with 105 digits and below $7\cdot10^{-144}$ with 155 digits. These cases include $d=-1.999999,-1.5,-1$ for (8) and $d=-0.999999$ for (7). At each of $d=-1,-2$ the test also compares all signed coefficients with the smaller positive-parameter source, for four odd source sizes and two cuts. The maximum difference over those 16 endpoint comparisons was below $3\cdot10^{-97}$ at 100 digits and $4\cdot10^{-152}$ at 155 digits.

**High-order checks.** At $s=-1$, $z=1+2i$ the table shows absolute errors for 32 symplectic levels against the confluent integral. The approximation evaluates (4) by [the contour recursion](check_contour.py) and [Airy determinant derivatives](exterior_test.py), using two quadrature sizes.

| Model | Leading term | Through order two | Through order five |
|---|---:|---:|---:|
| Gaussian | $1.51\cdot10^{-3}$ | $8.08\cdot10^{-7}$ | $1.32\cdot10^{-10}$ |
| Laguerre, $\alpha=-1/2$ | $1.59\cdot10^{-3}$ | $1.55\cdot10^{-6}$ | $2.62\cdot10^{-10}$ |
| Laguerre, $\alpha=6401$ | $1.39\cdot10^{-3}$ | $8.05\cdot10^{-7}$ | $1.30\cdot10^{-10}$ |

A first reference calculation at $\alpha=6401$ with 164 digits gave a spurious value differing by about $2.10$ from the high-precision answer. The monomial moments are very poorly conditioned. At 219 and 280 digits the difference fell below $3\cdot10^{-33}$. The final test uses $120+5N$ and $180+5N$ digits throughout, with differences below $10^{-30}$. The [scaled tridiagonal calculation](edge-confluent.md#3-finite-computation-without-monomial-moments) reproduces the high-precision value in double precision for this example.

**Simultaneous count errors.** [The vector test](count_vector_test.py) sets $s=-2$, $\alpha=-1+1/N^2$ for the actual number of levels $N$. It computes the finite probabilities by summing the ordered coefficients using (7) or (8) at 110 and 160 digits. It extracts the first 20 approximate probabilities by Fourier sampling on $|z|=1.6$ with 32 and 48 angles, using 60 and 92 Airy quadrature nodes respectively. The diagnostic is $\sum_{k=0}^{19}1.25^k|\text{error}_k|$. It includes all possible finite counts in these examples. It omits the approximating series beyond 19 and does not bound Fourier aliasing. The two grids differed by less than $6\cdot10^{-14}$ in this weighted norm.

| $\beta$ | $N$ | Leading term | Through order two | Through order five |
|---:|---:|---:|---:|---:|
| 1 | 7 | 0.16129 | 0.0078083 | 0.00036213 |
| 1 | 17 | 0.072973 | 0.00099275 | 0.0000057432 |
| 4 | 3 | 0.047158 | 0.0073662 | 0.00039492 |
| 4 | 8 | 0.017394 | 0.00073048 | 0.0000050024 |

## 6. Scope and prior results

The transformations, target linear forms and duality are due to [Bornemann III, (3.4)–(3.7), Hypotheses I–II and conditional Theorem 3.4](https://arxiv.org/pdf/2506.18673#page=12). The limit formulas have earlier sources including [Forrester](https://arxiv.org/abs/0708.1589) and [Dieng](https://arxiv.org/abs/math/0411421). Compare also [Alexander and Bornemann's half-step calculation](https://github.com/Frederik-Alexander/twclosure/blob/58c9cb759814ebc0a9fbf0b0dc9fd1fc8ed977e5/code/twclosure/soft_edge.py). The approach here uses a scalar ordered series directly in the orthogonal class, then takes its even part. See [the finite proof](edge-ordered.md#4-which-signs-and-methods-have-precedents) for the adjacent-index and characteristic-polynomial precedents.

For the ordinary count the variable $\xi$ in that theorem is $1-z$. All compact complex disks are allowed in $z$. For the auxiliary functions the analytic variable is $w$, with $w^2=\xi$. The individual branches generally retain a square-root singularity in $\xi$ at zero, as discussed in [the endpoint check](edge-count.md#4-branches-derivatives-and-extraction). No uniform derivative in that variable for separate branches is asserted. The count estimate does not include moving left endpoints, nonwhite covariance, or normalized PCA columns. The analytic continuation of the selected integrals below the orthogonal integrability endpoint and the dimension-uniform wave remainder warrant particular scrutiny. No priority claim or formal certification.
