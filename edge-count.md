# Counting real Wishart roots at the soft edge

**Hand proof under review · 30 December 2026**

[Finite identity](wave-gap.md) · [Wave expansion](edge-wave.md) · [First two coefficients](edge-linear.md) · [Exact count checks](check_wave.py)

A useful check on the two signs in the gap calculation is to keep the count variable free. This gives a direct route to [Bornemann III, Hypothesis I and the orthogonal part of Theorem 3.4](https://arxiv.org/pdf/2506.18673#page=15) for comparable **integer** Laguerre dimensions. For the auxiliary functions we differentiate in the signed square root of the parameter. The [exterior algebra calculation](edge-exterior.md) treats the linear form of the corrections separately.

**Subsequent audit.** [Selecting ordered ranks](edge-ordered.md) recovers the finite identity before squaring. A [separate count estimate](edge-entire.md) uses that series at complex weights and gives absolute bounds across all coefficients. The local square-root proof below retains its original parameter range.

[Lean verification](formalization.md#count-reconstruction-and-the-earlier-error) covers the finite count algebra corresponding to (1), including the exact error of an arbitrary numerator and the regular form at zero. The limiting determinant and the uniform expansion require separate arguments.

## 1. Statement

Use the [half-unit parameters](edge-wave.md#1-statement) $\mu,\sigma,h,\tau$ for a standard real $n\times N$ Gaussian matrix, $N/n$ in a compact subinterval of $(0,1]$. Let $K$ count eigenvalues of its unscaled Gram matrix above $\mu+\sigma s$ and let $p_j=\Pr(K=j)$. Write
$$
G_n(s,w)=\sum_{j\ge0}(1-w^2)^j[p_{2j}+(1-w)p_{2j+1}],\qquad
C_n(s,z)=\mathbb E z^K .
$$
We suppress $N$. The choice $w=\pm\sqrt{\xi}$ yields [the two auxiliary functions (3.4)](https://arxiv.org/pdf/2506.18673#page=12). $G_n(s,1)=p_0$ and $G_n(s,-1)=p_0+2p_1$.

Let $H_s$ have kernel $\operatorname{Ai}(s+x+y)$ on $[0,\infty)$ and put
$$
F(s,w)=\det(I-wH_s),\quad
C(s,z)=\tfrac12[F(s,w)+F(s,-w)]
+\tfrac{z-1}{2w}[F(s,-w)-F(s,w)],\qquad w^2=1-z^2.
\tag{1}
$$
The second expression has a removable singularity at $w=0$ and is independent of the choice of square root.

**Correction, 30 December 2026.** The earlier numerator $z$ in (1) was wrong. The symmetric average already counts the odd part once, so the extra multiplier needs $z-1$. At $z=0,w=1$ the corrected expression gives $F(s,1)$ as required for zero exceedances. The old expression gave the second-root CDF there. The separate auxiliary determinants, their two correction operators and the second-root average are unchanged. See [the nonsquare finite test](exterior_test.py).

**Claim.** For either $(R_n,R)=(G_n,F)$ with $-1\le w\le1$ or $(C_n,C)$ with $0\le z\le1$, any fixed $s_0$ and nonnegative integer $m$,
$$
R_n=R+\sum_{j=1}^m h^j R_j+O_{m,s_0}(h^{m+1}e^{-s}),\qquad s\ge s_0 .
\tag{2}
$$
This holds uniformly with any fixed number of derivatives in $s$ and in $w$ or $z$. The coefficients are polynomial in $\tau$ and common to both parities. The [next proof](edge-linear.md) gives $R_j=\mathcal D_j R$ for $j=1,2$ with the same two differential operators in $s$ for every parameter value.

Consequently, extracting the $z^k$ coefficient at zero gives the same expansion and operators for **each fixed count**. Summing from zero through $k-1$ gives the CDF of the $k$th largest root. No uniformity in growing $k$ is inferred. This statement concerns the white Gaussian reference for PCA. The normalized and randomized references require their own estimates.

**Parameter caution.** $F(s,w)=1-w\operatorname{tr}H_s+O(w^2)$ and $\operatorname{tr}H_s=\tfrac12\int_s^\infty\operatorname{Ai}(x)\,dx$ is positive for $s\ge0$. Thus ordinary differentiation of the separate branches in $\xi=w^2$ cannot be uniform down to zero as worded in [Hypothesis I](https://arxiv.org/pdf/2506.18673#page=15). Section 4 below checks the singularity even in the leading remainder. For the ordinary generating function the variable in [Theorem 3.4](https://arxiv.org/pdf/2506.18673#page=16) is $1-z$ and both endpoints are regular.

**All-orders check.** The [branch derivative audit](branch-jets.md#4-what-must-be-removed-from-a-branch) gives a candidate sharp error for the $q$th derivative of either separate branch at every truncation and the minimal number of odd coefficients needed to regularize it. [The ordinary bound](branch-jets.md#5-ordinary-counts-and-the-derivative-in-theorem-34) holds throughout the thinning interval, including the fixed count endpoint. These are threshold norm statements.

## 2. The exact finite determinant

Use the notation of [the ordered integral calculation](wave-gap.md#3-separating-zero-and-one-exceedances). There $C_n(s,z)=L(1-z^2,1-z)$ and $L(u,v)$ is affine in $v$. Write $L(u,v)=a(u)+(1-v)b(u)$. Taking even and odd parts in $z$ identifies $a(u)=\sum(1-u)^j p_{2j}$ and $b(u)=\sum(1-u)^j p_{2j+1}$ as polynomial identities. In particular
$$
G_n(s,w)=L(w^2,w).
$$
In the squared determinant, the skew moment block for $(w^2,w)$ is the block for $(1,1)$ multiplied on **both** sides by $\operatorname{diag}(wI,1)$. Moving the two factors onto the skew inverse by the cyclic determinant identity replaces $(A,c)$ there by $(w^2 A,wc)$. The same shear as for the plus sign now gives
$$
G_n(s,w)^2=
\det\begin{pmatrix}
I-w^2 B-w f\otimes 1/2 & -w^2 B(\cdot,s)\\
(1-w Tf)/2 & 1-w Tf(s)/2
\end{pmatrix}.
\tag{3}
$$
Here $f,q,B$ are exactly [the scaled wave, second profile and kernel](edge-wave.md#3-fixed-lower-endpoint-including-derivatives), $Tf(x)=\int_x^\infty f$. The formula requires positive physical threshold, automatic for all sufficiently large $n$ on the stated interval. It remains valid for complex $w$, including zero. Using an ordinary count weight $1-w$ would put $2w-w^2$ on the upper moments and would fail this check.

## 3. A factorization at the Airy limit

Translate to $[0,\infty)$, put $H=H_s$, $a(x)=\operatorname{Ai}(s+x)$, $b=Ta=H1$ and let $\ell$ denote integration. In the limit $f=q=a$ we have $B=H^2-a\otimes b/2$ and $B(\cdot,0)=Ha-a b(0)/2$. The notation $H1$ denotes the convergent integral. We work on $L^2(e^x dx)$, where $\ell$ is bounded and $\ell H$ integrates against $b$.

Add $w a$ times the last row of (3) to the top. The resulting operator factors as
$$
\begin{pmatrix} I-wH &0\\0&1\end{pmatrix}
\begin{pmatrix}
 I+wH & w a\\
 \ell(I-wH)/2 & 1-w\ell a/2
\end{pmatrix}.
$$
Add $\ell/2$ times the upper row to the lower one in the second factor. Its lower row becomes $(\ell,1)$. Taking the scalar Schur complement shows that the second determinant is $\det(I+wH-w a\otimes1)$. Let $\dot H=\partial_s H$. Then
$$
H-a\otimes1=\dot H T,\qquad T\dot H=-H
$$
by integrating the kernel in its second and first arguments, respectively. Hence this determinant too is $\det(I-wH)$ by cyclicity. This gives the square of (1) without solving a linear system or dividing by a quantity that might vanish at an exceptional threshold.

For the functional analysis, $T$ on the weighted space has norm at most two by integration of the right shifts of norm at most $e^{-t/2}$. Both $H$ and $\dot H$ are trace class. In the [Airy contour integral](https://dlmf.nist.gov/9.5.E4) move to the vertical line $\Re v=1$. The connecting arcs between angles $\pi/3$ and $\arccos(1/R)$ and their reflections have $\Re(v^3)\le -cR^2$ at radius $R$ large. Each exponential kernel $e^{-v(x+y)}$ then has bounded rank-one norm on either the weighted or ordinary space. The scalar integrand decays as a Gaussian in $\Im v$, even with extra factors from differentiation. The determinants agree on both spaces by finite sums approximating this integral, whose pairings are the same in either space. This also justifies the trace evaluation above.

## 4. Branches, derivatives and extraction

The [trace norm proof](edge-wave.md#3-fixed-lower-endpoint-including-derivatives) applies directly to (3) on bounded complex $w$ sets. The entries have only the extra multipliers $w,w^2$. Thus the expansion of the determinant in (3) has differentiated remainder $O(h^{m+1}e^{-s})$ and leading term $F(s,w)^2$. For real $|w|\le1$ the finite $G_n$ is at least $p_0$. Taking the limit gives $|F(s,w)|\ge F_1(s)>0$ by the known largest-root limit. As $F(s,0)=1$, the sign is positive throughout. This proves positivity independently of the odd-size and even-size limiting systems in [Bornemann III, Lemma 3.2](https://arxiv.org/pdf/2506.18673#page=13).

The lower bound $F_1(s_0)$ and uniform bounds on the determinant and its $w$ derivative give a fixed complex neighborhood of $[-1,1]$ where $F$ stays bounded away from zero. On a slightly smaller connected neighborhood take the square root by expanding the ratio of (3) to $F^2$ about one, then multiplying by $F$. It equals the finite polynomial $G_n$ by agreement on the real interval. The expansion and all fixed $s$ derivatives follow by Taylor's rule with the same decay since $s\ge s_0$. Cauchy's formula gives uniform derivatives in $w$ on a smaller neighborhood.

Finally write $A=\sum_j p_{2j} z^{2j}$ and $B=\sum_j p_{2j+1} z^{2j}$. Then $G_n(s,\pm w)=A+(1\mp w)B$ and their average is $A+B$. Adding $(z-1)B$ gives $C_n=A+zB$, exactly (1) with $F$ replaced by $G_n$. Near $w=0$ the difference divided by $w$ is bounded by the first derivative, including for the remainders. Both combinations are analytic in $w^2$, hence in $z$ near $z=1$. Elsewhere on $[0,1]$ the square root can be taken locally. Compactness gives a complex neighborhood with the same bounds, so all the asserted derivatives and fixed-count extractions follow. Any coefficient given by a differential operator in $s$ alone passes through the combination unchanged.

**Independent endpoint test.** At $w=0$ the lower left block of (3) is $\ell/2$ and the upper right block has zero derivative. The first derivative of the determinant is the sum of the two diagonal trace derivatives, namely $-Tf(s)$. Taking the square root gives the exact identity
$$
\Pr(K\text{ odd})=-\partial_w G_n(s,0)=\tfrac12 Tf(s).
$$
The [first wave coefficient](edge-wave.md#2-why-only-integer-powers-of-the-expansion-parameter-appear) is $(cx^2 a)' + d a''$ with $c=(1-2\tau)/5$, $d=(\tau-3)/5$ and $a=\operatorname{Ai}$. Integrate it at $s=0$ to obtain
$$
\partial_w (G_n-F)(0,0)=h d a'(0)/2+O(h^2).
$$
This is nonzero for large $n$. Therefore even the order-zero remainder has unbounded $\xi$ derivative as $\xi\downarrow0$ on either branch. The [symbolic check](check_linear.py) also recovers the first two wave coefficients by differentiating the primitives predicted by (1) of [the linear form calculation](edge-linear.md#1-result). This last test sees only one count derivative, so the interior weights matter separately.

**Earlier result in geometric language.** This odd-count identity is a rediscovery. With increasing eigenvalue order, the alternating sum in [Kuriki, Lemmas 2.1–2.2](https://arxiv.org/pdf/2308.08228#page=4) equals the indicator of odd count. Its expectation is the expected Euler characteristic. See also [the Wishart characteristic polynomial in Remark 4.1](https://arxiv.org/pdf/2308.08228#page=11).

For an independent check let $W$ be the Gram matrix and differentiate $\mathbb E\operatorname{sgn}\det(tI-W)$ at positive physical threshold $t$. Splitting each integral at $t$ pins one eigenvalue there, and the other signs turn the absolute cross Vandermonde into the characteristic polynomial. Thus the derivative is
$$
2N t^{(n-N-1)/2} e^{-t/2}
 \frac{Z_{n-1,N-1}}{Z_{n,N}} \mathbb E\det(tI-W'),
$$
where $W'$ uses dimensions $(n-1,N-1)$. The unordered Laguerre normalizing integral is $Z_{n,N}=2^{nN/2}\prod_{j=1}^N[\Gamma(1+j/2)\Gamma((n-N+j)/2)/\Gamma(3/2)]$. The expected polynomial is $(-1)^{N-1}(N-1)!L_{N-1}^{n-N}(t)$. Indeed each size-$j$ principal minor has expectation $\binom{n-1}{j}j!$ by Cauchy–Binet and the Gaussian determinant square. Gamma duplication now gives precisely [the wave $V(t)$](wave-gap.md#1-statement). Integration to infinity and $1-2\Pr(K\text{ odd})=\mathbb E\operatorname{sgn}\det(tI-W)$ recover the endpoint test without the skew inverse.

## 5. Checks and provenance

[The rational test](check_wave.py) interpolates the **squared** ordinary count polynomial in a monomial basis, recovers the polynomial by convolution from its constant term and normalizes at one. It compares all-count sums with (3) in the Laguerre basis. It checks 160 determinant identities for $2\le N\le9$, four exponents and five values of $w$ including zero, both endpoints and two interior points. The exponential in the finite moments is replaced by a rational variable. This checks algebra, without approximating physical probabilities. Run `python3 -B check_wave.py`.

The target expansion and the auxiliary variables are due to [Bornemann III](https://arxiv.org/abs/2506.18673). For the limiting generating function and ordered edge laws see [Forrester](https://arxiv.org/abs/0708.1589) and [Dieng](https://arxiv.org/abs/math/0411421). The Airy Hankel determinants have a direct precedent in [Ferrari and Spohn](https://arxiv.org/abs/math-ph/0505012). The scalar waves are from [Bornemann II](https://arxiv.org/pdf/2503.12644#page=19). The proof to review is the path from the ordered finite matrix to the free parameter and through the two triangular operations. The singular endpoint for the auxiliary parameter is distinct from the ordinary generating-function statement. This argument uses neither the linear form hypothesis nor a formal proof assistant.
