# How the log determinant responds to an upper edge event

**31 December 2026 · Literature comparison and candidate hand proof**

[Trace calculation](trace-generator.md) · [Edge density](edge-density.md) · [Prior work](#6-which-parts-are-already-known) · [Rational tests](check_determinant.py) · [Simulation](degree_transport.py)

**Follow-up audit.** The [energy argument](determinant-audit.md) gives a sharper candidate error in (1)–(3), adds the singular endpoint to the coupling and checks the signed estimate by a [partial radius bound](determinant-audit.md#an-independent-check-of-the-short-interval-input). The likelihood at the singular endpoint remains undefined.

The [fixed-degree trace calculation, (9)](trace-generator.md#4-local-signed-masses-at-the-edge) suggests that a larger top sample correlation eigenvalue goes with a smaller log determinant. Existing marginal laws for these statistics do not give the first nonzero covariance. Can we recover it independently, even at a square matrix where summing the polynomial predictions fails?

Tilting by a power of the determinant changes the degrees of freedom of a Wishart correlation matrix. This classical observation turns the question into a comparison between **two nearby degrees of freedom with the same number of columns**. We use a common tridiagonal matrix construction followed by a common random rotation. It gives a nearly deterministic displacement, although adding a data row to the same observations would be a different coupling.

## 1. Comparison to test

Let $p\le n$ be integers, $g=p/n\to\gamma\in(0,1]$ and
$$
 r=\sqrt g,\quad b=(1+r)^2,\quad h=b^{2/3}g^{-1/6}n^{-2/3},
 \qquad \alpha=(nh)^{-1},\quad k=r(1+r).
$$
Use $C=U^\top U$ for independent uniform unit columns in $\mathbb R^n$. If a sample mean is estimated from Gaussian data, $n$ counts the remaining degrees of freedom. Put
$$
 L=\log\det C,\qquad \lambda=\lambda_{\max}(C),\qquad X=(\lambda-b)/h.
$$
Write $F,f$ for the **finite** CDF and continuous density of $X$ for sufficiently large dimensions. Let $F_t$ denote the CDF in the **same coordinates** under the probability with density $e^{tL/2}/\mathbb E e^{tL/2}$ relative to this law. Throughout, $O_*$ allows a factor $n^\epsilon$ for every fixed $\epsilon>0$.

**Candidate comparison.** Uniformly for $|t|\le A$ with fixed $A$ and $n+t>p-1$, one can couple the two largest roots so that
$$
 \lambda_t-\lambda=-\frac{k t}{n}+O_*(|t|n^{-3/2}).
 \tag{1}
$$
This bound holds outside a set of probability $O_D(n^{-D})$ for each fixed $D$, with constants uniform in the chosen shift. It also holds in each fixed moment norm for shifts bounded below in magnitude by any fixed inverse power. In particular
$$
 \sup_x|F_t(x)-F(x+k\alpha t)|
 \le O_*(|t|n^{-5/6})+O_D(n^{-D}).
 \tag{2}
$$
The exceptional probability is for each pair of laws. We do not require one event for a continuum of parameters. This also covers the uniform distribution on the elliptope at $p=n$, $t=1$ and tilts arbitrarily close to singularity from above.

**Signed law.** At the original integer degree,
$$
\begin{aligned}
 \operatorname{Cov}(L,\lambda)&=-2k/n+O_*(n^{-3/2}),\\
 \operatorname{Cov}(L,1_{\{X\le x\}})&=2k\alpha f(x)+O_*(n^{-5/6})
 \qquad\text{uniformly in }x.
\end{aligned}
\tag{3}
$$
The CDF assertion relies on the [unweighted edge density estimates](edge-density.md#1-statement) in this project. Replacing $f$ by the real Tracy–Widom density $f_1$ gives $o(n^{-1/3})$ error. The coupling and first line do not use a Tracy–Widom limit. None of these claims concerns a conditional distribution after entrywise randomization.

### Cancellation with the sign-flip score

Set $Q=\operatorname{tr}C^2$, the unstandardized pair statistic behind the [sign-flip translation](edge-pairs.md#1-integration-by-parts). A direct consequence of (3) is
$$
 \sup_x\left|\operatorname{Cov}\left(L+\frac{Q}{2(1+r)},1_{\{X\le x\}}\right)\right|
 =O_*(n^{-5/6}).
$$
Indeed [the weighted identity (4)](edge-pairs.md#2-a-continuous-weighted-density) gives $\operatorname{Cov}(Q,1_{\{X\le x\}})=-2\alpha g_n(x)$ with $g_n$ the density weighted by $M$ in that proof. By [the density comparison (1)](edge-density.md#1-statement), $g_n=2br f+O_*(n^{-1/2})$. The two leading terms cancel.

Regressing $L$ on $Q$ would give a different coefficient. The tilt gives $\mathbb E_t Q=p+p(p-1)/(n+t)$, since each squared off-diagonal entry has beta parameters $1/2,(n+t-1)/2$ by the two-coordinate Wishart marginal. Thus $\operatorname{Cov}(L,Q)=-2p(p-1)/n^2$. Pairwise uncorrelated squares at integer $n$ give $\operatorname{Var}Q=4p(p-1)(n-1)/(n^2(n+2))$. Orthogonalizing against $Q$ adds $(n+2)Q/(2(n-1))$, which leaves a nonzero leading edge response for every $\gamma>0$ in scope. This distinction concerns an unconditional covariance. It does not replace the harmonic projection needed for the conditional sign CDF.

### Check against the polynomial formula

The centered traces of $P_j(x)=2r^j T_j((x-1-g)/(2r))$ are the modes in (9) of the trace note. On the limiting support for $g<1$, factor $1+g+2r\cos\theta=|1+r e^{i\theta}|^2$. Thus $\log x$ has coefficients $(-1)^{j+1}/j$ in these polynomials. The linear trace is constant on correlation matrices. Using the fixed-degree formula through $m$ predicts the signed coefficient
$$
 -2b\alpha\sum_{j=2}^m(-1)^{j+1}r^{j-1}
 =2k\alpha\{1-(-r)^{m-1}\}.
 \tag{4}
$$
For limiting aspect ratio below one the successive limits predict the second line of (3) at first order. This is a check on constants only. Fixed-degree errors do not control the tail on the scale $\alpha$. At $r=1$ the partial coefficients alternate between $0$ and $8\alpha$, while (3) gives $4\alpha$. The scalar limit from $r<1$ picks the correct answer at this endpoint. The signed statement there needs a different proof.

## 2. Coupling by degrees of freedom

For real $\nu>p-1$, the normalized Wishart law has density proportional to $\det(C)^{(\nu-p-1)/2}$ in the off-diagonal entries of a positive definite correlation matrix. In fact setting $W_{ij}=\sqrt{W_{ii}W_{jj}}C_{ij}$ for $i<j$ gives the Jacobian $\prod_i W_{ii}^{(p-1)/2}$ and separates the diagonal factors. Thus $F_t$ uses $\nu=n+t$, or LKJ parameter $(n+t-p+1)/2$. The factor of two matters in (3).

Use [Dumitriu and Edelman, Theorem 3.4](https://arxiv.org/pdf/math-ph/0206043#page=14) with $\beta=1$ and $a=\nu/2$. Let $B_t$ be lower bidiagonal of size $p$, with diagonal $\sqrt{A_i(t)}$ and subdiagonal $\sqrt{Y_i}$ at $(i+1,i)$, where
$$
 A_i(t)\sim\chi^2_{n+t-i+1},\qquad Y_i\sim\chi^2_{p-i}.
$$
At a fixed $t$ all variables are independent. Across $t$, use the same uniform quantile in each $A_i$ and keep the $Y_i$ fixed. For one independent Haar orthogonal matrix $O$ set
$$
 T_t=B_t B_t^\top/n,\qquad D_t=\operatorname{diag}(O^\top T_t O),\qquad H_t=O D_t O^\top.
$$
Here $D_t$ is diagonal. By orthogonal invariance and equality of eigenvalue laws, $O^\top T_t O$ has the required Wishart law divided by $n$. The denominator $n$ is held fixed and cancels in the correlation. In particular
$$
 \lambda_t=\max_{\|z\|=1}R_t(z),\qquad
 R_t(z)=\frac{z^\top T_t z}{z^\top H_t z}.
 \tag{5}
$$
Using the tridiagonal eigenvalues without rotating back before column normalization would give a different experiment.

### A bound for the gamma quantile

Let $x=x(a)$ be any fixed probability quantile of a unit-rate gamma variable of shape $a$. We use
$$
 \frac{2x}{a+1+x}\ \le\ x'(a)\ \le\ \frac{x+a}{2(a-1)}\qquad(a>1).
 \tag{6}
$$
For the proof take independent gamma variables $Y,Z$ of that shape with density $d$. Differentiation of the upper tail at the moving quantile gives
$$
 d(x)x'(a)=\operatorname{Cov}(\log Z,1_{\{Z>x\}})
 =\mathbb E[1_{\{Y\le x<Z\}}(\log Z-\log Y)] .
$$
The gamma tails and local integrability of the log justify differentiation at positive shapes. Replace the log difference by $Z-Y$ and the expectation becomes $x d(x)$ by integration by parts. Thus $x'(a)/x$ is the mean of the log secant slope under the probability weighted by $(Z-Y)1_{\{Y\le x<Z\}}$. Under this probability,
$$
 \mathbb E_w(Z+Y)=x+a+1,\qquad
 \mathbb E_w(1/Z+1/Y)=\frac{x+a}{x(a-1)}.
$$
Indeed, writing $P=\Pr(Z>x)$ and $m=x d(x)$, the upper moments of orders $1,2,-1$ are $aP+m$, $a(a+1)P+(a+1+x)m$, $(P-d(x))/(a-1)$. Subtract the products in opposite orders on the two sides of the threshold. The secant is the average reciprocal along the segment, bounded below by the reciprocal at the midpoint and above by the mean at the endpoints. Jensen's inequality gives (6).

For $a$ in any compact subset of $(0,\infty)$ we also have
$$
 0\le x'(a)\le C x(1+|\log x|).
 \tag{7}
$$
For $x\le a$ differentiate the lower tail, substitute $y=xv$ and divide by $d(x)$. The absolute integral is at most
$x\int_0^1(|\log x|+|\log v|+|\psi(a)|)v^{a-1}e^{x(1-v)}\,dv$,
where $\psi$ is the digamma function. For $x>a$ use the upper tail and $1<v<\infty$ with exponential decay uniform on the shape interval. This proves (7) and controls the derivative of $\sqrt x$ even near zero.

## 3. Two matrix estimates

In the rest of the coupling proof random $O_*$ bounds hold with the probability convention of (1). Set $l_i=n-i+1$ and $\Delta=T_t-T_0$. We claim
$$
\begin{aligned}
 \|\Delta\|_{\rm op}&=O_*(|t|/n),\\
 n\Delta_{ii}&=t+O_*(|t|/\sqrt{l_i}),\\
 n\Delta_{i,i+1}&=\tfrac12 t r+O_*\big(|t|(i/n+n^{-1/2})\big),\\
 H_t-H_0&=(t/n)I+O_*(|t|n^{-3/2})\quad\text{in operator norm}.
\end{aligned}
\tag{8}
$$

**Entries.** For large $l_i$, uniformly on the segment from $0$ to $t$, $A_i(s)=l_i+O(\sqrt{l_i}\log n+\log^2 n)$. The analogous estimate holds for each $Y_i$. This follows from the chi-square exponential moment $(1-2u)^{-d/2}$ by Chernoff, a union bound and monotonicity of the quantile in the degrees. Monotonicity also follows from gamma addition. For $l_i\ge\log^4 n$, (6) on $A_i(s)/2$ shows
$$
 A_i'(s)=1+O(\log n/\sqrt{l_i}),\qquad
 \partial_s\sqrt{A_i(s)}=\frac{1+O(\log n/\sqrt{l_i})}{2\sqrt{l_i}}.
$$
For $l_i<\log^4 n$ and the degrees bounded below by $1/2$, both derivatives are bounded by powers of $\log n$. Use (7) for degrees through 4 and (6) above 4 whenever the quantile is at least the mean. To spell out the square-root bound when the quantile can be very small, the lower-tail proof of (7) for $x\le a$ has
$v^{a-1}e^{x(1-v)}\le v^{a_0-1}e^{a_0(1-v)}$ for $a\ge a_0>0$ and $0<v<1$. This uses $\log v+1-v\le0$. Also $|\psi(a)|=O(1+\log(1+a))$ there by the digamma recurrence. Thus dividing the lower-tail bound by $\sqrt x$ costs at most powers of $\log n$. If the degrees drop below $1/2$, only the **last** diagonal can be affected, $|t|\ge1/2$ and $l_p$ is bounded. Use the absolute bound on $A_p(t)$ and $A_p(0)$ instead. This diagonal does not enter an off-diagonal product.

The diagonal change is $(A_i(t)-A_i(0))/n$. The off-diagonal change times $n$ is $\sqrt{Y_i}(\sqrt{A_i(t)}-\sqrt{A_i(0)})$. It is $O_*(|t|)$ everywhere since $p-i\le l_i$. For $i\le p/2$, replacing $\sqrt{(p-i)/l_i}$ by $r$ costs $O(i/n)$. For $i>p/2$, $i/n$ is bounded below. This gives the first three estimates in (8) by tridiagonality.

**Diagonal after rotation.** Summing the diagonal errors uses $\sum_i l_i^{-1/2}\le 2\sqrt n$. Thus $\operatorname{tr}\Delta/p=t/n+O_*(|t|n^{-3/2})$. Conditional on $\Delta$, every diagonal of $O^\top\Delta O$ differs from this mean by $O_*(\|\Delta\|_{\rm op}/\sqrt p)$ simultaneously. Indeed, diagonalize $\Delta$ and write a Haar column as a normalized Gaussian. The centered numerator is a sum of independent centered chi-squares with coefficients bounded by $2\|\Delta\|_{\rm op}$, so the same exponential moment bound and a union bound suffice. This proves the last estimate. Also $\|H_0-I\|_{\rm op}=O_*(n^{-1/2})$ by the ordinary Wishart diagonal law.

## 4. A Rayleigh deficit avoids the eigenvalue gap

Let $T^\circ$ be $T_0$ with all squared chi variables replaced by their degrees. Its diagonal is $1$ at the first index and $1+g-2(i-1)/n$ thereafter. Its off-diagonal entries are
$$
 e_i=\sqrt{(1-(i-1)/n)(g-i/n)},\qquad 0\le e_i\le r .
$$
By the chi-square bounds $\|T_0-T^\circ\|_{\rm op}=O_*(n^{-1/2})$. The square roots of all chi-squares differ from the square roots of their degrees by $O(\log n)$ on the same event, including at the short end.

For any real unit vector $z$ let $d=b-z^\top T^\circ z$. Two useful inequalities are
$$
 2\sum_i \frac{i-1}{n}z_i^2\le d,\qquad
 r\left(1-\sum_{i<p}z_i z_{i+1}\right)\le d.
 \tag{9}
$$
In fact
$$
 d=g z_1^2+2\sum_i \frac{i-1}{n}z_i^2+
       2r-2\sum_{i<p} e_i z_i z_{i+1}.
$$
The last difference is nonnegative since $\sum |z_i z_{i+1}|\le1$. For the other bound, use $|2e_i-r|\le r$ in the same inequality. No positivity of a generalized eigenvector is needed.

A unit vector constant on its first $\lfloor\sqrt n\rfloor$ coordinates and zero elsewhere has deficit $O(n^{-1/2})$ since $|e_i-r|\lesssim i/n$. Thus the maxima in (5) at $0,t$ are both $b+O_*(n^{-1/2})$, and **each** maximizing vector has $d=O_*(n^{-1/2})$. For either vector, (8)–(9) give
$$
 z^\top\Delta z=\frac{t}{n}(1+r)+O_*(|t|n^{-3/2}).
$$
Indeed, the sum of $(i/n)|z_i z_{i+1}|$ is $O_*(n^{-1/2})$ by the first inequality. The diagonal errors with $i>p/2$ use $\sum_{i>p/2} z_i^2=O_*(n^{-1/2})$, while $l_i\asymp n$ elsewhere.

Subtract the quotients at either maximizing vector,
$$
 R_t(z)-R_0(z)
 =\frac{z^\top\Delta z-R_0(z)z^\top(H_t-H_0)z}{z^\top H_t z}
 =\frac{t}{n}(1+r-b)+O_*(|t|n^{-3/2}).
$$
The two differences bracket $\lambda_t-\lambda$. Since $1+r-b=-k$, this proves (1). For a degree increase the positive numerator displacement by itself gives the **wrong sign** for the correlation problem. On the exceptional set both correlation roots are bounded by $p$. This gives the moment statement by increasing $D$. The proof works without differentiating ordered roots, excluding collisions or comparing eigenvectors at distinct degrees.

## 5. From a coupling to a signed distribution

On dividing (1) by $h$, the two shifted variables differ by $O_*(|t|n^{-5/6})$ except on the exceptional set. Boundedness of $f$ proves (2). For (3), directly differentiating a big-O estimate containing an exceptional probability would be unjustified. We instead choose a fixed inverse-polynomial difference quotient.

The exact variance of $L$ under the tilt is
$$
 V(t)=\sum_{i=1}^{p}
 \left[\psi_1((n+t-i+1)/2)-\psi_1((n+t)/2)\right],
 \tag{10}
$$
where $\psi_1$ is the trigamma function. This follows by taking four times the second derivative in $t$ of the log normalizer, or by shifting the two gamma arguments in the [independent beta product](https://arxiv.org/pdf/2608.12242#page=8). In the latter method $\det C$ is the product over $i\ge2$ of independent $\mathrm{Beta}((n-i+1)/2,(i-1)/2)$ variables at zero tilt. The Mellin transform exists in a neighborhood of each admissible tilt. The reciprocal-square series for $\psi_1$ gives $V(t)=O(\log n)$ for $|t|\le1/2$. This last bound is local around the integer degree, with no assertion near the singular boundary of the tilted family.

For a bounded statistic $B$ of the correlation matrix write $m_B(t)=\mathbb E_t B$. Then
$$
 m_B'(0)=\tfrac12\operatorname{Cov}(L,B),\qquad
 m_B''(t)=\tfrac14\mathbb E_t[(B-m_B(t))(L-\mathbb E_t L)^2].
$$
Take $t=n^{-4}$. The error in the first derivative from using the forward difference is $O(\|B\|_\infty n^{-4}\log n)$. The first line of (3) follows from (1) in first norm with $B=\lambda$. For the indicator, take $D$ larger than 6 in (2). We still need the density over the translated interval.

By [the comparison with a weighted density, (1)](edge-density.md#1-statement) and [the exact pair identity, (4)](edge-pairs.md#2-a-continuous-weighted-density), there is a function $a(x)=\mathbb E[S1_{\{X\le x\}}]$ with $\mathbb E S^2=1$ such that
$$
 f(x)=-\frac{h\sqrt{\binom p2}}{2br c_n} a(x)+O(n^{-1/2}\log n),
 \qquad c_n=\sqrt{\frac{n+2}{2(n-1)}}.
$$
Since $f$ is bounded, $|a(x)-a(y)|\lesssim\sqrt{|x-y|}$. Across an interval of length $k\alpha n^{-4}$ the oscillation of $f$ is at most $O(n^{-1/2}\log n)+O(n^{1/3}\sqrt{\alpha n^{-4}})$. Thus the forward difference of $F(x+k\alpha t)$ is $k\alpha f(x)+O_*(n^{-5/6})$. This completes (3). The argument uses no uniform derivative estimate for the actual correlation density.

### Relation to asymptotic independence

Write $s=\sqrt{V(0)}$ and $Z=(L-\mathbb E L)/s$. For every fixed real $u$, put $t=2u/s$. Then
$$
 \frac{\mathbb E[e^{uZ}1_{\{X\le x\}}]}{\mathbb E e^{uZ}}-F(x)
 =\frac{2uk\alpha}{s}f_1(x)+o(\alpha/s)
 \tag{11}
$$
uniformly in $x$. This follows from (2) and uniform density convergence. It describes a real exponential tilt of the joint law. It does not assert a bivariate Edgeworth expansion for two indicators.

For completeness, (10) gives $s^2\to-2\log(1-\gamma)-2\gamma>0$ if $\gamma<1$. If $\gamma=1$, $s^2=2\log(n/(n-p+1))+O(1)\to\infty$. These follow from $\psi_1(x)=1/x+O(x^{-2})$ on $x\ge1/2$. Hence the shifts in (11) are admissible eventually. The third derivative of the log moment generating function of $L$ on the segment from zero to $u/s$ is $O(1/(n-p+1))$ by the reciprocal-cube series, since the smallest gamma argument stays bounded away from zero. Taylor expansion gives $\mathbb E e^{uZ}\to e^{u^2/2}$. Applying the moment generating function continuity theorem to the law of $Z$ conditional on $X\le x$ for each fixed $x$ now gives joint convergence to independent standard normal and real Tracy–Widom limits. At the square the first tilt response in (11) is smaller by a factor of order $\sqrt{\log n}$ than the unstandardized response in (3).

## 6. Which parts are already known?

The comparison separates three questions. Does the determinant alone have a normal limit? Is that limit independent of the largest root? What is the first nonzero signed difference at each threshold?

| Source | Overlap and distinction |
| --- | --- |
| [Rouault, Proposition 2.1](https://arxiv.org/pdf/math/0607767#page=7), [Parolya, Heiny and Kurowicka, Theorem 2.1](https://arxiv.org/pdf/2103.13900#page=3), [Zhao, Theorem 3.1](https://arxiv.org/pdf/2608.00565#page=7) | The uniform Gram product and correlation log-determinant limits are precedents. Zhao covers general positive definite Gaussian populations and the square. Here the null law is essential to changing the degree. |
| [Zhao, Proposition 4.1 and Theorem 4.2](https://arxiv.org/pdf/2608.12242#page=8) and [Lean verification archive](https://zenodo.org/records/21896819) | Exact cumulants, a uniform marginal Edgeworth expansion and sharp Kolmogorov constants go well beyond the marginal calculation above. The archive describes eleven endpoints. We read the paper and archive description, without rebuilding that separate development. Its marginal approximation cannot be substituted for an estimate of joint dependence. |
| [Banerjee, Theorem 3.1](https://arxiv.org/pdf/2210.07878#page=6) | Asymptotic independence of a linear statistic and the edge process in a Wigner model. The edge process contains more than the largest point. The log at zero is singular at the square and these columns are normalized. The target in (3) is a signed term that disappears in the joint limit. |
| [Collins-Woodfin and Le, §5, (5.1) and Lemma 5.2](https://arxiv.org/pdf/2308.15460#page=33) | The closest Laguerre independence calculation we found also uses tridiagonal matrices. Their logarithm is of the distance from the **upper edge**, with a Gaussian contribution separated from the largest point by using different minors. Our log is evaluated at **zero** on the normalized Gram spectrum. The coupling varies the whole diagonal and restores the column lengths after rotation. |
| [Hansen, Proposition 4 and Theorem 4](https://arxiv.org/pdf/2608.04162#page=8) | Exact real-degree LKJ representation, limiting empirical spectrum and Frobenius scale. The bulk law stays the same under bounded shifts. The finite derivative of its endpoint predicts $-k/n$, but weak convergence cannot resolve this displacement. |
| [Hansen, Theorems 1 and 2](https://arxiv.org/pdf/2608.06116#page=8), [Julia sampler](https://github.com/reinhardhansen/BartlettLKJ/blob/619a4eda6bc2acd917a7aaf7902d4179f5820ef3/samplers.jl#L31-L55) | Exact couplings between Bartlett, onion and vine implementations at the same parameter. The row sampler also uses chi-square degrees, with a triangular factor. Equations (5)–(9) instead couple **different** parameters by a bidiagonal factor and shared Haar conjugation. No sampler code was copied. |
| [Dumitriu and Edelman, §3](https://arxiv.org/pdf/math-ph/0206043#page=13), [Figurnov, Mohamed and Mnih, §§3–4](https://arxiv.org/pdf/1805.08498#page=4) | The matrix law and implicit quantile differentiation are established tools. The bounds in (6) are elementary crossing integrals. We have not established their originality. |

The [adjacent-size calculation](edge-parity.md#1-statements) compares unnormalized Gaussian roots after recentering each law separately. Here $p$ is fixed during each comparison, $n+t$ can be nonintegral and we keep the **same** threshold. Even sharp marginal expansions would need their remainders controlled under a small change of parameter to recover (3). No priority claim is made for (1)–(3) or (11).

## 7. Attempts to break the calculation

The [exact checks](check_determinant.py) expand the incomplete gamma integrals at integer shapes as finite exponential sums. The two crossing moments in (6) passed at 119 rational choices. For $p=2$, $(\lambda-1)^2$ is beta. Expanding $\det(C)^m$ gave 665 exact matches with the $2m$ degree shift and 665 failures with an $m$ shift. The tests also check (4) and 102 instances of (9) with signed vectors.

The [simulation](degree_transport.py) uses a common Haar QR draw and common gamma quantiles. The column labeled slope is $-n$ times the mean forward slope at the indicated step, and SD is the sample standard deviation of that scaled slope. A negative step uses the signed difference quotient. The derivative uses a central difference of step $0.001$ at zero.

| $n,p$ | Draws | Step | Target $k$ | Derivative | Slope | SD |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4, 4 | 16000 | 1 | 2.0000 | 0.7257 | 0.6015 | 0.3833 |
| 32, 16 | 8192 | 1 | 1.2071 | 0.8488 | 0.8277 | 0.1382 |
| 128, 64 | 1536 | 1 | 1.2071 | 1.0674 | 1.0604 | 0.0739 |
| 256, 128 | 384 | 1 | 1.2071 | 1.1186 | 1.1149 | 0.0475 |
| 32, 32 | 4096 | −0.95 | 2.0000 | 1.5699 | 1.6127 | 0.3072 |
| 128, 128 | 384 | −0.95 | 2.0000 | 1.8387 | 1.8493 | 0.1072 |
| 128, 127 | 384 | 1 | 1.9883 | 1.8146 | 1.8027 | 0.0976 |

At $4\times4$ the coupled root actually **increased** on 684 of 16,000 draws when the degree increased by one. There is no samplewise monotonicity guarantee. The code compares likelihood-score covariances with central differences for the mean and for $\Phi(-1-X)$. It estimates covariance from disjoint pairs, subtracting the average of the two derivative estimates on each pair before computing a standard error. The largest absolute discrepancy among twenty comparisons was 2.14 standard errors, for the mean at $256\times128$. The numerical derivatives at 441 gamma quantiles were inside (6). None of these diagnostics certifies an asymptotic error bound.

```sh
python3 -B check_determinant.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B degree_transport.py
```

The regular suite uses only the first command for this comparison. The second requires NumPy and SciPy. The recorded run used NumPy 2.2.5 and SciPy 1.15.3. The [later audit](determinant-audit.md) revisits the last diagonal as $n+t\downarrow p-1$, the uniform passage from (2) to (3), and the loss due to common Haar rotation in (8). This argument does not address $p>n$ with pseudo-determinants, arbitrary populations, or the higher-dimensional sign orbit itself.
