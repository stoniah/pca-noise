# Changing the degrees of freedom at the correlation edge

**31 December 2026 · Independent audit of the estimates, candidate hand proof**

[Original comparison](determinant-edge.md) · [Density localization](edge-density.md) · [Exact tests](check_determinant_audit.py) · [Rank loss experiment](determinant_boundary.py)

Does the log-determinant response survive a change of rank? The smallest chi variable in the coupling can vanish, and a bound using the largest column length error loses a factor of order $n^{1/6}$ up to logarithms. We obtain a sharper error by bounding quadratic forms on **all vectors near the top**. The argument also covers the singular law at the end of the allowable interval, where a likelihood derivative would be meaningless.

## 1. Claims and dependencies

Use independent uniform unit columns in $\mathbb R^n$, with $p\le n$ and $p/n$ bounded below by a positive constant. Use their Gram matrix $C$ and set
$$
\begin{gathered}
 g=p/n,\quad r=\sqrt g,\quad b=(1+r)^2,\quad k=r(1+r),\quad
 h=b^{2/3}g^{-1/6}n^{-2/3},\quad \alpha=1/(nh),\\
 \lambda=\lambda_{\max}(C),\quad X=(\lambda-b)/h,\quad
 L=\log\det C,\qquad Q=\operatorname{tr}C^2 .
\end{gathered}
$$
Write $F,f$ for the finite CDF and continuous density of $X$ for sufficiently large dimensions. At degree $n+t>p-1$ use the law tilted by $\exp(tL/2)$ and normalized to mass one. At degree $p-1$ use $p$ independent uniform unit columns in $\mathbb R^{p-1}$. Denote the new largest root by $\lambda_t$ and the CDF of $(\lambda_t-b)/h$ by $F_t$. Keep the original $b,h$ throughout. For every fixed $A$ consider $|t|\le A$ with $n+t\ge p-1$.

Write $O_*$ for a loss of $n^\epsilon$ for every fixed $\epsilon>0$. Random bounds hold except on sets of probability $O_D(n^{-D})$ for each fixed $D$. Constants can depend on $A$, the aspect ratio bound and the tolerances. The proposed refinement of [the degree comparison (1)–(3)](determinant-edge.md#1-comparison-to-test) is
$$
\begin{aligned}
 \lambda_t-\lambda&=-kt/n+O_*(|t|n^{-5/3}) \quad\text{under the coupling},\\
 \sup_x|F_t(x)-F(x+k\alpha t)|&\le O_*(|t|n^{-1})+O_D(n^{-D}),\\
 \operatorname{Cov}(L,\lambda)&=-2k/n+O_*(n^{-5/3}),\\
 \operatorname{Cov}(L,1_{\{X\le x\}})&=2k\alpha f(x)+O_*(n^{-1}),\\
 \operatorname{Cov}\left(L+\frac{Q}{2(1+r)},1_{\{X\le x\}}\right)&=O_*(n^{-1}).
\end{aligned}
\tag{1}
$$
The coupling works simultaneously over the stated shifts. The last two estimates are uniform in the threshold. All covariances use the **original** law. At $p=n$, the rank-losing step $t=-1$ gives $+2/n$ in eigenvalue units. No logarithm of a singular determinant enters (1).

The argument shares the tridiagonal model and rotation with the original derivation. It replaces the gamma crossing inequalities by an integral from the theory of inverse subordinators. A deterministic path energy replaces random spectral counts and gap estimates. Only the statements involving thresholds use the [bounded continuous density and exceptional-set bound](edge-density.md) and the [weighted spherical identity](edge-pairs.md). We give the additional localization needed for the sharper signed error in Section 6. No asymptotic expansion for the Gaussian largest root is used. Section 6 also gives a way to retain just the finite-dimensional density inputs. For estimates stated elsewhere with convergent aspect ratios, uniformity on a compact subinterval of $(0,1]$ follows by passing to a convergent subsequence in any proposed counterexample.

## 2. Rank loss and the gamma derivative

Recall [the matrix construction (5)](determinant-edge.md#2-coupling-by-degrees-of-freedom). Let $l_i=n-i+1$, $m_i=p-i$. Take independent uniform quantile levels for $A_i(t)\sim\chi^2_{l_i+t}$ shared across degrees, independent $Y_i\sim\chi^2_{m_i}$ for $i<p$, and an independent Haar orthogonal $O$. Take $A_p=0$ at zero degrees. Let $B_t$ be lower bidiagonal with diagonal $\sqrt{A_i(t)}$ and subdiagonal $\sqrt{Y_i}$ at $(i+1,i)$. Write
$$
 T_t=B_t B_t^\top/n,\quad W_t=O^\top T_t O,\quad
 D_t=\operatorname{diag}(W_t),\quad H_t=O D_t O^\top,
 \qquad R_t(z)=\frac{z^\top T_t z}{z^\top H_t z}.
$$
Here and below $\operatorname{diag}$ keeps the diagonal as a matrix. The largest root of $D_t^{-1/2}W_tD_t^{-1/2}$ is the maximum of $R_t$.

For positive final degrees the matrix law follows from the [Dumitriu–Edelman model, Theorem 3.4](https://arxiv.org/pdf/math-ph/0206043#page=14), with Laguerre parameter $(n+t)/2$ and $\beta=1$, followed by rotation and the [Wishart correlation representation, Hansen, Proposition 4](https://arxiv.org/pdf/2608.04162#page=8). For fixed dimensions the last quantile decreases to zero as its degrees decrease to zero, by monotonicity and Markov's inequality. All the other quantiles are continuous. For positive semidefinite $J$, the Wishart integral gives
$\mathbb E\exp(-\operatorname{tr}(J nW_t)/2)=\det(I+J)^{-(n+t)/2}$
by congruence with $(I+J)^{-1/2}$. The limit is the transform of the Gram matrix of $p-1$ independent Gaussian rows by direct Gaussian integration. Uniqueness identifies the endpoint law, whose diagonal is almost surely positive. This justifies column normalization through rank loss. The determinant tilt itself ceases to be integrable there.

### A different calculation of the speed

For a fixed probability level let $x=x(a)$ denote the unit-rate gamma quantile of shape $a>0$, with density $d_a$ evaluated at $x$. Put
$$
 E_1(s)=\int_s^\infty e^{-u}\frac{du}{u},
 \qquad J(s)=e^s E_1(s)=\int_0^\infty\frac{e^{-sv}}{1+v}\,dv .
$$
Then
$$
 x'(a)=\frac{\int_0^x d_a(x-s) E_1(s)\,ds}{d_a(x)}
 =\int_0^x(1-s/x)^{a-1}J(s)\,ds .
 \tag{2}
$$
The numerator is a known inverse-process density. See [Ascione, Savov and Toaldo, (2.4)](https://arxiv.org/pdf/2303.13890#page=6) for the convolution with the Lévy tail and [Colantoni and D'Ovidio, (30)–(31), (36)](https://arxiv.org/pdf/2111.08290#page=11) for the gamma specialization. For a direct check, differentiate the fixed-threshold upper tail by adding an independent gamma increment of shape $\delta>0$ and dividing the crossing probability by $\delta$. Its increment tail divided by $\delta$ tends to $E_1(s)$ by the gamma integral. For $0<\delta<1$ it is bounded by $C(1+|\log s|)$ on $0<s\le1$ and $Ce^{-s}$ above one. This suffices against $d_a(x-s)$ at both endpoints. Implicit differentiation gives (2).

For $a\ge 1/4$, $x'(a)\le Cx(1+|\log x|)$ by putting $s=xv$ in (2), using $(1-v)^{-3/4}$ and the logarithmic bound for $J$ at zero. For $a\ge 2$ and $q=x/a\in[1/2,2]$ we have
$$
 x'(a)=\int_0^\infty e^{-s/q}J(s)\,ds+O(a^{-1})
 =\frac{q\log q}{q-1}+O(a^{-1})
 =1+\tfrac12(q-1)+O((q-1)^2+a^{-1}).
 \tag{3}
$$
Use the continuous value at one. On $s\le x/2$ the two exponents differ by at most $C(s+s^2)/a$ and both are at most $-s/4$. The tails beyond $x/2$ are exponentially small using the same upper bound and setting the power kernel to zero past $x$. Interchanging the positive integrals gives the middle expression. This estimate needs uniformity on a range of quantiles, including probability levels moving with dimension.

### The two cancellations

Put $A_i=A_i(0)$ and $V=n(T_t-T_0)/t$ for $t\ne0$. All chi squares of degree $l$ used at the endpoints are within $C(\sqrt l\log n+\log^2 n)$ of $l$ with the stated probability, by the chi-square exponential moment. By monotonicity it suffices to check the extreme shifts, also for intermediate quantiles. For $l_i\ge\log^4 n$, (3) at $a=(l_i+s)/2$, $x=A_i(s)/2$ on the segment from zero to $t$ gives
$$
 A_i'(s)=1+\frac{A_i-l_i}{2l_i}+O_*(1/l_i),\qquad
 2\sqrt{l_i}\,\partial_s\sqrt{A_i(s)}=1+O_*(1/l_i).
 \tag{4}
$$
Indeed $A_i'(s)=x'(a)$, so $|A_i(s)-A_i|=O(1)$ there. The term linear in $A_i-l_i$ cancels on division by $\sqrt{A_i(s)/l_i}$. For shorter degrees the bound following (2) gives polylogarithmic derivatives even after division by $\sqrt{x}$, provided $l_i+s\ge1/2$. Below that cutoff only the last diagonal is affected, $|t|\ge1/2$ and $l_p=O(1)$. Bound its finite change by the endpoint values. There is no $Y_p$ product.

Consequently $\|V\|=O_*(1)$ by tridiagonality and $m_i\le l_i$. For the off-diagonal entries use $V_{i,i+1}=\sqrt{Y_i}(\sqrt{A_i(t)}-\sqrt{A_i})/t$. Also
$$
 \operatorname{tr}V/p=1+O_*(n^{-1}).
 \tag{5}
$$
Indeed summing $1/l_i$ costs at most a logarithm. The centered sum of $(A_i-l_i)/(2l_i)$ on the long indices is $O_*(1)$ since its log moment generating function is at most $C u^2\sum 1/l_i$ for $|u|\le1/2$. This cancellation would be lost by summing absolute values. Short indices cost at most powers of the logarithm in total.

## 3. Averaging the tridiagonal fluctuations

Write $T^\circ$ for $T_0$ with squared chi variables replaced by degrees. Put $P=bI-T^\circ$, $\rho=n^{-2/3}$ and $d=z^\top P z$ for a real unit vector $z$. With $z_0=z_{p+1}=0$,
$$
 d\ge 2\sum_{i=1}^p\frac{i-1}{n}z_i^2,\qquad
 d\ge \frac r2\sum_{i=0}^p (z_i-z_{i+1})^2 .
 \tag{6}
$$
In fact the diagonal of $T^\circ$ is $1$ at index one and $1+g-2(i-1)/n$ thereafter, with off-diagonal $e_i=\sqrt{l_i m_i}/n\in[0,r]$. The first inequality uses $\sum|z_i z_{i+1}|\le1$. For the second subtract the gradient term and apply $|2e_i-r|\le r$ to the same sum. In particular signs are unrestricted. A unit vector proportional to $\sin(\pi i/(M+1))$ on the first $M=\lfloor n^{1/3}\rfloor$ sites and zero elsewhere has $d=O(\rho)$. The gradient cost is $O(M^{-2})$, $z_1^2=O(M^{-3})$, and the position cost and the change from $r$ to $e_i$ are $O(M/n)$.

We claim the following bounds simultaneously for all unit vectors,
$$
\begin{aligned}
 |z^\top(T_0-T^\circ)z|
 &\le O_*(1)\left(\rho+n^{-1/3}\sqrt d+n^{-1/2}d\right),\\
 |z^\top V z-(1+r)|
 &\le O_*(1)\left(\rho+n^{-1/3}\sqrt d+d\right).
\end{aligned}
\tag{7}
$$
Here we use the block integration by parts of [Ledoux and Rider, Proposition 7 and Lemma 8](https://arxiv.org/pdf/0912.5040#page=9), applied separately to the original entries and the velocity. Their [Laguerre argument](https://arxiv.org/pdf/0912.5040#page=14) and [Ramírez, Rider and Virág, Section 6](https://arxiv.org/pdf/math/0607331#page=29) are precedents for the tridiagonal energy method.

For details put $a_i=A_i-l_i$, $c_i=Y_i-m_i$, $c_0=0$. On $i\le\lfloor p/2\rfloor$ the diagonal error of $T_0$ is $(a_i+c_{i-1})/n$. Its off-diagonal error is
$$
 e_i\left(\frac{a_i}{2l_i}+\frac{c_i}{2m_i}\right)+O_*(n^{-1}).
$$
By (4) the diagonal of $V$ is $1+a_i/(2l_i)+O_*(n^{-1})$ and its off-diagonal is
$$
 \tfrac12\sqrt{m_i/l_i}\left(1+\frac{c_i}{2m_i}\right)+O_*(n^{-1}).
$$
The deterministic factor $\sqrt{m_i/l_i}$ differs from $r$ by $O(i/n)$, which costs $O(d+1/n)$ in the form by (6). The constant tridiagonal with diagonal one and off-diagonal $r/2$ gives $1+r+O(d)$. On the remaining indices the entries of $T_0-T^\circ$ are $O_*(n^{-1/2})$ by the chi bounds on square roots, and the velocity entries are $O_*(1)$. Their contributions are bounded respectively by $O_*(n^{-1/2}d)$ and $O_*(d)$ by the position bound, also for the adjacent products.

Partition the first half into blocks of lengths from $M$ to $2M$, merging the last short block. Each centered sequence in these expansions has coefficients $O(1/n)$ times independent centered chi squares of degrees $O(n)$. Treat the sequences separately, so a variable used on two diagonals does not require independence from itself. The maximum absolute block prefix sum is $O_*(\sqrt{M/n})$ by the exponential moment and a union bound. Explicitly the log moment generating function on a prefix is at most $C M u^2/n$ for $|u|\le c n$. Use $|u|$ of order $\sqrt{n/M}\log n$.

For weights $w_i=z_i^2$ or $z_i z_{i+1}$ one has $\sum |w_i|\le1$ and total variation at most $C\sqrt d$ by (6) and Cauchy–Schwarz. Within each block summation by parts costs the prefix bound times the absolute last weight plus the block variation. The last weight is bounded by the block average absolute weight plus that same variation. Thus the whole sum is
$O_*(\sqrt{M/n})(M^{-1}+\sqrt d)$.
This proves (7) for random maximizing vectors too.

## 4. What the shared rotation costs

For a symmetric $B$ independent of $O$ define
$$
 \mathcal H(B)=O\operatorname{diag}(O^\top B O)O^\top,\qquad
 E_B=\mathcal H(B)-(\operatorname{tr}B/p)I .
$$
We will use
$$
 \left\|(P+\rho I)^{-1/2}E_B(P+\rho I)^{-1/2}\right\|
 \le O_*(n^{-1/6})\|B\|.
 \tag{8}
$$
This holds with the same probability convention conditional on each $B$. In particular the estimates for the velocity and the original matrix may use **the same** $O$.

**Rotation.** Normalize to $\|B\|\le1$. The mean of $\mathcal H(B)$ given $B$ is $(\operatorname{tr}B\,I+2B)/(p+2)$ by the fourth moments of a uniform column. Thus centering at the scalar leaves a bias of order $1/p$, including off-diagonal entries in a basis where $B$ need not be diagonal. Sphere concentration gives $\|E_B\|=O_*(n^{-1/2})$ by a union bound on the columns. In a fixed orthonormal basis the maximum entry is $O_*(n^{-1})$. Here is the Lipschitz check for that improvement.

Take two fixed basis vectors $u,v$. Restrict to rotations with all diagonal discrepancies and all entries of $O^\top u,O^\top v$ bounded by $n^{-1/2+\epsilon}$. Failure has exponentially small probability in a positive power of $n$. On this set the function $u^\top E_B v$ is $O(n^{-1/2+\epsilon})$-Lipschitz in Frobenius norm. Changes of the outer factors use the diagonal discrepancy bound. For the inner diagonal use the Euclidean norm of the componentwise product of $O^\top u$ and $O^\top v$, at most $n^{-1/2+\epsilon}$, and the Frobenius Lipschitz bound $2$ for the conjugation. Extend by the infimum of values plus Lipschitz constant times distance, clipping at $\pm 2$. The mean changes negligibly. A sign flip of one column of $O$ preserves the original function, so one may work on $SO(p)$. Apply [Meckes, Corollary 3.15](https://case.edu/artsci/math/mwmeckes/elizabeth/Haar_notes.pdf#page=38) at deviations $n^{-1+2\epsilon}$ and take a union bound. We use this in the deterministic eigenbasis of $P$.

**Number of low-energy directions.** For $\rho\le s\le C$ the number of eigenvalues of $P$ at most $s$ is $O(ns^{3/2})$. Large fixed $s$ need only the dimension bound. For small $s$, cut after $N=\min(p,\lceil 4ns\rceil)$ sites. Every unit vector in the low subspace has at most $1/8$ mass beyond the cut by (6). Split the prefix into blocks of length at most $\lfloor c/\sqrt s\rfloor$ with only the final block possibly shorter. If the dimension exceeds the number of blocks we can impose zero sum on each one. On a zero-sum block of length $m$, the squared mass is $1/m$ times the sum of squared pair differences, at most $(m^2/2)$ times the sum of squared nearest-neighbor differences by telescoping. Thus the total prefix mass would be at most $c^2/r$, impossible for small fixed $c$. The number of constraints is $O(1+ns^{3/2})$ as needed.

**Interpolation.** Split $P+\rho I$ into dyadic spectral intervals $[s,2s)$ starting at $\rho$. For a pair of intervals at $s,u$, the operator norm of the weighted block in (8) is at most
$$
 O_*(1)\min\{n^{-1/2}(su)^{-1/2}, (su)^{1/4}\}.
$$
The first bound uses the operator norm. The second uses the maximum entry times the square root of the product of the counts, divided by $\sqrt{su}$. Taking the first to power $1/3$ and second to power $2/3$ gives $O_*(n^{-1/6})$. Sum the logarithmically many blocks in each index. This proves (8) without a random local law. A maximum length bound alone would give $n^{-1/2}$ in the unweighted form, too large on the scale $\rho$.

## 5. Bracketing the displacement

The trace of $T_0$ is a chi square of degree $np$ divided by $n$, hence $\operatorname{tr}T_0/p=1+O_*(1/n)$. By (5), (8) and $H_t-H_0=(t/n)\mathcal H(V)$, for every unit vector $z$,
$$
 |z^\top(H_0-I)z|+|z^\top(\mathcal H(V)-I)z|
 \le O_*(1)\left[n^{-1}+n^{-1/6}(d+\rho)\right].
 \tag{9}
$$
In operator norm $H_0-I=O_*(n^{-1/2})$ and $H_t-H_0=O_*(|t|/n)$. The sine vector and (7), (9) give $\lambda_t\ge b-O_*(\rho)$, including $t=0$.

For any unit vector with $R_t(z)\ge b-O_*(\rho)$, multiply by $z^\top H_t z$ and use the first line of (7), (9) and $\|T_t-T_0\|=O_*(|t|/n)$. This gives
$$
 d\le O_*(1)\left[\rho+n^{-1/3}\sqrt d+n^{-1/6}d\right].
$$
Absorb the last term and apply Young's inequality to the middle term, taking the initial loss small enough for any final tolerance. Hence $d=O_*(\rho)$ and $R_0(z)=b+O_*(\rho)$. These statements hold for maximizers at either degree. For each of them
$$
 \frac n t(R_t(z)-R_0(z))
 =\frac{z^\top V z-R_0(z)z^\top\mathcal H(V)z}{z^\top H_t z}
 =1+r-b+O_*(\rho)=-k+O_*(\rho).
$$
The two unscaled differences bracket $\lambda_t-\lambda$ even if the maximizing vectors change discontinuously. This proves the first line of (1). Boundedness of $f$ gives the second line since $\rho/(nh)=O(1/n)$.

**Uniformity check.** One can take a common event over all shifts. The bounds before rotation use only the extreme quantiles and the original centered sums. To make (9) simultaneous use the **same leading matrix** for every $V$. For $l_i\ge\log^4 n$ keep the diagonal $1+(A_i-l_i)/(2l_i)$ and the off-diagonal $\sqrt{Y_i/l_i}/2$, setting the remaining entries to zero. Call this $V_0^\sharp$. The residual entries in row $i$ have absolute values bounded by $O_*(1/l_i)$ by (4) and the short-degree bounds. Their sum over all entries is $O_*(1)$, uniformly over shifts. With $\max_{ij}|O_{ij}|=O_*(n^{-1/2})$, every rotated diagonal of this residual is $O_*(n^{-1})$. Thus applying (8) only to $V_0^\sharp,T_0$ already proves (9) simultaneously. No grid or higher quantile derivatives are needed. This also handles arbitrarily fast approaches to the singular degree.

## 6. A uniform estimate for the actual density

The [earlier comparison with the quadratic weight](edge-density.md#1-statement) loses $O(n^{-1/2}\log n)$. This would still limit the signed CDF remainder to order $n^{-5/6}$ up to logs. A high-probability bound on an eigenvector expression alone cannot control a density pointwise, especially near ties. We give an estimate which retains a polynomial Lipschitz bound even there.

Let $\omega$ be a unit top eigenvector of $C$, $\mu=1+(p-1)/n$, $r_i=(C^2)_{ii}$ and $Z=\operatorname{diag}(r_i-\mu)$, with the latter notation meaning a diagonal matrix with the indicated entries. Put
$$
 M=\lambda(\lambda-\mu)-\lambda\omega^\top Z\omega,\quad m=2br,\quad
 g_M(x)\,dx=\mathbb E[M1_{\{X\in dx\}}].
$$
The [spherical identity (4)](edge-pairs.md#2-a-continuous-weighted-density) gives a continuous version
$$
 g_M(x)=-\frac{1}{2\alpha}\operatorname{Cov}(Q,1_{\{X\le x\}}).
 \tag{10}
$$
This agrees with the notation there since the projections of the columns on a top left singular vector are $\sqrt\lambda\,\omega_i$. We claim
$$
 \|g_M-mf\|_\infty=O_*(\rho).
 \tag{11}
$$

**Step one, compression in the tridiagonal coordinates.** At zero tilt write $W=W_0$, $D=D_0$ and use the exact coupling $C=D^{-1/2}WD^{-1/2}$. Then
$$
 \left\|Z-\operatorname{diag}\big(W^2-\mu I-(1+\mu)(W-I)\big)\right\|=O_*(1/n).
 \tag{12}
$$
For clarity, the diagonal approximation in [the sign calculation (16)](edge-sign-profile.md#5-from-a-deterministic-density-to-a-conditional-cdf) follows here by conditioning on the unit directions. Write $d_i=D_{ii}-1$. The difference on diagonal $i$, up to sign, is
$$
 (r_i-\mu)d_i+d_i^2+(1+d_i)\sum_{j\ne i}d_j C_{ij}^2 .
$$
We have $\max |d_i|=O_*(n^{-1/2})$, and $\max_{j\ne i}|C_{ij}|=O_*(n^{-1/2})$ by sphere concentration. Also $\max_i|r_i-\mu|=O_*(n^{-1/2})$. Indeed conditional on column $i$, the $C_{ij}^2$ for $j\ne i$ are independent with moments of order $a$ bounded by $C_a n^{-a}$ for each fixed positive integer $a$. Expanding an even centered moment of order $2a$ of their sum leaves at most $a$ distinct labels, giving $O_a(n^{-a})$. Take $a$ large and a union bound. Conditional on $C$, the length errors are independent, centered and have fixed moment norms $O(n^{-1/2})$ by the Gaussian column construction. The same even-moment argument for the last sum with coefficients $O_*(1/n)$ gives $O_*(1/n)$ in the stated probability sense. This proves (12).

Use (8) with $B=T_0^2-\mu I-(1+\mu)(T_0-I)$, which has bounded norm with high probability. Its trace divided by $p$ is $O_*(1/n)$. To see this, $\mathbb E\operatorname{tr}W^2/p=1+(p+1)/n$ by Gaussian moments. The trace of $T_0^2$ is the sum of $(A_i+Y_{i-1})^2/n^2$ and $2A_iY_i/n^2$ over their respective ranges, with $Y_0=0$. Each centered term has fixed moment norms $O(n^{-1/2})$, by the chi moments and the product rule for differences. In each of the two families the terms are independent, so each centered sum is $O_*(1)$ by the preceding moment argument. No independence between the two sums is required.

For every unit vector $z$ with $d=O_*(\rho)$, (8) now bounds the corresponding quadratic form of $\mathcal H(B)$ by $O_*(n^{-5/6})$. In applying this to (12), adding the factors $D^{1/2}$ on the two sides of $Z$ changes the matrix by only $O_*(1/n)$ since $D-I,Z$ both have norm $O_*(n^{-1/2})$.

**Step two, a statistic without an eigenvector choice.** Define the resolvent and its measured discrepancy by
$$
 J_C=(I+n^2(\lambda I-C))^{-1},\qquad
 U_C=\|J_C Z J_C\|.
$$
We have $U_C=O_*(n^{-5/6})$. Indeed take any unit $v$ and $w=J_Cv$. Then $\|w\|\le1$ and $w^\top(\lambda I-C)w\le1/(4n^2)$ by the scalar resolvent formula. If $\|w\|\le n^{-1/3}$, use $\|Z\|=O_*(n^{-1/2})$ directly. Otherwise normalize $w$ to $w_0$. Its Rayleigh quotient is at least $\lambda-O(n^{-4/3})$. With $z'=O D^{-1/2}w_0$ we have $\|z'\|\asymp 1$ and $R_0(z')=w_0^\top Cw_0$. Thus $z'/\|z'\|$ satisfies the energy bound from Section 5. Since $w_0=D^{1/2}O^\top z'$, step one gives $|w_0^\top Z w_0|=O_*(n^{-5/6})$. All the estimates were uniform over vectors. Take the supremum of $|w^\top Z w|$.

On the product of spheres, $|\lambda-b|+U_C$ has a polynomial Lipschitz constant. Use $\|C\|\le p$, the Lipschitz inequality for the top root, $\|J_C\|\le1$ and the difference-of-inverses identity. Further $J_C\omega=\omega$ even at a tie. For any small fixed $\epsilon>0$, set $\delta=n^{-2/3+\epsilon}$. The discrepancy $|\lambda-b|+U_C$ exceeds $\delta/2$ with probability smaller than any inverse power, by Sections 4–5 and the preceding estimates. Apply [the exceptional-set bound (7)](edge-density.md#3-bounding-mass-per-unit-length-on-exceptional-sets) to a piecewise linear cutoff rising from zero at $\delta/2$ to one at $\delta$. Its value and gradient are supported on the rare set up to its lower boundary, which also has the same probability bound by using $\delta/3$. Thus the mass per unit interval length on the bad set is superpolynomially small in $X$ units. The same holds with the weight $M$ by polynomial boundedness. Everywhere else $|M-m|\le C\delta$ since $b(b-1-g)=2br$. Bounded $f$ and continuity of both densities prove (11) by shrinking intervals. This use of the sphere bound is confined to a statistic of $C$ itself. It requires no smooth tridiagonalization map.

### An independent check of the short-interval input

Here is a way to dispense with the asymptotic density result in this audit. It gives $\|f\|_\infty=O_*(1)$, sufficient in (1). We retain only the finite-dimensional [exceptional-set bound and density continuity](edge-density.md#3-bounding-mass-per-unit-length-on-exceptional-sets) and (10). First show that for every interval $I$ in $X$ coordinates,
$$
 \Pr(X\in I)\le O_*(1)|I|+O_D(n^{-D}).
 \tag{13}
$$

A common radius of **all** the Gaussian entries has no effect after normalization. Instead group just the first $j=\lceil n^{1/3+\beta}\rceil$ columns of the lower bidiagonal $B_0$, with fixed arbitrarily small $\beta>0$. Each such column contains two independent chi variables. Let $a$ be the sum of their squares divided by $N=\sum_{i\le j}(l_i+m_i)\asymp nj$. By gamma factorization, $a$ has law $\chi_N^2/N$ independently of the proportions, all remaining columns and $O$. Its density has supremum $O(\sqrt N)$ by Stirling's formula at the mode. Conditional on the latter variables the pencil is affine in $a$,
$$
 T(a)=T_{\rm tail}+aT_{\rm front},\qquad H(a)=\mathcal H(T(a)).
$$
The front term is the sum of the first $j$ column outer products divided by $na$. The tail term is supported on indices strictly larger than $j$.

The chi-square tail and the preceding norm bounds give $1/2\le a\le2$, $\|T(a)\|=O(1)$ and $\|H(a)-I\|=o(1)$ with the stated probability. Also $\|\mathcal H(T_{\rm front})\|=o(1)$, since $T_{\rm front}$ is positive semidefinite of rank at most $j$, has bounded norm on this event, and is independent of the rotation. Apply the sphere bound from Section 4 around $\operatorname{tr}T_{\rm front}/p=O(j/p)$. Each maximizing unit vector $z$ has $\sum_{i>j} z_i^2\le n d/(2j)=o(1)$ by (6) and Section 5 with loss below $\beta$. Thus $z^\top T_{\rm tail}z=o(1)$ and $z^\top T_{\rm front}z$ is bounded below by a positive constant since $z^\top T(a)z=b+o(1)$.

Fix the conditioning and take **two good values** $a_1<a_2$, with $z$ maximizing at $a_1$. Denote the largest quotient at $a$ by $\lambda(a)$. Substituting just this vector at the second point gives
$$
 \lambda(a_2)-\lambda(a_1)\ge
 (a_2-a_1)
 \frac{z^\top(T_{\rm front}-\lambda(a_1)\mathcal H(T_{\rm front}))z}{z^\top H(a_2)z}
 \ \ge\ c(a_2-a_1).
$$
Hence the good values contributing to $I$ have diameter at most $h|I|/c$, with no connectedness or monotonicity assumption on the intervening set. Integrating the conditional radius density and restoring the unconditional exceptional probability proves (13), since $h\sqrt N=O(n^{\beta/2})$. The probability estimate on the bad set need only hold before conditioning.

For completeness, put $w=n^{-3}$. We have $M\le p^2$ everywhere and $M=O(1)$ off an exceptional set. Thus (13) bounds the average of $g_M$ over $[x,x+w]$ by $O_*(1)$. Equations (10), (13), Cauchy–Schwarz and $\operatorname{Var}Q=O(1)$ bound the oscillation there by $O_*(\alpha^{-1}\sqrt w)=o(1)$. Therefore $\|g_M\|_\infty=O_*(1)$. Before using boundedness of $f$, the cutoff proof above gives
$|g_M-mf|\le C\delta f+O_D(n^{-D})$
pointwise. Absorb $C\delta$ since $m$ stays positive. This gives $\|f\|_\infty=O_*(1)$ and then (11) with arbitrary loss. The argument for (13) alone would leave an additive error on intervals shorter than every inverse power.

This route avoids a limiting law, local resolvent estimates for Gaussian matrices and any assumption about the derivative of a limiting density. In Section 7 this version costs at most an $O_*(1)$ factor in the oscillation bound, absorbed in the final errors. The stronger qualitative conclusion $\|f-f_1\|_\infty\to0$ still uses the [separate asymptotic argument](edge-density.md#5-convergence-of-the-unweighted-density).

## 7. Recovering the signed coefficient

For a bounded statistic $B_0$ of $C$, the tilt derivative at zero is $\operatorname{Cov}(L,B_0)/2$. Its second derivative at $t$ is $\mathbb E_t[(B_0-\mathbb E_t B_0)(L-\mathbb E_t L)^2]/4$. To check the needed moment bound independently, $\log\det W_t=L_t+\log\det D_t$ with independent summands, where $L_t$ is the log determinant of the tilted correlation. This independence follows from the same separation of the Wishart density. Also $\log\det W_t$ is a sum of independent $\log(A_i(t)/n)$ by triangularity. The variance of each is $\psi_1((l_i+t)/2)$ by the gamma integral. For $|t|\le1/2$ the reciprocal-square series bounds their sum by $O(\log n)$, even for $p=n$. Subtracting $p\psi_1((n+t)/2)$ recovers [the exact tilt variance (10)](determinant-edge.md#5-from-a-coupling-to-a-signed-distribution).

Take $t=n^{-4}$. The forward difference costs $O(t\|B_0\|_\infty\log n)$ in the first derivative. For $B_0=\lambda$ use $\lambda\le p$ to absorb the exceptional probability in (1) before dividing by $t$. This yields the mean covariance. For the indicator, take $D>6$ in the CDF comparison. By (10), $\operatorname{Var}Q=O(1)$ from the uncorrelated pair squares, and boundedness of $f$,
$$
 |g_M(x)-g_M(y)|\le C\alpha^{-1}\sqrt{|x-y|}.
$$
By (11) the oscillation of $f$ on the translated interval of length $k\alpha t$ is $O_*(\rho)+O(\alpha^{-1}\sqrt{\alpha t})=O_*(\rho)$. Thus the derivative is $k\alpha f(x)+O_*(n^{-1})$. Multiplication by two gives the fourth line of (1). Combining (10), (11) and $m/(1+r)=2k$ proves the last line. This passage uses neither differentiation of an exceptional probability nor a bound on $f'$.

One can check the cancellation without the pointwise density argument. In the forward difference replace the average of $m f$ over the translated interval by the average of $g_M$ there. The high-probability estimate $M=m+O_*(\rho)$ and bounded $f$ suffice because the length is a fixed inverse power up to constants. The last display then replaces the averaged weight by its point value. This proves the final line directly, leaving (11) as the extra input for the **pointwise unweighted** coefficient.

## 8. Finite tests and limits of the audit

[Exact tests](check_determinant_audit.py) compare 112 moments of (2) against independently differentiated rising factorials, including shapes below one. More precisely, for $m\ge0$ the integral of $x^m x'(a)$ against $d_a$ should equal $\partial_a(a)_{m+1}/(m+1)$. The convolution side expands by $\int_0^\infty s^j E_1(s)\,ds=j!/(j+1)$. Dropping the denominator fails for every positive tested power. A mixture of the coordinate axes and cube vertices reproduces the fourth moments needed for 1,015 entries of the rotation mean. There are also 558 signed block identities and inequalities and 3,279 path variance tests. Another 186 checks compare the unscaled tridiagonal second trace with $p(n+t)(n+t+p+1)$, including 31 at the rank boundary. Deleting the last coordinate together with the last zero chi variable fails every boundary check. These computations do not test high-probability bounds.

[The numerical experiment](determinant_boundary.py) sets $p=n$, couples to **exactly zero** final degrees and checks the smallest eigenvalue there. Let $S=n(\lambda_{-1}-\lambda)$. The scaled column is $n^{2/3}$ times the root mean square deviation of $S$ from two. The last two columns count negative derivatives at multiplier one when scaling just the first $j$ column outer products of the bidiagonal factor. Round $j$ up.

| $n$ | Draws | Mean $S$ | Scaled | $S<0$ | Negative at $n^{1/3}$ | Negative at $n^{1/2}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 4096 | 0.9344 | 3.638 | 539 | 693 | 693 |
| 16 | 2048 | 1.4329 | 4.990 | 2 | 365 | 223 |
| 32 | 1024 | 1.5985 | 5.132 | 0 | 131 | 47 |
| 64 | 768 | 1.7645 | 4.819 | 0 | 117 | 26 |
| 128 | 384 | 1.8498 | 4.941 | 0 | 41 | 3 |
| 256 | 200 | 1.9040 | 4.925 | 0 | 23 | 2 |

The narrow block still gave the wrong sign on 23 of 200 draws at size 256. Equation (13) takes a **positive** exponent margin $\beta$ and discards an exceptional event. Positivity on every sample fails even with the wider block. Scaling the entire pencil gave zero speed to numerical precision. Central differences on eight draws per size checked the derivative for the narrow block. At the endpoint the expected $Q$ is $2n$ by the cosine moments in dimension $n-1$. The largest absolute deviation of the six sample means from this value was 1.65 estimated standard errors. At $t=-1+2^{-36}$ the maximum absolute difference in the top root from the endpoint across all sizes was $2.8\cdot10^{-11}$. The final chi quantile can underflow to zero in this probe, so it only tests numerical continuity of the computed top root. Quadrature of (2) at 81 moderate quantiles agreed with extrapolated gamma quantile differences to relative error below $1.6\cdot10^{-11}$.

```sh
python3 -B check_determinant_audit.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B determinant_boundary.py
```

The first command is in the regular suite. The second used NumPy 2.2.5 and SciPy 1.15.3. The audit supports the sign and factor of two in the [earlier comparison](determinant-edge.md). The measured error is still large at small sizes. No lower bound matching the new error exponent is proved.

**Literature and scope.** The gamma density convolution and block summation have direct precedents as noted above. The comparison target is the effect of shifting a real degree on a *column-normalized* top root at fixed threshold, including the last full-rank step. For marginal limits and joint independence see [the earlier literature table](determinant-edge.md#6-which-parts-are-already-known). A search under inverse subordinators, changes of Laguerre parameter, joint log-determinant fluctuations and spectral averaging did not establish priority. A closer comparison with degrees coupled across sizes and with short-interval estimates via partial radial changes remains worthwhile. The proof does not give a new sign-orbit expansion, a general pseudo-determinant tilt or an all-orders white Wishart expansion. These are hand arguments and finite diagnostics. No part of (1) is certified in Lean.
