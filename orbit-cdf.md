# Which features of the data change the reference CDF?

**Research draft · 30 December 2026**

[Main theorem and simulations](orbits.md) · [Projection estimates](orbit-proof.md) · [Two-column calculations](pa_orbits.py)

Use the notation of the [projection proof](orbit-proof.md), with leading degree $l=l_*$, variance multiplier $r$ and remainder multiplier $Cs$. For each pair $j<k$ define
$$
a_{jk}(x)=\mathbb E[1_{\{T\le x\}}K_l(U_j,U_k)],\qquad
V_{jk}=\frac{P K_l(U_j,U_k)}{\sqrt r}.
$$
The expectation defining $a$ uses fresh directions. It can depend on the statistic, dimension and fixed lengths. The $V_{jk}$ are centered, orthonormal, and need not be independent.

## 1. Uniform expansion

For all statistics in the table,
$$
F_K(x)-F(x)=\sqrt r\sum_{j<k}a_{jk}(x)V_{jk}+R(x),\qquad
\left\|\sup_x |R(x)|\right\|_2=O(\sqrt s\log n).
\tag{1}
$$
The supremum of the sum before multiplication by $\sqrt r$ has bounded fourth moment, uniformly in $p,n$ and the statistic. As $\sqrt s\log n=o(\sqrt r)$ this proves the upper bound in (2) of [the main result](orbits.md).

**Ties.** Work first on the probability scale. Add an independent uniform mark $W$ and put $Y=F(T-)+W(F(T)-F(T-))$. This is uniform on $[0,1]$. Use the functions $f_t=\Pr_W(Y\le t\mid X)$, which are nested and have expectations $t$. For each $x$, $f_{F(x)}=1_{\{T\le x\}}$ almost surely. We may transfer bounds back using countably many rational $x$ and right continuity, also for the averaged functions. The coefficient vector defined with $f_t$ is continuous since
$$
\|a(t)-a(u)\|_{\ell^2}^2\le\|f_t-f_u\|_2^2\le |t-u|.
$$
Here and in this proof the probability-scale coefficients use $f_t$ instead of the original indicator.

**Pair sum.** Every linear combination $S=\sum b_{jk}V_{jk}$ has $\|S\|_4\le C_l\|b\|_{\ell^2}$. To see this, extend each degree-$l$ single-column harmonic homogeneously to a standard Gaussian vector in that column divided by $\sqrt d$. The resulting polynomial has total degree $2l$. Each pair term is multiplied by two independent powers of normalized chi radii. The conditional expectation given the directions is a common factor times $S$, bounded away from zero in factor, and its unconditional squared norm is a bounded factor times $\|b\|^2$ by orthogonality and the chi moments. Apply Gaussian polynomial hypercontractivity $\|Q\|_4\le3^{\deg(Q)/2}\|Q\|_2$ and Jensen's inequality.

Over the $2^m$ adjacent intervals of the dyadic grid at level $m$, the fourth norm of the largest increment of $\sum a_{jk}(t)V_{jk}$ is thus at most $C_l 2^{-m/4}$, by summing fourth moments. Summing this bound over levels gives the claimed supremum estimate and a fourth-norm bound $O(2^{-M/4})$ on the oscillation within cells of level $M$, by following nested dyadic endpoints. The pair sum vanishes at both ends.

**Remainder.** Subtract the constant and pair parts of $P f_t$. Its residual increments have squared norm at most $Cs|t-u|$ by (2) of the projection proof. The second norm of the largest increment at each dyadic level is at most $C\sqrt s$. Up to level $M$ the sum costs $O(M\sqrt s)$. Between grid points use monotonicity of $P f_t$, bracketing the residual by its endpoint values with errors at most $2^{-M}$ plus $\sqrt r$ times the oscillation of the pair sum. Taking $M=\lceil 16\log_2 n\rceil$ proves (1).

## 2. Forms of the leading fluctuations

### Signs

The unit quadratic kernel is
$$
K_2(u,v)=\sqrt{\frac{n+2}{2(n-1)}}(n(u^\top v)^2-1).
$$
Averaging relative signs and standardizing yields
$$
V_{jk}=\frac{n+2}{2\sqrt{n-1}}\left(n\sum_{i=1}^n U_{ij}^2 U_{ik}^2-1\right).
$$
For any coefficients $b$ with $\sum b_{jk}^2=1$, possibly varying with $n,p$, $\sum b_{jk}V_{jk}$ converges to $N(0,1)$. Indeed realize $U_j$ by normalizing independent standard Gaussian columns $G_j$ and write $W_{ij}=(G_{ij}^2-1)/\sqrt2$. The variables
$$
B_{jk}=n^{-1/2}\sum_i W_{ij}W_{ik}
$$
are orthonormal over pairs. Given the directions their conditional expectations are $\sqrt{n(n-1)}\,V_{jk}/(n+2)$ by radial independence. Thus replacing $V$ by $B$ in the sum costs $O(n^{-1/2})$ in second norm. The new sum is a normalized sum of iid mean-zero, variance-one row polynomials of degree four with bounded fourth moment by hypercontractivity. Apply Lyapunov's CLT.

### Permutations

Here $V_{jk}=Z_j Z_k$ with independent standardized mean-zero variables $Z_j$. The unique invariant harmonics on each sphere restrict, up to scale, to the following functions of $u$.
* For degree three use $\sum_i u_i^3$ on the centered sphere.
* For degree four use $\sum_i u_i^4-3d/[n(d+2)]$ on the relevant sphere.

Indeed these invariant polynomials have no lower components after removing the constant by [the dimension count](orbit-proof.md). Normalize by their positive standard deviations. Each $Z_j$ converges in law to a standard normal. To check this, generate a column by iid standard normals, subtract its empirical mean in the centered case and divide by its length. Writing $H_l$ for the probabilists' Hermite polynomials, Taylor expansion in the empirical moments up to order $l$ gives
$$
Z_j=\frac1{\sqrt{n\,l!}}\sum_i H_l(G_{ij})+o_{\mathbb P}(1).
$$
Specifically the empirical third standardized moment has linear term the average of $G^3-3G$. The empirical fourth standardized moment about its Gaussian value has linear term the average of $G^4-6G^2+3$, with or without centering. The empirical moments here are $n^{l/2-1}\sum_i u_i^l$. The centering constants differ from the Gaussian moments by $O(1/n)$. The same expansions hold in second norm at the CLT scale since on empirical variance above $1/2$ the remainders are bounded by products of moment errors with bounded polynomial factors, and the complementary event has exponentially small probability with sphere moments bounded polynomially.

For varying $p$, couple the $Z_j$ independently to standard normals $G'_j$ by quantiles. The single-variable mean squared discrepancy tends to zero by convergence of the second moments and weak convergence. The differences $Z_j Z_k-G'_jG'_k$ are orthogonal across pairs by independence and centering. Thus any unit-weight linear combination can use the Gaussian products up to $o(1)$ in second norm. In general the resulting quadratic form need not approach a normal law.

## 3. Sharpness and constants for two columns

For $z=\sqrt d\,u^\top v$ and $l=2,3,4$ the normalized kernels $K_l$ are the orthonormal polynomials in $z$ with positive leading coefficients. This follows from harmonic orthogonality and the addition formula. The moments of $z$ converge to standard Gaussian moments by the spherical moment formula. Hence the polynomials converge coefficientwise to $H_l(z)/\sqrt{l!}$. Integrating against the cosine law up to a threshold gives uniform convergence to the truncated Gaussian expectation. Indeed the polynomial tails are uniformly integrable by higher moments, and on compact intervals the signed integrals converge uniformly by a finite grid and continuity of the Gaussian CDF.

For $Z=\sqrt d\,U_1^\top U_2$, the limit of $a_{12}(x)$ for $\{Z\le x\}$ is $-\phi(x)H_{l-1}(x)/\sqrt{l!}$ by integration. For $\{|Z|\le x\}$ and even $l$ it is twice that value at $x\ge0$. Since $\sqrt{nr}\to\sqrt2$ for signs and $n^{l/2}\sqrt r\to\sqrt{l!}$ in the other cases, (1) gives the three processes in [the table](orbits.md). More precisely each process is within $o_{\mathbb P}(1)$ in supremum norm of the given deterministic profile times the corresponding scalar $V_{12}$ after scaling. Uniform integrability of the scaled suprema follows from their bounded second moments. The absolute-cosine map to the top singular value at any two positive lengths preserves Kolmogorov distance.

For the finite-sample experiment put $z=x^2/d\in(0,1)$, $c_d=\Gamma(d/2)/[\sqrt\pi\,\Gamma((d-1)/2)]$ and $b=2c_d\sqrt z(1-z)^{(d-1)/2}$. The CDF is the beta CDF with parameters $1/2,(d-1)/2$ at $z$. The signed coefficient $\sqrt r\,a_{12}(x)$ is
$$
-\frac b{\sqrt{d-1}}\quad\text{for signs},\qquad
\frac{b(3-(d+4)z)}{(d-1)(d+1)}\quad\text{for the degree-four rules}.
$$
For the second formula integrate the zonal polynomial $K_4(t)/\sqrt{h_4(d)}$ in the unscaled cosine $t$. Its numerator is $(d+2)(d+4)t^4-6(d+2)t^2+3$ and its denominator $(d-1)(d+1)$. The formulas follow by differentiating the displayed expressions and using the cosine density $c_d(1-t^2)^{(d-3)/2}$.
