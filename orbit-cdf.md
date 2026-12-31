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
\left\|\sup_x |R(x)|\right\|_2=O(\sqrt s).
\tag{1}
$$
The supremum of the sum before multiplication by $\sqrt r$ has bounded fourth moment, uniformly in $p,n$ and the statistic. As $\sqrt s=o(\sqrt r)$ this proves the upper bound in (2) of [the main result](orbits.md). The residual orders are **sharp even in expected supremum**.

| Rule | Worst residual order after the leading pair sum | Total degree cutoff $L$ |
| --- | ---: | ---: |
| Signs | $n^{-1}$ | 8 |
| Unrestricted centered permutations | $n^{-2}$ | 8 |
| Column-even centered permutations | $n^{-3}$ | 12 |
| Signed permutations | $n^{-3}$ | 12 |

For the last two rows, subtracting **all** terms through total degree twelve gives a further [sharp uniform order](permutation-tail.md#6-the-whole-cdf-after-total-degree-twelve) of $n^{-4}$.

**Ties.** Work first on the probability scale. Add an independent uniform mark $W$ and put $Y=F(T-)+W(F(T)-F(T-))$. This is uniform on $[0,1]$. Use the functions $f_t=\Pr_W(Y\le t\mid X)$, which are nested and have expectations $t$. For each $x$, $f_{F(x)}=1_{\{T\le x\}}$ almost surely. We may transfer bounds back using countably many rational $x$ and right continuity, also for the averaged functions. The coefficient vector defined with $f_t$ is continuous since
$$
\|a(t)-a(u)\|_{\ell^2}^2\le\|f_t-f_u\|_2^2\le |t-u|.
$$
Here and in this proof the probability-scale coefficients use $f_t$ instead of the original indicator.

**Low-degree terms.** Every sum $S$ of product harmonics of total degree at most $L$ has $\|S\|_4\le C_L\|S\|_2$, uniformly in both dimensions. For a block of degrees $(l_j)$, extend its harmonics homogeneously to independent standard Gaussian columns divided by $\sqrt d$. Divide each block by $\prod_j\mathbb E R_j^{l_j}$, where $R_j$ are the lengths of those scaled columns. The resulting polynomial $Q$ has total degree at most $L$ and conditional expectation $S$ given the directions. Distinct blocks remain orthogonal by conditioning on the radii. Their squared norms are multiplied by $\prod_j\mathbb E R_j^{2l_j}/(\mathbb E R_j^{l_j})^2$, bounded by a constant depending only on $L$ by chi moments and the bound of $L$ on the number of active columns. Apply Gaussian polynomial hypercontractivity $\|Q\|_4\le3^{L/2}\|Q\|_2$ and Jensen's inequality.

Over the $2^m$ adjacent intervals of the dyadic grid at level $m$, the fourth norm of the largest increment of $\sum a_{jk}(t)V_{jk}$ is thus at most $C_l 2^{-m/4}$, by summing fourth moments. Summing this bound over levels gives the claimed supremum estimate and a fourth-norm bound $O(2^{-M/4})$ on the oscillation within cells of level $M$, by following nested dyadic endpoints. The pair sum vanishes at both ends.

**Remainder.** Summing second-norm bounds over dyadic levels for the whole residual would cost a logarithm. Instead, with the projections of [Sections 3 and 4](orbit-proof.md), split it as
$$
B_t=P(Q_{\le L}-\Pi)(f_t-t),\qquad H_t=P(I-Q_{\le L})f_t .
$$
Their increments have squared norms at most $Cs|t-u|$ and $C(s/n)|t-u|$, respectively. Both vanish at the endpoints almost surely. The finite harmonic sum $B_t$ has continuous coefficients as for the pair term. The fourth-moment argument just given yields $\|\sup_t |B_t|\|_4\le C\sqrt s$ and a fourth-norm oscillation bound $C\sqrt s\,2^{-M/4}$ over all level-$M$ cells.

For $H_t$, the second norm of the largest adjacent increment at each dyadic level is at most $C\sqrt{s/n}$ by summing squared norms. This costs $CM\sqrt{s/n}$ on the level-$M$ grid. Within a cell, monotonicity of $P f_t$ brackets $H_t$ by its endpoint values with errors at most $2^{-M}$ plus the oscillation of $B_t$ and the leading term including $\sqrt r$. Thus
$$
\left\|\sup_t |H_t|\right\|_2
\le C\left(M\sqrt{s/n}+2^{-M}+(\sqrt r+\sqrt s)2^{-M/4}\right)
=o(\sqrt s)
$$
for $M=\lceil16\log_2 n\rceil$. This proves (1), including for discrete laws. The argument uses monotonicity only for the original conditional CDF. The projected processes need not be monotone.

**Sharp residual orders.** Take two columns and $T=|\sqrt d\,U_1^\top U_2|$ at the fixed threshold $x=1$. Consider the pair kernel of degree $k=4$ in the first two rows and $k=6$ in the other two. Its block lies in $B_{F(1)}$, orthogonal to the leading pair after projection. Its coefficient tends to $-2\phi(1)H_{k-1}(1)/\sqrt{k!}\ne0$ by Section 3, with $H_j$ the probabilists' Hermite polynomials. By the dimension count, $a_k/h_k(d)$ is of order $s$ in each row, where $a_k$ here denotes the invariant dimension. Indeed the permutation degrees in question have positive bounded multiplicity, and the sign multiplicity at degree four is $\binom n2$. Hence $\|B_{F(1)}\|_2\ge c\sqrt s$. The fourth-moment bound gives $\|B_{F(1)}\|_1\ge\|B_{F(1)}\|_2^3/\|B_{F(1)}\|_4^2\ge c'\sqrt s$. The high-degree term has smaller first norm. For unrestricted centered permutations the cubic leading term in this example vanishes by parity, which is allowed in the stated class.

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

For $z=\sqrt d\,u^\top v$ and any fixed $l$ the normalized kernels $K_l$ are the orthonormal polynomials in $z$ with positive leading coefficients. This follows from harmonic orthogonality and the addition formula. The moments of $z$ converge to standard Gaussian moments by the spherical moment formula. Hence the polynomials converge coefficientwise to $H_l(z)/\sqrt{l!}$. Integrating against the cosine law up to a threshold gives uniform convergence to the truncated Gaussian expectation. Indeed the polynomial tails are uniformly integrable by higher moments, and on compact intervals the signed integrals converge uniformly by a finite grid and continuity of the Gaussian CDF.

For $Z=\sqrt d\,U_1^\top U_2$, the limit of $a_{12}(x)$ for $\{Z\le x\}$ is $-\phi(x)H_{l-1}(x)/\sqrt{l!}$ by integration. For $\{|Z|\le x\}$ and even $l$ it is twice that value at $x\ge0$. Since $\sqrt{nr}\to\sqrt2$ for signs and $n^{l/2}\sqrt r\to\sqrt{l!}$ in the other cases, (1) gives the three processes in [the table](orbits.md). More precisely each process is within $o_{\mathbb P}(1)$ in supremum norm of the given deterministic profile times the corresponding scalar $V_{12}$ after scaling. Uniform integrability of the scaled suprema follows from their bounded second moments. The absolute-cosine map to the top singular value at any two positive lengths preserves Kolmogorov distance.

For the finite-sample experiment put $z=x^2/d\in(0,1)$, $c_d=\Gamma(d/2)/[\sqrt\pi\,\Gamma((d-1)/2)]$ and $b=2c_d\sqrt z(1-z)^{(d-1)/2}$. The CDF is the beta CDF with parameters $1/2,(d-1)/2$ at $z$. The signed coefficient $\sqrt r\,a_{12}(x)$ is
$$
-\frac b{\sqrt{d-1}}\quad\text{for signs},\qquad
\frac{b(3-(d+4)z)}{(d-1)(d+1)}\quad\text{for the degree-four rules}.
$$
For the second formula integrate the zonal polynomial $K_4(t)/\sqrt{h_4(d)}$ in the unscaled cosine $t$. Its numerator is $(d+2)(d+4)t^4-6(d+2)t^2+3$ and its denominator $(d-1)(d+1)$. The formulas follow by differentiating the displayed expressions and using the cosine density $c_d(1-t^2)^{(d-3)/2}$.
