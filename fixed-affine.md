# Can a better shift remove the fixed-trace edge error?

**Hand proof · 30 December 2026**

[Previous translation](fixed-edge.md) · [Independent projection audit](fixed-audit.md) · [Calculator](edge_signs.py) · [Checks](check_fixed_audit.py)

The $n^{-4/3}$ error in the first translation is specific to the chosen shift. The cubic spectral moment supplies a second shift computable from magnitudes alone. After both shifts the leading discrepancy changes sign across the edge. This gives a lower bound against **every** choice of a single translation, even one chosen with access to the full conditional distribution.

## 1. Statement

Let $X$ be uniform on the real $n\times p$ Frobenius unit sphere with $\gamma_n=p/n\to\gamma\in(0,\infty)$ and $N=np$. Equivalently divide an iid standard Gaussian matrix by its Frobenius norm. Set
$$
B=X^\top X,\quad J=pB,\quad \lambda=\lambda_{\max}(J),\qquad
Y=(\lambda-b_n)/h_n,\qquad
b_n=(1+\sqrt{\gamma_n})^2,\quad h_n=\sigma_n n^{-2/3},\quad
\sigma_n=b_n^{2/3}\gamma_n^{-1/6}.
$$
Write $F$ for the exact CDF of $Y$, $P$ for exhaustive averaging over entrywise signs, and $F_A(x)=P1_{\{Y\le x\}}$. Let $f_1$ be the real Tracy–Widom density. All errors are over the original matrix.

Use the standardized second trace $S$ and the standard deviation $\tau$ from [the margin calculation](edge-margins.md), so $S=(\operatorname{tr}B^2-\mathbb E\operatorname{tr}B^2)/\tau$. Write $V=p^3G$ with $G$ the degree-six harmonic in [equation (7)](fixed-signs.md). Define
$$
\begin{aligned}
m_n&=2\sqrt{\gamma_n}\, b_n,\quad
\ell_n=2b_n-1-\gamma_n,\quad
c_n=\frac{2}{p(N+2)\tau h_n},\\
D&=c_n m_n PS,\qquad
E=\frac{p b_n}{(N+4)h_n\gamma_n^2}\,PV,\qquad
H=c_n h_n\ell_n PS,\qquad d=D+E .
\end{aligned}
\tag{1}
$$
In second norm $D,E,H$ have respective orders $n^{-5/6},n^{-4/3},n^{-3/2}$ by [the two sign multipliers](fixed-signs.md). Their normalized versions have bounded moments of each fixed order by polynomial hypercontractivity. $D$ and $H$ are proportional. In particular with $b=\lim b_n$,
$$
n^{3/2} H\Rightarrow
N\left(0,\frac{2(1+\gamma)(2b-1-\gamma)^2}{\gamma^3}\right)
\tag{2}
$$
by [the first translation limit](fixed-edge.md).

**Theorem.** With $a=\max(1/2,1-H)$,
$$
\left\|\sup_x |F_A(x)-F(a x-d)|\right\|_2=O(n^{-5/3}).
\tag{3}
$$
For translations alone put
$$
K_*=\min_{z\in\mathbb R}\sup_x |x-z|f_1(x),\qquad
T_*=\inf_{u\in\mathbb R}\sup_x |F_A(x)-F(x-u)|.
$$
Then $0<K_*<\infty$ and
$$
T_*=|H|K_*+o_{L^2}(n^{-3/2}).
\tag{4}
$$
For any minimizer $z_*$, the shift $u=d+Hz_*$ achieves (4). These are statements about the **whole CDF**. The first is an upper bound and the second is a sharp asymptotic including its random coefficient. The optimal shift need not be the correction for a particular quantile. The clipping in (3) guarantees a positive slope even for atypical inputs.

### Computing the cubic shift

For $w_{ij}=X_{ij}^2$, $R_i=\sum_j w_{ij}$ and $C_j=\sum_i w_{ij}$,
$$
P\operatorname{tr} B^3=\sum_i R_i^3+\sum_j C_j^3-\sum_{ij} w_{ij}^3+
3\sum_{ij}w_{ij}(R_i-w_{ij})(C_j-w_{ij}).
\tag{5}
$$
A retained six-step walk on the bipartite graph uses at most three distinct edges. Those in one row or column give the first three sums. Every remaining walk traverses a three-edge path twice. Choose its center edge and its two neighbors. There are three cyclic starting column positions. This proves (5). Subtract the lower traces as in the definition of $G$. The [calculator](edge_signs.py) uses these formulas in linear time in the number of entries.

Given a raw matrix `x`, `fixed_translation(x)` returns the shift for use in $F(y-u)$, with the numerical center below. `fixed_affine(x)` returns $(a,d)$ for use in $F(ay-d)$. Both use **standardized** thresholds. The earlier `fixed_shift(x)` returns $h_nD$ in eigenvalue units. All three are asymptotic calculations. The small-sample comparison below cautions against using them as automatic replacements for sign draws.

### Choosing the translation

The deterministic constant has a two-point formula
$$
K_*=\max_{x<y}\frac{y-x}{1/f_1(x)+1/f_1(y)} .
$$
Indeed loss at most $k$ means that the intervals $[x-k/f_1(x),x+k/f_1(x)]$ have a common point. This is equivalent to pairwise intersection, by taking the supremum of the left endpoints and infimum of the right endpoints. At the optimum the maxima on the two sides of the center agree. Otherwise one can move the center slightly to reduce the larger one. More explicitly the left maximum is continuous and strictly increasing in the center, the right one continuous and strictly decreasing, since each is attained at a point of positive density away from the center. This proves uniqueness of $z_*$ and attainment in the two-point formula at the two contacts. The contacts are unique since $f_1$ is log-concave as a limit of the densities in Section 2, and the distance factor is strictly log-concave on each open half-line.

[Numerical quadrature](fixed_minimax.py) gives $z_*\approx-1.329864$ and $K_*\approx0.241294$, with contacts near $-2.518251$ and $-0.015535$. The calculation uses [Ferrari and Spohn's determinant, equations (11)–(13)](https://arxiv.org/pdf/math-ph/0505012#page=3) and [Nyström quadrature](https://arxiv.org/abs/0804.2543). Differentiate the finite determinant twice, solve for equal contact heights with vanishing derivatives, and check the maxima separately. Increasing the order from 28 to 40 and 56 and the integration cutoff from 16 to 20 and 24 gave the same six decimals. These are numerical estimates, without interval certification.

### A finite-sample warning

The [paired experiment](simulate_fixed_affine.py) compares integrated squared CDF errors in standardized units. It is possible to estimate **differences** without exhaustively enumerating signs. For each of three independent white Gaussian matrices compute $Y,Y_1,Y_2$. Given the first matrix's magnitudes, $Y$ has law $F_A$. Transform $Y_1,Y_2$ into independent draws $Z_1,Z_2$ from the proposed reference, using the first matrix's correction parameters. Evaluate
$$
\tfrac12\left(|Z_1-Y|+|Z_2-Y|-|Z_1-Z_2|\right).
$$
Its conditional mean is the integrated squared CDF error plus $\int F_A(1-F_A)$, by writing each absolute difference as the integral of a threshold disagreement. Paired subtraction cancels that common term. This loss differs from the supremum norm in the theorem.

Each entry is estimated loss reduction times $10^6$ with one standard error across independent triples in parentheses. Positive values favor the added term. The first step translates by $D$, the second adds $E$, and the third uses (3). The last column compares the full affine approximation with $F$ directly.

| $n,p$ | Triples | First shift | Extra shift | Scale | Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| 16, 8 | 400,000 | −2,222 (789) | −50,810 (710) | −70,423 (739) | −123,454 (1,243) |
| 32, 16 | 180,000 | 18,311 (790) | −7,969 (544) | −2,258 (329) | 8,085 (830) |
| 16, 32 | 180,000 | 18,337 (792) | −8,247 (542) | −2,186 (333) | 7,904 (831) |
| 64, 32 | 60,000 | 10,269 (835) | 616 (418) | 502 (200) | 11,387 (800) |
| 96, 48 | 18,000 | 4,452 (1,122) | 325 (466) | 521 (206) | 5,298 (1,063) |

At $16\times8$ the affine correction substantially worsened the reference. At $32\times16$ and its transpose, the first shift alone performed best among the four choices. At the larger sizes the estimated incremental gains from the cubic shift were within two standard errors of zero. These data give no reliable dimension cutoff for using the correction.

A [finite-sample audit](fixed-calibration.md#4-numerical-audit) finds large errors in the cubic shift coefficient and tests an alternative estimator of the whole conditional CDF.

Run `python fixed_minimax.py` for the two contacts and `python simulate_fixed_affine.py` for the table. The first needs NumPy and SciPy, the second needs only NumPy. For reproducible CPU use set `OPENBLAS_NUM_THREADS=1` and `VECLIB_MAXIMUM_THREADS=1`.

## 2. A second route to short intervals

Here is a way to check the edge estimates without a polynomial tilt on the volume ball. It gives the extra precision needed to distinguish a translation from a change of scale.

Let $r$ be independent with density $Nr^{N-1}$ on $(0,1)$, and let $F_B,f_B$ denote the CDF and density of $Y_B=(r^2\lambda-b_n)/h_n$. In this section the subscript $B$ denotes the ball experiment. For $u_x=b_n+h_n x>0$, conditioning on $\lambda$ gives
$$
F_B(x)=F(x)+\int_{(x,\infty)}
     (u_x/u_y)^{N/2}\,dF(y),\qquad
F(x)=F_B(x)-\frac{2u_x}{N h_n} f_B(x).
\tag{6}
$$
For the second identity differentiate the conditional expression $\min(1,(u_x/\lambda)^{N/2})$ under the expectation. $Y$ has no atoms by the characteristic polynomial argument and the derivative is locally bounded at each fixed dimension. This gives a continuous version of $f_B$ at positive $u_x$.

We record the regularity used below. On $|x|\le 3\log n$,
$$
\|f_B\|_\infty+\operatorname{Lip}(f_B)\le K,\qquad
\operatorname*{ess\,sup}|F'-f_B|\le K n^{-4/3}.
\tag{7}
$$
Here $F$ is absolutely continuous on that interval. Also $f_B\to f_1$ uniformly there, with convergence still uniform after multiplication by $x$. To prove these assertions work with
$$
Z=2\sqrt{b_n}(r\sqrt{\lambda}-\sqrt{b_n})/h_n,\qquad
Y_B=Z+\frac{h_nZ^2}{4b_n}.
$$
The density $q$ of $Z$ is log-concave. The ordered singular values of $\sqrt p\,rX$ have density proportional to $\prod_i s_i^{|n-p|}\prod_{i<j}(s_i-s_j)(s_i+s_j)$ on the positive ordered sector of the Euclidean ball with squared radius $p$, by the [real singular value Jacobian](https://arxiv.org/pdf/math/0607331#page=5). All factors are log-concave there. Apply [Prékopa's marginal theorem](https://arxiv.org/abs/1404.5886). This argument includes the square case. The [Gaussian limit and radial comparison](edge-margins.md) give the weak limit $F_1$ for $Z$ and uniform convergence $q\to f_1$ on compact sets by the log-CDF secant argument there.

**Quantitative check on the tails.** For any fixed $A$ and sufficiently large constant $t_0$, the tails of $Z$ at $t_0\le t\le A\log n$ are bounded above and below by
$$
e^{-C t^\beta}\ \le\ \Pr(\pm Z\ge t)\ \le\ e^{-c t^\beta},
\quad
\beta=3/2\ \text{on the right},\quad \beta=3\ \text{on the left}.
\tag{8}
$$
For the Gaussian covariance edge the upper bounds and left lower bound follow as in [the interval proof](edge-balls.md). For the right lower bound use [Baslingker, Basu, Bhattacharjee and Krishnapur, Theorem 1.3(ii)](https://arxiv.org/pdf/2405.12215#page=5) with real parameter one and dimensions $\max(n,p),\min(n,p)$. Their unscaled displacement is $t(\sqrt n+\sqrt p)^{4/3}(np)^{-1/6}=tn h_n$. The larger dimension exceeds the smaller minus one, their ratio stays bounded, and every fixed multiple of $\log n$ lies in the permitted range. The right upper bound uses [Ledoux and Rider, Theorem 2](https://arxiv.org/pdf/0912.5040#page=4), so no right upper estimate restricted to $\beta\ge2$ in the ensemble parameter is needed.

For the transfer couple with the Gaussian top $R_0\lambda$, where $NR_0$ is an independent chi-square of $N$ degrees of freedom. Except with probability $O(\exp(-n^c))$ both $|R_0-1|$ and $1-r^2$ are at most $n^{-3/4}$, and $\lambda$ is bounded by a fixed constant by Gaussian norm concentration. The displacement on the squared edge scale is $O(n^{-1/12})$. The map from $Z$ to $Y_B$ is increasing on its support and shifts the thresholds by $O(h_n t^2)$. Thus fixed constant multiples of $t$ in the Gaussian bounds suffice. The exceptional probability is negligible even for the lower estimates in (8).

For $|z|$ above a fixed constant $q$ decreases outwards, by compact convergence and log-concavity. Integrating over the preceding unit interval gives an upper bound $K e^{-c'|z|^\beta}$ at $z$ in the range of (8). For a lower bound, take the difference of the tails at $|z|$ and $A_0|z|$ on that side, with $A_0$ a sufficiently large fixed constant. By (8) the difference is at least $\frac12 e^{-C|z|^\beta}$. Divide by $(A_0-1)|z|$ to lower-bound $q(z)$. Use (8) with a large enough fixed $A$ to cover this enlargement for $|z|\le 5\log n$. On compact sets use strict positivity of $f_1$. Thus on $|z|\le4\log n$ the one-sided slopes of $\log q$ are bounded in magnitude by $K(1+|z|^3)$ by unit secants. Multiplying by the tail upper bound gives a constant Lipschitz bound for $q$. Changing from $Z$ to $Y_B$ now proves the assertions on $f_B$. Equation (6) gives absolute continuity and the last estimate in (7) by differentiation. All density comparisons below are on these central windows. Tails for $Y$ outside any fixed positive multiple of $\log n$ are superpolynomially small by the same coupling.

## 3. Spectral coefficients of the thresholds

Put $L_j=\operatorname{tr}J^j$, $U_j=L_j-\mathbb E L_j$. For any fixed $j$, the $U_j$ have uniformly bounded moments of every fixed order. Use the gradient bound $2jp\lambda^{j-1}$, the sphere Poincaré inequality and fixed-degree hypercontractivity as in [the first proof](fixed-edge.md). In particular $S=U_2/(p^2\tau)$ with $p^2\tau\asymp1$. The means satisfy
$$
\mathbb E L_2/p=1+\gamma_n+O(n^{-1}),\qquad
\mathbb E L_3/p=1+3\gamma_n+\gamma_n^2+O(n^{-1})
$$
by the [finite Dirichlet moment formulas](check_margins.py).

Write $a_Q(x)=\mathbb E[Q1_{\{Y\le x\}}]$ for centered $Q$. For a spectral harmonic $Q$ of global degree $l>0$, integration by parts gives
$$
-a_Q(x)\,dx=
\frac{\mathbb E[\langle\nabla Q,\nabla\lambda\rangle 1_{\{Y\in dx\}}]}
{l(N+l-2)h_n},\qquad
\langle\nabla L_j,\nabla\lambda\rangle=4jp\lambda(\lambda^{j-1}-L_j/p).
\tag{9}
$$
The inner products use spherical gradients. At a simple top eigenvalue subtract radial components from the ambient gradients. The exceptional set is null by the discriminant of the smaller Gram matrix, and the eigenvalue is Lipschitz on the sphere. Integrating the smooth identity against compactly supported tests and fixing the integration constant by bounded support gives (9). This establishes an identity of measures, so no regular conditional density at an individual point is assumed.

We use (9) on $|x|\le2\log n$. For $w\le1$ replacing $a_Q(x)$ by its average on $[x,x+w]$ costs $O(w^{15/16})$ for bounded sixteenth norm, by (7) and Hölder. For a random factor of bounded sixteenth norm, its absolute integral over that interval divided by $w$ is $O(w^{-1/16})$. These two estimates distinguish the point evaluation from the weighted measure.

**Quadratic and cubic traces.** With $w=n^{-4/3}$, equations (7)–(9) give uniformly
$$
\begin{aligned}
a_S(x)&=-c_n\{m_n+h_n\ell_n x\} f_B(x)+O(n^{-5/4}),\\
a_V(x)&=-\frac{6p b_n\gamma_n}{(N+4)h_n} f_B(x)+O(n^{-1}).
\end{aligned}
\tag{10}
$$
Indeed the weight for $S$ after extracting $c_n$ is $\lambda(\lambda-L_2/p)$. Replacing $L_2/p$ by $1+\gamma_n$ in the interval average costs $O(n^{-1} w^{-1/16})$ before multiplying by $c_n=O(n^{-1/3})$. At $\lambda=u_x$ the resulting weight is $m_n+h_n\ell_n x+h_n^2x^2$. The quadratic remainder times $f_B$ is $O(h_n^2)$ by the tail bounds. Replacing the average of a bounded smooth weight of $\lambda$ by its value at $u_x$ times $f_B(x)$ costs $O(w+n^{-4/3})$ by (7).

For $V=L_3-pa_0 L_2+\mathrm{constant}$ with $a_0=3(n+p+2)/(N+8)$ the weight after extracting $4p/(6(N+4)h_n)$ is
$$
\lambda\{3(\lambda^2-L_3/p)-2pa_0(\lambda-L_2/p)\}.
$$
Replacing both normalized traces by their displayed approximations has the same cost as before. At $\lambda=b_n$ and $pa_0$ replaced by $3(1+\gamma_n)$ this expression equals $9 b_n\gamma_n$. The change across $u_x-b_n$ times $f_B(x)$ is $O(h_n)$. This proves (10). From [the injective-cycle calculation](fixed-signs.md), $\mathbb E V^2=6\gamma_n^3+O(n^{-1})$. Thus the projected degree-six contribution is $a_V PV/\mathbb E V^2=-E f_B(x)+O_{L^2}(n^{-2})$ uniformly in supremum norm. The analogous degree-four term is $-(D+Hx)f_B(x)+O_{L^2}(n^{-7/4})$.

**The repeated quadratic at degree eight.** A generic degree-eight coefficient bound is insufficient. Let $\mathcal H$ take the top global harmonic and put $Q=\mathcal H(U_2^2)$ on the sphere. Then
$$
Q=U_2^2-\mathbb E U_2^2-\alpha S-\delta V,\qquad
|\alpha|+|\delta|=O(n^{-1}).
$$
Indeed for $W=S,V$ of degree $l$, the numerator $\mathbb E[W U_2^2]$ is $2\mathbb E[U_2\langle\nabla W,\nabla L_2\rangle]/(l(N+l-2))$. For the inner product use
$$
\langle\nabla L_i,\nabla L_j\rangle
=4ij p (L_{i+j-1}-L_i L_j/p).
$$
Its centered second norm is $O(p)$ by the trace moment bounds. The mean drops out against $U_2$. The two regression denominators stay separated from zero. The same calculation verifies the uniform size of the lower-degree terms in this decomposition.

We claim $\sup_x |a_Q(x)|=O(n^{-2/3})$ on the window. Average (9) over length $w=n^{-3/4}$, so the pointwise replacement costs $O(w^{15/16})=o(n^{-2/3})$. After extracting a factor $O(n^{-1/3})$, the main weight is a fixed multiple of $U_2\lambda(\lambda-L_2/p)$. Replacing the factor following $U_2$ by $u_x(u_x-1-\gamma_n)$ costs $O((n^{-1}+h_n w)w^{-1/16})$ in the average, using moments of $U_2^2$. The regression corrections cost $O(n^{-1}w^{-1/16})$. Now
$$
\frac{|\mathbb E[U_2 1_{\{x<Y\le x+w\}}]|}{w}
\le K(n^{-1/3}+n^{-5/4}/w)
=O(n^{-1/3})
$$
by taking the difference in the first line of (10) and using (7). This proves the claim without requiring a bound on derivatives of a conditional moment.

Use $Q$ and $\mathcal H L_4$ as the degree-eight basis. Their Gram matrix has diagonal entries bounded above and away from zero and off-diagonal entry $O(n^{-1})$. Indeed the injective cycles are disjoint between the two types and the discarded part of the squared norm is $O(n^{-1})$ after normalization by [equation (5) and its error bound](fixed-signs.md). Polarization gives the cross estimate. Their signed second norms are respectively $O(n^{-1})$ and $O(n^{-3/2})$ by the even-edge counts for two walks and one. The coefficient $a_{\mathcal H L_4}$ is $O(n^{-1/3+1/16})$ by (9) averaged at $w=n^{-1}$ and Hölder. Inverting the Gram matrix therefore gives total projected order $O(n^{-5/3})$ at degree eight.

**All further degrees.** The same generic coefficient bound $O(n^{-1/3+1/16})$ applies to unit invariant harmonics of degrees ten and twelve. To see the required gradient bound, write them as bounded combinations of products of the $U_j$ up to weighted degree six, assigning weight $j$ to $U_j$. Top coefficients are bounded by the injective-cycle lower bound, since $p^k/(\mathbb E\chi_N^{4k})^{1/2}$ times $(np)^{k/2}$ stays comparable to one at each fixed $k$. Subtract these products, whose norms are bounded, and descend by degree. Thus $\langle\nabla Q,\nabla\lambda\rangle/p$ has bounded sixteenth norm by (9) and the product rule. Each signed basis function has second norm $O(n^{-3/2})$. There are boundedly many. Above twelve the [independent projection estimate](fixed-audit.md) gives $O(n^{-2}\log n)$ for the whole projected tail in second norm of the supremum. All low-degree coefficient errors multiply fixed random functions, so the estimates are simultaneous over thresholds. We have proved
$$
\left\|\sup_{|x|\le 2\log n}
 |F_A(x)-F(x)+(d+Hx) f_B(x)|\right\|_2=O(n^{-5/3}).
\tag{11}
$$

## 4. From the expansion to the best translation

The tails of $F_A$ outside this window are negligible in second norm by monotonicity and conditional Jensen applied to the two tail events. With probability exceeding $1-O(n^{-M})$ for every fixed $M$, $|d|+|H|\le n^{-4/5}$ by the moment bounds. On this event the transformed thresholds outside the window are also in the tails beyond $\log n$ on the same side. Within the window (7) gives
$$
|F(x-u)-F(x)+u f_B(x)|\le K(u^2+n^{-4/3}|u|),\qquad |u|\le1.
\tag{12}
$$
Use $u=d+Hx$. The right side in supremum has second norm $O(n^{-5/3})$ even with $|x|\le 2\log n$ since $H$ has the smaller scale $n^{-3/2}$. The exceptional event costs less than any inverse power for CDF differences. This proves (3).

For $u=d+Hz$ at fixed $z$, (11)–(12), the tail bounds and weighted convergence of $f_B$ give
$$
\sup_x|F_A(x)-F(x-u)|
=|H|\sup_x|x-z|f_1(x)+o_{L^2}(n^{-3/2}).
$$
The objective defining $K_*$ is continuous, coercive by evaluation at zero, and positive at its minimum since $f_1$ is positive at two distinct points. This proves the upper bound in (4).

For the lower bound first work in probability. The discrepancy at zero shift is $O_P(n^{-5/6})$ by (11) and tails. A shift with $|u|\ge n^{-4/5}$ changes $F(0)$ by at least $c n^{-4/5}$ by (7), compact convergence, positivity and monotonicity. Thus with probability tending to one such shifts can be discarded. For all remaining shifts (12) costs $O(n^{-8/5})=o(n^{-3/2})$ simultaneously. On each fixed compact interval $[-A,A]$ with $A>1$, taking the infimum in the linearized expression gives
$$
T_*\ge |H|\inf_z\sup_{|x|\le A}|x-z| f_B(x)-o_P(n^{-3/2}).
$$
This inequality also holds when $H=0$. The deterministic infimum converges to the corresponding one for $f_1$ by uniform convergence and a common bound on minimizers from evaluation at zero. These restricted minima increase to $K_*$ as $A\to\infty$ by compactness of the minimizing set. Tightness of $n^{3/2}H$ gives the desired bound in probability. The scaled negative part of $T_*-|H|K_*$ is dominated by $n^{3/2}|H|K_*$ after scaling and has uniformly bounded fourth moments. The positive part is controlled in second norm by the explicit candidate. This proves (4). The infima are measurable since $F$ is continuous, and the CDF suprema can be taken over rational thresholds.

## 5. Checks and limitations

The original [weighted ball argument](fixed-edge.md) remains a shorter way to see the first bound. In that proof the curvature budget is of order $n$, while the polynomial tilt costs $O(\epsilon p+\sqrt\epsilon)$ on a bounded singular-value window. The radial exponential is integrable against the ball radius with a factor $e^{q/2}$ for standard exponential $q$. Those two checks require both a sufficiently small fixed tilt and bounded aspect ratios. The proof here uses neither the tilt nor its interval estimate. Instead it uses a right-tail lower bound as well as a left-tail one. Weak convergence alone would not justify (7).

The earlier cubic witness is consistent with (10). The random coefficient $E$ has order $n^{-4/3}$, which explains why the earlier lower bound for $D$ does not extend to an arbitrary translation. The size of $H$ gives the obstruction for the larger class. The estimates concern the exact exhaustive law before deflation for real Gaussian white data at fixed total energy. They give no finite-sample ranking of corrections, no sharp lower bound for general affine fits and no error estimate for replacing $F$ by its limit.

[Sign-flip parallel analysis](https://arxiv.org/abs/2012.02985) and [sampling without replacement](https://arxiv.org/abs/2301.11718) motivate the comparison. [Ma](https://arxiv.org/abs/1203.0839), [Nadler](https://doi.org/10.1016/j.jmva.2010.10.005) and [Bornemann](https://arxiv.org/abs/2403.07628) study finite-size distributional approximations. The optimization here holds the exact finite law fixed and varies only its location after observing the magnitudes. The scope of previous results on that conditional question still requires checking.
