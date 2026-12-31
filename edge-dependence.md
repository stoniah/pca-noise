# Maximal correlation at the randomized PCA edge

**Literature comparison and candidate hand proof · 31 December 2026**

[Sign-flip experiment](edge-signs.md#1-two-experiments) · [Permutation experiment](edge-permutation.md#1-models-score-and-statement) · [Exact two-column checks](check_edge_dependence.py) · [Finite diagnostics](edge_dependence_test.py)

What is the strongest possible correlation between a function of the largest eigenvalue and a function of everything kept by the randomization? A threshold test gives a lower bound. Optimizing over **all square-integrable functions**, including ones supported on very rare events, is a different question. The candidate answer below involves the location Fisher information of the real Tracy–Widom law. Its strongest predictor on the data side is the same one as for the whole CDF.

There is a sharp distinction between measures of dependence. The proposed maximal correlation tends to zero, while the joint law of the largest root and the retained information has total variation distance **one** from independence for every finite size. There is no joint likelihood ratio to expand.

## 1. Model and proposed result

Take $p$ independent uniform unit columns $U_j$ in dimension $n$ and $g=p/n\to\gamma\in(0,\infty)$. Let $\mathcal O$ be the information in the list of individual column orbits, with the column labels retained. Use one of the following experiments.

* For signs use coordinate flips in $\mathbb R^n$. The retained data are the entry magnitudes.
* For centered permutations realize the sphere in the zero-sum subspace of $\mathbb R^{n+1}$ and keep the sorted entries of each column.
* For signed permutations in $\mathbb R^n$ keep the sorted magnitudes of each column.

Under the null, conditioning on $\mathcal O$ amounts to averaging over independent uniform transformations. Centering in the permutation experiment takes place before normalization. The sign-only experiment does not include centering.

Write $C=U^\top U$, $\lambda=\lambda_{\max}(C)$,
$$
 b_g=(1+\sqrt g)^2,\quad \sigma_g=b_g^{2/3}g^{-1/6},\quad
 h=\sigma_g n^{-2/3},\quad X=(\lambda-b_g)/h,\qquad
 b=b_\gamma,\quad \sigma=\sigma_\gamma .
$$
Let $f$ be the real Tracy–Widom density. Define the location score, its information and its centered finite-sample evaluation by
$$
 q(x)=-f'(x)/f(x),\qquad I=\int q^2 f,\qquad q_n=q(X)-\mathbb E q(X).
$$

For each row take the centered unit-variance variable $V_n$ indicated below. With $N=\binom p2$, the [sign score](edge-signs.md#1-two-experiments) is
$$
 V_n=\frac{n+2}{2\sqrt{(n-1)N}}
 \sum_{j<k}\left(n\sum_i U_{ij}^2 U_{ik}^2-1\right).
$$
For either [permutation score](edge-permutation.md#1-models-score-and-statement), standardize each $\sum_i U_{ij}^4$ by its own fresh mean and standard deviation to get $Z_j$, then set $V_n=N^{-1/2}\sum_{j<k} Z_j Z_k$. In the table $G$ is standard normal.

| Experiment | $a$ | $d$ | Limit $V$ of $V_n$ |
| --- | ---: | ---: | --- |
| Signs | $5/6$ | $2\sqrt{2}\,b/(\sigma\sqrt\gamma)$ | $G$ |
| Either permutation model | $10/3$ | $24\sqrt{2}\, b/(\sigma\gamma^{3/2})$ | $(G^2-1)/\sqrt{2}$ |

**Operator claim.** Define $T_n u=\mathbb E[u(X)\mid\mathcal O]-\mathbb E u(X)$. Then
$$
 \sup_{\mathbb E u(X)^2\le1}
 \left\| n^a T_n u-d\,V_n\,\mathbb E[u(X)q_n]\right\|_2\ \longrightarrow\ 0 .
 \tag{1}
$$
The supremum is over deterministic Borel functions, allowed to depend on $n$. As a consequence, writing $\rho$ for Hirschfeld–Gebelein–Rényi maximal correlation,
$$
 n^a\rho(X,\mathcal O)\longrightarrow d\sqrt I,\qquad
 n^{2a}\rho(X,X')\longrightarrow d^2 I ,
 \tag{2}
$$
where $X'$ is an independent randomization **conditional on the same orbits**. The location score of the observed top root paired with $V_n$ asymptotically attains the first supremum. The proof does not assume compactness of the conditional expectation operator. Section 6 rules it out.

## 2. Which parts have precedents?

* **Parallel analysis.** [Hong, Sheng and Dobriban, Proposition 3.2 and Theorem 3.5](https://arxiv.org/pdf/2012.02985#page=6) address null error and component selection. Their symmetry condition admits heterogeneous independent entries. Here the exact orbit reduction comes from uniform directions, with dependent coordinates after normalization. [Hu, Wang, Zhang and Zhou, §3 and Corollary 3.1](https://arxiv.org/pdf/2301.11718#page=8) explicitly define a permutation law given the data and obtain a Tracy–Widom limit. Thus conditioning the largest-root law on the observed population already has a precedent. The quantity in (1) concerns how much this conditional expectation changes over fresh populations. Their [Theorems 2.3 and 2.6](https://arxiv.org/pdf/2301.11718#page=4) sandwich threshold probabilities with inverse-power allowances both in the threshold and in probability, for broader populations. Such allowances give no estimate for a general unit test supported on a union of arbitrarily many intervals. Centering by the exact marginal matters at these scales. The [FlipPA](https://github.com/dahong67/FlipPA.jl) and [PA](https://github.com/dobriban/PA) repositories are implementation references for the parent procedures.
* **Related randomizations.** [Yi-Hui Zhou, §2 and the cyclic shift argument](https://onlinelibrary.wiley.com/doi/full/10.1002/sta4.257) discusses largest-eigenvalue calibration with transformations designed to preserve local structure. [Xia and Zhou](https://doi.org/10.1177/00131644241268073) study sampling variability of the suggested number of factors. These methods answer calibration and rank-selection questions for different sampling schemes.
* **Maximal correlation.** The conditional expectation norm in [Klartag and Ordentlich (7)–(9)](https://arxiv.org/pdf/2406.03427#page=3) and the adjoint pair in [Johnson (6)–(8)](https://arxiv.org/pdf/1905.11913#page=4) are classical. Johnson studies sums and connects the spectrum of the operator with Fisher information. Here the score arises from shifting a single extreme root, with an operator that is noncompact even after constants are removed. [Chang and Chen, Theorem 1.2](https://arxiv.org/pdf/2512.15135#page=2) give an exact maximal correlation for minima of overlapping samples. Their result also applies to maxima by negation. Two replicas here share all the orbits and have no corresponding fraction of independent observations in common.
* **Harmonic averaging and noise sensitivity.** [Klartag, Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8) already gives the one-sphere sign multiplier used in §6 below. [Zhu and Kunisky](https://arxiv.org/abs/2602.15994) study eigenvector changes under resampling and Ornstein–Uhlenbeck dynamics. [Bao et al.](https://arxiv.org/abs/2503.06549) study edge decorrelation under deletion of rows and columns in the Wigner minor process. Here resampling preserves each column orbit.
* **Trace and extreme-root independence.** [Banerjee](https://arxiv.org/abs/2210.07878) studies analytic linear statistics and the edge point process in the Wigner model. [Zhang, Zheng, Pan and Zhong](https://arxiv.org/abs/2009.11010) treat spiked sample eigenvalues and linear statistics. The input needed here is a first vanishing term for a normalized unspiked matrix, in a norm testing the extreme root by arbitrary functions. It is recorded in (7).
* **Strong mixing and singularity.** The distinction between maximal correlation and absolute regularity is classical. See [Bradley, §§1–2 and the examples cited on p. 8](https://arxiv.org/pdf/math/0511078#page=8). Below we work with pairs of sigma fields at a single size. There is no stationarity assumption.

The question left by these comparisons is the **uniform upper bound** in (1). Weak convergence, a comparison on all CDF thresholds and the first-order covariance against smooth tests each leave room for a different maximizing sequence. The proof below uses a local second-moment bound to handle that gap. The searches do not establish priority.

**A counterexample to a shortcut.** Let $U$ be uniform on $[0,1)$ and retain the fractional part of $kU$ for an integer $k\ge2$. Given the retained value, $U$ has one equiprobable atom in each of $k$ equal cells. Its conditional CDF is within $1/k$ of the fresh CDF uniformly, yet maximal correlation is one since the retained value can be read off from $U$. This is itself a finite orbit average under rotations by multiples of $1/k$.

## 3. A change of variables for arbitrary tests

An [independent audit](dependence-audit.md) gives another route to (7) for arbitrary tests, with a single positive smoothing kernel and an integration by parts calculation in the Gaussian entries. It also checks the scope of the score comparison and gives [finite counterchecks](dependence-audit.md#8-attempts-to-break-the-calculation).

Couple the directions by normalizing the columns of an $n\times p$ standard Gaussian matrix $G_0$. Write $W=G_0^\top G_0/n$, $y_1$ for its largest root and $Y=(y_1-b_g)/h$. In the centered model we work in isometric coordinates only for this coupling. Let $F_j$ denote the centered monic Chebyshev traces from [the sphere generator (4)](trace-generator.md#2-a-calculation-on-the-product-of-spheres). Put $s_n=\operatorname{sd}(\operatorname{tr}C^2)$ and $S=F_2/s_n$.

Take $\epsilon=1/10000$, $r=n^{-1/400}$ and $\delta=n^{-1/32}$. Use an even signed kernel $K$ of integral one supported on $[-1,1]$, twice continuously differentiable and with moments one through fifteen zero. One choice is $(1-t^2)_+^4$ times an even polynomial of degree fourteen. The moment matrix is positive definite by integration of squares. Put $K_\delta(t)=K(t/\delta)/\delta$.

For $\mathbb E u(X)^2\le1$ first clip $u$ at $\pm n^4$ and denote the result by $v$. In a pairing against any $H$ with bounded fourth moment the cost is at most
$$
 \|H\|_4\|u(X)\|_2\,\Pr(|u(X)|>n^4)^{1/4}=O(n^{-2}).
$$
We can choose any Borel version and clip it everywhere. Set $\psi=K_\delta*v$. We claim that for $H=1,F_2,F_4,S^2-1$,
$$
 \left|\mathbb E H\{v(X)-\psi(X)\}\right|=O(n^{-2/5}),\qquad
 \left\|\sup_{z\in[X,Y]}|\psi^{(k)}(z)|\right\|_2\le C\delta^{-k}
 \quad (0\le k\le2).
 \tag{3}
$$
Here $[X,Y]$ denotes the segment in either order. These are uniform bounds over the **entire** unit ball, including functions changing on scales below any inverse polynomial.

**Inputs from the finite change of variables.** Use the [straight path and its likelihood ratio](edge-averaging.md#3-speed-along-a-straight-path) with $r$ in place of its $\rho$. It translates the positive Gaussian roots within $n^{-2/3+\epsilon}$ of $b_g$ at speed $h$ and tapers smoothly to zero by twice that distance, with the original velocity frozen. The orthogonal frame is fixed. Write $X_t,H_t$ for transformed values and $J_t$ for the density times Jacobian ratio. On a common good set $B$ of probability $1-O_L(n^{-L})$ for all fixed $L$,
$$
 |X-Y|\le C n^{-1/3+14\epsilon},\quad
 d X_t/dt=1+O(n^{-3/5})\ \text{a.e.},\quad
 c\le J_t\le C\qquad (|t|\le2r).
 \tag{4}
$$
The path is absolutely continuous. The [likelihood estimates and inverse image check](edge-averaging.md#4-likelihood-ratio-and-the-exceptional-set) give $|\partial_t^k(H_t J_t)|\le C_k n^{2\epsilon} r^{-k}$ for $0\le k\le16$. For the square use the product rule and $s_n\to2\gamma$. Every image of $B^c$ lies outside a tighter good set, still with superpolynomially small exception. This last assertion is needed for transferring polynomially bounded integrands back by the exact change of variables. These inputs rely on the [Gaussian spectral counts](edge-transport.md#2-coupling-and-spectral-counts) using [Bloemendal et al., Theorem 2.4](https://arxiv.org/pdf/1308.5729#page=6) and the Haar frame bounds. No derivatives of eigenvectors are taken.

**The local second moment.** For $w=\delta$ or $r$,
$$
 \mathbb E\,1_B\,\frac1w\int_{|z|\le 3w/2}|v(X+z)|^2\,dz\le C.
 \tag{5}
$$
On $B$ put $z=X_t-X$. The image of $[-2w,2w]$ covers the required interval and the derivative is bounded by two. Insert $J_t$ at bounded cost and drop $1_B$ by positivity. For each fixed $t$, $\mathbb E J_t |v(X_t)|^2=\mathbb E |v(X)|^2\le1$. This proves (5). Since $|X-Y|=o(\delta)$ on $B$, Cauchy–Schwarz in the convolution and (5) at width $\delta$ prove the second bound of (3). On $B^c$ use the deterministic polynomial bound from clipping.

**Averaging before smoothing.** Take a smooth probability density $\omega$ supported inside $(-1,1)$. By exact change of variables the first difference in (3) before absolute values is
$$
 \mathbb E\int A(t)(v-\psi)(X_t)\,dt,\qquad
 A(t)=r^{-1}\omega(t/r)H_tJ_t .
$$
Drop $B^c$ using the inverse image check. Change variables to $z=X_t-X$ on $B$. The resulting weight $A(t(z))t'(z)$ differs from $A(z)$ by at most $C n^{2\epsilon-3/5}/r$, by (4) and $|t(z)-z|\lesssim r n^{-3/5}$. Extend the weights by zero, with both supports strictly within $|z|\le r$ for large $n$. The error in expectation is $O(n^{2\epsilon-3/5})$ by (5) at width $r$, also for $\psi$ by convolution with $|K_\delta|$. Now move the convolution onto $A$ by Fubini. Taylor expansion with the vanishing moments gives
$$
 \|A-K_\delta*A\|_\infty\le C n^{2\epsilon} r^{-1}(\delta/r)^{16}.
$$
The support is within $3r/2$. Apply (5) once more. Since $16(1/32-1/400)=0.46$, this proves (3). The key point is that only the weight is differentiated. A bound on the test by the clipping level alone would lose the rate.

## 4. Identifying the dual limit

For the clipped tests and smoothing in (3) we have, uniformly,
$$
 \mathbb E\psi'(Y)=\mathbb E[u(X)q_n]+o(1).
 \tag{6}
$$
This step transfers the derivative to the **Gaussian** law, where we have two-sided tail estimates. It makes no assumption of Fisher information convergence for the finite correlation density.

Here are details on the score bounds used in the transfer. With $f_W$ the density of $Y$, write $q_W=-f_W'/f_W$ on the interior of its support. Use the [secant argument and Laguerre bounds](edge-transport.md#5-derivative-on-the-broader-scale). The density of $2\sqrt{b_g}(\sqrt{y_1}-\sqrt{b_g})/h$ is log-concave, by the joint singular-value density and marginalization. It converges locally uniformly to $f$ by log-concavity and the [Gaussian limit](https://arxiv.org/pdf/math/0607331#page=5). For log-concavity of the limit see also [Baslingker, Krishnapur and Madiman, Corollary 5](https://arxiv.org/pdf/2412.15116#page=11). Secants of the logarithms then give convergence of the log derivatives locally in essential supremum because the limiting density is positive and smooth.

At distance $t$ in either tail, through any fixed multiple of $\log n$, the probability beyond that point lies between $e^{-C t^\beta}$ and $C e^{-c t^\beta}$ for sufficiently large fixed $t$, with $\beta=3$ on the left and $3/2$ on the right. See [the Gaussian inputs](edge-balls.md#1-statement) and [the lower right-tail bound, Theorem 1.3(ii)](https://arxiv.org/pdf/2405.12215#page=5). For the singular-value coordinate the threshold changes by $O(ht^2)$. Outward monotonicity and the interval from $t$ to a large constant times $t$ give a density lower bound $e^{-C' t^\beta}$. Outward unit secants now bound the log derivatives by $C(1+t)^3$. Changing back to $Y$ has Jacobian $1+O(h\log n)$ and second derivative $O(h)$ there. Thus $q_W\to q$ locally in essential supremum, with $|q_W(x)|\le C(1+|x|)^3$ through $2\log n$. The resulting bound on $q$ holds on the whole line by taking limits at fixed $x$. In particular $0<I<\infty$ and $\mathbb E q(X)\to0$, $\|q_n\|_2^2\to I$. Indeed $X$ inherits convergence and all fixed moment bounds from (4) and the tail estimates, using $\lambda\le p$ on the exceptional set.

To prove (6), insert a smooth cutoff equal to one on $[-\log n,\log n]$ and zero beyond $2\log n$ in the derivative expectation, with derivative bounded by two. The missed term and the derivative of the cutoff after integration by parts cost less than every inverse polynomial by the Gaussian tails and clipping. The remaining pairing is with $q_W$ times the cutoff. Approximate this weight in $L^2(Y)$ by a fixed smooth compactly supported truncation $q_A$ equal to $q$ on $[-A,A]$ and bounded in absolute value by $|q|$. The error goes to zero as $n\to\infty$ and then $A\to\infty$, by the local convergence and polynomial bounds. Use (3) to pair this error with $\psi(Y)$.

For fixed $A$, replacing $Y$ by $X$ in $\mathbb E[q_A(Y)\psi(Y)]$ costs $O_A(n^{-1/3+14\epsilon}\delta^{-1})+o(1)$ by (3)–(4) and clipping. Commute multiplication by $q_A$ through convolution at cost $O_A(\delta)$ in first norm, by (5) and the Lipschitz bound. Apply the first half of (3) with $H=1$ to the product $q_A v$ after rescaling by a fixed constant. Undo clipping and send $A$ to infinity. Centering costs $o(1)$ by $\mathbb E q(X)\to0$. This proves (6).

**Signed traces.** The conclusion needed for the two randomizations is
$$
\begin{aligned}
 \mathbb E[F_j u(X)]&=\frac{2j b_g g^{(j-1)/2}}{nh}
                \mathbb E[u(X)q_n]+o(n^{-1/3})\qquad (j=2,4),\\
 \mathbb E[(S^2-1)u(X)]&=o(n^{-1/3}).
\end{aligned}
\tag{7}
$$
All errors are uniform in the same unit ball. Write $L=-\Delta/(2n)$ on the product of spheres, $\Gamma(H,K)=\langle\nabla H,\nabla K\rangle/(2n)$ and $\partial H=\langle\nabla H,\nabla\lambda\rangle$. By [the trace identities](trace-generator.md#2-a-calculation-on-the-product-of-spheres),
$$
 L F_j=j F_j+O_{L^2}(n^{-1}),\quad
 \partial F_j=4 j^2 b_g g^{(j-1)/2}+O_{L^2}(n^{-1/2+\epsilon}).
$$
For the second formula see [the diagonal and gradient calculation](edge-permutation.md#3-which-of-the-two-terms-reaches-the-edge). In particular $P'_j$ for the monic Chebyshev polynomial has zero average against the shifted semicircle, and value $j^2 g^{(j-1)/2}$ at $b_g$. The weak derivative is sufficient at ties. Replace $u(X)$ by $\psi(X)$ using (3). Integration by parts gives
$$
 j\mathbb E[F_j\psi(X)]
 =\frac{1}{2nh}\mathbb E[\partial F_j\,\psi'(X)]+O(n^{-1}).
$$
The cost of replacing $\partial F_j$ by its constant in the expectation is $O(n^{-1/2+\epsilon}\delta^{-1})$. Replacing $\psi'(X)$ by $\psi'(Y)$ costs $O(n^{-1/3+14\epsilon}\delta^{-2})+o(1)$ there. Both are $o(1)$. Now use (6).

For the second line of (7), $L S=2S$ exactly and $\Gamma(S,S)=2+O_{L^2}(n^{-1})$ by the trace identity and $s_n^2=4g^2+O(n^{-1})$. The exact product rule gives
$$
 \mathbb E[(S^2-1)\psi(X)]
 =\mathbb E[(\Gamma(S,S)/2-1)\psi(X)]
 +\frac{\mathbb E[S\,\partial S\,\psi'(X)]}{4nh}.
$$
Replacing $\partial S$ by its leading constant inside the last expectation costs $O(n^{-1/2+\epsilon}\delta^{-1})$ there, using the fourth moment of $S$ and the high-probability gradient bound with polynomial control off the good set. A second integration by parts gives $\mathbb E[S\psi'(X)]=\mathbb E[\partial S\,\psi''(X)]/(4nh)=O(n^{-1/3}\delta^{-2})$. This removes the potential contribution of the square at order $n^{-1/3}$ without a pointwise density expansion.

## 5. Projection, maximal correlation and event tests

For signs the [multicolumn remainder](orbit-proof.md#3-a-bound-for-three-active-columns) and exchangeability give
$$
 T_n u=\sqrt{\frac{2}{n+2}}\,V_n\,\mathbb E[S u(X)]+O_{L^2}(n^{-1}).
$$
For permutations use [the spectral projection (4)](edge-permutation.md#2-a-sharp-bound-for-spectral-statistics) and the [four-slot replacements](orbit-flow.md#4-checking-the-four-slot-basis) in second norm. For $D_4=\binom{n+3}{4}-\binom{n+1}{2}$,
$$
 T_n u=\frac{V_n}{n\sqrt{D_4}}\left(
 \frac{\sqrt3}{g}\mathbb E[(S^2-1)u(X)]
 +\frac{\sqrt3}{2g^3}\mathbb E[F_4 u(X)]\right)
 +O_{L^2}(n^{-7/2}).
$$
These are bounds for any unit test. The cumulative process estimates alone would not justify their use here. Substituting (7), $s_n\to2\gamma$ and $D_4\sim n^4/24$ proves (1).

The norm of $T_n$ is $\rho(X,\mathcal O)$, by optimizing the data-side test after fixing $u$. Its leading term in (1) has norm $d\|q_n\|_2$. Conditional independence of $X,X'$ represents the replica covariance by $T_n^* T_n$, of norm exactly $\|T_n\|^2$. The results in (2) follow without a compactness argument. The optimal squared correlation if one requires the test of $X$ to be linear, relative to the unrestricted optimum, tends to
$$
 \frac1{I\operatorname{Var}(\mathrm{TW}_1)}<1.
$$
Indeed $\int x q(x) f(x)\,dx=1$, and equality in Cauchy–Schwarz would force an affine log derivative and a Gaussian law. The two tails exclude this.

**An independent check of attainability.** For any fixed smooth compactly supported test $u$, direct spherical integration by parts without changing variables gives the first line of (7) with $\mathbb E[u(X)q_n]$ replaced by $\int u' f$. The second line follows by the same two integrations with bounded derivatives. Pairing with $V_n$ thus gives $n^a\mathbb E[V_n u(X)]\to d\int u'f$. Optimizing over fixed smooth approximations of $q$ gives the lower bound in (2) independently of the rare-event estimate (5).

Let $\alpha(A,B)$ denote the supremum of absolute covariances of event indicators from the two sigma fields. Write $m=\|f\|_\infty$. Then
$$
 n^a\alpha(X,\mathcal O)\longrightarrow \tfrac d2\,m\,\mathbb E|V|,\qquad
 n^{2a}\alpha(X,X')\longrightarrow d^2 m^2 .
 \tag{8}
$$
For centered $H$, the supremum of $|\mathbb E[H1_E]|$ over events measurable with respect to $H$ is $\mathbb E|H|/2$. Apply this to $q_n,V_n$ and (1), and to $q_n$ twice for $T_n^*T_n$. The second moments ensure uniform integrability of the absolute values, using the [sign](orbit-cdf.md#2-forms-of-the-leading-fluctuations) and [permutation](edge-permutation.md#4-checking-the-constant-and-the-limiting-law) limits. Since $f$ is unimodal, $\int |q|f=2m$. In particular a threshold at a mode and the event $V_n>0$ already attain the first limit up to the sign of the covariance. Allowing disconnected or shrinking events cannot improve its leading constant. This conclusion is about optimizing over **events**. The unrestricted correlation in (2) instead uses the whole location score.

## 6. Failure of compactness and the exact two-column case

At fixed $n,p\ge2$ write $K_0$ for the column group as orthogonal maps on the $n$-dimensional space, and put $M=|K_0|/|K_0\cap\{I,-I\}|$. The top-root marginal is [nonatomic](edge-pairs.md#1-integration-by-parts). Given the orbits it is supported on a finite set. The joint law of $(X,\mathcal O)$ is concentrated on the measurable relation that $X$ is one of those values, which has probability zero under the product law. In particular absolute regularity distance $\beta(X,\mathcal O)$ in the convention $\sup_E|P(E)-Q(E)|$ is one.

Relative to the original columns, all the transformations of a replica agree up to scalar signs with probability $w=M^{1-p}$. On this event the two top roots agree. Thus the joint law of $(X,X')$ has a diagonal component of mass at least $w$, even though both marginals are continuous. In both comparisons the joint chi-square divergence from independence is infinite. This poses no obstruction to the operator estimate (1).

In fact for a Borel set of probability $t\in(0,1)$ let $u$ be its centered indicator divided by $\sqrt{t(1-t)}$. Then
$$
 \|T_n u\|_2^2=\mathbb E[u(X)u(X')]\ge \frac{w-t}{1-t}.
$$
Along sets with $t\downarrow0$, these normalized tests converge weakly to zero by absolute continuity of the integral of each fixed square-integrable test squared. Consequently the distance of $T_n$ from the compact operators is at least $\sqrt w$. At comparable dimensions this lower bound decays faster than any power of $n$. An argument based on a globally square-integrable joint density would fail before reaching that regime.

**Exactly two columns.** Here the top root determines $|U_1^\top U_2|$ and conversely. The even zonal harmonics of positive degree form a complete orthogonal basis after centering, since polynomials in the squared cosine are dense. By [the addition formula and the invariant count](orbit-proof.md#1-one-column-bounds-every-interaction), $T_n^* T_n$ is diagonal in this basis with entries
$$
 \lambda_l=\frac{a_l}{\binom{n+l-1}{l}-\binom{n+l-3}{l-2}},\qquad l=2,4,\ldots.
$$
Indeed the projection preserves both degrees and its squared norm on a unit pair is the invariant fraction. For fixed $n\ge3$ these entries tend to $1/M$ as $l\to\infty$ through even integers. For signs the multiplicity series is $(1-t^2)^{-(n-1)}$. For centered permutations it is $\prod_{j=3}^{n+1}(1-t^j)^{-1}$ and for signed permutations $\prod_{j=2}^n(1-t^{2j})^{-1}$. In the centered case the sole pole of order $n-1$ is at one, with leading multiplier $2/(n+1)!$ in powers of $(1-t)^{-1}$. In the other two cases both $1$ and $-1$ contribute, with multiplier $2^{1-n}$ for signs and $2^{1-n}/n!$ for signed permutations at each. Compare coefficients with $2l^{n-2}/(n-2)!$ in the denominator. The positive limiting diagonal entries give distance exactly $1/\sqrt M$ for $T_n$ by truncating the basis. This is a fixed-dimension check of the obstruction. The proportional-dimension formula (2) does not apply here.

## 7. Exact and numerical checks

Run `python -B check_edge_dependence.py` for the [rational check](check_edge_dependence.py). With two columns one can calculate the cross moments of the two squared cosines without projecting harmonics. For a relative group element $k$, put $H=(k+k^\top)/2$ and $c=U_1^\top H U_1$. Conditional on $k,U_1$, the two cosines are projections of $U_2$ on axes of inner product $c$. Gaussian pairings compute their mixed moments, dividing at total degree $2j$ by $n(n+2)\cdots(n+2j-2)$. Moments of $c$ follow by extracting coefficients of $\det(I-2tH)^{-1/2}$ and removing the same radial moments. The code counts signed cycles and removes the constant direction for centered permutations. It then orthogonalizes the even powers using only the fresh moments.

For dimensions three through six and all three groups, **588 entries** through degree twelve agreed with the diagonal formula, including the zero entries. The independent kernel check in (3) gives first omitted moment $-1/498945$ at degree sixteen.

Run the optional [numerical diagnostic](edge_dependence_test.py) with NumPy, SciPy and mpmath.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B edge_dependence_test.py
```

Gauss–Legendre integration of the [Airy determinant derivatives](exterior_test.py) on $[-7,9]$ with 110 outer and 64 inner nodes gave $I\approx0.64850899$. On $[-7.8,11]$ with 150 and 88 nodes it gave $0.64850927$, variance $1.60778103$ and $\int x q f\approx0.9999999993$. These give a linear squared efficiency of about $95.91\%$. Grid agreement and the integration by parts identity are diagnostics. There is no certified numerical error bound.

For signs, the exact identity $\mathbb E[V_n\mid X]=\sqrt{2/(n+2)}\,\mathbb E[S\mid X]$ follows by pairing with the degree-two projection. It lets us estimate the correlation with $V_n$ by replacing that variable in the numerator with a scaled $S$, keeping the target variance one. Indeed the normalized pair sum $S$ projects to $\sqrt{2/(n+2)}\,V_n$, and all other harmonic blocks stay orthogonal to $V_n$. The table shows $n^{5/6}$ times two such correlations at $p=n/2$, plus the direct evaluation of the second using $V_n$. The final column subtracts the linear estimate from the score estimate on the same samples. Parentheses are estimated standard errors from the empirical influence functions, using their paired differences for the final column. The score was interpolated and evaluated after clipping $X$ to $[-7,9]$. No simulated value needed clipping.

| $n$ | Samples | Linear test | Location score | Direct score check | Paired gain |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 60,000 | 2.877 (.012) | 2.850 (.012) | 2.849 (.042) | −.0263 (.0009) |
| 32 | 50,000 | 3.331 (.017) | 3.320 (.017) | 3.363 (.081) | −.0116 (.0018) |
| 64 | 30,000 | 3.588 (.029) | 3.596 (.029) | 3.318 (.186) | .0074 (.0040) |
| 128 | 12,000 | 3.646 (.060) | 3.682 (.059) | 3.842 (.512) | .0359 (.0096) |
| Asymptotic prediction for unclipped tests | | 4.014 | 4.099 | 4.099 | .0847 |

Even at 128 rows the score estimate is about 10% below its proposed limit. At 16 and 32 rows the linear test beats the proposed limiting score, with paired differences several estimated standard errors from zero. The simulations evaluate two witnesses and cannot determine the supremum. The exact two-column calculation concerns a different regime. The delicate points for a further audit are the two widths in (5), the image of the exceptional set in (4), the score transfer in (6) and the uniform spectral projection used for permutations. There is no claim here for raw Gaussian column lengths, heterogeneous noise, an adaptive choice of the test after seeing the orbits, or finite Monte Carlo calibration.
