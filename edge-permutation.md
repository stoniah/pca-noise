# The first permutation fluctuation at the correlation edge

**Hand proof · 30 December 2026**

[Three-column rotation proof](orbit-flow.md) · [General orbit theorem](orbits.md) · [Earlier upper bound](edge-triangle.md) · [Calculator](edge_permutation.py) · [Checks](check_edge_permutation.py) · [Stress test](simulate_edge_permutation.py)

For independent uniform centered unit columns at comparable dimensions, the exhaustive permutation CDF fluctuates on the scale $n^{-10/3}$ around the exact fresh-direction CDF. Its leading displacement is proportional to a centered chi-square variable. The statistic driving it is a sum of products of two column kurtosis deviations.

There are three scales here. For arbitrary column-even Gram statistics the worst permutation order is $n^{-2}$. Restricting to spectral statistics with equal column lengths improves the sharp worst case to $n^{-3}$. Taking the largest eigenvalue gains another factor $n^{-1/3}$.

## 1. Models, score and statement

Use either of these models, with $p/n=\gamma_n\to\gamma\in(0,\infty)$.

* **Centered permutations.** Independently sample unit columns in the sum-zero subspace of $\mathbb R^{n+1}$ with uniform directions there. Average all permutations independently within each column. This includes iid real Gaussian data after column centering and normalization.
* **Signed permutations.** Use independent uniform columns in $\mathbb R^n$ and average independent coordinate permutations and independent coordinate signs in each column. Sign flips alone have a [different limit](edge-triangle.md).

Thus $n$ always denotes the dimension of the column space before restricting to its unit sphere. Denote the number of ambient rows by $m$. Let $P$ denote the exhaustive conditional average in the chosen model, $U$ the matrix of columns, $C=U^\top U$ and
$$
\lambda=\lambda_{\max}(C),\quad X=(\lambda-b_n)/h,\quad
b_n=(1+\sqrt{\gamma_n})^2,\quad h=\sigma_n n^{-2/3},\quad
\sigma_n=b_n^{2/3}\gamma_n^{-1/6}.
$$
Write $b,\sigma$ for the limits, $F$ for the fresh CDF of $X$, $F^*(x)=P1_{\{X\le x\}}$, and $f_1$ for the real Tracy–Widom density. All second norms are over the original data. Define
$$
\begin{aligned}
N&=\binom p2,\qquad d_4=\binom{n+3}4-\binom{n+1}2,\\
Z_j&=\frac{\sum_{i=1}^m U_{ij}^4-3n/(m(n+2))}{s},\\
s^2&=\frac{24(n-1)}{(n+2)^2(n+4)(n+6)}
\begin{cases}(n-2)/(n+1),&m=n+1,\\1,&m=n,\end{cases}\\
V&=\frac{1}{\sqrt N}\sum_{j<k} Z_j Z_k,\qquad
D=\frac{4\sqrt3\,b_n}{\sigma_n\gamma_n^{3/2}n^{4/3}\sqrt{d_4}}\,V.
\end{aligned}
\tag{1}
$$
In the centered case the coordinates used in $Z_j$ are the original $n+1$ entries. Only the Gram law and the analytic calculations may be transported by an arbitrary isometry to $\mathbb R^n$.

**Theorem.** For the whole CDF,
$$
\begin{aligned}
\left\|\sup_x|F^*(x)-F(x)+D f_1(x)|\right\|_2&=o(n^{-10/3}),\\
\left\|\sup_x|F^*(x)-F(x-D)|\right\|_2&=o(n^{-10/3}),\\
n^{10/3}D&\ \Rightarrow\ \frac{24 b}{\sigma\gamma^{3/2}}(G^2-1),\qquad G\sim N(0,1).
\end{aligned}
\tag{2}
$$
In particular the root mean square supremum distance times $n^{10/3}$ converges to $24\sqrt2\, b\|f_1\|_\infty/(\sigma\gamma^{3/2})$. The expected supremum has the same order, with $\sqrt2$ replaced by $\mathbb E|G^2-1|$. For any fixed $0<\delta<1/2$ the generalized inverse CDFs in **eigenvalue units** satisfy
$$
\sup_{\delta\le u\le1-\delta}|q^*(u)-q(u)-hD|=o_{\mathbb P}(n^{-4}).
\tag{3}
$$
The fresh reference in (2) is exact in finite dimensions. This is a fluctuation due to conditioning on the column orbits, with no bound here on the error of using Tracy–Widom in place of $F$. No Monte Carlo randomizations are included. The rate assumes equal lengths. The most direct use of (1) is to characterize a very small effect. See Section 5 before considering it as a numerical correction. The [next-order calculation](permutation-curvature.md) sharpens the second line of (2) to exact order $n^{-11/3}$ and gives a lower bound for every translation.

## 2. A sharp bound for spectral statistics

Let $\mathcal E$ condition on the spectrum. Use the unit fourth pair sum $Q$, quadratic score $S$, repeated pair $R$, four-cycle $J$ and linear combination $W$ from [the rotation proof](orbit-flow.md#1-statement). Thus
$$
\mathcal E Q=n^{-1}W+O_{L^2}(n^{-3/2}),\qquad
W=\sqrt3 R/\gamma_n+\sqrt3 J/(2\gamma_n^3),\quad
\mathbb E W^2\to12/\gamma^2 .
$$
For every centered square-integrable spectral $f$,
$$
P f=\frac{V}{n\sqrt{d_4}}\mathbb E[Wf]+\mathcal R(f),\qquad
\|\mathcal R(f)\|_2\le C_0 n^{-7/2}\|f\|_2 .
\tag{4}
$$
Consequently the norm of $P$ from centered spectral functions to $L^2$ is asymptotic to $12\sqrt2/(\gamma n^3)$.

A [separate proof](permutation-residual.md) keeps the exact coefficient $\mathbb E[Q f]$ in place of $\mathbb E[W f]/n$. Its sharp worst spectral CDF residual is $n^{-5}$. The coefficient approximation in (4) still needs its own error bound.

**Proof.** Work in product spherical harmonics. The spectral hypothesis implies invariance under column relabeling, column signs and common rotations. By [invariant counting](orbit-proof.md) the lowest positive degree per active slot surviving the orbit average is four and the invariant line there is the normalized fourth moment $Z_j$. Its mean and variance in (1) follow by writing the column as a normalized Gaussian with covariance projector $\Pi$. The diagonal of $\Pi$ is $n/m$. For two Gaussian coordinates of variance $a$ and covariance $c$, the moment of their fourth powers multiplied together is $9a^4+72a^2c^2+24c^4$. Sum over the coordinates, taking off-diagonal covariance $-1/m$ in the centered case and zero otherwise, and divide by $n(n+2)(n+4)(n+6)$. This also verifies $\mathbb E V^2=1$ by independence and centering. The addition formula gives $P Q=V/\sqrt{d_4}$.

Through total degree twelve the only nonconstant surviving blocks are the symmetric sums on $(4,4)$, $(6,6)$ and $(4,4,4)$. A two-slot invariant must have equal degrees by harmonic irreducibility. The common rotation invariant spaces on each fixed set of slots have bounded dimension, by pairing indices. For the latter two types:

* The [rotation identity (6)](orbit-flow.md#3-increasing-the-number-of-active-columns) gives $O(n^{-1/2})$ for the spectral projection norm of each unit symmetric sum. The kernels can be taken symmetric on the active slots because $f$ is symmetric in column labels. Thus the corresponding coefficient in $f$ is $O(n^{-1/2}\|f\|_2)$.
* The orbit projection norm on either invariant block is $O(n^{-3})$ by [the one-slot count and the three-slot estimate](orbit-proof.md#3-a-bound-for-three-active-columns). The latter uses the common random basis for all three fourth harmonics.

The first type has only $Q$, giving the leading term by (1) of the rotation proof. Above total degree twelve the [original estimate](orbit-proof.md#4-extra-decay-above-a-fixed-total-degree) gives norm $O(n^{-7/2})$ and the [separate tail audit](permutation-tail.md) sharpens this part to $O(n^{-4})$. This proves (4). The rank-one part on spectral inputs has norm $\|\mathcal E W\|_2/(n\sqrt{d_4})$. Its numerator tends to $\sqrt{12}/\gamma$ because $W$ is within $O_{L^2}(n^{-1/2})$ of a spectral polynomial. This proves the norm assertion.

**Whole CDF.** For a real spectral statistic $Y$ let $f_x=1_{\{Y\le x\}}-\Pr(Y\le x)$. Then uniformly over these statistics
$$
\left\|\sup_x|\mathcal R(f_x)|\right\|_2=O(n^{-7/2}\log n).
\tag{5}
$$
Indeed, the bounds through degree twelve just proved are uniform in $x$ on a bounded number of fixed basis functions. For the rest use the [probability-scale bracketing proof](orbit-cdf.md#1-uniform-expansion) with cutoff twelve, including the independent uniform tie mark. It sums the higher-degree second norms over $O(\log n)$ dyadic levels, and uses the fourth-norm oscillation of the low-degree terms and monotonicity of the **original** conditional CDF between grid points. With $16\log_2 n$ levels rounded up, both interpolation errors are smaller. Thus (5) includes discrete statistics.

The worst order $n^{-3}$ in root mean square and expected CDF supremum is attained. Use $Y=\mathcal E W$ and threshold zero. This variable is centered with second norm bounded below and fourth norm bounded above by polynomial hypercontractivity and Jensen. Thus $|\mathbb E[W f_0]|=\mathbb E|Y|/2$ is bounded below. The same moment bounds for $V$ and (5) prove the claim.

## 3. Which of the two terms reaches the edge?

Now take $Y=X$. Write $a_L(x)=\mathbb E[L1_{\{X\le x\}}]$ for centered $L$. We need
$$
\sup_x|a_R(x)|=o(n^{-1/3}),\qquad
a_J(x)=-\frac{8 b_n\gamma_n^{3/2}}{nh} f_1(x)+o(n^{-1/3})
\tag{6}
$$
uniformly. The first is [the local fourth moment argument](edge-triangle.md#5-the-repeated-pair-and-local-moments), using $R=S^2-1+O_{L^2}(n^{-1/2})$. Its cancellation requires control of a signed density at the edge. For clarity we give a check of the inputs needed here.

Let $z=U^\top v$ for a unit leading eigenvector $v$ of $A$, $r_i=(C^2)_{ii}$ and $M=\lambda^2-\sum_i r_i z_i^2$. The [weighted pair identity](edge-pairs.md) gives $a_S=-\alpha g$ with $\alpha=2/(nh\,\operatorname{sd}(\operatorname{tr}C^2))\asymp n^{-1/3}$ and $g$ the density weighted by $M$. The profile $g/(2b_n\sqrt{\gamma_n})$ converges uniformly to $f_1$. With failure $O_K(n^{-K})$ for every $K$,
$$
|\lambda-b_n|\le h\log n,\qquad
\max_{i,\,2\le j\le4}|(C^j)_{ii}-m_j|=O(n^{-1/2+\epsilon}),
\tag{7}
$$
where $\epsilon=0.001$, $a=1+\gamma_n$ and
$$
m_2=a,\quad m_3=a^2+\gamma_n,\quad m_4=a^3+3a\gamma_n .
$$
For the diagonal estimates one can work directly with the product of spheres. The individual means equal the mean normalized traces by exchangeability. For $j=2,3$ the formulas follow from pair and triangle moments up to $O(n^{-1})$. For $j=4$ the exact mean times $p$ is
$$
p+\frac{6(p)_2}{n}+\frac{6(p)_3}{n^2}+\frac{(p)_4}{n^3}+
\frac{3(p)_2}{n(n+2)} .
\tag{8}
$$
Expand $(I+(C-I))^4$, separating four distinct columns, three-column walks and alternating pairs. In particular for four distinct columns the expectation of the cyclic product is $n^{-3}$ by successive conditioning. The gradient of $(C^j)_{ii}$ in the data has Frobenius norm at most $2j\|U\|^{2j-1}$, by differentiating $C=U^\top U$ and bounding the $j$ terms. Its squared expectation is bounded by the edge tails in [the Gaussian comparison](edge-balls.md). The sphere Poincaré inequality on each factor and tensorization give variance $O(1/n)$. Fixed-degree moment bounds and a union bound give (7).

Thus $M=2b_n\sqrt{\gamma_n}+O(n^{-1/2+\epsilon})$, and $|\nabla S|^2/(4n)=1+O(n^{-1/2+\epsilon})$ by the explicit gradients. These weaker tolerances suffice for the repeated pair. In brief, testing the spherical eigenfunction $S$ against $S^j/(1+((X-x)/\alpha)^2)$ for $j=1,3$ bounds the local fourth moment of $S$ on intervals of width $\alpha$ by $O(\alpha)$. For any fixed $0<\eta<1$, differences of $a_S$ over a window $\eta\alpha$ are $o(\alpha)$ by the uniform convergence of the density profile. Hence so are the signed masses weighted by $SM$, using (7). By integration by parts with $S$ times an antiderivative, the measure weighted by $SM$ has density $-a_{S^2-|\nabla S|^2/(4n)}/\alpha$. Averaging over that window and bounding the oscillation by $O(\alpha\sqrt\eta)$ gives the first assertion of (6) on sending $\eta\downarrow0$. This proof of the permutation result does not need the earlier moving-basis cubic estimate.

**Four-cycle.** Since every active slot of $J$ has degree two, $-\Delta J=8n J$. Denote $\partial L=\langle\nabla L,\nabla\lambda\rangle$. At a simple largest eigenvalue,
$$
\partial\operatorname{tr} C^j=4j\left(\lambda^j-\sum_i (C^j)_{ii}z_i^2\right),\qquad
\partial C_{ij}=2(2z_i z_j-C_{ij}(z_i^2+z_j^2)).
$$
The simple-eigenvalue expressions are weak derivatives by the Lipschitz and discriminant argument in [the pair calculation](edge-pairs.md#1-integration-by-parts). Use the exact walk expansion [equation (10)](orbit-flow.md#4-checking-the-four-slot-basis), rather than differentiating its second-norm approximation. The derivative of $\sum_i R_i^2$, $R_i=r_i-1-(p-1)/n$, is $O(n^{-1/2+\epsilon})$ on the event in (7). Indeed
$$
\partial r_i=4\{(2\lambda-1-r_i)z_i^2-\sum_{j\ne i}C_{ij}^2 z_j^2\},\qquad
\sum_i|\partial r_i|=O(1)
$$
there, by summing and using $\sum z_i^2=\lambda$. For the fourth powers, also restrict to $\max_{i\ne j}|C_{ij}|\le n^{-1/2+\epsilon}$ by the cosine moments. Summing the absolute derivatives costs $O(p n^{-3/2+3\epsilon})$ by $\|z\|_1^2\le p\lambda$. Coefficient errors of order $1/n$ in the trace reduction are negligible since the trace derivatives are bounded there. Consequently
$$
\begin{aligned}
\partial J
&=\partial\operatorname{tr}P_4(C)+o(1)\\
&=16b_n\{(b_n^3-m_4)-3a(b_n^2-m_3)+(3a^2-2\gamma_n)(b_n-m_2)\}+o(1)\\
&=64b_n\gamma_n^{3/2}+o(1).
\end{aligned}
$$
In the last line the braces reduce to $(b_n-a)^3-2\gamma_n(b_n-a)$. Integration by parts gives $-a_J(x)\,dx=\mathbb E[\partial J\,1_{\{X\in dx\}}]/(8nh)$. Average on $[x,x+n^{-1}]$. By [the interval law](edge-pairs.md#2-a-continuous-weighted-density) the unweighted mass divided by length is $f_1(x)+o(1)$ uniformly, and exceptional events cost less than any inverse power even after division. The change from $a_J(x)$ to its interval average costs $O(n^{-1/2})$ by Cauchy–Schwarz and (8) of the rotation proof. This gives (6) for the **whole CDF**.

## 4. Checking the constant and the limiting law

Combining (1) in the rotation proof with (6) yields
$$
a_Q(x)=-\frac{4\sqrt3\, b_n}{\sigma_n\gamma_n^{3/2}n^{4/3}} f_1(x)+o(n^{-4/3}).
$$
The four-cycle supplies the entire leading term. In particular a bound obtained only by controlling the absolute value of the fourth-pair gradient can miss a further cancellation. Substitution in the harmonic expansion, or (4)–(5) directly, proves the first line of (2) since $n^{-7/2}\log n=o(n^{-10/3})$.

The $Z_j$ are independent centered unit-variance polynomials of bounded fourth and higher fixed moments. Thus
$$
V=\frac{(\sum_j Z_j/\sqrt p)^2-\sum_j Z_j^2/p}{\sqrt{2(1-1/p)}}
\ \Rightarrow\ (G^2-1)/\sqrt2 .
$$
Use $d_4\sim n^4/24$ to obtain (2)'s constant and sign. For the translation itself, uniform convergence of the fresh [unweighted edge density](edge-density.md) and uniform continuity of $f_1$ give
$$
\sup_x|F(x-u)-F(x)+u f_1(x)|
\le |u|(\|F'-f_1\|_\infty+\omega_{f_1}(|u|)).
$$
Substitute $u=D$ using the bounded fourth norms after rescaling. This proves the second line of (2). The same result follows by integrating the weighted density and removing its weight via (7) at the cost of a superpolynomial exceptional probability. The norm conclusions follow from the exact variance of $V$ and uniform integrability. For (3), bracket the generalized inverses by fresh inverses at the shifted probabilities as in [the earlier quantile proof](edge-triangle.md#central-quantiles), using positivity of the fresh density on the central compact range. The error in standardized units is $o_{\mathbb P}(n^{-10/3})$, and multiplication by $h$ gives the result. We assert convergence in probability for these quantiles.

## 5. Exact and numerical stress tests

**Exact check on the whole orbit.** The expected fourth Gram trace changes by exactly
$$
P\operatorname{tr}C^4-\mathbb E\operatorname{tr}C^4
=2\sqrt{Nv_4/d_4}\,V.
\tag{9}
$$
Through degree eight only the fourth pair survives. Apply [the second identity in (11)](orbit-flow.md#5-determining-the-two-coefficients) and $P Q=V/\sqrt{d_4}$. Alternatively, in each walk with a vertex appearing only once the conditional second moment of that column is the isotropic one in its space. Integrate such vertices first. Only the two alternating walks for each pair need fourth permutation moments. For centered columns these moments are familiar from [moment-corrected correlation](https://github.com/cran/mcc/blob/05362164003c3d60ac702fac83243d28860c6eb6/R/getAkmoment.R#L29-L54).

The [rational check](check_edge_permutation.py) fixes the first of three integer columns and enumerates 17,280 relative randomizations across three shapes, with multiplicities. It compares exact averages against (8)–(9), including the centering and the real signed case separately. This check is for a polynomial and does not establish a largest-root asymptotic.

**A warning on sign and size.** The slope of the best linear predictor of $P\lambda$ using $V$ and an intercept, divided by the proposed slope $hD/V$ (the deterministic coefficient), is
$$
\frac{n^2\gamma_n^{3/2}}{4\sqrt3\,b_n}\mathbb E[Q\lambda]
=\frac{n^2\gamma_n^{3/2}}{4\sqrt3\,b_n}
 \frac{\mathbb E[\partial Q]}{8(n+2)}.
\tag{10}
$$
Indeed common rotation applied to $V$ gives $Q/\sqrt{d_4}$, and $-\Delta Q=8(n+2)Q$. This checks the sign and scale without permuting each matrix. This ratio tends to one by the projection (1) of the rotation proof. For the mean, the $J$ contribution follows by averaging its derivative above with no $h$ factor. The repeated-pair contribution uses $\mathbb E[(S^2-1)\lambda]=\mathbb E[(\Gamma-1)\lambda]+\alpha h\mathbb E[SM]$, $\Gamma=|\nabla S|^2/(4n)$. Here $\mathbb E\Gamma=1$, $\|\Gamma-1\|_2=O(n^{-1/2+\epsilon})$, $\operatorname{sd}(\lambda)=O(h)$ and $\mathbb E[SM]=o(1)$. Thus it is $o(n^{-1})$. Replacing $R$ by $S^2-1$ and using the projection remainder cost $O(h n^{-3/2})$ after their respective coefficients in the projection of $Q$, by centering $\lambda$. This argument for the mean avoids integrating a uniform little-oh over a growing support.

The [experiment](simulate_edge_permutation.py) estimates the right side of (10) directly from gradients. A second estimate uses unbiased sample covariance on the same samples. Parentheses are estimated standard errors across independent matrices, using the centered product for the covariance influence function. The dimensions are intrinsic and therefore apply to both models.

| $n,p$ | Matrices | Derivative ratio | Direct minus derivative |
| --- | ---: | ---: | ---: |
| 16, 8 | 96,000 | −.01218 (.00076) | −.00346 (.00420) |
| 32, 16 | 64,000 | .04351 (.00194) | .01103 (.01494) |
| 64, 32 | 32,000 | .17571 (.00480) | −.05333 (.05862) |
| 128, 64 | 16,000 | .36498 (.01020) | −.44238 (.22256) |
| 256, 128 | 4,096 | .56409 (.02835) | .62258 (1.18341) |
| 512, 256 | 1,024 | .74595 (.07815) | 3.46398 (6.24620) |
| 64, 64 | 8,000 | .26328 (.01316) | .32005 (.26751) |
| 32, 64 | 8,000 | .16403 (.01106) | .38885 (.22424) |

The estimated slope at $16\times8$ has **opposite sign** to the asymptotic one, and at $128\times64$ it is still well below half. Direct sample covariance is extremely noisy for larger sizes. The experiment measures one conditional mean coefficient. It cannot certify the CDF rate or a reliable size threshold for use.

**Reproduction.** The first command uses the standard library. The other two require NumPy.

```sh
python3 -B check_edge_permutation.py
python3 -B -c "from check_edge_permutation import numerical; numerical()"
python3 -B simulate_edge_permutation.py
```

The [calculator](edge_permutation.py) returns $hD$ in eigenvalue units with `shift(data)`. By default it centers and normalizes every column. Use `centered=False` only for the uncentered signed-permutation model. The same choice in `trace4_change` gives (9). The calculator gives no randomization p-value.

## 6. Scope and prior work

The [maximal correlation comparison](edge-dependence.md#5-projection-maximal-correlation-and-event-tests) combines (4) with a candidate uniform trace estimate for arbitrary square-integrable functions of the top root. It tests the entire conditional expectation operator in a different norm from the CDF supremum.

* [Dobriban](https://arxiv.org/abs/1710.00479) investigates permutation selection, and [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) study sign flips. [FlipPA](https://github.com/dahong67/FlipPA.jl/blob/148ed86e06fd2eab4e129f0a98364b93d7015b31/src/FlipPA.jl#L123-L131) draws separate column permutations for its permutation routine. The present limit concerns the exhaustive conditional law averaged over spherical input data.
* [Hu, Wang, Zhang and Zhou, Theorems 2.3 and 2.6](https://arxiv.org/pdf/2301.11718#page=4) already give polynomial comparisons allowing threshold displacements and probability errors for finite population models. Their assumptions cover populations beyond uniform spherical columns. In (2) we center by the exact fresh correlation law, extract the leading random discrepancy and work in second norm of a supremum.
* [Klartag, Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8) gives the single-sphere projection precedent. Exact [permutation moment calculations](https://papers.neurips.cc/paper/3858-efficient-moments-based-permutation-tests.pdf) and kurtosis dependence are established. The [rotation proof](orbit-flow.md#6-independent-checks-and-precedents) compares the three-column calculation with periodic Volterra dynamics, frame geometry and the Kac model.
* The claims to check for originality are the sharp spectral contraction, the pair-to-four-cycle calculation and the leading centered chi-square shift for the whole reference CDF. The searches are incomplete. The [sixth trace calculation](edge-sixth.md) identifies the next term after exact fourth-pair subtraction. Unequal lengths, nonspherical populations and the error after an approximate fourth-pair subtraction remain open.
