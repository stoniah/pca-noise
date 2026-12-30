# Row counts, covariance geometry and random projections

**Research draft · 30 December 2026**

[Uniform detection theorem](design.md) · [Exact and numerical checks](check_design.py) · [Random frame experiment](simulate_design.py)

For a known rank-$r$ residual projection $P=UU^\top$ in $n$ rows define, for unit $v$,

$$
D_U(v)=\max_{\|c\|_\infty\le1,\ \|A(c)\|_F\le1} v^\top A(c)v,
\qquad A(c)=U^\top\operatorname{diag}(c)U .
$$

Write $w(U)=\mathbb E_v D_U(v)$ with $v$ uniform on the sphere. This equals [the Gaussian criterion](design.md) exactly by independence of Gaussian length and direction. In particular $0\le D_U(v)\le1$. Vanishing $w$ characterizes whether two-column residual factor tests can reach the fixed-target power benchmark uniformly, allowing the weakest required loading to approach zero. **The value of $w$ is not the power loss.**

## 1. Deterministic designs

### Subquadratic row count suffices

Let $\Pi$ project symmetric matrices orthogonally in Frobenius norm onto the span of $u_i u_i^\top$, where $u_i^\top$ are the rows of $U$. Its dimension $p$ is the rank of the Gram matrix $P\circ P$. For standard Gaussian $G$,

$$
w(U)\le\frac{\mathbb E\|\Pi(GG^\top)\|_F}{r}
\le\frac{\sqrt{r+2p}}{r}\le\frac{\sqrt{r+2n}}r .
$$

Indeed $I$ belongs to the span. For each member $B$ of an orthonormal basis the quadratic $G^\top B G$ has variance two and mean $\operatorname{tr} B$. The squared means sum to $\|I\|_F^2=r$. Hence $p=o(r^2)$ suffices, even at arbitrarily large $n$. In particular the [earlier spectral condition](uniform.md) suffices since the normalized Schur square has trace $r$ and the same rank.

### A counterexample at any fixed positive multiple of $r^2$

Choose $2\le s\le r$. In the first $s$ dimensions take one row of each sign

$$
(e_i\pm e_j)/\sqrt{2(s-1)},\qquad 1\le i<j\le s,
$$

and append coordinate rows in the remaining dimensions. These $s(s-1)+r-s$ rows have orthonormal columns by cancellation. Write $\sigma_i=\operatorname{sign}(G_i)$ on the first block, using either sign at zero. On the two rows for $i,j$ take opposite coefficients $\pm (s-1)\sigma_i\sigma_j/s$, zero elsewhere. The resulting block of $A$ is $(\sigma\sigma^\top-I_s)/s$, of squared Frobenius norm $(s-1)/s$. Thus

$$
w(U)\ge\mathbb E\frac{(\sum_{i\le s}|G_i|)^2-\sum_{i\le s}G_i^2}{sr}
=\frac{2(s-1)}{\pi r}.
$$

If $n\ge c r^2$ for fixed $c>0$, take $s=\lfloor\rho r\rfloor$ with $0<\rho<\min(1,\sqrt c)$ and pad with zero rows. The lower bound stays positive. One can instead split a row into identical copies scaled by the reciprocal square root of the copy count. This leaves $\mathcal K$ unchanged since the new coefficients enter through their average.

Together these statements give the sharp **worst-design** criterion $n=o(r^2)$. If this fails only along a subsequence put the bad designs there. The lower bound in [the detection theorem](design.md) applies to that subsequence.

### Full covariance span can give either behavior

Let $U_0$ be the above pair frame with $s=r\ge3$. Stack $\sqrt{1-\gamma}\,I$ and $\sqrt\gamma\, U_0$ for $0<\gamma<1$. For every $\gamma$ this gives $r^2$ rows, no zero rows, and span equal to the entire symmetric space, by the coordinate matrices and pair differences. Scaling the previous witness gives

$$
\frac{2\gamma(r-1)}{\pi r}\le w(U)\le\sqrt{3/r}+2\gamma .
$$

For the upper bound the diagonal part of any feasible matrix has Frobenius norm at most one. Bound its Gaussian pairing by $\mathbb E(\sum_i G_i^4)^{1/2}/r\le\sqrt{3/r}$. Only the pair frame contributes off-diagonals and its unscaled matrix has operator norm at most one. Removing its diagonal costs at most another one in operator norm. Thus this family admits zero uniform two-column loss exactly when $\gamma\to0$. Merely counting identifiable directions misses the distinction.

## 2. A sharp universal ceiling

Put $z_0=\Phi^{-1}(3/4)$, $m_0=z_0^2$, and

$$
C_0=\mathbb E|Z^2-m_0|=4z_0\varphi(z_0)=0.85734816\ldots
$$

for a standard normal $Z$. Here $m_0$ is the median of $Z^2$. The expectation follows by integrating the normal density on the two tails and using $\mathbb E\operatorname{sign}(Z^2-m_0)=0$.

For any design and feasible $A$, $|\operatorname{tr}A|\le\sqrt r$. Subtract $m_0\operatorname{tr}A$ in the Gaussian pairing to get

$$
G^\top A G\le m_0\sqrt r+\sum_i |(u_i^\top G)^2-m_0\|u_i\|^2|,\qquad
\boxed{w(U)\le C_0+m_0/\sqrt r.}
$$

The row norms squared sum to $r$. The Gaussian argument requires no independence between the row scores. The bound is asymptotically attained.

## 3. Haar residual spaces

Take $U$ Haar on the real $n\times r$ Stiefel manifold, independent of the noise. The following statements concern the design, with the testing model conditional on the realized design.

**Proposition.** Suppose $r^2/n\to\lambda\in[0,\infty)$. Then

$$
w(U)\ \ge\ \frac{C_0}{\max(1,\sqrt{C_0^2+\lambda})}-o_p(1).
$$

Moreover $w(U)\to C_0$ in probability if $\lambda\le1-C_0^2$. For $\lambda>1-C_0^2$ there is an $\epsilon_\lambda>0$ with $\Pr(w(U)\le C_0-\epsilon_\lambda)\to1$. This gives two distinct thresholds.

* Vanishing of $w$ in probability for Haar designs is equivalent to $n=o(r^2)$, using subsequences and Section 1.
* The universal ceiling is reached for limiting $n/r^2$ at or above $1/(1-C_0^2)=3.77424\ldots$, including divergence. Below this value the ceiling is out of reach for Haar designs. This second threshold concerns the **geometry**. The first threshold already separates vanishing and nonvanishing uniform loss for two columns.

### A bounded variance perturbation

Let $Z$ now denote an $n\times r$ matrix with independent standard normal entries and rows $z_i^\top$. Set $R=Z^\top Z/n$, $U=ZR^{-1/2}/\sqrt n$ and $B(c)=Z^\top\operatorname{diag}(c)Z/n$. Rotational invariance gives the required law. We use $\|R-I\|_{\rm op}=o_p(1)$ since $n/r\to\infty$. For instance cover the sphere by a $1/4$-net of size at most $9^r$ by packing. At each point the quadratic deviation has tail at most $2\exp(-nt^2/8)$ for $0<t<1$ by the chi-square exponential bound. Take $t=(r/n)^{1/4}$. The supremum is at most twice the net maximum by the triangle inequality.

For an independent uniform direction $v$ rotate coordinates so that $v=e_1$. Put

$$
d_i=\operatorname{sign}(z_{i1}^2-m_0),\qquad W=B(d).
$$

For $H_i=d_i z_i z_i^\top$, we have $\mathbb E H_i=C_0 e_1 e_1^\top$ by independence, symmetry and the median identity. The covariance operator of $H_i$ in symmetric matrix space has trace $r(r+2)-C_0^2$ and norm at most $r+2$. Indeed $\mathbb E\langle H_i,F\rangle^2=2\|F\|_F^2+(\operatorname{tr}F)^2$. It follows that

$$
W_{11}\longrightarrow C_0,\qquad \|W\|_F^2\longrightarrow C_0^2+\lambda
\quad\text{in probability}.
$$

For clarity, subtract the mean from each $H_i$. In the squared norm of their average the diagonal sum has variance $O(r^4/n^3)$ by the eighth moment of the Gaussian norm. Distinct unordered cross terms are uncorrelated by centering. Their total variance is bounded by $2/n^2$ times the squared Frobenius norm of the covariance operator, hence $O(r^3/n^2)$. Both vanish. The diagonal sum has mean $(r(r+2)-C_0^2)/n$ and the mean-direction cross term vanishes by the scalar law of large numbers.

Whitening gives $A(d)=R^{-1/2}WR^{-1/2}=W+o_p(1)$ in Frobenius norm. Dividing $d$ by $\max(1,\|A(d)\|_F)$ gives the asserted lower bound on $D_U(v)$ in joint probability. The coefficients need only witness feasibility for the specified realization. They need not be recovered from $U$. Since $0\le D_U(v)\le1$, the expected positive part of any shortfall from the bound tends to zero. Conditioning on $U$ yields the bound for $w(U)$ by Markov's inequality. This proves attainment when $C_0^2+\lambda\le1$.

### Why changing the coefficients cannot reach the ceiling above the threshold in $\lambda$

Suppose on a subsequence $\mathbb E_U w(U)\to C_0$. Continue with the same joint construction and take feasible coefficients $c$ attaining $D_U(v)$ up to $o(1)$. Measurability can be ensured by using a countable dense grid of box coefficients and scaling each to respect the Frobenius constraint. Uniformly for feasible $c$,

$$
\|B(c)\|_F\le\|R\|_{\rm op}=1+o_p(1),\qquad
\|B(c)-A(c)\|_F=o_p(1).
$$

Thus $\operatorname{tr}B(c)/r=o_p(1)$. Also $n^{-1}\sum_i c_i=\operatorname{tr}B(c)/r+o_p(1)$ uniformly, since the expected average absolute deviation of $\|z_i\|^2/r$ from one is at most $\sqrt{2/r}$. Hence

$$
D_U(v)=n^{-1}\sum_i c_i(z_{i1}^2-m_0)+o_p(1)
\le n^{-1}\sum_i |z_{i1}^2-m_0|+o_p(1)=C_0+o_p(1).
$$

The assumed convergence of the expectation and boundedness now force $D_U(v)\to C_0$ in probability. Therefore the average of $|d_i-c_i|\,|z_{i1}^2-m_0|$ tends to zero in probability. Excluding a fixed narrow band around $m_0$ and then shrinking it gives $n^{-1}\sum_i(d_i-c_i)^2=o_p(1)$ by the continuous distribution of $z_{i1}^2$ and bounded coefficients.

We need to control a pairing with $W$ even for data-dependent $c$. The quantity $n^{-1}\sum_i (z_i^\top W z_i)^2$ is bounded in probability. For each row, its own contribution to $z_i^\top W z_i$ has second moment $O(r^4/n^2)$. Given $z_i$, the remaining sum has mean bounded in magnitude by $C_0 z_{i1}^2$ and variance at most $3\|z_i\|^4/n$ by Gaussian fourth moments. These bounds give a bounded expectation for the average. Cauchy–Schwarz now gives

$$
\|W\|_F^2-\langle W,B(c)\rangle
=n^{-1}\sum_i(d_i-c_i)z_i^\top W z_i=o_p(1).
$$

But $\langle W,B(c)\rangle\le\|W\|_F(1+o_p(1))$. This contradicts $\|W\|_F\to\sqrt{C_0^2+\lambda}>1$. Together with the universal bound this gives $\limsup \mathbb E_U w(U)<C_0$ in this regime.

### Concentration over designs

For orthonormal $U,V$, $\|A_U(c)-A_V(c)\|_F\le2\|U-V\|_F$ for every box coefficient vector. Transferring a feasible vector from one design to the other and rescaling if necessary costs at most twice this bound in the directional objective. Therefore $w$ is 4-Lipschitz in $U$.

On the set where $Z/\sqrt n$ has least singular value at least $1/2$, its orthonormal polar factor is $2/\sqrt n$-Lipschitz as a function of $Z$ in Frobenius norm. In fact for polar decompositions $UH,VK$ with $H,K\succeq I/2$,

$$
\langle UH-VK,U-V\rangle
=\operatorname{tr}[(H+K)(I-(U^\top V+V^\top U)/2)]\ge\|U-V\|_F^2/2 .
$$

Extend the composition to all $Z$ with Lipschitz constant $8/\sqrt n$ by taking the infimum of value plus Lipschitz constant times distance over the good set, and clip to $[0,1]$. The independent Gaussian rotation argument of [the pilot proof](design.md) bounds its variance by $O(1/n)$. Since the good set has probability tending to one, $w(U)-\mathbb E w(U)\to0$ in probability. This proves the asserted strict separation. $\square$

## 4. Checks, comparison and limits

[check_design.py](check_design.py) checks the frame construction and trace calculations on small examples. [simulate_design.py](simulate_design.py) evaluates feasible perturbations and compares the projection calculation with an independent constrained optimizer on small dense problems. It also checks the conditional test and the change in power caused by a hidden loading. The proofs above are by hand.

At $r=96$ the mean feasible directional values over 24 independent Gaussian frames per ratio compared as follows. The last column is the limiting value for the displayed median construction. The optimal feasible value may be higher below saturation.

| $n/r^2$ | Mean after whitening | Limit for witness |
| ---: | ---: | ---: |
| 0.5 | 0.51376 | 0.51841 |
| 2 | 0.76778 | 0.77146 |
| 5 | 0.85739 | 0.85735 |

For a separate check take the pair frame with $s=r$, $a=1/3,b=1,\epsilon=0.2,d=b-\epsilon$. Use the [unbalanced prior](design.md) with the explicit sign witness in Section 1 in place of an optimizer. By the law of large numbers its Gaussian pairing divided by $r$ tends to $2/\pi$. The variance of the null-standardized inner product thus tends to $1-2(b-a)\epsilon/(\pi bd)=0.89390\ldots$ by conditioning on the hidden Gaussian vector and the first column as in Section 5 of that note. Its two-sided rejection at the 5% normal cutoff tends to **3.817%**. Simulating the full vectors including the nonzero second loading gave 1,551 rejections in 40,000 trials at $r=1024$. This is the power of the comparison using the null variances under that prior. It is not a bound on the best attainable uniform power.

[Rubtsov's regression interval paper](https://doi.org/10.5281/zenodo.25630135) proves a related threshold for random regressors and perturbs the variances using clipped squared contrast weights. There the contrast direction is orthogonal to the residual space. Here the random direction is **in** that space. The centered median sign separates the sharp ceiling argument from the general question of whether an obstruction exists. Weighted outer products depending on a squared Gaussian coordinate also appear in [spectral initialization for signal recovery](https://arxiv.org/abs/1811.04420), with a different objective. We have no priority claim. Determining the exact Haar limit below saturation and the size of the associated testing loss remain open.
