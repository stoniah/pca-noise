# How many Gaussian factors can be hidden by sign flips?

**Hand proof and audit · 30 December 2026**

[One factor](folded.md) · [Finite-sample correction](folded-tv.md) · [Score and coefficients](folded_score.py) · [Checks](check_folded.py)

**Any fixed number of factors gives the same total variation curve.** The proof allows pure factor coordinates and arbitrarily many small loadings. It also shows why the fourth powers of correlations alone cannot characterize arbitrary Gaussian covariance matrices. One almost deterministic linear relation can survive folding even when all correlations are small.

A [second proof](folded-audit.md) bounds the original likelihood in first absolute moment by a finite Hermite sum. It also checks mutual contiguity without modifying the product law.

## 1. Statement

Observe the absolute values of $n$ iid centered Gaussian rows, after dividing by their specified nonzero marginal standard deviations. Equivalently, attach independent fair signs to these magnitudes. Magnitudes are recoverable from the signed output and the reverse operation is a probability kernel. Let $P$ denote the product law under the specified row correlation $R$, and $Q$ the product law under independence. We use total variation in $[0,1]$. Write
$$
\rho_{ij}=R_{ij},\quad
D^2=\sum_{i<j}\rho_{ij}^4,\quad
h_n=\sqrt n D,\quad H_m(x)=\mathrm{He}_m(x)/\sqrt{m!}.
$$
With $X$ a row, define
$$
S=\sum_{i<j}\rho_{ij}^2 H_2(X_i)H_2(X_j),\qquad
T=2\sqrt2\sum_{i<j<l}\rho_{ij}\rho_{jl}\rho_{li}
               H_2(X_i)H_2(X_j)H_2(X_l).
\tag{1}
$$

**Theorem.** Suppose for some fixed $k$ a row can be written
$$
X_j=b_j^\top F+\sqrt{1-a_j}\,e_j,\qquad
a_j=\|b_j\|^2\le1,\qquad F\sim N(0,I_k),
$$
with independent standard Gaussian noises independent of $F$. All quantities except the factor bound may change with $n$, including the finite number of columns $p$. Then as $n\to\infty$,
$$
\|P-Q\|_{\rm TV}=2\Phi(h_n/2)-1+o(1).
\tag{2}
$$
The error tends to zero uniformly at fixed $k$. For bounded $h_n$ the laws are mutually contiguous. The one-row statistic $S$ gives the leading log likelihood in the local regime. [A more precise expansion](folded-tv.md) gives a uniform error of order $1/n$ after two corrections.

There is a useful sufficient condition allowing even a varying number of factors. For all sufficiently small $D>0$, one can set aside at most $K$ columns so that
$$
s=\sum_{j\ {\rm remaining}}a_j^2\le K D
\tag{3}
$$
with a constant $K$. All positive results here and in the correction hold with constants depending on $K$ instead of $k$. No such condition is needed for the implication $h_n\to\infty\Rightarrow\|P-Q\|_{\rm TV}\to1$.

The alternative is **simple**. The comparison can use the whole specified correlation matrix. It concerns one magnitude matrix or one freshly randomized output. It does not analyze sign flips jointly with the original signed data.

### Why there are only a few exceptional columns

Form $G_{ij}=(b_i^\top b_j)^2$, including diagonal $a_i^2$. This is a Gram matrix of symmetric matrices $b_i b_i^\top$, of rank at most $m=k(k+1)/2$. Its off-diagonal squared Frobenius norm is $2D^2$. Keep the $m$ largest $a_i$ as anchors, or all if fewer. The sum of $a_i^4$ on the complement is at most $2D^2$. Indeed approximate the diagonal of $G$ by $G$ itself in the [diagonal rank bound](sparse-audit.md). On the remaining principal submatrix the squared Frobenius norm is thus at most $4D^2$. Its trace is $s$, so $s\le2\sqrt m D$. This reduction needs no lower bound on the angles between loading vectors. For one factor it sets aside just the strongest coordinate.

## 2. Checking the original rank-one argument

* For descending $a_i$, $D^2=a_1^2s+(s^2-\sum_{j>1}a_j^4)/2$. The fourth-power sum is at most $a_1^2s$. Thus $a_1^2s\le D^2$ and $s\le\sqrt2 D$. If $D=0$, the row law is already independent. If two coordinates have $a_i=1$ in the one-factor model, then $D\ge1$. There is no singular local case of that kind.
* Conditional on $F=f$, the even Gaussian transition ratio has coefficients $a_j^m H_{2m}(f)$. Squaring and averaging over $f$ sums a geometric series with ratio $a_j^2$. The [entropy bound](folded.md) follows by conditioning on the retained factor and strongest coordinate, then data processing. It can be loose when all columns are weak. At $a_1=1$ the retained joint law is singular but identical on both sides, so the conditional relative entropy identity still applies.
* On $|F|\le s^{-1/8}$ the dilation in the earlier proof is at least $c/(\sqrt s(1+s^{-1/4}))$, which diverges. Weak orders at least three therefore cost $O(s^{3/2})$ in second norm after Gaussian integration. The single weak-coordinate term at order two costs at most $a_1^2s\le D^2$. The nonconstant part of the two-coordinate terms costs $O(a_1s)=O(D\sqrt s)$. The identity $H_2^2=1+2\sqrt2 H_2+\sqrt6 H_4$ follows by substitution. Thus the claimed $O(D^{3/2})$ remainder holds. The degree-six term in (1) shows the order cannot generally be improved after subtracting only $S$.
* Direct second-moment arguments on the original density are unsafe. For example take $p$ equal loadings $a_j=2/p$ with $p>2$. Then $D\asymp p^{-1}$ and the largest correlation eigenvalue is $3-2/p>2$. In the density with signs restored each component has positive weight. Its own squared density ratio already has infinite Gaussian integral. A finite dimension at each $n$ does not remove this difficulty.

Here is a separate derivation that handles several anchors and provides the extra order needed for the TV correction.

## 3. Truncate the conditional product, then compute its low degrees

Assume (3). Call the anchor set $B$ and the remaining coordinates $W$. Write $Q_1$ for the standard Gaussian law on a row with signs restored. All our densities and polynomials on that space are even in every coordinate. Constants below are uniform for small enough $D>0$. We will construct a modified row density $\widetilde L$ relative to $Q_1$ satisfying
$$
\begin{aligned}
\|P_1-\widetilde P_1\|_{\rm TV}&\le C e^{-c/\sqrt D},\\
\widetilde L&=1+S+T+U+E,\\
\|U\|_4&\le C D^2,\quad U\perp\{\text{polynomials of degree at most six}\},
\qquad \|E\|_4\le C e^{-c/\sqrt D}.
\end{aligned}
\tag{4}
$$
All norms in (4) are under $Q_1$. With no weak coordinates the conditional product is one. Empty anchor sets are allowed.

**Conditioning.** The signed anchor vector before any new flips has correlation $R_B$. Since $|\rho_{ij}|\le\sqrt D$, $\|R_B-I\|_{\rm op}\le K\sqrt D$. In particular its density ratio $g$ against independent normals satisfies $\mathbb E_{Q_B}g^7\le C_K$ for small $D$. This follows by diagonalizing the covariance and using $7R_B^{-1}-6I\succ0$ with eigenvalues bounded away from zero. Each weak $a_j\le\sqrt{K D}$, so independent residual noise there has positive variance. Together these facts give a nonsingular joint Gaussian even if some anchor noise variances are zero.

Keep the law of $(F,X_B)$ unchanged. For $a_j>0$ put $f_j=b_j^\top F/\sqrt{a_j}$ and take $f_j=0$ at zero loading. Define
$$
\Gamma=\left(\sum_{j\in W}a_j^2(1+f_j^2)^2\right)^{1/2}.
$$
For $q\ge2$ Minkowski in $L^{q/2}$ and scalar Gaussian moments give $\|\Gamma\|_q\le C q\sqrt s$. Hence $\mathbb P(\Gamma>\gamma)\le C e^{-c/\sqrt D}$ for any fixed small $\gamma>0$, by taking $q$ of order $1/\sqrt D$ with a sufficiently small prefactor. When $\Gamma>\gamma$ replace **only** the weak coordinates by independent standard normals. This couples the row laws as in (4), with no union bound over $p$.

Given $F$, fold the weak coordinates. For each of them the likelihood is
$$
\ell_j=\sum_{m\ge0}a_j^m H_{2m}(f_j)H_{2m}(x_j).
$$
This is the even part of [Mehler's formula](https://dlmf.nist.gov/18.18#E28). Let $V_l$ collect total order $l$ in the product, of Hermite degree $2l$ in the weak variables. On the retained event dilate all $a_j$ by $z=c_0/\Gamma$, choosing $\gamma$ small so $z\ge14$. At $\Gamma=0$ all positive orders vanish. Using orthogonality in the weak variables,
$$
\sum_{l\ge0}z^{2l}\|V_l\|_{L^2(Q_W)}^2
=\prod_{j\in W}\sum_{m\ge0}(za_j)^{2m}H_{2m}(f_j)^2\le C.
$$
Indeed, the scalar sum at $u=za_j$ is
$$
\frac{\exp(u f_j^2/(1+u))+\exp(-u f_j^2/(1-u))}{2\sqrt{1-u^2}}
\le 1+C u^2(1+f_j^2)^2 .
$$
Use Taylor's theorem on $u(1+f_j^2)\le c_0$, where the linear terms cancel and the second derivative is bounded by $C(1+f_j^2)^2$. Now multiply using $z^2\Gamma^2=c_0^2$. Gaussian polynomial hypercontractivity gives $\|V_l\|_{L^8(Q_W)}\le7^l\|V_l\|_{L^2(Q_W)}$. Summing the geometric bound for $l\ge4$ costs $O(\Gamma^4)$, of joint eighth norm $O(s^2)$. These terms stay orthogonal to degrees at most six by their weak degrees.

**Transfer through the anchors.** For any conditional summand $V(F,x_W)$ the operation before folding the anchors is
$$
\mathcal A V(x)=g(x_B)\,\mathbb E[V(F,x_W)\mid X_B=x_B].
$$
Jensen followed by Cauchy–Schwarz gives
$$
\|\mathcal A V\|_{L^4(Q_1)}^4
\le \mathbb E_{P_{F,B}\otimes Q_W} g(X_B)^3 |V|^4
\le (\mathbb E_{Q_B}g^7)^{1/2}
    (\mathbb E_{P_F\otimes Q_W}|V|^8)^{1/2}.
$$
Averaging over the anchor signs is another contraction. This proves the required high weak-degree bound even with deterministic relations between anchors and $F$.

For $1\le l\le3$ remove the cutoff. The same dilation with $z=c_0/\Gamma$ works even when $z<1$ for **each fixed coefficient**, giving $\|V_l\|_{L^8(Q_W)}\le C_l\Gamma^l$. Hölder and the tail of $\Gamma$ show that the removal costs exponentially little in joint eighth norm, hence in final fourth norm. The constant term is always retained. The restored low weak-degree function therefore belongs to $L^4(Q_1)$ and has exactly the original folded Hermite coefficients with weak degree at most six. For each coefficient this identity follows by integrating the finite weak polynomial against the matching Hermites conditional on $F$, then integrating the anchors. No square integrability of the original full likelihood is invoked.

### Total degree after restoring the low weak orders

For even multi-indices $\alpha$ in this strip of weak degrees the coefficient of $\prod_i H_{\alpha_i}(x_i)$ is
$$
c_\alpha=\sqrt{\prod_i\alpha_i!}
\sum_{\deg m=\alpha}\prod_{i<j}\frac{\rho_{ij}^{m_{ij}}}{m_{ij}!}.
\tag{5}
$$
The sum runs over loop-free multigraphs with the specified vertex degrees. Expand $\mathbb E\exp(t^\top X-\|t\|^2/2)=\exp(\sum_{i<j}\rho_{ij}t_i t_j)$ to see this. Odd coordinate degrees vanish after folding. These are classical [Kibble–Slepian coefficients](https://arxiv.org/pdf/1508.01816#page=2). At two edges only a doubled edge contributes and at three only a triangle, giving precisely (1).

We need the bound $\sum_{|\alpha|=2l} c_\alpha^2\le(C_K D)^l$ for $l\ge4$, **restricted to the strip**. Its multigraphs use at most $v=K+3$ nonisolated vertices. For each index, the sum of the squared combinatorial weights $\prod_i\alpha_i!/\prod_{i<j}(m_{ij}!)^2$ is at most $v^{2l}$ by allowing independent multinomial allocations at the vertices. Cauchy–Schwarz thus leaves a sum of products of squared correlations. On at most $v$ vertices there are at most $v(l+1)^{v^2}\le C_K^l$ patterns, taking a fixed ordering for the used vertices. Sum each over distinct column labels. Every such even graph splits into cycles, allowing a length-two cycle on parallel edges. Dropping distinctness and allowing the cycles to choose labels independently increases the nonnegative sum. Each cycle of length $d\ge2$ contributes at most
$$
\operatorname{tr}(W_0^d)\le\|W_0\|_F^d=(\sqrt2 D)^d,\qquad
(W_0)_{ij}=\rho_{ij}^2\mathbf1_{\{i\ne j\}} .
$$
This proves the bound. Hypercontractivity multiplies the degree-$2l$ second norm by at most $3^l$ for the fourth norm. Summing from four gives $O(D^2)$ for small enough $D$. By Hermite completeness this controls the whole restored function past degree six. Adding the previously bounded high weak orders and the cutoff error proves (4).

## 4. Product laws and contiguity

For bounded $h_n$, under $Q$ the score has row mean zero, variance $D^2$ and fourth norm $O(D)$. The modified likelihood minus one differs from it by a centered term of second norm $O(D^{3/2})$, by (4) and the triangle cycle bound. Thus the sum of the errors tends to zero in second norm. The maximum absolute likelihood increment tends to zero by $n O(D^4)=o(1)$ and the sum of squared increments is $nD^2+o_P(1)$ by independence and the same fourth moment bound. Therefore
$$
\sum_{i=1}^n\log\widetilde L_i
=\sum_{i=1}^n S_i-\tfrac12 nD^2+o_Q(1)
\ \Longrightarrow\ N(-h^2/2,h^2)
$$
along each subsequence with $h_n\to h$. The score limit is Lyapunov's CLT if $h>0$, and convergence in second norm otherwise. The product likelihoods have uniformly bounded second moments since $\mathbb E\widetilde L^2=1+O(D^2)$. This gives contiguity to $Q$ by Cauchy–Schwarz. Conversely, split any event at likelihood $\epsilon>0$. Its $Q$ probability is at most its modified probability divided by $\epsilon$ plus the $Q$ probability of a likelihood below $\epsilon$. The latter tends to zero as $\epsilon\downarrow0$ after taking limits since the limiting lognormal is positive. Integrating $(1-e^x)_+$ under the log likelihood gives (2). The $n$-row modification costs at most $Cn e^{-c/\sqrt D}=o(1)$, transferring both conclusions. In fact the two product likelihoods differ by $o(1)$ in $L^1(Q)$, so their logarithms also differ by $o_Q(1)$ by the same lower tail argument. For $D=0$ both laws coincide exactly.

## 5. Separation without a factor assumption

For **every** correlation matrix, including singular matrices, $\mathbb E_P S=D^2$ and
$$
\operatorname{Var}_P S\le C(D^2+D^4).
\tag{6}
$$
Write $X_i=l_i^\top Z$ for unit vectors $l_i$ and a standard Gaussian $Z$. In the product of two centered squares the constant is $2\rho_{ij}^2$ and the second Hermite tensor is $4\rho_{ij}\operatorname{Sym}(l_i\otimes l_j)$, by the Gaussian product formula. Thus the fourth tensor of $S$ is the symmetrization of $\sum_{ij}(W_0)_{ij}l_i^{\otimes2}\otimes l_j^{\otimes2}/4$. Before symmetrization its norm is at most $\|I+W_0\|_{\rm op}\|W_0\|_F/4$ by the Gram matrix of the $l_i^{\otimes2}$.

The second tensor is $\sum_{i\ne j}\rho_{ij}^3 l_i\otimes l_j$. In its squared norm bound the absolute summands by
$$
|\rho_{ij}\rho_{ab}|^3 |\rho_{ia}\rho_{jb}|,\qquad i\ne j,\quad a\ne b.
$$
Let $B_0=\sum_{i\ne j}\rho_{ij}^4=2D^2$. If both cross pairs are off-diagonal, Hölder with exponents $4/3,4$ gives at most $B_0^2$ in total. If $i=a$ and $j\ne b$, apply the same exponents over $j,b$ for each $i$. The bound is $B_0^{1/4}\sum_i(\sum_{j\ne i}\rho_{ij}^4)^{3/2}\le B_0^{7/4}$. The case $j=b$ alone is identical. If both pairs coincide the bound is $B_0$. Multiplying squared tensor norms by $4!$ and $2!$ proves (6). Comparing the sample mean to $D^2/2$ now gives total error $O(1/n+1/(nD^2))$ for $D>0$. This proves separation for $h_n\to\infty$. Subsequence selection completes (2).

## 6. Two limits on interpretation

**Unrestricted correlation matrices.** Let $p=n$, $u=\mathbf1/\sqrt p$ and take $R=(I-(1-\epsilon)uu^\top)/(1-(1-\epsilon)/p)$ with $\epsilon=e^{-6p}$. This is positive definite with all off-diagonal entries of order $1/p$, and $h_n\to0$. Yet on one row the event
$$
\min_{\sigma\in\{-1,1\}^p}
\left|\sum_i\sigma_i |X_i|/\sqrt p\right|\le e^{-2p}
$$
has probability tending to one under $P$ by using the original signs and the variance in direction $u$. Under $Q$ it is also the minimum over signings of the original Gaussian row. A union bound gives at most $C2^p e^{-2p}\to0$. Thus TV tends to one. The example uses an exponentially small eigenvalue, and leaves open the case of unrestricted factor count with a uniform lower spectral bound.

A [separate comparison](folded-negative.md) proposes the complete transition on this particular family, including a regime where the pair score has no shift but testing still has power. The [gamma literature](folded-prior.md) allows a different definition of a factor and gives an exact precedent for the pair likelihood.

**Unknown positions.** Consider $m$ disjoint candidate pairs with one active correlation $\rho$. Every specified alternative needs only one factor. For the uniform mixture the chi-square divergence against $Q$ equals
$$
\frac{(1-\rho^4)^{-n}-1}{m}.
$$
This follows by Mehler orthogonality for a pair and independence of distinct null pairs. For $m=n$ and $n\rho^4=(\log n)/2$ this tends to zero, although each specified alternative separates. No level-$\alpha$ test can have worst-case power above $\alpha+o(1)$ there. This is a lower bound for unknown location, not a sharp adaptive threshold.

## 7. Scope and prior work

For the [conditional parallel analysis reference](orbits.md), any event depending only on magnitudes and having vanishing independent-null probability transfers by contiguity when $h_n$ is bounded. This includes the corresponding stochastic bounds for the conditional CDF, by the subsequence criterion for tightness. It does not imply the same transfer for the unrandomized signed statistic.

[Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) compare observed and randomized singular values in parallel analysis. Their [implementation](https://github.com/dahong67/FlipPA.jl/blob/148ed86e06fd2eab4e129f0a98364b93d7015b31/src/FlipPA.jl#L89-L92) samples independent entrywise signs. The folded experiment asks how much information **any** statistic of a randomized output can retain. [Kan and Robotti](https://www.cesarerobotti.com/wp-content/uploads/2019/04/JCGS-KR.pdf), [multivariate folded normal estimation](https://www.mdpi.com/2227-7390/11/23/4860) and [folded characteristic functions](https://doi.org/10.1007/s00362-025-01711-z) give direct precedents for the distribution and its moments. [Feldman](https://arxiv.org/abs/2311.02040) studies spectra of elementwise-transformed spikes. [Choo, Han and Lee](https://arxiv.org/abs/2612.27413) study weak detection in non-Gaussian spiked models. The comparison here fixes marginal variances and a deterministic alternative and controls the entire magnitude likelihood. The diagram coefficients, Gaussian CLT mechanism and squared-correlation score have classical antecedents. Priority for these uniform statements is unresolved.
