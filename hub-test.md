# One test for an unknown dominant coordinate

**Research draft · 30 December 2026**

[Model and detection theorem](hub.md) · [Many loadings](hub-dense.md) · [Sparse lower bounds](hub-sparse.md) · [Implementation](hub.py)

This proves attainability in all three regimes of the detection theorem. The construction spends the asymptotic size on the largest pair. Additional scans cost vanishing size, while still crossing the same first- and second-order detection thresholds. We give explicit constants to make the construction reproducible. Other finite-sample weightings may work better.

## 1. Statistic

Let $q=p-1$, $L=\log p$, $B=\sqrt{2L}$, $p\ge3$, $n\ge2$. For $j\ne i$ set

$$
Z_{ij}=\sqrt n\,\frac{X_i^\top X_j}{\|X_i\|\|X_j\|}.
$$

Exclude the diagonal in every row. Use the maximum $W$ of the following five scores. All changes of sign and nonzero rescalings of individual columns leave $W$ unchanged.

1. **Largest pair.** Use $(\max_{i<j}Z_{ij}^2-4L+\log L+\log(8\pi))/2$.
2. **Largest entries within a row.** Let $U_{ij}$ be the Euclidean norm of the $j$ largest absolute entries in row $i$. Use $B\max_{i,j}(U_{ij}-b_j)$ where
   $$
   b_j^2=\frac{2(j+1)L+j\log L+4\log(jL)}{1-1/L},\qquad 1\le j\le q.
   $$
3. **Exceedance counts.** For $v=j/\lceil L\rceil$, $1\le j\le\lceil L\rceil$, count $N_{iv}=\#\{l:|Z_{il}|>\sqrt{2vL}\}$ excluding $i$. Put $m_v=q\Pr(nV>2vL)$ for $V\sim\operatorname{Beta}(1/2,(n-1)/2)$ and $x=L+4\log L$. Use
   $$
   L\left(\max_{i,v}\frac{N_{iv}-m_v}{\sqrt{2m_v x}+x}-1\right).
   $$
4. **Transformed sums.** For $t>0$ define
   $$
   d(t)=\cosh(t^2)-1,\qquad
   f_t(z)=\frac{e^{-t^2/2}\cosh(tz)-1}{\sqrt{d(t)}},
   \qquad f_0(z)=(z^2-1)/\sqrt2.
   $$
   Clip each $Z_{ij}$ to $[-8\sqrt L,8\sqrt L]$ to get $Z_{ij}^*$. Put $S_i(t)=q^{-1/2}\sum_{j\ne i}f_t(Z_{ij}^*)$. Take the grid $\mathcal T=\{j/L^2:0\le j\le\lfloor L^{5/2}/32\rfloor\}\cup\{1/2,1\}$. Use
   $$
   B\left(\max_{i,t\in\mathcal T} S_i(t)-B-L^{-1/4}\right).
   $$
5. **Quadratic bound.** With $a=\max(1,\max_i\sum_{j\ne i}Z_{ij}^2/q)$ use $q(a-1-\log a)/2-L+\tfrac12\log(4\pi/L)$. This extra component reduces the penalty on the ordinary row sum at moderate dimensions.

Reject for $W>-\log[-\log(1-\alpha)]$. Alternatively, use the plus-one rank against independent standard Gaussian matrices with the same dimensions. The latter is valid at every sample size by scale invariance and exchangeability. With a diverging number of simulations it has the same power guarantees below. Fixed-draw discreteness can change the limits.

## 2. Null calibration

Under the null a row consists of independent coordinates distributed as $\sqrt n$ times the first coordinate of a uniform unit vector in $\mathbb R^n$. This follows by conditioning on the column defining that row. The even moments of an entry $Z$ are

$$
\mathbb E Z^{2j}=(2j-1)!!\prod_{l=0}^{j-1}(1+2l/n)^{-1}.
$$

The largest-pair score converges to the standard Gumbel law $\exp(-e^{-x})$. This is the Gaussian [coherence limit](https://arxiv.org/abs/1102.2925). Here is a direct check. For $z^2=4L-\log L-\log(8\pi)+2x$, the expected number of pairs with $|Z|>z$ tends to $e^{-x}$. Indeed the spherical density is proportional to $(1-z^2/n)^{(n-3)/2}$ and is $(1+o(1))$ times the normal density uniformly for $|z|\le C\sqrt L$ by Stirling and Taylor expansion. The moment formula gives the Gaussian exponential tail bound outside for large $C$. Disjoint pairs give the Poisson factorial moments. For a fixed graph of distinct pairs on $v$ vertices in $b$ nonempty connected components, its simultaneous exceedance probability is at most $O(p^{-2(v-b)})$ by retaining a spanning forest and exposing one new endpoint at a time. There are $O(p^v)$ choices, so any component with at least three vertices gives negligible contribution. This proves the claimed law. It also applies on $p-o(p)$ columns and in dimension $n-2$ with the corresponding scaling.

All four other scores are below any fixed real level with probability tending to one.

* For any $j$ specified positions in one row the squared sum has moment generating function bounded by $(1-2t)^{-j/2}$ at $0<t<1/2$ by the even moments. Take $t=(1-1/L)/2$ and union bound over at most $p^{j+1}$ choices. At threshold $b_j$ the bound is $(jL)^{-2}$. For a fixed negative score threshold the norm cutoff decreases by $O(1/B)$, costing a factor $\exp(O(\sqrt{j+1}))$. In that case keep the factor $1/j!$ from $\binom qj\le p^j/j!$ before summation. The series is still summable and the total goes to zero.
* Counts have binomial marginals. Bernstein's inequality and the cutoff $\sqrt{2m_v x}+x$ give probability at most $e^{-x}$ per count. At a fixed negative score threshold reduce $x$ to $x-O(1)$ in the bound, since the cutoff is multiplied by $1-O(1/L)$. Summing over $p\lceil L\rceil$ suffices.
* For a standard normal $G$, $f_t(G)$ is centered with variance one. Under the spherical law its mean is nonpositive and its second moment is at most $1+1/n$. To check the second assertion, the moment formula and $\prod_l(1+x_l)^{-1}\ge1-\sum_l x_l$ for $x_l\ge0$ give
  $$
  e^{t^2/2}(1-t^4/(4n))\le\mathbb E\cosh(tZ)\le e^{t^2/2}.
  $$
  Use the upper bound at $2t$ and the lower at $t$ in the square, then $d(t)\ge t^4/2$. Clipping decreases the mean and, for all large $p$, the second moment since the function is then positive beyond the clip. The clipped functions are bounded by $p^{1/4+o(1)}$ on the grid, using $\cosh(y)-1\le y^2 e^{|y|}/2$ to handle $t$ close to zero. Bernstein at $B+L^{-1/4}+O(1/B)$ gives at most $\exp(-L-\sqrt2 L^{1/4}+O(1))$ per row and grid point. A polynomial in $L$ grid size is harmless.
* Optimizing the same chi-square moment bound for an entire row gives $\Pr(\sum Z_{ij}^2\ge q a)\le\exp(-q(a-1-\log a)/2)$ for fixed $a\ge1$. The last score has upper tail at any fixed level of order at most $L^{-1/2}$ after the row union bound.

Thus the reference quantiles converge to the Gumbel quantiles. The same holds for simulated quantiles with growing draw count by conditional binomial concentration.

## 3. What the hub row sees

By scale invariance set $D=I$. Let $i$ be the true center and use the representation

$$
X_i=\sqrt{\theta(1-\delta)}\,F+e_i,\qquad
X_j=\sqrt{\theta\delta}\,u_j F+e_j\quad(j\ne i),
$$

where $F,e_i,e_j$ are independent standard Gaussian $n$-vectors (here $e_j$ denotes noise). Write $a_i=X_i/\|X_i\|$. Conditional on $F,X_i$, the projections $P_j=a_i^\top X_j$ are independent $G_j+m_j$ with iid standard $G_j$ and

$$
m_j=\sqrt{\theta\delta}\,u_j\, a_i^\top F,\qquad
\|m-Ru\|=O_{\mathbb P}(\sqrt\delta).
$$

The last assertion follows by regressing $F$ on $X_i$ and using $\|X_i\|=\sqrt{ns}+O_{\mathbb P}(1)$. The squared perpendicular lengths $Q_j=\|X_j\|^2-P_j^2$ are conditionally independent of the projections and each other, with noncentral chi-square laws on $n-1$ degrees of freedom and noncentralities $\nu_j=\theta\delta u_j^2\|(I-a_i a_i^\top)F\|^2$. The observed row consists of $P_j/\sqrt{(P_j^2+Q_j)/n}$. Marginal chi-square concentration gives, simultaneously,

$$
\|X_j\|^2/n=(1+\theta\delta u_j^2)(1+O_{\mathbb P}(\sqrt{L/n})).
\tag{1}
$$

In particular, if $\max_j R|u_j|\ge4\sqrt L$, the largest pair alone rejects with probability tending to one.

### Power from the other columns

The true-row scans can use the level-$\alpha$ pair decision as an independent baseline in the local regimes. Here is the precise argument. Assume $R^2=O(\sqrt{pL})$. Keep the $p-o(p)$ indices $j\ne i$ with $u_j^2\le p^{-1/2}$. Project their columns off the span of $F,X_i$. Conditional on these two vectors, the projections onto that span and all residual lengths, the residual directions are independent and uniform in dimension $n-2$. In particular the residual pair maximum is independent of every true-row score, which only needs the quantities conditioned upon.

Uniformly on the kept columns the squared lengths on the removed plane are $O_{\mathbb P}(L+n\delta/\sqrt p)=O_{\mathbb P}(L)$. Full squared lengths are of order $n$ uniformly. Thus the original scaled pair correlations and the residual ones differ by $O_{\mathbb P}(L/\sqrt n)$ uniformly, by Cauchy–Schwarz and normalization. Their maximum squared values differ by $o_{\mathbb P}(1)$ by the coherence limit. Consequently a true-row score exceeding a fixed cutoff with limiting probability at least $\pi$ gives overall limiting power at least $\alpha+(1-\alpha)\pi$. One may first increase both cutoffs by an arbitrarily small fixed amount to absorb approximation and simulated-quantile errors, then let that amount decrease. The row probabilities used below hold for every fixed cutoff.

## 4. Many loadings

Assume $\liminf\log k/L\ge1/2$. First suppose $H-B\to c$ finite. Put $z=R/\sqrt k$. From $d(z)=q H^2/k^2$ we have $z^2=o(L)$ and $R^2\le\sqrt{2q}\,H$. The same bounds hold for $H\le B+O(1)$. It suffices to treat $\max_j R|u_j|\le4\sqrt L$.

For any deterministic $t=o(\sqrt L)$ in the grid,

$$
S_i(t)=q^{-1/2}\sum_{j\ne i}f_t(G_j+Ru_j)+o_{\mathbb P}(1).
\tag{2}
$$

Here is a justification of the normalization error. On intervals $|y|\le C\sqrt L$, the functions and their first two derivatives are bounded by $p^{o(1)}$ by the exponential formulas and cancellation at zero. With probability tending to one the raw projections have maximum below $7\sqrt L$ by the Gaussian union bound. Under the given bound on $R|u_j|$, $\theta\delta u_j^2=O(L/n)$. Thus clipping is inactive and $d_j=(P_j^2+Q_j)/n-1$ has maximum absolute value $O_{\mathbb P}(\sqrt{L/n})$ by (1).

Taylor expansion in $d_j$ costs at most $p^{o(1)}\sum d_j^2/\sqrt q=o_{\mathbb P}(1)$ in remainders. In the linear term condition on $F,X_i$ and the $P_j$. The weights before $d_j/\sqrt q$ are at most $p^{o(1)}$ with high probability. The means of $d_j$ are $(P_j^2-1+\nu_j)/n$, with $\max\nu_j=O_{\mathbb P}(L)$, and their conditional variances are $O_{\mathbb P}(1/n)$ uniformly. This gives a negligible conditional mean and variance. Replacing $m$ by $Ru$ costs at most $p^{o(1)}\|m-Ru\|=o_{\mathbb P}(1)$ because $\delta=O(\sqrt{L/n})$. This proves (2).

The centered sum on the right of (2) tends to $N(0,1)$ uniformly along such sequences. Indeed all fixed moments of $f_t(G+\mu)$ and its first derivative are $p^{o(1)}$ uniformly for $|\mu|\le C\sqrt L$, by the Gaussian exponential formula. The average variance differs from one by at most $p^{o(1)}\sum_j|Ru_j|/q\le p^{o(1)}R/\sqrt q=o(1)$ by differentiating in $\mu$. The third absolute moment bound proves Lyapunov's condition.

Its mean for $t>0$ is
$$
\frac{\sum_j(\cosh(tRu_j)-1)}{\sqrt{q d(t)}}
\ \ge\ \frac{k(\cosh(tz)-1)}{\sqrt{q d(t)}}.
$$
This uses convexity of $x\mapsto\cosh(t\sqrt x)-1$ from the power series, with zeros added to reach $k$ entries. At $t=z$ the bound equals $H$. For $z\le1/L$ take $t=0$, giving $R^2/\sqrt{2q}=H(1+O(z^4))$. Otherwise round $z$ down to the grid. The logarithmic derivative of the bound is $z\coth(tz/2)-t\coth(t^2/2)$, bounded in absolute value by $z+t+4/t=O(L)$ on this step. The lost mean is $O(H/L)=o(1)$. Thus the transformed scan crosses any fixed score threshold with limiting probability at least $\Phi(c)$. Section 3 supplies the remaining power.

If $H-B\to+\infty$ while $R^2=O(\sqrt{pL})$, use the grid point for a smaller $R'$ solving $H'=B+C$ with arbitrary fixed $C$. The mean bound only increases and the same centered CLT holds, unless a single pair already suffices. Let $C\to\infty$. When $R^2/\sqrt{pL}\to\infty$, the ordinary quadratic sum in the true row exceeds $q$ by $R^2(1+o_{\mathbb P}(1))$ by [the known-index proof, equation (2)](dpa-local.md). Its quadratic score diverges. Subsequences cover the general case. For $H-B\to-\infty$ the baseline suffices.

## 5. Sparse alternatives

For fixed $k$ and $R-\sqrt{2(k+1)L}\to c$ finite, the norm on the true support is $R+N(0,1)+o_{\mathbb P}(1)$ in distribution. Indeed the raw vector has fixed dimension, its noise projected onto $u$ is standard normal, and the perpendicular noise changes the norm by $o_{\mathbb P}(1)$ as $R\to\infty$. By (1) normalization costs $o_{\mathbb P}(1)$ since $\delta=O(L/n)$. Padding by zeros if needed, $U_{ik}$ is at least this norm and $b_k=\sqrt{2(k+1)L}+o(1)$. The baseline therefore yields $\mathcal P_\alpha(c)$ or better. The same proof gives consistency above this window, using relative norm control if $R/\sqrt L\to\infty$. For $c=-\infty$ the baseline again suffices.

If $k\to\infty$ with $\log k=o(L)$ then $b_k/\sqrt{2kL}\to1$. The noise norm on the support is $O_{\mathbb P}(\sqrt k)$. Equation (1) gives consistency for $\liminf R^2/(2kL)>1$.

Finally suppose $\log k/L\to1-\beta$ with $1/2<\beta<1$. Choose $r$ strictly between $\rho(\beta)$ and the limiting lower bound on $R^2/(2kL)$. If no pair has $R|u_j|\ge4\sqrt L$, at least a constant times $k$ coordinates have $R|u_j|\ge\sqrt{2rL}$, by summing their squared amplitudes. Take a grid level tending to $v\in(0,1]$ satisfying

$$
1-\beta-(\sqrt v-\sqrt r)_+^2>(1-v)/2 .
$$

Such a $v$ exists by taking $\min(4r,1)$ and using the stated formula for $\rho$. On the active coordinates just identified the independent raw projections cross the cutoff, inflated by $1+o(1)$ to cover (1), with probabilities at least $p^{-(\sqrt v-\sqrt r)_+^2+o(1)}$ with high probability over $F,X_i$. Use the sign of each loading in the one-sided Gaussian bound. A deterministic inflation tending to one can be chosen to dominate the random errors with high probability. Their count concentrates above half this lower expectation by conditional independence. On the inactive coordinates the counts are binomial with standard deviation at most $\sqrt{m_v}$. The forgone null expectation on the support is at most $k p^{-v+o(1)}$. Both that loss and the score cutoff above $m_v$, of order at most $p^{(1-v)/2+o(1)}$, are smaller than the active contribution by a polynomial factor. This proves consistency. Below the stated boundary $R^2=O(kL)=o(\sqrt{pL})$ and the level baseline suffices.

## 6. Reproduction

```python
import numpy as np
from hub import pvalue

rng = np.random.default_rng(108)
x = rng.standard_normal((96, 48))
print(pvalue(x, rng=rng, draws=199))
```

The [implementation](hub.py) uses NumPy and SciPy. It sorts each row once and builds the scans on a dense correlation matrix. It is intended for moderate dimensions. The [experiment](simulate_hub.py) compares separate null ranks for the combined, largest-pair and ordinary quadratic scans using a shared pool of reference matrices.
