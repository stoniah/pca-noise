# How costly is an unknown dominant factor coordinate?

**Research draft · 30 December 2026**

[Sign-flip calibration and identification with abstention](hub-flips.md)

[Test and power proof](hub-test.md) · [Lower bound for many loadings](hub-dense.md) · [Sparse lower bounds](hub-sparse.md) · [Code](hub.py) · [Checks](check_hub.py)

A factor loading almost entirely on one variable can look like an increase in that variable's noise variance. If the variable is specified, its correlations with all other variables allow a [sharp power comparison](dpa-local.md). Here even the identity of that variable is unknown. Marginal variances may be completely uninformative.

With unrestricted remaining loadings, the norm required outside the dominant coordinate increases from order $n^{-1/4}$ to order $(\log p/n)^{1/4}$ when $p$ and $n$ are comparable. If only a few other variables load on the factor, much smaller norms can suffice. The answer interpolates between a search over individual pairs, a search over small groups sharing a coordinate, and a sum over many weak correlations.

## 1. Observation model

Take $n$ independent centered real Gaussian rows of dimension $p$, $q=p-1$, $q/n\to\gamma\in(0,\infty)$. Use uncentered correlations throughout. Under the null the covariance is an arbitrary positive diagonal matrix. Under the alternative it is

$$
\Sigma=D(I+\theta vv^\top)D,\qquad
v=\sqrt{1-\delta}\,e_i+\sqrt\delta\,u .
$$

Here $D$ is an arbitrary positive diagonal matrix, $\theta>0$ is fixed, $\delta=\delta_n\to0$, $u_i=0$, $\|u\|=1$ and $u$ has **at most** $k=k_n$ nonzeros, $1\le k\le q$. Neither the dominant index $i$ nor the support, amplitudes or signs of $u$ are given. The parameter $\delta$ measures energy before nuisance rescaling. Call $i$ the hub. It need not have the largest sample variance. For example $D$ can make all marginal variances one.

Put

$$
s=1+\theta(1-\delta),\qquad
R^2=\frac{n\theta^2\delta(1-\delta)}s,\qquad
L=\log p,\qquad B=\sqrt{2L}.
$$

The quantity $R$ is the signal norm in a Gaussian projection onto the hub column. It is defined before standardizing the remaining columns. All logarithms are natural.

## 2. Detection theorem

Fix $0<\alpha<1$. Use worst-case power over $(i,u,D)$ at given $(\theta,\delta,k)$, with asymptotic size at most $\alpha$ uniformly over diagonal nulls. Write

$$
\mathcal P_\alpha(c)=\alpha+(1-\alpha)\Phi(c),\qquad -\infty\le c\le\infty.
$$

The following limits have matching upper and lower bounds. The [same test](hub-test.md) attains all of them without knowing $k,\delta,\theta$ or $D$. The impossibility results allow the test to know $k,\delta,\theta$.

### A. From about square-root support to dense loadings

Suppose $\liminf\log k/\log p\ge1/2$. Define

$$
H=\frac{k}{\sqrt q}\sqrt{\cosh(R^2/k)-1}.
$$

If $H-B\to c$, the limiting minimax power is $\mathcal P_\alpha(c)$. In particular the center of the transition is

$$
R^2=k\,\operatorname{arcosh}\!\left(1+\frac{2q\log p}{k^2}\right).
$$

This includes supports just below $\sqrt p$ by subpolynomial factors. For $k\sim d\sqrt{q\log p}$, $0<d<\infty$, the ratio of this value of $R^2$ to $\sqrt{q\log p}$ tends to $d\,\operatorname{arcosh}(1+2/d^2)$. For unrestricted $k=q$, the sharp power coordinate reduces near the transition to

$$
H-B=\frac{R^2}{\sqrt{2q}}-\sqrt{2\log p}+o(1).
$$

The known-index experiment instead has power $\bar\Phi(z_{1-\alpha}-h)$ when $R^2/\sqrt{2q}\to h$. One must account for the extra search even though the row statistics share most of their data.

### B. A fixed number of other loadings

For any fixed $k\ge1$, if $R-\sqrt{2(k+1)\log p}\to c$, the limiting minimax power is $\mathcal P_\alpha(c)$. The extra one in $k+1$ accounts for the unknown center. With $k=1$ this is a search over unordered pairs. Its boundary is $2\sqrt{\log p}$ in $R$.

### C. Growing sparse supports

Suppose $k\to\infty$, $\log k/\log p\to1-\beta$ with $1/2<\beta\le1$. Put

$$
\rho(\beta)=
\begin{cases}
\beta-1/2 & 1/2<\beta\le3/4,\\
(1-\sqrt{1-\beta})^2 & 3/4<\beta\le1 .
\end{cases}
$$

The limiting minimax power is $\alpha$ if $\limsup R^2/(2k\log p)<\rho(\beta)$ and one if $\liminf R^2/(2k\log p)>\rho(\beta)$. These are first-order statements. A [sharp critical window](hub-window.md) is available when $\log k=o(L^{1/7})$. The curve is the classical [Ingster–Donoho–Jin sparse normal means boundary](https://arxiv.org/abs/math/0410072). In this range one can absorb the cost of searching over $p$ centers by using stringent thresholds on counts of large correlations. For $\beta=1$ use sums of the largest squared correlations instead.

## 3. Proof map

* [The test](hub-test.md) scans rows of the sample correlation matrix. It uses the largest pair, the largest few squared correlations in each row, exceedance counts, and a family of sums of hyperbolic cosines including a quadratic limit. The largest pair supplies a level-$\alpha$ baseline. The other components have vanishing null rejection probability at their asymptotic thresholds. After conditioning on the factor and hub, almost all columns still supply independent noise directions for that baseline.
* [The dense lower bound](hub-dense.md) mixes signed supports and the unknown hub. A direct second moment loses the sharp constant. Truncating a different statistic for each possible center restores it. Cross terms involve two different candidate centers with a shared pool of variables. Their tilted Gaussian laws yield asymptotically independent scores. The calculation retains the covariance perturbation among the remaining coordinates.
* [The sparse lower bounds](hub-sparse.md) use truncation on shared subsets for fixed $k$ and a reduction to a sparse normal vector for growing $k$. The latter reduction alone cannot recover the price of an unknown center.

Detection does not require recovering the hub. The [identification theorem](hub-id.md) quantifies the difference for one guess and for lists. These results concern a sequence of increasingly localized Gaussian factors and do not give a general rule for determining the number of factors.

## 4. Numerical comparison

[simulate_hub.py](simulate_hub.py) used $n=256$, $p=128$, $\theta=5$ and equal magnitudes on the $k$ other coordinates. We rescaled columns to unit population variances. Each method used its own upper 5% rank against the same 3,999 simulated null matrices, reused across trials. Entries are rejections out of 2,000 fresh samples per row.

| Other loadings | $R$ | $\delta$ | Combined | Largest pair | Largest row sum of squares |
| ---: | ---: | ---: | ---: | ---: | ---: |
| Null | 0 | 0 | 77 | 85 | 89 |
| 1 | 4.50 | 0.019046 | 804 | 906 | 138 |
| 3 | 6.25 | 0.036855 | 1,030 | 881 | 341 |
| 16 | 7.25 | 0.049707 | 668 | 203 | 729 |
| 127 | 7.25 | 0.049707 | 466 | 121 | 724 |

The combined scan won at three other loadings. It lost to the quadratic scan by nearly 13 percentage points with all 127 loadings. The asymptotic guarantees do not establish finite-dimensional dominance. The table is conditional on a common reference sample. A pilot motivated including a separate quadratic tail bound. These counts use a fresh seed.

## 5. Literature and scope

[Hero and Rajaratnam](https://arxiv.org/abs/1109.6846) study screening for high-degree nodes in partial correlation graphs. [Recent graphical-model work](https://arxiv.org/abs/2505.23707) also addresses hub detection. The task here is global testing of a rank-one covariance model under arbitrary diagonal rescaling. [Arias-Castro, Bubeck and Lugosi](https://arxiv.org/abs/1202.5536) study structured positive correlations. Allowing signed loadings and searching for a dominant coordinate changes the least favorable mixtures. Related work includes [coherence limits](https://arxiv.org/abs/1102.2925), [Rao's score statistic](https://arxiv.org/abs/1701.07249), [submatrix detection](https://arxiv.org/abs/1109.0898), [sparse spike detection](https://pmc.ncbi.nlm.nih.gov/articles/PMC4527666/) and [sparse matrix testing](https://arxiv.org/abs/1801.00518). The role of coherence, sparse normal means theory, mixture second moments and truncation all have precedents. These hand proofs are research drafts. We have not established priority for the comparisons or boundaries.
