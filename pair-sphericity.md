# Sphericity from one Gaussian vector with a sparse projection basis

**Research draft · 30 December 2026**

[Lower bound and likelihood proof](polar-mixture.md) · [Unrestricted designs](one-gaussian.md) · [Test code](pair_sphericity.py) · [Checks](check_pair.py) · [Simulation](simulate_pair.py)

See also the [independent likelihood audit](polar-audit.md) and the [limiting minimax power for a fixed family of designs](polar-power.md).

The [upper bound audit](sparse-audit.md) independently checks the variance, scale correction and width dependence. The [leverage test](leverage-test.md) sharpens the low-codimension bound without any sparsity assumption.

The [fixed-width extension](sparse-frames.md) proves the same rate for any fixed upper bound of at least two nonzeros per row. The [fourth-moment extension](fourth-match.md) gives conditions for retaining the rate beyond Gaussian noise and a counterexample to Gaussian calibration.

How much can we learn about the covariance from just one Gaussian residual vector? We give a sharp worst-design detection rate for a class of known projections. It differs from the rate with two centered observations. The hard examples exploit the unequal positive and negative spectral energies of a graph.

The test uses a weighted fourth-degree polynomial of the residuals. Choosing the weights is a deterministic convex problem that uses the design and a target distance. A weighted cube inequality from spectral graph theory controls the power. The [companion proof](polar-mixture.md) constructs alternatives whose random diagonal variances partially cancel the evidence left by random correlations.

## 1. Statement

Observe $y=P z$ for a fixed known rank-$r$ orthogonal projection $P=UU^\top$ in $n$ rows with $U^\top U=I_r$. The raw entries $z_i$ are independent $N(0,v_i)$, $0<a\le v_i\le b$ with $a<b$. Equivalently observe

$$
x=U^\top y\sim N(0,\Sigma),\qquad \Sigma=U^\top\operatorname{diag}(v)U.
$$

Put $\lambda=\operatorname{tr}(\Sigma)/r$, $S=\Sigma-\lambda I$, and $H=\|S\|_F^2/r$. Test $H=0$ with an unknown common scale. Measure separation in **mean squared eigenvalue deviation** $H$. A design in our class comes with a basis $U$ in which each row uses at most two coordinates. A row can have unequal coefficients, a single nonzero or none at all. The projection $P$ itself can have many nonzeros.

**Theorem.** For $n\ge r\ge8$, the minimax separation over this class has order

$$
\boxed{\displaystyle
r^{-1/2}+\min\{(n-r)^{7/13}/r,\ r^{-3/10}\}.}
$$

Fix positive error budgets $\alpha,\beta$ with $\alpha+\beta<1$. A test with size at most $\alpha$ has miss probability at most $\beta$ above a sufficiently large constant times this rate, uniformly in the design and variances. At a sufficiently small constant no test can do so. Constants may depend on $a,b,\alpha,\beta$. Both assertions also hold with two independent Gaussian replicates sharing an arbitrary unknown mean and the same covariance, using their normalized difference for the upper bound.

| Extra rows $n-r$ | Order of separation in $H$ |
| --- | --- |
| At most $r^{13/14}$ | $r^{-1/2}$ |
| Between $r^{13/14}$ and $r^{13/10}$ | $(n-r)^{7/13}/r$ |
| At least $r^{13/10}$ | $r^{-3/10}$ |

At $n=2r$ the rate is $r^{-6/13}$. With [two centered samples](replicates.md) the corresponding rate is $r^{-1/2}$. The one-vector problem has strictly larger worst-case separation here. The loss is present even with the sparse basis restriction.

The [lower bound](polar-mixture.md) holds for the unrestricted problem as well. At large row counts this leaves a gap between $r^{-3/10}$ and the earlier [general upper bound](one-gaussian.md) of $r^{-1/4}$. The result concerns testing. Estimating $H$ itself can require far more information.

## 2. A positive-part bound for squared covariance entries

Write $W_{ij}=S_{ij}^2$. For the moment all we use is that $W$ belongs to the symmetric box

$$
0\le W_{ij}\le (b-a)^2 K_{ij}^2,\qquad K=|U|^\top |U|
$$

with entrywise absolute values. Indeed $S=U^\top\operatorname{diag}(v-\lambda)U$. The box is convex and does not require $W$ to be positive semidefinite. For any matrix in this box let

$$
M=\sum_{ij}W_{ij},\quad W=P_+-P_-,\quad J=\|P_+\|_F,\quad p_i=(P_+)_{ii},
$$

where $P_+,P_-$ are its positive and negative spectral parts, both positive semidefinite. In the actual experiment $M=rH$.

**Lemma.** With $C$ depending only on the variance bounds, every matrix in the box satisfies

$$
M\le C r^{7/10}J^{3/5},\qquad
M\le \sqrt{2r}\,J+C(n-r)^{7/13}J^{12/13}. \tag{1}
$$

The first bound also holds when each basis row has at most a fixed number $s$ of nonzeros, with a constant depending on $s$.

### A cubic inequality

We adapt the weighted entrywise cube in [Correia, Lemma 2.1](https://zenodo.org/records/25261405) to a nonnegative symmetric matrix with possible diagonal entries. The graph exponent motivating that argument is [Zhang's Conjecture 7.5](https://arxiv.org/abs/2409.15504). We use the weighted inequality for a statistical problem, with a separate constraint on the matrix of entrywise square roots.

In the cited proof for simple graphs the weighted cubic sum uses absolute entries of the **positive spectral part**. The Schur cube of the negative part bounds deficits on graph edges. We reuse this argument directly, adding an elementary cubic bound to control entries of $W$ itself. We claim no new graph inequality.

When $p_i=0$, both spectral parts have zero row there by $W_{ii}\ge0$ and positive semidefiniteness. Omit those rows. The entrywise cube of $P_-$ is positive semidefinite by the Schur product theorem. Evaluate it at the vector with entries $1/\sqrt{p_i}$. The weighted absolute cubes of its negative-base entries sum to at most the corresponding positive-base sum. Every positive entry of $P_-$ is at most the corresponding entry of $P_+$. Also $|(P_+)_{ij}|\le\sqrt{p_i p_j}$. Thus, using $W_{ij}\le |(P_+)_{ij}|+\max(0,-(P_-)_{ij})$,

$$
F:=\sum_{ij}\frac{W_{ij}^3}{\sqrt{p_i p_j}}
\le 8\sum_{ij}\frac{|(P_+)_{ij}|^3}{\sqrt{p_i p_j}}\le 8J^2 .
$$

### Bringing in the design

Let $R_{ij}=\sqrt{W_{ij}}$. For each vector $u$, Cauchy–Schwarz on the at most $s$ entries of each row gives $\||U|u\|^2\le s\sum_{ij}U_{ij}^2u_j^2=s\|u\|^2$. Consequently $0\le R\le (b-a)K$ entrywise implies $\|R\|_{\rm op}\le s(b-a)$ by taking absolute values in the Rayleigh quotient. Hence

$$
L:=\sum_{ij} R_{ij}p_i p_j\le s(b-a)J^2,\qquad
\sum_{ij}R_{ij}\le s(b-a) r .
$$

Hölder gives the first inequality in (1),

$$
M\le F^{1/5}L^{1/10}\left(\sum R_{ij}\right)^{7/10}.
$$

For any set of $m$ ordered entries the same calculation with different exponents gives

$$
\sum_{\rm set} W_{ij}\le F^{4/13} L^{2/13} m^{7/13}. \tag{2}
$$

The factors $p_i p_j$ cancel in both products.

For $s=2$, form the graph on the $r$ basis coordinates with an edge whenever two coordinates occur together in a row of $U$. Each edge needs at least two such rows, since the columns are orthogonal. A connected component with $l$ vertices and $e$ edges uses $u\ge l$ nonzero rows by rank and $u\ge2e$ by the edge count. When $l\ge3$ we have $u-l\ge l-2\ge l/3$. Thus $l+2e\le l+u\le7(u-l)$. The total possible number of ordered entries of $W$ in these components, including the diagonals, is at most $7(n-r)$. Apply (2).

The sum over components of size one or two is the inner product of $W$ with the block matrix of ones on each such component and zeros elsewhere. That matrix is positive semidefinite with Frobenius norm at most $\sqrt{2r}$. Dropping $-P_-$ bounds the sum by $\sqrt{2r}J$. This proves (1).

## 3. Choosing a weight before seeing the vector

For a target $m_0>0$ restrict the box to $\sum W_{ij}\ge m_0$. An empty set means the alternative is empty. Otherwise take a minimizer $W_*$ of $\frac12\|(W_*)_+\|_F^2$ over this compact convex set. Set

$$
C=(W_*)_+/\|(W_*)_+\|_F .
$$

The denominator is positive since the all-ones vector has positive quadratic form. The minimized function is half the squared distance to the negative semidefinite cone. Its gradient at $W$ is $W_+$, including at a singular matrix. This follows by comparing squared distances using the two nearest points before and after a perturbation and using continuity of projection. The first-order condition gives

$$
\langle C,W\rangle\ge\|(W_*)_+\|_F\qquad\text{for every allowed }W .
$$

For any fixed $K_0>0$, (1) guarantees this right side exceeds $K_0$ when $m_0$ is a sufficiently large constant times

$$
\sqrt r+\min\{(n-r)^{7/13},r^{7/10}\}.
$$

Indeed substitute $J\le K_0$ in both inequalities. The weight depends on the basis, bounds and target. Optimizing on the observed vector would invalidate the calibration below.

## 4. A quartic test with unknown scale

For a fixed positive semidefinite $C$ of Frobenius norm one let $d=\operatorname{diag} C$ denote its diagonal vector, $z_t=x^{\circ2}-t\mathbf1$, and

$$
T(t)=z_t^\top C z_t-4t\,d^\top z_t-2t^2\operatorname{tr} C,\qquad
\widehat\lambda=\|x\|^2/r .
$$

Reject for large $T(\widehat\lambda)/\widehat\lambda^2$. Use zero on the probability-zero event $\widehat\lambda=0$. Under a spherical Gaussian null its law is exactly the law obtained by using independent standard normals. One can use the upper reference quantile or a plus-one Monte Carlo rank.

**Mean and variance at the true scale.** Let $u=\operatorname{diag} S$ and $D=u^\top C u$. Gaussian pairings yield

$$
\mathbb E T(\lambda)=D+2\langle C,W\rangle,\qquad
\operatorname{Var}T(\lambda)\le C_b(1+D). \tag{3}
$$

For the mean, the covariance of the squared coordinates is $2(\Sigma\circ\Sigma)$. Subtracting the diagonal corrections leaves $2(S\circ S)$ in the contraction. For the variance use the Gaussian Poincaré inequality with $\|\Sigma\|_{\rm op}\le b$. The gradient is $4x\circ(C z_\lambda-2\lambda d)$. The deterministic part $Cu-2\lambda d$ has squared norm at most $2D+8b^2$ since $C^2\preceq C$ and $\|d\|\le1$. For the random part, each row $v$ of $C$ gives a centered Gaussian quadratic form $v^\top(x^{\circ2}-\operatorname{diag}\Sigma)$ with fourth moment at most $C_b\|v\|^4$. Indeed diagonalize $\Sigma^{1/2}\operatorname{diag}(v)\Sigma^{1/2}$, of Frobenius norm at most $b\|v\|$, and expand the fourth moment of the resulting sum of independent centered chi-squares. Cauchy–Schwarz with $\mathbb E x_i^4\le3b^2$ and summation over rows prove the variance bound.

**Scale substitution.** With $\Delta=\widehat\lambda-\lambda$, direct expansion gives

$$
T(\widehat\lambda)-T(\lambda)
=-2\Delta\mathbf1^\top C z_\lambda-4\Delta d^\top z_\lambda
+\Delta^2(\mathbf1^\top C\mathbf1+2\operatorname{tr} C).
$$

For any prescribed small failure probability, $|\Delta|\le c/\sqrt r$ with high probability by the variance of a Gaussian squared norm. Also the covariance of $z_\lambda$ has operator norm at most $2b^2$ by the same quadratic form argument. Thus $\mathbf1^\top C z_\lambda$ is bounded in absolute value by $c\sqrt r+\sqrt{rD}$ with high probability, since $\|C\mathbf1\|\le\sqrt r$ and $|\mathbf1^\top C u|\le\sqrt{rD}$. Likewise $|d^\top z_\lambda|\le c+2b\sqrt r$. The last coefficient is at most $r+2\sqrt r$. These estimates give

$$
|T(\widehat\lambda)-\mathbb E T(\lambda)|\le c'(1+\sqrt D)
$$

outside a set of arbitrarily small fixed probability, uniformly over covariance matrices in the model. We included the fluctuation in (3). All constants can depend on that probability and the variance bounds.

Under the null $D=0$ and $W$ is the zero matrix. The score therefore has bounded upper quantiles since $\widehat\lambda\ge a/2$ with high probability for large $r$. Under the alternative $\widehat\lambda\le2b$ with high probability. Taking $K_0$ sufficiently large works for every $D\ge0$, since $D+2K_0-c'(1+\sqrt D)$ tends uniformly to infinity. This proves power for the upper quantile test. A finite number of small ranks can be covered by enlarging the separation constant, using boundedness of $H$.

For $N+1\ge 2/\alpha$ independent-reference ranks, use $p=(1+\#\{T_{\rm ref}^{\rm scaled}\ge T_{\rm obs}^{\rm scaled}\})/(N+1)$ with $N$ simulations. Exchangeability gives size at most $\alpha$. Choose the fixed high quantile in the power proof to leave null tail at most $\alpha\beta/4$. If the observed score exceeds that quantile, failure requires at least $\alpha N/2$ simulated scores above it. Markov's inequality bounds this probability by $\beta/2$. Spend the other half of the miss budget on the observation. The [Gaussian graph mixture](polar-mixture.md) supplies the matching lower bound. $\square$

## 5. Computation and checks

[pair_sphericity.py](pair_sphericity.py) alternates projection onto the negative semidefinite cone with projection onto the box with a mass constraint. This is a unit gradient step followed by feasible projection. The program reports two diagnostics. For the proposed $C$, sorting its entries and filling the cheapest allowed positions gives the minimum of $\langle C,W\rangle$. This is a lower bound on the optimum positive-part norm, and every feasible norm gives an upper bound. Symmetry is preserved in the linear minimization by averaging an optimizer with its transpose. These are floating-point diagnostics. A fixed iteration count has no asserted uniform power guarantee. Any prespecified weight retains Monte Carlo validity under the Gaussian null.

```python
import numpy as np
from pair_sphericity import design_weight, pvalue

rng = np.random.default_rng(216)
u = np.eye(40)
c, lower, upper = design_weight(u, mass=4, width=1)
x = rng.standard_normal(40)
print(lower, upper, pvalue(x, c, rng=rng, draws=199))
```

[Simulation](simulate_pair.py) used rank 384 and repeated complete graphs of size $k$. Each edge uses rows $(e_i\pm e_j)/\sqrt{2(k-1)}$. Under the alternative the plus and minus rows have raw variances 1.5 and 0.5. The residual covariance has diagonal one and off-diagonal $0.5/(k-1)$ within each block. Thus $H=0.25/(k-1)$. The optimizing weight at this target is constant on each complete block, with zero elsewhere. Indeed spreading the required mass uniformly over these blocks is feasible, positive semidefinite and attains the all-ones block lower bound by Cauchy–Schwarz.

We compared the score to [the marginal fourth-moment proxy](one-gaussian.md) using the sample scale for both and Gaussian calibration with 19,999 shared references. Each count is out of 10,000 fresh trials at 5%.

| Block size | Null, weighted / proxy | Alternative, weighted / proxy |
| --- | ---: | ---: |
| 2 | 505 / 536 | 4,301 / 7,457 |
| 4 | 515 / 515 | 1,288 / 1,288 |
| 8 | 484 / 474 | 741 / 651 |

The weighted test lost substantial power at block size two. At four the proxy's extra marginal fourth-power term cancels, leaving the same ranking. The theorem concerns worst-case rates, and the conservative box can lose information about a particular design.

[Independent checks](check_pair.py) verify the weighted inequalities on 300 numerical matrices, the direct pair score and reference rank, and the covariance compression in the polar construction. The general proofs are by hand. Prior work includes [Li and Yao](https://doi.org/10.1016/j.ecosta.2018.01.001) on residual heteroskedasticity, [Dobriban et al.](https://arxiv.org/abs/1807.00347) on the squared projection and [Cai and Ma](https://arxiv.org/abs/1205.4219) on minimax Gaussian covariance testing. The specific issue here is one observation with known compression of bounded diagonal noise. Priority remains unresolved.
