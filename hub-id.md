# Can we identify the variable carrying most of a factor?

**Research draft · 30 December 2026**

[Allowing abstention under the null](hub-flips.md)

[Detection model](hub.md) · [Selector and proof](hub-id-scan.md) · [Fixed supports](hub-id-small.md) · [Growing supports](hub-window.md) · [Code](hub_id.py) · [Checks](check_hub_id.py)

A factor can be detectable even when the data give exactly the same evidence for either of two variables being its dominant coordinate. Does this symmetry fully explain the gap between detecting a factor and identifying that coordinate?

There is an additional loss when **two other coordinates** may load on the factor. At the center of the detection transition, the best worst-case chance of naming the dominant variable is about **45.44%**. The elementary symmetry and search bounds each give 50%. The extra loss arises when the strongest correlation is near the largest noise correlation in the entire matrix, while the next one is near the largest noise correlation in a single row.

## 1. Model and answers

We use the [unknown-coordinate model](hub.md). Observe $n$ iid centered real Gaussian rows of dimension $p$, $q=p-1$, $q/n\to\gamma\in(0,\infty)$. Under the factor alternative the covariance is

$$
D(I+\theta vv^\top)D,\qquad
v=\sqrt{1-\delta}\,e_i+\sqrt\delta\,u,\quad
\|u\|=1,\quad u_i=0,\quad\|u\|_0\le k .
$$

Here $\theta>0$ is fixed, $\delta\to0$, $D$ is arbitrary positive diagonal, and $1\le k\le q$. The hub $i$ is defined **before** the nuisance rescaling. Call the other active coordinates leaves. Set

$$
L=\log p,\qquad B=\sqrt{2L},\qquad
R^2=\frac{n\theta^2\delta(1-\delta)}{1+\theta(1-\delta)} .
$$

A selector names one index or gives a list of at most two indices. Success means that $i$ is included. We maximize the minimum success probability over $i,u,D$. Randomization is allowed. The selector acts under the alternative and always gives an answer. Testing whether a factor is present is a separate problem.

**Theorem.** The following are the limiting minimax success probabilities. The [same rule](hub-id-scan.md) attains all entries without knowing $\theta,\delta,k$ or $D$. It gives an ordered pair, using the first index as the single answer. Here $\Phi$ and $\phi$ denote the standard normal cdf and density.

| Regime | One index | List of two |
| --- | ---: | ---: |
| $k=1$ | $\Phi(c)/2$ | $\Phi(c)$ |
| $k=2$ | $J(c)$ | $\Phi(c)$ |
| Fixed $k\ge3$ | $\min\{1/2,\Phi(c)\}$ | $\Phi(c)$ |
| Slowly growing $k$ as below | $\min\{1/2,\Phi(c)\}$ | $\Phi(c)$ |
| Many loadings as below | $\min\{1/2,\Phi(c)\}$ | $\Phi(c)$ |

The list column stays the same for any fixed list length at least two. The definition of $c$ depends on the regime. Limits $c=\pm\infty$ are allowed.

* **Fixed $k$.** Take $R-\sqrt{k+1}\,B\to c$. For two leaves, $J(c)$ is the infimum over $y\in\mathbb R$ of
  $$
  \int_y^\infty \phi(z)\Phi\!\left(\frac{\sqrt3 c+z}{\sqrt2}\right)dz
  +\frac12\Phi(y)\Phi\!\left(\frac{\sqrt3 c+y}{\sqrt2}\right).
  $$
  For finite $c$ the minimum is unique and strictly below $\min\{1/2,\Phi(c)\}$. Use $J(-\infty)=0$, $J(+\infty)=1/2$. [Proof and least favorable loadings](hub-id-small.md).
* **Slowly growing $k$.** Suppose $k\to\infty$ and $\log k=o(L^{1/7})$. For standard normal $G$ define $M(a),V(a)$ as the mean and variance of $((G+a)^2-B^2)_+$. Solve $kM(a_*)=B^2$ for the positive root. Use
  $$
  \frac{R-\sqrt k\,a_*}{\sqrt{V(a_*)}/M'(a_*)}\to c.
  $$
  The [window theorem](hub-window.md) also gives the sharp limiting detection power $\alpha+(1-\alpha)\Phi(c)$ at level $\alpha$ in this regime. The first-order sparse boundary alone misses the centering change when many individual correlations fall below the noise cutoff.
* **Many loadings.** Suppose $\liminf\log k/L\ge1/2$. Take
  $$
  \frac{k}{\sqrt q}\sqrt{\cosh(R^2/k)-1}-B\to c .
  $$
  This includes the unrestricted case $k=q$. See [the lower bound](hub-dense.md) and [attainment](hub-id-scan.md).

**Growing sparse supports outside those windows.** For $\log k/L\to1-\beta$, $1/2<\beta\le1$, $k\to\infty$, use the [sparse boundary](hub.md) $\rho(\beta)$. If $\limsup R^2/(2kL)<\rho(\beta)$, both success probabilities tend to zero. If $\liminf R^2/(2kL)>\rho(\beta)$, they tend to $1/2$ and one respectively. Outside the slowly growing regime we leave the critical window open.

## 2. Why lists matter

For every $k$, the class permits $u$ supported at just one coordinate. Rescale to unit marginal variances. Swapping the two active coordinates leaves the entire Gaussian distribution unchanged. Any single answer has worst-case success at most one half, even with arbitrarily many observations at fixed nonzero $\delta<1/2$. This uses the **at most** support condition and arbitrary diagonal scales.

A second obstruction is searching over $p$ possible centers. Under the hard priors a fraction $\Phi(-c)$ of the alternative mass cannot be assigned even to a bounded list. A list of two attains the complementary probability. When $k=1$ the symmetry persists on all the recoverable mass. With two leaves, part of that mass gives a visible pair but no usable evidence for its orientation. When $k\ge3$ is fixed, several secondary correlations give enough extra opportunities to compensate for the ambiguous cases in the worst-case bound. These are minimax statements. Individual alternatives can be much easier.

## 3. Reproduction and limitations

```python
from hub_id import two_leaf_optimum, growing_window

print(two_leaf_optimum(0.0))  # y and success at the two-leaf transition
print(growing_window(10000, 25))  # formal center and width in R
```

The least favorable offset at $c=0$ is $y=0.9903791\ldots$ and the success probability is $0.45443178\ldots$. [Direct Gaussian simulation](simulate_hub_id.py) of the limiting decision with 500,000 independent draws gave 0.454024. The growing-support formula is asymptotic. The numerical helper evaluates the moment equations at finite arguments without asserting that such dimensions are in the asymptotic range.

The same script generated actual matrices at $n=256,p=128,\theta=5$ with unit population variances, random column permutations and 2,000 trials per row. The first five rows use the theoretical centers $c=0$. The pair of projected amplitudes for the two-leaf critical configuration is $(\sqrt{3B^2-(B-y)^2},B-y)$. The comparison ranks rows by sums of squared correlations. Counts include the selector's randomization.

| Leaves | $R$ | Selector first | Selector list | Quadratic first | Quadratic list |
| --- | ---: | ---: | ---: | ---: | ---: |
| One | 4.4055 | 586 | 1,101 | 139 | 243 |
| Two equal | 5.3956 | 915 | 1,257 | 331 | 523 |
| Two critical | 5.3956 | 865 | 1,481 | 305 | 499 |
| Three equal | 6.2303 | 1,155 | 1,432 | 633 | 874 |
| All 127 equal | 7.0240 | 671 | 773 | 1,104 | 1,326 |
| One strong | 10 | 1,012 | 1,912 | 945 | 1,759 |

The simple quadratic ranking did substantially better on the dense example. The asymptotic rule pays large penalties at these dimensions. The table covers individual alternatives and is not an estimate of the minimax envelope. With one strong leaf the paired answers are intrinsically ambiguous, and the Monte Carlo fraction for the first answer can fluctuate above half.

## 4. Prior work

The distinction between estimating a factor structure and identifying its parameters is classical. Related statistical targets include [hub screening](https://arxiv.org/abs/1109.6846), [precision-matrix hub detection](https://arxiv.org/abs/2505.23707), [pivotal variable selection](https://arxiv.org/abs/2112.15042) and [submatrix recovery](https://arxiv.org/abs/1303.5647). [Recent graph testing work](https://arxiv.org/abs/2610.41995) studies detection thresholds for signals on unknown subgraphs. Here the unknown diagonal scaling, probability of covering one specific index, and the possibility of listing both orientations affect the answer. These are hand proofs, with computational checks of selected steps. Priority remains unresolved.
