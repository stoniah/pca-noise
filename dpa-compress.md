# Compressing the variance distribution in deterministic parallel analysis

**Research draft · 30 December 2026**

[Full DPA fluctuation laws](dpa.md) · [Local power](dpa-local.md) · [Implementation](dpa.py) · [Checks](check_dpa.py)

For independent Gaussian noise, approximating the fitted variance distribution by 100 equally weighted interior quantiles can make the probability of retaining a component tend to **one**. This can happen when every population variance lies between 1 and 1.01. Here is a counterexample and a deterministic alternative with a relative error bound for arbitrary nonnegative inputs.

## What is being computed?

For a real $n\times p$ matrix $X$, put $t_j=\|X_j\|^2/n$, $V=\max_j t_j$. On the covariance eigenvalue scale the upper edge used by [Dobriban and Owen, Sections 3 and 7.1](https://arxiv.org/pdf/1711.04155) is

$$
b(t)=\min_{q>V} F(q),\qquad
F(q)=q+\frac1n\sum_{j=1}^p \frac{qt_j}{q-t_j}.
$$

This is their equation after substituting $q=-1/v$. Use zero when all columns vanish. For $V>0$, $F'$ increases strictly from negative infinity to one. The uninflated rule retains a component when its sample covariance eigenvalue exceeds $b(t)$.

In the public MATLAB code at revision [3d78c1b](https://github.com/dobriban/DPA/tree/3d78c1be3493f620bafbb3cbc25c239cd351b639/Code), the nondeflated branch of [ddpa.m](https://github.com/dobriban/DPA/blob/3d78c1be3493f620bafbb3cbc25c239cd351b639/Code/ddpa.m) compares squared singular values with an edge computed using column squared lengths. Dividing both by $n$ gives our convention by homogeneity. That branch makes the direct comparison even when an extra margin argument is supplied. [upper_edge.m](https://github.com/dobriban/DPA/blob/3d78c1be3493f620bafbb3cbc25c239cd351b639/Code/upper_edge.m) calls [thin.m](https://github.com/dobriban/DPA/blob/3d78c1be3493f620bafbb3cbc25c239cd351b639/Code/thin.m) when $p>100$. The reduced distribution has $K=100$ equal weights at [MATLAB quantiles](https://www.mathworks.com/help/matlab/ref/quantile.html) with probabilities $j/(K+1)$ for $1\le j\le K$. The aspect ratio stays $p/n$. Our analysis concerns this mathematical approximation, with accurate root finding. We inspected the source and implemented the formulas independently in Python. We did not run MATLAB.

## Two failure regimes

**A positive fraction of slightly larger variances.** Fix $p/n\to\gamma\in(0,\infty)$ and $0<f<1/(K+1)$. Take independent columns of iid centered Gaussian noise with variance $1+\eta$ in $\lfloor fp\rfloor$ columns and variance one elsewhere, for any fixed $\eta>0$. There is no common factor.

All sample variances differ from their population values by $o_{\mathbb P}(1)$ uniformly, by chi-square tails. All $K$ quantiles converge to one. Hence the reduced edge tends to $b_0=(1+\sqrt\gamma)^2$, by monotonicity and homogeneity.

To bound the observed eigenvalue from below, couple $X=G\operatorname{diag}(\sqrt{v})$ using white Gaussian $G$. Evaluate $XX^\top/n$ on the leading left singular vector of $G$. With $h$ the associated right singular vector this gives

$$
\lambda_{\max}(XX^\top/n)\ge\lambda_{\max}(GG^\top/n)
\left(1+\eta\sum_{j:\,v_j>1}h_j^2\right)
\ \longrightarrow\ b_0(1+f\eta)
$$

in probability for the right side, by the white Wishart edge and the uniform spherical law of $h$ up to sign. This strictly exceeds the reduced edge. The full empirical edge stays separated from $b_0$ too. Jensen's inequality for the convex summand in $t_j$ gives $b(t)\ge\bar t(1+\sqrt{p/n})^2$. The example permits $K=100$, $f=1/200$ and $\eta=0.01$. The gap is tiny for these parameters. The limit gives no useful sample size for seeing it.

**One isolated variance.** Take a single column of variance $t>1+\sqrt\gamma$ and all others of variance one. Even if $K\to\infty$ with $K=o(p)$, eventually the largest quantile omits the entire exceptional column with high probability. The reduced edge still tends to $b_0$. The observed eigenvalue tends to $t+\gamma t/(t-1)>b_0$ by the [spiked covariance law](https://arxiv.org/abs/1810.10427). Now the full edge has this same outlier limit and its selection probability is given by the [fluctuation calculation](dpa.md). This example falls outside assumptions requiring the largest variance to approach the endpoint of the limiting variance distribution. The first example satisfies that particular requirement.

Both results concern the raw threshold or a vanishing relative inflation. They do not address every fixed safety margin, deflation, or a setting where one deliberately wants to select individual high-variance coordinates.

## A uniform relative error bound with few nodes

Keep **one maximum** of weight one in count units. Let $h=V/\sqrt n$. Group all remaining points by gap $V-t_j$ in

$$
[0,h),\quad [h,2h),\quad [2h,4h),\ldots
$$

through $V$, including the last endpoint in the bin starting there if necessary. Replace each nonempty group by its positive $k$-node Gaussian quadrature rule, matching moments up to degree $2k-1$ and preserving its total count. Retain the distinct atoms with their multiplicities if there are at most $k$. Use the same $n$ in the weighted sum. This needs at most $1+k(2+\lfloor\log_2\sqrt n\rfloor)$ nodes.

**Proposition.** For $k\ge1$ put $e=3^{1-2k}$. In exact arithmetic the compressed edge satisfies

$$
\frac{1-e}{1+e}\, b(t)\ \le\ b_{\rm comp}\ \le\ b(t).
$$

Thus $O(\log n\log(1/\epsilon))$ nodes suffice for relative error $\epsilon$ for $n\ge2$ and $\epsilon\le1/2$. This includes accuracy finer than $n^{-2/3}$ with order $\log^2 n$ nodes for bounded edges.

**Proof.** Both minimizing coordinates satisfy $q-V\ge h$ by the derivative equation

$$
1=\frac1n\sum_j w_j\frac{t_j^2}{(q-t_j)^2}
$$

and the retained maximum. For each such $q$, let $c$ be the midpoint of a group's variance interval, clipped to $[0,V]$ before taking the midpoint. Throughout it $|t-c|/(q-c)\le1/3$. For the top interval this follows from $q-V\ge h$. For later intervals the width is at most the minimum gap to $V$.

For $f_q(t)=qt/(q-t)$ the polynomial

$$
P_q(t)=\frac{qt}{q-c}\sum_{l=0}^{2k-2}\left(\frac{t-c}{q-c}\right)^l
$$

has degree at most $2k-1$ and $|P_q-f_q|\le e f_q$. The two positive measures agree on this polynomial, so the quadrature sum is at least $(1-e)/(1+e)$ times the original sum. It is also at most the original sum. Indeed the Hermite interpolation polynomial matching $f_q$ and its first derivative at all $k$ nodes lies below $f_q$ throughout the interval, by the nonnegative derivative of order $2k$ and the squared nodal product in the remainder. Integrate and use exactness. Add the common terms and minimize on $q\ge V+h$ to finish.

For completeness, the quadrature can be obtained by compressing multiplication by $t$ to polynomials of degree below $k$ in the empirical inner product. The eigenvalues lie in the group's convex hull. Use the squared coordinates of the normalized constant in that eigenbasis times the group count as weights. Powers through $k-1$ applied to the constant are unchanged and the $k$th power is projected. Splitting any exponent up to $2k-1$ into two such powers proves moment matching. The constant generates the space, so weights are positive and eigenvalues distinct when there are at least $k$ support points.

This uses classical Gauss quadrature and polynomial approximation of a Stieltjes kernel. See also [rational Gauss rules for matrix functionals](https://www.math.kent.edu/~reichel/publications/stieltjes.pdf). The specific use of the largest pole and derivative bound protects the DPA minimization. Priority is unresolved.

## Computation

```python
from dpa import compress, edge

t = [1.0]*999 + [3.0]
nodes, counts = compress(t, n=1000, order=8)
print(edge(t, 1000)[0], edge(nodes, 1000, counts)[0])
```

[dpa.py](dpa.py) uses a reorthogonalized polynomial basis and a symmetric eigensolver. Floating-point rank truncation, summation and root errors are outside the proposition. Compression requires processing all columns at least once. For a single edge a direct vectorized solve may be faster. The bound controls the threshold, with no promise that an arbitrarily close decision is preserved. One can recompute the full edge near a tie.
