# Lower bounds for sparse loadings around an unknown coordinate

**Research draft · 30 December 2026**

[Model and detection theorem](hub.md) · [Test](hub-test.md) · [Many loadings](hub-dense.md)

We prove the upper bounds on minimax power in regimes B and C. Write $q=p-1$, $L=\log p$ and use the signal parameter $R$ in the theorem. Throughout the lower bounds a prior may put all its mass on positive loadings of equal magnitude, even though the test must handle arbitrary signs and magnitudes.

## 1. Fixed number of leaves

Suppose $k\ge1$ is fixed, $b_*=\sqrt{2(k+1)L}$ and $R-b_*\to c<+\infty$, including $c=-\infty$. Choose the center uniformly and then choose a uniform $k$-subset of the other coordinates. Let $S$ denote the resulting star with center distinguished and undirected edge set $E(S)$. Let $A_S$ be its symmetric adjacency matrix and $u$ equal $1/\sqrt k$ on the leaves and zero elsewhere.

Normalize the hub variance to one as in the [dense lower bound](hub-dense.md). The single-row covariance becomes
$$
I+\frac{\tau}{\sqrt n}A_S+\theta\delta uu^\top,\qquad \tau=R/\sqrt k.
$$
Since $R=O(\sqrt L)$, $\delta=O(L/n)$. Dropping the last term changes the full data law by vanishing total variation uniformly in $S$. Indeed the baseline matrices $I+\tau A_S/\sqrt n$ have eigenvalues tending uniformly to one. Whitening by them reduces the relative entropy calculation to one variance $1+O(\delta)$, costing $O(n\delta^2)=o(1)$. Apply Pinsker's inequality. We use the reduced experiment below.

Let $P_0$ be the identity null, $L_S$ the likelihood ratio and $Y_{ij}=n^{-1/2}X_i^\top X_j$ on undirected edges. This lower-bound statistic uses unnormalized columns. Set $l=b_*-L^{-1/4}$ and truncate $L_S$ to the event

$$
A(S)=\left\{k^{-1/2}\sum_{e\in E(S)}Y_e\le l,\quad
Y_e\le\tau+\log L\ \text{for all }e\in E(S)\right\}.
$$

Under $S$ the fixed-dimensional edge vector after subtracting its mean $\tau$ converges to independent standard normals. This follows by the multivariate CLT for row products with bounded fourth moments and covariances approaching those at identity. Therefore $P_S(A(S))\to m=\Phi(-c)$. We show the averaged truncated likelihood has second moment at most $m^2+o(1)$.

### Two stars

Take independent stars $S,T$ and let $j$ be the number of common edges. The [Gaussian product identity](hub-dense.md) gives uniformly

$$
\log\mathbb E_0 L_S L_T
=-\frac n2\log\det(I-\tau^2 A_S A_T/n)=j\tau^2+o(1)
$$

by $\operatorname{tr}(A_S A_T)=2j$ and $O(\tau^4/n)=o(1)$ in bounded dimension. Under the normalized likelihood product the covariance on the union of vertices is

$$
C=I+\frac{\tau}{\sqrt n}(A_S+A_T)+O_{\rm op}(\tau^2/n).
$$

For $j>0$, let $V$ be the sum of the $Y_e$ on common edges divided by $\sqrt j$. It has mean $2\sqrt j\,\tau+O(L/\sqrt n)$ and variance $1+O(\sqrt{L/n})$ under this tilt. For $0\le x=O(\sqrt L)$,
$$
\Pr_C(V\le 2\sqrt j\,\tau-x)\le \exp(-x^2/2+o(1)).
$$
Indeed $V$ sums independent Gaussian quadratic forms scaled by $1/\sqrt n$, with the one-row form represented by the common adjacency divided by $2\sqrt j$. After whitening, diagonalize this fixed-dimensional form with bounded eigenvalues. Expanding the log moment generating function of the centered sum at $-x$ gives its variance term and remainder $O(x^3/\sqrt n)$. The mean error times $x$ is $o(1)$.

**Partial overlap.** For $0<j<k$, the fraction of such pairs is $O(p^{-j-1})$. For equal centers this follows by counting the required common leaves. Distinct centers can share only their connecting edge and both must choose the other center, an event of order $p^{-2}$. The edgewise truncations imply $V\le\sqrt j(\tau+\log L)$. Thus the contribution is at most
$$
O(p^{-j-1})\exp\left(j\tau^2-\frac j2(\tau-\log L)_+^2+o(1)\right)
\le p^{-1+j/k+o(1)}=o(1).
$$
Here $R\le b_*+O(1)$. This is where truncating individual edges matters.

**Full overlap.** Its probability is $O(p^{-k-1})$, allowing either orientation when $k=1$. Now $V\le l$ and the contribution is at most a constant times
$$
\exp\left(R^2-\tfrac12(2R-l)_+^2-(k+1)L+o(1)\right)=o(1).
$$
For $2R>l$ rewrite the exponent as $-(R-l)^2+l^2/2-(k+1)L+o(1)$. Otherwise $R^2\le l^2/4$ suffices.

**No shared edge.** Intersecting vertex sets have probability $O(1/p)$ and the untruncated product expectation here is bounded. Disjoint vertex sets give independent truncated likelihoods with expected product tending to $m^2$. This proves the claimed second moment. By the argument in [Section 1 of the dense proof](hub-dense.md), the limiting average power is at most $1-m+\alpha m$. The case $c=+\infty$ requires only the test proof.

## 2. Sparse support growing with dimension

Let $k\to\infty$ with $\log k/L\to1-\beta$, $1/2<\beta\le1$. Suppose $\limsup R^2/(2kL)<\rho(\beta)$. We may even reveal the center. Normalize its variance to one under both laws, with identity null. Conditional on the hub column $X_i$, the other data have mean matrix $(R/\sqrt n)X_i u^\top$ after deleting the hub coordinate of $u$. Their row covariance is
$$
I+(\theta\delta-R^2/n)uu^\top.
$$

Replacing it by identity costs vanishing total variation by $n\delta^2=O(k^2 L^2/n)=o(1)$ as before. Rotate observation space so that the first coordinate points along $X_i$. Replacing $\|X_i\|/\sqrt n$ by one in the resulting mean costs $O_{\mathbb P}(R/\sqrt n)=o_{\mathbb P}(1)$ in Euclidean norm and hence vanishing total variation after averaging. Only one row in the rotated data now differs from the null. Its coordinates are independent standard normals except for $k$ shifts of size $\tau=R/\sqrt k$ on an unknown uniform support.

For completeness take $r<\rho(\beta)$ such that $\tau\le\sqrt{2rL}$ eventually. Truncate each support likelihood to the event that all its selected entries are at most $\sqrt{2L}$. Its expected null mass tends to one since
$$
k\bar\Phi(\sqrt{2L}-\tau)\le p^{1-\beta-(1-\sqrt r)^2+o(1)}\to0.
$$
For two independent supports each common site contributes
$$
e^{\tau^2}\Phi(\sqrt{2L}-2\tau)
\le p^{2r-(2\sqrt r-1)_+^2}.
$$
The exponent on the right is increasing for $0\le r\le1$ by differentiation, which justifies using the upper bound on $\tau$. The other sites contribute at most one. By the hypergeometric generating function inequality (3) in the [dense proof](hub-dense.md), the second moment is at most
$$
\exp\!\left(p^{1-2\beta+2r-(2\sqrt r-1)_+^2+o(1)}\right)=1+o(1).
$$
The exponents in both displays are strictly negative for the chosen $r$ by the two branches of $\rho$. The truncated mixture therefore converges to one in null $L^2$, and the discarded mass vanishes. This proves the impossibility statement.

This reduction uses classical [sparse Gaussian mixture theory](https://arxiv.org/abs/math/0410072). Revealing the center loses the $k+1$ term when $k$ is fixed and is insufficient for the dense boundary.
