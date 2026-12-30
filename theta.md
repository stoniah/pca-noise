# Sharp sign-flip bounds for overlapping cycles on parallel paths

**Research draft · 30 December 2026**

[General bias bound](bias.md) · [Calculator](theta.py) · [Exact checks](check_theta.py)

When many cycles share edges, the signs of those cycles are dependent. Treating them as independent can miscalculate the rejection probability. This note gives a family of arbitrarily high cycle rank for which the worst-case probability is attainable at **all** levels with one magnitude matrix. It includes every connected two-row support with cycles.

## Setting and result

Use the [conditional bias model](bias.md). On a connected bipartite support $G$, edge signs are independent given the positive magnitudes, and the absolute conditional mean of sign $e$ is at most $b_e$. Set $C=\lbrace e:b_e>0\rbrace$ and $r=|E|-|V|+1$. The statistic is the largest singular value. The reference flips every entry independently with a fair coin. Ties count as exceedances.

Let $H$ consist of $k\ge2$ paths between two distinct terminals, internally vertex-disjoint, with possibly different lengths. The graph is simple, so at most one path can be a single edge. Suppose $H\subseteq G$ contains **every simple cycle of $C$**. Unbiased edges may lie in $H$. Write

$$
\beta_i=\prod_{e\in P_i} b_e,\qquad
\mu(t)=2^{-k}\left(\prod_i(1+t_i\beta_i)+\prod_i(1-t_i\beta_i)\right)
$$

for $t\in\lbrace-1,1\rbrace^k$ with $t_1=1$. Put $N=2^{r-k+1}$. Make a list of $M=2^r$ masses by taking $N$ copies of $\mu(t)/N$ for every $t$. Sort them as $\pi_1\ge\cdots\ge\pi_M$.

**Theorem.** Over admissible sign laws and positive magnitudes, the largest rejection probabilities are

$$
\max\Pr(p\le\alpha)=\sum_{j=1}^{\lfloor\alpha M\rfloor}\pi_j,
\qquad
\max\Pr(H_B\le h)=\sum_{j=1}^M\pi_j\Pr(\operatorname{Bin}(B,j/M)\le h).
$$

Here $p$ is the exhaustive upper tail and $H_B$ counts weak exceedances among $B$ independent fresh flips. The same choice attains both maxima for every $\alpha,B,h$.

**Two-row example.** On a full $2\times8$ support let $b_e=0.4$ for each entry, allowing a sign probability between 30% and 70%. Each column is a two-edge path. The path product is positive with probability $u=(1+0.4^2)/2=0.58$ at the upper bias limits. The top six of 128 classes determine the exhaustive 5% bound. Their total mass is

$$
u^8+(1-u)^8+5\left[u^7(1-u)+u(1-u)^7\right]
=0.0668278815542272.
$$

Equal magnitudes would tie the eight classes with one reversed path. Small unequal changes separate them. The 6.68% bound is conditional on magnitudes and describes an extremum over them. For comparison, [unconditional calibration](centering.md) uses centered independent entries with uniform moment bounds and a fixed number of columns.

## 1. Reduce to an absolute linear score

Consider the law with means $+b_e$. By the [even-subgraph expansion](bias.md), only edges lying on cycles of $C$ enter its switching-class probabilities. We can replace every bias outside $H$ by zero without changing those probabilities. On $H$, independent path products have means $\beta_i$. Switching changes all path products by the same sign, and two patterns agree up to that global reversal precisely when their cycle products agree. Thus the class probabilities on $H$ are $\mu(t)$. Extending its spanning tree to one of $G$ adds $r-k+1$ independent fair chord signs, proving the formula for the full list.

Under any admissible law the class vector is a mixture of translates of this one, as shown in the [general bound](bias.md). Consequently the sorted sums are upper bounds. It suffices to realize a strict ordering of the norms that respects every strict comparison of class probabilities.

For $0<\beta_i<1$ put $c_i=\operatorname{arctanh}\beta_i$. Then

$$
\mu(t)=2^{1-k}\prod_i\sqrt{1-\beta_i^2}\,
\cosh\left(\sum_i c_i t_i\right).
$$

Hence the desired order is that of $|\sum_i c_i t_i|$. If a bias product is zero or one, approximate all products by interior values close enough to preserve every strict comparison of the original masses. This only chooses weights for the ordering. The actual probability law remains at the original bounds. Perturb the positive $c_i$ slightly to avoid zero sums and equal absolute sums between inequivalent words. Only finitely many proper hyperplanes are excluded.

On $K_{2,k}$ take column magnitudes $(1,c_i)^\top$. The two diagonal entries of the row Gram matrix are fixed while its off-diagonal entry is $\sum_i c_i t_i$ up to sign. Its larger eigenvalue strictly increases with that absolute value. This proves the basic case directly.

## 2. Arbitrary path lengths

For two paths the graph is a single cycle and the [edge-disjoint result](bias.md) applies, including any extra fair chords. For $k\ge3$, pick two paths of length at least two as the first two. We construct weights on $H$ first. The symmetric adjacency matrix of the signed bipartite graph is the dilation of the data matrix, so its largest eigenvalue is the desired norm. Switch signs along each path so only its last edge can be negative, with sign $t_i$.

On every nondirect path assign weight $1/4$ to edges between internal vertices. Write $T_i$ for the adjacency matrix on these vertices. Its norm is at most $1/2$. Let $p_i(\lambda)$ and $q_i(\lambda)$ be the first diagonal and first-to-last entries of $(\lambda I-T_i)^{-1}$. By reflection the last diagonal is also $p_i(\lambda)$. Both values at one are positive by the geometric series. Write $p_i,q_i$ for these values. For a single internal vertex both are one.

Choose $\epsilon>0$. Assign preliminary weights $u_i,v_i$ at the left and right ends of each nondirect path as follows.

| Path | $u_i$ | $v_i$ |
| --- | ---: | ---: |
| 1 | $1$ | $\epsilon^2 c_i/q_i$ |
| 2 | $\epsilon^2 c_i/q_i$ | $1$ |
| Other nondirect paths | $\epsilon$ | $\epsilon c_i/q_i$ |

Put $P^2=\sum_i p_i u_i^2$ and $R^2=\sum_i p_i v_i^2$, summing only nondirect paths. Use actual endpoint magnitudes $u_i/P,v_i/R$. Give any direct edge magnitude $\epsilon^2 c_i/(PR)$.

To compare with a cutoff $\lambda$ near one, form $\lambda I$ minus the signed adjacency, multiply on both sides by the diagonal matrix with entries $P,R$ on the terminals and one elsewhere, and eliminate the interiors. Their blocks are positive definite. The two diagonal entries of the resulting Schur complement are

$$
\sum_i u_i^2\big(\lambda p_i-p_i(\lambda)\big),\qquad
\sum_i v_i^2\big(\lambda p_i-p_i(\lambda)\big).
$$

Its off-diagonal entry is $-\epsilon^2\sum_i t_i c_i q_i(\lambda)/q_i$, taking the ratio to be one for a direct edge. Thus, for $\lambda=1+\epsilon^2 z$, dividing by $\epsilon^2$ gives the limit

$$
\begin{pmatrix}
z\,a & -\sum_i t_i c_i\\
-\sum_i t_i c_i & z\,b
\end{pmatrix},
\qquad a=p_1-p_1'(1)>0,\qquad b=p_2-p_2'(1)>0 .
$$

Indeed the derivative of the resolvent is minus its square. The normalization cancels all diagonal constants, while only the first and second paths contribute to the two limiting slopes.

For $z>0$ the limit is positive definite above $|\sum_i t_i c_i|/\sqrt{ab}$ and has negative determinant below it. The same strict tests hold for small enough $\epsilon$. Positive definiteness of the full shifted matrix means the norm is below the cutoff, and a negative direction means it is above. Choosing cutoffs strictly between successive scores orders all the classes on $H$ simultaneously.

## 3. Separating the remaining ties on a larger support

Give every edge outside $H$ a sufficiently small positive weight. Continuity preserves all required strict comparisons. The following fact lets us perturb once more to split the equal-mass extensions.

**Lemma.** On a fixed connected simple graph with at least one edge, an open dense set of positive edge weights gives pairwise different largest adjacency eigenvalues for inequivalent signings.

**Proof.** First, for each fixed signing and almost all weights, every eigenvector for a nonzero eigenvalue is nonvanishing at every vertex, and every such eigenvalue is simple. This is also a consequence of [Li et al., Lemmas 2–3](https://arxiv.org/pdf/1809.06773#page=4), by using a single input at each vertex in turn and the eigenvector criterion for controllability. Here is a direct argument.

Induct on the vertex count, starting with the vacuous one-vertex case. Delete a chosen vertex. By induction the remaining components have simple nonzero modes with no zero coordinate on their own component. For almost all weights distinct components have disjoint nonzero spectra, by varying a common scale of one component at a time. An eigenvector vanishing at the deleted vertex would therefore restrict to just one component at a nonzero eigenvalue. The missing vertex equation is a nontrivial linear constraint on its incident weights, since that component contains a neighbor with a nonzero coordinate. Excluding finitely many hyperplanes conditional on the remaining weights, and then taking all vertices, proves nonvanishing. Multiplicity would allow a linear combination vanishing at one vertex.

The largest eigenvalue is positive since the trace is zero and the matrix is nonzero. If two signings had equal largest eigenvalues on an open set, choose there a point satisfying the preceding property for both signings. For a simple eigenvalue with normalized eigenvector $x$, differentiation in edge magnitude $w_{ij}$ gives $2s_{ij}x_ix_j$. Equal derivatives for the two signings $s,s'$ with eigenvectors $x,y$ force $s_{ij}s'_{ij}=\operatorname{sign}(x_i y_i)\operatorname{sign}(x_j y_j)$ on every edge. This is switching equivalence. Each forbidden equality set is closed with empty interior. There are finitely many pairs. $\square$

The lemma supplies the perturbation. Under the original upper-bias law the norms now have exactly the desired order, so the two sorted bounds are attained. $\square$

## 4. A local limit for many weak paths

Consider a sequence with $k\to\infty$ and $\max_i\beta_i\to0$. For fixed $0<\alpha<1$, put $s^2=\sum_i\beta_i^2$. If $s\to\kappa\in[0,\infty)$, the maximal exhaustive rejection probability tends to

$$
\Pr\left(\left|Z+\kappa\right|\ge\Phi^{-1}(1-\alpha/2)\right),\qquad Z\sim N(0,1).
$$

If $s\to\infty$ the maximum tends to one. In particular for $k$ length-two paths of common edge bias bound $b_k$, the transition scale is $b_k\asymp k^{-1/4}$.

**Proof.** On the full path-sign cube, ranking classes under the fair law against the extremizing law amounts to thresholding $|\sum_i c_i t_i|$ with possible splitting at ties. The extra fair coordinates merely split each class uniformly. When $s$ stays away from zero, normalize by $u=(\sum_i c_i^2)^{1/2}\sim s$. Each normalized summand vanishes uniformly in magnitude. The triangular-array CLT gives a standard normal limit under the fair law before taking absolute values. Under the upper-bias law the centered sum has the same limit since $\sum c_i^2(1-\beta_i^2)/u^2\to1$, while its mean $\sum c_i\beta_i/u\sim s$. The fair cutoff tends to the displayed normal quantile. Boundary masses vanish in the finite-shift case by continuity, and a diverging shift gives power tending to one. When $s\to0$, the full path-sign law has chi-squared divergence $\prod_i(1+\beta_i^2)-1\to0$ from fair coins. No event can change probability by more than $o(1)$ and the fair grid spacing tends to zero. $\square$

## Checks and boundaries

[check_theta.py](check_theta.py) checks raw signs on two rows, compares the class masses to the exact calculator, and certifies the order on four different path-length lists using rational elimination on the full shifted matrices. It also checks 120 pairs of reduced Gram characteristic polynomials on one weighted $K_{3,3}$. Generic separation alone does not establish that arbitrary rankings on $K_{3,3}$ can occur. The sufficient condition in this note concerns a single family of parallel paths containing all biased cycles. The proofs are mathematical arguments, with no Lean formalization claimed for this extension.
