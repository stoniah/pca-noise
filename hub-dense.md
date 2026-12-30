# Lower bound for an unknown hub with many loadings

**Research draft · 30 December 2026**

[Detection theorem](hub.md) · [Attaining test](hub-test.md) · [Sparse bounds](hub-sparse.md) · [Checks](check_hub.py)

We prove the minimax upper bound on power in regime A. A mixture over signs and supports alone would only address the given-center problem. Mixing over centers creates two distinct kinds of likelihood cross terms. When the centers coincide we need to remove a rare upper tail. When they differ we need the two truncation events to become independent under the joint likelihood tilt.

## 1. Prior and truncation

Retain $q=p-1$, $L=\log p$, $B=\sqrt{2L}$, $\liminf\log k/L\ge1/2$ and $H-B\to c$. Only $c<+\infty$ needs proof, including $c=-\infty$. Let $P_0$ have identity covariance and put

$$
a=R/\sqrt n,\qquad b=\theta\delta,\qquad
t=R/\sqrt k,\quad d=\cosh(t^2)-1,\quad H=k\sqrt{d/q}.
$$

In this proof $p^{o(1)}$ in an upper bound permits any subpolynomial factor. We have $H=O(\sqrt L)$, $R^2\le\sqrt{2q}\,H$, $t^2=o(L)$, $d\le p^{o(1)}$, $a=O((L/p)^{1/4})$ and $b=O(a^2)$. The case $R=0$ is immediate.

Choose $i$ uniformly, a uniform $k$-subset of the other indices, and independent signs on it with magnitudes $1/\sqrt k$ to obtain $u$. Scale only the hub by $1/\sqrt{s}$ in [the alternative](hub.md). The covariance becomes $I+M$ with

$$
M=a(e_i u^\top+u e_i^\top)+buu^\top.
$$

Write $L_M$ for the likelihood ratio against the $n$-row null. For analysis only, do **not** normalize peripheral columns. Set

$$
Y_{ij}=\frac{X_i^\top X_j}{\|X_i\|},\qquad
T_i=q^{-1/2}\sum_{j\ne i} f_t(Y_{ij}),\qquad
A_i=\{T_i\le l\},\quad l=B-L^{-1/4}
$$

with the [normalized hyperbolic cosine](hub-test.md) and no clipping. Define the truncated likelihood $\widetilde L=\mathbb E_M L_M\mathbf1_{A_i}$, averaging over the prior, and $m=\Phi(-c)$. We show

$$
\mathbb E_0\widetilde L\to m,\qquad
\mathbb E_0\widetilde L^2\le m^2+o(1). \tag{1}
$$

Indeed this yields $\widetilde L\to m$ in null $L^2$. The full likelihood dominates it and has expectation one. The prior average power of any test in $[0,1]$ of null size at most $\alpha+o(1)$ is therefore at most $\alpha m+1-m+o(1)$. This proves the claimed upper bound.

## 2. Integrating a pair of likelihoods

Draw $N$ independently as above, with center $j$ and direction $v$. Gaussian integration gives

$$
D(M,N)=\mathbb E_0 L_M L_N=\det(I-MN)^{-n/2}.
$$

The normalized product defines an iid centered Gaussian experiment with row covariance

$$
C=((I+M)^{-1}+(I+N)^{-1}-I)^{-1}.
$$

The precision is positive for large $p$ by the small norms. The determinant identity follows by multiplying it on either side by $I+M$ and $I+N$. We will bound $D(M,N)\Pr_C(A_i\cap A_j)$ averaged over the prior. Let $K$ be the cardinality of the support intersection and $r=u^\top v$. Call a pair typical when

$$
K\le p^{1/16}\max(1,k^2/q),\qquad |r|\le p^{-1/2+1/16}.
\tag{2}
$$

Conditional on the centers, typicality fails with probability at most $\exp(-p^{1/32})$ for all large $p$. Indeed, given the first support, the second samples $k$ of $q$ sites with at most $k$ marked. Thus for $z\ge1$,

$$
\mathbb E z^K\le(1+(k/q)(z-1))^k\le\exp((k^2/q)(z-1)).
\tag{3}
$$

Expand in powers of $z-1$ and bound each inclusion probability by $(k/q)^j$ for $j$ specified sites. The first tail follows by $z=2$. Given the supports, $kr$ is the sum of $K$ independent fair signs. Hoeffding after the first restriction gives the second tail, since $k\ge p^{1/2-o(1)}$.

**Coincident centers.** In this case

$$
D(M,N)=\{(1-a^2r)^2-b^2r^2\}^{-n/2},\qquad
\log D=R^2 r+O(L r^2).
$$

For the determinant, write $M=[e_i,u]J[e_i,u]^\top$ with $J$ having rows $(0,a),(a,b)$. The overlap of the two bases is $\operatorname{diag}(1,r)$, reducing the determinant to dimension two. The error follows by Taylor expansion and $na^4=O(L)$. The average of $D$ over typical pairs is at most

$$
(1+o(1))\mathbb E\cosh(t^2)^K\le \exp(H^2+o(1)).
\tag{4}
$$

Here $\mathbb E$ in the middle averages over supports after the signs. On atypical pairs the total contribution is negligible even before division by $p$. Indeed $\mathbb E D^2\le\exp(O(L)+(k^2/q)(\cosh(2t^2)-1))$ by (3). The exponent is $O(L)(1+d)=p^{o(1)}$ by the double-angle identity. Apply Cauchy–Schwarz with (2).

**Distinct centers.** Write $P=[e_i,u]$, $Q=[e_j,v]$, and $O=P^\top Q$. Its entries are $0,v_i,u_j,r$. Sylvester's determinant identity reduces the determinant to $\det(I_2-JOJO^\top)$. Hence

$$
|\log D|\le C_0 R^2(v_i^2+u_j^2+r^2)
$$

for a constant $C_0$. Contributions outside (2) vanish. To see the required integrability, use $v_i^2,u_j^2\le1/k$ and $r^2\le |r|$, then bound $\mathbb E\exp(2C_0 R^2 |r|)$ by $2\exp((k^2/q)(\cosh(2C_0t^2)-1))$ as in (3). Its log is $p^{o(1)}$ because $(\cosh(2C_0t^2)-1)/d\le p^{o(1)}$. On typical pairs $R^2r^2=o(1)$. If $k>p^{3/4}$, also $R^2/k=o(1)$. Otherwise the probability that either other center belongs to a support is at most $2k/q$, and the extra determinant factor is at most $\exp(2C_0 t^2)=p^{o(1)}$. Thus for distinct centers the average $D$ is $1+o(1)$.

## 3. Gaussian projection under the tilt

We justify the score distributions used with these determinant bounds. All error estimates in this section are uniform on typical pairs. We allow a single likelihood by taking $N=0$ and $C=I+M$. Write $I_*$ for the one or two distinct center indices and $J_*$ for the other coordinates. Let $w_i=u$ for one likelihood or distinct centers, and $w_i=u+v$ for coincident centers. For distinct centers set $w_j=v$. In vectors indexed by $J_*$ use the restrictions of these directions.

Under $C$, the raw projections of the remaining columns onto each normalized center column can be coupled to

$$
G_{il}+R w_{il},\qquad l\in J_*,
\tag{5}
$$

with Euclidean error at most $p^{-1/4+o(1)}$ per center, except on events of probability $o(p^{-A})$ for any prescribed fixed $A$. Conditional on the center data the Gaussian vectors across $l$ in (5) are independent. Each $G_{il}$ has variance one and mean zero. With two centers their within-coordinate correlation is the sample cosine of the centers, of order $p^{-1/2+o(1)}$ on the good event.

Here are details. Write $a_0=(L/p)^{1/4}$, so $a=O(a_0)$ and $k^{-1/2}\le p^{-1/4+o(1)}$. Each individual perturbation has center block of norm $O(a_0/\sqrt k+a_0^2)$ and remaining block of norm $O(a_0^2)$ in this partition. Its cross block has leading column $a u_{J_*}$ at its own center, with error $O(a_0^2/\sqrt k)$ from the $b$ term. Expand
$$
C=I+M+N+MN+NM+O_{\rm op}(a_0^3).
$$
Each quadratic product has cross block of order $O(a_0^3+a_0^2/\sqrt k)$ by block multiplication. Thus $C_{I_*I_*}=I+O_{\rm op}(p^{-1/2+o(1)})$ and the regression matrix $C_{J_*I_*}C_{I_*I_*}^{-1}$ has columns $a w_{i,J_*}$ up to Euclidean error $p^{-3/4+o(1)}$. The conditional residual covariance differs from identity by rank at most four and operator norm $O(a_0)$, since the perturbations act on the span of the two centers and directions.

The empirical center Gram matrix divided by $n$ differs from identity by $p^{-1/2+o(1)}$ except with superpolynomially small probability, by Gaussian concentration with a $\log p$ multiplier. Therefore the conditional means after projection agree with those in (5) to the claimed accuracy. For residuals, project independent standard Gaussian columns first, then apply the conditional covariance square root across $J_*$. This changes only a fixed-dimensional subspace by operator norm $O(a_0)$. Gaussian tails give the stated coupling. With distinct centers the single omitted projection onto the other center in $T_i$ is of size $O(\sqrt n(a_0^2+a_0/\sqrt k)+\log p)=O(\log p)$.

For that last omitted term a bound of order $\log p$ alone would be insufficient inside the hyperbolic cosine. In fact the **off-diagonal** center covariance is $O(a/\sqrt k+a^2|r|+a_0^3+b/k)$. The linear part follows from the supports, and the leading cross product in $MN+NM$ between distinct centers is $a^2 r$ up to $O(a^2/k+a_0^3)$ directly from the two rank-two formulas. Thus its normalized sample projection has mean scale $O(t+o(1))$ and fluctuations $O(\sqrt L)$ outside events of probability $o(p^{-A})$ using a large fixed multiplier depending on $A$. It contributes at most $p^{-1/2+o(1)}$ to $T_i$.

On the same probability scale all the Gaussian entries in (5) have magnitudes at most $C_A\sqrt L$, as do the shifted entries since $t=o(\sqrt L)$. The derivative of $f_t$ there is $p^{o(1)}$. By Cauchy–Schwarz the normalized sums incur error at most $p^{-1/4+o(1)}$ from the coupling.

## 4. Truncation probabilities

For one likelihood the approximating score has mean exactly $H$. For distinct centers each mean is $H+O(p^{-1/2+o(1)})$, because at most one shifted coordinate was removed. For coincident centers its mean is

$$
2H+\frac{K d^2+kr\,\sinh^2(t^2)}{\sqrt{qd}}=2H+O(p^{-1/2+1/16+o(1)}).
$$

Indeed an overlap contributes either $\cosh(2t^2)-1$ or zero before normalization. Subtract the two single contributions and sum. For the bound use (2), $d=qH^2/k^2$ and $\sinh^2(t^2)=d(2+d)$.

Each normalized variance is $1+O(p^{-1/4+o(1)})$. As in [the test proof](hub-test.md), all fixed moments and first derivative moments at the shifted Gaussian inputs are $p^{o(1)}$, and the average absolute shift is at most $2R/\sqrt q$. For two centers the covariance tends to zero. For example represent the second normal as $\eta G+\sqrt{1-\eta^2}\,G'$ with $\eta$ the sample cosine and $G'$ independent. Replacing it by $G'$ costs $O(|\eta|p^{o(1)})$ in each coordinate covariance by the derivative bound in mean square. Conditional Lyapunov convergence for independent coordinate pairs now gives the single probability $m+o(1)$ and the distinct-center joint probability $m^2+o(1)$. For $c=-\infty$ tightness suffices.

With coincident centers we need a tail estimate. For $x=(2H-l)_+$, the probability of $A_i$ under the tilt is at most

$$
\exp(-x^2/2+o(1))+o(p^{-4}).
\tag{6}
$$

If $x=0$ this is trivial. Otherwise apply exponential Markov with parameter $-x$ to the centered normalized sum in (5). Each unnormalized $f_t$ is bounded below by $-1/\sqrt2$ since $(1-e^{-t^2/2})/\sqrt{d(t)}\le1/\sqrt2$. Its centered third absolute moment and absolute mean are $p^{o(1)}$. Taylor expansion of the negative exponential through degree two has total remainder at most $x^3 p^{-1/2+o(1)}=o(1)$, since only negative centered values need an exponential remainder factor and that factor is bounded. The log moment generating function is at most $x^2/2+o(1)$ by the variance estimate. The mean and coupling errors times $x$ tend to zero. Choose the coupling failure budget with $A>4$. This proves (6).

The same-center contribution including its prior weight $1/p$ thus vanishes. For $2H\le l$ use $H^2\le l^2/4$ in (4). Otherwise

$$
H^2-\tfrac12(2H-l)^2-L=-(H-l)^2+l^2/2-L\to-\infty.
$$

The exceptional probability term in (6) is harmless because $H^2\le2L+O(\sqrt L)$. The distinct-center contribution is $m^2+o(1)$ by Section 2. Together with the single likelihood mean this proves (1).

The reason for the transform in the test is visible in (4). Averaging the signs produces a hyperbolic cosine of the per-coordinate squared shift. Replacing it by its quadratic expansion too early would miss the transition at $k$ comparable to $\sqrt{p\log p}$.

## 5. A consequence for identifying the dominant coordinate

In the same regime the best worst-case probability of naming the correct center is at most $\min\{1/2,\Phi(c)\}+o(1)$, even without a size constraint. For the $\Phi(c)$ bound let $L_i^*$ denote the truncated likelihood averaged over supports and signs **conditional on center $i$**. For any estimator assigning probabilities $\pi_i(X)$ to the indices, its prior success probability on the retained events is at most

$$
\mathbb E_0 \sum_i \pi_i(X)L_i^*/p
\le\left(\sum_i\mathbb E_0 (L_i^*/p)^2\right)^{1/2}=o(1).
$$

The inequality uses $\sum_i\pi_i^2\le1$ and the final bound is exactly the coincident-center contribution above. The discarded mass tends to $\Phi(c)$. For the other bound, take just one nonzero entry of $u$ and choose $D$ to standardize all variances. Swapping the two active coordinates leaves their correlation and the entire observation law unchanged but swaps the correct answers. One success probability must be at most one half. This uses the **at most** $k$ support constraint. The [identification theorem](hub-id.md) shows simultaneous attainment in this regime.
