# The detection window for slowly growing support

**Research draft · 30 December 2026**

[Model and other regimes](hub.md) · [Identification](hub-id.md) · [Numerical evaluation](hub_id.py)

In the Gaussian model of [the detection theorem](hub.md), let $k\to\infty$ with $\log k=o((\log p)^{1/7})$. Write $L=\log p$, $B=\sqrt{2L}$. For a standard normal $G$ set

$$
W_a=((G+a)^2-B^2)_+,\quad M(a)=\mathbb E W_a,\quad V(a)=\operatorname{Var} W_a,\qquad
kM(a_*)=B^2,\quad \omega=\sqrt{V(a_*)}/M'(a_*).
$$

**Theorem.** If $(R-\sqrt k\,a_*)/\omega\to c$ in the extended real line, the limiting minimax power at level $\alpha$ is $\alpha+(1-\alpha)\Phi(c)$. The [existing scan](hub-test.md) attains it. The largest possible worst-case probability of including the center on any fixed length list is at most $\Phi(c)+o(1)$. Two guesses suffice for equality by [the selector proof](hub-id-scan.md).

The relevant energy counts only the part of each squared observation above $2\log p$. The proof compares a slightly higher cutoff for the test with a slightly lower one for the likelihood truncation. The growth assumption makes the difference negligible. Its sharpness is unknown.

## 1. Why equal magnitudes are hard

For independent standard normals $G_j$ and any $T>0$, the sum
$$
\sum_{j=1}^k ((G_j+\mu_j)^2-T)_+
$$
is stochastically smallest at equal $|\mu_j|$ given $\|\mu\|$. To see this, fix all but two means and condition on the radius $r$ of the two observations. Its distribution depends only on the length $m$ of their mean vector. With mean angle $\psi$, the density of the observed angle $\varphi$ modulo $\pi/2$ is proportional to

$$
\cosh(rm\cos(\varphi-\psi))+\cosh(rm\sin(\varphi-\psi)).
$$

This even function decreases with angular distance on the circle up to $\pi/4$, by differentiating and using monotonicity of $\sinh(x)/x$ for $x>0$. The pair contribution is constant or decreases as the smaller squared component increases, so each sublevel set is a centered arc about $\pi/4$, possibly empty or full. Integrating the density over this arc gives the largest value at $\psi=\pi/4$, by integrating intersections with density superlevel arcs. Averaging the largest and smallest squared means repeatedly converges to equality since the sum of squared deviations drops by half the squared range each time. Gaussian translation is continuous in total variation, including for probabilities of zero excess. The sum is also stochastically increasing in each absolute mean by the folded normal cdf.

## 2. Centering and fluctuations

Use
$$
D_0=24(\log(k+1)+\log L),\qquad \sigma=\sqrt{kV(a_*)}.
$$
For fixed real $b$, $a=a_*+b\omega/\sqrt k$ and $T=B^2+O(D_0)$,
$$
\frac{\sum_{j=1}^k ((G_j+a)^2-T)_+-B^2}{\sigma}
\ \Longrightarrow\ N(b,1),\qquad B\sqrt{\log(k+1)}\ll \sigma\ll B^2 ,
\tag{1}
$$
where both ratios tend to zero in the indicated order.

Indeed $M$ is continuous and strictly increasing on the positive half-line. At $(1-\epsilon)B$ the expectation times $k$ tends to zero by Gaussian tails for every $0<\epsilon<1$, while at $(1+\epsilon)B$ it exceeds $B^2$ eventually. Thus the positive root exists uniquely for large $p$ and $a_*/B\to1$.

Write $h=1+(B-a_*)_+$, $P=\Phi(a_*-B)$. At $a_*$ we have
$$
V\asymp B^2P/h^2,\qquad M'\asymp BP,\qquad
\mathbb E|W-M|^3=O(B^3 P/h^3).
$$

* Above $B$, $P\ge1/2$, $h=1$ and $M\asymp B(1+a_*-B)$, giving $k=O(B)$. Subtract the value at $G=0$ to bound centered moments, using $|2a_*G+G^2|$. Two separated positive intervals for $G$ give the variance lower bound. The derivative is $2\mathbb E[(G+a_*)1_{\{|G+a_*|>B\}}]$.
* Below $B$ put $w=B-a_*$. The first three positive moments of $(G-w)_+$ are comparable to $P/h^j$ for orders $j=1,2,3$, by substituting $G=w+t/h$ on the tail. The same estimate holds for every fixed positive integer order. Multiply by $2B+G-w$ inside the excess. The opposite tail is negligible since $w=o(B)$. The atom at zero stays bounded away from zero, giving the variance lower bound from the second moment. Now $M\asymp BP/h$, so $kP\asymp Bh$ and $h=O(1+\sqrt{\log k})$ by Gaussian tails.

Thus $kP\to\infty$ and the displayed bounds on $\sigma$ follow (below $B$, $\sigma\asymp B\sqrt{B/h}$). Changing $a_*$ by $O(\omega/\sqrt k)=O(1/(h\sqrt{kP}))$ changes $P$ by a relative $o(1)$ by the normal tail ratio. This also holds for $M'$ by the derivative formula, since the conditional mean of $G+a$ on the upper tail is $(1+o(1))B$. For the standard deviation the derivative in absolute value is bounded by the root mean square derivative of $W_a$, of order $B\sqrt P$. Hence its relative change is $o(1)$. The third moment bound remains valid. The mean value theorem and Lyapunov's CLT give (1) at $T=B^2$.

Moving the squared cutoff by $O(D_0)$ costs $O(D_0 kP)$ in expected absolute error, since the corresponding shift of the normal threshold is $O(D_0/B)=o(1/h)$. Relative to $\sigma$ this is
$$
O(D_0 h\sqrt{kP}/B)=O(D_0 h^{3/2}/\sqrt B)=o(1)
$$
by the growth condition. This proves (1).

## 3. Attainment

Whenever $R^2=O(kL)$ and $k=p^{o(1)}$, the true row on a specified support of size $k$ (pad with zeros) couples in Euclidean norm to independent $G_j+Ru_j$ with error $O_{\mathbb P}(p^{-1/2+o(1)})$. This follows from [the factor representation and column length bound](hub-test.md), since $\delta=O(kL/n)$. It applies also to the raw products $Y_{ij}=X_i^\top X_j/\sqrt n$ if the hub is scaled to unit variance and other scales are one. In either case the resulting sum of positive excesses changes by $o_{\mathbb P}(1)$ by Cauchy–Schwarz.

Take $T=B^2+8\log L$. At the true center the total excess exceeds $T$ with limiting lower probability at least $\Phi(c)$ by Sections 1 and 2, using fixed offsets below $c$ then taking limits. If this happens, for some $j$ the $j$ largest squares sum to more than $(j+1)T$. This exceeds $b_j^2$ in [the scan](hub-test.md) by at least a constant times $(j+1)\log L$ uniformly for large $p$ (use $\log j\le j$). Thus the corresponding score beats any fixed cutoff. The independent baseline argument there gives the claimed power. For $R^2/(kL)\to\infty$ a largest true mean dominates $\sqrt L$ and the pair test alone is consistent. Subsequences cover all cases.

## 4. A truncation for all subsets

This argument also works for **fixed** $k$ and unequal amplitudes. Take any $k=p^{o(1)}$, $R^2=O(kL)$ and fixed nonnegative amplitudes $\mu_j$ with $\|\mu\|=R$. Assign the center and $k$ ordered leaves uniformly without replacement, with projected means $\mu_j$. Normalize only the center as above. By [the Gaussian entropy calculation](hub-sparse.md), dropping the peripheral covariance perturbation costs $o(1)$ in total variation since $n\delta^2=o(1)$. The reduced covariance is $I+M_S$ with symmetric entries $\mu_j/\sqrt n$ on the star $S$ and zeros elsewhere in $M_S$.

Truncate the likelihood ratio against identity on the event
$$
A_S=\left\{\sum_{e\in S}(Y_e^2-T_-)_+\le T_-\right\},
\qquad T_-=B^2-D_0.
$$
Every subset of $j$ edges then has product vector of norm at most $t_j=\sqrt{(j+1)T_-}$. Let $m$ be the reduced alternative probability of $A_S$, independent of the assignment. We claim the averaged truncated likelihood differs from $m$ by $o(1)$ in null mean square, and the same-center contribution to its second moment vanishes.

Take two independent assignments $S,U$ with $j$ shared edges, restricted amplitudes $\mu',\nu'$ there. As in [the Gaussian product calculation](hub-sparse.md), the log untruncated second moment for this pair is
$$
-\tfrac n2\log\det(I-M_S M_U)=\mu'\cdot\nu'+o(1).
$$
Indeed the rank is at most two and $n\|M_S M_U\|_{\rm op}^2\le R^4/n=o(1)$. Under the normalized product tilt, the covariance is $I+M_S+M_U+O_{\rm op}(R^2/n)$ by inverse expansion. For $j>0$ put $d=\|\mu'+\nu'\|$. Project the shared raw product vector onto the unit direction of this sum, using any unit direction if $d=0$. Its tilted mean is $d+O(p^{-1/2+o(1)})$ and its variance is $1+O(p^{-1/2+o(1)})$. Indeed the one-row quadratic form has off-diagonal weights half the projection coefficients and squared Frobenius norm $1/2$. Whitening under the tilt changes its matrix in Frobenius norm by $O(R/\sqrt n)$.

For $x=(d-t_j)_+$, exponential Markov at $-x$ bounds the tilted probability of the truncation by $\exp(-x^2/2+o(1))$. The centered log moment generating function has remainder $O(x^3/\sqrt n)$ by summing cubed absolute eigenvalues of the whitened form, bounded by its cubed Frobenius norm. All errors are uniform since $x\le2R=p^{o(1)}$ or smaller. The truncated product expectation is therefore at most
$$
\exp(d^2/4-(d-t_j)_+^2/2+o(1))\le\exp(t_j^2/2+o(1)).
$$

Equal centers with $j\ge1$ shared edges have probability at most $p^{-1}\binom kj(k/q)^j$. Different centers share at most one edge, with probability at most $(k/q)^2$. After multiplication the sum tends to zero by the factor $\exp(-(j+1)D_0/2)$ and $\binom kj\le k^j$. Pairs with intersecting vertex sets but no common edges have probability $O((k+1)^2/p)$ and untruncated moment $1+o(1)$. Disjoint vertex sets give exactly $m^2$ by independence. This proves both claims.

Consequently any level-$\alpha$ test has prior power at most $\alpha m+1-m+o(1)$. For any list of length at most $\ell$, let $\pi_i$ be the conditional probability of including index $i$ and $L_i^*$ the truncated likelihood averaged conditional on center $i$. Success **on the retained part**, including its mass, is bounded by
$$
\mathbb E_0 \sum_i\pi_i L_i^*/p\le \left(\ell\sum_i\mathbb E_0(L_i^*/p)^2\right)^{1/2}=o(1)
$$
by the same-center claim. These conclusions transfer back by total variation.

With equal amplitudes and slowly growing $k$, $m\to\Phi(-c)$ by (1) and Section 3, using monotonicity for $c=-\infty$. At $+\infty$ the upper bounds are automatic. For fixed $k$ with $R-\sqrt{k+1}B\to c$ finite, all equal-amplitude squares exceed $T_-$ with high probability. The norm is $R+N(0,1)+o_{\mathbb P}(1)$ and the truncation compares it with $\sqrt{(k+1)T_-}=\sqrt{k+1}B+o(1)$. The same retained mass follows, again by monotonicity at $-\infty$.
