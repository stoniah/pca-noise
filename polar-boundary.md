# Resolving the power jump in the one-vector sphericity test

**Candidate hand proof and boundary audit · 31 December 2026**

[Pointwise result](polar-power.md) · [Graph construction](polar-mixture.md) · [Likelihood audit](polar-audit.md) · [Power and score](polar_boundary.py) · [Exact tests](check_polar_boundary.py) · [Finite experiment](polar_boundary_test.py)

There is a range **above the largest possible off-diagonal signal** in which minimax power stays at its boundary value. The diagonal variation needed to hide random correlations already supplies that much extra signal. Beyond this range power rises continuously. The previous test, optimal for every fixed separation in the old theorem, misses the rise.

## 1. Statement

Let $q$ grow through odd primes. In each of $m$ blocks use the [elliptic affine polar graph](polar-mixture.md#1-one-graph-two-perturbations) with
$$
N=q^4,\qquad d=(q-1)(q^2+1),\qquad h=q^2-q+1.
$$
Write $A$ for its adjacency matrix. The rows of the block design are $e_i/\sqrt2$ and $(e_i\pm e_j)/(2\sqrt d)$ for its vertices and edges, respectively. Stack as a block diagonal design $U$. Then $U^\top U=I_r$, $r=mN$, and there are $r(1+d)$ rows. Assume $m/q^6\to c\in(0,\infty)$.

Observe one $x\sim N(0,\Sigma)$ with $\Sigma=U^\top\operatorname{diag}(v)U$, $0<a\le v_i\le b$, $a<b$. Define
$$
\lambda=\operatorname{tr}(\Sigma)/r,\quad H=\|\Sigma-\lambda I\|_F^2/r,\quad
w=(b-a)/4,\quad \varepsilon=H_0/w^2 .
$$
Write $\mathcal P_q(\varepsilon)$ for the supremum, over randomized tests of size at most $\alpha\in(0,1)$ at every scalar null, of the infimum of power over $H\ge H_0$. Here the argument is normalized by $w^2$. The [earlier notation](polar-power.md#1-experiment-and-result) used $d H_0$.

**Claim.** With
$$
t=\min(d\varepsilon,1),\qquad z=q^5(\varepsilon-1/d),\qquad L=\max(2t,z),
$$
we have
$$
\mathcal P_q(\varepsilon)=
\Phi\left(\Phi^{-1}(\alpha)+
\frac{w^2}{(b-wt)^2}\sqrt{\frac{c}{8}(4t^2+3L^2)}\right)+o(1)
\tag{1}
$$
uniformly over nonnegative separations with nonempty alternative. The same holds for two independent observations with arbitrary common unknown mean. The constants $a,b,\alpha,c$ are fixed. No quantitative error for finite $q$ is asserted.

For $H_0=w^2(1/d+z/q^5)$ and fixed real $z$, use $t=1$ in the limit. The limit is constant through $z=2$ and increases strictly thereafter. The width in $H$ is of order $r^{-1/2}$ around a center of order $r^{-3/10}$. For example at $a=1,b=3,c=100,\alpha=0.05$, the limits at $z=0,2,3,4$ are about $0.1403,0.1403,0.1956,0.2660$. The fixed-$dH_0$ discontinuity in the earlier result survives. Using it pointwise inside this window would give an incorrect answer.

The proof below rechecks that result using a different prior with exact separation on **every** draw, a direct determinant expansion and a Gaussian Poincaré argument for the fluctuations. It also checks the unknown-scale step by exact radial moments. The unrestricted-design separation gap remains open.

## 2. A finite optimization with three cases

Throughout Sections 2–5 consider sequences with $t$ bounded away from zero and $z$ bounded above. Negative $z$ can diverge. Define the off-diagonal and diagonal masses $F$ and $G$ of
$M=(\Sigma-\lambda I)/w$ by summing squared entries in each part and dividing by $r$. Then $F+G=H/w^2$. Edges have $|M_{ij}|\le1/d$, with zeros off the graph. The raw variances give
$$
F\le1/d,\qquad b-\Sigma_{ii}\ge w\sum_{j\ne i}|M_{ij}|,
\qquad \lambda\le b-wdF .
\tag{2}
$$
Indeed raw edge deficits from $b$ sum to at least the absolute difference of the two variances. Sum over vertices and use $|M_{ij}|\ge d M_{ij}^2$.

For symmetric $B$ put $K_B=B+2\operatorname{diag}(\operatorname{diag} B)$, $y_i=x_i^2-1$ and
$$
h_B(x)=(y^\top B y-4\sum_i B_{ii}y_i-2\operatorname{tr}B)/8 .
$$
At covariance $I+E$ and zero mean, with $p=\operatorname{diag} E$ a vector,
$$
\mathbb E_E h_B=\tfrac18(p^\top K_Bp+2\sum_{i\ne j}B_{ij}E_{ij}^2),
\qquad
V(B)=\operatorname{Var}_0 h_B=\tfrac18\langle B,K_B\rangle .
\tag{3}
$$
These follow by expanding in second and fourth scalar Hermite polynomials as in [the likelihood audit (3)](polar-audit.md#3-where-the-cancellation-occurs). The null score is pure fourth degree in Gaussian chaos.

### The certificate

Let $P_0=J/N$ for the all-ones matrix $J$ and let $P_-,P_+$ project onto the eigenvalues $-h,q-1$ respectively. The dimensions are $d,N-1-d$. Their diagonals are constant by translation. Explicitly
$$
P_-=\big[(q-1)I-A+(d-q+1)P_0\big]/q^2,\quad
P_+=I-P_0-P_- .
$$
On edges the respective entries are $-h/N,(h-1)/N$. Define
$$
\begin{aligned}
a_*&=\frac{2(h+2)}{d^2[1+2(d+h)/N]},\\
u&=\min\left(1,\frac{\varepsilon}{1/d+a_*d/N}\right),\qquad s=\varepsilon-u/d,\\
\beta&=\frac{N}{N-1}\left(s-\frac{2u q^2}{dN}\right)_+,\qquad
\eta=\frac{Ns-(N-1-d)\beta}{d},\\
D&=\eta P_-+\beta P_+,\qquad B=2uA/d^2+D.
\end{aligned}
\tag{4}
$$
Thus $s=D_{ii}=B_{ii}$. The diagonal covariance $D$ will appear in the prior. Let $e$ be the common entry of $B$ on edges, and $\mu$ the bottom eigenvalue of $K_B$. Then for all sufficiently large $q$ along the sequences under consideration,
$$
\begin{gathered}
e=2u/d^2-\eta h/N+\beta(h-1)/N>0,\qquad
\mu=-2uh/d^2+\eta+2s\ge2e,\\
(K_B-\mu I)D=0,\qquad (1-u)(\mu-2e)=0.
\tag{5}
\end{gathered}
$$

To see how the branches arise, compare the nonconstant eigenvalues of $B$, namely $-2uh/d^2+\eta$ and $2u(q-1)/d^2+\beta$.

1. Before saturation $u<1$, put all diagonal covariance on $P_-$. Balancing the cost of diagonal and edge mass requires $\mu=2e$. Solving gives $\eta=u a_*$ and $s=u a_* d/N$. This is below the eigenvalue tie since $d+h=q^3$ and $a_*<2q^2/d^2$.
2. With $u=1$ and $s\le2q^2/(dN)$ still take $\beta=0$. Now $\eta$ increases from $a_*$, raising $\mu$ and lowering $e$ until $\eta=2q^2/d^2$. At the tie the nonconstant eigenvalue is $2(q-1)/d^2$, less than the constant $2/d$, so $e$ is positive. This also proves positivity in the first case by scaling.
3. For greater $s$, the increment is spread equally per nonconstant eigenvector. Thus $\eta=2q^2/d^2+\beta$, and $B$ acts by $2(q-1)/d^2+\beta$ throughout the nonconstant space. The latter is $O(q^{-5})$ while the constant eigenvalue is $2/d$. Therefore $e$ is positive and decreasing, and $\mu$ increases. In this branch only within-block sums of squares and the sum of fourth powers are needed.

Writing $V=V(B)$ for **one** block, equations (3) and (5) give
$$
V=\frac N8(\mu s+2e u/d).
\tag{6}
$$
For any allowed perturbation in all blocks with $F+G\ge\varepsilon$,
$$
\mu G+2e F\ge\mu s+2e u/d.
\tag{7}
$$
Subtract the right side to obtain $\mu(F+G-\varepsilon)+(\mu-2e)(u/d-F)$, which is nonnegative by (2) and (5). This applies also to **average** mass and permits between-block variation in the diagonals.

There is an exact convex check. Minimize $V(2W+D')$ over $D'\succeq0$ and symmetric zero-diagonal $W$ supported on edges with $0\le W_{ij}\le1/d^2$, subject to $(\operatorname{tr}D'+\sum W_{ij})/N\ge\varepsilon$. The supporting linear functional at $B$ is a positive multiple of $\langle K_B,\cdot\rangle$. Its value at $2W+D'$ is at least $\mu\operatorname{tr}D'+2e\sum W_{ij}$. By (7) this is at least $\langle K_B,B\rangle$, with equality at (4). This proves optimality without assuming that competitors are graph-invariant. This is a fourth-moment problem. The full statistical bound still requires a likelihood argument.

### Size of the certificate

Along any subsequence with $t\to t_0>0$ and $L\to L_0<\infty$,
$$
u\to t_0,\quad q^5s\to L_0,\quad
q^6 V\to(4t_0^2+3L_0^2)/8.
\tag{8}
$$
In the first case $u=d\varepsilon/(1+a_*d^2/N)$, $a_*d^2/N\sim2/q^2$, and $q^5 s\sim2u$. In the second, $q^5 s=z$ lies between two bounds tending to 2. In the third $q^5s=z$ and $q^5\beta=z-2+o(1)$. For the norm, the constant eigenvalue gives $4t_0^2$ after squaring and scaling by $q^6$. The positive nonconstant space contributes $L_0^2$. The negative space contributes $o(1)$ since its eigenvalue is $O(q^{-5})$ after cancellation, with multiplicity $d$. The extra $2Ns^2$ in $8V$ contributes $2L_0^2$. In particular $e=O(q^{-7})$, $\|B\|_{\rm op}+\|K_B\|_{\rm op}=O(q^{-3})$ and $mV\to J_0=c(4t_0^2+3L_0^2)/8$.

## 3. A prior that needs no conditioning

Use independent blocks. Build a symmetric block $M$ in units of $w$ as follows.

**Edges.** The nonzero connection vectors of the graph split into $d/2$ opposite pairs. Each pair generates a spanning subgraph of degree two, since $q$ is odd. Write $du/2=k+f$ with $k$ integral and $0\le f<1$. Assign amplitude $1$ to $k$ such pairs, amplitude $\sqrt f$ to one further pair if $f>0$, and zero to the rest. Randomly permute the assignments. On every undirected edge $ij$ use the assigned amplitude divided by $d$ with its own independent fair sign. For each vertex, deterministically,
$$
\sum_{j\ne i} M_{ij}^2=u/d,\qquad
\sum_{j\ne i}|M_{ij}|=\ell=2(k+\sqrt f)/d=u+O(1/d).
$$
Each edge has second moment $u/d^2$. The support decisions are dependent. Pairwise sign orthogonality is sufficient.

**Diagonal.** In a fixed real orthonormal eigenbasis of $D$ take independent signs times the square roots of its eigenvalues, independently of the edges. Transform back to get $p=\operatorname{diag}M$. Its covariance is $D$, its sum is zero and $\|p\|^2=Ns$ on every draw. In particular $\|p\|_\infty\le\sqrt{Ns}=O(q^{-1/2})$. Multiplying the symmetric square root by signs in the original coordinate basis would give the covariance but would lose the fixed energy.

**Raw variances.** Put $\lambda_q=b-w(\ell+\sqrt{Ns})$. On each edge of amplitude $a_e$ use $b$ and $b-4wa_e$ in the order giving the desired sign. The diagonal contribution from all incident edges is $b/2-w\ell$. Use singleton variance $b+2w(p_i-\sqrt{Ns})$. It lies in $[a,b]$ once $Ns\le1$, and the result is exactly $\Sigma=\lambda_q I+w M$. Every draw satisfies $H=w^2\varepsilon$ and has the same scale $\lambda_q\to\lambda_0=b-wt_0$. This recovers the scale ceiling to first order even when only some of the edges are needed.

## 4. Checking the full likelihood by determinants

Take null covariance $\lambda_q I$ and divide the data by $\sqrt{\lambda_q}$. Write $X=(w/\lambda_q) M$ for a random normalized perturbation, $Y$ for an independent copy. The row sums bound
$\|X\|_{\rm op}\le (w/\lambda_q)(\ell+\sqrt{Ns})\le\kappa<1$
eventually, since $w/(b-w)<1/3$. Also $\|X\|_F^2=O(N/d)=O(q)$. The one-block likelihood ratio $\mathcal L$ therefore has
$$
\mathbb E_0 \mathcal L^2=\mathbb E\det(I-XY)^{-1/2}
$$
by [Gaussian integration](polar-audit.md#2-a-second-derivation-of-the-likelihood-expansion), with the positive root. We check the remainder independently of the Hermite tail argument.

Expand $\det(I-u'XY)^{-1/2}$ at $u'=0$ using
$\exp(\sum_{j\ge1}(u')^j\operatorname{tr}((XY)^j)/(2j))$.
The expected odd coefficients vanish by sign symmetry. The expected coefficient of $(u')^2$ is
$$
\tfrac18\mathbb E[(\operatorname{tr}XY)^2+2\operatorname{tr}(XYXY)]
=(w/\lambda_q)^4 V .
\tag{9}
$$
Indeed, in units of $(w/\lambda_q)^4$, put $W=uA/d^2$. The two expectations are $\|D\|_F^2+2\|W\|_F^2$ and $\sum D_{ii}^2+2\langle D,W\rangle+\|W\|_F^2$. They use only the second moments within each draw. The result is $\langle D+2W,K_{D+2W}\rangle/8$.

For a product of traces contributing at order $j$, the expectation is an inner product of $\mathbb E X^{\otimes j}$ with a permutation of itself, since each index joins an $X$ and a $Y$. More explicitly, concatenate the indices of all the $X$ entries into a tuple $i$ of length $2j$. Walking around the trace cycles places those same slots in a permuted order $\pi i$ in the $Y$ entries. If $T=\mathbb E X^{\otimes j}$, the sum is $\sum_i T_i T_{\pi i}$. Cauchy–Schwarz bounds its absolute value by $\|T\|_F^2$, which equals $\mathbb E\langle X,Y\rangle_F^j$ for even $j$. The nonnegative scalar coefficients of the trace products sum to $\binom{2j}{j}/4^j\le1$ by setting all traces to one.

Conditional on both assignments of edge amplitudes, $\langle X,Y\rangle_F$ is a sum of independent signs times fixed coefficients. The edge contribution to the sum of coefficient squares is $O(Nd/d^4)=O(q^{-5})$ with both matrix orientations counted. The diagonal contribution is proportional to $\|D\|_F^2=d\eta^2+(N-d-1)\beta^2=O(q^{-5})$ because the two draws use the same orthonormal basis. Thus up to $j=q^2$ the even coefficients are bounded by $(C\sqrt j\, q^{-5/2})^j$ by the scalar sign moment bound. Indeed each conditional moment generating function is at most $\exp(Ct^2 q^{-5})$ at real $t$ by $\cosh x\le e^{x^2/2}$. Integrate the resulting Gaussian tail. The sum of the coefficient bounds starting at four is $O(q^{-10})$ by the ratio test. On a circle $|u'|=\rho>1$ with $\rho\kappa^2<1$, the analytic series is bounded by $\exp(C_\rho q)$ because
$|\operatorname{tr}((XY)^j)|\le\|X\|_F\|Y\|_F\kappa^{2j-2}$. Cauchy's estimate makes the remaining tail negligible. This argument bounds expected coefficients before summation and avoids an exponential bound on a truncated logarithmic error.

By (3), the exact prior diagonal covariance and (6),
$\mathbb E_0[\mathcal L h_B]=(w/\lambda_q)^2 V$. Subtracting the orthogonal projection using (9) gives
$$
\mathbb E_0\!\left[\big(\mathcal L-1-(w/\lambda_q)^2 h_B\big)^2\right]=O(q^{-10}).
\tag{10}
$$
This step uses the full likelihood, including orders above four.

For the product, the centered remainders in (10) sum to $o_{L^2}(1)$ and the sum of their squares tends to zero in probability. Under the null $\mathbb E h_B^4\le 3^8 V^2$ by Gaussian polynomial hypercontractivity. Hence $\max_j |h_{B,j}|=o_P(1)$ and $\sum_j h_{B,j}^2=mV+o_P(1)$, while $\sum_j h_{B,j}$ converges to $N(0,J_0)$ by Lyapunov's theorem. Taylor expansion of the log likelihood is valid with high probability. Its cumulative cubic remainder is bounded there by a constant times $\max_j|\mathcal L_j-1|\sum_j(\mathcal L_j-1)^2=o_P(1)$. The limit is $N(-I/2,I)$ with $I=(w/\lambda_0)^4 J_0$. The product likelihood has bounded second moment by (9)–(10). Exponential tilting gives $N(I/2,I)$ under the mixture. The scalar null is allowed, so Neyman–Pearson and the continuous limiting quantiles bound minimax power above by $\Phi(\Phi^{-1}(\alpha)+\sqrt I)+o(1)$.

## 5. A matching scale-free test

Use the block diagonal weight $B_r$ with blocks $B+q^{-6}I_N$. The addition is small enough to disappear in null variance, yet large enough to rule out profiles that move a fixed fraction of the required signal to the diagonal. Reject above the exact scalar-null upper $\alpha$ quantile of
$$
\widehat T=h_{B_r}(x/\sqrt{\widehat\lambda}),\qquad \widehat\lambda=\|x\|^2/r,
$$
randomizing at ties as needed. Its null distribution is scale independent. This test can use the target separation.

For the proof put $E=\Sigma/\lambda-I$, $p=\operatorname{diag} E$, $Z\sim N(0,I_r)$, $R=(I+E)^{1/2}$ and $T=h_{B_r}(RZ)$. By (3), (6) and (7),
$$
\nu=\mathbb E T\ \ge\ (w/\lambda)^2 mV+\tfrac38 q^{-6}\|p\|^2.
\tag{11}
$$
If $\nu$ stays bounded, $G=O(q^{-4})$ and $dF\ge t-o(1)$. Thus $\lambda\le b-wt+o(1)$ by (2). Also $\|E\|_F^2/r=O(q^{-3})$. Treating the unknown scale as fixed at the prior value without this argument could give an optimistic bound.

### A second proof of the fluctuation estimate

We avoid the fourth-tensor flattening in [the earlier coupling](polar-power.md#controlling-the-fluctuations-uniformly). The block weight has $\|B_r\|_F^2=O(1)$ and $\|K_{B_r}\|_{\rm op}=O(q^{-3})$. The squared row norms are equal by translation and block symmetry. We claim uniformly over the variance box
$$
\operatorname{Var}\{h_{B_r}(RZ)-h_{B_r}(Z)\}
\ \lesssim\ \|E\|_F^2/r+q^{-3}\nu .
\tag{12}
$$
The constants may depend on the fixed variance bounds and the sequence. Use Gaussian Poincaré and
$$
2\nabla h_{B_r}(x)=x\circ g(x),\qquad
g(x)=B_r(x^{\circ2}-\mathbf1)-2\operatorname{diag} B_r .
$$
Here $\circ$ denotes coordinatewise multiplication. Put $Y=RZ$. We have $\|R\|_{\rm op}=O(1)$, $\|R-I\|_F\le\|E\|_F$. Split the gradient difference into three terms, ignoring the common factor $1/2$.

* $(R-I)(Z\circ g(Z))$. The vector in parentheses has diagonal second moment by separate sign symmetry. Every diagonal entry is $O(1/r)$ since $\|g_i(Z)\|_4^2=O(1/r)$ by the row bound and Gaussian polynomial moments. This gives expected squared norm $O(\|E\|_F^2/r)$.
* $R((Y-Z)\circ g(Z))$. Apply Cauchy–Schwarz and the same fourth moments, summing row norms of $R-I$ squared. This costs the same order.
* $R(Y\circ[g(Y)-g(Z)])$. The mean of the bracket is $B_r p$. Its squared norm is at most $2\|K_{B_r}p\|^2+8(B_r)_{11}^2\|p\|^2$. Since $K_{B_r}\succeq0$, $e\ge0$ and $(B_r)_{11}=O(q^{-5})$, this is $O(q^{-3}\nu+\|E\|_F^2/r)$ by (3). For the centered part let $T_i$ be the diagonal matrix of row $i$ of $B_r$. The variance of the $i$th difference is $2\|R T_i R-T_i\|_F^2$. Summing costs $O(\|E\|_F^2/r)$ by telescoping and $\sum_i T_i^2=(\|B_r\|_F^2/r)I$. The coordinate factors $Y_i$ preserve these orders in expected squared norm by Gaussian fourth moments and hypercontractivity.

This proves (12). The null statistic $h_{B_r}(Z)$ converges to $N(0,J_0)$ since the added diagonal has squared norm $r q^{-12}=o(1)$. Thus $T-\nu$ has that limit whenever $\nu$ is bounded. If $\nu\to\infty$ then $T/\nu\to1$ in probability by (12) and the bounded covariance ratios.

### An exact scale check

Write $k$ for the common row sum of $K_{B_r}$, $S=\|Y\|^2/r$. Expanding the homogeneous quartic gives
$$
T=S^2\widehat T+\tfrac18 kr(S-1)^2.
$$
Since $k=O(q^{-3})$ and $S-1=O_P(r^{-1/2})$ uniformly by Gaussian variance, both conclusions about $T$ transfer to $\widehat T$. Under the null $S$ and $\widehat T$ are independent. In fact
$$
\mathbb E_0\widehat T=-\frac{k r}{4(r+2)},\qquad
\operatorname{Var}_0\widehat T=
\frac{V(B_r)-k^2r/[8(r+2)]}{(r+2)(r+4)(r+6)/r^3}.
\tag{13}
$$
For the mean use $\mathbb E S^2=1+2/r$. For the variance the conditional expectation of $T$ given $S$ is $k[(rS)^2-2(r+2)rS+r(r+2)]/[8(r+2)]$, of variance $k^2 r/[8(r+2)]$ by chi-square moments. The expected conditional variance is $\mathbb E S^4\operatorname{Var}_0\widehat T$.

The limiting upper quantile is $\sqrt{J_0}\Phi^{-1}(1-\alpha)$. For any sequence of profiles, pass to a subsequence where $\nu$ converges in the extended half-line. At finite limits (11) gives $\liminf\nu\ge(w/\lambda_0)^2J_0$. Diverging means give power tending to one. This proves the matching minimax lower bound, also for sequences approaching the infimum.

### Uniformity and two replicates

Every threshold sequence has a subsequence with convergent $t\in[0,1]$ and $z$ in the extended line. The proof covers $t_0>0$ with $z$ bounded above. If $t\to0$, compare from above by $\varepsilon=\delta/d$ for fixed small $\delta>0$ and then send $\delta$ to zero. A test rejecting with probability $\alpha$ supplies the lower bound. If $z\to+\infty$, compare from below with any fixed positive window parameter and then send it to infinity. These comparisons use monotonicity of minimax power and show (1) by subsequences. The test defined by (4) need only be used on the bounded part of the window. No single test attaining all the different limiting powers simultaneously is claimed.

For two independent replicates with arbitrary common mean take their normalized difference for this test. For the upper bound on power, given the covariance choose the common mean from $N(0,(bI-\Sigma)/2)$ on both sides. It exists since $\Sigma\preceq bI$. The normalized sum is then independent $N(0,bI)$ and carries no information in the mixture comparison. This prior argument applies to uniform size over deterministic means and does not apply to two observations with known zero mean.

## 6. Two attempts to break the test

Let $v_i=\sqrt2\cos(2\pi i_1/q)$ at vertex $i\in\mathbb F_q^4$. Its sum is zero, $\|v\|^2=N$, and $P_-v=v$ by the [character calculation](polar-mixture.md#1-one-graph-two-perturbations). The following are deterministic alternatives, repeated on every block.

**The earlier test misses the increase.** Fix $z>2$, use amplitude one on every edge with arbitrary signs and set the normalized diagonal perturbation to $\sqrt{z/q^5}\,v$. Use scale $b-w(1+\sqrt{2z/q^5})$ and compensate using the singleton rows as in Section 3, replacing the diagonal bound by $\sqrt{2z/q^5}$. This is feasible eventually and has exactly the required mass. The old weight $C$ in [the pointwise proof (3)](polar-power.md#2-the-quartic-weight-and-its-dual-interpretation) has $K_C v=0$. Its added $q^{-6}$ diagonal contributes only $O(q^{-1})$ in mean here. All edges are at the cap, so by (3) and [the old variance identity (4)](polar-power.md#2-the-quartic-weight-and-its-dual-interpretation) the limiting mean is $2c w^2/(b-w)^2$, with limiting variance $2c$ by (12) applied to that weight. Thus even beyond $z=2$ this alternative holds the old test to the plateau power. This does not contradict its pointwise theorem.

**Dropping the ridge also fails.** At $\varepsilon=1/d$ the new certificate has $\mu=2e$. Use no edge perturbations, set both raw edge variances to $b$ and set the normalized diagonal to $\sqrt\varepsilon\,v$ at scale $b-w\sqrt{2\varepsilon}$. The singleton variances are $b+2w(\sqrt\varepsilon\,v_i-\sqrt{2\varepsilon})$. The score with $B$ alone still attains equality in (7), but now $\lambda\to b$. Its limiting mean is $J_0w^2/b^2$, strictly smaller than $J_0w^2/(b-w)^2$. Equations (12) and the scale calculation still apply to this weight and these alternatives, since the total normalized mass tends to zero. This demonstrates the need for separate control of the scale ceiling even with an exact fourth-moment certificate.

## 7. Computation and hostile checks

```python
from fractions import Fraction
from polar_boundary import boundary_power, certificate, degree, score

q = 5
separation = Fraction(1, degree(q)) + Fraction(3, q**5)
print(boundary_power(.05, 1., 3., 100., 3))
print(certificate(q, separation).null_moments(blocks=8))
# With real data x of shape (8, q**4), use score(x, q, separation)
# and calibrate by independent standard normal arrays of the same shape.
```

`power_profile` takes the normalized threshold $H_0/w^2$. The [score](polar_boundary.py) uses the [same Fourier convention](polar_power.py) as the earlier implementation. In particular use the first positive nonsquare for the graph and lexicographic vertex order. It estimates one scale over all blocks. The power formulas are asymptotic. The certificate checks the constant-mode restriction and the formulas above require sufficiently large $q$ for some of the raw profiles.

* [Exact arithmetic](check_polar_boundary.py) checks 91 choices of prime and separation, including both switches. An independent one-variable minimization on the unsaturated ray recovers the first switch. Pairing against adjacency recovers the edge entry, and 273 checks compare (13) with division of homogeneous moments by radial moments. On a four-cycle analogue, uniform perfect matchings and independent signs on three orthogonal diagonal contrasts permit exact enumeration. For two choices of radii, all 64 choices per draw give determinant coefficients at powers two, four and six of $u'$ equal to $(32,3840,335872)$ and $(231,49189,25179259)$ respectively. Direct Gaussian polynomial coefficients agree. This checks normalization with dependent edge masks on a smaller graph.
* [Numerical audit](polar_boundary_test.py) minimizes the spectral objective allowing mass even on the constant vector. The largest absolute difference from $q^6 V$ in 25 cases was below $10^{-8}$. At $q=3,5$ it reconstructs ten raw profiles on actual graphs, checks the exact norm, separation and mean of the quartic, and compares dense and Fourier scores. It also checks the negative-space cosine used in Section 6. These calculations are diagnostics.
* For a finite warning, take $q=3$, one block, $a=1,b=5$. Compare each alternative draw with a null draw using the same Gaussian vector. The table gives mean score changes multiplied by $10^6$ for one fixed feasible profile at each threshold. The oracle column is exact from (3) up to floating point. The script uses seed 591031. Different choices of eigenbasis in repeated eigenspaces can change the simulated profile across numerical libraries. The last column estimates the change after dividing each vector by its own empirical root mean square, with paired standard error from 65,536 independent pairs.

| $z$ | Oracle change | Estimated-scale change (SE) |
| ---: | ---: | ---: |
| 0 | 224.8 | 91.4 (13.7) |
| 2 | 367.2 | 185.2 (20.0) |
| 3 | 679.6 | 429.1 (34.0) |

The changes can differ by more than a factor of two. This checks a scale effect at one small block count, well outside the many-block limit. For a separate diagnostic at $a=1,b=3$, $m=q^6$ and $z=3$, the standardized fourth-order signal $(w/\lambda_q)^2\sqrt{mV}$ of the constructed prior is about 0.1263 at $q=3$, 0.0972 at $q=13$ and 0.0805 at $q=1009$, against limit 0.0787. This uses a conservative deterministic slack in the raw box. Neither calculation estimates finite minimax power.

```sh
python3 -B check_polar_boundary.py
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B polar_boundary_test.py
```

## 8. Prior work and limitations

[Brouwer's affine polar graph parameters](https://aeb.win.tue.nl/drg/graphs/VO.html) give the spectrum used in (4). The graph itself is classical. Several related tests use one realization under other structural assumptions. [Ermakov](https://www.mathnet.ru/eng/znsl4810) studies spectral density testing for a stationary Gaussian sequence. [Detecting Markov Random Fields Hidden in White Noise](https://arxiv.org/abs/1504.06984) imposes a spatial dependence model and studies anomalous regions. [Arias-Castro, Bubeck and Lugosi](https://arxiv.org/abs/1202.5536) use sparse positive correlations. [Butucea and Zgheib](https://arxiv.org/abs/1409.1429) optimize weights for sharp covariance testing with repeated observations and ellipsoidal constraints. [Kotekal and Kundu](https://arxiv.org/abs/2310.12424) treat heteroskedasticity testing with smoothness constraints in regression.

The proposed distinction is the power profile at an entry cap in a fixed compression of independent variances, allowing signed correlations and a jointly varying diagonal. Searches for single-realization tests, minimax covariance power and public code, including [highdim](https://github.com/brian-lau/highdim) and [CovCorTest](https://github.com/cran/CovCorTest), were limited. There is no priority claim. Extending the certificate to unrestricted projections would require another argument. In particular (1) leaves the gap between $r^{-3/10}$ and $r^{-1/4}$ for many rows untouched.
