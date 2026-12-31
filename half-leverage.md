# A one-vector sphericity bound at residual leverage one half

**Candidate hand proof under review · 31 December 2026**

[Weight certificate](half-certificate.md) · [Test code](half_leverage.py) · [Gaussian direction inequality](directions.md) · [Earlier leverage test](leverage-test.md) · [Sparse designs](sparse-audit.md) · [Rational tests](check_directions.py) · [Numerical diagnostics](direction_test.py)

The well-conditioned leverage argument requires a fixed margin above $1/2$. Exactly at $1/2$ the squared projection can have a large null space, even with no zero rows. Here a reflection converts the failure of inversion into a question about pair directions of a finite collection of vectors. A Gaussian channel bounds the cost of covering those directions.

A [later argument using eigenvector overlaps](gram-score.md) gives a candidate improvement to $r^{-3/7}\log r$ at half leverage with a larger class of quartic tests.

## 1. Statement

Observe one $x\sim N(0,\Sigma)$ with $\Sigma=U^\top\operatorname{diag}(v)U$, where the known real matrix $U$ has $r\ge8$ orthonormal columns and $n$ rows after zero rows are removed. Write $u_i^\top$ for row $i$, $P=UU^\top$, $h_i=P_{ii}$ and $a\le v_i\le b$ with $0<a<b$. Define
$$
\lambda=\operatorname{tr}\Sigma/r,\quad S=\Sigma-\lambda I,\quad
H=\|S\|_F^2/r,\quad D=\sum_i(1-2h_i)_+,\quad \ell=\log_2(2n).
$$
For fixed positive size and miss budgets $\alpha,\beta$ with $\alpha+\beta<1$, the proposed sufficient separation for testing $H=0$ is
$$
\boxed{H\ge \frac{C}{r}
 \left(n^{3/5}\ell+\sqrt{D n^{3/5}\ell}\right)}
\tag{1}
$$
where $C$ depends only on the variance bounds and budgets. The argument gives existence of design-dependent weights via convex optimization. The same test applies to a normalized difference of two independent observations with a common unknown mean.

* If every $h_i\ge1/2$, then $n\le2r$ and the sufficient order is $r^{-2/5}\log r$. In particular this covers $U=\binom{I}{O}/\sqrt2$ formed by stacking two orthogonal bases, for **any** orthogonal $O$. No bound on basis width or on a spectral gap of the squared projection is used.
* For equal leverages $1/2$, the earlier [leverage test](leverage-test.md) gives order $r^{-1/4}$. It remains preferable when the leverages are uniformly separated above $1/2$, where it reaches $r^{-1/2}$. The known design allows a choice before seeing the data.
* At $n\asymp r$, (1) improves on $r^{-1/4}$ when $D=o(r^{9/10}/\log r)$. It need not improve on [sparse tests](pair-sphericity.md) when a sparse basis exists. At large row counts $D\ge n-2r$, and (1) fails to close the unrestricted gap. No matching lower bound is asserted even at exactly half leverage.

## 2. A local spectral bound for any mixture

Take any finite mixture of alternatives, purely as a device to choose weights. Put $d_i=v_i-\lambda$ on each draw, and regard the $d_i$ as vectors $z_i$ in the finite real Hilbert space of functions of the draw, with inner product $\mathbb E fg$. Define
$$
 X=P\operatorname{diag}(d)P=USU^\top,\quad
 Y=(I-P)\operatorname{diag}(d)(I-P),\qquad
 M=\mathbb E\|X\|_F^2,\quad M_-=\mathbb E\|Y\|_F^2.
$$
Write $x_{ij}$ for $X_{ij}$ considered as a vector in the same Hilbert space. For each row form
$$
 K_i=\mathbb E[(Su_i)(Su_i)^\top],\qquad \rho_i=\|K_i\|_{\rm op}.
$$
Assume $M>0$. We claim
$$
 \sum_i\rho_i\ \ge\ \frac{M^2}{\ell(M+M_-)}
 \ \ge\ \frac{M^2}{\ell(2M+(b-a)^2D)} .
\tag{2}
$$
The second inequality follows by expanding the squared entries of $I-P$ and $P$,
$$
 M_--M=\sum_i(1-2h_i)\|z_i\|^2 .
$$
This is where half leverage enters.

**Reflection.** Set $R=2P-I$. Direct multiplication gives
$$
R\operatorname{diag}(d)+\operatorname{diag}(d)R=2(X-Y).
$$
Since $XY=0$ on every draw, taking the inner product with $X$ and then taking squared norms gives two identities,
$$
 2M=\sum_{ij}R_{ij}\langle x_{ij},z_i+z_j\rangle,\qquad
 4(M+M_-)=\sum_{ij}R_{ij}^2\|z_i+z_j\|^2 .
\tag{3}
$$
In particular the complementary block cannot simply be dropped from the second calculation.

**Covering the directions.** Apply [the direction inequality (1)](directions.md#1-the-direction-inequality) to the $2n$ labelled points $\pm z_i$, without normalizing their lengths. Average the two matrices at opposite signs of each $z_i$ to obtain $A_i\succeq0$ with $\operatorname{tr} A_i\le\ell/2$. Then $A_i+A_j$ dominates the orthogonal projection onto the line of $z_i+z_j$, including $i=j$. For a zero sum use the zero projection. Therefore
$$
\begin{aligned}
4M^2
 &\le 4(M+M_-)\sum_{ij} \langle x_{ij},(A_i+A_j)x_{ij}\rangle\\
 &=8(M+M_-)\sum_i \operatorname{tr}\left(A_i\sum_j x_{ij}x_{ij}^\top\right).
\end{aligned}
$$
The two operators $\sum_j x_{ij}x_{ij}^\top$ and $K_i$ have the same nonzero eigenvalues. Indeed the map $L_i:f\mapsto\mathbb E[fSu_i]$ has $L_i^* u_j=x_{ij}$, and $\sum_j u_j u_j^\top=I$. The operators are $L_i^*L_i$ and $L_iL_i^*$ respectively. Bounding each trace by $\ell\rho_i/2$ proves (2). The bound is needed for mixtures. For a single fixed alternative all nonzero $K_i$ have rank one already.

## 3. Weights chosen before the observation

Set $L=n^{2/5}$. Optimize over fixed $r$ by $r$ matrices satisfying
$$
B_i\succeq0,\qquad \operatorname{tr} B_i\le1,\qquad \sum_i B_i\preceq L I.
\tag{4}
$$
For each fixed mixture one feasible choice takes the top unit eigenvector of $K_i$ and multiplies its rank-one projection by $\min(1,L\rho_i/(b-a)^2)$, with zero used when $\rho_i=0$. Indeed $B_i\preceq L K_i/(b-a)^2$ for this choice and $\sum_i K_i=\mathbb E S^2\preceq(b-a)^2 I$. Consequently
$$
 \max_{(4)}\mathbb E\sum_i u_i^\top S B_i S u_i
 \ge\sum_i \rho_i-(b-a)^2 n/L .
\tag{5}
$$
The loss charges at most $(b-a)^2/L$ per row. The collective bound in (4) matters when many top eigenvectors coincide.

If every draw satisfies (1), then (2) makes (5) at least $K n^{3/5}$ for any fixed $K$ by taking $C$ large enough. In fact $M\ge C n^{3/5}\ell$ and $M^2\ge C^2 D n^{3/5}\ell$. Take the convex hull of $dd^\top$ for deterministic alternatives satisfying (1). It is compact in finite dimension, so finite mixtures suffice. Both the expected objective in (5) and $M$ are linear in this second moment. By finite-dimensional bilinear minimax on compact convex sets the order of maximization and minimization can be exchanged. Thus there are **single common weights** satisfying (4) and
$$
 Z=\sum_i u_i^\top S B_i S u_i\ge K n^{3/5}
\tag{6}
$$
at every such alternative. If there are none, use the test that never rejects. This is an existence argument with a worst-case objective. The individual eigenvector choices above use the mixture and are not an algorithm for estimating weights from $x$.

## 4. Paying for the diagonal nuisance

Decompose each $B_i$ into unit eigenvectors with nonnegative weights. In the following sums a label $j$ denotes an eigenvector $w_j$ of a particular $B_i$, weight $c_j$, and $a_j=u_i$ for that row. Thus $\sum_{j:a_j\text{ from }i}c_j\le1$, $\sum_j c_j a_j a_j^\top\preceq I$ and $\sum_j c_j w_j w_j^\top\preceq L I$. Put
$$
 f_j=a_j^\top S a_j,\quad g_j=w_j^\top S w_j,\quad k_j=a_j^\top S w_j,\quad
 F=\sum c_j f_j^2,\quad G=\sum c_j g_j^2,\quad Z=\sum c_j k_j^2 .
$$
Use the fully symmetric order-four tensor $T$ specified by its polynomial, with $\gamma=L^{1/4}$,
$$
 T[y,y,y,y]=\sum_j c_j\left[\gamma(a_j^\top y)^4+
 \gamma^{-1}(w_j^\top y)^4+(a_j^\top y)^2(w_j^\top y)^2\right].
$$
The two pure fourth powers protect the mixed signal. By the three pairings,
$$
 \Psi=T[S,S]=\gamma F+\gamma^{-1}G+\tfrac13\sum c_j(f_jg_j+2k_j^2)
 \ge \tfrac23(\gamma F+\gamma^{-1}G+Z).
\tag{7}
$$
Here $T[S,S]=\sum_{abcd}T_{abcd}S_{ab}S_{cd}$. A mixed term alone can be negative, for example along two opposite diagonal changes with zero cross-covariance.

We need the uniform bounds
$$
 \|T\|_F\le C\sqrt n\,L^{1/4},\qquad
 \|T:S\|_F^2\le C L^{3/4}\Psi ,
\tag{8}
$$
where the colon contracts two slots. For the first bound the squared norm of $\sum c_j a_j^{\otimes4}$ is at most $\sum c_i c_j(a_i^\top a_j)^2\le n$, since all vectors have norm at most one. For the $w$ sum the same bound is $Ln$. The unsymmetrized mixed sum has squared norm at most $n$ by dropping $(w_i^\top w_j)^2$, and symmetrization is a contraction.

For the second bound, $\|\sum c_j t_j a_j a_j^\top\|_F^2\le\sum c_j t_j^2$ by factoring out the matrix with columns $\sqrt{c_j}a_j$ on the left. The same estimate holds for $a_jw_j^\top$ and its transpose, while $w_jw_j^\top$ costs an extra $L$. The mixed part of $T:S$ is
$$
 \tfrac16\sum c_j\big[g_j a_j a_j^\top+f_j w_j w_j^\top+
              2k_j(a_j w_j^\top+w_j a_j^\top)\big].
$$
Including the pure terms bounds the squared norm by a constant times $\gamma^2 F+L\gamma^{-2}G+G+LF+Z$, proving (8) by (7).

## 5. The observable score

Use the fourth Gaussian Wick polynomial at $t I$ contracted against $T$,
$$
 Q(t)=T[x,x,x,x]-6t\,T[I,xx^\top]+3t^2 T[I,I],\qquad
 \widehat\lambda=x^\top x/r .
$$
At $t=\lambda$, the mean is $3\Psi$ and
$$
 \operatorname{Var} Q(\lambda)\le24 b^4\|T\|_F^2+72b^2\|T:S\|_F^2 .
$$
Indeed expand at the true covariance. The constant term is $3T[S,S]$ for the **unnormalized** Wick polynomial above, and the centered terms have orders four and two, with tensors $T$ and $6(T:S)$. The two variance factors are $4!$ and $2!\,6^2$ by Gaussian orthogonality.

For $\Delta=\widehat\lambda-\lambda$ the exact change is
$$
 Q(\widehat\lambda)-Q(\lambda)
 =-6\Delta\, T[I,xx^\top-\Sigma]-6\Delta\,\operatorname{tr}(T:S)
    +3\Delta^2 T[I,I] .
$$
For any fixed small failure probability $|\Delta|\le c/\sqrt r$ and $|T[I,xx^\top-\Sigma]|\le c\|T:I\|_F$ outside an event of that probability by Gaussian quadratic form variances. Use $\|T:I\|_F\le\sqrt r\|T\|_F$, $|\operatorname{tr}(T:S)|\le\sqrt r\|T:S\|_F$ and $|T[I,I]|\le r\|T\|_F$. Combining the bounds gives
$$
 |Q(\widehat\lambda)-3\Psi|\le c'\left(n^{3/5}+n^{3/20}\sqrt\Psi\right)
\tag{9}
$$
with any fixed high probability, uniformly over the model. In particular no independence between the score and the scale estimate is used.

Reject at a sufficiently large constant times $n^{3/5}$. Equation (9) with $\Psi=0$ controls the size. Under (6) and (7), increasing $K$ makes $3\Psi$ dominate the cutoff and both errors. This proves (1). Alternatively calibrate $Q(\widehat\lambda)/\widehat\lambda^2$ under a standard normal vector using scale invariance, with the same order of power by concentration of the estimated scale and $a>0$.

## 6. Comparisons and failure checks

[Dobriban, Su, Yang and Zhang](https://arxiv.org/pdf/1807.00347#page=19) discuss heteroskedasticity tests based on the squared projection. Here the null concerns the observed covariance, since a heterogeneous profile can be invisible after projection. The earlier [rank and width argument](sparse-audit.md) bounds an entrywise matrix in a sparse basis. The local spectral bound (2) uses the Hilbert space of variance profiles and no entrywise envelope. The main external input for it is the Gaussian estimation identity in [the direction proof](directions.md). The minimax and Wick arguments are standard tools. Searches included linear covariance families, one-sample sphericity, heteroskedasticity after regression and two orthogonal bases. This comparison does not establish priority.

For $U$ given by two stacked bases, $R$ has zero diagonal blocks and off-diagonal blocks $O,O^\top$. Each contributing sum $z_i+z_j$ then involves one row from each basis. For general $U$ the complement in (3) is essential. As an extreme check take $n=kr$ with $k$ copies of $I/\sqrt k$. Give all copies the same centered nonzero variance change. Then $M_-=(k-1)M$. This also shows that (2) may be very wasteful, since the observed covariance in this example is diagonal.

[Exact checks](check_directions.py) use rational reflections, both identities in (3), the projected direction energy and direct univariate Gaussian moments for the mixed Wick term. The factor three between (7) and the score mean is required even for a pure fourth power. The [numerical experiment](direction_test.py) covers 200 mixtures across five shapes. The smallest ratio $\ell(M+M_-)\sum_i\rho_i/M^2$ was about 5.04. In all 80 trials with $n>2r$ the complementary energy exceeded the signal. These tests do not solve the outer weight optimization or certify statistical power at small ranks.

An [independent audit](half-certificate.md) replaces the minimax step by separation on a larger cone, proves an additive bound for clipping, computes the scale bias and gives a [finite power experiment](half_experiment.py). A better argument for the unrestricted problem would need to control the complementary energy or replace (3). Neither the general rate in (1) nor the half-leverage case has been formalized.
