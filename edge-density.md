# Can the weight be removed from the correlation edge density?

**Hand proof · 30 December 2026**

[Sign-flip theorem](edge-signs.md) · [Weighted identity](edge-pairs.md) · [Ball comparison](edge-balls.md) · [Translation and quantiles](edge-translation.md) · [Checks](check_edge_density.py)

The [earlier small-interval argument](edge-pairs.md) controls every fixed inverse-polynomial interval scale. That leaves open the possibility of spikes in the density on much shorter intervals. Here a separate integration by parts removes that restriction. The difficulty is that a rare event can carry a large density even when it carries very little probability.

## 1. Statement

Let $U=(u_1,\ldots,u_p)$ have independent uniform unit columns in $\mathbb R^n$. Put
$$
A=UU^\top,\quad \lambda=\lambda_{\max}(A),\quad X=(\lambda-b_n)/h_n,\qquad
b_n=(1+\sqrt{p/n})^2,\quad h_n=(1+\sqrt{p/n})^{4/3}(p/n)^{-1/6}n^{-2/3}.
$$
For $n\ge11$ and $p\ge10$, $X$ has a **continuous density** $f_n$ on the whole real line. These cutoffs suffice for the moment proof below. They are not claimed necessary.

Use $v$ for a unit top eigenvector, $r_j=u_j^\top Au_j$, $z_j=u_j^\top v$ and
$$
M_j=(\lambda-r_j)z_j^2,\quad
M=\sum_j M_j,\qquad m_n=2 b_n\sqrt{p/n}.
$$
Write $g_n$ for the continuous density of the weighted measure $\mathbb E[M1_{\{X\in dx\}}]$. If $p/n\to\gamma\in(0,\infty)$, including $\gamma=1$, then
$$
\|m_n f_n-g_n\|_\infty=O(n^{-1/2}\log n),\qquad
\|f_n-f_1\|_\infty\longrightarrow0,
\tag{1}
$$
where $f_1$ denotes the real Tracy–Widom density. The rate in (1) compares the two **finite-dimensional** profiles. A [later comparison with the shifted Wishart density](edge-normalization.md) gives a rate for that comparison, and a [Tracy–Widom expansion for all comparable dimensions](edge-parity.md) that now extends to [all thresholds](edge-global.md).

In particular, for every bounded interval $I$ of positive length,
$$
\left|\Pr(X\in I)-\int_I f_1(t)\,dt\right|
\le |I|\cdot o(1)
$$
uniformly, without a lower bound on $|I|$. Also the densities converge in $L^1$ by Scheffé's lemma. All density claims concern fresh spherical directions. The exhaustive conditional sign distribution is discrete.

## 2. A positive directional derivative with a smooth lower bound in each column

Work first in eigenvalue units. For $B_j=A-u_j u_j^\top$ define a tangent vector field in column $j$ and its squared length by
$$
W_j=(I-u_j u_j^\top)B_j u_j=Au_j-r_j u_j,\qquad
q_j=\|W_j\|^2,\qquad Q=\min_j q_j .
$$
Let $D_j$ denote differentiation along $W_j$ in this column alone. Holding $B_j$ fixed, $W_j$ is half the spherical gradient of $u_j^\top B_j u_j$. Direct differentiation gives
$$
\operatorname{div}_j W_j=p-1-n(r_j-1),\qquad
D_j\lambda=2(v^\top u_j)(v^\top W_j)=2M_j\ge0 .
\tag{2}
$$
The second equality holds at simplicity, which holds almost surely by [the discriminant argument](edge-pairs.md). The sign for each individual column will be important. Since $A^2\preceq\lambda A$,
$$
q_j=u_j^\top A^2 u_j-r_j^2
\le r_j(\lambda-r_j)\le\lambda(\lambda-r_j),\qquad
M\ge\sum_j \frac{z_j^2}{\lambda}q_j\ge Q .
\tag{3}
$$
Here $\sum_j z_j^2=\lambda>0$. This lower bound does not require differentiating $v$ or dividing by an eigenvalue gap. Each $q_j$ is smooth as a function of all columns and $Q$ is Lipschitz. For instance $\|W_j\|\le p$, $\|\operatorname{div}_j W_j\|_\infty\le 2np$ and the Lipschitz constants of $q_j,Q$ on the product sphere are at most $C p^2$, by the product rule and $\|\dot A\|\le 2\sqrt p\|\dot U\|_F$.

### Negative moments

We claim
$$
\mathbb E Q^{-4}\le C p n^4 .
\tag{4}
$$
Given $u_j$, write $t_i=u_i^\top u_j$ for $i\ne j$. Conditional on these cosines, $W_j$ is a sum of independent uniform vectors in $u_j^\perp$ of lengths $\ell_i=|t_i|\sqrt{1-t_i^2}$. The variables $T_i=t_i^2$ before conditioning on their values are iid beta with parameters $1/2,(n-1)/2$.

In dimension $d=n-1\ge10$ the function $(\|y\|^2+\varepsilon)^{-4}$ is superharmonic. Its Laplacian is
$$
-8\frac{(d-10)\|y\|^2+d\varepsilon}{(\|y\|^2+\varepsilon)^6}.
$$
Consequently adding an independent uniform vector of any fixed length can only decrease the mean of this function, by the spherical mean inequality. Start with the longest of any nine summands, add all the others, and let $\varepsilon\downarrow0$. This gives
$$
\mathbb E[q_j^{-4}\mid u_j,(t_i)]
\le (\max_{i\text{ among nine}}\ell_i)^{-8}
\le\prod_{i\text{ among nine}}[T_i(1-T_i)]^{-4/9}.
$$
The expectation of each factor is
$$
\frac{\mathrm B(1/2-4/9,(n-1)/2-4/9)}
{\mathrm B(1/2,(n-1)/2)}\le C n^{4/9}
$$
by gamma ratios. Taking the product and using $Q^{-4}\le\sum_j q_j^{-4}$ proves (4). A single cosine would have a divergent negative moment here.

## 3. Bounding mass per unit length on exceptional sets

For bounded Lipschitz $a$ on the product of spheres let
$$
L_j(a)=a\,\operatorname{div}_j W_j+D_j a.
$$
For every interval $I$,
$$
\mathbb E[a M_j 1_{\{\lambda\in I\}}]
=\frac12\int_I\mathbb E[1_{\{\lambda\le y\}}L_j(a)]\,dy .
\tag{5}
$$
Indeed, test with a smooth compactly supported function of $\lambda$ and integrate its bounded primitive by parts in column $j$ using (2). The sign follows from $\mathbb E L_j(a)=0$. The eigenvalue is Lipschitz, so this uses only first weak derivatives. The density on the right is continuous by absence of atoms of $\lambda$.

We may multiply $a$ by a bounded measurable function of the other columns only, moving this multiplier through $L_j$ by conditioning. We may also use $a=\chi/Q$ for a bounded Lipschitz cutoff $\chi$. First use $\chi/(Q+\varepsilon)$ and then dominated convergence using (4). In particular
$$
|L_j(\chi/Q)|\le
\frac{2np|\chi|+p\|\nabla_j\chi\|}{Q}
+\frac{C p^3|\chi|}{Q^2}
\tag{6}
$$
almost everywhere, with the same bound for the regularizations.

For $0\le\chi\le1$, (3) and (5) now give
$$
\mathbb E[\chi 1_{\{\lambda\in I\}}]\le
\frac{|I|}{2}\sum_j\mathbb E |L_j(\chi/Q)|.
\tag{7}
$$
In particular $\lambda$ has a bounded density at each fixed pair of dimensions under consideration. If $p\asymp n$, $\chi$ has polynomial Lipschitz constant and both $\chi$ and its gradient vanish outside an event of superpolynomially small probability, the right side is $|I|$ times a superpolynomially small quantity. This follows by Cauchy–Schwarz, (4) and (6). The same is true in $X$ units by inserting the factor $h_n$.

## 4. Continuity even through possible eigenvalue collisions

A bounded density need not be continuous. We give the additional argument at fixed $n,p$. Let $G=\lambda-\lambda_2(A)$ and $\beta_j=\lambda_{\max}(B_j)$. Use two separate exclusions.

* For $Q\le\delta$, apply (7) to a cutoff equal to one up through $\delta$ and zero from $2\delta$ onward, linear in between. In (6) the derivative term is at most $C_p 1_{\{Q\le2\delta\}}Q^{-2}$ since the cutoff changes only when $\delta\le Q\le2\delta$. Dominated convergence gives $o_\delta(1)|I|$, uniformly in $I$.
* For $G\le\delta$ and $\lambda\in I=[a,b]$, rank-one interlacing implies $\beta_j\in[a-\delta,b]$ **for every** $j$. For $|I|\le\delta$, (3), the individual inequalities $M_j\ge0$ and (5) give
$$
\begin{aligned}
\Pr(G\le\delta,\lambda\in I)
&\le\sum_j\mathbb E[1_{\{\beta_j\in[a-\delta,b]\}}(M_j/Q)1_{\{\lambda\in I\}}]\\
&\le\frac{|I|}{2}\sum_j\mathbb E[1_{\{\beta_j\in[a-\delta,b]\}}|L_j(1/Q)|]
=o_\delta(1)|I| .
\end{aligned}
$$
The cutoff on $\beta_j$ is independent of column $j$ and costs no derivative. Each $\beta_j$ has no atoms by the [same characteristic-polynomial argument](edge-pairs.md) for $p-1\ge2$ columns. A finite measure weighted by the integrable $|L_j(1/Q)|$ still assigns zero mass to each level of $\beta_j$. Its masses of intervals of length at most $2\delta$ therefore vanish uniformly. Subdivide longer $I$ if necessary.

Choose a smooth cutoff between zero and one supported inside $\{G>\delta,Q>\delta\}$ and equal to one on $\{G\ge2\delta,Q\ge2\delta\}$. This is possible by compactness, without requiring smoothness of the second eigenvalue. On its support $\lambda$ is smooth with nonzero differential by (2)–(3). A finite cover by local coordinates with $\lambda$ as first coordinate and a smooth partition of unity give a continuous density for the cutoff measure. The two exclusions bound the essential supremum of the discarded density by $o_\delta(1)$. The resulting continuous densities are uniformly Cauchy because their essential and ordinary supremum distances agree. Their uniform limit represents the original law. Affine scaling gives the assertion for $X$.

## 5. Convergence of the unweighted density

We use the already derived [weighted profile](edge-pairs.md), whose proof through equation (5) is independent of this note. With $c_n=\sqrt{(n+2)/(2(n-1))}$, $N=\binom p2$ and $a_n(x)=\mathbb E[S1_{\{X\le x\}}]$ there, it gives
$$
g_n(x)=-\frac{h_n\sqrt N}{c_n}a_n(x),\qquad
\|g_n-m_n f_1\|_\infty\longrightarrow0 .
\tag{8}
$$
As a normalization check, summing (5) with $a=1$ gives the same formula since the sum of the divergences is $-n(\operatorname{tr}A^2-\mathbb E\operatorname{tr}A^2)$.

Set $\eta=n^{-1/2}\log n$. Define
$$
V=\max\{|\lambda-b_n|,\ \max_j |r_j-(1+(p-1)/n)|\}.
$$
The [spectral tails](edge-balls.md) and [conditional cosine bounds](edge-pairs.md) give $\Pr(V>\eta/2)=O_K(n^{-K})$ for every fixed $K$. This is a Lipschitz statistic with polynomial Lipschitz constant. Use (7) with a cutoff rising linearly from zero to one over $[\eta/2,\eta]$ in $V$. Thus on $\{V>\eta\}$ the contribution to the density of $X$ is superpolynomially small. The same holds for the weighted density since $M\le p^2$. On $\{V\le\eta\}$ the formula for $M$ gives $|M-m_n|\le C\eta$. It follows, first for interval integrals and then by continuity everywhere, that
$$
|g_n(x)-m_n f_n(x)|\le C\eta f_n(x)+O_K(n^{-K}).
$$
Since $m_n$ stays bounded away from zero and $g_n$ is uniformly bounded, absorb the first error to bound $f_n$ uniformly. Substitution and (8) prove (1).

## 6. Cross-check when there are fewer columns than rows

For $p\le n-1$ there is an independent way to see the uniform density limit, in essential supremum, that skips both the ball perturbation and the weighted identity. The Gram matrix $C=U^\top U$ has density proportional to
$$
(\det C)^{(n-p-1)/2}
$$
in the off-diagonal coordinates on positive definite correlation matrices. This is the [Lewandowski–Kurowicka–Joe family](https://www.sciencedirect.com/science/article/pii/S0047259X09000876). To verify the exponent, append column $j$ to a Gram matrix $C_0$ of size $j-1$. Its inner products $w$ with preceding columns have density proportional to $(\det C_0)^{-1/2}(1-w^\top C_0^{-1}w)^{(n-j-1)/2}$ by projecting a uniform direction onto their span. The Schur determinant formula telescopes the powers.

The exponent is nonnegative, so the Gram density is log-concave. The largest eigenvalue is convex, hence the CDF of $X$ is log-concave by [Prékopa's theorem](https://arxiv.org/pdf/1404.5886#page=13). It is absolutely continuous by dilation in the off-diagonal coordinates, where $\lambda_{\max}(C)-1$ is positively homogeneous and strictly positive away from the origin. Use the Gaussian comparison through Section 3 of [the interval proof](edge-balls.md) for weak convergence and the two left-tail bounds. Apply the log-CDF secant argument of its Section 5 directly. Only the extreme left near the lower endpoint needs modification.

At $y=b_n+h_n x>1$, dilating $C-I$ towards zero increases the density along a ray since its maximum is at $I$. Consequently
$$
F_n'(x)\le \binom p2\, h_n F_n(x)/(y-1)
$$
almost everywhere. For $x<-\log n+1$ and $y-1\ge1/n$ this tends to zero uniformly by the left tail. For $0<y-1<1/n$, all off-diagonal entries have absolute value at most $y-1$ by two-column interlacing. Taking disjoint pairs, independence and the single-cosine density bound $C_0\sqrt n$ give $F_n(x)\le(2 C_0\sqrt n(y-1))^{\lfloor p/2\rfloor}$. This also absorbs the singular denominator. At $p=n$ the determinant exponent is negative, and for $p>n$ the Gram matrix is singular. Hence this cross-check cannot replace the general proof.

## 7. Checks and scope

With a fixed background $B_j$ equal to a rank-$r$ orthogonal projector, $T=\|B_j u_j\|^2$ has beta parameters $r/2,(n-r)/2$. Here $\lambda=1+\sqrt T$, $q_j=T(1-T)$, $D_jT=2q_j$ and $\operatorname{div}_j W_j=r-nT$. Testing with $(\lambda-1)^{2k}$ and weight $q_j^{-s}$ gives
$$
\mathbb E\left[T^k q_j^{-s}\{r-2s+(4s-n)T+2k(1-T)\}\right]=0
$$
for $2s<\min(r,n-r)$. [The checker](check_edge_density.py) verifies 3,168 such identities by rational beta moments, including inverse weights. It also checks the scaling inequalities in the [ball argument](edge-balls.md) and [translation proof](edge-translation.md). Separate floating-point tests check 708 single-column derivatives, divergences and interlacing inequalities, and a frame with $Q>0$ but a repeated top eigenvalue. Thus excluding small $Q$ alone would leave a genuine smoothness issue.

```sh
python3 check_edge_density.py
python3 -c "from check_edge_density import numerical; numerical()"  # NumPy
```

[Correlation edge universality](https://arxiv.org/abs/1112.2381) and [sample correlation Tracy–Widom limits](https://arxiv.org/abs/1110.5208) are important precedents. The same sum of projectors, up to scale, occurs in [spatial-sign covariance matrices](https://arxiv.org/abs/1901.10549), where empirical spectral distributions and linear spectral statistics concern different observables. [Finite-population spectral limits](https://arxiv.org/abs/2301.11718) include permutation parallel analysis. [Rates for sample covariance CDFs](https://arxiv.org/abs/2108.02728) and [differentiable expansions for classical Gaussian and Laguerre ensembles](https://arxiv.org/abs/2403.07628) address related edge questions. Individually fixing every column radius removes the usual white Wishart joint eigenvalue density. This proof uses only the spherical model for the fresh law. It makes no priority claim.
