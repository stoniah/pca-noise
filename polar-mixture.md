# How random variance changes hide random correlations

**Research draft · 30 December 2026**

[Testing theorem and upper bound](pair-sphericity.md) · [Earlier Gaussian result](one-gaussian.md) · [Checks](check_pair.py)

The [independent audit](polar-audit.md) computes the leading constant and controls the entire likelihood without a norm restriction. A [sharp power calculation](polar-power.md) matches this type of lower bound with a test for the repeated graph design.

We prove the lower bound for sphericity testing with **one** centered Gaussian residual vector. The construction also works for two independent Gaussian replicates with arbitrary common mean. The graph in the construction is classical. Its unusual spectral asymmetry lets a random diagonal perturbation cancel much of the evidence of random correlations.

Let $P=UU^\top$ have rank $r$ in $n$ rows with $U^\top U=I_r$. The data in basis coordinates are $N(0,\Sigma)$ where $\Sigma=U^\top\operatorname{diag}(v)U$ with $v_i\in[a,b]$, $0<a<b$. Test $\Sigma=\lambda I$ for some $\lambda$ against large

$$
H=\frac1r\left\|\Sigma-\frac{\operatorname{tr}\Sigma}{r}I\right\|_F^2 .
$$

**Claim.** Even if every row of $U$ is supported on at most two coordinates, no test works uniformly at a sufficiently small fixed multiple of

$$
r^{-1/2}+\frac1r\min\{(n-r)^{7/13},r^{7/10}\}
$$

in $H$, for any fixed positive error budgets $\alpha,\beta$ with $\alpha+\beta<1$. This gives the same lower bound for unrestricted designs. All order constants below are independent of dimension.

## 1. One graph, two perturbations

Take an odd prime $q$. We need an undirected simple graph with adjacency matrix $A$, $N=q^4$ vertices, degree $d\asymp q^3$, and

$$
A=A_+-A_-,\qquad \|A_+\|_F^2=O(q^6),\qquad \|A_-\|_{\rm op}=O(q^2).
$$

Here both spectral parts are positive semidefinite. The total square energy is $Nd\asymp q^7$. We use the [elliptic affine polar graph](https://aeb.win.tue.nl/drg/graphs/VO.html) in dimension four, also used in [Correia, Section 4](https://zenodo.org/records/25261405). See [Elphick and Linz, Theorem 4](https://arxiv.org/abs/2311.11530) for the corresponding asymmetry using generalized quadrangles.

For completeness join two vectors in $\mathbb F_q^4$ when their nonzero difference satisfies $xy+z^2-c t^2=0$ for a fixed nonsquare $c$. Here is a direct spectrum calculation. Let $\chi(u)=\exp(2\pi i u/q)$. At frequency $(i,j,k,l)$ the adjacency eigenvalue is the character sum over all zeros less one. Insert $q^{-1}\sum_s\chi(s(xy+z^2-ct^2))$ for the indicator of a zero. The $s=0$ term contributes $q^3$ only at frequency zero. For $s\ne0$, summing over $x,y$ with the linear character gives $q\chi(-ij/s)$. Completing squares in $z,t$ gives $-q\chi((-k^2+l^2/c)/(4s))$. Indeed the binary form has only one zero and $q+1$ solutions at each nonzero value by the norm map from $\mathbb F_{q^2}$, whose multiplicative group is cyclic. Thus after division by $q$, the remaining sum is $-q$ times either $q-1$ or $-1$ according as the combined phase coefficient vanishes or not. The degree is $(q-1)(q^2+1)$ and the two other eigenvalues are $q-1$ and $-q^2+q-1$. These give the required bounds.

**Projection.** In one block of $N$ residual dimensions use one row $e_i/\sqrt2$ per vertex and two rows $(e_i\pm e_j)/(2\sqrt d)$ per edge. Summing outer products gives $I_N$. There are $N(1+d)$ rows.

**Prior.** Normalize variances by $v_0=(a+b)/2$. The null is identity. Put $\gamma=\eta/d$ with fixed small $\eta>0$. Let $X$ be the following symmetric perturbation.

* Each off-diagonal edge has an independent fair sign times $\gamma$, reflected across the diagonal. Nonedges vanish.
* The diagonal is $D^{1/2}\epsilon$ with $D=2\gamma^2 A_-$, where $\epsilon$ has independent fair signs independent of the edges.

The resulting covariance $I+X$ is implemented by normalized raw variances $1+2X_{ii}$ on singleton rows and $1\pm2\eta\,\operatorname{sign}(X_{ij})$ on the two rows of each edge, using matching signs. The off-diagonal part has operator norm at most $\eta$. The diagonal vector has Euclidean norm at most $\sqrt{N\|D\|_{\rm op}}=O(\eta)$. Choose $\eta$ so all raw variances after restoring scale belong to $[a,b]$ and $\|X\|_{\rm op}\le1/4$ for every sign choice. The off-diagonal contribution alone to squared Frobenius distance from any scalar matrix is $v_0^2 Nd\gamma^2\asymp q$.

## 2. Cancellation in the Gaussian likelihood

Take an independent copy $Y$ of $X$. For one observation, the null second moment of the mixture likelihood ratio is

$$
\mathbb E\det(I-XY)^{-1/2}.
$$

This follows by integrating the product of Gaussian densities divided by the null density, as in [the replicated calculation](replicates.md). The precision is positive definite since $2/(1+1/4)>1$. We will condition each draw on a separate high-probability event in Section 3. First compute moments without conditioning.

Write $L=\operatorname{tr}(XY)$, $V=\operatorname{tr}((XY)^2)$, $W=\gamma^2 A$. In the expansion of the second moment the first even term after one is $\mathbb E(L^2+2V)/8$. The two contractions give

$$
\begin{aligned}
\mathbb E L^2&=\|D\|_F^2+2\|W\|_F^2,\\
\mathbb E V&=\sum_i D_{ii}^2+2\langle D,W\rangle+\|W\|_F^2,\\
\mathbb E(L^2+2V)&=\|D+2W\|_F^2+2\sum_i D_{ii}^2=O(q^{-6}).
\end{aligned}
$$

For the second identity expand $\sum X_{ij}Y_{jk}X_{kl}Y_{li}$. Nonzero terms either have all four indices equal, use one diagonal pair and one repeated edge in either order, or alternate between two distinct endpoints. For the last line use $D+2W=2\gamma^2 A_+$ and $(A_-)_{ii}=(A_+)_{ii}$.

Without the diagonal perturbation the last line would be $4\gamma^4Nd\asymp q^{-5}$. The change in order depends on the one-sample coefficient. For two independent observations at the same parameter, the determinant exponent doubles. The corresponding even term becomes $\mathbb E(L^2+V)/2$, which retains a positive multiple of $\mathbb E L^2$.

## 3. Bounding the rest of the likelihood

Here are details ensuring that higher moments do not undo the cancellation. Let $G$ be the covariance of the vector of all $N^2$ entries of $X$, including both orientations. From the independent edges and diagonal covariance,

$$
\|G\|_{\rm op}=O(q^{-4}),\quad
\|G\|_F^2=O(q^{-5}),\quad
\|X\|_F^2=O(q),\quad
\|\mathbb E X^2\|_{\rm op}=O(q^{-3}).
$$

Indeed $G$ consists of $D$ and one two-by-two all-ones block times $\gamma^2$ per edge, with remaining zeros. The third bound is deterministic. The last expectation is diagonal with entries $d\gamma^2+D_{ii}$. In particular

$$
\mathbb E\|XY\|_F^2=\operatorname{tr}((\mathbb E X^2)^2)=O(q^{-2}).
$$

**Bound for $V$.** For a vector $z=R\epsilon$ with independent fair signs and covariance $G=RR^\top$, any deterministic coefficient matrix $C$ satisfies

$$
\operatorname{Var}(z^\top C z)\le2\|R^\top C R\|_F^2
\le 2\|G\|_{\rm op}^2\|C\|_F^2 .
$$

This follows by symmetrizing and pairing distinct signs. Given $X$, $V$ is such a form in the entries of $Y$ with coefficient operator $B\mapsto XBX$ of Frobenius norm $\|X\|_F^2$. The conditional variance is $O(q^{-6})$. The conditional mean is a quadratic form in the entries of $X$ with coefficient matrix a rearrangement of $G$, since its coefficient on $X_{ij} X_{kl}$ is $G_{jk,li}$. Its variance is $O(q^{-13})$. As $\mathbb E V=O(q^{-5})$, this proves $\mathbb E V^2=O(q^{-6})$.

**Restriction of the prior.** Condition each draw independently on $\|X\|_{\rm op}\le C_0/q$ for a sufficiently large fixed $C_0$. The rejected probability is at most $\exp(-c_0 q^2)$ for large $q$. In fact each diagonal entry is a sign sum with variance at most $Cq^{-4}$, so a union bound at threshold proportional to $1/q$ suffices. For each fixed unit vector the off-diagonal quadratic form has sign coefficients with sum of squares at most $2\gamma^2=O(q^{-6})$. A $1/4$-net of the unit sphere of size at most $9^N$ and the subgaussian sign bound at a sufficiently large multiple of $1/q$ give the claim. The operator norm is at most twice the maximum absolute quadratic form on this net by approximation.

The new prior is centrally symmetric. All preceding polynomial moment calculations of fixed degree change by at most an exponentially small amount because the original norms are polynomially bounded. In particular the cancellation survives. Use expectations under the restricted prior from here on.

**Expansion.** Put $B=XY$ and $T=\operatorname{tr}(B^3)$. We have $\|B\|_{\rm op}=O(q^{-2})$ and $\|B\|_F^2=O(q^{-1})$ deterministically. Therefore

$$
\det(I-B)^{-1/2}
=\exp(L/2+V/4+T/6+R_4),\qquad
|R_4|\le C q^{-4}\|B\|_F^2 .
$$

Use the convergent trace series, valid even for the nonsymmetric product by differentiating $\log\det(I-tB)$ along the segment from zero to one. For $j\ge2$ the trace of $B^j$ is bounded in absolute value by $\|B\|_F^2\|B\|_{\rm op}^{j-2}$. Consequently

$$
\mathbb E|R_4|=O(q^{-6}),\quad
\mathbb E T^2=O(q^{-7}),\quad |V|=O(q^{-1}).
$$

For $T^2$ use $\mathbb E\|B\|_F^4\le O(q^{-1})\mathbb E\|B\|_F^2$. We also have $\mathbb E L^4=O(q^{-10})$. Before conditioning, $L$ is a bilinear form of two independent sign vectors with coefficient matrix of squared Frobenius norm $\|G\|_F^2$. Conditioning on one vector and using the fourth moment of a sign sum, then Cauchy–Schwarz on the squared row sums of the other form, bounds its fourth moment by $9\|G\|_F^4$. Restriction preserves the order.

The event $|L|>1$ has probability at most $C\exp(-c q^3)$. Before restricting $Y$, conditional on $X$ the sign sum $L$ has variance at most $\|G\|_{\rm op}\|X\|_F^2=O(q^{-3})$. Restriction costs a bounded probability factor. Even the exponential integrand on this event is bounded by $\exp(Cq)$ as $|L|\le Cq$. Thus it can be omitted from the expansion with exponentially small error.

On the rest, removing $R_4$ costs $O(q^{-6})$ in expectation. Expand the remaining exponential to order two. The absolute cubic remainder has expectation $O(q^{-6})$ by the bounds on $L^4,V^2,T^2$ and boundedness on this event. Odd terms under $X\mapsto-X$ vanish, including $LV$ and $VT$. The term $LT$ has absolute expectation $O(q^{-6})$ by Cauchy–Schwarz. This leaves precisely

$$
1+\frac18\mathbb E(L^2+2V)+O(q^{-6})=1+O(q^{-6}).
$$

This is a bound on the actual likelihood second moment for the restricted mixture. Small fourth-order evidence by itself would not suffice.

## 4. Fitting the blocks to the dimensions

Take $m=\lfloor c_1 q^6\rfloor$ independent blocks with small fixed $c_1>0$. The second moment is at most $\exp(C c_1)$, giving total variation at most $\sqrt{\exp(C c_1)-1}/2$. Choose $c_1$ to make this less than $1-\alpha-\beta$. The blocks consume $m N$ dimensions and $mNd$ extra rows. Fill leftover rank by identity rows and pad extra rows with zeros. Set all remaining variances to $v_0$.

By Bertrand's postulate we can take an odd prime $q$ of order $\min\{r^{1/10},(n-r)^{1/13}\}$ below that minimum whenever it is sufficiently large. Then $mN\le r$ and $mNd\le n-r$. All alternatives satisfy

$$
rH\ge m v_0^2 Nd\gamma^2\gtrsim q^7
\asymp\min\{r^{7/10},(n-r)^{7/13}\}.
$$

The small total variation precludes the desired error budgets. For the other term and bounded minima, use an identity block of rank $r$ with zero padding. The $s=1$ blocks of [the replicate lower bound](replicates.md) at two samples give $H\asymp r^{-1/2}$ even with two observations. Their square orthogonal blocks are permitted pair designs. A test on one sample can ignore the second. Taking the larger of the two lower bounds proves the claim up to constants.

Finally, in the two-replicate experiment with arbitrary common mean, mix over the [Gaussian mean prior](one-gaussian.md) conditional on each covariance, under the null as well. The normalized sum becomes independent pure noise of covariance $b I$ under either prior, and the difference has exactly the single-vector experiment. The same lower bounds follow. $\square$

## 5. Checks and limits

[check_pair.py](check_pair.py) computes every common-neighbor count for three polar graphs and checks the spectral arithmetic. The ratio of the corrected to the uncorrected second-order expression is about 0.694, 0.529 and 0.422 at $q=3,5,7$. Numerical checks realize one covariance directly as a compression of the prescribed raw variances. These calculations concern the unrestricted moments before conditioning. The asymptotic likelihood control is a hand proof.

A separate four-cycle check averages the trace contractions over every pair of sign draws, and independently evaluates the full determinant integral at $\gamma=0.01$ with 45-digit decimal arithmetic. Dividing chi-square divergence by $\gamma^4$ gives 4.00000032 without the diagonal and 3.00000063 with it for one observation. For two observations the values are 12.00000164 and 14.00000363. This small example illustrates why the sample count matters.

The construction uses standard affine polar graphs and the Gaussian determinant method familiar from [covariance testing](https://arxiv.org/abs/1205.4219). The role of the negative spectral part here is to prescribe covariance **between unknown diagonal parameters under a prior**. The raw Gaussian observations remain independent conditional on the parameters. Neither nuisance correlations in the observed raw noise nor a random design are required. No claim of priority is made.
