# How the second spectral moment detects the upper edge

**Research draft · 30 December 2026**

[Main result](edge-signs.md) · [Small-interval estimates](edge-balls.md) · [Unweighted density](edge-density.md) · [Quantitative translation](edge-translation.md) · [Pair expansion](orbit-cdf.md) · [Numerical checks](check_edge_signs.py)

This proves the normalized-column part of the [conditional edge result](edge-signs.md). All columns $u_j$ are iid uniform on $S^{n-1}$, with $p/n=\gamma_n\to\gamma\in(0,\infty)$. Put
$$
A=\sum_j u_j u_j^\top,\quad \lambda=\lambda_{\max}(A),\quad
X=(\lambda-b_n)/h_n,\quad
b_n=(1+\sqrt{\gamma_n})^2,\quad h_n=\sigma_n n^{-2/3},\quad
\sigma_n=(1+\sqrt{\gamma_n})^{4/3}\gamma_n^{-1/6}.
$$
Write $b,\sigma$ for the limits, $F_n$ for the CDF of $X$ and $f_1$ for the real Tracy–Widom density. Let $N=\binom p2$, $c_n=\sqrt{(n+2)/(2(n-1))}$. Define
$$
S=\frac{c_n}{\sqrt N}\sum_{j<k}(n(u_j^\top u_k)^2-1)
=\frac{\operatorname{tr}A^2-p-p(p-1)/n}{s_n},
\qquad s_n=\frac{2\sqrt N}{n c_n}\to 2\gamma .
$$
Each summand with the factor $c_n$ is a centered unit-variance degree-two pair harmonic. Distinct pairs are uncorrelated by conditioning on any shared column. Thus $s_n$ is the exact standard deviation of $\operatorname{tr}A^2$.

## 1. Integration by parts

Let $v$ be a top unit eigenvector and define
$$
M=\lambda^2-\sum_j (u_j^\top A u_j)(u_j^\top v)^2.
$$
For bounded continuously differentiable $\psi$ with bounded derivative,
$$
\mathbb E[S\psi(X)]=\frac{c_n}{h_n\sqrt N}\mathbb E[\psi'(X) M].
\tag{1}
$$
In fact the product-sphere Laplacian satisfies $-\Delta S=4n S$ because each term has degree two on two spheres. The largest eigenvalue is simple almost surely. One verification uses the discriminant of the smaller Gram matrix, of dimension $\min(n,p)$, as a real analytic function on the product of spheres. If $p\le n$, a positive definite tridiagonal matrix with unit diagonal and small nonzero off-diagonals gives a realizable simple spectrum. If $p>n$, start with this construction on $n$ columns and add the remaining columns along the leading left eigenvector. The discriminant is therefore nontrivial. The same argument with the characteristic polynomial at any fixed candidate eigenvalue gives absence of atoms, using a generic Gram matrix (or the explicit examples below).

At a simple eigenvalue the tangent gradients for column $j$ are
$$
\nabla_j\lambda=2(u_j^\top v)(v-(u_j^\top v)u_j),\qquad
\nabla_j\operatorname{tr} A^2=4(Au_j-(u_j^\top A u_j)u_j).
$$
Their summed inner product is $8M$, using $\sum_j (u_j^\top v)^2=\lambda$. Even at a tie the eigenvalue function is Lipschitz for each fixed $n,p$ by the variational principle. Thus the almost everywhere gradient is its weak gradient in local charts. Equivalently replace $\lambda$ by $\tau^{-1}\log\operatorname{tr}e^{\tau A}$, whose derivative in $A$ is a positive matrix of trace one converging to $vv^\top$ at simplicity. The tangent derivatives are bounded for fixed $n,p$ independently of $\tau$. Integration by parts and dominated convergence prove (1).

For the no-atom argument, at any fixed nonzero eigenvalue other than $p$ take all columns parallel to see that the characteristic polynomial can be nonzero. At $p$, use at least two nonparallel columns. The top eigenvalue cannot be zero.

### Independent derivation by a Gaussian change of covariance

Write $u_j=g_j/\|g_j\|$ and fix all columns except $g_j$. Set $B_j=A-u_j u_j^\top$, now a fixed matrix. Replace $g_j$ by $(I+t B_j)g_j$ and differentiate the expectation of $\psi(X)$ at zero. From the Gaussian density the score is $g_j^\top B_j g_j-\operatorname{tr} B_j$. Averaging out the independent radius changes this to $n(u_j^\top A u_j-1)-(p-1)$. Summed over $j$, the left side is therefore $n s_n\mathbb E[S\psi(X)]$. Differentiation under the density is justified at fixed dimensions by Gaussian domination for small $t$.

On the other hand, the unit direction has derivative $(I-u_j u_j^\top)B_j u_j$ with norm at most $p$. The normalized linear map is uniformly Lipschitz in $t$ near zero since the smallest singular value of $I+t B_j$ is at least $1/2$ for $|t|<1/(2p)$. Differentiating the statistic at simplicity and summing gives $2\mathbb E[\psi'(X) M]/h_n$. Thus the coefficient is $2/(n s_n h_n)=c_n/(h_n\sqrt N)$, in agreement with (1).

### Size and sign checks

Always $0\le M\le\lambda^2$. Uniformly over $j$,
$$
u_j^\top A u_j=1+(p-1)/n+O(n^{-1/2}\log n)
$$
outside events of probability smaller than any inverse power. Indeed given $u_j$ the other squared cosines multiplied by $n$ are independent, with moments bounded by the corresponding standard Gaussian even moments. Apply Bernstein and a union bound. By Sections 1–3 of [the small-interval proof](edge-balls.md), $|\lambda-b_n|\le h_n\log n$ with the same probability guarantee. Consequently
$$
M=m_n+O(n^{-1/2}\log n),\qquad
m_n=b_n(b_n-1-\gamma_n)=2b_n\sqrt{\gamma_n}.
\tag{2}
$$
Since $M\le p^2$ even on the exceptional set, the approximation holds also in each fixed moment norm. In particular
$$
n^{1/3}\mathbb E[S\psi(X)]\longrightarrow
\kappa\,\mathbb E\psi'(\mathrm{TW}_1),\qquad
\kappa=\frac{2b}{\sigma\sqrt\gamma}.
\tag{3}
$$
The positive sign agrees with increasing the second moment at a larger top eigenvalue. Without the factor $1/\sigma_n$ in the definition of $X$, the constant on the right would be $2b/\sqrt\gamma$ and the derivative would be evaluated at $\sigma\,\mathrm{TW}_1$.

## 2. A continuous weighted density

Let $a_n(x)=\mathbb E[S1_{\{X\le x\}}]$. It is continuous by absence of atoms and vanishes outside a bounded interval for each $n$. Applying (1) with $\psi(t)=\int_{-\infty}^t g(x)\,dx$ for smooth compactly supported $g$ gives the measure identity
$$
-a_n(x)\,dx=\frac{c_n}{h_n\sqrt N}\mathbb E[M1_{\{X\in dx\}}].
\tag{4}
$$
In particular $a_n\le0$ everywhere. We show
$$
\sup_x|n^{1/3}a_n(x)+\kappa f_1(x)|\longrightarrow0 .
\tag{5}
$$
This step needs additional information beyond (3). Take $w=n^{-3/8}$. By [the ball approximation](edge-balls.md),
$$
\sup_x\left|\frac{F_n(x+w)-F_n(x)}w-f_1(x)\right|\to0 .
$$
Indeed $n^{-2/5}=o(w)$ and $f_1$ is uniformly continuous. The probability of each such interval is $O(w)$. The average of $-n^{1/3}a_n$ on it is therefore $\kappa f_1(x)+o(1)$ uniformly, by (2), (4) and $n^{1/3}c_n/(h_n\sqrt N)\to1/(\sigma\gamma)$.

To remove the averaging use $\|S\|_{32}\le C$ uniformly. This follows by the homogeneous Gaussian lift and polynomial hypercontractivity as in [the pair-sum proof](orbit-cdf.md), since $S$ is a unit combination of bidegree $(2,2)$ harmonics. Its absolute integral over an event of probability $O(w)$ is $O(w^{31/32})$ by Hölder. Thus the oscillation of $n^{1/3}a_n$ on each such interval tends to zero since $1/3-(3/8)(31/32)<0$. This proves (5).

**A local consequence.** For any fixed $K>0$, uniformly over intervals $I$ of length at least $n^{-K}$,
$$
\frac{\Pr(X\in I)-\int_I f_1(x)\,dx}{|I|}\longrightarrow0 .
\tag{6}
$$
Indeed (4)–(5) imply $\mathbb E[M1_{\{X\in I\}}]=m_n\int_I f_1+o(|I|)$. Outside superpolynomial exceptions (2) bounds $M$ below by a positive constant. First deduce $\Pr(X\in I)=O(|I|)$, then replace $M$ by $m_n$ at cost $o(|I|)$. This upgrades interval control well beyond the scale of the ball comparison. To remove the lower bound on $|I|$ and obtain a continuous density one needs additional control of the exceptional sets per unit length. The [unweighted proof](edge-density.md) uses (4)–(5) above and a separate one-column identity to do this.

## 3. The sign reference

Write $F_n^*$ for the exhaustive conditional sign CDF. By column exchangeability every coefficient of a degree-two pair kernel in $1_{\{X\le x\}}$ equals $a_n(x)/\sqrt N$. Thus the leading projection is exactly $a_n(x)S$. The [multicolumn expansion](orbit-cdf.md) gives
$$
F_n^*(x)-F_n(x)=\sqrt{\frac{2}{n+2}}\,a_n(x) Z_n+R_n(x),\qquad
\left\|\sup_x|R_n(x)|\right\|_2=O(n^{-1}),
$$
where
$$
Z_n=\frac{n+2}{2\sqrt{(n-1)N}}
\sum_{j<k}\left(n\sum_i u_{ij}^2u_{ik}^2-1\right).
$$
It has variance one and converges to $N(0,1)$ by the [pair CLT](orbit-cdf.md). The representation also follows directly by averaging $(u_j^\top u_k)^2$ over signs and using the variance fraction $2/(n+2)$. Equation (5) now proves the uniform scaled CDF expansion in [the main theorem](edge-signs.md).

For $0<u<1$ let $q_n(u)=F_n^{-1}(u)$ and $q_n^*(u)=(F_n^*)^{-1}(u)$ use the generalized inverse. Uniformly on compact subintervals of $(0,1)$,
$$
n^{5/6}(q_n^*(u)-q_n(u))=\sqrt2\,\kappa Z_n+o_{\mathbb P}(1).
$$
Indeed $q_n$ converges uniformly there to $F_1^{-1}$ and $F_n(q_n(u))=u$. For bounded $t$, (6) gives $F_n(q_n(u)+t n^{-5/6})-u=t n^{-5/6} f_1(q_n(u))+o(n^{-5/6})$ uniformly, using monotonic bracketing near $t=0$. Insert the conditional CDF expansion at $t=\sqrt2\,\kappa Z_n\pm\epsilon$, initially restricting $Z_n$ to a large bounded interval. Positivity of $f_1$ gives the two inequalities for the inverse with high probability. Let the bound grow and $\epsilon\downarrow0$. This argument allows atoms in the conditional reference.
