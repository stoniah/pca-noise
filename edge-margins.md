# What column lengths tell us about the spectral edge at fixed trace

**Hand proof · 30 December 2026**

[Raw sign experiment](edge-trace.md) · [Unit columns](edge-signs.md) · [Checks](check_margins.py)

Take a white real Gaussian matrix and divide it by its Frobenius norm. Which features of the column lengths help predict its largest singular value? To first order only the dispersion of the squared lengths matters. We prove this first for **every** square-integrable spectral statistic and then identify the smaller scale specific to the top eigenvalue.

## 1. Experiment and result

Let $X$ be uniform on the Frobenius unit sphere of real $n\times p$ matrices, $n,p\ge 2$. Put
$$
N=np,\quad B=X^\top X,\quad J=pB,\quad C_j=B_{jj},\quad
H=\operatorname{tr} B^2,\quad L=\sum_j C_j^2 .
$$
Here $C$ denotes the vector of squared lengths. Write $P_C,P_E,P_A$ for conditioning on that vector, the eigenvalues of $B$, and all entry magnitudes respectively. In particular $P_C$ applied to a spectral statistic redraws independent column directions with the observed lengths. $P_A$ redraws signs and $P_C P_A=P_C$. All asymptotic statements assume $p/n\to\gamma\in(0,\infty)$.

Let $S=(H-\mu)/\tau$ and $Z=(L-\mathbb E L)/\sqrt v$ be standardized. With $\alpha=n/2$,
$$
\mu=\frac{n+p+1}{N+2},\qquad
v=\frac{2\alpha(\alpha+1)(p-1)}{(p\alpha+1)^2(p\alpha+2)(p\alpha+3)},\qquad
r=\frac{2(n-1)}{n(p+2)},\qquad
\tau^2=(1-1/n)^2 v/r .
$$

**Projection theorem.** Every centered spectral statistic $f$ satisfies
$$
P_C f=\sqrt r\,\mathbb E[S f] Z + R_f,\qquad
\|R_f\|_2\le K n^{-1}\|f\|_2,\qquad \mathbb E[Z R_f]=0.
\tag{1}
$$
The residual operator order is sharp. For all sufficiently large comparable dimensions the maximal correlation between the spectrum and the diagonal is exactly $\sqrt r$. For any real spectral statistic $T$, taking $f_x=1_{\{T\le x\}}-\Pr(T\le x)$ gives
$$
\left\|\sup_x |R_{f_x}|\right\|_2=O(n^{-1})
\tag{2}
$$
uniformly in $T$, including distributions with atoms.

**Edge theorem.** Put $\gamma_n=p/n$, $b_n=(1+\sqrt{\gamma_n})^2$, $\sigma_n=b_n^{2/3}\gamma_n^{-1/6}$ and $h_n=\sigma_n n^{-2/3}$. Write $\lambda=\lambda_{\max}(J)$ and $Y=(\lambda-b_n)/h_n$. Denote its exact CDF by $F$, and its CDF given $C$ by $F_C$. Define
$$
c_n=\frac{2}{p(N+2)\tau h_n},\qquad
m_n=2\sqrt{\gamma_n} b_n,\qquad d_n=c_n m_n\sqrt r .
$$
Then
$$
\left\|\sup_x |F_C(x)-F(x-d_n Z)|\right\|_2=O(n^{-1}),
\tag{3}
$$
and for the real Tracy–Widom density $f_1$,
$$
\left\|\sup_x |F_C(x)-F(x)+d_n Z f_1(x)|\right\|_2=o(n^{-5/6}).
\tag{4}
$$
Here $n^{5/6}d_n\to 2\sqrt2\, b/(\gamma\sigma)$ with $b,\sigma$ the limits of $b_n,\sigma_n$, and $Z\Rightarrow N(0,1)$. The shift represents increased edge values for more dispersed column energies. The analogous statement for row energies follows by transposing and rescaling.

The exhaustive sign CDF $F_A$ therefore satisfies
$$
\mathbb E\sup_x|F_A(x)-F(x)|\ \ge\
d_n\sqrt{2/\pi}\,\|f_1\|_\infty+o(n^{-5/6}).
\tag{5}
$$
Indeed conditional Jensen gives the expected supremum for $F_C$ as a lower bound. On the other hand the [angular comparison](orbit-cdf.md) conditional on $C$ gives $\|\sup_x |F_A-F_C|\|_2=O(n^{-1/2})$. Together with (3)–(4) this improves the earlier [fixed-trace upper bound](edge-trace.md) by removing its logarithm. The [full sign calculation](fixed-edge.md) closes this gap by controlling the additional angular terms. The larger $n^{-1/3}$ effect of a **random total** in the raw experiment is a separate fluctuation.

## 2. Conditional expectation as a polynomial operator

Conditional on $C=c$, write $X_j=\sqrt{c_j}u_j$ for iid uniform unit directions in $\mathbb R^n$. Thus
$$
P_C H=1/n+(1-1/n)L,\qquad
P_E L=(1+2H)/(p+2).
$$
The second equality averages over the right orthogonal group using fourth moments of a uniform unit vector in $\mathbb R^p$. It holds also for singular $B$. The Dirichlet law of $C$ with parameters $\alpha$ gives $\mathbb E L=(\alpha+1)/(p\alpha+1)$ and the displayed $v$ by its fourth moments. Centering the two identities yields the formulas for $\mu,\tau$, as well as $P_C S=\sqrt r Z$ and $P_E Z=\sqrt r S$.

On functions of $C$, consider the positive self-adjoint operator $K=P_C P_E P_C$. Its kernel draws the directions and a fresh independent Haar matrix $O\in O(p)$, then returns the diagonal
$$
c'_l=(O^\top M O)_{ll},\qquad M_{ij}=\sqrt{c_i}\sqrt{c_j}\,u_i^\top u_j .
$$
Right rotation samples the Gram matrix given its spectrum by invariance. The output of $K$ is permutation symmetric as a function of its input. Polynomials of degree at most $k$ map to polynomials of degree at most $k$, since the sign symmetries of the $u_j$ remove every odd power of a square root. Hence the orthogonal increments by degree are invariant, and together they are dense by polynomial approximation on the simplex.

For an eigenfunction of nonzero eigenvalue $\eta$ on increment $k\ge 1$, let $P$ be its leading homogeneous part in coordinates translated to the zero-sum subspace. This part is symmetric and nonzero by full relative support and orthogonality. Then
$$
\eta P(x)=\mathbb E P(x'),\qquad \sum_j x_j=0,
\tag{6}
$$
where $x'$ is obtained by the same rotation formula with $x$ replacing $c$. Indeed the degree-$k$ term on the right follows by translating $c$ by a multiple of $x$ and matching the highest power after averaging. The polynomial identity extends to complex $x$. Choose a square root for each coordinate and use transpose throughout the formula for $M$. The expectation is branch independent. In particular $\sum x'_j=0$.

There is no symmetric linear part. The quadratic part is spanned by $\sum x_j^2$, giving just the eigenvector $Z$ with eigenvalue $r$. In degree three for $p\ge3$ the only candidate is $\sum x_j^3$. For traceless $M$, the sixth sphere moment gives
$$
\mathbb E_O\sum_l(x'_l)^3=\frac{8\operatorname{tr}M^3}{(p+2)(p+4)},\qquad
\mathbb E_u\operatorname{tr}M^3=(1-3/n+2/n^2)\sum_j x_j^3 .
$$
For the first identity expand the third moment of a standard Gaussian quadratic form and divide by the sixth radial moment. In the second, the directional factors for one, two or three distinct indices are $1,1/n,1/n^2$. The corresponding sums of coordinate products are $1,-3,2$ times the cubic power sum. Thus the cubic increment has eigenvalue $8(n-1)(n-2)/(n^2(p+2)(p+4))$ on its symmetric line. This line exists by projecting the cubic off lower degrees. It yields the claimed sharpness since the singular values of $P_C$ restricted to spectral functions are square roots of the eigenvalues of $K$.

## 3. Uniform control of all higher degrees

The complex extension in (6) lets us retain a deterministic contraction when some coordinates have negative real part. Indeed
$$
\|x'\|_1\le \sum_l\Big\|\sum_j O_{jl}\sqrt{x_j}u_j\Big\|_2^2
=\|x\|_1 ,
$$
using the Hermitian norm to bound the absolute value of a bilinear square. For $s=2,3$ we also have
$$
\mathbb E\|x'\|_2^{2s}\le K_s(p^{-1}+n^{-1})^s\|x\|_2^{2s}.
\tag{7}
$$
To see this, conditional on $M$, for a Haar column $o$,
$\mathbb E|o^\top M o|^{2s}\le K_s p^{-2s}\|M\|_F^{2s}$.
For a real standard Gaussian vector the traceless quadratic form has squared second norm $2\|M\|_F^2$ by Wick's rule. Use Gaussian polynomial hypercontractivity on real and imaginary parts, then divide by the radial moment of order $4s$. Bounding the $s$-th power of a sum by $p^{s-1}$ times the sum of powers gives a factor $K_s p^{-s}$ overall. Finally
$$
\big\|\|M\|_F^2\big\|_{L^s}
\le\sum_i |x_i|^2+\frac{K_s}{n}\sum_{i\ne j}|x_i||x_j|
\le (1+K_s p/n)\|x\|_2^2
$$
by the $2s$-th moment of a spherical coordinate. No independence of the rotated columns is required.

For every $k\ge 2s$, use the norm on homogeneous polynomials given by the supremum of
$$
\frac{|P(x)|}{\|x\|_2^{2s}\|x\|_1^{k-2s}}
$$
over nonzero complex zero-sum vectors. It is finite and positive for the leading part. Applying (6) and (7) bounds $\eta$ by $K_s(p^{-1}+n^{-1})^s$ uniformly in $k$. Taking $s=2$ proves (1) with the cubic calculation. Taking $s=3$ gives the stronger operator bound $O(n^{-3/2})$ for the output on increments of degree at least six. More explicitly, for an output projection $Q$ onto the chosen increments, the squared norm of $QP_C P_E$ is the norm of $QKQ$.

For (2) use the [randomized probability scale](orbit-cdf.md) with the auxiliary mark averaged out. Over an interval of length $\delta$, the centered input increment has second norm at most $\sqrt\delta$. Split the output into the leading quadratic, degrees three through five, and the rest. The first two pieces have increment fourth norms bounded by $K n^{-1/2}\sqrt\delta$ and $K n^{-1}\sqrt\delta$. Indeed they are restrictions of polynomials in $X$ of degree at most ten, homogenized to ten by multiplying terms by powers of $\|X\|_F^2$. Gaussian hypercontractivity transfers to the sphere by radial independence and monotonicity of radial moment norms. The high part has increment second norm at most $K n^{-3/2}\sqrt\delta$.

Summing fourth moments across adjacent dyadic intervals at level $j$ gives an extra factor $2^{-j/4}$ relative to the low pieces' unit-interval bounds. Summing levels bounds their suprema and their within-cell oscillations starting at any level. Their coefficients are continuous by the input increment bound. For the high piece, summing squares costs $O(n^{-3/2})$ per level on the grid. Stop at $j=\lceil 8\log_2 n\rceil$. Between endpoints use monotonicity of the original conditional CDF, adding at most $2^{-j}$ and the oscillations of the low pieces. The high piece costs $O(n^{-3/2}\log n)$ overall. Restricting to the original thresholds proves (2).

Even the CDF residual order in (2) is attained for some spectral statistics. Take a unit cubic eigenvector $q(C)$ with eigenvalue $\eta$ as above. Then $W=P_E q/\sqrt\eta$ is a centered unit vector and has bounded fourth norm, since averaging over orthogonal rotations preserves polynomial degree at most six in $X$. Consequently $\mathbb E|W|$ is bounded below by interpolation. The centered indicator for $W\le0$ has residual inner product $-\sqrt{\eta}\,\mathbb E|W|/2$ with $q$. This gives the lower bound in second norm. The bound concerns worst-case statistics and need not be attained at the spectral edge.

## 4. The coefficient at the edge

On the sphere in $\mathbb R^N$, $-\Delta S=4(N+2)S$. In ambient coordinates the Laplacian of $H$ is $4(n+p+1)\|X\|_F^2$, so subtracting $\mu\|X\|_F^4$ gives a harmonic quartic. At a simple top eigenvalue with unit eigenvector $w$, the ambient gradients of $H$ and $\lambda$ are $4XB$ and $2pXww^\top$. Removing their radial parts gives spherical inner product $8\lambda(\lambda/p-H)$. The top is simple almost surely by the discriminant of the smaller Gram matrix. The largest eigenvalue is Lipschitz on this sphere, so the almost everywhere derivative gives its weak gradient. Spherical integration by parts for smooth bounded tests with bounded derivative yields
$$
\mathbb E[S\psi(Y)]=c_n\mathbb E[M_*\psi'(Y)],\qquad
M_*=\lambda(\lambda-pH)\ge0 .
\tag{8}
$$
The inequality follows because $pH$ is an eigenvalue average with weights given by the eigenvalues divided by their sum. With $a(x)=\mathbb E[S1_{\{Y\le x\}}]$ the measure $\mathbb E[M_*1_{\{Y\in dx\}}]$ thus has density $g(x)=-a(x)/c_n$. This follows by distributional differentiation against compactly supported tests, with the integration constant fixed by compact support at each dimension. $Y$ has no atoms by the characteristic polynomial for any positive candidate eigenvalue and the deterministic positive lower bound for the top. Hence this version of $g$ is continuous.

Here is a short check of the small intervals needed for (8), including the square case. For any interval $I$ of length $t$,
$$
\Pr(Y\in I)\le K(t+n^{-7/6}),\quad
\sup_x\left|n^{1/2}\Pr(x<Y\le x+n^{-1/2})-f_1(x)\right|\to0 .
\tag{9}
$$
The [Gaussian edge limit and deviation bounds](edge-balls.md) together with concentration of the independent chi-square total give $Y\Rightarrow F_1$ and bounded moments of each fixed order. For the latter, use those bounds at $1\le t\le\log n$ with a constant fraction of $t$ and a trace error at most $h_n t$ times a sufficiently small constant. Beyond $\log n$ the polynomial deterministic bound $\lambda\le p$ suffices.

Multiply $X$ by $U^{1/N}$ for independent uniform $U$ on $(0,1)$. This produces uniform volume measure on the Frobenius ball. The ordered positive singular values $s_i$ of the resulting matrix have joint density proportional to
$$
1_{\{\sum s_i^2\le1,\ s_1>\ldots>s_{\min(n,p)}>0\}}
\prod_i s_i^{|n-p|}\prod_{i<j}(s_i-s_j)(s_i+s_j).
$$
This is the usual real singular-value Jacobian, also obtained by cancelling the Gaussian weight in [the Wishart density](https://arxiv.org/pdf/math/0607331#page=5). All factors are log-concave on this convex support. The marginal of $s_1$ is log-concave by [Prékopa's theorem](https://arxiv.org/abs/1404.5886). For $V=2\sqrt{b_n}(\sqrt p\,s_1-\sqrt{b_n})/h_n$ we have $V\Rightarrow F_1$ by the radial coupling. Its densities converge uniformly to $f_1$. To check this, the CDFs are also log-concave, so on compact intervals the [secant argument](edge-balls.md) for log CDFs gives convergence of densities. The log CDFs converge uniformly there to a continuously differentiable function and the one-sided slopes are trapped by the left and right difference quotients. The densities are continuous in the interior by log-concavity. For the tails choose fixed points far to either side with limiting density arbitrarily small and strictly below its value at zero. Eventually the densities are decreasing outwards beyond those points by log-concavity, giving uniform control.

For clarity the ball statistic on the squared scale is $V+h_n V^2/(4b_n)$. On $|V|\le 2\log n$ its derivative is $1+o(1)$ and the argument changes by $o(1)$. Outside that range the probability is smaller than every inverse polynomial by the preceding tails and the radial coupling. Finally the ball statistic differs from $Y$ by at most $O(n^{-4/3}\log^2 n)$ except with superpolynomially small probability since $-\log U\le\log^2 n$ there and $\lambda$ is bounded on the good event. This proves both estimates in (9). Using a log-concave density for the fixed-trace **eigenvalues** directly would run into a negative exponent for square matrices.

The formulas in Section 1 imply $\tau\sim 2/N$, $c_n\asymp n^{-1/3}$ and $p\mu=1+\gamma_n+O(n^{-1})$. By the fixed-order moment bounds for $S$ and $Y$,
$\|M_*-m_n\|_2=O(n^{-2/3})$.
For any interval of length $t$ and its endpoints $x,y$, (8)–(9) give
$$
|g(x)-g(y)|\le K n^{1/3}(t+n^{-7/6})^{3/4},\qquad
\left|\int_I g-m_n\Pr(Y\in I)\right|
\le K n^{-2/3}(t+n^{-7/6})^{1/2}.
\tag{10}
$$
Use Hölder with $\|S\|_4$ for the first bound and Cauchy–Schwarz for the second. Averaging over length $n^{-1/2}$ in (10) and using (9) gives $\|g/m_n-f_1\|_\infty=o(1)$. Substitution in (1)–(2) proves (4).

For (3) put $D=d_n Z$, $t=|D|$. Integrate (10) between $x-D$ and $x$ to bound
$$
|F(x)-F(x-D)-Dg(x)/m_n|
\le K\left(t n^{1/3}(t+n^{-7/6})^{3/4}
+n^{-2/3}(t+n^{-7/6})^{1/2}\right).
$$
The bound is simultaneous for all intervals, so random lengths are allowed. Its second norm is $O(n^{-9/8}+n^{-13/12})$ by the polynomial moment bounds for $Z$. Apply (2).

Finally write $C_j=(1+\sqrt{2/n}\,A_j)/(p(1+\sqrt{2/n}\,\bar A))$ with independent standardized chi-square variables of $n$ degrees of freedom. Then
$$
L-1/p=\frac{2}{np}\frac{p^{-1}\sum_j A_j^2-\bar A^2}{(1+\sqrt{2/n}\,\bar A)^2}.
$$
The denominator correction and $\bar A^2$ are $O_P(1/p)$ at comparable dimensions. The central limit theorem for $A_j^2$ applies by bounded fourth moments of the squares and variance $2+12/n$. The exact mean differs from $1/p+2/(np)$ by $O(1/(np^2))$ and $v\sim 8/(n^2p^3)$. This proves the claimed limit for $Z$.

## 5. How much of the sign reference is explained by both margins?

Let $R_i=\sum_j X_{ij}^2$ and let $Z_R$ be the standardized sum of the $R_i^2$. Put $r_R=2(p-1)/(p(n+2))$, $d_R=c_n m_n\sqrt{r_R}$, and $D_+=d_n Z+d_R Z_R$. For every threshold, let $A_+(x)$ be the least-squares projection of $F_A(x)-F(x)$ onto sums of centered functions of $C$ and centered functions of $R$. Then
$$
\left\|\sup_x |A_+(x)-[F(x-D_+)-F(x)]|\right\|_2=O(n^{-1}).
\tag{11}
$$
Use the separable version specified below. This projection permits arbitrary functions of each margin separately. Conditioning on the joint pair $(C,R)$ can also use interactions and is a different operation.

To see this, on centered spaces let $U(a,b)=a(C)+b(R)$ with the direct sum norm on inputs. By the [Dirichlet margin bound](edge-trace.md), $\|U^*U-I\|\le\rho=O(n^{-1})$. Thus $U$ has closed range and the projection is $U(U^*U)^{-1}U^*$. Since $U^*P_A=U^*$, its input after $U^*$ is the pair of marginal CDF differences. The row version of (1) uses the **same** $S$ since $\operatorname{tr}[(XX^\top)^2]=H$. Thus each marginal has the coefficient $a(x)$ from (8) times its own square root multiplier. No aspect-ratio conversion of $Y$ is needed.

Here are details ensuring that the inverse introduces no supremum loss at the required order. Write $T_0=U^*U-I$. Its off-diagonal entries are conditional expectations between margins. Expand $(U^*U)^{-1}$ as $\sum_{k\ge0}(-T_0)^k$. The identity term contributes the sum of the two marginal expansions from (1)–(2).

For the other terms work on the randomized probability scale of Section 3. At each level the centered original marginal increments have second norm at most $K n^{-1/2}2^{-j/2}$ by (1). After $k$ applications of $T_0$ the maximum on that level has second norm at most $K\rho^k n^{-1/2}$ by summing squares. The underlying conditional CDFs after each application are still monotone before subtracting $t$, so the between-grid error is at most $2^{-J}$ on level $J$. Taking $J=\lceil (k+1)\log_2 n\rceil$ gives a summable bound of order $O(n^{-3/2}\log n)$ in total over $k\ge1$ for large $n$. This also constructs a version by the convergent series of right-continuous functions, first on rational thresholds and then by uniform convergence almost surely. Consequently
$$
A_+(x)=-D_+ g(x)/m_n+O_{L^2}(n^{-1})
$$
in supremum norm. The same interval bound as for (3) proves (11).

In particular $Z,Z_R$ converge jointly to independent standard normals. The marginal limits follow from Section 4, and the bound $\rho$ applies to the real and imaginary parts of their characteristic functions. The projection property gives the pointwise lower bound
$$
\|F_A(x)-F(x)\|_2\ \ge\
\sqrt{d_n^2+d_R^2}\, f_1(x)+o(n^{-5/6})
$$
for every fixed $x$. Neither (11) nor this lower bound controls the sign component orthogonal to the additive subspace.

## 6. Checks and scope

[Exact checks](check_margins.py) compute the quadratic and cubic multipliers another way. Project a rotated column onto a fixed unit vector. Its scalar components before addition have independent direction factors and one common Haar row or column of coefficients. Expand the even moments using the Dirichlet moments of the squared Haar coordinates, then divide by the matching spherical coordinate moment. Polynomial continuation permits signed test vectors. A second calculation integrates the variance of $H$ from the conditional variances of the squared overlaps and checks the Laplacian identity against $H$ itself. The optional `numerical()` checks (8) with $\psi=\tanh$.

[Nadler](https://doi.org/10.1016/j.jmva.2010.10.005) studies the largest eigenvalue divided by trace and finite-size corrections to its unconditional law. [Vivo](https://arxiv.org/abs/1006.0088) treats real fixed-trace Wishart eigenvalues and entanglement statistics. The diagonal given eigenvalues is a classical orbital projection. The polynomial approach is related to [conditional expectation spectra](https://doi.org/10.1214/07-STS252) and the [two Dirichlet margins](edge-trace.md). [Klartag's Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8) concerns the single-sphere harmonic average. [Hu, Wang, Zhang and Zhou](https://arxiv.org/abs/2301.11718) analyze sampling without replacement and its application to parallel analysis. [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) study the sign procedure. The comparison here holds the total fixed, projects onto **all column lengths** and estimates the resulting variation relative to the exact finite-dimensional spectral law. The additional angular term requires a [separate projection estimate](fixed-signs.md). No priority claim or formal verification is intended.
