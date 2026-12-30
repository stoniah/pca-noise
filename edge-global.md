# A uniform edge correction through the left tail

**Hand proof · 30 December 2026**

**Later audit.** The [two-shift profile argument](edge-sign-profile.md) sharpens the normalization and conditional sign bounds. A [separate contraction estimate](edge-contraction.md) checks the global Gaussian density comparison.

[Adjacent dimensions](edge-parity.md) · [Normalization](edge-normalization.md) · [Sign shifts](edge-triangle.md) · [Rational tests](check_global.py) · [Numerical comparison](global_tail.py)

The usual half-unit Wishart estimate has a constant depending on a fixed lower threshold. To let that threshold move, we compare two Fredholm determinants **relatively**. One triangular row operation isolates a scalar Airy operator and two rank-one terms. Inverting the resulting matrix costs at most $\exp(C |s|^{3/2})$ deep on the left. The gap probability decays like $\exp(-|s|^3/24)$ on the logarithmic scale. The difference between these powers makes the absolute estimate uniform.

For parallel analysis this separates two kinds of error. When approximating the conditional sign effect by the limiting density times the observed shift, a deterministic error in the density matters before the random triangle term does.

## 1. Statements

Let $L$ be the squared operator norm of an $n\times p$ matrix of independent standard real normals, $p/n\to\gamma\in(0,\infty)$. As in [the parity argument](edge-parity.md#1-statements), put
$$
\begin{gathered}
u=\sqrt{n-1/2},\qquad v=\sqrt{p-1/2},\qquad
\mu=(u+v)^2,\quad \sigma=(u+v)(1/u+1/v)^{1/3},\\
H(s)=\Pr(L\le\mu+\sigma s),\qquad s_\pm=\max(\pm s,0).
\end{gathered}
$$
Let $F_1,F_2$ denote the real and complex Tracy–Widom CDFs.

**Global Gaussian comparison.** For any fixed $A\ge0$, integer $j\ge1$ and $\varepsilon>0$,
$$
\begin{aligned}
\sup_{s\in\mathbb R} e^{s_+/2+A s_-}|H(s)-F_1(s)|&=O_A(n^{-2/3}),\\
\|H^{(j)}-F_1^{(j)}\|_\infty&=O_{j,\varepsilon}(n^{-2/3+\varepsilon}).
\end{aligned}
\tag{1}
$$
For $n\ge p+2$ with $p$ even, the proof gives the following stronger statement for some $c,C>0$,
$$
\left|\frac{H(-r)}{F_1(-r)}-1\right|
\le C n^{-2/3} \exp(C(1+r)^{3/2}),\qquad
0\le r\le c(\log n)^{2/3}.
\tag{2}
$$
Here $c$ can be chosen small enough that the bound tends to zero uniformly. In this range the relative error for **all** comparable shapes is at most $O(n^{-1/3}(1+r)^2)$ after reducing $c$. The stronger relative estimate (2) is only asserted in the indicated dimensions and their transposes. The absolute bound for other shapes in (1) uses the separate [one-column cancellation](edge-minor.md). Section 6 gives a direct check on the weaker relative comparison by inclusion alone. A [subsequent single-wave argument](edge-wave.md) gives the strong estimate at both parities with a separate proof.

**PCA consequence.** With independent uniform unit columns in $\mathbb R^n$, write $F_C,f_C$ for the CDF and density of their largest Gram root centered at $b=(1+\sqrt g)^2$ and divided by $h=b^{2/3}g^{-1/6}n^{-2/3}$, where $g=p/n$. Put $a=b/(nh\sqrt g)$, $f_1=F_1'$. Then
$$
\|F_C-F_1(\cdot+5a/2)\|_\infty+
\|f_C-f_1(\cdot+5a/2)\|_\infty=O(n^{-11/30}).
\tag{3}
$$
For the exhaustive CDF $F_\pm^*$ under independent entry signs let $D$ be [the first observed shift](edge-translation.md#1-statement) in these same units. In particular $D$ includes division by $h$. For $R(x)=F_\pm^*(x)-F_C(x)+D f_1(x)$,
$$
\begin{aligned}
\left\|\sup_x |R(x)+(5a/2)D f_1'(x)|\right\|_2&=O(n^{-6/5}),\\
\left\|\sup_x |R(x)|\right\|_2
&\sim (5a/2)\|D\|_2\|f_1'\|_\infty\asymp n^{-7/6}.
\end{aligned}
\tag{4}
$$
For the exhaustive [permutation designs and their shift $S$](edge-normalization.md#1-statement),
$$
\left\|\sup_x|F_{\rm perm}^*(x)-F_C(x)+S f_1(x+3a/2)|\right\|_2=O(n^{-37/10}).
\tag{5}
$$
The supremum covers the whole real line in each case. The reference subtracted in (4) and (5) is **exactly** $F_C$. The CDF approximation error allowed in (3) is much larger than either conditional effect. Results (3)–(5) use the earlier hand proofs of the normalization and orbit estimates. Section 6 also gives a second derivation of (4) that avoids the sharp triangle asymptotic. The Gaussian comparison alone gives none of those orbit estimates.

## 2. A row operation before taking determinants

First take $N=p$ even and $n\ge N+2$. Use [Ma, equations (13)–(28)](https://arxiv.org/pdf/1203.0839#page=11) for the real Laguerre and GOE matrix kernels. We spell out the algebra to keep track of the sign kernel, the constant in its primitive and the regularized determinant. Work on $[s,\infty)$ with $s\le0$, $\ell=1+|s|$. In finite kernel formulas require $\mu+\sigma s>0$, as holds throughout the window of (2) for large $n$. Write $Tq(x)=\int_x^\infty q(v)\,dv$, and write $q\otimes r$ for the kernel $q(x)r(y)$ acting with Lebesgue measure. Use
$$
(q\diamond r)(x,y)=\int_0^\infty q(x+t)r(y+t)\,dt .
$$
For the finite law use $f=\varphi_\tau$, $g_0=\psi_\tau$, $\beta=\beta_N$ in Ma's notation. For the limiting law take $f=g_0=G=\operatorname{Ai}/\sqrt2$ and $\beta=1/\sqrt2$. Set
$$
\begin{aligned}
Q&=f\diamond g_0+g_0\diamond f,\qquad
S_0=Q+g_0\otimes(\beta-Tf),\qquad D_0=-\partial_2 S_0,\\
B&=-TS_0+1\otimes(\beta T g_0)+T-\tfrac12\,1\otimes 1,\qquad
K=\begin{pmatrix}S_0&D_0\\B&S_0^{\mathsf T}\end{pmatrix}.
\end{aligned}
$$
In $TS_0$ the integration acts on the first variable. The final two terms of $B$ give $-\mathrm{sgn}(x-y)/2$ off the diagonal. Differentiating the diamond integral along its integration variable shows
$$
(\partial_1+\partial_2)Q=-f\otimes g_0-g_0\otimes f .
$$
Thus $D_0$ is antisymmetric, $\partial_1 S_0^{\mathsf T}=D_0$ and $S_0^{\mathsf T}+TD_0=1\otimes(\beta g_0)$. In particular
$$
M=\begin{pmatrix}I&0\\T&I\end{pmatrix}(I-K)
=\begin{pmatrix}
I-S_0&-D_0\\
1\otimes(1/2-\beta T g_0)&I-1\otimes(\beta g_0)
\end{pmatrix}.
\tag{6}
$$
The finite and limiting matrices are denoted by $M_N,M_\infty$.

Use $\mathcal H_\pm=L^2([s,\infty),e^{\pm x_+}\,dx)$ for the first and second spaces, respectively. On each fixed interval of this form these norms are equivalent to Ma's weights. The bounds below use the displayed weights to avoid exponential growth from the negative axis. $T:\mathcal H_+\to\mathcal H_-$ is Hilbert–Schmidt by direct integration. Every block of $M-I$ is trace class between its respective spaces. For the diamond terms factor through $L^2(0,\infty)$, with two Hilbert–Schmidt factors as quantified in Section 3. Constants in rank-one terms belong to $\mathcal H_-$ or act on $\mathcal H_+$.

The operation (6) preserves the generalized determinant. Indeed compress both factors blockwise by increasing finite-rank orthogonal projections converging strongly to the identity. The triangular factor has determinant one in every compression. The product converges to $M$ in Hilbert–Schmidt differences and in trace norm on the diagonal differences, since the cross products converge in trace norm. In this topology $\det_2(I+E)\exp(\operatorname{tr} E_{11}+\operatorname{tr} E_{22})$ is continuous. Passing to the limit gives ordinary determinants
$$
\det M_N=H(s)^2,\qquad \det M_\infty=F_1(s)^2.
$$
This avoids treating the isolated sign operator as trace class. Matrix kernel reductions and finite-rank factorizations go back to [Tracy and Widom](https://arxiv.org/pdf/solv-int/9509007#page=7), with the weighted operator framework in [their later paper](https://arxiv.org/pdf/math-ph/0405035#page=2).

## 3. Extending the kernel comparison left of zero

We show for $0\le -s\le (\log n)^{2/3}$ that
$$
\|M_N-M_\infty\|_1 \le C n^{-2/3}\exp(C\ell^{3/2}).
\tag{7}
$$
Here $\|\cdot\|_1$ is trace norm. The input from [Ma, Proposition 2](https://arxiv.org/pdf/1203.0839#page=17) is used only with **fixed** lower endpoint zero. Write $x=\mu+\sigma t$, and use
$$
(\mu',\sigma')=\text{the same formulas with }(u^2,v^2)=(n-3/2,N+1/2),
\qquad \Delta=(\mu-\mu')/\sigma'.
$$
The primes on $\mu,\sigma$ here label a second pair. Then $\Delta=O(n^{-1/3})$ and $\sigma/\sigma'=1+O(n^{-1})$. For $t\ge0$ the errors in $g_0-G$ and $f-(G+\Delta G')$, including first derivatives, are bounded by $C n^{-2/3}e^{-t}$. Also $\beta=1/\sqrt2+O(n^{-1})$ as checked below.

**ODE check.** Up to multiplicative constants the two finite functions are $U(t)=x^{(d-1)/2} e^{-x/2}L_k^d(x)$, with $(k,d)=(N-1,n-N)$ for $g_0$ and $(N,n-N-2)$ for $f$. The Laguerre equation for $xU$ gives
$$
U''+2\sigma U'/x=
\frac{\sigma^2}{4x^2}\left[(x-m)(x-m_-)-1\right]U,
\qquad m=(\sqrt{k+1/2}+\sqrt{k+d+1/2})^2,
$$
where $m_-$ replaces the plus by a minus. With $\sigma_m=\sigma$ or $\sigma'$ respectively, $\sigma_m^3(m-m_-)=4m^2$. Thus the right coefficient on $s\le t\le0$ differs from $t+\delta$ by $O(n^{-2/3}\ell^2)$ with $\delta=0$ or $\Delta$, respectively. Indeed $x-m=\sigma t+\sigma_m\delta$, $m\asymp n$ and $\sigma_m\asymp n^{1/3}$. The first derivative coefficient is $O(n^{-2/3})$. Since $(G+\delta G')''-(t+\delta)(G+\delta G')=-\delta^2 G'$, subtracting the equations gives forcing bounded by $C n^{-2/3}\ell^C$ using the real Airy bounds. For the difference $w$, the system for $(\sqrt\ell\,w,w')$ has coefficient norm $O(\sqrt\ell)$. Gronwall starting at zero gives
$$
|w(t)|+|w'(t)|\le C n^{-2/3} e^{C\ell^{3/2}},\qquad s\le t\le0 .
$$
The scaling by $\sqrt\ell$ keeps the exponent below cubic.

**Normalization and one boundary trap.** Set $\alpha=n-N-1>0$. Removing the constant from $\varphi$ leaves $x^{\alpha/2-1}e^{-x/2}L_N^{\alpha-1}(x)$. Its integral over the positive axis is
$$
2^{\alpha/2}\Gamma((N+\alpha)/2)/\Gamma(1+N/2).
$$
Indeed the integral of the Laguerre generating function equals $2^{\alpha/2}\Gamma(\alpha/2)(1-z^2)^{-\alpha/2}$ for small $z$. Taking the coefficient and restoring the constant in Ma (13), the half-integral satisfies
$$
\beta^2=\frac{\sqrt{N(N+\alpha)}}4
\frac{\Gamma((N+1)/2)\Gamma((N+\alpha)/2)}
{\Gamma(1+N/2)\Gamma((N+\alpha+1)/2)} .
$$
Gamma ratios give the claimed bound for positive $\beta$. When $n=N+1$, putting $\alpha=0$ directly in the integrand loses a boundary contribution. Indeed $L_N^{-1}(x)=-xL_{N-1}^{1}(x)/N$ gives integral zero for even $N$ by the same generating function calculation, whereas the continued integral equals $2/N$ before restoring the constant. [Widom, equation (4.5)](https://arxiv.org/pdf/solv-int/9804005#page=12) explicitly addresses analytic continuation at this endpoint. We bypass this case in (7) and transfer to it in Section 6. This is a precaution about the kernel formula, with no counterexample to the distributional theorem.

**Trace norm.** Replacing $(f,g_0,\beta)$ by $(G+\Delta G',G,1/\sqrt2)$ leaves the limiting $S_0$ exactly unchanged because
$$
G'\diamond G+G\diamond G'=-G\otimes G,\qquad TG'=-G.
$$
Thus the order $n^{-1/3}$ parts in the top row cancel, including after differentiation. The bottom row is independent of $f$. For any profile $q$ above or its first derivative, the squared Hilbert–Schmidt cost for a diamond factor is at most
$$
\int_s^\infty\int_0^\infty e^{x_+}|q(x+t)|^2\,dt\,dx
\le \int_s^\infty (u-s)e^{u_+}|q(u)|^2\,du.
$$
The displayed bounds on both intervals give at most $C\exp(C\ell^{3/2})$ in norm for each factor and an extra $n^{-2/3}$ for each difference from its approximant. The same norm bounds hold for the single profiles and their primitives in $\mathcal H_+$ by integration, while $\|1\|_{\mathcal H_-}=\sqrt\ell$. Expand each product by changing one factor at a time. This proves (7).

## 4. Inverse of the limiting matrix

Let $a_0=\operatorname{Ai}$, $P=a_0\diamond a_0$ and $r_0=(1-Ta_0)/2$. The limiting matrix in (6) is the sum of an upper triangular matrix and a rank at most two perturbation,
$$
M_\infty=M_0+UV,\qquad
M_0=\begin{pmatrix}I-P&-D_0\\0&I\end{pmatrix},\qquad
UV=\begin{pmatrix}
-a_0\otimes r_0&0\\
1\otimes r_0&-1\otimes(a_0/2)
\end{pmatrix}.
$$
Use as columns of $U$ the vectors $(-a_0,1)$ and $(0,-1)$, with the corresponding two functionals as rows of $V$. Their norms and $\|D_0\|$ are polynomial in $\ell$, by the same integrals as above with pure Airy profiles.

**Scalar inverse.** On unweighted $L^2([s,\infty))$, $P$ is positive with norm less than one and
$$
\|(I-P)^{-1}\|\le C\exp(C\ell^{3/2}).
\tag{8}
$$
This follows directly from [Bothner, Corollary 1.7](https://arxiv.org/pdf/1509.07159#page=4) for the largest Airy eigenvalue. The comparison also holds on $\mathcal H_+$. Indeed $P$ maps unweighted $L^2$ into $\mathcal H_+$ with polynomial cost by the diamond bound. Apply $I+P(I-P)^{-1}$ using the unweighted inverse on the right. Moreover $\det_{\mathcal H_+}(I-P)=F_2(s)$ by the [Airy determinant identity](https://arxiv.org/pdf/0704.3636#page=4). To see the equality across spaces, truncate to a finite interval, where the weights give equivalent norms, then pass to trace norm limits by the two Hilbert–Schmidt factors.

**Independent check of (8).** Here is an elementary alternative using only the Airy transform. Translate to the positive half-line, so $P$ is the square of the symmetric Hankel operator with kernel $\operatorname{Ai}(x+y+s)$. Given a unit vector $v$ on this half-line define
$$
w(x)=\int_0^\infty \operatorname{Ai}(x+y+s)v(y)\,dy .
$$
On the whole line $\|w\|_2=1$ by Plancherel, since the Airy Fourier multiplier has modulus one (a cubic phase) and the input is reflected, translated and extended by zero. This follows also from the [Airy integral](https://dlmf.nist.gov/9.5) first for compactly supported smooth inputs, then by density. The mass past $2\ell$ has norm below $1/4$ for large $\ell$ by the Airy right tail and the Hilbert–Schmidt bound. We show the norm on the negative axis is at least $\exp(-C\ell^{3/2})$.

On $|z|\le R\ell$ with any fixed large $R$, $w$ is analytic and bounded by $\exp(C_R\ell^{3/2})$. In [the contour formula](https://dlmf.nist.gov/9.5.E4) use the vertical line $t=\sqrt\ell+i u$, by deformation in the decay sectors. The modulus of $\exp(t^3/3-(z+y+s)t)$ is at most $\exp(C_R\ell^{3/2}-\sqrt\ell\,y-\sqrt\ell\,u^2/2)$ by completing the square. This justifies integration against $v$ and analyticity.

For any polynomial $q$ of degree at most $m\ge1$ there is an absolute $B>1$ such that
$$
\|q\|_{L^2([0,2\ell])}\le B^m\|q\|_{L^2([-2\ell,0])}.
$$
Indeed expand on the left interval $[-2\ell,0]$ in normalized Legendre polynomials. On the other interval their rescaled argument is in $[1,3]$ and the ordinary polynomials are bounded by $7^k$ by the three-term recurrence. The normalization and finite sum cost only polynomial factors in $m$. Take $R>4B$ and approximate $w$ by its Taylor polynomial at zero of degree $m=\lceil K\ell^{3/2}\rceil$. Cauchy's bound gives error at most $2\exp(C_R\ell^{3/2})(2/R)^{m+1}$ on both intervals. For $K$ sufficiently large the sum of the two interval errors in second norm, even multiplied by $B^m$, is below $1/8$. Either the negative norm already exceeds $1/4$ or the positive interval has norm at least $1/2$. The polynomial inequality in the latter case gives negative norm at least $1/(4B^m)$. Thus $1-\langle v,Pv\rangle$ has the required lower bound by squaring. For bounded $\ell$ the same assertion follows by nesting the unweighted compressions in one larger interval. This verifies (8) without sharp asymptotics.

**Two-dimensional inverse.** We have $\|M_0^{-1}\|\le C\exp(C\ell^{3/2})$ by (8). The ordinary determinant lemma gives
$$
\det(I_2+VM_0^{-1}U)=\det M_\infty/\det M_0=F_1(s)^2/F_2(s).
$$
By [Baik, Buckingham and DiFranco, equations (16) and (18)](https://arxiv.org/pdf/0704.3636#page=3),
$$
\log F_1(s)=-|s|^3/24+O(\ell^{3/2}),\qquad
\log F_2(s)=-|s|^3/12+O(\ell^{3/2}).
$$
Both probabilities are positive. Their cubic terms cancel in the log ratio, so the two by two determinant is at least $\exp(-C\ell^{3/2})$. The adjugate has norm at most $C\exp(C\ell^{3/2})$ since its entries are signed entries of the matrix. Applying
$$
M_\infty^{-1}=M_0^{-1}-M_0^{-1}U(I_2+VM_0^{-1}U)^{-1}VM_0^{-1}
$$
proves $\|M_\infty^{-1}\|\le C\exp(C\ell^{3/2})$. Directly dividing an absolute determinant estimate by $F_1(s)$ would lose the cancellation of cubic exponents.

## 5. Relative comparison and the two tails

For $-c(\log n)^{2/3}\le s\le0$, the trace norm of $E=M_\infty^{-1}(M_N-M_\infty)$ is at most $C n^{-2/3}\exp(C\ell^{3/2})$ by (7) and Section 4. Take $c>0$ small enough that this tends to zero uniformly, even at rate $O(n^{-1/2})$. By multiplicativity,
$$
\left|\frac{H(s)^2}{F_1(s)^2}-1\right|
=|\det(I+E)-1|\le e^{\|E\|_1}-1 .
$$
The inequality follows by summing the exterior-power expansion. Since $H(s)/F_1(s)\ge0$, this proves (2). For the absolute error the extra factor $F_1(s)$ absorbs both $\exp(C\ell^{3/2})$ and $e^{A|s|}$ by Section 4.

Farther left, [Ledoux and Rider, Theorem 2](https://arxiv.org/pdf/0912.5040#page=4) gives $H(-r)\le C e^{-c_1 r^3}$ until the argument of the unscaled CDF reaches zero, after which the CDF vanishes. Indeed the relative deficit from $(\sqrt n+\sqrt N)^2$ is at least a constant times $n^{-2/3}r$ and the dimensions are comparable. The same type of bound holds for $F_1$ by Section 4. At $r\ge c(\log n)^{2/3}$ these tails beat every inverse power even with weight $e^{Ar}$. Finally, on $s\ge0$ use [Ma, Theorem 1](https://arxiv.org/pdf/1203.0839#page=4) at lower endpoint zero. This proves the weighted first line of (1) for the dimensions of Section 2.

## 6. Other dimensions and the PCA shifts

Transpose to $n\ge p$ for the moment. For the absolute bound, take the largest even $N\le\min(p,n-2)$, so $0\le p-N\le3$. Apply the [adjacent-law bound (1)](edge-parity.md#1-statements) at most three times with exponent loss less than $1/3$ and weight $\exp(\max(A,1/2)|s|)$. This proves the first line of (1) in general. For the second line, apply [the dyadic smoothing argument](edge-parity.md#4-checking-dimension-regimes-and-derivatives) now on the whole line. Specifically the CDF differences between the given law and $H_{2n+2,2n}$, and between successive doubled references, are $O(n^{-2/3})$. A smooth kernel of width $n^{-\delta}$ with moments vanishing through order $m-1$ costs $O(n^{j\delta})$ for $j$ derivatives. Removing it costs $O(n^{-m\delta+\zeta})$ for each $\zeta>0$ by [the global finite derivative bounds](edge-parity.md#2-a-smooth-direction-with-exactly-unit-speed). Take $j\delta<\varepsilon$ and $m\delta>1$ with small $\zeta$, then sum over doublings for $\varepsilon<2/3$. The CDF limit identifies the uniform limits of derivatives in the distributional sense. In particular every fixed derivative of $F_1$ is bounded.

**Relative cross-check.** The smaller $n\times N$ matrix and a larger $(n+3)\times(2\lceil p/2\rceil)$ matrix both satisfy the dimension restrictions for (2). They can sandwich the original matrix as submatrices of one Gaussian array. Their squared norms are ordered by inclusion, so their unscaled CDFs bracket the target in reverse order. For $s=-r$ in (2), either new standardized argument at the same physical threshold differs from $s$ by $O(n^{-1/3}+r/n)$ by differentiating $\mu,\sigma$. The estimate $|(\log F_1)'(t)|\le C(1+|t|)^2$ follows from [the Painlevé representations and negative-axis asymptotics](https://arxiv.org/pdf/0704.3636#page=1). In detail the log derivative is $(R(t)+q(t))/2$, where $q(t)=O(\sqrt{1+|t|})$ for $t<0$ and $R(t)=\int_t^\infty q^2$. Thus replacing either argument by $s$ in $F_1$ has relative cost $O(n^{-1/3}(1+r)^2)$. Use (2) at the perturbed arguments after reducing $c$, or Ma at zero if a perturbation crosses zero. This proves the stated weaker relative result without using adjacent-law cancellation.

**Back to PCA.** Restore the original orientation. For the raw Wishart law $F_W$ of $(L/n-b)/h$ and its density $f_W$, the argument of $H$ is
$$
(bn+nhx-\mu)/\sigma=x+a/2+O(n^{-4/3}+n^{-1}|x|).
$$
On $|x|\le\log n$ use (1) and bounded limit derivatives. Outside, use the [finite tails and derivative estimates](edge-parity.md#2-a-smooth-direction-with-exactly-unit-speed) at both arguments before applying (1). Including the Jacobian $nh/\sigma=1+O(n^{-1})$ in the density gives uniformly
$$
F_W(x)=F_1(x+a/2)+O(n^{-2/3}),\qquad
f_W(x)=f_1(x+a/2)+O_\varepsilon(n^{-2/3+\varepsilon}).
$$
Now [the normalization theorem](edge-normalization.md#1-statement) shifts the former and its density by $2a$, giving (3). Its permutation coefficient evaluates $f_W$ at $x+a$ and $\|S\|_2=O(n^{-10/3})$, giving (5). In the centered model $n$ denotes the residual dimension after sample centering.

For (4), the [triangle estimate](edge-triangle.md#1-statement) gives $F_\pm^*(x)=F_C(x-D)+O_{L^2(\mathrm{sup})}(n^{-4/3})$. Integrating (3) along the oriented interval from $x-D$ to $x$ gives
$$
F_C(x-D)-F_C(x)=-D f_1(x+5a/2)+O(|D|n^{-11/30}+D^2)
$$
uniformly, since $f_1'$ is bounded. The shift has $\|D\|_2=2b\sqrt g/(h\sqrt{(n-1)\binom p2})$ and $\|D\|_4=O(n^{-5/6})$ by [the shift calculation](edge-translation.md#1-statement). The first error has second norm $O(n^{-6/5})$. Taylor expansion of the limiting density costs a further $O(a^2\|D\|_2)=O(n^{-3/2})$. Taking supremum and second norm proves (4), since $\|f_1'\|_\infty>0$. The density substitution error at order $n^{-7/6}$ exceeds the $n^{-4/3}$ residual for translating the exact CDF. The $O(n^{-6/5})$ estimate after the derivative correction still does not resolve that smaller term.

### A second sign calculation with coarser estimates

We can obtain (4) without the sharp triangle asymptotic, its moving eigenbasis estimates or its local fourth moment bound. We still use the finite harmonic decomposition and its norm computations from [Sections 3–5 of the triangle proof](edge-triangle.md#3-which-harmonics-can-contribute). This check only needs to separate exponents $6/5$ and $4/3$.

Use the notation of that decomposition **locally**, writing $S_2$ for its quadratic pair sum to distinguish it from the permutation shift. Write $\partial Q=\langle\nabla Q,\nabla\lambda\rangle$ on the product of spheres, $C=U^\top U$, $z=U^\top v$ for the top left singular vector $v$, and $X=(\lambda-b)/h$. Then $\|z\|^2=\lambda$, $Cz=\lambda z$. With $\eta=1/100$ we show that the variance-normalized triangle, fourth pair, mixed $422$ sum and disjoint pair each satisfy $|\partial Q|=O(n^{3\eta})$ except on events smaller than any inverse power.

* With this probability $\|C\|=O(1)$, $\max_{i\ne j}|C_{ij}|=O(n^{-1/2+\eta})$, and $r_i=(C^2)_{ii}$ satisfy $\max_i|r_i-\mathbb E r_i|=O(n^{-1/2+\eta})$. These follow from Gaussian column normalization, cosine moments and conditioning on column $i$, as in [the elementary diagonal bounds](edge-compression.md#1-returning-to-a-gaussian-matrix). Thus the trace derivatives $4j(\lambda^j-\sum_i(C^j)_{ii}z_i^2)$ are bounded for fixed $j$. This covers $S_2$ and the triangle.
* For the fourth pair take $K_{ij}=nC_{ij}^3-3nC_{ij}/(n+4)$ off diagonal and zero on it. Its operator norm is $O(n^{3\eta})$ by a direct Gaussian net argument. Represent $U$ by normalizing each column of a standard Gaussian array. On the common good set above with minimum Gaussian length at least $\sqrt n/2$, the normalization map is $O(n^{-1/2})$-Lipschitz in Frobenius norm. Passing to $C$ costs a bounded factor there. For each fixed deterministic unit vector $w$, $w^\top K w$ is therefore $O(n^{-1/2+2\eta})$-Lipschitz on this set by the scalar cubic derivative. Its unconditional mean is zero by column signs. Extend by the Lipschitz infimum formula and clip at the global polynomial bound. The mean changes by less than any inverse power uniformly in $w$. Gaussian concentration at $n^{3\eta}$ costs at most $2\exp(-c n^{1+2\eta})$ for each extension. Take a $1/4$-net of at most $9^p$ directions and charge the exceptional set just once. The fourth pair derivative is $8(z^\top K z-\sum_i z_i^2(CK)_{ii})$, so the claimed bound follows.
* For $Y=\sqrt n\sum_i[(r_i-\mathbb E r_i)^2-\operatorname{Var}(r_i)]$, differentiating gives
$$
\partial r_i=4\left[(2\lambda-r_i)z_i^2-\sum_j C_{ij}^2 z_j^2\right].
$$
Hence $\sum_i|\partial r_i|=O(1)$ and $|\partial Y|=O(n^\eta)$. By [the mixed decomposition](edge-triangle.md#4-the-fourth-harmonic-and-the-mixed-block) $Y-Y_{422}$ is a linear combination of the preceding three scores with coefficients $O(n^{-1/2})$. The variance of $Y_{422}$ has a positive limit.
* Write $S_2=c_2\sum_{i<j}q_{ij}$ with $q_{ij}=C_{ij}^2-1/n$, $c_2=O(1)$. The disjoint part of $S_2^2$ equals
$$
S_2^2-1-c_2^2\left[Y/\sqrt n-\sum_{i<j}(q_{ij}^2-\mathbb E q_{ij}^2)\right].
$$
The squared pair in the sum is a fourth harmonic plus a multiple of $q_{ij}$ of order $1/n$ and a constant. Thus the bound follows from the preceding derivatives and $|S_2|\le n^\eta$ with the stated probability, by fixed polynomial moments of arbitrary order. Normalization costs bounded factors by [the four-slot calculation](edge-triangle.md#5-the-repeated-pair-and-local-moments).

For each such unit score the Laplacian eigenvalue $k$ of $-\Delta$ has order $n$. By spherical integration by parts,
$$
-\mathbb E[Q1_{\{X\le x\}}]\,dx=(kh)^{-1}\mathbb E[\partial Q\,1_{\{X\in dx\}}].
$$
Average over $[x,x+n^{-1}]$. The bounded density and Cauchy–Schwarz cost $O(n^{-1/2})$ on the left. The averaged right side is $O(n^{-1/3+3\eta})$ using bounded density again and deterministic polynomial bounds on exceptional sets. Each score projects under signs with norm $O(n^{-1})$. The normalized cycle has projection norm $O(n^{-3/2})$ and its coefficient is bounded. Inverting its joint Gram matrix with the disjoint pair adds only $O(n^{-1})$ to the latter coefficient by [the four-slot bounds](orbit-sharp.md#4-checking-the-four-slot-inequality). There are a fixed number of symmetric scores. Thus the [uniform high-degree bound](orbit-cdf.md#1-uniform-expansion) and the finite list give total remainder $O(n^{-4/3+3\eta}+n^{-3/2}\log n)$ in second norm of the supremum after the leading pair.

Finally the [exact leading pair](edge-translation.md#2-first-proof-using-the-density) equals $-D g_n/m_n$ and the [weighted density comparison](edge-density.md#1-statement) gives $\|g_n/m_n-f_C\|_\infty=O(n^{-1/2}\log n)$. By (3), replacing that ratio by $f_1(\cdot+5a/2)$ now costs $O(n^{-6/5})$ after multiplication by $D$. This independently recovers (4) at the needed precision. It gives no sharp triangle coefficient.

## 7. Attempts to break the calculation

**Finite matrix check.** [The rational script](check_global.py) expands the sheared determinant in the basis $x^j e^{-x/2}$ for the first output and the constant for the second output, on the original eigenvalue scale. We can multiply $\varphi$ and $\psi$ by reciprocal constants, changing $\beta$ with $\varphi$. For $\alpha=2a$ the script drops the first normalization and puts $-N!/(2(N+\alpha-1)!)$ on the second polynomial. It computes $Q$ via the ordinary Laguerre projection, checks its derivative identity and skewness of $D_0$, and compares with the square of the ordered integral from de Bruijn's formula. Specifically for $w_j(x)=x^{a+j}e^{-x/2}$ and $0\le i,j<N$ the latter squared CDF at $t$ is
$$
\det A(t)/\det A(\infty),\quad
A_{ij}(t)=\int_{0<x<y<t}[w_i(x)w_j(y)-w_j(x)w_i(y)]\,dx\,dy.
$$
This follows by antisymmetrizing the ordered determinant integral and squaring its Pfaffian, as in [the finite Wishart check](edge-parity.md#6-direct-finite-cdf-comparison). Both expressions are polynomial in $t,e^{-t/2}$ with rational coefficients. The script tests five rational substitutions for this pair of formal variables at each $N=2,4,6,8$ and $\alpha=0,2,4,6$. Equality holds in all 80 checks. Omitting the endpoint contribution in Section 3 fails at $(3,2/9)$ for each of the four sizes with $\alpha=0$. These substitutions test the algebra, with no claim of polynomial identity from five points. A separate set of 144 exact evaluations checks the differential equation, including odd parameter values.

**Numerical check.** [The quadrature](global_tail.py) uses [Ferrari and Spohn, Proposition 1](https://arxiv.org/pdf/math-ph/0505012#page=4), $F_1(s)=\det(I-H_s)$ on the positive half-line with $H_s(x,y)=\operatorname{Ai}(s+x+y)$. Compare the square to the block determinant (6). The method follows [Bornemann's quadrature](https://arxiv.org/abs/0804.2543). See also [RandomMatrices.jl](https://github.com/JuliaMath/RandomMatrices.jl/blob/0fde454787f3ccbfcef251e383c12ceb9b80380c/src/densities/TracyWidom.jl#L31-L87) for numerical evaluation of the limiting CDF. The table uses Gauss–Legendre quadrature on $[0,23]$ with 112 nodes after translating both axes. With 72 nodes on $[0,19]$ the scalar values agree within relative error $10^{-9}$. The determinant check uses the same tolerance on each grid. The reported inverse norm belongs to the **finite, unweighted quadrature matrix**. It illustrates conditioning and does not estimate an infinite-interval operator norm. All columns after that norm compare [finite Pfaffians](minor_pfaffian.py) to the scalar limiting CDF.

```text
s   F1   inverse norm   n^(2/3) (H-F1) for (16, 8) (32, 16) (64, 32) (128, 64) (64, 64) (64, 63) (65, 64)
-5 0.000277918 8622.3 -0.001762 -0.002645 -0.003488 -0.004138 -0.003089 -0.003099 -0.003111
-4 0.007567679 838.1 -0.043734 -0.052710 -0.057933 -0.061014 -0.048272 -0.048496 -0.048551
-3 0.069600119 187.4 -0.231760 -0.227757 -0.224476 -0.222312 -0.181172 -0.182142 -0.182091
-2 0.274320198 61.8 -0.262147 -0.239954 -0.228028 -0.221234 -0.182542 -0.183562 -0.183426
0 0.831908066 16.1 +0.041331 +0.042897 +0.043901 +0.044560 +0.034011 +0.034185 +0.034193
2 0.989597571 11.8 -0.001958 -0.001934 -0.001925 -0.001921 -0.002074 -0.002084 -0.002084
```

At $s=-5$ even the $128\times64$ CDF is about 59% below the limiting value. A small absolute error can be a large fraction of a left-tail probability. Each finite value agreed within $10^{-25}$ at 110 and 160 decimal digits. The limit calculations use double precision. None of these comparisons give rigorous rounding enclosures or verify a uniform rate.

At zero the scalar determinant derivatives give $f_1(0)\approx0.18141957$ and $f_1'(0)\approx-0.13934111$. A five-point difference of the square root of the block determinant agrees within $10^{-8}$. For a square matrix $n^{1/3}a=4^{1/3}$, so the first fractional change in the sign coefficient at that threshold is about $-3.04805\,n^{-1/3}$. Its size warns against using the linearized adjustment in small samples. This is a calculation of the limiting coefficient in (4), separate from a finite conditional simulation.

Run `python3 -B check_global.py` with standard Python and `python3 -B global_tail.py` with NumPy, SciPy and mpmath.

## 8. Scope and prior results

* [Ma, Theorem 1](https://arxiv.org/pdf/1203.0839#page=4) provides the centering, the CDF rate on fixed half-lines and the Laguerre inputs. [Schnelli and Xu, Theorem 1.1](https://arxiv.org/pdf/2108.02728#page=3) state the white Wishart comparison with a constant depending on the lower endpoint. Allowing that constant to depend arbitrarily on a moving endpoint would not justify (1).
* [Bornemann's expansions](https://arxiv.org/pdf/2403.07628#page=29) and [generating functions](https://arxiv.org/pdf/2506.18673#page=15) address higher orders, with bounded-below thresholds and hypotheses for orthogonal ensembles. [Baslingker, Basu, Bhattacharjee and Krishnapur](https://arxiv.org/abs/2405.12215) study sharp exponential constants in moderate deviations. The short interval in (2) retains the full limiting probability in the comparison. The proof here provides no sharp relative estimate for polynomially receding thresholds.
* [The earlier literature comparison](edge-normalization.md#6-literature-and-scope) covers standardized PCA and randomized parallel analysis. This note uses a white Gaussian input and exact spherical and orbit arguments. It gives no universality claim for estimated column variances in arbitrary populations, finite randomization budgets or non-Gaussian spike models. The new steps to audit are the quantitative inverse argument, its range, and the density substitution in (4). The search for other proofs and sharper rates is incomplete.
