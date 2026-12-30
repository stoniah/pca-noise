# Audit of the fixed-trace sign proof

**Independent hand calculations · 30 December 2026**

[Original operator proof](fixed-signs.md) · [First translation](fixed-edge.md) · [Optimal translation](fixed-affine.md) · [Reproducible checks](check_fixed_audit.py)

The delicate point in the fixed-trace experiment is uniformity over unbounded harmonic degrees. Conditioning on the squared lengths leaves their polynomial degree completely unrestricted. A fixed-degree moment calculation cannot settle that problem. Here is a second proof using rotations of whole columns and averaging out inactive columns. It also makes it possible to sum the error over all degrees above twelve at the smaller scale needed to test the best translation.

## 1. Two separate decompositions

Work on the Frobenius sphere with $p/n$ bounded above and below by positive constants. Let $D$ average multiplication on the right by a single Haar orthogonal matrix of size $p$. Let $Q_m$ project on the column angular products having all degrees even with sum at most $2m$, conditionally on the column lengths. Global degree means harmonic degree on the sphere of dimension $np-1$.

Two checks on the [first proof](fixed-signs.md) matter.

* A function of pure global harmonic degree $2k$ has a unique homogeneous harmonic extension. The angular projection preserves global degree. Decomposing each column polynomial into squared radii times harmonics preserves the filtration by degree, and $Q_m$ is self-adjoint. It therefore preserves each orthogonal increment. The right rotations also preserve each increment. Equalities of the homogeneous extensions on the real sphere are polynomial identities on the full real vector space by scaling, hence also on the complex vector space.
* In the circle argument the identity is first established for positive coordinates. Changing the sign of a square root changes no integral because the retained angular test is even in that column. On the zero-sum hyperplane a coordinate polynomial may vanish, but it cannot vanish identically there for $p\ge2$. If every coefficient vanished there after multiplication by its coordinate monomial, divisibility by the sum of the coordinates would follow for every coefficient separately. A harmonic multiple of the squared radius must be zero by Fischer orthogonality. When perturbing the bad active coordinates on a circle, each spends at most $t_j/2$ of the one-norm budget including the balancing coordinate. The available amount exceeds $7t_j/8$. Thus the bound has no factor of the form $(1+\delta)^k$. This check would fail if bilinear squares were treated as Hermitian squares.

## 2. A second proof with sparse complex columns

**Lemma.** For fixed positive integers $m,s$, uniformly in $k\ge s$, on global degree $2k$,
$$
\|Q_mD\|^2=\|Q_m D Q_m\|\le K_{m,s}\, n^{7m/2-s/2}.
\tag{1}
$$
In particular $(m,s)=(4,40)$ gives $O(n^{-6})$, more than required in the original lemma. We will also use $(6,50)$, giving $O(n^{-4})$.

### A rotation kernel

Let $g=(g_1,\ldots,g_p)$ have independent Haar factors in $O(n)$ acting separately on columns, and write $g\cdot Z$ for this action. There is a real kernel $A_m$ such that
$$
(Q_m v)(Z)=\int A_m(g)v(g\cdot Z)\,dg,\qquad
\|A_m\|_2\le K_m n^{5m/2}.
\tag{2}
$$
Here projections on homogeneous polynomials are extended by homogeneity. To see the kernel first work with real inputs. On the product group take the span of matrix coefficients of the angular representations retained by $Q_m$. Distinct multidegrees are orthogonal. Indeed averaging an outer product over one group factor gives an intertwining map, zero for inequivalent irreducible representations. For large $n$ distinct harmonic degrees have distinct dimensions and are [irreducible under rotations](https://arxiv.org/pdf/1304.2585#page=18). Products at a given degree have dimension at most $K_m n^{2m}$ as representations, hence at most $K_m n^{4m}$ coefficients. There are $O_m(p^m)$ multidegrees. The span is translation invariant. For a real orthonormal basis the sum of squares at each group element is constant, equal to the dimension by integration. The kernel representing evaluation at the identity on this span thus has the stated second norm. Applied to $g\mapsto v(g\cdot Z)$ it keeps exactly the required products because the orbit of each harmonic is a sum of the corresponding matrix coefficients. Polynomial continuation proves (2) also for complex $Z$.

### A norm avoiding division

For a complex matrix $Z$ write $x_j=Z_j^\top Z_j$, $t_j=\|Z_j\|_2^2$ using the Hermitian norm. Work on the cone $\sum x_j=0$. Call a column simple here if it is a complex scalar times a real vector, or zero. Such a column satisfies $t_j=|x_j|$. For a homogeneous harmonic $v=Q_m v$ of degree $2k$ use
$$
M=\sup \frac{|v(Z)|}{\|t\|_2^s\|t\|_1^{k-s}},
\tag{3}
$$
over nonzero matrices on the cone with at most $m$ columns that are not simple. It is finite by homogeneity. Even testing only simple columns separates these harmonics. Indeed substitute $Z_j=\sqrt{x_j}u_j$ with arbitrary real unit $u_j$ and $\sum x_j=0$. Integrating against the angular products gives the coordinate monomials times their polynomial coefficients, as in Section 1. Thus $M>0$ for nonzero $v$.

We need to bound $v(B)$ on an arbitrary point of the cone, where all columns may be complex. Write $y_j=B_j^\top B_j$, $q_j=\|B_j\|_2^2$. Decompose $v$ into components indexed by the set $I$ of columns with positive angular degree. All have $|I|\le m$. Write $A_j$ for Haar averaging just column $j$. Each such component is
$$
v_I=\prod_{j\in I}(1-A_j)\prod_{j\notin I}A_j\,v .
$$
Each term after expansion averages all columns outside a set $J\subseteq I$. Its value depends on these averaged columns only through the bilinear squares $y_j$. Indeed this holds first on real inputs by rotational invariance of a polynomial in a single vector, then by polynomial continuation. Replace each averaged column by $\sqrt{y_j}e_1$ **before** averaging. This preserves the value and gives only simple columns outside $J$ at every point sampled. The one-norm of the new squared Hermitian lengths is at most $\|q\|_1$, and their two-norm at most $\|y\|_2+\sum_{j\in I}q_j$. Therefore
$$
|v_I(B)|\le 2^m M\left(\|y\|_2+\sum_{j\in I}q_j\right)^s\|q\|_1^{k-s}.
\tag{4}
$$
A zero matrix after replacement contributes zero. This argument needs neither a circle nor a lower bound on the individual $|y_j|$.

### Contraction after rotation

Let $B=(g\cdot Z)O$ for independent Haar $O\in O(p)$. Then $\|q\|_1=\|t\|_1$ exactly and, for any fixed $I$ as above,
$$
\left\|\|y\|_2+\sum_{j\in I}q_j\right\|_{L^{2s}}\le K_{m,s}n^{-1/2}\|t\|_2 .
\tag{5}
$$
For $L=g\cdot Z$, the trace of $L^\top L$ is zero. Its diagonal has squared norm at most $\sum t_j^2$. Each off-diagonal entry has $2s$-th norm at most $K_s\sqrt{t_i t_j/n}$, by separating real and imaginary parts and using a coordinate moment of a uniform real direction. Thus
$\|\|L^\top L\|_F^2\|_{L^s}\le\|t\|_2^2+K_s\|t\|_1^2/n\le K'_s\|t\|_2^2$.
Conditional on $L$, each $y_j$ is a traceless quadratic form in a Haar column, so its $2s$-th norm is bounded by $K_s\|L^\top L\|_F/p$. This follows by Gaussian hypercontractivity and dividing out the radial moment. Summing squares in $L^s$ proves the estimate for $y$. Each $q_j$ comes from a positive semidefinite real quadratic form of trace $\|t\|_1$, so its $2s$-th norm is at most $K_s\|t\|_1/p$ by diagonalization. This proves (5).

For an eigenvector of $Q_m D Q_m$ of nonzero eigenvalue $\eta$, we have $Q_m v=v$. Use (2) on $Dv$ and (4) on each component of $v(B)$. Cauchy–Schwarz against $A_m$ and (5) give
$$
|\eta v(Z)|\le K_{m,s}n^{5m/2}p^m n^{-s/2}M\|t\|_2^s\|t\|_1^{k-s}.
$$
The factor $p^m$ counts possible supports. Divide and take the supremum in (3). Positivity and finite dimensionality in each degree prove (1).

## 3. A stronger cutoff for sign averaging

Let $P$ denote the sign projection. On spectral functions with global degrees **above twelve**,
$$
\|Pf\|_2\le K n^{-2}\|f\|_2.
\tag{6}
$$
For degrees $2k$ with $7\le k<50$ this follows from the [closed-walk count](fixed-signs.md), whose squared multiplier is $O_k(n^{-\lceil k/2\rceil})$. For $k\ge50$ apply (1) with $(m,s)=(6,50)$, since $Df=f$. It remains to treat angular degree above twelve at fixed lengths.

Odd angular degrees are killed. A degree at least eight gives squared multiplier $O(n^{-4})$ by the decreasing single-column fraction in [the angular proof](orbit-proof.md). Otherwise retain enough positive angular degrees among two, four and six to reach at least fourteen, overshooting by at most four. The sign projection of a symmetric traceless tensor of order $2j$ keeps entries with all multiplicities even. Each such entry belongs to at least one of the $(2j-1)!!$ ways of splitting the slots into equal pairs. Thus its squared norm is bounded by the sum over those pairings, with a bounded factor since $j\le3$ and at most seven columns were retained. Each chosen pairing gives diagonal projections on doubled slots of traceless symmetric matrices. Drop all but seven such projections.

For clarity, the common-rotation average on $d$ doubled slots has operator norm $O_d(n^{-\lceil d/2\rceil})$. In the [pairing proof, Section 4](orbit-proof.md), a surviving row pairing $\pi$ costs at most $n^a$ for $a$ edges internal to the first copy. The column pairing $\eta$ contributes $n^{b(\eta)}$ for the number of connected label groups. The inverse Haar Gram entry costs $O_d(n^{-2d-\delta(\pi,\eta)})$, where $\delta$ is switch distance. One switch changes $b$ by at most one. A component of size one for $\pi$ contributes no internal edges by tracelessness. A component of size $j\ge2$ contributes at most $j$ such edges. Thus $a+b(\eta)-\delta(\pi,\eta)\le\lfloor3d/2\rfloor$. For $d=7$ this yields the required $n^{-4}$. The [component count](check_fixed_audit.py) separately verifies the combinatorial maximum by inclusion-exclusion. Angular blocks remain orthogonal under signs, and global degrees do too. This proves (6).

Applied to centered threshold indicators, the projected part above degree twelve costs $O(n^{-2}\log n)$ in second norm of the supremum. As in [the original grid proof](fixed-signs.md), sum squared increment bounds over each dyadic level, stopping at $\lceil8\log_2 n\rceil$. Between endpoints use monotonicity of the full conditional CDF and the oscillations of the finitely many remaining spectral harmonics. Their coefficient vector changes by at most the square root of the probability mesh, so the interpolation error is $O(n^{-4})$ in second norm. Randomizing ties gives the same conclusion for atoms.

## 4. Audit boundaries

The argument is asymptotic in comparable dimensions. The powers used in (1) deliberately absorb large fixed constants and provide no usable dimension threshold. Both proofs rely on compact rotation averaging, but only the original proof needs a coordinate perturbation to control a vanishing bilinear square. Neither one estimates a residual just by checking a finite list of degrees.

The one-column projection precedent is [Klartag, Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8). Related uses of conditional averaging appear in the [Kac model](https://arxiv.org/abs/0705.3729). These comparisons do not settle originality. The [edge audit](fixed-affine.md) checks the conditional distribution separately, without the polynomial tilt used in the first version.
