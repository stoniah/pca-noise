# The two leading sign projections of a white matrix at fixed energy

**Hand proof · 30 December 2026**

[Edge consequence](fixed-edge.md) · [Diagonal comparison](edge-margins.md) · [Angular estimates](orbit-proof.md) · [Exact checks](check_fixed.py) · [Rotation proof and stronger cutoff](fixed-audit.md)

A Gaussian matrix divided by its Frobenius norm is a uniform point $X$ on the unit sphere of $\mathbb R^{n\times p}$. Suppose we know every entry magnitude. How well can we predict a statistic of the singular values? At comparable dimensions the two largest nonconstant squared correlations come from the second and third spectral moments, after removing lower degrees. In particular we can control the term left open by the separate row and column estimates.

## 1. Statement

Write $N=np$, $B=X^\top X$, $T_j=\operatorname{tr} B^j$, and let $P$ denote the orthogonal projection given by averaging over independent fair signs on every entry. This is conditional expectation given all magnitudes. Write $P_E$ for averaging over orthogonal rotations on both sides, or conditioning on the spectrum. Use $p/n\to\gamma\in(0,\infty)$. All estimates below are uniform for ratios in a fixed compact subset of that interval.

Let $S$ be the standardized $T_2$ as in [the margin proof](edge-margins.md), and $W$ the standardized residual of $T_3$ after regression on $1,T_2$. With $C_j=\sum_i X_{ij}^2$, $R_i=\sum_j X_{ij}^2$,
$$
P T_2=\sum_j C_j^2+\sum_i R_i^2-\sum_{ij}X_{ij}^4.
\tag{1}
$$
This follows by retaining exactly the terms with repeated row or repeated column in the four-step trace and correcting double counting. The corresponding purity identity for random phases already follows from [Nakata, Turner and Murao, equation (4)](https://arxiv.org/pdf/1111.2747#page=3) in a product basis. Real signs and independent uniform complex phases retain the same terms in this particular trace.

**Theorem.** On centered spectral functions, for all sufficiently large dimensions the largest eigenvalue of $P_E P P_E$ is
$$
r_2=\|PS\|_2^2=\frac{2(n+p+1)}{(n+2)(p+2)} .
$$
The second is
$$
r_3=\|PW\|_2^2=\frac8{n^2}+\frac{12}{np}+\frac8{p^2}+o(n^{-2}).
\tag{2}
$$
Both are simple, with respective eigenfunctions $S,W$. Consequently for centered spectral $f$,
$$
\|Pf-\langle f,S\rangle PS\|_2^2
\le r_3(\|f\|_2^2-\langle f,S\rangle^2).
\tag{3}
$$
For $f_x=1_{\{T\le x\}}-\Pr(T\le x)$ and any real spectral statistic $T$,
$$
\left\|\sup_x|P f_x-\langle f_x,S\rangle PS|\right\|_2=O(n^{-1}).
\tag{4}
$$
The latter order is attained by some statistics. At the [largest eigenvalue](fixed-edge.md) it is smaller.

The proof separates total harmonic degree on the **single matrix sphere** from the sum of angular degrees on the **individual column spheres**. A function of column lengths alone has angular degree zero even if its total harmonic degree is enormous. A bound on the angular remainder alone therefore cannot prove (3).

## 2. Bounded total degree

Global spherical harmonics of different degrees remain orthogonal after either projection, since both projections average isometries of the matrix sphere. The spectral harmonics have even degree $2k$. By singular value decomposition and invariance under sign changes and permutations of the singular values, the invariant homogeneous polynomials are spanned by
$$
T_\nu=\prod_{j\in\nu} T_j,\qquad \nu\ \text{a partition of } k .
$$
Here and below the same polynomials are used off the sphere. The harmonic part of degree $2k$ is obtained by orthogonally removing multiples of $T_1=\|X\|_F^2$ in the Fischer inner product. In that product distinct monomials $X^\alpha$ are orthogonal with squared norm $\prod_{ij}\alpha_{ij}!$. Indeed multiplication by $T_1$ is adjoint to the ambient Laplacian. This inner product is orthogonally invariant by the symmetric tensor representation. On harmonics of degree $2k$ it equals the spherical inner product times $\mathbb E\chi_N^{4k}$ by Gaussian pairings, since all internal traces vanish. Thus ratios of squared norms can be computed before radial normalization.

Let $\mathcal H$ denote this extraction of the top harmonic. We need only $\nu$ without parts one. For fixed $k$ and large $n,p$, the polynomials $\mathcal H T_\nu$ are independent. In fact each trace is a closed bipartite walk of length $2j$ alternating between rows and columns. Label its $j$ row and $j$ column positions, using distinct labels on each side across all walks. Each resulting monomial is square-free, survives harmonic extraction unchanged, and identifies the partition from its disjoint simple cycles. No multiple of $T_1$ has a square-free monomial. These assignments alone give the lower bound
$$
\left\|\mathcal H\sum_\nu a_\nu T_\nu\right\|_{\rm Fis}^2
\ge (n)_k(p)_k\sum_\nu a_\nu^2\prod_{j\ge2}(2j)^{m_j} m_j! ,
\tag{5}
$$
where $(d)_k$ is falling factorial and $m_j$ counts parts $j$ in $\nu$. For each cycle there are $j$ starting columns and two orientations. Equal length cycles can be permuted. All noninjective assignments cost at least one free label, and the number of assignments producing one monomial is bounded in terms of $k$ alone since all labels occur in it. Thus (5) also gives the leading norm squared before or after extraction, with additive error $O_k(n^{2k-1}\sum a_\nu^2)$.

Sign averaging keeps only walks using every cell evenly across the union. There are at most $k$ distinct edges and at most $\ell(\nu)$ connected components. Thus there are at most $k+\ell(\nu)$ free vertex labels. The same bounded multiplicity and factorial weights show
$$
\|P\mathcal H T_\nu\|_{\rm Fis}^2
\le \|P T_\nu\|_{\rm Fis}^2=O_k(n^{k+\ell(\nu)}).
\tag{6}
$$
Here $P$ commutes with harmonic extraction. Equations (5)–(6) give squared multiplier $O_k(n^{-\lceil k/2\rceil})$. We will use this only for $k<40$.

### The three small increments

There is no invariant harmonic at $k=1$. At $k=2$ the invariant line is spanned by $S$. Conditional on the spectrum, the expectations of the first two sums in (1) are $(1+2T_2)/(p+2)$ and $(1+2T_2)/(n+2)$ by the fourth sphere moment. Averaging the last sum over left rotations first gives $3\sum C_j^2/(n+2)$. The resulting slope is exactly $r_2$.

At $k=3$ there is again just one line. An explicit generator is
$$
G=T_3-a T_1T_2+b T_1^3,\quad
a=\frac{3(n+p+2)}{N+8},\quad
b=\frac{4a(n+p+1)-6}{6(N+4)} .
\tag{7}
$$
Indeed $\Delta T_3=6((n+p+2)T_2+T_1^2)$ by differentiating $6XB^2$, $\Delta T_2=4(n+p+1)T_1$ and $\Delta T_1^3=6(N+4)T_1^2$. The product rule gives $\Delta G=0$, so $W=G/\|G\|_2$ on the sphere. By (6), also valid before extraction with singleton parts, the corrections to $P T_3$ have Fischer norms $O(n^{3/2})$ and $O(n)$.

The leading retained walks in $T_3$ have four vertices and traverse each edge of a tree twice. There are two types.

| Shape | Leading number of labeled monomials | Coefficient | Factorial weight |
| --- | ---: | ---: | ---: |
| Three-edge star on either side | $(np^3+n^3p)/6$ | 6 | 8 |
| Three-edge path | $n^2 p^2$ | 3 | 8 |

In the star the leaves may occur in any order. For the path one can start the forced round trip at an endpoint and cyclically shift to each of the three column positions. Reversal gives the same cyclic walk. The path is determined by the two rows, the two columns and the missing edge. Dividing the sum of squared coefficients times weights and counts by $6n^3p^3$ from (5) gives (2).

At $k=4$ the single walk $T_4$ costs $O(n^5)$ in squared sign norm. For $T_2^2$ the six-vertex terms require two disjoint two-edge stars. For one star the leading squared sign norm is $8(np^2+n^2p)$, from coefficient two and factorial weight four. For two disjoint stars square this expression and multiply by two, since unordered pairs halve the count and exchanging the walks doubles the coefficient. Intersections lose at least one label. Using (5) with factor $32$ for the repeated part, and Cauchy–Schwarz for the cross term with $T_4$, gives an upper bound on this entire increment of
$$
4(1/n+1/p)^2+o(n^{-2}) .
$$
This is strictly below (2) at comparable dimensions.

## 3. Large total degree with few angular factors

Here is the step needed to make the preceding finite-degree calculation uniform. On each column sphere keep only products with **even** angular degrees $l_j$ and $\sum l_j\le8$, allowing arbitrary dependence on $C$. Let $Q$ be this orthogonal projection and $D$ average right multiplication by Haar $O\in O(p)$. Both preserve global harmonic degree. For $Q$ this follows by decomposing polynomials in each column into harmonics times squared radii, preserving the filtration by total degree, and using self-adjointness on successive increments. Equivalently the column angular projections commute with the radial factors and column Laplacians.

**Lemma.** On global degree $2k$ for every $k\ge40$,
$$
\|QD\|_{2\to2}^2=\|QDQ\|_{2\to2}\le K n^{-4}.
\tag{8}
$$

Choose a real orthonormal basis of the retained angular products $Y_\beta(u)$ for independent column directions $u$. Put $a_j(\beta)=l_j/2$ and let $H_\beta$ denote the product of their homogeneous harmonic extensions. Thus
$H_\beta(X)=C^{a(\beta)}Y_\beta(u)$ in multi-index notation. There are $O(n^{12})$ basis elements, since there are at most four active columns, $p=O(n)$, and the dimension product is at most $O(n^8)$. Their complex polynomial extensions obey
$$
|H_\beta(Z)|\le K n^4 \prod_{j:\,a_j>0}\|Z_j\|_2^{2a_j}.
\tag{9}
$$
Here complex vector norms are Hermitian. For a degree-$l$ unit spherical harmonic its symmetric traceless coefficient tensor has squared norm $\mathbb E\chi_n^{2l}/l!$ by the same Gaussian pairing argument as in Section 2. Contracting with a complex tensor power proves (9).

Let $v$ be a nonzero eigenvector of $QDQ$ of nonzero eigenvalue $\eta$ in the indicated global harmonic degree. Its homogeneous harmonic polynomial has the form
$$
v(X)=\sum_\beta P_\beta(C) H_\beta(X)
$$
with $P_\beta$ homogeneous of degree $k-\sum_j a_j(\beta)$. For nonzero complex vectors $x$ with $\sum x_j=0$, define
$$
M=\max_\beta\sup_x
\frac{|x^{a(\beta)}P_\beta(x)|}{\|x\|_2^{40}\|x\|_1^{k-40}} .
$$
This is finite by homogeneity and positive. Otherwise every $P_\beta$ vanishes on the zero-sum hyperplane by polynomial continuity, hence each is divisible by $\sum x_j$, making $v$ divisible by $T_1$ despite harmonicity.

Take $Z_j=\sqrt{x_j}u_j$ with any consistent square root per coordinate. Projection onto the $\beta$ coordinate gives
$$
\eta x^{a(\beta)}P_\beta(x)=\mathbb E_{u,O}[Y_\beta(u)v(ZO)].
\tag{10}
$$
Indeed this holds for positive coordinates by homogeneity of the eigenvector identity on the sphere. Both sides are polynomial after averaging, because the column degrees of $Y_\beta$ are even and each $u_j$ can change sign independently. This justifies extension to the complex hyperplane.

Write $z_l=(ZO)_l$, $y_l=z_l^\top z_l$ with **bilinear** square, and $t_l=\|z_l\|_2^2$. Then $\sum y_l=0$, $|y_l|\le t_l$ and $\sum t_l=\|x\|_1$. For each fixed set $I$ of at most four indices we have
$$
\left\|\|y\|_2+\sum_{l\in I}t_l\right\|_{L^{80}}
\le K n^{-1/2}\|x\|_2.
\tag{11}
$$
For clarity, conditional on $Z$, $y_l=o^\top Z^\top Z o$ with $o$ a Haar column and $\operatorname{tr}Z^\top Z=0$. Gaussian quadratic hypercontractivity and radial independence bound its 80th norm by $K\|Z^\top Z\|_F/p$. The squared Frobenius norm has 40th norm at most
$\sum |x_i|^2+(K/n)\sum_{i\ne j}|x_i||x_j|$
by the 80th moment of a spherical coordinate. Summing over $l$ in squared norm gives the first term of (11). Conditional on $Z$, $t_l$ is a real positive semidefinite quadratic form in $o$ of trace $\|x\|_1$. Diagonalize it and use the triangle inequality to bound its 80th norm by $K\|x\|_1/p\le K\|x\|_2/\sqrt p$. This proves (11).

### Avoiding division near a complex zero

For an input term indexed by $\delta$, set $a=a(\delta)$, $I=\{l:a_l>0\}$. In (9) we need $t^a|P_\delta(y)|$, while $M$ only controls $|y^a P_\delta(y)|$. The ratio can be unbounded. The following circle argument avoids differentiating a polynomial of unbounded degree.

If some active $t_l=0$ the term vanishes. Otherwise set $w_l=t_l/4$ at the active indices with $|y_l|<t_l/8$, and balance their sum by a single negative coordinate outside $I$. Set the remaining coordinates to zero. The spare index exists for large $p$. Then $\sum w_l=0$ and
$$
\|w\|_1\le\sum_l(t_l-|y_l|),\qquad
\|w\|_2\le\sum_{l\in I}t_l .
$$
For every $|\zeta|=1$, the active coordinates of $y+\zeta w$ have modulus at least $t_l/8$, and $\|y+\zeta w\|_1\le\|x\|_1$. Apply the circle mean identity to $P_\delta(y+\zeta w)$ at zero. It gives
$$
t^a |P_\delta(y)|
\le 8^4 M\left(\|y\|_2+\sum_{l\in I} t_l\right)^{40}\|x\|_1^{k-40}.
\tag{12}
$$
The case $I=\varnothing$ follows directly. The exponent $k-40$ requires the exact contraction with constant one.

Insert (9), (11) and (12) in (10), using Cauchy–Schwarz with $\|Y_\beta\|_2=1$ separately for each input term. The factor is at most $K n^{12}n^4 n^{-20}=K n^{-4}$ times $M$ and the denominator defining it. Taking the maximum and supremum proves (8). No coefficient estimate deteriorates as $k$ grows.

## 4. Joining the degree bounds and treating thresholds

A spectral harmonic $f$ satisfies $Df=f$. For $k\ge40$ its part in $Q$ therefore costs $O(n^{-2})\|f\|_2$ in second norm even before signs. The remaining even angular blocks have total degree at least ten, and odd blocks vanish under signs. Conditional on $C$, the function is invariant under common left rotations. The [five-slot estimate in Section 4](orbit-proof.md) bounds the signed remainder by $O(n^{-3/2})$ times the conditional second norm, uniformly in the lengths. Integrate over $C$. Both angular projections preserve the common invariance because the entire harmonic spaces at each multidegree are retained or discarded.

Together with (6) for $5\le k<40$ this proves a squared multiplier $O(n^{-3})$ on the sum of **all** global degrees above eight, by orthogonality. This proves the claimed spectral ordering and (3), including arbitrary square-integrable inputs by density of harmonics.

For (4), split the centered indicators into global degrees four, six and eight, and the tail. The low part after removal of degree four has bounded dimension and second norm at most $K/n$ after projection. Uniformly in threshold its absolute value is bounded by the Euclidean norm of the vector of signed orthonormal basis functions of degrees six and eight, since the input has norm at most one. For the high part use the [randomized probability scale](orbit-cdf.md) for ties. A centered increment on a probability interval of length $h$ has norm at most $\sqrt h$. Thus the second norm of the maximum of the projected high increments at each dyadic level is $O(n^{-3/2})$ by summing squares. Truncate at level $\lceil 8\log_2 n\rceil$. Between grid endpoints use monotonicity of the original conditional CDF, adding the mesh and the oscillations of **all** low terms including degree four. These cost at most the square root of the mesh times the Euclidean norm of the finite vector of projected basis functions, by Bessel's inequality. This bounds the high supremum in second norm by $O(n^{-3/2}\log n)$. The argument transfers by right continuity to ordinary thresholds.

For sharpness take $T=W$ at zero. Its centered indicator has coefficient $-\mathbb E|W|/2$ along $W$, bounded away from zero by polynomial hypercontractivity and unit variance. The degree-six signed component alone gives the lower bound in second norm. This completes the proof.

## 5. Boundaries and precedents

[Klartag's Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8) is a precedent for the single-sphere averaging in the angular bound. The [Kac process literature](https://arxiv.org/pdf/1812.03874#page=19) uses related correlation operators. [Banerjee and Ma](https://arxiv.org/pdf/1804.00567#page=5) use bipartite signed cycles for spiked likelihoods. Here the injective cycles lower-bound the original norm while even-edge walks determine what survives independent signs. The phase-average identity (1) itself has a close prior counterpart. The uniform control of high total degree at low angular degree is the part for which a direct analogue would matter most. The estimates are asymptotic and the cutoff 40 is deliberately loose. No finite-dimensional ordering below an explicit dimension or priority claim is implied.
