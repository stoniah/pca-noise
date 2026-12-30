# Projecting a quartic pair onto the spectrum of unit columns

**Hand proof · 30 December 2026**

[Permutation edge consequence](edge-permutation.md) · [Earlier projection bound](orbit-proof.md) · [Four-slot Gram matrices](orbit-sharp.md) · [Checks](check_edge_permutation.py) · [Independent reflection and polarization proof](orbit-reflection.md)

For a pair of unit columns, the fourth harmonic is the first nonconstant one that can survive centered permutations of a column-even statistic. For a **spectral** statistic of many equally weighted columns its coefficient loses a further factor of order $1/n$. This note determines the whole leading projection. The proof uses rotations of three columns that fix the sum of their outer products. It needs no eigenvector estimates.

## 1. Statement

Let $U=(u_1,\ldots,u_p)$ have independent uniform columns on $S^{n-1}$, with $\gamma_n=p/n\to\gamma\in(0,\infty)$. Set $C=U^\top U$, $A=UU^\top$ and let $\mathcal E$ denote conditional expectation given the spectrum. For any orthogonally invariant function of the columns, conditioning on $A$ gives the same answer up to null sets. We only need that preserving $A$ preserves the spectrum. Write $N=\binom p2$, $B_i=u_i u_i^\top-I/n$ and
$$
\begin{aligned}
q_{ij}&=\operatorname{tr}(B_i B_j)=C_{ij}^2-1/n,\qquad
v_2=\frac{2(n-1)}{n^2(n+2)},\\
L(t)&=t^4-\frac6{n+4}t^2+\frac3{(n+2)(n+4)},\qquad
v_4=\frac{24(n-1)(n+1)}{n(n+2)^2(n+4)^2(n+6)},\\
S&=\frac1{\sqrt{Nv_2}}\sum_{i<j}q_{ij},\qquad
Q=\frac1{\sqrt{Nv_4}}\sum_{i<j}L(C_{ij}).
\end{aligned}
$$
The $v_j$ are the respective pair variances. Both sums are centered with variance one. In $S^2$ let $R$ be just the terms with four distinct indices, including both orders of the two edges. Put
$$
J=\sum_{i,j,k,l\ {\rm distinct}}\operatorname{tr}(B_i B_j B_k B_l),\qquad
W=\frac{\sqrt3}{\gamma_n} R+\frac{\sqrt3}{2\gamma_n^3}J.
$$

**Theorem.** In second norm on the original product of spheres,
$$
\left\|\mathcal E Q-\frac1n W\right\|_2=O(n^{-3/2}),\qquad
n^2\|\mathcal E Q\|_2^2\longrightarrow\frac{12}{\gamma^2}.
\tag{1}
$$
Although $R,J$ need not themselves be spectral, both can be replaced in (1) by spectral polynomials. Write $H^\circ=H-\mathbb EH$. The replacements are
$$
R\ \mapsto\ S^2-1,\qquad
J\ \mapsto\ \left(\operatorname{tr} P_4(C)\right)^\circ,\quad
P_4(t)=t^4-4(1+\gamma_n)t^3+(6+8\gamma_n+6\gamma_n^2)t^2.
\tag{2}
$$
These are statements on the actual random variables, so (1) controls covariances with **all** unit-norm spectral tests at once. The repeated pair and the four-cycle have equal limiting shares in the projected variance. They behave differently at the top eigenvalue.

## 2. A rotation on three columns

On three labeled unit columns $u,v,w$ let $x=\sqrt n\,u^\top v$, $y=\sqrt n\,u^\top w$, $z=\sqrt n\,v^\top w$. Define a vector field with derivative $D$ by
$$
Du=z(yv-xw),\qquad Dv=y(xw-zu),\qquad Dw=x(zu-yv).
\tag{3}
$$
It is zero on all other columns. Each velocity is tangent, for example $u^\top Du=0$. The three columns are mixed on the right by a skew-symmetric matrix. Thus $D(uu^\top+vv^\top+ww^\top)=0$. Holding $v,w$ fixed, the first velocity is the rotation $\sqrt n z(vw^\top-wv^\top)u$ and has zero spherical divergence. The same holds for the other two partial divergences. The field is smooth on a compact space, so its complete flow preserves product measure and $A$. In particular
$$
\mathcal E D^2 f=0
\tag{4}
$$
for smooth $f$. Differentiate the average of $f$ along the flow twice against a bounded spectral test, which stays fixed. No differentiability of a spectral threshold or disintegration over a regular level surface is required.

The induced equations are $Dx=x(y^2-z^2)$ and its cyclic analogues. The squared cosines obey the three-site periodic Volterra equations up to rescaling time. Section 6 discusses this precedent. We use the action on the *columns*, including their inner products with other columns.

### Conditional projections of the second derivative

For a degree $\ell\ge4$ even harmonic $h$ on the first sphere, integrate over independently fresh directions in the unconditioned slots. Then
$$
\mathbb E[D^2h(u)\mid u]=-\frac{2\ell(\ell+n-2)}{n+2}h(u),
\qquad
\mathbb E[D^2h(u)\mid v]=\mathbb E[D^2h(u)\mid w]=0 .
\tag{5}
$$
Indeed $Du$ conditional on $u$ is rotationally invariant in its tangent space. Its mean squared norm, constant in $u$, is $2(n-1)/(n+2)$. To calculate it, first integrate over $u$ with $v,w$ fixed, obtaining $2z^2(1-z^2/n)$, and use the cosine moments. The conditional covariance is therefore $2(I-uu^\top)/(n+2)$. Pair $D^2 h$ against any smooth test in $u$ and integrate by parts once, using divergence zero. The resulting Dirichlet form is $-2/(n+2)$ times the spherical gradient pairing, giving the first formula.

For a test $g(v)$ the same integration gives $-\mathbb E[(Dh(u))(Dg(v))]$. With $v,w$ fixed, $Dh(u)$ is still a degree $\ell$ harmonic in $u$ since a fixed rotation generator preserves each harmonic space. But $Dg(v)$ is quadratic in $u$ by (3). Orthogonality gives zero. This argument also treats $w$. The exclusion of degree two is essential since the sum of a common quadratic form over the three columns is conserved.

**Uniform norm check.** For fixed $\ell$, $\|D^2h(u)\|_2\le C_\ell\|h\|_2$ with constant independent of $n$. The squared-norm form is invariant under common rotations, hence scalar on the irreducible harmonic space. It suffices to check a normalized zonal harmonic with a fixed axis $e$. As a polynomial in $\sqrt n\, e^\top u$ its coefficients are bounded by convergence of the cosine moments to Gaussian moments and invertibility of the limiting moment matrix. The six scaled cosines among $u,v,w,e$ have bounded moments of every fixed order. Their derivatives are polynomials in the same six variables with dimension-independent coefficients, by (3) and the displayed equations for $x,y,z$. Differentiating twice therefore has bounded second norm. This proof works with arbitrary extra slots by fixing them first. The resulting polynomials have bounded degree in the three slots and are even in each when the original input is, since (3) commutes with independent column sign changes.

## 3. Increasing the number of active columns

For a kernel $f$ on $k$ slots write
$$
\mathcal U_k f=\frac{1}{(p)_k}\sum_{i_1,\ldots,i_k\ {\rm distinct}}
 f(u_{i_1},\ldots,u_{i_k}),
\qquad (p)_k=p(p-1)\cdots(p-k+1).
$$
If the kernel has integral zero in each slot separately, distinct *sets* of labels give orthogonal terms by conditioning on a missing label. Thus $\|\mathcal U_k f\|_2\le\binom pk^{-1/2}\|f\|_2$, with equality for symmetric kernels. We call such slots active. All uses below involve bounded $k$, bounded degree and sufficiently large $p$.

Suppose a kernel is separately harmonic of fixed positive even degrees with at least one degree $\ell\ge4$. For each term, apply (3) to that slot and two additional distinct columns outside the $k$ labels. In $D^2 f$, decompose the three acted-on variables by integrating or subtracting the average in each variable. The constant component is zero and by (5) the sum of the three one-variable components is exactly $-2\ell(\ell+n-2)f/(n+2)$. All other components have two or three active variables among the triple. The remaining $k-1$ original slots retain their degrees. Split each active component further into its bounded collection of product harmonics. Their norms are at most $C_\ell\|f\|_2$ by Section 2.

Average over ordered injections of the $k+2$ labels. A term independent of a label averages exactly as if that label were omitted. Using (4) and dividing by the scalar in (5) gives the identity
$$
\mathcal E\mathcal U_k f=
\sum_{\nu}\mathcal E\mathcal U_{k_\nu}f_\nu,\qquad
k_\nu\in\{k+1,k+2\},\qquad
\sum_\nu\|f_\nu\|_2\le C\|f\|_2 .
\tag{6}
$$
The scalar has been included in the kernels on the right. Every slot there is active. The argument allows a nonsymmetric kernel and preserves common rotation invariance. Consequently the left side has norm at most $C p^{-(k+1)/2}\|f\|_2$. In particular a unit symmetric sum with a higher harmonic has spectral projection of norm $O(p^{-1/2})$.

**Apply twice.** Start with $Q=\sqrt N\,\mathcal U_2 f$ for the unit fourth pair. Use (6) on the first label, then on the untouched fourth harmonic of the second label. The sums now have four to six active labels. Terms with at least five labels have second norm $O(p^{-3/2})$ after restoring $\sqrt N$. For any four-label term with a degree above two, one more application gives the same bound. The remaining terms have four quadratic slots. Their common rotation invariant symmetric span consists of two disjoint pairs and a four-cycle. This follows by contracting the eight indices in pairs with no internal trace, as in [the four-slot calculation](orbit-sharp.md#4-checking-the-four-slot-inequality). Symmetrization is automatic in the ordered sum. Hence
$$
\mathcal E Q=a\,\mathcal E R+d\,\mathcal E J+O_{L^2}(n^{-3/2}),
\qquad |a|+|d|=O(n^{-1}).
\tag{7}
$$
For the coefficient bound, **before** conditioning the retained four-label sum has norm $O(p^{-1})$. The two spanning vectors have a uniformly nonsingular Gram matrix by the next section. This step avoids inverting a conditional covariance matrix.

## 4. Checking the four-slot basis

Directly from the symmetric plus block in [the Gram matrices](orbit-sharp.md#4-checking-the-four-slot-inequality),
$$
\mathbb E R^2=2+O(n^{-1}),\qquad
\mathbb E J^2=8\gamma_n^4+O(n^{-1}),\qquad
\mathbb E RJ=O(n^{-1}).
\tag{8}
$$
In detail, for one four-set the double trace sum has coefficient $2/(Nv_2)$ in $R$ and the sum over cyclic orderings has coefficient 8 in $J$ (three undirected cycles of length four). Multiply the respective matrix entries by the two coefficients, $3\binom p4$ and $(2/(n(n+2)))^4$ for the covariance in the four traceless slots. The plus-block diagonal entries for pair and cycle are asymptotic to $n^4/4$ and $n^4/16$, and the cross entry is $O(n^3)$. This also verifies nonsingularity.

We give an elementary reduction to spectral polynomials to cross-check the mixed-slot estimate in [the earlier triangle argument](edge-triangle.md#4-the-fourth-harmonic-and-the-mixed-block). Put $R_i=\sum_{j\ne i}q_{ij}$. Then
$$
\left\|\left(\sum_i R_i^2\right)^\circ\right\|_2=O(n^{-1/2}).
\tag{9}
$$
Indeed the repeated-leaf sum uses centered $q_{ij}^2$ with pairwise orthogonality and norm $O(n^{-2})$ each. For distinct $i,j,k$, $q_{ij}q_{ik}$ is centered in both leaves. Its average in the center $i$ is $2q_{jk}/(n(n+2))$ by the fourth sphere moment. After subtracting this average, distinct triples of labels are orthogonal as sets, and each summand has norm $O(n^{-2})$. The removed pair terms sum to $O_{L^2}(n^{-1})$. This proves (9) without calculating the degree-two component in the center. The overlapping terms in $S^2$ obey the same bounds because $Nv_2$ stays bounded above and away from zero. Thus $S^2-1-R=O_{L^2}(n^{-1/2})$.

Let $T=\sum_{i,j,k\ {\rm distinct}}\operatorname{tr}(B_i B_j B_k)$. Its exact trace reduction is $T=\operatorname{tr}C^3-3(1+\gamma_n-2/n)\operatorname{tr}C^2+\mathrm{constant}$. Put $O=C-I$. Counting repeated vertices in a four-step closed walk gives, up to a deterministic constant,
$$
\begin{aligned}
J={}&\operatorname{tr}O^4-2\sum_i((C^2)_{ii}-1)^2+\sum_{i\ne j} C_{ij}^4\\
 &-\frac{4(p-3)}n T-\frac{6(p-2)(p-3)}{n^2}\operatorname{tr}C^2 +\mathrm{constant}.
\end{aligned}
\tag{10}
$$
The first line keeps four distinct labels by inclusion-exclusion on the two pairs of opposite positions. Expand $u_i u_i^\top=B_i+I/n$ there. Choosing three or two $B$ factors gives the two subtractions. The centered sum of fourth powers has norm $O(n^{-1})$ by pair orthogonality. Expand $((C^2)_{ii}-1)^2=(R_i+(p-1)/n)^2$ and use (9). The centered traces of degrees two and three have bounded norms by the pair and triple variances. Collecting coefficients gives $J-(\operatorname{tr}P_4(C))^\circ=O_{L^2}(n^{-1/2})$, proving both replacement estimates in (2). The polynomial is a rescaled first-kind Chebyshev polynomial up to constant and linear terms, which have deterministic trace here.

## 5. Determining the two coefficients

Match (7) with the two spectral tests $S^2-1$ and $(\operatorname{tr}P_4(C))^\circ$. Their norms are bounded by Section 4, and their pairings with $R,J$ equal the entries in (8) exactly because the removed terms use at most three labels. There are also exact identities
$$
\mathbb E[Q(S^2-1)]=\frac{\sqrt{v_4}}{v_2\sqrt N},\qquad
\mathbb E[Q\operatorname{tr}P_4(C)]=2\sqrt{Nv_4}.
\tag{11}
$$
In the first, the only surviving terms use the same pair twice since each endpoint needs degree at least four. The square of the monic quadratic has coefficient one on the monic quartic. In the second, the trace walk must alternate the two labels, leaving two starting positions. Lower traces cannot supply the needed degrees.

The right sides of (11) are $2\sqrt3/(\gamma_n n)+O(n^{-2})$ and $4\sqrt3\gamma_n/n+O(n^{-2})$. Inverting (8) gives
$$
a=\frac{\sqrt3}{\gamma_n n}+O(n^{-3/2}),\qquad
d=\frac{\sqrt3}{2\gamma_n^3 n}+O(n^{-3/2}).
$$
The replacements from Section 4 imply that conditioning either basis vector costs $O(n^{-1/2})$ in second norm. This proves (1).

## 6. Independent checks and precedents

For an independent check of (5), average the mixed energy $(Dh(u))(Dh(v))$ over an orthonormal harmonic basis with normalized addition kernel $P_\ell(t)$, $P_\ell(1)=1$, $t=u^\top v$. The result conditional on $u,v$ is
$$
\frac n{n+2}\{- (1-t^2)(1-2t^2)P_\ell''(t)+t(1-nt^2)P_\ell'(t)\}.
$$
Indeed the mixed derivative of the kernel has factors $(Du\cdot v)(u\cdot Dv)$ and $Du\cdot Dv$. Average both over $w$ by the sphere fourth moment. The [rational check](check_edge_permutation.py) integrates this expression in eight dimensions per degree using the cosine moments. The cross energy is zero for the tested higher degrees and minus half the self energy for degree two. The latter sign is forced by conservation of the common quadratic sum.

A second exact check differentiates the zonal polynomial twice along (3) and integrates out two columns directly by pairing their incident inner products. It evaluates all three one-variable projections at three axis cosines, in dimensions 3, 5, 16 and 103 for degrees 4, 6 and 8. All 108 rational values agreed with (5). These finite checks complement the all-degree argument.

* [Fernandes and Santos, equation (4)](https://publish.illinois.edu/ruiloja/files/2023/07/romp.pdf#page=2) give the periodic Kac–van Moerbeke system. Applying (3) to $x^2,y^2,z^2$ gives precisely this system with an overall time factor two. No novelty is claimed for that dynamical system. The related [frame variety literature](https://norbertwiener.umd.edu/Research/lectures/2011/NStrawn_Thesis.pdf#page=25) treats fixed lengths and frame operator. [Correlation matrix flows](https://www.numdam.org/item/10.1051/m2an/2019064.pdf) also use orthogonal conjugation.
* [Kac collision operators](https://arxiv.org/abs/0705.3729) have a substantial literature on conditional expectation and spherical harmonics. Here three columns move at once and their entire sum of outer products stays fixed. The key step to compare against earlier work is the exact elimination of a high harmonic in favor of averages with more distinct active indices, equation (6).
* [Kargin](https://arxiv.org/abs/1407.4743) studies Chebyshev polynomials and non-backtracking paths for overlapping random matrices. These ideas predate this argument. The specific object in (1) is the conditional projection of an entrywise fourth harmonic for a Gram matrix with fixed diagonal. The prior-art search is incomplete.
