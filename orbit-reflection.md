# Conditioning on the frame operator by reflecting three columns

**Hand proof · 30 December 2026**

[Rotation argument](orbit-flow.md) · [Sharp error after the exact pair](permutation-residual.md) · [Checks](check_reflection.py)

Consider independent uniform $u_i\in S^{n-1}$, $1\le i\le p$. Write $A=\sum_i u_i u_i^\top$ and $\Pi f=\mathbb E[f\mid A]$. This projection sees the whole matrix, including its eigenvectors. Denote the further projection onto spectral information by $\mathcal E$. The following estimate does not require the kernel to be invariant under common rotations.

## 1. Degree and number of columns

For $m\ge k\ge1$ fixed let $f$ be an even function in each of $k$ slots, square-integrable and centered in each slot separately. Suppose its product spherical harmonic expansion has only terms with **total** degree at least $2m$. There is no upper degree restriction. Let $\mathcal U_k$ average over all ordered injections of its arguments into the $p$ columns. Then
$$
\|\Pi \mathcal U_k f\|_2 \le C_m p^{-m/2}\|f\|_2
\qquad (n\ge3,\ p\ge k).
\tag{1}
$$
In particular for symmetric $f$ the norm *relative to the original average* is $O_m(p^{-(m-k)/2})$. The normalization follows because distinct sets of labels yield orthogonal terms by centering. In general $\|\mathcal U_k f\|_2\le\binom pk^{-1/2}\|f\|_2$ with equality for symmetric kernels. The symmetry requirement for the relative assertion can also be met by first symmetrizing $f$.

The proof below works with one fixed number of input slots at a time. It gives no useful uniformity as $m$ grows. The degree threshold matters even on two columns. For example, on a normalized pair of sixth harmonics the projected norm is $O(p^{-2})$. A [sixth trace](permutation-residual.md#4-a-sixth-trace-witness) attains this order for a particular pair when $p\asymp n$.

## 2. A reflection and its one-column gap

On a triple $X=(x_1,x_2,x_3)$ write $G=X^\top X$. Choose a top unit eigenvector $b$ of $G$ at a simple top eigenvalue, put $R=I-2bb^\top$ and replace $X$ by $X'=XR$. Use identity at ties. Equivalently reflect on the left across the hyperplane perpendicular to $Xb$. This is the real half-turn in the [eigenstep action of Needham and Shonkwiler](https://arxiv.org/pdf/2110.11295#page=19), equation (13), with the selected columns ordered first.

Both $XX^\top$ and $G$ are fixed. To justify measure preservation, condition on $G$. Its fiber is a single left orthogonal orbit, by extension of the isometry between the two spans. A common independent Haar rotation preserves the law and averages each fiber uniformly. The reflection commutes with that rotation and maps the fiber into itself, so its output has the same conditional law. The map is involutive, commutes with permutations and individual sign reversals of the triple, and fixes all outside columns.

For a mean-zero single-column function $g$, set
$$
Tg=\sum_{i=1}^3(g(x_i)-g(x_i')), \qquad
Bg(x_1)=\mathbb E\left[\sum_{i=1}^3g(x_i')\mid x_1\right].
$$
The one-slot component of $Tg$ in each position is $(I-B)g$. On degree $\ell>0$, $B$ has scalar
$$
b_{\ell,n}=\mathbb E\sum_{i=1}^3 P_{\ell,n}(x_1^\top x_i'),
\tag{2}
$$
by rotational invariance and the spherical addition formula, with $P_{\ell,n}(1)=1$. Indeed the conditional direction at fixed cosine is uniform about the pole. Equivalently average the bilinear pairing over a real orthonormal harmonic basis. For a harmonic $g$ of degree $\ell$,
$$
\|Tg\|_2^2=6(1-b_{\ell,n})\|g\|_2^2
$$
by exchangeability and the product law of both triples. Thus $|b_{\ell,n}|\le1$ by Cauchy–Schwarz on the two sums. Quadratics have $b_{2,n}=1$ by conservation.

**Claim.** There is an absolute $c>0$ with $1-b_{\ell,n}\ge c$ for all even $\ell\ge4$, $n\ge3$.

First let $n$ be large. For $Y$ the first coordinate of a uniform point on $S^{n-2}$,
$$
P_{\ell,n}(t)=\mathbb E(t+i\sqrt{1-t^2}Y)^\ell,\qquad
|P_{\ell,n}(t)|\le t^4+\frac{2t^2(1-t^2)}{n-1}+
\frac{3(1-t^2)^2}{(n-1)(n+1)} .
\tag{3}
$$
Indeed, the average of $(z_1+i\langle z_\perp,y\rangle)^\ell$ over unit $y$ is harmonic since each complex coefficient vector has square zero. It is zonal and equals one at the pole. The complex modulus on the sphere is at most one, so the fourth moment gives the bound.

The off-diagonals of $\sqrt n(G-I)$ above the diagonal converge jointly to three independent standard normals. Use normalized Gaussian columns, the ordinary vector CLT on the three row products with covariance identity, and concentration of the three lengths. The limiting hollow Gaussian matrix has simple top eigenvalue almost surely by the discriminant. Hence the row of cosines in (2), the first row of $GR$, converges in law to the first row of the corresponding orthogonal reflection. The limiting sum of fourth powers is at most one and strictly smaller with positive probability. Near three off-diagonals all equal to one, the row is near $(1/3,-2/3,-2/3)$ and its fourth powers sum to $11/27$ at the center. All prelimit cosines are bounded by one. Thus (3) gives a gap uniform in degree as $n\to\infty$.

For completeness fix $n\ge3$. At an orthonormal triple the reflection rule is discontinuous. Approach $(e_1,e_2,e_3)$ through matrices with positive equal small off-diagonals of $G$, for instance using the positive square root of $G$. Then $R$ has diagonal $1/3$ and off-diagonal $-2/3$. For $g(z)=(z_1+i z_2)^\ell$ the original sum tends to $1+i^\ell$. For $\ell$ divisible by four the reflected sum has modulus at most $2(5/9)^2+(8/9)^2<2$ in the limit. For $\ell=2\bmod 4$, $\ell\ge6$, the third reflected magnitude $(8/9)^{\ell/2}$ exceeds the sum $2(5/9)^{\ell/2}$ of the other two, while the original sum tends to zero. At a nearby simple eigenvalue the discrepancy therefore holds on an open set. Taking a real or imaginary part proves $b_{\ell,n}<1$.

To keep the fixed-$n$ gap uniform in $\ell$, take a positive-probability neighborhood in the preceding construction with all cross cosines and all within-triple off-diagonal cosines bounded by $0.9$ in absolute value. By the integral in (3), $P_{\ell,n}$ tends uniformly to zero there as $\ell\to\infty$, since $|Y|<1$ almost surely. Average $|Tg|^2$ pointwise over an orthonormal basis. The six diagonal terms contribute six and all other terms tend uniformly to zero on this neighborhood. Outside it the average is nonnegative. Integration bounds $6(1-b_{\ell,n})$ away from zero for all sufficiently large $\ell$. Combining the two dimension arguments proves the claim.

## 3. Raising the number of active columns

Suppose a slot contains only even degrees at least four. With the other arguments as parameters call this function $h$ and put $g=(I-B)^{-1}h$ on that subspace. The gap bounds its norm by $c^{-1}\|h\|_2$. The orthogonal decomposition by subsets of the three variables gives
$$
Tg=\sum_i h(x_i)+\sum_{i<j} d_h(x_i,x_j)+e_h(x_1,x_2,x_3).
$$
Here $d_h,e_h$ are symmetric in their displayed arguments, even and centered separately, with bounded operator norms by $\|Tg\|_2\le 2\sqrt3\|g\|_2$. The untouched arguments retain their degrees. Because the reflection preserves measure and $A$ even with the outside columns held fixed, $\Pi Tg=0$. Average over injections of the $k-1$ outside labels and the three acted-on labels. Each omitted label cancels from the ordered average. Hence
$$
\Pi\mathcal U_k h=-\Pi\mathcal U_{k+1}d_h-\tfrac13\Pi\mathcal U_{k+2} e_h .
\tag{4}
$$
Here and below the notation includes the outside arguments.

**No decrease of total degree.** The maps from a single slot into its descendants commute with common orthogonal transformations. A degree $\ell$ harmonic can only map into products with sum of degrees at least $\ell$. Indeed an intertwiner into total degree $s<\ell$ gives an invariant tensor with $\ell$ symmetric traceless indices and $s$ other indices. The orthogonal invariant tensor theorem spans it by projected pairings, each forcing an internal trace in the first group. This spanning statement does not need linear independence of pairings. Alternatively, rotations in a coordinate plane have frequencies at most $s$ on the target, whereas the source contains $(z_1+i z_2)^\ell$ of frequency $\ell$ and its rotations span by irreducibility. Approximate by finite harmonic sums and use boundedness for the full assertion.

While $k<m$ there must be a high slot. Split the input into at most $k$ orthogonal pieces according to the first such slot, projecting earlier slots onto quadratics. Apply (4) and iterate until reaching $m$ or $m+1$ slots. The sum of the kernel norms stays bounded by a constant depending only on $m$ times the original norm. Orthogonality of distinct label sets proves (1). For $p\le m$ enlarge the constant using contraction directly. In particular no count of all possible high harmonic degrees enters the argument.

### A variance check for one slot

There is a second way to see the case $k=1,m=2$ using [Johnson's subset argument](https://arxiv.org/pdf/1905.11913#page=14). Let $Y$ be any centered unit-norm test of $A$ and let $a_j$ be the variance of its orthogonal component on one specific $j$-set of labels. By symmetry $\sum_j\binom pj a_j=1$. Subtract the sum of the quadratic parts of the singleton components. This is a linear function of $A$ and leaves higher components unchanged. Denote the residual by $Y_0$ and its singleton kernel by $h$, of squared norm $v$. It has only even degrees at least four. Testing the removed part against a high singleton average gives zero.

For $p\ge3$ the conditional mean of $Y_0$ on a triple is a function of $XX^\top$ by independence. Its squared norm is $3v+3a_2+a_3$. Its inner product with $\sum_i h(x_i)$ on the triple is $3v$. In this pairing one may average the sum with its reflection. The averaged sum has squared norm at most $(1-c/2)3v$ by (2) and the gap. Cauchy–Schwarz therefore gives
$$
3v\le(1-c/2)(3v+3a_2+a_3).
$$
Thus $v=O(p^{-2})$ by the variance budget. Pairing with any high singleton average and taking the supremum over $Y$ gives (1) in this case, without inverting $I-B$. This explains the connection to maximal correlation estimates for sums. For the larger degree cutoffs the direct replacement in (4) also tracks the degrees of the descendants.

## 4. Independent computation of the two quartic coefficients

Use the notation $Q,N,v_4,v_2,R,J$ of [the rotation proof](orbit-flow.md#1-statement). In this section $R$ again denotes the disjoint pair statistic. We recover the coefficients without differentiating a flow or fitting them against trace polynomials.

For a symmetric trace-free four-tensor $F$ let $h(x)=F[x,x,x,x]$ and $b_F(x,y)=F[x,x,y,y]$. The $(2,2)$ part of $d_h$ is proportional to $b_F$ by equivariance. The only possible contractions match all four indices of $F$ to the two quadratic slots. On a triple, the expression
$$
\sum_i h(x_i)+2\sum_{i<j}b_F(x_i,x_j)=
\langle F,(XX^\top)^{\otimes2}\rangle
$$
is conserved. Its inner product with $Tg$ is $3\|h\|_2^2+6\langle d_h,b_F\rangle=0$. By spherical pairings,
$$
\|h\|_2^2=\frac{24\|F\|^2}{n(n+2)(n+4)(n+6)},\quad
\|b_F\|_2^2=\frac{4\|F\|^2}{n^2(n+2)^2},\quad
-(d_h)_{22}=c_n b_F,\quad c_n=\frac{3n(n+2)}{(n+4)(n+6)} .
\tag{5}
$$
Apply (4) once to each endpoint of the fourth pair. All terms with at least five slots have norm $O(\sqrt N p^{-5/2})$ after unit normalization. Four-slot terms of total degree above eight obey the same bound by (1) with $m=5$. The only remaining term is (5) twice.

Explicitly the monic zonal kernel $L(x^\top y)$ on unit vectors is the inner product of the trace-free projections of $x^{\otimes4},y^{\otimes4}$. Homogenize it in both variables. Polarizing each endpoint into a pair of doubled arguments gives the kernel $K$ on four slots. For $p\asymp n$,
$$
\mathcal E Q = \sqrt{N/v_4}\,c_n^2\,\mathcal E\mathcal U_4 K + O_{L^2}(n^{-3/2}).
\tag{6}
$$
The replacement by centered outer products costs nothing inside a trace-free projection. Write $D_i=u_i u_i^\top-I/n$, $M_{ij}=\operatorname{sym}(D_i\otimes D_j)$ with symmetrization by averaging. If $M=M_{12},H=M_{34}$ and $\tau$ contracts a pair of indices, then
$$
K=\langle M,H\rangle-\frac6{n+4}\langle\tau M,\tau H\rangle+
\frac3{(n+2)(n+4)}\tau^2 M\,\tau^2 H .
$$
This follows by bilinearity from pure fourth powers, which span. Here $\tau M=(D_1 D_2+D_2 D_1)/3$. In the first term two of six placements give disjoint pairs, four give a cycle. In the middle term all four products give cycles. Thus with $(p)_4=p(p-1)(p-2)(p-3)$,
$$
\mathcal U_4 K=\frac1{(p)_4}
\left[\left(\frac13+\frac4{3(n+2)(n+4)}\right)4Nv_2 R+
\left(\frac23-\frac8{3(n+4)}\right)J\right].
\tag{7}
$$
Each unordered matching has eight ordered representations and coefficient $2/(Nv_2)$ in $R$. These finite coefficients describe the retained four slots only. With $\gamma_n=p/n$ the prefactor $\sqrt{N/v_4}\,c_n^2/(p)_4$ is $9/(4\sqrt3\gamma_n^3 n)+O(n^{-2})$. Equations (6) and (7) therefore recover $\sqrt3/(\gamma_n n)$ on $\mathcal E R$ and $\sqrt3/(2\gamma_n^3 n)$ on $\mathcal E J$ to leading order. The [four-slot variance and replacement estimates](orbit-flow.md#4-checking-the-four-slot-basis) are still used to remove $\mathcal E$ on those two terms. This checks the projection step independently of the velocity and moment matching. The largest-eigenvalue analysis requires further arguments.

## 5. Checks and context

[Exact tests](check_reflection.py) extract the doubled coefficients from the original homogeneous polynomial at sums and differences of integer vectors. The 30 ordered-average identities use dimensions 3, 4, 5, 6, 8 and 9. A second check of (5) integrates a fixed complex monomial through its planar radius and phase. Run `python3 -B check_reflection.py`. With NumPy and SciPy, `python3 -B -c "from check_reflection import numerical; numerical()"` checks the left and right reflections and quadratic conservation. Each row uses 32,768 independent triples, averaging over the three choices of first label within each triple. Entries are estimates with Monte Carlo standard errors in parentheses.

| $n$ | $b_{4,n}$ | $b_{6,n}$ | $b_{20,n}$ | Sum bound from (3) |
| ---: | ---: | ---: | ---: | ---: |
| 3 | .19002 (.00344) | −.06114 (.00302) | .00880 (.00161) | 1.99805 (.00126) |
| 8 | .44169 (.00162) | .23503 (.00186) | .07753 (.00125) | .97627 (.00096) |
| 32 | .57500 (.00118) | .39809 (.00163) | .15140 (.00157) | .68141 (.00093) |
| 128 | .61151 (.00112) | .44878 (.00156) | .19495 (.00168) | .63583 (.00105) |

The independent hollow Gaussian limit gave $.62822$ (SE $.00113$) for the row fourth-power sum. The envelope fails to prove a gap in dimension three. This prompted the separate fixed-dimension proof.

* [Needham and Shonkwiler, equation (13) and Propositions 3.9–3.10](https://arxiv.org/pdf/2110.11295#page=19) already give the partial frame action and conservation laws. Set $k=3,j=1,t=\pi$. Their setting is complex and the half-turn restricts to real inputs. No originality claim for the reflection. See also [Faldet and Shonkwiler](https://arxiv.org/abs/2505.22847) on tight-frame sampling and the [partial frame operator code](https://github.com/masonfaldet/FUNTF-Sampler/blob/b9c1969f1263301b008b36a92fb8c061a63546ff/FUNTF_Sampler.py#L146-L156).
* [Johnson, Lemma 5.1 and Proposition 5.2](https://arxiv.org/pdf/1905.11913#page=14) uses the decomposition by subsets to propagate correlation bounds from small sums to large ones. This is a close methodological precedent. Here the summands are singular random matrices $u_i u_i^\top$. The local gap is established directly and the degree restriction propagates through successive replacements. [Carlen, Geronimo and Loss, Sections 5–6](https://arxiv.org/pdf/0705.3729#page=15) use a one-particle correlation operator in the Kac model. Our gap concerns the one-column part of a triple reflection, with no assertion of mixing on a frame fiber.
* [Klartag, Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8) concerns the harmonic contraction of random symmetrization on a single sphere. The transformation used in (4) couples three columns while holding the complete matrix $A$ fixed. Trace subtraction itself is classical, see [Toth and Turyshev](https://arxiv.org/abs/2109.11743). The search for earlier general forms of (1) remains incomplete.
