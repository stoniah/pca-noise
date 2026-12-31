# Exact variance beyond degree twelve for permutation averages

**Proof audit · 31 December 2026 · Hand argument**

[Model](orbits.md) · [Earlier tail bound](orbit-proof.md#4-extra-decay-above-a-fixed-total-degree) · [Spectral application](edge-permutation.md) · [Arithmetic checks](check_permutation_tail.py)

The earlier general estimate above total degree twelve loses a power of the dimension in variance. The dangerous degree-four, four, six interaction really does contribute at the improved order. Its constant is too small to beat a single pair of degree-eight harmonics.

## 1. Statement

Condition on fixed lengths and take $p$ independent uniform unit directions in dimension $d$. Assume at least two positive lengths for the equalities. Work on mean-zero square-integrable functions of the Gram matrix. Let $P$ average independent copies of one of these actions on the columns.

* Permute the $d+1$ coordinates of each direction in the sum-zero hyperplane. Restrict the input to functions even in each column.
* Permute and independently sign the $d$ coordinates of each direction. All inputs are allowed since $P$ kills every block with an odd degree.

Write $Q_{\le L}$ for the product harmonic projection onto **total** degree at most $L$ and $\Pi_4$ for the input projection onto the span of all degree-four zonal pairs $K_4(U_i,U_j)$. Use
$$
h_l(d)=\binom{d+l-1}l-\binom{d+l-3}{l-2},\qquad
r_l=a_l/h_l(d),\qquad
(a_4,a_6,a_8)=
\begin{cases}
(1,2,3)&\text{centered permutations},\\
(1,1,2)&\text{signed permutations}.
\end{cases}
$$

**Claim.** For every $d\ge128$, the squared operator norms from the indicated input space into the full product $L^2$ space satisfy
$$
\|P\|^2=r_4,\qquad
\|P(I-\Pi_4)\|^2=r_6,\qquad
\|P(I-Q_{\le12})\|^2=r_8. \tag{1}
$$
In the last formula $r_8\sim 120960\,d^{-8}$ or $80640\,d^{-8}$ respectively. On the block of three labeled columns with degrees $(4,4,6)$, the squared norm is asymptotic to $11520\,d^{-8}$ in both models. [A second calculation](#independent-normalization-of-the-mixed-triple) gives its exact value. The threshold 128 is sufficient and has not been optimized. Section 6 gives a uniform result for CDFs.

These are worst cases over Gram functions. In [the spectral calculation](edge-permutation.md) the intrinsic dimension is called $n$. Formula (1) improves the high-degree input there to norm $O(n^{-4})$. It says nothing about attaining that bound with the top eigenvalue at comparable dimensions. Low-degree approximations have their own errors.

## 2. First reduce the degrees

Both actions preserve the orthogonal blocks indexed by the **labeled** column degrees, as do simultaneous rotations. Every input block is invariant under the common $O(d)$. No block has just one active column. In two active columns only equal degrees occur and the unit input is the zonal kernel
$$
K_l(u,v)=h_l(d)^{-1/2}\sum_\alpha Y_\alpha(u)Y_\alpha(v)
$$
up to a scalar of modulus one, by the addition formula and irreducibility. Choose a real orthonormal basis adapted to the group-fixed space of dimension $a_l$. Exactly $a_l$ summands survive so $\|P K_l\|_2^2=r_l$. This gives all three lower bounds.

On any invariant block containing degree $l$, retain only that column projection and average its conjugates by a common rotation. The quadratic form on invariant vectors is unchanged and the averaged projection on this factor is scalar with trace $a_l$. Thus the squared multiplier is at most $r_l$, as in [the one-column argument](orbit-proof.md#1-one-column-bounds-every-interaction).

The harmonic invariant series are
$$
\prod_{j=3}^{d+1}(1-t^j)^{-1},\qquad
\prod_{j=2}^{d}(1-t^{2j})^{-1}.
$$
Remove the linear generator for centering or use symmetric polynomials in the squared coordinates, then remove radial powers. This gives the ranks in Section 1. After discarding killed blocks, every positive degree is even and at least four.

Here are explicit bounds for one large degree. For $l\ge2$,
$$
d^l\le l!h_l(d)=(d+2l-2)(d-1)d\cdots(d+l-3)\le(d+l-1)^l ,
$$
where the $l-2$ factors starting with $d$ are absent at $l=2$. Pair the first two factors for the lower bound. For the upper bound drop the subtraction in $h_l$. Thus $r_l\ge U_l:=a_l l!/(d+l-1)^l$. At $l=10,12,14$ bound $a_l$ by the unrestricted partition numbers $42,77,135$. For $l\ge16$, the exponent on the smallest generator is determined by the other $d-2$ exponents with weights at least four. By counting their possible sums and using $h_l\ge\binom{d+l-2}{l}$,
$$
r_l\le\prod_{i=1}^{d-2}\frac{i+l/4}{i+l}
\le\prod_{i=1}^{d-2}\frac{i+4}{i+16}
\le\frac{16!}{4!\,d^{12}}. \tag{2}
$$
The factors decrease in $l$. Section 5 compares all bounds to $U_8$. A slot of degree eight already gives the desired bound $r_8$. This leaves blocks built only of fours and sixes.

## 3. A finite projection inequality

Use Frobenius norm on symmetric trace-free tensors. Evaluation on the sphere multiplies the squared norm in degree $l$ by $l!/[d(d+2)\cdots(d+2l-2)]$ by Gaussian pairings and separation of radius. Rescale to an isometry.

On the full tensor power with $2s$ indices, $d\ge s$, let $J$ be the common orthogonal average and $\Delta_\pi$ the tensor of Kronecker deltas for a matching $\pi$. Then
$$
\|Ju\|^2\le\frac{1}{(d)_s}\sum_\pi|\langle\Delta_\pi,u\rangle|^2,\qquad
(d)_s=d(d-1)\cdots(d-s+1). \tag{3}
$$
Indeed the matchings span the invariants by the [orthogonal invariant theorem](https://arxiv.org/pdf/math-ph/0402073#page=9). Assign distinct coordinate labels to the $s$ edges of each matching. The resulting $(d)_s$ entries are one on this matching and zero on every other. Thus $\|\sum c_\pi\Delta_\pi\|^2\ge(d)_s\sum |c_\pi|^2$. Take the supremum of the pairing with $u$ over invariant unit vectors. This argument uses the full tensor space before symmetrization. Its average preserves every product of harmonic subspaces.

For a fixed block the squared norm on common invariants is at most
$$
\|P J\|_{\rm HS}^2=\sum_W\|JW\|^2,
$$
with $J$ restricted to the block and $W$ running through an orthonormal product basis of the range of $P$ there. In (3) internal edges vanish by tracelessness. A loopless pairing contracts a product of unit tensors to a scalar of absolute value at most one. Merge two vertices along **all** shared edges by matrix multiplication and apply the Frobenius norm inequality. Iterate, multiplying disconnected components separately.

**Split quartic.** Use the [split estimate](permutation-audit.md#a-direct-contraction-estimate) with explicit constants. Let $m=d+e$, $e=1$ for centering and $0$ for signed permutations. The projected coordinate axes satisfy $w_i^\top w_j=\mathbf1_{i=j}-e/m$, $r=d/m$, $S_j=\sum_i w_i^{\otimes j}$ and $S_2=I$. With symmetrization by averaging, set
$$
F=S_4-\frac{3r}{d+2}\operatorname{sym}(I\otimes I),\qquad
L=\|F\|^2=\sum_{i,j}(w_i^\top w_j)^4-\frac{3r^2d}{d+2}.
$$
A trace shows $F$ is harmonic, so $L=\langle S_4,F\rangle$. The diagonal contribution alone is $d r^3$, hence $L\ge d/2$ for $d\ge128$ and $L=d+O(1)$. Write $D=F/\sqrt L$, the unique fixed unit quartic up to sign.

* Across one index versus three the operator norm of $D$ is $1/\sqrt d$. The one-index Gram matrix commutes with the irreducible group and has trace one.
* Across two versus two, $F$ kills scalar and skew matrices. On traceless symmetric matrices it acts by $S_4-2r I_{\rm op}/(d+2)$. The positive operator $S_4$ has quadratic form $\sum_i(w_i^\top B w_i)^2\le r\sum_i\|Bw_i\|^2=r\|B\|^2$. Thus the operator norm of $D$ is at most $2/\sqrt d$ in this split.

If a fourth vertex meets several neighbors, merge first along its edges to one neighbor using the corresponding operator norm. Other merges cost at most one.

## 4. Three active columns

For degrees $l_i$ on three vertices the multiplicities of the edges are forced, $m_{ij}=(l_i+l_j-l_k)/2$. Assign the ends at each vertex and biject the two ends of each edge bundle. The number of loopless matchings is $N=\prod l_i!/\prod_{i<j}m_{ij}!$. The following are upper bounds for the **squared** multiplier.

| Degrees | $N$ | Bound |
| --- | ---: | ---: |
| $444$ | $1728$ | $4N/[d(d)_6]$ |
| $446$ | $11520$ | $N/[d(d)_7]$ |
| $466$ | $129600$ | $4a_6^2 N/[d(d)_8]$ |
| $666$ | $1728000$ | $a_6^2 N/(d)_9$ |

In the first and third rows use a two-index split of the quartic and count all basis products in (3). In the second, the two copies of $D$ share exactly one index. Their contraction has norm at most $1/\sqrt d$. For each matching sum the squared pairings of this tensor against the last slot by Bessel's inequality. This already includes **all** invariant sextics. In the last row first fix the first two sextics and merge their three shared edges. Again use Bessel in the last slot. Paying for a third factor $a_6$ here would spoil this certificate at $d=128$.

### Why the mixed triple matters

Fix one loopless matching on $446$. Project its delta tensor to the product of the three symmetric trace-free spaces, giving a common invariant $M$. Before trace removal, symmetrization averages over the $N=11520$ matchings, transitively and with equal weights. The diagonal inner products are $d^7$. Distinct matchings superpose into at most six alternating cycles, so the other inner products are $O(d^6)$. Thus
$$
\|M\|^2\le d^7/N+O(d^6). \tag{4}
$$
Consider the following group-fixed sextic, viewed as a polynomial on $x$ with the same symbols for tensors and polynomials.
$$
H(x)=S_6(x)-\frac{15r}{d+8}\|x\|^2S_4(x)
 +\frac{30r^2}{(d+8)(d+4)}\|x\|^6 .
$$
It is harmonic. The Laplacians of the three unweighted terms are $30rS_4$, $2(d+8)S_4+12r\|x\|^4$ and $6(d+4)\|x\|^4$. Thus $\|H\|^2=\langle S_6,H\rangle=\sum_i H(w_i)=d+O(1)$ from the axis Gram entries.

Contract $M$ against $F\otimes F\otimes H$. All symmetrizations and trace projections can be dropped on the matching side. Every trace correction in either $F$ puts at least one pair of equal indices into $H$, giving zero. Contracting the remaining two $S_4$ tensors across their one common edge gives
$$
\langle M,F\otimes F\otimes H\rangle
=\langle S_6-(e/m)S_3\otimes S_3,H\rangle
=\|H\|^2+O(\sqrt d)
$$
since $\|S_3\|^2=O(d)$. Consequently $\langle M,D\otimes D\otimes(H/\|H\|)\rangle\sim d^{-1/2}$. The testing vector is a unit vector fixed by $P$. Combining (4) with the $446$ upper bound proves the stated asymptotic by testing $M/\|M\|$. In particular, simply ignoring the degree-fourteen contribution when aiming for an error $o(d^{-4})$ in norm would be incorrect.

### Independent normalization of the mixed triple

A [separate comparison with an eigenfunction sum rule](permutation-coupling.md) recovers the same coefficient from sample kurtosis moments and identifies the precedent for the weighted identity.

There is also a finite calculation. It avoids estimating the trace losses in (4) and tests the effect of the second invariant sextic. For $d\ge3$ define
$$
C_d=\frac{11520(d+2)}{d^2(d-1)^2(d+1)(d+3)(d+8)(d+10)(d+12)} .
$$
The exact squared multiplier on $446$ is
$$
\begin{cases}
C_d\displaystyle\frac{10d^3-39d^2-9d+148}{10(d+1)(d-2)^2}&\text{centered permutations},\\
C_d&\text{signed permutations}.
\end{cases} \tag{4a}
$$

**Input norm.** All loopless matching tensors here give the same projection $M$, hence the common invariant space has dimension at most one by the spanning theorem. Let $T_l(a)$ be the trace-free part of $a^{\otimes l}$, $a$ a uniform direction, and $D_j=\prod_{i=0}^{j-1}(d+2i)$. Averaging $T_4(a)\otimes T_4(a)\otimes T_6(a)$ gives $NM/D_7$ by the spherical moment formula. Take its squared norm with an independent copy $b$ and set $t=a^\top b$. Then
$$
\frac{N^2}{D_7^2}\|M\|^2
=\mathbb E[Z_4(t)^2 Z_6(t)],\qquad
Z_l(t)=\langle T_l(a),T_l(b)\rangle .
$$
These are monic zonal polynomials. Indeed trace removal gives lower powers of $t$ and applying the Laplacian in $a$ before restricting to the sphere gives second coefficient $-l(l-1)/(2(d+2l-4))$. Different degrees are orthogonal. Subtracting $Z_8$ from $Z_4^2$ leaves coefficient $28/(d+12)-12/(d+4)=16(d-2)/((d+12)(d+4))$ on $Z_6$. Also
$$
\mathbb E Z_6^2=\frac{6!}{D_6}Z_6(1),\qquad
Z_6(1)=\frac{(d-1)(d+1)(d+3)}{(d+4)(d+6)(d+8)}.
$$
The first identity is the tensor isometry. The second follows by harmonic projection of $t^6$, with the remaining coefficients on $t^4,t^2,1$ given by $-15/(d+8)$, $45/((d+8)(d+6))$, $-15/((d+8)(d+6)(d+4))$. Thus
$$
\|M\|^2=\frac{d(d-2)(d-1)(d+1)(d+2)(d+3)(d+10)(d+12)}{11520(d+4)}>0 .
$$

**Output norm.** Project the two quartic slots onto $D$. Their remaining contraction is already group invariant after trace removal because the same group acts on both quartics. As in the test with $H$, the trace corrections against a harmonic sextic vanish. Before trace removal the relevant polynomial, with the normalization $1/L$ set aside, is
$$
G=S_6-(e/m)S_3^2,\qquad
G_0=G-c\|x\|^2S_4+b\|x\|^6,\quad
c=\frac{15r-9e/m}{d+8},\quad b=\frac{2rc-3e/m^2}{d+4}.
$$
Here $G_0$ is harmonic. For $e=1$, $S_1=0$ and $\Delta(S_3^2)=18(S_4-\|x\|^4/m)$ by the axis Gram entries. For $e=0$ this term is absent. Consequently $\|P M\|^2=\|G_0\|^2/L^2$, capturing the full sextic projection. For clarity the remaining scalar evaluation is
$$
\begin{aligned}
A_{ij}&=\frac{1}{20}[t^3]\,G_0(w_i+t w_j),\\
\|G_0\|^2&=\langle G,G_0\rangle=m A_{11}-e(A_{11}+(m-1)A_{12})\\
&=\frac{d(d-2)(d-1)}{(d+4)(d+8)}
\begin{cases}
(10d^3-39d^2-9d+148)/(10(d+1)^3)& e=1,\\
1 & e=0.
\end{cases}
\end{aligned}
$$
To expand $A_{12}$, substitute $S_j(w_1+t w_2)=(r+s t)^j+(s+r t)^j+(m-2)s^j(1+t)^j$, $s=-e/m$, and use $S_2$ for the squared norm. For $A_{11}$ use $(r^j+(m-1)s^j)(1+t)^j$. Division by $L^2\|M\|^2$ gives (4a). Using only $H$ to compute the exact centered numerator can lose mass. For example, at $d=128$ the [rational check](check_permutation_tail.py) finds strict loss. Both calculations give the same leading constant.

## 5. Arbitrarily many columns and the finite comparison

Keep any four active projections, replacing all others by identities. The retained slots alone need not carry an invariant vector. Instead average their product projection by common rotation, with the identities still in place. Its quadratic form on a full invariant vector equals the form before averaging and dominates $\|Pv\|^2$ for such a vector $v$.

For a rank-one summand with unit product $W=\bigotimes w_i$, this averaged operator on the retained slots has norm at most
$$
\int |\langle W,gW\rangle|\,dg
\le \prod_{i=1}^4\left(\int\langle w_i,g w_i\rangle^4\,dg\right)^{1/4}. \tag{5}
$$
Indeed, the average is $TT^*$ for $Tf=\int f(g)gW\,dg$. The kernel of $T^*T$ has constant absolute row and column integrals given by the left side, so apply the Schur test, then Hölder. No independence of the rotated factors is used.

Each fourth moment equals $\|J w_i^{\otimes4}\|^2$. The loopless count for four equal degrees $l$ is
$$
N_l=\sum_{i+j+k=l}\left(\frac{(l!)^2}{i!j!k!}\right)^2,\qquad
N_4=368064,\quad N_6=18231609600.
$$
Opposite edges have the same multiplicity. For $l=4$ there are $A=3(4!)^2=1728$ matchings made of two disjoint bundles. Every other matching has a split vertex. Thus (3) bounds the moments by
$$
B_4=\frac{A+4(N_4-A)/d}{(d)_8},\qquad B_6=\frac{N_6}{(d)_{12}} .
$$
Sum (5) over retained product basis vectors. The result is bounded by $\prod_i a_{l_i} B_{l_i}^{1/4}\le\max(B_4,a_6^4 B_6)$. Only four columns enter irrespective of the original number.

**Checking the endpoint.** Divide each of the following bounds by $U_8$. For $d\ge128$ all the ratios decrease, since each summand is a positive constant times $d^{-k}(1+7/d)^8\prod_{j=0}^{s-1}(1-j/d)^{-1}$ with $k\ge0$. This table rounds the respective upper bounds at $128$ upwards.

| Source | Centered | Signed |
| --- | ---: | ---: |
| $446$ | .173 | .259 |
| $466$ | .257 | .097 |
| $666$ | .912 | .342 |
| $B_4$ | .209 | .313 |
| $a_6^4 B_6$ | .024 | .003 |
| largest of $l=10,12,14$ | .118 | .177 |
| (2) | .042 | .062 |

Together with the one-slot bound for degree eight this proves the third equality of (1). For the second, the only surviving nonconstant blocks through total degree twelve besides the removed fourth pairs are $66$ and $444$. Directly at $d=128$,
$$
\max\left(\frac{4\cdot1728}{d(d)_6},\frac{a_8\,8!}{d^8}\right)<U_6,\qquad
\frac{a_6\,6!}{d^6}<U_4 .
$$
The same monotonicity applies after division. This proves both remaining equalities. Distinct labeled blocks stay orthogonal after projection, so none of these bounds is multiplied by a count of label sets.

## 6. The whole CDF after total degree twelve

For a statistic in the respective Gram class put $R_T(x)=P(I-Q_{\le12})1_{\{T\le x\}}$. Then
$$
\sup_T\mathbb E\sup_x|R_T(x)|\asymp
\sup_T\left\|\sup_x|R_T(x)|\right\|_2\asymp d^{-4}. \tag{6}
$$
This uses the entire low-degree projection, including the $444$ triangle. The constants are uniform in $p$.

First the squared multiplier **above sixteen** is $O(d^{-9})$. A slot of degree ten or larger suffices by Section 2. Otherwise retain just enough active slots to reach total degree $q\ge18$. Then $q\le24$ and at most five slots are retained. Apply (5) with Hölder exponent six and constant factors to fill empty places. At fixed degree $l\in\{4,6,8\}$, the sixth absolute moment is $\|J w^{\otimes6}\|^2\le(6l-1)!!/(d)_{3l}$ by (3). The ranks are bounded. This gives $O(d^{-q/2})$ for the squared multiplier.

Use the [probability-scale construction and fourth moment estimate](orbit-cdf.md#1-uniform-expansion), including the auxiliary mark for atoms. Its nested $f_t$, $0\le t\le1$, satisfy $\|f_u-f_t\|_2^2\le|u-t|$ and recover the original indicators at their CDF values. Write
$$
B_t=P(Q_{\le16}-Q_{\le12}) f_t,\qquad H_t=P(I-Q_{\le16})f_t .
$$
For $B$ the fourth norm of an increment is at most $C d^{-4}\sqrt{|u-t|}$ by (1) and bounded-degree hypercontractivity. Thus the maximum adjacent increment on dyadic level $j$ has fourth norm at most $C d^{-4}2^{-j/4}$. Summing levels gives $\|\sup_t |B_t|\|_4=O(d^{-4})$. The identical argument using only contractivity gives a bound $O(2^{-M/4})$ for the fourth norm of the maximum within-cell oscillation of $P Q_{\le16}f_t$ at level $M$. The finite-degree processes have continuous coefficients.

For $H$, summing second moments over adjacent increments gives a bound $O(d^{-9/2})$ in second norm for their maximum at each level. Hence the grid maximum costs $O(Md^{-9/2})$. Within a cell bracket $P f_t$ by its endpoints and subtract $P Q_{\le16} f_t$. Only the original averaged CDF needs monotonicity. Taking $M=\lceil24\log_2 d\rceil$ gives
$$
\left\|\sup_t|H_t|\right\|_2=O(d^{-9/2}\log d+d^{-6})=o(d^{-4}).
$$
One can work on the countable grids together with CDF values at rational thresholds and return by right continuity.

For the lower bound take $T=K_8(U_1,U_2)$ at threshold zero. Its indicator has coefficient $-\mathbb E|K_8|/2$ on the unit kernel, bounded away from zero in magnitude by the fourth moment bound and interpolation. At $t=\Pr(T\le0)$ orthogonality therefore gives $\|B_t\|_2\gtrsim\sqrt{r_8}$. Interpolating again with the fourth norm gives $\|B_t\|_1\gtrsim d^{-4}$, and $H_t$ is negligible. This proves (6).

## 7. Scope and comparisons

* [Klartag, Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8) gives the one-harmonic dimension ratio for sign symmetrization in a random basis. [Nozaki and Sawa, types A](https://arxiv.org/pdf/1102.4891#page=8) [and B](https://arxiv.org/pdf/1102.4891#page=13) give the harmonic Molien series used here. The fixed quartic and the dimension counts have precedents.
* [Collins and Śniady, Theorem 3.1](https://arxiv.org/pdf/math-ph/0402073#page=9) supplies the orthogonal pairing representation. The distinct-label bound is a quantitative use of the same entries as in [the spectral block argument](permutation-audit.md#4-which-harmonic-blocks-survive). The proof above avoids estimating entries of an inverse Gram matrix.
* [Data Augmentation: A Fourier Analysis Perspective, Appendix A](https://arxiv.org/pdf/2606.24418#page=28) treats permutation representations in low-degree harmonics. [Hu, Wang, Zhang and Zhou, Corollary 3.1](https://arxiv.org/pdf/2301.11718#page=9) treats the Tracy–Widom limit for parallel analysis under their assumptions. The comparison here asks for an extremal norm on the common-rotation invariant subspace of a product, with separate permutation projections on all factors. The search did not establish priority.
* [Reproducible checks](check_permutation_tail.py) compare the ranks with cycle indices, count loopless pairings recursively, check the endpoint inequalities in rational arithmetic and polarize the mixed sextic test. An independent orthogonalization using beta moments checks the input normalization in (4a) and rational polarization checks the complete numerator for 162 dimensions in each model. These are finite checks. The proofs of uniformity in $p$, the split contractions and the passage to the whole CDF are hand arguments. No Lean verification of (1) or (6) is claimed.
