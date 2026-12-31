# The sharp permutation error after the exact fourth pair

**Hand proof · 30 December 2026**

[Permutation edge law](edge-permutation.md) · [Reflection lemma](orbit-reflection.md) · [General CDF proof](orbit-cdf.md) · [Checks](check_reflection.py)

For spectral statistics of equally weighted spherical columns, keeping the **exact** coefficient of the fourth harmonic pair leaves a residual of sharp worst-case order $n^{-5}$ in the whole permutation CDF. Two interactions suffice to capture this residual to smaller order. The sixth trace gives a lower bound. This statement does not require a spectral edge limit.

**Follow-up, 31 December.** An [independent audit](permutation-audit.md) recovers the leading order and sharpens the bound on $H$ below to a candidate sharp worst-case order $n^{-6}$. It also checks how many common output directions are needed at smaller scales. The original estimates are retained here for comparison.

## 1. Statement

Use the [two permutation models](edge-permutation.md#1-models-score-and-statement). The columns are independent uniform on the sphere of dimension $n-1$, either in the centered subspace of $\mathbb R^{n+1}$ with independent column permutations, or in $\mathbb R^n$ with independent signed permutations within columns. The ratio $p/n$ stays in a compact subset of $(0,\infty)$. Write $P$ for exhaustive orbit averaging, $C=U^\top U$, and $\mathcal E$ for conditional expectation given the spectrum. For a real square-integrable spectral function $f$ define
$$
B f=P(f-\mathbb E f)-\langle Q,f\rangle P Q.
$$
Here $Q$ is the [normalized fourth pair sum](orbit-flow.md#1-statement) and $P Q=V/\sqrt{d_4}$ is [explicit in the column fourth moments](edge-permutation.md#1-models-score-and-statement). Let $Q_6$ be the analogous unit sum with degree six. Let $T$ be a unit invariant symmetric sum on three distinct columns with degrees $(4,4,4)$, specified below. Then
$$
\begin{aligned}
B f &= \langle Q_6,f\rangle P Q_6+\langle T,f\rangle P T + H f,\\
\|B f\|_2 &\le C_0 n^{-5}\|f\|_2,\qquad
\|H f\|_2 \le C_0 n^{-11/2}\|f\|_2 .
\end{aligned}
\tag{1}
$$
With $f_x=1_{\{Y\le x\}}$ and the supremum over all real spectral statistics $Y$,
$$
\begin{aligned}
\sup_Y\mathbb E\sup_x|B f_x|
&\asymp \sup_Y\left\|\sup_x|B f_x|\right\|_2\asymp n^{-5},\\
\sup_Y\left\|\sup_x|H f_x|\right\|_2&=O(n^{-11/2}).
\end{aligned}
\tag{2}
$$
One can take $Y=\operatorname{tr}C^6$ for both lower bounds. In fact **both directions in (1) are necessary**. For every fixed line $D$ in the output space, even if it depends on $n,p$,
$$
\sup_{Y,x}\operatorname{dist}_{L^2}(B f_x,D)\gtrsim n^{-5}.
\tag{2a}
$$
The two-dimensional span in (1) gives a smaller error even for the CDF supremum. This concerns a common choice of directions for all spectral statistics. The [edge calculation](edge-sixth.md) determines the two weights for the largest eigenvalue.

The coefficient $\langle Q,f_x\rangle$ here is a **fresh population integral** at each threshold. The [edge proof, equation (4)](edge-permutation.md#2-a-sharp-bound-for-spectral-statistics) substitutes a leading trace approximation for that coefficient and bounds a different error. Neither the $n^{-5}$ order nor its lower bound measures the error of the explicit Tracy–Widom translation or of a Monte Carlo implementation.

## 2. Two distinct contractions

First project onto product harmonics. Spectral inputs are even in each column, invariant under relabeling and under common rotations. On any nonconstant block surviving $P$, all $k$ active degrees are at least four, and the total degree $2s$ satisfies $s\ge2k$. A single active slot is impossible. Group blocks differing only by label permutations. A unit symmetric sum $D$ in such a group is the average of a symmetric centered kernel on $k$ labels, normalized to unit variance. Indeed the restriction to one label set is symmetric under permutations of that set and determines the others. The [reflection lemma](orbit-reflection.md#1-degree-and-number-of-columns) gives
$$
|\langle f,D\rangle|\le\|f\|_2\|\mathcal E D\|_2
\le C_s p^{-(s-k)/2}\|f\|_2 .
\tag{3}
$$
This bounds the norm of the component of $f$ in the group by duality. Separately, the orbit projection on common-rotation invariants has norm $O_s(n^{-s/2})$. To see this, use the [permutation calculation](orbit-proof.md#permutation-rules) with all $k$ active slots. Each fixed-degree permutation invariant space has bounded rank. For each rank-one product, average its projection over common rotations. Its operator norm is at most the integral of the absolute product of its matrix coefficients. Hölder and the fixed even Haar moments in that calculation give $O_s(n^{-s})$ for this **squared** contraction. Different labeled harmonic blocks stay orthogonal under $P$.

Thus a fixed group costs at most $O_s(n^{-s+k/2})$. For $s\ge7$, $k\le\lfloor s/2\rfloor$ makes this $O_s(n^{-11/2})$ or better. Through $s=6$ the only possibilities are the pairs $(4,4)$ and $(6,6)$, and the triple $(4,4,4)$. On a pair, common rotation invariance forces equal degrees and a one-dimensional span by the addition formula. The first pair is removed exactly. The second costs $O(n^{-5})$. The crude triple bound is $O(n^{-9/2})$, which would lose half a power.

### The triangle contraction

Model each fourth harmonic by a symmetric trace-free four-tensor, with the Frobenius inner product. The sphere norm is a common multiple of this norm, so using the isometric identification throughout preserves all projection ratios. The invariant line on three slots is the projection of the contraction
$$
(F_1,F_2,F_3)\longmapsto
\sum_{a,b,c,d,e,f} (F_1)_{abcd}(F_2)_{cdef}(F_3)_{efab}
=\operatorname{tr}(F_1 F_2 F_3)
$$
where tensors on the right act on ordered index pairs. Indeed the orthogonal invariant theorem leaves just pairings with two edges between each pair of vertices. Their projections agree by symmetry. The form is symmetric by trace cyclicity and transpose. Its representing tensor $M$ in the three trace-free spaces has norm $\asymp n^3$. Before orthogonal projection its squared norm is $n^6$. For a lower bound take the displayed coordinate pattern with all six indices distinct. Trace subtractions vanish there, and symmetrization retains at least the identity contribution $1/(4!)^3$ with all contributions nonnegative. There are $(n)_6$ such coordinates. This proves the line is nonzero for large $n$. Define $T$ by summing $M/\|M\|$ on all unordered triples, in the isometric harmonic model, and dividing by $\sqrt{\binom p3}$.

Write $m=n$ or $n+1$ for the ambient row count. The vectors $w_i$ obtained by projecting the coordinate axes into the column space satisfy $\sum_i w_iw_i^\top=I$, $\|w_i\|^2=r=n/m$, and $w_i^\top w_j=-(m-n)/m$ for $i\ne j$. The invariant line for one fourth slot is spanned by
$$
F=\sum_{i=1}^m w_i^{\otimes4}
-\frac{3r}{n+2}\operatorname{sym}(I\otimes I).
$$
This is trace-free by the first two identities. Flattened onto symmetric matrices it annihilates the trace direction. On the trace-free part its two eigenvalues and multiplicities are
$$
e=r^2-\frac{(m-n)^2}{m^2}-\frac{2r}{n+2}
\quad(m-1),\qquad
a=-\frac{2r}{n+2}
\quad(n(n+1)/2-m).
$$
Indeed, the Gram matrix of $w_i w_i^\top$ has constant diagonal $r^2$ and constant off-diagonal $(m-n)^2/m^2$. The symmetrized identity acts as $2/3$ on traceless matrices. Consequently $\operatorname{tr}F^2\sim n$ and $\operatorname{tr}F^3\sim n$. The exact orbit norm is
$$
\|P T\|_2=\frac{|\operatorname{tr}F^3|}{\|M\|(\operatorname{tr}F^2)^{3/2}}\asymp n^{-7/2}.
$$
Together with $O(p^{-3/2})$ from (3) this gives the missing $O(n^{-5})$. The additional cancellation uses the particular fourth-moment invariant. A general rank-one projection on each slot does not give it by the same reasoning.

## 3. Infinite tail and the supremum

For any centered common-rotation invariant, column-even input, the orbit projection **above total degree 22** has operator norm $O(n^{-6})$, uniformly in the number of columns. A slot of degree at least 24 suffices by the [one-slot product](orbit-proof.md#2-counting-the-dimensions) at $l=24,b=4$, giving $O(n^{-18})$ in squared norm. Otherwise retain just enough active projections to reach total degree at least 24, dropping the others before averaging over the common rotation. The retained degree is at most 44, so the fixed moment argument of Section 2 gives $O(n^{-12})$ in squared norm. Sum squares by orthogonality. This avoids summing constants depending on unbounded $s$. Through degree 22 only finitely many groups occur, so this completes (1).

For (2) we give the bracketing details because a pointwise bound alone can lose a logarithm. Use the [uniform tie randomization](orbit-cdf.md#1-uniform-expansion) of $Y$ on the probability scale, integrating out the auxiliary uniform variable. The resulting nested spectral functions $g_t$ satisfy $\mathbb E g_t=t$ and $\|g_t-g_u\|_2\le |t-u|^{1/2}$. The original thresholds are recovered at $t=\Pr(Y\le x)$, almost surely for each rational $x$, sufficient by right continuity.

The part of $H g_t$ through degree 22 has increments of fourth norm at most $C n^{-11/2}|t-u|^{1/2}$ by (1), orthogonality and [bounded-degree hypercontractivity](orbit-cdf.md#1-uniform-expansion). Thus the largest adjacent increment on dyadic level $j$ has fourth norm at most $C n^{-11/2}2^{-j/4}$. Summing from level one bounds its supremum. The same argument for the degree-twelve terms uses $n^{-5}$. The entire low-degree part of $P(g_t-t)$ has oscillation within level-$L$ cells of fourth norm $O(2^{-L/4})$ even using just contraction. Finite-dimensional coefficient continuity justifies chaining within the cells.

Above degree 22 the largest increment has **second** norm $O(n^{-6})$ at each level by summing increment variances. On the level-$L$ grid this gives $O(L n^{-6})$ for the maximum. Between grid points bracket the original monotone $P g_t$ by its endpoints and subtract $t$ and the low-degree part. This adds at most $2^{-L}$ plus the preceding low-degree oscillation. Taking $L=\lceil 28\log_2 n\rceil$ makes the total tail $o(n^{-11/2})$. This proves both uniform upper bounds, including for atomic spectral laws.

## 4. A sixth trace witness

Let $L_6$ be the monic zonal polynomial of degree six and $v_6=\mathbb E L_6(u^\top v)^2$ for independent unit columns. Then $Q_6=\sum_{i<j} L_6(C_{ij})/\sqrt{Nv_6}$ with $N=\binom p2$. By the addition formula $v_6=L_6(1)^2/h_6(n)\asymp n^{-6}$, since $h_6(n)=\binom{n+5}6-\binom{n+3}4$ and $L_6(1)\to1$ by [the integral formula](orbit-reflection.md#2-a-reflection-and-its-one-column-gap). The invariant ranks at six are two for centered permutations and one for signed permutations for all large $n$, by [counting generators](orbit-proof.md#2-counting-the-dimensions). Thus $\|P Q_6\|_2\asymp n^{-3}$.

For $Z=\operatorname{tr}C^6-\mathbb E\operatorname{tr}C^6$ there is an exact identity
$$
\langle Q_6,Z\rangle=2\sqrt{Nv_6}\asymp n^{-2}.
\tag{4}
$$
In a cyclic word of length six both endpoints need at least three visits, and any adjacent repetition reduces the effective degree since $C_{ii}=1$. Only the two alternating words remain for each unordered pair. Their common pairing with $L_6$ is $v_6$ by monicity and orthogonality.

We need a dimension-free fourth moment of $Z$. With $A=UU^\top$, the squared spherical gradient of the trace is at most $144\operatorname{tr} A^{11}$ by projecting the ambient gradients $12 A^5 u_i$. For a fixed unit vector $x$, the cosine moments give $\mathbb E e^{n(x^\top u)^2/4}\le\sqrt2$ by comparison to the Gaussian series. A $1/4$-net of at most $9^n$ points gives
$$
\Pr(\|A\|>t)\le 9^n 2^{p/2} e^{-nt/8}
$$
since the maximum quadratic form on the net is at least half the norm. This bounds all fixed moments of $\|A\|$ for comparable dimensions. Sphere Poincaré with constant $1/(n-1)$ and tensorization now give $\|Z\|_2=O(1)$. Bounded-degree hypercontractivity gives $\|Z\|_4=O(1)$.

Clip $Z$ to $[-K,K]$ for a large fixed $K$. Its change in second norm is $O(1/K)$, so (3) for $Q_6$ bounds the change in (4) by $O(n^{-2}/K)$. For sufficiently large $K$, integrate threshold indicators over that interval to find a threshold with $|\langle Q_6,f_x\rangle|\gtrsim n^{-2}$. Centering only shifts the threshold. In (1) all other components are orthogonal to $P Q_6$ since $P$ preserves labeled degrees. Thus $\|B f_x\|_2\gtrsim n^{-5}$, and the same lower bound holds for its part through degree twelve. That polynomial has fourth norm at most a constant times its second norm, hence first norm of the same order by interpolation. The remaining $H f_x$ costs $O(n^{-11/2})$ in first norm. This proves the two lower bounds in (2).

### Why the triple cannot be absorbed into the pair

Put $Z'=(\sum_{i<j}(C_{ij}^2-1/n))^3$ with its expectation removed. This is spectral since the sum inside the cube equals $(\operatorname{tr}C^2-\mathbb E\operatorname{tr}C^2)/2$. It has bounded fourth norm by the bounded variance of that sum and fixed-degree hypercontractivity applied successively to its powers. Write
$$
a_n=\sqrt{Nv_6},\qquad
b_n=\sqrt{\binom p3}\left(\frac{24}{n(n+2)(n+4)(n+6)}\right)^{3/2}\|M\|.
$$
Then $a_n\asymp n^{-2}$ and $b_n\asymp n^{-3/2}$. With the orientation of $T$ in Section 2,
$$
\begin{pmatrix}
\langle Q_6,Z\rangle & \langle T,Z\rangle\\
\langle Q_6,Z'\rangle & \langle T,Z'\rangle
\end{pmatrix}
=
\begin{pmatrix}2&24\\1&6\end{pmatrix}
\begin{pmatrix}a_n&0\\0&b_n\end{pmatrix}.
\tag{5}
$$
For $Z'$ the sixth pair requires the same edge three times. For the triple each vertex must be incident to exactly two of the three edges, giving the triangle in $3!$ orders. For $Z$ each of the three labels must appear twice with no adjacent repeats, including across the cyclic boundary. Of the 90 words, fixing one duplicated letter to be adjacent gives $6\binom42=36$ words. Fixing two such letters gives $6\cdot3=18$, and all three gives $2\cdot3!=12$. Inclusion-exclusion leaves 24. Each label has degree four in this walk without loops, forcing two traversals of each undirected edge. In either statistic the common monomial is $C_{ij}^2 C_{jk}^2 C_{ki}^2$. Its projection onto the three fourth spaces is the tensor $M$ evaluated on the fourth powers of the three columns. Each slot contributes the square root of the spherical norm factor in [equation (5) of the reflection proof](orbit-reflection.md#4-independent-computation-of-the-two-quartic-coefficients). Orthogonality of distinct triples then gives $b_n$.

Take a unit vector $w$ in the plane of $P Q_6,P T$ perpendicular to the proposed line $D$. These two axes are orthogonal. In their normalized basis, the pair of numbers $\langle w,B Z\rangle,\langle w,B Z'\rangle$ is (5) times the diagonal of the two orbit norms times the coordinates of $w$. Both resulting column scales are $\asymp n^{-5}$. The integer matrix has determinant $-12$, so at least one absolute pairing is $\gtrsim n^{-5}$ uniformly in $w$. Clip the corresponding statistic as above. By (1) this costs $O(n^{-5}/K)$ in the pairing, and integrating thresholds proves (2a). No spectral density or CLT is required.

## 5. What was checked

[Exact arithmetic](check_reflection.py) constructs the fourth tensor in ambient coordinates, including the redundant direction after centering, and compares its second and third traces to the eigenvalue formulas in ten cases. It constructs the sixth harmonic from the null-vector integral, verifies orthogonality to all lower monomials, and integrates 704 binary trace words across eleven dimensions. It also enumerates all 90 three-letter words and all ordered triples of edges on three vertices for (5). These are finite checks of a hand proof.

For a separate check, run `python3 -B -c "from check_reflection import cubature; cubature()"` with NumPy and SciPy. On three independent points of $S^2$ it computes both trace statistics by the cubic characteristic polynomial and pairs them with fixed sixth zonal harmonics on two labels and with the three fourth moments in both coordinate models. Each sphere uses seven Gauss–Legendre nodes in height and thirteen equally spaced longitudes. This integrates all coordinate polynomials of degree at most twelve per sphere in exact arithmetic. The longitude average kills all nonzero frequencies and the zero-frequency part is a polynomial in height. The six floating-point comparisons on $91^3$ nodes agreed to relative tolerance $10^{-9}$. The centered fourth tensor actually has negative cubic trace at $n=3$. The large-$n$ sign is not uniform down to small dimensions.

[Dobriban](https://arxiv.org/abs/1710.00479) studies permutation parallel analysis and [FlipPA](https://github.com/dahong67/FlipPA.jl/blob/148ed86e06fd2eab4e129f0a98364b93d7015b31/src/FlipPA.jl#L123-L131) computes resampled singular values. [Hu, Wang, Zhang and Zhou, Theorems 2.3 and 2.6](https://arxiv.org/pdf/2301.11718#page=4) treat finite-population edge universality in a broader model. The quantity in (2) concerns the random exhaustive reference around the exact fresh distribution after projection onto a specified pair. It requires spherical symmetry and equal weights. See the [frame and maximal correlation precedents](orbit-reflection.md#5-checks-and-context) for the conditioning step. The search did not settle priority.
