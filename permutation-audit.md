# How many directions does the permutation CDF need?

**Independent audit and candidate hand proof · 31 December 2026**

[Original residual theorem](permutation-residual.md) · [Reflection](orbit-reflection.md) · [Exact checks](check_permutation_audit.py)

The earlier $n^{-5}$ bound survives this audit. Its next error estimate can be sharpened. After the sixth pair and the triple of fourth moments, two more directions contribute at order $n^{-6}$. At the following orders, counting orthogonal outputs separately overestimates the required dimension. Two coefficients satisfy an approximate constraint that holds for every spectral test. The ninth trace rules out the corresponding exact constraint.

## 1. Statement

Take independent uniform unit columns in intrinsic dimension $n$, with $p/n$ bounded above and away from zero. Average exhaustively and independently within columns under either signed permutations of $n$ coordinates or ordinary permutations of $n+1$ coordinates on the hyperplane of zero sum. Write $U$ for the column matrix, $C=U^\top U$, $A=UU^\top$ and $P$ for the averaging operator. Use real functions of the spectrum of $C$. Remove the mean and the exact fourth pair as in [the previous theorem](permutation-residual.md#1-statement),
$$
B f=P(f-\mathbb E f)-\langle Q,f\rangle P Q .
$$

For a fixed output space $D$ write $\Pi_D$ for orthogonal projection in the original product probability space. Put $f_x=1_{\{Y\le x\}}$ and
$$
d_j=\inf_{\dim D\le j}\ \sup_{Y,x}\|(I-\Pi_D)B f_x\|_2 ,
$$
where $Y$ ranges over real spectral statistics. The space may depend on $n,p$ and the group, and must work for all $Y,x$. The proposed orders are

| $j$ | Directions retained after the fourth pair | $d_j$ |
| --- | --- | --- |
| 0, 1 | none, then $66$ | $\asymp n^{-5}$ |
| 2, 3 | add $444$, then $446$ | $\asymp n^{-6}$ |
| 4 | add $4444$ | $\asymp n^{-13/2}$ |
| 5 | add the combination $448+88/6$ | $\asymp n^{-7}$ |
| 6 | add $466$ | $O(n^{-15/2})$ |

Each row is cumulative. Each digit gives the harmonic degree on one active column. The strings denote specific **unnormalized output vectors** $W_d$ defined in [Section 5](#5-normalizing-the-outputs), so the combination means $W_{448}+W_{88}/6$. The upper bounds hold for the displayed choices both in operator norm on spectral $L^2$ and for
$$
\sup_Y\left\|\sup_x |(I-\Pi_D)B f_x|\right\|_2 .
\tag{1}
$$
In particular the residual $H$ in [equation (1) of the original proof](permutation-residual.md#1-statement) has sharp worst-case order $n^{-6}$, also for the expected supremum. The [matrix binomial comparison](matrix-binomial.md#6-the-optimal-error-with-six-output-directions) gives a subsequent candidate proof of a matching lower bound for centered permutations and a sharper order $n^{-8}$ for signed permutations. It uses a [polynomial descent](matrix-binomial.md#3-getting-the-missing-half-power) to improve (5) below.

These statements use exact population projections at every threshold. They do not determine the orders of the individual corrections for the largest eigenvalue, the error of fitting a Tracy–Widom law or the number of resamples required in practice.

## 2. A direct bound on spectral components

Let $f_k$ be the Hoeffding component of $f$ on one specified set of $k$ labels, centered in every argument. It is symmetric and even in each column. Write $L_s$ for restriction to total harmonic degree at least $2s$. For fixed $s$ and $k\le s+1$ we will use
$$
\|L_s f_k\|_2\le C_s p^{-s/2}\|f\|_2 .
\tag{2}
$$
We can take $p\ge s+2$ throughout the asymptotic proof. Orthogonality gives $\|f_k\|_2\le\binom pk^{-1/2}\|f\|_2$, enough at $s,s+1$. Here is a descending proof that works on the components of the test directly.

On a triple $X$ of columns let $G=X^\top X$ and $R=I-2bb^\top$ for a top unit eigenvector of $G$ at a simple top eigenvalue. Use identity at ties. The change $X'=XR$ fixes $XX^\top$ and $G$. On each Gram fiber the conditional law is the uniform left orthogonal orbit law, by rotational invariance and transitivity. The change commutes with the left action and so preserves the law. This also holds with the other columns fixed. See [the eigenstep action](https://arxiv.org/pdf/2110.11295#page=19) and [the real reflection argument](orbit-reflection.md#2-a-reflection-and-its-one-column-gap).

For $k<s$, project $L_s f_k$ further onto degree at least four in one named slot to obtain $h$. Then $\|h\|_2^2\ge\|L_s f_k\|_2^2/k$ by symmetry, since each component has such a slot. Keep the $k-1$ other slots fixed and put
$$
Th=\sum_{i=1}^3(h(x_i)-h(x'_i)).
$$
The three singleton components are $(I-B_1)h$ with $B_1$ the [one-slot operator in (2) there](orbit-reflection.md#2-a-reflection-and-its-one-column-gap). Its multipliers $b_{\ell,n}$ satisfy $1-b_{\ell,n}\ge c>0$ for even $\ell\ge4$. Section 3 gives an independent quantitative check. Write $d,e$ for the common pair kernel and the triple kernel of $Th$. Both norms are at most $2\sqrt3\|h\|_2$ by centering and measure preservation. The component constant on the triple vanishes.

All these maps preserve the outside degrees. Inside the triple they intertwine rotations, so total degree cannot fall. Indeed the degree $\ell$ source is irreducible and contains a vector of plane rotation frequency $\ell$, absent in a target of smaller total degree. Apply this argument to each finite block and pass to $L^2$ by continuity. In particular $d,e$ including the outside arguments lie in $L_s$. Since $f$ is unchanged by the reflection, $\langle f,Th\rangle=0$. Testing the singleton components against $f_k$ gives
$$
3c\|h\|_2^2\le 3\langle h,(I-B_1)h\rangle
= -3\langle L_s f_{k+1},d\rangle-\langle L_s f_{k+2},e\rangle .
\tag{3}
$$
The equality uses commutation of $B_1$ with harmonic projections. Centering in the outside variables selects precisely these label sets. Cauchy–Schwarz and descent prove (2). The bound on a full symmetric group with $k$ active labels is therefore $O_s(p^{-(s-k)/2})$ times the input norm. No inversion on an infinite harmonic series is needed.

## 3. Checking the reflection gap

For the normalized zonal $P_\ell(1)=1$ in dimension $n$, set
$$
D(G)=1+\tfrac23\sum_{i<j}P_\ell(G_{ij})
-\tfrac13\sum_{i,j}P_\ell((GR)_{ij}).
$$
The addition formula identifies this with the sum of $|Tg|^2$ over a real orthonormal basis of degree $\ell$, divided by six times its dimension. Both within-triple Gram matrices equal $G$. Thus $D\ge0$ pointwise and $\mathbb E D=1-b_{\ell,n}$ by the product law.

Take all three off-diagonals in $[a,a(1+\eta)]$ with $a=10^{-6}/\sqrt n$ and $\eta=10^{-6}$. The matrix $(G-I)/a$ differs from the all-ones matrix minus identity by at most $2\eta$ in operator norm. The top eigenvalue is simple. Projecting its eigenvector equation perpendicular to the constant vector bounds the sine of the angle by $2\eta/(3-2\eta)$. Thus $GR$ differs entrywise by less than $10^{-5}$ from the reflection with diagonal $1/3$ and off-diagonal $-2/3$. The reference value of $D$ for even $\ell$ is
$$
1+2P_\ell(0)-P_\ell(1/3)-2P_\ell(2/3).
$$

For $Y$ the first coordinate in dimension $n-1$, the [null-vector integral](orbit-reflection.md#2-a-reflection-and-its-one-column-gap) gives
$$
|P_\ell(t)|\le M_n(|t|,\ell/2),\qquad
M_n(t,k)=\mathbb E(t^2+(1-t^2)Y^2)^k .
$$
This envelope increases with $t\in[0,1]$ and decreases with $k,n$ by the even coordinate moments. For $\ell\ge64$, $1-5M_3(0.7,32)>1/4$. For $n\ge10,\ell\ge4$ the separate bounds give
$$
D\ge 1-2M_{10}(0.01,2)-M_{10}(0.34,2)-2M_{10}(0.67,2)>1/3.
$$
Using $0.7$ for all five terms at degree four would fail even in the limit. For $3\le n\le9$ and even $4\le\ell\le62$, [exact rational recurrence](check_permutation_audit.py) gives a minimum reference value $35/162$ at $(3,6)$. It starts at $1,t$ and uses $(j+n-2)P_{j+1}=(2j+n-2)tP_j-jP_{j-1}$, the normalized Gegenbauer recurrence. Differentiating the integral gives $|P'_\ell|\le3\ell$ on $[-0.7,0.7]$. The perturbation costs at most $5\cdot3\cdot62\cdot10^{-5}$, leaving $D>1/5$.

For clarity, the off-diagonal density in the positive definite region is
$$
\frac{n-2}{2\pi}\frac{(\det G)^{(n-4)/2}}
{\int_{-1}^1(1-t^2)^{(n-3)/2}\,dt}.
$$
Condition on the first two columns, then use the first two orthonormal coordinates of the third, with change of variables of determinant $\sqrt{1-G_{12}^2}$. The denominator is at most $5/\sqrt n$ by the bound 2 for $n\le5$ and Gaussian integration for $n\ge6$. On this cube $\det G\ge1-4\cdot10^{-12}/n$ and its displayed power is at least $1/2$, also for $n=3$. The volume is $10^{-36}n^{-3/2}$. This proves the deliberately conservative $c=10^{-40}$. Only the optional small-dimension certificate uses finite computation. The asymptotic gap follows from the fourth-moment estimate alone.

## 4. Which harmonic blocks survive?

Use symmetric trace-free tensors with Frobenius norm. A degree $\ell$ tensor evaluated on the sphere has squared norm multiplied by
$$
c_\ell=\frac{\ell!}{n(n+2)\cdots(n+2\ell-2)}
$$
by Gaussian pairings and separation of the radius. Evenness and [the invariant dimensions](orbit-proof.md#2-counting-the-dimensions) leave only active degrees at least four. A single active slot is impossible by common rotation invariance.

### A direct contraction estimate

On $k$ fixed labels of total degree $2s$, common orthogonal invariants are spanned by loopless multigraphs with the specified vertex degrees. An edge represents an inner product. Project the product onto the top harmonic in each argument. This is the symmetric trace-free projection of the index pairing tensor, by the [orthogonal invariant theorem](https://arxiv.org/pdf/math-ph/0402073#page=9). Internal pairings vanish.

For fixed degrees these tensors $M_g$ satisfy
$$
\left\|\sum_g a_g M_g\right\|_{\rm F}\asymp_s n^{s/2}\left(\sum_g|a_g|^2\right)^{1/2}
\tag{4}
$$
for large $n$. Use one graph per labeled edge multiplicity pattern. Before projection the squared norm is $n^s$. For the reverse bound assign $s$ distinct indices to the edges in a fixed order. The indices within any vertex are distinct, killing every trace subtraction. The retained entry is at least the reciprocal product of vertex degree factorials by symmetrization. Its equality pattern determines the graph, and there are $(n)_s$ such entries per graph.

The orbit projection of each $M_g$ has bounded norm. In fixed degree each slot has bounded invariant rank. Against a product of unit invariant tensors the graph contracts to a scalar of absolute value at most one. Merge vertices by contracting all their shared indices and use the Frobenius inequality at each merge. With (4) this gives an orbit factor $O_s(n^{-s/2})$. Combining with (2) costs at most $O_s(n^{-s+k/2})$ on the whole group. Blocks on distinct labeled degrees stay orthogonal.

There is an extra $O(n^{-1/2})$ gain if a fourth vertex has two or more neighbors. The unique invariant there is proportional to
$$
F=\sum_{i=1}^{m}w_i^{\otimes4}-\frac{3r}{n+2}\operatorname{sym}(I\otimes I),\qquad
m=n+\delta,\quad r=n/m,\quad \delta\in\{0,1\}.
$$
Here $w_i$ are the projected coordinate axes with Gram entries $\mathbf 1_{i=j}-\delta/m$. In the split into two indices against two, $F$ has bounded operator norm and $L=\|F\|_{\rm F}^2\sim n$, $\operatorname{tr}F^3\sim n$ by [its two eigenvalues](permutation-residual.md#the-triangle-contraction). For one index against three, the squared singular values of $F/\sqrt L$ are all $1/n$ since the one-index Gram matrix commutes with the irreducible group action and has trace one. Alternatively the commutant is scalar by coordinate sign changes and permutations, or by restricting a permutation-invariant matrix to the centered subspace. Thus **every proper split** of this unit tensor has operator norm $O(n^{-1/2})$. Merge first along the edges to one neighbor using this operator norm. This proof includes the double-edge triangle that the crude estimate missed.

### The list and the tail

For $s\le8$ the surviving degree strings after removing $44$ are
$$
66,\quad 444,\quad 446,\quad 4444,\quad 448,\quad 466,\quad 88 .
$$
Pairs have equal degrees and a triple satisfies the triangle inequalities. At $s=9,k=4$ the only possibility is $4446$. Some fourth vertex must split, since otherwise the sixth vertex would receive a multiple of four edges. This makes its cost $O(n^{-15/2})$. At $s=9,k\le3$ or $10\le s\le15$ the crude estimate already suffices since $k\le\lfloor s/2\rfloor$.

Above total degree 30 the operator norm is $O(n^{-8})$ uniformly in the number of labels. A slot of degree at least 32 gives squared contraction $O(n^{-24})$ by the [single-slot product](orbit-proof.md#2-counting-the-dimensions) at $32$, using $b=4$. Otherwise retain just enough slots to reach degree at least 32, at most 60, and replace other projections by identities. This last operation need not leave an invariant tensor on the retained slots alone. Average the retained projection over simultaneous rotations before taking its norm. For each rank-one product with unit factors $v_i$ the averaged projection has norm bounded by
$$
\int \prod_i|\langle v_i,g v_i\rangle|\,dg.
$$
Indeed it is $TT^*$ for synthesis from the rotated unit products, and the Gram kernel of $T^*T$ has this absolute row and column integral. For fixed even $q$ at least the number of factors, each matrix coefficient has $q$-norm $O(n^{-\ell_i/2})$. In the [Haar pairing formula](orbit-proof.md#integration-fact) each inverse Gram entry costs $O(n^{-q\ell_i/2})$ and each tensor contraction is bounded by one as above. Hölder gives squared contraction $O(n^{-16})$ after summing the bounded number of ranks. Sum squares over the original blocks. This avoids dependence on an unbounded total degree.

## 5. Normalizing the outputs

For a pair or triple in the list there is exactly one graph at fixed labels. For each distinct assignment of degrees to an unordered set of labels, take its monomial $\prod_{i<j}C_{ij}^{g_{ij}}$, project onto the indicated product harmonics, then apply $P$. Sum once over all assignments and label sets to get $W_d$. For $4444$ use the same construction with **one** disjoint pairing of four labels and four edges per matched pair. Its output is independent of the chosen pairing since the single-slot invariant is unique. All projected graphs for this degree string land on that same line. The seven $W_d$ are mutually orthogonal.

Let $\alpha_d(f)$ denote the output coefficient on $W_d$. On pairs and triples this is also the scalar on the corresponding graph **before** applying $P$. With $B_d f=\alpha_d(f)W_d$ we obtain

| $d$ | $s,k$ | $\lVert W_d\rVert_2$ | $\lVert B_d\rVert_{2\to2}$ upper bound |
| --- | --- | --- | --- |
| $66$ | $6,2$ | $\asymp n^{-5}$ | $O(n^{-5})$ |
| $444$ | $6,3$ | $\asymp n^{-5}$ | $O(n^{-5})$ |
| $446$ | $7,3$ | $\asymp n^{-6}$ | $O(n^{-6})$ |
| $4444$ | $8,4$ | $\asymp n^{-6}$ | $O(n^{-6})$ |
| $448$ | $8,3$ | $\asymp n^{-13/2}$ | $O(n^{-13/2})$ |
| $466$ | $8,3$ | $\asymp n^{-7}$ | $O(n^{-7})$ |
| $88$ | $8,2$ | $\asymp n^{-7}$ | $O(n^{-7})$ |

The last column follows from Section 4 with the split gain for $444,446,466$. For the third column the spherical factors and number of orthogonal assignments give $n^{-s+k/2}$ times the projected graph's Frobenius norm. For pairs this norm is the square root of the invariant rank, by the identity operator on trace-free tensors. It is one for the disjoint graph. For $444$ it is $|\operatorname{tr}F^3|/L^{3/2}\sim n^{-1/2}$.

Write $\mathcal H_j$ for symmetric trace-free projection, identifying tensors with homogeneous polynomials and $S_j(x)=\sum_i(w_i^\top x)^j$. For $446$ the two normalized fourth vertices share one edge, leaving the sixth tensor
$$
K/L,\qquad K=\mathcal H_6(S_6-\delta S_3^2/m).
$$
Indeed contracting an index against the two copies of $F$ gives $|\nabla F(x)|^2/16$ before projection. All terms from the trace correction contain $|x|^2$ and the remaining cross term uses $w_i^\top w_j$. Dropping $S_3^2/m$ in the centered model generally changes the direction. At $448$ the eighth tensor is $J/L$ with $J=\mathcal H_8(S_4^2)$.

Here $\|K\|_{\rm F}\sim\sqrt n$ and $\|J\|_{\rm F}\sim n/\sqrt{35}$. To check the trace removal, a symmetric tensor $V$ of fixed order loses at most $O(n^{-1/2})\|\operatorname{Tr}V\|_{\rm F}$ in norm of the discarded component. In fact the trace adjoint inserts a symmetrized identity. Tracing that insertion gives a contribution $n/\binom{\ell}{2}$ times the original tensor at order $\ell$, with the other terms positive semidefinite (identity or trace followed by its adjoint). The least singular value of the insertion is thus at least $\sqrt{n/\binom{\ell}{2}}$. For $S_6$, squared norm $\sum_{i,j}(w_i^\top w_j)^6\sim n$ and trace $rS_4$ give loss $O(1)$. The extra cubic product has norm $O(1)$ after division by $m$. For $S_4^2$ the trace has norm $O(n)$ by contracting within one factor or between factors. Its squared norm before trace removal is asymptotic to $n^2/35$. In the symmetrization two of the $\binom84$ choices retain the partition and contribute $\|S_4\|_{\rm F}^4\sim n^2$ each. Every mixed choice contributes $O(n)$ since the corresponding flattening of $S_4$ has bounded operator norm and squared Frobenius norm $O(n)$, and the contraction is the sum of fourth powers of its singular values. The flattening bound follows also by writing it as the product of two synthesis matrices of tensor powers of the $w_i$, with bounded Gram row sums in absolute value.

Finally $466$ has edge multiplicities $2,2,4$. Test it against $F$ and two copies of $V=\mathcal H_6 S_6$ before normalizing these three tensors. Replacing both copies of $V$ by $S_6$ costs $O(\sqrt n)$ by the two-index operator bound for $F$ and the trace loss above. The resulting contraction is
$$
\sum_{i,j}F[w_i,w_i,w_j,w_j](w_i^\top w_j)^4\sim n .
$$
The diagonal factors tend to one and the off-diagonal terms total $O(n^{-2})$ by the operator bound. Division by $\sqrt L\|V\|_{\rm F}^2$ proves the matching order $n^{-1/2}$. The contraction can change sign at small dimension. For $n=3$ the exact values with $V$ before normalization are $-6/605$ and $3/605$ in the signed and centered models respectively.

## 6. One degree-eight slot forces a common coefficient

The issue is whether $448$ and $88$ can vary independently to first order. For **every** spectral test we claim
$$
|\alpha_{448}(f)-6\alpha_{88}(f)|\le C n^{-1/2}\|f\|_2 .
\tag{5}
$$
This is a constraint on input coefficients even though the outputs are orthogonal.

Designate one slot as the pole and project $f_k$ onto degree eight there, retaining all other active degrees. Call this $g_k$. The partners have total degree at least eight, since otherwise the pole would have an internal trace in every invariant pairing. Terms with partner total above eight have norm $O(p^{-9/2})\|f\|_2$ by (2) with $s=9$. For $k=5$ the only minimal pattern is $(8,2,2,2,2)$. Its invariant space is one-dimensional for large $n$. Every index at the pole must attach to a partner and this determines the graph. Let $\lambda(f)$ be its coefficient on one fixed labeling. Symmetry gives the same coefficient for all placements.

First take $f$ in the kernel of $\lambda$. Both $g_5,g_6$ then have norm $O(p^{-9/2})\|f\|_2$. For $k=4,3,2$ repeat (3) **only on a partner**, leaving the pole untouched. Some partner has degree at least four in every summand, so a specified partner captures at least $1/(k-1)$ of the squared norm. The descendants still have the same pole projection, and we may pair them with $g_{k+1},g_{k+2}$. The descent gives the same bound down to $k=2$. By (4) and the spherical factors, a single labeled graph of total degree 16 before $P$ has second norm $\asymp n^{-4}$. It follows that both coefficients in (5) are $O(n^{-1/2})\|f\|_2$ on this kernel.

Write $Z_j=\operatorname{tr}C^j-\mathbb E\operatorname{tr}C^j$. The eighth trace has
$$
\alpha_{88}(Z_8)=2,\qquad \alpha_{448}(Z_8)=12.
$$
Only alternating words survive at the degree-eight pole. The other four positions are filled by a single letter or by two copies each of two letters. The second norms of fixed centered traces are bounded, as checked below. Since both coefficient functionals are bounded on the full spectral space by Section 5, $Z_8$ has distance bounded below from $\ker\lambda$ for large $n$. Indeed the first coefficient on its orthogonal projection onto that kernel is $O(n^{-1/2})$. The kernel has codimension one, so every $f$ can be written as $a Z_8+f_0$ with $f_0$ in the kernel and $|a|+\|f_0\|_2\le C\|f\|_2$. This proves (5). In particular
$$
B_{448}f+B_{88}f
=\alpha_{448}(f)(W_{448}+W_{88}/6)+O_{L^2}(n^{-15/2}\|f\|_2).
\tag{6}
$$
This argument avoids assuming any uniform lower bound on the norm of the conditional expectation of a prescribed unit harmonic.

### Why exact proportionality fails

For $p\ge3$ and sufficiently large $n$ the ninth trace has
$$
\begin{aligned}
\alpha_{88}(Z_9)&=18+18(p-2)/n,\\
\alpha_{448}(Z_9)&=108+108(p-3)/n+540/(n+8).
\end{aligned}
\tag{7}
$$
A single self-loop or one visit to a fresh letter reduces to the alternating eighth walk, in the latter case with factor $1/n$ by isotropy. There are nine possible cyclic positions for the insertion, with the original eight positions read from the insertion, giving the first two terms. A fresh letter between two copies of the same label would leave a loop after removal and contributes zero.

With no loops or external labels, a letter can occur at most four times. This excludes the pair. For the triple write $k$ for the pole and $i,j$ for the partners. When $i$ has the extra visit, the monomial is $C_{ij}C_{ik}^5 C_{jk}^3$. There are 54 words, from nine positions and two orientations for the unique $ij$ edge and three choices for the remaining $j$ among the gaps between consecutive poles away from this edge. Projecting the six $i$ legs onto degree four contracts one pair with factor $1/(n+8)$ per choice. This follows by applying the Laplacian and using $\Delta(|x|^2 H_4)=2(n+8)H_4$ for a harmonic $H_4$. Only the five contractions of a $j$ leg with a $k$ leg keep all eight pole legs. Exchanging $i,j$ doubles the result. Thus the difference in (5) equals $108(5/(n+8)-1/n)$ on $Z_9$. This order $1/n$ example does not settle sharpness of the uniform coefficient bound.

## 7. Lower bounds against arbitrary output spaces

Let $S=Z_2/2=\sum_{i<j}(C_{ij}^2-1/n)$. Use the six tests
$$
Z_6,\quad S^3,\quad Z_7,\quad S^4,\quad Z_8,\quad Z_3 Z_5 .
$$
Each has bounded fourth norm. Indeed the squared spherical gradient of $\operatorname{tr}A^j$ is at most $4j^2\operatorname{tr}A^{2j-1}$ by projecting the ambient gradients. The [net estimate](permutation-residual.md#4-a-sixth-trace-witness) bounds all fixed moments of $\|A\|$ since $p\asymp n$. Tensorized sphere Poincaré with constant $1/(n-1)$ bounds the variance. [Fixed-degree hypercontractivity](orbit-cdf.md#1-uniform-expansion), iterated on powers, gives all fixed moments. Hölder handles products.

In columns $66,444,446,4444,448,466$ the matrix of coefficients is
$$
\begin{pmatrix}
2&24&0&0&0&0\\
1&6&0&0&0&0\\
*&*&28&0&0&0\\
*&*&*&18+O(n^{-1})&6&12\\
*&*&*&O(n^{-1/2})&12&56\\
*&*&*&O(n^{-1/2})&0&60
\end{pmatrix}.
\tag{8}
$$
All stars are bounded by Section 5. The upper left two-by-two block agrees with [the original two witnesses](permutation-residual.md#why-the-triple-cannot-be-absorbed-into-the-pair). The other diagonal entries and final square use only top degrees. Centering and self-loops drop degree. For a trace, read a cyclic word with a distinguished starting position. At length seven the letter with three appearances leaves three gaps of positive lengths summing to four. Choose the unique adjacent pair of other letters in seven positions and two orientations. The remaining two singleton gaps can be filled in two orders, giving 28. Hence $H Z_7=28 W_{446}$ exactly.

At length eight the pattern with visits $(2,3,3)$ has 56 loopless words. Fix the two occurrences of the least frequent letter, with cyclic distance $2,3,4$ on the shorter arc. There are $8,8,4$ such position sets. The intervening strings must alternate the two other letters. Two odd string lengths require opposite majorities and give two choices, two even lengths give four choices. This yields $8\cdot2+8\cdot4+4\cdot2$. For the product of lengths three and five, the triangle uses all three letters in six orders and the remaining singleton in the five-cycle has five positions with two alternating completions. No letter can occur four times across these two cycles.

For $S^4$ the two triple patterns give multinomial counts $6,12$ for edge multiplicities $(2,2)$ and $(1,1,2)$ before squaring each inner product. On four vertices the disjoint double edges give $3\binom42=18$ and the cycles give $72\operatorname{tr}(F^4)/L^2=O(1/n)$. The single walk of length eight is connected. The two walks of lengths three and five cannot partition four letters into disjoint components since each loopless odd walk needs at least three. In either case the split estimate gives the small entries in the fourth column. This verifies (8). Trying to use $Z_4^2$ to separate $88$ from $448$ instead gives $4,24$, the same ratio as for $Z_8$.

Each leading square of (8) is uniformly invertible for large $n$ by the bounded entries and its determinant limit. Given any space of dimension at most $j<6$, take a unit vector in the first $j+1$ normalized output axes perpendicular to that space. At least one of the first $j+1$ tests pairs with this vector through $B$ by at least a constant times the smallest of the corresponding axis norms. To pass to thresholds, clip **all six tests** at a fixed large $K$ before applying this matrix argument. The change in each coefficient is $O(1/K)$ by the fourth moments and the bounded functionals. This preserves uniform invertibility even across the different scales. An estimate on the total output alone would lose the smaller orders. Use $\operatorname{clip}_K(Y)=K-\int_{-K}^K 1_{\{Y\le x\}}\,dx$ and the fact that $B$ kills constants. This proves the claimed lower bounds.

## 8. Uniformity over thresholds

Sections 4–6 give the operator upper bounds by summing the finitely many groups and the tail. For the combined line, the orthogonal projection error is bounded by the error of (6). Every displayed space lies in degree at most 16. Thus its orthogonal projection leaves the high tail unchanged.

Apply [uniform tie randomization](orbit-cdf.md#1-uniform-expansion) and integrate out the mark to obtain nested spectral functions $g_t$ with mean $t$ and $\|g_t-g_u\|_2\le|t-u|^{1/2}$. If the row's upper bound is $\epsilon_n$, the residual through degree 30 has increments of fourth norm at most $C\epsilon_n |t-u|^{1/2}$ by hypercontractivity. The largest adjacent dyadic increment at level $l$ has fourth norm $O(\epsilon_n 2^{-l/4})$ by summing fourth powers. The coefficients are continuous and finite in number. Summing levels proves the bound for this part. The entire centered low-degree part of $P g_t$ has within-cell oscillation of fourth norm $O(2^{-M/4})$ on the level-$M$ grid by the same calculation using only contraction.

Above degree 30, summing second moments bounds the largest increment at each level in second norm by $O(n^{-8})$. On the grid this costs $O(M n^{-8})$. Bracket the monotone $P g_t$ between grid endpoints and subtract the mean and entire centered low-degree part. The cost between endpoints is at most $2^{-M}$ plus the preceding oscillation. Taking $M=\lceil36\log_2 n\rceil$ gives $o(n^{-15/2})$. Return to the original thresholds first on the rationals and then by right continuity. This proves (1).

For $H$, the clipping argument on $Z_7$ alone gives a threshold with second norm $\gtrsim n^{-6}$ on $446$. The low-degree part through 30 therefore has first norm of the same order by fourth-moment interpolation. The remaining tail has smaller first norm. This proves the expected supremum lower bound.

## 9. Evidence and limits

[The standard-library checks](check_permutation_audit.py) evaluate the reflection bounds, enumerate walks and edge products including the ninth-trace discrepancy, and test the tensor calculations in both coordinate models. They use the intrinsic Laplacian on power sums and Gaussian integration by repeated differentiation. In particular they recover $K$ from $\Delta(F^2)/32$ and test the $466$ contraction by squaring second directional derivatives. A second calculation generates the full three-column traces from the characteristic polynomial of $C-I$. It integrates them against $\prod_i(z_i^\top u_i)^{\ell_i}$ by spherical pairings for complex vectors satisfying $z_i^\top z_j=1-\mathbf1_{i=j}$. Such vectors exist in dimension at least three by complex symmetric factorization. Each factor is harmonic and each graph edge contributes one, so division by $\prod_i c_{\ell_i}$ reads off the coefficient on the unique graph. These 64 rational checks include both terms of (7) for $p=3$, where only the pair has an external label. The checks are finite.

The asymptotic proof is by hand and has not been formalized in Lean.

[Dobriban](https://arxiv.org/abs/1710.00479) studies selection by parallel analysis. [Hu, Wang, Zhang and Zhou](https://arxiv.org/pdf/2301.11718#page=4) treat edge universality in a finite-population model. [FlipPA’s permutation routine](https://github.com/dahong67/FlipPA.jl/blob/148ed86e06fd2eab4e129f0a98364b93d7015b31/src/FlipPA.jl#L125-L131) compares singular values across finitely many column shuffles. The present question asks for a common linear space approximating the random exhaustive reference over arbitrary spectral thresholds at comparable dimensions. The inputs have direct precedents in [Klartag's single-sphere projection, Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8), [Dunkl's signed permutation harmonics](https://arxiv.org/abs/math/0207122), [Needham and Shonkwiler's frame action](https://arxiv.org/pdf/2110.11295#page=19) and [Johnson’s subset argument around Proposition 5.2](https://arxiv.org/pdf/1905.11913#page=14). Searches under conditional permutation expansions, spectral approximation widths and higher-order maximal correlation did not settle priority. Recheck the constrained descent in Section 6 and the uniformity of (8) independently. The [follow-up](matrix-binomial.md) addresses the six-dimensional error. The finite-size usefulness of the expansion remains open.
