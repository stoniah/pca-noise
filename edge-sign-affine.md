# Best translation and best affine fit for the sign-flip correlation edge

**Candidate hand proof · 31 December 2026**

[Two shifts](edge-triangle.md) · [Density comparison](edge-sign-profile.md) · [Calculator](edge_signs.py) · [Exact tests](check_sign_affine.py) · [Numerical audit](sign_affine_test.py)

**Later audit.** The [next random term](edge-sign-audit.md) has a proposed sharp order $n^{-11/6}$ using exact linear coefficients and finite Wishart curvature. For the explicit affine argument after a deterministic correction the upper bound still loses an arbitrarily small power. A [different signed derivative proof](edge-moving-score.md) compares directly to the finite Gaussian slope.

The third correction changes the **scale** of the edge. Once that scale is fitted, the next discrepancy is deterministic to first order. Its coefficient is forced by the fact that averaging the conditional CDF must recover the original distribution. Even an affine fit chosen after observing the entire conditional CDF cannot remove this discrepancy, since the limiting law is non-Gaussian.

## 1. Statement

Use independent uniform unit columns in $\mathbb R^n$, $g=p/n\to\gamma\in(0,\infty)$. Set
$$
C=U^\top U,\quad b=(1+\sqrt g)^2,\quad h=b^{2/3}g^{-1/6}n^{-2/3},
\qquad X=(\lambda_{\max}(C)-b)/h.
$$
Write $F$ for the **exact fresh** CDF of $X$, $P$ for exhaustive independent entrywise sign averaging, $F^*(x)=P1_{\{X\le x\}}$, and $f$ for the real Tracy–Widom density. All shifts below are in standardized units. Take $S,T,v_T,D,E$ exactly as in [the triangle formulas (1)](edge-triangle.md#1-statement). In particular
$$
\begin{gathered}
N=\binom p2,\quad c=\sqrt{\frac{n+2}{2(n-1)}},\quad
\alpha=\frac c{h\sqrt N},\quad m=2b\sqrt g,\quad \ell=2b-1-g,\\
D=\alpha m PS,\qquad E=\frac{6bg}{nhv_T}PT,\qquad
v=\mathbb E D^2=\frac{m^2}{h^2(n-1)N},\\
d=D+E,\qquad H=\frac{h\ell}{m}D,\qquad a=\max(1/2,1-H).
\end{gathered}
$$
Explicitly, $B_i=u_i u_i^\top-I/n$ for column $u_i$,
$$
S=\frac{cn}{\sqrt N}\sum_{i<j}\operatorname{tr}(B_i B_j),\qquad
T=6\sum_{i<j<k}\operatorname{tr}(B_i B_j B_k),\qquad v_T=\mathbb E T^2.
$$
The linked formula gives $v_T$ in closed form. Replacing each $B_i$ by its diagonal in these sums gives $PS,PT$. This uses the independence of the column actions and the absence of repeated labels.

In second norm $D,E,H$ have orders $n^{-5/6},n^{-4/3},n^{-3/2}$. The normalized scores have bounded moments of each fixed order. Here $\alpha$ includes $c/\sqrt N$, as in the triangle calculation. Write $\|R\|_*=\|\sup_x |R(x)|\|_{L^2}$ over the input matrix.

**Claim.** With the actual aspect ratio in the coefficients,
$$
\left\|F^*(x)-F(ax-d)+\tfrac12 v f'(x)\right\|_*=o(v).
\tag{1}
$$
For each realized CDF define the best errors
$$
R_T=\inf_{t\in\mathbb R}\|F^*-F(\cdot-t)\|_\infty,\qquad
R_A=\inf_{s>0,\,t\in\mathbb R}\|F^*-F(s\,\cdot-t)\|_\infty .
$$
Then
$$
\begin{aligned}
R_T &= |H|\min_z\|(x-z)f(x)\|_\infty+o_{L^2}(n^{-3/2}),\\
R_A &= \tfrac12 v\min_{u,r}\|f'(x)-(u+rx)f(x)\|_\infty+o_{L^2}(v).
\end{aligned}
\tag{2}
$$
Both minima are strictly positive. In particular the sharp orders in root mean square are $n^{-3/2}$ and $n^{-5/3}$. They also hold in mean by the [pair CLT](orbit-cdf.md#signs) and moment bounds.

[The calculator](edge_signs.py) returns $(a,d)$ via `correlation_affine`. These formulas use unit columns, with no sample centering before randomization in the original coordinates. The [common trace normalization](fixed-affine.md) retains random relative column lengths. Its scale argument suggests the one here, but the joint spherical harmonics and their coefficients differ. The [shifted Tracy–Widom profile](edge-sign-profile.md) approximates a *density* by a limiting one. We keep the finite law inside the affine change. These results do not settle the sharp error for that density substitution.

## 2. A short proof for the high degrees

Here is a separate check on the [pairing proof for signs](orbit-proof.md#4-extra-decay-above-a-fixed-total-degree). For $k$ fixed doubled slots in the space of traceless symmetric matrices, let $D_O$ keep the diagonal in one Haar basis $O$. We claim
$$
\|\mathbb E_O D_O^{\otimes k}\|_{\rm op}\le C_k n^{-\lceil k/2\rceil}.
\tag{3}
$$
Use a unit tensor and sum squared contractions against $k$ pairs of identical basis vectors. Fix the equality pattern of their labels, with $r$ distinct axes, $s$ of which occur only once among the $k$ pairs. There are at most $n^r$ assignments. Integrate over the distinct vectors one at a time, conditioning only on the other remaining axes. The conditional vector is uniform in a subspace of codimension at most $k-1$.

* For a singleton the cost in squared norm is $O_k(n^{-2})$. Indeed for the subspace projector $L$ of rank $q$ and traceless matrix $B$, the conditional fourth moment has numerator $2\|LBL\|_F^2+(\operatorname{tr} LB)^2$ over $q(q+2)$. The trace is $-\operatorname{tr}((I-L)B)$, bounded by $\sqrt{k}\|B\|_F$.
* For multiplicity $j\ge2$ the cost is $O_k(n^{-j})$. In a subspace basis use the sphere moment on $4j$ indices, with denominator $q(q+2)\cdots(q+4j-2)$. If a pairing has $t$ pairs internal to the first tensor it has $t$ internal to the second. Each internal contraction costs at most $\sqrt q$, so the numerator costs at most a constant times $q^j$ times the squared norm. Orthogonal restriction cannot increase that norm.

These inequalities apply componentwise to any uncontracted slots. After each bound the integrated axes have disappeared and the remaining frame has its Haar marginal. The total is $O_k(n^{r-k-s})$ per pattern, which proves (3) since $2r-s\le k$. This avoids inverting a Haar moment matrix.

On a common-rotation invariant harmonic block of total degree $2j$ the sign projection has **norm** at most $C_k n^{-\lceil k/2\rceil/2}$ whenever $j\ge k$. For fixed degrees below $2k$, select just enough nonconstant columns to reach $2k$ indices. Use the symmetric trace-free tensor realization with the Frobenius norm. Each harmonic space has sphere norm proportional to this norm by irreducibility, so projection ratios agree. In each tensor, even multiplicity of every coordinate is covered by the finitely many ways to pair its indices. For each such choice bound the squared sum of the retained entries by imposing only $k$ doubled slots. Each slot is traceless and symmetric. Average the common basis, keeping any spectator slots as parameters, and apply (3). For a degree at least $2k$ use [the single-column dimension fraction](orbit-proof.md#2-counting-the-dimensions), $O_k(n^{-k})$ in squared norm. Odd degrees vanish.

Thus above degree twelve take $k=7$. Orthogonality in the labeled blocks gives $O(n^{-2})$ in operator norm there. To see the cost for a whole CDF, use [probability-scale bracketing](orbit-cdf.md#1-uniform-expansion) at $L=\lceil16\log_2 n\rceil$ dyadic levels. At each level the sum of squared second norms of high-degree increments is $O(n^{-4})$. The centered finite part through degree twelve has fourth-norm increments $O(|t-u|^{1/2})$ by the Gaussian lift, hence maximal within-cell oscillation $O(2^{-L/4})$ in fourth norm. Bracket the original monotone conditional CDF by its endpoints and subtract this finite part and the mean. This gives a tail of $O(n^{-2}\log n)$ in $\|\cdot\|_*$.

## 3. Which finite blocks survive?

Write $A_B(x)=\mathbb E[B1_{\{X\le x\}}]$. Among symmetric invariant unit sums on $k$ active labels with total degree $2j$ for $j=4,5,6$, we use the bound
$$
\sup_x|A_B(x)|\lesssim n^{-1/3-(j-k)/2}.
\tag{4}
$$
Here and below the labels in each kernel are centered separately. This is [the trace estimate (1)](trace-generator.md#1-statement), since $|\langle B,\operatorname{tr}C^j\rangle|=O(n^{-(j-k)/2})$ by [reflection](orbit-reflection.md#1-degree-and-number-of-columns) and bounded centered trace variance. Only the upper bound is needed. Equivalently, [the projection formula (7)](trace-generator.md#3-checking-the-projection-by-counting-cycles) gives an $O(n^{-(j-k+1)/2})$ remainder and finitely many trace products with coefficients $O(n^{-(j-k)/2})$, each with CDF pairing $O(n^{-1/3})$. The interval input for that CDF argument can be obtained from the smooth approximation in Section 5 below. It uses no estimate from (4) or (5) here. Indeed the only required small widths there are fixed multiples of $1/(nh)$, much larger than $w$ below. The number of invariant directions for each fixed $j$ is bounded independently of $p,n$ by pairing indices and summing label permutations.

Combine (4) with (3), taking the number of doubled slots equal to $j$. For $j=5,6$ the exponent is at least $1/3+3/2=11/6$. For $j=4,k\le3$ it is at least $1/3+1/2+1=11/6$. Since each term is a deterministic function of $x$ times a single projected score, these are bounds in $\|\cdot\|_*$. Using just the reflection bound for $4,2,2$ would have left an error as large as the proposed scale effect.

For $j=k=4$ the two directions are the symmetrized four-cycle and the disjoint pair. Use $B_i=u_i u_i^\top-I/n$, $K_{ij}=cn\,\operatorname{tr}(B_i B_j)$, so $S=N^{-1/2}\sum_{i<j} K_{ij}$. Write
$$
R=N^{-1}\sum_{e,e':\,e\cap e'=\varnothing} K_e K_{e'}
$$
over **ordered** pairs of unordered edges. Its squared norm is $2+O(n^{-1})$. Indeed $K_{ij}$ is the inner product of independent isotropic vectors in dimension $d_0=(n-1)(n+2)/2$, divided by $\sqrt{d_0}$. Two different matchings of four vertices have pairing $1/d_0$, whereas identical matchings have pairing one. Thus $\|R\|_2^2=4\binom p4(3+6/d_0)/N^2$.

By [the four-slot Gram calculation](orbit-sharp.md#4-checking-the-four-slot-inequality), the unit four-cycle has projected norm $O(n^{-3/2})$, and inner product $O(n^{-1})$ with $R/\|R\|_2$. The disjoint direction costs $O(n^{-1})$ under projection. Inverting the two by two Gram matrix and using (4) therefore leaves just $\frac12 A_R(x) PR$ up to $o(n^{-5/3})$ in $\|\cdot\|_*$. Below degree eight only the pair and triangle survive, as in [the invariant list](edge-triangle.md#3-which-harmonics-can-contribute). We have proved
$$
F^*-F=A_S PS+A_T PT/v_T+\tfrac12 A_R PR+o_*(n^{-5/3}),
\tag{5}
$$
where $o_*(a_n)$ means a remainder whose norm in Section 1 is $o(a_n)$.

## 4. Squaring before or after projection

We need two different estimates,
$$
\sup_x|A_R(x)-A_{S^2-1}(x)|=O(n^{-1}),\qquad
\|PR-[(PS)^2-\mathbb E(PS)^2]\|_2=O(n^{-3/2}).
\tag{6}
$$
In general $P(S^2)\ne(PS)^2$.

**Before projection.** Squaring $S$ gives repeated edges, pairs sharing one vertex, and $R$. After subtracting one the repeated edges give $N^{-1}\sum_e(K_e^2-1)$ of second norm $O(n^{-1})$ by separate centering (rotation invariance) and bounded fourth moments. For the shared vertex $i$ use $q_{ij}=\operatorname{tr}(B_i B_j)$ and the exact decomposition
$$
q_{ij}q_{ik}=\frac{2q_{jk}}{n(n+2)}
+\frac4{n+4}\operatorname{tr}(B_i B_j B_k)+L_{ijk}.
$$
The terms are the constant, quadratic and quartic projections in $i$. Testing against $u_i^\top B u_i$ for traceless symmetric $B$ gives the quadratic coefficient by the sixth sphere moment. Equivalently use [the cosine check](check_edge_triangle.py). The common prefactor $(cn)^2/N$ stays bounded. The first term summed over ordered triples has norm $O(n^{-1})$ by the pair variance. The second does too by the triangle variance. Each $L_{ijk}$ has norm $O(n^{-2})$ by fourth moments of $q$ and contraction. Their sum has norm $O(n^{-1/2})$ by centering in all three labels and bounded multiplicity per triple. It has degrees $4,2,2$, so [reflection](orbit-reflection.md#1-degree-and-number-of-columns) gains another $n^{-1/2}$ against the spectral indicator. Taking the unprojected second norm here would be too expensive.

**After projection.** Put $\xi=2/(n+2)$ and $Z=PS/\sqrt{\xi}$. The kernel of $Z$ is
$$
Y_{ij}=\frac{x_i^\top x_j}{\sqrt{d_1}},\quad d_1=n-1,\qquad
x_i=\sqrt{n(n+2)/2}\,\operatorname{diag} B_i
$$
with the diagonal taken as a vector. The vectors $x_i$ are isotropic on the zero-sum subspace, hence $\mathbb E Y_{ij}^2=1$ and the fourth moment is bounded by the polynomial lift. Let $R_Y$ use these kernels instead in the disjoint sum. Independence of the sign actions on distinct labels gives $PR=\xi R_Y$ exactly.

In $Z^2-1-R_Y$, the centered repeated-edge average has variance $O(1/p)$ since only overlapping pairs can have nonzero covariance. Given $x_j,x_k$, the mean of $Y_{ij}Y_{ik}$ is $Y_{jk}/\sqrt{d_1}$. Summing these means with factor $1/N$ gives $2(p-2)Z/\sqrt{N d_1}$, of norm $O(n^{-1/2})$. The residual is centered separately, with bounded second norm per triple. After summation and division by $N$ its norm is $O(p^{3/2}/N)$. This proves (6).

**An independent variance check.** Write $r_2=\mathbb E\|x_i\|^4/d_1^2$, $s_3=\mathbb E Y_{ij}^3/\sqrt{d_1}$ and $s_4=\mathbb E Y_{ij}^4$. Sorting the four-edge words in $\mathbb E Z^4$ by graph gives
$$
N^2\mathbb E Z^4=N s_4+18\binom p3 r_2+36\binom p3s_3+
\binom p4(18+72/d_1).
$$
A degree-one vertex kills the word. With three vertices there are two doubled edges or a triangle with one doubled edge. With four there are two disjoint doubled edges or a four-cycle. The squared norm of $Z^2-1-R_Y$ is $\mathbb E Z^4-1-\mathbb E R_Y^2$ by centering, with the disjoint norm from Section 3 using $d_1$. Since $r_2=1+6n^2/[(n-1)(n+4)(n+6)]$ by squared-coordinate Dirichlet moments and $s_3=o(1)$,
$$
n\,\mathbb E (Z^2-1-R_Y)^2\ \longrightarrow\ 8+8/\gamma .
$$
Thus the overlap error discarded after projection has a nonzero leading variance at its own scale.

## 5. Local signed masses and the finite slope

This step separates the needed regularity from the stronger [global density rate](edge-sign-profile.md#1-statement). Fix a nonnegative smooth probability kernel supported on $[-1,1]$ and strictly positive on $[-1/2,1/2]$ and rescale it to width $w=n^{-4}$ as $K_w$. Use
$$
q(x)=\mathbb E K_w(x-X),\quad G(x)=\mathbb E[M K_w(x-X)],\qquad
M=\lambda^2-\sum_i (C^2)_{ii} z_i^2 ,
$$
where $\lambda=\lambda_{\max}(C)$ and $z=U^\top v_1$ for a top unit eigenvector of $UU^\top$. The [weighted identity (4)](edge-pairs.md#2-a-continuous-weighted-density) gives, with convolution in the threshold,
$$
K_w*A_S=-\alpha G,\qquad
\mathbb E[S K_w(x-X)]=-\alpha G'(x).
\tag{7}
$$
The inputs below are the [edge tails](edge-balls.md#1-statement) transferred to $X$ by the Gaussian coupling, [diagonal compression (16)](edge-sign-profile.md#5-from-a-deterministic-density-to-a-conditional-cdf), [finite change of variables (1)](edge-averaging.md#1-models-and-smoothing-claim) and the [Gaussian singular-value argument](edge-transport.md#5-derivative-on-the-broader-scale). Here is a derivation avoiding the localization proof of a continuous correlation density and the adjustable precision estimates for it.

**Why the narrow density is bounded.** Use the finite averaging lemma with weight one. Its narrow kernel can be any fixed continuous compactly supported probability kernel scaled to $w$. It changes $q$ by $O(n^{-2/5})$ to use the lemma's broad signed kernel $K_\delta$ at $\delta=n^{-1/32}$. Replacing $X$ there by the coupled standardized Gaussian top root $Y$ costs $O(n^{-1/3+14/10000}\delta^{-2})$ by the coupling and the kernel derivative. This comparison uses only the first claim of the lemma. Its coupling uses the averaged resolvent bound [Bloemendal et al., (2.13)](https://arxiv.org/pdf/1308.5729#page=6) near the upper edge. On compact sets the density of $Y$ is bounded and converges uniformly to $f$ by log-concavity in **singular values** and the smooth change to squared units. It is bounded by $C\exp(-c_0 |x|^{3/2})$ in the tails through $3\log n$ by the same Gaussian argument. The [right tail lower bound, Theorem 1.3(ii)](https://arxiv.org/pdf/2405.12215#page=5), used there to control the derivative, covers every fixed multiple of the logarithmic window for $\beta=1$ and comparable dimensions, including the square case. Hence $q$ is bounded and $(1+|x|)(q-f)$ tends uniformly to zero through $2\log n$. Here the comparison errors times $\log n$ vanish, and the broad kernel has bounded integral of the absolute value. Farther away use superpolynomial tail probability, polynomial kernel height and the polynomial range of $X$.

Positivity on the inner half of the narrow kernel now gives $\sup_x\Pr(|X-x|\le w/2)=O(w)$. In particular
$$
\|F-K_w*F\|_\infty=O(w),\qquad (K_w*F)'=q .
$$
This suffices both for the trace argument and for recovering $F$ later. No smoothing of the conditional law is needed.

**Keeping one more term in the weight.** On $|X|\le 2\log n$ outside sets of arbitrarily small inverse-power probability, for any fixed sufficiently small $\epsilon>0$,
$$
M=m+h\ell X+O_\epsilon(n^{-1+\epsilon}).
\tag{8}
$$
Indeed, the compression calculation bounds the weighted diagonal
$\sum_i[(C^2)_{ii}-1-(p-1)/n]z_i^2$ by $O_\epsilon(n^{-1+\epsilon})$. To track the normalization, let $W=V\Lambda V^\top$ be the coupled Gaussian Wishart matrix, $D_0$ its diagonal matrix and $\omega=z/\sqrt\lambda$. In that calculation $\omega=D_0^{1/2}Vr$ with $\|r\|_1\le n^{O(\theta)}$ from [the block inverse estimate](edge-averaging.md#3-speed-along-a-straight-path). The diagonal deviation matrix has norm $O(n^{-1/2+O(\theta)})$ and its entries in the $V$ basis are $O(n^{-1+O(\theta)})$ by (16) after undoing the $\sqrt n$ factor. Removing both $D_0^{1/2}$ factors costs only $O(n^{-1+O(\theta)})$ by operator norms. The remaining quadratic form uses $\|r\|_1^2$ times the maximum entry. Take $\theta$ sufficiently small. Expanding $\lambda(\lambda-1-g)$ at $b$ gives (8) since $h^2\log^2 n=o(n^{-1})$. Replacing $\lambda$ by $b$ immediately would erase the scale term.

As $q$ is bounded, (8) and the polynomial range on the exceptional set give
$$
G(x)=(m+h\ell x)q(x)+O_\epsilon(n^{-1+\epsilon}) .
\tag{9}
$$
The estimate is uniform, with negligible errors beyond $2\log n$ by the tail bound and the polynomial kernel height. In addition
$$
\|G'/m-f'\|_\infty\to0,\qquad
\|(1+|x|)(q-f)\|_\infty\to0.
\tag{10}
$$
The second assertion was proved above. For the first apply the finite averaging lemma to $S$, a bounded multiple of the centered second trace. It changes the last expectation of (7) by $O(n^{-2/5})=o(\alpha)$ on replacing $K_w$ by the broad signed kernel $K_\delta$ of that lemma, $\delta=n^{-1/32}$. Use (7) again at the broad width. Replacing $M$ by $m$ costs $O(h\log n\,\delta^{-2})=o(1)$ in the derivative. The coupled Gaussian top root in edge units can replace $X$ at cost $O(n^{-1/3+14/10000}\delta^{-3})=o(1)$ by [the same coupling](edge-averaging.md#3-speed-along-a-straight-path). Now use [the Gaussian derivative estimate](edge-transport.md#5-derivative-on-the-broader-scale), which applies also at square shape. This proves the first assertion without differentiating an approximate density.

**The disjoint coefficient.** Put $\Gamma=|\nabla S|^2/(4n)$. Its mean is one, and $\|\Gamma-1\|_1=O(n^{-1})$. In fact it is a bounded multiple of $(\operatorname{tr} C^3-\sum_i (C^2)_{ii}^2)/n$ by [the gradient formula](edge-triangle.md#5-the-repeated-pair-and-local-moments). The centered numerator has bounded first norm by the trace variances and expansion of each diagonal around its mean. The sum of squared deviations has bounded expectation. By [the sphere identity (13)](edge-triangle.md#5-the-repeated-pair-and-local-moments),
$$
K_w*A_{S^2-\Gamma}=-\alpha\mathbb E[S M K_w(x-X)]
=\alpha^2 m G'(x)+o(\alpha^2).
$$
Indeed $|S|\le n^\epsilon$ with high probability by fixed-degree moments, so replacing $M$ by $m$ before multiplying by $\alpha$ costs $O(n^\epsilon h\log n)$ using the bounded $q$. The sign then follows from (7). For any of the CDF pairings with bounded second moment of the score, removing convolution costs $O(\sqrt w)$ by Cauchy–Schwarz. Thus (6) and (10) imply
$$
A_R=\alpha^2m^2 f'+o(\alpha^2).
\tag{11}
$$
The correction in (5) is consequently $\frac12(D^2-v)f'+o_*(v)$.

For the triangle the [cubic identity (8)](edge-triangle.md#3-which-harmonics-can-contribute) gives $\partial T=36bg+O_\epsilon(n^{-1/2+\epsilon})$ with high probability, by the cubic diagonal bound. The eigenvalue of $-\Delta$ is $6n$. Smoothing its signed identity at $w$, as for $S$, gives
$$
A_T=-\frac{6bg}{nh}q+O_\epsilon(n^{-5/6+\epsilon}).
$$
Here $\|PT\|_2=O(n^{-1})$. Combining (5), (7), (9) and (11) gives
$$
F^*(x)-F(x)=-(d+Hx)q(x)+\tfrac12(D^2-v)f'(x)+o_*(v).
\tag{12}
$$
For example the error in (9) costs $O_\epsilon(n^{-5/6-1+\epsilon})$. This is where compression beyond a maximum diagonal bound is essential.

## 6. Passing to the CDF and optimizing the fit

It would be unsafe to differentiate a uniform error of size $n^{-2/3+\epsilon}$. Instead (9) approximates $q$ by the smooth quotient $G(x)/(m+h\ell x)$ to $O_\epsilon(n^{-1+\epsilon})$ on $|x|\le4\log n$. The derivative of the quotient converges uniformly there to $f'$ by (10), boundedness and $h\log n\to0$. For $|x|\le3\log n$, $|t|\le1$,
$$
F(x-t)-F(x)=-tq(x)+\tfrac12 t^2 f'(x)
+O_\epsilon(w+n^{-1+\epsilon}|t|)+
O\big(t^2[\eta_n+\omega_{f'}(|t|)]\big)
\tag{13}
$$
where $\eta_n\to0$ and $\omega_{f'}$ is a uniform modulus of continuity. Indeed convolve $F$ at width $w$ at both ends at a cost $O(w)$ by the interval bound, then integrate the quotient. In particular no derivative of the error in (9) is taken.

Set $t=d+Hx$. Except on events of probability smaller than any fixed inverse power, clipping is inactive and $\sup_{|x|\le3\log n}|t|\le n^{-3/4}$. The second norm of $\sup_{|x|\le3\log n}|d+Hx|$ is $O(n^{-5/6})$, and the same holds for any fixed higher moment norm. Consequently the last two errors in (13) cost $o(v)$ in $\|\cdot\|_*$, and replacing $t^2$ by $D^2$ costs $O(n^{-5/6}(n^{-4/3}+n^{-3/2}\log n))=o(v)$. The exceptional events cost less than any inverse power by the moment bounds and bounded CDFs. Outside the window, the affine arguments stay on the same side beyond $2\log n$ on the good event, so the two fresh CDFs differ negligibly. Terms involving $q$ there are negligible by the finite support, polynomial kernel bound and tails, and $\sup_{|x|>3\log n}|f'(x)|\to0$. Subtract (13) from (12). The random quadratic term cancels, proving (1).

**Independent sign check.** For any fixed bounded smooth test $\psi$ with three bounded derivatives, use a fresh $X'$ independent of the shifts. Since $F^*$ averages back to $F$, the mean test discrepancy against $F(a x-d)$ is exactly $\mathbb E[\psi(X')-\psi((X'+d)/a)]$. Expanding in $d,H$ gives
$$
-\tfrac12 v\,\mathbb E\psi''(X')+o(v).
$$
The linear terms vanish by centering, the mixed cost is $O(\|d\|_2\|H\|_2)$, and the cubic remainder is negligible by moments and $a\ge1/2$. This gives the sign and factor of the deterministic term independently of disjoint-pair counting, by integration against $-\psi'$. Take compactly supported tests when integrating the CDF expansion. This check is sensitive only to the mean.

**Optimization.** Equations (12) and (13) at $t=d$ give
$$
F^*(x)-F(x-d)=-Hx f(x)+o_*(n^{-3/2})
$$
by (10). For translations the baseline is $(1,d)$ and the error scale is $e=n^{-3/2}$. For affine fits take $(a,d)$ and $e=v$. In each case the baseline loss divided by $e$ has uniformly integrable squares by the preceding expansions. With probability tending to one every competitor doing at least as well differs in its coefficients by at most a constant times that baseline loss plus $O(w)$. Indeed compare the two fresh CDFs at $x=0,1$. Both baseline arguments tend to $0,1$ respectively and $q$ stays bounded below on fixed neighborhoods of these points. Monotonicity first traps the competing arguments there. Replacing the two CDF values by their narrow convolutions bounds the argument differences by a constant times the loss plus $O(w)=o(e)$. This argument allows competitors within $e^2$ of the infimum, adding $O(e^2)$ to the parameter bound.

Uniformly for bounded $u,r$ the change of baseline argument by $e(u+rx)$ changes its CDF by
$e(u+rx)f(x)+o_{\mathbb P}(e)$ in supremum norm. To check this, integrate $q$ at cost $O(w)$ as in (13). On compact sets use uniform convergence, and on the rest of the logarithmic window use (10) since the arguments are comparable to $x$ for large $|x|$. Beyond the window use the tails again. Truncating the normalized parameter differences to large bounded sets therefore permits optimization in probability.

The two limiting problems are distances to the spans of $f$ and $\{f,xf\}$. The suprema and infima are measurable by rational approximation and right continuity, using continuity and finite limits of $F$ for parameter approximation at positive slopes. Both minima exist by coercivity on finite-dimensional spaces. The first is positive since $f$ is positive on the line. In the second, equality to zero would make $(\log f)'$ affine, forcing a Gaussian by integrability. This contradicts the [Tracy–Widom right tail](https://arxiv.org/abs/1102.4818). A minimizing $z$ specifies translation $d+Hz$. Minimizing $u,r$ specify the adjusted argument $ax-d-v(u+rx)/2$, whose slope stays positive for large $n$. These choices also give the upper bounds when $H$ is close to zero. Domination by the scaled baseline losses and bounded fourth moments of the normalized $H$ upgrade the distance formulas to second norm. This proves (2).

## 7. Checks and finite limitations

[Exact tests](check_sign_affine.py) count doubled-slot pairings independently by first separating the connected component through a distinguished label. At seven slots all 127,140,703,364,480 admissible row pairings are counted with multiplicities and the largest $a+b$ in [the earlier Haar argument](orbit-proof.md#4-extra-decay-above-a-fixed-total-degree) is ten. The recursion agrees with the independent slot enumeration through five slots. It checks the exponent in that proof, while (3) uses conditional sphere moments. The tests also compare the fourth-moment calculation in Section 4 with the three support variances on 49 shapes and direct Dirichlet sums on three small matrices.

[The numerical audit](sign_affine_test.py) minimizes $\|f'-(u+rx)f\|_\infty$ on a refining grid in $[-6,6]$, using [Airy determinant quadrature](fixed_minimax.py). It finds $u\approx-0.836587$, $r\approx-0.648431$ and a loss coefficient about **0.0212233**, before multiplying by $v/2$. The alternating points are near $-3.204885,-1.378964,0.753122$. As a check at three points $x<y<z$, use weights proportional to $(z-y,x-z,y-x)$ divided entrywise by the respective densities, normalized to absolute sum one. They annihilate both fitting directions. Their value on $f'$ in absolute value bounds the optimum from below and agrees within $10^{-8}$ with the numerical grid optimum. Quadratures of orders 32 and 52 agree to the displayed precision. These are numerical diagnostics without certified integration, optimization or tail errors.

**Finite countercheck.** Smooth at standard deviation one with an independent normal, then average the CDF discrepancy in (1) **before adding** the correction, and divide by $v/2$. The limit at $t$ is $-(f'*\phi)(t)$ for the standard normal density $\phi$. Sample fresh independent $X'$ and scores. The statistic uses
$$
\frac2v\left[
\Phi(t-X')-\Phi(t-(X'+d)/a)-\phi(t-X')(d+HX')
\right].
$$
The last term has expectation zero, including when clipping applies. Standard errors in parentheses use independent pairs of matrices.

| $n\times p$ | Pairs | Clipping frequency | $t=-2$ | $t=0$ |
| --- | ---: | ---: | ---: | ---: |
| $8\times4$ | 131072 | 0.1880 | −0.0233 (0.0013) | 0.1316 (0.0010) |
| $16\times8$ | 131072 | 0.0223 | 0.0064 (0.0011) | 0.1310 (0.0016) |
| $32\times16$ | 65536 | 0 observed | 0.0418 (0.0012) | 0.1029 (0.0019) |
| $64\times32$ | 32768 | 0 observed | 0.0375 (0.0014) | 0.0928 (0.0015) |
| $128\times64$ | 8192 | 0 observed | 0.0242 (0.0026) | 0.0914 (0.0027) |
| $64\times64$ | 8192 | 0 observed | 0.0296 (0.0027) | 0.0917 (0.0030) |
| $32\times64$ | 16384 | 0 observed | 0.0351 (0.0025) | 0.1025 (0.0028) |
| Limit | | | −0.0623 | 0.0872 |

At $128\times64$ the smoothed mean error at $-2$ still has **the opposite sign** from its limit. The calculation does not estimate a conditional supremum or test the optimized fit. It indicates that the expansion can be a poor finite correction even where clipping was never observed.

**Checking the random part separately.** The mean test cannot detect an omitted centered disjoint term in (12). To check (11), compute $R$ directly by subtracting overlapping edges from the square. For $L=\Phi(t-X)-1/2$ estimate $\mathbb E[RL]/(\alpha m)^2$. Subtract the zero-mean control
$$
\frac{(S^2-\Gamma)L+\alpha S M\phi(t-X)}{(\alpha m)^2}
$$
using the exact sphere identity. The limit of the controlled estimate is $(f'*\phi)(t)$. Also compare with the finite fresh slope $\mathbb E[-(t-X)\phi(t-X)]$. The two estimates should approach the same limit, but their finite difference need not be small.

| Shape | $t$ | Direct | Controlled | Fresh slope | Limit |
| --- | ---: | ---: | ---: | ---: | ---: |
| $16\times8$ | −2 | 0.0202 (0.0003) | 0.0193 (0.0004) | −0.0128 (0.0005) | 0.0623 |
| $64\times32$ | −2 | 0.0527 (0.0031) | 0.0516 (0.0014) | −0.0164 (0.0010) | 0.0623 |
| $128\times64$ | −2 | 0.0646 (0.0101) | 0.0483 (0.0038) | −0.0033 (0.0019) | 0.0623 |
| $128\times64$ | 0 | −0.0507 (0.0116) | −0.0444 (0.0041) | −0.0951 (0.0011) | −0.0872 |

These are separate samples with as many independent matrices as pairs in the first table. Across both thresholds and the six shapes with $n\ge16$, the largest absolute mean of the control divided by its paired standard error was below 1.7. The estimates illustrate why the quadratic cancellation can be inaccurate at moderate sizes. The control checks the integration identity, without verifying the asymptotic replacement in (11).

Reproduce with

```sh
python3 -B check_sign_affine.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B sign_affine_test.py
```

## 8. Scope and prior work

* [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) and [FlipPA.jl](https://github.com/dahong67/FlipPA.jl) motivate the sign orbit. The object here is the discrepancy of its exhaustive distribution from a fresh spherical reference in a null model. [Hu, Wang, Zhang and Zhou, Theorem 2.6](https://arxiv.org/pdf/2301.11718#page=6) allow polynomial perturbations in probability and threshold in a permutation comparison. Their finite-population sampling assumptions and target differ.
* [Klartag, Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8) gives the sign multiplier on one sphere. The multicolumn argument needs a bound for several slots in the **same** basis. [Yang and Johnstone](https://pmc.ncbi.nlm.nih.gov/articles/PMC6420228/) study an Edgeworth correction at a separated spike. [Bornemann](https://arxiv.org/abs/2403.07628) treats classical soft-edge reference laws. A fresh-law expansion alone does not control the sign-conditioned difference.
* The closest comparisons in these notes are the [fixed-trace scale calculation](fixed-affine.md) and [permutation curvature](permutation-curvature.md). The projection of a disjoint pair, its required centering and the fit against two directions are essential here. The method inherits the reflection and trace bounds, the signed smoothing estimate and the moving-basis compression. These are hand arguments subject to further audit. Primary-paper and code searches do not establish priority. No claim is made for unknown variances, finite Monte Carlo sign samples, or an affine fit to a limiting CDF in place of $F$.
