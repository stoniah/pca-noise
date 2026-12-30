# Which sign fluctuations survive the affine correction?

**Proof audit and candidate refinement · 31 December 2026**

[Affine fit](edge-sign-affine.md) · [Local derivative proof](edge-moving-score.md) · [Calculator](edge_signs.py) · [Exact tests](check_sign_audit.py) · [Conditional and numerical checks](sign_audit_test.py)

**Later comparison.** The [variance-profile edge](edge-profile-prior.md#5-the-star-and-path-comparison) predicts both fourth-order shapes in projection. A separate single-column fluctuation obstructs translating the fresh distribution by this centered profile edge.

The [affine calculation](edge-sign-affine.md) predicts an order $n^{-5/3}$ error with a **deterministic** leading term. A mean check cannot tell whether we missed a random term of that same size. This audit resolves the next random contribution after calibrating two linear coefficients. It comes from two different polynomials of the observed squares. At small sizes **both measured coefficients can have the opposite sign** from their limits.

## 1. Statement

Use $p$ independent uniform unit columns in $\mathbb R^n$, $g=p/n\to\gamma\in(0,\infty)$. Set $C=U^\top U$, $b=(1+\sqrt g)^2$, $\sigma=b^{2/3}g^{-1/6}$, $h=\sigma n^{-2/3}$, $X=(\lambda_{\max}(C)-b)/h$. Let $F$ be its exact fresh CDF and $F^*=P1_{\{X\le x\}}$ its conditional CDF under exhaustive entrywise signs. The function $f$ is the real Tracy–Widom density. Use $f_W$ for the **finite Gaussian Wishart** density, with the same $b,h$ but the Gram matrix of iid standard normals divided by $n$ before column normalization. It enters only through curvature.

Write $B_i=u_i u_i^\top-I/n$, $q_{ij}=\operatorname{tr}(B_i B_j)$, $N=\binom p2$, $c=\sqrt{(n+2)/(2(n-1))}$. A prime on a sum means ordered distinct labels. Define
$$
\begin{gathered}
 S=\frac{cn}{\sqrt N}\sum_{i<j}q_{ij},\quad
 T=\sum_{i,j,k}'\operatorname{tr}(B_i B_j B_k),\quad
 J=\sum_{i,j,k,l}'\operatorname{tr}(B_i B_j B_k B_l),\\
 B=\sqrt n\sum_{i,j,k}'\left(q_{ij}q_{ik}
 -\frac{2q_{jk}}{n(n+2)}-\frac4{n+4}\operatorname{tr}(B_iB_jB_k)\right).
\end{gathered}
$$
Thus $B$ denotes the mixed harmonic $Y_{422}$ of [the triangle proof](edge-triangle.md#4-the-fourth-harmonic-and-the-mixed-block). For these four scores, simply replace every $B_i$ by its diagonal to apply $P$. For the repeated center in $q_{ij}q_{ik}$, average the two independent leaves first. Both resulting linear forms see only the diagonal of the center.

Let $A_Z(x)=\mathbb E[Z1_{\{X\le x\}}]$, $v_Z=\mathbb E Z^2$ for centered $Z$. Use
$$
\begin{gathered}
 \alpha=c/(h\sqrt N),\quad m=2b\sqrt g,\quad D=\alpha m PS,\quad v=\mathbb E D^2,\\
 E=\frac{6bg}{nhv_T}PT,\quad H=h(2b-1-g)D/m,\quad
 a=\max(1/2,1-H),\quad d=D+E,\quad
 L_4=\frac{b}{nhg^{5/2}}(PJ+2PB/\sqrt n).
\end{gathered}
$$
Here $v_S=1$. The shifts and slope agree with [the original fit](edge-sign-affine.md#1-statement). The two summands in $L_4$ are returned by `correlation_fourth` in [the calculator](edge_signs.py). All shifts are in standardized units. Measure error by $\|R\|_*=\|\sup_x|R(x)|\|_2$ over the original data. Use $\widetilde O(n^r)$ for a bound $O_\varepsilon(n^{r+\varepsilon})$ for every fixed $\varepsilon>0$.

**With exact linear coefficients.** The proposed expansion is
$$
 F^*-F
 = A_S PS+\frac{A_T}{v_T}PT
   +\frac{D^2-v}{2}f_W' - L_4 f + o_*(n^{-11/6}).
 \tag{1}
$$
The coefficient of the centered square is $+f_W'/2$ in this convention. The random variables $D,E,L_4$, each divided by its own standard deviation, converge jointly to independent standard normals. In particular
$$
 n^{11/6}\|L_4\|_2\ \longrightarrow\
 C_4=\frac{b_\infty}{\sigma_\infty\gamma^{5/2}}
 \sqrt{384\gamma^4+128\gamma^3}.
 \tag{2}
$$
Thus omitting $L_4$ in (1) gives asymptotic loss $C_4\|f\|_\infty n^{-11/6}$ in the displayed norm. The coefficients $A_S,A_T$ involve the fresh joint law and may be expensive to obtain. Their first-order asymptotics alone do not justify (1).

**With the explicit affine fit.** Let
$$
 \mathcal R=F^*(x)-F(ax-d)+\tfrac12 v f_W'(x).
$$
Then the candidate bounds are
$$
 \liminf n^{11/6}\|\mathcal R\|_* \ \ge C_4\|f\|_\infty,
 \qquad \|\mathcal R\|_*=\widetilde O(n^{-11/6}).
 \tag{3}
$$
They hold also for $F^*-F(ax-d)$ centered by its expectation. The lower bound allows any deterministic additive correction. This is a fixed choice of random slope and translation. Optimizing those parameters again after subtracting the deterministic discrepancy is a different problem. We do not obtain an equivalent for (3).

## 2. Auditing the local and quadratic terms

Use $\lambda=\lambda_{\max}(C)$, the top Wishart root $Y$ in standardized units, and $M,q,G,K_X,H_X$ of [the moving window calculation](edge-moving-score.md#1-statement) at width $w=n^{-4}$. It gives $q=\widetilde O(1)$ and $G'=m f_W'+\widetilde O(n^{-1/3})$. The proof there moves a neighborhood of the top Gaussian root relative to that root, then differentiates the resulting likelihood score along a spherical trace gradient. It avoids the [earlier signed smoothing argument](edge-transport.md) and any assumed rate of convergence to the limiting law. Write $\ell=2b-1-g$. On the logarithmic window,
$$
 G=(m+h\ell x)q+\widetilde O(n^{-1}).
 \tag{4}
$$
Here we retain the [diagonal compression input (16)](edge-sign-profile.md#5-from-a-deterministic-density-to-a-conditional-cdf). To check its use, the Rayleigh maximizer in Gaussian eigenvalue coordinates has first norm $\widetilde O(1)$ and the diagonal deviation of $(C^2)_{ii}$ from $1+(p-1)/n$ has entries $\widetilde O(n^{-1})$ in that basis. The latter follows from (16) after undoing the factor $\sqrt n$ in both bounds. Converting the maximizer back to a correlation eigenvector inserts two square roots of the diagonal length matrix. Dropping these costs $\widetilde O(n^{-1})$ since both the operator deviation of the square root from identity and the original diagonal deviation are $\widetilde O(n^{-1/2})$. Consequently the weight $M$ equals $\lambda(\lambda-1-g)+\widetilde O(n^{-1})$ with high probability. Expand at $b$, use $h^2\log^2 n=o(n^{-1})$, and average against $K_X$. The polynomial kernel height is harmless on superpolynomial exceptions.

By [sphere integration](edge-triangle.md#2-spectral-inputs-and-notation) against the smooth primitive $H_X$, and the [triangle gradient (8)](edge-triangle.md#3-which-harmonics-can-contribute),
$$
 A_S=-\alpha G+\widetilde O(w^{1/2}),\qquad
 A_T=-\frac{6bg}{nh}q+\widetilde O(n^{-5/6}).
 \tag{5}
$$
Removing smoothing in a CDF pairing with bounded second moment costs $\widetilde O(\sqrt w)$ by the interval bound. The high-probability error of the triangle gradient is $\widetilde O(n^{-1/2})$. For the square, with $\Gamma=|\nabla S|^2/(4n)$, the [exact product identity](edge-triangle.md#5-the-repeated-pair-and-local-moments) gives
$$
\begin{aligned}
 A_{S^2-1}
 &=-\alpha\mathbb E[S M K_X]+\widetilde O(n^{-1})\\
 &=\alpha^2m G'+\widetilde O(n^{-1})
   =\alpha^2m^2 f_W'+\widetilde O(n^{-1}).
\end{aligned}
\tag{6}
$$
Indeed $\|\Gamma-1\|_2=O(n^{-1})$. The identity $\Gamma=4(\operatorname{tr}C^3-\sum_i r_i^2)/(ns^2)$ with $r_i=(C^2)_{ii}$ and $s=\operatorname{sd}(\operatorname{tr}C^2)$ reduces this to bounded centered trace moments and $\sum_i\|r_i-\mathbb Er_i\|_4^2=O(1)$. Replacing $M$ by $m$ costs $\widetilde O(h)$ before multiplication by $\alpha$, by (4)'s pointwise weight estimate and fixed-degree moments of $S$. Use $\mathbb E[S K_X]=-\alpha G'$.

Let $R$ be the four-distinct-label part of $S^2$, keeping **both** orders of the two edges. Then
$$
 A_R=A_{S^2-1}+O(n^{-1}),\qquad
 PR=(PS)^2-\mathbb E(PS)^2+O_{L^2}(n^{-3/2}).
 \tag{7}
$$
Here is a check of the two different losses. Before projection the repeated-edge average is centered separately after subtracting one, with second norm $O(n^{-1})$. The shared-center part is a bounded multiple of $B/\sqrt n$ plus quadratic and cubic terms of norm $O(n^{-1})$ by the definition of $B$. The [three-column rotation](orbit-flow.md#3-increasing-the-number-of-active-columns) gives $A_B=O(n^{-1/2})$ already by one replacement. After projection normalize the pair kernel to $Y_{ij}=x_i^\top x_j/\sqrt{n-1}$ with $x_i=\sqrt{n(n+2)/2}\,\operatorname{diag} B_i$ viewed as a vector. Each $x_i$ is isotropic on the zero-sum subspace. Projection retains a fraction $2/(n+2)$ of the quadratic pair variance. In the normalized square the repeated edges now have centered average of norm at most $O(p^{-1/2})$ by counting overlaps. The conditional mean at the joint vertex of $Y_{ij}Y_{ik}$ is $Y_{jk}/\sqrt{n-1}$, so its ordered sum divided by $N$ costs $O(n^{-1/2})$. The remaining triple is centered in each label and costs $O(p^{3/2}/N)$ by orthogonality. Restoring the multiplier proves (7). Squaring before projecting the overlapping labels would not give this calculation.

## 3. Locating the first omitted random term

We check the low degrees independently of the general [trace generator formula](trace-generator.md). Use product harmonics, common orthogonal invariance and column symmetry. Each invariant space at total degree $2j$ for fixed $j$ has bounded dimension after symmetrization, since its tensors are spanned by pairings with no within-slot trace. Distinct labeled multidegrees remain orthogonal after projection.

**High degrees.** We retain the [conditional frame estimate (3)](edge-sign-affine.md#2-a-short-proof-for-the-high-degrees). Its subtle point is that one conditions on the remaining axes only. For $r$ distinct axes among $j$ doubled slots, $s_0$ of multiplicity one, each singleton costs $O(n^{-2})$ in square by tracelessness even after conditioning. Each group of multiplicity $k\ge2$ costs $O(n^{-k})$ by the $4k$-th sphere moment. After bounding a group, remove that axis before the next conditioning. Including label choices gives $O(n^{r-j-s_0})$ in square, at most $O(n^{-\lceil j/2\rceil})$. The bound applies to each fixed pattern of within-column pairings covering even coordinate multiplicities. One slot of high degree is handled by [the dimension fraction](orbit-proof.md#2-counting-the-dimensions). Thus $j=5,6$ cost $O(n^{-3/2})$ in norm and $j\ge7$ together cost $O(n^{-2})$ by retaining seven slots. For the latter, [dyadic bracketing](orbit-cdf.md#1-uniform-expansion) upgrades this to $O(n^{-2}\log n)$ for the whole CDF, still $o(n^{-11/6})$.

**A higher slot.** For $j=5,6$ with a slot of degree at least four the CDF coefficient is $O(n^{-1/2})$ by the [rotation identity (6)](orbit-flow.md#3-increasing-the-number-of-active-columns). At $j=4$ the fourth pair admits two such replacements, giving $O(n^{-1})$, and projects at cost $O(n^{-1})$. This leaves the mixed block $B$ and all-quadratic slots. The only lower positive degrees are $S,T$.

**All-quadratic slots.** An invariant trace pairing on $j$ quadratic slots is a disjoint union of cycles of lengths at least two. Write $D_\rho$ for the sum over ordered distinct labels for a partition $\rho$ of $j$, using one trace of a product of the $B_i$ per cycle. Its squared norm is
$$
 \prod_{l\ge2}m_l!(2l g^l)^{m_l}+O(n^{-1}),
 \tag{8}
$$
where $m_l$ counts cycles of length $l$. Inner products for distinct partitions of the same $j$ are $O(n^{-1})$. Indeed at each label the covariance is $1/[n(n+2)]$ times two cross identifications and one trace subtraction with coefficient $-2/n$. Trace links and covariance links alternate in loops of length at least four. To get all $j$ free coordinates without suppression requires matching the cycles exactly, with $2l$ symmetries including the two parallel edges for $l=2$. This gives (8) as in [the cycle count](trace-generator.md#3-checking-the-projection-by-counting-cycles).

For a cycle of length $l$, replacing the slots by diagonals gives variance per ordered term
$$
 \left(\frac2{n(n+2)}\right)^l
 \sum_{a,b=1}^n (\delta_{ab}-1/n)^l=O(n^{1-2l}).
$$
Different label sets are orthogonal. Thus the projected norm of $D_\rho$ is $O(n^{(\#\rho-j)/2})$. At $j=5,6$ only $(3,2)$ and $(2,2,2)$ can exceed $O(n^{-2})$. The inverse Gram matrix has off-diagonal entries $O(n^{-1})$, so mixing with the other cycles is negligible.

To dispose of these last two directions, normalize them to the disjoint pieces of $ST$ and $S^3-3S$. Their squared norms are respectively $v_T+O(n^{-1})$ and $6+O(n^{-1})$ by (8) since $S$ is the ordered pair sum divided by $s$. They are orthogonal components of the products, which have the same squared norms to $O(n^{-1})$. For the second assertion use $\mathbb E S^k=(k-1)\mathbb E[\Gamma S^{k-2}]$ and
$$
 \mathbb E S^2T^2=\mathbb E[\Gamma T^2+2ST\Gamma_{ST}],
 \quad \Gamma_{ST}=\langle\nabla S,\nabla T\rangle/(4n).
$$
The cross term $\Gamma_{ST}$ has mean zero by orthogonality and norm $O(n^{-1})$ by the trace gradients. Indeed it is a bounded linear combination of $(\operatorname{tr}C^{j+l-1}-\sum_i(C^j)_{ii}(C^l)_{ii})/n$ with $j,l\le3$, whose centered norms follow as for $\Gamma$. Hence replacing either disjoint piece by the product polynomial costs $O(n^{-1/2})$.

Their CDF coefficients are $o(n^{-1/3})$. Integrating once against $S$ gives
$$
\begin{aligned}
 \mathbb E[ST H_X]&=\mathbb E[\Gamma_{ST} H_X]-\alpha\mathbb E[T M K_X],\\
 \mathbb E[(S^3-3S)H_X]&=2\mathbb E[S(\Gamma-1)H_X]-\alpha\mathbb E[(S^2-1)M K_X].
\end{aligned}
$$
Replace $M$ by $m$ and use [the two signed bounds (8)](edge-moving-score.md#5-other-signed-weights-and-checks). Smoothing costs $\widetilde O(\sqrt w)$. This eliminates both products without requiring a joint trace limit.

**The two four-label directions.** Here $J=D_{(4)}$, $v_J=8g^4+O(n^{-1})$, $v_R=2+O(n^{-1})$ and $\mathbb E RJ=O(n^{-1})$. The [direct differentiation of the four-cycle](edge-permutation.md#3-which-of-the-two-terms-reaches-the-edge) gives
$$
 A_J/v_J=-\frac{b}{nh g^{5/2}} f+o(n^{-1/3}).
 \tag{9}
$$
It uses the exact repeated-label expansion and the diagonal concentration, giving $\langle\nabla J,\nabla\lambda\rangle=64bg^{3/2}+o(1)$ with high probability, then divides by $8nh$. The joint Gram inversion costs $O(n^{-2})$ or better in the CDF after projection by (6)–(8). The contribution of $R$ is therefore $A_R PR/2$ to this precision. By (6)–(7) it is $(D^2-v) f_W'/2+\widetilde O_*(n^{-2})$. Here $\widetilde O_*$ uses the norm of Section 1.

**Mixed coefficient by one trace test.** By [the mixed projection](edge-triangle.md#4-the-fourth-harmonic-and-the-mixed-block), $v_B\to8\gamma^3$. Conditioning on the spectrum, denoted by $\mathcal E$, gives
$$
 \mathcal E B=c_R\mathcal E R+c_J\mathcal E J+O_{L^2}(n^{-1}),
 \qquad |c_R|+|c_J|=O(n^{-1/2}).
$$
Indeed apply one rotation replacement to the central fourth harmonic. Terms using five labels cost $O(n^{-1})$ by separate centering. A remaining higher harmonic on four labels admits another replacement at the same final cost. The four quadratic slots span $R,J$ after symmetrization, with coefficients bounded before conditioning by their Gram matrix. This is the single-center version of [the quartic pair calculation](orbit-flow.md#3-increasing-the-number-of-active-columns).

Test this relation against the centered fourth Chebyshev trace $Q$ of [equation (2)](orbit-flow.md#1-statement), of bounded norm. The four-label part of $Q$ is $J$. Its $(4,2,2)$ component is exactly $2B/\sqrt n$. The trace walk must visit the center twice at opposite positions. For fixed center and unordered leaves there are four starting words, while $B$ counts both leaf orders. No lower trace can enter this component. Thus
$$
 \frac{2 v_B}{\sqrt n}=\langle B,Q\rangle
 =c_J v_J+c_R\langle R,J\rangle+O(n^{-1}),
 \qquad
 \frac{A_B}{v_B}=\frac2{\sqrt n}\frac{A_J}{v_J}+o(n^{-5/6}).
$$
The last step uses (6)–(7). Since $\|PB\|_2=O(n^{-1})$, this proves (1), including the factor two. It also recovers the prediction of [the general trace formula](trace-generator.md#1-statement) for this block.

## 4. A star and a path in the table of squares

Set $d_i=\operatorname{diag} B_i$ as a column vector, $P_0=I-\mathbf1\mathbf1^\top/n$, $\beta=2/[n(n+2)]$ and $t=4/(n+4)$. Then $\mathbb E d_i d_i^\top=\beta P_0$. An ordered mixed term after signs, before the factor $\sqrt n$, is $d_j^\top K_i d_k$ with
$$
 K_i=P_0(d_i d_i^\top-\beta I-t\operatorname{diag}d_i)P_0.
$$
This is the fourth harmonic of the center with the constant and quadratic terms removed. Consequently the three pieces are orthogonal as random matrices. A fixed center and ordered pair of leaves give variance
$$
 V_{\rm path}=\beta^2\left\{\mathbb E\|d_i\|^4-\beta^2(n-1)
 -t^2(1-2/n)(n-1)\beta\right\}\sim 16 n^{-6}.
$$
Indeed $\|P_0\operatorname{diag}(d_i)P_0\|_F^2=(1-2/n)\|d_i\|^2$. The squared-coordinate Dirichlet moments give $\mathbb E\|d_i\|^4\sim4/n^2$ by expanding $(\sum_a u_{ai}^4-1/n)^2$. For the four-cycle the projected orderings coincide, with variance per term
$$
 V_{\rm star}=\beta^4\{(n-1)^4+(n-1)\}/n^3\sim16n^{-7}.
$$
Writing $(p)_r$ for the falling factorial, the exact variances are
$$
 \|PJ\|_2^2=24(p)_4 V_{\rm star},\qquad
 \|PB\|_2^2=2n(p)_3 V_{\rm path}.
$$
Different centers in the mixed sum are orthogonal by multidegree, including after projection. This proves (2).

**Independent limit calculation.** Use the Gaussian array generating the directions and put $W_{ai}=(G_{ai}^2-1)/\sqrt2$ in this paragraph only. These are iid centered unit-variance cells. In sums over distinct column labels consider
$$
 U_l=\sum_a\sum_{i_1,\ldots,i_l}'\prod_{r=1}^l W_{a i_r}
 \quad(l=2,3,4),\qquad
 V_*=\sum_{a\ne b}\sum_{i,j,k}' W_{ai}W_{aj}W_{bi}W_{bk}.
$$
The shapes are three stars with the row at their center, and a four-edge path. Their variances are $l!\,n(p)_l$ and $2(n)_2(p)_3$. The variance-normalized sums tend jointly to independent standard normals. In any fixed moment every occupied cell must occur at least twice. For a connected component containing $r$ copies of trees with $e$ edges counted with multiplicity, at most $e/2+1$ distinct vertices can appear. Normalization costs $n^{(e+r)/2}$ and $r\ge2$. Only components of two copies survive, with identical cell sets. Different types cannot pair. Counting disjoint pairs gives the Gaussian moments. This is an elementary special case of the joint connected-graph limit in [Le Minh, Lemma 3.5](https://arxiv.org/pdf/2401.07876#page=15). The moment argument only uses vertex-disjoint pairings at leading order. Four identical copies can pair and also share a vertex four times, so the two alternatives as worded in Lemma 3.4 there need not be mutually exclusive. Such an overlap contributes lower order.

For stars, conditional expectation given the directions changes each cell to $n d_{ai}/\sqrt2$. Hence the conditional sums give the projected quadratic, cubic and four-cycle scores up to positive factors. The retained variance fraction tends to one by the diagonal variance formula above with $l=2,3,4$.

For the path, add the terms $a=b$ with $W_{ai}^2$ replaced by $W_{ai}^2-1$. Their total squared norm is $O(n p^3)$ since all three cells are centered, versus order $n^2p^3$ for the full path. The subtraction is essential in this norm estimate. Condition on the directions and project orthogonally to the sum of the harmonic spaces with multidegrees $(4,2,2)$ over all choices of labels and center. For the center the fourth harmonic of the conditional product is $n(n+2)/2$ times the fourth part of $d_{ai}d_{bi}$, by the fourth radial moment. The two leaves contribute $n^2/2$. Thus the result is $n^3(n+2)PB/(4\sqrt n)$. The variance calculation shows that its squared norm divided by $2(n)_2(p)_3$ tends to one. The orthogonal projection error after variance normalization therefore tends to zero in second norm. This proves the claimed joint law. A single cell on each of four **different** columns cannot account for the three-column term.

## 5. Returning to affine arguments

For $|x|\le3\log n$ use (4) and replace $q$ by $G/(m+h\ell x)$ at cost $\widetilde O(n^{-1})$. The derivative of this quotient is $f_W'+\widetilde O(n^{-1/3})$ by [the local result (1)](edge-moving-score.md#1-statement). The denominator stays bounded below on the enlarged window. By integrating and using the modulus (2) there, for $|u|\le1$,
$$
 F(x-u)-F(x)=-u q(x)+\tfrac12u^2 f_W'(x)
 +\widetilde O(w+n^{-1}|u|+n^{-1/3}u^2+|u|^3).
 \tag{10}
$$
The $w$ cost replaces the CDF by its narrow convolution at both endpoints. In particular no derivative of a remainder in (4) has been taken.

Set $u=d+Hx$. Its supremum on the window has every fixed moment norm $O(n^{-5/6})$ by the polynomial lift, while the difference from $D$ has norms $O(n^{-4/3})$. Outside an event of probability smaller than any fixed inverse power, the slope is unclipped and $|u|<1$. The quadratic substitution $u^2\mapsto D^2$ costs $\widetilde O_*(n^{-13/6})$. Beyond the window the two CDFs in (10) differ by less than any inverse power on the good event, by [the coupled tail bounds](edge-moving-score.md#3-bounds-on-the-fields). The same tail bounds handle the smoothed terms. Restoring the Gaussian slope costs $O(n^{-3})$ before multiplication by the quadratic coefficient, by the local argument. In (1), $L_4 f$ requires just decay of $f$. Exceptional events cost less than any inverse power by the moment bounds and bounded CDFs.

Subtract (10) from (1), adding $v f_W'/2$. By (4)–(5) the two linear errors have norms at most $\widetilde O(n^{-1}\alpha\|PS\|_2)$ and $\widetilde O(n^{-5/6}\|PT\|_2)$. These both give $\widetilde O(n^{-11/6})$ since the projected norms are of orders $n^{-1/2},n^{-1}$. This proves the upper bound in (3).

**A failed lower bound and its repair.** It is tempting to claim the remaining error, modulo the linear scores, is $-L_4 f$ at this precision. But the $n^{-1}|u|$ term of (10) is already at the target order. It could be nonlinear in $D$. Differentiating (4) would be unjustified.

Instead integrate against an arbitrary fixed smooth nonnegative compactly supported function $\psi$ of integral one. Taylor expansion in $d,H$ now differentiates the test function, even when $F$ has no regularity. More explicitly, for an independent fresh $X'$ the integrated affine CDF is the expectation, over $X'$ alone, of $\int_{(X'+d)/a}^{\infty}\psi(t)\,dt$. The first-order terms are deterministic multiples of $PS,PT$. The only quadratic term needed is $-D^2\mathbb E[\psi'(X')]/2$. The remaining second and higher terms cost $O_{L^2}(n^{-13/6})$ or less by the moment bounds, clipping and the bounded moments of $X'$. The coefficient of $D^2$ from integrating (1) is $-\mathbb E[\psi'(Y)]/2$, which differs by $\widetilde O(n^{-1/3})$ by the coupling. Thus the quadratic error after integration is $o_{L^2}(n^{-11/6})$.

Pair the integrated difference with $L_4/\|L_4\|_2$. Multidegree orthogonality removes every linear and deterministic term exactly. Cauchy–Schwarz bounds the resulting absolute value by the original supremum loss in second norm. After scaling, this proves a lower bound $C_4\int\psi f$. Take the supremum over fixed tests **after** the lower limit in dimension, giving (3). Centering can only add the norm of the mean to the upper bound, and leaves this lower-bound argument unchanged.

Since $f_W'\to f'$ uniformly by the [Gaussian slope comparison](edge-moving-score.md#4-direct-comparison-at-the-narrow-width), (3) recovers the deterministic $-v f'/2$ correction of the affine proof at scale $n^{-5/3}$. Its sign follows also by averaging the integrated expansion above. The $n^{-11/6}$ upper bound with an arbitrary exponent loss is stated with the **finite** slope. A qualitative slope limit alone gives no such remainder with the limiting slope substituted.

## 6. Attempts to break the calculation

[Exact tests](check_sign_audit.py) sum Dirichlet moments of the two kernels and check constant and quadratic removal in the center for $n=3,\ldots,9$. Walk enumeration checks the two coefficients in the fourth trace and the tree multiplicities. [Numerical tests](sign_audit_test.py) use literal products of the $B_i$, then exhaust sign configurations modulo the first row and column on $4\times4$, $5\times4$ and $4\times5$ matrices. They check the two magnitude formulas over 8,704 representatives and compare the two eigenfunction gradients with finite differences. Fixing those signs is legitimate since row signs and whole-column signs preserve both scores. The first implementation compared unsigned data with the first sign pattern, which had negative signs in the interior. Using the all-positive representative resolved that discrepancy.

**Finite coefficients.** At threshold $-1.25$ add Gaussian noise of standard deviation $1/2$ in edge units. For $Z=J,B$ divide the negative smoothed CDF pairing by $v_Z b/(nhg^{5/2})$ times $1,2/\sqrt n$ respectively. Estimate each numerator by $\mathbb E[\langle\nabla Z,\nabla\lambda\rangle K]/(\kappa_Z h)$, where $K$ is the smoothing density at threshold minus $X$ and $\kappa_J=8n,\ \kappa_B=8n+8$. For a paired comparison on the same matrices, also compute the negative covariance directly using the smoothed indicator minus one half. The largest disagreement across 14 paired estimates was 2.26 estimated standard errors after rounding. The table gives gradient estimates with ordinary Monte Carlo standard errors, and the fresh smoothed density as a separate comparison.

| Shape | Matrices | Fresh | Four-cycle | Mixed |
| --- | ---: | ---: | ---: | ---: |
| $8\times4$ | 65,536 | .36832 | −.03022 (.00065) | −.01410 (.00039) |
| $16\times8$ | 65,536 | .29057 | .01478 (.00034) | .01765 (.00047) |
| $32\times16$ | 65,536 | .26447 | .06051 (.00039) | .05626 (.00067) |
| $64\times32$ | 32,768 | .26030 | .10990 (.00077) | .10293 (.00130) |
| $128\times64$ | 16,384 | .26382 | .15648 (.00141) | .15341 (.00234) |
| $48\times48$ | 16,384 | .26725 | .11989 (.00114) | .10866 (.00202) |
| $24\times48$ | 16,384 | .25791 | .08910 (.00093) | .08321 (.00190) |
| Predicted limit | | .29496 | .29496 | .29496 |

The common limit uses [Airy quadrature](sign_profile_test.py). Finite variance also matters. From the two exact variances in Section 4, the ratio of $n^{11/6}\|L_4\|_2$ to the right side of (2) evaluated at $g$ is
$$
 \sqrt{\frac{n^3[24(p)_4 V_{\rm star}+8(p)_3 V_{\rm path}]}{384g^4+128g^3}}.
$$
This ratio rises from 0.2164 at $8\times4$ to 0.9173 at $128\times64$. At $128\times64$ both coefficients are still only about half the limiting density prediction. Smoothing changes the target. Neither this table nor the small exhaustive checks certify the supremum rate or give an automatic finite-sample correction.

```sh
python3 -B check_sign_audit.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B sign_audit_test.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B moving_score_test.py
```

## 7. Precedents and scope

[Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) and [FlipPA.jl](https://github.com/dahong67/FlipPA.jl) motivate the randomization. [Hu, Wang, Zhang and Zhou, Theorem 2.6](https://arxiv.org/pdf/2301.11718#page=6) sandwich a permutation distribution with inverse powers on the threshold and probability axes. [Klartag, Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8) gives the single-sphere projection. For the graph limit there is substantial overlap with [Le Minh, Theorem 3.3 and Lemma 3.5](https://arxiv.org/pdf/2401.07876#page=14) and the [Janson–Nowicki theory](https://doi.org/10.1007/BF01193750). The graph central limit phenomenon alone is not evidence for originality. The question here is which connected graphs survive normalization and how they enter a conditional edge CDF, including the factor two and the deterministic curvature subtraction.

The argument shares spectral counts, the diagonal compression, frame rotation and four-cycle input with earlier work. It checks the signed derivative and the discarded degree-ten and degree-twelve terms by different methods. It does not settle the sharp error with the [shifted limiting density](edge-sign-profile.md) in place of exact linear coefficients, a fitted slope beyond the deterministic correction, or the effect of a finite number of sign draws. These are candidate hand proofs with finite checks. No priority claim or Lean certification.
