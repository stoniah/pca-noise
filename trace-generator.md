# Which spectral trace reaches the correlation edge?

**Hand proof · 30 December 2026**

[Sixth-order permutation score](edge-sixth.md) · [Reflection estimate](orbit-reflection.md) · [Edge inputs](edge-pairs.md) · [Tests](check_sixth.py)

A product of harmonics on a few columns can project onto several different spectral polynomials of the same degree. At the top eigenvalue, just one linear functional of those coefficients survives to first order. It can be measured by a single ordinary trace. The argument checks the earlier four-cycle calculation and deals with the two degree-twelve terms together.

## 1. Statement

Let $U$ have $p$ independent uniform columns in $S^{n-1}$, $g=p/n\to\gamma\in(0,\infty)$, $A=UU^\top$, $C=U^\top U$, $t_j=\operatorname{tr} A^j$ with $t_0=n$. Write
$$
b=(1+\sqrt g)^2,\quad h=b^{2/3} g^{-1/6}n^{-2/3},\quad
X=(\lambda_{\max}(A)-b)/h,\quad \alpha=1/(nh).
$$
Here $g,b,h$ are finite-dimensional. Let $f_1$ denote the real Tracy–Widom density. Let $\mathcal E$ condition on the spectrum and $a_H(x)=\mathbb E[H1_{\{X\le x\}}]$.

Fix integers $d\ge k\ge2$. Suppose $H$ is a unit second-norm symmetric sum on distinct $k$-sets of columns, with a kernel centered separately in every slot, even in each slot, invariant under common rotations, and supported on total harmonic degrees at least $2d$. Then uniformly over $x$ and these kernels,
$$
a_H(x)=-\frac{\alpha b}{g^{(d+1)/2}}\langle H,t_d\rangle f_1(x)
+o\!\left(\alpha n^{-(d-k)/2}\right).
\tag{1}
$$
This is an absolute error scale. A zero trace pairing gives an upper bound only. No growth of $d$ is allowed. The two applications in [the permutation calculation](edge-sixth.md) have $(d,k)=(6,2),(6,3)$.

The edge inputs from [the pair proof](edge-pairs.md#2-a-continuous-weighted-density) and [Gaussian comparison](edge-balls.md) are the uniform interval estimate
$$
\Pr(X\in I)=\int_I f_1(x)\,dx+o(|I|)
\quad (|I|\ge n^{-1})
$$
and $\lambda_{\max}(A)=b+O(h\log n)$ except on sets of probability smaller than any fixed inverse power. The interval estimate is used only at shrinking widths comparable to $\alpha$ or a fixed fraction thereof. Neither a trace CLT alone nor weak convergence of the largest root controls the required local signed expectations.

## 2. A calculation on the product of spheres

Use the positive operator $L=-\Delta/(2n)$ and $\Gamma(F,G)=\langle\nabla F,\nabla G\rangle/(2n)$ on the product of unit spheres. Then $\mathbb E[G L F]=\mathbb E\Gamma(F,G)$ and $L(FG)=F L G+G L F-2\Gamma(F,G)$. Write $d_{ij}=(C^j)_{ii}=u_i^\top A^{j-1}u_i$. For $j,l\ge1$ the exact identities are
$$
\begin{aligned}
L t_j/j
&=t_j-g t_{j-1}
-\frac1n\sum_{s=1}^{j-1}
\left(t_s t_{j-1-s}+t_{j-1}-2\sum_i d_{is}d_{i,j-s}\right),\\
\Gamma(t_j,t_l)&=\frac{2jl}n\left(t_{j+l-1}-\sum_i d_{ij}d_{il}\right).
\end{aligned}
\tag{2}
$$
Indeed $L A=A-gI$ by the degree-two eigenvalue. For column $u$ and a tangent unit vector $v$ put $D=uv^\top+vu^\top$. The ambient Hessian of the trace in $A$ contributes $j\sum_{a+c=j-2}\operatorname{tr}(A^a D A^c D)$. Sum over a tangent basis using $\sum_v vv^\top=I-uu^\top$ and then over columns. For fixed $a,c$ this gives
$$
2t_{j-1}+t_{a+1}t_c+t_a t_{c+1}-4\sum_i d_{i,a+1}d_{i,c+1}.
$$
Multiply by $-j/(2n)$ after summing and combine with the first derivative on $L A$. The gradient of $t_j$ in slot $i$ is $2j(A^{j-1}u_i-d_{ij}u_i)$, giving the second identity.

Write $O_q$ for a bound in $L^q$ for every fixed finite $q\ge1$, with constants allowed to depend on the degrees and $q$. Put $Y^\circ=Y-\mathbb E Y$. The [net estimate](permutation-residual.md#4-a-sixth-trace-witness) bounds all fixed moments of $\|A\|$. Sphere Poincaré and the squared gradient bound $4j^2 t_{2j-1}$ give $t_j^\circ=O_q(1)$ by [polynomial hypercontractivity](orbit-cdf.md#1-uniform-expansion). Similarly $d_{ij}^\circ=O_q(n^{-1/2})$ since its ambient gradient has norm at most $2j\|U\|^{2j-1}$, using operator norm on $U$. In particular
$$
\left(\sum_i d_{ij}d_{il}\right)^\circ=O_q(1).
$$
To see this, expand about the respective means. The linear sums are centered traces by exchangeability. The product of deviations is $O_q(n^{-1})$ per label.

Taking expectations in (2) gives $\mathbb E t_j/n=\mu_j+O(1/n)$ by induction, with
$$
\mu_0=1,\quad \mu_1=g,\qquad
\mu_j=g\mu_{j-1}+\sum_{s=1}^{j-1}\mu_s\mu_{j-1-s}.
$$
Thus $\mu_{r+1}/g$ is the $r$th moment of the semicircle probability $\nu$ of center $a=1+g$ and variance $g$. Indeed the recursion for these moments starts with $m_0=1$ and reads $m_r=a m_{r-1}+g\sum_{i=0}^{r-2}m_i m_{r-2-i}$. This is the shifted semicircle recursion, equivalently obtained by shifting the Catalan moments.

### Linearization

Let $\mathcal F(P)=(\operatorname{tr}P(A))^\circ$. Center the first identity in (2) and replace each product by its two linear terms. By the preceding norm bounds, including the centered diagonal product estimate, the error is $O_q(n^{-1})$. Thus
$$
L\mathcal F(P)=\mathcal F\big((x-a)P'-2K P'\big)+O_q(n^{-1}),
\qquad
K R(x)=g\int\frac{R(x)-R(y)}{x-y}\,d\nu(y).
\tag{3}
$$
For $P=x^j$ and after division by $j$, the two linear terms in the convolution supply $x^{j-1}+2\sum_{s=1}^{j-2}\mu_s x^{j-1-s}$ up to constants. This verifies the endpoints of the sum in (3). The second identity in (2) gives
$$
\Gamma(\mathcal F(P),\mathcal F(Q))=2g\operatorname{Cov}_{\nu}(P',Q')+O_q(n^{-1}).
$$
Here $\mathbb E d_{ij}=\mu_j/g+O(n^{-1})$, and the expectation of the product of their deviations is $O(n^{-1})$ per slot.

Take
$$
P_j(x)=2g^{j/2}T_j\left(\frac{x-a}{2\sqrt g}\right),\qquad
G_j(x)=g^{j/2}U_j\left(\frac{x-a}{2\sqrt g}\right)
$$
using first- and second-kind Chebyshev polynomials. Then $P_j'=jG_{j-1}$, $\int G_j G_l\,d\nu=1_{\{j=l\}}g^j$, and $K G_j=g G_{j-1}$ for $j\ge1$ by the three-term recurrence and orthogonality. Consequently $(x-a)G_{j-1}-2K G_{j-1}=P_j$ for $j\ge2$. Set $F_j=\mathcal F(P_j)$ and $v_j=2j g^j$. We have for $j,l\ge2$
$$
L F_j=jF_j+O_q(n^{-1}),\qquad
\Gamma(F_j,F_l)=1_{\{j=l\}}j v_j+O_q(n^{-1}).
\tag{4}
$$
The linear trace is deterministic and must be excluded.

### Products

For a partition $\rho$ into parts at least two, let $m_j$ be the multiplicity of $j$, $|\rho|=\sum_j j m_j$, and
$$
W_\rho=\prod_j v_j^{m_j/2}\operatorname{He}_{m_j}(F_j/\sqrt{v_j}),\qquad
V_\rho=\prod_j m_j!\,v_j^{m_j},
$$
using probabilists' Hermite polynomials. Put $W_\varnothing=1$. The chain rule and the Hermite equation give
$$
L W_\rho=|\rho| W_\rho+O_q(n^{-1}),\qquad
\mathbb E W_\rho W_\tau=1_{\{\rho=\tau\}} V_\rho+O(n^{-1}).
\tag{5}
$$
For the second assertion, every nonempty $W_\rho$ has mean $O(n^{-1})$ by the first assertion. Expand the product in the same polynomial basis. Its constant coefficient is its expectation under independent Gaussians of variances $v_j$ by Hermite orthogonality. Coefficients stay bounded for fixed degrees.

## 3. Checking the projection by counting cycles

For a partition of $d$, define $D_\rho$ by expanding $\prod_j t_j^{m_j}$ into ordered trace walks, retaining only terms using $d$ distinct labels, and substituting $B_i=u_i u_i^\top-I/n$ for each outer product. For instance $D_{(2,2)}$ sums $\operatorname{tr}(B_i B_j)\operatorname{tr}(B_k B_l)$ over ordered distinct quadruples. This is exactly the orthogonal component of $W_\rho$ on $d$ active quadratic slots. All other terms use fewer labels. In particular Hermite subtraction and lower Chebyshev terms do not affect it.

We claim
$$
\|D_\rho\|_2^2=V_\rho+O(n^{-1}),\qquad
\|W_\rho-D_\rho\|_2=O(n^{-1/2}).
\tag{6}
$$
The second follows from the first by orthogonality and (5). For the first, distinct sets are orthogonal. Fix an ordered injection for one copy, in $(p)_d$ ways, and sum over all relative vertex permutations in the second. At each vertex use the exact covariance
$$
\mathbb E (B_i)_{ab}(B_i)_{cd}
=\frac{\delta_{ac}\delta_{bd}+\delta_{ad}\delta_{bc}-(2/n)\delta_{ab}\delta_{cd}}{n(n+2)}.
$$
Each vertex has two index positions per copy. The trace edges pair positions within copies but between different vertices. Each covariance term is another pairing of the $4d$ positions, within each vertex. Their union has cycles of length at least four, hence at most $d$ free indices. A term using a trace subtraction loses at least one power of $n$. Without any subtraction the full $d$ powers are attained exactly for cycles of length four, when the identifications across copies map every trace edge onto an edge. Count vertex bijections together with permutations of incident positions. For a $j$-cycle this gives $2j$ choices, including at $j=2$ two choices of vertex order and two bijections of its parallel edges. Equal cycles can also be permuted. The leading expression is
$$
\frac{(p)_d n^d}{[n(n+2)]^d}\prod_j m_j!(2j)^{m_j}
=V_\rho+O(n^{-1}).
$$
This check includes products of repeated traces, where counting only simple graph automorphisms misses factors.

Now use [the reflection identity](orbit-reflection.md#3-raising-the-number-of-active-columns) on $H$. For clarity, write $H=\sqrt{\binom pk}\mathcal U_k h_0$ with symmetric unit kernel. Replace high slots until $d$ or $d+1$ slots are reached. The $d+1$ terms have total norm $O(n^{-(d-k+1)/2})$ including the prefactor. At $d$ slots project onto all quadratics. The orthogonal remainder has total degree at least $2d+2$ by evenness and separate centering. After conditioning it has the same error bound by [the degree estimate](orbit-reflection.md#1-degree-and-number-of-columns). All operations preserve common rotation invariance. This step uses the full degree estimate including unbounded harmonic tails, since the reflected functions need not be polynomials.

The surviving kernel sums are linear combinations of $D_\rho$. Indeed pairing the two symmetric traceless indices at each vertex leaves only unions of cycles of length at least two. The sums before conditioning have norm $O(n^{-(d-k)/2})$. Their coefficients have this order as well since (5)–(6) give a uniformly nonsingular Gram matrix. Apply $\mathcal E$, replace $D_\rho$ by $W_\rho$ by (6), and take inner products with the spectral $W_\tau$ using (5). This gives
$$
\mathcal E H=
\sum_{\rho:\,|\rho|=d}
\frac{\langle H,W_\rho\rangle}{V_\rho} W_\rho
+O_{L^2}(n^{-(d-k+1)/2}).
\tag{7}
$$
In particular $\langle H,W_{(d)}\rangle=\langle H,t_d\rangle$ exactly by the degree cutoff.

## 4. Local signed masses at the edge

Let $\partial R=\langle\nabla R,\nabla\lambda_{\max}\rangle$ and $\lambda=\lambda_{\max}(A)$. By the [weak derivative calculation](edge-pairs.md#1-integration-by-parts), with $z=U^\top v$ for the top unit eigenvector $v$ of $A$,
$$
\partial t_j=4j\left(\lambda^j-\sum_i d_{ij}z_i^2\right),\qquad
\sum_i z_i^2=\lambda.
$$
The maximum over $i$ of $|d_{ij}-\mu_j/g|$ is $O_q(n^{-1/2+\epsilon})$ for each fixed $\epsilon>0$ by the earlier moment bounds at high enough order. Substituting $P_j'$ and using $\int G_{j-1}\,d\nu=0$ and $U_{j-1}(1)=j$ gives, for $0<\epsilon<1/6$,
$$
\partial F_j=c_j+O_q(n^{-1/2+\epsilon}),\qquad
c_j=4j^2 b g^{(j-1)/2}.
\tag{8}
$$
The order of the error is $o(\alpha)$, important when averaging on intervals comparable to $\alpha$. The edge tail input and the operator moment bounds in Section 2 justify the substitution of $b$.

**Local moments.** Uniformly in $x$, put $w(t)=1/(1+((t-x)/\alpha)^2)$. Then $\mathbb E w(X)=O(\alpha)$ by summing the interval estimate on adjacent cells of size $\alpha$. Also $|w'|\le w/\alpha$. Pair $L F_j$ with $F_j^{2r-1}w(X)$ for a positive integer $r$. Equations (4) and (8) give
$$
j\mathbb E[F_j^{2r}w(X)]
=(2r-1)j v_j\mathbb E[F_j^{2r-2}w(X)]
+\frac{\alpha c_j}2\mathbb E[F_j^{2r-1}w'(X)]+o(\alpha).
$$
Indeed all replacement errors are bounded using fixed global moments and $\alpha|w'|\le1$. Absorb a small multiple of the left side by Young's inequality and induct. This proves $\mathbb E[W_\rho^2 1_{\{|X-x|\le\alpha\}}]=O(\alpha)$ for every fixed product by polynomial growth. Thus on intervals of width $\eta\alpha$, $0<\eta\le1$ fixed, the oscillation of $a_{W_\rho}$ is at most $C\alpha\sqrt\eta$ for large $n$ by Cauchy–Schwarz. The constant is independent of $\eta$.

**CDF transfer.** For nonempty $\rho$, integration by parts against smooth antiderivatives gives the signed measure identity
$$
-a_{L W_\rho}(x)\,dx=
\frac\alpha2\mathbb E[\partial W_\rho\,1_{\{X\in dx\}}].
$$
The sign follows from $\mathbb E L W_\rho=0$. Replace the left coefficient by $-|\rho|a_{W_\rho}$ with uniform error $O(1/n)$ by (5). On the right
$$
\partial W_\rho=\sum_{j:m_j>0}m_j c_j W_{\rho\setminus j}
+O_1(n^{-1/2+\epsilon}),
$$
where one part is removed. Average the identity on $[x,x+\eta\alpha]$. The error in the average of the derivative measure is $o(1)$ for fixed $\eta$. For a single part the remaining product is one, with average density $f_1(x)+o(1)$ uniformly. For two or more parts, induct on their number. Each proper nonempty product on the right has CDF pairing of the form $\alpha$ times a bounded multiple of the uniformly continuous $f_1$ plus $o(\alpha)$ uniformly. Its signed mass on the averaging interval is consequently $o(\alpha)$ and the average tends to zero. Returning to the left endpoint costs $O(\alpha\sqrt\eta)$ by the local moments. Send $n\to\infty$ first and then $\eta\downarrow0$. This proves
$$
a_{W_\rho}(x)=
\begin{cases}
-2d\alpha b g^{(d-1)/2} f_1(x)+o(\alpha),&\rho=(d),\\
o(\alpha),&\text{at least two parts}.
\end{cases}
\tag{9}
$$
Inserting (9) into (7) proves (1), since $V_{(d)}=2d g^d$ and $n^{-1/2}=o(\alpha)$. For the fourth pair this independently recovers the [previous sign and constant](edge-permutation.md#4-checking-the-constant-and-the-limiting-law) using $\langle Q,t_4\rangle=2\sqrt{Nv_4}$, where $v_4$ there denotes the monic pair variance.

For the **mean** one can use $\mathbb E[\lambda L W_\rho]=\mathbb E[\partial W_\rho]/(2n)$ directly. Center $\lambda$ on the left. The edge inputs give $\operatorname{sd}(\lambda)=O(h\log n)$, so the error from (5) is $o(1/n)$. Only the single part has nonvanishing leading derivative expectation by (5) and (8). In (7) the pairing error is $O(n^{-(d-k+1)/2}h\log n)=o(n^{-1-(d-k)/2})$. Therefore $\mathbb E[H\lambda]=b\langle H,t_d\rangle/(n g^{(d+1)/2})+o(n^{-1-(d-k)/2})$. This avoids integrating a uniform CDF remainder over an expanding interval.

The [log-determinant comparison](determinant-edge.md#check-against-the-polynomial-formula) tests (9) independently by varying the degrees of freedom. At $p=n$, the predicted first-order coefficients of the partial sums alternate. The coupling recovers the limit from below in aspect ratio without extending (9) to growing degrees.

## 5. Checks and precedents

[Exact tests](check_sixth.py) use Narayana moments to check the linearization, energy and edge constants at five aspect ratios through degree six, and enumerate relative vertex permutations for the four cycle types of size six. A separate numerical calculation differentiates each trace by Fourier interpolation along individual coordinate rotations. Summing rotation squares checks (2) on tall, wide and square matrices. These checks cover no asymptotic remainder by themselves.

* [Gao, Han, Pan and Yang](https://arxiv.org/abs/1411.0081) and [Li, Pan, Xie and Zhou](https://arxiv.org/abs/2409.12536) study CLTs for linear spectral statistics of correlation matrices. [Kargin, Section 2](https://arxiv.org/pdf/1407.4743#page=8) connects trace cycles to Chebyshev polynomials and diagonalizes covariance for overlapping matrix models.
* Approximate generator eigenfunctions are an established method. See [Lambert, Ledoux and Webb](https://arxiv.org/pdf/1706.10251#page=9) for beta ensembles. Here the generator is on independent spheres. The diagonal terms in (2) retain the column normalization constraint.
* [Zhang, Zheng, Pan and Zhong](https://arxiv.org/abs/2009.11010) address asymptotic independence of separated spikes and spectral statistics. Here the target is a first nonzero threshold pairing at an unspiked soft edge. Key points for further comparison are the projection in (7) and the uniform signed estimate in (9). The literature search remains incomplete.
