# A second scale for nearly singular Gaussian magnitudes

**Candidate hand proof and literature comparison · 31 December 2026**

[Prior work](folded-prior.md) · [Fixed-factor theorem and earlier counterexample](folded-factors.md#6-two-limits-on-interpretation) · [Calculator](folded_negative.py) · [Exact checks](check_folded_negative.py) · [Numerical diagnostics](folded_negative_test.py)

One direction has very small variance. Independent signs hide which direction it is. There are $2^{p-1}$ possibilities per row. When the smallest eigenvalue is exponentially small, two draws of the **same** hidden direction make a contribution to likelihood variance comparable to, or much larger than, all the pairwise correlations combined.

The classical Poisson limit for small signed sums explains what one sees with a fixed number of rows. The question here is how many **independent** rows reveal a signal when the one-row law itself approaches independence. The results below are for a specified alternative. They impose no computational restriction on the test.

## 1. Claim for growing row count

Let $p\ge3$ tend to infinity and $0\le\lambda\le1$. In each independent row take a centered real Gaussian with correlation
$$
R=(1+r)I-r\mathbf 1\mathbf 1^\top,\qquad
\alpha=1-\lambda,\qquad r=\frac{\alpha}{p-1}.
$$
The eigenvalues are $\lambda$ once and $1+r$ otherwise. Observe the coordinatewise absolute values. Let $P$ denote the law for $n$ rows and $Q$ the corresponding law under independence. We can attach fresh independent fair signs without changing total variation. All signs are refreshed separately in each row.

Put $M=2^{p-1}$ and define
$$
\begin{aligned}
D^2&=\binom p2 r^4,\qquad t_j=\alpha^j+(p-1)r^j\quad(j=2,4),\\
U&=\frac1M\left[
 (1-r^2)^{-(p-1)/2}\{\lambda(2-\lambda)\}^{-1/2}
 -1-\frac{t_2}{2}-\frac{t_4}{4}-\frac{t_2^2}{8}\right],\\
V&=D^2+U,\qquad G(h)=2\Phi(h/2)-1.
\end{aligned}
\tag{1}
$$
Here $U\ge0$ is the part of the same-direction contribution above order four in $\alpha$. At $\lambda=0$ set $U=\infty$.

**Proposed theorem.** Along every sequence $p,n\to\infty$,
$$
\|P-Q\|_{\rm TV}=G(\sqrt{nV})+o(1).
\tag{2}
$$
For $nV\to h^2<\infty$ the log likelihood under $Q$ tends to $N(-h^2/2,h^2)$ and the laws are mutually contiguous. The one-row chi square may replace $V$ in (2). There is no prescribed relation between $p$ and $n$.

* If $\lambda$ stays bounded below by a positive constant, $U=O(\alpha^6/M)$, negligible beside $D^2$ whenever $\alpha>0$. This recovers the [fourth-power curve](folded-factors.md) on this family with growing real factor count. It leaves the general bounded-below case open.
* If $\lambda\to0$ through positive values, the two contributions satisfy
$$
D^2\sim\frac1{2p^2},\qquad U\sim\frac1{M\sqrt{2\lambda}} .
$$
  They are comparable at $\lambda\asymp p^4/M^2$. For $n=o(p^2)$ growing, the additional transition occurs at $\lambda\asymp(n/M)^2$. For instance at $n=p$ and $\lambda=(p/M)^2$, (2) gives limiting TV $G(2^{-1/4})\simeq0.32584$, although $nD^2\to0$.
* The previous counterexample used $\epsilon=e^{-6p}$ and $R=(I-(1-\epsilon)uu^\top)/(1-(1-\epsilon)/p)$ with $u=\mathbf1/\sqrt p$. Its smallest eigenvalue is $\epsilon/(1-(1-\epsilon)/p)$, far below even the one-row scale $M^{-2}$. At $\lambda=0$ the magnitude distribution lies on a finite union of hyperplanes of null probability zero for every $p$.

The small-eigenvalue obstruction here requires high real factor count. The [literature comparison](folded-prior.md#2-a-closer-precedent-for-the-factor-model) explains why an algebraic one-factor representation with an imaginary column would not justify conditioning on one real factor.

## 2. A fixed number of rows from an earlier theorem

Write $u_\sigma=\sigma/\sqrt p$ for a sign vector modulo overall sign. Under $Q$ after attaching signs let $x\sim N(0,I_p)$. The one-row likelihood ratio for $\lambda>0$ is
$$
L(x)=(1+r)^{-(p-1)/2}
 e^{r\|x\|^2/(2(1+r))}
 \frac1{M\sqrt\lambda}
 \sum_\sigma
 e^{-(\lambda^{-1}-(1+r)^{-1})(u_\sigma^\top x)^2/2}.
\tag{3}
$$
This follows by diagonalizing the covariance of each mixture component. Its distinguished eigenvector is $u_\sigma$. The formula is invariant under every coordinate sign change.

Suppose $M\sqrt\lambda\to\tau\in(0,\infty)$. By [Borgs, Chayes, Mertens and Nair, Theorem 2.2 at zero energy and (3.1)](https://arxiv.org/pdf/cond-mat/0501760#page=4), the points $M|u_\sigma^\top x|$ converge locally to a Poisson process $\Pi$ on the positive half-line with intensity $\sqrt{2/\pi}\,dy$. Their unit-intensity spacing is $\sqrt{\pi/2}/M$ for the original absolute projections. The Gaussian summands satisfy their density and moment hypotheses. The zero-energy result has earlier precedents discussed there, including [Borgs, Chayes and Pittel](https://www.microsoft.com/en-us/research/wp-content/uploads/2016/11/Phase-Transition-and-Finite-size-Scaling-for-the-Integer-Partitioning-Problem.pdf).

Consequently under $Q$,
$$
L\ \Rightarrow\ Z_\tau=\frac1\tau\sum_{y\in\Pi}e^{-y^2/(2\tau^2)},\qquad
\mathbb E Z_\tau=1,\quad \operatorname{Var}Z_\tau=\frac1{\sqrt2\,\tau}.
\tag{4}
$$
Indeed the first two factors of (3) have product tending to one in probability by $\|x\|^2/p\to1$. On bounded intervals the weights converge uniformly. Beyond $B$ the expected weighted sum without the radial factor is bounded by $C_\tau\int_B^\infty e^{-c_\tau y^2}dy$ using the density of each projection separately. The Poisson moments follow by integrating the weight and its square.

For any fixed $n$, TV therefore tends to $\mathbb E(1-\prod_{i=1}^n Z_{\tau,i})_+$ with independent copies. The integrand is bounded and continuous. If $M\sqrt\lambda\to0$, a single row separates. Under the alternative one of the absolute projections has law $\sqrt\lambda |N(0,1)|$. Under the null the probability that any is below $b\sqrt\lambda$ is at most $\sqrt{2/\pi}\,bM\sqrt\lambda$. Take $b\to\infty$ slowly. If $M\sqrt\lambda\to\infty$, fixed-row TV tends to zero by the second moment below.

Equation (4) is a corollary of prior work. It does not justify replacing $Z_\tau$ by a Gaussian at a moving $\tau$, or multiplying an unquantified one-row approximation by $n$.

## 3. Exact second moment and the collision term

Let $\chi^2=\mathbb E_Q(L-1)^2$ for one row, $p\ge3$. At Hamming distance $k$ between two unrestricted signs put $q=1-2k/p$. Gaussian integration gives the kernel
$$
\begin{aligned}
K(q)&=(1-r^2)^{-(p-2)/2}
 [(1+(p-1)r^2)^2-p^2r^2q^2]^{-1/2},\\
1+\chi^2&=2^{-p}\sum_{k=0}^p\binom pk K(1-2k/p).
\end{aligned}
\tag{5}
$$
To derive it, the two perturbations of identity are $\Delta_i=rI-pr u_i u_i^\top$. Each has operator norm $\alpha<1$. The product integral is $\det(I-\Delta_1\Delta_2)^{-1/2}$. The orthogonal complement of the two directions contributes $1-r^2$ per dimension. The determinant on their span is the bracket above, with collinear cases by continuity. Equivalently the bracket is $(1-r^2)\lambda(2-\lambda)+4r^2k(p-k)$, the stable form used by the [calculator](folded_negative.py). Both endpoints together have weight $1/M$.

We claim uniformly for $0<\lambda\le1$,
$$
\chi^2=D^2+U+8\binom p3 r^6
 +O(\alpha^6/M+\alpha^8/p^4).
\tag{6}
$$
In particular $\chi^2=V+O(D^2/p)$.

**Low orders.** For fixed $p$ the likelihood is square integrable and its orthogonal Hermite coefficients follow from the generating function $\mathbb E\exp(t^\top X-\|t\|^2/2)=\exp(t^\top\Delta t/2)$ before sign averaging. At Gaussian degree $2j$ all coefficients are homogeneous of order $j$ in $\alpha$. Only even coordinate degrees remain. The margins remove the univariate terms. At degree four the projection is $S=r^2\sum_{i<j}H_2(x_i)H_2(x_j)$ with $H_2(x)=(x^2-1)/\sqrt2$. At degree six a $(4,2)$ term cannot occur because the diagonal of $\Delta$ is zero. Each triple of twos has coefficient $-2\sqrt2\,r^3$. Parseval thus gives the terms of degrees one, two and three in $z=\alpha^2$ in $1+\chi^2$ as zero, $D^2$ and $8\binom p3r^6$ respectively, with their powers of $z$ included. The power series converges for $0\le z<1$.

**Beyond low orders.** The endpoint kernel is
$$
K(1)=(1-z/(p-1)^2)^{-(p-1)/2}(1-z)^{-1/2}.
$$
It has nonnegative coefficients. Subtracting through $z^2$ and dividing by $M$ gives exactly $U$. Its $z^3$ term is $O(\alpha^6/M)$ after weighting and has already been counted in the triple term. This also proves the stated estimates on $U$ at both ends of the parameter range.

For the other overlaps we bound the tail after $z^3$. Regard (5) as a function of complex $z$. With $a=p^{-1}+q^2$, on $|z|\le c/a$ the kernel is analytic and bounded by an absolute constant for sufficiently small absolute $c$. Indeed the first factor has log bounded by $C|z|/p$ and the inner bracket differs from one by at most $C(|z|a+|z|^2/p^2)$. For $|q|$ below a sufficiently small fixed cutoff and $p$ large, this disk has radius at least two. Cauchy's estimate bounds the tail by $C z^4 a^4$ at real $0\le z<1$. The eighth moment of a mean of $p$ fair signs is $O(p^{-4})$.

Outside that cutoff, excluding the two endpoints, the probability is exponentially small and $K(q)=O(\sqrt p)$ uniformly. For $z\ge1/2$ use $4r^2 k(p-k)\gtrsim p^{-1}$ in the stable bracket, and for $z<1/2$ use the other term. The first four coefficients are uniformly bounded by the small disk estimate. The tail has the additional factor $z^4$ by using the disk again for $z$ near zero and adjusting constants away from zero. This proves (6) without assuming a lower bound on $\lambda$.

## 4. Checking that the second moment describes typical fluctuations

A large second moment can come from vanishingly rare events. For $\lambda\le1/2$ write
$$
B=\frac1{M\sqrt{\lambda(2-\lambda)}}.
$$
Here $D^2\asymp p^{-2}$ and $U=B(1+O(p^{-1}))+O(M^{-1})$. When $B$ stays bounded we claim for $m=2,3,4$,
$$
\mathbb E_Q L^m=1+\binom m2(D^2+B)
    +O(p^{-5/2}+B p^{-1/2}+B^2).
\tag{7}
$$
In particular, when $B\to0$, $\mathbb E_Q(L-1)^4=o(V)$ by cancellation of the constant and pair terms. In the rest of this section take $\lambda>0$. Constants in (7) may depend on an upper bound for $B$.

### The reduced determinant

Draw $m$ independent uniform sign directions, writing $G_{ij}=u_i^\top u_j$ for their Gram matrix. Set
$$
t=1/p,\quad c=pr,\quad b=1-(m-1)r,\quad
f=\lambda b+c,\quad \eta=c/f.
$$
Then $b>0$ for large $p$, $1-\eta=\lambda b/f$, and
$$
\begin{aligned}
\mathbb E_Q L^m
 &= C_m\,\mathbb E\det((1-\eta)I_m+\eta G)^{-1/2},\\
C_m&=(1+r)^{-((m-1)p-m)/2}\,
       b^{-(p-m)/2} f^{-m/2}.
\end{aligned}
\tag{8}
$$
Indeed the precision in the product integral is $(bI_p+(c/\lambda)\sum_i u_i u_i^\top)/(1+r)$. The determinant lemma and the $m$ Gaussian normalizations give (8). Uniformly here $f=1+O(t)$ and $C_m=1+O(t)$.

### Ordinary overlaps

Take the event that all off-diagonal entries of $H=G-I_m$ have absolute value at most $1/(2m)$. It excludes repeated directions up to sign. Its complement has exponentially small probability, though its contribution needs a separate bound. On this event expand
$$
\det(I_m+\eta H)^{-1/2}
=1+\tfrac{\eta^2}4\operatorname{tr}H^2
 -\tfrac{\eta^3}6\operatorname{tr}H^3
 +\tfrac{\eta^4}8\operatorname{tr}H^4
 +\tfrac{\eta^4}{32}(\operatorname{tr}H^2)^2
 +O(\|H\|_{\rm op}^5).
$$
The expected error is $O(t^{5/2})$ by scalar sign moments and fixed $m$. In these polynomial terms removing the indicator costs exponentially little. With $h=m(m-1)$ the expectations are
$$
\begin{aligned}
\mathbb E\operatorname{tr}H^2 &= h t,\\
\mathbb E\operatorname{tr}H^3 &= h(m-2)t^2,\\
\mathbb E\operatorname{tr}H^4 &= h(2m-1)t^2+O(t^3),\\
\mathbb E(\operatorname{tr}H^2)^2 &= h(h+4)t^2+O(t^3).
\end{aligned}
$$
A cycle of distinct directions of length $l$ has expectation $t^{l-1}$ by conditioning successively, since $\mathbb E uu^\top=I/p$. Two different squared overlaps have expectation $t^2$ even when they share one direction. A single fourth moment is $3t^2-2t^3$. For the fourth trace there are $h$ walks alternating on one edge and $2h(m-2)$ using three vertices, with all four-distinct walks costing $O(t^3)$. In the squared trace each oriented edge can repeat in two orientations.

To exhibit the cancellation from marginal normalization, let $A=(2-m)c+(m-1)c^2$ so $f=1+At-(m-1)c^2t^2$. Expanding the three logarithms gives
$$
\log C_m=-w t+u t^2+O(t^3),\quad
w=h c^2/4,\quad u=h c^3[3(m-1)c-4m+8]/12 .
$$
The determinant expectation on this event is $1+w t+v t^2+O(t^{5/2})$ with
$$
v=h\left[-c^2 A/2-(m-2)c^3/6+(2m-1)c^4/8+(h+4)c^4/32\right].
$$
The first-order terms cancel and $u+v-w^2/2=h c^4/4$. Thus the ordinary contribution is $1+\binom m2D^2+O(t^{5/2})$, since $D^2=c^4 t^2(1-t)/2$. Dropping the change to unit marginal variances would upset this cancellation.

### Coincident directions and rank loss

Group directions modulo sign. Fix a partition into $g$ classes with multiplicities $a_1,\ldots,a_g$. Its probability is $(M)_g/M^m$, with a falling factorial. Orient representatives consistently, which conjugates $G$ by a diagonal sign matrix. On class contrasts the matrix in (8) acts by $1-\eta$ with multiplicity $m-g$. On normalized class indicators the remaining block is
$$
(1-\eta)I_g+\eta\,\operatorname{diag}(\sqrt a)\, G_g\,\operatorname{diag}(\sqrt a),
$$
where $G_g$ is the Gram matrix of the representatives.

When all representative overlaps are at most $1/(2m)$ in absolute value, the latter block is bounded below by $I_g/2$. Replacing $G_g$ by identity changes its inverse square-root determinant by $O(\|G_g-I\|)$, with expectation $O(p^{-1/2})$ even conditional on distinct representatives, an event of probability tending to one. For one repeated pair its value at identity is $(1+\eta)^{-1/2}$. The pair contribution per partition is therefore
$$
\frac{1+O(p^{-1/2})}{M\sqrt{1-\eta^2}}
=B(1+O(p^{-1/2})).
$$
Here $1-\eta^2=\lambda b(f+c)/f^2=\lambda(2-\lambda)(1+O(1/p))$. There are $\binom m2$ choices. Two or more repetitions contribute $O(B^{m-g})=O(B^2)$ for bounded $B$.

A large overlap of distinct representatives costs exponentially little **only after checking the determinant**. If their rank is $d$, the product of the $d$ positive Gram eigenvalues of the full tuple is at least $p^{-d}$. Indeed it is the sum of its principal minors of order $d$, at least one of which is positive and an integer multiple of $p^{-d}$. Because $\eta$ is bounded below and $1-\eta\asymp\lambda$, (8) costs at most $C p^{d/2}\lambda^{-(m-d)/2}$. At $d=g$ the partition probability absorbs the entire small-eigenvalue factor up to $O(B^{m-g})$, leaving a polynomial times an exponentially small large-overlap probability.

For $d<g$, the probability that $g$ independent sign rows are distinct modulo sign and have rank $d$ is at most
$$
C_m'\left(\frac{2^d-1}{2^g}\right)^p .
$$
For this probability calculation use unrestricted independent signs before identifying global opposites. The columns lie in a $d$-space spanned by vertices of the fixed $g$-cube, so only finitely many spaces arise. Project injectively onto $d$ coordinates. If all $2^d$ projected signs occur in the cube section, every remaining coordinate is a linear form taking only values $\pm1$ on that whole cube. Its squared form is identically one. Comparing the pair coefficients and constant term shows the form is a signed coordinate, violating distinctness. This proves the bound, also up to a constant after conditioning on distinctness. Combining with the partition probability and the determinant bound costs at most
$$
C p^{d/2} B^{m-d}(1-2^{-d})^p .
$$
This is exponentially small. The distinct-row argument has a close precedent in [Borgs et al., Lemma 3.8, especially (4)](https://arxiv.org/pdf/cond-mat/0501760#page=17). Together these cases prove (7).

An [exact count of distinct sign classes losing rank](folded-audit.md#3-a-stress-test-outside-the-assumptions) independently checks this exceptional contribution for all four moments.

## 5. From rows to the experiment

Consider first $nV\to h^2<\infty$ with $n\to\infty$. Write $Z=L-1$. We have $\mathbb E_Q Z=0$ and $n\mathbb E_Q Z^2\to h^2$ by (6). We check the triangular-array Lindeberg condition.

* At $\lambda\le1/2$ the bound on $nV$ forces $B\to0$. Equation (7) gives $n\mathbb E_Q Z^4\to0$.
* At $\lambda>1/2$, (6) and orthogonality give $\mathbb E_Q(Z-S)^2=O(D^2/p)$, using $U=O(\alpha^6/M)$. The fourth moment of $S$ is at most $3^8D^4$ by Gaussian polynomial hypercontractivity. Thus $n\mathbb E_Q(Z-S)^2+n\mathbb E_Q S^4\to0$. This also covers $\alpha=0$, where $L=1$.

It follows that $\sum_i Z_i\Rightarrow N(0,h^2)$, $\max_i|Z_i|\to0$ in probability and $\sum_i Z_i^2\to h^2$ in probability. For the last two statements use the summed fourth moments, replacing $Z$ by $S$ on the second branch with negligible summed squared error. The log expansion now gives the claimed normal limit. Explicitly the cubic remainder is bounded on $\max_i |Z_i|\le1/2$ by $C\max_i|Z_i|\sum_i Z_i^2=o_{\mathbb P}(1)$. The limit likelihood is positive with expectation one, and the product likelihood has bounded second moment by (6). Hence mutual contiguity holds. Taking expectations of the bounded continuous deficit $(1-e^x)_+$ gives (2).

If $nV\to\infty$ but $V\to0$, retain just $\lfloor H^2/V\rfloor$ rows for any fixed $H>0$. Their TV tends to $G(H)$, so monotonicity and $H\to\infty$ give separation. If $V$ stays bounded away from zero, pass to a subsequence where $M\sqrt\lambda$ has a limit. It must be finite by (1). At zero one row separates. At a positive finite limit (4) gives one-row TV bounded away from zero by nonzero variance of the limiting likelihood. The product separates since affinity multiplies and one-row Hellinger affinity is at most $\sqrt{1-\mathrm{TV}^2}$. Subsequences give all the asserted cases.

**What the pair score misses.** For $D>0$, $nD^2\to d^2$ and $nV\to h^2<\infty$, the normalized sum $\sum_i S_i/(\sqrt n D)$ tends to $N(0,1)$ under $Q$ and $N(d,1)$ under $P$. Indeed apply the same joint triangular-array argument to the score and $Z$, using $\mathbb E_Q SZ=D^2$ for the covariance, then tilt by the limiting likelihood. The correlation with the limiting log likelihood is $d/h$ for $h>0$. At the example $n=p$, $\lambda=(p/M)^2$, a fixed normal threshold on the score has limiting power equal to size even though the optimal total error is strictly below one.

## 6. Comparisons, checks and limitations

[Perry, Wein, Bandeira and Moitra, Proposition 5.11](https://arxiv.org/pdf/1807.00891#page=28) express the second moment in a spiked Wishart experiment through the overlap of two hidden directions. In that experiment one direction is drawn for the whole sample and the covariance has an identity background with a spike. Here signs are refreshed per row, so we raise the **averaged one-row** kernel to the $n$th power. Matching the marginal variances changes the kernel itself. [Kızıldağ, (2)–(3)](https://arxiv.org/pdf/2309.15115#page=5) conditions a Gaussian vector on a small signed sum. Here the likelihood uses a Gaussian weight, including the radial factor in (3). The [fixed-row Poisson derivation](#2-a-fixed-number-of-rows-from-an-earlier-theorem) relies directly on existing theory. The proposed distinction is the growing-row comparison, where the fourth powers of correlations and coincident directions can both matter. The [literature search](folded-prior.md) is incomplete. No priority claim is made.

[Exact checks](check_folded_negative.py) compare 177 determinant formulas, including rank loss without coincidences, and use 5,036 sign arrays to check the four trace moments. For $m=2,3,4$ the cancellation in the ordinary term of (8) was checked by exact polynomial interpolation in $c$ through degree four. Separately, for 114 choices of dimension and overlap, expanding the kernel $F=P^{-1/2}$ in (5) with $2P F'+P'F=0$ checks the first four orders in $\alpha^2$, including the triple term. These finite computations do not bound the remainder.

[Direct likelihood experiments](folded_negative_test.py) use $\lambda=(n/M)^2$. The table estimates TV under $Q$ by averaging $(1-\prod_i L_i)_+$. Per dimension it uses 65,536 samples for one row and 16,384 samples for $p$ rows. Parentheses give Monte Carlo standard errors. The last two columns apply only to $n=p$.

| $p$ | TV at $n=1$ | TV at $n=p$ | $G(\sqrt{nD^2})$ | $G(\sqrt{nV})$ |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 0.3431 (0.0016) | 0.3491 (0.0027) | 0.1204 | 0.3305 |
| 10 | 0.3459 (0.0016) | 0.3550 (0.0027) | 0.1041 | 0.3408 |
| 12 | 0.3444 (0.0016) | 0.3525 (0.0026) | 0.0926 | 0.3418 |

For $n=1$ the limiting Poisson comparison at $\tau=1$ gave 0.3319 (0.0008) from 262,144 draws. Truncating the process at 10 misses expected weight below $1.6\cdot10^{-23}$ by the Gaussian tail integral. At $n=p=12$ the corrected approximation still misses by about four standard errors. The [overlap sum](folded_negative.py) gives $n\chi^2=0.80271$ there and 0.71164 at $n=p=192$, with limit $1/\sqrt2$. Neither an exact variance nor the asymptotic formula is a finite-sample certificate for TV.

```python
from decimal import Decimal
from folded_negative import row

n = p = 192
lam = (Decimal(n) / (1 << (p-1)))**2
info = row(p, lam)
print(info.pairs, info.collision, info.chi2, info.many_row_curve(n))
```

```sh
python3 -B check_folded_negative.py
python3 -B folded_negative.py
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B folded_negative_test.py
```

The first two commands use the standard library. The last uses NumPy and sums all signs for small $p$. The likelihood argument is a hand proof under review. Its rank estimate, cancellation through order $p^{-2}$ and response to unequal coordinates merit independent checks. It does not resolve a minimax problem with an unknown profile or a test of the original signed data.
