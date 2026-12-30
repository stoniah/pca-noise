# Can the variance profile predict a conditional sign-flip edge?

**Literature comparison and candidate hand proof · 31 December 2026**

[Sign-flip shifts](edge-triangle.md) · [Fourth-order audit](edge-sign-audit.md) · [Exact tests](check_profile_edge.py)

After fixing the magnitudes, the entries have independent signs and known variances. It is natural to translate the fresh law by the change of the deterministic spectral edge for these variances. The calculation below gives a reason this almost works. The profile reproduces the leading pair, triangle and even two fourth-order shapes. It also introduces a fluctuation from individual columns. **That fluctuation is forbidden in the conditional law and is as large as the triangle.** Centering the profile edge by its expectation leaves the problem intact.

## 1. Comparison

Let $U$ have $p$ independent uniform unit columns in $\mathbb R^n$, $g=p/n\to\gamma\in(0,\infty)$, $q=\sqrt g$, $b=(1+q)^2$, $\sigma=b^{2/3}g^{-1/6}$ and $h=\sigma n^{-2/3}$. Put $s_{ai}=U_{ai}^2$, $d_{ai}=s_{ai}-1/n$, and write $d_i$ for column $i$. For a nonnegative variance matrix $s$, set
$$
 W=\begin{pmatrix}0&s\\s^\top&0\end{pmatrix},\qquad
 \sqrt{L(s)}=\inf_{x>0}\max_j\{1/x_j+(Wx)_j\}
 =2\max_{\pi\in\Delta}\sum_j\sqrt{\pi_j(W\pi)_j}.
 \tag{1}
$$
Here $\Delta$ is the probability simplex. This is precisely [Bandeira, Boedihardjo and van Handel, Lemma 3.2](https://arxiv.org/pdf/2108.06312#page=14), applied to the symmetric dilation. It is the free norm, squared for Gram eigenvalue units. At the flat profile $L=b$. We compare this particular predictor to the conditional law. No accuracy theorem for a matrix with a deterministic variance profile is assumed.

Use $D,E$ in the [pair and triangle convention](edge-sign-profile.md#1-statement). More explicitly, with ordered distinct column labels indicated by a prime,
$$
\begin{aligned}
 hD&=\frac{b}{nq^3}\frac{p(n+2)}{(n-1)(p-1)}
       \sum_{i,j}'d_i^\top d_j,\\
 hE&=\frac{b}{nq^4}\frac{6g^3}{v_T}
       \sum_{i,j,k}'\sum_a d_{ai}d_{aj}d_{ak},\\
 Z&=\frac{b}{nhq^3}\sum_i\left(\sum_a U_{ai}^4-\frac3{n+2}\right).
\end{aligned}
$$
Here $v_T=36\binom p3 (2/[n(n+2)])^3 (n-1)(n+2)(n-2)(n+4)/(8n)$ is the triangle variance. Both finite factors multiplying the distinct sums are $1+O(1/n)$. Write $\widetilde O$ for a bound allowing a fixed power of $\log n$. The proposed comparison is
$$
 \delta:=\frac{L(s)-\mathbb E L(s)}h
   =D+E+Z+\widetilde O_{L^2}(n^{-11/6}),\qquad
 n^{4/3}\|Z\|_2\ \longrightarrow\
 c_\gamma=\frac{\sqrt{24}\,b_\infty}{\sigma_\infty\gamma}.
 \tag{2}
$$
The three displayed terms are mutually orthogonal. In particular $\|Z\|_2/\|E\|_2\to 1/\sqrt{2\gamma}$ by the [projected triangle variance](edge-triangle.md#3-which-harmonics-can-contribute). Section 5 compares individual fourth-order components of the error.

Let $F$ be the exact CDF of $X=(\lambda_{\max}(U^\top U)-b)/h$ and $F^*$ its exhaustive sign-flip CDF given $U$. For any smooth increasing $\psi$ from 0 to 1 with bounded first two derivatives and $\psi'>0$, the proposed obstruction is
$$
 \liminf n^{4/3}
 \left\|\sup_x|F^*(x)-F(x-\delta)|\right\|_2
 \ \ge\ c_\gamma\,\liminf\mathbb E\psi'(X)>0 .
 \tag{3}
$$
This concerns translation by the centered edge alone. A profile-dependent change of distribution shape or the best freely fitted location and slope is a different question. Equations (2)–(3) do not use the candidate expansion of the sign CDF.

### Why the single-column test works

For every fixed column $u_i$, averaging over the other columns and the signs gives back $F$. Indeed the remaining columns are still independent uniform directions and a common rotation takes any fixed signed unit vector to any other. Thus $F^*-F$ is exactly orthogonal to every centered function of one column. The same applies to the conditional mean of $\psi(X)$ after flips. A finite check of this distinction is
$$
 \mathbb E_{\rm flip}\operatorname{tr}[(U_*^\top U_*)^2]
 =p+\frac{p(p-1)}n+\|d\mathbf1\|^2-\sum_i\|d_i\|^2,
$$
where $U_*$ has the new signs. The diagonal is fixed. The last subtraction removes precisely the random part responsible for $Z$ after scaling.

To prove (3), integrate the CDF discrepancy against $\psi'$ and project the resulting scalar onto $Z/\|Z\|_2$. The translated fresh expectation is $G(\delta)$, $G(y)=\int\psi(x+y)\,dF(x)$. By (2) we can replace $\delta$ by $D+E+Z$ in $G$ at cost $o_{L^2}(n^{-4/3})$. For these bounded-degree spherical polynomials the fourth norms are at most a fixed multiple of the second norms by the Gaussian lift in Section 4. Hence Taylor expansion after the replacement costs $O_{L^2}(n^{-5/3})$. The projection onto $Z$ leaves $G'(0)\|Z\|_2$ in absolute value.

Only tightness of $X$ is needed for positivity. For $\gamma<1$ see [Bao, Pan and Zhou, Theorem 1.2](https://arxiv.org/pdf/1110.5208#page=3). For all comparable dimensions one can use [Ma, Yu and Zhou, Theorem 2.11](https://arxiv.org/pdf/2612.24223#page=9) with $N=p$, $x_i=\sqrt n\,u_i$, $\Sigma=I$. Their length labels are constant. The quadratic form condition (1.2) follows by dividing a Gaussian quadratic form with the trace part removed by $\|G_0\|^2/n$ for a standard Gaussian vector $G_0$. Gaussian moments bound the centered form on the Frobenius scale. The identity population has a regular right edge $(1+\sqrt{n/p})^2$ in their normalization. Multiplication by $p/n$ restores $b$. This invocation concerns only the fresh law.

## 2. Expanding the correct critical point

For fixed $d$ with zero column sums, consider $s=\mathbf1\mathbf1^\top/n+e d$. Put
$$
 r=d\mathbf1,\quad m_k=n^{-1}\sum_a r_a^k,\quad R=n^{-1}\|d^\top r\|^2,\quad
 C_q=-\frac{9q^2+6q+9}{4q^2}.
$$
The local Taylor polynomial of $L$ through fourth order is
$$
 Q(e)=b+\frac{b}{q^3}e^2 m_2+\frac{b}{q^4}e^3m_3
       +\frac{b}{q^5}e^4(m_4+2R+C_qm_2^2).
 \tag{4}
$$
A Taylor expansion at fixed size by itself gives no justification for setting $e=1$ for the random profile. Sections 3–4 address that step.

Write $x=(u,v)$ in (1), with $n$ row entries and $p$ column entries. In this calculation $u$ denotes a resolvent vector. The equations $1/x+Wx=t\mathbf1$ imply, on multiplying by $x$ and summing each block,
$$
 g\bar v=\mu+(g-1)/t,\qquad \mu=\bar u .
$$
Bars denote block averages. For free $t,\mu$ near $t_0=1+q,1$ put $z=(t-\mu-(g-1)/t)^{-1}$ and $w=(t-\mu)^{-1}$. Solve the regular equations
$$
 u=(z^{-1}-e d v)^{-1},\qquad
 v=(w^{-1}-e d^\top u)^{-1},\qquad
 F_0(t,\mu,e)=\bar u-\mu .
 \tag{5}
$$
All vector inversions are entrywise. Requiring $F_0=0$ suffices. Subtract the two block sums in (5) after multiplication by the respective solutions, then divide by $t-\mu$ to recover the displayed identity for $\bar v$.

At $e=0$, $F_0=z-\mu$. At the base point $z=1,w=1/q$, the value and $\mu$ derivative vanish while $F_{0,t}=-a$, $a=2q/t_0$, and $F_{0,\mu\mu}=2$. The equations $F_0=F_{0,\mu}=0$ thus specify a regular implicit system for the critical point. At this point $y=(u_\mu,v_\mu)$ solves
$$
 (W-\operatorname{diag}(x^{-2}))y=0 .
$$
Indeed the block identities hold to first order at fixed $t$ since both $F_0$ and its derivative vanish. At the flat profile $y=(\mathbf1,q^{-2}\mathbf1)$, so it remains positive locally. The convex function $\sum_j y_j(1/x_j+(Wx)_j)/\sum_j y_j$ of $x$ with weights held fixed is stationary here and equals $t$. It lower bounds the maximum in (1), with equality at the solution. This proves $L=t^2$ and avoids guessing which critical point to use.

Expansion of (5) gives
$$
 F_0=z-\mu+e^2 z^3w^2m_2+e^3z^4w^3m_3
       +e^4z^5w^4(m_4+2R)+O_d(e^5).
 \tag{6}
$$
A second way to see the coefficients uses the plane-tree recursion of [Erdős and Mühlbacher, Lemma 2.2](https://arxiv.org/pdf/1802.05175#page=7). Expanding the geometric series at each vertex orders its children. Each row or column vertex contributes $z$ or $w$ to the power one plus its number of children. Each edge contributes $e d_{ai}$. With a row root and $k$ edges the scalar factor is $e^k z^{k+1}w^k$. Sum all labelings, allowing repetitions, then divide by $n$. Any row of degree one, even the root after averaging, sums to zero. At two and three edges only a row star survives. At four edges there is a row star and a path with two possible orders of the branches at its row root. This gives the factor two. See also [Zhu, Theorems 8.2–8.3](https://arxiv.org/pdf/1806.11246#page=22) for the Gram moment and integral equations.

For clarity, let $t_j,\mu_j$ be ordinary series coefficients of the critical solution. The linear terms vanish and
$$
\begin{aligned}
 t_2&=m_2/(a q^2),& t_3&=m_3/(a q^3),&
 \mu_2&=-(1/2+1/q)m_2/q^2,\\
 a t_4&=(a^2+(g-1)/t_0^3)t_2^2
       -(3a+2/q)m_2t_2/q^2-\mu_2^2+(m_4+2R)/q^4 .
\end{aligned}
$$
The $-\mu_2^2$ combines the $\mu$ terms by stationarity. Squaring $t$ includes $t_2^2$ and yields (4).

## 3. Reaching the observed profile

Throughout this section $g$ lies in a fixed compact subinterval of $(0,\infty)$. Put $\rho=n^{-1/2}\log^3 n$. With probability $1-O_A(n^{-A})$ for every fixed $A$,
$$
 \|d\|_{\rm op}\le\rho,\qquad
 \|r\|_\infty\le\rho,\qquad
 \max_{ai}|U_{ai}|\le n^{-1/2}\log n .
 \tag{7}
$$
For the first inequality represent $d$ as the projection perpendicular to $\mathbf1$ on the left of the matrix of independent $G_{ai}^2-1$, followed by division by the Gaussian column sums of squares. Those denominators are at least $n/2$ with overwhelming probability. Truncate the centered squares at $\log^2 n$, recenter with a superpolynomially small change, and apply rectangular matrix Bernstein with variance parameter $O(n)$ and threshold $\sqrt n\log^2 n$. For the row sums use scalar Bernstein across columns, with individual variance $O(n^{-2})$ and truncation at $O(\log^2 n/n)$. The coordinate bound and both truncation estimates follow by the Gaussian representation. Constants in these intermediate bounds are absorbed by the logarithms in (7).

On (7) the absolute row and column sums of $d$ are bounded by $2g+\rho$ and $2$. Also
$\|dd^\top\|_{\infty\to\infty}\le\sqrt n\,\rho^2=o(1)$.
For $|e|\le 2$ and $t,\mu$ in a small fixed complex neighborhood, eliminate $v$ in (5) and iterate the row map. At $u=z\mathbf1$ it differs from $z\mathbf1$ by $O(\rho)$ in sup norm. On a ball of radius $K\rho$ about that point its derivative is
$$
 e^2\operatorname{diag}(u_{\rm new}^2)d\operatorname{diag}(v^2)d^\top.
$$
Here $v=w\mathbf1+O_K(\rho)$ uniformly, so splitting off $w^2 I$ makes the derivative norm $O_K(\sqrt n\rho^2+\rho)=o(1)$. Choose $K$ large and then $n$ large. This proves uniform analytic solvability by contraction, with both vectors within $O(\rho)$ of their constant values. On smaller neighborhoods Cauchy estimates give the same bounds on any fixed number of $t,\mu$ derivatives of their differences.

For vectors write $|x|_2=\|x\|_2/\sqrt n$ in either block. The following bookkeeping is in this norm. With $s_0=e d^\top(u-z\mathbf1)$ and $l=e d v$,
$$
\begin{gathered}
 |s_0|_2=O(\rho^2),\quad |v-w\mathbf1|_2=O(\rho^2),\quad
 |l-e w r|_2=O(\rho^3),\\
 v=w\mathbf1+e^2 z^2w^3 d^\top r+O_{|\,\cdot\,|_2}(\rho^3),\\
 l=e w r+ e^3 z^2 w^3 dd^\top r+O_{|\,\cdot\,|_2}(\rho^4).
 \tag{8}
\end{gathered}
$$
Indeed $u-z\mathbf1=e z^2 w r+O_{|\,\cdot\,|_2}(\rho^2)$ and $|s_0^2|_2\le\|s_0\|_\infty |s_0|_2$. Now $\bar l=0$ exactly. In $\overline{l^2}$ the cross term from (8) is $2e^4z^2w^4R$. In the third and fourth powers the substitution $l\mapsto ewr$ costs $O(\rho^5)$ or less by the sup bounds. Expanding $u=z/(1-zl)$ therefore proves (6) **with remainder $O(\rho^5)$ for $|e|\le 2$**, including its derivatives on smaller neighborhoods.

The two critical equations are a uniformly $O(\rho^2)$ perturbation in $C^1$ of the flat equations with uniformly invertible Jacobian at the base. Iterating with that fixed inverse on a sufficiently large $O(\rho^2)$ ball gives the nearby solution. Positivity of $x,y$ for real $0\le e\le1$ follows from the uniform derivative bounds. Substituting (6) as in Section 2, using $m_j=O(\rho^j)$ and $R=O(\rho^4)$, now gives $L(s)=Q(1)+O(\rho^5)$. The trivial trial $x=\mathbf1$ bounds $L(s)$ polynomially everywhere on the product of spheres, so the exceptional event is negligible in every fixed moment.

## 4. Centering and the error one order further

For the three quartic polynomials $m_4,R,m_2^2$, the Frobenius norms of their gradients in $d$ are $O(\rho^3)$ on (7). For example
$$
 \nabla_d R=\frac2n\left[r(d^\top r)^\top+(dd^\top r)\mathbf1^\top\right].
$$
Passing to $U$ costs at most $2\max|U_{ai}|$. By the product spherical Poincaré inequality with constant $1/(n-1)$ each centered polynomial has second norm $\widetilde O(n^{-5/2})$. The exceptional gradients have polynomial bounds.

After centering, the quadratic term of (4) is exactly $hZ$ plus $hD$ divided by its finite factor $p(n+2)/[(n-1)(p-1)]$. The sphere moment formula
$$
 \mathbb E\prod_a U_{ai}^{2k_a}=
 \frac{\prod_a(2k_a-1)!!}{\prod_{j=0}^{\sum_a k_a-1}(n+2j)}
$$
gives $\operatorname{Var}(\sum_a U_{ai}^4)=24(n-1)/[(n+2)^2(n+4)(n+6)]$. Independence proves the constant in (2). For $m_3$, the terms on one column after centering have total second norm $O(\sqrt p\,n^{-2}/n)$. For exactly two distinct columns the kernel $\sum_a d_{ai}^2 d_{aj}$ is centered in each argument, because $\mathbb E d_{ai}^2$ is constant in $a$. Its variance is at most
$$
 \beta\,\mathbb E\sum_a d_{ai}^4=O(n^{-5}),\qquad
 \operatorname{Cov}(d_j)=\beta(I-\mathbf1\mathbf1^\top/n),\quad
 \beta=2/[n(n+2)] .
$$
Thus the two-column terms have total norm $O(p\,n^{-5/2}/n)$. For distinct labels the same covariance gives kernel variances $O(n^{-3})$ and $O(n^{-5})$ for the pair and triple, respectively. For the triple, its variance is the sum of the cubes of all entries of the covariance matrix. Different unordered supports are orthogonal. Consequently the finite factors in Section 1 cost at most $O(n^{-5/2})$ in eigenvalue units, proving (2).

For the fourth-moment step in Section 1, each distinct-column sum has a fixed number of active columns and is separately harmonic of degree two on them. The centered $\sum_a U_{ai}^4$ is the restriction of $\sum_a x_a^4-3\|x\|^4/(n+2)$, harmonic of degree four. Evaluate the homogeneous lifts at independent $N(0,I/n)$ columns. Conditional expectation given the directions multiplies each sum by a constant bounded away from zero. The squared norms change by bounded factors by support orthogonality and Gaussian radial moments. Jensen and Gaussian polynomial hypercontractivity give the asserted fourth-norm estimates.

### A stronger remainder for resolving fourth harmonics

The absolute error from Section 3 is too large to compare the fourth-order random terms. The proposed sharper centered estimate is
$$
 \|(L-Q(1))-\mathbb E(L-Q(1))\|_2=\widetilde O(n^{-3}).
 \tag{9}
$$
Here is the derivative argument. Denote subtraction of the row mean by a superscript $\circ$. Differentiate the original vector equations at the critical solution in any column-centered direction $H$ of $d$, keeping $e$ fixed. Since the Jacobian $W-\operatorname{diag}(x^{-2})$ is symmetric, multiplication by $y^\top$ eliminates the derivative of $x$. Hence a representative of the gradient of $L$ in this subspace is
$$
 \frac{2et}{\mathbf1^\top y}
       \big[(u_\mu)^\circ v^\top+u^\circ(v_\mu)^\top\big].
 \tag{10}
$$
Local smooth dependence used here follows from the strict contraction and invertible critical Jacobian. At $e=1$ the observed profile has strictly positive entries almost surely.

At fixed $t,\mu$ the necessary expansion, in the norm of (8), is
$$
 u=z\mathbf1+e z^2w r+e^2z^3w^2 r^2+
 e^3 z^4w^3(r^3+dd^\top r)+O_{|\,\cdot\,|_2}(\rho^4).
$$
The powers of $r$ are entrywise. This follows by expanding in $l$ and bounding the quadratic cross term by $O(\rho)|l-ewr|_2$. It holds also after partial differentiation in $\mu$ by Cauchy estimates. Use (8) for $v$ and its derivative. The two centered row vectors in (10) start at order $\rho$, so the column vectors are needed only through order $\rho^2$. Likewise in $t$, $\mu$ and $\mathbf1^\top y/n$, keeping the constant and quadratic terms with error $O(\rho^3)$ suffices. For the first two use the critical expansion, for the last sum the vector expansions after partial differentiation. None has a linear term. In particular $\mathbf1^\top y/n=2+O(\rho^2)$.

These substitutions give the Taylor coefficients through $e^4$ of (10) with Frobenius error $O(\rho^4)$ at $e=1$, since $\|ab^\top/n\|_F=|a|_2|b|_2$. By local analyticity at $e=0$ those coefficients are exactly the restricted gradient of (4). For the exceptional set, the simplex formula (1) shows $\sqrt{L}$ is 2-Lipschitz in $U$ in Frobenius norm. Apply the reverse triangle inequality to each weighted row norm, then Cauchy–Schwarz with $\sum_j\pi_j=1$. Indeed for the amplitude dilation difference $A$ the resulting sum $\sum_{ij}\pi_j A_{ij}^2$ is at most $\|U-U'\|_F^2$ since both blocks use weights from the same simplex. Thus the weak gradient of $L$ is polynomially bounded globally. The tangent derivatives of $d$ on the spheres are column-centered, so the same Poincaré argument applied to the difference gives (9).

## 5. The star and path comparison

Let $\Pi$ project onto the sum of columnwise spherical harmonic spaces of multidegrees $(2,2,2,2)$ and $(4,2,2)$, including all choices of columns. With $P$ denoting sign averaging and $J,B$ as in the [fourth-order audit](edge-sign-audit.md#1-statement), the proposed match is
$$
 \Pi L=\frac b{nq^5}(PJ+2PB/\sqrt n)+\widetilde O_{L^2}(n^{-3}).
 \tag{11}
$$
This compares the actual profile functional on these spaces with $hL_4$ from that draft. It does not derive the CDF coefficient or the curvature correction. In particular (11) says nothing about the remaining pair term at this precision.

By (9) it suffices to project $Q(1)$. Terms of degree less than eight in $U$ disappear. Since $m_2$ has degree at most four, $\Pi m_2^2=\Pi(m_2-\mathbb E m_2)^2$. Its norm is $O(n^{-3})$ by the pair and single-column fourth-moment estimates. In $m_4$, the distinct columns give $PJ/n$. Three columns, one repeated, give terms with kernel
$\sum_a d_{ai}^2 d_{aj}d_{ak}$.
Before projecting the center, the second moment is bounded by $\beta^2\mathbb E\sum_a d_{ai}^4=O(n^{-7})$. Indeed the covariance of the vector $(d_{aj}d_{ak})_a$ has entries equal to the squares of the covariance entries for $d_j$, with row sums at most $\beta^2$. After projection, different centers or leaf sets are orthogonal. Counting $O(p^3)$ choices with bounded multiplicities and dividing by $n$ gives an $O_{L^2}(n^{-3})$ contribution.

Finally
$$
 nR=\sum_{i,j,k}(d_i^\top d_j)(d_i^\top d_k).
$$
Only distinct triples survive. The degree-four projection in the repeated center $i$ subtracts
$$
 \beta d_j^\top d_k+\frac4{n+4}\sum_a d_{ai}d_{aj}d_{ak}
$$
from each product. The first is its conditional mean. For the second, pair against $u_i^\top A u_i$ for any traceless symmetric $A$. The sixth spherical moment gives $8\operatorname{tr}(\operatorname{diag}(d_j d_k)A)/[n(n+2)(n+4)]$, with entrywise product inside the diagonal. Divide by the quadratic covariance $\beta$ to obtain the stated multiplier. Thus $\Pi R=PB/(n\sqrt n)$ exactly. This proves (11).

## 6. How close are earlier results?

The search included free norms, vector Dyson equations, rooted plane trees, injective forests, sparse covariance corrections, random centering, conditional Tracy–Widom laws, sign resampling and parallel analysis. These are the closest overlaps I found.

| Prior result | What it explains here | What would still be needed |
| --- | --- | --- |
| [Bandeira, Boedihardjo and van Handel, Lemmas 2.4 and 3.2](https://arxiv.org/pdf/2108.06312#page=14), building on Lehner | Both extremal formulas in (1), including the simplex dual. | An expansion for random column-normalized squares at precision finer than individual root fluctuations. |
| [Alt, Erdős and Krüger, (1.3)–(1.4)](https://arxiv.org/pdf/1606.07353#page=2) and [Ding and Yang, (III.1), Theorem III.2](https://arxiv.org/pdf/2008.04166#page=6) | Gram linearization, deterministic equivalent and, under hypotheses, a Tracy–Widom law at a variance-dependent edge. | The observed profile fails even the fixed upper bound of [Assumption II.1(A2)](https://arxiv.org/pdf/2008.04166#page=4) with high probability. The maximum in a single Gaussian-normalized column already has $n\max_a s_{ai}$ growing like $2\log n$. Even an applicable weak limit would not give (2) or (3). |
| [Inhomogeneous edge universality I, Remark 1.2](https://arxiv.org/pdf/2508.17838#page=6) and [II, Definition 1.1(A2)](https://arxiv.org/pdf/2604.20215#page=4) | Markov chain methods compare edge statistics across structured variance profiles. | The variance dilation in (1) has column-block row sums 1 and row-block row sums $g+r_a$. Even for $g=1$ the symmetric Markov condition fails almost surely. Making those sums exactly 1 would remove the profile displacement under study. |
| [Erdős and Mühlbacher, Lemma 2.2](https://arxiv.org/pdf/1802.05175#page=7) and [Zhu, Theorems 3.2 and 8.2](https://arxiv.org/pdf/1806.11246#page=22) | The basic tree recursion and graph homomorphism sums are classical. A centered bipartite input in (5) explains the short list of shapes. | Moving the critical point contributes the disconnected $C_qm_2^2$ term. Repeated labels have to be resolved at fluctuation scale. |
| [Lee, (4.55) and Remark 4.17](https://arxiv.org/pdf/2108.11634#page=32) and [Huang and Yau, Definition 2.2, (2.7), Proposition 2.4](https://arxiv.org/pdf/2206.06580#page=7) | A close conceptual precedent for the random edge. In (2.7), weight one gives a centered entry square, labels are distinct and each tree contributes one inverse dimension. Higher weights use even powers. | Sparse symmetric matrices, with a different self-consistent polynomial. Injective labels already suppress some collisions present in (6). The [edge universality theorem](https://arxiv.org/pdf/2206.06580#page=6) compares expectations after random centering. It does not estimate an exhaustive conditional CDF given all magnitudes. |
| [Hwang, Lee and Schnelli, Theorem 2.10 and discussion](https://arxiv.org/pdf/1806.03186#page=6) | A deterministic fourth-cumulant location correction can matter for Tracy–Widom inference. | Here a centered random one-column effect survives even after subtracting the mean profile edge. |
| [Ma, Yu and Zhou, Definition 2.7, Theorem 2.11 and Proposition 2.12](https://arxiv.org/pdf/2612.24223#page=7) | Particularly close in formulation. They condition on discretized observation lengths and use the resulting second moments in a matrix equation for the empirical edge. | The labels are constant on spheres. Conditioning instead on every magnitude would give diagonal second moments $n\operatorname{diag}(s_i)$. After restoring the Gram normalization their equation then gives our Dyson system, but their conditioning theorem does not authorize that substitution. |
| [Hong, Sheng and Dobriban, Theorems 3.1 and 3.5](https://arxiv.org/pdf/2012.02985#page=6) and [Hu, Wang, Zhang and Zhou, Theorem 2.6](https://arxiv.org/pdf/2301.11718#page=6) | Sign preservation under symmetry and consistency, and a quantitative edge comparison in sampling without replacement with a permutation application. | Conditional magnitudes and the signed error relative to a fresh spherical CDF require a different comparison. |

The two computational references checked were the documented interfaces of [FlipPA.jl](https://github.com/dahong67/FlipPA.jl) for sign-flip rank estimation and [EigenEdge](https://github.com/dobriban/EigenEdge) for the population spectral forward map. This was not an exhaustive code search. [Klartag's single-sphere projection](https://arxiv.org/pdf/math/0312064#page=8) and [Le Minh’s connected graph limit, Lemma 3.5](https://arxiv.org/pdf/2401.07876#page=15) are further reasons to avoid attributing novelty to projection or graph normality alone.

The narrow questions for further checking are the fluctuation comparison (2), its consequence (3) and the projected match (11). The closest apparent analogies already contain the variational problem, tree expansions and random shifts. I found no basis for a priority claim.

## 7. Checks and finite limitations

```sh
python3 -B check_profile_edge.py
python3 -B profile_edge_test.py
```

The [standard-library check](check_profile_edge.py) bypasses the scalar reduction (5). It solves $x(t-Wx)=1$ and $y(t-Wx)-x(Wy)=0$ coefficient by coefficient, normalizing the row sum of $y$ to $n$. These are entrywise products. The Jacobian at the flat profile must be nonsingular for the rational solver to succeed. Fifteen examples at $q=1/2,2/3,1,3/2,2$ give (4) exactly. The same solutions verify (10) through fourth order in one centered direction per example by exact interpolation of (4). The check requires rational types on both sides, including contributions from zero coefficients. The check also computes 100 sphere moment cases and exhausts 512 sign matrices for the second trace. These are finite calculations. The uniform estimates and the harmonic comparison are hand arguments.

The [optional NumPy experiment](profile_edge_test.py) computes $L$ from (1) without using the expansion. For positive simplex weights take $x_j=\sqrt{\pi_j/(W\pi)_j}$, multiply the weights by $1/x+Wx$ and renormalize. The two sides of (1) give a check on each iterate regardless of convergence theory. The largest observed gap between the squared bounds was at most $10^{-12}$ in floating point. The iteration cap had to be increased from 500 to 5,000. No samples were dropped.

For each shape, 256 independent matrices were drawn. Regress $Y=L-h(D+E)$ on $hZ$ with an intercept. Parentheses are approximate standard errors from the empirical influence function. The next column is the sample standard deviation of $Y-hZ$ divided by that of $hZ$.

| Shape | Slope, predicted limit 1 | Relative residual SD | $n^3$ times SD of $L-Q(1)$ |
| --- | ---: | ---: | ---: |
| 64 × 32 | 1.372 (0.177) | 2.642 | 2623.40 |
| 128 × 64 | 1.138 (0.094) | 1.441 | 2404.71 |
| 256 × 128 | 1.074 (0.031) | 0.555 | 1086.06 |
| 512 × 256 | 1.036 (0.022) | 0.334 | 526.73 |
| 128 × 128 | 1.211 (0.074) | 1.094 | 981.39 |
| 64 × 128 | 1.567 (0.286) | 3.279 | 1692.10 |

Even at 512 × 256 the unexplained fluctuation is about one third of the single-column term. The large numbers in the last column make (9) unsuitable as a small-sample tolerance. The experiment checks a variance-profile calculation only. It never simulates the extreme eigenvalue or tests the CDF asymptotics. A separate audit should target the uniform expansion of the derivative in (10), and the lower-degree components of the fourth-order polynomial before using it as a calibration.
