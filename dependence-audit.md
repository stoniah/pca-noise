# Can rare events defeat the edge score?

**Independent proof audit · 31 December 2026 · Hand argument under review**

[Maximal correlation claim](edge-dependence.md#1-model-and-proposed-result) · [Exact controls](check_dependence_audit.py) · [Gaussian experiment](dependence_audit_test.py)

The most delicate quantifier in [the proposed operator limit](edge-dependence.md) allows a different measurable test of the top correlation eigenvalue at every size, with only a second moment bound. A translation can move mass outside the support, where this bound says nothing. We revisit the uniform trace regression in (7) of that note. The argument here uses a differential inequality for translated second moments and **one positive kernel**. It bypasses the image of the exceptional set in a finite change of variables, high derivatives of a likelihood ratio and any differentiation of the top eigenvector.

## 1. Statement and scope

Take $p$ independent uniform unit columns in dimension $n$, $g=p/n\to\gamma\in(0,\infty)$. Couple them by column normalization of a standard real Gaussian matrix $G$ of size $n\times p$. Write
$$
 W=G^\top G/n,\quad D_0=\operatorname{diag} W,\quad C=D_0^{-1/2}W D_0^{-1/2},
 \quad b_g=(1+\sqrt g)^2,\quad \sigma_g=b_g^{2/3}g^{-1/6},\quad h=\sigma_g n^{-2/3},
$$
$$
 X=(\lambda_{\max}(C)-b_g)/h,\qquad Y=(\lambda_{\max}(W)-b_g)/h .
$$
Here $D_0$ is a diagonal matrix and $U=G D_0^{-1/2}/\sqrt n$ is the matrix of unit columns. Write $F_j$ for the centered trace of $P_j(C)$, where $P_j(x)=2g^{j/2}T_j((x-1-g)/(2\sqrt g))$ and $T_j$ here is the first-kind Chebyshev polynomial. Set $S=F_2/s_n$ with $s_n=\operatorname{sd}(\operatorname{tr}C^2)=2g+O(n^{-1})$. For the real Tracy–Widom density $f$ put $q=-f'/f$ and $q_n=q(X)-\mathbb E q(X)$.

Let $L$ be the Gaussian divergence in (2) below and $B_n=-\mathbb E[L\mid X]$. This is an auxiliary centered variable in the actual correlation experiment. Our candidate estimates are
$$
\begin{aligned}
 \left\|n^{1/3}\mathbb E[F_j\mid X]-
 \frac{2j b_g g^{(j-1)/2}}{\sigma_g} B_n\right\|_2&=O(n^{-9/100})\quad(j=2,4),\\
 n^{1/3}\|\mathbb E[S^2-1\mid X]\|_2&=O(n^{-9/100}),\\
 \|B_n-q_n\|_2&=o(1).
\end{aligned}
\tag{1}
$$
The polynomial error is **relative to the finite divergence predictor**. The last line has no asserted rate. We do not identify $B_n$ with the location score of the correlation density. The Gaussian field moves $X$ at a random speed. In particular (1) would not establish Fisher information convergence for that density.

Sections 2–5 check the analytic part. Section 6 explains exactly which harmonic bounds must still be supplied for each randomization. This is a question about normalized null columns. The white Wishart matrix is a coupling device here.

## 2. Deriving the divergence in Gaussian entries

Put $\epsilon=1/1000$, $\eta=n^{-2/3+\epsilon}$. Take a fixed smooth cutoff $0\le\phi\le1$ equal to one on $[-1,1]$ and zero outside $[-2,2]$. Write
$$
 w(y)=h\phi((y-b_g)/\eta),\qquad R(y)=w(y)/y
$$
with $R=0$ near zero for all sufficiently large $n$. Define the matrix field $M(G)=G R(W)/2$ and let $\mathcal D$ be differentiation along $M$. Then $\mathcal D W=w(W)$. The right singular basis stays fixed along this motion. Denote the positive eigenvalues by $y_1>\cdots>y_k$, $k=\min(n,p)$, and put $\ell=\max(n,p)$.

Writing $\langle\cdot,\cdot\rangle$ for the Frobenius product, we get
$$
 L=\operatorname{div}M-\langle G,M\rangle
 =\sum_{i=1}^k\left[w'(y_i)+\left(\frac{\ell-k-1}{2y_i}-\frac n2\right)w(y_i)\right]
 +\sum_{i<j}\frac{w(y_i)-w(y_j)}{y_i-y_j}.
 \tag{2}
$$
Here is a check without differentiating a joint eigenvalue density. Transpose the field for a wide matrix, retaining the original divisor $n$. Orthogonal equivariance lets us calculate at the rectangular diagonal with entries $\sqrt{ny_i}$. The derivative of the first factor of $G R(W)/2$ gives $(\ell/2)\sum_i R_i$ where $R_i=R(y_i)$. A variation in entry $(i,i)$ hitting the second factor contributes $y_i R'_i$. The two off-diagonal entries $(i,j),(j,i)$ together contribute
$$
 \frac{y_i+y_j}{2}\frac{R_i-R_j}{y_i-y_j}
 =\frac{w(y_i)-w(y_j)}{y_i-y_j}-\frac{R_i+R_j}{2}.
$$
Indeed the matrix derivative of $R$ at a diagonal multiplies each entry by its divided difference, as follows first for polynomials and then by first-order Hermite interpolation at the spectrum. Rows beyond $k$ give zero from this second factor. Use $y R'=w'-R$ and $\langle G,M\rangle=(n/2)\sum_i w(y_i)$. This gives the coefficient $(\ell-k-1)/2$, including $-1/2$ at square shape. This calculation has a direct precedent in [Candès, Sing-Long and Trzasko, proof of Theorem 4.3](https://arxiv.org/pdf/1210.4139#page=21), taking singular-value map $f_i(s)=sR(s^2/n)/2$. A source check matters here. In the arXiv v1 text [display (4.10)](https://arxiv.org/pdf/1210.4139#page=20) appears to have a prime on $f_i$ in the rectangular correction. Use the intermediate extra-row calculation on the next page, $(\ell-k)\sum_i f_i(s_i)/s_i$. The identity map $f_i(s)=s$ must give divergence $\ell k$ for every choice of singular values. A derivative in the numerator fails this check.

Put $\mathcal A H=\mathcal D H+LH$. Gaussian integration by parts in entries gives
$$
 \mathbb E[H(\mathcal D X)a'(X+t)]=-\mathbb E[(\mathcal A H)a(X+t)]
 \tag{3}
$$
for smooth bounded tests with bounded derivative. The same holds for $Y$. Simplicity of the top correlation root holds almost surely by [the discriminant argument](edge-pairs.md#1-integration-by-parts). The top root is locally Lipschitz away from zero columns, so its a.e. derivative gives the weak derivative there. One can cut off large norms and small column lengths before integrating. For fixed $n$ sufficiently large, inverse column lengths have the fixed moments needed to remove these cutoffs by Hölder, with cutoff derivatives of order at most the reciprocal length on the small annuli. All fields used below have at most polynomial growth in $n,\|G\|$ and inverse column lengths. Smooth divided differences in (2) eliminate inverse gaps. Equivalently, the pair sum is half a sum over all ordered pairs minus half the diagonal terms, with a smooth symmetric summand. Thus the weights involving $L$ are locally Lipschitz through collisions. No second derivative of $X$ occurs.

### Bounds used in the audit

Call an error negligible if it is $O_m(n^{-m})$ for every fixed $m$. On one event of negligible complement we use
$$
\begin{gathered}
 |\mathcal D X-1|\le C n^{-.49},\quad \mathcal D Y=1,\quad
 |X-Y|\le C n^{-1/3+10\epsilon},\quad
 |L|+|\mathcal D L|\le C n^{3\epsilon},\\
 |\mathcal A^i H|\le C n^{.02}\qquad
 (0\le i\le2,\ H=1,F_2,F_4,S^2-1).
\end{gathered}
\tag{4}
$$
The first line uses [the fixed window estimates (2)–(7)](edge-transport.md#2-coupling-and-spectral-counts). Here are the points on which the powers depend.

* With $W=V\operatorname{diag}(y)V^\top$ padded by zeros, let $u$ be a top unit eigenvector of $C$, $\lambda=\lambda_{\max}(C)$, $r=V^\top D_0^{-1/2}u$, $\phi_i=w(y_i)/h$. Then
$$
 \mathcal D X=\sum_i\phi_i r_i^2-\lambda\sum_j (Vr)_j^2\sum_i V_{ji}^2\phi_i .
$$
The two terms differentiate the numerator and denominator of the generalized Rayleigh quotient. The [weighted inverse estimate](edge-transport.md#coupling-to-within-almost-one-inverse-dimension) gives $\|r_{\{y_i<b_g-\eta\}}\|=O(n^{-1/3+9\epsilon})$, and $|\lambda-y_1|=O(n^{-1+10\epsilon})$. The omitted mass is **squared**. The total mass is $1+O(n^{-1/2+\epsilon})$. The diagonal correction is $O(n^{-1+4\epsilon})$ by the Haar entry and support bounds. Dropping this correction at finite size is a poor approximation.
* For (2), there are $O(n^{2\epsilon})$ roots above $b_g-4\eta$. The near divided differences and their first transport derivatives are $O(h/\eta)$ per pair. For a moving root $y$ the distant part, including the potential, is
$$
 w(y)\left(\frac{\ell-k-1}{2y}-\frac n2+
 \sum_{0<y_i<b_g-4\eta}(y-y_i)^{-1}\right).
$$
The parentheses at $b_g$ are $O(n\sqrt\eta)$ by [Bloemendal et al., Theorem 2.4 (2.13)](https://arxiv.org/pdf/1308.5729#page=6) at $b_g+i\eta$, scaling the roots by $\sqrt g$ and removing zeros as in [the count calculation](edge-transport.md#2-coupling-and-spectral-counts). The leading terms cancel since $|1-g|/(2b_g)-1/2+(b_g-|1-g|)/(2b_g)=0$. The derivative of the parentheses is $O(n/\sqrt\eta)$ throughout the support by summing the inverse squares on dyadic shells. The contribution per moving root and its transport derivative are therefore $O(hn\sqrt\eta)=O(n^{\epsilon/2})$. Treating the potential separately would lose the bound.
* The first two transported derivatives of $W$ have trace norm $O(hn^{2\epsilon})$, also after extracting the diagonal. The product rule on the event of bounded norm and bounded inverse diagonal gives the same for $C$. Thus $\mathcal D^i F_j=O(1)$ for $i=1,2$ there. The [trace moment estimates](trace-generator.md#2-a-calculation-on-the-product-of-spheres) give $|F_j|\le n^\epsilon$ outside a negligible set. Expanding $\mathcal A^2 H=\mathcal D^2H+2L\mathcal D H+(\mathcal D L+L^2)H$ proves the second line of (4), including the square.

These parts share the earlier spectral and Haar estimates. All exceptional contributions below against polynomially bounded tests are negligible by the polynomial moment bounds used for (3).

## 3. A relative translation bound

Suppose $\mathbb E u(X)^2\le1$ and clip a Borel representative everywhere at $\pm n^4$ to get $v$. In a pairing against $H$ the clipping error is at most $n^{-2}\|H\|_4$ by Hölder and Markov. This covers $L$ too, since $\|L\|_4=O(n^{.003})$. It would be false to translate arbitrary representatives without clipping. At fixed size the upper endpoint $x_*=(p-b_g)/h$ can be approached with positive probability by nearly aligned columns. An arbitrary multiple of $1_{(x_*,\infty)}$ has norm zero at $X$ and arbitrarily large translated norm at $X+t$ for any $t>0$.

**A failure even with zero extension.** Fix $n,p$ with $(n-1)(p-1)>2$ and let $I_r=[x_*-r,x_*]$. If $X\in I_r$, then
$$
 2\sum_{i<j}(1-C_{ij}^2)=p^2-\operatorname{tr}C^2
 \le p^2-(p-hr)^2\le2phr
$$
for small $r$. Conditional on the first column, each other column must lie in two caps of angular radius $O_{n,p}(\sqrt r)$. Hence $0<\Pr(X\in I_r)\le C_{n,p}r^{(n-1)(p-1)/2}$. For any sufficiently small fixed $t>0$, $\Pr(X+t\in I_r)\ge c_{n,p,t}r$ as $r\downarrow0$. Indeed align $p-1$ columns and vary the last by angle $\theta$. The top root $(p+\sqrt{p^2-4(p-1)\sin^2\theta})/2$ attains $p-ht$ with nonzero derivative. Smooth local coordinates with $X$ as one coordinate and positive volume density give the lower bound. Thus even the normalized indicators of $I_r$, zero off the support, have unbounded translated second moments. This explains the additive error in (5) and the need to clip before applying it.

For a nonnegative smooth test $a\le n^8$ with bounded derivative put
$$
 m(t)=\mathbb E a(X+t),\qquad b(t)=\mathbb E[(\mathcal D X)a(X+t)].
$$
Uniformly in $t$, writing $\xi_n$ for negligible errors, (3)–(4) give
$$
 |m(t)-b(t)|\le Cn^{-.49}m(t)+\xi_n,\qquad
 |b'(t)|=|\mathbb E L a(X+t)|\le Cn^{.003}m(t)+\xi_n.
$$
The test remains nonnegative even on a translated rare event. Combining at both endpoints and integrating, for either sign and $0\le s\le1$,
$$
 (1-Cn^{-.49})m(\pm s)\le(1+Cn^{-.49})m(0)
 +Cn^{.003}\int_0^s m(\pm t)\,dt+\xi_n .
$$
Gronwall now gives for $\delta=n^{-2/9}$ and $|t|\le2\delta$
$$
 \mathbb E a(X+t)\le
 (1+O(n^{-.49}+n^{.003}|t|))\mathbb E a(X)+\xi_n.
 \tag{5}
$$
The negligible error remains additive. The bound also holds at any width $o(n^{-.003})$ by the same integral inequality. For each fixed $n,t$ approximate a bounded Borel test in the sum of the laws of $X$ and $X+t$ by smooth tests in the same range, by regularity and convolution. Since the constants are independent of the approximants, (5) holds for each such $t$ with uniform constants. In particular $\mathbb E v(X+t)^2\le1+o(1)$, **pointwise in the shift**. This implies the averaged bound needed for the argument below. There is no assumption of uniform equivalence of translated and untranslated laws.

## 4. One smoothing width for all the trace estimates

Write $m_H(t)=\mathbb E[H v(X+t)]$ and $b_H(t)=\mathbb E[H(\mathcal D X)v(X+t)]$. For the moment take $v$ smooth with the clipping bound and $\|v(X)\|_2\le2$. From (3)–(5) and Cauchy–Schwarz, for $H$ in (4),
$$
 b_H'(t)=-m_{\mathcal A H}(t),\qquad
 |m_H(t)-b_H(t)|+|m_{\mathcal A H}(t)-b_{\mathcal A H}(t)|\le Cn^{-.47}.
$$
Since $|m_{\mathcal A^2H}(t)|\le Cn^{.02}$, two integrations yield
$$
 m_H(t)=m_H(0)-t\,m_{\mathcal A H}(0)+O(n^{-.47}+t^2 n^{.02}).
 \tag{6}
$$
In detail, integrate the formula for $b_{\mathcal A H}$ first, incurring $O(n^{-.47}+|t|n^{.02})$ in the estimate of $m_{\mathcal A H}(t)-m_{\mathcal A H}(0)$. Integrate once more and replace the two endpoint values of $b_H$. This never differentiates the speed defect. The same approximation as for (5) transfers **the endpoint inequality** (6) to the clipped Borel $v$. Use bounded convergence along a subsequence for the fixed integrable weights at each endpoint. A claim of pointwise differentiability for $m_H$ on Borel tests would require more.

Take $K(t)=35(1-t^2)_+^3/32$, $\psi=K_\delta*v$, $K_\delta(t)=K(t/\delta)/\delta$. By symmetry and (6),
$$
 |\mathbb E[H(v(X)-\psi(X))]|\le C(n^{-.47}+n^{.02}\delta^2),\qquad
 \left\|\sup_{z\in[X,Y]}|\psi^{(i)}(z)|\right\|_2\le C\delta^{-i}\quad (i=0,1).
 \tag{7}
$$
For the second bound use $|X-Y|<\delta$ on the event in (4). The square of the supremum is bounded there by $C\delta^{-2i-1}\int_{-2\delta}^{2\delta}|v(X+t)|^2\,dt$. Apply (5) and bound the complement by clipping. The same argument for $H=1$ in (6), subtracting at $t$ and $-t$, gives
$$
 \mathbb E\psi'(X)=-\mathbb E[L v(X)]+O(n^{-.47}\delta^{-1}+n^{.02}\delta).
$$
Indeed $\mathbb E\psi'(X)=-\int K'_\delta(t)m_1(t)\,dt$ and $\int t K'_\delta(t)\,dt=-1$. Thus
$$
 \mathbb E\psi'(X)=\mathbb E[B_n u(X)]+O(n^{-9/100}).
 \tag{8}
$$
Here and below the superscript on $\psi$ denotes ordinary differentiation. Only the smoothed function is differentiated. A direct comparison of $\psi'(X)$ with $\psi'(Y)$ would cost $O(n^{-1/3+10\epsilon}\delta^{-2})$, which grows at this width.

### Sphere identities and a check of the square term

Use $\mathcal L=-\Delta/(2n)$ on the product of spheres, $\Gamma(H,J)=\langle\nabla H,\nabla J\rangle/(2n)$ and $\partial H=\langle\nabla H,\nabla\lambda\rangle$. These differ from the Gaussian operators above. The [trace calculation](trace-generator.md#2-a-calculation-on-the-product-of-spheres) gives
$$
 \mathcal L F_j=jF_j+O_{L^2}(n^{-1}),\qquad
 \mathcal L S=2S,\qquad
 \Gamma(S,S)=2+O_{L^2}(n^{-1}).
$$
For the edge gradient one can check directly with a top unit eigenvector $e$ of $UU^\top$ and $z=U^\top e$ that
$$
 \partial F_j=4\left(\lambda P_j'(\lambda)
   -\sum_i z_i^2(CP_j'(C))_{ii}\right)
 =4j^2 b_g g^{(j-1)/2}+O_{L^4}(n^{-1/2+\epsilon}).
$$
The diagonal terms have deterministic limit zero since $P_j'$ has mean zero against the semicircle of center $1+g$ and variance $g$. Their individual errors are $O(n^{-1/2})$ in each fixed moment norm by the trace calculation, so taking the maximum costs at most $O(n^\epsilon)$ using a sufficiently high moment. Use $\sum z_i^2=\lambda$, the top root bound, and $P_j'(b_g)=j^2g^{(j-1)/2}$. The a.e. derivative suffices by Lipschitz continuity.

Now $j\mathbb E[F_j\psi(X)]=(2nh)^{-1}\mathbb E[\partial F_j\,\psi'(X)]+O(n^{-1})$. Replacing the gradient by its constant inside the last expectation costs $O(n^{-.499}\delta^{-1})$. Use (7)–(8) and undo clipping. The slowest power after scaling comes from $n^{1/3+.02}\delta^2=n^{-41/450}$. Duality over all tests proves the first line of (1).

For the second line, one integration by parts using $\mathcal L S=2S$ gives
$$
 \mathbb E[(S^2-1)\psi(X)]
 =\mathbb E[(\Gamma(S,S)/2-1)\psi(X)]
  +\frac{\mathbb E[S\,\partial S\,\psi'(X)]}{4nh}.
$$
Replace $\partial S$ by its constant inside the expectation at cost $O(n^{-.499}\delta^{-1})$ by Hölder with exponents $4,4,2$. By the **already proved** first line of (1) and $\|B_n\|_2\le\|L\|_2=O(n^{.003})$,
$$
 |\mathbb E[S\psi'(X)]|\le\|\mathbb E[S\mid X]\|_2\|\psi'(X)\|_2
 \le Cn^{-1/3+.003}\delta^{-1}=O(n^{-973/9000}).
$$
This avoids a second derivative loss and does not assume the identification of $B_n$. Again (7), clipping and duality finish the estimate.

## 5. Identifying the predictor

First compare $L$ against the **values** of the smoothed test. One integration in (3) with $H=L$ gives $|m_L(t)-m_L(0)|\le C(n^{-.47}+|t|n^{.02})$ by (4)–(5) since $\mathcal A L=\mathcal D L+L^2$. This also follows from the first integration in (6) with $H=1$. Hence, uniformly,
$$
 \mathbb E[B_n u(X)]
 =-\mathbb E[L\psi(X)]+o(1)
 =-\mathbb E[L\psi(Y)]+o(1)
 =\mathbb E\psi'(Y)+o(1).
 \tag{9}
$$
The middle error is $O(n^{-1/3+13\epsilon}\delta^{-1})$ plus a negligible term by (4) and (7). The last equality uses $\mathcal D Y=1$ off a negligible set and the global clipping bound on $\psi'$. This transfer loses only one inverse width.

**Tail check.** Let $f_W$ be the density of $Y$. We need local essential-uniform convergence of $q_W=-f_W'/f_W$ to $q$ and an integrable bound through $2\log n$. The singular-value coordinate $Z=2\sqrt{b_g}(\sqrt{y_1}-\sqrt{b_g})/h$ has a log-concave density. Indeed on the convex ordered positive chamber the joint singular-value density is proportional to a Gaussian times $\prod s_i^{\ell-k}\prod_{i<j}(s_i-s_j)(s_i+s_j)$. Use log-concavity under marginalization. This argument covers $\ell=k$, where the joint density in the eigenvalue coordinates contains a negative exponent.

The [Gaussian edge limit](https://arxiv.org/pdf/math/0607331#page=5) and $Y=Z+h Z^2/(4b_g)$ give weak convergence to the continuous positive real Tracy–Widom density. Log-concavity gives local uniform density convergence. For example, on any compact interval take two fixed exterior intervals on opposite sides with positive limiting mass. Each supplies a point with density bounded below. Concavity of the logarithm bounds the density below between these points, and the unit integral bounds it above on an inner interval by integrating toward either exterior point. On a still smaller interval the logs are equi-Lipschitz. Every convergent subsequence there has limit $\log f$. Bracketing the derivatives a.e. by forward and backward secants and then taking the secant length to zero gives the stated derivative convergence on compact sets. The change to $Y$ has first derivative $1+O(h\log n)$ and second derivative $O(h)$ in the range of interest.

For comparable dimensions, [Ledoux and Rider, Theorem 2](https://arxiv.org/pdf/0912.5040#page=4) gives upper bounds for both tails with relative displacement $th/b_g$. [Baslingker, Basu, Bhattacharjee and Krishnapur, Theorems 1.3(ii) and 1.5(ii)](https://arxiv.org/pdf/2405.12215#page=5) give the lower bounds, with smaller parameter $k$, larger $\ell$ and unnormalized displacement
$$
 tnh=t(\sqrt k+\sqrt\ell)^{4/3}(k\ell)^{-1/6}.
$$
In particular the left bound, whose range includes $t\le k^{1/9-\zeta}$ for fixed small $\zeta>0$, suffices for **every fixed multiple** of $\log n$. For $Z$, up to such multiples, the tail beyond $t$ lies between $\exp(-Ct^\beta)$ and $C\exp(-ct^\beta)$ for large $t$, with $\beta=3$ on the left and $3/2$ on the right. The coordinate change shifts thresholds by $O(ht^2)$. The density is decreasing outward beyond a fixed compact interval by log-concavity and local convergence. Subtract the upper bound at $At$ from the lower bound at $t$ with $A$ sufficiently large. Divide by $(A-1)t$ to bound the density below at $t$ by $\exp(-C't^\beta)$. Outward unit secants of the log then imply
$$
 |q_W(x)|\le C(1+|x|)^3\quad\text{a.e. for } |x|\le2\log n.
$$
This also bounds $q$ globally by taking limits at fixed points. Both $X,Y$ have uniformly bounded moments of each fixed order by (4), the tails through $\log n$, $\lambda\le p$ and the polynomial moments of the Gaussian trace on the complement. In particular $\mathbb E q(X)\to0$ and $\|q_n\|_2^2\to\int q^2 f$.

**Returning to the original test.** Insert a smooth cutoff $\chi$ equal to one up to $|Y|=\log n$ and zero beyond $2\log n$ with bounded derivative. The omitted derivative expectation and the term from differentiating $\chi$ are negligible by clipping and the tail bounds. Integrating by parts in $Y$ leaves $\mathbb E[\chi(Y)q_W(Y)\psi(Y)]$. Replace $\chi q_W$ by $q_A$, a fixed smooth truncation of $q$ equal to it on $[-A,A]$ and zero outside $[-2A,2A]$. The $L^2(Y)$ error vanishes as $n\to\infty$ then $A\to\infty$, by the preceding estimates. Apply (7).

For fixed $A$, replacing both arguments $Y$ by $X$ costs $O_A(n^{-1/3+10\epsilon}\delta^{-1})$ plus a negligible term. Moving $q_A$ inside the convolution costs $O_A(\delta)$ in first moment by (5) and Lipschitz continuity. Apply (7) for $H=1$ to $q_A v$ after rescaling by a fixed constant. Undo clipping and send $A$ to infinity. Centering costs $o(1)$. Thus (9) is $\mathbb E[q_n u(X)]+o(1)$ uniformly, proving the last line of (1). Neither the shifted second moment nor the score comparison requires a lower density bound for $X$.

## 6. Consequence conditional on the harmonic bounds

Let $\mathcal O,V_n,T_n$ have the [definitions in the operator claim](edge-dependence.md#1-model-and-proposed-result). In particular $T_n u=\mathbb E[u(X)\mid\mathcal O]-\mathbb E u(X)$, and $V_n$ is the appropriate orbit-measurable unit score. Assume the following inputs uniformly for $\|u(X)\|_2\le1$.

* For signs the [three-slot bound](orbit-proof.md#3-a-bound-for-three-active-columns) and exact quadratic pair give
$$
 T_nu=\sqrt{2/(n+2)}\,V_n\mathbb E[Su(X)]+O_{L^2}(n^{-1}).
$$
* For centered permutations in the zero-sum subspace of dimension $n$, or signed permutations in dimension $n$, use [the spectral projection bound (4)](edge-permutation.md#2-a-sharp-bound-for-spectral-statistics). The [two four-slot replacements](orbit-flow.md#4-checking-the-four-slot-basis) have second-norm cost $O(n^{-1/2})$ before multiplication by $1/(n\sqrt{D_4})$, $D_4=\binom{n+3}4-\binom{n+1}2$. This gives
$$
 T_nu=\frac{V_n}{n\sqrt{D_4}}
 \mathbb E\left[\left(\frac{\sqrt3}{g}(S^2-1)+\frac{\sqrt3}{2g^3}F_4\right)u(X)\right]+O_{L^2}(n^{-7/2}).
$$

The inputs are bounds on a full unit ball. An estimate just for thresholds cannot be substituted. Substituting (1), the candidate **intermediate operator approximation** is
$$
 \sup_{\mathbb E u(X)^2\le1}
 \left\|n^a T_nu-d_g V_n\mathbb E[B_n u(X)]\right\|_2=O(n^{-9/100}).
 \tag{10}
$$
For signs $(a,d_g)=(5/6,2\sqrt2\,b_g/(\sigma_g\sqrt g))$. For both permutation models $(a,d_g)=(10/3,24\sqrt2\,b_g/(\sigma_g g^{3/2}))$. Indeed the first coefficient uses $s_n=2g+O(n^{-1})$. The second uses $\sqrt{24}\sqrt3\cdot8/2=24\sqrt2$ and $D_4=n^4(1+O(n^{-1}))/24$. Both rescaled harmonic errors are $O(n^{-1/6})$.

The $o(1)$ limit in (1) now recovers the conjectured maximal correlation constants by taking the norm of the rank-one map. No rate follows here for replacing $g$ by $\gamma$ or $B_n$ by $q_n$. The proof revisits the trace regression and its application. The [separate permutation audit](permutation-tail.md) bounds the operator norm above total degree twelve by $O(n^{-4})$. The low-degree spectral estimates require separate control.

## 7. Precedents and scope of the comparison

* [Bally, Caramellino and Poly, Lemma 3.1 and Remark 3.2](https://arxiv.org/pdf/1907.12328#page=9) give regularization by integration by parts, including weighted tests and an exceptional probability for a small covariance determinant. Their displayed estimate uses the supremum of the test. In this application clipping alone gives a growing supremum $n^4$. The relative inequality (5) instead keeps the second moment in the input law and permits a single positive kernel. The additive exceptional term cannot simply be deleted.
* [Nourdin, Peccati and Swan, Lemma III.1](https://arxiv.org/pdf/1312.5276#page=2) represent scores of sums by conditional expectations. Our integration by parts identity (3) differentiates with a nonconstant speed. In distributional terms, if $\mu$ is the law of $X$, then $(\mathbb E[\mathcal D X\mid X]\mu)'=-B_n\mu$. This is a derivative of a **weighted** measure. Dividing by the speed and ignoring its derivative would change the identity.
* [The earlier moving-window proof](edge-moving-score.md) already tests a Gaussian divergence against the spherical gradient at a narrow width. Uniform absolute errors in a signed density need not be small relative to vanishing marginal mass. Here the bound is on the full dual unit ball. The [comparison to permutation parallel analysis and maximal correlation](edge-dependence.md#2-which-parts-have-precedents) remains relevant. This audit makes no priority claim.

## 8. Attempts to break the calculation

Run `python -B check_dependence_audit.py` for the [rational checks](check_dependence_audit.py).

* For $U_0$ with beta density $630u^4(1-u)^4$ on $(0,1)$, set $X_0=U_0+e|U_0-c|$ and differentiate in $U_0$. With a polynomial weight including the density, (3) becomes an endpoint flux identity. Compare the derivatives of probabilities weighted by $X_0'$ with direct integration on both affine pieces. The 960 tests include intervals of width $10^{-9}$, a cusp at the endpoint and a second integration. One-sided polynomial interpolation also checks the actual derivative at a cusp. Omitting the speed gives 90 mismatches there.
* Differentiate $G(G^\top G/n)^r/2$ in **each entry** by exact polynomial interpolation. Thirty divergence checks cover $0\le r\le4$, square, tall and wide matrices and equal as well as distinct positive roots. The collision value of the quotient in (2) is essential.
* The positive kernel has moments $1,0,1/9$ through order two. The script checks the powers in (7)–(9) by rational arithmetic. These tests do not verify the probability estimates.

For the optional [Gaussian probes](dependence_audit_test.py), run

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B dependence_audit_test.py
```

Here the window is $3h$ with a quintic taper to zero by $6h$, a finite-size choice **different from** $\eta$ in (4). The smooth identity tests $R=(\mathcal D X)a'(X)+L a(X)$ with $a(x)=\arctan(x+1.2)$. The frozen diagonal calculation drops the second term of the speed. The final column is the sample covariance of $1_{\{X>-1.2\}}$ and $L+q(X)$, using the [interpolated Airy score](edge-dependence.md#7-exact-and-numerical-checks). No observation required clipping to the numerical score window. Parentheses give estimated standard errors.

| $(n,p)$ | Draws | Mean speed | Mean $R$ | Frozen diagonal | Event covariance |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32, 16 | 30,000 | .4936 | −.0042 (.0064) | .2215 | .0223 (.0023) |
| 32, 32 | 24,000 | .5771 | .0148 (.0071) | .1933 | .0262 (.0027) |
| 32, 64 | 16,000 | .6410 | .0258 (.0087) | .1709 | .0319 (.0034) |
| 64, 32 | 24,000 | .6545 | .0154 (.0071) | .1526 | .0303 (.0027) |
| 128, 64 | 10,000 | .7749 | .0140 (.0112) | .0955 | .0377 (.0044) |

The largest discrepancies deserved follow-up. Independent runs of 64,000 draws each at $(32,32),(32,64),(64,32)$ gave $-.01522$ (.00440), $-.00149$ (.00437), $-.00691$ (.00437). The first is over three standard errors from zero with the sign reversed. A third square run of 128,000 draws gave $.00550$ (.00309). Solving the raw problem by singular values separately on those same draws gave $.00134$ (.00328), with paired difference $.00416$ (.00280). The discrepancies do not show a consistent sign. They caution against treating one simulation as validation.

On the first 64 matrices of each shape, central differences of the recomputed root and the full log-density ratio including the Jacobian agreed with the two analytic derivatives to within $2\cdot10^{-8}$. Omitting the gap term in (2) gave mean residuals above 3.6 in every row. The event discrepancy is visible even at 128 rows and does not decrease over these samples at aspect one half. This calculation cannot measure the supremum in (10), and the fixed multiple of $h$ need not approach the asymptotic window. No analytic or numerical result in this audit is a Lean proof.
