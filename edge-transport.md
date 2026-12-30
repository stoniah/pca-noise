# A signed small-interval estimate at the correlation edge

**Hand proof · 30 December 2026**

[Permutation consequence](permutation-curvature.md) · [Trace identities](trace-generator.md) · [Earlier interval estimate](edge-pairs.md) · [Checks](check_curvature.py)

A [later comparison for the quadratic score](edge-moving-score.md) centers the velocity window on the observed largest root. It tests the resulting divergence directly against the spherical gradient and gives a quantitative bound relative to the finite Wishart slope.

The issue here is one more order of cancellation. A centered trace has a CDF pairing of order $n^{-1/3}$ at the normalized largest root. To analyze the square of that trace, one needs the **local signed mass** of the trace to relative precision on this same shrinking scale. An asymptotic CDF statement cannot simply be differentiated.

## 1. Statement

Use the notation of [the trace argument](trace-generator.md). Columns of $U$ are independent uniform on $S^{n-1}$, $g=p/n\to\gamma\in(0,\infty)$ and
$$
C=U^\top U,\quad b=(1+\sqrt g)^2,\quad
h=b^{2/3}g^{-1/6}n^{-2/3},\quad
\alpha=(nh)^{-1},\quad X=(\lambda_{\max}(C)-b)/h.
$$
Write $F_j$ for the centered monic Chebyshev trace of degree $j\ge2$ in that argument, $c_j=4j^2 b g^{(j-1)/2}$ and $f_1$ for the real Tracy–Widom density. In particular $F_2=\operatorname{tr}C^2-\mathbb E\operatorname{tr}C^2$.

Let $K$ be a fixed even compactly supported $C^2$ kernel of integral one with zero second moment and put $K_s(x)=K(x/s)/s$. For example normalize $(1-x^2)_+^4(1-13x^2/3)$. For fixed $j$, uniformly in $x$,
$$
\mathbb E[F_j K_{1/n}(x-X)]
=-\frac{\alpha c_j}{2j} f_1'(x)+o(\alpha).
\tag{1}
$$
The proof also works for a fixed inverse-polynomial bandwidth below $n^{-1}$. We only use the displayed case. This is a signed estimate. It does not assert convergence of derivatives of the unweighted correlation density.

The argument first obtains an almost unit-speed direction in Gaussian eigenvalue coordinates. The logarithmic derivative of the Gaussian law along this direction is small because the order-$n$ terms cancel. We then compare two smoothing widths using integration by parts. Only the first derivative of the top correlation eigenvalue enters, including on the fourth integration. A [second proof](edge-averaging.md) checks smoothing by averaging finite changes of variables. It also gives a [quantitative comparison with a shifted Gaussian reference](edge-normalization.md).

## 2. Coupling and spectral counts

Use $W=G^\top G/n=V\operatorname{diag}(y)V^\top$ with iid standard Gaussian entries of $G$. Set $D=\operatorname{diag}(W)$ as a matrix, so $C=D^{-1/2}WD^{-1/2}$ under this coupling. The eigenvectors are Haar independent of the ordered eigenvalues. Pad the positive eigenvalues by zeros. Use $\epsilon=1/1000$, $\eta=n^{-2/3+\epsilon}$. High probability means failure $O_L(n^{-L})$ for each fixed $L$.

For $\eta\le t\le c$ at dyadic scales with a fixed sufficiently small $c$, we use
$$
\#\{a:y_a\ge b-t\}\le C_0 n t^{3/2},\qquad
\sum_{0< y_a<b-4\eta}\frac1{b-y_a}
=n\frac{b-|1-g|}{2b}+O(n\sqrt\eta)
\tag{2}
$$
with high probability. Include $4\eta$ and constant multiples as needed. For the first assertion the top root satisfies $|y_1-b|\le h\log n$ by the [Laguerre bounds](edge-balls.md#1-statement). Apply [Bloemendal, Erdős, Knowles, Yau and Yin, Theorem 2.4, equation (2.13)](https://arxiv.org/pdf/1308.5729#page=6) at $b+it$. Their matrix is $G/(np)^{1/4}$, hence the eigenvalues here are multiplied by $\sqrt g$ relative to theirs. Their $M=n,N=p$ are comparable, and the spectral domain includes these rescaled points for sufficiently small fixed domain parameter. In particular a square matrix is allowed.

More explicitly, after removing deterministic zeros, the error in the positive-root transform divided by $n$ is at most $n^{\epsilon/2}/(nt)=O(\sqrt t)$. The limiting positive-part measure in this normalization has density
$$
\frac{\sqrt{(b-u)(u-(1-\sqrt g)^2)}}{2\pi u}
$$
on the support. Its transform with denominator $z-u$ is $(z-|1-g|-\sqrt{(z-b)(z-(1-\sqrt g)^2)})/(2z)$ with the square root asymptotic to $z$. Its imaginary part at $b+it$ is $O(\sqrt t)$ in magnitude, giving the count by positivity. For the second assertion take the real part at $b+i\eta$. The near roots cost $O(n\sqrt\eta)$ by the count. Restoring real denominators costs at most $C\eta^2\sum_{b-y_a>4\eta}(b-y_a)^{-3}=O(n\sqrt\eta)$ by the same dyadic count. This proves (2). In these shell bounds one may include padded zeros.

The [Gaussian diagonal estimates](edge-balls.md#3-comparing-gaussian-and-column-normalized-eigenvalues) give, with $E=V^\top(D-I)V$,
$$
\|E\|\le C n^{-1/2+\epsilon},\quad
\max_{ab}|E_{ab}|\le C n^{-1+4\epsilon},\quad
\max_{ia}|V_{ia}|\le C n^{-1/2+\epsilon}.
\tag{3}
$$
The entry bound in the moving basis is important. An operator norm perturbation alone is larger than $\eta$.

### Coupling to within almost one inverse dimension

Let $\lambda=\lambda_{\max}(C)$ and take $r$ in eigenvalue coordinates satisfying
$$
\operatorname{diag}(y)r=\lambda(I+E)r,\qquad r^\top(I+E)r=1.
$$
The test vector at the first coordinate gives $\lambda\ge y_1-O(n^{-1+4\epsilon})$, so $\lambda\ge b-\eta/2$. Also $\lambda=O(1)$ by (3). Split into $H=\{y_a\ge b-\eta\}$ and its complement $J$. Then $|H|\le C n^{2\epsilon}$. Put $B=\operatorname{diag}_{J}(\lambda-y_a)$. By (2) and the lower bound on $\lambda$,
$$
\operatorname{tr}B^{-1}=O(n),\qquad
\operatorname{tr}B^{-2}=O(n\eta^{-1/2})=O(n^{4/3}).
$$
We claim $\|B^{-1/2}E_{JJ}B^{-1/2}\|=o(1)$. Split $J$ again at $b-y_a=t_0=n^{-1/8}$. On the near block, the sum of inverse denominators is $O(n\sqrt{t_0})$ by (2). Bounding the Frobenius norm by the maximum entry of $E$ times this sum gives $O(n^{4\epsilon}\sqrt{t_0})$. The far block and both mixed blocks cost at most $C n^{-1/2+\epsilon}/\sqrt{t_0\eta}$ in operator norm. Both bounds vanish.

Write $L_0=\|B^{-1/2} E_{JH}\|$. A Frobenius bound gives $L_0\le C n^{-1+4\epsilon}\sqrt{|H|\operatorname{tr}B^{-1}}=O(n^{-1/2+5\epsilon})$. Solving the lower equation gives $\|B^{1/2}r_J\|\le C L_0\|r_H\|$. Pairing the upper equation with $r_H$ now yields
$$
\lambda-y_1\le C(\|E_{HH}\|+L_0^2)=O(n^{-1+10\epsilon}).
$$
For the speed below we need better leakage than dividing the weighted bound by $\sqrt\eta$. Return to the unweighted lower equation. Using (3) and Frobenius bounds once more,
$$
\begin{aligned}
\|r_J\|&\le C\big(\|B^{-1}E_{JH}\|+
\|B^{-1}E_{JJ}B^{-1/2}\| L_0\big)\\
&\le C n^{-1+4\epsilon}\sqrt{\operatorname{tr}B^{-2}}
  \left(\sqrt{|H|}+\sqrt{\operatorname{tr} B^{-1}}L_0\right)
=O(n^{-1/3+9\epsilon}).
\end{aligned}
\tag{4}
$$
The argument never separates the top two roots.

## 3. Transport on ordered positive eigenvalues

Fix a smooth cutoff $\phi$ equal to one on $[-1,1]$ and zero outside $[-2,2]$, with $0\le\phi\le1$. For the $k=\min(n,p)$ positive roots let
$$
q(y)=h\phi((y-b)/\eta),\qquad
\mathcal D=\sum_{i=1}^k q(y_i)\partial_{y_i}.
$$
Hold $V$ fixed and recompute $D$ during the motion. Put $\phi_i=q(y_i)/h$ on positive roots and zero elsewhere. At a simple largest correlation eigenvalue, differentiation of the generalized Rayleigh quotient gives
$$
\mathcal D X=\sum_i \phi_i r_i^2-\lambda\sum_j (Vr)_j^2\sum_i V_{ji}^2\phi_i
=1+O(n^{-0.49})
\tag{5}
$$
with high probability. Indeed $\|r\|^2=1+O(n^{-1/2+\epsilon})$, (4) controls the omitted mass, and the second term is $O(n^{-1+4\epsilon})$ by (2) and (3). The derivative for the normalized matrix differs from the top eigenvalue derivative for $W$.

By the [real Laguerre joint density, equation (1.9)](https://arxiv.org/pdf/math/0607331#page=5), set $a=(|n-p|-1)/2$ and
$$
L=\sum_i\left[q'(y_i)+q(y_i)(a/y_i-n/2)\right]
+\sum_{i<j}\frac{q(y_i)-q(y_j)}{y_i-y_j},\qquad
\mathcal A Z=\mathcal D Z+LZ ,
\tag{6}
$$
where sums are over positive roots. Thus $\mathbb E[Z\mathcal D u]=-\mathbb E[u\mathcal A Z]$. For a direct justification, flow every root by the same scalar ODE with velocity $q$. The map is increasing, fixes a neighborhood of zero and preserves the ordering. The density ratio times Jacobian differentiates to (6), including the derivative of each log gap. Divided differences extend smoothly at collisions. The endpoint exponent $-1/2$ at square shape poses no boundary term.

We use this identity for $u$ a smooth function of $X$. This is valid for almost all $V$ by the [simplicity argument](edge-pairs.md#1-integration-by-parts) and Fubini. Along the flow $X$ is locally Lipschitz wherever $D$ is positive. For domination, $|q(y)|\le C h y$ on all positive roots, hence each diagonal length stays comparable to its initial value for bounded flow times. All fixed derivatives of (6) along the flow are polynomially bounded in $n$ by smooth divided differences, and fixed derivatives of $F_j$ and the Lipschitz bound for $X$ cost at most polynomials in $n,\|W\|,\max_i(1/D_{ii})$. Its fixed moments cost at most powers of $n$ by chi-square integration for sufficiently large $n$. Thus the differentiation and integration steps require no inverse eigenvalue gap moments.

### Cancellation in the logarithmic derivative

For $0\le l\le3$,
$$
|\mathcal D^l L|\le C_l n^{3\epsilon}
\tag{7}
$$
with high probability. To see the cancellation split at $b-4\eta$. The near group has $O(n^{2\epsilon})$ members. All others have zero velocity locally. The individual $q'$ terms and each divided difference within the near group are $O(h/\eta)$ even after $l$ applications of $\mathcal D$, since $h/\eta=O(n^{-\epsilon})$ and the rescaled divided differences are smooth. This costs $O(n^{3\epsilon})$ in total.

For a root $y$ in the support of $q$, the remaining contribution is $q(y)B_0(y)$ with
$$
B_0(y)=a/y-n/2+\sum_{0< y_i<b-4\eta}(y-y_i)^{-1}.
$$
By (2), $B_0(b)=O(n\sqrt\eta)$ since $|1-g|/(2b)-1/2+(b-|1-g|)/(2b)=0$. For fixed $l\ge1$, $\eta^l|B_0^{(l)}(y)|=O(n\sqrt\eta)$ by summing the inverse powers on shells, uniformly on the support. The same zeroth order bound then holds throughout the support. After any of the indicated transport derivatives the product costs $O(h n\sqrt\eta)=O(n^{\epsilon/2})$ per root. This proves (7). The deterministic potential and distant-root terms taken separately would be too large.

For fixed $j$ and $1\le l\le4$, $\mathcal D^l W$ has trace norm $O(n^{2\epsilon}h)$ by the same support count and scalar differentiation. The same bound holds for the diagonal part by trace-norm contraction, hence also for the derivatives of $C$ by the product rule and (3). In particular $|\mathcal D^l F_j|=O(1)$ on this event. Also $|F_j|\le n^\epsilon$ with high probability by [the global moment bounds](trace-generator.md#2-a-calculation-on-the-product-of-spheres). Expanding powers of $\mathcal A$ now gives
$$
|\mathcal A^l F_j|\le C n^{20\epsilon}\qquad (0\le l\le4)
\tag{8}
$$
with high probability. By the preceding moment bounds all exceptional contributions against polynomially bounded test functions below are smaller than any fixed inverse power, using Cauchy–Schwarz.

## 4. Changing the smoothing width

Set $w=n^{-1}$ and $\delta=n^{-1/10}$. For a fixed $x$, put $P_0(t)=K_w(x-t)-K_\delta(x-t)$ and $P_{i+1}(t)=\int_{-\infty}^t P_i(u)\,du$ through $i=3$. The moment cancellations through degree three make all four primitives compactly supported within $O(\delta)$ of $x$. Their first norms in Lebesgue measure are $O(\delta^i)$ for $P_i$, by successive integration. Their suprema are polynomially bounded. The [bounded density of $X$](edge-density.md) gives $\mathbb E|P_i(X)|=O(\delta^i)$, also for $i=0$.

For $Z=\mathcal A^i F_j$,
$$
\mathbb E[Z P_i(X)]=
\mathbb E[Z(1-\mathcal D X)P_i(X)]-
\mathbb E[(\mathcal A Z)P_{i+1}(X)].
$$
Iterate four times, leaving **every speed error undifferentiated**. By (5) and (8) the difference between the two smoothed signed masses is
$$
O\!\left(n^{20\epsilon}(n^{-0.49}+\delta^4)\right)=o(\alpha).
\tag{9}
$$
Moment cancellation matters here. An estimate just from one bounded derivative on the broader scale would not suffice.

By [the trace generator identities](trace-generator.md#2-a-calculation-on-the-product-of-spheres) and [the edge derivative estimate](trace-generator.md#4-local-signed-masses-at-the-edge),
$$
\mathbb E[F_j K_\delta(x-X)]
=-\frac{\alpha c_j}{2j}\,\mathbb E K'_\delta(x-X)+o(\alpha).
$$
Indeed the generator error is $O(n^{-1}\delta^{-1})$. Replacing $\partial F_j$ by $c_j$ in the gradient pairing costs $O(\alpha n^{-1/2+\epsilon}\delta^{-2})$. The minus sign comes from differentiation in $X$.

## 5. Derivative on the broader scale

For $Y=(y_1-b)/h$ the coupling bound in Section 2 gives $\|F_X-F_Y\|_\infty=O(n^{-1/3+10\epsilon})$ for the two CDFs by bounded density of $X$. Thus
$$
\sup_x|\mathbb E K_\delta'(x-X)-\mathbb E K_\delta'(x-Y)|
\le \|K_\delta''\|_1\|F_X-F_Y\|_\infty=o(1).
$$
It remains to show uniform convergence of the second expectation to $f_1'$. This uses a property of the **Gaussian singular values**.

Let $Z=2\sqrt b(\sqrt{y_1}-\sqrt b)/h$. Its density $q_n$ is log-concave. The full ordered positive singular-value density is proportional to a Gaussian times $\prod s_i^{|n-p|}\prod_{i<j}(s_i-s_j)(s_i+s_j)$ on a convex chamber, so this follows by [Prékopa marginalization](https://arxiv.org/abs/1404.5886). We have $Z\Rightarrow\mathrm{TW}_1$ by the [Gaussian edge limit](edge-balls.md#1-statement). The limit has a positive smooth density by [Tracy and Widom](https://arxiv.org/abs/solv-int/9509007). On compact sets $q_n\to f_1$ uniformly. For example, positive mass in two fixed separated intervals bounds the maximum by log-concavity, using the segment from a high point to a distant point with density bounded below. Positive masses to either side of any specified compact give a lower bound there. The concave logarithms are then equicontinuous in the interior, and weak convergence identifies every limit. Secants of the logarithms also give $q_n'\to f_1'$ locally in essential supremum.

For a global bound we need **both** upper and lower bounds on both tails. For large fixed $T_0$ up to any fixed multiple of $\log n$, the outward probabilities at $\pm t$ lie between $\exp(-C t^\beta)$ and $C\exp(-c t^\beta)$ for $T_0\le t$, with $\beta=3$ on the left and $3/2$ on the right. Use the [earlier Gaussian estimates](edge-balls.md#1-statement) and [Baslingker, Basu, Bhattacharjee and Krishnapur, Theorem 1.3(ii)](https://arxiv.org/pdf/2405.12215#page=5) for the right lower bound. Their Laguerre parameters are $\min(n,p),\max(n,p)$ with bounded ratio, inverse temperature one and deviation in units $nh$. This includes the square case. The passage to $Z$ changes standardized thresholds by $O(h t^2)$. The original tail theorems allow every fixed multiple of $\log n$.

The density decreases outwards on both tails for a sufficiently large fixed $T_0$, by compact convergence and log-concavity. The preceding unit interval gives $q_n(\pm t)\le C e^{-c' t^\beta}$. Integrate from $t$ to $A t$ outwards for sufficiently large fixed $A$ to obtain $q_n(\pm t)\ge e^{-C' t^\beta}$, using the difference of the two tail bounds divided by $(A-1)t$. Hence an outward unit secant bounds the absolute log derivative at $t$ by $C(1+t)^\beta$ almost everywhere, through $2\log n$. Multiplying by the upper density bound gives uniform decay of the derivatives there. It also gives decay of $f_1'$ by the compact limit.

Since $Y=Z+h Z^2/(4b)$, the change of variables has derivative $1+O(h\log n)$ and second derivative $O(h)$ in this range. The density derivative of $Y$ therefore converges to $f_1'$ uniformly in essential supremum on $|x|\le(3/2)\log n$. On $|x|\le\log n$ integrate $K_\delta'$ by parts against that locally absolutely continuous density. The result converges uniformly to $f_1'$ by uniform continuity and the bounded first norm of $K_\delta$. Beyond $\log n$ the polynomial kernel bound times the corresponding tail probability is negligible. This proves (1) with (9). Only a smoothed derivative on the Gaussian side was used.

## 6. Independent checks and limitations

[Exact tests](check_curvature.py) check all four primitive endpoints and the exponent margins. A separate rational test integrates the adjoint identity 216 times on two ordered roots, changing variables to bottom root and gap. It covers both orientations of rectangular matrices. The square case in the proof relies on the flow being fixed near zero. Numerical finite differences check the generalized eigenvalue speed and log-Jacobian on square, tall and wide matrices.

Transport in random matrix theory has substantial precedents, including [Bekerman, Figalli and Guionnet](https://arxiv.org/abs/1311.2315). [Bornemann](https://arxiv.org/abs/2403.07628) studies finite-size edge expansions in classical Gaussian and Laguerre ensembles. [Forrester, Kumar and Shen](https://arxiv.org/abs/2411.15635) study their marginal eigenvalue distributions. The [quantitative covariance edge theorem of Schnelli and Xu](https://arxiv.org/pdf/2108.02728#page=3) gives its comparison on thresholds bounded below by a fixed constant. We do not extrapolate it to the moving far left tail. The comparison target here is a local signed measure after normalizing the columns. The search for other proofs of (1) is incomplete.
