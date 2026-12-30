# A window attached to the largest Wishart root

**Independent hand argument under review · 31 December 2026**

[Sign-flip audit](edge-sign-audit.md) · [Earlier signed estimate](edge-transport.md) · [Finite change of variables](edge-averaging.md) · [Numerical probes](moving_score_test.py)

The [affine comparison](edge-sign-affine.md#5-local-signed-masses-and-the-finite-slope) needs a derivative at a very narrow width. Errors in a density approximation can be much larger than this width. We move a window of Gaussian roots with its center tied to the largest root. This lets two integrations by parts compare the signed coefficient directly with the derivative for the finite Gaussian ensemble. No Taylor expansion of a Jacobian to high order is needed.

## 1. Statement

Let $G_0$ have $n$ rows and $p$ columns of independent real standard normals, $g=p/n$ bounded above and away from zero. Write
$$
W=G_0^\top G_0/n=V\operatorname{diag}(y)V^\top,\quad
D_0=\operatorname{diag}W,\quad C=D_0^{-1/2}W D_0^{-1/2}=U^\top U .
$$
Here $D_0$ is diagonal, $U$ consists of independent uniform unit columns, $V$ is Haar, and $y_1>\ldots>y_k>0$ with $k=\min(n,p)$, padded with zeros if necessary. Randomize all eigenvector signs and the basis of the null space independently of the roots. Set
$$
\begin{gathered}
 b=(1+\sqrt g)^2,\quad h=b^{2/3}g^{-1/6}n^{-2/3},\quad
 \lambda=\lambda_{\max}(C),\quad X=(\lambda-b)/h,\quad Y=(y_1-b)/h,\\
 s=\operatorname{sd}(\operatorname{tr}C^2),\quad
 S=(\operatorname{tr}C^2-\mathbb E\operatorname{tr}C^2)/s,\quad
 \alpha=2/(nhs),\quad m=2b\sqrt g,\\
 r_i=(C^2)_{ii},\qquad M=\lambda^2-\lambda\sum_i r_i\omega_i^2 ,
\end{gathered}
$$
where $\omega$ is a unit top eigenvector of $C$. We use $s^2=4g^2+O(n^{-1})$. Let $f_W$ be the **finite** density of $Y$. Fix a smooth nonnegative probability kernel supported in $[-1,1]$ and positive on $[-1/2,1/2]$. Rescale it to $w=n^{-4}$ as $K_w$. Use
$$
 K_Z=K_w(x-Z),\quad H_Z=\int_{-\infty}^{x-Z}K_w(u)\,du,\quad
 q(x)=\mathbb E K_X,\quad G(x)=\mathbb E[M K_X].
$$
Write $\widetilde O(n^a)$ for $O_\varepsilon(n^{a+\varepsilon})$ for each fixed $\varepsilon>0$. For random bounds this holds outside sets of probability $O_L(n^{-L})$ for every fixed $L$. Uniformly for $x\in\mathbb R$, the claim is
$$
 \|q-f_W\|_\infty+\|G'/m-f_W'\|_\infty=\widetilde O(n^{-1/3}).
 \tag{1}
$$
Also $\|f_W'\|_\infty=\widetilde O(1)$ and
$$
 |f_W'(x)-f_W'(t)|\le C_\varepsilon n^\varepsilon |x-t|+O(n^{-3}).
 \tag{2}
$$
These are absolute, unshifted estimates. In particular (1) does not identify a shift in the unweighted density and does not assert a derivative estimate for the actual unweighted correlation density. The [weighted sphere identity](edge-pairs.md#1-integration-by-parts) gives $G'=-\mathbb E[S K_X]/\alpha$ exactly.

## 2. Two differentiations

Choose a small fixed $\theta>0$ and $\eta=n^{-2/3+\theta}$. For intermediate quantities depending on this choice, the tilde allows losses $n^{C\theta}$ for fixed constants. Choose $\theta$ sufficiently small for the final tolerance. The quantities in (1), (2) and (8) are independent of this choice. Take smooth cutoffs between zero and one. Use $\phi=1$ on $[-1,1]$, zero outside $[-2,2]$, and $\chi(y_1)=1$ near $b$, supported on $[b/2,2b]$ with uniformly bounded fixed derivatives. Put
$$
 q_i=h\chi(y_1)\phi((y_i-y_1)/\eta),\quad
 \mathcal D=\sum_{i\le k}q_i\partial_{y_i},\quad
 L=\sum_{i\le k}\{\partial_{y_i}q_i+q_i(\nu/y_i-n/2)\}
 +\sum_{i<j\le k}\frac{q_i-q_j}{y_i-y_j},
 \quad \nu=(|n-p|-1)/2.
 \tag{3}
$$
Only positive roots enter. In particular $\partial_{y_1}q_1=h\chi'(y_1)$. By the [real Laguerre density (1.9)](https://arxiv.org/pdf/math/0607331#page=5),
$$
 \mathbb E[Z K_X\,\mathcal D X]=\mathbb E[(\mathcal D Z+LZ)H_X],
 \tag{4}
$$
and similarly for $Y$, holding the eigenbasis fixed. Indeed integrate the divergence of $Z H_X$ times the velocity and the joint density over the chamber. Near zero the corresponding velocity is identically zero for large $n$. On a collision face the two velocities agree and the density vanishes. The divided differences have smooth extensions, as is seen by integrating the scalar derivative along the interval with the center held fixed. This also handles the pair containing label one.

A second field acts at fixed diagonal lengths, along the product of spheres. Set
$$
 \mathcal B=\frac{hs}{8}\langle\nabla S,\nabla\,\cdot\,\rangle .
$$
Then $\mathcal B X=M$ and $\mathbb E[S Z]=\alpha\mathbb E[\mathcal B Z]$ since $-\Delta S=4n S$. Its root velocities are
$$
 \mathcal B y_i
 = h\left(y_i^2\sum_j V_{ji}^2/(D_0)_{jj}-y_i\sum_j V_{ji}^2 r_j\right).
 \tag{5}
$$
Indeed the velocity of $U$ is $h U(C-\operatorname{diag}(r))/2$. Differentiate $W=D_0^{1/2} C D_0^{1/2}$ and use the eigenvector equation. This calculation includes the length normalization.

**Domain check.** All scores in (3) and their first derivatives on the ordered chamber are bounded by polynomials in $n$ by the cutoffs and smooth divided differences. The ordered roots are Lipschitz functions of a symmetric matrix. Thus $L$ has a locally Lipschitz pullback even when a top tie changes the anchor. Ordinary eigenvalue differentiation suffices almost everywhere. The simple-root and weak-gradient justification for $X$ is in [the pair calculation](edge-pairs.md). For (4), moving roots satisfy $|q_i|\le Ch y_i$, so the derivative of each diagonal length is bounded by $Ch$ times that length. This controls normalization along the flow even at very small lengths. Equivalently truncate away from zero lengths and pass by chi-square inverse moments. All exceptional errors below against a fixed polynomial in $n$ times the displayed quantities have arbitrarily small inverse-power bounds by these observations and Gaussian moments.

## 3. Bounds on the fields

We use the [spectral counts and diagonal estimates (3)](edge-averaging.md#2-spectral-inputs-and-a-check-of-the-weighted-inverse) with exponent $\theta$ in place of $1/10000$. They use the [averaged local law, Theorem 2.4 (2.13)](https://arxiv.org/pdf/1308.5729#page=6) near the upper edge and the [Gaussian tail bounds](edge-balls.md#1-statement). The required facts are $|y_1-b|\le 2h\log n$, at most $O(n t^{3/2})$ labels within $t$ of the upper edge at dyadic scales from $\eta/2$ through constants, and, for $J=\{j\le k:y_j<b-4\eta\}$,
$$
 \sum_{j\in J}(b-y_j)^{-1}
 =n(b-|1-g|)/(2b)+O(n\sqrt\eta),\qquad
 \sum_{j\in J}(b-y_j)^{-2}=O(n/\sqrt\eta).
$$
Constant changes in the first scale only change constants in the count. The [generalized eigenvector estimate](edge-averaging.md#3-speed-along-a-straight-path) gives
$$
 |X-Y|=\widetilde O(n^{-1/3}),\qquad
 \mathcal D X=1+\widetilde O(n^{-2/3}),\qquad \mathcal D Y=1
 \tag{6}
$$
on the good set. For the speed use the estimate at zero, splitting at $b-\eta/2$. In the notation there the metric-normalized maximizer has squared mass $\widetilde O(n^{-2/3})$ below that cut, total squared norm $1+\widetilde O(n^{-1})$ and the derivative of the metric divided by $h$ costs $\widetilde O(n^{-1})$. Every label above the cut has unit standardized velocity here. No gap bound is needed. The trace norms of $\mathcal D W,\mathcal D D_0,\mathcal D C$ are $\widetilde O(h)$ since at most $\widetilde O(1)$ roots move. Thus $\mathcal D S=\widetilde O(h)$ as well.

The important estimates are
$$
 |L|+|\mathcal D L|=\widetilde O(1),\qquad
 \|\nabla_y L\|_1=\widetilde O(h^{-1}),\qquad
 |\mathcal B L|=\widetilde O(n^{-1/3}).
 \tag{7}
$$
To verify them, split (3) into the divergence, the near-near pairs and the sum over moving indices $i$ of
$$
 q_i B_i,\qquad
 B_i=\nu/y_i-n/2+\sum_{j\in J}(y_i-y_j)^{-1}.
$$
Freeze membership for each pointwise derivative. The far velocities and their derivatives vanish locally. The leading order cancels in $B_i$, leaving $O(n\sqrt\eta)$ by the two sums and $|y_i-b|\le3\eta$. The derivative in all roots has first norm $O(n/\sqrt\eta)$. Near-near divided differences and single divergence terms are $O(h/\eta)$ with first derivatives $O(h/\eta^2)$ including the anchor derivative. Their number is $\widetilde O(1)$. Together with $\|\nabla_y q_i\|_1=O(h/\eta)$ these bounds give the first two estimates of (7).

For the last estimate, (5) and the [row bounds](edge-triangle.md#2-spectral-inputs-and-notation) give uniformly
$$
 \mathcal B y_i=h\{y_i^2-(1+g)y_i+\widetilde O(n^{-1/2})\}.
$$
All near velocities are consequently $hm+\widetilde O(h n^{-1/2})$. The divergence, the near-near divided differences and the factors $q_i$ are unchanged by translating every near label together, since the anchor translates too and $\chi$ is locally constant. Their contributions when differentiated therefore cost only $\widetilde O(n^{-1/2})$, using the derivative bounds above, including the factor $B_i$ for derivatives of $q_i$. For the remaining derivatives,
$$
 |q_i\mathcal B B_i|
 \le C h^2\left(n+\sum_{j\in J}\left[
 \frac1{y_i-y_j}+\frac{O_\varepsilon(n^{-1/2+\varepsilon})}{(y_i-y_j)^2}
 \right]\right)=\widetilde O(n^{-1/3}).
$$
Here the smooth polynomial part of the velocity supplies one factor of the gap. A fixed center in $\phi$ lacks the common translation cancellation. Merely applying the first-norm gradient bound to the entire angular velocity gives $\widetilde O(1)$, too large for this proof.

## 4. Direct comparison at the narrow width

From (4) with $Z=1$, positivity and (6), $\mathbb E K_X,\mathbb E K_Y=\widetilde O(1)$. Cover intervals by translates of the inner half of the kernel to obtain probability $\widetilde O(|I|+w)$ for each variable. Thus
$$
 \mathbb E|H_X-H_Y|=\widetilde O(n^{-1/3}).
$$
Indeed off the exceptional set the two primitives agree unless $Y$ lies within $w+\widetilde O(n^{-1/3})$ of $x$. Applying (4) again with $Z=1$ now compares $q$ to $\mathbb E K_Y$ to this precision.

Using (4) with $Z=S$, followed by angular integration against $L H_X$, gives
$$
\begin{aligned}
 \mathbb E[S K_X]
 &=\mathbb E[(\mathcal D S+SL)H_X]+\widetilde O(n^{-2/3}),\\
 \alpha^{-1}\mathbb E[S L H_X]
 &=\mathbb E[(\mathcal B L)H_X-L M K_X].
\end{aligned}
$$
In the first line the speed error uses $|S|=\widetilde O(1)$ from fixed-degree moments. Since $|M-m|=\widetilde O(n^{-1/2})$, (7) yields
$$
 G'/m=\mathbb E[L K_X]+\widetilde O(n^{-1/3})
     =\mathbb E[(\mathcal D L+L^2)H_Y]+\widetilde O(n^{-1/3}).
$$
The last equality uses (4) and the primitive comparison. This same expectation equals $(\mathbb E K_Y)'$ up to errors smaller than any inverse power, by two integrations with $\mathcal D Y=1$ on the good set. The first uses $K_Y$ as test instead of the primitive, the second is (4) with $Z=L$. The resulting primitive expression is Lipschitz with constant $\widetilde O(1)$ since $\mathbb E K_Y=\widetilde O(1)$ and the exceptional contribution to its derivative is negligible.

Finally $\operatorname{tr}W\sim\chi^2_{np}/n$ is independent of $R=y_1/\operatorname{tr}W\ge 1/k$. Its density and first two derivatives are uniformly bounded. For instance the absolute characteristic function is $(1+4t^2/n^2)^{-np/4}$, whose integral with weight $1+t^2$ is bounded by splitting at $n/2$ or evaluating a beta integral. Conditioning on $R$ gives $\|f_W^{(j)}\|_\infty\le C(hk)^{j+1}$ for $j=0,1,2$. Hence undoing the width $w$ in the Gaussian density and slope costs $O(n^{-3})$ or less. This proves (1)–(2).

For $g\to\gamma$ the [singular-value secant argument](edge-transport.md#5-derivative-on-the-broader-scale) identifies the slope limit with $f_1'$ throughout the logarithmic window. Beyond the window use (4) for $Y$, the polynomial kernel bound and the tail probabilities, then remove smoothing as above. The finite comparison itself uses no rate for the Tracy–Widom law.

## 5. Other signed weights and checks

Two consequences used in [the audit](edge-sign-audit.md) are
$$
 |\mathbb E[T K_X]|+|\mathbb E[(S^2-1)K_X]|=\widetilde O(n^{-1/3})
 \tag{8}
$$
for the triangle $T$ of [equation (1)](edge-triangle.md#1-statement). For $Z=T$ use (4). Here $\mathcal D T=\widetilde O(h)$ by its cubic trace expression. Apply sphere integration with eigenvalue $6n$ to $\mathbb E[T L H_X]$. The derivative on $H_X$ costs $\widetilde O(1/(nh))$ after division by $6n$, since $\langle\nabla T,\nabla\lambda\rangle=\widetilde O(1)$. For the derivative on $L$, the gradient of $T$ as an $n\times p$ matrix has bounded operator norm on the good set. Indeed each trace gradient is $2j U(C^{j-1}-\operatorname{diag}(C^j))$. Thus the velocities of all roots of $W$ along this direction at fixed lengths are bounded, by differentiating $W=D_0^{1/2}U^\top U D_0^{1/2}$. Apply (7).

For $Z=S^2-1$, $\mathcal D Z=\widetilde O(h)$ and
$$
 \mathbb E[(S^2-1)L H_X]
 =\mathbb E[(\Gamma-1)L H_X]+\alpha\mathbb E[S\mathcal B(L H_X)],
 \qquad \Gamma=|\nabla S|^2/(4n).
$$
Here $\Gamma-1=\widetilde O(n^{-1})$ by the [trace variance calculation](edge-sign-affine.md#5-local-signed-masses-and-the-finite-slope) and the fixed-degree polynomial moment bound. Equation (7) gives (8).

[Exact checks](check_sign_audit.py) compare the divergence and log-density score in 25 small shapes to a first-order polynomial calculation on the full Jacobian and squared density. [Numerical checks](moving_score_test.py) use 32,768 matrices per shape for $16\times8$, $16\times16$, $8\times16$ and $48\times24$. They test (4) for $S,L$, its $Y$ version for $L$, and the angular identity for $S L H_X$ with a Gaussian primitive minus $1/2$. For this finite diagnostic the window uses $\eta=\min(b/10,1.5h)$ and a $C^3$ step that cuts off low roots. Gaussian decay replaces the upper cutoff. The integration identities still hold, while the asymptotic window bounds are not assumed for this choice. The largest absolute mean divided by its estimated standard error among the 16 checks was 2.09 or less. Changing the directional difference step from $10^{-5}$ to $3\cdot10^{-5}$ changed the first 512 probes per shape by at most $0.000037$. At $8\times16$ the measured root mean square of $\mathcal B L$ was about 15. The asymptotic bounds do not guarantee small finite errors.

Transport arguments for log gases have extensive precedents, including [Bekerman, Figalli and Guionnet](https://arxiv.org/abs/1311.2315) and [Peilen](https://doi.org/10.1002/cpa.22175). The specific point to compare is the derivative of the anchored Laguerre score along a spherical trace gradient with lengths fixed. No priority claim or formal verification.
