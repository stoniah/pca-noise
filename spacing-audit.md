# Audit of the conditional spacing bound

**Candidate hand proof · 31 December 2026**

[Original spacing argument](edge-spacings.md) · [Exact checks](check_spacing_audit.py) · [Finite experiment](spacing_audit_test.py)

The [earlier bound (9)](edge-spacings.md#4-all-other-harmonics-in-the-lipschitz-supremum) leaves an error $O_\epsilon(n^{-11/6+\epsilon})$ after the exact pair term. Is there really a change that large? This audit predicts a smaller, **sharp order $n^{-2}$**. The first term left is the triangle. It also survives the normalization that cancels the leading pair dilation.

There are two distinct issues. Controlling all Lipschitz tests after removing the exact pair requires ruling out the disjoint pair statistic. Replacing the exact pair by a dilation then requires a *signed* estimate for differences of compressed diagonals. A pointwise estimate at the available precision would obscure the triangle. Both issues can be treated by changing the first few Gaussian roots jointly. An [exact example](#7-tests-and-failure-of-global-inversion) rules out global inversion of that change.

## 1. Statement

Use $p$ independent uniform unit columns in $\mathbb R^n$, $g=p/n\to\gamma\in(0,\infty)$, $C=U^\top U$ with descending roots $\lambda_i$. Put
$$
b=(1+\sqrt g)^2,\quad h=b^{2/3}g^{-1/6}n^{-2/3},\quad
\mu=1+g,\quad G_i=(\lambda_i-\lambda_{i+1})/h .
$$
Stack $V_i^{(a)}=G_i(b/\lambda_{i+1})^a$, $1\le i\le d$, for a fixed number of bounded deterministic powers as in [the spacing definitions](edge-spacings.md#1-statement). The dimension $m$ and $r=d+1$ are fixed. Use Euclidean lengths. Let $P$ average independent entry signs exhaustively, $\nu^*$ the resulting random law of $V$ and $\nu$ its exact fresh law. No centering of the data is performed. Write $\widetilde O$ for a bound allowing $n^\epsilon$ for every $\epsilon>0$. Random error norms are over the original matrix. Within deterministic matrix bounds the subscripts 1 and 2 on vectors mean the usual coordinate norms. Throughout, $U$ is the uncentered column normalization of an iid standard Gaussian matrix when we use a coupling.

Let $B_j=u_j u_j^\top-I/n$, $N=\binom p2$, $k=\sqrt{(n+2)/(2(n-1)N)}$. Use the [pair and triangle scores](edge-triangle.md#1-statement)
$$
S=kn\sum_{j<l}\mathrm{tr}(B_j B_l),\qquad
T=6\sum_{j<l<q}\mathrm{tr}(B_j B_l B_q),\qquad v_T=\mathbb E T^2 .
$$
$\mathbb E S^2=1$ and $v_T\to6\gamma^3$. For $PS,PT$ replace each $B_j$ by its diagonal. The observable factors and slopes are
$$
\begin{aligned}
L&=kPS,& e_a&=b+2(1-a)\sqrt g,\\
K&=\frac{2PT}{n v_T},& f_a&=4b\sqrt g+3(1-a)g .
\end{aligned}
\tag{1}
$$
Write $A_2,A_3$ for the block diagonal matrices with blocks $e_a I_d,f_a I_d$ and $D_s=L A_2+K A_3$. The symbol $D_s$ denotes a random **increment**.

**Claims.** Uniformly over 1-Lipschitz functions vanishing at zero,
$$
\left\|\sup_\phi\left|P\phi(V)-\mathbb E\phi(V)
-PS\,\mathbb E[S\phi(V)]-\frac{PT}{v_T}\mathbb E[T\phi(V)]\right|\right\|_2
=\widetilde O(n^{-7/3}).
\tag{2}
$$
Writing $e,f$ for the vectors of block slopes, the transport predictions are
$$
\begin{aligned}
\big\| W_1\big(\nu^*,(I+D_s)_\#\nu\big)\big\|_2
 &=\widetilde O(n^{-13/6}),\\
\left\|W_1(\nu^*,\nu)-|Le+Kf|\,\mathbb E|G|\right\|_2
 &=\widetilde O(n^{-13/6}).
\end{aligned}
\tag{3}
$$
The pushforward uses the observed factors to transform a fresh draw. In particular with one block at $a_*=1+b/(2\sqrt g)$,
$$
n^2 W_1(\nu^*,\nu)\ \Longrightarrow\
\frac{10(1+\sqrt\gamma)^2}{\sqrt3\,\gamma} M_d |Z|,
\qquad Z\sim N(0,1).
\tag{4}
$$
Second moments converge too. Here $M_d=\lim\mathbb E|G|>0$ is the [Airy gap constant](edge-spacings.md#1-statement). At this power the same limit holds for $n^2$ times the Lipschitz supremum with only the exact signed pair removed. For ordinary gaps that supremum also has sharp root mean square order $n^{-2}$, with a different constant.

The argument below gives a separate estimate for the fresh laws of a fixed vector of leading roots in total variation. **Only the fresh comparison** has this property. The exhaustive sign reference has finite support at each size.

## 2. A joint change of Gaussian roots

**Follow-up.** The [joint shift audit](joint-shift.md) gives another derivation of (5) and the signed estimates (11). It uses the signed Jacobian identity and ties the selected Gaussian roots before averaging over the frame. It also proposes a faster comparison for the marginal law of the gaps. The remaining harmonic estimates in Sections 4–6 require separate scrutiny.

Write $W=X^\top X/n=Q\,\mathrm{diag}(y)\,Q^\top$ for real standard Gaussian data, $D=\mathrm{diag}(W)$ as a diagonal matrix and $C=D^{-1/2}WD^{-1/2}$. The frame $Q$ is Haar independent of the ordered positive roots $y_1>\ldots>y_l$, $l=\min(n,p)$, after randomizing signs and the null frame. Pad $y$ with zeros. Set $Y=(y_1,\ldots,y_r)$, $X_c=(\lambda_1,\ldots,\lambda_r)$ and $F=(Q,y_{>r})$. The following comparison keeps the frame and **all** the Gaussian roots below the selected ones,
$$
d_{\rm TV}\big(\operatorname{Law}(X_c,F),\operatorname{Law}(Y,F)\big)
=\widetilde O(n^{-1/3}).
\tag{5}
$$
Keeping $F$ allows signed weights with no regularity as functions of $F$. Equivalently, (5) bounds the **average** total variation of the two conditional root laws given $F$. It gives no uniform rate over all frames and tails.

### First inverse gaps and variation of the density

Use a small $\theta>0$ and $\delta=n^{-2/3+\theta}$. Intermediate losses $n^{C\theta}$ have fixed $C$, and $\theta$ can be chosen arbitrarily small. A good event below has complement of probability $O_D(n^{-D})$ for all fixed $D$. Use the [fixed-rank moment and metric estimates](edge-spacings.md#2-simultaneous-control-of-the-first-few-roots) and the [Gaussian shell bounds (3)](edge-averaging.md#2-spectral-inputs-and-a-check-of-the-weighted-inverse). In particular $|y_i-b|<\delta$ through $r+1$ on a good event. Put $J=\{j:y_j<b-4\delta\}$, $I=J^c$. With $\xi=(|n-p|-1)/2$,
$$
\begin{aligned}
|I|&=O(n^{3\theta/2}),\\
\sum_{j\in J,\ j\le l}(b-y_j)^{-1}
  &= n/2-\xi/b+\widetilde O(n^{2/3}),\\
\sum_{j\in J}(b-y_j)^{-1}&=O(n),\qquad
\sum_{j\in J}(b-y_j)^{-2}=\widetilde O(n^{4/3}).
\end{aligned}
\tag{6}
$$
The first sum excludes padded zeros because it differentiates the density. The last two include them for the metric perturbation. These bounds use [the averaged law (2.13)](https://arxiv.org/pdf/1308.5729#page=6) near the upper edge only.

Let $\rho$ be the [real Laguerre density](https://arxiv.org/pdf/math/0607331#page=5) in these units. For $i\le r$ define the partial sum of log derivatives
$$
H_i=\sum_{a\le i}\partial_a\log\rho
=\sum_{a\le i}(\xi/y_a-n/2)+
 \sum_{a\le i<j\le l}(y_a-y_j)^{-1}.
$$
Its mean is zero by integration in each ordered coordinate. The Vandermonde kills collision boundaries. Absolute integrability at a collision follows by canceling one linear factor. At zero the unselected positive roots still have exponent at least $-1/2$, and the selected roots have bounded fixed inverse moments for large dimensions by interlacing with a fixed Gaussian Gram minor and its chi-square determinant.

On the good event the far sum for each $a$ cancels $n/2-\xi/y_a$ to $\widetilde O(n^{2/3})$ by (6). Every remaining term is positive, including $1/\Delta_i$ for $\Delta_i=y_i-y_{i+1}$. Off that event $H_i-1/\Delta_i$ is still bounded below by the one-body sum. Its negative part there costs a negligible amount by the inverse moments. Hence
$$
\mathbb E\Delta_i^{-1}+\mathbb E|\partial_i\log\rho|
=\widetilde O(n^{2/3}),\qquad i\le r.
\tag{7}
$$
Indeed bound $\mathbb E(1/\Delta_i-H_i)_+$ first, then $\mathbb E|H_i|=2\mathbb E(H_i)_-$ and difference consecutive sums. The same proof works at $p=n$. A second inverse moment would diverge.

### Injectivity on a restricted chamber

Here are details on uniformity as the top coordinates vary with $F$ fixed. Use the open box $|y_i-b|<\delta$ for $i\le r$ with the order constraints, including $y_r>y_{r+1}$. On a good set of $F$, throughout the box
$$
\begin{aligned}
E=Q^\top(D-I_p)Q,\qquad
\|E\|_{\rm op}+\max_{ij}|Q_{ij}|&=\widetilde O(n^{-1/2}),&
\max_{ij}|E_{ij}|&=\widetilde O(n^{-1}).
\end{aligned}
$$
Indeed (6) only uses the tail once the selected roots are inside. Starting at a good sample, moving the first $r$ roots by $O(\delta)$ changes each $D_{jj}$ by $\widetilde O(\delta/n)$ by the entry bound on $Q$. This also proves the estimates at the tied vector $Y^0=(b,\ldots,b)$. One can define the good set using the estimates at $Y^0$ and on the tail, so its membership does not restrict $Y$.

In the $Q$ basis let $w_i=Q^\top D^{-1/2}\omega_i$ for the unit eigenvector $\omega_i$ of $C$. Then $\mathrm{diag}(y)w_i=\lambda_i(I_p+E)w_i$. Uniformly for $i\le r$,
$$
|\lambda_i-y_i|=\widetilde O(n^{-1}),\qquad
\|w_i\|_1=\widetilde O(1).
\tag{8}
$$
To recall why there is no separation hypothesis here, test on the first $i$ axes for the lower bound. On $J$ invert the equation after scaling by $T_i^{-1/2}$ with $T_i=\mathrm{diag}(\lambda_i-y_j)_{j\in J}$. The norm of $T_i^{-1/2}E_{JJ}T_i^{-1/2}$ is $\widetilde O(n^{-1/6})$ by the shell calculation in [Section 2 of the spacing proof](edge-spacings.md#2-simultaneous-control-of-the-first-few-roots). The resulting bound $\|T_i^{1/2}w_{i,J}\|_2=\widetilde O(n^{-1/2})$ and (6) give the $\ell^1$ estimate on the whole fixed-dimensional top span. Reverse min-max gives the upper bound. These deterministic steps also work through rank loss.

Now impose $\Delta_i>u=n^{-1+B\theta}$ for $i\le r$, with fixed $B$ larger than the constants multiplying $\theta$ in (8) and the entry bounds below. Choose $B\theta<1/3$. The domain is convex for each $F$ and the discarded probability is $\widetilde O(n^{-1/3})$ by (7). With $\Delta=\min_{i\le r}\Delta_i$ and suitable eigenvector signs,
$$
\begin{split}
|(w_i)_j|&\le \frac{\widetilde O(n^{-1})}{|y_j-\lambda_i|},\qquad j\ne i,\\
\|w_{i,I}-{\bf e}_i\|_2
&\le\widetilde O(n^{-1}/\Delta+n^{-2/3}).
\end{split}
\tag{9}
$$
The first estimate is the eigen-equation and (8). For the second, the other near entries use $\Delta/2$ as a lower bound. The far squared norm is $\widetilde O(n^{-2/3})$ by (6). Metric normalization changes the squared norm by $\widetilde O(n^{-1})$. Include $|y_{r+1}-b|<\delta$ in the good set of $F$ so that (8) applies at rank $r+1$ as well. Then each consecutive selected-root gap, including the last one to $\lambda_{r+1}$, is at least $u/2$.

Differentiation of the metric equation gives the exact Jacobian of $Y\mapsto X_c$,
$$
\partial_{y_a}\lambda_i=(w_i)_a^2-
\lambda_i\sum_j \omega_{ij}^2 Q_{ja}^2/D_{jj},\qquad a\le r.
\tag{10}
$$
Thus the Jacobian differs from identity by $\widetilde O(n^{-1}/\Delta+n^{-2/3})$ in norm. Its supremum is $o(1)$ on the restricted chamber, by the choice of $B$. Integrate on segments to obtain injectivity and a positive determinant there. The expected determinant error on this domain is $\widetilde O(n^{-1/3})$ by (7).

### Cost in total variation

The line segment from $Y$ to $X_c$ stays in the ordered chamber above the frozen tail. Along it the far cancellation from (6) persists since the displacement is $\widetilde O(n^{-1})$. Near denominators for pairs involving a selected root stay at least $\Delta/2$, and the number of near roots is $\widetilde O(1)$. Consequently
$$
|\log\rho(X_c,y_{>r})-\log\rho(Y,y_{>r})|
\le\widetilde O(n^{-1})(n^{2/3}+\Delta^{-1}).
$$
All constants multiplying $\theta$ in the entry, shell and displacement bounds are independent of $B$. Fix $B$ large enough to dominate them, then take $\theta$ sufficiently small for the desired final loss. This is uniformly $o(1)$ there and integrates to $\widetilde O(n^{-1/3})$. With the Jacobian bound it controls the integral over the restricted chamber of the absolute density change, including the volume factor. For each fixed frame and tail the reference mass outside the image is at most the excluded source mass plus that integral, by subtraction from the same total mass. Integrate over frame and tail and add the excluded source once more. This proves (5) without a global bound on the number of preimages. In particular (7) only enters through integrals in the original density. One never needs an inverse-gap moment under the new law.

## 3. Two signed uses of the joint comparison

Let $\psi$ be any measurable test of $r$ roots with $|\psi|\le1$. Use $S$ evaluated on the normalized columns and put $R=\mathrm{diag}((C^2)_{jj}-\mu)$ and $a_i=\omega_i^\top R\omega_i$. The two estimates we need are
$$
|\mathbb E S\psi(X_c)|=\widetilde O(n^{-1/3}),\qquad
|\mathbb E (a_i-a_j)\psi(X_c)|=\widetilde O(n^{-4/3}),\quad i,j\le r .
\tag{11}
$$
In the second estimate, bounding each weight separately in first norm only gives $\widetilde O(n^{-1})$. The difference matters.

### The pair score

Freeze the first $r$ Gaussian roots at $Y^0$ in $S$. The result is bounded by $\widetilde O(1)$ on a good set of $F$. Indeed the original $S$ has bounded fixed moments. Changing $Y$ within the box changes $\mathrm{tr}\,C^2$ by $O(\delta)$ there. The change in $W$ has trace norm $O(\delta)$ and the diagonal normalizers change by $O(\delta)$ in trace norm too, since taking diagonals contracts trace norm. All relevant operator norms are bounded. Set the frozen score to zero off the good set. This costs a negligible amount in expectations involving $S$ by Hölder. Applying (5) with this frozen weight and undoing the freeze reduces the first assertion to bounding $\mathbb E S\psi(Y)$.

Put $\mu_+=1+(p+1)/n$ and $H=\mathrm{tr}\,W^2-2\mu_+\mathrm{tr}\,W+p\mu_+$. Then $\|S-(kn/2)H\|_2=O(n^{-1/2})$. Condition on $C$ and write $d_j=D_{jj}-1$. The conditional mean of $H$ is $\mathrm{tr}\,C^2-\mathbb E\,\mathrm{tr}\,C^2$ since $\mathbb E d_j^2=2/n$. The random remainder consists of
$$
2\sum_j d_j((C^2)_{jj}-\mu_+)
+\sum_j(d_j^2-2/n)+\sum_{j\ne q}d_jd_q C_{jq}^2 .
$$
Independence, the $O(n^{-1})$ diagonal variance and $\mathbb E C_{jq}^4=3/(n(n+2))$ for distinct labels give the stated cost.

For smooth compactly supported tests, Gaussian integration by parts with velocity $X(W-\mu_+ I_p)$ gives
$$
\mathbb E H\psi(Y)=\frac2n\,\mathbb E
 \sum_{i\le r} y_i(y_i-\mu_+)\partial_i\psi(Y).
$$
Indeed the ordinary divergence of $XW$ is $(n+p+1)\mathrm{tr}\,W$ and the induced root velocity is $2y_i(y_i-\mu_+)$. The derivative at simple positive roots suffices by local Lipschitz continuity. For tests supported in a fixed bounded neighborhood of the top roots integrate again, now in the ordered Laguerre density. By (7) the resulting signed measure has variation $\widetilde O(n^{-1/3})$ there. Extend to bounded Borel tests by uniqueness of finite measures and discard the complement of the neighborhood by the moment bounds. This proves the first part of (11).

### Compression of fixed powers

For any fixed positive integer $q$, let $m_q=\mathbb E(C^q)_{11}$ and $R_q=\mathrm{diag}((C^q)_{jj}-m_q)$. In particular $m_2=\mu-1/n$. Define $H^{[q]}=Q^\top D R_q Q$. We need
$$
\|H^{[q]}\|_{\rm op}=\widetilde O(n^{-1/2}),\qquad
\max_{ij}|H^{[q]}_{ij}|=\widetilde O(n^{-1}).
\tag{12}
$$
These are good-event bounds. This extends [the quadratic estimate (16)](edge-sign-profile.md#5-from-a-deterministic-density-to-a-conditional-cdf).

First all off-diagonal entries of fixed $C^t$ and centered diagonal entries are $\widetilde O(n^{-1/2})$. Their means are given by column signs and exchangeability. The sphere Poincaré inequality gives variance $O(1/n)$ from the gradient bound $2t\|U\|_{\rm op}^{2t-1}$, and fixed polynomial moments give the simultaneous estimate as in [the trace calculation](trace-generator.md#2-a-calculation-on-the-product-of-spheres). Expand the diagonal of $W^q$ to first order in the radii. Its term at $j$ is
$$
(C^q)_{jj}+d_j(C^q)_{jj}+
\sum_{t=1}^{q-1}\sum_l d_l(C^t)_{jl}(C^{q-t})_{lj}
+\widetilde O(n^{-1}).
$$
The Taylor remainder uses the operator bound on $\mathrm{diag}(d)$. For $l\ne j$ condition on $C$. The coefficients have squared sum $\widetilde O(n^{-1})$, giving $\widetilde O(n^{-1})$ for each such sum by the independent radii and their polynomial moment bounds. Thus $D R_q$ differs in operator norm by $\widetilde O(n^{-1})$ from
$$
\mathrm{diag}((W^q)_{jj}-m_q)
-\left(m_q+\sum_{t=1}^{q-1}m_t m_{q-t}\right)(D-I_p).
$$
The normalized trace $\mathrm{tr}\,W^q/p=m_q+\widetilde O(n^{-1})$ follows by summing this expansion, using the bounded centered trace moments and $\mathrm{tr}\,W-p=\widetilde O(1)$. Now condition on $y$. For a polynomial $P_0$ with bounded coefficients of fixed degree and $\mathrm{tr}\,P_0(W)=\widetilde O(1)$, the diagonal of $P_0(W)$ compressed in the $Q$ basis has diagonal means $(\mathrm{tr}\,P_0(W)+2P_0(y_i))/(p+2)$ and off-diagonal means zero. On the common set of small Haar entries and diagonal entries, both $\widetilde O(n^{-1/2})$, each compressed entry has Lipschitz constant $\widetilde O(n^{-1/2})$ in the frame. The external column derivatives use the small diagonal. The diagonal change uses the norm of the coordinatewise product of two frame columns. Extension, polynomial clipping and [concentration on each determinant component](https://case.edu/artsci/math/mwmeckes/elizabeth/Haar_notes.pdf#page=38) as in [the compression proof](edge-spacings.md#2-simultaneous-control-of-the-first-few-roots) give (12). Here the small-entry conditions have high conditional probability by concentration of individual rows, and changing two column signs gives the zero off-diagonal means on each determinant component. The two conditionings estimate separate failure probabilities.

By (8), $\omega_i^\top R_q\omega_i=\widetilde O(n^{-1})$ for selected roots. Replacing $m_2$ by $\mu$ preserves these bounds. Denote the corresponding compressed matrix by $A=Q^\top D R Q$.

### Freezing a compressed diagonal

The formula $D R=\mathrm{diag}((WD^{-1}W)_{jj})-\mu D$ gives
$$
\max_{j}|\partial_{y_a}(D R)_{jj}|=\widetilde O(n^{-1}),\qquad a\le r,
\tag{13}
$$
throughout the box. Indeed $WD^{-1}Q_{\cdot a}=y_a Q_{\cdot a}+O(n^{-1/2+C\theta})$ in maximum norm by the operator bound on $D^{-1}-I_p$. Differentiating $W$ gives twice its product with $Q_{\cdot a}$ coordinatewise, and differentiating $D^{-1}$ costs $\widetilde O(n^{-1})$ in operator norm. Thus (12) for $A$ extends to the tied vector, as did the bounds for $E$.

A plain replacement of $w_i$ by $\mathbf e_i$ can lose order $1/n$ through the far coordinates. Keep their first contribution. Superscript $0$ means evaluation at $Y^0$ with the other variables unchanged. On the good set of $F$ put
$$
Z_i=A^0_{ii}-2b\sum_{l\in J}
  \frac{A^0_{il}E^0_{li}}{b-y_l}.
\tag{14}
$$
Use zero off that set. We can choose the good set invariant under permutations of the first $r$ columns of $Q$, by intersecting the finitely many images of the conditions at $Y^0$. In particular $|Z_i|=\widetilde O(n^{-1})$ and $\mathbb E[Z_i-Z_j\mid y]=0$ by Haar symmetry. We verify
$$
\mathbb E|a_i-Z_i|=\widetilde O(n^{-4/3}).
\tag{15}
$$

The small-gap set discarded in Section 2 costs $\widetilde O(n^{-4/3})$ by (12), (8) and its probability. On the restricted domain write $w=w_i$ and split $a_i=w^\top A w$ into near and far coordinates. By (7) and (9), replacing $w_I$ by $\mathbf e_i$ in the near and cross terms costs $\widetilde O(n^{-4/3})$ in first norm, since $\|w\|_1=\widetilde O(1)$ and $|I|=\widetilde O(1)$. For the two-far term use shells $s,t$ of distances from $b$ in $J$, including a constant-scale last shell. Each has at most $O(ns^{3/2})$ entries at scale $s$. We have
$$
\|w_s\|_2\le\widetilde O(n^{-1/2}s^{-1/4}),\qquad
\|A_{st}\|_{\rm op}+\|E_{st}\|_{\rm op}
\le\widetilde O\big(\min(n^{-1/2},(st)^{3/4})\big).
$$
The first bound uses (9), the second uses operator and Frobenius norms. The shell estimates apply uniformly on the same good set used in (12). Their product in a bilinear form with two such vectors costs
$$
\widetilde O\left(n^{-1}\min\big(n^{-1/2}(st)^{-1/4},(st)^{1/2}\big)\right)
=\widetilde O(n^{-4/3}).
$$
There are only logarithmically many shells. In the cross term insert exactly
$$
w_J=-\lambda_i T_i^{-1}(E_{JI}w_I+E_{JJ}w_J).
$$
The vector $T_i^{-1}A_{Ji}$ has the same shell bounds as $w_J$, so the $E_{JJ}$ term has the same small cost. Replacing $w_I$ in the remaining term uses (9) and the inverse sum in (6). The outside $\lambda_i$ can be replaced by $b$ at cost $\widetilde O(\delta/n)$. Replacing $T_i^{-1}$ by the inverse distances from $b$ costs $\widetilde O(n^{-2}\delta\sum_{l\in J}(b-y_l)^{-2})=\widetilde O(n^{-4/3})$. Finally freezing the entries of $A,E$ costs $\widetilde O(\delta/n)$ by (13) and (6). On the exceptional sets of superpolynomially small probability the original $a_i$ is polynomially bounded by $\|C\|_{\rm op}\le p$ and the truncated $Z_i$ is bounded. This proves (15).

Transfer the expectation weighted by $Z_i-Z_j$ from $X_c$ to $Y$ using (5). The cost is $\widetilde O(n^{-4/3})$ and the resulting expectation is zero. This proves the second assertion of (11). No conditional independence of the normalized eigenvectors has been assumed.

## 4. Checking both infinitesimal dilations

Work with smooth 1-Lipschitz $\phi$ vanishing at zero. As in [the original proof](edge-spacings.md#2-simultaneous-control-of-the-first-few-roots), smoothly bound the denominator roots away from zero and infinity, leaving $[b/2,2b]$ unchanged. Restoring them costs less than any inverse power in the final estimates by the inverse moments, exceptional probabilities and Jensen. The estimates for the bounded denominator version extend to these final claims even though one need not compare derivatives of a Lipschitz test at nearby points. Indeed the clipped and original statistics, and their derivatives where defined, coincide on the good event. No uniform bound on the Hessian is used.

The generator on the product of spheres is denoted $\mathcal L=-\Delta_{\rm sph}/(2n)$ with $\Gamma(U_1,U_2)=\langle\nabla U_1,\nabla U_2\rangle/(2n)$. For $t_q=\mathrm{tr}\,C^q$,
$$
\Gamma(t_q,\lambda_i)=\frac{2q}n\left(\lambda_i^q-
\lambda_i\sum_j (C^q)_{jj}\omega_{ij}^2\right).
$$
This is [the tangent gradient identity (7)](edge-spacings.md#3-pair-coefficient-and-its-derivative). In particular $\mathcal L S=2 S$, $\mathcal L T=3T$ and $T=t_3-3(\mu-2/n)t_2+\mathrm{constant}$ by expanding the distinct-label sum. We obtain
$$
\begin{aligned}
\mathbb E S\phi(V)&= k\,\mathbb E[\nabla\phi(V)\cdot A_2 V]+\widetilde O(n^{-5/3}),\\
\mathbb E T\phi(V)&=\frac2n\,\mathbb E[\nabla\phi(V)\cdot A_3 V]+\widetilde O(n^{-4/3}).
\end{aligned}
\tag{16}
$$

Indeed the two scalar root velocities after removing $k,2/n$ respectively have polynomial parts
$$
P_2(x)=x(x-\mu),\qquad
P_3(x)=x^3-(1+3g+g^2)x-2\mu P_2(x)
=x((x-\mu)^2-g).
$$
Here $m_3=1+3g+g^2+O(1/n)$ by the three-index trace expansion. For the triangle the root error is $\widetilde O(n^{-1})$ by (12). Differencing two roots and dividing by $h$ costs $\widetilde O(n^{-1/3})$ before the factor $2/n$. For the pair the exact root error is $-\lambda_i a_i$. Replacing $\lambda_i$ by $b$ there costs $\widetilde O(h/n)$. The difference of the remaining errors is tested against a bounded function of the selected roots, namely a gradient component times the clipped power. Equation (11) then gives $\widetilde O(n^{-4/3}/h)=\widetilde O(n^{-2/3})$ before the factor $k$. The denominator derivative needs only the individual error size, since it is already multiplied by a spacing in edge units.

Finally differencing a polynomial gives slope $P_j'(b)$ up to $O(h)$ in any fixed moment, and the denominator contributes $-aP_j(b)/b$. Their sums are exactly $e_a,f_a$ from (1). In particular $e_{a_*}=0$ but $f_{a_*}=5b\sqrt g/2$.

## 5. Independent audit of the Lipschitz supremum

This step rechecks [the earlier harmonic argument (9)–(10)](edge-spacings.md#4-all-other-harmonics-in-the-lipschitz-supremum). We use raw trace products, triangular elimination and a discrete reflection. This avoids the approximate eigenfunction estimate for Hermite products and the infinitesimal three-column flow. For the supremum we use a trigonometric approximation.

### Centered products

Use $Z^\circ=Z-\mathbb E Z$. For every fixed product $M=\prod_s t_{j_s}^\circ$, $j_s\ge2$,
$$
|\mathbb E M^\circ\phi(V)|=O(n^{-1}).
\tag{17}
$$
First $\|\Gamma(t_q,V_i^{(a)})\|_{L^u}=O_u(1/n)$ for fixed $q,u$. Indeed (12) gives the polynomial velocity $x^q-m_q x$ up to $\widetilde O(n^{-1})$ before the factor $2q/n$. The common polynomial cancels to order $h$ in the difference, which absorbs that error. The denominator term is bounded in fixed moments after removing the same factor.

For clarity, setting $t_0=n$, $d_{il}=(C^l)_{ii}$, the [exact trace identities (2)](trace-generator.md#2-a-calculation-on-the-product-of-spheres) give
$$
\begin{aligned}
\mathcal L t_q/q&=t_q-g t_{q-1}
-\frac1n\sum_{s=1}^{q-1}
\left(t_s t_{q-1-s}+t_{q-1}-2\sum_i d_{is}d_{i,q-s}\right),\\
\Gamma(t_q,t_l)&=\frac{2ql}{n}\left(t_{q+l-1}-\sum_i d_{iq}d_{il}\right).
\end{aligned}
$$
Centered traces and centered sums of diagonal products are bounded in every fixed moment. For the latter, the linear terms are centered traces and each product of centered entries costs $O_u(1/n)$ in norm. Thus $\mathcal L t_q^\circ$ is $q t_q^\circ$ plus a bounded linear combination of lower centered traces and $O_{L^u}(n^{-1})$. For $\Gamma(t_q,t_l)$ one gets a bounded constant plus $O_{L^u}(n^{-1})$. The product rule and centering give, with $j=\sum j_s$,
$$
\mathcal L M=j M^\circ+\sum_{M'} c_{M'}(M')^\circ+O_{L^2}(n^{-1}),
$$
with bounded coefficients and strictly smaller index sum in each $M'$. Integrate against $\phi(V)$. The left side is $\mathbb E\Gamma(M,\phi(V))=O(1/n)$ by the first estimate and the product rule. Induction proves (17).

### Fixed harmonic directions

Take unit $L^2$ invariant sums $H$ symmetric under column permutations, separately even and invariant under common rotations, of total harmonic degree $2j$ with $k_0$ active columns. Necessarily $k_0\le j$. We claim for fixed $j$
$$
|\mathbb E H\phi(V)|=
\begin{cases}
O(n^{-1})& k_0=j>0,\\
O(n^{-3/2})& 0<k_0<j .
\end{cases}
\tag{18}
$$
Write $b_j$ for the supremum in the first case, zero for an empty space. For positive slots the degrees are at least two. On $j$ quadratic slots the invariant sums are spanned by disjoint cycles $D_\rho$ indexed by partitions $\rho$ of $j$ into parts at least two. Indeed each traceless matrix needs two external connections in an invariant pairing. The leading Gram matrix for these ordered sums is diagonal with entries $\prod_l m_l!(2l g^l)^{m_l}$, where $m_l$ is the multiplicity of the part $l$. This follows by [the cycle contraction](trace-generator.md#3-checking-the-projection-by-counting-cycles). Matching each edge across the copies is necessary for the full power of $n$. The factor $2l$ includes both ways of matching the parallel edges when $l=2$. Thus coefficients in this basis are bounded for unit sums.

For $k_0<j$ use [the degree lower bound and replacement (4)](orbit-reflection.md#3-raising-the-number-of-active-columns). The exact reflection on a triple preserves the frame operator. A high slot means an active variable supported on even degrees at least four. After spectral conditioning the reflection replaces a kernel containing such a slot by a sum of kernels on one or two more active labels of bounded relative kernel norm. Total degree cannot decrease. To check normalization, write the symmetric unit sum as $\sqrt{\binom p{k_0}}$ times an injection average of a separately centered unit kernel. Each descendant on $s$ slots has norm at most a constant times $\sqrt{\binom p{k_0}/\binom ps}$ before conditioning. Distinct label sets are orthogonal. Split a high slot off orthogonally by its first position before each replacement, and symmetrize after averaging. Only a bounded number of such splits occur here.

Continue until reaching $j$ or $j+1$ slots. At $j$ slots separate the quadratic part and replace any remaining high slot once more. This gives
$$
|\mathbb E H\phi(V)|\le C_j n^{-(j-k_0)/2}(b_j+n^{-1/2}).
\tag{19}
$$
Only the all-quadratic part uses $b_j$. The other terms use the bounded second norm of $\phi(V)$. This reasoning allows an infinite harmonic tail in a reflected slot. In particular it avoids counting degrees produced by the reflection.

We show $b_j=O(n^{-1})$ by induction. The all-quadratic part of $(\prod_{l\in\rho} t_l^\circ)^\circ$ at degree $2j$ equals $D_\rho$ exactly by retaining distinct labels and projecting each outer product to $B_i$. Lower total degrees contribute $O(n^{-1})$ by the induction hypothesis and (19) at lower indices. There is no constant after centering. The remaining degree $2j$ terms have $k_0<j$ and bounded norms by the centered trace moments. For each fixed total degree the number of degree patterns and invariant directions after label symmetry is bounded independently of $n,p$ by the pairing theorem. Applying (17) and (19) and using the bounded Gram inverse gives
$$
b_j\le C_j(n^{-1}+n^{-1/2}b_j).
$$
Absorb for large $n$. The induction starts with the absence of one-column invariant harmonics. To sharpen (19), start over with a higher slot. Replace up to three times, stopping each branch as soon as every slot is quadratic. In a stopped branch the all-quadratic pairing costs $O(1/n)$ in addition to at least one $O(n^{-1/2})$ gain. All continuing branches gain at least $O(n^{-3/2})$ from the three replacements. The number of active labels stays bounded by $k_0+6$. This proves (18).

### The disjoint pair

The [follow-up audit](mixed-gaps.md) keeps the signed derivative in this bound. Its proposed leading term cancels for one common power but survives for different powers tested jointly.

Let $R_4$ be the four-distinct-label component of $S^2$, keeping both orders of disjoint edges. This direction has projected norm of order $1/n$ and could compete directly with the triangle. First
$$
|\mathbb E[(S^2-1)\phi(V)]|=\widetilde O(n^{-4/3}).
$$
To prove it, integrate using $\mathcal L S=2 S$. The two terms are
$$
\mathbb E[(\Gamma(S,S)/2-1)\phi(V)]
+\tfrac12\mathbb E[S\Gamma(S,\phi(V))].
$$
The first centered factor is a bounded-degree invariant polynomial of norm $O(n^{-1})$ by the trace identity. Its pairing is $O(n^{-2})$ by (18). In the second term $\Gamma(S,V)/2=k A_2 V+\widetilde O_{L^2}(n^{-4/3})$ by the pointwise compression estimate of Section 4, using only individual weights. Apply the first half of (11) to $\nabla\phi(V)\cdot A_2 V$ truncated at $n^\epsilon$. Arbitrarily high moments absorb the tail. This gives the desired bound. Here the exact coefficient $k=O(1/n)$ is essential for the signed weight estimate.

For the difference between $S^2-1$ and $R_4$, the terms on fewer than four active labels of total degree eight cost $O(n^{-3/2})$ by (18). All lower degrees together have norm $O(n^{-1})$ since
$$
(\mathcal L-4)(S^2-1)=-2(\Gamma(S,S)-2)
$$
and their eigenvalues lie at most at $3+O(1/n)$. They pair at cost $O(n^{-2})$ by (18). Therefore $|\mathbb E[R_4\phi(V)]|=\widetilde O(n^{-4/3})$ as well.

### Sign contraction and the supremum

For the fixed degrees we now use the [pairing proof for signs](orbit-proof.md#4-extra-decay-above-a-fixed-total-degree). On a common-rotation invariant block of degree $2j$ with $j\ge k_1$, sign averaging has norm at most $C_{k_1} n^{-\lceil k_1/2\rceil/2}$. To recall the large-degree uniformity, one slot of degree at least $2k_1$ suffices by the dimension fraction. Otherwise retain just enough columns to cover $k_1$ doubled index pairs. The finitely many ways to pair indices within each selected slot cover the even-multiplicity entries. In the Haar moment expansion a matching with $a$ edges internal to the first copy and $b'$ connected label groups satisfies $a+b'\le\lfloor 3k_1/2\rfloor$ by tracelessness on singleton groups. Each switch changing the label matching gains at most one free group and costs one power of $n$ in the inverse Gram estimate. This gives $O(n^{-\lceil k_1/2\rceil})$ in squared norm. Orthogonality of labeled harmonic blocks survives sign projection.

Below degree eight the only nonconstant invariant directions are $S,T$. For any fixed finite range $j\ge5$ use $k_1=5$ and (18), giving $O(n^{-5/2})$ after projection. For $j=4$ higher slots cost the same by (18) and $k_1=4$. The all-quadratic four-cycle has projected norm $O(n^{-3/2})$ by [diagonal cycle contraction](edge-sign-audit.md#3-locating-the-first-omitted-random-term), while $R_4$ costs $O(n^{-1})$. Their off-diagonal Gram entry is $O(n^{-1})$ so mixing the two coefficients contributes at most $O(n^{-3})$. This leaves $\widetilde O(n^{-7/3})$ in total after removing the exact pair and triangle. The supremum over tests is taken on each scalar coefficient, followed by the second norm of the projected direction.

For an independent check on the infinite tail, restrict tests to the box $[-n^2,n^2]^m$, which contains the clipped statistic for large $n$. Extend by even reflection in its faces to a torus of side $4n^2$. The extension retains its Lipschitz bound by folding coordinates. Convolve with a product Fejér kernel of degree $M=\lceil n^6\rceil$ in each variable. The uniform error is $O_m(n^2\log M/M)$ by integrating $\min(M,1/(Mt^2))$ against distance on the unit circle. Projecting the error onto degrees $2j$ with $j\ge4K_0$, $K_0=4m+6$, and then averaging signs costs the same order in the second norm of the supremum. Indeed subtract the finitely many lower invariant directions from the full sign average, each with a coefficient bounded by the uniform error.

For the polynomial approximation Parseval bounds the Euclidean norm of its Fourier coefficients by $O_m(n^2)$. Each frequency evaluated at $V$ has modulus one and invariant inputs, so its projected tail after signs has second norm $O(n^{-K_0})$. Pointwise Cauchy–Schwarz in the frequency sum, then expectation, bounds the supremum in second norm by $O_m(n^2 M^{m/2}n^{-K_0})$. Both errors are smaller than $n^{-7/3}$. Approximation by a countable smooth dense family on compact boxes justifies measurability and the Lipschitz supremum. This proves (2).

## 6. Transport and sharpness

Take deterministic $u,v$ with $|u|+|v|\le1$ and put $D'=u A_2+v A_3$. Apply (16) to $\phi_t(x)=\phi(\exp(tD')x)$, $0\le t\le1$. All Lipschitz constants stay bounded and the matrices commute. Thus
$$
\frac{d}{dt}\mathbb E\phi_t(V)=
\frac{u}{k}\mathbb E S\phi_t(V)
+\frac{nv}{2}\mathbb E T\phi_t(V)
+\widetilde O(|u|n^{-2/3}+|v|n^{-1/3}).
$$
Replacing $\phi_t$ by $\phi$ on the right costs
$$
\widetilde O\big((|u|+|v|)(n^{2/3}|u|+n|v|)\big).
$$
Indeed use $|\phi_t(V)-\phi(V)|\le C(|u|+|v|)|V|$, then (11) with truncation for the pair and Cauchy–Schwarz for the triangle. Cauchy–Schwarz alone on the pair would allow an error the size of the second dilation. Integrate and replace the exponential by $I+D'$ at additional cost $O((|u|+|v|)^2)$.

Now substitute $u=L,v=K$ in this deterministic estimate. The exact projected variances are
$$
\mathbb E(PS)^2=\frac{2}{n+2},\qquad
\mathbb E(PT)^2=\frac{8v_T}{(n+2)(n+4)} .
$$
Thus the fixed moment norms of $L,K$ are $O(n^{-3/2}),O(n^{-2})$ by polynomial moments. Outside $|L|+|K|\le1$ bound the linear-map change directly and use arbitrarily high moments. The error in second norm is $\widetilde O(n^{-13/6})$, dominated by $|L|n^{-2/3}$. Combine with (2) and Lipschitz duality for $W_1$. This proves the first line of (3).

For the second, put $c=Le+Kf$. The coupling cost between the transformed fresh draw and itself before transformation is $|c|(\mathbb E|G|+O(h))$ since $\mathbb E|V^{(a)}-G|=O(h)$. For $c\ne0$ the 1-Lipschitz test $\sum_a c_a|x^{(a)}|/|c|$ gives the same estimate from below when the multipliers are positive. Negative factors again have negligible cost. Apply the triangle inequality. This use of $G$ is multiplied by the size of the random change. Replacing the fresh reference itself by an Airy limit would lose the precision.

By the [row calculation for the two projected scores](edge-triangle.md#6-translation-and-independent-fluctuations),
$$
(n^{3/2}L,n^2K)\ \Longrightarrow\
\left(\frac{\sqrt2}{\gamma}Z_2,\frac4{\sqrt3\,\gamma^{3/2}}Z_3\right)
$$
with independent standard normals. One can check the second variance by summing cubed entries of the diagonal covariance $2(I-\mathbf1\mathbf1^\top/n)/(n(n+2))$ across a pair of rows. The order-three row polynomial in independent centered Gaussian squares is orthogonal to the order-two one. Conditioning on the directions recovers standardized projected scores with second-norm error tending to zero. This proves (4), with moment convergence by the uniform higher moments and (3).

For the signed remainder after the exact pair, take a single block of any bounded power. By (2) and (16) its Lipschitz supremum differs from
$$
|K f_a|\,\mathbb E|V^{(a)}|
$$
by $\widetilde O(n^{-7/3})$ in second norm. The upper bound uses the gradient norm and the lower bound uses smooth approximations to the Euclidean norm. This gives the sharpness statements in Section 1. In particular for ordinary gaps the exact-pair remainder has limit coefficient $(4b\sqrt g+3g)4/(\sqrt3\,g^{3/2})$ evaluated at $g=\gamma$, times $M_d|Z_3|$.

## 7. Tests and failure of global inversion

The [exact checks](check_spacing_audit.py) give a reason to restrict the chamber in (5). In dimension three fix
$$
Q=I-2zz^\top/(z^\top z),\quad z=(1,2,3)^\top,\qquad y_3=1 .
$$
For $B=D^{-1}W$, use the outputs $(\mathrm{tr}\,B^2,\mathrm{tr}\,B^3)$. Their Jacobian determinants with respect to $(y_1,y_2)$ at $(3,2)$ and $(6,5)$ are respectively
$$
-\frac{2998434414528}{258242123046875},\qquad
 \frac{236736}{107471875}.
$$
Both are computed using just rational arithmetic. The roots have sum three, so the two traces determine the entire ordered normalized spectrum. A continuous one-to-one trace map on this open chamber could not have opposite orientations. Indeed take a closed rectangle in the chamber enclosing the two points in its interior, with one axis along their segment. Its image boundary would have constant winding number about the images along the segment by injectivity. Shrinking the boundary around each point gives the sign of its nonsingular Jacobian, a contradiction. Thus even injectivity fails globally. These signs persist for an open neighborhood of frames.

The same script integrates the triangle gradient against all monomials through total degree seven in the three cosines, giving 840 identities over seven dimensions. It checks the projected variance fraction, both slopes and the nonzero coefficient at $a_*$ in five rational shapes.

[The optional experiment](spacing_audit_test.py) uses normalized Gaussian columns. Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B spacing_audit_test.py` with NumPy. For each shape, a separate batch of 96 matrices tests (10) with centered differences in the two free Gaussian roots. The largest absolute discrepancy was below $2\times10^{-8}$ and dropping the normalization derivative failed in every batch. Each batch also contained negative determinants. The table shows how poorly the restricted-chamber intuition can describe small samples.

For $v=V_1^{(a_*)}$ the pair and triangle columns estimate $\mathbb E[Sv]/(k\mathbb E v)$ and $n\mathbb E[Tv]/(2\mathbb E v)$ respectively, using the exact gradient formulas before polynomial approximation in Section 4. Parentheses are estimated standard errors of the ratios of means. The square limits are zero and ten.

| $n=p$ | Matrices for slopes | Pair | Triangle | Median absolute Jacobian determinant error from one | Minimum determinant |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 12,000 | 1.230 (.008) | 7.210 (.022) | .759 | −.322 |
| 64 | 8,000 | .728 (.007) | 8.934 (.018) | .617 | −.560 |
| 128 | 4,000 | .491 (.008) | 9.546 (.019) | .410 | −.625 |
| 256 | 1,200 | .309 (.011) | 9.835 (.026) | .287 | −.383 |

The program also tests $96\times48$ and $48\times96$. The residual pair coefficient is appreciable. Since its score has larger variance order, closeness of the triangle slope to ten alone does **not** show that the triangle dominates at these dimensions. The experiments do not estimate the Lipschitz supremum or total variation.

## 8. Literature check and open points

* [Hong, Sheng and Dobriban, Algorithm 1](https://arxiv.org/pdf/2012.02985#page=5) and [FlipPA.jl](https://github.com/dahong67/FlipPA.jl) concern sign-based rank estimation. [Hu, Wang, Zhang and Zhou, Theorem 2.6 and Remark 2.7](https://arxiv.org/pdf/2301.11718#page=6) explicitly discuss several top roots under sampling without replacement. [Dörnemann and Lopes, Theorem 3](https://arxiv.org/pdf/2503.23097#page=14) already address joint functionals under a fitted Gaussian bootstrap. The quantity in (2) measures the residual of an exact signed regression on a different orbit.
* [Pillai and Yin, Theorem 1.1](https://arxiv.org/pdf/1112.2381#page=5) compare the joint edge of correlation and covariance matrices with threshold and probability errors. [Ma, Fan and Misiakiewicz, Example 1.4](https://arxiv.org/pdf/2612.21535#page=3) explicitly cover correlation examples in a broader edge universality setting. [Ma, Yu and Zhou, Proposition 2.12](https://arxiv.org/pdf/2612.24223#page=8) treat random and deterministic edge displacements, including the [overlap in the radial coefficient](edge-sign-profile.md#6-prior-work-and-limitations). The narrower Gaussian assertion (5) keeps the entire auxiliary frame and tail while changing the selected coordinates in total variation. Its proof uses the real Laguerre density, including linear level repulsion.
* [Schnelli and Xu](https://arxiv.org/abs/2108.02728) obtain a nearly $n^{-1/3}$ rate to Tracy–Widom for the largest covariance root with independent entries. Equation (5) compares two finite laws. [Li, Han and Yao](https://arxiv.org/abs/1906.09639) address the joint behavior of extremes and the trace in a generalized spiked model. In (11) the trace of $C$ is fixed, the score involves the second trace power and the bound is uniform over measurable tests of the selected roots.
* [Klartag, Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8) precedes the single-sphere projection step. The [reflection proof](orbit-reflection.md#2-a-reflection-and-its-one-column-gap) gives the connection to the frame action of [Needham and Shonkwiler](https://arxiv.org/pdf/2110.11295#page=19). The audit reuses their geometric setting and the earlier Hoeffding projection estimates in this repository.

The search covered joint edge universality, total variation for ordered roots, trace independence, sign randomization, bootstrap spacings and gap ratios. No priority claim is made. The most important steps to challenge independently are the uniform good set for the change of variables, signed freezing in (14)–(15) and the higher-slot elimination in (19). Neither the simulations nor the algebra checks certify those steps. The argument does not bound discontinuous selection errors at the same rate or cover nonuniform directions, finite Monte Carlo sampling or a growing number of roots. It has not been formalized in Lean.
