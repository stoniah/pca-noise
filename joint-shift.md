# What column normalization does to the first few Gaussian roots

**Proof audit and candidate refinement · 31 December 2026**

[Spacing comparison (5) and (11)](spacing-audit.md#2-a-joint-change-of-gaussian-roots) · [One-root shift](edge-sign-profile.md#3-conditional-drift-and-the-density-step) · [Exact tests](check_joint_shift.py) · [Paired experiment](joint_shift_test.py)

The earlier comparison keeps the Gaussian eigenbasis and every unused eigenvalue. This is a stronger requirement than comparing just the leading roots. Does it lose an order of accuracy? The proposed answer for gaps is **yes**. Keeping the basis and tail reveals a random shift of order $n^{-1/3}$ in edge units. After averaging them out, the entire vector of leading roots has a **common** first shift. Hence for any fixed number of consecutive gaps the proposed total variation bound improves to $O_\epsilon(n^{-2/3+\epsilon})$ without shifting the gaps.

The argument tests two vulnerable steps of [the spacing audit](spacing-audit.md). It uses an integral identity that works even for a folding map and bounds the error of a frozen eigenvector in the sum of absolute coordinates. The only probabilities compared in total variation here are **fresh Gaussian and normalized Gaussian laws**. An exhaustive conditional sign reference is discrete.

## 1. Statements

Let $X$ have independent real standard Gaussian entries in $n$ rows and $p$ columns, $g=p/n$ in a fixed compact subset of $(0,\infty)$. Put
$$
W=X^\top X/n=Q\operatorname{diag}(y)Q^\top,\quad
D=\operatorname{diag}(W),\quad C=D^{-1/2}WD^{-1/2},
\qquad b=(1+\sqrt g)^2,\quad h=b^{2/3}g^{-1/6}n^{-2/3}.
$$
Here $D$ is a diagonal matrix. There is no sample centering. List the positive roots in decreasing order, padding $y$ with zeros to length $p$. Randomize signs and the null frame so $Q$ is Haar independent of $y$. For fixed $r\ge1$ let $Y=(y_1,\ldots,y_r)$, let $Z$ list the first $r$ eigenvalues of $C$ in decreasing order, and retain $F=(Q,y_{>r})$. Define $y^0$ by replacing all selected roots by $b$ even if that creates a tie or changes the order. Recompute $W^0,D^0$ in this same frame. Put
$$
E=Q^\top(D-I)Q,\qquad E^0=Q^\top(D^0-I)Q,\qquad
d_i(F)=-b E^0_{ii}+\frac{2b^2}{p}\frac{\sqrt g}{1+\sqrt g},
\qquad d_*=-\frac{2b}{n\sqrt g}.
$$

Write $O_*(n^a)$ for $O_\epsilon(n^{a+\epsilon})$ for each $\epsilon>0$, and $d_{\rm TV}$ for the supremum over Borel events. The claims are
$$
\begin{aligned}
d_{\rm TV}\big(\mathcal L(Z,F),\mathcal L(Y+d(F),F)\big)&=O_*(n^{-2/3}),\\
d_{\rm TV}\big(\mathcal L(Z),\mathcal L(Y+d_*\mathbf 1)\big)&=O_*(n^{-2/3}).
\end{aligned}
\tag{1}
$$
Neither shifted vector needs sorting. The first line is an **average** of conditional total variation distances over $F$. No uniformity over every value of the frozen variables is claimed. In the notation of [the one-root proof](edge-sign-profile.md), $d_*/h=-2a$.

Both unshifted comparisons have upper bound $O_*(n^{-1/3})$ and lower bound $c n^{-1/3}$. Applying any Borel map invariant under a common translation to the vectors in the second line gives error $O_*(n^{-2/3})$. This includes the joint law of their adjacent gaps and any measurable decision based on those gaps. Conversely, for $i<j\le r$,
$$
d_{\rm TV}\big(\mathcal L(Z_i-Z_j,F),\mathcal L(y_i-y_j,F)\big)
\ \ge\ c_r n^{-1/3}.
\tag{2}
$$
Thus the distinction between the two comparisons persists for one gap. No matching lower bound for the **marginal** gap error is asserted.

## 2. Integrating up to the collision boundary

Set $l=\min(n,p)$, $\xi=(|n-p|-1)/2$. The ordered positive roots have density
$$
\rho(y)\propto e^{-n\sum_{a=1}^l y_a/2}\prod_{a=1}^l y_a^\xi
                 \prod_{a<c\le l}(y_a-y_c)
$$
by [Ramírez, Rider and Virág (1.9)](https://arxiv.org/pdf/math/0607331#page=5). Write $s_i=\partial_{y_i}\log\rho$ for the **individual** scores through rank $r$. Write $\Delta_i=y_i-y_{i+1}$ and $\Delta=\min_{i\le r}\Delta_i$, including the gap to the frozen tail.

Use $\eta=n^{-2/3+\theta}$ with arbitrarily small fixed $\theta>0$. Bounds on good sets below allow factors $C_\theta n^{C\theta}$, with fixed $C$. We use $\lesssim_*$ for inequalities allowing such losses. Exceptions to good sets have probability $O_L(n^{-L})$ for every $L$. We count the separate small-gap exclusions explicitly. We record the input estimates to specify which variables can be frozen.

* Through rank $r+1$, $|y_i-b|<\eta/4$ on a good set. The scaled deviations also have bounded fixed moments by [the disjoint sine-vector test and norm tails](edge-spacings.md#2-simultaneous-control-of-the-first-few-roots). Fixed inverse moments are bounded by taking a fixed principal Gram minor, using its determinant divided by the appropriate power of its trace, and Gaussian orthogonalization.
* For $J=\{j:y_j<b-4\eta\}$ and $B_j=b-y_j$ on $J$, the [upper-edge count and averaged law](edge-averaging.md#2-spectral-inputs-and-a-check-of-the-weighted-inverse) give
$$
\begin{aligned}
|J^c|&=O_*(1),&
\sum_{j\in J,\ j\le l} B_j^{-1}&=n/2-\xi/b+O_*(n^{2/3}),\\
\sum_{j\in J} B_j^{-1}&=n\sqrt g/(1+\sqrt g)+O_*(n^{2/3}),&
\sum_{j\in J} B_j^{-3/2}&=O_*(n),\quad
\sum_{j\in J} B_j^{-2}=O_*(n^{4/3}).
\end{aligned}
\tag{3}
$$
Indeed use [Bloemendal et al., Theorem 2.4 (2.13)](https://arxiv.org/pdf/1308.5729#page=6) at the upper edge with imaginary part $\eta$ after rescaling, with the local-law loss smaller than $\theta$. The positive-root transform with denominator $z-y_j$ and normalization $1/n$ has leading value $(b-|1-g|)/(2b)$ there up to $O(\sqrt\eta)$. Removing near roots and replacing the regularized far denominators costs $O(n\sqrt\eta)$ in the sum by the counts $O(nt^{3/2})$ within dyadic distances $t\ge4\eta$. The same counts give the last two estimates, with a logarithm at exponent $3/2$. Only the metric sums include the padded zeros.
* $\operatorname{tr}W=p+O_*(1)$, $\operatorname{tr}W^2=p(1+g)+O_*(1)$ by Gaussian moments and polynomial concentration as in [the normalization estimates](edge-normalization.md#2-averaging-the-generalized-eigenvalue-perturbation). The trace conditions hold for $y^0$ too. Imposing them there together with the tail conditions in (3) and $|y_{r+1}-b|<\eta/4$ uses just the tail.

**Opening an internal gap.** For any $i\le r$ condition on the roots from $i+1$ down and on the internal distances $a_j=y_j-y_i$ for $j\le i$. Vary $t=y_i-y_{i+1}$ by translating all first $i$ roots together. The Jacobian of these coordinates is constant. The density of $t>0$ is proportional to $tR(t)$, where
$$
(\log R)'=\sum_{j\le i}(\xi/y_j-n/2)+
 \sum_{\substack{j\le i<k\le l\\(j,k)\ne(i,i+1)}}(y_j-y_k)^{-1}.
$$
If this is bounded below by $-C/L$ on $(0,2L)$ then comparison with $[L,2L]$ gives conditional probability at most $C'(x/L)^2$ of $t\le x$ for every $x>0$. For $x<L$ use $R(v)\ge e^{-2C}R(t)$ on the comparison interval, and for $x\ge L$ use one.

Always take $L=\min(1/n,y_{i+1})$ for a crude bound since $\xi\ge-1/2$. On conditioned data with $a_1\le\eta/2$, $|y_{i+1}-b|<\eta/4$ and the far estimates of (3) using only the lower roots, take $L=n^{-2/3-C_0\theta}$ with $C_0$ sufficiently large. Indeed all shifted top roots stay within $\eta$ of $b$. Keep only the positive far terms. Replacing their denominators costs $O_*(\eta n^{4/3})$ and the order-$n$ terms cancel. The improved conditions hold except with superpolynomially small probability over the conditioned data. The crude random $L^{-2}$ on their complement costs negligibly by the inverse moments. This extends [the single top gap argument](edge-minor.md#3-checking-the-close-gap-estimate-at-all-small-scales) without conditioning on a cavity of unknown width.

Consequently, uniformly in $x>0$, and for $u=n^{-1+K\theta}$ with fixed large $K$ and $K\theta<1/3$,
$$
\begin{split}
\Pr(\Delta<x)&\le O_*(n^{4/3})\,x^2,\qquad
\mathbb E\Delta^{-1}=O_*(n^{2/3}),\\
\mathbb E[\Delta^{-2}\mathbf1_{\Delta>u}]&=O_*(n^{4/3}),\qquad
\mathbb E[\Delta^{-1}\mathbf1_{\Delta<2u}]=O_*(n^{4/3}u).
\end{split}
\tag{4}
$$
Integrate the tail bound, using one above the edge scale. The full second inverse moment is infinite because $R(0)>0$ at almost every fixed conditioning.

The [later comparison with log-concavity results](edge-walls.md#3-the-law-at-one-closing-gap) studies the corresponding small gaps in singular-value coordinates. Its [quadratic loss](edge-walls.md#4-a-quadratic-loss-for-the-signed-cutoff) concerns the signed common derivative after projection. The estimates here retain the entire tail and also involve individual and second derivatives.

**A differentiable cutoff.** Let $\zeta$ be a product of smooth cutoffs, equal to one for $|y_i-b|\le\eta/2$, $\Delta_i\ge2u$ through $r$, vanishing outside $|y_i-b|<\eta$, $\Delta_i>u$. Use fixed profiles at these scales. The lost mass is $O_*(n^{-2/3})$. Extend $\rho\zeta$ by zero in the selected variables. With $\nabla$ denoting derivatives in $Y$, and $\mathcal R=\sum_{j\le l} y_j\partial_{y_j}$, we have
$$
\begin{aligned}
\|\nabla(\rho\zeta)\|_1 & = O_*(n^{2/3}),\\
\|\nabla^2(\rho\zeta)\|_1+
\|\nabla(\rho\,\mathcal R\zeta)\|_1 & = O_*(n^{4/3}).
\end{aligned}
\tag{5}
$$
The norms integrate over all positive roots. On the good spectral set with selected roots in the box let $H=n^{2/3}+\Delta^{-1}$. Then $|s|\lesssim_* H$ by far cancellation, $\|\nabla s\|\lesssim_* H^2$ by (3), and cutoff derivatives of orders one and two are bounded by constants times $H,H^2$. A derivative of a gap cutoff is supported where $\Delta\le2u$. The radial derivative includes the first tail root, bounded on the cutoff support. More explicitly, on the box $\mathcal R$ sends each gap to itself, so the radial derivative of a gap profile is bounded and its selected derivatives cost at most $C/u$ on the transition. A box profile costs $C/\eta$ and then $C/\eta^2$ respectively. Products give $|\nabla(\rho\,\mathcal R\zeta)|\lesssim_*\rho H^2$ there on the good set, with the same bound on the ordinary second derivatives of $\rho\zeta$. Thus (4) gives (5). Off the good spectral set all ratios to $\rho$ used here have polynomial bounds on the cutoff support because the moving roots are bounded away from zero and all their gaps exceed $u$. This also proves the same second derivative estimate with $\rho\zeta$ multiplied by any selected $y_i$.

One cannot integrate the absolute log Hessian through an uncut collision. Even differentiating the density twice inside the chamber alone misses a boundary measure. [The rational check](check_joint_shift.py) finds missing mass $25/12$ for two roots with $n=5$ when differentiating twice in the upper root in the $W$ scaling.

## 3. Freezing the frame before the change of variables

All the following good frame conditions can be imposed at $y^0$ and on the tail. They then hold uniformly for selected roots in the box within the original ordered chamber, with harmless changes of constants. In particular $J$ uses only unselected indices there. The tied values themselves serve only to compute frozen matrices. We give details since conditioning on the output instead would change the argument.

**Haar estimates.** Given a good tail, uniformly for $i,j\le p$,
$$
\max_{ji}|Q_{ji}|+\|E^0\|_{\rm op}=O_*(n^{-1/2}),\qquad
\max_{ij}|E^0_{ij}|=O_*(n^{-1}).
\tag{6}
$$
The first bounds follow by concentration of individual rows and quadratic forms with bounded spectrum. For the second, the diagonal means are $(T^0-p)/p+2(y_i^0-T^0/p)/(p+2)$, where $T^0=\sum y_j^0$, by the fourth row moment. Off-diagonal means vanish. On the first good set the vector $E^0 e_i$ as a function of $Q$ is $O_*(n^{-1/2})$-Lipschitz in Frobenius distance. Indeed, varying the outside factors costs the small diagonal norm. The change of the diagonal has Euclidean norm bounded by $2\|y^0\|_\infty$ times frame distance and is multiplied by a column with small maximum entry. Extend each real entry from that set with its Lipschitz bound and clip at a fixed bound. This changes means negligibly. Use [Meckes, Theorems 3.5 and 3.9](https://case.edu/artsci/math/mwmeckes/elizabeth/Haar_notes.pdf#page=35) separately on the two determinant components. Column flips preserve diagonal means, and flipping two suitable signs kills each off-diagonal mean on either component. Moving the first $r$ roots from the tie changes $E$ by $O_*(\eta/n)$ in operator norm by (6).

**Freezing the quadratic term.** Put $B=\operatorname{diag}(B_j:j\in J)$. For $i\le r$,
$$
(E^0_{Ji})^\top B^{-1}E^0_{Ji}
 =\frac{2}{p}\frac{\sqrt g}{1+\sqrt g}+O_*(n^{-4/3}).
\tag{7}
$$
For the mean use the [two-row Haar identity (6)](edge-normalization.md#two-haar-moments). With $c_j=y_j^0-T^0/p$, $M_2=\sum c_j^2$, for $j\ne i$ it gives
$$
\mathbb E_Q (E^0_{ji})^2=
\frac{2M_2+4(c_i^2+c_j^2)-8(c_i+c_j)^2/(p+4)}
     {(p+1)(p+2)(p+6)}
=\frac{2}{np}+O_*(n^{-3}).
$$
Here $M_2=pg+O_*(1)$. Sum using (3). For concentration, $\|B^{-1} E^0_{Ji}\|_2=O_*(n^{-1/3})$ on (6) by the last inverse sum. Taking the difference of two quadratic forms and using the vector Lipschitz bound above gives constant $O_*(n^{-5/6})$ on that set. Extension and Haar concentration gain $n^{-1/2}$ in size. The original form is polynomially bounded even off the set because $B_j>4\eta$. Its expectation is the same on both components by sign symmetry. This proves (7) on a good set measurable in $F$.

**An alternative to summing block norms.** Write $I=J^c$. For any matrix $M$ with the two bounds for $E$ in (6), interpolate $1\to\infty$ and $2\to2$ to get
$$
\|M\|_{6/5\to6}=O_*(n^{-5/6}),\qquad
\|M\|_{3/2\to3}=O_*(n^{-2/3}).
\tag{8}
$$
This remains valid for submatrices. In particular for diagonal $B'$ comparable to $B$,
$$
\|(B')^{-1/2} E_{JJ}(B')^{-1/2}\|_{\rm op}=O_*(n^{-1/6})
$$
since each diagonal factor costs at most $(\sum B_j^{-3/2})^{1/3}=O_*(n^{1/3})$ by Hölder.

For a normalized eigenvector $\omega_i$ of $C$ put $w=Q^\top D^{-1/2}\omega_i$. Then $\operatorname{diag}(y)w=Z_i(I+E)w$ and $w^\top(I+E)w=1$. For this paragraph allow rank $r+1$ too. Testing on the first $i$ axes gives $Z_i\ge y_i-O_*(n^{-1})$. Thus $B'=\operatorname{diag}(Z_i-y_j:j\in J)$ satisfies $B'\ge B/2$. For the upper comparison $Z_i-y_j\lesssim B_j$ one also needs an edge upper bound. Initially one has only $Z_i=O(1)$ from the metric bound. The **lower** bound $B'\ge B/2$ suffices for the inverse-weight estimate after (8), since it only uses the norms of the inverse weights. Inverting the $J$ equation gives
$$
\|(B')^{1/2}w_J\|_2\ \lesssim\ \|(B')^{-1/2}E_{JI}\|_F
 =O_*(n^{-1/2}).
$$
This uses (3), (6), (8) and $|I|=O_*(1)$. Hence $\|w\|_1=O_*(1)$ by weighted Cauchy–Schwarz. This bound holds on the entire metric unit sphere of the first $i$ eigenvectors by orthogonality and fixed $i$. There $|w^\top Ew|=O_*(n^{-1})$. Testing the ordinary quotient on their span now gives $|Z_i-y_i|=O_*(n^{-1})$ without any gap restriction. This in turn gives the upper comparison $B'\le 2B$.

**A vector estimate.** On the cutoff support choose the sign with $w_i\ge0$, now for $i\le r$. Take the scalar cutoff exponent $K$ large enough to dominate the losses above and then $\theta$ sufficiently small. The selected roots are simple there. For $j\ne i$ the equation gives $|w_j|\lesssim_* n^{-1}/|y_j-Z_i|$. Consequently
$$
\begin{aligned}
\|w_J\|_{3/2}&=O_*(n^{-1/3}),&
\|w_J\|_2^2&=O_*(n^{-2/3}),\\
|w_i^2-1|&\lesssim_* n^{-2/3}+n^{-2}\Delta^{-2},&
\|w_I-e_i\|_1&\lesssim_* n^{-2/3}+n^{-1}/\Delta.
\end{aligned}
$$
Here metric normalization costs $O_*(n^{-1})$ in the third estimate. Define $v_i$ by $(v_i)_I=e_i$ and $(v_i)_J=-b B^{-1}E^0_{Ji}$. Then
$$
\|w-v_i\|_1\ \lesssim_*\ n^{-1/3}+n^{-1}/\Delta .
\tag{9}
$$
Indeed insert $w_J=-Z_i(B')^{-1}(E_{JI} w_I+E_{JJ}w_J)$. The term containing $E_{JJ}$ costs at most
$$
C\left(\sum B_j^{-3/2}\right)^{2/3}
 \|E_{JJ}\|_{3/2\to3}\,\|w_J\|_{3/2}=O_*(n^{-1/3}).
$$
Replacing $w_I$ uses the first inverse sum including zeros. Changing $B'$ to $B$ in the remaining term costs $O_*(n^{-1}\eta\sum B_j^{-2})=O_*(n^{-1/3})$. Freezing the outside root and $E$ costs $O_*(\eta)$.

The $i$th equation now gives $Z_i-y_i=-Z_i(Ew)_i/w_i$. Use (9), (7) and the uniform entry bound. Differentiating the generalized eigenvalue gives
$$
\partial_{y_a} Z_i=w_a^2-Z_i\sum_j (Qw)_j^2 Q_{ja}^2 .
$$
For the displacement error $R=Z-Y-d(F)$ we have proved
$$
|R|\lesssim_* n^{-4/3}+n^{-2}/\Delta,\qquad
\|\nabla_Y R\|_{\rm op}\lesssim_* n^{-2/3}+n^{-2}/\Delta^2 .
\tag{10}
$$
The square on the near-gap loss in the second estimate matters. A linear bound there would reintroduce the size of the first shift. All factors multiplying the inverse gaps come from estimates independent of the chosen cutoff exponent.

## 4. A change of variables without inverting the root map

Freeze good $F$ and integrate in the selected variables. Set
$$
M_t(Y)=Y+d(F)+tR,\qquad J_t=\nabla_Y M_t,\quad 0\le t\le1,
$$
where the derivative matrix has rows indexed by outputs. On the cutoff support $\|J_t-I\|=o(1)$ uniformly, with $K$ chosen as in Section 3. We only need a bounded adjugate along the path and an integrated determinant estimate at the end. For smooth compactly supported $\psi$ the [Piola identity](https://arxiv.org/pdf/1805.12365#page=1) gives
$$
\partial_t\{\psi(M_t)\det J_t\}
=\operatorname{div}_Y\{\psi(M_t)\operatorname{adj}(J_t) R\}.
\tag{11}
$$
Indeed the columns of the adjugate have zero divergence by cancellation of mixed second derivatives in minors. Differentiating $R$ produces the derivative of the determinant. Differentiating $\psi$ produces the remaining term since $J_t\operatorname{adj}(J_t)=(\det J_t)I$. The determinant in (11) is signed. The identity itself holds through folds. The cutoff leaves a neighborhood of smoothness for the selected eigenvalues, so integration by parts has no chamber boundary term.

Multiply by $\rho\zeta$, integrate and then average over the good $F$. For $|\psi|\le1$ the absolute cost is bounded by a constant times
$$
\int_{\mathrm{good}\ F} |R|\,|\nabla_Y(\rho\zeta)|\,dy\,dQ
\ \lesssim_*\ \mathbb E\big[
(n^{-4/3}+n^{-2}/\Delta)(n^{2/3}+\Delta^{-1})\mathbf1_{\Delta>u}
\big]=O_*(n^{-2/3}).
$$
Here $dy$ includes the tail variables. One can use the same test for all $F$ or vary it measurably with $F$. At $t=0$ the determinant is one. At $t=1$ the integrated cost of replacing it by one is $O_*(n^{-2/3})$ by (10), (4) and $|\det(I+A)-1|\le C_r\|A\|$ for bounded $A$. Removing the cutoff and good-frame restriction costs $O_*(n^{-2/3})$. Smooth compact tests suffice for total variation of finite Borel measures in the output, by regularity. Equivalently take a countable dense family of continuous tests for the conditional measures before integrating their suprema. All the preceding bounds are integrals of test-independent majorants. This proves the first assertion of (1). The argument never counts preimages or evaluates a singular score at $Z$.

Dropping $d(F)$ costs $O_*(n^{-1/3})$ by the first derivative estimate in (5) and $|d(F)|=O_*(n^{-1})$ on the good frames. This recovers [the earlier joint bound (5)](spacing-audit.md#2-a-joint-change-of-gaussian-roots) by a different argument.

## 5. What survives averaging the frame and tail

Let $\psi$ now depend only on the selected roots and satisfy $|\psi|\le1$. For a shift $v$ depending only on $F$, change variables in the translated integral. Taylor expansion of the **cut density** gives
$$
\mathbb E\big[\zeta\{\psi(Y+v)-\psi(Y)\}\big]
=\mathbb E[\zeta\, v\cdot\nabla\psi(Y)]+O_*(n^{-2/3})
\tag{12}
$$
for $v=d(F)$ or $v=d_*\mathbf1$. The integrated second derivative in (5) times the squared shift gives the estimate, with no derivative bound on $\psi$. On exceptional frames the shift has polynomial growth in the Gaussian norm. In the remainder integral one translates back before bounding the density derivatives. On the cutoff support their ratios to $\rho$ are polynomially bounded even on those frames. Hence their contribution is negligible by Hölder. Initially take $\psi$ smooth with compact support.

Given all the roots, the Haar mean is identical for each $i\le r$,
$$
\mathbb E_Q d_i=-b\left(\frac{T^0-p}{p}+
                   \frac{2(b-T^0/p)}{p+2}\right)
              +\frac{2b^2}{p}\frac{\sqrt g}{1+\sqrt g}.
$$
With $T=\sum y_j$ this is
$$
d_*-\frac b p(T-p)+e,\qquad
|e|\lesssim\frac{|T^0-T|}{p}+\frac{1+|T^0-p|}{p^2}.
\tag{13}
$$
The constant follows from $-(b-1)+b\sqrt g/(1+\sqrt g)=-\sqrt g$. The first term in the error is bounded on the cutoff by $C\eta/p$. Also $|\partial_{y_a} e|=b/p$ for a selected variable. Integrating the error against $\zeta\,\partial_i\psi$ by parts thus costs $O_*(n^{-1})$ by (5), using the trace bounds and polynomial control on the exceptions.

The trace term is as large as the desired shift pointwise. Since $nT$ has chi-square law with $np$ degrees of freedom and is independent of the normalized spectrum, the gamma integration identity gives
$$
\mathbb E[(T-p)\zeta\,\partial_i\psi(Y)]
=\frac{2}{n}\mathbb E\left[
 (\mathcal R\zeta)\partial_i\psi(Y)+
 \zeta\sum_{a\le r}y_a\partial_{ai}\psi(Y)\right].
$$
Integrate one and two derivatives respectively onto the weights. Equation (5) gives $O_*(n^{1/3})$ before multiplying by $b/p$, hence $O_*(n^{-2/3})$ after it. This calculation uses the selected roots alone as test variables. A rough function of the frozen tail could absorb the sign of the trace error.

Apply (12) to both shifts and remove the cutoffs. This proves the second assertion of (1) by regularity. For the unshifted marginal lower bound use $\arctan((y_1-b)/h)$. Its expected change under $d_*$ has magnitude at least $c |d_*|/h$ by tightness and positivity of the derivative on compact intervals. This also bounds the unshifted joint distance from below.

## 6. A gap detects the retained frame

The common term of $d(F)$ cancels from the gap. To prove (2) we need a lower bound for $f=E^0_{ii}-E^0_{jj}$ in first norm. For every fixed good tail,
$$
\mathbb E_Q f^2=4\,\mathbb E_Q(E^0_{ij})^2=\frac{8}{np}+O_*(n^{-3}).
\tag{14}
$$
Rotate the tied columns by $45$ degrees. This keeps $W^0$ unchanged and turns the diagonal difference into twice the off-diagonal entry up to sign. Then use the two-row identity of Section 3. It is important that the top roots are tied **before** rotating.

For completeness $\mathbb E_Q f^4=O(n^{-4})$ without a power loss. For a fixed column $q_i$ the Frobenius gradient norm of $E^0_{ii}$ on the group is bounded by
$$
2\|(D^0-I)q_i\|_2+C\|q_i\|_4^2.
$$
This follows by differentiating the outside columns and the inside diagonal separately. Both terms have fourth moment $O(n^{-2})$. For the first use Jensen with weights $q_{ai}^2$, then Cauchy–Schwarz with $\mathbb E q_{ai}^4=O(p^{-2})$ and $\mathbb E |D^0_{aa}-1|^8=O(n^{-4})$. The last bound follows from sphere concentration around $T^0/p$ and $|T^0-p|\le C n^\theta$ with $\theta<1/2$. For the second use the eighth moments of spherical coordinates. Apply the Poincaré inequality from [the Haar log-Sobolev bound](https://case.edu/artsci/math/mwmeckes/elizabeth/Haar_notes.pdf#page=35) to $f^2$ on each component. The component means agree by a column sign flip. Thus with $x=(\mathbb E_Q f^4)^{1/2}$ we obtain
$$
x^2\le(\mathbb E_Q f^2)^2+C p^{-1}x\,(\mathbb E_Q\|\nabla f\|^4)^{1/2}
\le C n^{-4}+C n^{-2}x .
$$
This proves the fourth moment bound and $\mathbb E_Q|f|\ge c/n$ by interpolation.

Use the bounded test of a gap $v$ and $F$ given by
$$
\operatorname{sign}(d_i-d_j)\arctan(v/h).
$$
Under the model $Y+d(F)$ its expectation changes from the unshifted value by
$$
\frac b h\,\mathbb E\frac{|f|}{1+((y_i-y_j)/h)^2}
       + O(n^{-2/3}).
$$
The error uses the bounded second derivative of arctangent and (14), with negligible contribution from bad tails. On a set of roots of probability bounded below the denominator is bounded and the tail is good. Conditional on those roots the frame is still Haar. Hence the main term is at least $c/(nh)$. The first bound in (1) transfers this lower bound to the actual gap. This proves (2). The sign test uses information absent from the marginal gap law.

## 7. A second check on the signed diagonal estimate

The signed compression argument in [spacing audit (11), (14)–(15)](spacing-audit.md#3-two-signed-uses-of-the-joint-comparison) requires
$$
\sup_{|\psi|\le1}\left|\mathbb E[(a_i-a_j)\psi(Z)]\right|
=O_*(n^{-4/3}),\qquad
a_i=\omega_i^\top\operatorname{diag}((C^2)_{kk}-\mu)\omega_i,\quad\mu=1+g.
\tag{15}
$$
Here is a check without expanding in the independent radii. Write $a_i=w^\top A w$ with
$$
A=Q^\top\operatorname{diag}(u)Q,\qquad
u_k=(WD^{-1}W)_{kk}-\mu D_{kk}.
$$
Use superscript zero to freeze at $y^0$ as above. We claim $A^0$ obeys the bounds in (6) for the operator and largest entry.

To avoid integrability issues first replace the reciprocal by a smooth bounded function with bounded first two derivatives agreeing with it on $[1/2,2]$. It agrees on the good set. All derivatives below concern this smooth version. Conditional on a good tail, diagonal concentration for $W^0$ and $(W^0)^2$ gives $\max|u_k^0|=O_*(n^{-1/2})$. Also $\mathbb E_Q\sum_k u_k^0=O_*(1)$. Indeed expand the reciprocal to first order around one. In the trace the linear term is $-\sum_k(D^0_{kk}-1)((W^0)^2)_{kk}$. Subtract the average of the squared-matrix diagonal and use the simultaneous diagonal bounds, then $\operatorname{tr}W^0-p=O_*(1)$. The quadratic remainder costs $O_*(1)$, as does the trace of $(W^0)^2-\mu W^0$. The exceptions are harmless for the bounded extension.

**A Haar integration check.** Let $q=Q_{ki}$, $u=u_k^0$, and $X_{ab}$ be the right infinitesimal rotations of columns $a,b$, $a<b$. Write $L=\sum X_{ab}^2$ and $\Gamma(v,z)=\sum(X_{ab}v)(X_{ab}z)$. Then $L q=-(p-1)q$, $\Gamma(q,q)=1-q^2$, and $L(q^2-1/p)=-2p(q^2-1/p)$. Twice integrating by parts on the group gives
$$
\mathbb E_Q[(q^2-1/p)u]=\frac1p\mathbb E_Q[q\Gamma(q,u)]
=\frac{\mathbb E_Q\Gamma(q,\Gamma(q,u))}{p(p-1)} .
$$
The numerator is uniformly bounded. The vector field $\Gamma(q,\cdot)$ is rotation of column $i$ into the other columns with coefficients $Q_{ka}$, $a\ne i$, up to sign convention. Their Euclidean norm is at most one, and their derivative along the field has norm at most one since the other row entries change by $-Q_{ki}Q_{ka}$. The resulting matrix velocity and acceleration are bounded in Frobenius norm. The first and second directional derivatives of $u$ are bounded by the product rule using the bounded spectrum and smooth reciprocal. This verifies the bound without summing a separate constant for each rotation.

Summing over $k$ gives diagonal means $O_*(n^{-1})$, and signs give zero off-diagonal means. The map $Q\mapsto u^0$ is Lipschitz into Euclidean norm with constant $O(1)$ by contraction of taking diagonals in Frobenius norm and the same product rule. Therefore the concentration proof of (6) applies to $A^0$ too. Moving the first $r$ roots changes $A$ by $O_*(\eta/n)$ in operator norm. In fact differentiating the outside $W$ factors gives coordinate products of $q_a$ and $WD^{-1}q_a$, each with maximum entry $O_*(n^{-1/2})$ since $Wq_a=y_aq_a$ and $\|D^{-1}-I\|_{\rm op}=O_*(n^{-1/2})$. Differentiating the reciprocal diagonal costs $O_*(n^{-1})$.

Now freeze the entire approximate direction. Define $z_i(F)=v_i^\top A^0 v_i$ on the good frame and tail set and zero otherwise. Intersect the good conditions over permutations of the selected columns so the set respects their symmetry. We have $|z_i|=O_*(n^{-1})$, $\mathbb E_Q[z_i-z_j\mid y]=0$, and
$$
\mathbb E|a_i-z_i|=O_*(n^{-4/3}).
$$
Indeed $\|v_i\|_1=O_*(1)$ and (9) costs $O_*(n^{-1/3})$ in first norm by (4). Multiply by the maximum entry bound on $A^0$. The excluded small gaps cost $O_*(n^{-5/3})$ using the gap-free bound on $\|w\|_1$. Superpolynomial exceptions cost negligibly because $C$ has trace $p$. Finally transfer the test weighted by $z_i-z_j$ from $Z$ to $Y$ at cost $O_*(n^{-1} n^{-1/3})$ by Section 4. This proves (15). The two-far-coordinate term retained here also costs $O_*(n^{-4/3})$ by (8) and $\|(v_i)_J\|_{3/2}=O_*(n^{-1/3})$, checking the earlier subtraction of just the cross term.

The separate [pair-score estimate](spacing-audit.md#the-pair-score) also uses only the coarser joint bound. After transferring to $Y$, write $H_{\rm tr}=\operatorname{tr}W^2-2\mu_+\operatorname{tr}W+p\mu_+$ with $\mu_+=1+(p+1)/n$ as there. Insert $\zeta$ **before** the Gaussian integration by parts. Discarding $1-\zeta$ in the expectation of $H_{\rm tr}\psi(Y)$ costs $O_*(n^{-1/3})$ by its bounded second moment and Cauchy–Schwarz. The root velocity in that calculation is $2y_a(y_a-\mu_+)$ before division by $n$. Its action on the cutoff includes rank $r+1$ through the last gap, costing $O_*(n^{2/3})$ in first norm by (4). The cutoff is locally Lipschitz there and the positive roots are almost surely simple. Transfer the derivatives of $\psi$ to the density times the velocity and cutoff in the selected variables. This has the same cost by (5). The factor $1/n$ now gives the required bound. This audit leaves the later harmonic projections and the random dilation approximation as separate questions.

## 8. Attempts to break the comparison

Run `python -B check_joint_shift.py` for [exact arithmetic](check_joint_shift.py) with the standard library. The regular checks include this script.

* Newton differences compare the two sides of (11) at 51 points for quadratic perturbations with a cubic test in dimensions two and three. The cases include 29 negative determinants and a singular point on the fold $(x,y)\mapsto(x^2,y)$. Omitting the determinant on the left fails in all 51 cases.
* For $n=5,p=2$ put $u=y_1-y_2$ and $t=y_2$. The density is proportional to $(u+t)ut\exp(-5u/2-5t)$. Factorial moments check 64 radial identities. Integrating $\partial_{y_1}^2\rho$ inside the chamber gives $-25/12$ for a probability density. The derivative of its zero extension includes the opposite mass on the wall.
* At $p=3$ take two tied roots and a third differing by one. Given the last column $q$, average over the angle in its orthogonal plane. With $v_k=\sum q_a^{2k}$, the conditional second moment of $f$ in (14) is $v_2-2v_3+v_2^2-(1-v_2)^2/2$ by taking the squared Frobenius norm of the traceless compression of $\operatorname{diag}(q_a^2)$. The means of $v_2,v_3,v_2^2$ are $3/5,3/7,41/105$. The result $4/105$ equals four times the off-diagonal second moment. Five rational aspect ratios check (13), including failure of the drift when the padded zeros are dropped for $p>n$.

For the [paired experiment](joint_shift_test.py) with NumPy and SciPy run

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B joint_shift_test.py
```

Write $G_Y=(y_1-y_2)/h$ and likewise $G_Z$. The signed gap column is the mean of $n^{1/3}\operatorname{sign}(d_1-d_2)(\arctan G_Z-\arctan G_Y)$. The linear column uses $n^{1/3}|d_1-d_2|/[h(1+G_Y^2)]$ instead. The last column estimates how often $Y+d$ reverses order. Parentheses give one Monte Carlo standard error.

| $n$ | $p$ | draws | signed gap | linear | reversal probability |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 24 | 20000 | 0.314 (0.006) | 1.474 (0.014) | 0.188 (0.003) |
| 64 | 64 | 12000 | 0.451 (0.008) | 1.244 (0.014) | 0.113 (0.003) |
| 128 | 128 | 6000 | 0.534 (0.013) | 1.164 (0.020) | 0.076 (0.003) |
| 256 | 256 | 2400 | 0.670 (0.023) | 1.143 (0.030) | 0.048 (0.004) |
| 96 | 48 | 10000 | 0.523 (0.010) | 1.423 (0.018) | 0.110 (0.003) |
| 48 | 96 | 10000 | 0.410 (0.009) | 1.127 (0.014) | 0.110 (0.003) |

The linear approximation still overshoots substantially at $n=p=256$. Reversal alone lower bounds the finite TV distance in the first line of (1). In that same experiment $np f^2/8$ averaged $1.139$ (0.034), with asymptotic target one. For the top-root arctangent in Section 5 the mean paired difference times $n^{1/3}$ changed from $-1.164$ (0.039) to $0.002$ (0.031) when the common shift was included. The gap test without the frame sign $\arctan G_Z-\arctan G_Y$ averaged $-0.0068$ (0.0043) without scaling. These are individual tests. They do not measure the supremum or establish a rate.

## 9. Scope and prior work

* [Pillai and Yin, Theorem 1.1](https://arxiv.org/pdf/1112.2381#page=5) already compare several leading sample correlation and covariance eigenvalues. Their inequalities move the joint thresholds and allow probability slack. Passing from those events to arbitrary measurable gap tests with the error in (1) would require an additional argument. [Hu, Wang, Zhang and Zhou, Remark 2.7](https://arxiv.org/pdf/2301.11718#page=6) discuss a joint extension in the sampling without replacement model. [Ma, Fan and Misiakiewicz, Example 1.4](https://arxiv.org/pdf/2612.21535#page=3) include sample correlations in a more general setting.
* [Ma, Yu and Zhou, Proposition 2.12](https://arxiv.org/pdf/2612.24223#page=8) give closely related deterministic and random displacements. The [one-root comparison](edge-sign-profile.md#6-prior-work-and-limitations) works out the same radial coefficients with reversed comparison direction. The displayed error there includes an inverse dimension. The point to check here is the **joint** remainder below the first shift, and the difference between retaining the frame and tail and averaging them away. No priority claim is made for the drift or the refinement.
* [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) and [FlipPA.jl](https://github.com/dahong67/FlipPA.jl) concern randomization for selecting components. Even at a Gaussian null one cannot use (1) to compare a conditional finite orbit with a continuous law in total variation. The present argument concerns the fresh laws used in the analysis of that procedure.

The bounds concern a fixed number of upper roots in the real white Gaussian model. The proof is a candidate hand argument. The exact calculations check individual identities only. Open checks include the uniformity of the localization in the tail variables, possible losses in passing from the restricted chamber to the joint law, and the actual order of marginal gap error.
