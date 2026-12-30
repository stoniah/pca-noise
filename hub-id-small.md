# Identification with a fixed number of other loadings

**Research draft · 30 December 2026**

[Statement and notation](hub-id.md) · [Selector](hub-id-scan.md) · [Truncated likelihood](hub-window.md)

Fix $k\ge1$ and $R-\sqrt{k+1}B\to c$. The [all-subsets argument](hub-window.md) with equal positive amplitudes bounds the success of any fixed list by $\Phi(c)+o(1)$. For one index the endpoint symmetry also gives the bound $1/2$. When $k=1$ the reduced experiment there is unchanged by interchanging center and leaf, including on the discarded part of the likelihood because the truncation uses the unordered edge. On that part a single answer can cover at most half the mass on average, while on the retained part its success tends to zero. This gives the stronger bound $\Phi(c)/2+o(1)$.

## 1. Which rows can compete?

Use the [selector estimates](hub-id-scan.md). For finite $c$ consider the ordinary branch where $\max_j R|u_j|\le C B$. The separate large-pair branch covers the center with probability tending to one when used, in the sense detailed there, and gives at least half for a single guess. It suffices to prove the bounds for the ordinary rule applied unconditionally in its range.

Order the $k$ amplitudes $\mu_j=R|u_j|$ decreasingly, padding with zeros, and pass to a subsequence where $\mu_j/B\to w_j$. Use $T=B^2+2\log L$ and $E_i=\sum_{l\ne i}(Z_{il}^2-T)_+$. The true row has
$$
E_i=\sum_{j=1}^k ((G_j+\mu_j)^2-T)_++o_{\mathbb P}(1)
$$
by the [coupling](hub-window.md), with independent standard normals after sign changes. Inactive links in this row have zero excess with high probability. Each designated leaf has only its edge to the center contributing with high probability. Inactive rows have excess at most $B^2$ with high probability.

The full sum before removal of negative terms, minus $B^2$ and divided by $2B$, converges to $N(\sqrt{k+1}c,k+1)$. Thus the true row exceeds $B^2+3\sqrt B$ with limiting lower probability at least $\Phi(c)$. On this event the two guesses cover the center. At most one leaf can come within $\sqrt B$ of the true row's score since leaf contributions sum to the center score. The first guess is correct with probability at least half there. If two contributions exceed $\sqrt B$, the first guess is correct. Earlier successful scans in the ordinary rule can only improve these guarantees up to $o(1)$.

This proves the list result and the single result for $k=1$. It also handles $c=+\infty$ for all fixed $k$ by the same norm argument (or a dominant pair if $R/B\to\infty$). At $-\infty$ the upper bound suffices.

For $k\ge2$ and finite $c$, $\sum w_j^2=k+1$. If any $w_j<1$, dropping negative terms raises the score above $B^2$ by order $B^2$ with high probability, giving at least half. If two $w_j>1$ the first guess succeeds with limiting lower probability at least $\Phi(c)$. The only remaining configuration is
$$
(w_1,w_2,\ldots,w_k)=(\sqrt2,1,\ldots,1).
$$

## 2. A strong edge and several borderline edges

Write $m=k-1$, $\lambda=\sqrt{k+1}c$, $y_j=(B^2-\mu_j^2)/(2B)$ for $j\ge2$, and define
$$
X=\sqrt2G_1+\lambda+\sum_{j\ge2}y_j,\quad
H=X+\sum_{j\ge2}(G_j-y_j)_+,\quad
D=\{G_j\le y_j\text{ for all }j\ge2\}.
$$
The offsets can vary with $p$ and diverge. Expanding the squares using the exact total energy gives $(E_i-B^2)/(2B)=H+o_{\mathbb P}(1)$. The bounded normal density of $G_1$ controls the error at the decision boundary even with varying offsets. The chance of any $G_j$ lying in a shrinking interval about its offset vanishes. Thus off $D$ at least one secondary excess beats $\sqrt B$ except on an event of probability $o(1)$. A lower bound on success to within $o(1)$ is
$$
F=\Pr(H>0)-\tfrac12\Pr(X>0,D).
\tag{1}
$$

For $m\ge2$, $F\ge\min\{\Phi(c),1/2\}$. As (1) is increasing in $c$ for fixed offsets, it suffices to treat $c\le0$. Put $s=\sum_{j\ge2}y_j$, $Y=\sum_{j\ge2}(y_j-G_j)$. The unthresholded comparison $X-Y$ is positive with probability $\Phi(c)$ and never exceeds $H$. On $D$ it suffices to show
$$
\Pr(X>Y\mid X>0,D)\le1/2.
$$
Indeed on $D$ one has $Y\ge0$ and $H=X$. Conditional on $Y=t$ each summand is a fixed residual plus $t/m$ by Gaussian regression. Thus $\Pr(D\mid Y=t)$ is zero for negative $t$ and increasing for positive $t$. Consequently $Y$ given $D$ stochastically dominates $N(s,m)$ conditioned positive. Independently $X$ given $X>0$ is stochastically bounded above by $N(s,2)$ conditioned positive by the increasing likelihood ratio in its mean.

For independent $U\sim N(s,2)$ and $V\sim N(s,m)$, the difference has symmetric density. Conditional on $U-V=d>0$, the smaller variable has mean $s-md/(m+2)$. Conditional on $U-V=-d$, the smaller variable has mean $s-2d/(m+2)$ and the same variance. Thus both are positive at least as often in the second case. Integrating gives the desired bound. This completes the proof for $k\ge3$.

## 3. Why two leaves differ

With $k=2$, the expression (1) is the function of $y=y_2$ in [the theorem](hub-id.md). Its limits at $-\infty,+\infty$ are $\Phi(c),1/2$ respectively. Write $g=(\sqrt3 c+y)/\sqrt2$ and $A(t)=\Phi(t)/\phi(t)$. Differentiation gives the sign of the derivative as the sign of
$$
A(y)-\sqrt2 A(g)=
\int_0^\infty e^{ys}\left(e^{-s^2/2}-2e^{\sqrt3 c s-s^2}\right)ds.
$$
The bracket changes sign exactly once, from negative to positive, at some $s_0>0$ by the quadratic equation. Dividing by $e^{ys_0}$ makes the integral strictly increasing from negative to positive infinity by considering fixed intervals on either side. Hence a unique finite offset minimizes (1), strictly below both endpoint limits. This proves the claimed lower bound $J(c)$.

## 4. An upper bound even with the main pair revealed on ambiguous cases

Fix finite $c,y$. Set $\mu_2=B-y$, $\mu_1=\sqrt{R^2-\mu_2^2}$, positive and in decreasing order eventually. Use the uniform ordered star prior and reduced Gaussian experiment of [Section 4 of the window proof](hub-window.md). The retained event there converges in probability under the coupling to $\{H\le0\}$, since $D_0=o(B)$ and the squared-mean offset tends to $y$. Its contribution to any fixed list's success is $o(1)$.

Let $Y_1,Y_2$ denote the raw products on the main and secondary edges. Consider also
$$
C=\{Y_1>\sqrt2 B,\quad Y_2\le B-L^{-1/4}\}.
$$
Its probability tends to $\Pr(X>0,D)$ with offset $y$, by the same expansion. It is disjoint from the retained event since the main edge alone breaks the one-edge bound. On $C$ even an oracle revealing the unordered main pair cannot orient it with success exceeding half its mass plus $o(1)$.

To prove this, fix the revealed indices $a,b$. Under either orientation the corresponding columns have the same bivariate law, with unit variances and correlation $r=\mu_1/\sqrt n$. Under center $a$, conditional on those columns, the uniformly chosen secondary column has law
$$
N\left(\frac{\mu_2(X_a-rX_b)}{\sqrt n(1-r^2)},
       \left(1-\frac{\mu_2^2}{n(1-r^2)}\right)I_n\right).
$$
All other remaining columns are independent standard normals. In joint total variation we may replace the secondary law by $N(\mu_2 X_a/\|X_a\|,I_n)$. Indeed the expected squared mean error and covariance entropy cost are each $O(L^2/n)$, by the chi-square length bound and $r^2=O(L/n)$. We may also apply the cutoff $t=B-L^{-1/4}$ directly to its projection onto the unit direction of $X_a$. The change in cutoff is $O_{\mathbb P}(B/\sqrt n)$ and the projected density is bounded. The same statements hold with $a,b$ interchanged.

Against independent standard remaining columns the conditional subprobability density after this cutoff is an average over $p-2$ iid variables
$$
e^{\mu_2 G-\mu_2^2/2}1_{\{G\le t\}},
$$
with $G$ standard normal. Its mean tends to $\Phi(y)$ and the variance of the average is at most
$$
\frac{e^{\mu_2^2}\Phi(t-2\mu_2)}{p-2}
\le\frac{\exp(t^2/2-(\mu_2-t)^2)}{p-2}=o(1).
$$
Thus the two orientations on $C$ are within $o(1)$ in total variation of the same subprobability law, since the main-edge condition depends only on the revealed columns. Equal prior weights give the asserted half bound. Adding the remaining mass at full success yields at most (1) plus $o(1)$. Taking the minimizing $y$ proves sharpness.
