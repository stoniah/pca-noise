# Small intervals at the largest correlation eigenvalue

**Research draft · 30 December 2026**

[Sign-flip theorem](edge-signs.md) · [Spherical integration by parts](edge-pairs.md) · [Unweighted density](edge-density.md) · [Raw matrices](edge-trace.md)

The [pair coefficient](edge-pairs.md) involves the derivative of an edge CDF. Weak convergence alone does not justify differentiating. Here we approximate the CDF by a log-concave one with a sufficiently small error, including when there are more columns than observations. This proof also supplies an auxiliary statement for the trace-normalized white Wishart matrix.

## 1. Statement

Let $G$ have $n$ rows and $p$ columns of iid standard real normals, $\gamma_n=p/n\to\gamma\in(0,\infty)$. Put
$$
b_n=(1+\sqrt{\gamma_n})^2,\qquad
h_n=(1+\sqrt{\gamma_n})^{4/3}\gamma_n^{-1/6}n^{-2/3}.
$$
Write $W=G^\top G/n$, $D=\operatorname{diag}(W)$ as a diagonal matrix, $U=(G/\sqrt n)D^{-1/2}$ and
$$
C=U^\top U,\qquad J=pW/\operatorname{tr}W .
$$
For each matrix $M$ use $X_M=(\lambda_{\max}(M)-b_n)/h_n$. Denote the real Tracy–Widom CDF by $F_1$ and its continuous positive density by $f_1$.

**Lemma.** For $M=C$ or $J$ the CDF $F_M$ converges uniformly to $F_1$. There is an absolutely continuous CDF $H_M$ with
$$
\sup_x|F_M(x)-H_M(x)|=O(n^{-2/5}),\qquad
\operatorname*{ess\,sup}_x|H_M'(x)-f_1(x)|\longrightarrow0.
\tag{1}
$$
In particular, on intervals of length $n^{-3/8}$ the probability divided by interval length converges uniformly to the limiting density evaluated at the left endpoint. The powers used here are sufficient for the argument and are not proposed as optimal. A [weighted identity](edge-pairs.md) treats even shorter intervals for $C$. A subsequent [localization argument](edge-density.md) removes the restriction on interval length entirely for $C$. The analogous density assertion for $J$ is not needed here.

We use three inputs for real Gaussian Wishart. The [Laguerre edge limit of Ramírez, Rider and Virág, Theorem 1.4](https://arxiv.org/pdf/math/0607331#page=5) gives $X_W\Rightarrow F_1$ (using the nonzero spectrum and the usual top-eigenvalue sign convention). For $1\le t\le 4\log n$,
$$
c\exp(-C_0 t^3)\le\Pr(X_W\le-t)\le C_0\exp(-c t^3),
\qquad
\Pr(X_W\ge t)\le C_0\exp(-c t^{3/2}).
\tag{2}
$$
These follow from [Basu, Ganguly, Hegde and Krishnapur, Theorem 2](https://arxiv.org/pdf/1909.01333#page=4) and [Ledoux and Rider, Theorem 2](https://arxiv.org/pdf/0912.5040#page=4) using the larger and smaller of $n,p$ as the two Laguerre parameters and relative displacement $t h_n/b_n$. Constants may depend on bounds on the aspect ratio. The [classical Tracy–Widom formulas](https://arxiv.org/abs/solv-int/9509007) give the density regularity. Existing [correlation edge results](https://arxiv.org/abs/1112.2381) motivate the comparison. We give the auxiliary estimates explicitly since a polynomially small exceptional probability could overwhelm the left-tail lower bound.

## 2. A coarse Gaussian count

Throughout Sections 2–4 an exponential exception means probability at most $C_0 e^{-n^c}$ for some $c>0$, which may decrease from line to line. Write $b=b_n$. Except for such an event, $\|W\|\le C_0$ and for dyadic $t$ between $n^{-12/25}$ and $4n^{-1/5}$, including either endpoint,
$$
\#\{\lambda(W)\ge b-t\}\le C_0 n t^{3/2}.
\tag{3}
$$
The grid can start at the lower endpoint. Indeed $\lambda_{\max}(W)\le b+n^{-12/25}$ outside an exponential exception by the Gaussian operator norm bound $\mathbb E\|G\|\le\sqrt n+\sqrt p$ and Gaussian concentration.

Here is a short way to get the required mean count. Put $Y=G/\sqrt n$, $S=YY^\top$, $z=b+\mathrm i t$, $R=(S-zI)^{-1}$ and $m=\operatorname{tr}R/n$. Integration by parts in $Y_{ij}$, of variance $1/n$, gives
$$
1+z\mathbb E m=\gamma_n\mathbb E m-\mathbb E[m(1+zm)]-n^{-2}\mathbb E\operatorname{tr}(SR^2).
$$
To check the terms, differentiate $(RY)_{ij}$ and sum. Differentiating $Y$ gives $p\operatorname{tr}R$, and differentiating $R$ gives $-\operatorname{tr}R\operatorname{tr}(SR)-\operatorname{tr}(SR^2)$ before division by $n^2$. The Gaussian Poincaré inequality and $\partial_{ij}m=-2(R^2Y)_{ij}/n$ give, with $\mu=\mathbb E m$,
$$
\mathbb E|m-\mu|^2
\le \frac4{n^3}\mathbb E\sum_a\frac{\lambda_a(S)}{|\lambda_a(S)-z|^4}
\le \frac{C_0}{n^2 t^3}\operatorname{Im}\mu .
$$
Here $\lambda/|\lambda-z|^2\le C_0/t^2$ for $\lambda\ge0$. Also $n^{-2}|\mathbb E\operatorname{tr}(SR^2)|\le C_0(1+|\mu|)/(nt)$ using $SR^2=R+zR^2$. Both error factors $1/(n^2t^3)$ and $1/(nt)$ are bounded by $t$ on the grid. Consequently
$$
|z\mu^2+(z+1-\gamma_n)\mu+1|\le C_0 t(1+|\mu|).
$$
First $\mu$ is bounded, then completing the square and using the double root at $z=b$ gives $\operatorname{Im}\mu=O(\sqrt t)$. This bounds the expected count in $[b-2t,b+2t]$ by $C_0nt^{3/2}$.

For concentration take a function of singular values equal to one for squared values in $[b-t,b+t]$, zero outside $[b-2t,b+2t]$, with linear ramps in the squared value. The Euclidean norm of the resulting vector is $C_0/(t\sqrt n)$-Lipschitz in $G$ by the singular value perturbation inequality. Its mean is $O(\sqrt{nt^{3/2}})$ by the preceding count. Gaussian concentration at a large multiple of that scale has exponent at least $c n^2t^{7/2}$, a positive power of $n$. This proves (3).

## 3. Comparing Gaussian and column-normalized eigenvalues

Uniformly for $s=b+h_n x$, $|x|\le 3\log n$, we claim
$$
\Pr(\lambda_{\max}(W)\le s-\Delta)-C_0e^{-n^c}
\ \le\ \Pr(\lambda_{\max}(C)\le s)\
\le\Pr(\lambda_{\max}(W)\le s+\Delta)+C_0e^{-n^c},
\qquad \Delta=n^{-69/100}.
\tag{4}
$$
We will also use the underlying coupling. A bound by the largest individual length error is too crude on the edge scale.

Write $W=V\Lambda V^\top$, with $V$ Haar orthogonal independent of the ordered eigenvalues, using a randomized basis in a possible zero eigenspace. We may choose $V$ Haar on $SO(p)$ since eigenvector signs are free. Outside exponential exceptions,
$$
\|D-I\|\le n^{-1/2+1/1000},\qquad
\max_{a,b'} |(V^\top(D-I)V)_{ab'}|\le n^{-1+4/1000}.
\tag{5}
$$
The first bound follows from chi-square concentration. To see the second, condition on $\Lambda$ of bounded norm and $|\operatorname{tr}\Lambda/p-1|\le n^{-1+1/1000}$, again excluding an exponential exception. Uniform sphere concentration on each row bounds the diagonal discrepancies by $2 n^{-1/2+1/1000}$ with exponentially small failure, and similarly bounds the largest entry of $V$ in absolute value. For a fixed $a,b'$ restrict to this set. The map
$$
V\mapsto \sum_j V_{ja}V_{jb'}((V\Lambda V^\top)_{jj}-1)
$$
is $O(n^{-1/2+1/1000})$-Lipschitz in Frobenius norm there. Changes in the two columns use the maximum diagonal discrepancy, and for changes in the diagonal use $\|(V_{ja}V_{jb'})_j\|_2\le\max_j |V_{ja}|$ and the Frobenius perturbation bound on $V\Lambda V^\top$. Extend by the infimum of values plus the Lipschitz constant times distance and clip to the original global bound $1+\|\Lambda\|$. The mean changes exponentially little. Before extension it is zero off diagonal by column signs and $(\operatorname{tr}\Lambda+2\Lambda_{aa})/(p+2)-1$ on diagonal by sphere moments. Apply [Haar concentration on $SO(p)$, Corollary 3.15](https://case.edu/artsci/math/mwmeckes/elizabeth/Haar_notes.pdf#page=38) and a union bound. This proves (5).

Now $C\preceq sI$ is equivalent to $sD-W\succeq0$. If $\lambda_{\max}(W)>s+\Delta$, the first eigenvector violates this condition by (5). For the converse suppose $\lambda_{\max}(W)\le s-\Delta$. Split at $b-n^{-1/5}$. On the lower block $sD-W$ is bounded below by $c n^{-1/5}I$. Eliminating it costs at most $C_0 n^{1/5}\|D-I\|^2=o(\Delta)$ on the upper block.

On that upper block put $d_a=s-\lambda_a(W)\ge\Delta$. By (3)
$$
\sum_{a\ {\rm upper}}d_a^{-1}
\le C_0\left(n (n^{-12/25})^{3/2}/\Delta+
n\sum_{t\ {\rm dyadic}} t^{1/2}\right)
=O(n^{97/100}+n^{9/10}).
$$
Indeed the innermost interval uses $\Delta$, and the other shells have distance comparable to their width since $|s-b|=o(n^{-12/25})$. By (5) the Frobenius norm of the upper perturbation $sV^\top(D-I)V$ divided entrywise by $\sqrt{d_a d_{b'}}$ tends to zero. This proves positivity and (4). In particular $X_C-X_W\to0$ in probability by the simultaneous inequalities and tightness. Also (2) transfers to $C$ for $1\le t\le 2\log n$ with adjusted constants.

## 4. A log-concave reference within a smaller error

For $C$, replace each column direction $U_j$ by $\sqrt{w_j}U_j$, independently with $w_j=(1+2/n)B_j^{2/n}$, $B_j$ uniform on $[0,1]$. This gives uniform columns on balls with $\mathbb E w_j=1$. Let $H_C$ be the resulting edge CDF. We show that the top eigenvalue changes by at most $O(n^{-11/10})$ outside an event of probability smaller than any inverse power of $n$.

Work in observation space. Let $P$ project onto the eigenvalues of $UU^\top$ above $b-t$ with $t=n^{-1/5}$. Outside exponential exceptions
$$
\max_j\|P U_j\|^2\le C_0 n^{-3/10}.
\tag{6}
$$
Indeed $C-W$ has norm $O(n^{-1/2+1/1000})$ by (5). The spectral subspace of $C$ above $b-t$ has leakage in operator norm at most $\|C-W\|/t$ into the subspace of $W$ below $b-2t$. This follows by the separated-block sine bound, or by integrating the Sylvester equation between the two restricted matrices with spectral gap $t$. The remaining $W$ subspace has rank $O(nt^{3/2})$ by (3). Its largest diagonal projection entry is $O(t^{3/2})$ by Haar invariance and chi-square concentration, padding the rank up to that order. The diagonal projection entries for the upper $C$ subspace satisfy the same bound after squaring the leakage and using the triangle inequality. Multiplying by $\|C\|$ bounds the squared lengths in (6) by the singular value decomposition.

Write $E=\sum_j(w_j-1) U_jU_j^\top$. The weight deviations have second moment $O(n^{-2})$ and are at most $n^{-1+1/100}$ in absolute value outside exponential exceptions, by the explicit uniform representation. Truncate and recenter them at this bound, at exponentially small cost. Then $\|E\|=O(n^{-1+1/100})$ with high probability. Conditional on $U$, the independent centered terms of $PEP$ have norms bounded by $C_0n^{-1-3/10+1/100}$. Their matrix variance has norm at most $C_0n^{-2-3/10}$ by (6) and $\|UU^\top\|=O(1)$. [Matrix Bernstein, Theorem 6.1](https://arxiv.org/pdf/1004.4389#page=23) gives $\|PEP\|\le C_0n^{-11/10}$ outside exponential exceptions.

By (2) and (4) the unperturbed top exceeds $b-t/2$ with failure smaller than any inverse polynomial, using the lower cutoff $b-h_n\log n$. The top displacement is bounded by $\|PEP\|+O(\|E\|^2/t)$ by splitting a unit vector between the two subspaces and optimizing the cross term, with the reverse inequality from the top eigenvector. This proves the claimed coupling. For transferring the *lower* bound in (2) to $H_C$, one needs only the simultaneous upper displacement when the top exceeds $b-t/2$. Below that cutoff the crude bound $\|E\|$ already ensures the ball eigenvalue stays below all thresholds $b-h_n u$ for $1\le u\le\log n$. Thus both sides of the left-tail bound in (2) hold for $H_C$ up to $\log n$.

For $J$, use a single uniform ball in dimension $np$ scaled to expected squared radius $p$, viewing the matrix as one vector. Its unperturbed squared radius is $p$. The same radius formula with dimension $np$ makes the change in top eigenvalue $O(n^{-2+1/100})$ outside exponential exceptions when the top is bounded. The trace concentration in Section 3 compares $J$ directly with $W$ with displacement $O(n^{-1+1/1000})$ there. Thus $H_J$ has the same limit and left-tail bounds.

## 5. From weak convergence to a density approximation

Both ball CDFs are log-concave by [Prékopa's marginal theorem](https://arxiv.org/abs/1404.5886). The product ball or single ball is convex and the sublevel condition on the squared operator norm is convex jointly in the matrix and threshold. The CDFs are absolutely continuous by radial integration. On each compact interval their logarithms converge uniformly to $\log F_1$ since $F_1$ is continuous and positive. The one-sided slopes of these concave logarithms converge uniformly there to $(\log F_1)'$ by upper and lower secant bounds and continuity. This proves local uniform density convergence in essential supremum.

On the right the upper slope of the log CDF beyond $T$ is bounded by its secant from $T-1$ to $T$, tending to zero as $n$ then $T$ grow. For $-\log n+1\le x\le-2$, the left-tail bounds and the secant from $x-1$ give
$$
H_M'(x)\le H_M(x)|\log H_M(x-1)|\le C_0(1+|x|)^3 e^{-c |x|^3}
$$
almost everywhere. Further left use dilation toward zero in dimension $np$. At positive eigenvalue threshold $y=b_n+h_n x$, this gives $H_M'(x)\le np\, h_n H_M(x)/(2y)$ since the probability at $y'<y$ is at least $(y'/y)^{np/2}$ times that at $y$. For $y\ge1/4$ this is negligible by monotonicity and the bound at $-\log n+1$. For smaller positive $y$, the squared operator norm bound forces every squared column length to be at most $y$, hence also the total to be at most $py$. The volume ratio bounds $H_M(x)\le y^{np/2}$ for both ball models. This proves global convergence of the densities. Finally the couplings of Section 4, divided by $h_n$, cost $O(n^{-13/30})$ or less in threshold. The bounded ball densities give (1).

## 6. Audit of the error scales

The following checks make explicit where the order of exceptional probabilities matters. [Rational arithmetic](check_edge_density.py) verifies the exponent inequalities. It cannot certify the probability estimates themselves.

* **Aspect ratios and tails.** In the [lower estimate, Theorem 2](https://arxiv.org/pdf/1909.01333#page=4) take $m=\max(n,p)$, $k=\min(n,p)$ as the Laguerre dimensions. The relative shift $\varepsilon=t h_n/b_n$ is eventually below a fixed small multiple of $\sqrt{k/m}$ for $t\le4\log n$. The second branch has exponent of order $\varepsilon^3 m^{3/2} k^{1/2}\asymp t^3$. The [two deviation upper estimates](https://arxiv.org/pdf/0912.5040#page=4) cover the same range. Equality $p=n$ is permitted. Shifts of $o(1)$ in the standardized threshold change the cubic bounds only by constants in the exponents for $t\ge2$. For the bounded transition region one can instead use weak convergence and positivity of the limit.
* **Gaussian comparison.** On $SO(p)$ an off-diagonal mean vanishes by flipping one named column and a third column, available for large $p$. The Lipschitz extension in (5) has scale $O(n^{-0.499})$. At deviation of order $n^{-0.996}$ the Haar concentration exponent is at least $c n^{0.006}$, before accounting for the exceptional set of the extension itself. In the upper spectral block, the count at the smallest scale is $O(n^{0.28})$. Division by $\Delta$ gives $O(n^{0.97})$ and the remaining shells give $O(n^{0.90})$. Multiplication by $n^{-0.996}$ leaves a vanishing $O(n^{-0.026})$. The eliminated lower block costs $O(n^{-0.798})$ before division by $\Delta$, also sufficient. These are simultaneous inequalities, allowing thresholds depending on the eigenvalues.
* **Compression.** The squared leakage in Section 4 is $O(n^{-0.598})$, below the $O(n^{-0.30})$ bound from the padded projection. In matrix Bernstein the two exponents at displacement $n^{-1.10}$ are at least constants times $n^{0.10}$ and $n^{0.19}$. Both absorb the dimension factor. The cross-block error is $O(n^{-1.78})$. All these failures are bounded by $C e^{-n^c}$, which is negligible even relative to $e^{-C(\log n)^3}$.
* **Left-tail direction.** More explicitly, on the good event for the count, projections and independent radii, for $s=b_n-h_n u$, $1\le u\le\log n$, one has
$$
\{\lambda_{\max}(C)\le s-C_1 n^{-11/10}\}
\subseteq \{\lambda_{\rm ball}\le s\}
\subseteq \{\lambda_{\max}(C)\le s+C_1 n^{-11/10}\}.
$$
If the top is above $b_n-n^{-1/5}/2$, the two-sided perturbation estimate gives both inclusions. Otherwise both top eigenvalues are below even $s-C_1 n^{-11/10}$ by the crude norm estimate. Thus we do **not** subtract the probability of failing the top cutoff from the lower bound. That weaker control is used only for the absolute CDF error in (1). The argument for $J$ uses a single radial multiplier.
* **Differentiation.** The ball density is used only through the essential supremum in (1). The coupling loses $n^{2/3}$ when standardizing, leaving error $O(n^{-13/30})$. The stated $O(n^{-2/5})$ allows extra room. At $w=n^{-3/8}$ the error divided by $w$ tends to zero and $n^{1/3}w^{31/32}=o(1)$ in the [weighted step](edge-pairs.md). To see directly why the limiting density is positive on compact sets, $\log F_1$ is concave as the limit of the ball log CDFs. Its derivative dominates each right secant and some such secant is positive at every finite point since $0<F_1<1$ and $F_1(+\infty)=1$.

There is also a [second proof of the CDF translation](edge-translation.md) using the Gaussian comparison through Section 3 and the upper tail estimates alone. It does not justify unweighted density convergence or inversion on its own.
