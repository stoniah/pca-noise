# Checking the half-leverage test with a matrix inequality

**Independent hand audit · 31 December 2026**

[Original argument](half-leverage.md) · [Finite proof of the direction bound](direction-audit.md) · [Test implementation](half_leverage.py) · [Exact arithmetic](check_direction_audit.py) · [Numerical checks](half_experiment.py)

The [first argument](half-leverage.md#3-weights-chosen-before-the-observation) chooses one set of weights by optimization over a convex hull of alternatives. This leaves two practical questions. How can we check that a particular choice works for every profile? What is lost by limiting how often the same output direction is used? We give an independent derivation with an explicit optimization algorithm and an example where a multiplicative bound fails after imposing that limit.

## 1. A profile-independent certificate

Use a known real $n$ by $r$ basis $U$, $U^\top U=I$, with zero rows removed. Let $u_i^\top$ be row $i$, and put
$$
 P=UU^\top,\quad h_i=P_{ii},\quad A=P\circ P,\quad
 D_0=\operatorname{diag}((1-2h_i)_+),\quad D=\operatorname{tr}D_0,\quad
 \ell=\log_2(2n).
$$
Here $\circ$ denotes entrywise multiplication. For an arbitrary real vector $d$ define
$$
 S(d)=U^\top\operatorname{diag}(d)U,\qquad
 H_i=U^\top\operatorname{diag}(P_{i,:}).
$$
Thus $H_i d=S(d)u_i$ and $\sum H_i^\top H_i=A$ by the tight frame identity. For $r$ by $r$ positive semidefinite weights $B_i$ with $\operatorname{tr} B_i\le1$, put
$$
 C(B)=\sum_i H_i^\top B_i H_i,\qquad 0\preceq C(B)\preceq A.
$$
For each fixed $0<t\le1/2$ the proposed certificate is
$$
 \boxed{C(B)\succeq J,\qquad
 J=\frac{2t(1-t)A-t^2D_0}{\ell}.}
\tag{1}
$$
In particular at $h_i\ge1/2$ for all rows, take $t=1/2$. This gives the fraction $1/(2\ell)$ of the entire squared Frobenius norm **for every real profile**, including arbitrarily small ones. For now there is no collective cap on $\sum_i B_i$.

**Proof of feasibility.** Take any positive semidefinite $n$ by $n$ matrix $Z$ and put $M=\operatorname{tr}(AZ)$, $N=\operatorname{tr}(D_0 Z)$. No diagonal or mean constraint on $Z$ is used. We claim
$$
 \sum_i\lambda_{\max}(H_i Z H_i^\top)
 \ge \frac{M^2}{\ell(2M+N)}\ge\operatorname{tr}(JZ)
\tag{2}
$$
with a zero fraction if $M=0$. The scalar inequality is just $M^2/q\ge2tM-t^2q$ at $q=2M+N$.

To check the first inequality directly, write $Z=VV^\top$, with rows $z_i^\top$. Form vectors $x_{ij}=\sum_k P_{ik}P_{jk}z_k$ and $y_{ij}$ by replacing $P$ with $I-P$. On each coordinate these are complementary compressions of the same diagonal. Thus $\sum\langle x_{ij},y_{ij}\rangle=0$, $\sum\|x_{ij}\|^2=M$ and $\sum\|y_{ij}\|^2=M+\sum(1-2h_i)\|z_i\|^2\le M+N$. Also
$$
 x_{ij}-y_{ij}=(2P-I)_{ij}(z_i+z_j)/2 .
$$
Let $\Pi_{ij}$ project onto the span of $z_i,z_j$. By Cauchy–Schwarz,
$$
 M^2=\left(\sum_{ij}\langle x_{ij}-y_{ij},\Pi_{ij}x_{ij}\rangle\right)^2
 \le (2M+N)\sum_{ij}\|\Pi_{ij}x_{ij}\|^2 .
$$
By [the sharp span inequality (1)](direction-audit.md#1-statements), including equal indices, $\Pi_{ij}\preceq E_i+E_j$ with $E_i\succeq0$, $\operatorname{tr}E_i\le\ell/2$. Since $x_{ij}=(H_i V)^\top u_j$, the last sum is at most
$$
 2\sum_i\operatorname{tr}(E_i V^\top H_i^\top H_i V)
 \le\ell\sum_i\lambda_{\max}(H_i Z H_i^\top).
$$
This proves (2). The unnormalized sum-direction argument of [the original proof](half-leverage.md#2-a-local-spectral-bound-for-any-mixture) suffices as well.

The left side of (2) is precisely $\max_B\operatorname{tr}(C(B) Z)$, achieved by top rank-one projections. If the compact convex image of $C$ missed the closed convex set $J+\{Y:Y\succeq0\}$, strict separation would give a matrix $Z$ with the maximum smaller than the infimum on the translated cone. Finiteness of that infimum forces $Z\succeq0$, and the infimum then equals $\operatorname{tr}(JZ)$. This contradicts (2). Thus (1) holds. This reasoning checks that the choice can be made from $U$ alone. The separating matrix does not have to arise from an admissible variance mixture.

## 2. A finite iteration bound and a numerical stopping test

Use
$$
 a_n=n^{3/5}\ell,\quad
 t=\min\{1/2,\sqrt{a_n/\max(1,D)}\},\quad
 G=A+tD_0,\quad \epsilon=t/(4\ell).
\tag{3}
$$
We allow the error $\epsilon G$ in (1). On the range of $G$ take a matrix $W$ whose columns are the orthonormal eigenvectors divided by the square roots of their positive eigenvalues. All $H_i$ and $J$ annihilate $\ker G$. Hence the following two tests are equivalent in exact arithmetic,
$$
 C(B)\succeq J-\epsilon G
 \quad\Longleftrightarrow\quad
 \lambda_{\max}(J'-C')\le\epsilon,\quad
 J'=W^\top JW,\quad C'=W^\top C(B)W .
\tag{4}
$$
In this section primes mean compression with $W$. Write $k=\operatorname{rank}G$. All feasible $C'$ lie between zero and $I_k$. In particular two feasible points differ by at most $\sqrt k$ in Frobenius norm.

**Iteration.** Start at zero. At iteration $j=0,1,\dots$, stop if (4) holds. Otherwise put $R=(J'-C')_+$ using the spectral positive part. For each row let $V_i$ be a top rank-one projection of $H_i W R W^\top H_i^\top$. Replace all weights by
$$
 B_i\leftarrow (1-\eta_j) B_i+\eta_j V_i,\qquad \eta_j=2/(j+2).
\tag{5}
$$
This is a [Frank–Wolfe step](https://proceedings.mlr.press/v28/jaggi13.html) for half the squared distance to the translated cone. A direct proof suffices. For $f_j=\|R\|_F^2/2$, the old nearest point is $C'+R$. Bounding the new distance by the distance to that point gives
$$
 f_{j+1}\le f_j-\eta_j\langle R,C(V)'-C'\rangle+\eta_j^2 k/2
 \le(1-\eta_j)f_j+\eta_j^2 k/2.
$$
Indeed the oracle maximizes the inner product with $R$ and (1) gives a feasible comparator above $J'$. The improvement in the linear objective is thus at least $\langle R,J'-C'\rangle=2f_j$. Consequently $f_1\le k/2$ and $f_j\le 2k/(j+2)$ for $j\ge1$ by induction. At most $\lceil4k/\epsilon^2\rceil$ updates suffice. The calculation does not assume distinct eigenvalues, an inverse of $A$ or a uniformly positive smallest eigenvalue of $G$.

**After the collective cap.** Let $\Pi$ project onto the eigenvectors of $\sum_i B_i$ with eigenvalues at most $L=n^{2/5}$. Put $\widetilde B_i=\Pi B_i\Pi$. The individual traces are still at most one, the sum is at most $L I$, and $k_0=\operatorname{rank}(I-\Pi)\le n/L$. Define the original-coordinate defect before this step by
$$
 e=\max\{0,\lambda_{\max}(J-\epsilon G-C(B))\}.
\tag{6}
$$
At a profile $|d_i|\le w=b-a$ let $M=\|S(d)\|_F^2$. Then
$$
\begin{aligned}
 Z_*=\sum_i\|\widetilde B_i^{1/2}S(d)u_i\|^2
 &\ge\tfrac12 d^\top C(B)d-w^2 k_0\\
 &\ge\frac{3tM-5t^2w^2D}{8\ell}-w^2(k_0+ne/2).
\end{aligned}
\tag{7}
$$
For the first line split $B_i^{1/2}S(d)u_i$ at $\Pi$. The sum of the discarded squared norms is at most $\|(I-\Pi)S(d)\|_F^2\le w^2 k_0$. Use $\|a+b\|^2\le2\|a\|^2+2\|b\|^2$. For the second line use (6), $\|d\|^2\le n w^2$, $d^\top D_0d\le w^2D$ and $2t(1-t)\ge t$.

Here $t^2D\le a_n$. If $M\ge C(a_n+\sqrt{Da_n})$, then $tM\ge C a_n/2$ by separating the two cases in (3). Thus $e=0$, or even $e\le n^{-2/5}$, suffices to make $Z_*$ larger than any fixed multiple of $n^{3/5}$ by increasing $C$. This recovers the proposed separation including the two regimes in $D$. It is a statement about mathematical weights satisfying the inequalities. Floating point residuals are diagnostics, without directed rounding or interval certification.

## 3. A counterexample to keeping a fixed fraction after clipping

Take $r\ge4$, $v=\mathbf1/\sqrt r$, $O=I-2vv^\top$, and stack $I,O$ divided by $\sqrt2$. All leverages are $1/2$. Give the first basis changes $s_i=\pm1$ and the second basis their negatives. Rescale and add a common interior variance as needed. In units of the change, with $Q=I-vv^\top$,
$$
 S=\tfrac12(\operatorname{diag}s-O\operatorname{diag}(s)O)
   =yv^\top+vy^\top,\qquad y=Q\operatorname{diag}(s)v .
$$
Under independent signs $\mathbb E yy^\top=Q/r$ and $\mathbb E\|S\|_F^2=2(1-1/r)$. For any fixed PSD weights with traces at most one and sum at most $L I$,
$$
 \mathbb E Z_*\le\frac{2}{r}\sum_i
 \left(\|u_i\|^2 v^\top\widetilde B_i v+
            (v^\top u_i)^2\operatorname{tr}\widetilde B_i\right)
 \le\frac{L+2}{r}.
\tag{8}
$$
This follows by bounding the squared norm of the sum of the two terms in $S u_i$ as in (7). Thus the cap $L=(2r)^{2/5}$ precludes even a fraction $1/(2\ell)$ of the energy uniformly in small alternatives, although (1) gives that fraction without the cap. This tests the **mixed signal** bound only. The example has bounded total energy, outside the promised power range, and gives no minimax lower bound.

There is an exact contrast. Without the collective cap, $B_i=vv^\top$ captures half the energy on the displayed family. In fact one can capture a quarter for every profile of this design. Give each row indexed by coordinate $i$ in either basis the weight $(vv^\top+Qe_i e_i^\top Q)/2$. The $v$ terms give $\|Sv\|^2/2$. Adding the two squares for each $Qe_i$ gives at least $\|\operatorname{diag}(QSQ)\|^2/2$ in total, since $e_i+O e_i=2Qe_i$. For these two bases $QSQ=Q\operatorname{diag}(c)Q$ with $c$ the average profile. The squared diagonal norm is $\|(Q\circ Q)c\|^2$, whereas $\|QSQ\|_F^2=c^\top(Q\circ Q)c$. The least eigenvalue of $Q\circ Q$ is $1-2/r$. Combine with $\|S\|_F^2\le\|QSQ\|_F^2+2\|Sv\|^2$.

## 4. Checking the unknown scale

Use the tensor $T$ of [the original test, (7)–(8)](half-leverage.md#4-paying-for-the-diagonal-nuisance), now constructed with the capped weights. Choose their orthonormal eigenbases before seeing the data, including any tie choices. The two pure terms are important. Their coefficients $\gamma=L^{1/4}$ and $\gamma^{-1}$ balance the Frobenius costs $\sqrt n$ and $\sqrt{Ln}$ before scaling. Indeed the matrix whose columns are $\sqrt{c_j}a_j$ is a contraction, whereas the corresponding matrix for the $w_j$ has norm at most $\sqrt L$. For a weighted mixed term one can factor on the $a_j$ side even if it is the right side. This gives
$$
 \Psi=T[S,S]\ge 2Z_*/3,\qquad
 \|T\|_F\le C n^{3/5},\qquad \|T:S\|_F\le C n^{3/20}\sqrt\Psi .
$$
The last inequality uses all three nonnegative terms in the lower bound (7) of the original proof. In particular the $w_j w_j^\top$ contribution involving $a_j^\top S a_j$ costs $L/\gamma=L^{3/4}$ in **squared** norm relative to $\Psi$.

Write $x\sim N(0,\Sigma)$, $\lambda=\operatorname{tr}\Sigma/r$, $S=\Sigma-\lambda I$, $\widehat\lambda=x^\top x/r$. For
$$
 Q(t)=T[x,x,x,x]-6t T[I,xx^\top]+3t^2T[I,I],
$$
the original fixed-scale mean $3\Psi$ is correct. The substituted statistic has an extra bias,
$$
 \mathbb E Q(\widehat\lambda)-3\Psi
 =-\frac{12}{r}\operatorname{tr}((T:I)\Sigma^2)
  +\frac6{r^2}T[I,I]\operatorname{tr}\Sigma^2 .
\tag{9}
$$
In particular at the null the bias equals $-6\lambda^2 T[I,I]/r$. Expand the difference at $\lambda$ and use $\operatorname{Cov}(x^\top x,x^\top Bx)=2\operatorname{tr}(B\Sigma^2)$ for symmetric $B$. The calculation does not allow treating the observed scale as independent.

An independent second-moment check gives
$$
 \big\|Q(\widehat\lambda)-3\Psi\big\|_{L^2}
 \le C_b(\|T\|_F+\|T:S\|_F).
\tag{10}
$$
At the true scale the centered score has a fourth Wick term and a quadratic term with tensor $6(T:S)$. For instance expand $\exp(t^\top x-\lambda\|t\|^2/2)$ as the product of the true Wick exponential and $\exp(t^\top S t/2)$. The covariance generating function of the true Wick exponentials at $t,u$ is $\exp(t^\top\Sigma u)-1$. Matching degrees proves orthogonality and the two variance coefficients $24,72$. For the change in scale, put $\Delta=\widehat\lambda-\lambda$. The centered quadratic form $B[xx^\top-\Sigma]=\operatorname{tr}(B(xx^\top-\Sigma))$ has fourth norm at most $C_b\|B\|_F$ by diagonalizing and expanding the fourth moment of a sum of independent centered chi-squares. Thus $\|\Delta\|_{L^4}\le C_b/\sqrt r$. The term $-6\Delta\,T[I,xx^\top-\Sigma]$ has second norm at most $C_b\|T:I\|_F/\sqrt r$ by Hölder. The remaining terms $-6\Delta\operatorname{tr}(T:S)$ and $3\Delta^2 T[I,I]$ cost at most $C_b\|T:S\|_F$ and $C_b\|T\|_F$. These estimates give (10).

Equations (7) and (10) imply the claimed power. At the null the second norm is bounded by $C_b n^{3/5}$. For $\Psi\ge K n^{3/5}$ the ratio of the right side in (10) to the mean is at most $C_b(1/K+n^{-3/20}/\sqrt K)$. This can be made arbitrarily small. For the scale-invariant score use uniform concentration of $\widehat\lambda$ in $[a/2,2b]$ as in [the original proof](half-leverage.md#5-the-observable-score). The simulated rank is valid by exchangeability even with suboptimal weights if they are fixed from the design. To transfer power, choose an upper null cutoff with exceedance probability at most $\alpha\beta/4$ and miss probability at most $\beta/2$. When the observation exceeds it, a failed rejection with $m+1\ge 2/\alpha$ needs at least $\alpha m/2$ reference exceedances. Markov's inequality costs at most another $\beta/2$. A fixed budget-dependent range of small ranks may be excluded by increasing the separation constant, since $H\le(b-a)^2$.

## 5. Reproduction and limits

[Exact tests](check_direction_audit.py) verify the two Wick variance coefficients by direct Gaussian polynomial moments and check the reflection example using signs. Run `python3 -B half_experiment.py` with NumPy for [numerical checks](half_experiment.py). The [implementation](half_leverage.py) is dense and intended for modest sizes. For example,

```python
import numpy as np
from half_leverage import fit, pvalue

rng = np.random.default_rng(42)
r = 12
O = np.linalg.qr(rng.normal(size=(r, r)))[0]
U = np.vstack((np.eye(r), O)) / np.sqrt(2)
weights, info = fit(U)
x = rng.standard_normal(r)
print(info, pvalue(x, U, weights, rng=rng))
```

The input $x$ is in basis coordinates. The code reports the largest eigenvalue of $J'-C'$ on the retained range as `residual` and (6) on all original coordinates as `violation`. It reports the discarded input dimension separately from the number of clipped output directions. The fit uses a fixed iteration ceiling, so inspect the diagnostics. In particular,

* For the reflection at $r=64$, one update gave a residual of $0.03125$ against the tolerance $0.015625$. The original-coordinate defect was about $0.000244$. With further iterations it fell below $10^{-14}$, but clipping one direction left only about $0.00269$ of the mixed energy on alternating signs. This illustrates why (7) is additive.
* With two bases differing by a single plane rotation at $r=8$, decreasing its angle from $10^{-4}$ to $10^{-7}$ reduced the retained numerical rank from nine to eight. The exact rank is nine at both angles. The full-coordinate check matters. A $128$ by $4$ example returned zero weights because the relaxed target was vacuous. Such a test has no power.
* In three dimensions a direct tensor calculation and product Gaussian quadrature through degree eight agreed with the two score means, variance and scale-invariant implementation within $5\cdot10^{-13}$ in the [script's diagnostics](half_experiment.py). This uses a small dimension for the algebra. It gives no evidence that the asymptotic separation constant is small.

**Finite power.** For two stacked bases at $r=24$, the second obtained by QR of a seeded normal matrix, take raw variances $1+c s_i$ in the first basis and $1-c s_i$ in the second, with alternating fixed signs $s_i$. At nominal 5%, 8,192 trials per setting and one shared set of 16,383 null references gave

| $c$ | $H$ | Rejections | Fraction |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 412 | 5.03% |
| 0.4 | 0.08644 | 579 | 7.07% |
| 0.9 | 0.43759 | 1,712 | 20.90% |

Power was low even at the strongest change. The common reference adds shared uncertainty across these fractions. The simulation tests one fixed design and choice of weights. A large-sample sufficient rate is a poor guide to these moderate ranks. The exact null result comes from exchangeability with independent reference draws, without conditioning on a particular reference set.

The [Hadamard estimator paper](https://arxiv.org/pdf/1807.00347#page=19) motivates the statistical question. The squared projection, Gaussian pairing and convex optimization tools have earlier uses. The parts to scrutinize here are (1) for the full semidefinite cone, the additive clipping bound and how much the resulting test loses. No matching lower bound or resolution of the unrestricted large-row gap is claimed.
