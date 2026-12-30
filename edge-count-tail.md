# Quadratic decay in the count index

**Independent remainder audit and candidate hand proof · 31 December 2026**

[Count conventions and original estimate](edge-entire.md) · [Ordered series](edge-ordered.md) · [Exact tests](check_count_tail.py) · [Finite interpolation test](count_tail_test.py) · [Wave compression test](count_row_test.py)

The original argument takes absolute values of individual Pfaffian pairings. That loses the cancellation between nearly dependent rows. Retaining it gives a stronger estimate on the **signed approximation error**. A separate lower bound uses the probability of the last possible count. It tests the power of the count index in the exponent even if the approximating polynomials are chosen freely.

## 1. Statement and dependencies

Use the notation of [the whole count calculation, §1](edge-entire.md#1-models-centering-and-claims). For the classical Gaussian or Laguerre ensembles with $\beta=1,4$, let $K$ count points above the standardized threshold $s$ and write
$$
e_{k,N}(s)=\Pr(K=k)-\sum_{j=0}^m h^j [z^k]C^*_{\beta,j}(s,z,\tau).
$$
Here $N$ is the number of levels. The orthogonal source size $M$ is $N$ for $\beta=1$ and $2N+1$ for $\beta=4$. Write $b=1,2$ respectively, so $b^2=\beta$.

**Upper bound.** For fixed nonnegative integers $m,l$ and fixed real $s_0$, the proposed estimate is
$$
|\partial_s^l e_{k,N}(s)|
 \le C h^{m+1}\frac{e^{-\eta (bk)^2}}{(bk)!}\,
 e^{-b\max(1,k)s_+},\qquad s_+=\max(s,0).
\tag{A}
$$
The constants $C,\eta>0$ and the minimum size depend only on $m,l,s_0$. This includes every $k\ge0$, all $s\ge s_0$ and the entire Laguerre range $\alpha>-1$. Consequently there is a $\delta>0$ such that
$$
\sum_{k\ge0}e^{\delta k^2}|\partial_s^l e_{k,N}(s)|
 \le C' h^{m+1}e^{-b s_+}. \tag{B}
$$
The upper bound uses the [ordered orthogonal formula](edge-ordered.md), its [symplectic counterpart](edge-confluent.md#1-start-with-the-symplectic-integral) and the [uniform wave estimate](wave-saddle.md#1-statement) through $l+1$ derivatives in the Laguerre case. Use one more derivative for the Gaussian compactness argument. We may lower the starting threshold to $\min(s_0,0)$ to include the initial data. These are inputs under review. We use neither proposed reduction to differential operators. Already the elementary Gram bound below improves the denominator in the original estimate to $(bk)!$, up to exponential factors in $k$.

**Lower bound.** For Laguerre at $s=0$, fix $m$ and any finite shape-degree bound $R$. Even allowing arbitrary approximations of the form $\sum_{j=0}^m h^j Q_{j,N}(\tau)$ to $\Pr(K=N)$, with $\deg Q_{j,N}\le R$, there is a fixed finite set $\mathcal A$ of positive odd integers such that, for all sufficiently large $N$,
$$
\max_{\alpha\in\mathcal A}
\left|\Pr_\alpha(K=N)-\sum_{j=0}^m h^j Q_{j,N}(\tau)\right|
 \ge e^{-2\beta N^2}. \tag{C}
$$
The coefficients may depend on $N,\beta$ but are common across these shapes. This includes the proposed expansion since each fixed order is polynomial in $\tau$ with bounded degree. For $\beta=1$ the examples are ordinary white Wishart matrices with fixed integral differences between the two dimensions. Bound (C) uses no wave asymptotics. It rules out replacing $k^2$ by a higher power uniformly, even restricting to $k\le N$. It also precludes (B) with $\delta\ge2\beta$ for $l=0$ on a half-line containing zero. It does not identify the optimal positive constant, prove a lower bound for each shape, or address typical counts at a moving left threshold.

## 2. A Gram bound with one exceptional row

Work first in Laguerre variables. For real profiles $f,q$ put
$$
V(y)=\big(f'(y+\cdot),q(y+\cdot),f(y),0\big)
\ \in\ \mathcal H=L^2(0,\infty)^2\oplus\mathbb R^2 ,
\qquad J(a,b,c,d)=(b,-a,d,-c).
$$
The interior kernel is $\langle V(y),JV(z)\rangle$ by [equation (7)](edge-ordered.md#3-a-telescoping-derivative). For odd size append $v_*=(0,0,0,-1)$, giving the last column $-f$. For $p$ ordinary vectors let $\Omega_p$ denote this Pfaffian with the indicated border. It is alternating and linear in each separate vector. In particular vectors in different slots may come from different profiles.

For any such vectors,
$$
|\Omega_p(v_1,\ldots,v_p)|^2
 \le \det[\langle v_i,v_j\rangle]_{i,j=1}^p
 \le \prod_{i=1}^p \|v_i\|^2 . \tag{D}
$$
Indeed the square of the Pfaffian is a determinant pairing the exterior product of the list with its image under the isometry $J$. Apply Cauchy–Schwarz. Appending a unit vector can only decrease the volume, so it may be dropped from the upper bound. This works also for linearly dependent vectors.

Suppose $\|v_i\|\le B_i$. For all but at most one ordinary vector suppose its distance to a **common** subspace of dimension $D$ is at most $\epsilon B_i$, with $0\le\epsilon\le1$. Expand into orthogonal projections and errors, leaving any exceptional vector whole. More than $D$ projected vectors give zero. Each surviving product has at least $p-1-D$ errors, so for $D<p$,
$$
|\Omega_p|\le 2^p\epsilon^{p-1-D}\prod B_i . \tag{E}
$$
The missing one matters. We will apply this with a wave remainder as the exceptional row, using only a real bound on that remainder.

For $y=s+x$, $x\ge0$, each fixed derivative $V^{(i)}(y)$, $0\le i\le l$, has norm at most $C e^{-s_+-x}$, by the wave estimate. The same holds for each coefficient $V_j$, $0\le j\le m$, and for
$$
h^{-m-1}\left(V-\sum_{j=0}^m h^j V_j\right).
$$
The subtraction is rowwise, including the scalar coordinate carrying $f$. After translating the ordered chamber, each threshold derivative acts on just one row at a time. Bound (D) supplies an integrable majorant since
$$
\int_{x_1>\cdots>x_p>0} e^{-\sum_i x_i}\,dx_1\cdots dx_p=1/p!.
$$
Thus the gain from the chamber survives differentiation. No inversion of a generating function occurs.

## 3. Exponentially accurate approximation in a common space

Fix large $p$ and let $T=\epsilon_0 p^{2/3}$, $n_0=\lfloor p/8\rfloor$. For $p\le M$, $hT\le1/16$ by $h\le C M^{-2/3}$ if $\epsilon_0$ is small enough. We claim that all the exact and coefficient rows of the preceding section, including their listed derivatives, have distance at most
$$
C e^{-\rho p} e^{-s_+-x} \tag{F}
$$
from one subspace of dimension $2(n_0+1)+1$ for a fixed $\rho>0$. For coefficient rows alone the assertion holds for every $p$, including $p>M$. No claim about approximation of the divided remainder row is needed.

**Real tail.** Write $E=1+\tau h y$, $Y=Ef$. The [exact wave equation and multiplier](wave-branch.md#4-recovering-a-wave-from-one-positive-tilt) are
$$
Y''=P_hY,\quad
P_h=\frac{y+h y^2-\tau^2 h^2/4}{E^2},\qquad
E g q=(1+(2-\tau)h y+\tau^3 h^3/2)f
$$
with $g$ uniformly bounded above and away from zero by the gamma ratios. For $y\ge T/2$ and $T$ sufficiently large,
$$
P_h(y)\ge\frac{y}{1+h y}-h^2/4\ge T/4 .
$$
At $T/2$ the wave estimate bounds $Y$ by a constant. It tends to zero at infinity. Compare both signs of $Y$ with $C\exp[-\sqrt T(y-T/2)/2]$. At a positive interior maximum of their difference its second derivative would be positive. Thus this is a bound for $|Y|$. For $y\ge T$ it is at most $C\exp(-\sqrt T y/4)$. On this range $P_h$ and its fixed derivatives have at most polynomial growth uniformly, since $E\ge1$. Integrate $Y''=P_hY$ from infinity to bound $Y'$ and differentiate the equation for higher derivatives. For each fixed derivative order the polynomial losses can be absorbed to give
$$
|f^{(i)}(y)|+|q^{(i)}(y)|\le C e^{-c T^{3/2}} e^{-y},\qquad y\ge T.
\tag{G}
$$
The derivative at infinity vanishes by the exact Laguerre expression at fixed parameters. For the coefficient functions the argument applies without a restriction on $T$, using the decaying Airy solution with $P_0=y$ and its fixed derivatives. Their coefficients are bounded on $0\le\tau\le1$.

**Complex disk.** For $|z|\le8T$ we have $|E|\ge1/2$ and $|P_h(z)|\le C T$. The initial data of $Y,Y'$ at zero are uniformly bounded. The analytic solution on this disk agrees with the real wave by uniqueness. Along any radial segment the system for $(Y,Y'/\sqrt T)$ has norm at most $C\sqrt T$, so the solution is bounded by $C\exp(C T^{3/2})$. The same bound on $|z|\le6T$ holds for the required derivatives of $f,q$ by their formulas and Cauchy estimates. The coefficient version again uses the Airy equation with no upper limit on $T$. This complex estimate is only on the unscaled profiles and their coefficients. Dividing a complex estimate by $h^{m+1}$ would lose uniformity when $p$ is small compared with $M$.

**Construction.** Use polynomials of degree at most $n_0$ on $[0,T]$, extended by zero, separately in the two function coordinates. Include the third scalar coordinate exactly. The part with integration variable $t>T$ is covered by (G) with starting point $T/2$ since $s+x+t\ge s_0+t$. If either $x>T$ or $s_+>T$, (G) with $T/2$ covers both whole function coordinates. Take $T>2|s_0|+2$ throughout.

Otherwise $|s+x+t|\le3T$ for $0\le t\le T$. Truncate the Taylor series of each required profile derivative at zero through degree $n_0$. After translation this is still a polynomial in $t$ in the stated space. The ratio of radii is at most $1/2$. By the geometric Taylor tail from Cauchy's bound, the norm error on this interval is at most
$$
C\sqrt T\, e^{C T^{3/2}}\,2^{-n_0}.
$$
Restoring $e^{-s_+-x}$ costs at most $e^{2T}$. Since $T^{3/2}=\epsilon_0^{3/2}p$, choose $\epsilon_0$ small enough that the linear exponent from the disk is less than $p\log(2)/16$. This proves (F) for large $p$. In particular $p-1-D\ge p/2$ for all sufficiently large $p$.

## 4. Transfer to the signed error

Let $a_p$ and $a_{p,j}$ be the auxiliary coefficients in [the original proof, §2](edge-entire.md#2-analytic-estimates-before-changing-parameters), including $2^{-p}$. For $p\ge1$ we get
$$
|\partial_s^l a_{p,j}|+
h^{-m-1}\left|\partial_s^l\left(a_p-\sum_{i=0}^m h^i a_{p,i}\right)\right|
\le C\frac{e^{-\eta_0 p^2}}{p!}e^{-p s_+}
\quad(0\le j\le m). \tag{H}
$$
Only even $p$ are needed in the symplectic case.

First consider $p\le M$. In each differentiated product telescope the exact rows against the row polynomial $\sum h^j V_j$. Each difference term has one divided remainder after taking out $h^{m+1}$. The other rows are exact or truncated and satisfy (F). In the purely polynomial product every term omitted above degree $m$ already contains $h^{m+1}$ and all its rows satisfy (F). Thus (E) yields $e^{-c p^2}$ up to factors $C^p p^{l+1}$ from the choices of rows, expansion terms and derivatives. In detail the telescoping sum has $p$ choices of the exceptional row, a polynomial product has at most $(m+1)^p$ choices of wave coefficients, and differentiation makes at most $p^l$ assignments. Absorb them by decreasing the exponent constant. The finitely many small $p$ use (D) directly. Integration over the ordered chamber gives (H). The same proof gives the coefficient bound alone for arbitrary $p$.

**Beyond the finite rank.** For $p>M$ the exact coefficient vanishes, but the individual expansion coefficients need not vanish. Use their bounds just proved and $h^{-m-1}\le C M^{2(m+1)/3}\le C p^{2(m+1)/3}$. Absorb this polynomial as well. This avoids applying the complex disk estimate past its allowed scale.

**A second way to check the error factor.** If the real wave estimates are available through order $2m+1$, (D) alone gives a remainder of order $C^p p^l h^{2m+2} e^{-p s_+}/p!$ there by the same multilinearity. The exact and coefficient terms separately obey the quadratic estimate without the factor of $h$. The geometric mean gives $h^{m+1}$ times a quadratic estimate. Adding back orders $m+1,\ldots,2m+1$ recovers (H). This check requires more wave orders but no approximation of mixed rows.

**Coefficient extraction.** The count formulas are [equations (7) and (8)](edge-entire.md#4-count-probabilities-and-the-two-symmetry-classes). The $p$th multiplier is $(1-z^2)^{\lfloor p/2\rfloor}(1-z)^{p\bmod2}$ for $\beta=1$, and $(1-z)^{p/2}$ for even $p$ at $\beta=4$. The absolute coefficient of $z^k$ is at most $2^p$ and vanishes unless $p\ge bk$. At $k=0$ use also that $a_0=1$ exactly, so the first possible error is $p=b$. Summing (H) gives (A), reducing $\eta_0$ to absorb $2^p$. It gives the same estimate without $h^{m+1}$ for the individual corrections and for the leading count probabilities after subtracting the empty-count constant. The Gaussian case follows by the [fixed-size limit](edge-entire.md#4-count-probabilities-and-the-two-symmetry-classes), using the next derivative for compactness when needed. This limit preserves the constants. One may take any $0<\delta<\eta b^2$ in (B).

## 5. Why a higher power cannot hold uniformly

Work now at exactly $k=N$ and $s=0$. Let the Laguerre exponent $\alpha=a$ be a nonnegative integer. Scale physical levels by $c_\beta$ to give the weight $y^a e^{-y}$ and put $T_a=c_\beta\mu_a$. The event that every level exceeds its threshold has probability $P_a$. Translation and invariance of the Vandermonde give
$$
P_a=e^{-NT_a}\frac{\mathbb E_0\prod_{i=1}^N(Y_i+T_a)^a}{Z_a/Z_0},
\qquad Z_a/Z_0=\mathbb E_0\prod_i Y_i^a ,
\tag{I}
$$
where $Z_a$ is the partition function in the rescaled variables. In particular $P_0=e^{-NT_0}$.

Put $g_0=\beta/2$. For the elementary symmetric polynomial $e_r$ in the levels, omit variables by superscripts. Integrate the divergence of $Y_i e_{r-1}^{(i)}$ times the density and sum over $i$. The factor $Y_i$ kills the zero boundary, and the density vanishes at a collision. Pair the logarithmic derivatives of the Vandermonde using
$$
Y_i e_{r-1}^{(i)}-Y_j e_{r-1}^{(j)}=(Y_i-Y_j)e_{r-1}^{(i,j)} .
$$
Each monomial of $e_{r-1}$ omits $N-r+1$ indices, and hence $\binom{N-r+1}{2}$ pairs. Thus
$$
r\,\mathbb E_a e_r=(N-r+1)(1+a+g_0(N-r))\mathbb E_a e_{r-1}.
$$
At $r=N$, iteration and then integer shifts give
$$
Z_a/Z_0=\prod_{j=0}^{a-1}\prod_{i=0}^{N-1}(1+j+g_0 i),\qquad
N^{-1}\log(Z_a/Z_0)=a(\log(g_0N)-1)+o(1)
$$
by Stirling for each fixed $a$.

The numerator expectation in (I) is at least $T_a^{aN}$. By the arithmetic-geometric mean it is at most $\mathbb E_0(T_a+\sum Y_i/N)^{aN}$. The sum of levels has gamma law of unit rate and shape $H=N+g_0 N(N-1)$ by scaling the partition function. For $a>0$ its $L^{aN}$ norm is bounded by $H+aN$ by the gamma moment product. Minkowski therefore bounds the numerator by $(T_a+(H+aN)/N)^{aN}$.

In both symmetries $T_0=2\beta N+O(N^{-1})$ and $T_a-T_0=2a+O_a(N^{-1})$ by the half shifts. As $T_a/(g_0N)\to4$, we obtain
$$
a(\log4-1)+o(1)\le \frac1N\log(P_a/P_0)
\le a(\log5-1)+o(1).
\tag{J}
$$
The positive lower slope is the key. A calculation with just $a=0$ bounds the true tail but leaves open cancellation by the approximating series.

**Separating the shapes.** Use $u,v,d$ from the count conventions, with $d=2a+1$ or $a-1$. Set
$$
t=\left((1+v/u)/2\right)^{1/3}.
$$
Then $h=(2/v)^{4/3}t^4/4$ and $\tau=(2t^3-1)/t^6$. Multiplying any allowed approximation $A_a$ by $t^{6R}$ makes it a polynomial of degree at most $4m+6R$ in $t$. Use $D=4m+6R+1$ interpolation nodes $a_i=2i+1$, $1\le i\le D$, and one test shape $a_*=4D+3$. These form $\mathcal A$.

Interpolation expresses $A_{a_*}$ as a linear combination of the $A_{a_i}$ with weights of bounded absolute sum $L_N$ for fixed $m,R$. In fact $t=1-d/(12v^2)+O_d(v^{-4})$, so every ratio of node differences in a Lagrange weight has a finite limit and the denominator-clearing factors tend to one. The bound can be numerically large. By (J) and $2(\log4-1)>\log5-1$, $L_N\max_i P_{a_i}=o(P_{a_*})$. Thus
$$
\max_{a\in\mathcal A}|P_a-A_a|
\ge\frac{P_{a_*}-L_N\max_i P_{a_i}}{1+L_N}.
$$
Now $P_{a_*}\ge\exp(-2\beta N^2+cN)$ eventually for some $c>0$, proving (C). This argument does not require the asymptotic expansion to exist. It exploits the fixed shape degree of the proposed approximation.

## 6. Checks and prior work

Run `python3 -B check_count_tail.py` for the [rational tests](check_count_tail.py). They include 170 Gram inequalities, 48 evaluations of the multilinear expansion and 10 tests where the exceptional row reduces the guaranteed vanishing order by exactly one. Independent ordered monomial and confluent Pfaffians check 72 normalizer ratios and 144 shifted moment bounds for $N\le6$. These tests check algebra, not the uniform estimates.

Run `python3 -B count_tail_test.py` with mpmath for the [interpolation diagnostic](count_tail_test.py). It computes the lower and upper expressions in (I) and the interpolation weights, and verifies interpolation on the original shape basis. If $L_*$ is the lower estimate at $a_*$, $U_i$ the upper estimates at the nodes and $w_i$ the interpolation weights, the reported separation is $\log(L_*/\sum_i |w_i|U_i)$. Positive separation gives a positive finite lower bound in exact arithmetic.

| $\beta$ | $m=R$ | $N$ | $\log_{10} L_N$ | Log separation |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 128 | 7.68 | −752 |
| 1 | 1 | 1,024 | 8.51 | 296 |
| 1 | 5 | 1,024 | 41.21 | −18,479 |
| 1 | 5 | 8,192 | 43.99 | 47,908 |
| 4 | 5 | 1,024 | 43.53 | −414 |
| 4 | 5 | 8,192 | 44.35 | 106,842 |

The 120- and 180-digit runs agreed within $10^{-50}$ across 24 cases. These are diagnostics without interval certification. Negative separation is inconclusive. The estimate can be ineffective at moderate sizes, and the upper bound has no optimized constants.

**Stress test of (F).** The [row experiment](count_row_test.py) compares Taylor polynomials for $f',q$ to separate Laguerre recurrences at $-1,T,2T,3T$, taking $p=M$ and $n=M-2+10^{-40},M,10^{40}M$. The Taylor coefficients come from the scaled ODE with the two initial values evaluated at zero. Run `python3 -B count_row_test.py` with mpmath. The following entries are base-ten logarithms for the near-singular case. The error is the largest absolute discrepancy times $e^y$ at the four test arguments $y$. The tail sample is $e^T\max(|f'(T)|,|q(T)|)$.

| $p$ | $\epsilon_0$ | Log error | Log tail sample |
| ---: | ---: | ---: | ---: |
| 511 | 0.025 | −13.91 | −0.37 |
| 511 | 0.04 | 0.32 | −0.51 |
| 511 | 0.09 | 26.79 | −1.81 |
| 4,095 | 0.025 | −109.50 | −2.24 |
| 4,095 | 0.04 | −0.01 | −5.28 |
| 4,095 | 0.09 | 196.88 | −21.72 |

The 220- and 300-digit log values agree within $10^{-12}$ for all tested cases. Merely requiring $hT\le1/16$ fails as a prescription for choosing $T$. The largest trial satisfies it yet has enormous polynomial error. Taking a smaller multiplier improves the Taylor approximation while leaving a larger tail. These are pointwise diagnostics, with no claimed bound on the full norm or recommended numerical cutoff.

**Precedents.** The volume estimate uses the classical [Gram inequality](https://arxiv.org/pdf/0707.2810#page=2). [Bufetov, §7](https://arxiv.org/pdf/2401.00527#page=13) studies square-exponential moments for Airy counts, including the symplectic process on intervals of fixed length. That length restriction matters for a half-line. [Shen and Serkh](https://arxiv.org/pdf/2104.12958#page=29) discuss exponential eigenvalue decay for the Airy integral operator. [Zhong, Theorem 1.1](https://arxiv.org/pdf/2404.06006#page=3) gives a large deviation principle of speed $k^2$ for the scaled Airy empirical measure on compact intervals for positive integral $\beta$. The quadratic scale itself has a clear precedent. The question here is whether the error after truncation at finite size retains that scale uniformly. For the other direction, compare the smallest-eigenvalue large deviations of [Katzav and Pérez Castillo](https://arxiv.org/abs/1005.5058) and the shifted-index calculations of [Camacho Melo and Pérez Castillo](https://arxiv.org/abs/1510.04752). Equation (C) concerns the difference from a whole class of approximations. It does not follow from a large deviation estimate at one shape alone.

The target expansion is [Bornemann III, Hypotheses I–II and conditional Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15). We make no priority claim. No part of this new audit is Lean-certified. No estimate here transfers automatically to a sample correlation matrix, a nonwhite covariance or a conditional sign-flip distribution.
