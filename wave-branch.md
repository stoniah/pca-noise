# A uniform Laguerre wave expansion from a product of two chi variables

**Candidate hand proof · 30 December 2026**

[Real indices by recurrence](wave-ladder.md) · [Original normalization](wave-symbol.md) · [Real Wishart reference](edge-wave.md) · [Exact tests](check_branch.py) · [Numerical tests](branch_test.py) · [Weighted alternative through the singular endpoint](edge-confluent.md#2-determine-the-amplitude-using-one-extra-power-of-the-variable)

The [two reductions](edge-contour.md) of real Wishart corrections share a normalization at zero Laplace parameter. Taking the full transform at zero gives the wrong answer for either parity. We separate out the second solution explicitly. Its relative exponential factor changes on the scale $t\asymp h$. The first solution has a positive integral representation even at **negative** $t$. This permits a stable scalar comparison through zero.

The argument gives another way to establish the wave estimate itself. Its constants survive an arbitrarily large dimension ratio. This addresses the polynomial case of [Bornemann I, Remark 10.5](https://arxiv.org/pdf/2403.07628#page=58) and the uniformity issue in [II, Remark B.1](https://arxiv.org/pdf/2503.12644#page=20). The scope matters. The smaller dimension is integral here. Part I also considers Whittaker functions with both indices continued.

**Independent check.** The [displaced-circle proof](wave-saddle.md) bypasses the chi transform, the negative-tilt stability estimate and the spatial amplitude match. It tests the uniform wave estimate and the two constant symbols. Its local average makes no claim about the full finite transform at zero.

## 1. Statement

Let $N\ge2$ be integral, $n\ge N$ real, $d=n-N$, $\ell=n+N-1$, $\kappa=d^2-1$. Use
$$
\begin{gathered}
u=\sqrt{n-1/2},\quad v=\sqrt{N-1/2},\quad
\mu=(u+v)^2,\quad \sigma=(u+v)(1/u+1/v)^{1/3},\\
h=(1/u+1/v)^{4/3}/4,\quad \tau=4uv/\mu,\quad
B=\frac{4\Gamma((N+1)/2)\Gamma((n+1)/2)}{\Gamma(N/2)\Gamma(n/2)},
\qquad g=\frac{B}{2uv}.
\end{gathered}
$$
In this note $B$ is a scalar. With $X=\mu+\sigma x>0$, set
$$
\begin{aligned}
V(X)&=(-1)^{N-1}2^{(1-d)/2}\frac{\Gamma((N+1)/2)}{\Gamma(n/2)}
 X^{(d-1)/2} e^{-X/2} L_{N-1}^{d}(X),\\
f(x)&=\sigma V(X),\qquad q(x)=\frac{\ell-\kappa/X}{B} f(x).
\end{aligned}
$$

**Claim.** For any fixed $m,k\ge0$ and real $s_0$, as $N\to\infty$,
$$
\partial_x^k
\left[
\begin{pmatrix}f(x)\\q(x)\end{pmatrix}
-\sum_{j=0}^m h^j
 \begin{pmatrix}p_j(\partial_x)\\b_j(\partial_x)\end{pmatrix}\operatorname{Ai}(x)
\right]=O_{m,k,s_0}(h^{m+1}e^{-x}),
\qquad x\ge s_0,\quad N\le n<\infty .
\tag{1}
$$
The polynomials $p_j(z), b_j(z)$ have coefficients in $\mathbb Q[\tau]$. Writing $p=\sum h^jp_j$, $b=\sum h^jb_j$, we get
$$
p_0=b_0=1,\qquad p(0)=b(0)=1,\qquad
p(z)b(-z)+b(z)p(-z)=2 .
\tag{2}
$$
These are exactly the [two normalizations](wave-symbol.md#1-what-must-be-proved). The proof uses the elementary Laguerre equation and Airy properties. It does not assume the previous wave asymptotics, the skew inverse or any random matrix limit.

For the ordinary signed orthonormal Laguerre wave $\phi(X)=(-1)^{N-1}\sqrt{\Gamma(N)/\Gamma(n)}X^{d/2}e^{-X/2} L_{N-1}^{d}(X)$,
$$
\frac{\phi(X)}{\sqrt{\tau h}}=\sqrt{\frac{1+\tau h x}{g}}\, f(x).
\tag{3}
$$
Indeed $V=\sqrt{B/2}\,\phi/\sqrt X$ by duplication, $\sigma/\mu=\tau h$ and $2uv=\sigma/(2h)$. The differentiated expansion with the same error follows below. All estimates use $h\asymp N^{-2/3}$ independently of $n$.

## 2. Exact separation, including the endpoint defect

Write $\rho=2t/\sigma=\tau\sqrt h\,t$, $R=1-\rho^2$, and use $|\rho|<1$. For independent chi variables with real degrees of freedom $n,N$, let
$$
M(\rho)=\mathbb E\exp(\rho\chi_n\chi_N),\quad
H(\rho)=e^{-\mu\rho/2}(1+\rho)^{\ell/2},\quad
\begin{pmatrix}U(t)\\Z(t)\end{pmatrix}=H(\rho)
\begin{pmatrix}M(\rho)\\ (2R M'(\rho)-\ell\rho M(\rho))/B\end{pmatrix}.
$$
The moment generating function exists by $2ab\le a^2+b^2$. Both components equal one at zero. Put $\varepsilon=(-1)^{N-1}$ and
$$
D(t)=\exp(-\mu\rho+\ell\operatorname{arctanh}\rho).
$$
Then the **full first transform** is
$$
\mathcal U(t)=\int_{-\mu/\sigma}^\infty e^{tx} f(x)\,dx
 =U(t)+\varepsilon D(t)U(-t).
\tag{4}
$$
In particular $\mathcal U(0)=1+\varepsilon$.

To check (4), set $l=N-1$, $\eta=(d+1)/2$. Integrate the [Laguerre generating function](https://dlmf.nist.gov/18.12.E13) at small series parameter, reverse its sign and scale it by $1-\rho$. The resulting coefficient is
$$
 e^{\mu\rho/2}(1-\rho)^{\ell/2}\mathcal U(t)
 =\frac{2\Gamma((N+1)/2)\Gamma(\eta)}{\Gamma(n/2)}
 [z^l]\big((1-\rho z)^2-z^2\big)^{-\eta}.
$$
In the extracted polynomial the term at $i=l-2k$ before the prefactor is $(\eta)_k(2\eta+2k)_i/(k!\,i!)$ in rising factorials. The ratio from $i$ to $i+2$ is $(N-1-i)(n-1-i)/[(i+1)(i+2)]$. The lowest coefficient including the prefactor is $2$ for odd $N$ and $B$ for even $N$.

On the other side the product moments have ratio $(n+i)(N+i)$ from order $i$ to $i+2$. Thus the even and odd parts of $M$ are
$$
{}_2F_1(n/2,N/2;1/2;\rho^2),\qquad
(B/2)\rho\,{}_2F_1((n+1)/2,(N+1)/2;3/2;\rho^2).
$$
Apply [Euler's transformation](https://dlmf.nist.gov/15.8.E1) to the parity selected by $M(\rho)+\varepsilon M(-\rho)$. Multiplication by $R^{\ell/2}$ leaves exactly the terminating polynomial above. This proves (4).

Define $\mathcal Z$ by applying
$$
Y\longmapsto B^{-1}e^{-\mu\rho/2}
 (2R\partial_\rho-\ell)(e^{\mu\rho/2}Y)
$$
to $\mathcal U$. Then $\mathcal Z=Z(t)-\varepsilon D(t)Z(-t)$. For $d>1$ it equals the integral of $e^{tx}q(x)$. In fact
$$
4(XV)''=(X-2\ell+\kappa/X)V
$$
by the Laguerre equation, and two integrations by parts give this identity. At $d=1$, $B=\ell$, $q=f$ and $(XV)'(0)=V(0)=\varepsilon N$. The differential definition therefore gives $\mathcal Z=\mathcal U-2\varepsilon e^{-\mu\rho/2}$. For $0\le d<1$ the ordinary integral of the second profile diverges at the lower endpoint. We will use only (4) to fix the spatial amplitude.

## 3. Scalar stability at negative tilt

The moment ratio gives $R M''-(n+N+1)\rho M'-nN M=0$. For $G=2R M'-\ell\rho M$ this yields $2R G'=\ell\rho G+(\ell^2-\kappa R)M$. Therefore, differentiating now in $t$,
$$
2hR\frac{d}{dt}\begin{pmatrix}U\\gZ\end{pmatrix}=
\begin{pmatrix} A&1\\ L&A\end{pmatrix}\begin{pmatrix}U\\gZ\end{pmatrix},
\quad A=-1+2\tau h t^2,\quad
L=1+4(1-\tau)h t^2+\tau^2 h^3 R.
\tag{5}
$$
Here $L=(\ell^2-\kappa R)/(2uv)^2$. In particular $r=g Z/U$ solves
$$
2hR r'=L-r^2 .
\tag{6}
$$

Fix $T>0$. On $[-T-1,0]$, positivity of the tilted expectation and monotonicity of $M'/M$ give
$$
0< r=\frac{2R M'/M-\ell\rho}{2uv}
\le g+(2-\tau)\sqrt h\,|t| .
$$
Indeed $(\log M)''$ is a tilted variance. Also $g=\mathbb E(\chi_n\chi_N)/(uv)\le\sqrt{nN}/(uv)$ stays bounded. On $[0,T]$ positivity follows by (6) at any potential first zero. No estimate at negative tilt of the full signed transform is needed.

Solve (6) formally by $r_0=1$ and
$$
2r_j=[h^j]L-\sum_{i=1}^{j-1}r_i r_{j-i}
 -2r_{j-1}'+2\tau^2t^2 r_{j-2}',
\tag{7}
$$
taking negative indices as zero. Each coefficient is polynomial in $t,\tau$. For $P=\sum_{j=0}^m h^j r_j$, the equation for $r-P$ has coefficient $-(r+P)/(2hR)\le-c/h$ and additive error $O_{m,T}(h^m)$ on $[-T-1,T]$. Here $P\ge1/2$ for small $h$. Integrating from $-T-1$ gives
$$
\sup_{[-T,T]} |r-P| \le C_{m,T}(e^{-c/h}+h^{m+1}).
$$
The estimate at zero supplies the full expansion of $g=r(0)$. A monomial $h^jt^k$ in (7) always satisfies $j+k\equiv0\bmod3$. Thus $g=1+(4-4\tau+\tau^2/2)h^3+O(h^6)$, and only powers of $h^3$ occur.

Use one additional order of (7) in $(\log U)'=(A+r)/(2hR)$. The leading term is $t^2$. Integration from zero and ordinary exponentiation give, to each order and uniformly for $|t|\le T$,
$$
(U,Z)=e^{t^3/3}\big(p(-t),b(-t)\big)
\quad\text{as asymptotic series}.
\tag{8}
$$
This defines the polynomials of (1). For $Z$ use $Z=rU/g$. The formal system (5) holds by construction. The two constant symbols in (2) follow at once, and $U(t)Z(-t)+Z(t)U(-t)=2$ follows by differentiating with (5), both exactly and formally.

**The transition near zero.** We have
$$
\log D(t)=-t/h+\tau(2-\tau)t^3/3+O_T(h t^5)
$$
for $0\le t\le T$, by the series of the inverse hyperbolic tangent. Inserting both signs of (8) in (4) and its companion thus gives errors $O_{m,T}(h^{m+1})$ even at zero, retaining the exact $D$. At $t=ha$ for bounded $a\ge0$,
$$
(\mathcal U,\mathcal Z)=(1,1)+\varepsilon e^{-a}(1,-1)+O(h^3).
\tag{9}
$$
For example, writing $g_3=4-4\tau+\tau^2/2$,
$$
\begin{aligned}
U(ha)&=1+h^3[a^3/3+(\tau-1)a^2+g_3 a/2]+O(h^6),\\
Z(ha)&=1+h^3[a^3/3+(1-\tau)a^2+(\tau^2-g_3)a/2]+O(h^6).
\end{aligned}
$$
These follow by substitution in (5) with variable $a$ and initial values one. The rescaled system has bounded coefficients with expansions in $h^3$, so the residual gives the stated error by integration on bounded intervals. At any fixed positive $t$, the reflected term in (4) is smaller than every power of $h$.

## 4. Recovering a wave from one positive tilt

A transform expansion on a bounded real interval need not admit termwise inversion. We use it only to determine a scalar. The decaying solution of a second-order equation supplies the shape.

**Formal construction.** Write $E=1+\tau h x$ and $Y=E f$. The exact Laguerre equation and multiplier read
$$
Y''=P_h Y,\quad
P_h(x)=\frac{x+h x^2-\tau^2 h^2/4}{E^2},
\qquad E g q=[1+(2-\tau)h x+\tau^3h^3/2] f .
\tag{10}
$$
The formal profiles of (1) satisfy the same equations. Indeed on Airy derivatives the bilateral transform sends $\partial_x$ to $-t$, multiplication by $x$ to $\partial_t$, and $\operatorname{Ai}$ to $e^{t^3/3}$ for $t>0$. This follows by moving the [Airy contour](https://dlmf.nist.gov/9.5.E4) to real part $t$ and using Fourier inversion at frequency zero. The transform is injective on finite linear combinations of Airy derivatives. This space is stable under multiplication by $x$ since $x\operatorname{Ai}^{(k)}=\operatorname{Ai}^{(k+2)}-k\operatorname{Ai}^{(k-1)}$ for $k\ge1$ and $x\operatorname{Ai}=\operatorname{Ai}''$.

In (5) the first row rearranges to
$$
gZ=(1-2\tau h t^2)U+2hR U' .
$$
The two rows give
$$
(1+\tau h\partial_t)(gZ)
=(1+(2-\tau)h\partial_t+\tau^3h^3/2)U
$$
by $2R+\tau A=2-\tau$. Thus the formal profiles satisfy $gq=(1+2h x)f-2\tau h(Ef)''$ and the multiplier in (10). Eliminate $gq$ and cancel $2\tau h$ as a formal factor to recover (10). This requires no division of a remainder by small $\tau$.

**The right half-line.** Let $f^{[m]}$ be the first formal profile truncated after $h^m$ and $Y_m=E f^{[m]}$. Put $x_0=16$. Since $Y_m(x_0)\to\operatorname{Ai}(x_0)>0$ uniformly, set $C=Y(x_0)/Y_m(x_0)$ without any assumption on its size. For small $h$,
$$
P_h(x)\ \ge\ \frac{x}{1+h x}-h^2/4\ \ge\ 8,\qquad x\ge x_0 .
$$
The residual $Y_m''-P_hY_m$ and its fixed derivatives are $O_m(h^{m+1}e^{-2x})$ there. After multiplication by $E^2$ this follows from polynomial cancellation through order $m$ and Airy decay. Derivatives of $1/E^2$ are bounded there.

The real error $w=Y-CY_m$ vanishes at $x_0$ and tends to zero at infinity. Since $(P_h-\partial_x^2)e^{-2x}\ge4e^{-2x}$, comparison at a possible positive maximum of either signed error minus a suitable multiple of $e^{-2x}$ gives
$$
|w(x)|\le C_m |C| h^{m+1} e^{-2x}.
$$
The equation gives the same estimate up to polynomial factors for $w''$, then for $w'$ by integration from infinity, then for every fixed derivative by induction. The derivatives vanish at infinity for each individual Laguerre wave. The coefficients $P_h$ and their derivatives have uniform polynomial bounds there.

**Propagation to the left.** On $-1/(2h)\le x\le x_0$, $E\ge1/2$. The same cleared residual and the polynomial bounds on Airy derivatives at negative arguments give
$$
|w''-P_h w|\le C_m |C|h^{m+1}(1+|x|)^{D_m}.
$$
First use bounded coefficients on $[-1,x_0]$. On the rest $-P_h\ge |x|/2$ and $|P_h'|\le C_*$ uniformly, since $|hx|\le1/2$. For the energy $e=(w'^2-P_hw^2)^{1/2}$ the cross terms cancel, giving
$$
|e'|\le C_* e/|x|+|w''-P_hw|.
$$
One may regularize with a positive constant under the square root and pass to zero. Integration costs only another fixed polynomial in $1+|x|$. Thus the error in $f-C f^{[m]}$ is $O_m(|C| h^{m+1}(1+|x|)^{D'_m})$ throughout this interval, with the same order on each fixed compact interval for all fixed derivatives by the equation.

**The discarded tail.** Fix $t_*=1/2$. The part $x<-1/(2h)$ in (4) must be controlled independently of $C$, even if $n$ grows faster than any power of $N$. Orthogonality gives $\int_0^\infty X V^2\,dX=B/2$. On the discarded part with $X\ge\mu/2$, Cauchy–Schwarz bounds the absolute tilted integral by
$$
\sqrt{B/2}\left(\frac{2\sigma}{\mu}
 \int_{-\infty}^{-1/(2h)} e^{2t_* x}\,dx\right)^{1/2}
 \le C_* h^{-1/4} e^{-t_*/(2h)},
$$
because $B\sigma/\mu=O(h^{-1/2})$. A bound polynomial in $n$ alone would be insufficient on this part.

For $0<X<\mu/2$ the tilt is at most $e^{-t_*/(2\tau h)}$ and $1/(\tau h)\ge c\sqrt n$ by the formulas in Section 1. Here a polynomial loss in $n$ suffices. From $e^{-n^2}$ to $\mu/2$ use Cauchy–Schwarz with $\int dX/X=O(n^2)$ and $B=O(n)$. Below $e^{-n^2}$ use $|V(X)|\le e^{O(n\log n)} X^{-1/2}$ from the finite Laguerre sum and the gamma factors. The integral of this bound is negligible. This handles square shape too. The formal profiles cost only polynomial growth in $|x|$ on the negative axis. All these tilted tails are $O_L(h^L)$ for every fixed $L$.

**Amplitude.** Integrating the relative estimates and adding the tail gives
$$
\mathcal U(t_*)= C \left[e^{t_*^3/3}\sum_{j=0}^m h^j p_j(-t_*)\right]
 +O_m((1+|C|)h^{m+1}).
$$
By (4) and (8) the same equality holds with $C$ replaced by one. The bracket is bounded away from zero. Subtract and absorb the small multiple of $|C-1|$ to get $C=1+O_m(h^{m+1})$. This proves (1) for $f$. In (10) the multiplier for $q$ and in (3) the multiplier for $\phi/\sqrt{\tau h}$, together with fixed derivatives, cost at most a polynomial in $1+|x|$ on $x\ge s_0$. Their Taylor remainders against the formal profiles have the same polynomial allowance times $h^{m+1}$, by $E\ge1/2$, the expansion of $g$ and Taylor's formula. The extra decay $e^{-2x}$ absorbs these losses. This proves both asserted differentiated expansions. Integrating the first one gives the corresponding primitive expansion, with no undifferentiated Airy term in the positive-order wave coefficients by (2).

## 5. Specialization to Hermite coefficients

The uniform estimate justifies the order of limits proposed in [Part II, Remark B.1](https://arxiv.org/pdf/2503.12644#page=20). First send $n\to\infty$ at fixed sufficiently large $N$. Put $l=N-1$, $w=2v+v^{-1/3}x$ and denote by $\mathrm{He}_l$ the probabilists' Hermite polynomial. Then
$$
h\to h_H=\frac{1}{4v^{4/3}},\qquad \tau\to0,\qquad
g\to g_H=\frac{\sqrt2\,\Gamma((N+1)/2)}{v\,\Gamma(N/2)} .
$$
In these limits
$$
\frac{\phi(X)}{\sqrt{\tau h}}\longrightarrow
A_H(x)=\frac{v^{1/6}}{(2\pi)^{1/4}}
 e^{-w^2/4}\frac{\mathrm{He}_l(w)}{\sqrt{l!}},
\qquad f(x)\longrightarrow \sqrt{g_H}\,A_H(x).
$$
Indeed $(X-n)/\sqrt n\to w$ locally uniformly. Insert $-z/\sqrt n$ in the Laguerre generating function with parameter $n-N$. It tends to $\exp(wz-z^2/2)$ on bounded disks. This gives the limit of $(-1)^l n^{-l/2} L_l^{n-N}(X)$ by coefficient extraction. Stirling's formula gives $n^{1/4}X^{(n-1)/2} e^{-X/2}/\sqrt{\Gamma(n)}\to (2\pi)^{-1/4}e^{-w^2/4}$, and $n^{1/4}\sqrt{\tau h}\to v^{-1/6}$. The second limit follows from (3). These computations also hold with fixed derivatives by local analytic convergence.

In the usual Hermite coordinate $w/\sqrt2$ the Jacobian is $v^{-1/3}/\sqrt2$. Using [the normalization (2.11)–(2.14)](https://arxiv.org/pdf/2503.12644#page=7), $\sqrt{g_H}\,A_H$ is precisely that Jacobian times the Hermite $\psi^\sharp_l$. Pass to the limit pointwise in (1). Its error bound is independent of $n$ and holds for every $x\ge s_0$, hence survives on that whole interval. Now send $N\to\infty$. The polynomials at $\tau=0$ give the Hermite wave expansion to all orders. Integration to infinity gives the primitive expansion as well. This establishes the specialization of both pairs of polynomials in Remark B.1 by uniqueness. For uniqueness after reduction to $\operatorname{Ai},\operatorname{Ai}'$, a polynomial relation on an interval extends to the real line, and evaluation at the infinitely many simple Airy zeros forces the coefficient of $\operatorname{Ai}'$ to vanish.

## 6. Checks and limits of the claim

Run `python3 -B check_branch.py` with standard Python and `python3 -B branch_test.py` with NumPy, SciPy and mpmath.

* [Exact arithmetic](check_branch.py) integrates Laguerre monomials directly for 120 pairs of dimensions. It compares with product moments including eight coefficients beyond the polynomial degree after clearing the power factor. For $d>1$ it integrates the second profile too. All 20 tests at $d=1$ fail without the endpoint adjustment and pass with it. For $d=0$ the leading nonintegrable term is present in every case.
* At 13 rational values of $\tau$ including zero as a polynomial check, (7) agrees with the [independent spatial recursion](check_exterior.py) for both profiles through order 12. The expansion of $r(0)$ agrees with the [Bernoulli polynomial log gamma formula](https://dlmf.nist.gov/5.11.E8) through order 18. These are finite checks.
* [Transform tests](branch_test.py) use the positive hypergeometric function $\,{}_2F_1(n,N;(\ell+2)/2;(1+\rho)/2)$ divided by its value at $\rho=0$. It satisfies the equation for $M$ and has the same initial derivative by [Gauss's second summation](https://dlmf.nist.gov/15.4.E28). The shifted degrees give $2M'/B$. In 24 cases the two-branch expressions agreed within $10^{-45}$ with [direct coefficient extraction](exterior_test.py), including its differential definition of the second coordinate. At $n=N=64$, $t=h$, retaining only (8) through order five gave maximum coordinate error $0.36787$. Including the reflected branch reduced it to $1.39\cdot10^{-12}$. At $t=1/2$ the two-branch error was $2.07\cdot10^{-10}$.
* [Spatial tests](branch_test.py) evaluate the three-term recurrence and its derivative identity at $x=-3,0,2,8$ with 100 and 150 decimal digits. The table gives the maximum of $e^x|\text{error}|/h^6$ over these points and $f,f',q$, with the shape parameter in the expansion rounded to 38 significant digits. Each entry gives the errors after orders five and six with the **same denominator**.

| $N$ | $n=N$ | $n=N^3+1/2$ | $n=10^{20}N$ |
|---:|---:|---:|---:|
| 32 | 85.44 / 16.97 | 1270.81 / 254.11 | 2160.21 / 405.42 |
| 63 | 78.34 / 9.87 | 1755.92 / 215.08 | 2294.05 / 271.58 |
| 128 | 74.30 / 5.83 | 2097.16 / 156.61 | 2390.20 / 175.42 |
| 256 | 72.03 / 3.56 | 2297.90 / 106.85 | 2452.59 / 113.04 |

The normalized errors at large ratios exceed an early trial cutoff of 1000. No such numerical constant follows from the proof. The two precisions agree within $10^{-40}$ for these maxima. At $n=10^{20}N$ all 16 comparisons of $f$ with the Hermite limit, evaluated in the physicists' convention, had absolute error below $10^{-8}$. There is no interval certification or formal verification.

**Attribution.** [Bornemann I, Corollary 10.3](https://arxiv.org/pdf/2403.07628#page=57) and [II, Theorem B.2](https://arxiv.org/pdf/2503.12644#page=19) already give the expansions with $\tau$ bounded below. In particular (B.7) already implies the first symbol normalization, since the correction to the primitive is a polynomial combination of Airy derivatives. The coefficients here coincide in that range by uniqueness along sequences of fixed limiting shape. The uniform extension concerns the remainder as $\tau$ tends to zero. Compare [Dunster, Gil and Segura](https://arxiv.org/pdf/1705.01190#page=3) and [the more recent Whittaker analysis, (1.23)–(1.25)](https://arxiv.org/pdf/2608.15374#page=4). The latter excludes coalescence of its turning points, with $\mu_{\rm Whittaker}/\kappa_{\rm Whittaker}=d/\ell\to1$ here in the extreme rectangular regime. [El Karoui](https://arxiv.org/abs/math/0309355) treated the largest-root limit at diverging ratios. The hypergeometric reduction has classical ingredients, including [Whittaker transforms](https://dlmf.nist.gov/13.23.E1) and Euler's identity. Riccati comparisons for special-function ratios are standard, see [Segura](https://arxiv.org/abs/2408.05573). No priority claim.

This calculation supplies a wave estimate. The finite skew inverse, determinant expansion, count transform and transfer to normalized PCA each require their own proofs. In particular the uniformity in (1) does not by itself extend all the results in [the reference-law argument](edge-wave.md) to unbounded aspect ratios. The [subsequent count calculation](edge-entire.md) treats the probability estimates for fixed lower endpoints and checks the continued wave parameters needed for the symplectic case.
