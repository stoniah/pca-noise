# Fixing the Airy amplitude by shifting both Whittaker indices

**Candidate hand proof under review · 31 December 2026**

[Polynomial saddle calculation](wave-saddle.md) · [Chi product](wave-branch.md) · [Two symbols](wave-symbol.md) · [Exact tests](check_ladder.py) · [Numerical test](ladder_test.py)

[Bornemann I, Remark 10.5](https://arxiv.org/pdf/2403.07628#page=58) asks whether the differentiated expansion (10.28) holds uniformly down to arbitrarily small positive shape parameter. Here is a proposed proof allowing **both indices to be real**. It uses just the leading bounded-ratio wave as a boundary value at infinity. It also checks the two scalar normalizations used in the [exterior calculation](edge-exterior.md).

The difficulty is that the differential equation allows an unknown amplitude at each order. We test the wave on a fixed compact interval, killing the first several derivatives of the Airy function. Shifting both indices by two changes this test by only $O(N^{-1})$. On the approximate solution the change is much smaller. That extra factor on the error makes the amplitude comparison summable **without losing an order**.

## 1. Statement and conventions

Write the indices of [I, (10.22)](https://arxiv.org/pdf/2403.07628#page=55) as $N-1,n-1$. Order them by symmetry so $n\ge N$ and let $N\to\infty$ over the reals. Put
$$
\begin{gathered}
d=n-N,\quad \ell=n+N-1,\quad \kappa=d^2-1,\qquad
u=\sqrt{n-1/2},\quad v=\sqrt{N-1/2},\\
\mu=(u+v)^2,\quad \delta=(1/u+1/v)^{2/3},\quad
\sigma=(u+v)\sqrt\delta,\quad P=uv/\mu,\quad \tau=4P,\quad h=\delta^2/4,\\
X=\mu+\sigma x,\qquad E=X/\mu=1+\tau h x,\qquad
B=\frac{4\Gamma((n+1)/2)\Gamma((N+1)/2)}{\Gamma(n/2)\Gamma(N/2)},\quad
g=B/(2uv).
\end{gathered}
$$
In particular $\mu=1/(P^2\delta^3)$, $\sigma=1/(P\delta)$, $uv=1/(P\delta^3)$ and $\delta\asymp N^{-1/3}$ uniformly. For $X>0$ define
$$
\begin{gathered}
\phi(X)=\frac{W_{\ell/2,d/2}(X)}{\sqrt{X\Gamma(n)\Gamma(N)}},\quad
V=\sqrt{B/(2X)}\,\phi,\qquad Q=\frac{\ell-\kappa/X}{B} V,\\
f(x)=\sigma V(X),\qquad q(x)=\sigma Q(X),\qquad
\frac{\phi(X)}{\sqrt{\tau h}}=\sqrt{E/g}\, f(x).
\end{gathered}
\tag{1}
$$
For integral $N$ this is the signed Laguerre convention of [the polynomial proof](wave-branch.md#1-statement) by [the Tricomi representation](https://dlmf.nist.gov/13.14.E3) and duplication. Swapping the two indices leaves all functions unchanged by [Whittaker symmetry](https://dlmf.nist.gov/13.14.E31).

**Claim.** For fixed nonnegative integers $m,k$ and fixed real $s_0$, uniformly for $x\ge s_0$ and $0<\tau\le1$,
$$
\partial_x^k\left[
\begin{pmatrix}f(x)\\q(x)\end{pmatrix}-\sum_{j=0}^m h^j
 \begin{pmatrix}p_j(\partial_x)\\b_j(\partial_x)\end{pmatrix}\operatorname{Ai}(x)
\right]=O_{m,k,s_0}(h^{m+1}e^{-x}).
\tag{2}
$$
Here $p_0=b_0=1$, and $p_j,b_j\in\mathbb Q[\tau,z]$ have degrees at most $j$ in $\tau$ and $5j$ in $z$. For $p=\sum h^j p_j$, $b=\sum h^j b_j$ as formal series,
$$
p(0)=b(0)=1,\qquad p(z)b(-z)+b(z)p(-z)=2.
\tag{3}
$$
The argument of $p,b$ in (3) is the derivative variable. The constants are coefficients of the **undifferentiated Airy function in a constant-coefficient derivative expansion**. They are not values at the edge or integrals of the exact wave over the entire physical domain.

Multiplying by $\sqrt{E/g}$ gives (10.28) and its differentiated versions with the same uniformity. Indeed the scalar expansion below and Taylor expansion of $\sqrt E$ cost only polynomial factors in $x$ against the stronger decay in Section 2. Reduce the Airy derivatives by $\operatorname{Ai}''=x\operatorname{Ai}$. At any fixed $\tau>0$ the coefficients agree by uniqueness with [I, Corollary 10.3](https://arxiv.org/pdf/2403.07628#page=57), taking $u/v$ fixed. The two polynomial multipliers of $\operatorname{Ai},\operatorname{Ai}'$ are unique as well, for example by the infinitely many simple negative Airy zeros.

## 2. An estimate relative to an unknown amplitude

By the [Whittaker equation](https://dlmf.nist.gov/13.14.E1),
$$
4(XV)''=(X-2\ell+\kappa/X)V,\qquad
(Ef)''=H Ef,\qquad H=\frac{x+h x^2-\tau^2 h^2/4}{E^2}.
\tag{4}
$$
Derivatives in the first equation are physical, in the second scaled. Choose $F_0=\operatorname{Ai}$, $F_{-1}=0$ and for $j>0$ solve
$$
(\partial_x^2-x)F_j=
 (x^2-2\tau x\partial_x^2-2\tau\partial_x)F_{j-1}
 -\tau^2(x^2\partial_x^2+2x\partial_x+1/4)F_{j-2}.
$$
On $F_j=p_j(\partial_x)\operatorname{Ai}$, multiplication by $x$ acts on symbols by $z^2-\partial_z$ and $\partial_x^2-x$ acts by $\partial_z$. Integrate in $z$ with **chosen** constant zero at positive order. The degree bounds follow by induction. This defines a comparison function $A_m=\sum_{j=0}^m h^j F_j$ without assuming any amplitude information.

Set $C_N=f(16)/A_m(16)$, suppressing $d,m$. The denominator tends uniformly to the positive $\operatorname{Ai}(16)$. For every fixed $k$,
$$
\left|\partial_x^k(f-C_N A_m)\right|
 \le C_{m,k,s_0}|C_N|h^{m+1}(1+|x|)^M e^{-2x},\qquad x\ge s_0,
\tag{5}
$$
for some fixed $M$. To see this, $w=E(f-C_N A_m)$ vanishes at 16 and tends to zero at infinity by [the decay of the Whittaker function](https://dlmf.nist.gov/13.14.E21) for each fixed pair of indices. The recurrence cancels every coefficient through $h^m$ in $E(\partial_x^2-H)(EA_m)$. What remains is bounded by $C h^{m+1}e^{-2x}$ with any fixed derivatives by Airy decay. We have $E\ge1/2$ for small $h$. On $x\ge16$,
$$
H\ge x/(1+hx)-h^2/4\ge8.
$$
Compare both signs of $w$ with a multiple of $|C_N|h^{m+1}e^{-2x}$ using $H-\partial_x^2$. A positive maximum of the difference would contradict the differential inequality. Then $w''=Hw+(\partial_x^2-H)w$ is bounded with an extra polynomial factor, uniformly since $H$ and its derivatives have polynomial bounds. Integrate from infinity for $w'$ (its limit exists and must vanish), then differentiate the equation. Propagate the two initial values at 16 to any fixed smaller endpoint by the bounded first-order system. Division by $E$ proves (5). This adapts the [spatial comparison](wave-branch.md#4-recovering-a-wave-from-one-positive-tilt) while leaving $C_N$ completely free.

## 3. An exact identity for a compact test

Use $+$ for the simultaneous increment $(n,N)\mapsto(n+1,N+1)$, always at fixed physical $X$. Since $B B_+=4nN$, the [raising](https://dlmf.nist.gov/13.15.E26) and [lowering](https://dlmf.nist.gov/13.15.E23) formulas with one derivative give
$$
B V_+=(X-\ell)V-2(XV)',\qquad
B_+V=(X-\ell-2)V_++2(XV_+)'.
$$
Indeed $XV$ is proportional to $W_{\ell/2,d/2}$ and the ratio of proportionality constants at successive indices is $2/B$. Subtract the second equation from the shifted first. This gives the differential relation of [Bornemann II, (2.16)](https://arxiv.org/pdf/2503.12644#page=7) in the polynomial case and works here for real indices too,
$$
V_{++}=V-\frac4{B_+}(XV_+)'
      =V-\frac1{nN}\partial_X\left[X\big((X-\ell)V-2(XV)'\big)\right].
\tag{6}
$$

Fix $L=2m+4$, $K=5m+3L+10$. Choose a real $\eta\in C_c^\infty((17,19))$ with
$$
\int\eta\operatorname{Ai}=1,\qquad
\int\eta\operatorname{Ai}^{(j)}=0\quad(1\le j\le K).
\tag{7}
$$
The finite Gram matrix against a nonnegative smooth bump positive on an interval is invertible. A constant linear relation there holds on the whole line by analyticity. Integrating against $e^{tx}$, $t>0$, gives the same polynomial in $-t$ times the Airy transform $e^{t^3/3}$, forcing all coefficients to vanish. The size of this fixed test may depend strongly on $m$.

Put $a_N=\int\eta f$. By (5) and (7), $a_N=C_N(1+O(h^{m+1}))$. Let $y=(X-\mu_{++})/\sigma_{++}=\lambda x+\nu$, $\lambda=\sigma/\sigma_{++}$. Since $f(x)\,dx=V(X)\,dX$, two integrations by parts in (6) yield exactly
$$
\begin{aligned}
a_{N+2}-a_N&=\int f(x)\,\mathcal K_N\eta(x)\,dx,\\
\mathcal K_N\eta(x)&=\eta(y)-\eta(x)+A(x)\eta'(y)+D(x)\eta''(y),\\
A(x)&=\frac{X(X-\ell+2)}{nN\sigma_{++}},\qquad
D(x)=\frac{2X^2}{nN\sigma_{++}^2}.
\end{aligned}
\tag{8}
$$
In particular the $+2$ comes from differentiating $X\eta'(y)$. There are no terms at $X=0$, even for nonintegral indices with a singular left endpoint.

## 4. Two cancellations and a summable bound

**On the error.** On the diagonal path $(n+t,N+t)$, differentiation of the parameters gives
$$
\dot\mu=1/P,\quad
\frac{d}{dt}\log \sigma=(P-1/6)\delta^3,\quad
\frac{d}{dt}\log P=(1/2-2P)\delta^3,\quad
\frac{d}{dt}\log \delta=(P-1/3)\delta^3 .
$$
Here $P,\delta$ on the right are evaluated along the path. These rates for the logarithms are uniformly $O(\delta^3)$ over $0\le t\le2$. Thus $\lambda=1-2(P-1/6)\delta^3+O(\delta^6)$ and $(\mu_{++}-\mu)/\sigma_{++}=2\delta+O(\delta^4)$, with no error growing like $1/P$. In particular the supports of all tests in (8) lie in $[16,20]$ for large $N$. With $T=nN/(uv)^2=(1+1/(2u^2))(1+1/(2v^2))=1+O(\delta^3)$, exact substitution gives
$$
 A=2\delta\lambda E(1+\delta^2 x/2+P\delta^3)/T,\qquad
 D=2\delta^2\lambda^2 E^2/T .
$$
On this compact interval $y-x=-2\delta+O(\delta^3)$, $A=2\delta+O(\delta^3)$, $D=2\delta^2+O(\delta^4)$. In the Taylor expansion of (8) the first derivative cancels at order one and the second has coefficient $2-4+2=0$ at order two. In fact
$$
\mathcal K_N\eta=\tfrac43\delta^3(x\eta'-\eta''')+O_m(\delta^4).
\tag{9}
$$
Only the $O_m(\delta^3)$ bound is needed. A bound by an absolute constant in (8) would lose a factor of order $N$ on summing the errors.

**On the approximate wave.** Test (8) against $\operatorname{Ai}^{(j)}$ for $0\le j\le5m$. Taylor expand each shifted test through degree $L$ in the affine displacement $y-x$. The integrated remainder is $O_m(\delta^{L+1})$ on the fixed compact interval. Every retained term after subtracting $\eta(x)$ is of the form
$$
 \int \eta^{(r)}(x)\,R(x)\operatorname{Ai}^{(j)}(x)\,dx,
 \qquad 1\le r\le L+2,\quad \deg R\le L+2.
$$
Here $A,D$ are polynomials of degree at most two in $x$. Move **all** $r$ derivatives onto the product. Its differentiated symbol is
$$
 z^r R(z^2-\partial_z)z^j .
$$
The degree is at most $5m+3L+6$ and the constant is zero. Therefore (7) kills each term. One cannot simply drop the polynomial multiplier before taking the derivatives. For example $x\operatorname{Ai}'$ has constant symbol $-1$.

Combining this cancellation on $A_m$ with (5), (8) and (9) gives
$$
 |a_{N+2}-a_N|
 \le C_m |C_N|(\delta^{L+1}+\delta^3 h^{m+1})
 \le C_m' |a_N|N^{-1-(2m+2)/3}.
\tag{10}
$$

**Boundary condition at infinity.** Start at any real pair with large $N$, however large its finite difference $d$. Take the sequence $(n+2i,N+2i)$ with that difference held fixed. Along this sequence $\tau\to1$, $g\to1$, $h\to0$. By (1) and **only the leading term** of [I, Corollary 10.3](https://arxiv.org/pdf/2403.07628#page=57) on the support in (7), $a_{N+2i}\to1$. No convergence rate uniform in $d$ is needed here.

A zero of $a_N$ would propagate indefinitely by (10), contradicting that limit. Each ratio $a_{N+2}/a_N$ differs from one by at most the right hand factor in (10), uniformly less than $1/2$ for large $N$. Thus every term is positive by the boundary condition. Sum the logarithms toward infinity to get
$$
|\log a_N|\le 2 C_m'\sum_{i\ge0}(N+2i)^{-1-(2m+2)/3}
=O_m(N^{-(2m+2)/3})=O_m(h^{m+1}).
$$
All constants here are independent of the **starting** $d$. Both parity chains, or any real starting indices, are anchored separately. Hence $C_N=1+O_m(h^{m+1})$ by (7) and (5). This proves the first component of (2) with the stronger polynomial times $e^{-2x}$ bound.

## 5. The second constant and the product

The exact relation
$$
 Eg q=[1+(2-\tau)hx+\tau^3h^3/2] f
\tag{11}
$$
gives (2) for $q$. For clarity, write $a=u/(u+v)$, $c=v/(u+v)$. Each term in $\log g$ from [shifted Stirling](https://dlmf.nist.gov/5.11.E8) is a rational multiple of $u^{-4j}+v^{-4j}=\delta^{6j}(a^{4j}+c^{4j})$, $j\ge1$. Odd inverse powers of the argument $u^2/2$ or $v^2/2$ vanish by Bernoulli reflection at $1/4,3/4$. The scalar remainders are uniform since both arguments diverge and the smaller is comparable to $\delta^{-3}$. Now $a+c=1$, $ac=P$, so $g=1+O(h^3)$ has an expansion in $h^3$ of shape degree at most $2j$ at $h^{3j}$. Expanding (11) gives the claimed degree bounds. For the differentiated remainders use the finite geometric identity for $1/E$ and $E\ge1/2$. Only polynomial growth in $x$ is needed, including as $\tau\downarrow0$.

To check the constant independently of formal division, use (4) and the raising formula,
$$
 BQ=B V_+ +2(XV)'-4(XV)'' .
$$
Let $y_1=(X-\mu_+)/\sigma_+=\lambda_1 x+\nu_1$. With primes now denoting $x$ derivatives this becomes
$$
 q(x)=\lambda_1 f_+(y_1)+\frac{2}{B\sigma}(Xf)'-
                       \frac{4}{B\sigma^2}(Xf)'' .
\tag{12}
$$
The last two terms pair to $O_m(h^{m+1})$ against $\eta$ by (2) for $f$ and (7). Each retained term is a total derivative, and $X/(B\sigma)=\delta E/(2g)$ and its fixed derivatives stay bounded on the test interval.

For the first term insert the expansion at the **shifted parameters**. For a fixed derivative $F=\operatorname{Ai}^{(j)}$, set $\epsilon=y_1-x$. The density factor $\lambda_1=1+\epsilon'$ matters. Uniformly on the test interval,
$$
\lambda_1 F(y_1)-F(x)=
\partial_x\sum_{r=1}^L \frac{\epsilon^r}{r!} F^{(r-1)}(x)
 +O_m(\delta^{L+1}).
$$
This follows by expanding the two terms $F(x+\epsilon)$ and $\epsilon' F(x+\epsilon)$ through degrees $L$ and $L-1$ respectively, since $\epsilon=O(\delta)$, $\epsilon'=O(\delta^3)$. Each displayed derivative again has zero constant and degree at most $K$. Since $h_+\le h$, (7) now gives $\int\eta q=1+O_m(h^{m+1})$. At every fixed shape compare with (2) through arbitrary order to conclude $b_j(0)=0$ for $j>0$.

For completeness, write $F=e^{t^3/3}p(-t)$ and $G=g e^{t^3/3}b(-t)$ formally. The rules $\partial_x\mapsto-t$, $x\mapsto\partial_t$ applied to (4) and (11) give, with $R=1-\tau^2 ht^2$, $A=-1+2\tau ht^2$,
$$
\begin{aligned}
2hR F'&=A F+G,\\
2hR G'&=[1+4(1-\tau)ht^2+\tau^2 h^3 R]F+A G .
\end{aligned}
$$
For the first line substitute $2hRF'-AF$ into $(1+\tau h\partial_t)G=(1+\tau^3h^3/2)F+(2-\tau)hF'$. The discrepancy vanishes by the transform of $(E^2 f')'=(x+h x^2-\tau^2 h^2/4)f$, and $1+\tau h\partial_t$ is formally invertible. Elimination gives the second line. Thus $F(t)G(-t)+G(t)F(-t)$ is constant by differentiation, hence $2g$. This proves (3) by the same formal algebra as [the saddle proof](wave-saddle.md#5-removing-half-powers-and-checking-the-product-identity). No finite transform at the singular endpoint was used.

## 6. Attempts to break the proof

Run `python3 -B check_ladder.py` for exact rational checks. These include the differential shifts on Laguerre polynomials of degrees zero through fourteen, some with negative parameter, the Taylor expansion in (9) obtained from the two rescaled square roots, and the moment cancellation checked by the Leibniz rule. Omitting $D$ leaves a second-derivative coefficient $-2\delta^2$ at order two. A more easily missed error is dropping the $+2$ in $A$. It first changes the coefficient of $\delta^4$ from $-1/3$ to $-1/3-2P$, so the cancellations through (9) would still pass. Dropping $\lambda_1$ in (12) also leaves a false constant under dilation.

Run `python3 -B ladder_test.py` with mpmath for a separate finite check on nonintegral indices. Direct hypergeometric evaluation stalled at extreme ratios. Instead use the [positive integral](https://dlmf.nist.gov/13.4.E4) for $R_\nu=X^{(1-\nu)/2}U(1-\nu,1+d,X)$ at the fractional part of $N$ and one less. Scale the integration variable by $1/\sqrt X$, then use the [three-term recurrence](https://dlmf.nist.gov/13.3.E7)
$$
 R_{\nu+1}=\frac{X-d-2\nu+1}{\sqrt X}R_\nu
            -\frac{(\nu-1)(\nu-1+d)}{X}R_{\nu-1}.
$$
The script prints $N$, a mode for $d$ (in order $3/8,4N+1/4,10^4 N,10^{40} N$), three errors, the last error divided by $h^6$, and the weighted change between 90 and 125 digits. Errors below are maxima of $e^x$ times the absolute error for $\phi/\sqrt{\tau h}$ over $x=-2,0,3$.

| $N$ | $d$ | Leading | Through $h^3$ | Through $h^5$ | Last divided by $h^6$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32.5 | $3/8$ | 0.0189 | 5.14e-6 | 5.35e-8 | 0.92 |
| 32.5 | $10^{40}N$ | 0.0118 | 3.41e-6 | 1.78e-8 | 76.55 |
| 96.25 | $10^{40}N$ | 0.00590 | 1.90e-7 | 2.31e-10 | 79.63 |
| 96.75 | $10^{40}N$ | 0.00588 | 1.87e-7 | 2.27e-10 | 79.64 |
| 256.5 | $3/8$ | 0.00483 | 1.87e-8 | 1.23e-11 | 0.85 |
| 256.5 | $10^{40}N$ | 0.00311 | 1.40e-8 | 4.61e-12 | 81.09 |

Across 60 parameter triples the largest weighted precision change was below $3\cdot10^{-48}$. In the first two modes a direct Whittaker evaluation also agreed within $10^{-40}$. These are diagnostics, with no interval enclosure. The scaled errors are strongly shape dependent. The small error in the balanced examples would be a poor guide to a uniform constant, and constructing $\eta$ numerically at large $m$ could be badly conditioned.

## 7. Precedents and scope

* [Bornemann I](https://link.springer.com/article/10.1007/s00365-026-09741-y) gives the bounded-ratio result used at infinity. [Part II, Theorem 2.1](https://arxiv.org/pdf/2503.12644#page=7) supplies the polynomial differential shift. Differentiating [Appendix B, (B.7)](https://arxiv.org/pdf/2503.12644#page=19) already gives the first normalization. The possible contribution here is the summable compact-test estimate (10) transporting the amplitude to arbitrary ratios, including nonintegral indices, and its use for the second constant.
* [Dunster, Gil and Segura, Case 2](https://arxiv.org/pdf/1705.01190#page=3) bound the parameter divided by the degree from above. In Whittaker notation the ratio of the second index to the first is $d/\ell$, which can approach one here. [Dunster's earlier analysis](https://doi.org/10.1137/0520052) and the [recent expansions, (1.23)–(1.25)](https://arxiv.org/pdf/2608.15374#page=4) keep that ratio away from one.
* [Olver's parabolic cylinder approximations](https://doi.org/10.1017/S0308210500012130) do cover the coalescing regime. [El Karoui](https://arxiv.org/pdf/math/0309355#page=10) uses this route for extreme aspect ratios. An important remaining originality check is how directly such approximations imply the particular all-orders differentiated Airy remainder in (2). No priority claim is made.

This proof is a candidate for independent review. It shares the elementary differential equation and formal transform with the other derivations and uses an external leading asymptotic. It has no Lean certification. It concerns a classical wave on a half-line with **fixed** lower endpoint. It supplies neither moving-left estimates nor the endpoint integrals, Pfaffian identities, count summation and operator reductions needed for [Bornemann III, Hypotheses I and II and Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15). It implies no such expansion for normalized PCA.
