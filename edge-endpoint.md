# Auditing the skew kernel at a moving endpoint

**Candidate hand proof and exact tests · 31 December 2026**

[Exterior reduction, §5](edge-exterior.md#5-cutting-the-order-from-five-times-the-index-to-twice-the-index) · [Lean coefficient theorem](turning-formal.md) · [Ordered count formula](edge-ordered.md) · [Rational tests](check_endpoint.py) · [Square-matrix diagnostic](endpoint_test.py)

Does the formal skew correction describe the actual signed count after the turning change? Two operations that agree for translations and dilations give **different formulas for the mean count** for a nonlinear change. The difference is already visible at order one for most shapes. Equation (7) of the exterior reduction uses the correct operation. This audit gives a test for the distinction and a direct route from compact wave expansions to the signed count coefficients.

## 1. An exact test using just the second coefficient

Write $Tu(s)=\int_s^\infty u(x)\,dx$, $a=\operatorname{Ai}$, and
$$
 D_{f,q}(x,y)=\int_0^\infty (f'\wedge q)(x+r,y+r)\,dr ,
 \qquad (u\wedge v)(x,y)=u(x)v(y)-v(x)u(y).
$$
Use the [descending ordered series (3)](edge-ordered.md#1-selecting-ordered-levels) with last column $-f$ for odd orders. Its coefficients of $w$ and $w^2$ are
$$
 A_1=-Tf/2,\qquad
 A_2=\tfrac14\int_{x>y>s}D_{f,q}(x,y)\,dx\,dy
 =\tfrac14 T(f\,Tq)-\tfrac12 T^2(fq).
 \tag{1}
$$
Here $T^2$ means iterated integration. Indeed, after translating both arguments by $r$, the available length in $r$ is the smaller translated argument minus $s$. Integrate the larger argument first to get $4 A_2=T^2(-f q-f'Tq)$, then integrate by parts. These calculations hold for smooth profiles with sufficient decay, for instance with exponential decay of the functions and their first two derivatives on each right half-line.

For the Laguerre orthogonal ensemble (LOE), $A_1=-\Pr(K\text{ odd})$ and $A_2=-\mathbb E\lfloor K/2\rfloor$ by the signed rank product. Thus $-A_1-2A_2=\mathbb E K$ for the number $K$ above the cut. For arbitrary inputs this same combination is just a linear functional of the two coefficients.

Let $\psi$ be an increasing $C^2$ change onto a right half-line with $J=\psi'>0$, at least linear growth at infinity and polynomial bounds on the derivatives. Put $F=J(f\circ\psi)$ and $Q=J(q\circ\psi)$. Compare

* the pulled kernel $D_{\rm true}(x,y)=J(x)J(y)D_{f,q}(\psi(x),\psi(y))$ with border $-F$,
* the kernel $D_{\rm flat}=D_{F,Q}$ formed by translating the new profiles together, also with border $-F$.

Both give the same $A_1$. Put $\Delta=A_{2,\rm flat}-A_{2,\rm true}$, where $A_{2,\rm true}(s)=A_2(\psi(s))$. The term $T(f\,Tq)$ in (1) transforms exactly by substitution. The other term gives
$$
\begin{aligned}
 2\Delta(s)
 &=\int_s^\infty [\psi(x)-\psi(s)-(x-s)J(x)]\,J(x)(fq)(\psi(x))\,dx,\\
 2\Delta''(s)&=-\psi''(s)\,T(fq)(\psi(s)).
\end{aligned}
\tag{2}
$$
For the second identity differentiate the bracket once to get $J(x)-J(s)$. Both lower-bound terms vanish. Equivalently, with zero data at $+\infty$,
$$
 2\Delta(s)=-\int_s^\infty (y-s)\psi''(y)T(fq)(\psi(y))\,dy.
 \tag{3}
$$

**Rigidity.** For the Airy profiles $f=q=a$ and for the exact LOE profiles at every positive physical cut, the two second coefficients agree on a whole right half-line if and only if $\psi$ is affine there. Indeed the tail factor is strictly positive by §2. For affine maps equality of the entire kernels follows by rescaling $r$. For convex maps the discrepancy in the mean expression, $-2\Delta$, is nonnegative, strictly positive when the map is nonlinear above the cut. The profiles may change sign. No probability interpretation is assumed for the expression built from $D_{\rm flat}$.

## 2. Positivity and an independent density check

Use physical coordinates $X$ and the [LOE normalization in (5)–(7)](edge-ordered.md#2-a-tridiagonal-inverse-down-to-the-integrability-endpoint). Take $N\ge2$, $n=N+d$, $d>-1$, $\ell=n+N-1$, $\kappa=d^2-1$, $\eta=(d+1)/2$. The profiles in these units are
$$
 V=2C X^{\eta-1}e^{-X/2}L_{N-1}^d(X),\qquad
 Q_0=(\ell-\kappa/X)V/B,\qquad
 B=8 C^2 H_{N-1},\qquad H_i=\Gamma(i+d+1)/i!,
$$
where $C=(-1)^{N-1}2^{-\eta}\Gamma((N+1)/2)/\Gamma(n/2)$.
The product can change sign near zero. Put $Y=XV$. Its differential equation gives
$$
 Y''=\tfrac14(1-2\ell/X+\kappa/X^2)Y,\qquad
 T(VQ_0)=\tfrac2B\big[(Y')^2-YY''\big].
 \tag{4}
$$
Differentiate the right side and use decay at infinity. Off the zeros, the bracket divided by $Y^2$ is
$\eta/X^2+\sum_i(X-r_i)^{-2}$ for the positive simple zeros $r_i$ of the Laguerre polynomial. At a zero the bracket equals $(Y')^2>0$. This is the elementary logarithmic derivative proof of the Laguerre inequality, using [orthogonality and the zero theorem](https://dlmf.nist.gov/18.2#vi). Under affine standardization by scale $\sigma>0$ the product tail gains a factor $\sigma$. In the Airy limit $T(a^2)=(a')^2-x a^2>0$.

**Check on signs and factors of two.** Differentiating the mean from (1) with a minus sign gives the LOE level density
$$
 \rho_{1,N}=T(VQ_0)+\tfrac12 V(1-TQ_0).
$$
Use $+$ for increasing $n,N$ simultaneously by one. The two Laguerre relations from the [adjacent wave calculation](wave-ladder.md#3-an-exact-identity-for-a-compact-test) are
$$
 B V_+=(X-\ell)V-2Y',\qquad
 B Q_0=B V_+ +2Y'-4Y''.
$$
The first follows by eliminating $L_{N-2}^d$ between the three-term and differentiation formulas, using $C_+/C=-2N/B$. The second follows from the differential equation. Hence
$$
 \rho_{1,N}
 =\underbrace{T(VQ_0)+V(Y-2Y')/B}_{\rho_{2,N}}
 +\tfrac12 V(1-TV_+).
 \tag{5}
$$
Indeed by (4) and the first relation the underbrace equals $X(VV_+'-V_+V')$. By [Christoffel–Darboux on the diagonal](https://dlmf.nist.gov/18.2#v) this is $X^d e^{-X}\sum_{i<N}(L_i^d(X))^2/H_i$. The coefficient of $L_N^d(L_{N-1}^d)'-(L_N^d)'L_{N-1}^d$ in the polynomial sum is $N/H_{N-1}$.

This recovers exactly [Bornemann II, (3.5)](https://arxiv.org/pdf/2503.12644#page=11) for both parities, with $V=2\psi_{N-1}$ and $-TV_+=\Psi_N^\sharp$ in the hidden-index convention. In particular (5) is a known density formula. It checks the combination of the interior and border. It cannot certify higher signed coefficients.

## 3. Where the error first enters the turning calculation

In edge coordinates let $\psi_h(x)=x\varphi(hx)$ to the desired order, as in [(6)](edge-exterior.md#5-cutting-the-order-from-five-times-the-index-to-twice-the-index). Use the bounded-slope realization in §5 for actual integrals. The coefficients in $h$ below refer to the expansion at fixed shape, identified in §§4–6. The first coordinate coefficient is $c=(2\tau-1)/5$. Since $f=q=a$ at order zero, (2) gives
$$
 [h]\Delta(s)=-\frac c2\int_s^\infty(x-s)^2 a(x)^2\,dx .
 \tag{6}
$$
At $\tau=1/2$ the first nonlinear change is $h^2 x^3/28$. At $s=0$ the first discrepancies are
$$
 [h]\Delta(0)=-\frac{2\tau-1}{50}a(0)^2,\qquad
 [h^2]\Delta(0)\big|_{\tau=1/2}=-\frac{3}{196}a'(0)^2 .
$$
For example $I_j=\int_0^\infty x^j a^2$ satisfies $I_j=j\int_0^\infty x^{j-1}((a')^2-x a^2)$ for $j>0$. Integrating the $(a')^2$ term by parts gives $5I_2=a(0)^2$, $7I_3=3I_0$ and $I_0=a'(0)^2$. The cut zero stays fixed, so reversing the endpoint cannot repair this error.

There is also a purely algebraic warning. In [Airy symbols](wave-symbol.md#1-what-must-be-proved), let $M=z^2-\partial_z$. For first displacement $c_j h^j x^{j+1}$ both density symbols change at order $j$ by $c_j z M^{j+1}1$. The original mixed identity holds to every order. The numerator one would get by using the original translation rule on the new densities has value at $v=-z$ equal at order $j$ to
$$
 -2 c_j z\big[R(z)+R(-z)\big],\qquad R=z M^{j+1}1 .
$$
Indeed the uncorrected flux there is $-z$ times the mixed product. Since $M^r1$ starts with $z^{2r}-r(r-1)z^{2r-3}$ for $r\ge2$, the displayed obstruction starts with $4j(j+1)c_j z^{2j+1}$. Thus even polynomial divisibility fails. The correct flux transports translation with velocity $1/J$, as used in [the Lean proof](exterior-pullback.md#4-recovering-the-flux).

## 4. Checking both normalizations from a compact expansion

For the rest of the audit take **integer $n\ge N$ at comparable dimensions**, with $N/n$ bounded below by a positive constant and $N\to\infty$. Use the [half-unit parameters](edge-wave.md#1-statement) $u,v,\mu,\sigma,h,\tau$ and put
$$
 X=\mu+\sigma x,\quad E=X/\mu=1+\tau h x,\quad
 f(x)=\sigma V(X),\quad q(x)=\sigma Q_0(X),\quad
 g=B/(2uv),\quad \delta=2\sqrt h .
$$
Here $f,q$ denote exact waves and depend on the dimensions. Use only the following expansion input from [Bornemann II, Theorem B.2, (B.6)](https://arxiv.org/pdf/2503.12644#page=19), at indices $N-1,n-1$. On compact $x$ intervals,
$$
 f(x)=\sum_{j=0}^m h^j p_j(\partial_x,\tau)a(x)+O_m(h^{m+1}),
 \qquad p_0=1,\quad p_j\in\mathbb Q[z,\tau]
 \tag{7}
$$
for arbitrary fixed $m$. Polynomial multiples of $a,a'$ have this form by $a''=xa$. Identification of the normalization $V=\psi_{N-1}^\sharp$ uses [II, (2.11)–(2.14)](https://arxiv.org/pdf/2503.12644#page=7) and duplication. We do not assume any normalization for $p_j(0,\tau)$ at positive order or use the primitive (B.7). The argument would allow different polynomials for the two parities of $N$.

**The first constant.** Write $c_j(\tau)=p_j(0,\tau)$. A two-step shift leaves the parity unchanged. At fixed physical $X$,
$$
 V_{++}=V-\frac4{B_+}(X V_+)' .
 \tag{8}
$$
This is the [structure relation of II, (2.16)](https://arxiv.org/pdf/2503.12644#page=7). It also follows by subtracting the lowering relation from the shifted raising relation as in [the ladder proof](wave-ladder.md#3-an-exact-identity-for-a-compact-test). The check below uses the slow change of the **coefficients** in (7). It avoids the summation over unboundedly many indices needed to prove an expansion from a leading term alone.

For a shift by $r=1,2$ write $y_r=(X-\mu_r)/\sigma_r=x+\epsilon_r(x)$, $\lambda_r=y_r'$. Here a subscript on a scaling parameter means the shifted pair. On compact sets $\epsilon_r=O(\delta)$ is affine, $\epsilon_r'=O(\delta^3)$ and $h_r\asymp h$. In comparing finite expansions use a linear functional picking out the coefficient of $a$ and killing all $a^{(i)}$, $1\le i\le L$, for any fixed sufficiently large $L$. It can be integration against a smooth compact test as in [the Gram construction](wave-ladder.md#3-an-exact-identity-for-a-compact-test). Indeed any constant relation on an open interval holds everywhere and the Airy transform turns it into a polynomial identity. Choose $L$ after truncating all Taylor sums. No limit in $L$ is taken.

Two facts justify extraction with an error bound.

* For a fixed derivative $b=a^{(i)}$, Taylor expansion of $\lambda_r b(y_r)-b(x)$ through any required precision gives a sum of total derivatives
$$
 \partial_x\sum_{k=1}^l\frac{\epsilon_r(x)^k}{k!} b^{(k-1)}(x)
 +O(\delta^{l+1}).
$$
The density factor gives the terms from differentiating $\epsilon_r^k$. Each retained derivative has zero constant symbol since differentiation acts last.
* In the scaled (8) the difference $\lambda_2 f_{++}(y_2)-f$ is $-4\partial_x[X f_+(y_1)/(B_+\sigma_+)]$. Its multiplier is affine with coefficients $O(\delta)$ on the test interval. Expand the undifferentiated shifted wave and move the exterior derivative onto the test for the remainder. All retained terms again give zero. In particular no derivative estimate on the error in (7) has been used.

Take (7) through $j+1$ and the affine Taylor series through at least $2j+3$. The result is
$$
 \sum_{k=0}^{j+1}\big[h_2^k c_k(\tau_2)-h^k c_k(\tau)\big]
       =O(\delta^{2j+4}).
 \tag{9}
$$
From the definitions, differentiation along $(n+t,N+t)$ gives
$\partial_t\log h=(\tau/2-2/3)\delta^3$ and
$\partial_t\tau=\tau(1-\tau)\delta^3/2$ at the current pair. The affine shift estimates also follow from $\dot\mu=4/\tau$ and $\partial_t\log\sigma=(\tau/4-1/6)\delta^3$. Thus
$$
 h_2/h=1+(\tau-4/3)\delta^3+O(\delta^6),\qquad
 \tau_2=\tau+\tau(1-\tau)\delta^3+O(\delta^6).
$$
Suppose $c_k=0$ for $0<k<j$. Divide (9) by $h^j\delta^3$. The $j+1$ difference tends to zero after division because the coefficients are smooth. Either parity can approach any prescribed interior shape, so
$$
 \tau(1-\tau)c_j' + j(\tau-4/3)c_j=0.
 \tag{10}
$$
Every solution on $0<\tau<1$ is a constant times $\tau^{4j/3}(1-\tau)^{-j/3}$. Boundedness at the square edge forces zero for $j>0$, completing induction. This last condition is essential for the shift argument. The discarded mode multiplied by $h^j$ is proportional to $(2/(n-N))^{2j/3}$, exactly invariant along the shifts for $n>N$. Agreement of two consecutive shifts away from the square case would not exclude it.

**The second constant.** The exact equation
$$
 E g q=(1+(2-\tau)h x+\tau^3 h^3/2) f
 \tag{11}
$$
gives a compact expansion of $q$ by [the Stirling calculation](edge-wave.md#2-why-only-integer-powers-of-the-expansion-parameter-appear). To fix its constant symbol independently, use the second relation before (5),
$$
 q=\lambda_1 f_+(y_1)+\frac{2}{B\sigma}(X f)'
                         -\frac{4}{B\sigma^2}(X f)'' ,
$$
now with scaled derivatives. The two differentiated expressions have bounded multipliers on compacts and again give zero under extraction to arbitrary order. The first term has constant one by the result for the **opposite** parity and the affine Taylor formula. Hence every positive-order coefficient of $q$ has zero constant symbol too. Integrating the finite $V$ over the whole half-line instead would give two for odd $N$ and zero for even $N$ by [II, Corollary 2.1](https://arxiv.org/pdf/2503.12644#page=8).

**Link to Lean.** In scaled variables the equation for $Y=E f$ is
$$
 Y''=H Y,\qquad H=(x+h x^2-\tau^2 h^2/4)/E^2 .
 \tag{12}
$$
Test the equation after clearing $E^2$ against arbitrary smooth compact tests. Insert (7), shifting derivatives onto the tests. Successively divide out the next power of $h$ along sequences approaching any shape. The resulting coefficient equations hold as distributions, hence pointwise for these smooth coefficients. They are exactly [the scalar recurrence](wave-symbol.md#4-computing-the-wave-without-its-normalization-integrals). At each order it fixes the symbol up to its constant, now fixed by (10). Equation (11) then identifies $gq$ with the unnormalized transfer. Evaluating its symbol at zero gives $g$ because the symbol of $q$ there is one. This is precisely the division in [the Lean normalization](wave-formal.md#1-what-is-formalized). No additional parity parameter enters either wave.

## 5. A change of variables with uniform control in both directions

Fix $m$, a lower bound $s_0$ and finitely many derivatives. In this section the constants in $O_R$ may also depend on these choices and the fixed lower bound on $\tau$. We claim that the actual transformed kernel and border admit expansions through $m$ with remainders bounded, for any fixed $R>0$, by
$$
 O_R(h^{m+1} e^{-R(x_++y_+)}),\qquad
 O_R(h^{m+1} e^{-R x_+}),\qquad x_+=\max(x,0),
 \tag{13}
$$
respectively, also after the fixed spatial derivatives. Each coefficient satisfies the analogous bound without $h^{m+1}$. These are absolute estimates on fixed lower-bounded half-lines.

**From compact to weighted.** Fix a desired decay rate $b>0$. In (12) substitute $E$ times the truncation in (7). The residual and any fixed derivatives are $O_b(h^{m+1}e^{-2b x})$ for $x\ge0$. Indeed after multiplying by $E^2$ the uncancelled terms have at least $m+1$ powers of $h$ and polynomial coefficients times Airy derivatives. Division by $E^2$ here is harmless. Choose a fixed $x_0$ so large that for $x\ge x_0$ and all sufficiently small $h$,
$$
 H\ge x/(1+hx)-h^2/4\ge 4b^2+1 .
$$
The error in $Y$ at $x_0$ is $O_b(h^{m+1})$ by (7), and it vanishes at infinity for each fixed dimension. Compare both signs with a sufficiently large multiple of $h^{m+1}e^{-2b x}$ by the maximum principle for $H-\partial_x^2$. The equation then bounds the second derivative with a polynomial loss, and integration from infinity bounds the first derivative since its limit must be zero. Repeated differentiation costs polynomial factors as well, absorbed at rate $b$. On a fixed interval below $x_0$ propagate the value and first derivative by the inhomogeneous first-order system. Divide by $E$ and use (11), expanding its rational factors only against Airy coefficients. This proves the claimed arbitrary fixed rates for $f,q$. This use of [the scalar comparison](wave-ladder.md#2-an-estimate-relative-to-an-unknown-amplitude) starts with (7) at the boundary, with no free amplitude. Inserting in the translation integral gives the two-variable estimate before changing variables.

**Cutoff.** A high-degree polynomial extension as in the original [§5](edge-exterior.md#5-cutting-the-order-from-five-times-the-index-to-twice-the-index) suffices for identification at fixed $s$. Its inverse can grow sublinearly, so putting it into a bare $e^{-s}$ remainder would lose the stated rate. For a direct uniform proof use a smooth cutoff $\zeta$ equal to one near zero and zero outside $[-1,1]$. With $\varphi_j$ from [the formal coordinate](turning-formal.md#1-statement), let
$$
 \psi_h(x)=x\left(1+\zeta(hx/\epsilon)\sum_{j=1}^m \varphi_j(hx)^j\right).
$$
For small fixed $\epsilon>0$ depending on $m$, $1/2\le\psi_h'\le3/2$ globally. Indeed, writing $\psi_h=x(1+b_h)$, both $b_h$ and $x b_h'$ are $O_m(\epsilon)$ by boundedness of the shape coefficients. The map fixes zero, is the identity sufficiently far out, and has the prescribed Taylor coefficients at $h=0$ at every fixed $x$. Its inverse $\chi_h$ satisfies $2/3\le\chi_h'\le2$. All fixed mixed derivatives in space and $h$ of either map grow at most polynomially in space, uniformly for small $h$. This follows for the inverse by implicit differentiation using the lower slope bound and $|\chi_h(s)|\le2|s|$.

Apply the true density pullback to the untransformed expansion, including both Jacobians on $D$. Pulling the error back uses only spatial derivatives and a sufficiently large initial rate $b$. Taylor expand the pullback of **each coefficient** in the change parameter, holding that coefficient fixed. Throughout the Taylor interval, positive arguments decrease by at most a factor two and negative arguments above a fixed bound remain bounded below. All polynomial losses are absorbed by choosing $b$ large enough. This proves (13). No differentiation with respect to the discrete ensemble size is involved. The same argument applies later to the inverse endpoint.

## 6. Identifying the actual skew rows and moving the cut

**Claim under (7) and the finite ordered identity.** At every order $j>0$, the coefficient of $D_{\rm true}$ in (13) is exactly the Airy evaluation of `skewRows` from [`canonical_rows`](Bornemann/TurningSeries.lean). Its $z^0$ row represents the positive-order coefficient of $F$, so its augmented last column is the required **negative** of that coefficient. This identification is a hand argument. The formal row itself, its uniqueness, skewness, border and weight at most $2j$ are proved in Lean.

To evaluate a symbol replace $z^i v^k$ by $a^{(i)}(x)a^{(k)}(y)$. The one-variable identities $z\mapsto\partial_x$ and $z^2-\partial_z\mapsto x$ follow from the Airy equation. The Jacobian-weighted sums in [the Taylor proof](turning-formal.md#2-identifying-the-flow) therefore give the actual coefficients of $F,Q$ by §4 and the cutoff construction. Write $\nabla=\partial_x+\partial_y$, $D_0=D_{a,a}$, and let $\mathcal L_b$ act on a two-variable density by $\partial_x(b(x)\,\cdot)+\partial_y(b(y)\,\cdot)$.

1. For the base, $\nabla D_0=a\wedge a'$ and $[\nabla,\mathcal L_{x^r}]=r\mathcal L_{x^{r-1}}$, with the last term omitted at zero. Thus $\mathcal L_{x^r}D_0$ and the Airy evaluation of [the formal variation $W_r$](edge-exterior.md#3-changes-of-variable-and-their-leading-terms) have identical simultaneous derivatives by induction on $r$. Both vanish under simultaneous translation to $+\infty$, which fixes them uniquely.
2. The exact chain rule gives
$$
 \mathcal L_{1/J}D_{\rm true}=Q\wedge(F/J)'.
 \tag{14}
$$
In the first term the derivative acts after the first Jacobian is canceled, leaving $J(x)J(y)(\partial_1 D)(\psi(x),\psi(y))$. The other term works in the second variable. Now use $\nabla D=q\wedge f'$. In particular the derivative on the right acts on the **scalar** $F/J$.
3. At order $j$ the only unknown on the left is $\nabla D_{{\rm true},j}$. The term acting on the base is $[X^j]\big(1/(\varphi+X\varphi')\big)$ times the variation in step 1, using $X$ here as a series variable. All smaller positive rows agree by induction. Hence the simultaneous derivative equals that of the evaluated formal solution of [the pulled recursion](exterior-pullback.md#1-statement). The difference vanishes on simultaneous translation by (13) and Airy decay. This proves equality **without assuming that the analytic coefficient has a finite symbol**.
4. Insert the actual border by mapping a generator to $(a^{(i)},\mathbf1_{i=0})$. The last column of the wedge with indices $0,k$ in that order is $-a^{(k)}$. By the formal border identity this gives $-F_j$. The base has its own column $-a$. The ordered series carries $w^p$ outside the Pfaffian, so the argument also applies at $w=0$.

**An unsquared endpoint calculation.** At fixed $p$ let $\mathcal B_{p,s}$ denote $2^{-p}$ times the ordered integral of the Pfaffian of the data, with the scalar site included exactly when $p$ is odd. It is polynomial in finitely many perturbation parameters. The pullback multiplies each spatial row and column by its own Jacobian. Every Pfaffian term uses each site once, so the full change of variables gives
$$
 \mathcal B_{p,s}(D_{\rm true},F)=\mathcal B_{p,\psi_h(s)}(D,f).
 \tag{15}
$$
The scalar site acquires no Jacobian. This identity holds separately in every coefficient, without choosing a square root or requiring a nonzero generating function.

There is a check on [the endpoint identity (5)](edge-exterior.md#3-changes-of-variable-and-their-leading-terms) directly in these integrals. Define $[P]_{p,s}$ as in the exterior proof, using derivatives of $\mathcal B_{p,s}$ in the augmented skew data at the base. On a given list of sites inserting $u\wedge v$ twice in the Pfaffian expansion gives zero by exterior multiplication. This also holds for two different wedges sharing a vector, including the scalar component. Thus the mixed derivatives are alternating in the vector slots and represent the exterior bracket.

Under an infinitesimal density pullback with polynomial velocity $b$, the derivative of the integrand $I$ is $\sum_i\partial_{x_i}(b(x_i)I)$. This product rule applies equally to terms with any specified insertions. Integrate on $x_1>\ldots>x_p>s$. The collision faces have zero flux since adjacent velocities agree there. The face at infinity contributes zero and the lower face gives $b(s)\partial_s$ of the integral, with both signs negative. On the data side the base contributes $W_r$ for $b(x)=x^r$ and the directions contribute the derivation $\delta_r$ with unchanged scalar site. Hence
$$
 [(W_r+\delta_r)P]_{p,s}=s^r\partial_s[P]_{p,s}.
$$
Here $W_r$ acts by exterior multiplication. For a check on order, translation acting after dilation in the operator product gives $\partial_s(s\partial_s)$, while the reversed product gives $s\partial_s^2$. No derivatives in this argument are divided by a Pfaffian.

**Remainders and inverse endpoint.** For $p\ge1$ each retained coefficient in the transformed ordered integral and the remainder divided by $h^{m+1}$ are bounded on $s\ge s_0$ by
$$
 \frac{L_R^p}{\lfloor p/2\rfloor!}\,e^{-R p s_+}
 \tag{16}
$$
for any fixed $R>0$, including any fixed number of $s$ derivatives. Indeed translate by $s$ before differentiating. Each spatial variable contributes decay in (13). The ordered chamber contributes a factorial $1/p!$ from integrating a common exponential majorant, and the number of pairings divided by $p!$ is $1/(2^{\lfloor p/2\rfloor}\lfloor p/2\rfloor!)$ for both parities. The finite choices per pair and a fixed power of $p$ are absorbed into $L_R^p$. In the product error either some factor is a remainder or the total retained order exceeds $m$. This applies also above the ensemble size where the exact integral vanishes.

To restore the original cut evaluate the left side of (15) at $\chi_h(s)$. For $s\ge0$ this is at least $2s/3$. For $s<0$ in the indicated range use (13) from the lower bound $\min(2s_0,0)$. Taylor expansion of the retained coefficients at the inverse endpoint has the same type of bound (16) with a smaller prescribed rate. Use a larger starting rate to absorb the polynomial factors from derivatives of $\chi_h$. The $p=0$ term is identically one. This proves uniform summability on any compact complex $w$ disk, also with any fixed number of parameter derivatives. At total order $j$, the coefficient from order $l$ acquires at most $j-l$ threshold derivatives. The ordinary count reconstruction with [the corrected $z-1$](edge-count.md#1-statement) also follows by the [polynomial combination of even and odd coefficients](edge-entire.md#4-count-probabilities-and-the-two-symmetry-classes).

This supplies the analytic connection to the formal rows and the endpoint step. Passing from the exterior exponential to an operator with at most $2j$ derivatives still uses [the separate spanning argument](edge-exterior.md#4-why-these-products-span). Neither that argument nor the analysis here is part of the Lean theorem.

## 7. Exact checks and comparisons

Run from the project directory

```sh
python3 -B check_endpoint.py
python3 -B -c "from check_endpoint import run; run(6,7)"
```

[The check](check_endpoint.py) keeps a polynomial in the threshold times each exponential $e^{-ps/2}$. The perturbation is $\psi_t(x)=x+t x^2+2t^2x^3$ on positive physical coordinates, with derivative at least $5/6$. This map tests the identities at finite size. The cutoff in §5 serves a different purpose in the uniform remainder proof.

* Split the monomial Vandermonde at each possible count, integrate the upper and lower ordered chambers separately and form the signed polynomial. All exponentials except $e^{-ps/2}$ cancel in the coefficient of $w^p$.
* Independently use the tridiagonal Laguerre skew matrix and Pfaffian minors, Taylor expand every density in the new coordinates, then integrate these rows on the original chamber. Compare with moving the cut in the first calculation, and reverse the change by Lagrange inversion. For $2\le N\le7$, $d=1,3$, all 54 positive powers agree through order six as polynomial identities in $s$. Omitting the Jacobian or using the forward map a second time fails at every positive power. Flipping the last column changes every odd coefficient. The routine run uses $N\le5$ and order three.
* Integrate the translated wedge of the new profiles directly. It fails the second-coefficient test in all twelve ensembles and gives exactly the defect and its second derivative in (2). The opposite-diagonal calculation in §3 also passes at seven shape values including $1/2$.
* For 90 combinations of $1\le N\le15$ and $d=-99/100,-1/3,0,1,7/3,200$, clear the common weight and norm and differentiate (4) symbolically. Compare the polynomial in the underbrace of (5) with the direct sum of squares. This checks also the square case and both sides of $d=1$. The ordered count comparison itself uses only the two odd positive exponents $d$ above.

**Size of the discrepancy.** At square shape use $\psi(x)=x+h x^2/5$ on $x\ge0$. This is an exact map with the first turning coefficient. Its endpoint stays at zero. Equations (2) and (3) give two evaluations of $\Delta(0)/h$,
$$
 -\tfrac1{10}\int_0^\infty x^2 J(x)(f q)(\psi(x))\,dx,\qquad
 -\tfrac15\int_0^\infty x\,T(fq)(\psi(x))\,dx.
$$
Since $\psi(x)\ge x$ here, the bounds of §5 also apply to this particular comparison without a cutoff. The following numbers measure the discrepancy caused by the incorrect kernel. The accuracy of the proposed Wishart expansion is a separate question.

| Square size | $\Delta(0)/h$ | Magnitude below its limit |
| ---: | ---: | ---: |
| 2 | $-0.00157921$ | 37.4% |
| 15 | $-0.00220293$ | 12.6% |
| 32 | $-0.00232073$ | 7.9% |
| 128 | $-0.00243803$ | 3.3% |
| 255 | $-0.00246799$ | 2.1% |
| Airy limit | $-0.00252090$ | |

The optional [mpmath diagnostic](endpoint_test.py) runs with `python3 -B endpoint_test.py`. It uses direct Laguerre evaluation in the first integral and the three-term recurrence with (4) in the second. Switching from 48 nodes on $[0,16]$ at 32 digits to 88 on $[0,30]$ at 50 digits and comparing both formulas gave a spread below $10^{-30}$ at the eight tested sizes. This comparison provides no rigorous quadrature or rounding error bound.

**Attribution.** [Forrester and Rains (3.10)](https://arxiv.org/pdf/math-ph/0211041#page=11) and [Pfaffian minor summation](https://arxiv.org/pdf/1706.01029#page=9) underlie the ordered formula, as detailed in [the alternating-product audit](edge-alternating.md). [Adler and van Moerbeke, proof of Theorem 1.1](https://arxiv.org/pdf/math-ph/0009001#page=39) already use infinitesimal changes of variables and endpoint derivatives in the Virasoro constraints for matrix integrals. The present use is on each signed ordered coefficient with its odd border. [Bornemann II, (B.7)](https://arxiv.org/pdf/2503.12644#page=19) already gives the first constant implicitly in the primitive. The independent check (10) uses (B.6) and the adjacent recurrence. Compare also [the density approach by scalar differential equations](https://arxiv.org/abs/2603.22974) and [the public orthogonal correction notebooks](https://github.com/Frederik-Alexander/twclosure#readme) using superposition. The searches for coordinate covariance of Hankel compositions and nonlinear changes of skew densities did not settle priority of (2) or the precise connection in §6.

**Limits.** This is an audit of one step for classical white Laguerre data. The all-orders claims concerning [Bornemann III, Hypotheses I and II and conditional Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15) remain under review. The calculation uses the signed parameter $w$, with [the separate caveat at $\xi=w^2=0$](edge-count.md#1-statement). It gives no relative error control, small-sample accuracy guarantee or expansion for normalized PCA.
