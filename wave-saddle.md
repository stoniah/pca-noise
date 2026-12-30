# An independent audit of the Laguerre wave and its two constants

**Candidate hand proof · 31 December 2026**

[Real indices by recurrence](wave-ladder.md) · [Chi product method](wave-branch.md) · [Skew kernel](wave-symbol.md) · [Singular endpoint](edge-confluent.md) · [Exact arithmetic](check_saddle.py) · [Numerical test](saddle_test.py)

Both proposed reductions of the classical edge corrections require the same two normalized waves. A scalar amplitude error can survive the later calculations. In particular removing a scalar factor that tends to one introduces a spurious term of order $h^{3/2}$ at nonsquare shape. We test the shared input by deriving it from the Laguerre coefficient integral, without tilting a finite wave, using its initial data, or matching either parity.

There are two distinct steps. First a displaced circle gives uniform remainders for a preliminary expansion in $\sqrt h$. Then a local two-variable calculation fixes the constants of the Airy derivative polynomials. This forces the unwanted powers to vanish. Neither step integrates the wave through the lower endpoint.

## 1. Statement

Let $N$ be integral, $n=N+d$ real and $d>-2$. As $N\to\infty$ put
$$
\begin{gathered}
u=\sqrt{n-1/2},\quad v=\sqrt{N-1/2},\quad
\mu=(u+v)^2,\quad \sigma=(u+v)(1/u+1/v)^{1/3},\\
h=\tfrac14(1/u+1/v)^{4/3},\quad
\tau=4uv/\mu,\quad X=\mu+\sigma x,\quad E=X/\mu,\\
B=\frac{4\Gamma((N+1)/2)\Gamma((n+1)/2)}{\Gamma(N/2)\Gamma(n/2)},
\quad g=B/(2uv),\quad \ell=n+N-1 .
\end{gathered}
$$
Use the signed classical waves
$$
\begin{aligned}
 f(x)&=\sigma(-1)^{N-1}2^{(1-d)/2}\frac{\Gamma((N+1)/2)}{\Gamma(n/2)}
 X^{(d-1)/2}e^{-X/2}L_{N-1}^d(X),\\
 q(x)&=\frac{\ell-(d^2-1)/X}{B} f(x).
\end{aligned}
$$
For each fixed $m,k\ge0$ and real $s_0$, the claim under audit is
$$
\partial_x^k\left[
\binom{f}{q} -
\sum_{j=0}^m h^j\binom{p_j(\partial_x)}{b_j(\partial_x)}\operatorname{Ai}(x)
\right]=O_{m,k,s_0}(h^{m+1}e^{-x}),\qquad x\ge s_0 .
\tag{1}
$$
The bound is uniform in $d$, even as $n/N\to\infty$ or $d\downarrow-2$. The coefficients are in $\mathbb Q[\tau,z]$ with $p_0=b_0=1$. The formal series $p=\sum h^j p_j$, $b=\sum h^j b_j$ obey
$$
p(0)=b(0)=1,\qquad p(z)b(-z)+b(z)p(-z)=2.
\tag{2}
$$
Here zero refers to the derivative variable. The full integral of the physical wave can depend on parity or even fail to exist. In the symplectic application $N$ here is the **wave index** $2N_{\rm levels}+1$.

## 2. A circle with a uniform quadratic bound

Write
$$
a=\frac{u}{u+v},\quad c=\frac{v}{u+v},\quad P=ac,\quad
\delta=2\sqrt h,\quad \lambda=\delta^3.
$$
Then $a+c=1$, $\tau=4P$, $\mu=1/(P^2\lambda)$, $\sigma=1/(P\delta)$, $E=1+P\delta^2 x$ and $d=(a-c)/(P^2\lambda)$. Uniformly for large $N$, $a\ge 1/3$, $0<c\le2/3$ and $\delta\asymp N^{-1/3}$. The case $c$ close to zero is the test of uniformity.

In the [Laguerre generating function](https://dlmf.nist.gov/18.12.E13) put the series variable equal to $-s/(1-s)$ in the coefficient integral. This yields
$$
(-1)^{N-1}L_{N-1}^d(X)=\oint e^{Xs}(1-s)^{n-1}s^{-N}\frac{ds}{2\pi i}
$$
on any counterclockwise circle of radius less than one about zero. Choose the radius $r=c-\beta/\sigma=c(1-\beta a\delta)$ with fixed $\beta=3$. Put $z=\sigma(c-s)$,
$$
\begin{aligned}
 J(z)&=(1-a\delta z)(1+c\delta z),\\
 \Phi(z)&=\mu(s-c)+u^2\log((1-s)/a)-v^2\log(s/c),\\
 D(x)&=E^{-1/2}\exp\left[\tfrac d2(\log E-E+1)\right],\\
 G_\alpha(Z)&=\frac{\Gamma(Z+\alpha)}
 {\sqrt{2\pi}e^{-Z}Z^{Z+\alpha-1/2}},\quad
 Z_u=u^2/2,\quad Z_v=v^2/2,\qquad
 K=\frac{G_{3/4}(Z_v)}{G_{1/4}(Z_u)} .
\end{aligned}
$$
Since $n-1=u^2-1/2$ and $N=v^2+1/2$, the residual powers give $J^{-1/2}$ and direct substitution gives
$$
 f(x)=K D(x)\int_{\Gamma_\delta}
 e^{\Phi(z)-xz}J(z)^{-1/2}\frac{dz}{2\pi i},
 \qquad \Phi(0)=0,\quad\Phi'(z)=z^2/J(z).
\tag{3}
$$
The image circle has reversed orientation to absorb $ds=-dz/\sigma$, so it goes **upward** through $\beta$. Logs near this point are real on the real axis. On the full circle use the original single-valued product, with phases continued together. For the scalar simplification use $Z_u=\mu a^2/2$, $Z_v=\mu c^2/2$ and $\mu(c-1/2)=-d/2$.

For $s=r e^{i\theta}$, $|\theta|\le\pi$, the difference in real exponent from its value at $s=r$ is bounded above by
$$
-r(1-\cos\theta)\left(X-\frac{u^2}{(1-r)^2}\right).
\tag{4}
$$
Indeed $|s|$ is constant and $|1-s|^2=(1-r)^2+2r(1-\cos\theta)$. Apply $\log(1+t)\le t$. At $x\ge s_0$ the parenthesis is
$$
\mu\{1-(1+\beta c\delta)^{-2}\}+\sigma x\ \ge\ C_1\mu c\delta .
$$
The negative part costs at most $|s_0|\sigma$ and $\sigma/(\mu c\delta)=a\delta$. Since $r\ge c/2$ and $\mu c^2\delta=1/(a^2\delta^2)$, (4) is at most $-C_2\theta^2/\delta^2$ for a fixed $C_2>0$. Also $|J|$ stays bounded below, $|dz|\le C\,d\theta/\delta$ in absolute measure and $|z|\le \beta+C|\theta|/\delta$. The displaced exponent at $\beta$ is $O(1)-\beta x$.

For $d\ge0$, $D(x)\le E^{-1/2}$, and for $-2<d<0$ it is bounded by $C\exp(P\delta^2 x_+)$ with $x_+=\max(x,0)$. Its fixed derivatives cost only polynomial factors in $1+|x|$, by logarithmic differentiation and $|d|P^2\delta^4\le\delta$. The Stirling factors are bounded since both $Z$'s tend uniformly to infinity. Thus (3) and any fixed number of $x$ derivatives are bounded by a fixed polynomial times $e^{-2x}$ for $x\ge s_0$. An undisplaced circle would lose the uniform quadratic estimate at $x=0$.

## 3. Uniform Taylor expansion before normalization

Let $L=\delta^{-1/10}$. For $x>L$ the preceding estimate and Airy decay absorb every fixed power of $\delta$ after retaining $e^{-x}$. For $s_0\le x\le L$ keep the arc about $\beta$ ending at the **first** points with imaginary parts $\pm L$. The discarded portion is $O(\exp(-C L^2)e^{-x})$ including fixed derivatives, by (4). Here $\sigma r\asymp1/\delta$. The endpoints have real parts $\beta+O(\delta L^2)$. Join them horizontally to $\beta\pm iL$ and deform the arc to this vertical segment. The integrand is analytic throughout the small intervening region. On the joining segments
$$
 \Phi(z)=z^3/3+O(\delta |z|^4),\qquad
 \operatorname{Re}(z^3/3)\le -C L^2,
$$
so these cost the same negligible error up to a change in $C$.

On the segment the integrand after extracting $e^{z^3/3-xz}$ has multiplier
$$
 K D(x) J(z)^{-1/2}\exp(\Phi(z)-z^3/3).
\tag{5}
$$
Expand $K$ separately by [Stirling's series with shift](https://dlmf.nist.gov/5.11.E8). Its remainders to any fixed order are uniform since $Z_u^{-1}=2c^2\lambda$ and $Z_v^{-1}=2a^2\lambda$. For the other factors use complex $\delta'$ of modulus at most $\epsilon/(1+|z|^4+x^2)$ in place of $\delta$ with $a,c$ held fixed. The apparent singularity at zero is removable. The two exponents after subtraction are bounded by $C|\delta'|(|z|^4+1+x^2)$ using $\Phi'=z^2/J$ and cancellation of the linear term in $\log E$. The same bounds hold for $x$ in a complex unit disk about its real value, enlarging $C$. Cauchy's estimate for Taylor remainders therefore costs at most
$$
 C_{M,k}\delta^{M+1}(1+|z|^4+x^2)^{M+1}
$$
after degree $M$, for each fixed $x$ derivative of the multiplier. The actual $\delta$ is inside half the disk for sufficiently large $N$. The derivative of the extracted exponential contributes only powers of $z$. Its absolute value is $\exp(\beta^3/3-\beta(\operatorname{Im} z)^2-\beta x)$. Integrate and extend each polynomial coefficient to the infinite vertical line. This proves an error $O(\delta^{M+1}e^{-x})$.

The [Airy integral](https://dlmf.nist.gov/9.5.E4) on this upward line sends $z^j$ to $(-1)^j\operatorname{Ai}^{(j)}$. The deformation from the rays follows by cubic decay, including Gaussian decay at the vertical ends. Multiplication by $x$ acts on contour polynomials as $z^2+\partial_z$ by integration by parts. The first correction of (5), divided by $\delta$, is
$$
(a-c)\left(\frac{z^4-x^2}{4}+\frac z2\right).
$$
It integrates to zero because $(z^2+\partial_z)^2 1=z^4+2z$. This low-order cancellation alone would leave the higher odd powers unresolved.

## 4. A local calculation of the two constants

Hereafter every calculation is formal. The remainder estimate in Section 3 has already been proved for the preliminary expansion. The constant functional $\mathcal C$ takes the coefficient of $\operatorname{Ai}$ in the basis of **all derivatives**, before reducing to just two Airy functions with variable coefficients. This basis is independent over constants, for example by the bilateral Laplace transform at positive arguments. In particular $\mathcal C(\partial_x F)=0$ for every finite derivative combination.

### 4.1 Converting the constant to a Gaussian calculation

For a term $x^j H(z)$ against the extracted Airy exponential, the rule for $x$ gives
$$
 \mathcal C=\left[(z^2+\partial_z)^j H(z)\right]_{z=0}
 =j![z^j]\left(e^{z^3/3}H(z)\right).
$$
Put $y=P\delta^2x$ and $t=\delta z$. Consequently the constant for (3) is the formal average of
$$
 K\,[(1+y)(1-at)(1+ct)]^{-1/2}
 \exp\left[\tfrac d2(\log(1+y)-y)+\Phi(t/\delta)\right]
\tag{6}
$$
under the rule
$$
 \langle y^i t^j\rangle_0=\mathbf 1_{i=j}\,j!(P\lambda)^j .
\tag{7}
$$
Indeed each $y^j$ supplies $(P\delta^2)^j x^j$ and extracting the matching $t^j$ supplies $\delta^j$. The cubic exponential has been restored inside $\Phi$. This operation is well-defined. At matched degree $j$ the negative powers of $\lambda$ from the two exponentials have combined order at most $\lfloor j/2\rfloor+\lfloor j/3\rfloor$. Thus only finitely many matched powers contribute at any fixed order. The same holds for insertion of any fixed polynomial in $y$, allowing a fixed Laurent prefactor. No interchange with a divergent zero-tilt integral is involved.

Rule (7) is the algebraic Gaussian pairing with zero diagonal and off-diagonal covariance $P\lambda$. The quadratic exponential from the $y$ term is $\exp[-(a-c)y^2/(4P^2\lambda)]$. Absorb it into the rule. Applying (7) to this exponential times $\exp(Ay+Bt)$ with dummy variables $A,B$ local to this calculation gives $\exp[\lambda(PAB-(a-c)B^2/4)]$. Thus the normalization stays one and the covariance becomes
$$
 \lambda\begin{pmatrix}0&P\\P&-(a-c)/2\end{pmatrix}.
$$
We now have a nondegenerate quadratic part with a remainder beginning at degree three in $(y,t)$ divided by $\lambda$.

### 4.2 Separating the saddles

Consider the local variables
$$
 U=\sqrt{1+y}(1+ct),\qquad V=\sqrt{1+y}(1-at).
$$
They equal one at the expansion point, and the Jacobian determinant is exactly $-1/2$, including off that point. The square-root factor of (6) becomes $(UV)^{-1/2}$. The **total** phase, including the pairing term $-yt/(P\lambda)$, is
$$
 Z_u(2\log U-U^2+1)-Z_v(2\log V-V^2+1).
\tag{8}
$$
To check the signs, $X=(uU+vV)^2$ and $X(s-1/2)=(v^2V^2-u^2U^2)/2$. The linear part of the variable change sends the covariance above to $\lambda\,\mathrm{diag}(c^2/2,-a^2/2)$. Indeed the linear matrix for $(U-1,V-1)$ in $(y,t)$ is $\left(\begin{smallmatrix}1/2&c\\1/2&-a\end{smallmatrix}\right)$. This agrees with the quadratic terms of (8).

For clarity, the coordinate rule used here is the [invariance of Wick expansions, Nguyen, Theorem 1.5](https://arxiv.org/pdf/1505.04809#page=7). A direct verification suffices for this indefinite form. Normalize every quadratic average of one to one and perform the linear part first, which just transforms the covariance. The remaining map centered at the origin has identity linear part and Jacobian determinant one. Interpolate between it and the identity by multiplying the nonlinear part by a scalar $b$. Each formal map $T_b$ is invertible. Differentiating the pullback of a density $F$ including its determinant gives
$$
 \partial_b((F\circ T_b)\det T_b')
 =\operatorname{div}\left((F\circ T_b)\det T_b'\,(T_b')^{-1}\partial_b T_b\right).
$$
The Gaussian includes the quadratic exponential in this notation. After stripping it, the average of each divergence vanishes by Gaussian integration by parts, which follows by differentiating the moment generating series. This argument works coefficientwise after scaling both centered variables by $\sqrt\lambda$, since the nonquadratic phase then has positive order. The endpoint determinants of the nonlinear change are both one. No determinant factor or oscillatory phase remains to be chosen. In particular one must not insert the unnormalized Jacobian $2$ a second time.

### 4.3 The scalar and its first moment

For $j=0,1,2$ the normalized local average including the factor $U^{j-1/2}$ and the positive phase of (8) is the Stirling series of $G_{1/4+j/2}(Z_u)$. Indeed for real $Z>0$,
$$
 \sqrt{2Z/\pi}\int_0^\infty A^{j-1/2}
     e^{Z(2\log A-A^2+1)}\,dA=G_{1/4+j/2}(Z).
$$
This follows by gamma integration. The phase has a strict single maximum at one with second derivative $-4$. Its tails away from one are exponentially negligible by reserving one fixed unit of the exponent for integrability. Taylor expansion on the Gaussian scale yields precisely the normalized pairing series, for instance by cutting at $|\sqrt Z(A-1)|=Z^{1/12}$ and bounding the rest by Gaussian decay. More explicitly, on the cut interval the Taylor argument of Section 3 applies with $Z^{-1/2}$ in place of $\delta$ and disk radius $\epsilon/(1+|\sqrt Z(A-1)|^3)$, keeping $\sqrt Z(A-1)$ fixed in the expansion.

For the other sign, replace $Z_v^{-1}$ by $-Z_v^{-1}$ in that formal series. Each paired term has the same sign change as its net inverse power, including the signs of the phase vertices. By $B_j(1-x)=(-1)^jB_j(x)$ in the log gamma expansion, the result is $1/G_{3/4-j/2}(Z_v)$. This is a series identity, with no gamma integral on an unstable real contour.

For $j=0$ the two factors multiply to $1/K$. Hence $\mathcal C(f)=1$. For the insertion $X=(uU+vV)^2$ take ratios to the $j=0$ factors. The diagonal terms give
$$
 u^2\left(1+\frac1{4Z_u}\right)+
 v^2\left(1-\frac1{4Z_v}\right)=\ell.
$$
The cross term gives
$$
 2uv\frac{G_{3/4}(Z_u)G_{3/4}(Z_v)}
 {G_{1/4}(Z_u)G_{1/4}(Z_v)}=B.
$$
Thus $\mathcal C(X f)=\ell+B$. The Laguerre differential equation gives
$$
 Bq=(X-\ell)f-\frac{4\mu}{\sigma^2}(Ef)'' .
\tag{9}
$$
It holds for the differentiated series by (3) or by matching at each fixed shape $0<c<1/2$ as $N$ grows. Scalar Laurent powers in $\delta$ require only a fixed number of extra expansion terms. Applying $\mathcal C$ gives $\mathcal C(q)=1$. This computation determines both constants without any parity restriction or use of the chi product branch.

## 5. Removing half powers and checking the product identity

All differential identities here hold pointwise on $X>0$. They follow from $X L'' + (d+1-X)L' + (N-1)L=0$ for the physical polynomial $L$. In particular, differentiating $X^{(d+1)/2} e^{-X/2} L$ twice cancels the $L'$ term. The scaled equation is
$$
 E^2 f''+2\tau h E f'=(x+h x^2-\tau^2 h^2/4)f .
$$
At each positive order in $\delta$ it determines $(\partial_x^2-x)$ of the next coefficient from earlier ones. This operator sends the derivative symbol to its ordinary polynomial derivative, since it sends $\operatorname{Ai}^{(i)}$ to $i\operatorname{Ai}^{(i-1)}$. Section 4 fixes the integration constant at zero. Induction therefore kills every odd order and gives exactly the [spatial recursion](wave-symbol.md#4-computing-the-wave-without-its-normalization-integrals) in $h$ with coefficients in $\mathbb Q[\tau]$. The coefficient identities established at $0<c<1/2$ extend by polynomial equality to all shapes used above. Indeed (5) has polynomial coefficients in $a,c$ after the subtractions in the phase, including when $c$ tends to zero. This last extension only identifies coefficients. The uniform error came from the circle itself.

The multiplier
$$
 Eg q=\left[1+(2-\tau)hx+\tau^3h^3/2\right]f
$$
and (9) identify the second series. The scalar $g$ contains only powers of $\delta^6$ by the shifted Stirling formula and Bernoulli reflection. Its coefficients are symmetric polynomials in $a,c$ and hence polynomials in $\tau$. The multiplier and all fixed derivatives cost at most polynomial losses on $x\ge s_0$ because $E\ge1/2$. Apply the preliminary expansion through $M=2m+1$, retaining the extra exponential decay in Section 3 to absorb these losses. This proves (1).

Finally apply the formal Airy transform, sending $\partial_x$ to $-t$ and $x$ to $\partial_t$. Write $F=e^{t^3/3}p(-t)$ and $Q=g e^{t^3/3}b(-t)$. By (9) and the multiplier,
$$
 2hR F'=A F+Q,\qquad
 Q+\tau h Q'=(1+\tau^3 h^3/2)F+(2-\tau)hF',
$$
where $R=1-\tau^2ht^2$ and $A=-1+2\tau ht^2$. Eliminating $F'$ gives
$$
 2hR Q'=(1+4(1-\tau)ht^2+\tau^2 h^3 R)F+A Q .
$$
The entries are even in $t$, and the two diagonal entries agree. Therefore $F(t)Q(-t)+Q(t)F(-t)$ has zero derivative. Its value at zero is $2g$ by the two separately determined constants. This proves (2). There is no assertion about derivatives of either exact finite transform at the singular physical endpoint.

## 6. Attempts to break the calculation

* **Amplitude.** Removing $K$ creates the constant $(1-2c)\delta^3/48$ at third order. This follows from the first shifted Stirling term and is invisible at $c=1/2$. Taking the exact full integral at zero instead would reproduce the [parity discrepancy](wave-branch.md#2-exact-separation-including-the-endpoint-defect). A check of the product of symbols alone would also miss reciprocal rescalings of the two waves.
* **Exact arithmetic.** [The coefficient audit](check_saddle.py) expands (5) directly without imposing either constant. It reduces each monomial on the Airy line, computes $q$ by (9) with an independent Stirling expansion of $g$, and compares both results with the spatial recursion. The full run through $\delta^{20}$ at 21 rational values of $c$ agreed, including all odd coefficients. At order $j$ the degree in $c$ is at most $j$ by the logarithmic expansions in (5) and the spatial recursion, so these points also check the polynomial identities at the tested orders. The two extreme nodes are polynomial evaluations. The program checks four omitted-amplitude controls and, for five insertions and both signs, the local gamma calculation through inverse power ten. A separate direct application of (7) to (6) without $K$, with insertions $U^i V^j$ for $i+j\le4$, agrees with $G_{1/4+i/2}(Z_u)/G_{3/4-j/2}(Z_v)$ through $\lambda^5$ at $c=1/5,1/2,4/5$. It retains all matched powers through 30 by the bound in Section 4.1. This tests the nonlinear coordinate change itself.
* **Finite integral.** [The circle test](saddle_test.py) compares $f,f',f''$ to a Laguerre recurrence at $x=-3,0,3,12,2/h$ for $N=32,127,256$ and $n=N-2+10^{-40},N-1,N,5N+1/4,10^{40}N$. Across these 225 comparisons the maximum absolute difference weighted by $e^x$ was $1.31\cdot10^{-24}$ on 256 nodes with $\beta=1.5$ at 105 decimal digits and $2.28\cdot10^{-51}$ on 512 nodes with $\beta=2$ at 145 digits. With the proof's displacement $\beta=3$ on 512 nodes at 145 digits the maximum was $3.62\cdot10^{-82}$ or less. The two recurrence calculations differed by at most $4.0\cdot10^{-63}$. These results check the finite integral and its scaling. They give no numerical bound on the asymptotic remainder.

The same experiment compares the recurrence to (1) for $f$ and its first two derivatives at the five points above. Entries give the maxima of $e^x|\mathrm{error}|/h^4$ after orders three and four with the **same denominator** and 45 significant digits for $\tau$. The upper endpoint $2/h$ moves with the dimensions.

| $N$ | $d=-2+10^{-40}$ | $d=0$ | $n=10^{40}N$ |
| ---: | ---: | ---: | ---: |
| 32 | 25.34 / 5.36 | 25.23 / 5.22 | 8.03 / 0.57 |
| 127 | 21.81 / 1.80 | 21.81 / 1.79 | 8.37 / 0.24 |
| 256 | 21.10 / 1.09 | 21.10 / 1.09 | 8.46 / 0.15 |

The order-three ratio grows slightly in the very rectangular column. An order bound does not imply a monotone ratio. These are sample points without interval certification.

Run the exact calculations with standard Python and the finite integral with mpmath.

```sh
python3 -B check_saddle.py
python3 -B -c 'from check_saddle import run; run(20)'
python3 -B saddle_test.py
```

## 7. Cross-checks against the earlier proof

The new derivation addresses the spatial conclusion by a separate argument. It does not validate every step about finite transforms. We also checked three possible failure points directly.

1. In the [negative-tilt comparison](wave-branch.md#3-scalar-stability-at-negative-tilt), dropping the nonnegative part $2R M'/M$ gives the lower bound on the ratio for $t<0$. For the upper bound use $R\le1$ and the monotonicity of the tilted mean. The ostensibly unbounded coefficient $\ell/(2uv)$ occurs with $\tau$, and their product is $2-\tau$. Thus this comparison stays bounded as $c\downarrow0$. This check concerns the positive branch. Applying the same estimate to the signed sum would fail.
2. On $-1/(2h)\le x\le-1$ the original potential $P_h$ satisfies $-P_h\ge |x|/2$, since $1+hx\ge1/2$ and $1/2\le E\le1$. Differentiation gives $|P_h'|=O(1)$ there because $h|x|\le1/2$. Consequently the cost in the energy estimate is logarithmic in the interval length before exponentiating. A first-order system bound with the absolute potential would lose this property. In the far left tail $\mu/\sigma=(u+v)^{2/3}(uv)^{1/3}\ge u v^{1/3}$, enough to absorb polynomial losses in $n$ on $X<\mu/2$. On $X\ge\mu/2$ one needs the cancellation $B\sigma/\mu=g/\sqrt h$ used in the original estimate.
3. At $d=-1$ the [ordinary and continued integrals](edge-confluent.md#2-determine-the-amplitude-using-one-extra-power-of-the-variable) differ by a multiple of $e^{-t/(\tau h)}$. It is annihilated by $1+\tau h\partial_t$. Formula (3) never makes either endpoint substitution. The spatial result therefore makes no assertion about the unweighted integral at zero.

## 8. Scope and prior work

The bounded-ratio expansions are already in [Bornemann I, Corollary 10.3](https://arxiv.org/pdf/2403.07628#page=57) and [II, Theorem B.2](https://arxiv.org/pdf/2503.12644#page=19). In particular the primitive formula there implies the first constant. [I, Remark 10.5](https://arxiv.org/pdf/2403.07628#page=58) and [II, Remark B.1](https://arxiv.org/pdf/2503.12644#page=20) discuss what would follow from uniform estimates as $\tau$ tends to zero. Equation (1) gives a second candidate justification for the polynomial wave case. The signed orthonormal wave in Part I is obtained using [the exact multiplier (3)](wave-branch.md#1-statement). The separate limit to Hermite coefficients is in [the earlier calculation](wave-branch.md#5-specialization-to-hermite-coefficients).

The contour method and Wick invariance are classical. Compare [Temme's overview of integral methods](https://ir.cwi.nl/pub/2630/2630D.pdf#page=11) and [Nguyen's coordinate theorem](https://arxiv.org/pdf/1505.04809#page=7). [Dunster, Gil and Segura, Case 2](https://arxiv.org/pdf/1705.01190#page=3) bound the parameter divided by the degree from above, and the [recent Whittaker analysis](https://arxiv.org/pdf/2608.15374#page=4) excludes coalescence of its two turning points. [El Karoui](https://arxiv.org/pdf/math/0309355#page=8) used parabolic cylinder approximations to study extreme ratios in the largest-root limit. The local calculation here uses the polynomial index and does not settle a statement for two continuously varying Whittaker indices. No priority claim is made.

This proof is independent of the earlier tilt and amplitude arguments but shares elementary Laguerre and Airy identities. It has not been formalized. The skew inverse, Pfaffian contractions, trace or series remainders, derivative-order reduction and passage to normalized PCA all need separate verification. In particular this wave audit does not establish [Bornemann III, Hypotheses I and II](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15).
