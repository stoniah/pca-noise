# Normalizing the two Laguerre profiles to all orders

**Hand proof under review · 30 December 2026**

[Compact test for both constants](wave-ladder.md) · [Finite identity](wave-gap.md) · [Wave inputs](edge-wave.md) · [Linear form argument](edge-exterior.md) · [Exact reduction](check_exterior.py)

This note supplies the finite-rank step of the real Wishart argument. A scalar multiple of the entire Airy kernel at a positive order could spoil the reduction to derivatives of the limiting law. A separate issue is matching the last column of the skew matrix. We check both by comparing the two parities at zero Laplace parameter.

**Formal check.** The [Lean construction](wave-formal.md) starts at the scalar recurrence in §4 and proves (2) for the canonical symbols. It verifies equivalence with (4) after removing the Airy exponential and scaling the second component by $g$. Identifying the actual profiles with this solution still requires the analytic comparisons in §3 or an independent normalization proof.

**Independent check.** The [chi product proof](wave-branch.md) obtains the normalizations and the spatial expansion together. It gives a uniform description near zero tilt with a second branch. It also distinguishes the differential definition of the second transform from its integral at $n-N\le1$. The argument below uses exact integrated equations only with $n-N$ growing linearly. [Bornemann II (B.7)](https://arxiv.org/pdf/2503.12644#page=19) already implies the first constant-symbol identity by differentiating the primitive coefficients.

The [circle calculation](wave-saddle.md#4-a-local-calculation-of-the-two-constants) independently recovers both constant symbols without exact zero-tilt integrals or matching different parities.

## 1. What must be proved

Use [the wave notation and scaling](edge-wave.md#1-statement) for $n\ge N$ with comparable dimensions. In particular $f(x)=\sigma V(\mu+\sigma x)$, $q(x)=W(\mu+\sigma x) f(x)$ and the expansion variable is $h$. Set $a=\operatorname{Ai}$. Use formal series for $f,q$ throughout except where the exact profiles are specified.

Encode $a^{(i)}$ by $z^i$, allowing polynomials coefficientwise in $h$. The symbol rules are
$$
\partial_x\longleftrightarrow z,\qquad
x\longleftrightarrow M=z^2-\partial_z,\qquad
\partial_x^2-x\longleftrightarrow\partial_z .
\tag{1}
$$
Indeed $a^{(i+2)}=xa^{(i)}+i a^{(i-1)}$. These symbols are unique. The bilateral Laplace transform with tilt $t>0$ sends $a^{(i)}$ to $(-t)^i e^{t^3/3}$. Use Fourier inversion of [the Airy contour](https://dlmf.nist.gov/9.5.E4) on the vertical line of real part $t$. The integrand after multiplication by $e^{tx}$ is the inverse Fourier integrand of a Gaussian times a phase and a constant $e^{t^3/3}$. Its value at frequency zero gives the transform. Integrate by parts for the derivatives.

Let $p(z),b(z)$ be the symbols of $f,q$, respectively. Both start with $1$ in degree zero in $h$. We claim the **formal identities**
$$
p(0)=b(0)=1,\qquad
p(z)b(-z)+b(z)p(-z)=2 .
\tag{2}
$$
The values at zero here are the constant coefficients of derivative polynomials. Integrating the finite profiles over their entire support would give different answers at the two parities.

**Consequence.** In [the skew data](edge-linear.md#2-a-functional-of-skew-data) the interior before multiplication by $w^2$ satisfies $\nabla D=q\wedge f'$ with $\nabla=\partial_x+\partial_y$. Thus, using $z,v$ as symbols for the two variables, the correction $D-D_0$ is represented by
$$
\frac{b(z)v p(v)-z p(z)b(v)-(v-z)}{z+v}.
\tag{3}
$$
Indeed the numerator vanishes at $v=-z$ by (2). The quotient is a skew polynomial at each order. Its kernel has the prescribed simultaneous derivative and vanishes on simultaneous translation to $+\infty$, which identifies it uniquely. Setting $z=0$ gives $p(v)-1$. Therefore if coefficient $j>0$ is written as $\sum_{i<l} c_{il}(z^i v^l-z^l v^i)$, the **entire augmented correction** is
$$
\sum_{i<l} c_{il} U_i\wedge U_l,\qquad
U_0=(w a,1),\quad U_i=(w a^{(i)},0)\quad (i>0).
$$
The last column is exactly $-w f_j$. This uses the individual normalizations in (2), beyond the product identity.

## 2. A two-component transform

Write $d=n-N$, $\ell=n+N-1$, $\kappa=d^2-1$ and
$$
B=\frac{4\Gamma((N+1)/2)\Gamma((n+1)/2)}{\Gamma(N/2)\Gamma(n/2)},\qquad
g=B/(2uv),\qquad u^2=n-1/2,\quad v^2=N-1/2 .
$$
Here $v$ returns to the dimension notation. Use the [scalar expansion of $g$](edge-wave.md#2-why-only-integer-powers-of-the-expansion-parameter-appear), which is $1+O(h^3)$. For the exact transform argument first keep $N/n$ in a compact subinterval of $(0,1)$, so $d$ grows linearly. Write $X$ for the original positive variable. The Laguerre equation and the definition of $W$ give
$$
4(X V)''=(X-2\ell+\kappa/X)V,\qquad
B W V=(X-\ell)V-4(X V)'' .
$$
Extend the scaled profiles by zero below $-\mu/\sigma$. Let $S_n(t)$ be the column of their exact integrals against $e^{tx}$, $0\le t\le1/2$. Then
$$
2h R S_n'=A(t)S_n,\quad
R=1-\tau^2 h t^2,\quad
A(t)=\begin{pmatrix}
-1+2\tau h t^2&g\\
(1+4(1-\tau)h t^2+\tau^2h^3 R)/g&-1+2\tau h t^2
\end{pmatrix}.
\tag{4}
$$
To check, use first the original tilt $\lambda=t/\sigma$. With $U=\int e^{\lambda X} V(X)\,dX$ and $Z=\int e^{\lambda X} W(X)V(X)\,dX$,
$$
(1-4\lambda^2)U'=\ell U+B Z,\qquad BZ'=\ell U'-\kappa U .
$$
The second relation follows directly from $X B W=\ell X-\kappa$. There are no boundary terms in the first since $d$ is large. Center by $e^{-\mu\lambda}$ and use $2uv/\sigma=1/(2h)$, $\sigma^2=4/(\tau^2h)$, $\ell=\mu-2uv$ and $d^2=\mu^2(1-\tau)$ to get (4).

The formal column $S(t)=e^{t^3/3}(p(-t),b(-t))^\top$ satisfies (4) coefficientwise with the expanded $g$. This follows by the same differentiation rules (1) on the scaled wave equation and multiplier. These equations hold to all orders by [matching at fixed arguments](edge-wave.md#4-checking-the-left-endpoint-uniformly). The constants with negative powers of $h$ can be cleared before matching. The formal calculation uses no finite boundary condition at $t=0$.

For $J=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$ we have $A(t)^\top J=JA(-t)$. Consequently $S(t)^\top J S(-t)$ is constant in $t$, equal to $2p(0)b(0)$. The formal derivative vanishes after multiplication by $2hR$, which is not a zero divisor. It remains to identify the constant.

## 3. Exact initial values and the tilted comparison

**At zero** the exact values are
$$
S_n(0)=
\begin{cases}(2,0)^\top &N\text{ odd},\\(0,2)^\top &N\text{ even}.\end{cases}
\tag{5}
$$
For details put $\eta=(d+1)/2$. Before the prefactor $2C$ in [the finite wave](wave-gap.md#1-statement), the integrals of $V$ and $XV$ are coefficients of $z^{N-1}$ in
$$
2^\eta\Gamma(\eta)(1-z^2)^{-\eta},\qquad
2^\eta\Gamma(\eta)(1-z^2)^{-\eta}\,2\eta\frac{1-z}{1+z},
$$
respectively, by integrating the Laguerre generating function. For $N=2m+1$ the second coefficient is $2(\eta+2m)=\ell$ times the first. For $N=2m$ the first vanishes and the second after removing $2^\eta\Gamma(\eta)$ is $-4(\eta)_m/(m-1)!$ with rising factorial notation. Multiplying back by $2C$ gives $(\int V,\int XV)=(2,2\ell)$ or $(0,2B)$. Use $BZ(0)=U'(0)-\ell U(0)$.

**At fixed positive tilt** $t_*=1/2$ we have, to every order,
$$
S_n(t_*)=S_{\le m}(t_*)+O_m(h^{m+1}),
\tag{6}
$$
where the subscript truncates in $h$ at the actual $\tau$. Also $S_n(t)$ is polynomially bounded in $n$ uniformly between zero and $t_*$. Here are details, since a fixed lower bound on $x$ alone would not justify (6).

* On $x\ge0$ use [the wave estimates](edge-wave.md#2-why-only-integer-powers-of-the-expansion-parameter-appear) with error $O_m(h^{m+1}e^{-x})$.
* On the negative half of the support both exact profiles have polynomially bounded absolute integrals. In original units $\int X V^2=(2C)^2\Gamma(n)/\Gamma(N)$ by Laguerre orthogonality, polynomial by duplication and gamma ratios. On $1\le X\le\mu$ the multiplier $W$ is polynomially bounded. Apply Cauchy–Schwarz with $\int_1^\mu X^{-1}dX$. On $0<X<1$ the polynomial $L_{N-1}^{d}(X)$ has modulus at most $e\,2^{n}$ by its binomial formula, $|2C|\le e^{O(n)}n^{-(d-1)/2}$ and $|W|\le C' n/X$. The factor $X^{(d-1)/2}$ gives integrability. This proves the crude bound and makes $x<-L\log n$ negligible to any prescribed power at $t_*$ by choosing $L$ large. The formal coefficients have only polynomial growth there.
* On $[-L\log n,0]$ use [the scaled equation (8)](edge-wave.md#4-checking-the-left-endpoint-uniformly). Write $y=(1+\tau h x)f$. It solves
$$
y''=\frac{x+h x^2-\tau^2 h^2/4}{(1+\tau h x)^2}y.
$$
For the error $v$ relative to the order-$M$ truncation of $y$, subtract $x v$ from the left. The right side has a coefficient $O(h(1+|x|)^2)$ times $v$ and a residual $O_M(h^{M+1}(1+|x|)^{C_M})$. The initial errors at zero in value and derivative are $O_M(h^{M+1})$. On $x\le-1$ differentiate $E^2=v'^2-xv^2$. The terms with $xv v'$ cancel, so
$$
|E'|\le \left(\frac1{2|x|}+C h(1+|x|)^2\right) E
 + C_M h^{M+1}(1+|x|)^{C_M}
$$
in the integral sense, or by regularizing at zero energy. The interval $[-1,0]$ has bounded coefficients. Gronwall gives $O_M(h^{M+1}(1+|x|)^{C'_M})$ on the logarithmic window since $h(\log n)^3=o(1)$. Division and the multiplier expansion give the same kind of error for $f,q$. Integrating with the tilt proves (6).

Now differentiate $S_n(t)^\top J S_{\le M}(-t)$ on $[0,t_*]$. By (4) its derivative is bounded by $C_M h^M\|S_n(t)\|$. Indeed the truncated formal equation has residual $O_M(h^{M+1})$ before division by $2hR$, uniformly on this compact interval, including the error in $g$. To compare through any desired order choose $M$ larger by enough to absorb the fixed polynomial loss. At $t_*$ the product consequently has expansion $2p(0)b(0)$ by (6). At zero (5) gives $2b(0)$ along odd $N$ and $2p(0)$ along even $N$.

Thus $p(0)b(0)=b(0)=p(0)$ as formal series. More explicitly, compare coefficients in order, dividing by the next power of $h$ after subtracting previous identities. Either parity can approach any fixed ratio strictly between zero and one. All coefficients are polynomial in $\tau$, so the identities extend to square shape as well. The series have invertible constant term. This proves (2). Only the **formal** column was needed at negative tilt.

## 4. Computing the wave without its normalization integrals

The Laguerre equation now determines every coefficient by rational recursion. With $f_{-1}=0$ and $f_0=a$,
$$
(\partial_x^2-x)f_j=
 (x^2-2\tau x\partial_x^2-2\tau\partial_x) f_{j-1}
 -\tau^2(x^2\partial_x^2+2x\partial_x+1/4) f_{j-2}.
$$
Integrate the symbol in $z$ with zero constant for $j>0$. Then expand
$$
g q=\left[1+\frac{2(1-\tau)hx+\tau^3h^3/2}{1+\tau hx}\right]f .
$$
Its constant symbol is $g$ by (2), allowing formal division to get $q$. The symbol degrees at order $j$ are at most $5j$ and the degrees in $\tau$ at most $j$ by induction. The [exact algorithm](check_exterior.py) uses these recursions, checks the first scalar correction against Stirling and performs the division (3) with zero remainder. The subsequent [change of variables](edge-exterior.md) is what gives the stronger derivative bound $2j$.

## 5. Independent transform checks

[The rational test](check_exterior.py) substitutes the profiles into both rows of (4) at ten values of $\tau$ through order nine and checks the conserved polynomial separately. These substitutions use the normalization in the recursion, so they cannot prove the initial conditions.

[The numerical test](exterior_test.py) computes the actual transforms from a different formula. With $\lambda=t/\sigma$,
$$
U=2C\Gamma(\eta)[z^{N-1}]
(1-z)^{-\eta}\left(\tfrac12-\lambda+(\tfrac12+\lambda)z\right)^{-\eta}.
$$
Integrate the Laguerre generating function with the tilt still present to obtain this identity. Differentiate its finite binomial sum to compute $U'$ and hence $Z$ before centering. At $n=4N$ for $N=15,16,31,32,63,64,127,128$ the exact initial values (5) were recovered numerically within $10^{-30}$. At $t=1/2$ the two precision levels agreed within $10^{-30}$. The maximum absolute discrepancies across the two components against the order-five upper-edge expansion were $9.46\times10^{-4}$ at $N=15$, $8.16\times10^{-9}$ at $N=64$ and $3.38\times10^{-11}$ at $N=128$. These finite tests probe the distinction between zero and fixed positive tilt. They give no expansion uniform as the tilt decreases to zero.
