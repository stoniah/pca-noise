# Why the first two Wishart corrections are linear in derivatives

**Hand proof under review · 30 December 2026**

[Counting roots](edge-count.md) · [Wave inputs](edge-wave.md) · [Symbolic check](check_linear.py) · [Independent quadrature](linear_test.py)

[Bornemann (6.2a,b)](https://arxiv.org/pdf/2403.07628#page=35) gives explicit polynomials under structural hypotheses. [Part III, Sections 3.3–3.4](https://arxiv.org/pdf/2506.18673#page=15) points out that solving for the polynomials under those hypotheses does not prove the hypotheses themselves. Here a change of integration variables and a rank-two property of a Pfaffian give the first two formulas directly in the real white Wishart case.

## 1. Result

Use the [parameters and laws in the counting note](edge-count.md#1-statement). Set
$$
\begin{gathered}
c=\frac{1-2\tau}{5},\quad d=\frac{\tau-3}{5},\quad
e=\frac{43\tau^2-18\tau-8}{175},\\
r=\frac{9\tau^2+496\tau-744}{700},\qquad
k=-\frac{2(4\tau^2+26\tau-39)}{175}.
\end{gathered}
$$
For either generating function in that note, with primes denoting $s$ derivatives, the first two coefficients are
$$
\begin{aligned}
\mathcal D_1 F &= c s^2 F'+d F'',\\
\mathcal D_2 F &= (e s^3+r)F'+(ks+c^2s^4/2)F''
                   +cds^2 F'''+(d^2/2)F^{(4)} .
\end{aligned}
\tag{1}
$$
In particular for the largest root take $F=F_1$, the real Tracy–Widom CDF. For zero plus twice one exceedance take $F=F_2/F_1$. For these two choices the [whole-line expansion](edge-wave.md#1-statement) gives a uniform remainder $O(h^3 e^{-\max(s,0)})$ after the $h^2$ term. For general counts we use the fixed lower endpoint in [the counting proof](edge-count.md). The linear form at higher orders remains open here.

## 2. A functional of skew data

Write $a=\operatorname{Ai}$ and use physical variables $x,y\ge s$ in standardized units. For the profiles $f,q$ of [the wave proof](edge-wave.md#2-why-only-integer-powers-of-the-expansion-parameter-appear), let
$$
D=-2\partial_y B=f'\diamond q-q\diamond f',\quad
\mathcal K=\begin{pmatrix} w^2D & -w f\\ w f^\top&0\end{pmatrix}.
$$
Here $f\diamond q=\int_0^\infty f(x+t)q(y+t)\,dt$. The first identity follows by integration by parts in $t$, and $B(x,y)=\tfrac12\int_y^\infty D(x,v)\,dv$. Write $u\wedge v=u\otimes v-v\otimes u$ also for vectors with a scalar last coordinate. In particular
$$
\nabla D=q\wedge f',\qquad \nabla=\partial_x+\partial_y .
\tag{2}
$$

For arbitrary skew data $\mathcal K=[D_*,-g\,;\,g^\top,0]$ define $\Phi_s(\mathcal K)$ by the local positive square root of [the determinant (3)](edge-count.md#2-the-exact-finite-determinant), using $\tfrac12\int_y^\infty D_*(x,v)\,dv$ in place of $w^2 B$, and $g$ in place of $w f$. All variations below are near the Airy data $\mathcal K_0$ obtained from $q=f=a$, for real $|w|\le1$. The root is nonzero there by [the Airy factorization and positivity](edge-count.md#3-a-factorization-at-the-airy-limit).

**Two facts.**

1. $\Phi_s$ is affine along a decomposable skew direction $u\wedge v$. Thus every mixed derivative with two wedge arguments sharing a vector vanishes. Polarize along $u\wedge(v+t v')$ and differentiate also in any other directions.
2. Let $P_\phi$ pull back $D_*$ as a density in **both** variables and $g$ as a density in one. For example $g\mapsto \phi'(x)g(\phi(x))$. For increasing changes of variable onto $[\phi(s),\infty)$ as used below,
$$
\Phi_s(P_\phi\mathcal K)=\Phi_{\phi(s)}(\mathcal K).
\tag{3}
$$

To see the first fact in finite rank, write $D_*(x,y)=2b(x)^\top A b(y)$ and $g=2b^\top l$ in a common finite list of functions. Use $m=\int_s^\infty b$, $H=\int_s^\infty(Tb)b^\top$. With
$$
\mathcal A=\begin{pmatrix}A&-l\\l^\top&0\end{pmatrix},\qquad
\mathcal J=\begin{pmatrix}H-mm^\top/2&m\\-m^\top&0\end{pmatrix},
$$
the square of the functional is $\det(I-\mathcal A\mathcal J)$ by [the shear leading to (5)](wave-gap.md#3-separating-zero-and-one-exceedances) with sign $+1$. This identity only uses multiplication of the blocks and the cyclic determinant identity. No inverse of $A$ is required. The determinant equals
$$
\det\begin{pmatrix}\mathcal A&I\\-I&-\mathcal J\end{pmatrix}
$$
by exchanging block columns and eliminating. This is the square of a Pfaffian. Include the direction vectors in the list. A wedge changes $\mathcal A$ by a wedge divided by two, whose exterior square is zero. Thus the Pfaffian is affine on that line, and the root agrees locally up to a fixed sign. For (3), pulling back all $b_i$ as densities preserves $m,H$ under substitution.

For passage to the integral kernels, use $X_s=L^2([s,\infty),e^{x-s}dx)$. A tensor $u\otimes v$ with both vectors in $X_s$ contributes at most $C\|u\|\|v\|$ to the trace norm of the integrated block and its endpoint column. Indeed $\sup|Tv|\le\|v\|$, and a bounded function defines a continuous integration functional. The border is continuous in the same vector norm. Each diamond integral used here is an absolutely convergent integral of such tensors in the product of the two norms, by Airy decay. Approximate by finite sums, preserving skewness by antisymmetrization. For (3) the same quadratures converge on both sides, since the maps used below have polynomially bounded derivatives and at least linear growth at infinity. Determinants therefore converge locally uniformly also in finitely many complex perturbation parameters. Near a nonzero root the derivatives pass by Cauchy's formula. These arguments apply to the Airy **coefficients**. The error in replacing finite profiles by their Taylor polynomials is already controlled in [the trace norm calculation](edge-wave.md#3-fixed-lower-endpoint-including-derivatives).

## 3. Which directions are threshold derivatives?

Let $K_j$ denote the $j$th derivative at zero of $P_{x\mapsto x+t}\mathcal K_0$. Write $U_0=(w a,1)$, $U_i=(w a^{(i)},0)$ for $i\ge1$. By (2),
$$
\begin{aligned}
K_1&=U_0\wedge U_1,& K_2&=U_0\wedge U_2,\\
K_3&=U_1\wedge U_2+U_0\wedge U_3,&
K_4&=2U_1\wedge U_3+U_0\wedge U_4.
\end{aligned}
$$
Let $L$ be the first variation at $\mathcal K_0$, $F=F(s,w)$. Differentiating (3) gives
$$
L(K_j)=\partial_s^j F,\qquad 1\le j\le4 .
\tag{4}
$$
Indeed in the chain rule the only two-argument pairs through order four are $(1,1),(1,2),(1,3),(2,2)$. Each shares a vector after expansion. Terms with three or four arguments have two copies of $K_1$. At order five the new pairs $(1,4),(2,3)$ still share vectors. The first possible obstruction is at order six. In fact $K_5=U_0\wedge U_5+3U_1\wedge U_4+2U_2\wedge U_3$, so $K_1$ and the last summand of $K_5$ have no shared vector. That limits the cancellation argument. The next formula would need a further identity.

Write $\mathcal L_X$ for the infinitesimal pullback by $x\mapsto x+tX(x)$. It sends $g$ to $(Xg)'$ and $D$ to $\partial_x(X(x)D)+\partial_y(X(y)D)$. A dilation gives
$$
\mathcal L_x\mathcal K_0=U_0\wedge U_3-2U_1\wedge U_2 .
\tag{5}
$$
For the border use $(xa)'=a'''$. For the interior put $P=a\diamond a$. Then
$$
D_0=(\partial_x-\partial_y)P,\qquad
P(x,y)=\frac{a(x)a'(y)-a'(x)a(y)}{x-y}.
$$
The second formula follows by integrating the translated numerator's derivative, using $a''=xa$. Applying $x\partial_x+y\partial_y+1$ to $P$ gives $a'(x)a'(y)-(x+y)a(x)a(y)$. Applying $\partial_x-\partial_y$ now gives (5) after multiplication by $w^2$.

Differentiate (3) for $P_{x\mapsto(1+z)x}P_{x\mapsto x+t}\mathcal K_0$ once in $z$ and once in $t$. The right side is $F((1+z)s+t,w)$. The mixed Hessian between (5) and $K_1$ vanishes by shared vectors, so
$$
L(\mathcal L_x K_1)=s F'' .
\tag{6}
$$
Reversing the pullbacks would add an unwanted $F'$.

## 4. Checking the wave coefficients before taking determinants

The key identity through degree two in $h$ is
$$
\mathcal K =
 P_{\phi_h}\left[\mathcal K_0+h d K_2+
 h^2\left(\tfrac12d^2 K_4+k\mathcal L_x K_1\right)\right]
 \pmod {h^3},\qquad
\phi_h(x)=x+h c x^2+h^2(e x^3+r)\pmod {h^3}.
\tag{7}
$$
For the actual change of variables add $C h^4 x^5$ with $C$ sufficiently large. Its derivative is at least $1/2$ for all real $hx$, by first considering a neighborhood of zero and then its complement. The Taylor coefficients are unchanged and differentiating the pullback under the integrals is valid by polynomial bounds times Airy decay. Using the truncated map globally without such a check could reverse orientation.

Here are algebraic details for reproducing (7). Use [Bornemann II, (B.6)](https://arxiv.org/pdf/2503.12644#page=19) and [the multiplier (5)](edge-wave.md#2-why-only-integer-powers-of-the-expansion-parameter-appear). Suppress $w$ in the calculation since it simply multiplies the border by $w$ and the kernel by $w^2$. The inputs are $f_0=q_0=a$ and
$$
\begin{aligned}
f_1&=(2c+d)x a+c x^2 a',\\
f_2&=\left(\tfrac12 c^2x^5+\tfrac{33\tau^2+8\tau+9}{70}x^2\right)a
+\left(\tfrac{17\tau^2-5\tau-3}{35}x^3+\tfrac{\tau^2+24\tau-36}{140}\right)a',\\
q_1&=f_1+2(1-\tau)x a,\qquad
q_2=f_2+2(1-\tau)x(f_1-\tau x a).
\end{aligned}
$$
Set $X=c x^2$, $Y=e x^3+r$. The first and second pullback coefficients alone are
$$
R_1=\mathcal L_X,\qquad R_2=\mathcal L_Y+
\tfrac12(\mathcal L_X^2-\mathcal L_{XX'}).
$$
This follows by expanding the arguments and Jacobians, or subtracting the second-order drift $XX'/2$ of the flow of $X$. On the border the right side gives
$$
R_1 a+d a'',\qquad
R_2 a+d R_1 a''+\tfrac12d^2 a^{(4)}+k(xa')'.
$$
The latter has coefficients of $x^2 a,x^3 a',a'$ respectively
$3e+3dc+d^2/2+k$, $e+2c^2+dc$, $r+d^2+k$, and the remaining term is $c^2 x^5 a/2$. These reproduce $f_1,f_2$.

For the interior apply $\nabla$ and use (2). The following table gives the residual **before** adding the $k$ term. Entries are in the basis $(a(x),a'(x))$ by $(a(y),a'(y))$.
$$
\begin{aligned}
q_1\wedge a'+a\wedge f_1'-\nabla (R_1+d\nabla^2)D_0&=0,\\
q_2\wedge a'+q_1\wedge f_1'+a\wedge f_2'
-\nabla (R_2+dR_1\nabla^2+\tfrac12 d^2\nabla^4)D_0
&=k(y-x)\begin{pmatrix}4&y\\ x&0\end{pmatrix}.
\end{aligned}
\tag{8}
$$
For explicit multiplication, start with the matrix of $P$, namely $\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)/(x-y)$. Differentiate a coefficient matrix $M$ by
$$
D_x M=M_x+\begin{pmatrix}0&x\\1&0\end{pmatrix}M,\qquad
D_y M=M_y+M\begin{pmatrix}0&1\\y&0\end{pmatrix}.
$$
Take $D_0=(D_x-D_y)P$, and evaluate $\mathcal L_Z M=D_x(Z(x)M)+D_y(Z(y)M)$. For instance the upper right entries of $\mathcal L_{x^2}D_0,\mathcal L_{x^3}D_0$ are $2x^2+2xy+y^2$ and $2x^3+2x^2y+2xy^2+y^3-2$. Their diagonal entries are $(0,0)$ and $(y^2-x^2,2x-2y)$ respectively. Substitution and collecting powers $1,\tau,\tau^2$ gives (8). [The exact script](check_linear.py) implements the rational arithmetic with symbolic $x,y,\tau$.

Finally $\nabla^2 D_0=(y-x)a(x)a(y)$ and $\nabla\mathcal L_x=(\mathcal L_x+1)\nabla$. Thus the second residual is exactly $k\nabla\mathcal L_x\nabla D_0$. The equalities extend across the diagonal by smoothness. Integration toward infinity along the simultaneous translation recovers the kernels, since all terms decay along that ray. This verifies (7).

## 5. Conclusion and independent checks

By (3) evaluate the bracket in (7) at the endpoint $\phi_h(s)$. The Hessian on $K_2,K_2$ vanishes. By (4) and (6) the result through degree two is
$$
F(\phi_h(s),w)+h d F''(\phi_h(s),w)
 +h^2\left(\tfrac12 d^2 F^{(4)}(s,w)+k s F''(s,w)\right).
$$
Expanding the scalar argument gives (1). This identification is pointwise at every fixed $s$ and $w$. The uniform remainders come from the earlier expansions, so no change of variables at a moving left endpoint is required. The combinations and derivatives in the [count extraction](edge-count.md#4-branches-derivatives-and-extraction) commute with (1).

Run `python3 -B check_linear.py` with SymPy and `python3 -B linear_test.py` with NumPy, SciPy and mpmath. The latter computes the square root of the augmented determinant using the two original profile polynomials. It extracts coefficients on two complex circles in $h$ with 12 nodes each. The independent computation differentiates the scalar Hankel determinant four times using $M R=M'$ and $(\det M)'=(\det M)\operatorname{tr}R$. It uses 84 nodes on $[0,22]$ against 112 on $[0,40]$ in the first calculation. For $s=-3,-1,0,2$, $\tau=1/4,1/2,7/8,1$ and $w=-1,-3/4,0,1/2,1$, the peak absolute differences over 160 comparisons were $3.2\times10^{-14},6.7\times10^{-14},1.1\times10^{-11}$ at orders zero, one and two. The circles of radii 0.01 and 0.02 and the quadrature errors are numerical diagnostics. The argument for the identities is algebraic.

**Finite second root.** The same script compares $p_0+p_1$ for square matrices with the average of the $w=\pm1$ predictions. It obtains the finite CDF from [ordered incomplete-gamma moments](minor_pfaffian.py), at $70+N$ and $100+N$ decimal digits with agreement within $10^{-22}$ for $N=8,15,16,31,32,63,64$. Let $J$ be the average of the two limiting functions, so the second-root approximation begins with $J+h\mathcal D_1 J$. The table shows $(p_0+p_1-J-h\mathcal D_1 J)/h^2$, calculated in double precision after evaluating the finite CDF.

| $s$ | $N=8$ | $N=16$ | $N=31$ | $N=32$ | $N=63$ | $N=64$ | predicted limit $\mathcal D_2 J$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $-2$ | $-0.225866$ | $-0.197093$ | $-0.183926$ | $-0.183476$ | $-0.176275$ | $-0.176150$ | $-0.165385$ |
| $0$ | $-0.004284$ | $-0.004541$ | $-0.004709$ | $-0.004715$ | $-0.004829$ | $-0.004831$ | $-0.005041$ |

Even at size 64 the second coefficient estimated this way at $s=-2$ differs from its predicted limit by about 6.5%. The finite comparison probes the use of the wave expansion as well as the algebra of the limiting coefficients.

**Prior work and limits.** The expressions in (1), including independence from the count parameter, are predictions of [Bornemann I](https://link.springer.com/article/10.1007/s00365-026-09741-y) and [III](https://arxiv.org/abs/2506.18673). The [hard-to-soft transition for involutions](https://arxiv.org/pdf/2306.03798#page=17) has a first-order linear form argument in a different model. [Alexander and Bornemann](https://arxiv.org/abs/2612.24577) and their [SageMath code](https://github.com/Frederik-Alexander/twclosure) address unitary ensembles. [Forrester, Rahman and Shen](https://arxiv.org/abs/2603.22974) treat edge densities. The question for further review is whether the pullback and skew variation proof already appears elsewhere, and whether every use of the finite wave identity survives independent scrutiny. No priority claim, no all-orders linear form proof, and no assertion about general covariance or the Gaussian orthogonal ensemble.
