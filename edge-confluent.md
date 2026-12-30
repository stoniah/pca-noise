# A direct test at the singular Laguerre parameter

**Candidate hand proof and numerical audit · 30 December 2026**

[Count estimate](edge-entire.md) · [Ordered series](edge-ordered.md) · [Wave argument](wave-branch.md) · [Exact checks](check_confluent.py) · [Numerical comparison](confluent_test.py)

The symplectic count proof used two continuations. For low powers of the Laguerre weight, the orthogonal ensemble used for decimation has infinite mass. The integral that determines the amplitude of the wave can also diverge. We can avoid **both** steps, including when the power tends to $-1$ arbitrarily fast. A naive substitution at the intermediate value $d=-1$ actually changes one integral by a nonzero endpoint term.

Sections 1 and 2 give alternative proofs of the two steps in [the count estimate](edge-entire.md#3-checking-the-lower-endpoint-in-the-laguerre-parameter). They still use the spatial comparison and factorial bounds there and in the wave argument. Section 3 gives an independent way to compute the finite probabilities that avoids the extreme cancellations in the monomial calculation. These are results about the **classical reference ensemble**. The all-orders estimate still requires a fixed lower bound on the standardized threshold. No corresponding extension to the conditional PCA law follows here.

## 1. Start with the symplectic integral

Use $N\ge1$ positive levels with density proportional to the fourth power of the Vandermonde times the product of $w(X)=X^\alpha e^{-X}$, $\alpha>-1$. Put $M=2N+1$, $d=\alpha-1$, $n=M+d$. Let $K$ count points above a physical threshold $a>0$. For $0\le i<M$ define
$$
Q_i=L_i^\alpha,\qquad P_i=L_i^d=Q_i-Q_{i-1},\qquad
b_i=\sqrt w\,P_i/X,\qquad Q_{-1}=0 .
$$
Write $G_i=X b_i$ for the first $2N$ indices only. For columns $v,r$ put $v\wedge r=vr^\top-rv^\top$. With
$$
T=\int_0^\infty G\wedge G'\,dX,\qquad T_a=\int_a^\infty G\wedge G'\,dX ,
$$
the confluent Vandermonde gives
$$
\mathbb E z^K=\frac{\operatorname{Pf}(T-(1-z)T_a)}{\operatorname{Pf} T}.
\tag{1}
$$
In the determinant use the columns $G(X),G'(X)$ at each level. The derivative of the scalar weight cancels within each pair. The polynomial basis change has constant nonzero determinant. Integrating the ordered pairs of columns gives the top exterior coefficient of $T^N/N!$, with the same argument for the tilted density. In particular cancellation takes place **before** integrating at zero.

**Two tridiagonal matrices.** The identity $P_i'=-Q_{i-1}$ gives
$$
G_i G_j'-G_i'G_j=w(Q_{i-1}Q_j-Q_i Q_{j-1}).
$$
By ordinary Laguerre orthogonality the only upper entries of $T$ are $T_{i,i+1}=-H_i$, $H_i=\Gamma(i+\alpha+1)/i!$. Consecutive pairs give a nonzero Pfaffian. Also $G'=S b$ where $S$ has $2N$ rows and $M$ columns, with
$$
2G_i'=(i+1)b_{i+1}-(i+d)b_{i-1},\qquad b_{-1}=0 .
$$
This polynomial identity holds on $X>0$ with no integrability assumption on $b$ at zero.

Let $r_i=i!/\Gamma(i+\alpha)$, with reciprocal gamma zero at zero. For $j<2N$ one has $S_{\cdot j}=-r_j T_{\cdot j}/2$ by the gamma recurrence. The last column of $S$ is $N$ times the last coordinate vector. Hence the first $2N$ rows of $A=-S^\top T^{-1} S$ are $-r_i S_{i,\cdot}/2$. Skew symmetry determines the last row. The only possible upper entries are
$$
A_{i,i+1}=-\frac{(i+1)!}{4\Gamma(i+\alpha)},\qquad 0\le i<2N.
\tag{2}
$$
In particular at $\alpha=0$ the first link vanishes. We never invert $A$.

**Ordered integral and sign.** Put $D(X,Y)=4 b(X)^\top A b(Y)$. Then
$$
\mathbb E z^K=
\sum_{j=0}^N \left(\frac{1-z}{4}\right)^j
\int_{X_1>\ldots>X_{2j}>a}
\operatorname{Pf}[D(X_i,X_k)]_{i,k=1}^{2j}\,\prod_i dX_i .
\tag{3}
$$
Here is a sign check directly by exterior powers. Integrate the wedge of $2j$ columns $G'(X_i)$ over this chamber. Fix the even arguments and integrate the odd ones first. The first column becomes $-G(X_2)$ since $G(\infty)=0$. Each subsequent odd column becomes $G(X_{2k-2})-G(X_{2k})$, whose first summand repeats a previous column. The integral is therefore $(-1)^j T_a^j/j!$ in exterior notation. Equivalently for two columns integrate $S b(X)\wedge S b(Y)$ over $X>Y>a$ to obtain $-T_a$.

Wedge with $T^{N-j}/(N-j)!$ and divide the top coefficient by $\operatorname{Pf} T$. On a list of columns $L$ this operation gives $(-1)^j\operatorname{Pf}(L^\top T^{-1}L)$ by [the elementary contraction identity (4)](edge-ordered.md#1-selecting-ordered-levels). Moving the sign into that Pfaffian gives the matrix $D/4$ on the selected points. This proves (3) by (1). For $2j>2N$ the same kernel Pfaffian vanishes by rank. All selected integrals are absolutely convergent at a positive cut.

**Agreement with the other kernel.** Formula (2) gives
$$
D=\sum_{i=1}^{M-1}i r_{i-1}\, b_i\wedge b_{i-1}
$$
where the wedge now denotes antisymmetrization in the two arguments. This is precisely [the kernel in (6)–(7)](edge-ordered.md#3-a-telescoping-derivative). In that calculation use $r_i$ in place of $1/h_i$. The cleared polynomial identity multiplied by $r_i/i$ works also when $i+d=0$, since $(i+d)r_i=i r_{i-1}$. The term at index zero vanishes by $E_0=-2(d+1)b_0'$ and the top normalization uses $\Gamma(M+d)>0$. Thus the translation formula for $D$ holds directly throughout $d>-2$. After the same affine rescaling, (3) proves [the even-coefficient formula (8)](edge-entire.md#4-count-probabilities-and-the-two-symmetry-classes) without decimating any orthogonal ensemble.

## 2. Determine the amplitude using one extra power of the variable

The later [circle audit](wave-saddle.md) tests the same spatial amplitude for $d>-2$ without integrating the physical wave near zero. The endpoint defect in the full transform remains a separate question.

Now let $M\ge3$ be any integer and $d>-2$, $n=M+d$. Use [the wave notation](wave-branch.md#1-statement) with $M$ in place of its $N$, including $u,v,\mu,\sigma,\tau,h,B,g,\ell,V,f,q$. In particular $f(x)=\sigma V(X)$ at $X=\mu+\sigma x$. Set
$$
m=M-1,\quad \eta=(d+1)/2,\quad \varepsilon=(-1)^m,\quad
Y(x)=\frac{X}{\mu} f(x)=(1+\tau h x)f(x),\qquad \ell=2(m+\eta).
$$
The extra factor in $Y$ gives an integrable wave at the entire lower endpoint. It also simplifies the discarded-tail estimate even for very large $n/M$.

**Exact norm.** Under the weight $X^{d+1}e^{-X}$ use $L_m^d=L_m^{d+1}-L_{m-1}^{d+1}$. The sum of squared polynomial norms is $\ell\Gamma(m+d+1)/m!$. The scalar in $V$ squared is $B m!/(2\Gamma(m+d+1))$ by duplication. Hence
$$
\int_0^\infty X^2 V(X)^2\,dX=\frac{B\ell}{2},
\qquad
\int_{-\mu/\sigma}^\infty Y(x)^2\,dx
=\frac{\sigma B\ell}{2\mu^2}=\frac{g(1-\tau/2)}{2\sqrt h}.
\tag{4}
$$
Use $\sigma/\mu=\tau h$, $\ell/\mu=1-\tau/2$ and $2uv\tau h^{3/2}=1$. Since $g\le\sqrt{nM}/(uv)$ stays bounded, Cauchy–Schwarz gives for fixed $t_*>0$
$$
\int_{-\mu/\sigma}^{-1/(2h)} e^{t_*x}|Y(x)|\,dx
=O_{t_*}\left(h^{-1/4} e^{-t_*/(2h)}\right).
\tag{5}
$$
There is no constant depending on the larger dimension or on the distance from $d=-2$.

**Exact tilted identity.** Let $\rho=2t/\sigma$, $|\rho|<1$, $R=1-\rho^2$, and write $\mathcal M(\rho)=\mathbb E e^{\rho\chi_n\chi_M}$ for independent chi variables. Let $U,Z$ be the two functions in [the chi product calculation](wave-branch.md#2-exact-separation-including-the-endpoint-defect) and denote its reflected factor by $\delta(t)=\exp(-\mu\rho+\ell\operatorname{arctanh}\rho)$. Then
$$
\begin{aligned}
\int_{-\mu/\sigma}^\infty e^{tx}Y(x)\,dx
&=(1+\tau h\partial_t)\left[U(t)+\varepsilon\delta(t)U(-t)\right]\\
&=\frac{(2-\tau)U(t)+\tau g Z(t)
 +\varepsilon\delta(t)\left[(2-\tau)U(-t)-\tau g Z(-t)\right]}{2R}.
\end{aligned}
\tag{6}
$$
The first line operates on explicit chi functions. For $d<-1$ it would be invalid to differentiate an ordinary full integral of $f$. Here is an algebraic proof of that line requiring no extension of an improper integral.

Define $K_0=2\Gamma(1+m/2)\Gamma(1+\eta)/\Gamma(m/2+\eta)$ and
$$
P(\rho)=R^{\ell/2}(\mathcal M(\rho)+\varepsilon\mathcal M(-\rho))/K_0,\qquad
L=(1-\rho y)^2-y^2 .
$$
The chi moment ratio and [Euler transformation](https://dlmf.nist.gov/15.8.E1) used in the wave calculation apply for both degrees positive. They give a polynomial of parity $m$ with coefficients satisfying
$$
p_{i+2}=p_i\frac{(m-i)(m+d-i)}{(i+1)(i+2)} .
$$
For $m=2j$ the initial coefficient is $2/K_0=(1+\eta)_{j-1}/j!$. For $m=2j+1$ it is $B/K_0=2(1+\eta)_j/j!$. Thus
$$
P(\rho)=[y^m]\mathcal H,\qquad \mathcal H=(L^{-\eta}-1)/\eta,
$$
where at zero $\eta$ take $-\log L$ as a formal series. Indeed expand first in $y^2/(1-\rho y)^2$. For $i=m-2k$ the coefficient is $(\eta)_k(2\eta+2k)_i/(\eta k! i!)$ with the common factor canceled. This gives the same initial value and recurrence, including at zero.

Integrate the monomials of $X V(X)$, all with exponents at least $\eta>-1/2$. This gives
$$
\begin{aligned}
\frac{(1-\rho)^{m+\eta+1}}{2K_0}
\int_0^\infty X V(X)e^{\rho X/2}\,dX
&=\sum_{k=0}^m
\frac{(-1)^{m+k}2^k(1+\eta)_k}{k!}\binom{m+d}{m-k}(1-\rho)^{m-k}\\
&=[y^m]\,(1+(1-\rho)y)^2 L^{-\eta-1}\\
&=\left[m+\eta+(1-\rho)\partial_\rho\right]P(\rho).
\end{aligned}
\tag{7}
$$
The middle line follows by summing first over $m-k$ in the binomial series, then over $k$. For the last line apply $\eta+y\partial_y+(1-\rho)\partial_\rho$ to $\mathcal H$. This gives the middle expression before coefficient extraction minus one, harmless for $m>0$.

Now $e^{\mu\rho/2}[U(t)+\varepsilon\delta(t)U(-t)]=K_0(1-\rho)^{-m-\eta}P(\rho)$. Differentiate this identity in $\rho$, multiply by $2e^{-\mu\rho/2}/\mu$ and apply (7). This proves the first line of (6). The second follows from [system (5)](wave-branch.md#3-scalar-stability-at-negative-tilt), $h\delta'/\delta=A_*/R$ and $2R+\tau A_*=2-\tau$ for $A_*=-1+2\tau h t^2$. The minus sign of the reflected $Z$ is essential.

**Recovering the scalar.** As $M\to\infty$ the Riccati comparison in that proof applies uniformly here. Both chi degrees are positive, $h\asymp M^{-2/3}$, $0<\tau\le1$ and the negative-tilt bound uses just the bound on $g$ above. The spatial equation, right-hand barrier and propagation to $-1/(2h)$ in [Section 4](wave-branch.md#4-recovering-a-wave-from-one-positive-tilt) use only those bounds and decay at infinity. Fix an order $J$, set $t_*=1/2$ and let $Y_J=(1+\tau h x) f^{[J]}$ for the formal Airy approximation. Write $I_J=\int_{\mathbb R}e^{t_*x}Y_J(x)\,dx$.

* On the right of (6) the reflected term is exponentially small. Insert the expansions of $U,Z,g$ into the second line. By the **formal** first row of the same system this equals $I_J+O(h^{J+1})$. Multiplication by $x$ differentiates the Airy transform. No derivative estimate on an unknown transform remainder is needed. The leading value of $I_J$ is $e^{t_*^3/3}$.
* On the left of (6) the spatial argument gives an unknown scalar $C$ times $Y_J$, with integrated error $O(|C|h^{J+1})$ above $-1/(2h)$ by its polynomial and exponential error bounds. Below that point use (5) for $Y$ and polynomial growth for $Y_J$. This gives $C I_J+O((1+|C|)h^{J+1})$.

Since $I_J$ stays away from zero, these estimates first bound $C$ and then give $C=1+O(h^{J+1})$. Dividing by $1+\tau h x$ on a fixed lower-bounded half-line and using the multiplier in [the wave equation (10)](wave-branch.md#4-recovering-a-wave-from-one-positive-tilt) now gives the same differentiated estimates for $f,q$. This suffices for [the factorial bounds (5)](edge-entire.md#2-analytic-estimates-before-changing-parameters).

**Endpoint correction.** At $d=-1$ the ordinary integral of $V$ exists. Indeed $L_m^{-1}=-X L_{m-1}^1/m$ makes $V$ exactly the wave with parameters $(M-1,d'=1)$. The chi degrees are exchanged, and the parity sign reverses. Thus the ordinary transform of $f$ is $U(t)-\varepsilon\delta(t)U(-t)$ here, whereas the continued one has the plus sign. Equivalently the coefficient $P(0)$ of the singular power in [the subtraction formula (6)](edge-entire.md#3-checking-the-lower-endpoint-in-the-laguerre-parameter) is $2\varepsilon\eta+O(\eta^2)$ as $\eta\to0$, by the gamma recurrence. Its continued constant term adds $2\varepsilon e^{-\mu\rho/2}$ at the endpoint. These descriptions agree because $\mathcal M(-\rho)$ at adjacent degrees equals $(1+\rho)^{-\ell/2}$ by the chi moments and the duplication formula, since $\mathbb E(\chi_M\chi_{M-1})^k=(M-1)_k$ and $\ell=2(M-1)$. At zero tilt the ordinary value is $1-\varepsilon$, the continued value $1+\varepsilon$. The operation $1+\tau h\partial_t$ kills the discrepancy exactly. The original count calculation used the removable value, so the count formula is unchanged.

## 3. Finite computation without monomial moments

**Scaling.** A [previous calculation](edge-entire.md#5-numerical-stress-tests) failed at 164 decimal digits for $N=32,\alpha=6401$. We can use (1) with a well-conditioned normalizing matrix. Write $b=\alpha+1$ in this section and set
$$
\psi_i=\sqrt{w/H_i}\, Q_i,\qquad c=\sqrt{\max(1,b)},\qquad
\lambda_i=c\sqrt{i/(i+\alpha)}\quad (i\ge1).
$$
Multiply $G_i$ by $\sqrt c\,d_i/\sqrt{H_i}$, with $d_1=1$, $d_0=1/\lambda_1$, $d_i=1/(\lambda_i d_{i-1})$ for $i\ge2$. Both Pfaffians acquire the same factor. The scaled $T$ is the skew tridiagonal matrix $J$ with ones directly below the diagonal. Its Pfaffian is $(-1)^N$, and the entries of $J^{-1}$ are $0,\pm1$ by solving $x_{i-1}-x_{i+1}=y_i$ separately on each parity with zero outside the interval. Thus $\|J\|_2\le2$ and $\|J^{-1}\|_2\le 2N$. The scaled $T_a$ is
$$
W_a=\int_a^\infty F\wedge B_0\,dX,\qquad F_0=0,\qquad
F_i=d_i\lambda_i\psi_{i-1}\ (i\ge1),\qquad (B_0)_i=d_i\psi_i.
$$
This follows from the same cancellation as for $T$. Two checks on the spectral norm of the update are useful.

* If $\alpha\ge0$, the links increase from one and satisfy $\lambda_i\le\sqrt i$. Induction gives $1/\lambda_i\le d_i\le1$ for $i\ge1$. Restricting the orthonormal system to $(a,\infty)$ can only decrease the norm of any linear combination. Cauchy–Schwarz therefore gives $\|W_a\|_2\le2\sqrt{2N}$.
* For $-1<\alpha<0$, $d_0=\sqrt b$. The links from the second onward decrease from $\lambda_2\le\sqrt2$ to one. Grouping consecutive factors in the alternating products gives $1/\lambda_2\le d_i\le\lambda_2$ for $i\ge1$. Indeed the even products start at $1/\lambda_2$ and increase by factors $\lambda_{2j+1}/\lambda_{2j+2}$, staying at most one by the opposite grouping. The odd ones are bounded by the recurrence. For $i\ge2$, $d_i\lambda_i=1/d_{i-1}\le\sqrt2$. The remaining term has $\int_a^\infty F_1^2\le1/a$ since $\int_0^\infty X\psi_0^2\,dX=b$. Hence $\|W_a\|_2\le2\sqrt2(\sqrt2+a^{-1/2})$.

These bounds exclude the enormous raw entries of the monomial calculation. They give no uniform bound on the inverse of $J+(z-1)W_a$, which can be singular.

**Boundary evaluation.** There is an option to avoid quadrature. Put $R_{ij}=\int_a^\infty\psi_i\psi_j$, $v_i=\psi_i(a)$, $v_{-1}=0$, $k_i=\sqrt{i(i+\alpha)}$. Then
$$
\begin{aligned}
R_{00}&=\Gamma(b,a)/\Gamma(b),\\
R_{ij}&=v_i v_j+\frac{k_j v_i v_{j-1}-k_i v_{i-1}v_j}{i-j}\qquad(i\ne j),\\
R_{ii}&=R_{i-1,i-1}-(a v_i v_{i-1}+R_{i,i-1})/k_i\qquad(i\ge1).
\end{aligned}
\tag{8}
$$
Integrate the Wronskian from $(Xw Q_i')'=-i w Q_i$ and use $XQ_i'=iQ_i-(i+\alpha)Q_{i-1}$. This gives the second line. For the third use $XQ_{i-1}'=(X-i-\alpha)Q_{i-1}+iQ_i$, so
$$
(X\psi_i\psi_{i-1})'=\psi_i\psi_{i-1}+k_i(\psi_i^2-\psi_{i-1}^2).
$$
The boundary at infinity vanishes. Thus one incomplete gamma ratio and polynomial evaluations determine the whole update by $W_a=D_0(L_0 R-R L_0^\top)D_0$, where $D_0=\operatorname{diag}(d_i)$ and $(L_0)_{i,i-1}=\lambda_i$ with all other entries zero. For any one $z$ this takes quadratic work to construct and cubic work for dense elimination.

**Implementation.** Use the three-term recurrence
$$
k_{i+1}\psi_{i+1}=[2i-(X-b)]\psi_i-k_i\psi_{i-1}.
$$
For $b<1$ start with $\sqrt{w/\Gamma(b+1)}$ to avoid a large factor in $F_1$. For large $b$ compute $X-b=2M-3+2uv+\sigma x$ directly. With $r=(X-b)/b$, evaluate
$$
\log\psi_0^2=-\tfrac12\log(2\pi b)+b[\log(1+r)-r]-\log(1+r)-R_{\rm St}(b)
$$
using Stirling's remainder for $\log\Gamma(b)$ through $b^{-7}$ at $b\ge32$, and a series for the difference near zero. The test only uses the boundary formula when $a$ is distinguishable from $b$ at working precision. It separately integrates $F\wedge B_0$ in edge coordinates by Gauss–Legendre quadrature, then uses pivoted skew elimination in both methods.

## 4. Audit trail and precedents

**Exact checks.** Run `python3 -B check_confluent.py`. [The rational calculation](check_confluent.py) covers eight shapes from $\alpha=-0.999$ to $6401$, including zero. It checks 48 contractions against monomial moments, 152 polynomials in (7) and norms in (4), 19 ordinary endpoint integrals, and (8) for 48 matrices by keeping the two incomplete moment terms separate. For $G_i=(1-X)^{i+1}$ on $(0,1)$, ordered determinants integrate by a recursion on their last column. This compares the entire unsquared polynomial in (3) with (1) at three cuts for each $N=1,\ldots,6$, independently of the Laguerre recurrences.

**Numerical checks.** Run `python3 -B confluent_test.py` with NumPy, SciPy and mpmath. [The transform test](confluent_test.py) compares (6) with the integrated Laguerre monomials at $\rho=-1/16,0,1/16$ using the two hypergeometric chi functions and numerical differentiation. It cancels the common centering exponential first. Across 60 cases, dividing the absolute discrepancy by the larger of one and the absolute uncentered integral of $Y$ gives maxima below $9\cdot10^{-64}$ at 95 digits and $3\cdot10^{-108}$ at 140 digits. Both signs of the reflection occur.

[The count comparison](confluent_test.py) uses the [monomial reference](ordered_test.py) at $120+5N$ and $180+5N$ decimal digits. The values agree within $10^{-30}$. The table gives upper bounds rounded upward for the observed maximum absolute differences from the reference rounded to double precision, over $\alpha=-0.999999,0,1.5,6401$ in each row. The last column keeps a failed alternative, evaluating the unscaled polynomial with `eval_genlaguerre` before normalization.

| $N$ | $(s,z)$ | Quadrature, 144 nodes | Boundary, recurrence | Boundary, unscaled |
|---:|---|---:|---:|---:|
| 3 | $(-0.75,-1+2i)$ | $4.0\cdot10^{-15}$ | $1.2\cdot10^{-16}$ | $4.2\cdot10^{-12}$ |
| 12 | $(-3,0)$ | $3.8\cdot10^{-14}$ | $4.2\cdot10^{-15}$ | $5.5\cdot10^{-10}$ |
| 32 | $(-1,1+2i)$ | $5.6\cdot10^{-15}$ | $2.1\cdot10^{-15}$ | $1.7\cdot10^{-10}$ |

At $N=32,\alpha=6401$, the new calculation gives approximately $0.99999998368177+0.03211007668924i$. The earlier 164-digit monomial value was wrong by about $2.10$. Changing the quadrature from 96 nodes on $[s,s+32]$ to 144 on $[s,s+42]$ changed every result by less than $5.2\cdot10^{-14}$. At $\alpha=10^{40}$ only the quadrature was compared with the Gaussian **limit**, with discrepancies below $3.1\cdot10^{-14}$. There is no finite reference at that shape in this experiment. These small tests give neither an interval certificate nor a stability guarantee at large $N$ or at extreme cuts.

**Prior work.** The confluent moment integral and the alternating integrations have close precedents in [de Bruijn](https://pure.tue.nl/ws/files/1920642/597510.pdf), [Forrester and Rains, Theorem 4.7 and Section 7](https://arxiv.org/pdf/solv-int/9907008#page=19) and [classical skew orthogonal polynomials](https://arxiv.org/abs/solv-int/9907001). [Bornemann II, Section 3.2](https://arxiv.org/pdf/2503.12644#page=10) already uses tridiagonal skew data and adjacent differentiation in the symplectic case. The expansion being audited is motivated by [Bornemann III, conditional Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=16). In particular this is a check of the range where the power in the auxiliary orthogonal weight would be at most $-1$.

For recursive marginal computations compare [Forrester and Kumar](https://arxiv.org/abs/2402.16069) and the orthogonal Pfaffian calculation by [Forrester, Kumar and Shen](https://arxiv.org/abs/2411.15635). The boundary identities are elementary Sturm–Liouville and Laguerre identities. Pivoted Pfaffian elimination is standard, see [Wimmer](https://arxiv.org/abs/1102.3440) and [PFAPACK](https://pfapack.readthedocs.io/en/latest/_modules/pfapack/pfaffian.html). The specific points to scrutinize are the contraction through the zero link and the simultaneous weighted-transform and norm proof uniform up to the open endpoint. No claim of priority or formal verification.
