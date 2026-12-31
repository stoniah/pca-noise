# Differentiating the Airy bracket through zeros

**Proof audit by hand · 31 December 2026**

[Exterior identity (5)](edge-exterior.md#3-changes-of-variable-and-their-leading-terms) · [Sorted certificates](exterior-certificate.md) · [Earlier ordered argument](edge-endpoint.md#6-identifying-the-actual-skew-rows-and-moving-the-cut) · [Exact controls](check_bracket.py) · [Airy computation](bracket_test.py)

The question is whether the operator produced by the rational Lean construction acts on the intended **unsquared** function, with the same signs at the scalar site and the same order of differentiation. A cut derivative of the skew moment form has rank at most two. This gives a check involving only a pair of sites at a time. In particular it works at zeros of the Fredholm determinant, where differentiating its square loses information.

For the Airy bracket of [exterior §2](edge-exterior.md#2-an-alternating-functional), the result is
$$
[Q_r P]_s=s^r\partial_s[P]_s,\qquad
[\mathcal E_n(\tau)]_s=(\mathrm{pull}_\tau R)_n F(s,w),
\quad F(s,w)=\det(I-wH_s).
\tag{1}
$$
Here $r,n\ge0$, $P$ is a fixed even exterior polynomial, $s$ is real and $w$ can be complex. The second assertion concerns the canonical **formal** skew exponential. Section 5 specifies how to extend the rational statement in $\tau$. Inferring an asymptotic expansion of a finite count additionally requires identification of its skew coefficients and an error estimate.

## 1. One sign form with an extra site

Adjoin a last site $*$ of mass one to the half-line $(s,\infty)$ with Lebesgue measure. Order the spatial sites from largest to smallest, with $*$ after all of them. Write
$$
J(x,y)=\operatorname{sgn}(x-y),\qquad J(x,*)=1,\quad J(*,x)=-1,\quad J(*,*)=0 .
$$
Let $j_s(u,v)=\int u(x)J(x,y)v(y)\,dx\,dy$ including the site. All pairings are bilinear. For the unscaled skew data $[D,-g\,;\,g^\top,0]$ in [the determinant argument](edge-linear.md#2-a-functional-of-skew-data) use the scaled kernel
$$
C=\begin{pmatrix}D/4&-g/2\\g^\top/2&0\end{pmatrix}.
$$
Each spatial vector gets a factor $1/2$. The scalar coordinate is unchanged.

For $C$ skew in $L^1$ on the product and $P=v_1\wedge\cdots\wedge v_{2k}$ with integrable slots, define
$$
\mathcal T_s(C;P)=
\sum_{m\ge0}\frac{1}{2^m m!}
\int \operatorname{Pf}[J(t_i,t_j)]_{i,j=1}^{2m+2k}
\prod_{a=1}^m C(t_{2a-1},t_{2a})
\prod_{b=1}^{2k} v_b(t_{2m+b})\,dt .
\tag{2}
$$
The empty insertion is $1$. Write $\mathcal T_s(C)$ for that value. Extend linearly to finite sums of insertions. The Pfaffian is a sign on distinct sites by first-row expansion in order, and vanishes on repetitions. Thus
$$
|\mathcal T_s(C;P)|\le e^{\|C\|_1/2}\prod_b\|v_b\|_1 .
$$
The series is entire in the data, including at a zero of the result. It alternates in the vector slots. Differentiating in direction $u\wedge v=u\otimes v-v\otimes u$ prepends those slots, since the two orders give equal contributions after the sign and $2m$ cancels the normalization. Iteration gives the mixed derivatives without a factorial. In particular a repeated slot gives zero even across two insertions.

For finite sums of wedges write $c$ for the exterior bivector corresponding to the kernel $C$, and $\Lambda_s(v_1\cdots v_{2k})=\operatorname{Pf}[j_s(v_i,v_j)]$. Expanding the pairings gives
$$
\mathcal T_s(C;P)=\Lambda_s(e^c P).
$$
This exterior notation for general kernels below means the convergent integrals (2).

**Two identifications.** First symmetrize (2) for the empty insertion. At $2m$ sites the integrand becomes the product of the two Pfaffians divided by $(2m)!$, with the sum over all permutations counted. Order the sites. Either all are spatial or exactly the last is $*$. This gives the [ordered series (3)](edge-ordered.md#1-selecting-ordered-levels) for $D=w^2D_0,\ g=wa$, with a factor $(w/2)^p$ for $p$ spatial sites. In particular the first coefficient is $-\int_s^\infty a/2$.

Second, assume the spatial entries of $C$ are square integrable with a factor $e^{x-s}$ per spatial variable in the measure. Then
$$
\mathcal T_s(C)^2=\det(I-CJ).
\tag{3}
$$
Indeed, on a finite list of vectors with skew coefficient matrix $M$ for $C$ and moment matrix $L$ for $j_s$, (2) equals
$$
\sum_{I\ \mathrm{even}}\operatorname{Pf}M_I\operatorname{Pf}L_I
=(-1)^{d(d-1)/2}\operatorname{Pf}
\begin{pmatrix}M&I_d\\-I_d&-L\end{pmatrix}
$$
where $d$ is the list size. Expand along the identity entries. If $|I|=2k$, a simultaneous permutation puts $I$ first in both lists without changing the Pfaffian. The $d-2k$ remaining cross-pairs give $(-1)^{\binom{d-2k}{2}}$ since moving the $2k$ indices of the second minor past the unused indices gives even sign. Including $(-1)^k$ from $-L$ gives the displayed common sign. Squaring and using the rectangular determinant identity gives (3). On $X=L^2(e^{x-s}dx)\oplus\mathbb C$, $J$ maps $X$ to the bilinear dual with reciprocal weight and $C$ maps back. Both are Hilbert–Schmidt by integrating their squared weighted kernels. Finite skew tensors approximate $C$ in that norm and in $L^1$ by Cauchy–Schwarz. The product converges in trace norm, proving (3). We make no operator determinant claim under just the $L^1$ hypothesis of (2).

To check the scalar shear set $B(x,y)=\frac12\int_y^\infty D(x,v)\,dv$, $b=B(\cdot,s)$, $Tg(y)=\int_y^\infty g$, and let $\ell$ integrate a spatial function. Multiplication gives
$$
(I-CJ)\begin{pmatrix} I&0\\ \ell&1\end{pmatrix}
=\begin{pmatrix}
I-B-g\ell/2&-b/2\\
\ell-Tg&1-Tg(s)/2
\end{pmatrix}.
$$
Here $Tg$ in a row denotes integration against that function. The shear has determinant one. Conjugate the right side by $\operatorname{diag}(I,1/2)$ on the left and its inverse on the right. This recovers exactly [count (3)](edge-count.md#2-the-exact-finite-determinant), including the nonzero lower left entry at $w=0$. Equation (2) selects the branch from value one at zero data.

## 2. What the cut differentiates

Keep the input functions fixed on a common larger half-line. On continuous integrable vectors let
$$
\epsilon(u)=u(s),\qquad \mu(u)=\int_s^\infty u(x)\,dx-u_* .
$$
The integral in $\mu$ is spatial only. A site at $s$ is below all other spatial sites and **above** the scalar site. Differentiating the two lower limits gives
$$
j_s'(u,v)=\epsilon(u)\mu(v)-\mu(u)\epsilon(v).
\tag{4}
$$
For an even product $Y$ of fixed vectors, expanding the Pfaffian gives
$$
\partial_s\Lambda_s(Y)=\Lambda_s(\iota_\mu\iota_\epsilon Y).
$$
Here $\iota$ is left contraction with signs $+,-,+,\ldots$. Removing positions $i<j$ numbered from one picks the sign $(-1)^{i+j-3}$ and the corresponding entry of (4). In fact replacing $j_s$ by $j_s+t\,\epsilon\wedge\mu$ gives exactly $\Lambda_s(Y)+t\partial_s\Lambda_s(Y)$, since two copies of the new form wedge to zero.

For $u=\iota_\epsilon c=C(s,\cdot)$, $v=\iota_\mu c=\int_s^\infty C(x,\cdot)\,dx-C(*,\cdot)$ and $\alpha=\mu(u)$ this yields
$$
\begin{aligned}
\partial_s\mathcal T_s(C;P)
={}&\mathcal T_s\big(C;\ (\alpha+v\wedge u)P
+v\wedge\iota_\epsilon P-u\wedge\iota_\mu P
+\iota_\mu\iota_\epsilon P\big),\\
\mathcal T_s(C+t\,v\wedge u)
={}&(1-t\alpha)\mathcal T_s(C)+t\partial_s\mathcal T_s(C).
\end{aligned}
\tag{5}
$$
The first line follows by applying the two contractions to $e^c P$ in order. The second uses the first with $P=1$ and affinity along a wedge. Either reversal of $v\wedge u$ or omission of the scalar in $\mu$ can change the answer.

**Regularity check.** Point evaluation is unbounded on $L^1$. For data integrable on the larger domain, (5) holds almost everywhere in the cut with absolutely continuous left-hand function $s\mapsto\mathcal T_s(C;P)$. To prove it, first use continuous finite tensors. Approximate the general inputs in $L^1$ by such data, antisymmetrizing the kernels. The functions in (2) converge uniformly in the cut by the exponential majorant and multilinearity. The rows $C(s,\cdot)$ converge in $L^1(ds;L^1)$ by Fubini, and the contracted $v$ converge uniformly in the ambient $L^1$ norm. Every derivative term contains one evaluation at $s$ and the remaining factors are bounded uniformly in their integrated norms. Telescoping therefore gives convergence of the derivatives in $L^1(ds)$. Integrate the identity on intervals to conclude. Equivalently, sorting by the minimum spatial site in (2) bounds the absolute derivative by
$$
 e^{\|C\|_1/2}\left(
 \|C(s,\cdot)\|_1\prod_i\|v_i\|_1+
 \sum_i|v_i(s)|\prod_{j\ne i}\|v_j\|_1\right)
$$
almost everywhere, using ambient norms. For row-continuous data in $L^1$ and continuous vector slots, (5) is pointwise by continuity of its right side. The standalone perturbation of $j_s$ in (4) is used on finite lists only.

For example, set $C(x,*)=-2\mathbf1_{(0,1)}(x)$ with zero spatial block. Then $\mathcal T_s(C)=2s-1$ on $0<s<1$, constant outside. At $1/2$ the derivative is $2$ while the derivative of the square is zero. At $0$ and $1$ the ordinary derivative need not exist. This example tests both qualifications.

## 3. Checking the differential rule on two sites

For a polynomial velocity $b$, act on a spatial vector by $L_b u=(bu)'$ and put $(L_bu)_*=0$. On a kernel act on each spatial index and add the results. On a word use the derivation. For smooth inputs decaying with their derivatives faster than any power,
$$
j_s(L_bu,v)+j_s(u,L_bv)= b(s)(\epsilon(u)\mu(v)-\mu(u)\epsilon(v)).
\tag{6}
$$
In the spatial block, integration by parts on either side of $x=y$ gives diagonal terms $-2\int b u v$ and $+2\int b u v$, which cancel. The endpoint terms are $b(s)(u(s)\int v-v(s)\int u)$. The scalar block gives $b(s)(-u(s)v_*+v(s)u_*)$. This accounts for every term, with no derivative of the scalar coordinate.

For finite sums of smooth wedges, apply (6) to each pairing in $\Lambda_s(e^c P)$. The derivation of the exponential is $e^c L_b c$ because the generator has even degree. Consequently
$$
\mathcal T_s(C;(L_b c)P+L_bP)=b(s)\partial_s\mathcal T_s(C;P).
\tag{7}
$$
A bivector in the first insertion here can also be interpreted as a directional derivative of (2) in the corresponding kernel.

For the Airy data write $a=\operatorname{Ai}$ and use
$$
D_0(x,y)=\int_0^\infty
\big(a'(x+t)a(y+t)-a(x+t)a'(y+t)\big)\,dt,
\quad C_0=\begin{pmatrix} w^2D_0/4&-wa/2\\wa^\top/2&0\end{pmatrix}.
$$
Before any contour calculation, (5) predicts
$$
\alpha=\frac{w}{2}a(s)+\frac{w^2}{4}\int_s^\infty D_0(s,y)\,dy,
\qquad \partial_s\mathcal T_s(C_0)=\frac{w}{2}a(s)+O_s(w^2)
$$
as $w\to0$, since both $u$ and $v$ are $O_s(w)$ in norm. This matches the derivative of the first ordered coefficient. Suppressing the scalar in $\mu$ would predict zero linear term.

Approximate the integral in $t$ by truncation and Riemann sums of wedges. On any half-line with a finite lower bound, $a^{(i)}(x+t)$ and any fixed polynomial times it are bounded by $C e^{-x-t}$ for $t\ge0$, with constants depending on the polynomial, derivative and lower bound. This follows from the Airy contour or its positive-axis decay. The sums can be chosen to converge in $L^1$ for both $C_0$ and $L_b C_0$, and for the boundary rows uniformly on compact sets of cuts. Indeed compact $t$ intervals give continuous maps into these norms and the tails have an integrable exponential majorant. Thus (2) and (5) pass (7) to the Airy point. Repetition with higher derivatives is also justified by translating the spatial domain to a fixed half-line before differentiating the smooth inputs in $L^1$.

## 4. Checking the Airy symbols and the operator order

We give details to separate the two possible sign conventions. In (2) insert
$$
v_i=(w a^{(i)}/2,\mathbf1_{i=0})
$$
for $e_i$. This agrees with the unscaled definition since each spatial coordinate of a wedge carries one factor $1/2$. For the empty insertion [the contour evaluation](edge-entire.md#2-analytic-estimates-before-changing-parameters) gives $\mathcal T_s(C_0)=F(s,w)$. One can check it directly by writing
$$
a(x)=\int_{\Re z=1}e^{z^3/3-xz}\frac{dz}{2\pi i}
$$
on the upward line. The symbol of $D_0$ in two such integrals is $S(z,y)=(y-z)/(y+z)$, and the unscaled scalar column has symbol $-1$. Order the spatial sites as in §1. At $p$ sites the first Schur Pfaffian is $(-1)^p\prod_{i<j} S(z_i,z_j)$. Antisymmetrize the spatial exponentials, shifting the cut to zero. This supplies $1/p!$ times their determinant. Its ordered integral is $\prod_i z_i^{-1}\prod_{i<j}S(z_i,z_j)$ by de Bruijn, since the pair moment is $S(z_i,z_j)/(z_i z_j)$ and the odd column is $1/z_i$. Cauchy's identity absorbs the $2^{-p}$ into the diagonal factors. The coefficient of $w^p$ becomes
$$
\frac{(-1)^p}{p!}\int
\det\!\left[\frac1{z_i+z_j}\right]\prod_i e^{z_i^3/3-sz_i}\frac{dz_i}{2\pi i}.
$$
This is also the Fredholm coefficient of $H_s(x,y)=a(s+x+y)$ on $x,y>0$, by factoring it into the same exponential vectors. Gaussian decay on the vertical line and bounded $L^2$ norms of those vectors justify the trace class factorization and each integral. Equality holds for every complex $w$ by entirety.

**Base variation.** In this contour notation multiplication by $x$ on a density has symbol $z^2+\partial_z$, by integration by parts. Spatial differentiation has symbol $-z$. For $b(x)=x^r$ the spatial variation of $D_0$ therefore has symbol
$$
-\big(z(z^2+\partial_z)^r+y(y^2+\partial_y)^r\big) S(z,y).
$$
All integrations by parts have Gaussian tails, and the denominator stays away from zero. To convert to the derivative symbols of [exterior (2)–(4)](edge-exterior.md#3-changes-of-variable-and-their-leading-terms), replace both variables by their negatives in the rational expression. This changes no contour. With $M_z=z^2-\partial_z$ the new expression is $(zM_z^r+yM_y^r)S$. It is a polynomial. Indeed $e^{tM_z}f(z)=A_t(z)f(z-t)$ as formal series, where $A_t(z)=e^{tz^2-t^2z+t^3/3}$, by differentiating in $t$. The exponential generating function is
$$
\frac{(y-z+t)zA_t(z)+(y-z-t)y A_t(y)}{z+y-t}.
$$
The numerator vanishes at $y=t-z$ since $A_t(t-z)=A_t(z)$. Dividing differences of powers of $y$ by $y-(t-z)$ proves polynomiality coefficientwise. The constant row in $z$ is $y A_t(y)$. In the scalar column $v_0\wedge v_i$ contributes $-wa^{(i)}/2$, so this row produces precisely $-w(x^r a)'/2$. Multiplying the interior by $w^2/4$ gives the other block. This checks $L_b c_0=W_r$ after evaluation in these vectors, even when $w=0$.

**Inserted vectors.** The Airy equation gives $x a^{(i)}=a^{(i+2)}-i a^{(i-1)}$ with the last term omitted at zero. Thus $(x^r a^{(i)})'$ has symbol $zM_z^r z^i$ and no constant term. This is exactly the action on the inserted vectors, including their scalar coordinates. Equation (7) now gives the first identity in (1). For example
$$
[Q_0 Q_1 1]_s=\partial_s(sF'),\qquad [Q_1 Q_0 1]_s=sF'' .
$$
Their difference is $F'$. The two letters cannot be freely interchanged.

## 5. From a rational certificate to evaluation

For the [relation in Lean](Bornemann/Reduction.lean), take `rep x D` to mean that $x$ is even, $D$ has finite support, and
$$
[x]_s=\sum_{k,p}D(k,p)s^p\partial_s^k F(s,w)
$$
for every $s,w$. An equality at just one cut could not be differentiated. The even algebra maps into (2) by alternation, and the empty word gives the identity operator. Simultaneous linear combinations preserve the relation. Equation (1) for one letter preserves it too, since [`grad`](Bornemann/Endpoint.lean) differentiates the coefficient of a derivative as well as the function. In particular the map on skew coefficients is the correct one. If $T_j$ is a pulled skew row, substitute the $v_i$ in $\sum_{i<k}T_j(i,k)e_i e_k$. Its spatial block has both half factors, and the zero row gives $-w$ times the transformed density coefficient divided by two in the last column. By the insertion rule of §1, evaluating the formal exponential gives precisely the Taylor coefficients of (2) along these corrections.

This supplies a hand verification of all the premises of [`Solution.eval`](Bornemann/Unique.lean). In particular at order $n$ one evaluates the **pulled** row against $F$. Replacing that row by the restored one before moving the cut would drop terms. Even the first Taylor displacement of the identity contributes $\varphi_1s^2 F'$. To see the transfer in all orders, write $R(h)=\sum h^i R_i$ and $G(s,h)=(R(h)F)(s,w)$. The coefficient of $h^n$ in $G(s\varphi(hs),h)$ is
$$
\sum_{i=0}^n\sum_{\ell=0}^{n-i}
\left([X^{n-i}]\frac{(\varphi(X)-1)^\ell}{\ell!}\right)
s^{n-i+\ell}\partial_s^\ell(R_i F)(s,w).
$$
This is exactly the transfer in [the Lean endpoint module](Bornemann/Endpoint.lean). Composing both sides with the formal inverse in the cut returns the restored coefficients $R_nF$. This calculation concerns formal Taylor coefficients of smooth functions at fixed cuts.

**Shape dependence, by hand.** At any order $n$, the first column $\mathcal E_n(\tau)$ has polynomial coordinates of degree at most $n$ in $\tau$. The following check of the coefficient inputs does not use independence of derivatives of $F$.

1. In [wave equation (C)](wave-formal.md#2-elimination-without-dividing-by-the-shape) the two sources for the primary symbol carry degrees at most one and two, at delays one and two. Integrating in the symbol with zero constant preserves this filtration. The operator $T$ in (C) has the same degree bounds, so $(Tp)(0)$ has them as well. Its constant row is one. Recursive inversion and multiplication give them for the normalized secondary symbol.
2. In [the turning equation](turning-formal.md#1-statement) every explicit $\tau$ comes with a factor $X$. The coefficient multiplying the new $\varphi_j$ is $2j+3$. Induction bounds its degree by $j$, as for the Jacobian and its reciprocal. Formula (T) there preserves the degree bound because the extracted scalar coefficient at delay $d$ has degree at most $d$.
3. [The skew row recursion (B)](exterior-pullback.md#1-statement) uses products with orders adding to the target order and division by $z+y$, a shape-independent linear operation. The same degree bound holds after exponentiation. The support at each order is finite and uniform by the [weight bound](turning-formal.md#1-statement).

Now choose $n+1$ distinct rational shapes and interpolate the **pairs** in [the certificate](exterior-certificate.md#1-statement) at order $n$. The allowed products are independent of shape. The interpolated first column equals $\mathcal E_n(\tau)$ identically by the bound just proved. The second column is the unique corresponding pulled row at every rational shape. Indeed, any competing coefficients would give a relation on the sorted products. Their independence persists over $\mathbb C$ by the same maximal-cost test, or by a nonzero rational minor. Hence this interpolation supplies the same certificate over complex scalars, also at exceptional shapes where some coefficients vanish. Order zero is fixed separately.

Finally [triangular restoration](exterior-reduction.md#3-undoing-the-endpoint) subtracts transfers from lower orders. A transfer of delay $d$ has shape degree at most $d$ by the bound for $\varphi$, so restoration keeps degree at most $n$. The rational support restrictions and propagation extend as polynomial identities. In particular (1) holds for the formal data at real shapes with $1\le k\le 2n$ in the restored positive orders. This argument extends a finite polynomial identity at each order. It does not interpolate error bounds for finite matrices.

## 6. Failure tests at the scalar site and at zeros

Run the exact test with standard Python and the numerical diagnostic with NumPy and SciPy.

```sh
python -B check_bracket.py
python -B -c 'from check_bracket import shapes; shapes(7)'
python -B bracket_test.py
```

**Exact arithmetic.** [The regular check](check_bracket.py) uses the basis $1,x,\ldots,x^{n-1}$ on $(s,1)$, plus the scalar site, for $1\le n\le5$. It integrates each determinant minor by recursively removing the smallest variable and fixing the integration constant at $s=1$. It compares the answer and its polynomial derivative with the sign form, the augmented determinant, both affine updates and all the cross terms in (5). For $b=x^r(1-x)$, $0\le r\le3$, apply the density derivative at each spatial slot, retaining powers outside the original basis. The zero at the fixed upper endpoint prevents an extra boundary term.

Thirty choices of data and cut gave 372 insertion tests and 1,488 density identities, in addition to the simple zero in §2. Omitting the scalar part of $\mu$ and reversing its sign each failed on 29 of 30 choices. Reversing $v\wedge u$ failed on all 30. A further exact test interpolates each order $j$ at $0,1/j,\ldots,1$ and compares the exponential and both operator arrays to direct evaluations at $1/2,5/11,-2/3$, using a second endpoint reversion for the restored rows. The first test shape is itself a node at even orders. The regular run goes through order four and the extended run passed through seven.

**Airy data.** [The numerical diagnostic](bracket_test.py) projects onto $n$ orthonormal Legendre polynomials on $[s,s+L]$ and one scalar coordinate. In this basis $J_{i+1,i}=L/\sqrt{(2i+1)(2i+3)}$ by the Legendre integration rule, $J_{0,*}=\sqrt L$, and the other independent entries vanish. Use the actual endpoint values of these polynomials for $\epsilon$ and $(\sqrt L,0,\ldots,0,-1)$ for $\mu$. This approximates the continuum derivative by (4). It does not differentiate the projection basis as the interval moves.

For $d=n+1$ and $2k$ projected columns $V$ the insertion computation uses
$$
(-1)^{d(d-1)/2+k}\operatorname{Pf}
\begin{pmatrix}
C&I_d&V\\ -I_d&-J&0\\-V^\top&0&0
\end{pmatrix}.
$$
To see the sign, temporarily replace the lower right zero by blocks $t_i\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$. Pfaffian elimination multiplies by $\prod t_i$ and subtracts each corresponding wedge divided by $t_i$ from $C$. Taking the constant term supplies $(-1)^k$. No inverse of the base matrix is used. Compute the cut derivative by a unit update of $J$ in (4).

Independently discretize the Hankel operator on $[0,28]$ with 104 Gauss–Legendre nodes. The determinant derivative uses the diagonal of the derivative in an eigenbasis, multiplied termwise by the products of all **other** factors. At each $s=-4,-2,1/2$ test $w=-1,1,0.6+0.9i$ and the reciprocal of the largest eigenvalue of this discretization. In the last case hold that $w$ fixed during differentiation. The reciprocal is a computed zero of the finite reference, with no assertion that its rounded value is an exact zero of the continuum determinant.

| $(n,L)$ | Max absolute error in $F$ | In $F'$ | In the letter identity |
| --- | ---: | ---: | ---: |
| $(24,18)$ | $4.57\,10^{-10}$ | $7.54\,10^{-5}$ | $7.21\,10^{-3}$ |
| $(44,22)$ | $6.22\,10^{-14}$ | $1.63\,10^{-11}$ | $4.46\,10^{-9}$ |

The letter tests use $r=0,1,2$ and $P=1,e_0e_1,e_1e_2,e_0e_1e_2e_3$. The fine grid gives the following values at the three discretized zeros. Flipping the scalar sign in (4) changes the derivative by as much as $2.38$ across the full grid of weights.

| $s$ | $w$ approximately | Reference $F'$ | Absolute discrepancy in $F'$ |
| ---: | ---: | ---: | ---: |
| $-4$ | 1.005434 | 0.0193625 | $1.19\,10^{-12}$ |
| $-2$ | 1.316982 | 0.437867 | $3.80\,10^{-12}$ |
| $0.5$ | 10.29101 | 1.299757 | $1.17\,10^{-11}$ |

Finally test (1) at $\tau=1/\sqrt2$ through order four using the interpolated data. The left side uses inserted Pfaffians. For the right side, truncate the Taylor series in the cut displacement of each of the $N^2$ quadrature entries of the Hankel matrix through degree eight. Its determinant has degree at most $8N$, so $8N+1$ equally spaced samples on a circle suffice for exact coefficient extraction in exact arithmetic. The two grids use $(N,\mathrm{radius})=(54,1.15),(72,1.35)$ on $[0,24]$. Peak absolute differences at orders one through four on the finer grid were $2.84\,10^{-13},4.84\,10^{-13},4.14\,10^{-13},1.76\,10^{-12}$. Both sides share the rational coefficient construction. The numerical evaluations, truncations and roundoff give no rigorous error bounds. In particular a good approximation to the value alone can mask much larger derivative errors.

## 7. Precedents and scope

* [Rains, §8 and Lemma 8.1](https://arxiv.org/pdf/math/0006097#page=24) gives the Fredholm Pfaffian and the square identity. In his two-component series take the kernel $\operatorname{diag}(C,-J)$, where $J$ here is the sign form, distinct from his constant symplectic matrix. At $2m$ sites the interleaving sign cancels $(-1)^m$ from the second Pfaffian. This is exactly the empty-insertion series above. The finite minor computation is also a case of [Okada, Theorem 3.2 and §3](https://arxiv.org/pdf/1706.01029#page=7).
* [Occelli and Zeng, §8.4, Lemma 27](https://arxiv.org/pdf/2610.30739#page=35) is a particularly close precedent. Their derivative of a contour kernel is a wedge. A finite update gives the function plus a multiple of its derivative. They first use an invertible determinant in a tail regime. Here the differentiated form is the signed spatial moment with a scalar site. The calculation keeps arbitrary insertions and proves (5) at zeros directly. Affinity in the derivative direction should be treated as known.
* [Bär, Lemma 1](https://arxiv.org/pdf/2008.04247#page=8) differentiates a finite Pfaffian by the Pfaffian adjugate, valid also at singular matrices. [TorchPfaffian](https://github.com/MatchCake/TorchPfaffian) describes singular gradients in public software. The special simplification in (4) comes from the order of the scalar site.
* The [LUE to LOE notebook](https://github.com/Frederik-Alexander/twclosure/blob/58c9cb759814ebc0a9fbf0b0dc9fd1fc8ed977e5/examples/06_lue_to_loe.ipynb) accompanying [Alexander and Bornemann](https://arxiv.org/abs/2612.24577) also treats orthogonal corrections. Its unitary calculation runs through order three. The orthogonal step invokes superposition and assumes (4.9) and (4.17) of [Bornemann I](https://doi.org/10.1007/s00365-026-09741-y). Those assumptions and the scope of the notebook matter in comparing with an all-orders bracket rule.
* [Adler and van Moerbeke, Theorem 1.1 and Appendix](https://arxiv.org/pdf/math-ph/0009001#page=37) relate changes of variables to endpoint vector fields in matrix integrals. [Bothner and Jaconelli, §3](https://arxiv.org/pdf/2511.23362#page=4) treat Hankel composition Fredholm Pfaffians. [Chen and Scuseria, (8)–(10)](https://arxiv.org/pdf/2304.13780#page=2) discuss the larger Pfaffian for inserted operators when overlaps may vanish, in the nonorthogonal Wick setting.

The contribution sought here is an independent check of the specific bordered Airy evaluation and its link to the rational certificates. No priority claim. The analytic proof, including the interpolation argument, is by hand. This audit does not establish uniform wave estimates, the finite ensemble identifications or the complete claims around [Bornemann III, Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=16). The reference concerns classical white ensembles before column normalization. Neither these quadratures nor the formal identities give a small-sample guarantee for PCA.
