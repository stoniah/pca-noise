# Reducing real Wishart edge corrections to derivatives at every order

**Candidate hand proof · 30 December 2026**

[Finite count law](edge-count.md) · [Normalization proof](wave-symbol.md) · [First two orders by hand](edge-linear.md) · [Exact algorithm](check_exterior.py) · [Finite experiment](exterior_test.py) · [Contour audit and sharpness](edge-contour.md)

**Formal update, 31 December.** [The coefficient proofs](exterior-profile.md) construct (2), verify the border and the pair coefficients in (4), and prove the weight induction after (6) given the scalar and skew recurrences. The [turning coordinate proof](turning-formal.md) now constructs (6), derives both transformed bounds and proves every [solvability test](Bornemann/Compatibility.lean) for the canonical symbols. [Exact calculations](check_pulled.py) test the transformed data at finite orders.

The [linear form hypothesis in Bornemann III, Section 3.4](https://arxiv.org/pdf/2506.18673#page=15) predicts that a correction computed from a matrix kernel can be obtained by differentiating a single limiting function. The earlier argument through order two used a cancellation that fails for general terms in the sixth derivative. The approach here keeps all the mixed derivatives. Its key step is that infinitesimal changes of the integration variable generate a basis of the relevant exterior algebra.

## 1. Statement and scope

Take the real white Wishart matrix of [the counting note](edge-count.md#1-statement) with integer dimensions $n\ge N$, $N/n$ bounded away from zero. Use its half-unit centering and scaling, expansion parameter $h$ and shape parameter $\tau$. Write $R_n$ for either the signed auxiliary combination $G_n(s,w)$, $-1\le w\le1$, or the ordinary count generating function $C_n(s,z)$, $0\le z\le1$. Let $R$ be its corresponding limit in [the corrected formula (1)](edge-count.md#1-statement).

**Claim.** There are polynomials $P_{jk}\in\mathbb Q[s,\tau]$, of degree at most $j$ in $\tau$, common to both parities, both functions and all values of their count parameters, with
$$
R_n=R+\sum_{j=1}^m h^j\sum_{k=1}^{2j} P_{jk}(s,\tau)\,\partial_s^k R
      +O_{m,s_0}(h^{m+1}e^{-s}),\qquad s\ge s_0 .
\tag{1}
$$
This holds for every fixed $m$ and lower bound $s_0$, including any fixed number of $s$ and parameter derivatives in the indicated variables. Consequently the same operators work for each fixed count and the CDF of each fixed largest eigenvalue in rank order. For the special choices $w=\pm1$ the undifferentiated [whole-line remainder](edge-wave.md#1-statement) also applies.

This would establish the linear form to all orders for the indicated Laguerre model. It uses [Bornemann's scalar wave expansion](https://arxiv.org/pdf/2503.12644#page=19), the [finite skew inverse](wave-gap.md), the [trace norm expansion and Airy factorization](edge-count.md), and [the two profile normalizations](wave-symbol.md). The argument concerns the Gaussian reference before column normalization. It does not cover diverging aspect ratios, arbitrary real Laguerre exponents, the Gaussian orthogonal ensemble, a growing eigenvalue index or uniform ordinary $\xi$ derivatives of the separate branches $w=\pm\sqrt{\xi}$ at zero. A [second argument](edge-contour.md) checks the linear reduction by contour integration and gives $P_{j,2j}=((\tau-3)/5)^j/j!$ for the common parameter family. A [later argument](edge-entire.md#1-models-centering-and-claims) explains how the comparable-dimension algebra here can be used once a separate uniform count expansion is available.

## 2. An alternating functional

Fix real $|w|\le1$. Let $a=\operatorname{Ai}$ and use the square root $\Phi_s$ of [the augmented determinant](edge-linear.md#2-a-functional-of-skew-data) as a function of its skew data. At the Airy point these data and the vectors used below are
$$
\mathcal K_0=\begin{pmatrix}w^2D_0&-wa\\wa^\top&0\end{pmatrix},
\quad D_0=a'\diamond a-a\diamond a',\qquad
U_i=(w a^{(i)},\mathbf 1_{i=0}).
$$
Here $u\diamond v=\int_0^\infty u(x+t)v(y+t)\,dt$. Denote the abstract exterior generators by $e_i$, $i\ge0$. For an even exterior monomial define $[\,\cdot\,]_s$ by
$$
[e_{i_1}\cdots e_{i_{2l}}]_s=
\Phi_s^{(l)}(\mathcal K_0)
   [U_{i_1}\wedge U_{i_2},\ldots,U_{i_{2l-1}}\wedge U_{i_{2l}}],
\qquad [1]_s=F(s,w)=\det(I-wH_s),
$$
with $H_s(x,y)=a(s+x+y)$ on the positive half-line. The derivative here is the symmetric multilinear derivative with no factorial. This definition is alternating in **all** slots. It vanishes when two vector arguments coincide, within one pair by skewness and across pairs by the [affine Pfaffian property](edge-linear.md#2-a-functional-of-skew-data). Polarization gives alternation. In particular it works even for dependent vectors.

Represent a skew correction by a bivector $V$ using $e_i e_j\mapsto U_i\wedge U_j$. The Taylor expansion of $\Phi_s$ about $\mathcal K_0$ is then $[\exp V]_s$, interpreted formally when $V$ starts at positive order. [Formula (3) of the normalization proof](wave-symbol.md#1-what-must-be-proved) gives exactly this representation for the Wishart corrections, including the border.

## 3. Changes of variable and their leading terms

For integer $r\ge0$ use the infinitesimal density pullback $\mathcal L_r u=(x^r u)'$, acting in both variables of a kernel and leaving a scalar coordinate unchanged under finite pullback. With the [Airy symbol](wave-symbol.md#1-what-must-be-proved) $a^{(i)}\leftrightarrow z^i$, put $M=z^2-\partial_z$. The corresponding derivation $\delta_r$ of exterior products replaces a single $e_i$ in turn by the linear combination with symbol $z M^r z^i$. This has zero constant term, as required for the scalar coordinate.

**The variation of the base.** Write $W_r$ for the bivector representing $\mathcal L_r\mathcal K_0$. Here and below a bivector $e_i e_j$ has two-variable symbol $z^i v^j-z^j v^i$. With $R_r(z)=zM^r1$, $S_r(z)=zM^r z$ one obtains
$$
(z+v)W_r=R_r(z)v-zR_r(v)+S_r(v)-S_r(z)+rW_{r-1}.
\tag{2}
$$
Omit the last term at zero. Indeed $\nabla=\partial_x+\partial_y$ sends $D_0$ to $a\wedge a'$ and $[\nabla,\mathcal L_r]=r\mathcal L_{r-1}$. A decaying kernel is determined by its simultaneous derivative.

For existence, sum (2) with weights $t^r/r!$. Define $A(z)=\exp(tz^2-t^2 z+t^3/3)$, so $\sum R_r(z)t^r/r!=z A(z)$ and $\sum S_r(z)t^r/r!=(z-t)z A(z)$ by the equation $\partial_t u=Mu$. The result is
$$
\sum_{r\ge0}W_r\frac{t^r}{r!}=
\frac{(v-z+t)z A(z)+(v-z-t)v A(v)}{z+v-t}.
\tag{3}
$$
The numerator vanishes at $v=t-z$ because $A(t-z)=A(z)$. Polynomial division coefficientwise is justified by subtracting the value at $v=t-z$ from each power of $v$ and dividing that difference by $v-(t-z)$. At $z=0$ the quotient is $v A(v)$, exactly the border variation. The resulting finite sums decay along simultaneous translation, verifying (2) also as a kernel identity.

Give $e_i$ weight $i$, extended additively. From (2) the maximum weight of $W_r$ is $m=2r+1$. Its top polynomial is $(v-z)(z^m+v^m)/(z+v)$. Thus the operator
$$
Q_r P=W_r P+\delta_r P
$$
raises weight by at most $m$. Its part raising weight by exactly $m$ is
$$
B_m=\sum_{i\ge0} E_{i+m} I_i
   + E_0 E_m+2\sum_{j=1}^{(m-1)/2}(-1)^j E_j E_{m-j},
\tag{4}
$$
where $E_i$ denotes exterior multiplication on the left by $e_i$ and $I_i$ contraction with its dual. The first sum is finite on each monomial.

**Endpoint identity.** For any fixed even exterior polynomial $P$ with constant coefficients,
$$
[Q_r P]_s=s^r\,\partial_s[P]_s .
\tag{5}
$$
Pull back the base and every variation vector by the same increasing coordinate change with first velocity $x^r$. By [change of variables in the skew determinant](edge-linear.md#2-a-functional-of-skew-data) the value is the bracket at the moved endpoint. Differentiating the base adds $W_r$, and differentiating the directions gives $\delta_r$. To realize the infinitesimal change globally, integrate the positive derivative $1+t r x^{r-1}+t^2 r^2x^{2r-2}$ for $r\ge1$ with origin fixed, and use translation for $r=0$. Derivatives at zero pass through the quadratures by polynomial bounds and Airy decay. Since the coefficients of $Q_r$ are constant in $s$, products give compositions of $s^r\partial_s$ in the same order.

## 4. Why these products span

The [Lean proof](exterior-modes.md) constructs the neutral modes on the full rational exterior algebra. It proves the shift and central commutators, the action (4), exact mass and linear independence. It uses lowering and extraction of the scalar part directly. The [dimension count](exterior-certificate.md#2-completing-the-leading-span) is also checked in Lean. Adjoint identification remains a hand argument.

The [Schur function comparison](schur-bridge.md#2-the-leading-spanning-assertion) gives a shorter proof of the spanning step. Each increasing word corresponds to a Schur $P$-function and $B_m$ acts by multiplication by the odd power sum. [The full operators](schur-bridge.md#3-all-lower-terms-and-earlier-w-operators) also have an expression in earlier $W$-operators. The following adjoint calculation is a separate check on the normalization.

This is the neutral fermion form of the type B boson–fermion correspondence. See [Wang and Li, Section 2](https://arxiv.org/pdf/1807.02259#page=3). We give the normalization check since the scalar coordinate affects the first term of the skew variation.

Give ordered exterior monomials an orthogonal inner product with squared norm $2^{-p}$ for $p$ **positive** indices. On the full exterior algebra set
$$
\psi_j=E_j,\quad \psi_{-j}=\tfrac12(-1)^{j+1}I_j\quad(j>0),
\qquad \psi_0=(E_0-I_0)/2 .
$$
For positive odd $m$ we have
$$
[B_m,\psi_j]=\psi_{j+m},\qquad [B_m^\dagger,\psi_j]=\psi_{j-m}.
$$
Indeed $[B_m,E_i]=E_{i+m}$ for $i\ge0$, $[B_m,I_0]=-E_m$, and for $i>0$ the commutator with $I_i$ is $-I_{i-m}$ if $i>m$, $E_0-I_0$ if $i=m$, and $-2(-1)^i E_{m-i}$ if $i<m$. These follow from $I_i E_j+E_j I_i=\mathbf 1_{i=j}$. Adjointing uses $\psi_j^\dagger=(-1)^{j+1}\psi_{-j}$ including at zero.

Consequently $[B_m,B_l]$ and $[B_m^\dagger,B_l]$ commute with every $\psi_j$. They are scalar on the even part. They preserve parity and send $1$ to an even vector killed by every positive-index contraction, hence a multiple of $1$. Products of the $\psi_j$ acting on $1$ generate all even monomials, inserting $\psi_0$ first if a zero index is needed. By weights and (4),
$$
[B_m,B_l]=0,\qquad
[B_m^\dagger,B_l]=\mathbf 1_{m=l}\,m/2 .
$$
In the second formula the nonzero scalar is $\|B_m1\|^2=1/2+(m-1)/2$. The ordered products $\prod B_m^{a_m}1$ are therefore orthogonal with squared norms $\prod a_m!(m/2)^{a_m}$ by commuting the adjoints to the right, where they kill $1$.

At weight $d$ these products are indexed by partitions into odd parts. The even monomials are indexed by partitions into distinct positive parts, since the zero index is forced by parity. The counts agree by $\prod_{j\ge1}(1+t^j)=\prod_{m\ {\rm odd}>0}(1-t^m)^{-1}$. This proves the basis assertion. Replace $B_m$ by $Q_{(m-1)/2}$ in each ordered product. The leading parts just computed are unchanged, so subtraction in descending weight expresses every even polynomial of weight at most $d$ in the new products with total weight at most $d$. This uses only rational arithmetic.

By (5) its bracket thus reduces to polynomial multiples of $F,\partial_s F,\ldots,\partial_s^d F$. If the input has no scalar component there is no undifferentiated $F$. Indeed the nonempty products have no scalar component and their differential operators end in a derivative. In particular the disjoint pairs in the sixth derivative are retained by the exterior product.

## 5. Cutting the order from five times the index to twice the index

The raw input of order $j$ has weight at most $5j$. To get the desired bound make one common change of coordinates **before** the basis reduction. In this section all coordinate identities for series are formal to arbitrary finite order. The coordinate itself is the classical Airy turning-point coordinate, used for the unitary Wishart kernel in [Bornemann I (3.13), Lemma 3.2](https://arxiv.org/pdf/2403.07628#page=22). We use the inverse direction, acting on a skew density and its border. The step to verify is the all-orders weight estimate.

Take $\psi(x)=x\varphi(hx)$ with $\varphi(0)=1$ solving
$$
(\psi')^2\frac{\psi+h\psi^2}{(1+\tau h\psi)^2}=x.
\tag{6}
$$
After dividing by $x$ the coefficient of a new $\varphi_j$ at order $j$ is $2j+3$. Thus there is a unique series over $\mathbb Q[\tau]$. Truncate at the desired order and add $C x(hx)^{2L}$ with $2L$ larger than that order. For $C$ sufficiently large the derivative is at least $1/2$ everywhere, since it is already positive near $hx=0$. The inverse exists and its Taylor series at fixed argument agrees to the needed order. This construction allows (5) and the finite pullback identity to be used on true half-lines. All coefficient identifications are at fixed threshold using the truncated Airy profiles. Derivatives of the changed Airy integrals have polynomial factors times decay at infinity. Uniformity of the final expansion comes from the already established determinant expansion. A [bounded-slope cutoff](edge-endpoint.md#5-a-change-of-variables-with-uniform-control-in-both-directions) also gives a direct uniform proof in both directions.

**Profiles.** Put $y=(1+\tau h x)f$ and $Y=y(\psi)/\sqrt{\psi'}$. The scaled equation in [the normalization proof](wave-symbol.md#3-exact-initial-values-and-the-tilted-comparison) gives
$$
Y''-xY=h^2 b_*(hx)Y .
$$
Indeed the remaining potential is
$$
-\frac{\tau^2 h^2(\psi')^2}{4(1+\tau h\psi)^2}
-\frac{\psi'''}{2\psi'}+\frac{3(\psi'')^2}{4(\psi')^2}.
$$
This is $h^2$ times a series in $hx$. The coefficients of $Y$ have polynomial Airy symbols by Taylor expansion. Their degrees are at most $2j$ at order $j$. For induction, each source $x^r Y_{j-2-r}$ has weight at most $2j-4$. Inverting $\partial_x^2-x$ amounts to integrating its symbol once and allowing a constant. Orders zero and one have constant symbols. Consequently
$$
\tilde f=\psi' f(\psi),\qquad \tilde q=\psi' q(\psi)
$$
also have weights at most $2j$, since the extra factors are series in $hx$ and nonnegative powers of $h$ by the explicit multiplier for $q$.

**Kernel.** The [Lean proof for the density flow](exterior-pullback.md) derives (7) and its divisibility from [the original mixed identity](wave-symbol.md#1-what-must-be-proved). The [formal Taylor proof](turning-formal.md#3-a-direct-equation-for-the-substituted-profile) retains a first derivative to give the same weight bound directly for the substituted symbols. The [endpoint audit](edge-endpoint.md#6-identifying-the-actual-skew-rows-and-moving-the-cut) supplies a hand proof of the analytic passage at comparable integer dimensions, using (7) for the actual densities and uniqueness by decay. [The second coefficient](edge-endpoint.md#1-an-exact-test-using-just-the-second-coefficient) detects a wrong result if the kernel is rebuilt by translating the new profiles together.

Pull the augmented skew data back by $\psi$, obtaining interior $\tilde D=\psi'(x)\psi'(y)D(\psi(x),\psi(y))$ before the factor $w^2$. All its positive-order corrections are still finite bivectors with the correct borders. To see this explicitly, for any formal polynomial-coefficient coordinate series starting at the identity, the $h$ derivative of its pullback of fixed data equals the density Lie derivative of the pulled data with velocity $\partial_h\psi/\psi'$. This follows from the chain rule. Each velocity coefficient is polynomial in $x$, so (2) and the vector rule for $\delta_r$ prove preservation inductively, also on each individual original coefficient.

To bound their weights use the simultaneous derivative in the original coordinates, pulled back to the new ones. Write $\mathcal L_X$ for the two-variable density derivative with velocity $X$. Then
$$
\mathcal L_{1/\psi'}\tilde D=\tilde q\wedge(\tilde f/\psi')' .
\tag{7}
$$
In fact the two derivative terms cancel their respective Jacobians before acting. The right side at order $j$ has weight at most $2j+1$. The reciprocal Jacobian has the form $1+\sum_{r\ge1} b_r h^r x^r$. At order $j>0$, move all positive-order velocity contributions to the right. For $r<j$ their weight is at most $2(j-r)+2r+1$ by induction and the vector rule. For $r=j$ use $W_j$ from (2). The remaining left side is $\nabla\tilde D_j$, multiplication of its symbol by $z+v$. Therefore $\tilde D_j$ has weight at most $2j$. This calculation can be done at $w=1$ before restoring the factors $w^2,w$, so nothing is lost at $w=0$.

[Formal proof and hypotheses](exterior-reduction.md) cover the exponential and the inverse endpoint. The [sorted certificate proof](exterior-certificate.md) constructs the full exterior action and proves the leading span over the rationals. Its formal bounds hold without (5). The [bracket audit](exterior-bracket.md#3-checking-the-differential-rule-on-two-sites) verifies (5) by hand using the derivative of the signed moment form, including when the base determinant vanishes.

**Conclusion.** The coefficient at order $j$ in the exterior exponential of the pulled correction has weight at most $2j$, by addition of weights. Apply Section 4. Undoing the change of endpoint requires evaluating the resulting series at $\psi^{-1}(s)=s+O(h)$. A term from order $l$ contributes at most $j-l$ additional derivatives at order $j$. Thus the order is bounded by $2l+j-l\le2j$, and positive orders still have no undifferentiated term. This proves the claimed linear form over $\mathbb Q[s,\tau]$ independently of $w$.

For the degree in $\tau$, a coefficient of order $j$ in (6) has degree at most $j$ by the same recursion, and this bound persists under inversion and composition. The original symbols have this bound by [the wave recurrence](wave-symbol.md#4-computing-the-wave-without-its-normalization-integrals). All basis operations are independent of $\tau$. Finally the [ordinary count combination](edge-count.md#4-branches-derivatives-and-extraction) commutes with the threshold operators. This yields (1).

## 6. Uniqueness for the whole family

A [finite separation argument](schur-bridge.md#5-why-equality-on-the-tests-determines-the-operator) now gives an alternative using only the first $d+1$ auxiliary coefficients for operators of order at most $d$. It uses the right tail of their scalar integrals.

One detail matters for comparing algorithms. The reduction before the coordinate change appears to allow derivatives through order $5j$. Could a different representation of the same functions be hiding the cancellation? There is **no** nonzero differential operator with polynomial coefficients in $s$, independent of $w$, annihilating the entire family $F(s,w)$ on the real line.

Suppose such an operator exists. On a sufficiently far left open half-line its leading coefficient has no zeros. All the solutions there span a finite-dimensional space, so the products
$$
F(s,w)F(s,-w)=\det(I-w^2 H_s^2)
$$
also lie in a fixed finite-dimensional space as $w$ varies. So do their Taylor coefficients at zero. For instance, evaluate at finitely many $s$ separating a basis to express the coordinates as analytic functions of $w$.

But $H_s$ is self-adjoint and trace class, with norm less than one since $F(s,w)$ is nonzero for every real $|w|\le1$. The sum $T$ of the eigenvalues of $H_s^2$ satisfies
$$
T=\int_s^\infty (u-s)a(u)^2\,du\longrightarrow\infty\qquad (s\to-\infty)
$$
by restricting to $[0,1]$. The coefficient of $(-w^2)^k$ is the $k$th elementary symmetric sum, which is $T^k/k!+O_k(T^{k-1})$ for each fixed $k\ge1$. Indeed the terms with a repeated index in the ordered product sum are bounded by $\binom{k}{2}T^{k-2}\operatorname{tr}H_s^4$ for $k\ge2$ and $\operatorname{tr}H_s^4\le T$. These coefficients are linearly independent by their distinct growth rates, a contradiction.

Thus at every $\tau$ the two algorithms have identical differential operators after collecting powers, including vanishing of the excess derivatives in the larger calculation. The same uniqueness holds for the whole ordinary count family. An annihilator on $0\le z\le1$ extends to negative $z$ by the analyticity of [formula (1)](edge-count.md#1-statement) in $z$ and of its $s$ derivatives. The combinations at $z$ and $-z$ recover both branches for $0<z<1$. This argument varies the parameter. It leaves independence at a **single** parameter and solvability of a particular algebraic matching system undecided. Compare the independence issue in [Bornemann III, Section 1.3](https://arxiv.org/pdf/2506.18673#page=7).

## 7. Tests and prior work

The [standard Python calculation](check_exterior.py) deliberately **omits** (6). It uses the larger, untransformed exterior space and checks whether derivatives above $2j$ actually cancel. It generates the exact profiles, divides by $z+v$, exponentiates by the power-series recurrence and reduces by the orthogonal top parts in descending weight. It checks those inner products through weight 25. As a separate necessary test, differentiating the result once at $w=0$ must reproduce the integrated profile from [the odd-count identity](edge-count.md#4-branches-derivatives-and-extraction).

Run `python3 -B check_exterior.py`. Substitution of $\tau=0,1/4,1/2,3/4,1$ into [Bornemann III, Table 2](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=5) gives the same rational operators through order four. Five points suffice at those degrees. The script stores fingerprints of the independently evaluated table with the serialization specified in the code. Zero is a polynomial check only. Order five for square shape has 27 nonzero monomials. The tests do not establish the general theorem.

**A failed check that mattered.** [The nonsquare experiment](exterior_test.py) computes the ordinary polynomial $\mathbb E z^K$ at $z=3/5$ directly from ordered incomplete-gamma moments, multiplying each upper root by $z$. In each pair integral the lower, cross and upper pieces enter with weights $1,z,z^2$. The first comparison with the previous count formula missed by about $0.40$ at $s=-1$ even at $128\times64$. It exposed the missing $-1$ in the numerator of [the corrected formula](edge-count.md#1-statement). The correct combination is $3/4$ of the $w=4/5$ law and $1/4$ of the $w=-4/5$ law. The test retains the wrong formula as a negative control.

Run `python3 -B exterior_test.py` with NumPy, SciPy and mpmath. At each shape the finite computation at $90+N$ and $135+N$ digits agreed within $10^{-22}$. The comparison uses six rational shape nodes to evaluate the predicted operators by interpolation through order five and separately differentiates the Airy Hankel determinant on 84 and 116 quadrature nodes. Below are signed errors, finite minus approximation, at $s=-1$.

| Dimensions | Limit alone | Through order 2 | Through order 4 | Through order 5 |
|---|---:|---:|---:|---:|
| $16\times8$ | $-1.752\,10^{-3}$ | $-9.018\,10^{-5}$ | $2.350\,10^{-6}$ | $4.176\,10^{-7}$ |
| $62\times31$ | $-4.452\,10^{-4}$ | $-5.068\,10^{-6}$ | $1.925\,10^{-8}$ | $1.316\,10^{-9}$ |
| $128\times64$ | $-2.375\,10^{-4}$ | $-1.141\,10^{-6}$ | $1.621\,10^{-9}$ | $6.517\,10^{-11}$ |

The errors need not decrease at every step. At $s=0$, $16\times8$, the absolute error rose from $3.58\,10^{-6}$ to $5.78\,10^{-6}$ between orders two and three. These are numerical diagnostics without certified rounding bounds.

**Attribution.** [Bornemann I, Section 4.3](https://link.springer.com/article/10.1007/s00365-026-09741-y) and [III, Theorem 3.4](https://arxiv.org/pdf/2506.18673#page=16) supply the prediction and low-order formulas. The Heisenberg basis itself is classical. See [Wang and Li](https://arxiv.org/abs/1807.02259) for the neutral fermion conventions and Pfaffian processes. [Virasoro constraints for matrix integrals](https://arxiv.org/pdf/math/0010135#page=26) are a close precedent for converting changes of variables into endpoint operators. [Alexander and Bornemann](https://arxiv.org/abs/2612.24577) give a computational method for unitary kernels. A particularly close precedent is the [LUE-to-LOE notebook](https://github.com/Frederik-Alexander/twclosure/blob/58c9cb759814ebc0a9fbf0b0dc9fd1fc8ed977e5/examples/06_lue_to_loe.ipynb) in the associated repository. Section 2 assumes Bornemann I (4.9) and (4.17) to reconstruct the first three LOE corrections by superposition. Its [finite numerical check](https://github.com/Frederik-Alexander/twclosure/blob/58c9cb759814ebc0a9fbf0b0dc9fd1fc8ed977e5/code/twclosure/orthogonal.py) also uses skew moments and the Airy operator. The argument here aims to justify the structural assumptions in the specified Laguerre case. The points needing further scrutiny are the two-parity normalization, the particular lower-weight perturbation of the neutral fermion operators in (2)–(5), and the bound after the change of coordinates. No priority claim is made. The [Lean results](exterior-profile.md) cover specific coefficient steps. The full analytic argument remains under review.
