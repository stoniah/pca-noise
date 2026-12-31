# A contour reduction for real Wishart corrections

**Hand proof under review · 30 December 2026**

[Original exterior argument](edge-exterior.md) · [Normalization](wave-symbol.md) · [Exact comparison](check_contour.py) · [Finite probabilities](contour_test.py)

**Relationship between the proofs.** The [Schur function comparison](schur-bridge.md) identifies the ratio in (7) with the exterior exponential in another basis, including the zero node. It gives a hand proof that both reductions return identical operators on every finite even word, and that (9) is independent of reduction order. The contour derivation below avoids assuming the neutral fermion basis theorem. The implementations are separate, with a common algebraic explanation for their agreement.

The delicate algebraic step in [the earlier proof](edge-exterior.md#4-why-these-products-span) uses a zero mode, commutators and a basis of exterior products. Here we replace that step by a scalar integral at each power of the count parameter. The last coordinate becomes an extra variable **equal to zero**. A cancellation at opposite variables keeps only odd power sums. Integration by parts then gives a triangular recursion down to threshold derivatives.

This route also determines the highest derivatives at every order, so the order bound in the earlier argument can be tested for sharpness.

## 1. Statement

Use [the counting conventions and corrected ordinary generating function](edge-count.md#1-statement) for an $n\times N$ standard real Gaussian matrix with $N/n$ bounded away from zero and at most one. Under the [half-unit centering and scaling](edge-wave.md#1-statement) write $F(s,w)=\det(I-wH_s)$, $H_s(x,y)=\operatorname{Ai}(s+x+y)$ on $[0,\infty)$. For the auxiliary law $G_n(s,w)$ the coefficient of $h^j$ is
$$
\sum_{k=1}^{2j} P_{jk}(s,\tau)\,\partial_s^k F(s,w),
\quad P_{jk}\in\mathbb Q[s,\tau].
$$
The operators apply unchanged to the ordinary generating function and each fixed count or fixed top eigenvalue. The remainder and parameter restrictions are exactly [those of the original statement](edge-exterior.md#1-statement-and-scope).

Put
$$
c=\frac{1-2\tau}{5},\qquad d=\frac{\tau-3}{5},\qquad
b=-\frac{2(4\tau^2+26\tau-39)}{175}.
$$
**Highest derivatives.** For every $j\ge1$,
$$
\begin{aligned}
P_{j,2j}&=\frac{d^j}{j!},\\
P_{j,2j-1}&=c s^2\,\frac{d^{j-1}}{(j-1)!},\\
P_{j,2j-2}&=(bs+c^2s^4/2)\frac{d^{j-2}}{(j-2)!}\qquad(j\ge2).
\end{aligned}
\tag{1}
$$
In particular the bound $2j$ is sharp for an operator common to the count family, by [the uniqueness argument](edge-exterior.md#6-uniqueness-for-the-whole-family), since $d$ never vanishes in this model. This does not decide the minimal order for one fixed count parameter.

For $0\le r\le j$ we also have
$$
\deg_s P_{j,2j-r}\le 2r,\qquad
[s^{2r}]P_{j,2j-r}=\frac{c^r d^{j-r}}{r!(j-r)!}.
\tag{2}
$$
A zero coefficient at $\tau=1/2$ is allowed. All powers $s^p$ appearing in $P_{jk}$ satisfy $2p+k\equiv 2j\pmod3$.

**Shared dependencies.** We retain the [finite determinant](edge-count.md#2-the-exact-finite-determinant), [wave and trace norm expansions](edge-wave.md#3-fixed-lower-endpoint-including-derivatives) and [two normalizations](wave-symbol.md). The coordinate is [Bornemann I (3.13)](https://arxiv.org/pdf/2403.07628#page=22) in inverse form. The algebra from the normalized profiles to the differential operators below uses no exterior basis theorem. A second proof of this step does not independently certify the shared inputs.

## 2. Airy contour and density change

Use the vertical line $\Gamma=1+i\mathbb R$ oriented upward and the measure
$$
d\nu_x(z)=\exp(z^3/3-xz)\,\frac{dz}{2\pi i}.
$$
By [Airy inversion](https://dlmf.nist.gov/9.5.E4), integrating $1$ gives $a(x)=\operatorname{Ai}(x)$. For a polynomial integrand the rules are
$$
\partial_x\mapsto-z,\qquad x\mapsto M_z=z^2+\partial_z.
$$
The second rule follows from integration by parts. The signs differ from the [derivative symbol](wave-symbol.md#1-what-must-be-proved) because here $z$ encodes **minus** a derivative. Write $p(z),q(z)$ for the contour symbols of the two wave profiles, coefficientwise in $h$. Then
$$
p(0)=q(0)=1,\qquad p(z)q(-z)+q(z)p(-z)=2.
$$
Before multiplication by $w^2$ the interior skew kernel $D=f'\diamond q-q\diamond f'$ in [the skew data](edge-linear.md#2-a-functional-of-skew-data) has two-variable integrand
$$
K(z,v)=\frac{q(z)v p(v)-z p(z)q(v)}{z+v},
\qquad S(z,v)=K_0(z,v)=\frac{v-z}{z+v}.
$$
Indeed the common translation integral gives $1/(z+v)$. Thus $K-S$ is polynomial at each order and $K(0,v)=p(v)$. The latter identity encodes the border.

**Transform.** Use the density pullback $x\mapsto\psi(x)=x\varphi(hx)$ with $\varphi(0)=1$, $J(T)=(T\varphi(T))'$, $T=h x$, and
$$
J^2\varphi(1+T\varphi)=(1+\tau T\varphi)^2.
\tag{3}
$$
The coefficient multiplying each new $\varphi_l$ is $2l+3$. Use tildes for the transformed quantities, so $\tilde f=\psi' f(\psi)$, $\tilde q=\psi' q(\psi)$ and $\tilde D$ carries both Jacobians. For a finite jet the change can be made globally increasing by adding $C x(hx)^{2L}$ beyond the jet with $C$ sufficiently large. Its derivative is at least $1/2$ by positivity near $hx=0$ and polynomial domination outside. The determinant at endpoint $s$ then uses the transformed data at $\chi(s)=\psi^{-1}(s)$, by the density substitution. We need the changes only at fixed thresholds and on Airy coefficients, where polynomial derivatives of all these integrals are dominated by the decay. Uniform errors come from the original determinant expansion.

We check preservation of the polynomial correction and the border directly on the contour. For velocity $x^r$ the density derivative is $-zM_z^r$ on one variable, and the sum of the two such operators on a kernel. The only possible poles in the positive-order terms come from acting on $S$. With $A_t(z)=\exp(tz^2+t^2z+t^3/3)$,
$$
(z e^{t M_z}+v e^{t M_v})S
=\frac{z A_t(z)(v-z-t)+v A_t(v)(v-z+t)}{v+z+t}.
\tag{4}
$$
This uses $e^{t M_z}u=A_t(z)u(z+t)$ as a formal identity. The numerator vanishes at $v=-z-t$, since $A_t(-z-t)=A_t(z)$. Dividing differences of powers of $v$ gives polynomial coefficients of the quotient. At $z=0$ it equals $v A_t(v)$. This is precisely the matching border rule, with an overall minus for the density derivative. On a polynomial the term with factor $z$ vanishes at zero and the other term acts on the border. Since the derivative of a pullback of fixed data is its density derivative with velocity $(\partial_h\psi)/\psi'$, a polynomial at each order, induction applies to every initial coefficient. In particular
$$
\tilde K=S+\sum_{j\ge1}h^j K_j,\qquad K_j\ \text{polynomial},\qquad
\tilde K(0,v)=\tilde p(v),\quad\tilde p(0)=1.
$$
In expressions such as $S(0,v)$ the value means substitution as a rational function of $v$. No value of $S(0,0)$ is used.

**Degree check.** Write $Y=(1+\tau h\psi)f(\psi)/\sqrt{J}$, viewing $J$ at $T=hx$. The [Laguerre equation](wave-symbol.md#3-exact-initial-values-and-the-tilted-comparison) and (3) give
$$
(\partial_x^2-x)Y=h^2 U(T)Y,\qquad
U=-\frac{\tau^2J^2}{4(1+\tau T\varphi)^2}
 -\frac{J''}{2J}+\frac{3(J')^2}{4J^2},
\tag{5}
$$
where primes on $J$ are in $T$. Since the left side acts as $-\partial_z$ on symbols, the coefficient $Y_j$ has degree at most $2j-3$ for $j\ge2$. Indeed each source $x^lY_{j-2-l}$ has degree at most $2j-4$. The integration constants are allowed here. At orders zero and one $Y$ has constant symbols, respectively $1$ and $0$, the latter from $\tilde p(0)=1$ and $M_z1=z^2$. Multiplication by
$$
A(T)=\frac{J^{3/2}}{1+\tau T\varphi},\qquad
L(T)=\frac{1+(2-\tau)T\varphi}{1+\tau T\varphi}
$$
gives $\tilde f=A Y$ and, up to terms three orders lower in degree, $\tilde q=L\tilde f$. Precisely, the multiplier for $\tilde q$ is $(L+\tau^3h^3/(2(1+\tau T\varphi)))/g$ with $g=1+O(h^3)$ as in [the scalar normalization](wave-symbol.md#4-computing-the-wave-without-its-normalization-integrals). Both transformed profile symbols have degree at most $2j$ at order $j$.

Put $1/J=\sum_l b_l T^l$ and $R_z=\sum_l b_l h^l M_z^l$. The simultaneous derivative equation for $D$ after the coordinate change is
$$
(z R_z+v R_v)\tilde K
=\tilde q(z)\,v R_v\tilde p(v)-z R_z\tilde p(z)\,\tilde q(v).
\tag{6}
$$
In fact the velocity corresponding to unit translation in the old variables is $1/J$, and the pulled-back derivative of the first profile is $(\tilde f/J)'$. These identities hold at the symbol level. One can also infer equality of the integrands from injectivity of Fourier inversion after factoring out $e^{-x-y}$ on the vertical lines. The equalities of kernels hold for all real arguments.

The right side of (6) at order $j$ has degree at most $2j+1$. The positive-order velocity terms on the left have this bound by induction, including their action on $S$ by (4). Dividing by $z+v$ gives $\deg K_j\le 2j$.

For the grading modulo three, $M_z$ raises degree by two or lowers by one. The order-$j$ symbols of both profiles have degrees $2j\bmod3$. This follows already before pullback from [the wave recurrence](wave-symbol.md#4-computing-the-wave-without-its-normalization-integrals), since integrating in the derivative variable raises degree by one and the scalar $g$ contains only $h^{3l}$. In the Taylor expansion of a density pullback, each factor $h^l x^{l+1}$ from the coordinate shift comes with one derivative, giving degree $2l+3\bmod3$ relative to the input. Jacobian terms have the same grading. Thus (6) gives degrees $2j\bmod3$ also for $K_j$, assigning degree zero to $S$.

## 3. Scalar integral for each count coefficient

Let $m$ now denote the power of $w$ in the auxiliary law. For $m$ nodes $Z=(z_1,\ldots,z_m)$ define
$$
\Delta_*(Z)=\prod_{i<j}\frac{z_j-z_i}{z_j+z_i},\qquad
B_m(Z)=\frac{\operatorname{Pf}\tilde K[Z]}{\Delta_*(Z)}.
$$
For odd $m$ augment the matrix by a last column $\tilde p(z_i)$ and the corresponding negative row. The same rule with $S$ and ones gives $\operatorname{Pf} S[Z]=\Delta_*(Z)$ by [Schur's Pfaffian identity, as in Okada (2.7)](https://arxiv.org/pdf/1706.01029). Equivalently append a zero node to **both** even-size Pfaffians in the ratio when $m$ is odd. The resulting negative columns cancel in the ratio. Set $B_0=1$.

At the transformed endpoint $s$ the coefficient of $w^m$ is, as a formal series in $h$,
$$
\mathcal I_m(B_m)=\frac{(-1)^m}{m!}\int_{\Gamma^m}
 B_m(Z)\Delta_*(Z)^2\prod_{i=1}^m \frac{d\nu_s(z_i)}{2z_i}.
\tag{7}
$$
In particular $\mathcal I_m(1)=[w^m]F(s,w)$.

**Proof of the factors and signs.** First use a finite quadrature with basis $b_i(x)=e^{-z_i x}$ and weights $\lambda_i$ approximating $d\nu_0$. Use [the finite skew determinant](edge-linear.md#2-a-functional-of-skew-data), whose square root at $w=0$ equals one. With $m_i=e^{-s z_i}/z_i$, the skew blocks satisfy
$$
\begin{aligned}
\mathcal A_{ij}&=\tfrac12 w^2\lambda_i\lambda_j\tilde K(z_i,z_j),&
\mathcal A_{i*}&=-\tfrac12 w\lambda_i\tilde p(z_i),\\
\mathcal J_{ij}&=\tfrac12 m_i m_j S(z_i,z_j),&
\mathcal J_{i*}&=m_i .
\end{aligned}
$$
For instance $\int_s^\infty (T b_i)b_j=m_i m_j z_j/(z_i+z_j)$ with $T$ the tail integral. The root of $\det(I-\mathcal A\mathcal J)$ is the sum of products of matching even principal Pfaffians. This follows by expanding the Pfaffian with blocks $\mathcal A,I,-I,-\mathcal J$, normalized at $\mathcal A=0$. Choosing $2l$ indices paired inside $\mathcal A$ forces the same indices in $-\mathcal J$. The sign relative to the identity pairing is $(-1)^l$, canceled by the $l$ negative factors. This is [Okada, Remark 3.6, display after (3.7)](https://arxiv.org/pdf/1706.01029#page=10) with $Z=\mathcal A$ and $Z'=-\mathcal J$, a specialization of his Lemma 3.1. See also the [unsquared rank expansion](edge-alternating.md).

For even $m$ the two minors contribute $2^{-m}w^m$ times the two Pfaffians and node factors. Odd $m$ requires the scalar index once in each block. This supplies one minus sign and the same $2^{-m}$. Summing subsets gives $1/m!$ for labeled nodes. This proves (7) for sums. For the limit, the real parts are one, the measure has Gaussian decay and the denominators $z_i+z_j$ stay away from zero. The basis functions have bounded norm in the weighted space of [the determinant proof](edge-linear.md#2-a-functional-of-skew-data). Finite tensor quadratures therefore converge in the norms there, and at fixed $m$ the uncombined product of Pfaffians is absolutely integrable. This passes each coefficient to (7), first near $w=0$ where the square root is analytic. At a fixed order in $h$ only finitely many kernel coefficients enter. The determinant expansion is analytic in $w$ in a connected neighborhood of $[-1,1]$ as in [the counting proof](edge-count.md#4-branches-derivatives-and-extraction), so matching all powers at zero suffices.

## 4. Why only odd power sums remain

Let $P_l=\sum_i z_i^l$ in this section. At order $j$, the ratio $B_m$ is a symmetric polynomial of degree at most $2j$ with degrees $2j\bmod3$. Multiply the numerator by $\prod_{i<k}(z_i+z_k)$. This clears the poles and gives an alternating polynomial divisible by the Vandermonde. The degree bound follows by using the bound on each inserted coefficient, since all undisturbed entries have degree zero.

Two identities are essential.
$$
B_{m+1}(Z,0)=B_m(Z),\qquad
B_{m+2}(Z,u,-u)=B_m(Z).
\tag{8}
$$
For the first, appending zero in even size implements the border as above. When the enlarged list already needs a border, its zero-node column on the old rows is minus the border column. Add the latter to the former and expand at the new pair using $\tilde p(0)=1$. For the second, take the residue on the hyperplane where the last two variables sum to zero. Only their mutual pairing has a pole at a generic point, and the residue comes entirely from $S$. It cancels with the identical residue in the denominator. The polynomial identities extend to all nodes.

For fixed $j$, stability under appending zero gives one polynomial in the power sums $P_1,\ldots,P_{2j}$ valid at every size. Indeed for $m\ge2j$ the monomials in power sums of weighted degree at most $2j$ are a basis over the rationals by Newton's identities, and restriction determines the smaller sizes. Appending $u,-u$ changes the even power sums by $2u^{2r}$ and leaves the odd ones fixed. Comparing the coefficient of $u^2$ shows that the derivative in $P_2$ vanishes. Induct on the even index to remove all even power sums. This is the classical cancellation property of Schur $Q$-functions, discussed in [Ikeda and Naruse, page 2](https://arxiv.org/pdf/1112.5223#page=2). For $j>0$ the polynomial has no constant by $m=0$.

[Lean proves an alternative to the differentiation argument](contour-cancellation.md). Given a single polynomial in the power sums, it suffices to check cancellation at $e$ radii $1,2,4,\ldots,2^{e-1}$, where $e$ counts the distinct even powers present, and on a finite grid of base lists. Lean also transfers the scalar dilation degrees and the value on the empty list to the hypotheses of the derivative bound. The [stable representation and node tests](contour-stability.md) now have Lean proofs conditional on bounded degree, symmetry and the first identity in (8). Proving the hypotheses and verifying the second identity for the actual Pfaffian ratio in Lean remain separate tasks.

## 5. Integration by parts closes the calculation

[Lean verification](formalization.md#pair-interaction-in-the-contour-recurrence) covers the rational pair identity and diagonal cancellation below (9) for every positive odd exponent. The [executable formal reduction](contour-descent.md) proves the derivative-order induction for any input word with the stated weight bounds. Its evaluation as an integral assumes (9), permutation symmetry and the terminal derivative identity. The analytic integration step remains a hand argument.

For any positive odd $k$ and polynomial $A$ in the odd power sums, let
$$
\delta_k A=\sum_{l\ {\rm odd}>0} l P_{l+k-1}\partial_{P_l}A .
$$
Integrate the total derivatives in the variables $z_i$ with multipliers $z_i^k A$ in (7). The Gaussian decay kills boundary terms. The squared Vandermonde cancels apparent poles on diagonals. The result is
$$
\mathcal I_m(P_{k+2}A)=
s\,\mathcal I_m(P_k A)-\mathcal I_m(\delta_k A)
 -2\sum_{\substack{1\le l\le k-2\\ l\ {\rm odd}}}
 \mathcal I_m(P_l P_{k-1-l} A).
\tag{9}
$$
To check the last sign and the absence of an $m$ term, the multiplier and $1/z_i$ give $(k-1)P_{k-1}$. The pair interaction gives
$$
2\sum_{i<j}\left(
\frac{z_i^k-z_j^k}{z_i-z_j}-\frac{z_i^k+z_j^k}{z_i+z_j}
\right)
=2\sum_{l=1,3,\ldots,k-2}(P_lP_{k-1-l}-P_{k-1}).
$$
The single sums cancel. At $k=1$ the pair difference and the single term both vanish.

Give $P_l$ weight $l$. The right side in (9) lowers power-sum weight by two in the first term and three in the rest. No constant is produced from a nonconstant monomial. The terminal integrals are $\mathcal I_m(P_1^l)=(-\partial_s)^l\mathcal I_m(1)$. Thus (7) yields a common operator of order at most $2j$ at every order $j$, independently of $m$. In that operator a term $s^p\partial_s^k$ has $2p+k\le2j$ and $2p+k\equiv2j\bmod3$. This proves the reduction at the transformed endpoint.

Return to the original endpoint by evaluating at $\chi(s)=s+c h s^2+O(h^2)$, from (3). At order $j$, an input term at order $l$ acquires at most $j-l$ additional derivatives. A Taylor term acquiring $a$ derivatives replaces $s^p\partial_s^k$ by a multiple of $s^{p+j-l+a}\partial_s^{k+a}$. Thus the order remains at most $2j$ and the congruence persists. All operations use rational polynomial coefficients in $\tau$. The parameter degree is at most $j$ as in [the first proof](edge-exterior.md#5-cutting-the-order-from-five-times-the-index-to-twice-the-index). This establishes the linear form by a second route.

## 6. The top-degree Pfaffian is a change of spectral coordinate

[The endpoint proofs](contour-descent.md#3-restoring-the-endpoint) verify the multiplicity, sign and Taylor factors for (1)–(2) per word. The derivation of the Pfaffian insertion coefficients below remains a hand proof. The [exterior lowering argument](exterior-principal.md) gives a separate route to the highest derivative, with a Lean extraction theorem and a conditional factorial formula. The [comparison with Takebe](exterior-principal.md#5-a-close-precedent-and-finite-checks) identifies the logarithm in (10) with the odd Grunsky expansion.

Retain at order $j$ only terms of total degree $2j$ in the contour variables, keeping $S$ at order zero. For $T=h z^2$, put
$$
r_z=z/J(T),\qquad A_z=A(T),\qquad L_z=L(T).
$$
Under this operation $M_z$ acts by multiplication by $z^2$, since differentiating instead loses three degrees. Only $Y_0$ contributes to the highest degree by (5), so the profile symbols become $A_z$ and $A_z L_z$. Taking the top part of (6) gives
$$
K^{\rm top}(z,v)=A_z A_v\frac{L_z r_v-r_z L_v}{r_v+r_z}.
$$
By (3), $L_z^2=1+4(1-\tau)h r_z^2$. Hence setting
$$
t_z=\frac{2r_z}{1+L_z}
 =z\sqrt{\frac{\varphi(T)}{1+T\varphi(T)}}
$$
gives $K^{\rm top}(z,v)=A_z A_v(t_v-t_z)/(t_v+t_z)$ by cross multiplication. The branch is $t_z=z+O(h)$. Its logarithmic derivative satisfies
$$
z t_z'/t_z=J/(\varphi(1+T\varphi))=A_z^2.
$$
Schur's identity applies again, including the odd border. For the highest-degree part of the insertion we therefore have
$$
\log B_m^{\rm top}
=\tfrac12\sum_{i,l=1}^m
 \left.\log\left(\frac{t_v-t_z}{v-z}\frac{v+z}{t_v+t_z}\right)
 \right|_{z=z_i,\ v=z_l}.
\tag{10}
$$
The diagonal means the removable value. It accounts exactly for the amplitude $A_z$. Failing to include it leaves even power sums.

The logarithm in parentheses is odd in each variable and its order-$j$ coefficient is homogeneous of degree $2j$. Expanding (3) gives
$$
t_z=z+d h z^3+(d^2+b/2)h^2z^5+O(h^3).
$$
For example $\varphi_1=(2\tau-1)/5$, $\varphi_2=2c^2-(43\tau^2-18\tau-8)/175$. Thus (10) starts with
$$
d h P_1^2+b h^2 P_1 P_3.
$$
Indeed in the logarithm before summing, the coefficient of $h^2 z^3v$ is twice the difference between the quintic coefficient and the square of the cubic coefficient.

On exponentiating (10), the coefficient of $P_1^{2j}$ at order $j$ is $d^j/j!$. The only other monomial of weight $2j$ that can yield derivative order at least $2j-2$ is $P_1^{2j-3}P_3$, with coefficient $b d^{j-2}/(j-2)!$ for $j\ge2$. To see this, one use of (9) must terminate in pure ones and can lose only two units of weight. Lower-degree parts start at $2j-3$ or less. In particular before undoing the endpoint change there is no derivative of order $2j-1$. The $P_3$ term contributes $s\partial_s^{2j-2}$ at its highest derivative.

Finally the endpoint shift adds $c s^2$ times the previous top coefficient and $c^2s^4/2$ times the one two orders back at derivative orders $2j-1$ and $2j-2$, respectively. This proves (1). For order $2j-r$ any contributing Taylor term from order $l$ has $a\le j-l$ and $2j-r\le2l+a$, hence $a\le r$. Its new weight is at most $2j+3a$. Equality with $2j+3r$ requires $a=r$, $l=j-r$ and the top derivative at that order. This gives (2), using the identity operator at $l=0$.

## 7. Checks and prior work

The [independent rational calculation](check_contour.py) starts in the transformed coordinate, solves (5) with the zero-symbol conditions, obtains $K_j$ from (6), and uses actual Pfaffian ratios. It interpolates in odd power sums and applies (9) before reversing the endpoint change. The earlier calculation uses the original coordinate, expands exterior products, and projects onto a neutral fermion basis. The implementations meet only for the final exact comparison.

Run `python3 -B check_contour.py` for order five or `python3 -B -c "from check_contour import run; run(6)"` for order six. At order six the interpolation matrix has rank 70 on four-variable substitutions. Full column rank is checked over the rationals, so those evaluations determine the stable insertion of weight at most 12. The interpolation and additional substitutions together cover zero through seven variables. The first draw contained two permutations of the same four nodes and was singular. Sorting and rejecting duplicate tuples fixed the sampling issue. At seven rational shapes $0,1/6,\ldots,1$ both algorithms give identical operators through order six, including (1)–(2). This covers the polynomial dependence through those orders. The zero shape is an algebra check only.

To retrieve the operator at a specific rational shape, `contour` returns a list starting at order one. Each key $(p,k)$ multiplies $s^p\partial_s^k$. For example, the following extracts all 37 nonzero terms at order six for $\tau=3/4$ and checks the leading one.

```python
from check_contour import Q, contour

sixth = contour(Q(3, 4), 6)[5]
assert len(sixth) == 37
assert sixth[0, 12] == Q(59049, 5120000000)
```

Two further checks isolate the signs and the highest degrees.

* With one to six rational exponential nodes, form the original bordered determinant directly by integrating each exponential. Compare it to the square of the finite sum (7) for a skew kernel truncated after two corrections. All 54 comparisons pass in exact arithmetic. Reversing the odd signs fails in every case.
* Independently integrate (3) to obtain the forward coordinate
$$
\chi(u)=\left(\frac32\int_0^u
\frac{\sqrt{v(1+hv)}}{1+\tau h v}\,dv\right)^{2/3}
$$
as a series at positive $u$, then use Lagrange inversion for $\psi$. Compute $t_z$ and recover $A_z$ by logarithmic differentiation. Compare the factorized kernel in Section 6 with the top terms of (6) by clearing denominators. At order six of the full test this separate kernel check goes through order 12 at 13 rational shapes. With $z=1$ the cleared expression has degree at most $2j+1$ in $v$ at order $j$ and is tested at 26 integers. Homogeneity then recovers the bivariate identity in that range.

[Finite experiments](contour_test.py) use $n=9N-4$ so $\tau=3/4$ exactly. The same shape choice for the largest root appears in the [Alexander and Bornemann LOE notebook](https://github.com/Frederik-Alexander/twclosure/blob/58c9cb759814ebc0a9fbf0b0dc9fd1fc8ed977e5/examples/06_lue_to_loe.ipynb). The test computes both largest and second-largest CDFs from [ordered incomplete-gamma moments](minor_pfaffian.py). It uses $100+2N$ and $150+2N$ decimal digits with agreement within $10^{-23}$. The limiting determinants and derivatives use 84 and 116 quadrature nodes. At the two tested thresholds the largest absolute difference of the approximation coefficients between grids was below $1.3\times10^{-12}$. Agreement between grids is not a bound on the error. Below are signed discrepancies at standardized threshold $-1$, finite CDF minus the approximation.

| $N$ | Root | Through order 4 | Through order 5 | Through order 6 |
|---:|---|---:|---:|---:|
| 8 | First | $6.17\,10^{-6}$ | $1.28\,10^{-6}$ | $2.40\,10^{-7}$ |
| 8 | Second | $1.07\,10^{-6}$ | $-2.84\,10^{-7}$ | $8.44\,10^{-8}$ |
| 31 | First | $4.99\,10^{-8}$ | $4.30\,10^{-9}$ | $5.17\,10^{-10}$ |
| 31 | Second | $1.14\,10^{-8}$ | $-1.20\,10^{-9}$ | $1.43\,10^{-10}$ |
| 64 | First | $4.18\,10^{-9}$ | $2.20\,10^{-10}$ | $1.82\,10^{-11}$ |
| 64 | Second | $1.02\,10^{-9}$ | $-6.68\,10^{-11}$ | $4.90\,10^{-12}$ |

Run `python3 -B contour_test.py` with NumPy, SciPy and mpmath. These experiments reuse the numerical Airy derivatives and the moment routine, with the correction operators computed by the contour algorithm. They are diagnostics without interval certification.

**Precedents.** [Bornemann III](https://arxiv.org/pdf/2506.18673#page=5) gives the low-order polynomials, with the general orthogonal expansion conditional in [Theorem 3.4](https://arxiv.org/pdf/2506.18673#page=16). Schur's identity, cancellation, Pfaffian summation and integration by parts are established tools. Compare [van Moerbeke's matrix integral constraints](https://arxiv.org/pdf/math/0010135#page=26), the [BKP multiple integrals](https://arxiv.org/abs/1611.02244) and [Borot and Wulkenhaar on the Kontsevich model](https://arxiv.org/abs/2306.01501). The specific points for priority review are the normalized ratio (7), its closed recursion (9) and the top-degree coordinate (10) in this Wishart problem. No claim of originality. Neither proof gives an all-orders expansion after normalizing PCA columns.
