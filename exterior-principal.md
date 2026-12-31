# Reading the highest derivative from a single lowering operator

**Lean theorems and a separate hand argument under review · 31 December 2026**

[Contour (1)–(2)](edge-contour.md#1-statement) · [Sorted certificates](exterior-certificate.md#1-statement) · [Modes](exterior-modes.md#3-identification-with-the-manuscript) · [Proof map and build](formalization.md#reproduction) · [Finite checks](check_principal.py)

For each order $n$ we can read off the coefficient of $\partial_s^{2n}$ directly from the exterior exponential. This identity is proved in Lean for every rational shape. A second Lean theorem makes the proposed value $((\tau-3)/5)^n/n!$ equivalent to the vanishing of one scalar per order. A **hand argument** below evaluates those scalars via a reciprocal change of variable. The [input kernel identity](exterior-spectral.md) now has a Lean proof. Its use on the exterior exponential remains to be formalized.

## 1. The exact reading

Fix $\tau\in\mathbb Q$. Let $X_n$ be the [canonical exterior exponential](exterior-reduction.md#1-the-exponential) at order $h^n$. Use the [unique sorted solution](Bornemann/Unique.lean) $R_n(k,p)$ for the coefficient of $s^p\partial_s^k$ **after** endpoint restoration. Define
$$
U_r=A_{2r+1},\qquad D=A_{-1},\qquad
L_a(x)=\epsilon D^a x,\qquad P_n=R_n(2n,0),
$$
where $\epsilon$ extracts the scalar component. In the Lean code these maps are `up r`, `down 0` and `probe a` in `Bornemann.Neutral.Fock`. A mode with label zero has frequency one. The exterior generator $e_0$ is a different object.

[`Cert.principal`, `Solution.principal` and `Solution.edge`](Bornemann/Principal.lean) prove
$$
\begin{aligned}
L_{2n}(X_n)&=\frac{(2n)!}{2^{2n}}P_n,\\
R_{j+r}(2j+r,2r)&=\frac{2^{2j}}{(2j)!}L_{2j}(X_j)\,
                    \frac{((1-2\tau)/5)^r}{r!}.
\end{aligned}
\tag{1}
$$
This includes $j=0$ and $n=0$, with $P_0=1$. No assumption about an analytic bracket or Pfaffian is used.

To see the first assertion, a word of cost at most $a$ has at most $a$ letters. Reaching derivative $a$ requires $a$ copies of $s^0\partial_s$ and has coefficient one. Every product-rule term which hits a monomial instead loses a derivative. On the exterior side, the [triangular test](exterior-certificate.md#4-existence-and-uniqueness) kills every other sorted word of cost at most $a$. On the word of $a$ ones its value is $a!/2^a$. Taking linear combinations proves the claim before restoration. [Endpoint restoration](exterior-reduction.md#4-equality-on-the-boundary) leaves this highest slot unchanged and propagates it to the second line of (1).

## 2. A necessary and sufficient scalar equation

For any rational sequence $c_0,c_1,\ldots$ and any exterior sequence $Y$, write
$$
Z_n(Y)=D Y_{n+1}-\sum_{r=0}^n c_r U_r Y_{n-r}.
$$
[`Solution.defect` and `Solution.defect_iff`](Bornemann/Lowering.lean) give
$$
L_{2n+1}(Z_n(X))
=\frac{(2n+1)!}{2^{2n+1}}\big((n+1)P_{n+1}-c_0 P_n\big).
\tag{2}
$$
Consequently these scalars vanish at every $n\ge0$ if and only if $P_n=c_0^n/n!$ at every $n$. In particular the other $c_r$ can be chosen to simplify the exterior equation without changing its scalar tests.

Indeed $\epsilon U_r=0$ on the whole exterior algebra. In the defining finite sum for each input, one of the two Clifford indices is positive. If needed, interchange them by anticommutation with zero scalar term. The positive index then acts last by exterior multiplication. Using $[D,U_r]=\mathbf 1_{r=0}/2$ gives $L_{a+1}U_0=(a+1)L_a/2$ and $L_a U_r=0$ for $r>0$. Now apply (1). The induction from (2) never divides by $c_0$.

Let $\mathcal L_b$ be the span of even monomials of mass strictly below $b$, mass being the sum of indices. Include the empty monomial if $b>0$. [`probe_light`](Bornemann/Lowering.lean) proves that $L_b$ kills this span. With $d=(\tau-3)/5$ and $c_0=d$, either of the following **sufficient conditions** implies
$$
R_{j+r}(2j+r,2r)=\frac{d^j}{j!}\frac{((1-2\tau)/5)^r}{r!}.
\tag{3}
$$

* [`Solution.boundary_of_low`](Bornemann/Lowering.lean) assumes $Z_n(X)\in\mathcal L_{2n+1}$ for every $n$.
* [`Solution.boundary_of_top`](Bornemann/Reciprocal.lean) assumes a sequence $Y_n$ with $X_n-Y_n\in\mathcal L_{2n}$ and $Z_n(Y)=0$ for every $n$. Indeed the first condition makes all the readings in (1) identical on $X$ and $Y$, starting with $X_0=Y_0$.

These give the first line of [contour (1) and the coefficient in (2)](edge-contour.md#1-statement), conditionally. They leave the interior term in the third line of contour (1) untreated.

## 3. A reciprocal coordinate for the top layer

**Formal kernel and hand calculation.** We now construct the $Y$ and $c$ of the second sufficient condition. Work coefficientwise in $h$ with independent indeterminates $z,v$. For a skew polynomial $K$ denote its bivector by $b(K)=\sum_{i<j} K_{ij} e_i e_j$ with $K_{ij}=[z^iv^j]K$. Use only the upper triangle.

At order $n$ retain only mass $2n$ in the skew correction. Write $T=h z^2$, $J=(T\varphi)'$, $B=1+\tau T\varphi$, $C=1+T\varphi$, where $\varphi(0)=1$ and $J^2\varphi C=B^2$. Define
$$
t_z=z\sqrt{\varphi/C},\quad a_z=J^{3/2}/B,\quad
S(z,v)=\frac{v-z}{z+v},\quad H(z,v)=a_z a_v\frac{t_v-t_z}{t_z+t_v},
\quad K=H-S .
\tag{4}
$$
Scalar unit roots have constant one. The leading skew correction is $K$. Here are details tying [the contour formula](edge-contour.md#6-the-top-degree-pfaffian-is-a-change-of-spectral-coordinate) directly to the formal rows.

* Take the highest allowed degree $2n-1$ on the two sides of [the transformed equation (R)](turning-formal.md#3-a-direct-equation-for-the-substituted-profile) for $n>0$. In a multiplier, $M=z^2-\partial_z$ contributes only $z^2$ at the highest degree. Write $F_*(T)$ for the series of coefficients at $z^{2n}$ in the transformed **scalar** primary profile. On the left differentiation gives $2hz F_*'(T)$ before the multiplier. On the right keep $G=J^{-1}zF_*$ in the first term. The explicit $h^2$ term misses the degree. Hence $2F_*'=(J'/J-2\tau J/B)F_*$. Since $B'=\tau J$ and $F_*(0)=1$, we obtain $F_*=\sqrt{J}/B$. The density therefore has top $a_z$. The secondary density has top $\ell_z a_z$ with $\ell_z=(1+(2-\tau)T\varphi)/B$ by the same section's transfer equation. A scalar normalization of constant one cannot change the top.
* Put $\rho_z=z/J$. At total degree $2n+1$ in [the skew recursion (7)](edge-exterior.md#5-cutting-the-order-from-five-times-the-index-to-twice-the-index), the velocity multiplies by $\rho_z+\rho_v$ when the base $S$ is included. This uses the [leading base variation](exterior-profile.md#2-constructing-the-base-variation) $(z^{2r+1}+v^{2r+1})S$ at each multiplier index $r$. The right side is $a_z a_v(\ell_z\rho_v-\rho_z\ell_v)$. Cross multiplication using $\ell_z^2=1+4(1-\tau)h\rho_z^2$ and $t_z=2\rho_z/(1+\ell_z)$ gives (4). The switch from derivative symbols to contour variables changes both signs and leaves even total degree invariant.
* To check polynomiality directly, $t_z+t_v$ is $z+v$ times a formal polynomial unit with constant one. At $v=-z$ this unit has value $t_z'$ (derivative in $z$). The residue cancels since $a_z^2=z t_z'/t_z=J/(\varphi C)$. Thus each coefficient of $K$ is polynomial. This calculation only substitutes into the cleared numerator.

Set $Y=\sum h^nY_n=\exp b(K)$. The proven mass bounds on the full exponential and additivity of mass on products give $X_n-Y_n\in\mathcal L_{2n}$ by expanding factor by factor. The coefficientwise product is finite since $K$ starts in positive order. Our choice of $c$ is
$$
\sum_{r\ge0} c_r h^{r+1} z^{2r+1}=\frac1z-\frac1{t_z}.
\tag{5}
$$
Here $\varphi_1=(2\tau-1)/5$, so $t_z=z+d h z^3+\cdots$ and $c_0=d$. The sign in (5) matters.

## 4. Checking the lowering relation

For the operators $E_i$ of left multiplication by $e_i$ and $I_i$ of left contraction, [`down_word`](Bornemann/Reciprocal.lean) proves on **every** exterior word with indices at most $N\ge1$ that
$$
D=\sum_{j=0}^{N-1}\psi_j I_{j+1}
  =\sum_{j=1}^{N-1} E_j I_{j+1}
     +\tfrac12 E_0 I_1+\tfrac12 I_1 I_0 .
\tag{6}
$$
The second equality expands $\psi_0=(E_0-I_0)/2$ using anticommutation. The finite sum annihilates the vacuum and has commutator $\psi_{i-1}$ with $E_i$ for $0\le i\le N$. This includes the $I_1/2$ commutator at zero. Induction on the word identifies the action. The cutoff bounds the input to this one operation and can increase with order.

Identify a polynomial in $v$ with the vector sending $v^j$ to $e_j$. For $C_i(v)=[z^i]K(z,v)$ we have
$$
 I_i Y=C_iY,\qquad
 I_1 I_0Y=(K_{01}-C_0 C_1)Y .
$$
The finite algebra is checked in [`contract_biv` and `contract_pow`](Bornemann/Contraction.lean). For every rational skew array truncated through index $N$, $i\le N$, its bivector $V$, its row vector $C_i$, and arbitrary $x$, Lean proves
$$
 I_i(Vx)=C_i x+V I_i x,\qquad
 I_i(V^{k+1})=(k+1)C_i V^k.
$$
This uses the two contractions of each pair and $V C_i=C_i V$. To pass to the series by hand, truncate $K$ at any order $m$ and take $N\ge\max(i,2m,1)$. For fixed $k$ both sides are polynomials in $h$ with vector coefficients. Equality for every rational substitution implies coefficientwise equality by interpolation. Divide by $(k+1)!$ and sum, working modulo $h^{m+1}$. Contract the first identity for $i=0$ once more with $I_1$ using the sign for a single vector. Here $K_{01}=0$ by even total degree. This last assertion is specific to the top layer.

From (4), evaluating and differentiating at $z=0$ with $v$ indeterminate gives
$$
C_0(v)=a_v-1,\qquad C_1(v)=2/v-2a_v/t_v.
$$
In (6) first take the shift with coefficient one all the way to index zero. On $Y$ it gives the bivector of $K$ with each positive index shifted down once, times $Y$. In fact it is $\sum_{j\ge0}e_j C_{j+1}Y$. Subtract half the last shift and add the double contraction. Since $e_0+C_0$ corresponds to $a_z$, this yields
$$
\begin{aligned}
DY
&= b\left(
\frac{K(z,v)-K(0,v)}z+\frac{K(z,v)-K(z,0)}v
-\frac{a_z C_1(v)-C_1(z)a_v}{2}\right)Y\\
&= b\left(\left(\frac1z+\frac1v-\frac1{t_z}-\frac1{t_v}\right)H(z,v)\right)Y .
\end{aligned}
\tag{7}
$$
[`two_nodes`](Bornemann/Reciprocal.lean) checks the rational simplification in (7) over any characteristic-zero field with the indicated denominators nonzero. Apply it in the Laurent series field in $h$ over $\mathbb Q(z,v)$. The first two quotients give $(1/z+1/v)H-a_v/z+a_z/v$. This exposes exactly the border terms that the last summand cancels.

For $m=2r+1$, the [raising rule](exterior-modes.md#3-identification-with-the-manuscript) gives
$$
U_rY=b\big((z^m+v^m)H(z,v)\big)Y .
$$
Indeed $U_r$ minus left multiplication by $U_r1$ acts as the derivation shifting each generator up by $m$. Applying it to the exponential gives the stated multiplier on $K$, since the shifted bivector commutes with the exponent. The vacuum contribution is exactly $b((z^m+v^m)S)$. The odd power makes this a polynomial. Substituting (5) in (7) proves $Z_n(Y)=0$ at every order, which is the outstanding second hypothesis for (3) in the hand argument.

This route avoids taking a Pfaffian logarithm and avoids the contour integration by parts. It shares the canonical top symbol with the contour calculation. The [formal power series proof](exterior-spectral.md) now derives (4) from the actual formal rows after clearing denominators. Applying (4) to the contractions, exponentiating the highest masses and assembling the exterior operator equations still require formal proofs.

## 5. A close precedent and finite checks

The logarithm in [contour (10)](edge-contour.md#6-the-top-degree-pfaffian-is-a-change-of-spectral-coordinate) has a direct precedent. Put $g(W)=1/t_{1/W}$ in [Takebe (2.4)–(2.6)](https://arxiv.org/pdf/1308.4584#page=4). For $W=1/z$ and $V=1/v$ the difference of the two logarithms in his (2.6) is precisely the logarithm inside the double sum in (10). Thus in power sums the exponent is $-\sum_{m,n\ \mathrm{odd}>0} b_{mn}p_m p_n$ with his Grunsky coefficients. His first Faber polynomial is the identity here. By (2.4), $b_{1,2r+1}=-c_r h^{r+1}$. Applying $\frac12\partial_{p_1}$ to the exponential recovers the very same multiplier as (5).

This is also the lowering operation under the [Schur correspondence](schur-bridge.md#2-the-leading-spanning-assertion), by [Liu and Yang (12)](https://arxiv.org/pdf/2103.14318#page=6) with $p_m=mt_m$, or the commutator in [Wang and Li, Proposition 2.3](https://arxiv.org/pdf/1807.02259#page=4). This comparison explains why the two calculations agree. We use only formal identities of the odd Laurent series. No solution of a hierarchy is required. There is no priority claim for the quadratic expansion or the lowering mechanism.

Run [the exact finite checks](check_principal.py) with

```sh
python -B check_principal.py
python -B -c 'from check_principal import run; run(11)'
```

The test starts with the [contour recurrence](check_contour.py) including **all** lower terms, changes coefficient signs by $(-1)^{i+j}$, and exponentiates by differentiating in $h$. It derives (5) from the reversed coordinate by Lagrange inversion, checks (6) against [two Clifford slots](check_modes.py) and checks the principal values in (1) by repeated direct lowering. The regular run covers orders one through six at $\tau=0,1/2,1,3$. The algebraic stress case $\tau=3$ has $d=0$ and is outside the physical shape range.

For example, at $\tau=1$ the first two top layers and the reciprocal coefficients are
$$
Y_1=-\tfrac25 e_0e_2,\qquad
Y_2=\tfrac{32}{175} e_0e_4+\tfrac{2}{35}e_1e_3,\qquad
(c_0,c_1)=(-\tfrac25,\tfrac9{175}).
$$
The second power of $e_0e_2$ vanishes. Applying (6) gives $D Y_2=(37e_0e_3+10e_1e_2)/175$. This equals $c_0 U_0Y_1+c_1 U_1 1$, since $U_0(e_0e_2)=e_0e_3+e_1e_2$ and $U_1 1=e_0e_3-2e_1e_2$. The full input has the extra term described below.

Through order eleven all 44 principal values matched and every defect had strictly lower mass. Two attempted strengthenings fail.

* The full defect was nonzero in 40 cases. At $\tau=1$ the order-two derivative-symbol entry at $(0,1)$ is $-311/700$. Its contraction contributes the scalar $-311/1400$ to $Z_1(X)$. This is why the lower span permits the empty word.
* Changing the newest coefficient $c_{n-1}$ by one at order $n$ changes the defect by $-U_{n-1}1$ of mass $2n-1$. Its scalar probe is $-1/2$ at order one and zero for all $n>1$. The 40 perturbations of order greater than one are invisible to (2) while breaking the vector relation. Thus the scalar tests alone cannot certify that relation.

The computations share the input recurrence. The proofs concern a formal operator array. Minimal analytic order for a common family requires [a separation argument](edge-exterior.md#6-uniqueness-for-the-whole-family), and a single fixed count may behave differently. No estimate of finite sample accuracy, uniform remainder, or result for normalized PCA follows. [Bornemann III, Hypotheses I and II and conditional Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15) remain under review.
