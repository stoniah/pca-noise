# The top skew kernel from the actual Airy rows

**31 December 2026 · Lean proof of the formal two-node identity**

[Principal coefficient argument](exterior-principal.md#3-a-reciprocal-coordinate-for-the-top-layer) · [Turning equation](turning-formal.md#3-a-direct-equation-for-the-substituted-profile) · [Proof map and build](formalization.md) · [Exact stress tests](check_spectral.py)

The [lowering argument](exterior-principal.md) used a change of spectral coordinate for the highest total degree at each order. The formula can now be derived in Lean directly from the canonical Laguerre rows. This resolves the input to that argument. Passing from this kernel to an identity on the whole exterior exponential still requires a proof.

## 1. Statement

Work over any field $k$ of characteristic zero, with any $\tau,x,y\in k$. All new names are in `Bornemann.Profile.Taylor.Extreme`. Write $T$ for a single series variable,
$$
 J=(T\varphi)',\qquad A=1+\tau T\varphi,\qquad
 C=1+T\varphi,\qquad D=1+(2-\tau)T\varphi .
$$
Here $\varphi$ is the [constructed turning series](Bornemann/TurningSeries.lean), $\varphi(0)=1$ and $J^2\varphi C=A^2$. The letter $A$ here corresponds to $B$ in [the principal coefficient note](exterior-principal.md#3-a-reciprocal-coordinate-for-the-top-layer). A subscript $x$ means evaluation at $T=h x^2$. Define
$$
 \rho_x=x/J_x,\qquad t_x=\rho_x A_x/C_x,\qquad
 \ell_x=D_x/A_x,\qquad a_x=(J^{3/2}/A)_x.
$$
The square root has constant term one. For each $n$ take the actual two-variable skew correction `skewRows τ n`, denoted by $R_n(i,j)$. Set
$$
 K(x,y)=\sum_{n\ge0} h^n\sum_{i+j=2n} R_n(i,j)x^iy^j .
$$
The zeroth correction vanishes. The **base** term must be supplied separately.

[`spectral_kernel`](Bornemann/Spectral.lean) proves in $k[[h]]$
$$
 \boxed{\big((x+y)K(x,y)+y-x\big)(t_x+t_y)
   =(x+y)a_xa_y(t_y-t_x).}
 \tag{1}
$$
In this statement `amp` is extracted from the primary density. Its identification with $a$ is proved in §2. There is no input hypothesis on a kernel, a degree cutoff, a candidate for the highest row, or invertibility of $x+y$. For $x+y\ne0$, the constant term of $t_x+t_y$ is $x+y$, so division gives exactly [the difference of the two kernels in (4)](exterior-principal.md#3-a-reciprocal-coordinate-for-the-top-layer). At opposite nodes the cleared identity is vacuous. It gives no rule for evaluating a quotient by zero. The expression $K$ itself is polynomial at each order by construction.

## 2. Top coefficients of the two densities

For rows $f_n(z)$ of degree at most $2n+b$, write $[f]_b(T)=\sum_n [z^{2n+b}]f_n(z)T^n$. The [extraction lemmas](Bornemann/Extreme.lean) show that multiplication by $c(hM)$ with $M=z^2-\partial_z$ acts on these coefficients by ordinary multiplication by $c(T)$. The proof uses [`Fits.pow_top`](Bornemann/Profile.lean). A delay by $h$ at the same allowance has zero extreme coefficient. Multiplication by a scalar series in $h$ of constant one leaves it unchanged.

Let $F$ be the extreme series of the substituted unweighted primary profile at allowance zero. Apply [`top_equation`](Bornemann/Extreme.lean) to [the transformed equation (R)](turning-formal.md#3-a-direct-equation-for-the-substituted-profile). At order $n+1$ take degree $2n+1$ in the derivative. The factor $2n+2$ on the left gives $2F'$ and the differentiated wave on the right contributes $G=J^{-1}F$. This yields
$$
 2F'=A^{-2}\big(A^2 J'G-2\tau J^2 A G\big).
$$
The explicitly delayed final term drops out. The $J'$ term survives. With $P=AF$, use $A'=\tau J$ to obtain $2P'=J'J^{-1}P$. Then $(J^{-1}P^2)'=0$. Characteristic zero and the initial value one give $P^2=J$. [`primary_amplitude` and `root_unique`](Bornemann/Amplitude.lean) also verify the initial value and uniqueness of the normalized root. At the first coefficient where two such roots could differ, their squares differ by twice that difference.

Let $a$ and $q$ denote the extreme series of the canonical primary and secondary **densities**. [`canonical_root`, `density_eq`, `density_square` and `secondary_eq`](Bornemann/DensityEdge.lean) give
$$
 a=JF,\qquad (Aa)^2=J^3,\qquad a(0)=1,\qquad Aq=Da .
 \tag{2}
$$
In the last identity both the third-order delay in the transferred equation and the nonconstant scalar normalization disappear by separate lemmas. [`border_value`](Bornemann/DensityEdge.lean) identifies $[T^n]a$ with $R_n(0,2n)$ for $n>0$. At zero the amplitude is one and the skew **correction** is zero.

## 3. Top coefficients of the skew recursion

At weight $d$ evaluate a two-variable row $B$ by $\mathcal H_d B=\sum_{i+j=d} B(i,j)x^iy^j$. The [homogeneous calculation](Bornemann/Homogeneous.lean) proves that for a row of weight at most $d$,
$$
 \mathcal H_{d+2r+1}(\operatorname{act}_r B)
 =(x^{2r+1}+y^{2r+1})\mathcal H_d B .
$$
At a fixed second index $j$ the first operation acts on an allowance of $d-j$. If $j>d$ the whole column vanishes. This case is needed because subtraction on natural numbers is truncated. On a wedge the top evaluation is the difference of the two products of leading monomials.

For the undisturbed Airy variation $W_r$ the input to [`hom_base`](Bornemann/TopRecursion.lean) is the original recurrence, including its lower term $r W_{r-1}$. Extracting weight $2r+2$ **after** multiplying by $x+y$ gives
$$
 (x+y)\mathcal H_{2r+1}W_r=(x^{2r+1}+y^{2r+1})(y-x).
$$
The previous variation cannot reach this weight. In [`correction` and `skew_equation`](Bornemann/TopRecursion.lean) the other terms of [the skew recursion (7)](edge-exterior.md#5-cutting-the-order-from-five-times-the-index-to-twice-the-index) have the following contributions.

* The zeroth velocity acting at order $n$ is $(x+y)\mathcal H_{2n}R_n$.
* Velocities of orders $1$ through $n-1$ complete the product $(\rho_x+\rho_y)K$ at this order.
* Order $n$ acts on the base, contributing the preceding variation with multiplier $[T^n]J^{-1}$. Leaving this out loses the constant kernel in (1).
* The source is the corresponding coefficient of $q_x yF_y-q_y xF_x$.

[`raw_kernel`](Bornemann/Nodes.lean) maps the coefficient sequences into Mathlib power series. It identifies Cauchy multiplication by the antidiagonal sum, substitutes (2) and gets
$$
 (\rho_x+\rho_y)\big((x+y)K+y-x\big)
 =(x+y)a_xa_y(\ell_x\rho_y-\ell_y\rho_x).
 \tag{3}
$$
The term of order zero is checked directly.

## 4. A factorization without choosing a sign

[`spectral_identities` and `spectral_start`](Bornemann/Spectral.lean) prove
$$
 t_x(0)=x,\quad t_x^2 C_x=x^2\varphi_x,\quad
 t_x(1+\ell_x)=2\rho_x,\qquad
 \ell_x-1=2(1-\tau)h\rho_x t_x .
 \tag{4}
$$
For the key product, multiply $\rho_x t_x A_x=x^2\varphi_x$ by the unit $C_x$. This reduces to $\rho_x^2 A_x^2=x^2\varphi_x C_x$ by the turning equation. Now use $A+D=2C$ and $D-A=2(1-\tau)T\varphi$. Thus $t_x$ has the required square and initial value even at special shapes. Its sign is fixed directly by $t_x=xA_x/(J_x C_x)$.

In the product $(\ell_x\rho_y-\ell_y\rho_x)(t_x+t_y)$ use the third identity of (4) on the same-node factors. Subtracting $(\rho_x+\rho_y)(t_y-t_x)$ leaves
$$
 \rho_y t_y(\ell_x-1)-\rho_x t_x(\ell_y-1)=0 .
$$
For $x+y\ne0$, the multiplier $\rho_x+\rho_y$ in (3) is a unit. Cancel it after using this product identity. For $y=-x$, use $t_{-x}=-t_x$ directly. This proves (1) without dividing by the shape, a node or a nonconstant leading correction.

## 5. Checks and a failed truncation

The [ordinary checks](check.sh) build the seven modules and [audit axiom dependencies](CheckAxioms.lean). The scan of their 168 safe declarations, including helpers, reported only `propext`, `Classical.choice` and `Quot.sound`. No finite grid is used in the theorem.

The [rational comparison](check_spectral.py) computes the complete scalar and skew rows by Taylor substitution. A second calculation uses the [contour recurrence](check_contour.py) with the opposite sign on spatial differentiation. Their top terms have even total degree, so no sign change remains. For (1) the test constructs $t_x$ independently by a square root and compares the cleared equation on a grid with $y=1$.

```sh
python -B check_spectral.py
python -B -c 'from check_spectral import run; run(11)'
```

Through order eleven at $\tau=0,1/101,1/2,100/101,1,-1,3$ all 77 positive-order top rows agreed. The last two shapes are algebraic stress cases. All 175 node pairs passed. At order $n$ the cleared equation is homogeneous of degree $2n+2$, so $2m+3$ distinct values of $x$ suffice through order $m$ at each tested shape.

* **An incorrect shortcut failed.** In an initial implementation I discarded lower terms of the solved rows while still using the full next numerator. At $\tau=1$ this deletes $-311/700$ at $(0,1)$ at order two. The next numerator at $y=-x$ then has linear coefficient $311/875$, so division is impossible. The test now solves the full system before extracting and verifies this exact obstruction. Working throughout with the projected equations in §3 is also valid.
* **A border check alone misses errors.** At each $n\ge2$ add $x y^{2n-1}-x^{2n-1}y$ to the top row. The border is unchanged. The cleared equation still passes at $(0,1),(1,1),(-1,1)$. At $(2,1)$ its first defect is $9(2-2^{2n-1})$. All 70 altered rows failed there.

## 6. Attribution and remaining steps

[Bornemann I, (3.13), Lemma 3.2 and the following reversion](https://arxiv.org/pdf/2403.07628#page=22) already uses the turning change for unitary edge corrections. The forward coefficient there is $-(2\tau-1)/5$. Our inverse coordinate has the opposite coefficient. [Dunster, Gil and Segura](https://arxiv.org/abs/1705.01190) give uniform Laguerre expansions of Airy type. [Alexander and Bornemann](https://arxiv.org/abs/2612.24577) use operator words and symbolic rewriting for unitary ensembles. The odd change of variables also has a [Grunsky precedent in Takebe (2.6)](https://arxiv.org/pdf/1308.4584#page=4), discussed in [the principal coefficient comparison](exterior-principal.md#5-a-close-precedent-and-finite-checks). None of these comparisons establishes priority. The Lean result here is the derivation of (1) for the actual formal skew rows and border.

Still needed for the proposed factorial value are the top-mass projection of the exterior exponential and the coefficientwise contraction and raising equations. A useful next test is to recover both first rows of $K$ from (1) by coefficient extraction and connect them to [the finite contractions](Bornemann/Contraction.lean). [Bornemann III, Hypotheses I and II and conditional Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15) concern analytic expansions and representations for distribution functions. They remain outside this formal theorem, as do finite-size error bounds and column-normalized PCA.
