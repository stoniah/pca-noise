# From symmetric node polynomials to the derivative bound

[Proof map](formalization.md) · [Contour argument, §4](edge-contour.md#4-why-only-odd-power-sums-remain) · [Stability.lean](Bornemann/Stability.lean) · [PairGrid.lean](Bornemann/PairGrid.lean)

**What Lean now checks.** At any fixed order $l$ one can start with a different polynomial at each list size. Under the three assumptions below, the two additional tests for opposite pairs and allowed degrees use lists of at most $2l$ nodes. Passing them and supplying the empty value gives the derivative bound for every output of the formal recurrence. The three assumptions still concern **every** list size.

## 1. Stable representation

Let $K$ be a field of characteristic zero and $F$ a function on all finite lists in $K$, including the empty list. In `Bornemann.Cancellation`, `Compatible F d` requires

* a symmetric node polynomial at each size $m$ representing $F$ on all lists of that size,
* total degree at most $d$ independently of $m$,
* $F(0,Z)=F(Z)$, the first identity in (8).

For the intended application $F(Z)=[h^l]B_{|Z|}(Z)$ and $d=2l$. No homogeneity, cancellation or formula for the polynomial in $m$ is required.

**Theorems** `stable_representation` and `stable_weight`. There is exactly one polynomial $p$ in countably many formal variables such that
$$
F(Z)=p(P_1(Z),P_2(Z),\ldots),\qquad P_i(Z)=\sum_{z\in Z}z^i.
$$
Every monomial has weight at most $d$ when $P_i$ has weight $i$. Thus only $P_1,\ldots,P_d$ occur. Lean numbers the variables from zero. The variable with index $r$ represents $P_{r+1}$.

**Proof.** At size $d$ use the fundamental theorem of symmetric polynomials and Newton's identities to obtain an expression in power sums (`finite_realization`). Division by each positive integer used in Newton's recursion is legitimate in $K$. An arbitrary expression can contain spurious high weights. For example $P_1^2-P_2$ vanishes on one node but takes the value two on $(1,1)$. To truncate before extending, dilate all nodes by an indeterminate $t$. A term of weight $w$ acquires the factor $t^w$. For $w>d$ the coefficient must vanish identically on the size-$d$ side. Dropping every such weight preserves the realization there. The truncated expression defines a compatible family at every size.

The key injectivity step is `determined`. A compatible difference zero at size $d$ vanishes at smaller sizes by padding with zeros. If it vanishes at size $m\ge d$, its polynomial at size $m+1$ vanishes on every coordinate hyperplane by symmetry and zero insertion. Over the infinite field $K$ each surviving monomial must use all $m+1$ variables, impossible at degree $d$. Induct upwards. This also handles $d=0$. Uniqueness follows from [separation by evaluations on all lists](contour-cancellation.md), which also identifies any proposed representative with the truncation.

The size bound matters. For $d>0$, the elementary symmetric function $e_d$ is invisible below size $d$, yet equals one on $d$ copies of one. This example concerns determination with only the three initial assumptions.

## 2. Two tests on node values

Set $d=2l$. All integers in the grids are viewed in $K$. Repeated nodes are allowed.

**Pair test** (`pair_grid_iff`). For $l>0$ check
$$
 F(u,-u,Z)=F(Z),\qquad
 1\le u\le l,\quad u\in\mathbb Z,\quad
 Z\in\{0,\ldots,d-2\}^{d-2}.
$$
For $l=0$ there is no test. These conditions are equivalent to opposite-pair cancellation for every list and every $u\in K$.

For fixed $u$, form
$$
 D_u(Z)=F(u,-u,Z)+F(-u,u,Z)-2F(Z).
$$
Use zero insertion twice to write the last term with two additional zero arguments. In the first two variables the constant term cancels, and the two linear contributions cancel by reversal. Each remaining monomial spends at least two degrees on the pair. Thus $D_u$ is compatible with degree bound $d-2$ for $d\ge2$ (`compatible_defect`). Symmetry makes it twice the desired difference. Coordinatewise interpolation extends zero from the displayed grid to its whole size, then `determined` extends to all sizes. For any fixed list the difference as a polynomial of $u$ has degree at most $2l$ and vanishes at $0,\pm1,\ldots,\pm l$. This proves the assertion, including the constant case. At $d=2$ only the empty base list is needed.

**Dilation test** (`dilation_grid_iff`). For each $Z\in\{0,\ldots,d\}^d$, fit the values $F(tZ)$ at $t=0,\ldots,d$ by a polynomial supported on
$$
 \{a\in\mathbb N: a+3b=d\text{ for some } b\in\mathbb N\}.
$$
The polynomial may depend on $Z$. Since the true polynomial has degree at most $d$, this is equivalent to vanishing of the forbidden coefficients on the grid. Each such coefficient is evaluation of a weight slice of $p$ and so is itself compatible of degree at most $d$. Interpolation and determination apply again. This proves equivalence to the all-list dilation condition of [the insertion proof](contour-cancellation.md).

## 3. What follows and what remains

With the two tests and $F(\varnothing)=0$ for $l>0$, `grid_insertion` supplies the hypotheses of the existing insertion theorem. In `grid_derivative` there is a unique polynomial $q$ representing $F$ in $P_1,P_3,\ldots$. For every monomial of $q$, every term of the [formal contour operator](contour-descent.md) and every endpoint substitution satisfying its slot relation at order $j>0$, the derivative index $k$ and degree index $a$ satisfy
$$
 1\le k\le 2j,\qquad a\le 2(2j-k),\qquad 2a+k\equiv 2j\pmod 3.
$$
Here $l$ is the input order and $j$ the output order. This theorem concerns the algebra of the operator. Its identification with the integral still requires (9).

**Application gap.** The grids include collisions, zeros and opposite pairs. Substituting these into the unreduced rational Pfaffian quotient can give undefined expressions. One needs the polynomial extension first. Lean does not yet verify that extension, its degree and stability, the tests for the actual coefficients, or the analytic steps of [Bornemann III](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15). Even checking the grids at finitely many orders cannot settle the all-orders assertion. These statements concern the classical white reference. Normalized PCA requires a separate argument.

## 4. Independent checks and precedents

[Exact Python checks](check_stability.py) evaluate the monomial symmetric basis directly by assigning one distinct part at a time to the first node, including the option to omit it. They use sorted grids and integer row elimination over the rationals. Allowed dilation degrees are imposed directly on the basis by ordinary degree.

| $d$ | Basis size | Pair rows | Pair rank | Dimension after both tests and empty value |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 0 | 0 | 1 |
| 2 | 4 | 1 | 1 | 1 |
| 4 | 12 | 12 | 5 | 3 |
| 6 | 30 | 210 | 16 | 6 |

The dimensions match the corresponding odd-part partitions. For these three positive degrees, removing the last radius lowers the pair rank before imposing dilation. This is a finite check only. No optimal grid size is claimed.

The bounded-degree stability and power-sum basis are classical. See Macdonald, [Chapter I, §2](https://math.berkeley.edu/~corteel/MATH249/macdonald.pdf#page=29) and [equation (2.12)](https://math.berkeley.edu/~corteel/MATH249/macdonald.pdf#page=35). For cancellation compare [Ikeda and Naruse, p. 2](https://arxiv.org/pdf/1112.5223#page=2). The interpolation argument is the elementary Cartesian grid lemma, as in [Alon, Lemma 2.1](https://web.math.princeton.edu/~nalon/PDFS/null2.pdf#page=2). The contribution here is a checked route between explicit node tests and the contour bounds. No priority claim is made for either the mathematics or its formalization.
