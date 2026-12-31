# Schur functions behind the two reductions of the Airy count

**Literature comparison and hand proof under review · 31 December 2026**

[Exterior operators (2)–(5)](edge-exterior.md#3-changes-of-variable-and-their-leading-terms) · [Contour ratio (7)](edge-contour.md#3-scalar-integral-for-each-count-coefficient) · [Lean hypotheses](exterior-reduction.md#2-three-hypotheses-for-the-bracket) · [Exact tests](check_schur.py)

**How independent are the two calculations?** Their leading bases are related by a classical change of coordinates. Each increasing even basis word maps to the Schur $P$-function indexed by its positive indices in descending order. The normalized skew Pfaffian is the same transformation applied to the exterior exponential. Even the lower terms of the exterior operators have a description using the known $W$-operators on Schur functions.

Below we show how the two algorithms agree on **every finite even exterior polynomial**. This includes arbitrary insertions unrelated to the Laguerre wave. The proof uses elementary contour integrals as separating tests. It also shows why the choice of factor reduced in [the contour recursion (9)](edge-contour.md#5-integration-by-parts-closes-the-calculation) cannot affect the final differential operator. Agreement of computed coefficients checks normalization and implementation. It supplies less independent evidence about the common asymptotic argument than two unrelated derivations would.

## 1. Orientation and the zero index

Use $p_j=\sum_i z_i^j$ for power sums, $\mathsf P_\lambda=2^{-\ell(\lambda)}\mathsf Q_\lambda$ for Schur functions of a strict partition of positive parts, and $Q_r$ for the exterior operator. Our normalization is fixed by $\sum_{n\ge0}q_n u^n=\exp(2\sum_{j>0\ {\rm odd}}p_j u^j/j)$, with $\mathsf Q_{(n)}=q_n$ for $n>0$. Work over the rationals. A basis of the even exterior algebra on $e_0,e_1,\ldots$ consists of words
$$
E_I=e_{i_1}\cdots e_{i_{2a}},\qquad 0\le i_1<\cdots<i_{2a}.
$$
Read the positive indices in reverse order to obtain $\lambda$. A zero is present precisely when $\ell(\lambda)$ is odd. Put
$$
\Theta(E_I)=\mathsf P_\lambda,\qquad
\Theta_-(X)(Z)=\Theta(X)(-Z).
\tag{1}
$$
This is a weight-preserving **linear** isomorphism onto $\mathbb Q[p_1,p_3,\ldots]$ by the strict-partition basis theorem. The empty word gives one. For example $e_0e_1$ maps to $p_1$ and $e_0e_2$ to $p_1^2$. Multiplication of images is different from wedging the inputs, as $(e_0e_1)^2=0$. Repeated indices are killed before applying (1), including two zeros. A symmetric-function convention permitting repeated trailing zeros would be wrong on such words.

Here is a direct check of the normalization. Let $S(z,v)=(v-z)/(v+z)$ and $\Delta=\prod_{i<j}S(z_i,z_j)$. Use any skew matrix $C$ supported on finitely many indices $a,b\ge0$. Write $U_{ia}=z_i^a$, with $z^0=1$ also at zero. Then
$$
\frac{\operatorname{Pf}(S[Z]+U C U^\top)}{\operatorname{Pf} S[Z]}
=\Theta\left(\exp\left(\sum_{a<b} C_{ab}e_a e_b\right)\right)(Z).
\tag{2}
$$
At odd size append a zero node to both matrices. The formula is an identity of rational functions with removable specializations understood after cancellation.

Indeed for even size apply [Okada, Theorem 3.4, (3.5)](https://arxiv.org/pdf/1706.01029#page=9) with his matrices $A=S[Z]$, $B=-C$ and his rectangular matrix equal to $U$. Selecting $2a$ indices gives $(-1)^a\operatorname{Pf} C[I]$ times a bordered Pfaffian. Reverse its selected columns and matching rows to arrange the exponents in decreasing order with possible final zero. This supplies $(-1)^{\binom{2a}{2}}=(-1)^a$. By [Nimmo’s Pfaffian formula](https://doi.org/10.1088/0305-4470/23/5/018) in the conventions of [Okada (1.3)–(1.4)](https://arxiv.org/pdf/1706.01029#page=2), the resulting bordered Pfaffian divided by $\Delta$ is $\mathsf P_\lambda$. The coefficient of $E_I$ in the exterior exponential is $\operatorname{Pf} C[I]$ by the pairing expansion. For odd size use stability of $\mathsf P$ under adjoining zero. The exceptional column in the ratio has the opposite sign in both Pfaffians. The same proof applies coefficientwise to series starting in positive order with each coefficient finitely supported.

In particular, choosing independent parameters for the pairs of a word and extracting their square-free product gives (1) directly as a mixed insertion. No factorial remains. If the starting vectors are Airy derivatives, the contour variable represents **minus** a derivative. Thus for the derivative-symbol exterior exponential use $\Theta_-$ in (7) of the contour paper. For matrices computed in the contour convention the sign is already included, as in [the tests](check_schur.py).

This is also the structure of [Wang and Yang, equations (23)–(26)](https://arxiv.org/pdf/2201.08178#page=8). In their final Schur expansion take $a_{ij}=b_i C_{ij} b_j$, $b_0=1$ and $b_i=1/2$ for $i>0$. Reversing the padded partition cancels their sign, and the product of the $b_i$ gives $2^{-\ell(\lambda)}$. Use their final symmetric functions in the alphabet $Z$. Their fermionic times are $2p_j/j$, whereas the polynomial variables of Liu and Yang below are $p_j/j$. The BKP expansion and the minor summation are precedents for the entire change of basis.

## 2. The leading spanning assertion

For odd $m>0$ the operator $B_m$ of [equation (4)](edge-exterior.md#3-changes-of-variable-and-their-leading-terms) satisfies
$$
\Theta(B_m X)=p_m\Theta(X).
\tag{3}
$$
Multiply a term of the mixed Pfaffian expansion by $\sum_i z_i^m$. Each node appears in exactly one factor. On an inserted pair, multiplication raises either exponent by $m$. On an unused base pair it creates the polynomial
$$
(z^m+v^m)S(z,v)=v^m-z^m+
2\sum_{j=1}^{(m-1)/2}(-1)^j(z^jv^{m-j}-z^{m-j}v^j).
$$
These are exactly the single replacements and pair creation in (4), with a single copy at the border. This proves (3) at every finite size. Evaluations of sufficiently many variables separate bounded-degree symmetric functions, for instance by independence of the first $d$ power sums in $d$ variables in characteristic zero.

**A second proof from a prior multiplication rule.** Use instead the decreasing word for $\lambda$ with a final zero if needed. Its image is $s_\ell\mathsf Q_\lambda$, $s_\ell=(-1)^{\ell(\ell+1)/2}2^{-\ell}$. On an even positive length the zero pair must be reordered to append $(m,0)$, giving a minus. On an odd length it is the existing zero that shifts to $m$, giving a plus. In both cases the normalized coefficient is $1/2$ since $s_{\ell+1}/s_\ell=(-1)^{\ell+1}/2$. A positive pair has ratio $s_{\ell+2}/s_\ell=-1/4$. Moving it past the other indices gives the combined term $(-1)^{m-j}\mathsf Q_{(\lambda,j,m-j)}/2$ for $j<m/2$. This is precisely [Liu and Yang, Lemma 2.2, (15)](https://arxiv.org/pdf/2103.14318#page=7) with $t_m=p_m/m$ and the two orientations combined. The linked preprint’s proof of (15) displays an upper limit $\ell(\lambda)$ in (17) where the differentiated partition is $\mu$. In their cases (2) and (3) the appended slots must also be included. The direct Pfaffian argument avoids this indexing issue.

It follows that the ordered products $B_{\rho_1}\cdots B_{\rho_l}1$ for odd partitions $\rho$ map to the power-sum basis. A nonempty nonzero exterior word has positive weight. A repeated-index word is zero and belongs to any linear span. This gives exactly the [`Leads` hypothesis](Bornemann/Reduction.lean) for the actual exterior algebra over the rationals, and by scalar extension over every field of characteristic zero. It gives the inverse as well. Expand $\mathsf P_\lambda$ in odd power sums and replace each monomial by the corresponding product on $1$.

The squared norm of $\mathsf P_\lambda$ is $2^{-\ell}$ by [Liu and Yang (11)–(12)](https://arxiv.org/pdf/2103.14318#page=6). Multiplication by $p_m$ has adjoint $(m/2)\partial_{p_m}$. This recovers the inner product, commutator and product norms in [the neutral fermion proof](edge-exterior.md#4-why-these-products-span). A naive finite compression fails. In weights zero and one the raising operator takes $1$ to $e_0e_1$ and then exits the window. Compressing first gives $[B_1^\dagger,B_1]=-1/2$ on the top state instead of $+1/2$. The full calculation there needs the intermediate $e_0e_2$.

## 3. All lower terms and earlier W operators

For $r\ge1$ put
$$
D_r A=\Delta^{-1}\sum_i z_i\partial_i^r(\Delta A),\qquad D_0 A=p_1 A.
$$
This formula is stable on the image of (1). In fact on any base pair
$$
(z\partial_z^r+v\partial_v^r)S(z,v)=0\qquad(r\ge1).
\tag{4}
$$
The two partial derivatives have common denominator $(z+v)^{r+1}$ with numerators $2v(-1)^r r!$ and $-2z(-1)^r r!$. Every term of the base Pfaffian has disjoint pairs, so the same unnormalized derivative kills $\Delta$. In a mixed insertion only the inserted powers contribute. Thus $D_r$ corresponds to the derivation $L_r$ given by
$$
L_r e_i=[i]_r e_{i+1-r}\quad(i\ge r),\qquad L_r e_i=0\quad(i<r),
$$
where $[i]_r$ is a falling factorial. Surviving indices remain positive. No change of the zero normalization is needed. The padded node can be set to zero after differentiation because its own term has prefactor zero. Equivalently, on Schur $\mathsf Q_\lambda$ the action sums single shifts of a part $i$ to $i+1-r$ with multiplier $[i]_r$, retaining alternating signs on reordering.

This last operator is a finite linear combination from [Liu and Yang, Theorem 1.1, (1)–(4)](https://arxiv.org/html/2206.01066v3#S1). With their $\widehat P_m^{(k)}$ at parameter $-1$, in odd times $t_j=p_j/j$,
$$
D_r=\sum_{k=1}^{r+1}
\frac{r!}{4k!}\left(2\binom{r-1}{k-2}+\binom{r-1}{k-1}\right)
\widehat P_{r-1}^{(k)} .
\tag{5}
$$
Out-of-range binomials vanish. To check the constants, write $a=r-1$ and let $d(x)$ be the same linear combination of their polynomials $d_k(x)$. In the binomial basis their formula is
$$
d_k(x)=\frac{k!(-1)^{k-1}}{2^k}\sum_{l=0}^{k-1}(-2)^l\binom{x}{l}.
$$
The sum over $k$ telescopes, giving $d(x)=r!\sum_l\binom{r-1}{r-l}\binom{x}{l}/4=[x+a]_r/4$. Their shift coefficient is $2d(i-a)-2(-1)^a d(-i)=[i]_r$ since $[a-i]_r=(-1)^r[i]_r$. There is no appended pair for $a\ge0$. This proof treats (5) as a specialization of the prior theorem.

A close match at $r=2$ is [Tselousov, equations (53)–(63)](https://arxiv.org/pdf/2510.01057#page=10). In his strict-partition basis $D_2=(\widehat F_0-\widehat F_1)/6$. The last box in a row of length $i$ has content $i-1$, so $\gamma-1=3i(i-1)$. The diagonal removal has zero coefficient and off the diagonal the extra factor is two. [Mironov, Morozov and Zhabin](https://doi.org/10.1016/j.physletb.2022.137131) also use matrix realizations of Schur operators for spin Hurwitz theory. Their commuting operators diagonalize on Schur functions. Here $D_r$ for $r>1$ lowers weight.

**The Airy coordinate.** For every $r\ge0$ the full field obeys
$$
\begin{aligned}
\Theta Q_r\Theta^{-1}&=(-1)^r e^{p_3/3}D_r e^{-p_3/3},\\
\Theta_- Q_r\Theta_-^{-1}&=-e^{-p_3/3}D_r e^{p_3/3}.
\end{aligned}
\tag{6}
$$
Here $Q_r X=W_r X+\delta_r X$ uses the base variation and single-index drift of [exterior §3](edge-exterior.md#3-changes-of-variable-and-their-leading-terms). Exponentials denote multiplication in the weight completion. Indeed in the first line conjugating the derivatives gives $\Delta^{-1}\sum_i z_i(z_i^2-\partial_i)^r\Delta$ as an operator. On inserted pairs this is precisely the replacement $z^j\mapsto z(z^2-\partial_z)^r z^j$ in each position in turn. On $S(z,v)$ it gives $W_r$ since multiplying by $z+v$ and commuting through the derivatives gives the two source terms and $rW_{r-1}$ in exterior (2). This proves the first line by mixed insertion. Replacing $Z$ by $-Z$ gives the second. The calculation is formal since the conjugation of an order-$r$ differential operator terminates after $r$ commutators with multiplication.

Thus for $r\ge1$ one can also generate the full fields by $Q_r=(-1)^r\exp(B_3/3)L_r\exp(-B_3/3)$. The leading term and all corrections are constrained by the same representation. As a sign check, $[D_r,D_l]=(r-l)D_{r+l-1}$ for $r+l>0$ by the one-variable product rule, giving $[Q_r,Q_l]=(l-r)Q_{r+l-1}$.

## 4. A common endpoint rule

To compare the algorithms we need only the following family of linear tests. For any polynomial in odd power sums write
$$
J_m(A)=\frac{(-1)^m}{m!}\int_{(1+i\mathbb R)^m}
   \Delta^2 A\prod_{i=1}^m e^{z_i^3/3-sz_i}\frac{dz_i}{4\pi i z_i}.
$$
At $m=0$ evaluate at the empty list. These are the tests of [contour (7)](edge-contour.md#3-scalar-integral-for-each-count-coefficient). The argument below works directly with these integrals.

For every finite even word combination $X$ independent of $s$,
$$
J_m(\Theta_- Q_r X)=s^r\partial_s J_m(\Theta_- X).
\tag{7}
$$
In (6) put $A=\Theta_- X$. The summand with distinguished node $i$ has a factor $-z_i$ canceling its reciprocal in the measure. One copy of $\Delta$ is inside the derivatives, the other outside. Integrating $\partial_i^r$ by parts takes it from $e^{p_3/3}\Delta A$ onto $e^{-s p_1}\Delta$, producing $(s-\partial_i)^r\Delta$ after removing the exponential and including the signs. All boundary terms vanish by Gaussian decay of the first factor and polynomial growth of the other on the contour. The denominators $z_i+z_j$ stay away from zero. By (4),
$$
\sum_i z_i(s-\partial_i)^r\Delta=s^r p_1\Delta.
$$
The remaining factor $-p_1$ differentiates in $s$. This proves (7), with the evident empty-list interpretation. Freezing both copies of $\Delta$ during the initial differentiation would omit terms.

On the same tests integration by parts with multiplier $z_i^k$ gives [contour (9)](edge-contour.md#5-integration-by-parts-closes-the-calculation). Explicitly for $k$ odd positive let
$$
T_k A=p_{k+2}A-s p_k A+\delta_k A+
2\sum_{b=1,3,\ldots,k-2}p_b p_{k-1-b}A,\qquad
\delta_k=\sum_{l\ {\rm odd}>0}l p_{l+k-1}\partial_{p_l}.
$$
Then $J_m(T_k A)=0$. Here $\delta_k$ is the contour derivation of (9), distinct from the exterior drift. In the integrand it is the vector field $\sum z_i^k\partial_i$ and the remaining multiplier is its divergence with respect to the full density. The last sum includes the cancellation of the diagonal terms. All identities hold first for distinct nodes and extend after clearing denominators.

**Purely algebraic check on arbitrary order of reduction.** The operators on $\mathbb Q[s,p_1,p_3,\ldots]$ satisfy $[T_k,T_l]=(l-k)T_{k+l-1}$. On any finite list this follows by conjugating the ordinary action on densities by the common density, using the product rule for vector fields. Vary the list size to obtain the polynomial identity. Write $R_k=T_k-p_{k+2}$ where the subtracted symbol denotes multiplication. Reduce $p_{k+2}A$ to $-R_k A$, a strict decrease in power-sum weight counting $s$ as a scalar.

On $p_{k+2}p_{l+2}A$ the difference between the two first reductions, up to overall sign, is
$$
T_k(p_{l+2}A)-T_l(p_{k+2}A)
=(l-k)T_{k+l-1}A-T_k(R_l A)+T_l(R_k A).
$$
Every term on the right is a relation whose *leading* weight is strictly smaller than the starting weight. Indeed $R_l$ raises weight by at most $l$. Induct on weight. For a monomial $A$ the starting weight is $\mathrm{wt}(A)+k+l+4$. The commutator loses three units and the remaining two terms lose at least two. At smaller weights each such relation reduces to zero by choosing its displayed factor first and applying the induction hypothesis. Thus the two first choices give the same collected answer. This covers all ambiguities by linearity, including repeated parts. Replacing $s^p p_1^a$ by $s^p(-\partial_s)^a$ in this order gives a well-defined differential operator. No differentiation of a coefficient is performed during this last replacement.

## 5. Why equality on the tests determines the operator

Suppose an operator of order at most $d$ with polynomial coefficients kills every $J_m(1)$ for $0\le m\le d$. It is zero. This finite separation argument is useful because comparing the two reductions requires an identity of operators, beyond equality on a single function.

Put $\lambda=\sqrt s$ and take $s\to+\infty$ at fixed $m,k$. Differentiate on the original contour, then shift each contour to $\lambda+i\mathbb R$. Horizontal segments vanish by the cubic exponent on every fixed strip with positive real part, and there are no poles between the lines. Substitute $z_j=\lambda+\mathrm i y_j/\sqrt\lambda$, where $\mathrm i^2=-1$. With $M=\binom m2$,
$$
\begin{aligned}
J_m(1)&\sim C_m e^{-2m\lambda^3/3}\lambda^{-3m^2/2},\\
C_m&=\frac{(-1)^{m+M}}{m!(4\pi)^m 4^M}
  \int_{\mathbb R^m}e^{-\sum y_i^2}\prod_{i<j}(y_j-y_i)^2\,dy,\\
\frac{\partial_s^k J_m(1)}{(-\lambda)^k J_m(1)}&\longrightarrow m^k .
\end{aligned}
\tag{8}
$$
Use $0^0=1$. Indeed the phase for each variable is $-2\lambda^3/3-y_j^2-\mathrm i y_j^3/(3\lambda^{3/2})$. The single denominators after scaling have modulus at least one, as do the pair denominators after factoring out $2\lambda$. Each squared difference ratio supplies $-\lambda^{-3}(y_j-y_i)^2/4$ times a factor tending to one. The derivative gives $(-p_1)^k$ before shifting. Gaussian moments dominate the remaining polynomial factors, so the limits follow by dominated convergence with $C_m\ne0$.

Divide row $m$ of the derivative matrix by $J_m(1)$ and column $k$ by $(-\lambda)^k$. The limit is a Vandermonde matrix at $0,\ldots,d$, hence invertible. Every operator coefficient therefore vanishes on an open half-line, proving the assertion.

**Application.** Exterior descent on $X$ produces a polynomial differential operator by (3), strict weight loss in replacing $B_{2r+1}$ by $Q_r$, and the bracket rule. By (7) this operator applied to $J_m(1)$ gives $J_m(\Theta_- X)$. Reducing $\Theta_- X$ by the contour rules gives the same values. Take $d$ equal to the maximum input weight, which bounds both orders. Separation proves equality of the collected operators. This reasoning is independent of a Laguerre expansion, positivity of the Fredholm determinant or a fixed-parameter independence conjecture. When the [identification at (7) of the contour paper](edge-contour.md#3-scalar-integral-for-each-count-coefficient) is made, the tests are precisely the first $d+1$ coefficients of the auxiliary family. These are Taylor coefficients at the origin in $w$. The conclusion concerns the family collectively.

## 6. Checks and limits of the comparison

The [standard-library test](check_schur.py) builds Schur polynomials by the generating series and Pfaffian in [Liu and Yang (8)–(10)](https://arxiv.org/pdf/2103.14318#page=6). It tests the all-ones coefficient using the [shifted hook formula, Alexandrov (5.32)](https://arxiv.org/pdf/2103.17117#page=18), implements the normal ordering in (5) with separate created and original factors, and checks (6) through one extra commutator. It compares mixed words with [full exterior descent](check_exterior.py) and [contour reduction](check_contour.py) including the sign. The full Pfaffian comparison uses the same skew input on both sides.

| Exact comparisons | Routine | Extended |
|---|---:|---:|
| Maximum word weight | 13 | 18 |
| Words reduced both ways | 88 | 253 |
| Leading actions | 163 | 556 |
| Ward relations reduced to zero | 93 | 349 |
| Distinct-index commutator checks | 19 | 122 |
| Full conjugations with $r>0$ | 93 | 349 |
| Normal-ordered actions for $1\le r\le6$ | 198 through weight 9 | 330 through weight 11 |
| Pfaffian coefficients, four shapes and sizes 0–8 | 216 through order 5 | 360 through order 9 |

The Ward tests run over every odd monomial and every positive odd index or distinct pair of indices whose displayed leading weight fits the bound. The four shapes are $0,1/2,1,-1$, including formal checks outside the statistical regime. Reproduce with

```sh
python -B check_schur.py
python -B -c "from check_schur import check, check_w; check(18,9); check_w(11)"
python -B schur_saddle_test.py
```

The [last command](schur_saddle_test.py) uses NumPy and Gauss–Hermite quadrature after the shift. It scales out the prefactors in (8) and the Gaussian Vandermonde integral (from monic Hermite norms). With $d=4$ the maximum absolute change in the scaled entries from 24 to 42 nodes was $3.1\cdot10^{-11}$. At $s=16,64,256,1024$ the determinant of the row-normalized and column-scaled matrix divided by the limiting Vandermonde determinant was respectively $1.530,1.060,1.00734,1.00092$. This is a numerical diagnostic without certified error bounds.

**Attribution and limits.** The Schur expansion, strict-partition basis, multiplication rule and operator algebra have strong precedents above. [Tracy and Widom §4](https://arxiv.org/pdf/hep-th/9211141#page=17) consider Airy kernel spacing asymptotics. Our separation test uses the positive tail of the *auxiliary Hankel* coefficients. [Alexander and Bornemann](https://arxiv.org/abs/2612.24577) and [their public notebooks](https://github.com/Frederik-Alexander/twclosure#readme) treat operator closure for unitary kernels and reconstruct three orthogonal corrections by superposition. That path has a different input from arbitrary skew insertions. These comparisons establish no priority for the Airy specialization, the finite test or the confluence argument.

This note supplies hand arguments for leading spanning and a contour representation satisfying the endpoint rule. The [Lean certificate proof](exterior-certificate.md) establishes the leading span and the full action by a separate argument over the rationals. Its evaluation still assumes the endpoint rule. It has no proof of the identification with the actual skew functional, the estimates for the waves or uniform remainders. The independence question at a single parameter and the matching assumptions in [Bornemann III §1.3](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=7) remain separate. No all-orders certification of Hypotheses I and II, small-sample guarantee or expansion for normalized PCA follows.
