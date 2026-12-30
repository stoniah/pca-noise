# Alternating rank weights and the two border signs

**Literature audit and hand derivation · 31 December 2026**

[Ordered series (1)–(7)](edge-ordered.md) · [Exact checks](check_alternating.py) · [Formal scope](formalization.md)

The finite unsquared series (3) follows from the alternating Pfaffian in [Forrester and Rains, (3.8)–(3.10)](https://arxiv.org/pdf/math-ph/0211041#page=11), de Bruijn integration and [Okada, Theorem 3.4](https://arxiv.org/pdf/1706.01029#page=9). We therefore treat the finite identity as a corollary. The correspondence below works with an arbitrary bounded measurable complex mark, including zeros of the generating function. It gives a second way to check both parities without moving selected columns through an ordered configuration.

## 1. From an alternating product to one Pfaffian

Use the hypotheses and descending chamber of [the ordered calculation](edge-ordered.md#1-selecting-ordered-levels). Use $a=\int b$ and $v,e$ as in (2). In this note $A$ denotes the full matrix $\widehat J$. The ordered calculation later uses that letter for a block of the inverse. Write $u\wedge v=uv^\top-vu^\top$. For a mark $h$ put
$$
a_h=\int h b,\qquad J_h=\int_{x>y}h(x)h(y)b(x)\wedge b(y)\,dx\,dy.
$$
Define $H_h$ by replacing $b$ by $v$ in $J_h$ and adding $(\int h v)\wedge e$. Then
$$
\mathbb E\prod_{j=1}^N(1+(-1)^j h(X_j))
=\frac{\operatorname{Pf}(A-H_h)}{\operatorname{Pf} A}. \tag{A}
$$
This also holds for finite ordered sites with masses absorbed into $b$. With signed determinants and nonzero normalizer the expectation means a ratio of integrals.

**Alternation.** Put $p=1-h$, $q=1+h$. For a decreasing list, the skew matrix with strict upper entries $p_i q_j$ has Pfaffian $p_1 q_2 p_3 q_4\cdots$ in even size. This is the ordered form of Forrester and Rains (3.10) after taking the ratio variables $r_i^2=p_i/q_i$ and scaling row and column $i$ by $q_i r_i$. The identity extends polynomially. Directly, expand along row one and induct. Terms paired with columns 3 and 4 cancel, then 5 and 6, and so on. Only column 2 survives. In odd size append a last column $p_i$, equivalent to a smallest dummy site with $q_*=1$.

**Integration.** Multiply the determinant by this Pfaffian. Integrating over the chamber gives the Pfaffian with upper block
$$
\int_{x>y}p(x)q(y)b(x)\wedge b(y)\,dx\,dy
= J-J_h + a\wedge a_h .
$$
Indeed $h(y)-h(x)$ times the wedge is symmetric under interchange, giving the last term by integration over the full square and division by two. The odd border is $a-a_h$. This is [de Bruijn integration](https://pure.tue.nl/ws/files/1920642/597510.pdf). On sites use [Okada (3.6)](https://arxiv.org/pdf/1706.01029#page=9) with columns $b_i$ and the alternating skew matrix, extending the columns by zero and appending a last unit vector for the odd case. For Lebesgue integrals, antisymmetrically extend the skew entries from $x>y$, expand the determinant and integrate against the Pfaffian on the full product divided by $N!$. Each determinant permutation gives the same integral by relabeling. Each pair integrates to the displayed block and the singleton to the border. Absolute integrability follows from bounded marks and integrable entries.

For even $N$ this already gives $A-H_h$. For odd $N$, with $c=a-a_h$, congruence by $\left(\begin{smallmatrix}I&-a_h\\0&1\end{smallmatrix}\right)$ adds $-c\wedge a_h$ to the upper block, leaving $c$ fixed. The resulting upper block is $J-J_h$. The congruence has determinant one. Setting $h=0$ supplies the denominator of (A).

## 2. Why the sign in the odd coefficient is negative

On finite sites let $T$ have columns $h_i v_i$ in decreasing site order followed by $e$. Let $B$ be skew with every strict upper entry one. Then $H_h=TBT^\top$ and every even principal Pfaffian of $B$ equals one by alternation. [Okada (3.5)](https://arxiv.org/pdf/1706.01029#page=9) gives
$$
\operatorname{Pf}(A-H_h)
=\sum_{|I|\ {\rm even}}
\operatorname{Pf}\begin{pmatrix}A&T_I\\-T_I^\top&0\end{pmatrix}
=\operatorname{Pf}(A)\sum_{|I|\ {\rm even}}
\operatorname{Pf}(T_I^\top A^{-1}T_I).
$$
For the second equality add $T_I^\top A^{-1}$ times the upper block row to the lower one and perform the matching column operation. Only $A$ needs to be invertible. Here the **plus** sign in the Schur complement matters.

With $m$ real sites selected, the final column $e$ occurs exactly for odd $m$. The entries between selected vectors before mark scaling are $D/4$, and the entries against $e$ are $-f/2$ by (2). Factor $h_i/2$ from each selected row and matching column. This gives
$$
\sum_{m=0}^N 2^{-m}\int_{x_1>\cdots>x_m}
\mathcal P_m(D,f)\left(\prod_{i=1}^m h(x_i)\right)\,dx_1\cdots dx_m . \tag{B}
$$
Larger minors vanish by dependence of the $v$ columns. To pass to the integral use successively finer ordered interval partitions exhausting the line, fixing $A,e$ and replacing the site columns $h_i v_i$ by $\int_{\text{cell }i} h v$. Multilinearity integrates the terms on products of distinct cells. The missing same-cell pairs in $H_h$, and collisions in (B), tend to zero by dominated convergence off the diagonals. The product of the column norms gives an integrable majorant up to fixed constants. Taking $h=w\mathbf1_{(s,\infty)}$ proves (3) including its termination.

**Independent check of (4).** In the block Pfaffian with $T_I=P$ of width $2r$, all new coordinates must pair with old ones. In the exterior expansion this picks the factors $P_j\wedge e'_j$ once each, where $e'_j$ are the new axes. Moving these axes to the end contributes $(-1)^{\binom{2r}{2}}=(-1)^r$. The remaining old pairs give the divided power in (4). Comparing with the Schur complement recovers exactly its sign.

## 3. An adjacent polynomial basis for either parity

For a positive measure $\nu$ on the line with finite absolute moments through degree $N-1$ and at least $N$ support points, write $Z_j$ for the integral of the positive Vandermonde on one ordered chamber, $Z_0=1$. Take the power-one Vandermonde law and write
$$
P_j(z)=\mathbb E_j \prod_{\ell=1}^j(z-X_\ell),\qquad
R_j=\frac{Z_j}{Z_{j+1}}P_j,\qquad 0\le j<N.
$$
The following is a consequence of [Chang, He, Hu and Li, (2.7) and Theorem 2.3](https://arxiv.org/pdf/1712.06382#page=8). With kernels taken relative to $\nu$,
$$
\frac{f_N}{2}=R_{N-1},\qquad
\frac{D_N}{4}=\sum_{j=0}^{N-2}R_j\wedge R_{j+1}. \tag{C}
$$
Here a wedge of functions denotes $g(x)k(y)-k(x)g(y)$. For density $\omega$ multiply each evaluation by $\omega$ to return to Lebesgue measure.

**Check of conventions.** Use the ascending form
$$
[g,k]=\int_{x<y}(g(x)k(y)-k(x)g(y))\,d\nu(x)d\nu(y),\qquad Lg=\int g\,d\nu .
$$
Take the paper's moments $\mu_{ij}=[x^i,x^j]$, $\beta_i=L(x^i)$. In ascending order with increasing monomial degrees, de Bruijn gives $\tau_j=Z_j$. Even with atoms the full product proof works, since tied variables give equal determinant columns. The odd border $d_0$ comes **first**, with entries $\operatorname{Pf}(d_0,i)=\beta_i$. Moving a last border to the front through an odd number of indices and reversing its sign preserves the Pfaffian. Append a column of powers of $z$ after the $j$ ascending variables and integrate the first $j$ columns. Expansion along the last column gives (2.7) for $P_j$ since the Vandermonde acquires exactly $\prod(z-X_\ell)$. Applying $L$ to the evaluation column gives $LR_j=1$ for even $j$ and zero for odd $j$ by a repeated border.

For $i<j$, the even $j$ polynomial pairs to zero with every lower degree. For odd $j$, $[R_j,g]=-Lg$ through degree $j$. These are precisely the needed parts of Theorem 2.3. They also follow by replacing the evaluation column by the pairings with a monomial of lower degree (also equal degree for odd $j$). In the even case this duplicates a column and matching row. In the odd case subtract the existing column and row, leaving only the missing $d_0$ pairing $-Lg$ times the normalizing Pfaffian. Thus $[R_i,R_j]=1$ for even $i$, odd $j$, and zero otherwise for $i<j$. This argument allows vanishing individual moments and only uses the nonzero normalizers through $Z_N$.

The descending $J$ is the **negative** of this matrix, with $a_i=\mathbf1_{i\ {\rm even}}$. In this basis let $U$ be skew with ones just above the diagonal and zero further above. The columns of $JU$ are $J_{\cdot,k-1}-J_{\cdot,k+1}$ with out-of-range columns zero. They give $JU=I$ in even size and $JU=I-a e_{N-1}^\top$ in odd size. Also $Ua=-e_{N-1}$ in even size and $Ua=0$, $Je_{N-1}=0$ in odd size. Thus the inverse has upper block $U$ in both cases and last column above the border $-e_{N-1}$ in odd size. An invertible basis change cancels in (2), proving (C).

For Laguerre weight $x^{(d-1)/2}e^{-x/2}$ at fixed $d>-1$, (5) at size $j+1$ gives $R_j=c_j L_j^d$ with $c_j=(-1)^j 2^{-(d+1)/2}\Gamma((j+2)/2)/\Gamma((j+d+1)/2)$, including $j=0$ by direct integration. Duplication gives $c_j c_{j+1}=-(j+1)!/(4\Gamma(j+d+1))$. This recovers the descending wedge orientation in Section 3 of the ordered calculation.

## 4. Which prior results match?

[Bornemann III (3.4)](https://arxiv.org/pdf/2506.18673#page=12) supplies the auxiliary count combination. Ordinary multiplicative weights act on every rank alike, as in [Rains](https://arxiv.org/pdf/math/0006097#page=2) and the [finite count calculation for GOE and LOE](https://arxiv.org/abs/2411.15635). The Forrester–Rains identity implements the alternating weights before integration. Okada's summation then gives the scalar series directly.

For decreasing fixed points $y_1>\cdots>y_m$, the signed density of selecting them, relative to $\nu^m$, is
$$
(-1)^{m(m+1)/2}\frac{Z_{N-m}}{Z_N}
\prod_{i<j}(y_i-y_j)\ \mathbb E_{N-m}\prod_{i=1}^m\prod_{\ell=1}^{N-m}(y_i-X_\ell).
$$
Moving selected columns to the front proves this by factoring the Vandermonde. Thus characteristic-polynomial identities apply directly. Compare [Borodin and Strahov, Theorem 1.2.1(i)](https://arxiv.org/pdf/math-ph/0407065#page=2) with empty denominator and even positive background size and even $m$ in its stated range. [Kieburg and Guhr, (4.11)](https://arxiv.org/pdf/0912.0658#page=10) include both background parities for an even number of numerator factors and no denominator. Their [extra variable at infinity, (3.18)–(3.19)](https://arxiv.org/pdf/0912.0658#page=7) is relevant for odd products. The proof of (A) needs no such limit.

Public code already uses the [all-ones upper triangle and dummy site](https://github.com/toyuzuko/cplib/blob/e5164c8f9764ac823714aef55fa644597f165829/cplib/mathematics/matrix.py#L1097-L1101) for a path-counting problem. More directly, an [external Lean file](https://github.com/google-deepmind/formal-papers-2024/blob/386f845dce130a8604f86e8df99303918c544a9f/arxiv/2404.00281/Papers/arxiv_2404_00281/SkewOrthogonalBrownian.lean#L312-L475) contains even and odd ordered de Bruijn statements and [partial skew relations](https://github.com/google-deepmind/formal-papers-2024/blob/386f845dce130a8604f86e8df99303918c544a9f/arxiv/2404.00281/Papers/arxiv_2404_00281/SkewOrthogonalBrownian.lean#L1172-L1233). The [zero-degree counterexample](https://github.com/google-deepmind/formal-papers-2024/blob/386f845dce130a8604f86e8df99303918c544a9f/arxiv/2404.00281/Papers/arxiv_2404_00281/SkewOrthogonalBrownian.lean#L1400-L1410) there rules out an even relation **without** a Kronecker delta. The version of [Yao and Li, Proposition 3.13](https://arxiv.org/pdf/2404.00281#page=11) inspected here already displays that delta. We do not infer an error in the coefficient from the name of the Lean declaration. This is a source comparison only. That project [pins Lean 4.36.0](https://github.com/google-deepmind/formal-papers-2024/blob/386f845dce130a8604f86e8df99303918c544a9f/arxiv/2404.00281/lean-toolchain). We have neither imported nor built it here.

**Reproduction.** Run `python3 -B check_alternating.py`. For $1\le N\le7$ direct determinant sums agree with both (A) and the subset series (B) evaluated by rational matrix inversion in 35 tests, including nonmonotone marks and zero numerators. Suppressing the border update changes 16 answers. Separately, characteristic polynomials from weighted configurations on irregular signed sites give the claimed moments and reproduce all 2,032 signed subsets using (C), including overfilled sets. The script reuses the basic recursive Pfaffian evaluator from [the original checks](check_ordered.py). These are finite calculations.

**Scope.** Treat (3) as a specialization of known identities. The comparison leaves open how closely the precise two-wave translation formula (7) matches earlier work. It supplies no all-orders error bound, no resolution of [Bornemann III's hypotheses](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15) and no correction for column normalization in PCA.
