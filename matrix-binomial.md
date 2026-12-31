# Conditional moments of random projections and the permutation CDF

**Literature comparison and candidate hand proofs · 31 December 2026**

[Permutation audit](permutation-audit.md) · [Three-column flow](orbit-flow.md) · [Exact checks](check_matrix_binomial.py)

The random frame operator here already has a name in regression theory. It is the rank-one **matrix binomial ensemble** of Bryc and Letac. A second close precedent comes from field theory. The signed sixth-degree structure constant below can be read off from a published hypercubic beta function.

Two questions remain after accounting for those precedents. How accurately does a conditional Gaussian moment identity survive column normalization? Does that accuracy change the number of directions needed to approximate the whole random permutation CDF? In the notation of the [previous audit](permutation-audit.md#1-statement) the proposed answers are

* The discrepancy $|\alpha_{448}-6\alpha_{88}|$ has sharp worst-case order $1/n$ on the unit ball of spectral tests and on spectral threshold indicators. The same order holds for every fixed nontrivial partition in Section 2.
* After the exact fourth pair and six further common output directions, the optimal worst-case root mean square error $d_6$ is of order $n^{-15/2}$ for centered permutations and $n^{-8}$ for signed permutations. The upper bounds also hold with the supremum over thresholds inside the norm. The difference comes from three interacting sixth harmonics.

Both results assume independent uniform unit columns in intrinsic dimension $n$ and $p/n$ in a compact subset of $(0,\infty)$. The second uses exhaustive group averages and exact coefficients. Neither is a rate specifically for the largest root.

## 1. Which regression is already known?

Write $P_i=u_i u_i^\top$, $U=(u_1,\ldots,u_p)$, $A=\sum_iP_i$ and $C=U^\top U$. The $P_i$ are independent Haar rank-one orthogonal projections. [Bryc and Letac, Definitions 3.1–3.2 and Proposition 3.5](https://arxiv.org/pdf/1009.4653#page=11) give $A\sim\mathrm{Bin}(p,1,0,\ldots,0)$ in the real case. For $p=2N$ take $X,Y$ the two half sums. Their [equation (1.2)](https://arxiv.org/pdf/1009.4653#page=2) specializes to
$$
\mathbb E[(X-Y)^2\mid A]=\frac{pA-A^2}{p-1}.
\tag{1}
$$
This is also immediate by randomizing the two halves. Distinct signs have mean product $-1/(p-1)$ and $P_i^2=P_i$. More generally a product of projections with **all distinct labels**, averaged conditionally on $A$, need not be obtained just by replacing each factor by $A/p$. Even two factors give $(A^2-A)/(p(p-1))$.

The contraction in (1) is ordinary matrix multiplication. It traces one index between the two factors. Here we retain trace-free tensors, including the degree-eight component of four copies of one projection. The identity $P_i^2=P_i$ erases precisely the information needed if one uses ordinary powers instead. [Letac and Wesołowski, Theorem 3.1](https://arxiv.org/pdf/1004.3148#page=4) impose regression identities on a decomposition of **all** quadratic forms to characterize Wishart laws under their hypotheses. The single contracted identity does not supply those hypotheses.

The Laplace transform in [Bryc and Letac, Proposition 6.3](https://arxiv.org/pdf/1009.4653#page=43) is also the Bingham normalizer in the real rank-one case. Tilting the joint distribution by $\exp(\operatorname{tr}\Theta A)$ makes the columns independent with Bingham parameter $\Theta$ and leaves the conditional distribution given $A$ unchanged. [Bagyan and Richards, Propositions 2.1 and 3.2](https://arxiv.org/pdf/2303.10290#page=4) control series remainders for this normalizer and its gradient when $\|\Theta\|_{\rm F}\le c n^{r/2}$ with $0\le r<1$. [Luo, Xu and Zhang](https://arxiv.org/abs/1612.01015) compute Bingham moments, and [the public Bingham implementation](https://github.com/igilitschenski/deep_bingham/blob/c4f7cf47d251a7dafb5b465cb282ded844e96dcc/bingham_distribution.py#L465-L493) fits a distribution to the empirical second moment. These are relevant to the forward transform. A bound on selected exponential tests still needs an inversion estimate to control a supremum over unit spectral $L^2$ tests.

## 2. The Gaussian identity and the spherical error

Fix an integer $m\ge2$ and a partition $\lambda=(a_1,\ldots,a_k)$ of $m$ into positive parts. On designated distinct columns numbered $0,\ldots,k$ consider
$$
\prod_{i=1}^k (u_0^\top u_i)^{2a_i}.
$$
Project onto the top harmonic in each column, of degrees $(2m,2a_1,\ldots,2a_k)$, to obtain $G_\lambda$. We call column zero the pole. Every invariant pairing must join every pole index to a partner, so this block of a spectral $f$ is $\alpha_\lambda(f)G_\lambda$. This uses a **fixed labeling**, with no division by multiplicities of repeated parts. Let $b_\lambda=m!/\prod_i a_i!$. The claim is
$$
\sup_{\|f\|_2\le1,\ f\ \mathrm{spectral}}
|\alpha_\lambda(f)-b_\lambda\alpha_{(m)}(f)|
\asymp_m n^{-1}\qquad(k\ge2).
\tag{2}
$$
Constants may depend on the aspect ratio bounds. Here $\alpha_{(2,2)}=\alpha_{448}$ and $\alpha_{(4)}=\alpha_{88}$ in degree eight. The choice $(2,2)$ gives the constraint from [Section 6 of the audit](permutation-audit.md#6-one-degree-eight-slot-forces-a-common-coefficient), with the previous $O(n^{-1/2})$ improved to $O(n^{-1})$.

### Why the multinomial factor is classical

Take complex vectors $z,w$ with $z^\top z=w^\top w=0$ and $z^\top w=1$, using bilinear products. For instance take $(e_1\pm i e_2)/\sqrt2$. Put $c_j=j!/\prod_{a=0}^{j-1}(n+2a)$. Then
$$
\alpha_\lambda(f)=
\frac{\mathbb E[f(C)\,(w^\top u_0)^{2m}\prod_i(z^\top u_i)^{2a_i}]}
{c_{2m}\prod_i c_{2a_i}} .
\tag{3}
$$
Indeed the pure powers are harmonic. Pairing with the graph gives one per edge and one radial factor per slot by [the sphere Wick formula](https://arxiv.org/pdf/0709.1999#page=2). There is no complex conjugation in this test.

For comparison use independent $N(0,I/n)$ columns $x_i$, leave the pole fixed, and set $B=\sum_{i\ne0}x_i x_i^\top$. Condition on $B$ and the pole. The partner matrix is right orthogonally invariant. Averaging a fixed linear combination of its rows over this action gives
$$
\mathbb E\left[\prod_{i=1}^k(z^\top x_i)^{2a_i}\mid B,x_0\right]
=\frac{\prod_i(2a_i-1)!!}{\prod_{j=0}^{m-1}(p-1+2j)}(z^\top Bz)^m .
\tag{4}
$$
First take real $z$ and use a sphere in dimension $p-1$, then use polynomial identity for complex $z$. This argument includes singular $B$. For the usual full-rank polar description see [Tropp, Proposition 9](https://arxiv.org/pdf/1102.0534#page=7). In the Gaussian version of (3) the Wick factors are $j!n^{-j}$. Since $(2a-1)!!/(2a)!=1/(2^a a!)$, the ratio is **exactly** $b_\lambda$ for every spectral test. This calculation is a direct consequence of classical formulas. Individual column normalization removes the continuous right action used in (4).

## 3. Getting the missing half power

We use a polynomial vector field in place of a reflection. The distinction matters because the scalar products below are rational functions of $n$. A nonzero rational function cannot have leading power $n^{-j-1/2}$ for integer $j$.

### A bound for fixed harmonic components

For a fixed product harmonic block of total degree $2s$, the norm of the component of a spectral $f$ on one specified labeling is at most $C p^{-s/2}\|f\|_2$ by [the direct descent](permutation-audit.md#2-a-direct-bound-on-spectral-components). Here only fixed degrees occur. We recall an alternative proof from [the polynomial flow](orbit-flow.md#2-a-rotation-on-three-columns) to isolate the needed inputs.

On three columns $u,v,w$ write $x=\sqrt n\,u^\top v$, $y=\sqrt n\,u^\top w$, $t=\sqrt n\,v^\top w$ and differentiate by
$$
Du=t(yv-xw),\quad Dv=y(xw-tu),\quad Dw=x(tu-yv).
$$
This is tangent, divergence free in each slot by skew symmetry with the other two fixed, and preserves $A$ by skew mixing of the three columns. Thus $\langle f,D^2h\rangle=0$ for smooth $h$ even when $f$ is only in $L^2$, by differentiating the flow on $h$. If $h$ has degree $\ell\ge4$ in $u$ and uses neither fresh column $v,w$, the singleton terms on the triple in $D^2h$ are
$$
-\frac{2\ell(\ell+n-2)}{n+2}h(u),\qquad 0,\qquad 0 .
\tag{5}
$$
Outside arguments are suppressed. To see the first identity integrate by parts once, using $\mathbb E[Du(Du)^\top\mid u]=2(I-uu^\top)/(n+2)$ from the second and fourth sphere moments. The cross terms vanish because $Dh(u)$ remains harmonic of degree $\ell$ in $u$ and differentiating a test at $v$ or $w$ gives a quadratic in $u$. The constant term on the triple vanishes by divergence. The map $h\mapsto D^2h$ has bounded norm at fixed $\ell$ on the space of degree-$\ell$ harmonics. Its squared norm form is rotation invariant, so test a normalized zonal polynomial. Its coefficients in scaled cosine coordinates are bounded by convergence of the fixed moment matrix to the Gaussian one. Derivatives of the scaled cosines among the triple and the fixed axis are polynomials in those cosines with bounded coefficients. Hölder and the fixed sphere moments give the bound.

Every remaining term after product harmonic projection has one or two additional active labels, preserves all outside degrees, and has total degree at least the original by rotation equivariance on the triple. For the last fact a degree-$\ell$ source contains plane frequency $\ell$, absent in a lower total degree target, and the source is irreducible. The number of terms is bounded at fixed starting degree. Evenness holds in every column. Starting with fewer than $s$ active labels, act on a degree at least four and iterate (5) in the pairing with $f$ until at least $s$ labels are active. Degree cannot decrease, so such a slot always exists before stopping. The number of iterations is bounded, with only fixed degrees encountered. On $j\ge s$ active labels the component of $f$ is bounded by $\binom pj^{-1/2}\|f\|_2$ by symmetry and orthogonality. This proves the fixed-block bound.

### The first higher degree

Here $s=2m$. In what follows the test kernel is an **unnormalized** graph $G_\lambda$ and the flow acts on a partner of degree at least four. By [the distinct-index estimate](permutation-audit.md#4-which-harmonic-blocks-survive), a fixed invariant graph of total degree $2s$ has second norm $\asymp n^{-s/2}$, and the Gram matrix of the graph basis after multiplying each by $n^{s/2}$ is uniformly well conditioned.

Consider a fixed labeled descendant block of $D^2G_\lambda$ of total degree $2s+2$. For any unnormalized invariant graph $M$ in this block,
$$
|\langle D^2G_\lambda,M\rangle|
\le C n^{-s/2}n^{-(s+1)/2}.
$$
The scalar on the left before taking absolute values is a rational function of $n$ for all large $n$. Indeed the field has integer powers of $n$ because the scaled cosines occur in pairs. Trace removal in each harmonic projection uses the Laplacian and rational dimension coefficients. Integrating a fixed inner-product polynomial uses only sphere pairings with rational denominators and closed index sums contributing powers of $n$. This calculation uses a fixed number of labels, so $p$ does not enter. Consequently the scalar is $O(n^{-s-1})$. Summing over the bounded graph basis and using its Gram bound proves
$$
\|\operatorname{proj}_{\rm block}D^2G_\lambda\|_2\le C n^{-(s+1)/2}.
\tag{6}
$$
Common rotation invariance of $D^2G_\lambda$ is essential. The estimate gains $n^{-1/2}$ over using only the flow norm.

### Descent leaving the pole fixed

Let $f$ have zero coefficient for $(1,\ldots,1)$, the $m$ distinct quadratic partners. We claim every component with pole degree $2m$ and partner total $2m$ has norm $O(n^{-s/2-1})\|f\|_2$ on the given labels. Proceed downwards in the number of partners. At $m$ the claim holds by assumption. Otherwise use (5) on any partner of degree at least four and pair with $f$.

* At unchanged total degree there are more partners, still forming a star. The inductive estimate applies.
* At total degree $2s+2$ combine (6) with $O(p^{-(s+1)/2})\|f\|_2$ on the test component.
* At total degree $2s+4$ or above combine the ordinary flow norm with $O(p^{-(s+2)/2})\|f\|_2$.

In all cases the pairing is $O(n^{-s-1})\|f\|_2$. Divide by the nonvanishing multiplier in (5) and the graph norm $\asymp n^{-s/2}$ to prove the induction. In particular every $\alpha_\lambda(f)$ on this kernel is $O(n^{-1})\|f\|_2$.

Write $Z_j=\operatorname{tr}C^j-\mathbb E\operatorname{tr}C^j$. The fixed-block bound gives $\|\alpha_\lambda\|=O(1)$. Also $\|Z_j\|_4=O_j(1)$ by [the net, Poincaré and polynomial bounds](permutation-residual.md#4-a-sixth-trace-witness). The alternating walks at length $2m$ give $\alpha_\lambda(Z_{2m})=2b_\lambda$. Thus subtracting $\alpha_{(1,\ldots,1)}(f)Z_{2m}/(2\cdot m!)$ puts $f$ in the kernel at bounded norm cost. The subtracted part satisfies the relation exactly. This proves the upper bound in (2).

## 4. A witness for every partition

The next trace gives an explicit defect. For fixed $m,\lambda$ and large $n,p$,
$$
\frac{\alpha_\lambda(Z_{2m+1})}{2(2m+1)b_\lambda}
=1+\frac{p-k-1}{n}
+\sum_{i=1}^k\left(1-\frac{a_i}{m}\right)\frac{2a_i+1}{n+4a_i}.
\tag{7}
$$
In a cyclic word every visit supplies at most two legs. The target degrees use $2m$ visits. At that length one must alternate the pole with a partner, giving two parities and $b_\lambda$ orders. At length $2m+1$ there is exactly one surplus visit.

1. With one loop, delete the repeated letter. There are $2m+1$ cyclic positions for that loop and the remaining alternating word is read from the deletion. Two loops lose too much degree.
2. With one fresh letter, integrate it out, replacing its two incident edges by their shortcut times $1/n$. Only a loopless alternating shortcut contributes. The same count applies for each of $p-k-1$ fresh letters.
3. Otherwise the extra visit is at a partner $i$. The pole cannot have $m+1$ visits in a loopless word. Between the $m$ poles exactly one gap has two letters $i,j$ with $j\ne i$, in either order. The extra letter has to be in this gap. If all its neighbors were poles, tracing two legs there would lose two pole degrees. For given $i,j$, choose the exceptional edge in $2m+1$ positions, its orientation in two ways and the remaining singletons in $b_\lambda a_j/m$ orders. At $i$ there are $2a_i+1$ contractions pairing its $j$ leg with a pole leg. The weight per contraction is $1/(n+4a_i)$ since $\Delta(|x|^2 H_{2a_i})=2(n+4a_i)H_{2a_i}$ for harmonic $H_{2a_i}$. Summing over $j\ne i$ yields the last term.

Subtract the one-part case. The result is
$$
\frac{\alpha_\lambda(Z_{2m+1})-b_\lambda\alpha_{(m)}(Z_{2m+1})}{2(2m+1)b_\lambda}
=\frac{2(m^2-\sum_i a_i^2)}{mn}+O_m(n^{-2}).
\tag{8}
$$
This coefficient is strictly positive when $k\ge2$. For $(2,2)$ the exact unscaled difference is $108(5/(n+8)-1/n)$ as in [the ninth-trace check](permutation-audit.md#why-exact-proportionality-fails). Thus (2) is sharp. Clip $Z_{2m+1}$ at a large fixed $K$. Its change in second norm is $O_m(1/K)$ and the **difference functional** in (2) changes by $O_m(1/(nK))$. Integrating threshold indicators on $[-K,K]$ gives the same order for the supremum over spectral indicators, already using this one trace.

## 5. The sixth harmonic and an exact precedent in field theory

Write $P$ for exhaustive independent column averaging. In the signed model the group permutes $n$ coordinates and changes their signs. The centered model permutes $n+1$ coordinates on the hyperplane of zero sum. Let $w_i$ be the ambient axes projected to the intrinsic space, $N=n+\delta$ with $\delta=0,1$ respectively, $r=n/N$ and $S_j(x)=\sum_{i=1}^N(w_i^\top x)^j$. Thus $S_2=|x|^2$ and $w_i^\top w_j=\mathbf1_{i=j}-\delta/N$.

Flatten a symmetric trace-free sextic tensor onto ordered triples of indices. For an orthonormal Frobenius basis $E_a$ of the group-invariant sextic harmonics define
$$
R_\delta=\sum_{a,b,c}\operatorname{tr}(E_a E_b E_c)^2 ,
\tag{9}
$$
where the scalar trace is squared. This is the squared Frobenius norm of the projection of the graph with three edges on each of the three pairs, with no normalization of the original graph. Indeed each edge contracts a pair of indices. In the language of spherical integration this is a sum of squares of triple-product integrals, since for trace-free tensors each surviving Wick pairing joins each pair of vertices three times. The conversion from trace to integral is $(6!)^3/((3!)^3\prod_{j=0}^8(n+2j))$.

For $n\ge5$ a basis before normalization is
$$
\begin{aligned}
V&=S_6-\frac{15r}{n+8}S_2 S_4+
              \frac{30r^2}{(n+8)(n+4)}S_2^3,\\
W&=S_3^2-\frac9{n+8}S_2 S_4+
              \frac{21n+24}{N(n+8)(n+4)}S_2^3
              \quad(\delta=1\ \text{only}).
\end{aligned}
\tag{10}
$$
Use $V$ alone for signed permutations. These follow by applying the intrinsic Laplacian, using $\Delta S_6=30r S_4$ and, after centering, $\Delta S_3^2=18(S_4-S_2^2/N)$. Independence follows from the power-sum generators through degree six modulo $S_2$. The [invariant count](orbit-proof.md#2-counting-the-dimensions) is classical. In particular [Ben Alì Zinati and Codello, Section 2.3.2](https://arxiv.org/pdf/1707.03410#page=7) already list exactly the four degree-six monomials before trace removal for simplex symmetry. See also [Nozaki and Sawa, degree six for type B](https://arxiv.org/pdf/1102.4891#page=13).

### The signed coefficient can be recovered from a published polynomial

For sextics the product used here contracts three indices and symmetrizes the remaining six. It is the product in [Flodgren and Toriumi, equation (17)](https://arxiv.org/pdf/2612.43923#page=8) up to scalar convention. Their tensor model uses a different symmetry. More directly, [Ben Alì Zinati, Codello and Zanusso, equations (5.1) and (5.8)](https://arxiv.org/pdf/2104.03118#page=13) give the hypercubic basis $S_2^3,S_2S_4,S_6$ and a quadratic term in the third beta function. Divide that term by its coefficient on the square of the third coupling. At coefficients $(a,b,1)$ the result is
$$
\frac{75+60a+120b+(n+32)b^2}{75}.
$$
The normalization sets the $S_6$ output of $S_6$ times itself to one. Substituting $a=30/((n+8)(n+4))$, $b=-15/(n+8)$ gives
$$
\frac{\operatorname{tr}V^3}{\operatorname{tr}V^2}
=\frac{(n-4)(n^2+3n-16)}{(n+4)(n+8)^2}\qquad(\delta=0).
\tag{11}
$$
The $S_6$ coefficient reads off the harmonic part since the other two monomials are trace terms. Pairing the product with $V$ gives $\operatorname{tr}V^3$. The [independent contraction check](check_matrix_binomial.py) reproduces the value. Treat this signed structure constant as prior algebra.

### Why the centered value has a different order

One can see the effect without the exact formulas below. In the signed model $V$ differs from $\sum_i w_i^{\otimes6}$ by $O(1)$ in Frobenius norm by the trace-removal estimate in [Section 5 of the audit](permutation-audit.md#5-normalizing-the-outputs). The latter is a rank-$n$ orthogonal projector on triples. Thus $\operatorname{tr}V^2\sim n$ and $\operatorname{tr}V^3\sim n$ by Cauchy–Schwarz and bounded operator norm. This gives $R_0\sim1/n$.

For the centered model let $T=\sum_i w_i^{\otimes3}$. Its squared norm is $\sim n$, and as a map from one index to two its norm is bounded by the Gram row sums of the corresponding synthesis matrices. The symmetric tensor representing $S_3^2$ has flattening
$$
\tfrac1{10}TT^\top+O_{\rm op}(1).
$$
Two of the twenty choices of the first triple retain the partition. Every mixed choice is a tensor product of two proper flattenings of $T$, up to index permutations. In (10) the corrections to $S_3^2$ have Frobenius norm $O(1)$ by $\|S_2\|_{\rm F}=\sqrt n$ and $\|S_4\|_{\rm F}=O(\sqrt n)$. The squared Frobenius norm of $W$ is $\sim n^2/10$. To see this pair the unsymmetrized $T\otimes T$ against its symmetrization. A mixed term is a sum of fourth powers of singular values of a proper flattening, hence $O(n)$. The two retained terms each give $\|T\|_{\rm F}^4$.

Consequently $W/\|W\|_{\rm F}$ has one eigenvalue tending to $1/\sqrt{10}$ and all others bounded by $O(1/n)$ in absolute value. Its cube trace tends to $1/(10\sqrt{10})$. In either model $V$ has bounded operator norm, by the Gram bound on the cubed axes and the same trace estimate. In particular $|\langle V,W\rangle|=O(n)$ by the rank-one term and the Frobenius norms of the other terms. Orthogonalizing $W$ against $V$ changes its normalized version by $O(n^{-1/2})$ in Frobenius norm. Every mixed trace using normalized $V$ is $O(n^{-1/2})$ by its operator norm. Thus
$$
R_1\longrightarrow 1/1000 .
\tag{12}
$$
The difference comes from the harmonic of the squared cubic sum. A comparison based only on the two invariant dimensions misses its large eigenvalue.

### Exact size and a reproducible polynomial check

Put $D=n(n-2)(n-1)(n+4)(n+8)^3$. The values for every integer $n\ge5$ are
$$
R_0=\frac{(n-4)^2(n^2+3n-16)^2}{D},\qquad
R_1-R_0=\frac{H(n)}{1000D(n-4)(n-3)(n+1)},
$$
with
$$
\begin{aligned}
H(n)={}&n^{10}+46n^9-1883n^8+16716n^7+378396n^6-787992n^5\\
 &-14454304n^4+9215360n^3+122923520n^2+190156800n-25804800 .
\end{aligned}
$$
All coefficients of $H(6+t)$ are positive and $H(5)>0$. The small limiting constant in (12) makes a large difference to interpretation.

| Intrinsic dimension | $R_0$ signed | $R_1$ centered |
| ---: | ---: | ---: |
| 5 | 0.00048551 | 0.01706323 |
| 16 | 0.01285714 | 0.01501147 |
| 64 | 0.01035491 | 0.01138179 |
| 512 | 0.00185314 | 0.00289696 |
| 1000 | 0.00097341 | 0.00199801 |
| 10000 | 0.00009973 | 0.00110241 |

These entries measure projected tensor energies. They differ by about ten percent at dimension 64 despite the different asymptotic powers. An additional [direct polarization](check_matrix_binomial.py) check gives zero signed energy at $n=4$, below the range of the two-model formula. None of these values measures a finite-sample CDF error.

Here is a computer-assisted derivation with an a priori degree bound. Scale both basis elements in (10) by $N^2(n+8)(n+4)$ so their coefficients are polynomials of degree at most four. The trace of a product of $j=2,3$ such tensors uses $3j$ edges and at most $3j$ independently summed row labels. Expand each edge as equality minus $\delta/N$ and multiply by $N^{3j}$. The degree is at most $4j+3j+3j=10j$ from the tensor coefficients, edge denominators and free labels. Thus the scaled Gram matrix has polynomial entries of degree at most 20, and the scaled array of third traces at most 30. The factors cancel in (9) by contracting two third-trace arrays with three inverse Gram matrices. In dimension two the numerator degree is at most $60+3\cdot20=120$ and the cubed determinant has degree at most 120. The one-dimensional case is easier. Both claimed rational expressions have degree at most ten in numerator and denominator. After cross multiplication, 131 exact evaluations suffice. The Gram matrices are invertible by (10).

[The script](check_matrix_binomial.py) symmetrizes each tensor, counts equalities for all traces, and verifies both identities for $n=5,\ldots,135$. It also constructs explicit matrices on unordered triples at $n=5$ by direct polynomial expansion as a check on the equality counts. The asymptotic orders used below have the separate hand proof above.

## 6. The optimal error with six output directions

For clarity define $Bf=P(f-\mathbb Ef)-\langle Q,f\rangle P Q$, with $Q$ the unit sum of fourth-degree zonal pairs. For $f_x=1_{\{Y\le x\}}$ and $Y$ any spectral statistic, set
$$
d_6=\inf_{\dim D\le6}\ \sup_{Y,x}\|(I-\Pi_D)B f_x\|_2 ,
$$
where $\Pi_D$ is orthogonal projection onto a common output space. We claim
$$
d_6\asymp
\begin{cases}
n^{-15/2} & \text{centered permutations},\\
n^{-8} & \text{signed permutations}.
\end{cases}
\tag{13}
$$
In each case the same order holds when the supremum over $x$ is moved inside the second norm. The approximating space is the span of
$$
W_{66},\ W_{444},\ W_{446},\ W_{4444},\
W_{448}+W_{88}/6,\ W_{466}
$$
with [the previous graph normalizations](permutation-audit.md#5-normalizing-the-outputs). Subscripts give the harmonic degrees on the active columns.

### Upper bound

Through total degree 16 all contributions are captured except the error of combining $448$ and $88$. By (2) and $\|W_{88}\|_2=O(n^{-7})$ that error is $O(n^{-8})\|f\|_2$. For total degree $2s$ on $k$ active labels, [the graph estimate](permutation-audit.md#4-which-harmonic-blocks-survive) costs $O(n^{-s+k/2})\|f\|_2$, with a further factor $n^{-1/2}$ when a fourth vertex splits its edges between neighbors. Each active degree is even and at least four. The centered upper bound now follows at once from the previous audit. For the sharper signed bound consider the possible exceptions.

* At $s=9,k=3$ the only triples are $468$ and $666$ by the triangle inequalities. The first has a split fourth vertex. In the second the gain follows from $\sqrt{R_0}=O(n^{-1/2})$ in place of the bounded projected graph norm.
* At $s=9,k=4$ the graph has degrees $4446$. It is connected, since a two-vertex component requires equal degrees and the other pair would then have unequal degrees. There are two vertex-disjoint edges. Indeed a connected simple support on four vertices without such a matching must be a star, impossible since the largest degree is less than the sum of the others. Merge along both matched pairs first, contracting all parallel edges of each pair. A proper split of a normalized fourth tensor gains $n^{-1/2}$. The same holds for a normalized **signed** sixth tensor in any proper split. The unprojected sum of sixth powers of orthogonal axes has operator norm one in each split, the trace correction has Frobenius norm $O(1)$ and the original Frobenius norm is $\asymp\sqrt n$. Each matched pair has at least one proper split by connectedness. The gains multiply to $O(n^{-1})$ before the last contraction.
* At $s=10,k=5$ all degrees equal four. With an odd number of vertices at least one must split. All other cases through total degree 34 already cost $O(n^{-8})$ or less by $k\le\lfloor s/2\rfloor$.

To check the CDF supremum use [the earlier tail estimate](permutation-audit.md#the-list-and-the-tail) with cutoff 34. A slot of degree at least 36 has squared contraction $O(n^{-27})$. Otherwise retain between 36 and 68 total degrees by adding whole slots until reaching 36. Fixed Haar moments give squared contraction $O(n^{-18})$. On the probability scale, integrating out a uniform tie mark gives nested spectral tests of mean $t$ with increments of norm at most $|t-u|^{1/2}$. If $\epsilon_n$ denotes the right side of (13), the bounded-degree part through 34 has largest adjacent increment on dyadic level $j$ of fourth norm $O(\epsilon_n 2^{-j/4})$ by polynomial hypercontractivity. Above degree 34 the second norm of the largest increment is $O(n^{-9})$ on each level. Use $M=\lceil36\log_2 n\rceil$ levels and between endpoints bracket the original monotone conditional CDF, subtracting its mean and the entire low-degree part. The latter has within-cell oscillation of fourth norm $O(2^{-M/4})$ by contraction and the same chaining. The tail cost is $O(M n^{-9}+2^{-M}+2^{-M/4})=o(n^{-8})$ as in [the threshold argument](permutation-audit.md#8-uniformity-over-thresholds).

### Lower bound for every six-dimensional space

Let $W_{666}$ be the sum over unordered triples of the orbit averages of the top harmonic projections of $C_{ij}^3 C_{jk}^3 C_{ki}^3$. By orthogonality and (9),
$$
\|W_{666}\|_2^2=\binom p3 c_6^3 R_\delta .
$$
Thus the axis has exactly the order in (13). Its coefficient functional is bounded on the spectral unit ball by the fixed-block bound with $s=9$ and the norm of the unaveraged labeled graph. Its coefficient on $Z_9$ equals 132. Indeed a cyclic word must use each of three letters three times with no loops, forcing the edge powers $3,3,3$. For a direct count start on the first letter. The three gaps have positive lengths summing to six, with alternating contents. For $(2,2,2)$ there are eight fillings. Each permutation of $(1,1,4)$ or $(1,2,3)$ gives four fillings by requiring the two odd gaps to have opposite majorities. Thus $8+3\cdot4+6\cdot4=44$ words start on the prescribed letter. Multiply by three.

Use [the six tests and six separate axes of matrix (8)](permutation-audit.md#7-lower-bounds-against-arbitrary-output-spaces), using $448$ alone in its fifth column. Append the column $666$ and the row $Z_9$. The new column vanishes on the first six rows by degree. The bottom-right entry is 132 and the other entries of the new row are bounded by the coefficient estimates. The resulting matrix is uniformly invertible for all large $n$. As before, clipping each test at a sufficiently large constant preserves invertibility by bounded fourth moments and bounded coefficient functionals. Choose a unit vector in the seven normalized axes perpendicular to the proposed six-dimensional space. Multiplication by the diagonal of axis norms costs at worst the smallest norm, of order (13). The matrix bound forces a pairing of that order on some clipped test. Integrating threshold indicators proves the lower bound. This argument concerns one space fixed across all spectral statistics.

## 7. Originality and verification limits

The following distinctions matter for attributing the result.

| Existing result or method | Scope of the comparison |
| --- | --- |
| [Bryc–Letac matrix binomial ensemble](https://arxiv.org/pdf/1009.4653#page=11) and [Gaussian polar factorization](https://arxiv.org/pdf/1102.0534#page=7) | The distribution and the contracted regression (1) are known. The multinomial ratio for Gaussian columns follows exactly from spherical moments. Equation (8) measures its failure at unit lengths. |
| [Forrester and Zhang on the randomized Horn problem](https://arxiv.org/abs/1905.05314) | A single random rank-one update has an eigenvalue description. Here one needs a conditional harmonic moment involving several summands given their final spectrum. |
| [Johnson, Proposition 5.2](https://arxiv.org/pdf/1905.11913#page=15) and [Needham and Shonkwiler, equation (13)](https://arxiv.org/pdf/2110.11295#page=19) | Subset variance comparison and partial-frame symmetries precede the descent. The [public frame sampler](https://github.com/masonfaldet/FUNTF-Sampler/blob/b9c1969f1263301b008b36a92fb8c061a63546ff/FUNTF_Sampler.py#L146-L156) explicitly computes partial frame operators and eigensteps. The additional step in (6) is a rational degree estimate for a polynomial flow. |
| [Klartag, Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8) | The single-sphere projection is controlled by a rank fraction. For the triple, (9) depends on the multiplication of invariant tensors, even after their ranks have been counted. |
| [Ebner, García-Portugués and Verdebout, Theorem 2.1](https://arxiv.org/pdf/2501.10898#page=3) | High-dimensional null limits of Sobolev tests concern sums of harmonic pairs directly. The quantity in (2) compares their spectral coefficients with those of higher interactions uniformly over the conditioning tests. |
| [Potts invariant polynomials](https://arxiv.org/pdf/1707.03410#page=7), [hypercubic beta function](https://arxiv.org/pdf/2104.03118#page=13) and [sextic contraction algebra](https://arxiv.org/pdf/2612.43923#page=8) | The invariant basis, product and signed coefficient have close or exact precedents. The comparison here uses the squared norm of the product after harmonic projection and its consequence for the two CDF errors. |
| [Dobriban](https://arxiv.org/abs/1710.00479) and [Hu, Wang, Zhang and Zhou](https://arxiv.org/pdf/2301.11718#page=4) | Selection and edge universality address different questions from optimal common spaces for the exhaustive conditional reference. |

Searches included matrix Meixner regression, conditioning on a scatter matrix, Bingham moments, frame fibers, symmetry-adapted triple products, bispectra and tricritical invariant polynomials. A recent [Bingham asymptotics preprint](https://arxiv.org/abs/2609.07121) was visible only at abstract level in this comparison. Priority of (2), (7) and (13) is unsettled. Further checks should target older simplex-symmetric sextic calculations and conditional tensor regressions for matrix convolutions.

Run `python3 -B check_matrix_binomial.py` for the finite checks. The walk recursion groups words by actual edge powers, performs single traces and compares with (7) for 15 partitions through $m=5$. The tensor computation has the degree certificate in Section 5. Neither these checks nor the existing Lean project certify the hand estimates. In particular (13) depends on the earlier six-test coefficient matrix and the bounded-degree and tail arguments. The fixed-degree constants have no claimed uniformity in $m$. No practical improvement in large-root calibration at finite sample size is inferred.
