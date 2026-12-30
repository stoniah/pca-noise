# The correlation edge after removing the exact fourth pair

**Hand proof · 30 December 2026**

[Trace projection and local estimates](trace-generator.md) · [First permutation term](edge-permutation.md) · [Worst spectral residual](permutation-residual.md) · [Calculator](sixth_score.py) · [Checks](check_sixth.py) · [Simulation](simulate_sixth.py)

The next two terms in the exhaustive permutation CDF both reach the largest eigenvalue. Their relative weights are forced by one statistic, the sixth Gram trace with its constant and fourth pair removed. The resulting residual has order $n^{-16/3}$. Its limit combines a centered chi-square variable and an independent cubic Hermite polynomial.

**What is removed matters.** The subtraction here uses the exact fourth-pair coefficient as a function of threshold, a fresh population integral. Subtracting the earlier leading Tracy–Widom translation leaves its own approximation error, which could be much larger than the term calculated here.

## 1. Statement

Use independent uniform unit columns in either of the [two permutation models](edge-permutation.md#1-models-score-and-statement). The centered model permutes entries independently within each column of $m=n+1$ rows in the sum-zero space. The uncentered model uses independent signed permutations within each column of $m=n$ rows. Write $P$ for exhaustive averaging, $C=U^\top U$, $t_j=\operatorname{tr}C^j$ for $j\ge1$, and
$$
g=p/n\to\gamma\in(0,\infty),\quad b=(1+\sqrt g)^2,\quad
\sigma=b^{2/3}g^{-1/6},\quad h=\sigma n^{-2/3},\quad
X=(\lambda_{\max}(C)-b)/h .
$$
Let $Q$ be the [unit fourth harmonic pair sum](orbit-flow.md#1-statement) and $P Q$ its [explicit projection](edge-permutation.md#1-models-score-and-statement). As in the [residual theorem](permutation-residual.md#1-statement), define
$$
B f=P(f-\mathbb E f)-\mathbb E[Q f]P Q,\qquad
Y_6=B t_6,\qquad
D_6=\frac{b}{nh g^{7/2}}Y_6.
$$
With $f_1$ the real Tracy–Widom density, the whole residual CDF satisfies
$$
\left\|\sup_x\left|B1_{\{X\le x\}}+D_6 f_1(x)\right|\right\|_2
=o(n^{-16/3}).
\tag{1}
$$
Put $r_6=2$ for the centered model and $r_6=1$ for the signed model. With independent $G\sim N(0,1)$ and $V\sim\chi^2_{r_6}$,
$$
n^5Y_6\ \Longrightarrow\
720\gamma (V-r_6)+4\cdot24^{3/2}\gamma^{3/2}(G^3-3G).
\tag{2}
$$
Thus the CDF residual has exact order $n^{-16/3}$ both in expected supremum and in second norm of the supremum. The limit in (2) is multiplied by $-b/(\sigma g^{7/2})$ at $g=\gamma$ and by $f_1(x)$ for the rescaled CDF. Jointly with the [leading permutation score](edge-permutation.md#4-checking-the-constant-and-the-limiting-law), its normalized fourth pair tends to $(G^2-1)/\sqrt2$ using the **same** $G$.

## 2. Why both terms enter

Write $f_x=1_{\{X\le x\}}$. The [two-direction proof](permutation-residual.md) gives
$$
B f_x=\sum_{H\in\{Q_6,T\}}\langle H,f_x\rangle P H+R_x,\qquad
\left\|\sup_x|R_x|\right\|_2=O(n^{-11/2}).
$$
Here $Q_6$ is the unit sixth-harmonic pair and $T$ the unit invariant triple of fourth harmonics. Their orbit norms have orders $n^{-3}$ and $n^{-7/2}$. The expansion is exact with no remainder for $t_6$ since its total degree is at most twelve. Both trace pairings are nonzero and of orders $n^{-2}$ and $n^{-3/2}$ by the [sixth trace calculation](permutation-residual.md#4-a-sixth-trace-witness).

Apply [the trace theorem](trace-generator.md#1-statement) with $d=6$ separately to $k=2,3$. For either $H$ it gives
$$
\langle H,f_x\rangle =
-\frac{b}{nh g^{7/2}}\langle H,t_6\rangle f_1(x)
+o\!\left(n^{-1/3-(6-k)/2}\right)
$$
uniformly. Multiply the errors by the corresponding orbit norms. Both are $o(n^{-16/3})$, as is $O(n^{-11/2})$. This proves (1). In particular the calculation requires control of all four partitions of six, including three copies of the quadratic trace. The local argument in [Section 4](trace-generator.md#4-local-signed-masses-at-the-edge) makes every multiple-trace product disappear at this order after Hermite subtraction.

The same calculation with the mean part of the trace theorem gives
$$
\left\|B\lambda_{\max}-\frac{b}{ng^{7/2}}Y_6\right\|_2=o(n^{-6}).
$$
The spectral operator bound $O(n^{-11/2})$ on the omitted part multiplies the standard deviation $O(h\log n)$ because constants are annihilated. This is a separate estimate for the mean.

## 3. Two ways to compute the sixth score

### Subtract the fourth trace

Let $t_j^\circ=t_j-\mathbb E t_j$. For $n\ge3,p\ge2$,
$$
Y_6=P t_6^\circ-\beta P t_4^\circ,\quad
\beta=15+\frac{15}{n+8}+\frac{36(p-2)}n+
\frac{24(p-2)}{n(n+2)}+\frac{15(p-2)(p-3)}{n^2}.
\tag{3}
$$
Indeed $P t_4^\circ=\langle Q,t_4\rangle P Q$ by [equation (9)](edge-permutation.md#5-exact-and-numerical-stress-tests). To calculate the ratio of pairings, condition on two columns with cosine $t$ and integrate all others. In the fourth trace only the two alternating words give $t^4$. In the sixth trace both fixed labels need at least two visits for degree four. The following contributions list the coefficient of $t^4$ **before** removing the monic sixth harmonic.

| Other labels | Coefficient | Count or integration |
| --- | ---: | --- |
| None | $30$ | Four transitions on the binary cycle give $2\binom64$ words. There are also two alternating words giving $t^6$. |
| One singleton | $60(p-2)/n$ | Delete one of six positions, contract with $I/n$, and choose four transitions on the remaining cycle. |
| Two singletons | $30(p-2)(p-3)/n^2$ | Choose two positions, assign distinct other labels, and alternate the remaining four. |
| One other label twice, adjacent | $12(p-2)/n$ | Compress its loop, then integrate the remaining singleton. |
| One other label twice, separated | $48(p-2)/(n(n+2))$ | Only the 24 loopless three-letter words survive at degree four. Each gives $t^2(1+2t^2)/(n(n+2))$. |

The two $t^6$ terms contribute another $30/(n+8)$ to the monic fourth coefficient. Divide by two for (3).

### Pair and triple contractions

The [calculator](sixth_score.py) avoids subtracting two large raw trace moments. For unit columns set
$$
s_i=\sum_a u_{ai}^4-\frac{3n}{m(n+2)},\qquad
L_6(t)=t^6-\frac{15t^4}{n+8}+\frac{45t^2}{(n+8)(n+6)}
-\frac{15}{(n+8)(n+6)(n+4)} .
$$
Let $F$ be the trace-free fourth tensor in the [triangle contraction](permutation-residual.md#the-triangle-contraction), viewed as a matrix on pairs of indices. Then
$$
Y_6=2\sum_{i<j}P L_6(C_{ij})
+24\frac{\operatorname{tr}F^3}{(\operatorname{tr}F^2)^3}
\sum_{i<j<k}s_i s_j s_k .
\tag{4}
$$
For the sixth pair only the two alternating words survive. For a fourth-harmonic triple only the 24 words with two visits to each vertex and no adjacent repeats survive. Centering in degree four amounts to projecting each fourth power tensor onto the trace-free space. Orbit averaging projects each onto $s_i F/\|F\|^2$. Contracting the three along the doubled triangle gives (4), including the possible negative sign of $\operatorname{tr}F^3$ at small $n$.

**Linear cost for all pairs.** Write $H(u)$ for the symmetric trace-free projection of $u^{\otimes6}$ in the intrinsic space, embedded in ambient coordinates. Its paired inner product is $L_6$. The orbit average of this tensor is constant on each equality pattern of its six indices. Signed permutations additionally kill patterns with odd multiplicities. For a partition of six with block sizes $\lambda=(l_1,\ldots,l_k)$, let $A_\lambda(u)$ be the sum of tensor entries over ordered distinct choices of the $k$ indices. Each entry after averaging equals $A_\lambda/(m)_k$. Therefore
$$
P L_6(u^\top v)=
\sum_{\lambda}
\frac{6!}{\prod_j l_j!\prod_s m_s(\lambda)!}
\frac{A_\lambda(u)A_\lambda(v)}{(m)_k},
\tag{5}
$$
where $m_s(\lambda)$ counts parts equal to $s$. Omit $k>m$ and the forbidden signed patterns.

To reduce the sums, remove a part of size two by tracelessness, or a singleton in the centered model by summing along the all-ones vector. In either case the sum equals minus the sum of all mergers of the removed part into one remaining part, with multiplicity. This leaves $(6)$ and, in the centered model, $(3,3)$. Write $p_j=\sum_a u_a^j$, $r=n/m$. The two needed formulas are
$$
\begin{aligned}
A_{(6)}&=p_6-\frac{15r}{n+8}p_4+\frac{30r^2}{(n+8)(n+4)},\\
A_{(3,3)}+A_{(6)}&=p_3^2-\frac9{n+8}(p_4-1/m)
+\frac{12(n-1)}{m(n+8)(n+4)} .
\end{aligned}
$$
These are the degree-six harmonic parts of $p_6,p_3^2$ respectively. For instance on the centered space $\Delta p_3^2=18(p_4-\|u\|^4/m)$ and $\Delta p_j=j(j-1)r p_{j-2}$. Homogenize the displayed expressions and apply the Euclidean Laplacian to check they are harmonic and agree with the leading polynomials modulo $\|u\|^2$. The second formula is used only with centering. After (5), ordinary power sums over columns compute all pair and triple sums in $O(mp)$ operations.

## 4. Checking the limit

Let $h_6=\binom{n+5}6-\binom{n+3}4$ and let $\phi_a$ be an orthonormal basis of the invariant sixth harmonics, of dimension $r_6$ for large $n$ by [the generator counts](orbit-proof.md#2-counting-the-dimensions). The addition formula gives
$$
P L_6(C_{ij})=\frac{L_6(1)}{h_6}\sum_{a=1}^{r_6}\phi_a(u_i)\phi_a(u_j).
$$
**Finite variance check.** Write $c_6=L_6(1)/h_6=720/[n(n+2)\cdots(n+10)]$. The exact invariant rank $r_{6,n}$ is one in the signed case for $n\ge3$. For centering it is one for $m=4,5$ and two from $m=6$, since the available generators have degrees $3,\ldots,m$. In this note $n$ denotes intrinsic dimension, so the change occurs at $n=5$. The addition formula above uses this finite rank at small sizes. With $v_s=\mathbb E s_i^2$, orthogonality across label sets and (4) yield
$$
\mathbb E Y_6^2=
4\binom p2 r_{6,n} c_6^2+
24^2\binom p3 v_s^3\frac{(\operatorname{tr}F^3)^2}{(\operatorname{tr}F^2)^6}.
\tag{6}
$$
After multiplication by $n^{10}$ this agrees with the variance of (2) in the limit. The [Gram check](check_sixth.py) evaluates the moments of $A_{(6)},A_{(3,3)},s_i$ through degree twelve using projected Gaussian pairings divided by exact radial moments. In 16 cases the product of the metric in (5) with the two-coordinate covariance had trace $r_{6,n}c_6$ and trace of its square $r_{6,n}c_6^2$. The centered case with six rows caught a one-dimension error in the original test expectation.

The normalized fourth moment $Z_i=s_i/\sqrt{\mathbb E s_i^2}$ is orthogonal to these functions. The vector of the $r_6+1$ column scores has covariance identity and bounded moments of each fixed order by hypercontractivity. Thus its sum divided by $\sqrt p$ converges jointly to independent standard normals, and its empirical second moments converge to one. The pair term in (4) multiplied by $n^5$ tends to $720\gamma(V-r_6)$ since $h_6\sim n^6/720$.

We have $\operatorname{tr}F^2\sim n$, $\operatorname{tr}F^3\sim n$ from the two eigenvalues in the triangle calculation, and $\mathbb E s_i^2\sim24/n^3$ from the fourth sphere norm formula. Also
$$
p^{-3/2}\sum_{i<j<k} Z_i Z_j Z_k
=\frac{(\sum_i Z_i)^3-3(\sum_i Z_i)(\sum_i Z_i^2)+2\sum_i Z_i^3}{6p^{3/2}}
\ \Longrightarrow\ (G^3-3G)/6.
$$
Substitution gives the second term of (2). The bound on fixed moments also gives uniform integrability of the squares, by the power-sum representations. The limit has positive variance. Equation (1) now implies the stated two sharp orders.

## 5. Finite tests and a replicated sign reversal

[Exact tests](check_sixth.py) condition each sixth trace word on a fixed pair and integrate the remaining labels recursively by sphere pairings. They verify (3) at five shapes. They also compare (3) with (4) by enumerating 17,280 relative randomizations of triples and verify the pair contraction over 10,104 further relative randomizations of pairs. These include both permutation rules. The numerical checks compare ordinary fourth and sixth matrix powers over 124,416 relative four-column randomizations with (4). They also cover batched, separately rescaled input, invalid columns and the trace generator.

The [previous derivative experiment](edge-permutation.md#5-exact-and-numerical-stress-tests) suggested a sign reversal for the fourth-pair slope. Here an [independent simulation](simulate_sixth.py) uses only singular values, normalized Gegenbauer polynomials and direct sample covariance with the top eigenvalue. For each degree the table divides that sample covariance with the unit pair by the predicted leading mean pairing. For four the denominator is $4\sqrt3 b/(n^2g^{3/2})$ as previously. For six it is $2b\sqrt{\binom p2 v_6}/(ng^{7/2})$ with $v_6=L_6(1)^2/h_6$. Both ratios tend to one by the mean calculation. Parentheses are estimated standard errors across independent matrices using the centered product as influence function.

| $n,p$ | Matrices | Fourth pair | Sixth pair |
| --- | ---: | ---: | ---: |
| 8, 4 | 262,144 | −.01906 (.00084) | .00094 (.00558) |
| 16, 8 | 1,048,576 | −.01177 (.00131) | .00146 (.00700) |
| 24, 12 | 262,144 | .01334 (.00489) | −.01344 (.02652) |
| 32, 16 | 131,072 | .04720 (.01054) | .03157 (.06418) |

At $16\times8$ this agrees with the earlier derivative estimate $-.01218$ (SE $.00076$). The negative fourth-pair slope is visible without differentiating a largest root. All sixth-pair estimates are within one estimated standard error of zero. Their sizes give no numerical support for using the limiting coefficient in this range. These are mean diagnostics. Direct covariance loses precision as the dimension rises, and the experiment does not estimate the uniform CDF remainder.

```sh
python3 -B check_sixth.py
python3 -B -c "from check_sixth import numerical; numerical()"
python3 -B simulate_sixth.py
```

The first command requires only the standard library. The second uses NumPy and the third also uses SciPy. In [sixth_score.py](sixth_score.py), `components(data)` returns the two terms of (4), and `residual_shift(data)` gives $hD_6$ in eigenvalue units. Use `centered=False` for uncentered signed permutations. The calculator requires real data and intrinsic dimension at least three. It computes neither the exact fourth-pair CDF integral nor a testing threshold.

## 6. Literature and scope

[Dobriban](https://arxiv.org/abs/1710.00479) motivates the permutation reference. The [FlipPA implementation](https://github.com/dahong67/FlipPA.jl/blob/148ed86e06fd2eab4e129f0a98364b93d7015b31/src/FlipPA.jl#L123-L131) draws separate column permutations. [Hu, Wang, Zhang and Zhou, Theorems 2.3 and 2.6](https://arxiv.org/pdf/2301.11718#page=4) treat finite-population edge universality and comparisons under more general hypotheses. [Klartag, Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8) provides the single-sphere harmonic precedent. The [trace proof](trace-generator.md#5-checks-and-precedents) compares Chebyshev fluctuations, generator methods and joint limits.

Permutation moments and grouping repeated indices are established methods. See [Zhou, Wang and Wang](https://papers.neurips.cc/paper/3858-efficient-moments-based-permutation-tests.pdf) and the [fourth-moment code in mcc](https://github.com/cran/mcc/blob/05362164003c3d60ac702fac83243d28860c6eb6/R/getAkmoment.R#L29-L54). [Dunkl](https://arxiv.org/abs/math/0207122) gives a basis of spherical harmonics with signed permutation symmetry at parameter zero. The question for comparison here is the precise conditional **edge** pairing of those moments after an exact projection. Priority remains unresolved. Unequal column lengths, nonspherical populations and the residual after a practical approximation of the fourth-pair coefficient all need separate analysis.
