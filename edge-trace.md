# From squared entries to total energy

**Research draft · 30 December 2026**

[Main result](edge-signs.md) · [Small-interval estimates](edge-balls.md) · [Checks](check_edge_signs.py) · [Length dispersion at fixed trace](edge-margins.md) · [Full fixed-trace sign reference](fixed-edge.md)

For a white Gaussian matrix the raw top eigenvalue changes with the total energy. To identify that contribution in the conditional sign distribution we need to show that all the individual row and column lengths together leave only a smaller correction. The following maximal correlation calculation supplies a useful intermediate bound.

## 1. Two margins of a Dirichlet table

Take $n,p\ge2$ and let the $np$ cells have a joint symmetric Dirichlet law with common parameter $\alpha>0$. Let $R,C$ be the row and column sums, respectively. Define $d_m=(m-1)/(m(m\alpha+1))$.

**Lemma.** The supremum of correlations over nonconstant square-integrable real functions of $R$ and $C$ is exactly
$$
\rho=\sqrt{d_n d_p}.
$$
The two sums of squared margins attain it.

**Proof.** From independent gamma variables normalized by their total, conditional on $R$ the columns have totals distributed as $AR$, with the $n$ columns of $A$ independent symmetric Dirichlet vectors of length $p$ and parameter $\alpha$. The reverse transition uses an independent $B$ of size $n\times p$ with the analogous law. For $x$ with entries summing to zero,
$$
\mathbb E\|Ax\|_2^2=d_p\|x\|_2^2,\qquad
\|Ax\|_1\le\|x\|_1 .
$$
Indeed subtract the mean vector from each independent column and use its expected centered squared length $(\alpha+1)/(p\alpha+1)-1/p=d_p$. The second inequality holds for every column-stochastic matrix with nonnegative entries.

The two-step operator on functions of $R$ is $Kf(r)=\mathbb E f(BA r)$. It is a conditional expectation operator times its adjoint, hence self-adjoint and positive with norm on centered functions equal to the square of the requested correlation. It preserves polynomials of degree at most $k$ on the affine simplex for each $k$. By self-adjointness it preserves the orthogonal increment over degrees at most $k-1$ too. These finite-dimensional increments span a dense subspace together with constants by polynomial approximation.

Degree one centered functions are killed. If an eigenfunction on the degree-$k$ increment for $k\ge2$ has eigenvalue $\mu$, its top homogeneous part $P$ (in coordinates translated to the zero-sum subspace) satisfies $\mathbb E P(BAx)=\mu P(x)$. The top part is nonzero since the law has full relative support and the function is orthogonal to lower degrees. Use the norm
$$
\|P\|_*=\sup_{x\ne0,\ \sum_i x_i=0}\frac{|P(x)|}{\|x\|_2^2\|x\|_1^{k-2}}.
$$
It is finite by homogeneity. The two displayed contraction inequalities, first for $B$ then for $A$, give $|\mu|\le d_n d_p$, uniformly in degree. Finally $\mathbb E[\|C\|_2^2\mid R]=1/p+d_p\|R\|_2^2$ by the same variance calculation, and conversely. The centered squares thus achieve equality after normalization. This proves the lemma.

The proof uses the classical polynomial approach to conditional expectation spectra. Related frameworks include [Diaconis, Khare and Saloff-Coste](https://doi.org/10.1214/07-STS252), [Griffiths and Spanò](https://arxiv.org/abs/1003.5131) and [random stochastic matrix products](https://arxiv.org/abs/1212.4975). The margin formula is used here as a lemma. Its novelty has not been established.

## 2. Conditional comparison for arbitrary singular-value statistics

Let $G$ have iid standard real normal entries and fix its total squared norm $T$. Conditional on $T$ its squared entries divided by $T$ have the preceding Dirichlet law with $\alpha=1/2$. Let $P_R,P_C,P_A$ denote the conditional expectations given the row lengths, the column lengths and all magnitudes respectively, still at fixed $T$. For a centered square-integrable function $f$ of the singular values,
$$
\|P_A f\|_2^2\le
\left(\frac{2}{n+2}+\frac{2}{p+2}+\rho^2\right)\|f\|_2^2
\tag{1}
$$
for $n,p\ge4$. In fact given the column lengths, independent directions and the [one-column projection bound](orbit-proof.md) yield
$\|P_A f-P_C f\|_2^2\le 2\|f-P_C f\|_2^2/(n+2)$.
Transpose the matrix to get the analogous bound for rows. Then
$$
\|P_C f\|_2
\le \|P_A f-P_R f\|_2+\rho\|P_R f\|_2
\le \sqrt{2/(p+2)+\rho^2}\,\|f\|_2 .
$$
The first step uses $P_C P_A=P_C$ and the margin lemma on $P_C P_R f$. The second uses Cauchy–Schwarz and orthogonality. Add squared norms in the column decomposition to prove (1).

Consequently for any scalar singular-value statistic and $p/n\to\gamma\in(0,\infty)$, the exhaustive sign CDF differs from the CDF for a uniform matrix on the same Frobenius sphere by
$$
O_{L^2}(n^{-1/2}\log n)
\tag{2}
$$
in supremum norm, uniformly in $T>0$. For completeness, turn the scalar statistic into a uniform variable by the independent tie randomization in [the CDF proof](orbit-cdf.md). Average over the auxiliary uniform mark first. Adjacent dyadic increments of the centered CDF at level $j$ have squared second norm at most $C 2^{-j}/n$ by (1). The maximum increment has second norm at most $C/\sqrt n$ by summation of squares. Sum over $\lceil\log_2 n\rceil$ levels and use monotonicity between final grid points with error $1/n$. This proves (2). The bound need not be sharp. The [diagonal projection theorem](edge-margins.md) and the [whole angular CDF comparison](orbit-cdf.md) improve (2) to $O_{L^2}(n^{-1/2})$ for arbitrary spectral statistics by decomposing at the column lengths.

## 3. Leading raw Gaussian fluctuation

Use $b_n,h_n,\sigma_n$ from [the main result](edge-signs.md). Write $W=G^\top G/n$, $J=pW/\operatorname{tr}W$, and
$$
R_0=\frac{T}{np}=1+\sqrt{\frac{2}{np}}Y_n,\qquad
Y_n=\frac{T-np}{\sqrt{2np}}.
$$
Then $J$ is independent of $R_0$, and $X_W=R_0 X_J+(R_0-1)b_n/h_n$ for $X_M=(\lambda_{\max}(M)-b_n)/h_n$. The exact CDF conditional on $T$ is
$$
F_J\left(\frac{x-(R_0-1)b_n/h_n}{R_0}\right).
$$
We compare it with $F_J(x)$. Denote the argument above by $u_n(x)$. For $|x|\le\log n$,
$$
n^{1/3}(u_n(x)-x)=-\frac{\sqrt2\, b}{\sigma\sqrt\gamma}Y_n+o_{L^2}(1)
$$
uniformly, using $Y_n$ with bounded fourth moment and $R_0$ exponentially concentrated near one. In particular reciprocal moments of each fixed order are bounded for large $n$ by chi-square integration.

By [the ball lemma](edge-balls.md), $F_J$ is within $O(n^{-2/5})$ of a CDF with density converging uniformly in essential supremum to $f_1$. Integration over the displacement, uniform continuity of $f_1$ and the bounded moments give
$$
n^{1/3}\{F_J(u_n(x))-F_J(x)\}
=-\frac{\sqrt2\, b}{\sigma\sqrt\gamma} f_1(x)Y_n+o_{L^2}(1)
\tag{3}
$$
in supremum norm on that interval. Explicitly one may first restrict $|Y_n|$ to a large constant, and use the bounded density and the fourth moments for the remainder. For $|x|>\log n$, both thresholds are on the same side of $\pm(\log n)/2$ except on events smaller than any polynomial probability by chi-square concentration. The tails of $X_J$ there are superpolynomially small by the Wishart upper bounds in [the ball proof](edge-balls.md) and trace concentration. Since $f_1$ vanishes at infinity this proves (3) globally.

Averaging (3) over $T$ eliminates the displayed linear term exactly. Hence the unconditional raw CDF $F_W$ differs from $F_J$ by $o(n^{-1/3})$ uniformly. Combining (2) and (3) gives the raw conditional expansion in [the theorem](edge-signs.md). For inverse CDFs on compact probability intervals inside $(0,1)$, $F_W$ has the required local increments on the $n^{-1/3}$ scale by its $o(n^{-1/3})$ approximation by the ball CDF of $J$. Apply the same two-sided bracketing as in [the column-normalized proof](edge-pairs.md).

This part uses both orthogonal symmetries of white Gaussian data. A general diagonal variance profile preserves only the common observation-space symmetry. Its raw reference can have different leading fluctuations, especially from isolated large variances.
