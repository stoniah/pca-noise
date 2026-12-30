# How close is a parallel analysis reference to fresh spherical noise?

**Research draft · 30 December 2026**

[High-dimensional refinement for the largest eigenvalue](edge-signs.md) · [Sharp permutation law for unit columns](edge-permutation.md)

[Projection bounds](orbit-proof.md) · [CDF fluctuations](orbit-cdf.md) · [Gaussian factors](folded.md) · [A calibrated scan](hub-flips.md) · [Calculations](pa_orbits.py)

A sign flip fixes every magnitude. A permutation fixes the entire list of entries of each column. Generating new directions on spheres keeps much less of the data. How much does that change the conditional distribution used in parallel analysis?

Under independent spherical directions, the answer for the largest singular value is at most order $n^{-1/2}$ for signs and $n^{-2}$ for permutations of centered columns, in expected Kolmogorov distance. Both orders are attained already with two columns. The bounds hold with **any number of columns**, arbitrary fixed column lengths and even at tied variances or spectral phase transitions. They compare two *randomization distributions*. Both procedures have exact randomization validity under their respective group nulls. The difference in rates here does not by itself rank their power.

## 1. Setup

Use $n$ rows and $p$ columns, $p$ finite but free to grow at any rate. Fix lengths $s_j$ and write $X_j=s_j U_j$ with independent uniform unit directions in a common space of dimension $d$. Zero columns may be omitted. For the centered sphere the space is $\mathbf1^\perp$ in $\mathbb R^n$. Independent Gaussian columns with arbitrary variances give these nulls upon conditioning on their lengths, after mean subtraction in the centered case. More generally the result holds conditionally on any lengths with the given direction law.

Take any real measurable $T$ of the Gram matrix, possibly depending on the lengths. Thus a common orthogonal rotation does not change $T$. A column-even statistic also ignores arbitrary whole-column sign changes. All singular values and their functions are column-even, as are the [correlation scans](hub.md). Let $F$ be the law's CDF using **fresh independent uniform directions and the same lengths**. For independent uniform transformations $g_j$ from a group $K$ form

$$
F_K(x)=\Pr_g\{T([g_j X_j]_{j=1}^p)\le x\mid X\}.
$$

Here and below $T$ applied to a matrix uses its Gram matrix. All comparisons are exhaustive, before Monte Carlo error. The randomness of $F_K$ comes from the original directions.

## 2. Sharp variance and distribution comparisons

Write $h_l(d)=\binom{d+l-1}{l}-\binom{d+l-3}{l-2}$ for the dimension of degree $l$ spherical harmonics, interpreting the second term as zero for $l<2$.

| Independent transformation of each column | $d$ | Statistic | Sharp variance multiplier $r$ | Worst expected CDF error |
| --- | ---: | --- | ---: | ---: |
| Entrywise signs | $n$ | Any | $2/(n+2)$ | $\Theta(n^{-1/2})$ |
| Permutation of centered entries | $n-1$ | Any | $1/h_3(n-1)$ | $\Theta(n^{-3/2})$ |
| Permutation of centered entries | $n-1$ | Column-even | $1/h_4(n-1)$ | $\Theta(n^{-2})$ |
| Independent signs and permutation | $n$ | Any | $1/h_4(n)$ | $\Theta(n^{-2})$ |

**Theorem.** For every square-integrable $T$ in the indicated class,
$$
\operatorname{Var}_X(\mathbb E_g[T(gX)\mid X])\le r\operatorname{Var}_X T(X).
\tag{1}
$$
The displayed sign multiplier holds for $n\ge4$. For permutations the displayed sharp multipliers hold for all sufficiently large $n$. An exact formula at each $n\ge4$ is given in [the proof](orbit-proof.md). Sharpness of (1) requires only two positive lengths. In particular
$$
\mathbb E_X|F_K(x)-F(x)|^2\le r F(x)(1-F(x)),\qquad
\left(\mathbb E_X\sup_x|F_K(x)-F(x)|^2\right)^{1/2}\le C\sqrt r
\tag{2}
$$
for an absolute constant $C$ in the second bound. The orders in the table are for the supremum over admissible statistics and lengths with at least two columns. They hold for the expected supremum as well as its root mean square. No density or continuity of $T$ is assumed.

**Interpretation.** A column transformation removes most spherical harmonics. The fraction of a degree that survives is its invariant dimension divided by its full dimension. A single column bounds the variance contribution of an entire multicolumn harmonic, by common rotation invariance. A matching two-column statistic is a normalized polynomial of the sample cosine. For signs the first polynomial is quadratic. Centered permutations remove the quadratic completely. Column-evenness removes the cubic too. This explains the different exponents. To remove an extra logarithm when passing to the whole CDF, the [proof](orbit-proof.md) bounds all interactions involving three or more columns and [isolates a leading pair sum](orbit-cdf.md).

**After subtracting the leading pairs**, the [uniform CDF expansion](orbit-cdf.md) has sharp worst-case residual order $n^{-1}$ for signs, $n^{-2}$ for unrestricted centered permutations, and $n^{-3}$ for column-even centered permutations or signed permutations. These are orders for both the mean and root mean square of the supremum. For signs the [exact residual variance multiplier](orbit-sharp.md) is $12/((n+1)(n+6))$ for every $n\ge4$. A degree-four pair attains it. The sharp multiplier for three or more quadratic factors is smaller, $8/((n+2)(n+4))$.

### Consequences

* **Moving thresholds and random matrix limits.** The same error controls upper tails including ties, even at the observed statistic. Any limiting approximation valid for the fresh-direction law conditional on lengths transfers in probability to the randomized law. No additional smoothness at the spectral edge is needed. A limit obtained by mixing over lengths can differ from a conditional one. This matters for [isolated high variances](dpa.md).
* **Monte Carlo.** With $b$ independent draws the expected extra supremum error is $O(b^{-1/2})$ by the Dvoretzky–Kiefer–Wolfowitz inequality conditional on the matrix. This can easily dominate the permutation error.
* **Preprocessing.** For raw permutations one can condition additionally on the column means and work with centered directions, then add the means back. The resulting Gram function need not be column-even in the centered directions. Ordinary entrywise signs on already centered columns do not preserve the centered sphere. To apply the sign result there, first choose an orthonormal basis of the residual space and flip in those coordinates, using $n-1$ in place of $n$. See also the [centering counterexample](centering.md).
* **Alternatives.** The null comparison is not pointwise in the input matrix. For instance, two disjoint coordinate vectors give constant inner product zero under signs, while fresh directions have a continuous cosine. The [magnitude theorem](folded.md) transfers the sign comparison to a range of Gaussian factor alternatives. No transfer to arbitrary signals or arbitrary entrywise variance profiles is asserted.

## 3. Two columns show sharpness

Let $Z=\sqrt d\,U_1^\top U_2$. With positive lengths the largest singular value is strictly increasing in $|Z|$. Use $F_K,F$ for $|Z|$, except in the unrestricted centered permutation example where we explicitly use $Z$. With $\phi$ the standard normal density and $G,G'$ independent standard normals, the [fluctuation formulas](orbit-cdf.md) give the following limits, jointly over thresholds with the uniform norm.

| Procedure | Scaled CDF difference | Limit |
| --- | --- | --- |
| Signs, absolute cosine | $\sqrt n(F_K(x)-F(x))$ | $-2x\phi(x)G$ |
| Centered permutation, signed cosine | $n^{3/2}(F_K(x)-F(x))$ | $-(x^2-1)\phi(x)GG'$ |
| Centered permutation or raw signed permutation, absolute cosine | $n^2(F_K(x)-F(x))$ | $-2(x^3-3x)\phi(x)GG'$ |

Absolute-cosine formulas use $x\ge0$. For signs the expected Kolmogorov distance times $\sqrt n$ tends to $2\phi(1)\sqrt{2/\pi}$. The conditional sign error comes from fluctuations of the overlap of two squared columns. For centered permutations and the spectral statistic the leading term instead uses the product of their centered fourth moments on the sphere.

### Finite checks

[simulate_pa_orbits.py](simulate_pa_orbits.py) evaluates the conditional CDF at $x=1$ for each independently drawn pair of directions. All relative sign patterns are counted by sorting half-sums. All relative permutations are enumerated directly. The third numerical column measures the root mean square of the *difference* from the spherical CDF over random data. The next is the exact root mean square of the leading term from [the pair formula](pa_orbits.py). The last measures the remainder after subtracting that term on each draw.

| Procedure | $n$ | Pairs | Spherical CDF | RMS error | Leading RMS | Residual RMS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Signs | 8 | 4,000 | .649383 | .185788 | .170594 | .067762 |
| Signs | 16 | 3,000 | .666830 | .126589 | .120902 | .039666 |
| Signs | 24 | 1,500 | .672284 | .102489 | .098754 | .026263 |
| Signs | 32 | 500 | .674947 | .091195 | .085535 | .022646 |
| Centered permutation | 6 | 8,000 | .626099 | .026640 | .021466 | .015632 |
| Centered permutation | 7 | 4,000 | .636783 | .019029 | .016738 | .008476 |
| Centered permutation | 8 | 2,000 | .644082 | .013842 | .013282 | .005228 |
| Centered permutation | 9 | 500 | .649383 | .011358 | .010746 | .003478 |

RMS values are not additive. The theoretical squared errors add by orthogonality. Here the total and residual columns have sampling error. Enumeration and moment checks use floating point apart from the [specified exact checks](check_orbits.py).

## 4. Prior work and scope of the contribution

[Dobriban](https://arxiv.org/abs/1710.00479) studies factor selection by permutation, and [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) develop sign flips for heterogeneous data. [Sampling without replacement from a high-dimensional finite population](https://arxiv.org/abs/2301.11718) treats the largest eigenvalue of standardized permutation matrices, including a Tracy–Widom approximation in parallel analysis. Our comparison has a stronger distributional assumption on the initial directions, allows arbitrary dimensions and Gram statistics, and keeps the spherical law as a finite-sample reference.

[Klartag, Section 3](https://arxiv.org/pdf/math/0312064#page=6) already computes the invariant dimension and random-basis averaging for coordinate reflections in geometric symmetrization. We use this principle on one factor of a product of spheres. The contribution examined here is the sharp multicolumn variance contraction, the pair expansion with a uniform remainder, and its consequences for randomization CDFs. The [Haar integrations](https://arxiv.org/abs/math-ph/0402073) and [spherical harmonic theory](https://arxiv.org/abs/1304.2585) are classical. Exact permutation moment calculations have a long history, including [Zhou et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3376401/). Priority for the comparisons remains unresolved.
