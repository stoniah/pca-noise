# How small sign biases enter the test

[Main theorem and conventions](theory.md) · [Code](bounds.py) · [Exact checks](extensions.py)

The worst-case example in the main note allows arbitrary signs on the affected entries. What if signs are conditionally independent and only slightly biased? On a single affected rectangle, four biases of size at most $0.2$ give at most a factor $1.0016$ in the exhaustive rejection bound, compared with a factor of two for unrestricted violations.

Throughout this note condition on the magnitudes $A$. Assume independent signs, with

$$
|\mathbb E[S_e\mid A]|\le b_e\le1,\qquad C=\lbrace e:b_e>0\rbrace .
$$

Bias is the absolute difference between the two conditional sign probabilities. A 60–40 coin has bias $0.2$. Small unconditional means do not imply this assumption.

## A general bound

Let $S^*$ have independent signs with means $+b_e$. Sort its probabilities on the $M$ switching classes as $\pi_1\ge\cdots\ge\pi_M$, retaining zeros. For the exhaustive and Monte Carlo procedures of [Theorem 1](theory.md), respectively,

$$
\Pr\lbrace p\le\alpha\rbrace\le\sum_{j=1}^{\lfloor \alpha M\rfloor}\pi_j,
\qquad
\Pr\lbrace H\le h\rbrace\le\sum_{j=1}^M\pi_j\Pr\lbrace\operatorname{Bin}(B,j/M)\le h\rbrace .
$$

**Proof.** Generate the actual sign vector in law as $S^*\circ Z$ with independent multiplicative signs $Z_e$ independent of $S^*$, of mean $\mathbb E[S_e\mid A]/b_e$ when $b_e>0$, and one otherwise. Each fixed $Z$ permutes switching classes. The probability of any $k$ classes is therefore at most the sum of the $k$ largest masses of $S^*$. Apply the prefix argument from the main note. $\square$

A simpler multiplier uses even subgraphs. For a representative $s$ the probability of its class under $S^*$ satisfies

$$
M\Pr\lbrace [S^*]=[s]\rbrace
=\mathbb E_R\prod_{e=uv}(1+b_e s_e R_uR_v)
=\sum_{\substack{D\subseteq C\\\text{all degrees even}}}\ \prod_{e\in D} b_e s_e ,
$$

where $R_v$ are independent fair vertex signs. The first equality averages point probabilities over the uniform switches of $s$. In the second equality an odd power of any $R_v$ has expectation zero. This is the familiar [high-temperature expansion](https://doi.org/10.1214/EJP.v18-2352) of an Ising partition function, used here to calculate class probabilities.

All positive signs maximize the expression. Denote the resulting polynomial, including the empty set, by $Z(b)$. Thus $\pi_1=Z(b)/M$ and

$$
\Pr\lbrace p\le\alpha\rbrace\le
\min\left(1,\frac{\lfloor\alpha M\rfloor}{M}Z(b)\right).
$$

On a bipartite graph each nonconstant monomial has degree at least four. The coefficient count can grow with the graph. Small per-edge bias alone supplies no dimension-free quartic guarantee. On $K_{2,3}$ at common bound $b$ the polynomial is $1+3b^4$, since its three rectangles are the only nonempty even subgraphs.

**At the first grid point $\alpha=1/M$ the multiplier is sharp for every fixed connected positive support and any magnitudes on it.** The positive signing uniquely maximizes the norm up to switching. Indeed, replacing a leading unit eigenvector of the signed dilation by its coordinatewise absolute value can only increase the Rayleigh quotient on the unsigned dilation. Equality forces the absolute vector to be a Perron vector, strictly positive by connectivity. Equality on every edge then makes the original signs products of vertex signs. This identifies precisely the all-positive class, whose mass under $S^*$ gives equality.

## Simultaneous sharpness when the affected cycles are edge-disjoint

Suppose $G$ is connected and every affected edge lies on at most one simple cycle of $C$. The cycles may share vertices. Write $D_1,\ldots,D_d$ for those cycles and $\beta_i=\prod_{e\in D_i} b_e$.

**Proposition.** The two sorted bounds above are simultaneously attainable over magnitudes. The masses to sort are

$$
2^{-(r-d)}\prod_{i=1}^{d}\frac{1+s_i\beta_i}{2},
\qquad s_i\in\lbrace -1,+1\rbrace ,
$$

each repeated $2^{r-d}$ times. The function `cactus_bound` computes the exhaustive bound without expanding these repetitions.

**Proof.** Delete one edge per affected cycle. The result is a spanning forest of $C$, since each deleted edge still has the rest of its cycle as a path and no cycle survives. Extend to a spanning tree of the support. Under $S^*$ the affected chord signs in the switched representative are independent cycle products with means $\beta_i$, since the cycles are edge-disjoint. The other chords add independent fair coordinates. This proves the formula.

We construct weights sorting classes by probability, breaking ties arbitrarily. For $0<\beta_i<1$ the log probability on its positive support is a constant plus the sum of signed coefficients

$$
\sum_i c_i s_i,\qquad c_i=\tfrac12\log((1+\beta_i)/(1-\beta_i)).
$$

Give deterministic coordinates ($\beta_i=1$) a common finite coefficient larger than the sum of all finite coefficients, so every positive-mass word outranks every zero-mass word. Give fair coordinates zero coefficient. Add an arbitrarily small positive perturbation to every coefficient so all word scores are distinct and every strict probability comparison is preserved. Such choices exist because there are only finitely many comparisons and tie hyperplanes.

At the positive unit-weight tree let $v$ be the unit Perron vector of its dilation. Put magnitude $\delta c_j/(2v_u v_v)$ on chord $j=uv$, now using the perturbed coefficients. The top eigenvalue of the tree is simple. Differentiating its normalized eigenvector equation and multiplying on the left by $v^\top$ gives first derivative $\sum_j c_j s_j$ at $\delta=0$ for the word $s$. Hence for sufficiently small $\delta>0$ the norms have exactly the desired order, simultaneously for all finitely many words. With the law $S^*$ this realizes both bounds. $\square$

The product formula requires disjoint cycle edges. The general upper bounds and the first-grid equality hold for overlapping cycles too. [Parallel paths](theta.md) establishes simultaneous sharpness for a family of overlapping cycles of unbounded rank. Arbitrary overlapping cycles remain open in this project.
