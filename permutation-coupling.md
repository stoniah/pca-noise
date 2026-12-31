# Recovering the mixed permutation block from kurtosis moments

**Literature comparison and alternate derivation · 31 December 2026**

[Mixed block (4a)](permutation-tail.md#independent-normalization-of-the-mixed-triple) · [Exact arithmetic](check_coupling.py)

The Laplacian identity needed to recover the full sextic projection is already in the literature. Applying it here lets us check the mixed permutation coefficient using just the distribution of **one** fourth moment. It avoids choosing a basis for the two invariant sextics of centered permutations.

## 1. What was already known

* [Bonifacio and Hinterbichler, Unitarization from Geometry, (2.48)](https://arxiv.org/pdf/1910.04767#page=15) give the weighted sum of squared triple integrals, including the volume term. Their [sphere example](https://arxiv.org/pdf/1910.04767#page=23) treats the two-sphere. Their [Bootstrap Bounds on Closed Einstein Manifolds, (2.25)](https://arxiv.org/pdf/2007.10337#page=10) uses the same identity. The sum rule below is exactly this relation with probability measure and degeneracies grouped. The constant mode matters.
* [DLMF 18.18.22](https://dlmf.nist.gov/18.18#E22) gives the full Gegenbauer product expansion. Only one coefficient is needed. The [SphericalHarmonics repository](https://github.com/vdutor/SphericalHarmonics) implements zonal harmonics in general dimension. The [Sage Gaunt routine](https://github.com/sagemath/sage/blob/develop/src/sage/functions/wigner.py) concerns ordinary spherical harmonic triple integrals. These are related computational building blocks.
* For centered permutations, the input moments belong to the classical normal sample kurtosis problem. See [Fisher's paper in the Adelaide catalogue](https://digital.library.adelaide.edu.au/items/469a4a37-cc78-4b92-be35-0e03c4a309d7) and the [later joint moment recurrence](https://doi.org/10.1080/03610926.2013.859704). Only the catalogue record and abstract were available for this comparison. No numerical formula is taken from them.

The specific question here is whether the entire squared norm of an independently projected $(4,4,6)$ coupling agrees with the proposed rational function in every dimension. The search across sampling moments, cubic harmonics, Gaunt coefficients and eigenfunction sum rules does not establish priority for this specialization.

## 2. Two equations for two unknowns

Take $d\ge3$, $e=1$ for centered permutations or $e=0$ for signed permutations and $m=d+e$. On the unit sphere of the corresponding $d$-space let
$$
B(u)=\sum_{i=1}^{m}u_i^4,\qquad
f=\frac{B-\mathbb EB}{\sqrt{\operatorname{Var} B}},\qquad \mu_j=\mathbb E f^j.
$$
For $e=1$ the coordinates sum to zero. Then $mB$ is the usual empirical fourth central moment divided by the squared empirical variance under normal sampling, both empirical moments using $m$ in the denominator. The signed case uses moments around known zero.

There is no invariant quadratic harmonic and the quartic fixed space is a line by [the harmonic series](orbit-proof.md#2-counting-the-dimensions). Thus $f$ is a unit harmonic of degree four. Put $\lambda_j=j(j+d-2)$, and let $c_j$ be the squared $L^2$ norm of the degree-$j$ projection of $f^2$. The only possible degrees are $0,4,6,8$, with $c_0=1$ and $c_4=\mu_3^2$. Parseval and the sum rule give
$$
\sum_j c_j=\mu_4,\qquad \sum_j \lambda_j c_j=\tfrac43\lambda_4\mu_4.
$$
Indeed the second sum equals $\mathbb E|\nabla(f^2)|^2=4\mathbb E[f^2|\nabla f|^2]$. Integrate by parts against $f^3$ using $-\Delta f=\lambda_4 f$. Solving gives
$$
c_6=\frac{(\lambda_8-4\lambda_4/3)\mu_4-\lambda_8-(\lambda_8-\lambda_4)\mu_3^2}{\lambda_8-\lambda_6}. \tag{1}
$$
This captures the sum over all invariant sextics, even if a single test direction misses some of it. The reduction depends on the one-dimensional quartic space. For other groups with several fixed quartics $\mu_3^2$ alone need not give $c_4$.

## 3. Converting the mass to an operator norm

In real orthonormal harmonic bases write
$$
G_{ijk}=\mathbb E[Y_{4i}Y_{4j}Y_{6k}].
$$
This tensor is invariant under common rotations. The invariant line on these three labels is unique by the loopless pairing argument in [the tail audit](permutation-tail.md#independent-normalization-of-the-mixed-triple). Its nonzero norm follows below. In the first two slots independent group averages retain just $f$. In the third slot the remaining coefficient vector represents the sextic projection of $f^2$, which is already fixed. Thus $\|P G\|^2=c_6$ and the squared multiplier is $c_6/\|G\|^2$.

Let $P_j(t)$ be the zonal polynomial equal to one at $t=1$ and $h_j$ the harmonic dimension. Applying the addition formula with two independent directions of inner product $t$ gives
$$
\|G\|^2=h_4^2 h_6\,\mathbb E[P_4(t)^2 P_6(t)]
=h_4^2\frac{16(d-2)}{(d+12)(d+4)}\frac{z_6}{z_4^2}, \tag{2}
$$
where $z_4=(d-1)(d+1)/((d+2)(d+4))$ and $z_6=z_4(d+2)(d+3)/((d+6)(d+8))$. Indeed $z_j P_j$ is monic for these degrees. Subtract the monic degree-eight polynomial from the square of the monic quartic. The coefficient on the monic sixth is $28/(d+12)-12/(d+4)$. Use $\mathbb E P_6^2=1/h_6$. The normalization here shares the zonal identity with (4a). The computation of the numerator is independent of the trace-free contraction there.

## 4. Checking the rational identity

Here is a short way to generate every raw moment needed in (1). For independent standard real Gaussians $X_i,Z$, put $V_i=X_i+\mathrm i\sqrt{e/m}\,Z$. For polynomial moments **without conjugation**, $\mathbb E V_i V_j=\delta_{ij}-e/m$. Wick's formula, extended by multilinearity, therefore gives precisely the moments of a real Gaussian projected onto the column space. Separating its radius gives
$$
\mathbb E B^k=\frac{\mathbb E(\sum V_i^4)^k}{D_{2k}},\qquad D_j=\prod_{i=0}^{j-1}(d+2i).
$$
For each partition of $k$ with parts $b_1,\ldots,b_q$ of multiplicities $n_b$, multiply the polynomials $\mathbb E(X+t)^{4b_i}$. Replace $t^{2j}$ by $(-e/m)^j(2j-1)!!$ with the zeroth moment one. Weight by
$$
m(m-1)\cdots(m-q+1)\frac{k!}{\prod_i b_i!\prod_b n_b!}.
$$
Summing gives the numerator. The [standard-library check](check_coupling.py) uses only rational arithmetic and forms $\mu_3^2$ without square roots.

**Why finitely many evaluations suffice for this comparison.** Fix $e$. For $k\le4$ a raw moment has denominator $m^{2k}D_{2k}$ and numerator of degree at most $3k$ in $d$. With $W=m^2D_8$ we may therefore write the central moments as $A_k/W^k$ with $\deg A_k\le10k$, by expansion about the mean. Then $\mu_4=A_4/A_2^2$ and $\mu_3^2=A_3^2/A_2^3$. Numerator and denominator of (1) have degrees at most 61. In (2) they have degrees at most 16 and 9 respectively. Hence both degrees of the quotient are at most 77. The target in (4a) has both degrees at most 12. All denominators are nonzero for integers $d\ge3$, including the variance by the [quartic variance formula](edge-permutation.md#1-models-score-and-statement). Clearing denominators leaves degree at most 89.

The script agrees exactly at every $d=3,\ldots,102$ in both models. Together with the degree bound this checks the rational identity for every $d\ge3$, conditional on the hand reduction and the arithmetic implementation. Omitting the constant term from the weighted sum rule $\sum_j(4\lambda_4-3\lambda_j)c_j=0$ while retaining Parseval gives negative $c_8$ in all 200 tests. That is a finite negative control. No Lean proof or new spectral-edge rate is claimed.
