# Can a reusable spectral table predict a sign-flip distribution?

**Hand proof and numerical audit · 30 December 2026**

[Asymptotic shifts](fixed-affine.md) · [Sign projections](fixed-signs.md) · [Estimator](fixed_reference.py) · [Checks](check_calibration.py) · [Experiment](simulate_fixed_reference.py)

The [earlier experiment](fixed-affine.md#a-finite-sample-warning) found that adding an asymptotically correct cubic shift made the conditional CDF approximation *worse* at small sizes. At $16\times8$ its coefficient is about six times the best linear coefficient for predicting the conditional **mean**. This diagnoses a real scale problem. The whole CDF needs a separate calculation.

Here the two trace coefficients are fitted as **functions of the threshold** using independent spectra. Given an observation, the only matrix inputs needed are its squared entries. We obtain a strict finite-sample improvement in expected integrated squared error over the empirical unconditional reference with conservative shrinkage. For the unshrunk fit there are two different simulation budgets. At comparable dimensions the transition occurs at order $n^{2/3}$ draws against the empirical reference and $n^{5/3}$ against the exact unconditional CDF. At either transition the gain for a table kept in use is random even after averaging over infinitely many queries.

## 1. Model and exact coefficients

Use a real $n\times p$ matrix $X$ of independent standard normals divided by its Frobenius norm. There is no sample centering or column rescaling. Assume $n,p\ge3$. Write
$$
N=np,\quad \gamma_n=p/n,\quad b_n=(1+\sqrt{\gamma_n})^2,\quad
h_n=b_n^{2/3}\gamma_n^{-1/6}n^{-2/3},\quad
T_k=\operatorname{tr}[(X^\top X)^k],\quad
\lambda=\lambda_{\max}(pX^\top X),\quad Y=(\lambda-b_n)/h_n .
$$
Let $P$ average independent entry signs and $P_E$ average over both orthogonal groups. These are conditional expectations given the magnitudes and given the spectrum, respectively. Write $I_x=1_{\{Y\le x\}}$, $F(x)=\mathbb E I_x$ and $F_A(x)=P I_x$. Use two centered, unit variance scores
$$
\begin{aligned}
Q_2&=(T_2-\mu)/\tau,\qquad
\mu=(n+p+1)/(N+2),\qquad
\tau^2=\frac{4(n-1)(p-1)(n+2)(p+2)}{(N+2)^2(N+4)(N+6)},\\
Q_3&=(T_3-aT_2+b_0)/s,\qquad
a=\frac{3(n+p+2)}{N+8},\qquad b_0=\frac{4a(n+p+1)-6}{6(N+4)},\\
s^2&=\frac{6(n-2)(n-1)(n+2)(n+4)(p-2)(p-1)(p+2)(p+4)}
{(N+2)(N+4)^2(N+6)(N+8)^2(N+10)}.
\end{aligned}
$$
Put $Z_j=P Q_j$. Compute these from row, column and cell energies by [the four-step](fixed-signs.md) and [six-step](fixed-affine.md#computing-the-cubic-shift) identities. The exact multipliers are
$$
P_E Z_j=r_j Q_j,\qquad
r_2=\frac{2(n+p+1)}{(n+2)(p+2)},\qquad
r_3=\frac{4(2n^2+3np+6n+2p^2+6p-4)}{(n+2)(n+4)(p+2)(p+4)} .
\tag{1}
$$

**Verification.** These are the one-dimensional invariant harmonic spaces in degrees four and six. See [the projection proof](fixed-signs.md) for harmonicity, the quartic calculation and the leading cubic count. No claim about the ordering of *all* eigenvalues in small dimensions is needed. To check the cubic constant exactly, let $G=T_3-aT_1T_2+b_0T_1^3$, $D=(N+4)(N+8)$ and $U=(n-2)(n-1)(p-2)(p-1)$. In the Fischer product, harmonicity of $G,PG$ eliminates multiples of $T_1$ from the other argument. Counting matching monomials gives
$$
\begin{aligned}
D\|G\|^2_{\rm Fis}=D\langle G,T_3\rangle_{\rm Fis}
 &=6NU(n+2)(n+4)(p+2)(p+4),\\
D\|PG\|^2_{\rm Fis}=D\langle PG,T_3\rangle_{\rm Fis}
 &=24NU(2n^2+3np+6n+2p^2+6p-4).
\end{aligned}
$$
Here is a finite [rational certificate](check_calibration.py). In each trace product partition its three row and three column positions by equality. Identify monomials up to separate relabelings. For a common shape with $u,v$ labels and cell exponents $m_{ij}$ multiply the two pattern counts by $(n)_u(p)_v$, the number of row and column permutations preserving the exponent matrix, and $\prod m_{ij}!$. The permutation factor counts bijections matching the second labeling to the first. For the second formula keep only even exponents. Since $u,v\le3$ and $D,Da,Db_0$ have degree at most two in each variable, the cleared pairings with $T_3$ and both proposed answers have bidegree at most $(5,5)$. The checks on $\{3,\ldots,9\}^2$ prove the identities by interpolation. Divide the first squared norm by $\prod_{i=0}^5(N+2i)$ for $s^2$ and take the ratio for $r_3$.

**Projection.** Self-adjointness gives $\mathbb E Z_j Z_k=r_j1_{\{j=k\}}$ and $\mathbb E[Z_j F_A(x)]=r_j a_j(x)$ with
$$
a_j(x)=\mathbb E[Q_j I_x].
$$
Consequently the best linear predictor with intercept and these two magnitude scores is $F(x)+\sum_j Z_j a_j(x)$. The coefficients require only spectral draws. In particular there is no division by a small empirical variance of a sign average.

## 2. Finite risk and a genuine CDF

Take $M\ge2$ iid reference pairs $(Y_i,Q_{ji})$ independent of the query. Use the same draws for both scores and the baseline. For fixed deterministic weights $0\le w_j\le1$, put
$$
\widehat F=M^{-1}\sum_i I_{xi},\qquad
\widehat a_j=\frac{\sum_i(Q_{ji}-\bar Q_j) I_{xi}}{M-1},\qquad
g=\widehat F+\sum_j w_j Z_j\widehat a_j.
$$
Write $\mathcal R_T(g)=\mathbb E_X\int(g-F_A)^2\,dx$ for a fixed table $T$ and $\mathcal R=\mathbb E_T\mathcal R_T$. The norm below integrates in Lebesgue measure on the standardized edge scale. Define
$$
H=\int F(1-F),\qquad G_j=\|a_j\|^2,\qquad
L_j=\int\mathbb E[Q_j^2(I_x-F)^2],\qquad
V_{j,M}=\frac{L_j-\frac{M-2}{M-1}G_j+H/(M-1)}{M}.
$$

**Theorem.** For the raw step function,
$$
\begin{aligned}
\mathcal R_T(\widehat F)-\mathcal R_T(g)
 &=\sum_j r_j\{G_j-\|w_j\widehat a_j-a_j\|^2\},\\
\mathcal R(\widehat F)-\mathcal R(g)
 &=\sum_j r_j\{(2w_j-w_j^2)G_j-w_j^2 V_{j,M}\}.
\end{aligned}
\tag{2}
$$
To compare with $F$, subtract $\|\widehat F-F\|^2$ in the first line and $H/M$ in the second. With the conservative common weight below the second line is strictly positive in every allowed dimension. Conversion to a CDF can only improve both lines.

**Proof.** Expand the square using (1) and $\mathbb E Z_j=0$. All cross terms with the fitted intercept vanish after averaging over queries, even though its training errors are dependent on the slope errors. For one score suppress $j$ and put $J_i=I_{xi}-F(x)$. The unbiased sample covariance is
$$
M^{-1}\sum_i Q_i J_i-\{M(M-1)\}^{-1}\sum_{i\ne k} Q_i J_k .
$$
The two terms are uncorrelated by centering. The first has variance $(\mathbb E Q^2 J^2-a_j(x)^2)/M$. For the second, only identical or reversed ordered pairs contribute, giving $(F(1-F)+a_j(x)^2)/(M(M-1))$. Integrate to obtain $V_{j,M}$. The optimum deterministic weight for each raw term is $G_j/(G_j+V_{j,M})$ when its denominator is positive. Plugging in noisy estimates from the same table would require a new risk calculation.

**Conversion.** Pool equal knots. On the intervals between sorted distinct observations, project the raw heights onto the nondecreasing vectors with weights equal to interval lengths and clip to $[0,1]$. This is bounded weighted least squares. For example, each pooled block mean is clipped to the box, which preserves the order and the block optimality inequalities. Extend by zero below the first knot and one from the last knot, using right-continuous values. Call the result $\widetilde g$. The interval averages of any target CDF form a feasible vector. Within-interval variance is unchanged, and the projection inequality reduces the squared distance to that vector. Outside the knots $g$ already has the specified heights. This proves $\mathcal R_T(\widetilde g)\le\mathcal R_T(g)$ even for a discrete sign law.

**One all-size choice.** The support width is $W=(p-\max(1,p/n))/h_n$. Thus $V_{j,M}\le W/(M-1)$ by $H,L_j\le W$. By integrating $a_2$ and using Cauchy–Schwarz,
$$
G_2\ge (\mathbb E Q_2 Y)^2/W,\qquad
\mathbb E Q_2\lambda=\frac{2\mathbb E[\lambda(\lambda-pT_2)]}{p(N+2)\tau}\ge \frac{p\tau}{2}.
\tag{3}
$$
The identity uses [spherical integration by parts](fixed-affine.md#3-spectral-coefficients-of-the-thresholds) with a linear test. The top eigenvalue is Lipschitz and simple almost surely by the discriminant of the smaller Gram matrix. To see the lower bound, choose an eigenvalue $t$ of $pX^\top X$ with probabilities $t/p$ including multiplicities. Its mean is $m=pT_2$, its second moment $p^2T_3$. Thus $\lambda(\lambda-m)\ge m(\lambda-m)\ge p^2T_3-m^2$. The expectation of the last difference equals $p^2(N+2)\tau^2/4$ by $\mathbb E T_3=a\mu-b_0$ and the formulas above. Set
$$
A=r_2(p\tau/(2h_n))^2/W,\qquad B=(r_2+r_3)W/(M-1),\qquad w_2=w_3=A/(A+B).
$$
Equation (2) gives gain at least $A^2/(A+B)>0$ over $\widehat F$. The bound can be very small. It averages over training and queries. It gives no guarantee for a particular table, against an exact unconditional CDF, or against direct Monte Carlo on the query's sign orbit.

## 3. Two budgets and the risk of reusing a table

Use **unit weights** from here on. Suppose $\gamma_n\to\gamma\in(0,\infty)$. Write $b=(1+\sqrt\gamma)^2$, $\sigma=b^{2/3}\gamma^{-1/6}$ and let $F_1,f_1$ denote the real Tracy–Widom CDF and density. Define
$$
\rho=2(1+\gamma)/\gamma,\quad
C=\frac{4 b^2}{\sigma^2\gamma}\int f_1^2,\qquad
D_*=\int_{\mathbb R}\mathbb B(F_1(x))^2\,dx,\quad
H_*=\mathbb E D_*=\int F_1(1-F_1)
$$
for a standard Brownian bridge $\mathbb B$. The integral uses $dx$, so its law differs from the ordinary distribution-free Cramér–von Mises law.

**Theorem.** For $c\in(0,\infty)$ the random gains conditional on the reference table satisfy
$$
\begin{array}{ll}
M/n^{2/3}\to c:&
 n^{5/3}[\mathcal R_T(\widehat F)-\mathcal R_T(\widetilde g)]
 \ \Rightarrow\ \rho(C-D_*/c),\\[2mm]
M/n^{5/3}\to c:&
 n^{5/3}[\mathcal R_T(F)-\mathcal R_T(\widetilde g)]
 \ \Rightarrow\ \rho C-D_*/c .
\end{array}
\tag{4}
$$
The expectations converge too. Hence the mean gain changes sign at respective limiting constants $H_*/C$ and $H_*/(\rho C)$. At equality higher orders matter. At each finite positive $c$ the limiting probability of a loss lies strictly between zero and one. These are comparisons with unconditional references, with no assertion about the computational cost of a sign draw.

### Proof of the edge inputs

First, $n^{2/3}G_2\to C$, $G_3=O(n^{-2/3})$, $H\to H_*$ and $L_j\to H_*$. For the first two use [equation (10) of the affine calculation](fixed-affine.md#3-spectral-coefficients-of-the-thresholds), with $Q_3=V/(p^3s)$ in that notation. In $L^2(dx)$ the limits of $n^{1/3}a_j$ are respectively $-2b f_1/(\sigma\sqrt\gamma)$ and $-\sqrt6 b f_1/(\sigma\sqrt\gamma)$. Indeed on the logarithmic window the uniform polynomial remainders remain negligible after multiplying by $n^{1/3}\sqrt{\log n}$. The ball densities there have integrable exponential envelopes, and outside the window $a_j^2\le F(1-F)$ has superpolynomially small integral by the edge tails and polynomial support width. This uses the fixed-trace edge estimates. The finite theorem in Section 2 is independent of them.

For the other limits it suffices to show weak convergence to $F_1$ even under probability weight $Q_j^2$. Here is an independent argument. Set $Q=Q_j$, $d=2j$, $k=d(N+d-2)$, $U_i=p^i T_i$. For smooth bounded $\psi$ with bounded derivative, integrate the spherical eigenfunction against $Q\psi(Y)$ to get
$$
\mathbb E[(Q^2-1)\psi(Y)]
=\frac{\operatorname{Cov}(|\nabla Q|^2,\psi(Y))}{k}
 +\frac{\mathbb E[Q\psi'(Y)\langle\nabla Q,\nabla\lambda\rangle]}{kh_n}.
$$
Each score is a bounded linear combination of centered $U_2,U_3$ by the formulas in Section 1. Use
$$
\langle\nabla U_i,\nabla U_j\rangle=4ij p(U_{i+j-1}-U_iU_j/p),\qquad
\langle\nabla U_i,\nabla\lambda\rangle=4ip\lambda(\lambda^{i-1}-U_i/p).
$$
These follow by subtracting radial components. Fixed centered traces have bounded moments by the [sphere variance bound](fixed-edge.md), and $U_i/p\le\lambda^{i-1}$. Thus $|\nabla Q|^2$ has standard deviation $O(p)$ and the second inner product has second norm $O(p)$. The terms are $O(n^{-1})$ and $O(n^{-1/3})$. This proves the weighted weak limit by smooth testing. The same edge moment bounds and fixed-degree hypercontractivity give uniformly bounded moments of every fixed order of $Y$ under both laws. Now integrate the pointwise limits using a uniform $O((1+|x|)^{-2})$ tail bound from the second moments on the two tails. This proves the claims for $H,L_j$.

### Proof of the table fluctuations

For $R=1$ or $Q_2$, consider iid copies of the random function $R(I_x-F(x))$ on each row of the triangular array, centered by its expectation. The normalized sum divided by $\sqrt M$ converges in $L^2(dx)$ in distribution to $\mathbb B(F_1(\cdot))$. Indeed on any fixed finite grid the covariance converges to $F_1(x\wedge y)-F_1(x)F_1(y)$ by the preceding weighted limit and $a_2(x)\to0$. Bounded fourth moments give the finite-dimensional central limit theorem. The expected squared norm outside a large compact set vanishes uniformly as above. On the compact interval approximate by left endpoint steps of mesh $\delta$. The expected squared error of the normalized sum is at most $4\delta$ since each interval contributes at most twice its length times its mass under the two laws combined. The bridge has the same approximation property. This proves convergence by finite grids.

For $R=1$ this gives $M\|\widehat F-F\|^2\Rightarrow D_*$. For $Q_2$ the off-diagonal term of the covariance formula in Section 2 has integrated second moment $(H+G_2)/(M(M-1))$. Hence $M\|\widehat a_2-a_2\|^2\Rightarrow D_*$. Expectations tend to $H_*$ by the exact variance formulas. Now $nr_2\to\rho$, $r_3=O(n^{-2})$. The third term's gain is negligible at both scales by (2) and the bounds on $G_3,V_{3,M}$. Substitution proves (4) for the raw steps.

The jumps before pooling are $1/M+\sum_j Z_j(Q_{ji}-\bar Q_j)/(M-1)$. For polynomially many draws, except on an event smaller than any inverse power, all $|Q_{ji}|\le n^{1/8}$ and all $|Z_j|\le n^{-1/4}$, by fixed-degree hypercontractivity, (1) and a union bound. Then every jump is positive eventually. On the exceptional event the integrated squared loss has polynomially bounded second moment by polynomial support width and the same moment bounds applied to the heights. Thus projection changes expected risk by less than any inverse power, and the conditional gain by the same order in first norm. Finally the bridge is a nonzero Gaussian random element with finite expected squared norm. Its squared norm is a sum of independent chi-squares with nonnegative summable weights and at least one positive weight. A finite initial segment can be arbitrarily small with positive probability and the independent tail can be made small by Markov's inequality. One positive term gives unbounded support and no atoms. This proves the probability statement.

## 4. Numerical audit

### Why did the asymptotic shifts fail?

The optimal slopes for predicting $\mathbb E[Y\mid |X|]$ linearly from $Z_2,Z_3$ are $\beta_j=\mathbb E[Q_jY]$ by (1). In the [translation formulas](fixed-affine.md) the two shifts are $d_2Z_2,d_3Z_3$, where
$$
m_n=2\sqrt{\gamma_n} b_n,\quad
d_2=\frac{2m_n}{p(N+2)\tau h_n},\qquad
d_3=\frac{p b_n\,p^3s}{(N+4)h_n\gamma_n^2}.
$$
The incremental mean squared prediction gain of either term is exactly $r_j d_j^2(2\beta_j/d_j-1)$. Thus a ratio below one half means the term overshoots enough to hurt even with the other coefficient freely optimized. To estimate the ratios with low variance, use (3) and its degree-six counterpart
$$
\beta_3=\frac{4p\,\mathbb E[\lambda\{3(\lambda^2-p^2T_3)-2pa(\lambda-pT_2)\}]}{6(N+4)h_n p^3s}.
$$
This follows by applying the two gradient identities to $p^3s Q_3=U_3-paU_2+\mathrm{constant}$. Direct sample covariance provides a separate check. This calculation concerns the two **translations**. It does not explain the entire integrated loss of a nonlinear affine CDF.

### Whole distributions

For an independent copy denoted by primes, integrating threshold disagreements gives
$$
H=\tfrac12\mathbb E|Y-Y'|,\quad
G_j=-\tfrac12\mathbb E[Q_j Q_j'|Y-Y'|],\quad
L_j=\mathbb E[Q_j^2 |Y-Y'|]-H.
$$
For instance, condition on the first observation in $(I_x-I'_x)^2$ to obtain $(I_x-F)^2+F(1-F)$. For the middle identity, multiply the expanded square by $Q_j Q_j'$ and use zero means. Compute unbiased distinct-pair averages by sorting and using prefix sums. Equation (2) is linear in these estimates.

The [experiment](simulate_fixed_reference.py) uses 96 independent blocks of 1,024 iid real Laguerre spectra per shape. Each spectrum comes from a bidiagonal Gaussian reduction with independent chi entries as in [Dumitriu and Edelman, Theorem 3.1](https://arxiv.org/pdf/math-ph/0206043#page=13), dividing the squared singular values by their sum. The two middle gain columns use $M=4096$ in (2) with unit weights, **before** projection, against the empirical CDF. The last column compares the combined fit with the *exact* unconditional CDF. Gains are times $10^6$ in standardized integrated squared error. Parentheses give one standard error over blocks.

| $n,p$ | $\beta_2/d_2$ | $\beta_3/d_3$ | Gain from $Q_2$ | Gain from $Q_3$ | Combined vs $F$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 16, 8 | .5017 (.0005) | .1631 (.0007) | 46,475 (377) | 3,514 (76) | 49,883 (383) |
| 32, 16 | .6764 (.0006) | .3313 (.0008) | 25,504 (248) | 2,721 (45) | 28,095 (246) |
| 16, 32 | .6775 (.0005) | .3329 (.0007) | 25,653 (195) | 2,743 (43) | 28,265 (199) |
| 64, 32 | .7956 (.0004) | .5230 (.0007) | 11,227 (109) | 1,143 (15) | 12,224 (110) |
| 96, 48 | .8442 (.0004) | .6224 (.0006) | 6,383 (73) | 573 (7) | 6,803 (74) |
| 64, 64 | .8396 (.0004) | .6156 (.0007) | 6,497 (67) | 557 (7) | 6,903 (67) |

The two slope estimates differed by less than two paired standard errors in all twelve comparisons. At $16\times8$ the cubic shift overstates its optimal mean slope by a factor of about 6.1. At $32\times16$ the factor is about 3. The fitted cubic **CDF** coefficient instead gave positive estimated incremental gain at both sizes. All of these numerical signs are estimates.

**Independent check with full matrices.** For $16\times8$ train 64 independent tables of 4,096 spectra each. For each table generate 256 fresh Gaussian queries. Use the actual observed $I_x$ in place of $F_A(x)$ in both squared losses. The expected difference is unchanged by conditioning on the magnitudes. Integrate exactly on the knot intervals, splitting at the observed $Y$. The raw gain over $\widehat F$ was $0.05122$ (SE $0.00149$), consistent with $0.04999$ from (2). After projection it was $0.05239$ (SE $0.00149$). Standard errors use **tables** as independent units. Projection changed the heights by more than $10^{-10}$ in about 79.6% of cases. The negligible projection cost in (4) is a poor guide at this size.

**Limiting constants.** At $\gamma=1/2$ the [Airy determinant calculation](fixed_minimax.py) gives $H_*\approx0.712894$, $C\approx2.912897$ and mean thresholds $0.244737$ and $0.040789$ in (4). These are estimates. Increasing determinant order from 28 to 56, kernel cutoff from 16 to 24 and outer Gauss–Legendre order from 80 on $[-9,9]$ to 144 on $[-11,11]$ leaves those digits unchanged. These limits give no finite-sample cutoff.

### Reproduction

Use Python with NumPy and SciPy including `scipy.optimize.isotonic_regression`. The certificate uses only the standard library.

```sh
python3 -B check_calibration.py
python3 -B -c "from check_calibration import numerical; numerical()"
python3 -B simulate_fixed_reference.py
```

```python
import numpy as np
from fixed_reference import fit

table = fit(16, 8, 4096, np.random.default_rng(42))
x = np.random.default_rng(67).standard_normal((16, 8))
print(table.evaluate(x, [-2., -1., 0.]))            # conservative weight
print(table.evaluate(x, [-2., -1., 0.], weight=1))  # empirical coefficients
```

The table can be reused at the same dimensions. The CDF evaluation is on the standardized scale. This is a prediction of the exhaustive reference under white Gaussian noise. It supplies neither an exact randomization p-value nor a uniform size bound under heterogeneous noise.

## 5. Relation to earlier work

* [Dobriban](https://arxiv.org/abs/1710.00479) studies selection by permutations. [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) analyze sign-based selection with heterogeneous noise. [FlipPA](https://github.com/dahong67/FlipPA.jl/blob/148ed86e06fd2eab4e129f0a98364b93d7015b31/src/FlipPA.jl#L89-L92) recomputes singular values for each randomized matrix. [Hong and Cape](https://arxiv.org/abs/2509.05722) treat networks and [Hu, Wang, Zhang and Zhou](https://arxiv.org/abs/2301.11718) treat sampling without replacement. Our training ensemble is narrower and our target is the *conditional distribution* for a given magnitude array. [Importance sampling for the largest root divided by the trace](https://par.nsf.gov/servlets/purl/10057914#page=2) concerns the unconditional tail.
* [Klartag, Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8) gives the single-sphere projection precedent. [Nakata, Turner and Murao](https://arxiv.org/pdf/1111.2747#page=3) give the phase-averaged purity calculation. [Principal inertia components](https://arxiv.org/abs/1704.00820) are a close analogue of the singular functions of conditional expectation used here. The exact degree-six multiplier in (1) refines the leading walk count in this project.
* Fitting conditional laws by orthogonal expansions is established. See [Brunk and Jones](https://doi.org/10.1016/0378-3758(90)90135-H) for a least-squares formulation (abstract consulted) and [Izbicki and Lee](https://arxiv.org/abs/1604.00540) for conditional density estimation. [Isotonic correction](https://pmc.ncbi.nlm.nih.gov/articles/PMC8112587/) has prior theory. [Isotonic distributional regression](https://arxiv.org/abs/1909.03725) and its [implementation](https://github.com/cran/isodistrreg/blob/ff853a0c28b42e47bcf1b3a432023f1299107fd5/R/modeling.R#L47-L55) impose order on predictors. Here order is imposed only across thresholds, independently for each query. Weighted bridge norms also occur in [goodness-of-fit tests](https://www.sciencedirect.com/science/article/pii/S0167715207003604).
* The specific combination to check for originality is the use of full spectral scores to train a magnitude-only predictor, the finite gain certificate and the two budget limits for the real fixed-trace edge. The search was incomplete. No priority claim is made.
