# The price of an unknown factor strength and support size

**Research draft · 30 December 2026**

[Fixed-target power](power.md) · [Unbalanced loadings](imbalance.md) · [Numerical search](adapt_three.py) · [Test](factor.py)

The best worst-case power for a shared residual factor depends on how many columns are active and how large their loadings must be. Suppose neither quantity is known. How close can one test stay to all the target-specific optima?

We use the maximum loss of power in probability points. For a fixed number of columns an optimal compromise in the limiting experiment is a likelihood ratio test with a **finite mixture** of targets, even when every positive strength is allowed. At three columns and 5% size the estimated optimal loss is **2.795 percentage points**. The corresponding losses for a standardized leading eigenvalue and a sum of squares are about 5.13 and 6.99 points.

The order of limits matters. These figures compare the power curves at fixed local targets. We give uniform extensions with explicit conditions. The [counterexample](imbalance.md) shows why the unrestricted finite-rank supremum is a different problem.

## 1. Targets and objectives

Use the [fixed-target model](power.md) with $m\ge2$ fixed, residual rank $r\to\infty$, known deterministic orthogonal projection, independent centered raw errors with variances in $[a,b]$, $0<a<b$, and fourth moments at most $M\ge3b^2$. The alternative adds a common unit direction in the residual space times unknown signed loadings. A target $x=(s,t)$ specifies at least $s$ loading magnitudes of at least $\sqrt{b\delta}\,r^{1/4}$, where

$$
2\le s\le m,\quad t>0,\quad d=\binom m2,\quad h_s=\binom s2,\quad
\delta=t/\sqrt{h_s}.
$$

Thus $t$ is the **length** of the Gaussian shift. In [the earlier notation](power.md), $t=(c/b)\sqrt{h_s}$. Let $\mathcal V_s$ be the signed edge templates from that note divided by $\sqrt{h_s}$ so each has unit length. The nonzero entries are $\varepsilon_j\varepsilon_k/\sqrt{h_s}$ on pairs within an $s$-subset. Write $Z\sim N(0,I_d)$, let $Q$ denote its law and set

$$
L_x(z)=|\mathcal V_s|^{-1}\sum_{v\in\mathcal V_s}\exp(t v^\top z-t^2/2).
$$

For a nonnegative likelihood ratio $L$ of mean one put

$$
B(L)=\sup_{0\le f\le1,\ \mathbb E_Q f\le\alpha}\mathbb E_Q[f L],
\qquad \beta_x=B(L_x).
$$

Here $\alpha\in(0,1)$ is fixed and $\beta_x$ is the sharp limiting worst-case power for target $x$ from the previous proof. A test $f$ in the Gaussian experiment has power shortfall
$g_f(x)=\beta_x-\mathbb E_Q[f L_x]$ against the uniform signed mixture. Define

$$
R_*=\inf_{f:\,\mathbb E_Q f\le\alpha}\ \sup_x g_f(x),
$$

with tests taking values in $[0,1]$. This is a version of the classical **most stringent test** criterion, here using each target's maximin power benchmark.

### Main result

For $m\ge3$,

$$
\boxed{\displaystyle
R_*=\max_\pi\left[\int\beta_x\,d\pi(x)-B(L_\pi)\right]>0,
\qquad L_\pi=\int L_x\,d\pi(x).}
$$

The maximum over probability measures on the target space is attained. Every maximizing measure has **finite support**. There is a unique optimal Gaussian decision up to null sets. It rejects above the upper $\alpha$ quantile of $L_\pi(Z)$ for any maximizing $\pi$. All targets in its support have the same maximum shortfall. No uniqueness of the general mixing measure is asserted.

For any two distinct targets alone there is a unique optimal mixing weight, strictly between zero and one. It equalizes their shortfalls, so it can be found by bisection. For $m=2$, $R_*=0$ and all targets use the same two-sided comparison. The finite-support assertion about every maximizer excludes that case.

The mixture **averages likelihoods before thresholding**. Randomly choosing which single-target rule to apply is generally different. Section 4 transfers the result to the original residual data.

## 2. Duality, existence and the two-target rule

For any prior $\pi$ the maximum loss of a test is at least its prior average, which is at least

$$
D(\pi)=\int\beta_x\,d\pi(x)-B(L_\pi).
$$

On a compact set of targets bounded away from zero strength, $x\mapsto L_x$ is continuous in $L^1(Q)$ by Gaussian domination. The map $B$ is 1-Lipschitz in that norm. Weak convergence of priors gives $L^1$ convergence of mixture likelihoods, also by domination. Compactness gives a maximizer of $D$.

Each mixture on this compact set has strictly positive definite Hessian, is invariant under column permutations and vertex sign switches, and grows to infinity in every direction uniformly on the unit sphere. Indeed each single-target template law has zero mean and covariance $I_d/d$. If $u$ is unit and $V$ is a random template, then $u^\top V$ has mean zero and variance $1/d$, is bounded below by $-1$, and has maximum at least $1/d$ by expanding $\mathbb E[(1+u^\top V)(\max_v u^\top v-u^\top V)]\ge0$. This gives the growth bound since the number of templates is bounded for fixed $m$. Level sets have Gaussian measure zero by strict convexity along lines. Write $f_\pi$ for the unique Neyman–Pearson decision of size $\alpha$ for $L_\pi$.

For a point mass at $x$ the directional derivative of $D$ towards it is

$$
\left.\frac{d}{d\lambda} D((1-\lambda)\pi+\lambda\,\mathrm{Dirac}_x)
\right|_{0+}=g_{f_\pi}(x)-D(\pi).
$$

To see this, bound the difference quotient of $B$ from below by using the old optimal test in the new problem and from above by using the new test in the old problem. The latter tests tend almost surely to the old one since the scores converge pointwise, the limiting quantile is unique and the boundary has zero probability. Integrate against $L_x-L_\pi$. At a maximum all these derivatives are nonpositive. This proves equality of the primal and dual values on the compact set, and equality of the shortfalls on the support by continuity. Conversely, the inequality $g_{f_\pi}(x)\le D(\pi)$ for every target certifies optimality. Equality in the prior lower bound forces every optimal decision to agree with $f_\pi$ almost surely.

**Two targets.** The [boundary identification argument](power.md) proves that distinct targets have distinct optimal regions for $m\ge3$. Consequently each interior weight gives positive dual value, since equality at zero would require a common optimal decision. Endpoints give zero. In fact $D$ is strictly concave along this segment. An affine subinterval would require the same optimal decision at two distinct weights, by equality in the supremum defining $B$. The two common decision boundaries must then coincide by full Gaussian support and strict radial increase. Solving the two linear equations for the two individual scores makes each constant along that boundary. Each score is strictly increasing outward on every ray, so these would be the two single-target boundaries as well, a contradiction. The derivative in the weight of the first target is its shortfall minus the other's. It changes sign once at the interior maximum.

**All positive strengths.** Fix any two distinct targets. Half weight on each gives a positive lower bound $\eta$ for the full problem. We now show that all maximizations can be confined to a compact interval for each $s$.

Let $A$ be the closed acceptance set of any compact-prior rule above. It is convex, invariant under the finite group of sign switches and permutations, and has Gaussian mass $1-\alpha$. If $y\in A$, its orbit has mean zero and covariance $\|y\|^2 I_d/d$ under a uniform group element, by the same sign and permutation calculation as for templates. The preceding scalar moment argument implies that the convex hull of the orbit contains the ball of radius $\|y\|/d$, by comparison of support functions. Thus

$$
A\subseteq\{y:\|y\|\le d\,q_d\},\qquad
\Pr(\|Z\|>q_d)=\alpha .
$$

At a shift of length $t$, acceptance probability is at most $\Phi(dq_d-t)$ by projection onto that shift. This also bounds the shortfall. At the other end, the total variation distance of each shift from the null is $2\Phi(t/2)-1$, so for a size-$\alpha$ rule the shortfall is at most twice this quantity. Both bounds are uniform over those priors.

Choose a compact interval containing the two initial strengths and wide enough that the respective tail bounds are below $\eta/2$ outside it. The optimum on that interval already solves the full problem. Moreover any maximizing prior must be supported there since the optimal rule has strictly smaller shortfall outside. This proves existence and the formula for $R_*$.

## 3. Why only finitely many targets can be worst

Fix $s$. For any fixed bounded decision $f$, $\mathbb E_Q[f L_{s,t}]$ is real analytic in $t$, by Gaussian exponential domination on compact complex neighborhoods. We also need analyticity of the **optimized** power $\beta_{s,t}$.

Fix $t_0>0$ and the upper $\alpha$ cutoff $q_0$ of $L_{s,t_0}$. Its radial boundary solves
$L_{s,t}(\rho u)=q$ for unit $u$. At $(t_0,q_0)$ the radial solution is positive, finite and continuous on the sphere. The radial derivative is positive by strict convexity and the zero gradient at the origin. On this compact boundary it has a positive minimum. The analytic implicit function theorem therefore gives a radial solution analytic locally in $(t,q)$ with a common neighborhood across the sphere. More explicitly, use analytic coordinate charts on the sphere and a finite covering by smaller chart neighborhoods with bounded analytic continuations in $(t,q)$. The local real solutions agree by uniqueness. This permits angular integration of the power series on a smaller common neighborhood.

With radius $R=\|Z\|$, the null acceptance probability is the angular average of $\Pr(R\le\rho(u,t,q))$. It is analytic there, since the chi density is analytic at positive radii, and its derivative in $q$ is strictly positive by implicit differentiation. A second application of the analytic implicit function theorem gives an analytic cutoff $q(t)$. Mixture acceptance probability is obtained by integrating the chi density times $L_{s,t}(ru)$ from zero to $\rho(u,t,q(t))$ before angular averaging. The integrand has an analytic primitive in the radius, using the integer dimension and the radial density proportional to $r^{d-1}e^{-r^2/2}$. This proves real analyticity of $\beta_{s,t}$ throughout $(0,\infty)$.

For the optimal test the shortfall therefore is analytic for each $s$ and tends to zero at both ends. Since $R_*>0$, it can equal $R_*$ only finitely often on the compact interval from Section 2, by the identity theorem. Every maximizing prior is supported on this finite contact set. This proof supplies no a priori count of the support points.

## 4. Transfer to projected data and limits of uniformity

Let $p_r(\phi_r,x)$ denote worst-case power at target $x$ in the original residual experiment. Tests must have uniform asymptotic size at most $\alpha$. For every fixed projection sequence in the model,

$$
\inf_{(\phi_r)}\ \sup_x\limsup_{r\to\infty}
\left[\beta_x-p_r(\phi_r,x)\right]= R_* .
$$

**Lower bound for all tests.** Take a finite maximizing prior. Use the [Gaussian nuisance-variance construction](power.md) separately at each support point, always with the same null variance $b$. Under that null, all resulting likelihood ratios converge jointly to the $L_x$ evaluated at one common $Z$, since their expansions use the same standardized cross products. Conditioning the priors to meet the loading constraints costs $o(1)$ in total variation. The bounded likelihood ratio inequality in Section 4 of the power proof, now with the mixture cutoff, implies
$\limsup_r\sum_x\pi_x p_r(\phi_r,x)\le B(L_\pi)$.
Taking a finite weighted sum of the shortfalls gives the claimed lower bound. It also bounds the limit inferior of the finite-rank supremum whenever the moving target sets eventually include these support points.

**Attainment.** Compute the [capped standardized cross products](cap.md) $T$ and use $f_\pi(T)$ for a maximizing prior. In fact any fixed finite likelihood mixture achieves limiting worst-case power $\mathbb E_Q f_\pi L_x$ at every fixed target $x$. To see this, the same convex acceptance and invariance argument as in [Section 2 of the power proof](power.md) applies to the mixed score. For local loadings the limit is a Gaussian shift. After correcting signs, every internal edge of some $s$-subset has shift at least $t/\sqrt{h_s}$. Averaging over within-subset permutations and outside sign flips raises Gaussian acceptance by log-concavity. Shrinking the averaged shift to length $t$ raises it further or leaves it unchanged. Equality in the worst case is attained by exactly $s$ equal threshold loadings and noise variance $b$. Diverging scaled maximum loadings at fixed $t$ give consistency because another loading reaches the required threshold. This proves the transfer. Finite mixtures can use either Gaussian references or the sign reference in the capped-fit note, with a growing reference count.

**Moving targets.** The stronger conclusion with $\limsup_r\sup_x$ holds in each of the following settings. In both, the infimum over test sequences again equals $R_*$.

1. Require the largest loading magnitude to be at most a fixed $K\ge1$ times the $s$th largest. Keep every positive $t$. The original least favorable priors satisfy this restriction. For the achieving test, along changing targets pass to a fixed $s$ and a limiting $t$ in $[0,\infty]$. Positive finite limits use the previous argument. At infinity power tends to one. At zero, bounded scaled loadings have subsequential Gaussian shifts and rejection at least $\alpha$ by the same log-concavity argument averaged over all sign switches. Diverging maximum scaled loadings imply another diverging scaled loading, so power tends to one.
2. Allow arbitrary imbalance, but restrict targets to required loading magnitude at least $k_r$, for any prescribed $k_r\to\infty$ with $k_r=o(r^{1/4})$. Modify the fit by setting
   $$
   H=\min(r^{1/12},k_r^{1/3}),\qquad \tau=H^{-2},\qquad L=\max(3,H)
   $$
   in [the cap and sign-reference formulas](cap.md). For fixed targets this condition is eventually inactive. If the product of the two largest magnitudes divided by $\sqrt r$ tends to infinity, the signal term dominates the cross product since the second magnitude diverges. Otherwise extract a subsequence with product $O(\sqrt r)$. The largest magnitude is then $O(\sqrt r/k_r)=O(\sqrt r/H^3)$. For every column the capped mean error bound becomes $O(\sqrt r/H^2)$ and the trace bound remains $O(r)$. The same covariance proof gives bias $O(H^{-2})$ and variance $O(H^6/r)$ before clipping. Both vanish. The change of sign weights in Euclidean norm is $O(\sqrt r/H^2)$, so reference normalization also works. The linear terms in the observed cross products divided by $\sqrt r$ now vanish, since every loading is $o(\sqrt r)$. The products are bounded on this scale, yielding subsequential Gaussian shifts. The previous acceptance argument applies even at limiting $t=0$.

For each assertion one can take sequences approaching the worst-case shortfall and use these subsequence arguments. At $t=0$ the benchmark tends to $\alpha$ and at infinity it tends to one. The two-column case uses any single positive target as the optimal prior.

**Without either restriction**, one very large loading paired with a vanishingly small one can create a genuine obstruction. In [the two-column construction](imbalance.md), $R_*=0$ yet every uniformly valid test incurs strictly positive loss with the supremum inside the limit. The benchmark in both cases is the **fixed-target** power curve. A [spectral condition](uniform.md) and a modified fit restore uniform adaptation on a class of projections that includes the identity. The [general criterion](design.md) is necessary and sufficient in two columns and sufficient for any fixed column count.

## 5. Numerics for three columns

At $m=3$, $\alpha=0.05$, searching over priors with one point for each support size gives the following candidate. Strengths are in shift-length units.

| $s$ | $t$ | Weight | Oracle power | Mixture power |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 2.811033 | 0.500195 | 0.676545 | 0.648593 |
| 3 | 2.693214 | 0.499805 | 0.676572 | 0.648621 |

The lower estimate from the dual objective is 0.02795148. A search over **all** positive strengths using the interpolation bound below gives a numerical upper estimate of 0.02795166 for this candidate. This is strong numerical evidence for a loss near 0.02795. The integration and optimization are floating point. This is **not a certified interval** and does not prove that the exact maximizing prior has two atoms.

| Rule on standardized edges | Largest estimated loss | Approximate worst target $(s,t)$ |
| --- | ---: | ---: |
| Likelihood mixture above | 0.02795 | $(2,2.81)$ and $(3,2.69)$ nearly tied |
| Largest eigenvalue of zero-diagonal matrix | 0.05133 | $(2,2.83)$ |
| Sum of squared edges | 0.06994 | $(3,2.69)$ |

These are comparisons in the Gaussian experiment. All three rejection rules have convex invariant acceptance sets, so their boundary powers give the limiting fixed-target worst powers in the factor problem. Here is how to apply the numerical candidate to a small residual matrix. The two mixture parameters and the weights should be fixed independently of the data. The example uses the weights optimized for 5%.

```python
import numpy as np
from factor import FactorTest

rng = np.random.default_rng(42)
U = np.linalg.qr(rng.normal(size=(120, 80)))[0]
Y = U @ (U.T @ rng.normal(size=(120, 3)))
mix = [(0.500195466, 2, 2.811032571), (0.499804534, 3, 2.693214345)]
test = FactorTest(U)
print(test.mixture_pvalue(Y, mixture=mix, rng=rng, draws=1999))
```

The second moving-target setting uses `FactorTest(U, loading_floor=k_r)` with the loading floor in the original units. The code counts numerical near-ties conservatively. The theorems use exact comparisons.

### Interpolation and tails

For a fixed level test $f$, differentiating its power twice in $t$ gives the expectation of the test times $(N^2-1)$ under each shifted Gaussian, where $N$ is its centered standard normal coordinate in the unit shift direction. Hence the absolute second derivative is bounded by $\mathbb E(N^2-1)_+=2\varphi(1)$, with $\varphi$ the standard normal density. The shortfall of $f$ is the supremum over competing tests of differences of two powers. Each difference has second derivative at least $-4\varphi(1)$. Adding $2\varphi(1)t^2$ makes their supremum convex. On any interval of width $w$ the shortfall is therefore bounded above by its larger endpoint value plus $\varphi(1) w^2/2$. This works at zero by continuity.

[adapt_three.py](adapt_three.py) bisects the interval with the largest upper bound on $[0,12]$ until that bound differs from the largest sampled shortfall by at most $2\cdot10^{-7}$. Beyond 12 the bound $\Phi(3q_3-12)$ is smaller than the reported losses. This controls the search between grid points assuming exact evaluations.

### Quadrature and checks

In three dimensions column switches and permutations reduce the sphere to normalized directions $(1,u,\pm uy)$ with $u,y\in[0,1]$. Each sign has 24 equivalent sectors. The angular density per sign is $(6/\pi)u(1+u^2+u^2y^2)^{-3/2}$. The script uses product Gauss–Legendre quadrature and solves for all radial boundaries and a common log cutoff by Newton iteration. For a radius cutoff $R$, direction $\omega$, unit template $v$ and $z=t\omega^\top v$, radial integration of the shifted Gaussian tail gives

$$
e^{(z^2-t^2)/2}
\left[\sqrt{2/\pi}(R+z)e^{-(R-z)^2/2}
+2(1+z^2)\Phi(z-R)\right].
$$

Average over templates before using the reduced sectors. The dual at the candidate agreed within $2\cdot10^{-10}$ between orders 12 and 24. A separate direct simulation with 300,000 Cartesian Gaussian vectors gave null rejection 0.05011 and powers 0.64873 and 0.64899. Run `python3 -B adapt_three.py` with NumPy and SciPy. An optimizer failure or a change in integration accuracy can affect the search. No simulation is used in the proof.

## 6. Relation to other work

The shortfall criterion and least favorable prior approach are classical. See [Plachky on most stringent tests](https://doi.org/10.1007/BF00533670) and [Aradillas Fernández on approximate minimax regret for conditionally similar tests](https://arxiv.org/abs/2611.06557) for a recent computational treatment in a different experiment. [Johnstone and Onatski](https://arxiv.org/abs/1509.07269) study power envelopes for spiked models. Our questions concern the finite support of an optimal mixture for the signed-subset experiment, its transfer to projected heterogeneous noise, and the difference between fixed and moving targets. The [search record](research/log/2026-12-30.md) describes the scope of comparison. Priority is unresolved.
