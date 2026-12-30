# Which projections permit uniform factor detection?

**Research draft · 30 December 2026**

[Power envelope](power.md) · [Adaptation](adaptation.md) · [Earlier obstruction](imbalance.md) · [Examples and random designs](frames.md) · [Implementation](design.py)

A test of two residual columns can be optimal at **every fixed factor strength** and still miss its benchmark when one loading nearly vanishes. We give a necessary and sufficient condition on the known projection for avoiding that loss. It has an especially simple consequence.

* **Every** rank-$r$ design permits uniform adaptation if the number of rows is $o(r^2)$. No restriction on the smallest nonzero singular value is needed.
* At **any positive multiple** of $r^2$ rows, some designs force a strictly positive loss. Typical Haar designs do too. At $n=r^2$ there are examples of both behaviors even with full covariance span.

The condition asks how much a bounded change of raw variances can affect a random direction while remaining small in Frobenius norm after projection. This geometry is related to [Rubtsov's recent regression interval criterion](https://doi.org/10.5281/zenodo.25630135), including the same scale for Gaussian designs. Section 6 explains the differences in the statistical questions.

## 1. Criterion

Let $U$ be a fixed $n\times r$ matrix with orthonormal columns and rows $u_i^\top$. Write $P=UU^\top$. In residual coordinates the observed columns are

$$
x_j=U^\top X_j+\ell_j v,\qquad \|v\|=1,\quad j=1,\ldots,m .
$$

Here $m\ge2$ is fixed, $r\to\infty$ and all raw noise entries are independent, centered, with variances in $[a,b]$ and fourth moments at most $M$, for fixed $0<a<b$ and $M\ge3b^2$. Both $U$ and the bounds are known. The signal parameters and the noise laws are deterministic and unknown. We can recover the original residual columns $Ux_j$ and conversely. Write $\Sigma_j$ for the covariance of $x_j$.

As in [the adaptation problem](adaptation.md), target $(s,t)$ requires $s\ge2$ of the $m$ loading magnitudes to be at least $\sqrt{b\delta}\,r^{1/4}$, where $\delta=t/\sqrt{\binom s2}$ and $t>0$. Use the fixed-target power benchmark $\beta_{s,t}$ at level $0<\alpha<1$. Write

$$
R_r(\phi)=\sup_{s,t}\left\{\beta_{s,t}-
\inf_{\text{alternatives at }(s,t)}\mathbb E\phi\right\}.
$$

The supremum is taken **at each rank**. Under the null all loadings vanish. Tests may be randomized and must have limiting upper size at most $\alpha$ uniformly over null noise laws.

Define a compact symmetric convex set of matrices and a function of $x\in\mathbb R^r$ by

$$
\mathcal K=\left\{A(c)=\sum_i c_i u_i u_i^\top:\ |c_i|\le1\right\},\quad
T_x=xx^\top/r,\quad
q(x)=\max_{A\in\mathcal K,\ \|A\|_F\le1}\langle A,T_x\rangle .
$$

The inner product is Frobenius. The **design criterion** uses one standard Gaussian vector $G$ in the residual space,

$$
\boxed{\displaystyle w(U)=\mathbb E q(G)\longrightarrow0.} \tag{1}
$$

Rotating the residual basis leaves $w$ unchanged. Since $I/\sqrt r$ is feasible and $q(x)\le\|x\|^2/r$, we have $1/\sqrt r\le w\le1$.

**Theorem.** For two columns there exist tests with $R_r\to0$ if and only if (1) holds. More precisely, on every subsequence with $w\ge c_0>0$, every admissible test sequence has strictly positive limit inferior of its loss. For any fixed $m$, (1) suffices to attain $R_r\to R_*$, the optimal compromise among fixed targets in [the adaptation theorem](adaptation.md). We do not prove necessity for $m>2$, where $R_*$ is already positive.

For $m=2$, $\beta_{2,t}=\Pr(|Z+t|>z)$ with $Z$ standard normal and $z=\Phi^{-1}(1-\alpha/2)$. For general $m$ we use two properties proved in [the power](power.md) and [adaptation](adaptation.md) notes. A fixed finite mixture of signed-subset likelihoods achieves the limiting compromise on standardized Gaussian edges. Its score is continuous and coercive, with a null law free of atoms. Its acceptance set is convex and invariant under column sign switches, so the probability of acceptance of an identity-covariance Gaussian is maximal at zero mean.

## 2. A variance estimate from a projection onto a convex set

Write $h(B)=\sup_{A\in\mathcal K}\langle A,B\rangle=\sum_i|u_i^\top B u_i|$. Choose $F_x\in\mathcal K$ by projecting $T_x$ onto $\mathcal K$ in Frobenius norm. The projection inequality gives $h(T_x-F_x)=\langle F_x,T_x-F_x\rangle$. It suffices throughout to have a measurable approximate solution with

$$
0\le e_x=\|F_x\|_F^2+h(T_x-F_x)-\langle F_x,T_x\rangle\le1/r .
$$

The lower inequality holds by feasibility. This is a box-constrained least squares problem in $c$. Define

$$
J(x)=\|F_x\|_F^2+h(T_x-F_x),\qquad
B(x)=\|F_x\|_F+h(T_x-F_x).
$$

Then

$$
\frac{\langle F_x,T_x\rangle}{\max(1,\|F_x\|_F)}
\le q(x)\le B(x)\le\sqrt{J(x)}+J(x),\qquad
J(x)\le q(x)\max(1,\sqrt{J(x)})+1/r. \tag{2}
$$

For the upper bound split $T_x$ into $F_x$ and the remainder and bound each pairing separately. The lower bound scales $F_x$ to a feasible point. In particular for small $q(x)+1/r<1$ we have $J(x)\le q(x)+1/r$.

The point of this optimization is conditional variance estimation. If $x=x_j$ is fixed, $x^\top\Sigma_k x/r$ is the conditional variance of $x^\top x_k/\sqrt r$ for $k\ne j$. Estimate it by

$$
x_k^\top F_x x_k .
$$

On $J(x)\le\eta$, its conditional bias in absolute value and its conditional variance are bounded by

$$
b\eta+\ell_k^2\sqrt\eta,\qquad C(1+\ell_k^2)\eta \tag{3}
$$

respectively. Indeed $\Sigma_k/b\in\mathcal K$, so the trace error is at most $b h(T_x-F_x)$. The shift adds at most $\ell_k^2\|F_x\|_F$. For the centered quadratic part use the independent fourth-moment calculation in [the overlap estimate](overlap.md) on $UF_xU^\top$, whose Frobenius norm equals $\|F_x\|_F$. For the linear part use $\Sigma_k\preceq bI$. The bounds condition only on column $j$.

### Interpretation as a one-observation minimax risk

For **fixed** $x$, given one unshifted $y=U^\top X_k$, the minimax mean squared error for $x^\top\Sigma_k x/r$ is between constant multiples of $q(x)^2$. Constants depend only on $a,b,M$. This estimation problem allows the worst noise to depend on the specified direction. The [unconditional overlap problem](overlap.md) has a different target.

For the upper bound put $q=q(x)>0$ and project $T_x/q$ onto $\mathcal K$, obtaining $A$. The projection identity gives $\|A\|_F^2\le\langle T_x/q,A\rangle\le\max(1,\|A\|_F)$ by feasibility after scaling. Thus $\|A\|_F\le1$ and $h(T_x-qA)\le q$. The quadratic estimate $q\,y^\top A y$ now has bias $O(q)$ and variance $O(q^2)$ by the calculation above. If $q=0$ then $x=0$.

For the lower bound compare Gaussian covariances $dI$ and $dI+\epsilon A_*$ with $d=(a+b)/2$, $A_*$ a maximizing matrix for $q(x)$ and $\epsilon>0$ a sufficiently small fixed constant. Both are attainable. Their target values differ by $\epsilon q$. The second moment calculation in Section 5 with the opposite perturbation sign bounds total variation by $C\epsilon<1/2$. Thresholding at the midpoint gives a maximum mean squared error of at least $\epsilon^2 q^2/16$. This proves the claim. In particular the Gaussian average of these direction-specific minimax risks has order $w^2$, since $\mathbb E q(G)^2=w^2+O(1/r)$ by the pilot calculation below and $w\ge1/\sqrt r$.

## 3. Gaussian directions control the entire null class

We need the uniform bound

$$
\mathbb E q(U^\top X_j)\le C w^{1/3}. \tag{4}
$$

Here is a direct comparison. In this section abbreviate the raw noise column by $X$. Set $H=UAU^\top$ for the feasible matrices in $q$, so $\|H\|_F\le1$ and the function inside the expectation is the supremum of $|X^\top H X|/r$. With $h_i=\|u_i\|^2$, omitting zero rows,

$$
\sum_i H_{ii}^2/h_i\le\sum_i\|Au_i\|^2\le1 .
$$

Thus the expected supremum of the absolute diagonal contribution before division by $r$ is at most $(\sum_i h_i\mathbb E X_i^4)^{1/2}=O(\sqrt r)$.

For $L\ge1$ truncate $X_i$ at magnitude $L$ and recenter, giving independent $Y_i$ of absolute value at most $2L$. The expected squared residual norm of $X-Y$ is $O(r/L^2)$ by the fourth moments and independence. Those of $X$ and $Y$ are $O(r)$. Cauchy–Schwarz bounds the expected change of the supremum after normalization by $C/L$. The diagonal estimate applies to $Y$ as well.

For the off-diagonal part of $Y^\top H Y$, independently assign each index to a set $S$ with probability $1/2$. The off-diagonal sum is four times the conditional average of $Y_S^\top H Y_{S^c}$, with omitted entries set to zero. Move the supremum and absolute value inside that average. For fixed $S$, the two vectors are independent. In each group subtract an independent copy by Jensen's inequality, bounding the expectation from above. Conditional on the magnitudes, the differences have independent fair signs and magnitudes at most $4L$. Replacing each magnitude by $4L$ can only increase the expected supremum by separate convexity and evenness after averaging its sign. Replacing each sign by a standard Gaussian divided by $\mathbb E|Z|$ increases it again by Jensen conditional on signs.

Finally restore the missing coordinates of each independent Gaussian by Jensen. For independent full standard normals $g,g'$ in $\mathbb R^n$, polarization with $(g\pm g')/\sqrt 2$ gives

$$
\mathbb E\sup_H |g^\top H g'|
\le \mathbb E\sup_H |g^\top H g|=r w .
$$

Together these give $C(r^{-1/2}+L^{-1}+L^2 w)$ after normalization. Choose $L=w^{-1/3}$ to prove (4). In particular $J$ is small in probability under every admissible null when (1) holds.

## 4. Sufficiency and the test

Choose a deterministic upper bound $D$ on $w$ tending to zero, for example $w$ itself. We can also use an independent pilot below. Put

$$
\eta=D^{1/6},\qquad K=D^{-1/48},\qquad H=K^{1/3}.
$$

Thus $K\to\infty$, $K\le r^{1/96}$, and $K^2\sqrt\eta\to0$. These powers are conservative.

1. Reject if some $\|x_j\|^2>(b+1)r$ or $J(x_j)>\eta$.
2. Form the [capped comparison](cap.md) using $L=\max(3,H)$ and $\tau=H^{-2}$ in the noise fit. Use the Gaussian likelihood mixture for the optimal compromise. For two columns this just compares the absolute standardized cross product with $z$.
3. For each column $j$ form another comparison. On every edge touching $j$, replace its estimated variance by $x_k^\top F_{x_j} x_k$ for the other endpoint $k$, clipped to $[a^2,b^2]$. Leave the other estimates unchanged. Use the same score and cutoff as in step 2. Reject if **any** of the $m+1$ comparisons rejects.

All comparisons retain the original inner products. There is no assumption of coordinatewise monotonicity of the score.

**Size.** The norm check has vanishing null probability by the fourth moments and the $O(r)$ variance of the squared norm. Equations (2) and (4) and Markov's inequality give vanishing probability for the other check. Under the null $x_j^\top\Sigma_k x_j/r$ concentrates at $\theta_{jk}=\operatorname{tr}(\Sigma_j\Sigma_k)/r$, again by the quadratic variance bound. By (3) and the [tuned cap calculation](adaptation.md), all estimates converge to the same edge variances up to $o_p(1)$. The comparisons thus have jointly the same limiting score on the same Gaussian edges. The maximum has the same limit too. The continuous cutoff gives size $\alpha$.

**Power.** Work along arbitrary moving targets and alternatives, passing to further subsequences as necessary. Order the loading magnitudes decreasingly for analysis. If $|\ell_1|/\sqrt r\to\infty$ the norm check suffices. Otherwise take $|\ell_1|=O(\sqrt r)$. If $|\ell_1\ell_2|/\sqrt r\to\infty$, the observed first cross product divided by $\sqrt r$ diverges in magnitude since its variance stays bounded. Clipping and coercivity suffice. We may therefore take $|\ell_1\ell_2|=O(\sqrt r)$.

* For $|\ell_1|\le\sqrt r/K$, the capped comparison alone gives the result. In detail the shift norms are at most $\sqrt r/H^3$. The [cap argument with this tuning](adaptation.md) gives bias $O(H^{-2})$ and variance $O(H^6/r)$ before clipping. All linear noise terms divided by $\sqrt r$ vanish in mean square. At a positive limiting target the Gaussian comparison gives the benchmark less at most $R_*$. At zero its rejection probability is at least $\alpha$ by the translation property. An infinite limiting target would force a divergent product.
* For $|\ell_1|>\sqrt r/K$, every other magnitude is $O(K)$, so the target must tend to zero. It suffices to recover rejection probability at least $\alpha$. Use step 3 with column 1. Unless the checks already reject with probability tending to one we may assume $\max_i|(\ell_1 Uv)_i|=o(\sqrt r)$. Indeed $u_i u_i^\top$ is feasible in $q$, so passing the check implies $\max_i |(Ux_1)_i|^2/r\le\sqrt\eta+\eta$ by (2). The noise maximum divided by $\sqrt r$ vanishes by a fourth-moment union bound using $\sum h_i^2\le r$.

For the second case the centered cross products in units of $\sqrt r$ converge along subsequences to independent normals with variances the limits of

$$
V_{jk}=\theta_{jk}+\ell_j^2 v^\top\Sigma_k v/r+\ell_k^2 v^\top\Sigma_j v/r .
$$

This is [the conditional proof for large loadings](uniform.md), which only needs $\sum_i(\ell_1 Uv)_i^4=o(r^2)$ for Lyapunov. This follows by the maximum bound and $|\ell_1|=O(\sqrt r)$. Equivalently, on adding a new column the previous columns determine the coefficients of its independent noise entries. Their fourth powers sum to $o_p(r^2)$ before normalization. The conditional covariance concentrates by the quadratic variance calculation, and only the first previous column can have nonvanishing normalized shift energy. The contribution of the new column's own shift against earlier noise vanishes in mean square.

On the first column's guard event the estimates for edges $1j$ differ from $\operatorname{clip}_{[a^2,b^2]} V_{1j}$ by $o_p(1)$. In fact (3) vanishes there and $x_1^\top\Sigma_j x_1/r$ differs from $V_{1j}$ by $o_p(1)$ by quadratic concentration, a linear variance bound $O(\ell_1^2/r^2)$ and $\ell_j^2/r=o(1)$. For all other edges the cap is consistent for $\theta_{jk}=V_{jk}+o(1)$. To make the event argument explicit, replace the step 3 estimates in this one comparison by their deterministic clipped targets whenever **any** check fails. The modified comparison has consistent denominators unconditionally. Its rejection event is contained in the actual rejection event. We never condition the Gaussian limit on passing a check.

Each limiting standardized variance is at least one, since $V_{jk}\ge a^2$. The resulting Gaussian vector is an identity-covariance normal plus an independent shift, possibly with nonzero mean. Averaging the translation inequality yields rejection at least $\alpha$ as required. This argument on nearly worst sequences bounds the limiting upper loss by $R_*$. The [fixed-target prior bound](adaptation.md) gives the reverse inequality.

**Independent pilot.** Draw $G$ once, independently of the data. A usable choice is

$$
D=\min\{1,\sqrt{r+2n}/r,\ \min(\|T_G\|_F,B(G))+r^{-1/4}\}.
$$

The row-count bound is proved in [the examples](frames.md). Also $\operatorname{Var}q(G)=O(1/r)$. To see this, join two independent Gaussian vectors by $g(s)=G\cos s+G'\sin s$ on $[0,\pi/2]$. The function $q$ is locally Lipschitz with almost everywhere gradient bounded by $2\|x\|/r$ from its definition. Integrate along the path and apply Cauchy–Schwarz. At fixed $s$, $g'(s)$ is independent standard normal given $g(s)$, so the expected squared path derivative is at most $4/r$. This bounds the second moment of the endpoint difference by $\pi^2/r$. Thus $D\ge w$ with probability tending to one, and (2) shows $D\to0$ in probability under (1). The deterministic proof applies by independence, or by selecting almost surely converging further subsequences of the pilots with eventual $D\ge w$. For fixed data parameters one can also take a further subsequence where the power case changes with the pilot, since both cases give the required lower bound.

## 5. Necessity for two columns

Suppose along a subsequence $w\ge c_0>0$ and admissible tests have $R_r\to0$. It suffices to exclude this situation because $R_r\ge0$ by taking strengths to infinity. Put $\tau=b-a$, choose a small **fixed** $\epsilon>0$ with $2\epsilon<b-a$ and $\epsilon<b/4$, and set $d=b-\epsilon$. Use the null $Q$ of independent columns $X\sim N(0,bI)$ and $Y\sim N(0,dI)$ in residual coordinates. Write

$$
Z_r=\frac{X^\top Y}{\sqrt{rbd}},\qquad I_r=\mathbf1_{\{|Z_r|>z\}} .
$$

Under $Q$, $Z_r\Rightarrow N(0,1)$.

### The fixed-strength prior forces agreement

Fix a target $\delta>0$ and write $\beta(t)=\beta_{2,t}$. As in [the two-prior argument](imbalance.md), use a common Gaussian mean with coordinate variance $(b\delta+r^{-1/4})/\sqrt r$ and a random relative sign, decreasing both raw noise variances by that variance. Condition on attaining the target, at vanishing total variation cost. Its likelihood ratio is

$$
L_r=f_\nu(Z_r)+o_{L^1(Q)}(1),\qquad
f_\nu(y)=e^{-\nu^2/2}\cosh(\nu y),\qquad \nu=\delta\sqrt{b/d}.
$$

Indeed the Gaussian likelihood expansion gives convergence of the difference in probability. The approximants are uniformly integrable for large $r$ since $\mathbb E_Q e^{s Z_r}=(1-s^2/r)^{-r/2}$ at fixed $s$ for $r>s^2$. The nonnegative likelihoods converge in distribution to a mean-one variable and have mean one, giving uniform integrability as well.

The prior power of $\phi_r$ is at least $\beta(\delta)-o(1)$ and that of $I_r$ tends to $\beta(\nu)$. Subtract $f_\nu(z)$ times the difference in sizes, using $\mathbb E_Q\phi_r\le\alpha+o(1)$. The sign of $I_r-\phi_r$ agrees weakly with that of $f_\nu(Z_r)-f_\nu(z)$, so

$$
\limsup_r\mathbb E_Q |I_r-\phi_r|\,|f_\nu(Z_r)-f_\nu(z)|
\le\beta(\nu)-\beta(\delta)=O(\epsilon).
$$

Outside the band $\big||Z_r|-z\big|\le\sqrt\epsilon$ the second absolute value is at least $c\sqrt\epsilon$ by the strictly positive derivative at $z$, uniformly for small $\epsilon$. The limiting band probability is $O(\sqrt\epsilon)$. Hence

$$
\limsup_r \mathbb E_Q |I_r-\phi_r|\le C\sqrt\epsilon. \tag{5}
$$

### A nearly absent second loading

Draw $G\sim N(0,I_r)$. Select $A_G=A(c(G))$ feasible for $q(G)$ with $\langle A_G,T_G\rangle\ge q(G)-1/r$. One can take the first such coefficient vector in a fixed countable dense subset of the feasible compact set. Use first mean $\sqrt\tau G$ with raw noise variance $a$. Use second mean $G/(r\|G\|)$ with raw variances $d-\epsilon c_i(G)$, all in $[a,b]$. These are mixtures over admissible deterministic parameters. The target $1/(b r^{5/2})$ is met with probability tending to one. Conditioning on success and dropping the tiny second mean in the likelihood calculation cost $o(1)$ in total variation, since $\Sigma_2\succeq aI$. Denote the simplified law by $P_1$.

The first marginal equals its null law. Given $G,X$ the second column has covariance $dI-\epsilon A_G$. Its conditional likelihood ratio against $N(0,dI)$ has second moment

$$
\det(I-(\epsilon/d)^2 A_G^2)^{-1/2}\le\exp(C\epsilon^2)
$$

by Gaussian integration and $\|A_G\|_F\le1$. Extend $Q$ to $(G,X,Y)$ using the same joint law of $(G,X)$ as under $P_1$, independent of $Y$. Conditional expectation down to the data and Jensen give $\|dP_1/dQ-1\|_2\le C\epsilon$.

Given $G,X$, the statistic $Z_r$ is centered normal of variance

$$
\frac{\|X\|^2}{rb}-\frac{\epsilon X^\top A_G X}{rbd}
=1-\frac{\epsilon\tau}{bd}q(G)+o_p(1).
$$

To verify the last equality expand $X=\sqrt\tau G+\sqrt a N$ with independent standard normal $N$. The noise quadratic has conditional mean bounded in magnitude by $\sqrt r$ and variance at most two before constant factors. The mixed term divided by $r$ has second moment $O(1/r)$. The first norm concentrates under the unchanged marginal.

On $q(G)\le2$ the displayed deterministic-in-$G$ approximation lies in $[1/3,1]$. The function $v\mapsto2\Phi(-z/\sqrt v)$ has derivative bounded below by a positive constant there. The complement costs $o(1)$ even in the expectation of $q(G)$ by $q(G)\le\|G\|^2/r$. Boundedness and continuity of the tail probability then give

$$
\limsup_r \mathbb E_{P_1} I_r\le \alpha-c_1\epsilon c_0
$$

for $c_1>0$ independent of sufficiently small $\epsilon$. Finally

$$
\mathbb E_{P_1}(\phi_r-I_r)
\le \mathbb E_Q(\phi_r-I_r)
+C\epsilon\sqrt{\mathbb E_Q|\phi_r-I_r|}.
$$

By (5) the limiting upper power is at most $\alpha-c_1\epsilon c_0+C'\epsilon^{5/4}<\alpha$ on choosing a sufficiently small fixed $\epsilon$. The vanishing target has benchmark tending to $\alpha$, a contradiction. This proves necessity. $\square$

## 6. Use and comparison

For two raw independent columns, a [subsequent rule](screening.md) improves the skew-noise example below in fresh trials and gives an explicit asymptotic order of absolute size error. Other projections are outside that result.

[design.py](design.py) implements the projection, a single independent Gaussian pilot and the comparisons. Supply residuals in the original row coordinates. For two columns any one positive mixture strength gives the same ordering.

```python
import numpy as np
from design import UniformFactorTest

rng = np.random.default_rng(20261230)
U = np.linalg.qr(rng.normal(size=(90, 60)))[0]
Y = U @ rng.normal(size=(60, 2))
test = UniformFactorTest(U, rng=rng)
print(test.pvalue(Y, mixture=[(1, 2, 1)], rng=rng, draws=1999))
```

The code uses dense linear algebra and a numerical projection gap check. It returns zero on immediate rejection and otherwise uses a plus-one Gaussian Monte Carlo tail. Use a growing draw count for the asymptotic result. Exact comparisons underlie the theorem. Floating-point tolerances and the slow asymptotic tuning can affect finite samples. A pilot value alone does not establish (1). The test has **no size guarantee here for sequences failing (1)**.

**Finite-sample warning.** Even for the identity design the theoretical tuning can be poor. In [20,000 null simulations per cell](simulate_design.py), using two columns, $a=0.5,b=1.5$ and the exact 5% Gaussian cutoff, the following counts rejected. The skew noise is an exponential of mean one minus one.

| Rank | Noise | Immediate checks alone | Capped comparison alone | Whole rule |
| ---: | --- | ---: | ---: | ---: |
| 64 | Gaussian | 0 | 934 | 934 |
| 64 | Centered exponential | 724 | 1,240 | 1,857 |
| 1,024 | Gaussian | 0 | 1,016 | 1,016 |
| 1,024 | Centered exponential | 0 | 1,378 | 1,378 |

For these ranks the pilot formula gives $D=\sqrt{3/r}$ and $L=3$. The identity projection onto the covariance set clips diagonal entries of $T_x$ at one. If any entry reaches one the check already rejects. Otherwise $J(x)=\sum x_i^4/r^2$ and both conditional estimates before clipping are the untruncated average of squared products, at least the capped estimate. Thus the simulation can use the checks and the capped comparison alone. The skew example reaches **9.285%** at rank 64 and **6.89%** at rank 1,024. The cap still truncates the upper tail at these ranks. This implementation illustrates the theorem and needs better finite-sample calibration for practical use.

[Rubtsov, 25 December 2026](https://doi.org/10.5281/zenodo.25630135) characterizes when uniformly valid confidence intervals for a specified regression contrast can attain the known-covariance asymptotic length. His criterion uses quadratic residual estimates and a Frobenius constraint on projected covariance changes. His Gaussian design theorem has the same critical dimension. These ideas and this scale thus have a particularly close precedent. Here the sensitive direction is an observed residual column inside the residual space, the perturbations come from a bounded variance interval and the objective is simultaneous attainment of factor detection powers. Necessity compares two priors under a common null. Sufficiency uses the Gaussian average in (1), a fourth-moment comparison and a union of asymptotically agreeing tests.

See also [Dobriban et al.](https://arxiv.org/abs/1807.00347) on the Hadamard estimator, [Chen](https://arxiv.org/abs/2610.41722) on covariance identification, [Juditsky and Nemirovski](https://arxiv.org/abs/1612.01508) on convex optimization for indirect estimation and [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) on sign-flip PCA. The present rule tests for a shared factor. It does not choose all principal components. The theorem is a hand proof. Priority and sharp positive loss when (1) fails are unresolved.
