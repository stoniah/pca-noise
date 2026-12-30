# Matching the cost of calibration for two raw columns

**Research draft · 30 December 2026**

[Lower bound](screening.md) · [Smoothing estimate](smoothing.md) · [Shifted variance estimation](shifted.md) · [Code](tradeoff.py) · [Experiment](simulate_tradeoff.py)

How much local detection power do we lose by requiring a test to stay close to its nominal level at every admissible noise law? For heterogeneous variances we match the [previous lower bound](screening.md) over a range of shrinking errors. If each column has constant variance, an absolute calibration rate ruled out in the heterogeneous problem becomes possible.

The tests use a Gaussian-smoothed inner product. The main idea is to put a **second upper limit** on the estimated variance. Under the null the two estimates differ little in expectation. With signal concentrated on a few rows the ordinary estimate can absorb substantial signal energy. The second limit controls this loss. The proof also handles a very large loading in only one column.

## 1. Statement

Use the [two-column identity design](screening.md). Divide both columns by $\sqrt b$ so the upper variance bound is one. In this note $a$ and $M$ denote the **rescaled** lower variance bound and upper fourth-moment bound. Thus $0<a<1$, $M\ge3$. The data are $X=\mu+\xi,Y=\nu+\eta$ with all noise entries independent and centered. Their variances are $v_i,w_i\in[a,1]$ in row $i$. The null has zero means. For target $\delta>0$, $\mu=\ell_1 u,\nu=\ell_2 u$ with $\|u\|=1$ and both $|\ell_j|\ge\sqrt{\delta}\,n^{1/4}$. Set $z=\Phi^{-1}(1-\alpha/2)$ and $\beta(t)=\Pr(|Z+t|>z)$ for standard normal $Z$. Use the same errors as in the lower bound,

$$
e_n=\sup_{\rm null}|\Pr(\text{reject})-\alpha|,\qquad
R_n=\sup_{\delta>0}\left\{\beta(\delta)-\inf_{\rm alt(\delta)}\Pr(\text{reject})\right\}.
$$

All results are for a fixed $0<\alpha<1$. Constants can depend on $\alpha,a,M$.

**Theorem.**

1. With arbitrary variance profiles, for every $1\le d\le n^{1/3}$ the test below has $e_n\le C d/n$ and $R_n\le C/d$. Conversely, for any fixed $C_1>0$, every test with $e_n\le C_1d/n$ has $R_n\ge c(C_1)/d$ for sufficiently large $n$. In particular the rates $n^{-2/3}$ in absolute size error and $n^{-1/3}$ in power loss can be achieved together. The power rate is sharp at that size budget.
2. Suppose $v_i=v$ and $w_i=w$ for all rows, with $v,w$ unknown. Use this restriction in both suprema. A different variance estimate gives $e_n=O(1/n)$ and $R_n=O(n^{-1/2})$. The entry laws can still vary across rows. The [fixed-target benchmark](power.md) remains sharp because its least favorable Gaussian noise profiles are constant within columns. The joint rates in this restricted class are upper bounds.

For the converse use $ne_n(R_n+e_n+1/n)\ge c$ in the small-error regime from [the calibration bound](screening.md). Uniformly over the stated range $d(e_n+1/n)=o(1)$. If $R_n$ is bounded below by the fixed small-error cutoff the assertion is already true. Otherwise the bound gives the claim. The upper rate allows a constant multiplying $d/n$. For an exact prescribed size budget one may reduce $d$ by a constant factor whenever the reduced value is at least one.

Part 2 demonstrates the role of the unrestricted variance profiles in the earlier impossibility theorem. We make **no** claim that raw independent rows can be replaced by regression residuals here.

## 2. Two rules

Let $W_i=X_iY_i$, $\overline{f}=n^{-1}\sum_i f_i$, $S=\sum W_i/\sqrt n$, $\sigma=\tfrac14\log(n+1)$, and $G$ independent standard normal. Set $A=\overline{X^2}$, $B=\overline{Y^2}$ and $\widehat F=(\overline{X^4}+\overline{Y^4})/n$.

* For arbitrary profiles put $L=2\sqrt n/d$ and use
  $$
  H=\min\left\{\overline{W^2},\
       \overline{\min(W^2,L^2)}+M^2/(4L^2)+1/d\right\}.
  $$
* For constant variances use $H=AB$. In proofs for this rule set $d=\sqrt n$.

Reject if any of the following three conditions holds.

1. $|S+\sigma G/\sqrt n|>z\sqrt{H+\sigma^2/n}$.
2. $\max(A,B)>4$.
3. An independent uniform draw on $[0,1]$ is below $\min\{1,K(\widehat F-2M/\sqrt n)_+\}$.

Here $K$ is a sufficiently large **fixed** constant. Section 5 supplies an explicit conservative value. The last condition protects the power near zero when concentrated noise times a large mean makes the inner product nonnormal. It has null probability $O(1/n)$, since $\mathbb E\widehat F\le2M/n$. The energy check in step 2 has the same order by Chebyshev.

## 3. Null errors

We use the linearization and Fourier estimates of [the smoothing proof](smoothing.md), Sections 2–3. The Gaussian term is in the same units as in that proof after dividing by $\sqrt n$. The choice of $\sigma$ eventually exceeds the required multiple of $\sqrt{\log n}$ for any fixed moment bounds.

**Arbitrary profiles.** With $H=\overline{W^2}$ alone, step 1 has error $O(1/n)$ by the linearized observation calculation in that proof. Let $J_i=(W_i^2-L^2)_+$. Under the null $\mathbb E J_i\le M^2/(4L^2)$ by $(u-L^2)_+\le u^2/(4L^2)$, and $\operatorname{Var}J_i\le M^2$. The drop in $H$ is bounded by the sum over two disjoint halves $I$ of

$$
\left(\frac1n\sum_{i\in I}(J_i-\mathbb E J_i)-\frac1{2d}\right)_+ .
$$

Each has expectation at most $C d/n$ by $(x-s)_+\le x^2/(4s)$ for $s>0$. Outside events of probability $O(d/n)$, the unmodified estimate is at least $a^2/2$ and the drop is at most $a^2/4$. The square root is Lipschitz on the remaining range. Hence the cutoff change is bounded by the sum of two half-dependent radii with expectations $O(d/n)$. Include also the two Taylor remainder radii from linearizing the original square root, of expected order $1/n$ in normalized units. A change of decision requires a linearized sum to be within twice one of these radii of its deterministic boundary. Conditional on the corresponding half, the other half plus Gaussian has bounded density in normalized units by Section 3 of the smoothing proof. Integrating gives $O(d/n)$. This step accounts for using the same rows to fit and test.

**Constant variances.** Expand $AB$ at $v,w$. The leading centered sum is the average of $T_i=w(\xi_i^2-v)+v(\eta_i^2-w)$. The product remainder and the subsequent square-root remainder are bounded by $C[(A-v)^2+(B-w)^2]$ when both deviations are small. Their complement costs $O(1/n)$ by Chebyshev and the squared deviations split into two half-dependent radii of expected order $1/n$.

For clarity, the linearized observation proof still applies after replacing $W_i^2-\mathbb E W_i^2$ there by $T_i$. It needs $\mathbb E T_i=0$, $\mathbb E T_i^2\le C$, $\mathbb E|W_i|^4\le C$ and positive variance of $W_i$. In the small-frequency expansion Cauchy–Schwarz bounds $\mathbb E|W_i|^2|T_i|$ and $\mathbb E|W_i T_i|$. At larger frequencies the norm of the change of the sines from inserting the quadratic correction is bounded by $C|t|$ since the coefficient is $O(n^{-1/2})$ and $\sum \mathbb E T_i^2=O(n)$. This gives both the bounded half-sample densities and the two-sided cancellation with $O(1/n)$ error. Here $\mathbb E W_i^2=vw$, the required expansion point. This proves part 2's null rate.

## 4. A power comparison with a deterministic threshold

Write

$$
x=\frac{|\ell_1\ell_2|}{\sqrt n},\qquad D=\frac{\ell_1^2+\ell_2^2}{n},
\qquad F=\frac1{n^2}\sum_i(\mu_i^4+\nu_i^4)\le D^2 .
$$

Then $x\ge\delta$ and $D\le2x^2/(\delta\sqrt n)$. If $D>16$ one column has mean norm squared above $8n$. Its energy has variance $O((1+\ell_j^2/n)/n)$ and expectation at least $\ell_j^2/n$, so step 2 gives power $1-O(1/n)$ uniformly. Assume henceforth $D\le16$. By changing the sign of a column we can take the mean of $S$ to be $x$.

Let $Z_i=W_i-\mu_i\nu_i$ and put

$$
V=\frac1n\sum_i\mathbb E Z_i^2
=\overline{vw}+\overline{\mu^2 w}+\overline{\nu^2 v},
\qquad V_0=V+\sigma^2/n\in[a^2,18]
$$

for large $n$, with $V\le1+D$. Define $U=n^{-1/2}(\sum Z_i+\sigma G)$ so step 1 uses $|x+U|$.

**Claim.** Its rejection probability is at least

$$
\Pr\left\{|x+U|>z\sqrt{V_0}+C(1+x)/d\right\}-C/d . \tag{5}
$$

For the unrestricted rule put $g(t)=\min(t^2,L^2)$. Then

$$
\mathbb E\overline{g(W)}
\le V+2L x/\sqrt n,\qquad
\sum_i\operatorname{Var}g(W_i)\le4L^2 nV.
$$

These follow by Lipschitz continuity, $\sum|\mu_i\nu_i|=x\sqrt n$ and comparison with $g(\mu_i\nu_i)$ in each variance. The deterministic allowance is $M^2/(4L^2)+1/d\le C/d$ by $d^3\le n$. The positive deviation of the capped average from its expectation is bounded by the sum of two absolute deviations on separate halves, each divided by $n$ and of expectation $O(1/d)$. Apply $\sqrt{V_0+t}\le\sqrt{V_0}+t/(2\sqrt{V_0})$ for $t\ge0$.

For the constant-variance rule $\mathbb E A\,\mathbb E B=V+x^2/n$. The difference in the square-root thresholds from this deterministic extra term is at most $zx/\sqrt n$. Both energies have bounded means and variances $O(1/n)$. Outside an event of probability $O(1/n)$ the product fluctuations cost at most a constant times the sum of the two absolute deviations, which split into half-dependent radii of expectation $O(n^{-1/2})$.

In both arguments choose the partition so that each half contains at least $n/4$ indices with $\mu_i^2+\nu_i^2\le64$. This is possible for large $n$ since $D\le16$. Conditional on either half, the sum on these bounded-mean indices of the other half has interval probabilities bounded by $C(h+n^{-1/2})$ for width $h$ in normalized units, by Berry–Esseen with bounded third moments and variance bounded below. Adding independent summands preserves the bound. Applying it to the two random radii proves (5).

For $x\ge d^{1/4}$, the threshold in (5) is less than $x/2$ once $d$ is sufficiently large, and $\mathbb E U^4\le C$ by independence and the fourth moments. Thus the loss is at most $C/d$ by Markov. For bounded $d$ an increased constant suffices in the theorem. It remains to treat $0\le x\le d^{1/4}$ at large $d$.

## 5. The effect of one very large loading

The issue is that $U$ need not be approximately normal when one loading is of order $\sqrt n$. We use an expansion with an explicit fourth-moment remainder. Write $H_t(y)=\Pr(|y+\sqrt{V_0} Z|>t)$ with $Z$ standard normal. Define a core $I=\{i:\mu_i^2+\nu_i^2\le64\}$, and for $i\notin I$ put $B_i=Z_i/\sqrt n$. Use

$$
Q=\sum_{i\notin I}\mathbb E B_i^4\le C_M(1/n+F),\quad C_M=27(M^2+M),
\qquad \kappa=\sum_{i\notin I}\mathbb E B_i^3 .
$$

The first bound follows from $Z_i=\xi_i\eta_i+\mu_i\eta_i+\nu_i\xi_i$. Also $\sum_{i\notin I}\mathbb E|B_i|^3\le\sqrt{18Q}$. For $D_j=\sqrt{j!}(\sqrt2/a)^j$, uniformly in $y,t\ge0$,

$$
\left|\Pr(|y+U|>t)-H_t(y)-\frac{\kappa}{6}H_t'''(y)\right|
\le C/\sqrt n+(D_4/6+18D_6/4)Q. \tag{6}
$$

**Proof.** Replace the core by a Gaussian of matching variance using Berry–Esseen at interval endpoints, costing $O(n^{-1/2})$. Its normalized variance is at least $a^2/2$. After convolution with that Gaussian, derivatives of order $j$ of the tail function are bounded by $D_j$ by differentiating the density, using the $j!$ squared norm of the probabilists' Hermite polynomial and Cauchy–Schwarz. The bound persists under any further independent convolution.

Replace the remaining variables one by one by independent Gaussians of their respective variances $s_i^2$. At each replacement the constant, linear and quadratic terms cancel in expectation. The fourth remainder sums to at most $D_4 Q/6$, since $3s_i^4\le3\mathbb E B_i^4$. The cubic coefficient multiplies the third derivative with that row omitted and the remaining rows partly replaced. Changing this derivative to $H_t'''$ costs, per coefficient before multiplication, at most

$$
D_6\left(\frac12\sum_{j\notin I}\mathbb E|B_j|^3+\frac12 s_i^2\right).
$$

For the other rows expand the third derivative through order two. Gaussian absolute third moments are at most twice the corresponding absolute third moments by the variance inequality. For the omitted row insert a centered Gaussian, using the second derivative bound $D_5\le D_6$. Multiply by $\mathbb E|B_i|^3/6$, sum and use $\max s_i^2\le\sqrt Q$ and the preceding third-moment bound. This gives at most $18D_6 Q/4$, proving (6).

**Power near zero strength.** We need power at least the level plus some fixed positive multiple of $\min(x^2,1)$, up to $O(1/d)$. With $\varphi$ the standard normal density set

$$
c=\min\left\{\frac{1-\alpha}4,\frac{z\varphi(z)e^{-1/2}}{18}\right\}.
$$

Then $H_{z\sqrt{V_0}}(x)=\beta(x/\sqrt{V_0})\ge\alpha+c\min(x^2,1)$ by integrating $\beta'(u)\ge2z\varphi(z)u e^{-1/2}$ up to $u\le1$ and using monotonicity. Increasing the threshold by $C(1+x)/d$ costs at most $C'/d$ uniformly over $x\le d^{1/4}$. The density at the endpoints decays exponentially in $x^2$ for large $x$ and $V_0\in[a^2,18]$. By evenness and the derivative bounds, $|H_t'''(x)|\le D_4\min(x,1)$. Young's inequality in (6) bounds the power of the main comparison by

$$
P_0\ge \alpha+\tfrac c2\min(x^2,1)-C_0 F-C'/d,\qquad
C_0=C_M\left(D_4/6+18D_6/4+18 D_4^2/(72 c)\right).
$$

Take $K=32(1+C_0)/(1-\alpha)$ in step 3. Pointwise $\widehat F\ge F/8-N$, with $N=n^{-2}\sum_i(\xi_i^4+\eta_i^4)$ of expectation at most $2M/n$. The extra rejection probability conditional on the data is therefore at least $\min(1,K F/8)-K(N+2M/\sqrt n)$. The full rule has power at least

$$
P_0+(1-P_0)\min(1,K F/8)-O(1/d)
\ge\alpha+\tfrac c2\min(x^2,1)-O(1/d). \tag{7}
$$

Indeed if $P_0$ already reaches the displayed target no increase is required. Otherwise $1-P_0\ge(1-\alpha)/2$, so an unsaturated increase covers $C_0 F$, and saturation yields one before the remainder. The explicit $K$ is very large. It gives a proof of existence with no optimization of finite-sample behavior.

**Reaching the benchmark.** If $\beta(\delta)\le\alpha+(c/2)\min(x^2,1)$, use (7). Otherwise $\delta\ge c_1\min(x,1)$ for some fixed $c_1>0$ since $\beta(\delta)-\alpha\le C\delta^2$. Consequently

$$
D\le C(x+x^2)/\sqrt n,\quad F\le D^2\le C/d
$$

using $x\le d^{1/4}$ and $d\le\sqrt n$. In (6) the cubic term is now $O(1/d)$ as well. To see the sharper bound, $\sum_i\mathbb E|Z_i|^3/n^{3/2}\le C(n^{-1/2}+D^{3/2})$ by expansion and the monotonicity of vector norms. For the bounded thresholds in (5) the Gaussian third derivative decays exponentially for large $x$. This absorbs every polynomial in $x$ in the preceding bound.

Finally $V_0\le1+C(1+x+x^2)/\sqrt n$, using $\sigma^2/n=O(n^{-1/2})$. Therefore $\beta(x/\sqrt{V_0})\ge\beta(x)-O(n^{-1/2})$ by the same Gaussian derivative decay when $1\le V_0\le18$ and monotonicity when $V_0<1$. Use (5), (6) and $x\ge\delta$ to reach $\beta(\delta)-O(1/d)$. This completes both upper bounds. $\square$

## 6. Implementation, limitations and comparisons

[tradeoff.py](tradeoff.py) takes $a,b,M$ in original units and rescales internally. Its default budget is $n^{1/3}$. Select the constant-variance option only if both columns satisfy the restriction. Use an independent random generator for fresh test draws.

```python
import numpy as np
from tradeoff import adaptive_overlap, decision

rng = np.random.default_rng(763)
x, y = rng.exponential(size=(2, 1024)) - 1
print(adaptive_overlap(x, y, fourth=9))
print(decision(x, y, rng=rng, fourth=9))
```

[simulate_tradeoff.py](simulate_tradeoff.py) uses 16,000 fresh trials per scenario, 5% nominal level, variance bounds $0.5,1.5$ and fourth-moment bound 9 before normalization. The table gives rejection counts. For both signal scenarios, noise is standard Gaussian and the two means are identical of norm $n^{1/4}$. The unequal-variance null alternates Gaussian variances 0.5 and 1.5 in both columns.

| Data | Rows | General rule | Constant-variance rule |
| --- | ---: | ---: | ---: |
| Standard Gaussian | 64 | 758 | 795 |
| Standard Gaussian | 4,096 | 791 | 798 |
| Centered exponential | 64 | 828 | 821 |
| Centered exponential | 4,096 | 818 | 803 |
| Unequal variances | 4,096 | 823 | 1,295 (assumption violated) |
| One-row signal | 64 | 798 | 2,177 |
| One-row signal | 4,096 | 1,784 | 2,678 |
| Uniformly spread signal | 4,096 | 2,701 | 2,693 |

**Finite-sample limitation.** On the one-row example at 4,096 rows, power was 11.15% for the general rule versus 16.74% under the correct constant-variance assumption. The general estimate still averaged 1.316 for true noise overlap one. The separate [adaptive estimator](shifted.md) averaged 1.281 there. It has a different risk guarantee and was not used for either cutoff. The constant-variance rule falsely rejected 8.09% of the time on the unequal-variance null. Its variance estimate converges to one there when the correct limit is 1.25. Null calibration and power rates are asymptotic. No finite-sample ordering is implied.

[DiCiccio and Romano](https://doi.org/10.1080/01621459.2016.1202117) study robust permutation inference for correlation and regression. [Preinerstorfer and Pötscher](https://arxiv.org/abs/1304.1383) study size and power of robust tests under structured covariance uncertainty. The present comparison concerns a deterministic shared mean and minimax absolute calibration over independent triangular arrays. The [session record](research/log/2026-12-30.md) discusses additional sources. The proofs are by hand. Priority, improved tuning, and the sharp heterogeneous frontier for $n^{1/3}\ll d\le\sqrt n$ remain open.
