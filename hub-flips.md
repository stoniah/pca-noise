# Exact sign-flip calibration without losing the Gaussian detection boundary

**Research draft · 30 December 2026**

[Model and detection windows](hub.md) · [Scan](hub-test.md) · [Identification](hub-id.md) · [Code](hub.py) · [Experiment](simulate_hub_flips.py)

The [adaptive scan](hub-test.md) searches for a factor concentrated on one unknown coordinate. Its original calibration uses independent Gaussian matrices. For the very same statistic, resampling only the signs of the observed data gives finite-sample validity under a broader null and retains the sharp power results in the Gaussian factor model. This also answers the [identification question](hub-id.md) when a procedure must usually abstain under the null.

## 1. Decisions and guarantees

Use $n$ rows, $p$ columns, $q=p-1$, $L=\log p$ and $B=\sqrt{2L}$. Use uncentered sample correlations without any data-dependent preprocessing. Assume nonzero columns. Compute the maximum $W$ of the five scores specified in [Section 1 of the scan proof](hub-test.md). Independently flip every entry by a fair sign, recompute $W^*$, and reject when
$$
p_{\rm flip}=\Pr(W^*\ge W\mid X)\le\alpha.
$$
With $b$ independent references use $(1+\#\{W^*\ge W\})/(b+1)$ instead. For identification return no answer unless rejecting. On rejection use the [ordered selector](hub-id-scan.md) with its own randomization.

**Theorem.** Under any null invariant under all entrywise sign changes, the probability of rejection conditional on all magnitudes is at most $\alpha$, at every sample size and every draw count. The same holds for the probability of making any identification. Magnitudes need not be independent.

Under the [Gaussian alternative](hub.md) with $p/n\to\gamma\in(0,\infty)$, fixed $\theta>0$ and $\delta\to0$, this rule has the same limiting minimax detection power as in [the detection theorem](hub.md) and [the slowly growing window](hub-window.md) for all their stated regimes. With abstention counted as failure under the alternative, it also attains all the [identification limits](hub-id.md), including the two-leaf exception. These assertions hold for exhaustive calibration or any $b\to\infty$ at fixed $0<\alpha<1$. The upper bounds allow all procedures satisfying even the smaller Gaussian null constraint for detection and impose no null constraint at all for identification.

The calibration proof under the null is exact. Given magnitudes, the signs on the support are uniform. The observed and randomized statistics are therefore conditionally iid. The weak tail and the plus-one rank both give valid tests including at atoms.

## 2. Why the signs suffice near the boundary

Write $R$ as in [the model](hub.md), $M=\max_j R|u_j|$, so $R^2\asymp n\delta$ when $\delta>0$. First suppose
$$
R^2=O(\sqrt{pL}),\qquad M=O(\sqrt L).
\tag{1}
$$
Under independent Gaussian noise the columns have independent spherical directions, and the scan ignores their lengths. By [the conditional CDF theorem](orbits.md) its sign reference CDF differs from the deterministic Gaussian reference CDF by $O_{\mathbb P}(n^{-1/2})$ uniformly in threshold. This implies convergence in probability to the same continuous Gumbel CDF by [the null calculation](hub-test.md).

After standardization the Gaussian factor has $a_j=\theta v_j^2/(1+\theta v_j^2)$ in [the folded model](folded.md), with the largest loading at the hub $i$ for all large $n$. The magnitude entropy bound there gives
$$
\mathrm{KL}(P\|Q)\le C n\delta^2\sum_{j\ne i}u_j^4
\le C'\delta M^2=o(1)
$$
by (1). Thus the *random reference CDF*, a function of magnitudes, has the same convergence under the alternative by Pinsker's inequality. No independence of the reference quantile and the observed statistic is required. With growing draw count the empirical reference CDF differs by $o_{\mathbb P}(1)$ by conditional concentration. In particular any observed score above the limiting critical value by a fixed positive margin results in rejection except with probability $o(1)$.

The detection proofs use true-row scores above arbitrary fixed cutoffs and a peripheral pair maximum for the level-$\alpha$ baseline. They apply with this margin and then with the margin decreasing to zero. This proves the claimed detection lower bounds in (1).

## 3. Stronger signals

Magnitude contiguity can fail far above a detection boundary. To control this case we use the same entropy bound at a different scale. Under the independent Gaussian null there is an absolute $c_0>0$ such that for any $x/L\to\infty$,
$$
\Pr_0(W>x)\le \exp(-c_0 x)
\tag{2}
$$
eventually. Here are details using the [null bounds for the scan](hub-test.md).

* The pair term uses a squared threshold $4L-\log L-\log(8\pi)+2x$ and a spherical Gaussian tail bound. The quadratic term uses the chi-square exponential bound directly.
* For the $j$ largest entries in any row, increasing the norm threshold from $b_j$ to $b_j+x/B$ adds at least $2x$ to its square. The same union bound with tilt $(1-1/L)/2$ gives (2) after summing the factors $(jL)^{-2}$.
* For the counts replace the Bernstein parameter $L+4\log L$ by $(1+x/L)(L+4\log L)$. The resulting count cutoff is no larger than the one required for score $x$. Sum over the rows and grid.
* The normalized transformed sums have total variance bounded by two and centered summands bounded by $p^{-1/4+o(1)}$ using clipping. At threshold $z=B+L^{-1/4}+x/B$, Bernstein's exponent is at least a constant times $\min(z^2,z p^{1/4-o(1)})$. Both dominate a constant times $x$ and the union cost is $O(L)$ in the exponent.

Outside (1) pass to a subsequence with $D_*=\max(M^2,R^4/p)$ satisfying $D_*/L\to\infty$. The observed $W$ exceeds $D_*/10$ with probability tending to one. Indeed when $M^2$ is the maximum the strongest true pair has absolute scaled correlation $M(1+o_{\mathbb P}(1))$. Otherwise the true row sum of squares is $q+R^2(1+o_{\mathbb P}(1))$ by [the quadratic expansion](dpa-local.md), and $R^2=o(p)$, so the quadratic score is at least $(1+o_{\mathbb P}(1))R^4/(4p)-O(L)$.

The law of a single flipped matrix has entropy relative to the independent comparison bounded by $C\delta M^2=o(D_*)$ as before, since attaching fresh signs preserves the divergence. For $E=\{W^*>D_*/10\}$ use binary data processing,
$$
P(E)\log(1/Q(E))\le\mathrm{KL}(P\|Q)+\log 2 .
$$
Equation (2) gives $P(E)=o(1)$. By Markov's inequality the conditional tail and the empirical fraction above that threshold tend to zero in probability. Hence rejection tends to certainty. Subsequences cover all possibilities.

## 4. Identification with abstention

For clarity, we check the intersection of the previous success events with rejection. Merely knowing the two marginal success probabilities would not suffice. By Section 3 it remains to consider (1).

* Any large-pair branch of the [selector](hub-id-scan.md) uses an absolute scaled pair exceeding $3B$, forcing the pair score to diverge.
* In the many-loading window the proof uses a true-row transformed sum exceeding $B+L^{-1/4}$, with probability at least $\Phi(c)$ in the limit. It can require the larger threshold $B+L^{-1/4}+L^{-1/4}$ at no limiting cost by the same centered CLT. This forces the scan to diverge. In the growing sparse case with $\beta<1$ strictly above the boundary the successful count has a polynomial margin, again giving divergence.
* For fixed $k$, the [success events](hub-id-small.md) in the excess ranking have $E_i>B^2+3\sqrt B$ up to vanishing probability, even in the ambiguous cases where the first answer is randomized. The growing-support excess arguments also give at least this margin on the events furnishing their lower bounds. If $j$ hub edges contribute, the sum of their squares exceeds $j(B^2+2\log L)+B^2+3\sqrt B$. This exceeds $b_j^2$ by at least $2\sqrt B$ for all bounded $j$ eventually. For all sufficiently large $j$ the additional margin is at least a constant times $j\log L$, by the formula for $b_j$. Thus $B(U_{ij}-b_j)$ diverges uniformly on these events.

Earlier ordinary branches choose the center correctly except on events of vanishing probability in the regime (1), as shown in [the peripheral-row proof](hub-id-scan.md). The uniform random large-pair switch can still use the deterministic-median replacement there, independent of all the required ordinary-rule events. Thus the same lower bounds hold jointly with rejection. Zero lower bounds are automatic.

## 5. Direct comparison

[simulate_hub_flips.py](simulate_hub_flips.py) used 500 independent matrices per row at $n=80,p=40$, nominal 5% and 39 independent references of each type per matrix. The Gaussian factor rows used $\theta=5$ with equal magnitudes on the listed other coordinates and $R$ at the asymptotic centers. The row-profile null multiplies the first quarter of Gaussian rows by three in every column. It has independent symmetric entries but fails the common spherical direction assumption.

| Data | $R$ | Sign rejections | Gaussian rejections | Both |
| --- | ---: | ---: | ---: | ---: |
| Independent Gaussian | 0 | 25 | 26 | 13 |
| Row-profile null | 0 | 22 | 500 | 22 |
| One leaf | 3.8413 | 157 | 154 | 127 |
| Two leaves | 4.7046 | 158 | 170 | 142 |
| All 39 leaves | 4.8607 | 95 | 94 | 68 |

The profile example shows why the choice of reference matters. The Gaussian calibration drew iid entries and ignored the row profile. These finite-draw power comparisons on individual examples do not measure asymptotic minimax power or establish an ordering between the tests. The statistic searches correlations, so the numbers do not describe the original largest-singular-value rule of [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985).

```python
import numpy as np
from hub import signflip_pvalue

rng = np.random.default_rng(108)
x = rng.standard_normal((96, 48))
print(signflip_pvalue(x, rng=rng, draws=199))
```
