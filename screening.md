# How accurately can a powerful factor test be calibrated?

**Research draft · 30 December 2026**

[Sign-flip smoothing](smoothing.md) · [Power benchmark](power.md) · [General projections](design.md) · [Implementation](smooth.py) · [Simulation](simulate_smooth.py)

For two raw columns, adding a small independent Gaussian to each sign-flip sum can bring the worst absolute size error down to $O(1/n)$. Can we keep that rate while detecting a factor even when one row carries it all?

**No, for any test in the fourth-moment model below.** A nearly matching rate is possible. Check the largest entries and products before using the smoothed p-value. The cost in absolute size error can be any arbitrarily slowly diverging multiple of $1/n$. The check preserves the entire asymptotic power envelope uniformly over loading thresholds.

## 1. Statement

Use the [factor model](power.md) with two columns, identity projection, $0<a<b$, $M\ge3b^2$ and $0<\alpha<1$. Under the null the $2n$ entries are independent, centered, have variances in $[a,b]$ and fourth moments at most $M$. Under an alternative at strength $\delta>0$ the two columns have deterministic means $\mu=\ell_1 u,\nu=\ell_2 u$, where $\|u\|=1$ and both $|\ell_j|\ge\sqrt{b\delta}\,n^{1/4}$. The noise around those means belongs to the same class. No upper bound or spread condition is imposed on the means.

For a possibly randomized test $\phi$, set

$$
e_n=\sup_{\rm null}|\mathbb E\phi-\alpha|,\qquad
R_n=\sup_{\delta>0}\{\beta(\delta)-p_n(\phi,\delta)\},
$$

where $p_n$ is worst-case power over alternatives at that strength. The fixed-target benchmark is $\beta(\delta)=\Pr(|Z+\delta|>z)$ with $Z$ standard normal and $z=\Phi^{-1}(1-\alpha/2)$. In particular $R_n\ge0$ by sending $\delta$ to infinity. The absolute error criterion requires closeness to nominal size at **every** null. The distinction from an upper bound on false positives is essential.

**Lower bound.** There is $c_0>0$ depending only on the fixed model constants and level such that whenever $R_n,e_n$ are sufficiently small and $n$ sufficiently large,

$$
\boxed{n e_n(R_n+e_n+1/n)\ge c_0.} \tag{1}
$$

In fact $ne_n$ must diverge even if one requires only $e_n\to0$ and $\liminf_n p_n(\phi_n,\delta)\ge\beta(\delta)$ for each **fixed** $\delta>0$.

**Upper bound.** For any prescribed $h_n\to\infty$ there are tests with $R_n\to0$ and $e_n=O(h_n/n)$. Take $1\le h_n\le\sqrt n$ by clipping. Reject immediately if any row satisfies

$$
\max\left(\frac{|X_i|}{\sqrt b},\frac{|Y_i|}{\sqrt b},\frac{|X_iY_i|}{b}\right)>
\frac{3\sqrt n}{h_n^{1/4}} . \tag{2}
$$

Otherwise use [the Gaussian-smoothed sign comparison](smoothing.md) on the observed products with standard deviation $\sigma=(b/4)\log(n+1)$ in raw sum units, at level $\alpha$. The constants 3 and $1/4$ are choices for the example. Any fixed positive replacements work in the proof. A normal comparison of $|S+\sigma G|$ with $z\sqrt{\sum_i X_i^2Y_i^2+\sigma^2}$ works as well by the same linearized observation argument.

These results delimit the attainable **order of size error for vanishing power loss**. A [subsequent proof](tradeoff.md) matches the joint tradeoff when the allowed absolute size error is between orders $1/n$ and $n^{-2/3}$ and gives a different result with constant column variances. These results do not rule out conservative tests with vanishing power loss and zero positive excess size.

## 2. Lower bound by changing how often two noise spikes coincide

Fix $0<\delta\le1$ with $n\delta^2\ge1$. Let $L=\sqrt{b\delta}\,n^{1/4}$, $t_0=\kappa/\delta^2$, for a small constant $\kappa>0$. Use independent Gaussian noise of variance $a$ in each cell. A cell can also receive a spike of magnitude $L$ with independent fair sign. For $0\le t,u\le t_0$ write $p=t/n$, $q=u/n$. Randomize the **parameters** independently at each row as follows, with $0\le h\le1$.

| Probability | Spike probability in column 1 | Spike probability in column 2 |
| ---: | ---: | ---: |
| $1-h$ | $p$ | $q$ |
| $h/2$ | 0 | 0 |
| $h/2$ | $2p$ | $2q$ |

Conditional on the chosen parameters all cells are independent. Each fixed choice is an admissible null. Indeed the largest increase in variance is at most $2\kappa b/\sqrt{n\delta^2}\le2\kappa b$, and the fourth moment is at most $3a^2+12\kappa ab+2\kappa b^2$. Choose $\kappa\le1/8$ small enough to respect both bounds. The mixture may create dependence within a row, but a bound valid at every fixed null still holds on averaging.

Let $F(t,u,h)$ be the resulting rejection probability. Then $|F-\alpha|\le e_n$. The law of the two spike indicators after mixing has cell probabilities in order $00,10,01,11$ given by

$$
(1-p-q+w p q,\ p-w p q,\ q-w p q,\ w p q),\qquad w=1+h .
$$

Write $G_{ij}$ for the power after choosing one row uniformly and forcing its spike indicators to $ij$, retaining the fair signs and the other rows' distributions. In particular

$$
G_{11}\ge p_n(\phi,\delta).
$$

For this last assertion condition on the chosen row, both its signs and the parameters on all other rows. The two forced spikes are now deterministic means on that single row. The remaining noise, including the Gaussian noise there, satisfies the alternative assumptions.

Set $\Delta=G_{11}-G_{10}-G_{01}+G_{00}$. Differentiating the product of the $n$ row laws one row at a time gives

$$
F_h=npq\,\Delta,\qquad
F_t=G_{10}-G_{00}+wq\Delta,\qquad
F_u=G_{01}-G_{00}+wp\Delta .
$$

Averaging over the four states of the chosen row and substituting yields

$$
G_{11}=F+(1-p)F_t+(1-q)F_u+
[1-w(p+q-pq)]\Delta. \tag{3}
$$

The last coefficient lies in $[1/2,1]$. This identity removes the unknown reaction of the test to a spike in just one column.

Average (3) over $h\in[0,1]$ and $t,u\in[t_0/2,t_0]$ with independent uniform weights. Put $f=F-\alpha$. Integration by parts in $t$ bounds the absolute average of $(1-p)F_t$ by $4e_n/t_0+e_n/n$, and similarly in $u$. For the final term put $H=p+q-pq$. At fixed $t,u$ its integral in $h$ is

$$
\frac{[(1-(1+h)H)f]_{h=0}^{1}+H\int_0^1 f\,dh}{npq}
\le \frac{3e_n}{npq}\le \frac{12ne_n}{t_0^2}.
$$

Since $G_{11}$ dominates the same worst-case power throughout the box and $t_0\ge\kappa$, this gives a finite-sample inequality for a constant $C$ depending only on the model bounds,

$$
p_n(\phi,\delta)-\alpha
\le e_n(1+8/t_0+2/n+12n/t_0^2)
\le C e_n(1+n\delta^4). \tag{4}
$$

For fixed-target optimality take limit inferiors for each $\delta$. Since $\beta(\delta)-\alpha\sim z\varphi(z)\delta^2$ at zero, sending $\delta$ down to zero forces $ne_n\to\infty$.

For the quantitative assertion choose $c>0$ with $\beta(\delta)-\alpha\ge c\delta^2$ for $0\le\delta\le1$, using strict increase and the expansion just given. Put $D=R_n+e_n+1/n$ and take $\delta^2=\max(1,2(1+C)/c)D$. For small enough $D$ this is at most one, and $n\delta^2\ge1$. Then (4) gives $Cne_n\delta^4\ge c\delta^2-R_n-Ce_n\ge c\delta^2/2$, proving (1). $\square$

[check_screen.py](check_screen.py) verifies the mixing law and (3) by exact differentiation of product probabilities for non-symmetric test tables, sample sizes one through five and three mixing parameters. The general proof uses the full class of heterogeneous nulls. Restricting to identically distributed cells or a common known profile changes the lower-bound problem.

## 3. Upper bound with a large-entry check

Under every null the union bound and Markov's inequality give

$$
\Pr(\text{immediate rejection})\le
\left(2M/b^2+M^2/b^4\right)\frac{h_n}{81n}.
$$

Apply [the smoothed comparison theorem](smoothing.md) to the remaining rule **without conditioning** on passing the checks. The change in rejection probability is at most the displayed probability. This proves the size assertion. For plus-one Monte Carlo ranks the same proof adds $O(1/(B+1)+e^{-c_\alpha B})$ with $B$ draws. The rounding term disappears if $\alpha(B+1)$ is integral.

For power, follow arbitrary alternatives along moving targets, passing to further subsequences throughout. If some maximal mean entry divided by $\sqrt n$ stays bounded away from zero, its observed coordinate triggers (2) with probability tending to one. If both mean maxima are $o(\sqrt n)$ but $\max_i|\mu_i\nu_i|/\sqrt n$ stays bounded away from zero, both means at a maximizing row diverge in magnitude, so the product check does the same. We can therefore assume

$$
\max_i(|\mu_i|+|\nu_i|+|\mu_i\nu_i|)=o(\sqrt n).
$$

Let $Z_i=X_iY_i-\mu_i\nu_i$. The centered variables are independent, with

$$
V=\sum_i\mathbb E Z_i^2=\sum_i(v_i w_i+\mu_i^2 w_i+\nu_i^2 v_i)
\asymp n+\ell_1^2+\ell_2^2,
$$

where $v_i,w_i$ are the respective noise variances. Moreover $\sum_i\mathbb E Z_i^4\le C(n+\sum_i\mu_i^4+\sum_i\nu_i^4)=o(V^2)$ by the maximum bound and independence of the two noises. Thus $\sum_i Z_i/\sqrt V$ is asymptotically standard normal, $\sum Z_i^2/V\to1$ and $\max |Z_i|/\sqrt V\to0$ in probability.

Put $\lambda=|\ell_1\ell_2|/\sqrt V$. If $\lambda$ remains bounded, the deterministic products have squared sum at most $\max_i|\mu_i\nu_i|\,|\ell_1\ell_2|=o(V)$, since all products have the same sign. The conditional signed reference divided by $\sqrt V$ therefore converges in probability in distribution to standard normal by the independent signs and negligible maximum. The jitter is negligible as well. Along $\lambda\to\lambda_0$ the comparison alone has limiting power $\beta(\lambda_0)$.

If $\lambda\to\infty$, the observed absolute sum divided by $|\ell_1\ell_2|$ tends to one. The conditional reference second moment in those units tends to zero in probability by the same deterministic bound and $\sum Z_i^2=O_p(V)$. Hence the comparison is consistent. These power arguments also hold with any diverging number of independent Monte Carlo draws.

Finally, at a target tending to zero any limiting power just obtained is at least $\alpha$. At a target bounded below, both loading magnitudes diverge. When $\lambda$ stays bounded, the inequality

$$
\lambda^{-2}\le\frac{nb^2}{\ell_1^2\ell_2^2}
+\frac b{\ell_1^2}+\frac b{\ell_2^2}
\le\frac1{\delta^2}+\frac b{\ell_1^2}+\frac b{\ell_2^2}
$$

gives $\lambda_0\ge\lim\delta$ at a positive finite limiting target, and rules out bounded $\lambda$ for divergent targets. Applying this reasoning to nearly worst alternatives proves $R_n\to0$. $\square$

Both types of check in (2) matter to the argument. Ordinary signs, even with Gaussian jitter, have exactly their null ordering in distribution when signal is confined to one row and all other rows have independent symmetric noise. A simultaneous sign reversal of every product does not affect the absolute-value comparison in distribution. This removes any bias of the one exceptional sign. The product check can detect this case. Individual checks also cover a dominant coordinate paired with an almost absent second loading.

## 4. Independent finite-sample check

The [earlier general-projection rule](design.md) overrejected under centered exponential noise. We used fresh seeds to compare it to (2) with $h_n=\log(n+1)$, $a=0.5,b=1.5$, 199 independent sign references and nominal 5%. All columns are unprojected and the noise has variance one. The previous rule and the self-normalized normal cutoff use deterministic Gaussian quantiles. The latter compares $|\sum W_i|$ with $z\sqrt{\sum W_i^2}$. The smoothed rule uses the same simulated comparisons before and after the check.

| Noise | Rows | Earlier rule | Self-normalized normal | Smoothed signs | Smoothed + check |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gaussian | 64 | 929 | 928 | 993 | 993 |
| Gaussian | 1,024 | 986 | 985 | 951 | 951 |
| Centered exponential | 64 | 1,832 | 937 | 1,097 | 1,122 |
| Centered exponential | 1,024 | 1,354 | 1,003 | 1,022 | 1,022 |
| Standardized Student with 5 degrees of freedom | 64 | 1,595 | 845 | 997 | 1,018 |
| Standardized Student with 5 degrees of freedom | 1,024 | 1,207 | 988 | 1,000 | 1,000 |

Counts are out of 20,000 per cell. At a 5% rate the Monte Carlo standard error of one proportion is about 0.15 percentage points. For the skew sample at rank 64 the rate fell from **9.16% to 5.61%**, still high. At rank 1,024 it fell from **6.77% to 5.11%**. The simpler normal cutoff is competitive in this experiment. No finite-sample dominance is claimed. The theoretical rate assumes exhaustive comparison or suitably increasing reference counts. See [simulate_smooth.py](simulate_smooth.py) and [smooth.py](smooth.py).

```python
import numpy as np
from smooth import pvalues

rng = np.random.default_rng(42)
x, y = rng.exponential(size=(2, 1024)) - 1
print(pvalues(x, y, rng=rng, draws=1999, b=1.5, screened=True))
```

The check can be insensitive to localized factors at practical ranks because its threshold falls slowly relative to $\sqrt n$. The implementation and bounds here are specific to raw independent rows. The earlier projection rule remains available for other designs. [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) discuss the role of delocalization in sign-flip PCA. The lower bound here concerns simultaneous absolute calibration and power for any test under heterogeneous fourth-moment constraints. Priority is unresolved.
