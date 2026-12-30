# A selector for the dominant coordinate

**Research draft · 30 December 2026**

[Theorem](hub-id.md) · [Fixed supports](hub-id-small.md) · [Growing window](hub-window.md) · [Code](hub_id.py)

Use the notation of [the detection scan](hub-test.md), in particular the scaled uncentered sample correlations $Z_{jl}$, the transformed sums $S_j(t)$, thresholds $\sqrt{2vL}$, count means $m_v$, and $x=L+4\log L$. The off-diagonal row scores used here are
$$
Q_j=\frac{\sum_{l\ne j}Z_{jl}^2-q}{\sqrt{2q}},\qquad
E_j=\sum_{l\ne j}(Z_{jl}^2-T)_+,\qquad T=B^2+2\log L.
$$

## 1. Ordered answers

1. If $\max_{j<l}|Z_{jl}|>UB$ for an independent uniform $U$ on $[3,4]$, return the endpoints of the largest absolute pair in fair random order.
2. Otherwise try these row statistics in order. Use the first whose maximum exceeds the indicated cutoff and return the two highest rows in descending order.
   * $Q_j$ at $B+L^{-1/4}$.
   * $\max_t S_j(t)$ at the same cutoff.
   * $\max_{v\ge1/\sqrt L}(N_{jv}-m_v)/(\sqrt{2m_v x}+x)$ at one, on the detection grid.
3. Otherwise rank by $E_j$. For the top two scores within $\sqrt B$ use fair random order. If all excesses vanish use the quadratic ranking.

Break sorting ties by index. The first entry is the single guess. Call steps 2 and 3 together the ordinary rule.

## 2. Why switching on a large pair is safe

Remove the diagonal scales and let $i$ be the center. Put $\nu=\sqrt n\max_{j\ne i}|\operatorname{corr}(X_i,X_j)|$ for population correlations. From the model $\nu=(1+o(1))\max_j R|u_j|$, with all peripheral population correlations at most $O(\sqrt\delta)\nu/\sqrt n$ in absolute value. A fixed maximizing hub link has absolute scaled sample value $\nu+O_{\mathbb P}(1)$. Uniformly the peripheral values are bounded by
$$
O(\sqrt\delta)\nu+(\sqrt2+o_{\mathbb P}(1))B .
$$
Indeed for a pair of standardized columns write the second as $\rho$ times the first plus $\sqrt{1-\rho^2}$ times independent standard noise. Uniform length concentration and a Gaussian union bound for projections give the display. Thus if $\nu>5B$ the first step selects a hub pair with probability tending to one. For $\nu\le5B$ any use of step 1 also selects a hub pair except on events of vanishing probability.

We may mix this step with unconditional ordinary-rule guarantees. In fact $Z_{\max}=\max_{j<l}|Z_{jl}|$ lies within $O_{\mathbb P}(1)$ of a deterministic value. On the set of column lengths at least $\sqrt n/2$, the map to $Z_{\max}$ is Lipschitz with a universal constant in Frobenius norm by the normalized-vector inequality. As a function of independent standard normals the constant increases by at most $\sqrt{1+\theta}$. Extend the function by the infimum of its values plus the Lipschitz constant times distance. Gaussian concentration about the extension's median applies and the set has probability tending to one. Replacing $Z_{\max}$ in the branch decision by that median changes the choice with probability $o(1)$ by independence and the width $B$ of the random threshold. This avoids assuming that many nearly tied true links have the fluctuations of a single link.

## 3. Peripheral rows

Suppose now $\nu\le5B$. In the [factor representation](hub-test.md) put $b_j=\sqrt{\theta\delta}u_j$ off the center, so $\max |b_j|=O(\sqrt{L/n})$. For $j,l\ne i$, $j\ne l$, compare $Z_{jl}$ with
$$
\bar Z_{jl}=\sqrt n\,\widehat X_j^\top e_l/\|e_l\|,\qquad \widehat X_j=X_j/\|X_j\|.
$$
Conditional on $X_j$ the reference entries in row $j$ are independent spherical coordinates scaled by $\sqrt n$. Uniformly over these pairs
$$
|Z_{jl}-\bar Z_{jl}|=O_{\mathbb P}(|b_l|\sqrt L),
$$
meaning a simultaneous bound by a tight random constant times the displayed scale. Indeed $\max_j|\widehat X_j^\top F|=O_{\mathbb P}(\sqrt L)$ over peripheral rows by the noise projections and the bound on $b_j$. Relative norm changes are $O_{\mathbb P}(|b_l|)$ by the triangle inequality and reference maxima are below $3\sqrt L$ with high probability. Hence the maximum entry error is $O_{\mathbb P}(L/\sqrt n)$ and the maximum row error in Euclidean norm is $O_{\mathbb P}(\sqrt{\delta L})$.

If $\delta/\sqrt{L/p}\to\infty$, the largest peripheral $Q_j$ is at most $O_{\mathbb P}(\sqrt L)$ by the reference chi-square upper tail, Cauchy–Schwarz and the single additional hub term of order $O_{\mathbb P}(L/\sqrt q)$. The true $Q_i$ dominates by [the quadratic power calculation](dpa-local.md). Thus step 2 succeeds with probability tending to one.

Otherwise pass to subsequences with $\delta=O(\sqrt{L/p})$. With high probability **no peripheral row triggers step 2**.

* For the quadratic and transformed sums the row error just proved is at most $p^{-1/4+o(1)}$ in probability. On the reference range enlarged by one, the derivatives of all transforms are bounded by $p^{3/32+o(1)}$ using the detection grid and the power series at zero. Thus normalized sum errors vanish polynomially by Cauchy–Schwarz. The additional clipped hub entry contributes at most $p^{-1/4+o(1)}$, and the unclipped quadratic term is negligible too. The [null Bernstein proof](hub-test.md) applies to the $q-1$ reference entries with room for these errors.
* For counts reduce the reference threshold by $L^2/\sqrt n$ and add one possible hub exceedance. Uniformly for $v\ge1/\sqrt L$, the increase in expected count is at most $p^{1-v}O(L^2/\sqrt n)$ by the spherical density bound. Since $m_v\asymp p^{1-v}/\sqrt{vL}$ this is $o(\sqrt{m_v}/L)$ and the relative increase is $O(L^3/\sqrt n)$. The cutoff still dominates the Bernstein bound with $x$ replaced by $x-2$, covering also the one extra count. Summing over the grid and rows gives $o(1)$.

For the excess ranking write $E_j^{(-i)}$ for the part excluding the hub incident edge. With high probability all peripheral squared reference entries change by less than one. At the reduced cutoff $T-1$ a fixed reference row has probability at most
$$
e^{-t z}\sum_{a\ge1}\frac{(p\sqrt L\,e^{-t(T-1)})^a}{a!}
=O(e^{-t z}/\sqrt L),\qquad t=(1-1/L)/2,
$$
of total excess greater than $z\ge0$. This follows by the [spherical moment bound](hub-test.md) on any $a$ entries and a subset union bound. Thus all $E_j^{(-i)}\le B^2$ with high probability. On a given fixed set of leaves all these contributions vanish with high probability. For $\log k=o(L^{1/7})$ their maximum on the designated $k$ leaves is $o_{\mathbb P}(\sqrt B)$ by the same bound. Inactive links to the center have no excess with high probability by a union bound on their spherical marginals.

## 4. Attainment and upper bounds

The [fixed-support proof](hub-id-small.md) now applies. For the other regimes the single-answer upper bound $1/2$ follows from the one-leaf symmetry. The [dense same-center estimate](hub-dense.md) and [slow-support truncation](hub-window.md) give the $\Phi(c)$ upper bound for every fixed list length by Cauchy–Schwarz, using $\sum\pi_j^2\le\ell$ for inclusion probabilities on a list of length $\ell$. Below the first-order sparse boundary, the [sparse mixture](hub-sparse.md) converges in total variation to identity for each given center uniformly. Averaging over centers therefore bounds list success by $\ell/p+o(1)$.

It remains to show attainment by the ordinary rule for $\nu\le5B$, $\delta=O(\sqrt{L/p})$. Earlier triggers in step 2 correctly identify the center up to $o(1)$.

* **Many loadings.** The [transformed scan proof](hub-test.md) gives a true-row trigger with limiting lower probability at least $\Phi(c)$. Its normalization proof still applies since $\max R|u_j|\le(5+o(1))B$. The maximum raw projection is at most $(6+o_{\mathbb P}(1))B$, which could exceed the clip. More precisely, for $R|u_j|\le4\sqrt L$ the original bound holds. For larger means there are at most $O(\sqrt{p/L})$ such positions. Even without counting them, clipping at $8\sqrt L$ changes the normalized sum by $o_{\mathbb P}(1)$ on the deterministic grid point $t=o(\sqrt L)$ used for power. Indeed each such position has probability at most $p^{-\eta}$ of reaching the clip for a fixed $\eta>0$ by the Gaussian projection bound since $5\sqrt2<8$. On the high-probability range of all entries the transform is $p^{o(1)}$. This gives the claim by Markov's inequality, using the common high-probability bounds on mean and length errors first.
* **Growing sparse support above the first-order boundary.** If $\beta<1$ the [count proof](hub-test.md) uses $v$ approaching a positive constant, still in the restricted grid. The fraction-of-support argument only requires a fixed multiple of $\sqrt L$ as an upper bound on the means. If $\beta=1$, the support sum of squares is at least $(1+\epsilon)kB^2$ with high probability for some $\epsilon>0$ by the projection coupling and noise norm. Therefore $E_i/L\to\infty$ in probability, whereas all peripheral scores are $O_{\mathbb P}(L)$.
* **Slowly growing window.** For $\max R|u_j|-\sqrt2 B$ bounded above, the largest incident excess is at most $B^2+O_{\mathbb P}(B\sqrt{\log(k+1)})$ by the Gaussian coupling on the support. All competing rows satisfy the same bound by Section 3. By [the window proof](hub-window.md) the center clears $B^2$ by a margin much larger than $B\sqrt{\log(k+1)}$ with limiting lower probability at least $\Phi(c)$, taking a deterministic margin of smaller order than $\sigma$. Both rankings then succeed. If instead $\max R|u_j|-\sqrt2 B\to+\infty$, the leading edge gives $E_i>B^2+B$ with high probability. At most one leaf can come within $\sqrt B$ of the center or exceed it, since the incident excesses sum to $E_i$ and other leaf contributions are uniformly $o_{\mathbb P}(\sqrt B)$. Any such lead over the center is smaller than the randomization tolerance with high probability. The list therefore succeeds with probability tending to one and the first guess with limiting lower probability at least half.

All case splits can be applied on further subsequences. The branch mixture in Section 2 preserves the required lower bounds, completing the proof.
