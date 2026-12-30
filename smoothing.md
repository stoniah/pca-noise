# Can a little noise improve sign-flip calibration?

**Research draft · 30 December 2026**

[Power and its cost](screening.md) · [Code](smooth.py) · [Exact counts](check_lattice.py) · [Gaussian convolution check](check_jitter.py) · [Log](research/log/2026-12-30.md)

For two raw columns, sign-flip parallel analysis ranks the absolute sum of row products against its randomly signed versions. With independent mean-zero entries the exhaustive test is asymptotically calibrated even under skew noise. How fast?

* The worst **excess** rejection probability at each fixed level is of order $n^{-1/2}$ under bounded fourth moments and positive variance bounds. Three asymmetric rows suffice for the lower bound. Tiny continuous perturbations can remove all accidental ties.
* Add independent Gaussian noise to the observed sum and every reference sum before taking absolute values. A standard deviation of order $\sqrt{\log n}$ in **raw sum units** can reduce the size error to order $1/n$. We identify an exact threshold constant under a moment ratio bound. Smoothing preserves exact calibration under sign symmetry.
* This improvement concerns size. A separate [power result](screening.md) shows that uniform absolute size error $O(1/n)$ is incompatible with reaching all the fixed-strength detection benchmarks against arbitrarily localized factors. A large-entry check restores power at an arbitrarily slowly diverging multiple of $1/n$.

These statements concern two columns with **no** fitted means, scaling by random column lengths or added singular-value margin. The smoothed rule modifies a scalar comparison. It is not the original singular-value algorithm.

## 1. Experiment and sharp smoothing scale

Write $W_i=X_i Y_i$ for the product of entries in row $i$ and $S=\sum_i W_i$. The two columns have independent centered entries. The size proof works directly for **any** independent centered real $W_i$ with fixed $v_*>0,K>0$ satisfying

$$
v_i=\mathbb E W_i^2\ge v_*,\qquad \mathbb E W_i^4\le K^2 v_i. \tag{1}
$$

In particular $v_i\le K^2$. If entry variances belong to $[a,b]$ and fourth moments are at most $M$, take $v_*=a^2,K=M/a$ by independence. For $|W_i|\le K$ the ratio bound is automatic. Designs, laws and dimensions other than the two columns are not estimated from data.

Let $G,G'$ be independent standard normals independent of the observations and of fair independent signs $\varepsilon_i$. For a deterministic standard deviation $\sigma\ge0$ use

$$
p_\sigma=\Pr\left\{
\left|\sum_i\varepsilon_i W_i+\sigma G'\right|\ge |S+\sigma G|
\ \middle|\ W,G\right\}.
$$

The observation gets **one** noise draw, shared across comparisons. Each reference gets a fresh one. For $\sigma=0$, the largest eigenvalue of the two-column Gram matrix increases strictly with the absolute cross product at fixed diagonal. This gives exactly the exhaustive [sign-flip comparison](centering.md), including the weak inequality. For $\sigma>0$ and conditionally independent fair signs given the magnitudes, $p_\sigma$ is uniform even at finite $n$, by conditional identical distributions and continuity. The unsmoothed value can be conservative at ties.

**Theorem.** Uniformly over (1) and $\alpha$ in any fixed compact subinterval of $(0,1)$,

$$
|\Pr(p_0\le\alpha)-\alpha|=O(n^{-1/2}).
$$

For every fixed level there are bounded independent centered entries giving **positive** error of this order for all sufficiently large $n$. For the smoothed rule,

$$
\boxed{\quad \frac K\pi\sqrt{\log n}\le\sigma\le C\log(n+1)
\quad\Longrightarrow\quad
|\Pr(p_\sigma\le\alpha)-\alpha|=O(1/n).\quad} \tag{2}
$$

The constants may depend on $K,v_*,C$ and the level interval. Choosing any fixed positive multiple of $\log(n+1)$ avoids needing $K$ for asymptotic validity. No claim is made about a small finite-sample constant.

For $\sigma=A K\sqrt{\log n}$ with $0<A<1/\pi$, the $O(1/n)$ bound fails even for $|W_i|\le K$, $v_*=K^2/4$, at every fixed level along subsequences. At $A=1/\pi$ the order $1/n$ is attained. Thus $1/\pi$ is sharp for this class. The conversion $K=M/a$ need not be sharp for a more restricted entry class.

### Monte Carlo

With $B$ independent references, set $p=(1+\#\text{weak exceedances})/(B+1)$. At fixed level $\alpha$ the two upper bounds hold with the same orders relative to $\lfloor\alpha(B+1)\rfloor/(B+1)$, plus $O(e^{-c_\alpha B})$. Indeed, given $p_\sigma$, the count is binomial. For $k=\lfloor\alpha(B+1)\rfloor\ge1$ the probability of at most $k-1$ hits equals the probability that the $k$th of $B$ independent uniforms is at least $p_\sigma$. The order statistic has mean $k/(B+1)$ and exponentially small tails outside a larger compact level interval by binomial concentration. Integrate the exhaustive bound there. The case $k=0$ is immediate. The lower examples below concern exhaustive calibration.

## 2. Turning a random cutoff into two independent-sum comparisons

Write $z=\Phi^{-1}(1-\alpha/2)$, $V=\sum W_i^2$, $B_0=\sum v_i$, $D=B_0+\sigma^2$, $c=z/(2\sqrt D)$. Both $D$ and $B_0$ have order $n$. We compare the rejection event to the sum of the two indicators

$$
L_s=\mathbf1\left\{
\sum_i [sW_i-c(W_i^2-v_i)]+s\sigma G\ge z\sqrt D
\right\},\qquad s\in\{-1,1\}. \tag{3}
$$

The indicators arise by linearizing $z\sqrt{V+\sigma^2}$. The following details are important for a random cutoff and only fourth moments.

Partition the indices into two deterministic halves $I_1,I_2$ with sizes differing by at most one. Except on an event of probability $O(1/n)$, $V$ is between $B_0/2$ and $2B_0$, and each half contains squared mass at least $c_1 n$ from entries with $|W_i|\le 2K$. This follows by Chebyshev and $\mathbb E W_i^2\mathbf1_{\{|W_i|>2K\}}\le v_i/4$. Here and below $c_j>0$ denote constants.

Suppose on this event the conditional CDF of the signed reference, including its jitter and normalized by $\sqrt{V+\sigma^2}$, differs from $\Phi$ by at most $R_1+R_2$, with $R_j\ge0$ depending only on half $j$ and $\mathbb E R_j=O(\epsilon_n)$. This also controls the left limits, so the two-sided weak tail differs from the normal tail by at most twice that bound. Exclude $R_1+R_2$ above a small fixed constant at cost $O(\epsilon_n)$. By the normal density lower bound near $z$, changing the rule to the normal cutoff can then matter only within $C\sqrt n(R_1+R_2)$ of that cutoff. Taylor's inequality adds at most

$$
\frac{C}{n^{3/2}}\sum_{j=1}^2\left(\sum_{i\in I_j}(W_i^2-v_i)\right)^2
$$

in raw units for the linearization. On this good event the two linearized thresholds are positive in absolute-sum coordinates. A discrepancy with (3) requires that one of the two linearized sums be within the combined error of its deterministic boundary.

Split the error into its two half-dependent radii. One radius doubled must suffice. Conditional on the corresponding half, the other half plus the independent jitter has interval probabilities for width $h$ bounded by

$$
C(h/\sqrt n+\epsilon_n).
$$

We justify this and the reference bounds below. Integrating gives $O(\epsilon_n+1/n)$ since each centered half sum of squares has second moment $O(n)$. This proves

$$
\Pr(p_\sigma\le\alpha)=\mathbb E(L_++L_-)+O(\epsilon_n+1/n). \tag{4}
$$

In particular one cannot simply substitute an expected conditional CDF error into a tail event where the observation uses the same data.

### Ordinary signs

Take $\epsilon_n=n^{-1/2}$. Conditional Berry–Esseen gives the reference bound with $R_j=C n^{-3/2}\sum_{i\in I_j}|W_i|^3$. For the linearized half sums, truncate $W_i$ to zero outside $[-\sqrt n,\sqrt n]$ at total probability cost $O(1/n)$ by (1). The third absolute moments of the resulting summands are bounded, since $c=O(n^{-1/2})$. Their total mean in each half is $O(n^{-1/2})$ by the fourth moments, and their variance sum differs from the corresponding sum of $v_i$ by $O(\sqrt n)$ by expansion. Berry–Esseen gives the required interval bound and $\mathbb E L_s=\bar\Phi(z)+O(n^{-1/2})$ on the full sample. This proves the first upper bound.

## 3. Smoothing with only fourth moments

We prove (4) with $\epsilon_n=1/n$ and show that the two tails in (3) cancel each other's leading errors. All Fourier transforms here are characteristic functions with phase $e^{itx}$. Gaussian convolution permits ordinary density inversion. For CDF comparisons we integrate the absolute characteristic function difference divided by $|t|$ with the usual $1/(2\pi)$ factor. This follows by integrating the inverse transform, or by the sine inversion formula. All differences used here vanish to at least second order at zero.

### Bound outside a neighborhood of zero

Put $T=\pi/K$. Use either $D_i=W_i-\widetilde W_i$ with an independent copy or $D_i=2W_i$. In both cases $\mathbb E D_i^2$ is bounded below and $\mathbb E D_i^4/\mathbb E D_i^2\le4K^2$. For the difference this ratio is $\mathbb E W_i^4/v_i+3v_i$. On a half sample or the full sample define

$$
d(t)^2=\sum_i\mathbb E\sin^2(tD_i/2).
$$

The triangle inequality in the direct sum of the $L^2$ spaces gives $d(t-u)\le d(t)+d(u)$, using $|e^{itD_i}-1|=2|\sin(tD_i/2)|$. For $0\le t\le T$,

$$
d(t)^2\ge c_2 n t^2(1-t^2/T^2)^2. \tag{5}
$$

Indeed $|\sin y|\ge c_3 |y|(1-y^2/\pi^2)_+$ on the line by continuity on $[0,\pi]$ with the endpoint limits. Apply Jensen to $(1-x)_+^2$ under weights proportional to $D_i^2$ separately for each summand.

For any fixed small $t_0>0$ below $T/2$ and $c_4>0$, (2) implies

$$
\int_{t_0}^\infty \exp\{-c_4 d(t)^2-\sigma^2 t^2/2\}\,dt=O(n^{-1}). \tag{6}
$$

The same bound holds with an extra fixed factor $e^{C_1t^2}$ in the integrand. Up to $T/2$ use (5). Between $T/2$ and $T$ write $h=T-t$ and bound by $C n^{-1/2}\exp(-c_5 n h^2+C_2 h\log n)$ using the **lower** jitter bound. Its integral is $O(1/n)$. On any interval of length $T/2$, the set $d(t)\le u$ has diameter at most $C u/\sqrt n$ by subadditivity and (5) applied to differences. Integrating the level sets of $e^{-c_4 d(t)^2}$ gives an integral at most $C/\sqrt n$ on that interval. Starting at $T$ sum this estimate times the maximum Gaussian factor over successive such intervals. That sum of maxima is $O(n^{-1/2})$ even with $e^{C_1t^2}$, proving (6).

### Conditional reference

The reference characteristic function is $e^{-\sigma^2t^2/2}\prod_i\cos(tW_i)$. For $|t|\le t_0$ choose $t_0$ small enough that entries up to $2K$ satisfy $|\cos(tW_i)|\le e^{-c_6 t^2 W_i^2}$. Replace each cosine by $e^{-t^2 W_i^2/2}$ in turn. Each replacement costs at most $C t^4 W_i^4$ on the whole line by Taylor near zero and boundedness elsewhere. The other half supplies an $e^{-c_7nt^2}$ bound throughout on the good event of Section 2. The small-frequency CDF error is therefore at most $C n^{-2}\sum W_i^4$.

For larger frequencies omit one half of the cosine factors in absolute value. By independence and Cauchy–Schwarz the expected absolute product on the retained half is at most $\exp(-d(t)^2/2)$ with $D_i=2W_i$. Use (6), and the comparison normal has exponentially small Fourier tail on the good event. Thus valid half-dependent radii are

$$
R_j=C\left[n^{-2}\sum_{i\in I_j}W_i^4+e^{-c_8 n}+
\int_{t_0}^\infty e^{-\sigma^2t^2/2}\prod_{i\in I_j}|\cos(tW_i)|\,dt\right].
$$

Their expectations are $O(1/n)$ without conditioning on the good event.

### Linearized observation

Let $\psi_{i,s}$ be the characteristic function of $sW_i-c(W_i^2-v_i)$. For the full set or a half, the product of their moduli is bounded by

$$
\exp\{-d(t)^2/2+C_3t^2\},
$$

using $D_i=W_i-\widetilde W_i$. Indeed $|\psi_{i,s}|^2$ equals one minus twice the expected squared sine at half the phase difference. The norm of the change in the vector of sines from inserting the quadratic term is at most $C|t|$ by Lipschitz continuity, $nc^2=O(1)$ and (1). Use $(a-b)_+^2\ge a^2/2-b^2$. This also works after omitting up to two indices. Equations (5) and (6) now bound the integral of the absolute jittered half-sample characteristic function by $O(n^{-1/2})$. Density inversion gives the interval bound used in Section 2.

Put $g_i=e^{-v_it^2/2}$ and $\Delta_{i,s}=\psi_{i,s}-g_i$. For $|t|\le t_0$,

$$
|\Delta_{i,s}|\le C(|t|^3+c t^2),\qquad
|\Delta_{i,+}+\Delta_{i,-}|
\le C(t^4+c|t|^3+c^2 t^2).
$$

Expand the exponential of the quadratic correction through its linear term, bounding the remainder by $C c^2t^2\mathbb E(W_i^2-v_i)^2$. In the linear term remove the constant from $e^{istW_i}$ by centering. After summing the signs one can instead remove the constant from $\cos(tW_i)$ and use $|1-\cos x|\le x^2/2$. For the uncorrected exponentials the cubic terms cancel. No moments above four are needed.

Telescope the product difference once, then replace the other factors in the resulting linear terms by $g_j$, telescoping again. Products of the remaining factors have modulus at most $C e^{-c_9 n t^2}$ at small frequencies by (5) or the same argument on the subset of remaining $\psi$ factors together with the Gaussian factors. Thus

$$
\left|\prod_i\psi_{i,+}+\prod_i\psi_{i,-}-2\prod_i g_i\right|
\le C e^{-c_9 n t^2}
\left[n(t^4+c|t|^3+c^2t^2)+n^2(|t|^3+c t^2)^2\right].
$$

Integrating against $1/|t|$ costs $O(1/n)$. At larger frequencies use (6) after inserting the common jitter factor. Comparing the **sum** of the two CDFs to twice the $N(0,D)$ CDF yields $\mathbb E(L_++L_-)=2\bar\Phi(z)+O(1/n)$. Equation (4) proves (2). $\square$

## 4. Three asymmetric rows force ordinary overrejection

Use $m=n-3$ symmetric background products, $m-k$ of magnitude one and $k$ of magnitude two, all independent, with $k$ even and $O(\sqrt n)$. Realize each by two independent fair signs times the square root of the magnitude. Let $R$ be their sum and $B=m+3k$ its variance.

In each of the other three rows take both entries independently equal to $\sqrt{2/3}$ with probability $2/3$ and $-2\sqrt{2/3}$ otherwise. The means vanish. The products take values $2/3,-4/3,8/3$ with respective probabilities $4/9,4/9,1/9$. Each is congruent to $2/3$ modulo two. Hence their sum $D_0$ is an even integer. After fair signs, their sum $D'$ is congruent to zero with probability $1/4$ and to each of $2/3,-2/3$ with probability $3/8$, regardless of the three outcomes. All entries can be divided by $\sqrt2$ to give variances in $[1/2,1]$ without changing ranks.

For $s$ on the parity grid of $m$ within bounded distance of $z\sqrt B$, and bounded shifts $d$, define $e(d)=2\lceil-d/2\rceil+d$. The background tail at the next allowed point is

$$
\Pr(R+d\ge s)=\bar\Phi((s-d+e(d)-1)/\sqrt B)+O(1/n).
$$

One direct proof is to invert $(\cos t)^{m-k}(\cos 2t)^k$ on $[-\pi/2,\pi/2]$ for masses at the allowed parity. Away from zero the first factor is exponentially small. Near zero replacing the product by $e^{-Bt^2/2}$ incurs integral error $O(n^{-3/2})$ using $O(nt^4)e^{-c n t^2}$. Each mass is thus $2\varphi(j/\sqrt B)/\sqrt B+O(n^{-3/2})$. Sum from the center by symmetry over $O(\sqrt n)$ points and use midpoint integration on cells of width two. This gives the displayed correction including weak inequalities.

For the other tail replace $d$ by $-d$. The average of $e(d),e(-d)$ is zero at even integers and one elsewhere. Thus the actual and conditional reference tails are respectively

$$
\begin{aligned}
\Pr(|R+D_0|\ge s)&=2\bar\Phi(s/\sqrt B)+2\varphi(z)/\sqrt B+O(1/n),\\
\Pr(|R+D'|\ge s\mid\text{three products})&=2\bar\Phi(s/\sqrt B)+\tfrac12\varphi(z)/\sqrt B+O(1/n).
\end{aligned}
$$

Choose $s$ as the first point of the parity grid at least $z\sqrt m+1/2$, and $k$ the nearest nonnegative even integer to $(((s-1/2)/z)^2-m)/3$. This is feasible for large $n$ and $s-z\sqrt B=1/2+O(n^{-1/2})$. The reference tail is below $\alpha$ at $s$ and above it at $s-2$, for every configuration eventually. Observations lie on this grid. Therefore

$$
\Pr(p_0\le\alpha)=\alpha+\varphi(z)/\sqrt n+O(1/n).
$$

Tiny independent centered uniform perturbations of all entries, say of radius $n^{-3}$, preserve this **lower bound**. Unequal scores before perturbation have separation at least a constant in absolute-sum units, whereas every sum changes by $O(n^{-2})$. Breaking a tie can only reduce the weak p-value of that observation. Universal opposite-sign ties remain. This gives continuous bounded examples.

## 5. Why the Gaussian coefficient is sharp

Rescale to $K=1$. Take $N=n-2$ even background products equal to fair signs, and two independent exceptional products $W_1,W_2$ from independent entries equal to $1$ with probability $1/3$ and $-1/2$ otherwise. Thus $W_i$ has values $1,-1/2,1/4$ with probabilities $1/9,4/9,4/9$ and variance $1/4$. Put

$$
h=\mathbb E\sin(\pi W_i)=(-4+2\sqrt2)/9,\quad
\sigma=A\sqrt{\log n},\quad
\rho=e^{-\pi^2\sigma^2/2},\quad
s=\sqrt{N+\sigma^2},\quad q_0=zs .
$$

For $0<A\le1/\pi$ we claim

$$
\Pr(p_\sigma\le\alpha)-\alpha
=\frac{4\varphi(z)}{\pi\sqrt N}\rho\, h^2\sin(\pi q_0)+o(\rho/\sqrt N). \tag{7}
$$

Choose even $N$ tending to infinity with $q_0$ approaching $1/2$ modulo two. This is possible since the successive increments vanish and $q_0$ diverges. Then (7) proves both lower claims.

**Proof.** Write $H(x)$ for the upper tail of the background sum plus jitter. For $x=q_0+O(1)$, sine inversion gives

$$
H(x)=H_0(x)-\frac{2\varphi(z)}{\pi\sqrt N}\rho\sin(\pi x)+o(\rho/\sqrt N),
\qquad H_0(x)=\bar\Phi(x/s)+E_N(x).
$$

Here $\sup|E_N|=O(1/N)$ and $\sup|E_N'|=O(N^{-3/2})$. To verify this, use $1/2$ minus the integral over $t>0$ of $\sin(tx)(\cos t)^N e^{-\sigma^2t^2/2}/(\pi t)$. Define $H_0$ by retaining only $[0,\pi/2]$ with the same constant. Taylor expansion near zero as in Section 4 gives the two bounds, using the factor $1/t$ for the first and differentiating for the second.

On $[\pi/2,3\pi/2]$ put $t=\pi+u/\sqrt N$. After factoring out $\rho/\sqrt N$, the integrand has an integrable Gaussian bound since $\sigma^2=O(\log n)$ and $|\cos(u/\sqrt N)|^N\le e^{-u^2/2}$. Replacing the cosine power by $e^{-u^2/2}$, the remaining Gaussian factor by one and $1/t$ by $1/\pi$ costs $o(1)$ in the rescaled integral. The odd part integrates to zero and $\int_\mathbb R e^{-u^2/2}\cos(uz)\,du=2\pi\varphi(z)$. Higher peaks at $j\pi$, $j\ge2$, contribute in total $o(\rho/\sqrt N)$ by bounding each Gaussian factor at the left endpoint $(j-1/2)\pi$ and integrating the cosine power. These bounds are uniform on the stated range.

Given the two products, let $q$ solve $\mathbb E_\varepsilon[H(q-D')+H(q+D')]=\alpha$, where $D'=\varepsilon_1 W_1+\varepsilon_2 W_2$. The reference has positive density. The expansion at $q_0\pm\eta$ for each fixed $\eta>0$ gives $q=q_0+o(1)$ uniformly, since $\rho\to0$. Actual rejection uses $D=W_1+W_2$ in place of $D'$. For the smooth part $H_0$ the difference averaged over the two rows is $o(1/N)$. In detail the normal tail pair has second-order difference $(D^2-\mathbb E_\varepsilon D'^2)z\varphi(z)/s^2+O(N^{-3/2})$ with mean-zero leading term $2W_1W_2 z\varphi(z)/s^2$. The $E_N$ contribution is $O(N^{-3/2})$ by its derivative. For the sine terms use

$$
\cos(\pi D)-\mathbb E_\varepsilon\cos(\pi D')=-\sin(\pi W_1)\sin(\pi W_2).
$$

Replacing $\sin(\pi q)$ by $\sin(\pi q_0)$ costs $o(1)$ in this coefficient. Since $\rho/\sqrt N$ is at least of order $1/N$, the smooth error is negligible. This proves (7). $\square$

## Checks and precedents

[Exact counts](check_lattice.py) use integer polynomial coefficients and rational tail comparisons. At nominal 5% the three-row construction rejects with probability 0.051867 at $n=1024$ and 0.050490 at $n=16384$. At the first rank not every configuration yet has the same cutoff. [Binomial convolution](check_jitter.py) evaluates (7) independently by summing Gaussian tails, with a central binomial approximation and ratios for numerical stability. The convergence can be slow for small positive $A$.

[Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) study PCA via sign flips. [Niu, Ray Choudhury and Katsevich](https://arxiv.org/abs/2407.08915) give conditional saddlepoint approximations including sign flips. Smoothing and lattice effects are established topics, including [Bobkov and Marsiglietti](https://doi.org/10.1137/S0040585X97T989829) and [Das and Das](https://arxiv.org/abs/2007.01615). The issue here is **unconditional level error** of a random two-sided sign cutoff under asymmetry, including a sharp bandwidth constant. See the [literature record](research/log/2026-12-30.md) for additional comparisons. These are hand proofs, with no claim of priority.
