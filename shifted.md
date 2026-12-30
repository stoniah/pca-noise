# Estimating noise overlap when the means may be concentrated

**Research draft · 30 December 2026**

[Unshifted problem](overlap.md) · [General projection bound](cap.md) · [Testing tradeoff](tradeoff.md) · [Code](tradeoff.py) · [Exact checks](check_shifted.py)

Two observations per row can be insufficient to tell apart a rare shared mean shift and a change of noise variances. We give matching estimation rates with independent raw rows. The lower bound uses two random parameter constructions with **identical data laws before restricting the parameters**. This works even when the two mean vectors are identical and, within each row, the two errors have the same distribution.

## 1. Experiment and result

Observe $X_i=\mu_i+\xi_i$, $Y_i=\nu_i+\eta_i$ for $1\le i\le n$. All $2n$ errors are independent, centered, have unknown variances $v_i,w_i\in[a,b]$ and fourth moments at most $M$, with $0<a<b$ and $M\ge3b^2$. The means are deterministic and $\|\mu\|^2,\|\nu\|^2\le E$. The target is

$$
\theta=\frac1n\sum_i v_iw_i .
$$

This is the variance of the **noise-only** inner product divided by $n$. The experiment has identity projection. For $E\ge0$, uniformly up to constants depending only on the moment bounds,

$$
\boxed{\displaystyle
\inf_{\widehat\theta}\sup\mathbb E(\widehat\theta-\theta)^2
\asymp n^{-1}+\min\{1,(E/n)^{4/3}\}.}
$$

The result holds for large $n$. A single estimator attains the upper bound without knowing $E$. The lower bound holds with $\mu=\nu$ and the same centered noise law in the two columns at each row. This is a minimax statement over heterogeneous laws. The matched construction uses non-Gaussian errors.

At the local factor scale $\|\mu\|,\|\nu\|=O(n^{1/4})$, taking an energy budget proportional to $\sqrt n$ gives worst-case mean squared error of order $n^{-2/3}$. For energy up to $n^{1/4}$, the order stays at $1/n$. This resolves the identity case of the question in [the capped projection note](cap.md).

## 2. A sorted estimator that adapts to energy

Sort $Q_i=(X_iY_i)^2$ in increasing order and take

$$
\widehat\theta=\operatorname{clip}_{[a^2,b^2]}
\min_{0\le j\le n}\left\{\frac1n\sum_{i=1}^{n-j}Q_{(i)}+2M\sqrt{j/n}\right\}.
$$

Before clipping, this is exactly

$$
\inf_{T>0}\left\{\frac1n\sum_i\min(Q_i,T)+\frac{M^2}{T}\right\}. \tag{1}
$$

Indeed each term pays either the observed value or $T$. For $j$ payments of $T$, keep the smallest $n-j$ observations. Interchange the finite minimum with the infimum over $T$ and minimize $jT/n+M^2/T$, including the limiting choice at $j=0$.

### Upward error

Assume $0<E\le n$ and set $L=(n/E)^{1/3}$, $T=L^2$. Put $Z_i=\xi_i\eta_i+\mu_i\eta_i+\nu_i\xi_i$ and $m_i=\mu_i\nu_i$. We have $\sum |m_i|\le E$. Since $g_L(x)=\min(x^2,L^2)$ is $2L$-Lipschitz,

$$
\sum_i g_L(X_iY_i)\le\sum_i g_L(Z_i)+2LE,\qquad
\sum_i \mathbb E g_L(Z_i)\le n\theta+2bE .
$$

Independence gives the second inequality by expanding the variance. To bound the variance of the sum, compare each term to $g_L(\xi_i\eta_i)$, whose second moment is at most $M^2$. The sum of expected squared changes is at most $8b L^2 E$. Hence the variance is $O(n+L^2 E)=O(n)$. As $LE/n=L^{-2}=(E/n)^{2/3}$, (1) gives the desired squared bound for the positive part of the error. At $E=0$ use the untruncated average. For $E>n$ clipping suffices.

### Downward error

For $0\le E\le n$, keep in the proof only rows $I$ where both mean magnitudes are at most $M^{1/4}/8$. This loses at most $C E$ rows and we may discard their nonnegative contributions. On $I$, Minkowski gives $\mathbb E Z_i^4\le(5/4)^4 M^2\le4M^2$. Since $(u-T)_+\le u^2/(4T)$ for $u\ge0$,

$$
\mathbb E\min(Z_i^2,T)\ge v_iw_i-M^2/T .
$$

Also $g_L(Z_i+m_i)\ge g_L(Z_i)-2|Z_i||m_i|$ for every $L$. This follows by considering whether the square decreases. The sum of subtracted terms has $L^2$ norm at most $C E$ by Minkowski, uniformly over thresholds.

It remains to control the centered capped sums over all cutoffs. For independent nonnegative $A_i$ with finite second moments,

$$
\mathbb E\sup_{T>0}\left|\sum_i(\min(A_i,T)-\mathbb E\min(A_i,T))\right|^2
\le16\sum_i\mathbb E A_i^2 .
$$

Use independent copies and Jensen, swap each pair by independent fair signs and separate the two copies by the squared triangle inequality. This costs a factor four relative to the signed single-sample expression. Given the observations sorted increasingly, $\min(A_i,T)=A_i c_i$ where $c_i=\min(1,T/A_i)$ decreases in $i$ and equals one at zero. Summation by parts bounds the signed sum uniformly by the largest absolute partial sum of the signed $A_i$. Doob's squared maximal inequality supplies the other factor four. One may take rational cutoffs throughout by continuity.

Apply this to $Z_i^2$ on $I$. The penalty in (1) pays for all expected truncation losses simultaneously. The negative part of the normalized error therefore has $L^2$ norm at most $C(n^{-1/2}+E/n)$. This proves the upper bound.

## 3. Two ways to generate the same rows

For the additional lower bound assume $A n^{1/4}\le E\le n$, with $A$ a sufficiently large fixed constant. Set

$$
L=(n/E)^{1/6},\qquad q=cL^{-4},\quad z=q/2,\quad
m=q+(1-q)z^2,\quad s=(1-q)z\sqrt{1-z^2}.
$$

Here $c>0$ is small, in particular $c\le1/8$. Given a row parameter $(p,t)$ with $|t|\le p\le1$, draw a variable $B$ with

$$
\Pr(B=1)=(p+t)/2,\quad\Pr(B=-1)=(p-t)/2,\quad\Pr(B=0)=1-p .
$$

A cell value is $L B+N$ with $N\sim N(0,a)$ independent. Its mean is $Lt$ and its noise variance is $a+L^2(p-t^2)$. Draw the two cells independently at the same parameter. Use independent parameter draws across rows according to either prior.

| Prior | Row parameters |
| --- | --- |
| Sparse | With probability $z^2$ take $p=1,t=\pm1$ with a fair sign. Otherwise take $p=q,t=0$. |
| Spread | Take $p=m\pm s$ and $t=\pm z$ with two independent fair signs. |

The spread choices satisfy $m-s\ge q-z=z$ and $m+s\le2q$. For $p\le2q$ the added variance is at most $2c$ and the fourth centered moment of $LB$ is at most $16L^4p\le32c$, by the fourth-power triangle bound and Jensen. Including the Gaussian gives fourth moment at most $3a^2+12ac+32c$. Choose $c$ small enough to meet both model bounds. When $p=1$ the spike is deterministic and only the Gaussian remains as noise.

**Identical observations.** The nine joint probabilities of the two $B$ values depend only on the expectations of $1,p,t,p^2,pt,t^2$. Both priors have $\mathbb E p=m$, $\operatorname{Var}p=s^2$, $\mathbb E t^2=z^2$ and $\mathbb E t=\mathbb E pt=0$. Thus the full observation laws agree, even after adding the independent Gaussians.

**Different noise targets.** The expected row variance is the same. The expected **squared** variance under the spread prior exceeds the sparse one by

$$
\Delta=L^4 z^2(1-2m+z^2)\asymp L^{-4}=(E/n)^{2/3}.
$$

In fact $\mathbb E(p-t^2)^2$ equals $\mathbb E p^2-z^2$ in the sparse case and $\mathbb E p^2-2mz^2+z^4$ in the spread case. This is the loss of information from having just two observations at each parameter.

**Restriction to valid parameters.** The common expected squared norm of the mean vector is $nL^2 z^2=c^2 E/4$, so the chance of violating the energy budget is at most $c^2/4$. The variance of the target under either prior is at most $b^4/n$ by row independence. Since $n\Delta^2$ is bounded below by a positive constant times $A^{4/3}$, choose $A$ so that deviation beyond $\Delta/4$ from the prior's mean target has probability at most $1/16$. Condition each prior on both requirements. Each data law changes by less than $1/8$ in total variation, leaving total variation at most $1/4$ between them. The target intervals are separated by $\Delta/2$. Comparing an estimator with the midpoint gives a test whose every mistake costs at least $\Delta^2/16$ in squared loss. The sum of testing errors is at least $3/4$, proving the extra lower bound.

For $E\ge n$ use monotonicity. For the $1/n$ term at every energy use zero means and two independent Gaussian columns, comparing common variances $v=(a+b)/2$ and $v+\epsilon/\sqrt n$. The Gaussian relative entropy for $2n$ observations is $O(\epsilon^2)$ by Taylor expansion and the squared-variance targets differ by order $1/\sqrt n$ at fixed small $\epsilon$. Pinsker and the same testing argument suffice. When $E<A n^{1/4}$ the second term is at most $A^{4/3}/n$. This completes the proof. $\square$

## 4. Checks and scope

[Exact arithmetic](check_shifted.py) checks 48 parameter choices using rational points on the unit circle for $z,\sqrt{1-z^2}$. The check constructs the entire joint probability table and verifies the squared-variance separation. A separate numerical calculation compares the sorted estimator with direct evaluation of (1). [Simulations](simulate_tradeoff.py) include a localized mean in one row. The [implementation](tradeoff.py) takes $M$ in original data units and needs no input energy or location.

Related work includes [Shen, Gao, Witten and Han](https://arxiv.org/abs/1902.10822) on nonparametric variance estimation and [Kotekal and Kundu](https://arxiv.org/abs/2310.12424) on heteroskedasticity testing. Our experiment has unrestricted variance profiles, an energy constraint on the mean and two cells per row. The result uses familiar truncation and moment matching. We have no priority claim. The lower bound does not establish a testing loss of order $n^{-1/3}$, since the two priors both contain signals. General residual projections remain open.
