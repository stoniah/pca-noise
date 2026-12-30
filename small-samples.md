# What changes with the third and fourth measurements?

**Research draft · 30 December 2026**

[Testing after projection](replicates.md) · [Two measurements under shifts](shifted.md) · [Implementation](replicates.py) · [Exact probability tables](check_replicates.py)

Four independent measurements of each row allow two disjoint differences. Their squared product recovers the squared noise variance in expectation, up to scale. This familiar trick raises a converse question. With fewer measurements, could pooling many rows decide even the simpler question of whether the noise variances are all equal?

We construct an equal-variance experiment and an unequal-variance experiment whose observations have **identical laws before restricting the parameters**. The resulting separation rates quantify how much an unknown mean can hide. The third measurement improves the energy dependence. The fourth removes it.

## 1. Statement

Observe $Y_{ij}=\mu_i+X_{ij}$ for $n$ rows and $k$ replicate columns. The deterministic mean vector satisfies $\sum_i\mu_i^2\le E$. All entries of $X$ are independent, centered, with row variances $v_i\in[a,b]$ and fourth moments at most $M$, where $0<a<b$ and $M\ge3b^2$. The noise law may depend on both indices. The lower bounds use identical laws within each row. Define

$$
\lambda=\frac1n\sum_i v_i,\qquad
\theta=\frac1n\sum_i v_i^2,\qquad
H=\frac1n\sum_i(v_i-\lambda)^2=\theta-\lambda^2,\qquad
x=\min\{1,E/n\}.
$$

**Theorem.** For large $n$ the following are matching orders. Separation is in $H$, so it is already squared. Use the fixed error budgets from [the projected experiment](replicates.md).

| Replicates | Minimax separation for testing $H=0$ | Minimax mean squared error for $\theta$ |
| --- | --- | --- |
| 1 | $1$ | $1$ |
| 2 | $n^{-1/2}+x^{2/3}$ | $n^{-1}+x^{4/3}$ |
| 3 | $n^{-1/2}+x$ | $n^{-1}+x^2$ |
| $k\ge4$ | $1/(k\sqrt n)$ | $1/(nk)$ |

An order-one separation here means impossibility at some fixed positive gap. An upper bound exceeding the range of $H$ is vacuous. Tests for two or three columns may use the energy bound to set the threshold. The estimators do not need $E$.

At energy $\sqrt n$, two columns give squared error of order $n^{-2/3}$ and three already achieve $1/n$. For unbounded means, uniform consistency requires four measurements. The latter threshold applies also to the **worst design** after projection by [the projected upper bound](replicates.md) and padding an identity design by zero rows. The energy-dependent upper bounds with two or three columns below use raw independent rows.

## 2. Upper bounds

For $k=1$ use boundedness. For $k\ge4$ take $r=n$ in [the replicate theorem](replicates.md). For $k=2,3$, use $D_i=(Y_{i1}-Y_{i2})^2/2$. This has expectation $v_i$ and uniformly bounded second moment. The average clipped to $[a,b]$ estimates $\lambda$ with mean squared error $O(1/n)$.

For two columns the [sorted estimator](shifted.md) gives the claimed $\theta$ bound, even with separate means in the two columns. For three columns use

$$
\widehat\theta_3=\operatorname{clip}_{[a^2,b^2]}
\left(\frac1n\sum_i D_i Y_{i3}^2\right).
$$

Before clipping, independence gives expectation $\theta+n^{-1}\sum_i v_i\mu_i^2$. Thus the bias is at most $b E/n$. The variance is bounded by

$$
\frac C{n^2}\sum_i(1+\mu_i^4)\le C\left(\frac1n+\frac{E^2}{n^2}\right).
$$

Clipping yields the bound also for $E>n$. Subtract the squared estimate of $\lambda$ to estimate $H$ at the same squared error order. A threshold of a sufficiently large constant times the root risk bound gives the tests by Markov's inequality.

## 3. Lower bounds from a common family of experiments

For the baseline $1/(k\sqrt n)$ testing term and $1/(nk)$ estimation term with $k\ge2$ use zero means and $r=n$ in the [Gaussian block and scalar comparisons](replicates.md). The design with $s=1$ there is an orthogonal change of coordinates, so it is also the raw experiment. It remains to produce the energy terms and the one-column obstruction.

Independently in each row, choose a parameter pair $(p,t)$ with $|t|\le p\le1$. Conditional on the parameters each measurement in that row is an independent draw of

$$
Y=L B+N,\qquad N\sim N(0,a),\qquad
\Pr(B=\pm1)=(p\pm t)/2,\quad\Pr(B=0)=1-p
$$

with $N$ independent of $B$. Here $\mu=Lt$ and $v=a+L^2(p-t^2)$ in that row. For any event specifying the $k$ outcomes of $B$, its conditional probability is a polynomial of total degree at most $k$ in $p,t$. Matching all such moments across priors suffices for identical row laws and hence identical full data laws, including the independent Gaussian noise.

Write $w=p-t^2$. The fourth centered moment of $Y$ is at most $3a^2+6a L^2 w+4L^4w$, since $|B-t|\le2$. Thus taking $L^2 w$ and $L^4 w$ sufficiently small makes every row admissible. All signs below are independent fair signs unless otherwise specified.

### One column

Take $t=0$, $p=1/4$ under the null and $p=1/4\pm1/8$ under the alternative. Use small fixed $L>0$. The first moments match, the mean is zero, and $v$ is constant under the null with positive fixed variance across the alternative prior.

### Two columns

The earlier [shifted lower bound](shifted.md) allowed unequal variances under both priors. For a testing bound the null must be exactly homogeneous. Leave a small amount of randomness even on rows with large shifts so the noise variance stays constant.

For $0<E\le n$ put

$$
L=(n/E)^{1/6},\qquad q=c L^{-4},\quad z=q/2,\quad
\pi=\frac{z^2}{1-q},\quad m=q+z^2,\quad s^2=(1-q)z^2-z^4
$$

with sufficiently small fixed $0<c\le1/8$.

* Null. With probability $\pi$ take $p=1,\ t=\pm\sqrt{1-q}$. Otherwise take $p=q,\ t=0$.
* Alternative. Take $p=m\pm s,\ t=\pm z$ with independent signs.

Here $s\le z$, $m-s\ge z$ and $m+s\le2q$. The null has $w=q$ exactly. The alternative has $w=q\pm s$, so $L^4w\le2c$ and the fourth-moment check applies. Both priors have $\mathbb E p=m$, $\operatorname{Var}p=s^2$, $\mathbb E t^2=z^2$ and $\mathbb E t=\mathbb E pt=0$, as required for two draws. The common expected energy is $nL^2 z^2=c^2 E/4$. The variance of $v$ across the alternative prior is

$$
\Delta=L^4 s^2\asymp (E/n)^{2/3}.
$$

### Three columns

Use $p=1/4$ and small fixed $L>0$. Put $d=1/64$ and $\pi=c E/n$ for $0<E\le n$ and small fixed $c>0$.

* Null. Take $t=\pm\sqrt{\pi d}$.
* Alternative. With probability $\pi$ take $t=\pm\sqrt d$, and otherwise $t=0$.

All odd powers of $t$ have zero expectation. The common second moment is $\pi d$, which gives matching through degree three because $p$ is constant. The expected energy is $L^2 c d E$. The null variance is constant while the alternative variance varies with

$$
\Delta=\operatorname{Var}(v)=L^4 d^2\pi(1-\pi)\asymp E/n.
$$

### Restricting to deterministic admissible parameters

In each comparison let $v_0$ be the constant null variance. Under the alternative prior $\mathbb E v=v_0$ and $\mathbb E v^2=v_0^2+\Delta$ with $\Delta$ as above, or a fixed positive constant for one column. By boundedness and independence, both $\lambda$ and $\theta$ have variance at most $C/n$ under this prior.

Choose $\epsilon>0$ with $3\epsilon<1-\alpha-\beta$. First choose the small constants so the chance of violating the energy restriction under either prior is at most $\epsilon$ by Markov. For $\Delta\ge A/\sqrt n$, with sufficiently large fixed $A$, the probability that either $|\lambda-v_0|>\Delta/(8b)$ or $|\theta-(v_0^2+\Delta)|>\Delta/4$ is at most $\epsilon$ by Chebyshev. On the good event $H\ge\Delta/2$ and $\theta\ge v_0^2+3\Delta/4$.

Condition the null prior on valid energy and the alternative prior on valid energy and this good event. Conditioning changes the joint law by the excluded probability in total variation, and passing to observations only reduces the distance. Thus the two observation laws are within $3\epsilon$ of each other. Every test has sum of worst errors at least $1-3\epsilon$, and midpoint testing gives squared risk at least a constant times $\Delta^2$. For smaller $\Delta$ the baseline comparisons suffice. For $E>n$ use monotonicity at $E=n$. This proves all entries of the table. $\square$

## 4. Scope and previous work

The repeated observations within a row share a mean and variance. Arbitrarily different factor loadings across measurements would change this experiment. The obstruction uses non-Gaussian errors. With three Gaussian replicates one can use two orthogonal centered contrasts. With two Gaussian replicates the [single contrast result](one-gaussian.md) gives the parametric risk order in the raw experiment.

Unbiased products of cumulants are classical [polykays](https://journal.r-project.org/articles/RJ-2022-033/). Matching moments of latent probabilities under a fixed number of observations is familiar from [learning populations of parameters](https://theory.stanford.edu/~valiant/papers/bernoulli_param.pdf). [Kotekal and Kundu](https://arxiv.org/abs/2310.12424) study heteroskedasticity testing with smooth nuisance functions. The question here is the price of an energy bound on unrestricted means, including the change between two and three measurements and an exactly constant variance under the null. No priority claim is made.

[Exact rational enumeration](check_replicates.py) evaluates every signed three-point word via polynomial expansion, integrating the square roots through even powers. For each of 96 parameter choices per sample count it checks matching, the variance gap and failure of that particular match with one additional draw. The proofs above are by hand.
