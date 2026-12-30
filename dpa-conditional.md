# An exact conditional reference for one exceptional column

**Research draft · 30 December 2026**

[DPA edge](dpa.md) · [Local power](dpa-local.md) · [Implementation](dpa.py) · [Checks](check_dpa.py)

When one column can have a different noise variance, the conditional largest-eigenvalue reference can be simulated in linear time per draw after computing the observed statistic. This also supplies a check on the significance correction to deterministic parallel analysis.

## Null and test

Write $X=[x,Y]$ for $n\ge2$ observations and $p=q+1\ge2$ columns. Specify the exceptional column **in advance**. Under the null $Y$ has iid $N(0,\sigma^2)$ entries for an unknown positive scale and is independent of $x$. The column $x$ may have any law. No means are subtracted. Condition on $x$ and $E=\|Y\|_F^2/n$. Write $s=\|x\|^2/n$.

A left rotation takes the contribution of the first column to $s e_1e_1^\top$ in observation space. Conditional on $E$, the remaining matrix is uniform on the sphere of squared radius $nE$. Hence the conditional reference is the largest eigenvalue of

$$
s e_1e_1^\top+ E\, GG^\top/\|G\|_F^2
$$

for a fresh $n\times q$ standard Gaussian $G$. No assumption about a phase transition or a large dimension is needed. With $B$ independent draws, $(1+\#\{\lambda_{\rm ref}\ge\lambda_{\rm obs}\})/(B+1)$ is a valid conditional p-value by exchangeability. With no ties and $\alpha(B+1)$ integral it has rejection probability exactly $\alpha$. The comparison uses the observed eigenvalue itself. The other column lengths enter only through $E$.

A designated column chosen from the data by taking the largest sample variance need not have this conditional law. The local-power comparison below uses an index fixed before observing the sample. General heterogeneity of the other columns also breaks the sphere argument.

## Bidiagonal simulation

Rotate the first row of $G$ on the right so that all its length lies in the first entry. The remaining rows are still independent standard normals conditionally on that row. Rotate the first column below its first entry on the left, **fixing** $e_1$. Continue on the remaining submatrix. By Gaussian invariance the resulting lower bidiagonal matrix has independent entries

$$
d_i\sim\chi_{q-i+1}\quad(1\le i\le\min(n,q)),\qquad
b_i\sim\chi_{n-i}\quad(1\le i\le\min(n-1,q))
$$

on its diagonal and first subdiagonal. This is the classical [Dumitriu–Edelman reduction](https://arxiv.org/abs/math-ph/0206043) with the orientation chosen to preserve the exceptional direction. Related constructions handle [spiked Wishart matrices](https://arxiv.org/abs/1011.1877).

Set $l=\min(n,q+1)$ and pad $d_l=0$ if $l=q+1$. The nontrivial block of the Gram matrix has diagonal $d_i^2+b_{i-1}^2$ with $b_0=0$ and off-diagonal $d_i b_i$. Scale this block by $E/\sum_i(d_i^2+b_{i-1}^2)$ and add $s$ at the first entry. Its top eigenvalue reaches a given threshold exactly if subtracting the block from that threshold times identity fails positive definiteness. Check successive tridiagonal elimination pivots until a nonpositive pivot occurs or the list ends. This costs $O(l)$ per reference. Finite precision can affect near ties.

```python
import numpy as np
from dpa import conditional_pvalue

rng = np.random.default_rng(726)
x = rng.standard_normal((80, 60))
x[:, 0] *= 2
t = (x*x).mean(axis=0)
observed = np.linalg.norm(x, ord=2)**2/len(x)
print(conditional_pvalue(*x.shape, t[0], t[1:].sum(), observed,
                         rng=rng, draws=199))
```

## Link with the isolated-column correction

Under the [local alternatives](dpa-local.md) with $D=I$, $\theta>\sqrt\gamma$ and $\sqrt n\,\delta\to c$, $s=t+O_{\mathbb P}(n^{-1/2})$ for $t=1+\theta$, and $E/q=1+O_{\mathbb P}(n^{-1})$. The same bounds hold at the matched Gaussian null with first variance $1+\theta(1-\delta)$. The conditional reference, centered at $\rho_n(s)$ and multiplied by $\sqrt n$, converges in law in probability to

$$
N(0,2t^2A(1-A)),\qquad
\rho_n(s)=s+\frac{q}{n}\frac{s}{s-1},\qquad A=1-\gamma/\theta^2 .
$$

Indeed $nE/\|G\|_F^2=1+O_{\mathbb P}(n^{-1})$ in joint probability. The norm of $GG^\top/n$ is bounded in probability, so replacing the reference background by that matrix costs $o_{\mathbb P}(n^{-1/2})$. The fixed-length law (5) and convex secant argument in the [DPA proof](dpa.md) apply for the fresh $G$ with $a=e_1$. After subtracting $\rho_n(s)$ the leading term depends only on $G$. For each fixed tolerance, the conditional probability of a large scaled remainder vanishes in probability by Markov's inequality applied to that conditional probability. The limit has a strictly increasing continuous distribution, hence the reference quantile agrees with (6) up to $o_{\mathbb P}(n^{-1/2})$. The same holds for simulated quantiles with $B\to\infty$ by conditional binomial concentration. The limit does not cover a fixed Monte Carlo count.

In the [direct experiment](simulate_dpa.py) at $n=p=256$ using 199 references and 5% size, this rule rejected 108, 99 and 106 times out of 2,000 for the white, critical-axis and isolated-axis nulls. On the local alternatives it rejected 900 times out of 2,000. The asymptotic significance correction rejected 741 times and the sum of squared correlations 1,126 times there. The exact reference uses more structure than the correlation test.
