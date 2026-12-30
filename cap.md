# Estimating noise overlap in the presence of a concentrated factor

**Research draft · 30 December 2026**

[Power theorem](power.md) · [Null estimator](overlap.md) · [Null calibration](multi.md) · [Code](factor.py)

The squared-residual estimator in the null calibration proof can absorb the very signal we want to detect. This note gives a modification that is consistent at the local testing scale, even if a single row carries the entire signal. We cap only the inputs used to fit noise and generate sign references. **The observed inner products use all the original residuals.**

## 1. Three tests on a signal in one row

Take two columns, $P=I_r$, independent standard Gaussian noise and add the same mean vector $r^{1/4} e_1$ to both columns. The cross product divided by $\sqrt r$ tends to $Z+1$, with $Z$ standard normal. At nominal 5% the three limiting rejection probabilities are

| Method | Rejection probability |
| --- | ---: |
| Ordinary exhaustive sign-flip PCA | 5% |
| Gaussian tail using the [usual null fit](residual-test.md) | 3.83% |
| Gaussian tail using the fit below | 17.01% |

For ordinary flips, the signs outside the first row are fair and independent conditional on magnitudes and the first row. The first row signs can be set positive by column switches without changing any singular values. Thus, conditional on magnitudes, observation and reference have the same score distribution. In two columns with continuous independent Gaussian data the $2^{r-1}$ relative row sign classes have distinct absolute cross products almost surely. Any extra equality would impose a nontrivial polynomial identity on the data. The exhaustive test therefore rejects with probability $\lfloor\alpha 2^{r-1}\rfloor/2^{r-1}$ at **any** first-row mean strength. The switch argument extends the size bound to any number of columns and any noise symmetric and independent off that row, as in the [forest case](theory.md).

For $P=I$, the usual fit before clipping is $r^{-1}\sum_i Y_{i1}^2Y_{i2}^2$. The first row contributes a quantity tending to one and all remaining rows together contribute another one. The fitted value thus tends to two, inside the default clipping interval $[1/4,9/4]$. The new fit tends to one by the result below. With $z=\Phi^{-1}(0.975)$ the probabilities for the last two rows are $\Pr(|Z+1|>\sqrt2 z)$ and $\Pr(|Z+1|>z)$. The example is a loss of power under a specific alternative. Both Gaussian tests are calibrated under the corresponding null.

## 2. A capped fit

Let $P=UU^\top$ be a fixed orthogonal projection of rank $r\to\infty$ in $n$ rows. Consider two observed columns
$y=Px+\mu$, $w=Pz+\nu$.
All raw noise entries are independent, centered, with variance profiles $v,u$ in $[a,b]^n$ and fourth moments at most $M$, for fixed $0<a<b<\infty$ and finite $M$. The deterministic shifts lie in the range of $P$ and have norms at most $C_0 r^{1/4}$. With $h_i=P_{ii}$, $D=\operatorname{diag}(h)$ and $A=P\circ P$, use the conventions of the [null estimator](overlap.md). Drop zero rows in inverse powers of $D$. Define

$$
B=D^{-1/2} A D^{-1/2},\qquad
\tau=r^{-1/6},\qquad K=(1+\tau)(B+\tau I)^{-1},\qquad
L=\max(3,r^{1/12}).
$$

Define a smooth cap with Lipschitz first derivative,

$$
g_L(t)=\begin{cases}
t^2 & |t|\le L,\\
2L^2-(2L-|t|)^2 & L<|t|<2L,\\
2L^2 & |t|\ge2L .
\end{cases}
\qquad f_i(y)=\sqrt{h_i}\,g_L(y_i/\sqrt{h_i}).
$$

**Proposition.** The target is the variance of the **noise-only** inner product divided by $r$. Uniformly over these laws, designs and shifts,

$$
\theta=\frac{v^\top A u}{r},\qquad
\widehat\theta=\operatorname{clip}_{[a^2,b^2]}
\left(\frac{f(y)^\top K f(w)}r\right),\qquad
\mathbb E(\widehat\theta-\theta)^2=O(r^{-1/3}).
$$

The implied constant can depend on $a,b,M,C_0$. This bound suffices for the [power theorem](power.md). The [identity projection problem](shifted.md) now has matching minimax bounds with an energy-adaptive estimator. The minimax rate under shifts for general projections remains open. The faster result for the [unshifted experiment](overlap.md) uses a different fit.

### Proof of the bias bound

The matrix $B$ is a positive contraction since $0\preceq A\preceq D$. Put $v_* = D^{1/2}v$ and $u_* = D^{1/2}u$. Their norms are at most $b\sqrt r$. We have

$$
\mathbb E f(y)= Bv_*+\epsilon,\qquad
\|\epsilon\|\le C\sqrt r/L^2+2L\|\mu\|=O(r^{1/3}).
$$

In fact $(Px)_i/\sqrt{h_i}$ has bounded fourth moment by the independent linear form expansion. The expected error from capping its square is at most that fourth moment divided by $L^2$. Without the cap or shift the mean vector is $D^{-1/2}Av=Bv_*$. The shift changes coordinate $i$ by at most $2L|\mu_i|$ since $|g_L'|\le2L$. The same estimates hold for the second column.

Independence gives the product of means in the bilinear expectation. On the spectrum $[0,1]$ of $B$ we have $\|B-BKB\|\le\tau$, $\|BK\|\le1$ and $\|K\|\le2/\tau$ in operator norm. Subtracting $v_*^\top B u_*/r=\theta$ gives absolute bias before clipping at most

$$
C\left(\tau + r^{-1/6}+r^{-1/3}/\tau\right)=O(r^{-1/6}).
$$

### Covariance under projection

A bound on individual variances alone would ignore the dependence of the residual rows. For $F=\operatorname{Cov}(f(y))$ we will show

$$
\|F\|_{\rm op}\le C L^2,\qquad \operatorname{tr}F\le C r .
$$

For the trace, $\mathbb E\|f(Px)\|^2\le C\sum_i h_i=Cr$ by the fourth moments and $0\le g_L(t)\le t^2$. The change due to the shift has squared norm at most $4L^2\|\mu\|^2=O(r)$.

For the operator norm fix a real vector $t$ on the retained rows and set $Q=t^\top f(Px+\mu)$. The derivative in raw coordinate $l$ and a deterministic bound for half its Lipschitz constant in that coordinate are

$$
a_l(x)=\sum_i P_{il}t_i g_L'(y_i/\sqrt{h_i}),
\qquad b_l=\sum_i P_{il}^2 |t_i|/\sqrt{h_i}.
$$

Here $g_L'$ is 2-Lipschitz even at the joins. The projection property and $A^2\preceq A$ give

$$
\sum_l a_l(x)^2\le4L^2\|t\|^2,\qquad
\sum_l b_l^2\le |t|^\top B |t|\le\|t\|^2.
$$

Write $a_l^0$ for the derivative with $x_l$ set to zero. Then $|a_l(x)-a_l^0|\le2b_l|x_l|$. If $x_l'$ is an independent replacement, Taylor expansion of both values at zero bounds the absolute change in $Q$ by

$$
|a_l^0||x_l-x_l'|+b_l(x_l^2+(x_l')^2).
$$

The derivative at zero is independent of the two coordinate values. The Efron–Stein inequality and bounded fourth moments now bound $\operatorname{Var}Q$ by
$C\sum_l(\mathbb E(a_l^0)^2+b_l^2)\le C L^2\|t\|^2$.
This proves the claim without any distributional smoothness of the errors.

### Variance of the fit

Let $G=\operatorname{Cov}(f(w))$ and let $m_y,m_w$ be the two means. By independence the variance of the numerator is

$$
m_y^\top K G K m_y + m_w^\top K F K m_w+\operatorname{tr}(K F K G).
$$

Both mean vectors have squared norm $O(r)$. Use the operator bounds on $K,F,G$ and the trace bound on $G$ to get $O(r L^2/\tau^2)$ in total. Division by $r^2$ gives $O(r^{-1/2})$. Squared bias dominates the bound. Clipping cannot increase the error since $\theta\in[a^2,b^2]$. $\square$

## 3. Protecting the sign reference

For several columns denote the observed residual matrix by $Y$ and set $T=U^\top Y$. In the sign version of the [factor test](power.md) use

$$
t_{ij}=\operatorname{clip}_{[-L,L]}(T_{ij}),\qquad
q_{i,jk}=t_{ij}t_{ik},\quad
W_{jk}=\frac{\sum_i R_{ij}R_{ik}q_{i,jk}}{\sqrt{\sum_i q_{i,jk}^2}},
$$

with independent fair signs per cell and zero for a zero denominator. This second cap is on the reference coordinates. Capping the variance fit alone would still leave a potentially dominant sign weight when one row carries a factor.

**Claim.** With fixed column count, under the null or the same local column norm bounds, the conditional joint law of these upper-triangle entries converges in probability to independent standard normals.

For unshifted, uncapped products the mean sum of squares is at least $ra^2$ and the variance is $O(r)$ by [the reference calculation](residual-test.md). Applying the cap before adding any shifts loses an expected $O(r/L^2)$ in that sum by column independence and bounded fourth moments of each basis coordinate. Under shifts the change of the capped product vector has norm at most $L(\|\mu_j\|+\|\mu_k\|)=o(\sqrt r)$ by the Lipschitz property of clipping and orthonormality. Thus with high probability every denominator is at least a constant times $\sqrt r$. The largest absolute numerator weight is at most $L^2=o(\sqrt r)$. Conditional on the data the rows are independent, centered and have zero covariance between distinct sign pairs. The conditional Lindeberg theorem applied to linear combinations proves the claim.

Even for arbitrarily large shifts the conditional second moment of each reference entry is at most one. This will suffice for consistency against very large loadings.

## Reproduction

[simulate_factor.py](simulate_factor.py) uses 8,000 trials per design at $r=4096$, seed 20261230 and unit Gaussian noise. It compares normal tails at 5% using the two fits and the true noise variance. In the last row the two identical mean vectors have entries $r^{-1/4}$, giving the same norm as the concentrated alternative.

| Mean | Usual fit | Capped fit | Known noise variance |
| --- | ---: | ---: | ---: |
| Zero | 403 | 405 | 405 |
| One row | 346 | 1,224 | 1,367 |
| Spread uniformly | 1,280 | 1,285 | 1,357 |

These are finite-sample counts. The capped fit still loses power compared with the oracle at this rank. Proofs above use asymptotic bounds. The choice of constants is for reproducibility and has no optimality claim.
