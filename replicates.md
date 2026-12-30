# Testing for spherical noise after projection

**Research draft · 30 December 2026**

[Two-column starting point](overlap.md) · [One to four replicates](small-samples.md) · [One Gaussian contrast](one-gaussian.md) · [Code](replicates.py) · [Checks](check_replicates.py) · [Simulations](simulate_replicates.py)

Suppose several measurements share a signal and a pattern of unequal noise variances. We fit nuisance effects by a **known linear projection**. Can we tell whether the noise remaining after that fit has the same variance in every direction? We derive a minimax separation rate with three regimes. The number of original rows matters even when the residual dimension is fixed.

Four independent replicates suffice to remove an arbitrary shared signal. With just three, a [matched mixture](small-samples.md) prevents even consistent sphericity testing in the fourth-moment model. With Gaussian noise the situation changes. We also give a conditional rotation test that allows unknown scale differences across replicates.

## 1. Model and results

Observe $k$ columns $Y_j=\mu+P X_j$, with $P=UU^\top$ a known rank-$r$ orthogonal projection in $n$ rows, $U^\top U=I_r$, and $P\mu=\mu$. All raw entries are independent, centered and have fourth moment at most $M$. Suppose initially $\operatorname{Var}X_{ij}=v_i\in[a,b]$, with $0<a<b$ and $M\ge3b^2$. The entry laws can vary. Define

$$
\Sigma=U^\top\operatorname{diag}(v)U,\qquad
\lambda=\operatorname{tr}(\Sigma)/r,\qquad
\theta=\operatorname{tr}(\Sigma^2)/r,\qquad
H=\theta-\lambda^2=\|\Sigma-\lambda I_r\|_F^2/r .
$$

Thus $\theta$ is the per-dimension variance of the inner product of two independent noise columns. Our testing target $H$ is the **mean squared deviation of the residual covariance eigenvalues**. A scalar $\Sigma$ can arise even with unequal raw variances. For example, after removing each pair mean only the average variance in each pair matters.

**Theorem.** Consider either $k\ge4$ with arbitrary common mean, or $k\ge2$ with known zero mean. For $n\ge r\ge8$ put

$$
\rho=\min\left\{\frac{\sqrt n}{r k},\ (r k^2)^{-1/3},\ \frac1k\right\}.
$$

Over all known designs of these dimensions and admissible laws,

* The minimax separation in $H$ for testing $H=0$ is of order $\rho$.
* The minimax mean squared error for estimating $\theta$ is of order $(rk)^{-1}+\rho^2$.

For testing fix any positive error budgets $\alpha,\beta$ with $\alpha+\beta<1$. A test has size at most $\alpha$ and miss probability at most $\beta$ for $H\ge C\rho$. No such test works for all $H\ge c\rho$ with sufficiently small $c>0$. Constants can depend on the fixed model bounds and budgets. The test can use $P$. The worst case ranges over $P$. At the separation rate the **Frobenius distance** is of order $\sqrt{r\rho}$.

For $k\le r$ the first regime extends to $n=(rk^2)^{1/3}r$, then the rate stops changing with $n$. For $k\ge r$ the transition occurs at $n=r^2$ and the final regime gives the familiar distance $\sqrt{r/k}$. The testing result also holds with unknown bounded column multipliers as specified in Section 3.

**PCA interpretation.** This is a diagnostic for residual anisotropy when genuine independent replicates are available. For instance, a single bounded eigenvalue perturbation gives $H=O(1/r)$, often below the separation guarantee. A nonrejection cannot certify the spectral edge needed for deterministic parallel analysis.

## 2. A statistic using the projection

Use $t=k$ columns directly when centered. Otherwise form $t=\lfloor k/2\rfloor$ disjoint contrasts $Z_j=(Y_{2j-1}-Y_{2j})/\sqrt2$. In either case these are independent projected noise columns. Each raw contrast has fourth moment at most $M/2+3b^2/2\le M$ by independence. Write $h_i=P_{ii}$, $D=\operatorname{diag}(h)$ and omit indices with zero leverage. Use

$$
B=D^{-1/2}(P\circ P)D^{-1/2},\qquad
e=\sqrt{h/r},\quad Q=I-ee^\top,\quad
K=(1+\rho)(B+\rho I)^{-1},\quad f_j=D^{-1/2}Z_j^{\circ2}.
$$

All square roots of vectors are entrywise. Define

$$
T(C)=\frac{1}{rt(t-1)}\sum_{j\ne l} f_j^\top C f_l,\qquad
\widehat\theta=T(K),\qquad W=T(QKQ),\qquad
d=\operatorname{tr}((QBK)^2).
$$

For a fourth-moment bound test, reject when

$$
W>\frac M r\sqrt{\frac{2d}{\alpha t(t-1)}} . \tag{1}
$$

This finite-sample cutoff can be quite conservative. See Section 3 for sharper calibration under symmetry.

### Bias and effective dimension

Let $w=D^{1/2}v$. By [the squared-residual calculation](overlap.md), $0\preceq B\preceq I$, $Be=e$, $\operatorname{tr}B=r$, $\mathbb E f_j=Bw$, and $\operatorname{Cov}f_j\preceq M B$. For the last bound, a linear functional of $f_j$ is a quadratic form in centered independent entries with symmetric matrix $P\operatorname{diag}(D^{-1/2}x)P$. Its variance is bounded by $M$ times the squared Frobenius norm $x^\top Bx$, since $2b^2\le M$. The matrix $B$ is a Gram matrix of scaled symmetric outer products of rows of $U$, so its rank is at most $r(r+1)/2$.

The target satisfies $r\theta=w^\top B w$ and $rH=w^\top Q B Q w$. The matrices $B,K,Q$ commute and $0\preceq B-BKB\preceq \rho I$, by the eigenvalue formula. Thus

$$
0\le \theta-\mathbb E\widehat\theta\le b^2\rho,\qquad
0\le H-\mathbb E W\le b^2\rho .
$$

Under $H=0$, $B Q w=0$ so the centered feature has zero mean. For an eigenvalue $x\in[0,1]$ of $B$, the squared multiplier of $BK$ is at most $\min(1,x/\rho)$. Hence

$$
d+1=\operatorname{tr}((BK)^2)
\le \min\{n,r/\rho,r(r+1)/2\},\qquad
\frac{d+1}{r^2 k^2}\le \rho^2 .
$$

For the second inequality use the respective bound for whichever of the three terms defines $\rho$.

### Variance

Write $f_j=Bw+\epsilon_j$. The linear part of $W$ is $2\sum_j \epsilon_j^\top QKQB w/(rt)$. Its variance is at most $4M H/(rt)$ using $0\preceq BK\preceq I$. For the quadratic part only an unordered pair repeated twice can contribute to the variance, and its covariance with the linear part vanishes. For each pair, the expected squared bilinear form is at most $M^2d$ by applying the covariance bound twice inside the trace. Consequently

$$
\operatorname{Var}W\le\frac{4M H}{rt}+\frac{2M^2 d}{r^2 t(t-1)} .
$$

The same bound for $\widehat\theta$ uses $\theta,d+1$. This proves the estimation upper bound since $t\asymp k$ and $t\ge2$. Chebyshev proves size for (1). For $H\ge C\rho$, the mean exceeds the cutoff by at least $H/2$ for large enough $C$. Since $\rho\ge1/(rk)$, the miss probability is bounded by a constant times $1/C+1/C^2$. This proves the testing upper bound.

## 3. Unequal column scales and conditional rotations

Allow $\operatorname{Var}X_{ij}=v_i c_j$ with fixed $0<c_-\le c_j\le c_+$ and $c_-\le1\le c_+$. Take $M\ge3(b c_+)^2$. The hypothesis still concerns $H$ for the common profile. Its zero set is invariant to rescaling and bounded scale ambiguity changes separation by at most constants. The estimation theorem for $\theta$ requires a specified scale and is asserted only in the equal-scale model.

The contrast multipliers $s_j$ are the original multipliers or the averages in their pairs. The covariance bound on $f_j$ is unchanged. The mean is $s_j B w$. The expected value of $W$ is multiplied by the average of $s_j s_l$ over distinct indices, at least $c_-^2$. The linear variance bound picks up at most $c_+^2$ since the coefficient of $\epsilon_j$ contains the average of the other multipliers. Thus (1) retains its guarantees. The lower bound uses unit multipliers.

**Conditional calibration.** Assume under the null that given their lengths, nonzero contrasts in residual coordinates have independent uniform directions. This holds under spherical Gaussian noise in those coordinates even with unequal column scales. Generate $N$ independent references by replacing each $Z_j$ by $\|Z_j\|U V_j$ with $V_j$ uniform on the unit sphere in dimension $r$, independently for each contrast and reference. Use

$$
p=\frac{1+\#\{W_{\rm ref}\ge W_{\rm obs}\}}{N+1}.
$$

Reject at $p\le\alpha$. Exchangeability conditional on the lengths gives finite-sample size at most $\alpha$, including ties. Sphericity of the covariance alone does not justify this calibration.

**Power.** This test attains the same separation rate for $N+1\ge 2/\alpha$, even when the alternatives satisfy only the independence and moment conditions above. For a uniform unit vector the fourth moments are given by the three pairwise Kronecker products divided by $r(r+2)$, as follows by factoring a standard Gaussian into length and direction. Therefore for $l_j=\|Z_j\|^2/r$, the reference feature has conditional mean $l_j\sqrt r\,e$ and covariance

$$
2l_j^2\frac r{r+2}\, Q B Q .
$$

It follows that the conditional reference mean of $W$ is zero and its second moment is at most

$$
\frac{8d}{r^2t^2(t-1)^2}\sum_{j\ne l}l_j^2 l_l^2 .
$$

Each $\mathbb E l_j^2$ is bounded by the moment assumptions and distinct columns are independent. Thus the unconditional second moment is $O(\rho^2)$ even under the alternative. With high probability $W_{\rm obs}\ge c_-^2 H/2$ for $H\ge C\rho$, by the variance bound. On this event failure to reject requires at least $\alpha N/2$ references above that deterministic threshold. Markov's inequality for their count bounds this additional probability by $O(\rho^2/(\alpha H^2))$. This proves the claim without requiring independence between the observed score and its reference cutoffs.

**Other Gaussian options.** With equal scales one can simulate entire independent standard Gaussian data sets, comparing $W$ divided by $(t^{-1}\sum l_j)^2$. This also controls size by exchangeability of the scale-free statistic. For Gaussian noise with common profile, three replicates with arbitrary common mean suffice for the theorem. Two orthogonal contrasts perpendicular to the constant vector are independent Gaussian samples. This reduction can fail for non-Gaussian errors.

## 4. Lower bound uniform in the number of replicates

We extend the [two-sample block construction](overlap.md) to growing $k$. The main issue is a likelihood moment with exponent $k$. A bound using the worst possible log likelihood inside the exponential would deteriorate with $k$.

### Gaussian blocks

Put $v_0=(a+b)/2$. On one block use the $2s^2$ rows of a $2s$-column basis

$$
u_{ij,\eta}=(e_i+\eta e_{s+j})/\sqrt{2s},\qquad
1\le i,j\le s,\quad \eta\in\{-1,1\}.
$$

Summing the outer products gives identity. Use independent centered Gaussian entries with variances $v_0$ under the null and $v_0(1+\delta\eta X_{ij})$ under the alternative. Here $X$ is an $s\times s$ fair sign matrix drawn once for the block, shared by all columns. The covariance in basis coordinates divided by $v_0$ is $I+L_X$ with

$$
L_X=\frac\delta s\begin{pmatrix}0&X\\X^\top&0\end{pmatrix},\qquad
\operatorname{tr}L_X=0,\quad\|L_X\|_F^2=2\delta^2,\quad \|L_X\|_{\rm op}\le\delta .
$$

Take $\delta\le1/4$. For an independent copy $Y$ of $X$, Gaussian integration gives the second moment of the mixture likelihood ratio under the null,

$$
\mathbb E\det(I-L_XL_Y)^{-k/2}
=\mathbb E\det(I-\gamma XY^\top)^{-k},\qquad \gamma=\delta^2/s^2.
$$

Indeed the one-sample precision in the integral is $(I+L_X)^{-1}+(I+L_Y)^{-1}-I\succ0$. Multiplying on the left by $I+L_X$ and on the right by $I+L_Y$ gives $I-L_X L_Y$. Its two diagonal blocks have equal determinants by transposition and the identity $\det(I-AB)=\det(I-BA)$.

### Controlling the growing exponent

Fix $Y$, set $J=I-\gamma XY^\top$ and $R=-\log\det J$. The determinant stays positive by continuity since $\|\gamma XY^\top\|_{\rm op}\le\delta^2$. Two facts avoid a trace series.

1. $\mathbb E_X e^{-R}=1$ by multilinearity of the determinant in the independent rows of $J$, whose mean is $I$.
2. With $X^{ij}$ denoting one sign flip,
   $$
   \sum_{ij}|R(X)-R(X^{ij})|^2\le16\delta^4/s^2=:D_0 .
   $$
   Indeed $G=\nabla_X R=\gamma J^{-\top}Y$ has Frobenius norm at most $\delta^2/[s(1-\delta^2)]$. The rank-one determinant formula gives ratio $1+2X_{ij}G_{ij}$ after the flip. The perturbation is at most $2/15$ in absolute value. The change in log determinant is bounded by $3|G_{ij}|$, proving the inequality.

Let $\psi(t)=\log\mathbb E_X e^{tR}$. Applying the cube variance inequality to $e^{tR/2}$ gives

$$
e^{\psi(t)}-e^{2\psi(t/2)}
\le (t^2D_0/8)e^{\psi(t)} .
$$

In detail, variance is at most one quarter of the summed expected squared flip differences, by independent-coordinate variance decomposition. The squared exponential difference is at most $(t^2/4)(e^{tR}+e^{tR'})|R-R'|^2$. Interchange each pair of cube neighbors and apply fact 2. For $t^2D_0\le4$ this gives $\psi(t)\le 2\psi(t/2)+t^2 D_0/4$. Iterating toward zero yields $\psi(t)\le t\mathbb E_X R+t^2 D_0/2$. Apply this first at $-1$ using fact 1, then at $k$. Thus

$$
\mathbb E_X\det J^{-k}\le\exp(16 k^2\delta^4/s^2)
\quad\text{if}\quad k^2D_0\le4 .
$$

The bound is uniform in $Y$. It also supplies a shorter route to the fixed-sample rate.

### Packing blocks and separating the targets

Choose
$$
s=\left\lfloor\min\{n/r,(rk^2)^{1/3},r/2\}\right\rfloor,\quad
m=\lfloor r/(2s)\rfloor,\quad \delta^4=\epsilon\,s^3/(rk^2).
$$

Take $m$ independent blocks, fill $r-2sm$ remaining dimensions by identity rows and pad by zero rows to reach $n$. This uses $r+2s(s-1)m\le rs\le n$ rows before padding. All additional variances are $v_0$. Choose a small fixed $\epsilon>0$ to ensure the variance bounds, $\delta\le1/4$ and $k^2D_0=16\epsilon s/r\le4$. The full second moment is at most $\exp(8\epsilon)$. Hence total variation is at most $\sqrt{\exp(8\epsilon)-1}/2$, which can be made smaller than $1-\alpha-\beta$.

All alternatives have $\lambda=v_0$ and their common increase in both $\theta$ and $H$ is

$$
2m v_0^2\delta^2/r\asymp\frac{\sqrt{s}}{\sqrt r\,k}\asymp\rho .
$$

Testing the null against the mixture now proves the separation lower bound. Thresholding an estimator at the midpoint gives the $\rho^2$ risk lower bound. For the other risk term compare two scalar Gaussian variances $v_0$ and $v_0+c/\sqrt{rk}$ with $c$ small. The relative entropy over $rk$ scalar observations is $O(c^2)$ by Taylor expansion and the squared-variance targets differ by order $1/\sqrt{rk}$. Pinsker and midpoint testing give the required lower bound. $\square$

## 5. Evidence, limitations and related work

[Exact checks](check_replicates.py) enumerate block determinants through $s=3$, including growing powers. [Simulation code](simulate_replicates.py) compares the design-aware statistic with the full symmetric-matrix analogue that replaces each feature by $Z_j Z_j^\top$ in residual coordinates and subtracts its scalar part. Both use the same disjoint contrasts and divide by the squared average energy. For $r=96,k=16$, Gaussian noise, common mean of norm 20 and nominal 5%, there were 19,999 shared calibration data sets per design and 4,000 new trials per cell. The alternatives use diagonal variances $1\pm0.45$ in equal numbers or the blocks above with $\delta=0.45$ and fixed signs.

| Design | $H$ | Null rejections, design / full | Alternative rejections, design / full |
| --- | ---: | ---: | ---: |
| Identity | 0.2025 | 190 / 211 | 3,948 / 777 |
| Blocks of side 2 | 0.10125 | 216 / 206 | 2,221 / 378 |
| Blocks of side 4 | 0.050625 | 223 / 204 | 757 / 303 |

The null standard deviations of unscaled $W$ agreed within 8% with $\sqrt{8d/[r^2 t(t-1)]}$ at variance one. The full statistic uses dimension $r(r+1)/2-1$ instead of $d$. These are comparisons to a specific unstructured test. The conservative bound (1) with $M=7$ already gives 0.601 on the identity design, above every possible population $H$ for $v_i\in[0.5,1.5]$.

With unequal column scales at $r=32,k=16$, four columns had variance multiplier 3 and the other twelve had multiplier $1/3$. With 99 fresh references per trial and 2,000 trials at 5%, independent rotations rejected **99** times under the Gaussian null. Incorrectly simulating equal scales gave **263**. On the alternating-variance alternative they rejected 660 and 1,064 times respectively. The second count comes from a miscalibrated test.

```python
import numpy as np
from replicates import ReplicateNoise

rng = np.random.default_rng(2026)
test = ReplicateNoise(np.eye(32), 16)
data = rng.normal(size=(32, 16))
print(test.estimates(data))
print(test.rotation_pvalue(data, rng=rng, draws=199))
```

The method builds on [Dobriban et al.](https://arxiv.org/abs/1807.00347) for squared projections. [Chen, Zhang and Zhong](https://www.stt.msu.edu/users/pszhong/Chen-Zhang-Zhong-2010-JASA.pdf) use trace statistics for sphericity and identity. [Cai and Ma](https://arxiv.org/abs/1205.4219) treat minimax identity testing in Frobenius distance. [Butucea and Zgheib](https://arxiv.org/abs/1506.01557) exploit Toeplitz structure with repeated observations. [Tests of linear covariance structure](https://doi.org/10.1214/18-AOS1779) and [high-dimensional sign tests](https://arxiv.org/abs/1311.3118) are related. Our structural restriction is on the alternatives too, through the known compression of bounded diagonal profiles. The main question is the transition across the three dimensions $n,r,k$. These are hand proofs. Priority remains open.
