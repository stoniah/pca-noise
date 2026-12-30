# How well can two residual columns determine their cross-product variance?

**Research draft · 30 December 2026**

[Sign-flip application](residual-test.md) · [Estimator](overlap.py) · [Exact checks](check_overlap.py) · [Literature and log](research/log/2026-12-30.md)

Suppose regression removes most of the available degrees of freedom before PCA. The remaining columns have correlated rows. To calibrate their inner product we need its noise variance. Can we recover that variance from just two residual columns, even when individual error variances are unidentifiable?

The answer depends on the number of rows $n$ and residual degrees of freedom $r$. We give a worst-design minimax result, a regularized estimator and a matching family of projections. The estimator uses the squared-residual identity behind [Dobriban, Su, Yang and Zhang's Hadamard estimator](https://arxiv.org/abs/1807.00347).

## 1. Statistical experiment and result

The statistician knows an orthogonal projection $P=P^\top=P^2$ of rank $r$ on $\mathbb R^n$ and observes **only**

$$
y=Px,\qquad z=Pw .
$$

All $2n$ raw entries are independent, centered and have variances $v_i=\mathbb E x_i^2$ and $u_i=\mathbb E w_i^2$ in $[1/2,3/2]$. Their fourth moments are at most 7. These constants give a concrete class containing the Gaussian subfamily used below. Arbitrary deterministic means in the null space of $P$ disappear. The projection is fixed independently of the noise.

Write $A=P\circ P$ for the entrywise square. Our target is

$$
\theta=\frac{\operatorname{Var}(y^\top z)}{r}
=\frac{\operatorname{tr}(\operatorname{Cov}(y)\operatorname{Cov}(z))}{r}
=\frac{v^\top A u}{r}.
$$

Independence gives the trace identity and $P^2=P$ gives the last equality. The entries of $A$ sum to $r$, so $1/4\le\theta\le9/4$.

**Theorem 1 (worst-design risk).** For $n\ge r\ge8$, up to universal positive constants,

$$
\inf_{\widehat\theta(P,y,z)}
\ \sup_{\substack{P\text{ of rank }r\\\text{admissible laws}}}
\mathbb E(\widehat\theta-\theta)^2
\ \asymp\ \min\left(\frac{n}{r^2},r^{-2/3}\right).
$$

The lower bound holds already for Gaussian errors with the same unknown variance profile in both columns. The upper bound allows the profiles to differ.

| Regime | Worst-case root mean squared error |
| --- | --- |
| $n$ proportional to $r$ | Order $r^{-1/2}$ |
| $r\le n\le r^{4/3}$ | Order $\sqrt n/r$ |
| $n\ge r^{4/3}$ | Order $r^{-1/3}$ |

The projection is available to the estimator. This is a supremum over projections of the specified rank. Some fixed projections permit faster rates. The observation restriction matters. With both raw columns available, the normalized bilinear form of their squared entries through $A$ already has mean $\theta$ and variance $O(1/r)$, by independence, bounded fourth moments and the row sums of $A$.

**Relation to earlier work.** [Cattaneo, Jansson and Newey](https://arxiv.org/abs/1507.02493) and [Dobriban et al.](https://arxiv.org/abs/1807.00347) study regression uncertainty with many covariates and unequal variances. [Chen](https://arxiv.org/abs/2610.41722) studies identification from projected covariance information. The target here is bilinear in two unknown variance profiles and uses exactly the residual-space covariance. The proof combines a regularized quadratic-functional calculation, related in method to [Butucea and Méziani](https://arxiv.org/abs/0902.2309), with a Gaussian mixture lower bound of the kind used in [covariance testing](https://arxiv.org/abs/1205.4219). The specific question is how the worst rate changes with both observation count and residual rank. Priority is unconfirmed.

## 2. Upper bound via normalized squared residuals

Let $h_i=P_{ii}$ and $D=\operatorname{diag}(h)$. Delete rows and columns with $h_i=0$ in the following calculations. They vanish because $\sum_j P_{ij}^2=h_i$. The working matrix and observations are

$$
B=D^{-1/2} A D^{-1/2},\qquad f=D^{-1/2}y^{\circ2},\qquad g=D^{-1/2}z^{\circ2}.
$$

The matrix $B$ is positive semidefinite by the Schur product theorem. It is similar to the row-stochastic matrix $D^{-1}A$, so $0\preceq B\preceq I$. Its diagonal is $h$, whence $\operatorname{tr}B=r$. With $a=D^{1/2}v$ and $b=D^{1/2}u$,

$$
\mathbb E f=Ba,\qquad \mathbb E g=Bb,\qquad
r\theta=a^\top B b,\qquad \max(\|a\|^2,\|b\|^2)\le9r/4 .
$$

The means follow from the familiar identity $\mathbb E y^{\circ2}=Av$. We will also use

$$
\operatorname{Cov}(f)\preceq 7B,\qquad
\operatorname{Cov}(g)\preceq 7B.
\tag{1}
$$

To see this, for any real vector $t$ write $t^\top f=x^\top C x$ with $C=P\operatorname{diag}(D^{-1/2}t)P$. Independence and zero means give

$$
\operatorname{Var}(x^\top Cx)=
\sum_i C_{ii}^2\operatorname{Var}(x_i^2)
+4\sum_{i<j} C_{ij}^2 v_i v_j
\le7\|C\|_F^2=7t^\top B t .
$$

The last equality expands the trace and uses idempotence. The same calculation works for $g$.

### An unbiased benchmark

The statistic $r^{-1}f^\top B^+ g$ is unbiased by $BB^+B=B$, even if $B$ is singular. Its variance is at most a constant times $(r+\operatorname{rank} B)/r^2$, by the calculation below with the inverse restricted to the positive eigenspace. The covariance bound (1) cancels the small eigenvalues. The remaining problem is how many directions contribute noise. An exact pseudoinverse can also be numerically delicate.

### A single estimator for both regimes

Set

$$
\tau=\min(\sqrt n/r,r^{-1/3}),\qquad
K=(1+\tau)(B+\tau I)^{-1},\qquad
\widehat\theta=\operatorname{clip}_{[1/4,9/4]}(f^\top K g/r).
$$

Clipping cannot increase the squared loss. The factor $1+\tau$ preserves the mode $B\sqrt h=\sqrt h$. In particular, before clipping the estimate is unbiased if either variance profile is constant. Equivalently, on the retained rows this estimator before clipping is

$$
\frac{1+\tau}{r}(y^{\circ2})^\top(A+\tau D)^{-1}z^{\circ2}.
$$

The diagonal scaling of the penalty is important. In normalized coordinates the trace is exactly the residual rank.

**Bias.** In an eigendirection of $B$ with eigenvalue $\lambda\in[0,1]$, the multiplier of $B-BKB$ is $\tau\lambda(1-\lambda)/(\lambda+\tau)\le\tau$. Therefore the absolute bias before clipping is at most $9\tau/4$.

**Variance.** Put $F=\operatorname{Cov}(f)$ and $G=\operatorname{Cov}(g)$. Independence between columns makes the three centered terms in the bilinear expansion pairwise uncorrelated. Thus

$$
\operatorname{Var}(f^\top K g)
= a^\top B K G K B a+b^\top B K F K B b+\operatorname{tr}(K F K G).
$$

Let $H=BK$. Then $0\preceq H\preceq I$. By (1) the first two terms total at most $7(a^\top B a+b^\top B b)\le 63r/2$. Applying (1) twice inside the trace gives at most $49\operatorname{tr}(H^2)$. The same bounds hold for $K=B^+$, in which case $H$ is a projection. For the regularized choice,

$$
\left(\frac{(1+\tau)\lambda}{\lambda+\tau}\right)^2
\le \min(1,\lambda/\tau)
\quad\Longrightarrow\quad
\operatorname{tr}(H^2)\le\min(n,r/\tau).
$$

Here $\tau\le1$ and $(\lambda+\tau)^2\ge4\lambda\tau$. Dividing by $r^2$ and adding the squared bias yields $O(\min(n/r^2,r^{-2/3}))$, as claimed.

## 3. Lower bound via a family of projections

The main design issue is to hide many unknown covariance directions in **diagonal** noise profiles. We use pairs of raw coordinates with opposite variance perturbations. After projection each pair changes one off-diagonal entry and keeps the marginal variances in residual coordinates fixed.

### 3.1. One block

For an integer $s\ge1$ form a $2s^2$ by $2s$ matrix $U$ with rows

$$
\frac{e_i+\eta e_{s+j}}{\sqrt{2s}},
\qquad 1\le i,j\le s,\quad \eta\in\lbrace-1,1\rbrace .
$$

The rows give $U^\top U=I$ by cancellation. Use $P_0=UU^\top$. Each residual is equivalent to observing its $2s$ coordinates in the basis $U$, since the two representations recover each other exactly.

Under the null take raw Gaussian variances one. Under a fixed alternative choose an $s\times s$ sign matrix $\Xi$ and set the raw variances in **both** columns to $1+\delta\eta\Xi_{ij}$, with $0<\delta\le1/2$. They are admissible and all entries remain independent for this fixed parameter. The two compressed observations are independent Gaussians of covariance

$$
I+L,\qquad
L=\frac{\delta}{s}
\begin{pmatrix}0&\Xi\\ \Xi^\top&0\end{pmatrix}.
$$

Indeed each pair contributes $\delta\Xi_{ij}/s$ to the corresponding cross entry. We have $\|L\|_{\rm op}\le\delta$, $\|L\|_F^2=2\delta^2$, and the unnormalized target on this block increases from $2s$ to $\operatorname{tr}[(I+L)^2]=2s+2\delta^2$. The increase is independent of the signs.

### 3.2. One-block mixture bound

Use independent fair signs in $\Xi$ as a prior. This is a mixture over valid parameters, with the same parameter shared by the two samples. Let $\mathbb P_0$ be the null law and $\overline{\mathbb P}$ the mixture. We show

$$
\chi^2(\overline{\mathbb P},\mathbb P_0)\le16\delta^4/s^2.
\tag{2}
$$

Let $L'$ be an independent copy of $L$, and put $M=LL'$. Gaussian integration of two likelihood ratios gives

$$
1+\chi^2=\mathbb E\det(I-M)^{-1}.
$$

For one sample the determinant exponent is $-1/2$. In the density integral the precision is $(I+L)^{-1}+(I+L')^{-1}-I$, positive definite since $2/(1+\delta)>1$. Multiplying this precision on the left by $I+L$ and on the right by $I+L'$ gives $I-LL'$. The two independent observations double the exponent.

The product $M$ need not be symmetric. Its operator norm is at most $\delta^2$. The real log of the integrand is

$$
T=\sum_{k\ge1}\operatorname{tr}(M^k)/k .
$$

This follows, for instance, by integrating the derivative of $-\log\det(I-tM)$ from zero to one. The determinant stays positive by continuity and invertibility. From $|\operatorname{tr}(M^k)|\le \|L\|_F\|L'\|_F\|M\|_{\rm op}^{k-1}$ we get $|T|\le 2\delta^2/(1-\delta^2)\le2/3$.

The cancellations we need are

$$
\mathbb E\operatorname{tr}M=0,\quad
\mathbb E(\operatorname{tr}M)^2=4\delta^4/s^2,\quad
\mathbb E\operatorname{tr}(M^2)=2\delta^4/s^2 .
$$

The first trace is $2\delta^2/s^2$ times the sum of $s^2$ independent signs. For the last identity, in the first block the unscaled trace expands into $\sum_{i,j,k,\ell}\Xi_{ik}\Xi'_{jk}\Xi_{j\ell}\Xi'_{i\ell}$. Only $i=j,k=\ell$ survive. The second block contributes equally. Keeping this signed expectation is essential. Bounding the second trace by the squared Frobenius norm would lose a factor $s$.

Also $\mathbb E L^2=(\delta^2/s)I$ and $\mathbb E L^4=((2s-1)\delta^4/s^3)I$. For the fourth power, sign symmetry cancels off-diagonals and a row of $\Xi\Xi^\top$ has expected squared length $s^2+(s-1)s$. Hence

$$
\mathbb E\|M\|_F^2=2\delta^4/s,\qquad
\mathbb E\|M^2\|_F^2\le\mathbb E\operatorname{tr}(L^4 L'^4)\le 8\delta^8/s^3 .
$$

For the inequality, apply Frobenius Cauchy–Schwarz to $\operatorname{tr}(M^\top M M M^\top)$, obtaining $\operatorname{tr}((M^\top M)^2)=\operatorname{tr}((L^2L'^2)^2)$. This is at most $\|L^2 L'^2\|_F^2$. Independence yields the stated expectation.

For $k\ge3$, $|\operatorname{tr}(M^k)|\le\|M\|_F\|M^2\|_F\delta^{2(k-3)}$. Summing and taking expectations gives

$$
\mathbb E T\le \frac{\delta^4}{s^2}+
\frac{4\delta^6}{(1-\delta^2)s^2}.
$$

Moreover $|T-\operatorname{tr}M|\le\sqrt{2s}\|M^2\|_F/(1-\delta^2)$, so

$$
\mathbb E T^2\le \frac{8\delta^4}{s^2}+
\frac{32\delta^8}{(1-\delta^2)^2s^2}.
$$

For $|T|\le2/3$, $e^T\le1+T+T^2$. Substitution gives (2).

### 3.3. Fit the blocks into any dimensions

Choose

$$
s=\lfloor\min(n/r,r^{1/3})\rfloor,\quad
m=\lfloor r/(2s)\rfloor,\quad
\delta^4=s^3/(256r).
$$

Use $m$ independent blocks and an identity block of size $r-2sm$. This consumes $r+2s(s-1)m\le rs\le n$ rows. Pad with a zero projection if necessary. Use unit raw variances for all extra coordinates. All blocks together have rank $r$, and $0<\delta\le1/4$.

Draw the sign parameters independently across blocks. The full squared likelihood ratio has null expectation at most

$$
(1+16\delta^4/s^2)^m\le\exp(16m\delta^4/s^2)\le e^{1/32}.
$$

Total variation between null and mixture is at most $\tfrac12\sqrt{e^{1/32}-1}<1/2$. The two target values are separated by $\Delta=2m\delta^2/r$. Since $m\ge r/(4s)$,

$$
\Delta^2\ge s/(1024r)\ge
\frac{1}{2048}\min(n/r^2,r^{-2/3}).
$$

Thresholding any estimate at the midpoint gives a test. Each wrong decision incurs squared loss at least $\Delta^2/4$, and the sum of the two testing errors is at least one minus total variation. The maximum risk over admissible parameters is at least the average of null risk and mixture risk. This proves the claimed lower bound. $\square$

## 4. Reproduction and limits

[check_overlap.py](check_overlap.py) verifies the block construction in rational arithmetic and computes the one-block chi-square divergence exactly at $\delta=1/4$ for $s=1,2,3$. Simultaneous signed row and column switches of both sign matrices fix the first row and column of the first matrix positive without changing the trace or determinant. This leaves 2, 32 and 8,192 representative pairs respectively. The checks include integer dimensions and padding for ranks 8 through 512.

[overlap.py](overlap.py) implements the upper bound with dense linear algebra. [simulate_overlap.py](simulate_overlap.py) checks Gaussian means and variances on a singular design and illustrates [the sign-flip application](residual-test.md). For an independent check, the rational script also compares predicted and enumerated means of the estimator and squared inner product over 512 asymmetric two-point outcomes. The principal rate is a hand proof. Enumeration verifies special cases and carries no claim of formalization. The lower bound concerns variance estimation from two projected columns. It does not lower-bound testing risk or the error of every PCA procedure.
