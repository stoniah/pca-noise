# Detecting a factor concentrated on one coordinate

**Research draft · 30 December 2026**

[DPA fluctuation laws](dpa.md) · [Conditional eigenvalue test](dpa-conditional.md) · [Code](dpa.py) · [Checks](check_dpa.py)

Suppose a factor puts almost all its squared loading on one coordinate. With unknown variances, the part on that coordinate alone could just be noise. How much energy must be present in the other coordinates for the factor to be detectable?

## 1. Sharp power

Observe $n$ independent mean-zero Gaussian rows of dimension $p=q+1$, $q/n\to\gamma\in(0,\infty)$. Designate the first coordinate in advance. Test arbitrary positive diagonal covariance against

$$
\Sigma=D(I+\theta vv^\top)D,\qquad
v=(\sqrt{1-\delta},\sqrt\delta\,u),\qquad \|u\|=1.
$$

Here $D$ is an arbitrary positive diagonal matrix, $\theta>0$ is fixed, $\delta=\delta_n\to0$, and $u\in\mathbb R^q$ is unknown. The parameter $\delta$ measures the fraction of loading energy off the first coordinate **before** the nuisance rescaling. Write $t=1+\theta$.

**Theorem.** For $\sqrt n\,\delta\to c\in[0,\infty)$ and $0<\alpha<1$, the largest attainable limiting worst-case power among tests of asymptotic size at most $\alpha$ uniformly over diagonal nulls is

$$
\boxed{\displaystyle
\bar\Phi(z_{1-\alpha}-h),\qquad h=\frac{\theta^2 c}{t\sqrt{2\gamma}} .}
\tag{1}
$$

The result also holds if one restricts the alternatives to $D=I$ and the null to $\operatorname{diag}(s,1,\ldots,1)$ for unknown $s>0$. The same test works for all $c,\theta$. When $\sqrt n\,\delta\to\infty$ it is consistent uniformly over $u,D$. Thus the critical norm of the loading **outside** the designated coordinate has order $n^{-1/4}$ for fixed $\theta$.

For the smaller model one may identify the coordinate by its sample variance under the alternatives, since it has a fixed gap. The theorem uses a prespecified coordinate. The [unknown-coordinate result](hub.md) gives a separate calibration and power comparison under unrestricted diagonal rescaling.

## 2. A scale-invariant test

Let $x$ be the first column and $Y_j$ the others. Write $r_j=x^\top Y_j/(\|x\|\|Y_j\|)$, with no sample mean subtraction. Use

$$
T=n\sum_{j=1}^q r_j^2,\qquad Z=(T-q)/\sqrt{2q}.
$$

Under any diagonal null, conditional on $x$ the $r_j^2$ are independent $\operatorname{Beta}(1/2,(n-1)/2)$ by spherical symmetry. This gives an exact reference distribution. Each $nr_j^2$ has mean one, variance $2(n-1)/(n+2)$ and bounded third moment by the beta moment formula. Thus $Z\Rightarrow N(0,1)$ under the null.

**Power.** By invariance we may take $D=I$. Represent $x=\sqrt{\theta(1-\delta)}f+e$ and $Y_j=\sqrt{\theta\delta}u_j f+e_j$ with independent standard Gaussian vectors $f,e,e_j$ in $\mathbb R^n$. Given $x,f$, project along $\widehat x=x/\|x\|$ and its orthogonal complement. We obtain independent pairs

$$
B_j=\widehat x^\top Y_j\sim N(m_j,1),\qquad
R_j=\|Y_j\|^2-B_j^2\sim\chi^2_{n-1}(\nu_j)
$$

with independent coordinates within each pair. Here $m_j=\sqrt{\theta\delta}u_j\widehat x^\top f$, $\nu_j=\theta\delta u_j^2(\|f\|^2-(\widehat x^\top f)^2)$. Put $M=n\delta$. By the law of large numbers,

$$
\sum m_j^2=M(\theta^2/t+o_{\mathbb P}(1)),\qquad
\sum \nu_j=O_{\mathbb P}(M).
$$

Consequently $\sum B_j^2$ equals a central chi-square with $q$ degrees of freedom plus $\sum m_j^2+O_{\mathbb P}(\sqrt M)$ by expansion. We claim

$$
T-\sum B_j^2=o_{\mathbb P}(\sqrt n+M). \tag{2}
$$

To see this, put $d_j=(B_j^2+R_j-n)/n$. With probability tending to one $\max_j|d_j|\le1/2$ by chi-square concentration and $\delta\to0$. More precisely $d_j=\theta\delta u_j^2+O_{\mathbb P}(\sqrt{\log n/n})$ uniformly from the marginal column laws. Expanding $(1+d_j)^{-1}$ gives a remainder bounded by $2\sum B_j^2d_j^2=O_{\mathbb P}(\log n+n\delta^2)=o_{\mathbb P}(\sqrt n+M)$.

For the linear term $\sum B_j^2d_j$, first condition on $x,f$ and the $B_j$. The centered contribution from the $R_j$ has variance bounded by

$$
C n^{-2}(n+\sum\nu_j)\sum B_j^4=O_{\mathbb P}(1+M^2/n).
$$

Here $\sum B_j^4=O_{\mathbb P}(n+M^2)$ by conditional expectation. The rest has absolute value at most $n^{-1}\sum B_j^2(B_j^2+1+\nu_j)=O_{\mathbb P}(1+M^2/n)$, using $\sum m_j^2\nu_j\le(\sum m_j^2)(\sum\nu_j)$. Both contributions are negligible since $M=o(n)$. This proves (2). All bounds are uniform over unit $u$. The chi-square limit gives (1) and consistency.

## 3. No test can improve the worst-case limit

Take $D=I$, average $u$ uniformly on the unit sphere, and match the first-column variance $s=1+\theta(1-\delta)$ under the null. The distribution of $x$ agrees exactly. Conditional on $x$, rotate observation space to put $x$ along the first axis. Under the null $Y$ is standard Gaussian. Under the mixture, for fixed $u$, the rows of $Y$ have common covariance $I+buu^\top$ and mean matrix $\mu e_1u^\top$, where

$$
b=\theta\delta/s,\qquad \mu=\theta\sqrt{\delta(1-\delta)}\,\|x\|/s.
$$

These follow by Gaussian conditioning. The rank-one covariance term cannot simply be dropped for a given $u$, because $nb^2$ need not tend to zero. We remove it **after averaging**.

Write $L_b$ for the conditional mixture likelihood ratio and $L_0$ for the same mean mixture with covariance set to identity. Conditional on an auxiliary standard Gaussian vector $g$, the former is a location mixture with mean $(\mu e_1+\sqrt b\,g)u^\top$. Let $r=u^\top u'$ for two independent directions. Gaussian likelihood multiplication and integration give

$$
\begin{aligned}
\mathbb E_{\rm null} L_b^2
 &=\mathbb E_r (1-b^2r^2)^{-n/2}\exp\left(\frac{\mu^2 r}{1-br}\right),\\
\mathbb E_{\rm null} L_b L_0
 &=\mathbb E_r\exp\left(\mu^2r+\tfrac12 b\mu^2r^2\right),\\
\mathbb E_{\rm null} L_0^2&=\mathbb E_r e^{\mu^2 r}.
\end{aligned}
$$

For the first line integrate $\exp(r(\mu e_1+\sqrt b\,g)^\top(\mu e_1+\sqrt b\,g'))$ over independent $g,g'$, diagonalizing into their sum and difference. The integrals are finite for $b<1$, as holds eventually.

On $\|x\|^2\le2tn$, $b=O(n^{-1/2})$, $\mu^2=O(\sqrt n)$. The first two integrands differ from the last by at most $C r^2\exp(C\sqrt n |r|)$. This has expectation $O(1/q)$ by Cauchy–Schwarz. Indeed $\mathbb E r^{2k}=(2k-1)!!/[q(q+2)\cdots(q+2k-2)]$ gives $\mathbb E e^{a\sqrt q r}\le e^{a^2/2}$ by symmetry. Thus the conditional squared $L^2$ distance goes to zero uniformly there. The complement has vanishing probability, so the joint experiments with these two mixture alternatives differ by vanishing total variation.

Finally replace $\|x\|$ in $\mu$ by $\sqrt{ns}$, obtaining $\mu_0$. The mean change is $O_{\mathbb P}(\sqrt\delta)=o_{\mathbb P}(1)$. The Gaussian location total variation bound conditional on $x,u$ justifies this replacement. Now the likelihood ratio depends only on the norm of the first row of the rotated $Y$. It is increasing in that norm, by symmetry of the direction and monotonicity of $\cosh$ on the positive half-line. The most powerful test uses a central chi-square upper quantile and has alternative noncentrality

$$
\mu_0^2=\theta^2\delta(1-\delta)n/s,\qquad
\mu_0^2/\sqrt{2q}\to h.
$$

The noncentral chi-square expansion yields (1). The bound on average power bounds the worst-case power. This proves the theorem, including for the restricted comparison.

## 4. What the top eigenvalue loses

For $D=I$ and $\theta>\sqrt\gamma$ let $A=1-\gamma/\theta^2$. The [corrected DPA comparison](dpa.md) has limiting power

$$
\bar\Phi(z_{1-\alpha}-\sqrt A\,h).
$$

Indeed $1-A=\gamma/\theta^2$ in its normal shift. The [conditional top eigenvalue test](dpa-conditional.md) has the same limit with increasing reference count. The squared ratio of normal shifts is $A$. At $\theta=2,\gamma=1,c=2.1$ the optimal 5% power is about 63.1% versus 52.8% for the calibrated spectral comparison. These eigenvalue procedures require the common background scale. Formula (1) still holds at $\theta=\sqrt\gamma$, whereas in the [critical window](dpa.md) a change $\delta=c/\sqrt n$ leaves the limiting uninflated DPA decision probability unchanged.

The sum of squared correlations is a classical idea. Compare [Rao score tests for complete independence](https://doi.org/10.3150/17-BEJ985), [scale-invariant regression tests](https://arxiv.org/abs/1502.04528), and [high-dimensional regression goodness of fit](https://arxiv.org/abs/0711.2119). The restricted unknown-direction experiment is closely related to dense Gaussian regression. Here conditioning creates both a mean and a covariance perturbation. The mixture comparison and the loss factor address this particular loading model. [Sparse spike detection](https://pmc.ncbi.nlm.nih.gov/articles/PMC4527666/) usually poses a different null. No priority claim is made.
