# One Gaussian vector with few low residual leverages

**Hand proof · 30 December 2026**

[At half leverage](half-leverage.md) · [Model and earlier bound](one-gaussian.md) · [Sparse basis audit](sparse-audit.md) · [Test](leverage_test.py) · [Checks](check_leverage.py)

Dobriban, Su, Yang and Zhang [ask about testing heteroskedasticity using squared projections](https://arxiv.org/pdf/1807.00347#page=19). Here is a result for the identifiable part of that question. Heterogeneous raw variances can produce a spherical residual. The test targets the covariance **after** projection and permits any deterministic projection.

## 1. Statement

Let $U^\top U=I_r$ in $n$ rows, $P=UU^\top$, $p=n-r$, $n\ge r\ge8$. Observe one centered Gaussian vector in basis coordinates with covariance
$$
\Sigma=U^\top\operatorname{diag}(v)U,\qquad 0<a\le v_i\le b,\qquad a<b.
$$
Write $\lambda=\operatorname{tr}\Sigma/r$, $S=\Sigma-\lambda I$, $M=\|S\|_F^2$ and $H=M/r$. Test $H=0$ at any unknown common scale. Fix positive size and miss budgets $\alpha,\beta$ with $\alpha+\beta<1$. Put $h_i=P_{ii}$ and fix $1/2<\tau<1$, for example $2/3$. Let
$$
L=\sum_{i:h_i\le\tau}h_i.
$$

**Theorem.** A design-dependent test has size at most $\alpha$ and miss probability at most $\beta$ for
$$
H\ge C\frac{\sqrt r+L^{3/4}}r.
\tag{1}
$$
The constant depends only on the two error budgets, $a,b,\tau$. This includes zero rows, singular squared projections, and designs in which every row has low residual leverage. The test needs neither the variance bounds nor the alternative separation. It also works on the normalized difference of two independent observations with arbitrary common mean.

Since $\sum h_i=r$ and $\sum(1-h_i)=p$, we have $L\le\min(r,\tau p/(1-\tau))$. Thus a sufficient rate over **unrestricted designs** is
$$
r^{-1/2}+\min(p,r)^{3/4}/r.
$$
In particular the worst-design rate is **exactly of order $r^{-1/2}$ when $p=O(r^{2/3})$**, by the [independent swapped-pair lower bound](polar-audit.md) with identity and zero padding. For $r^{2/3}\ll p\ll r$ this improves the earlier upper bound $r^{-1/2}+\min(p/r,r^{-1/4})$. There is still a gap to the general lower bound $r^{-1/2}+\min(p^{7/13}/r,r^{-3/10})$. At $p\gtrsim r$ the new worst-design guarantee retains the old order $r^{-1/4}$.

The design bound can apply much longer. For example, take any equal-diagonal residual projection with $r/n>\tau$. Then $L=0$, even for $p$ proportional to $r$. This is a sufficient separation for that design. The lower bound above concerns the worst design.

## 2. Separate the well-conditioned part of the squared projection

Drop zero rows and use $u_i$ for the column vector obtained by transposing row $i$ of $U$. Define
$$
A=P\circ P,\quad D=\operatorname{diag}(h),\quad R=D^{-1}A,\quad
d=v-\lambda\mathbf1,\qquad k_i=u_i^\top S u_i/h_i .
$$
Here $\circ$ is entrywise multiplication. Then $R$ is stochastic with diagonal $h$, $DR=R^\top D$, $k=Rd$ and
$$
M=d^\top A d=\sum_i h_i d_i k_i .
$$
Let $G=\{i:h_i>\tau\}$ and $B$ be the other retained indices. On $G$ write $R_{GG}=D_G+O$, where $O$ is nonnegative with zero diagonal. We use $D_G$ for the corresponding principal matrix. With $\delta=2\tau-1>0$, $R_{GG}$ is self-adjoint in the $h$-weighted inner product and bounded below there by $\delta I$. This follows by bounding each off-diagonal product from below with the negative half-sum of squares and using the row sums. Define
$$
f_B=\mathbf1,\qquad f_G=(D_G-O)^{-1} R_{GB}\mathbf1.
\tag{2}
$$
Omit empty blocks. The Neumann series converges since $\|D_G^{-1}O\|_\infty\le(1-\tau)/\tau<1$ in the maximum row sum norm. It gives the entrywise bounds
$$
|R_{GG}^{-1}|\le (D_G-O)^{-1},\qquad 0\le f_G\le\mathbf1
$$
using $(D_G-O)\mathbf1=2h_G-\mathbf1+R_{GB}\mathbf1$. By weighted symmetry,
$$
\delta\sum_G h_i f_i
\le\langle (D_G-O)\mathbf1,f_G\rangle_h
=\langle\mathbf1,R_{GB}\mathbf1\rangle_h\le L.
$$
Hence $J=\sum_i h_i f_i^{4/3}\le (1+1/\delta)L$. In particular the influence of the low-leverage coordinates on the remaining equations is charged to their **total residual leverage**.

Solve $d_G=R_{GG}^{-1} k_G-R_{GG}^{-1}R_{GB}d_B$. The absolute value of the second vector is bounded entrywise by $(b-a)f_G$. Substitution gives
$$
M\le \delta^{-1}\sum h_i k_i^2+(b-a)\sum h_i f_i |k_i| .
$$
Use the nonnegative weights
$$
g_i=r^{-1/2}+f_i^{2/3}/\sqrt J,\qquad
Y_g=\sum_i h_i g_i k_i^2 ,
\tag{3}
$$
omitting the second term for $J=0$. Then $\sum h_i g_i^2\le4$. Cauchy–Schwarz gives
$$
\boxed{M\le \delta^{-1}\sqrt r\,Y_g+(b-a)J^{3/4}\sqrt{Y_g}.}
\tag{4}
$$
Indeed $\sum h_i f_i^2/g_i\le J^{3/2}$. The exponent $2/3$ in the weight minimizes $\sum h_i f_i^2/g_i$ at a fixed weighted squared norm for the second term alone, by Hölder. No inversion on the weak block is involved.

**Independent check of the worst-design exponent.** Without any block inversion, $|d_i-k_i|\le(b-a)(1-h_i)$ by stochasticity. Use $f_i=1-h_i$ in (3). Then (4) holds with the first coefficient $\delta^{-1}$ replaced by one and $J\le\min(r,p)$. This simpler proof does not give the zero penalty when all nonzero $h_i>\tau$. It gives a second test with the same worst-design upper bound.

## 3. Observable score and finite-rank control

Given the observation $x$ put $z_i=u_i^\top x/\sqrt{h_i}$ and $\widehat\lambda=\|x\|^2/r$. Use
$$
F_g(t)=\frac13\sum_i h_i g_i (z_i^4-6t z_i^2+3t^2),\qquad
T=F_g(\widehat\lambda)/\widehat\lambda^2.
\tag{5}
$$
Reject for large $T$ calibrated under standard Gaussian $x$, with the same $U$ and weights. The ratio is scale free. Its value at $x=0$ may be set to zero.

Under any admissible profile, $\operatorname{Var}(z_i)=\lambda+k_i\in[a,b]$ and $\mathbb E F_g(\lambda)=Y_g$. The variance is uniformly bounded. Indeed the gradient in $x$ is
$$
\frac43 U^\top\left(\sqrt{h_i}g_i (z_i^3-3\lambda z_i)\right)_i.
$$
Gaussian Poincaré, the contraction by $U^\top$, $\sum h_i g_i^2\le4$ and bounded sixth moments give the claim, even with arbitrarily small positive $h_i$. A covariance calculation is available too. For $c_{ij}=\mathbb E z_i z_j$, the covariance between the two quartic polynomials inside (5), before the factor $1/3$, equals
$$
24c_{ij}^4+72k_i k_j c_{ij}^2 .
$$
Expand each into centered Gaussian Hermite polynomials at its own variance. The same bound follows since $\sum_j h_j c_{ij}^2=u_i^\top\Sigma^2u_i/h_i\le b^2$ and $2g_i g_j\le g_i^2+g_j^2$.

Put $\Delta=\widehat\lambda-\lambda$. Exactly,
$$
F_g(\widehat\lambda)-F_g(\lambda)
=-2\Delta\sum_i h_i g_i(z_i^2-\lambda)+\Delta^2\sum_i h_i g_i .
$$
We have $\mathbb E\Delta^2\le2b^2/r$ and $\sum h_i g_i\le2\sqrt r$. The expected absolute value of the sum in the linear term is at most $4b\sqrt r$ by the triangle inequality. Thus for any fixed failure probability the difference between $F_g(\widehat\lambda)$ and $Y_g$ is bounded by a constant outside an event of that probability, uniformly. No independence of the scale estimate is used.

Under the null $Y_g=0$, and $\widehat\lambda\ge a/2$ with arbitrarily high fixed probability for large $r$. Thus any fixed upper null quantile is bounded uniformly. Under the alternative $\widehat\lambda\le2b$ with equally high probability. By (4), a large enough constant in (1) forces $Y_g$ above any fixed threshold. This proves power. Bounded $H$ lets us absorb finitely many small ranks into the constant. The [plus-one simulation rank argument](pair-sphericity.md) applies with $N+1\ge 2/\alpha$ for $N$ simulations. The true null law is used throughout, so the test has size at most $\alpha$ at every rank.

## 4. A power loss from ignoring leverage

Take an even $p\to\infty$ with $p/r\to0$. Use $r-p$ singleton coordinates and $p/2$ independent two-dimensional blocks. Each block has four rows, in the order
$$
\frac1{\sqrt2}(\cos\theta,\ \pm\sin\theta),\qquad
\frac1{\sqrt2}(\sin\theta,\ \pm\cos\theta).
$$
Their outer products sum to the identity, so $n=r+p$. Take singleton variances one and use $1+\eta,1-\eta,1+\eta,1-\eta$ in each block for fixed $0<\eta<1$, with bounds allowing these variances. Write $s=\sin(2\theta)$, with $\theta\to0$. Then $\lambda=1$, each block covariance has unit diagonal and correlation $\eta s$, and $M=p\eta^2s^2$. The four directional variances are $1\pm\eta s^2$, two of each. All block leverages are $1/2$, so (2) gives $f=1$ there and zero on singletons.

Compare (3) with the baseline $g_i=1/\sqrt r$ everywhere, using (5) with exact null quantiles for each. Let $\nu_p=\sqrt p\,\eta^2s^4$. At $\nu_p\to\nu<\infty$ the limiting powers are
$$
\text{baseline}\ \longrightarrow\ \alpha,\qquad
\text{weighted}\ \longrightarrow\
\Phi\left(\Phi^{-1}(\alpha)+\frac{\sqrt3}{4}\nu\right).
$$
If $\nu_p\to\infty$ and $\nu_p\sqrt{p/r}\to0$, the powers tend to $\alpha$ and one, respectively. For instance one can take $p\asymp r^{2/3}$ and $\nu_p=\log p$.

Indeed, first use the true scale. The singleton part of the baseline converges to $N(0,8/3)$ by the ordinary CLT for $(Z^4-6Z^2+3)/3$. Write $A_p$ for the block part with weights $1/\sqrt p$. Its mean is $\nu_p$ and $A_p-\nu_p$ converges independently to $N(0,8/3)$. As $\theta\to0$ each unnormalized block approaches the sum of two independent copies of that same polynomial, since each direction occurs twice with half weight. Gaussian moments are continuous here, and uniformly bounded fourth moments give Lyapunov's condition across blocks. The baseline uses $\sqrt{p/r}\,A_p$ and the weighted test uses $(1+\sqrt{p/r})A_p$. In both cases the sum multiplying $\Delta$ in Section 3 has mean zero by the opposite directional shifts, and variance $O(1)$ by the squared covariance bound there. The scale substitution thus costs $o_P(1)$ even after division by $\widehat\lambda^2$ since $\nu_p=O(\sqrt p)$. The same limits with zero shifts give the null quantiles. This comparison concerns two specified tests. A test specialized to these blocks can exploit the known locations and structure, so it supplies no minimax converse.

## 5. Direct precedent and checks

If all positive leverages are equal, $g$ is constant for either scheme. With $n_0$ nonzero rows and $e=Ux$, elementary expansion gives
$$
T=\frac{rg}{3}\left(\frac{n_0\sum e_i^4}{(\sum e_i^2)^2}-3\right).
$$
Thus the ordering is **exactly** that of the coefficient of variation statistic of [Li and Yao](https://arxiv.org/pdf/1510.00097#page=7) and [Bai, Pan and Yin](https://arxiv.org/pdf/1603.03830v1#page=3) on the retained rows. The [public R implementation](https://github.com/cran/skedastic/blob/489e72dc16de0b65bf631083554c89ab254b7e5d/R/li_yao.R) uses the centered squared residuals divided by their squared mean. In this case only calibration and analysis can differ. The squared projection and the half-leverage dominance condition are well established in [Cattaneo, Jansson and Newey](https://arxiv.org/pdf/1507.02493#page=9) and [Dobriban et al.](https://arxiv.org/pdf/1807.00347). The proposed steps here are the partial inversion, propagation of weights and uniform separation bound for projected sphericity. Priority remains unresolved. [Kotekal and Kundu](https://arxiv.org/abs/2310.12424) study minimax testing with smoothness and fixed nonparametric regression design points, a different model.

[Code](leverage_test.py) evaluates (5) in basis coordinates. The default uses (2) and requires a dense solve. The direct option uses the row norms alone for the weights.

```python
import numpy as np
from leverage_test import score, pvalue

rng = np.random.default_rng(42)
u = np.linalg.qr(rng.normal(size=(28, 20)))[0]
x = rng.standard_normal(20)
print(score(x, u), pvalue(x, u, rng=rng, draws=199))
```

[Reproducible checks](check_leverage.py) include exact arithmetic, integration of quartic products by Gaussian quadrature, the equal-leverage reduction, singular cases and simulation ranks. They do not prove the uniform rates.
