# When an almost absent second loading changes the problem

**Research draft · 30 December 2026**

[Power envelope](power.md) · [Cost of adaptation](adaptation.md) · [Frame and integral checks](check_adaptation.py)

With two columns, a two-sided test of their standardized inner product attains the best limiting worst-case power at **every fixed positive** loading threshold on the local scale. Does it do so uniformly as the threshold ranges all the way down to zero?

There are designs where **no test** has this property. A strong first loading can hide in a change of nuisance variance. Heteroskedasticity in the other column can then *reduce* the variance of the standardized inner product. This creates a lower-tail alternative competing with the usual upper-tail comparison. The issue is the order of the supremum and limit, even with Gaussian errors.

## 1. Statement

Use the [two-column model](power.md) with $0<a<b$, $M\ge3b^2$, known rank-$r$ residual projection $P=UU^\top$ and level $0<\alpha<1$. The variance bounds apply to independent raw entries. We may work with $U^\top Y$, since it determines $Y$. Denote the two residual-coordinate columns by $X,Y'$ in this note. The means are two multiples of a common unknown unit vector in $\mathbb R^r$.

For $\delta>0$ require **both** loading magnitudes to be at least $\sqrt{b\delta}\,r^{1/4}$. Let $p_r(\phi,\delta)$ be the infimum of rejection probability over those alternatives and admissible noise. With $z=\Phi^{-1}(1-\alpha/2)$ and $Z\sim N(0,1)$, the fixed-target power envelope is $\beta(\delta)=\Pr(|Z+\delta|>z)$. Define

$$
R_r(\phi)=\sup_{\delta>0}\{\beta(\delta)-p_r(\phi,\delta)\}.
$$

**Theorem.** There is a deterministic sequence of designs, even with $n=r^3$ rows, for which every sequence of tests of uniform asymptotic size at most $\alpha$ satisfies $\liminf_r R_r(\phi_r)>0$. The same obstruction holds with the simpler full sign frame below. The alternatives used in the proof have Gaussian noise and two nonzero loadings.

A quantitative bound uses $0<\epsilon\le(b-a)/3$, $\tau=b-a$, $d=b-\epsilon$, $\gamma=\epsilon e^{-1/2}$ and any fixed $\delta>0$. Put

$$
\kappa=1-\frac{\tau\gamma}{bd},\quad
\nu=\delta\sqrt{b/d},\quad
A=\frac{e^{-\nu^2/2}\nu^2\kappa^{3/2}}{1-\kappa},\quad
\alpha_\kappa=2\Phi(-z/\sqrt\kappa).
$$

For the designs constructed with this $\epsilon$ we have

$$
\liminf_r R_r(\phi_r)\ \ge\
\frac{\beta(\delta)-\beta(\nu)+A(\alpha-\alpha_\kappa)}{1+A}. \tag{1}
$$

The bound is positive for sufficiently small fixed $\epsilon$ at every fixed $\delta>0$. For example, with $a=1/3,b=1,\epsilon=0.2,\delta=0.67,\alpha=0.05$, the bound evaluates to about **0.00586** in probability, or **0.586 percentage points**. This is a lower bound on loss. We do not determine the sharp unrestricted uniform loss.

## 2. A frame realizing a hidden variance reduction

First use $n=2^r$ and take as rows of $U$ all sign vectors $\sigma\in\{-1,1\}^r$ divided by $\sqrt n$. The columns are orthonormal. For a unit vector $u$ set

$$
C(u)=\prod_j\cos u_j,\qquad
v_\sigma(u)=d+\epsilon\{\cos(\sigma^\top u)-C(u)\}.
$$

These raw variances lie between $b-3\epsilon$ and $b$, since $0<C(u)\le1$. The corresponding covariance in residual coordinates is

$$
\Sigma(u)=U^\top\operatorname{diag}(v(u))U
=dI-\epsilon C(u)\left(ww^\top-\operatorname{diag}(w_j^2)\right),
\quad w_j=\tan u_j .
$$

Indeed the diagonal perturbation is zero by averaging signs. For $j\ne k$, averaging $\sigma_j\sigma_k\cos(\sigma^\top u)$ gives $-\sin u_j\sin u_k\prod_{l\ne j,k}\cos u_l$ by multiplying complex exponentials.

For uniform $u$ on the sphere, $\|u\|_\infty\to0$ in probability by the normalized Gaussian representation. Therefore $\log C(u)=-1/2+O(\sum_j u_j^4)$, $\|w-u\|\to0$ and $\sum_j w_j^4\to0$ in probability. It follows that

$$
\|\Sigma(u)-(dI-\gamma uu^\top)\|_F\longrightarrow0
\quad\text{in probability}.
$$

All eigenvalues stay bounded above and away from zero. The Gaussian laws with the same mean and these covariances have total variation tending to zero in mean over $u$. In fact the Gaussian relative entropy is at most a constant times the squared Frobenius difference, by bounding $x-1-\log x$ on a compact positive interval after whitening. Apply Pinsker and boundedness of total variation.

**Polynomial row count.** Alternatively sample $n=r^3$ independent random sign rows scaled by $1/\sqrt n$ to form $G$. Set $R=G^\top G$. For every fixed $u$ the entrywise variance bound gives

$$
\mathbb E_G\|R-I\|_F^2\le r^2/n,\qquad
\mathbb E_G\|G^\top\operatorname{diag}(v(u)) G-\Sigma(u)\|_F^2\le b^2r^2/n .
$$

Average the second bound over $u$. Choose a deterministic realization where the sum of the first squared error and the spherical average of the second is at most $(1+b^2)r^2/n$. For large $r$ the matrix $R$ is invertible. Use $U=G R^{-1/2}$ and assign each original row its same variance $v_\sigma(u)$. Whitening changes the covariance by $o(1)$ in Frobenius norm since $\|R^{-1/2}-I\|_F=o(1)$ and the unwhitened covariance has operator norm at most $b\|R\|$. Thus the approximation above still holds for a random direction. The design is fixed before sampling any alternative. It need not approximate every direction uniformly.

## 3. Two priors under a common null

Choose as null $Q$ independent Gaussian columns $X\sim N(0,bI)$ and $Y'\sim N(0,dI)$. Write

$$
Z_r=\frac{X^\top Y'}{\sqrt{rbd}}\Rightarrow N(0,1).
$$

### The usual local alternative

Use the [Gaussian common-vector prior](power.md) at the fixed target $\delta$. Draw a centered isotropic Gaussian vector of coordinate variance $(b\delta+r^{-1/4})/\sqrt r$, use it as first mean and choose either sign for the second mean with equal probabilities. Reduce each raw variance from its null value by that coordinate variance. This is admissible eventually since $d>a$. The norm constraint holds with probability tending to one by the chi-square variance. Before conditioning on this constraint the two standardized columns have correlation $\pm(\nu+o(1))/\sqrt r$. The likelihood ratio under $Q$ is

$$
L_{1r}=e^{-\nu^2/2}\cosh(\nu Z_r)+o_Q(1)
$$

by the expansion in Section 4 of the power proof. Conditioning costs $o(1)$ in total variation.

### The unbalanced alternative

Draw $g\sim N(0,\tau I)$ and put $u=g/\|g\|$. Give the first column mean $g$ and raw noise variance $a$. Give the second column mean $r^{-1}u$ and raw noise variances $v_\sigma(u)$ from Section 2. Conditional on $g$, all raw errors are independent Gaussian. The construction is a prior on deterministic signal and variance pairs. It requires no data-dependent choice of design or noise. Both loadings reach the target

$$
\delta_r=\frac{1}{b r^{5/2}}
$$

with probability tending to one, since the required loading equals $1/r$. As before, condition on success at negligible cost. For evaluating the marginal distribution, one can also drop the second mean, at total variation cost $O(1/r)$, and replace its covariance by $dI-\gamma uu^\top$ at cost $o(1)$ by Section 2. The actual prior uses the **nonzero** second mean and the raw independent noise.

The first column still has exactly its null marginal before conditioning. In the simplified experiment the conditional likelihood factor for the second column given $g$ is
$\ell_v(u^\top Y'/\sqrt d)$ with

$$
\ell_v(t)=v^{-1/2}\exp\left[-(1/v-1)t^2/2\right],
\qquad v=1-\gamma/d.
$$

To compute the joint likelihood ratio, average this factor under the posterior
$g\mid X\sim N((\tau/b)X,\tau(1-\tau/b)I)$. In this integration under $Q$, $Y'$ is independent of $(X,g)$. We may replace $u$ by $g/\sqrt{r\tau}$ with $o(1)$ error in mean absolute likelihood. The function $\ell_v$ is Lipschitz and the expected squared difference of the two scalar arguments is

$$
\mathbb E\left(1-\|g\|/\sqrt{r\tau}\right)^2\le 2/r .
$$

Conditional on $X,Y'$, the new scalar is normal with mean $\sqrt{\tau/b}\,Z_r$ and variance $(1-\tau/b)\|Y'\|^2/(rd)$. Replace that variance by its limit $1-\tau/b$ by coupling with the same standard normal and using Lipschitz continuity. For $p=\tau/b$ and standard normal $N$, completing the square gives

$$
\mathbb E_N \ell_v(\sqrt p\,z_0+\sqrt{1-p}\,N)
=\ell_{1-p(1-v)}(z_0).
$$

Thus the second marginal likelihood ratio is $L_{2r}=\ell_\kappa(Z_r)+o_{L^1(Q)}(1)$, including the negligible changes of law. The local and unbalanced likelihood ratios have a joint limit driven by the **same scalar**. In the second limit that scalar has a narrower Gaussian law under the alternative.

## 4. A quantitative conflict

For any test, its two prior powers are at least $\beta(\delta)-R_r$ and $\beta(\delta_r)-R_r$ after conditioning. The second benchmark tends to $\alpha$. Weight the two powers by $1,A$ respectively. Under $Q$ the corresponding weighted likelihood ratio converges to

$$
F(Z)=e^{-\nu^2/2}\cosh(\nu Z)+A\ell_\kappa(Z).
$$

For $x>0$ the derivative of the first term is at least $e^{-\nu^2/2}\nu^2 x$ and the derivative of the other is at least $-A(1-\kappa)\kappa^{-3/2} x$. The chosen $A$ cancels these bounds. The first is strict, so the optimal Gaussian decision for this weighted problem rejects at $|Z|>z$.

In detail, if $F_r$ denotes the weighted likelihood ratio, $\mathbb E_Q F_r=1+A$ and

$$
\mathbb E_Q[\phi_r F_r]\le F(z)\mathbb E_Q\phi_r+
1+A-\mathbb E_Q\min(F_r,F(z)).
$$

Bounded continuous convergence gives the limiting upper bound $\beta(\nu)+A\alpha_\kappa$. Comparing with the lower bound on the weighted powers proves (1).

Finally as $\epsilon\downarrow0$, $\nu\to\delta$, $\kappa\to1$ and
$(\alpha-\alpha_\kappa)/(1-\kappa)\to z\varphi(z)$, where $\varphi$ is the standard normal density. The numerator in (1) tends to $e^{-\delta^2/2}\delta^2 z\varphi(z)>0$. Choose a sufficiently small **fixed** $\epsilon$ before taking the rank limit. $\square$

## Scope and checks

The numerical lower bound follows from normal CDFs in [check_adaptation.py](check_adaptation.py). That script checks the cosine-frame identity by exact rational arithmetic on circle points in dimensions two through eight and independently integrates the posterior likelihood identity at five arguments. These checks supplement the hand proof. The result uses enough rows to approximate a direction-dependent variance profile. The [positive design result](uniform.md) includes the identity projection. The subsequent [design theorem](design.md) settles the boundary for zero uniform loss, including all $n=o(r^2)$, with [smaller counterexamples](frames.md) at the quadratic scale. This comparison uses the **fixed-target** benchmark and does not invalidate the [fixed-target theorem](power.md).
