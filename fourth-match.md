# How much does fourth-moment uncertainty cost?

**Research draft · 30 December 2026**

[Sparse frame rate](sparse-frames.md) · [Quartic statistic](pair-sphericity.md) · [Reproducible checks](check_fourth.py)

The testing rate can survive non-Gaussian noise even when the Gaussian reference distribution fails badly. We quantify both effects.

## Model and rate

Use the [one-vector model](sparse-frames.md), with independent centered $z_i$ of variances $v_i\in[a,b]$, $0<a<b$, and $\mathbb E z_i^8\le B v_i^4$ for a fixed $B\ge105$. Allow asymmetry and different distributions across rows. The known orthonormal basis $U$ has at most a fixed $s\ge2$ nonzeros per row. Write $u_i$ for its rows as column vectors, $A=U^{\circ2}$, $h_i=u_i^{\circ2}$ and

$$
\kappa_i=\mathbb E z_i^4-3v_i^2,\qquad
K=A^\top\operatorname{diag}(\kappa)A=\sum_i\kappa_i h_i h_i^\top .
$$

Assume a known tolerance $\|K\|_F\le L$ under both hypotheses. Only this contraction of the fourth cumulants is restricted. For $n\ge r\ge8$ let $R$ be the worst-design minimax separation in $H=\|\Sigma-\lambda I\|_F^2/r$, with $\Sigma=U^\top\operatorname{diag}(v)U$ and $\lambda=\operatorname{tr}(\Sigma)/r$. Put $p=n-r$, $t=1+L$. Then

$$
\begin{aligned}
R &\gtrsim \min\{1,\ t/\sqrt r+\min(p^{7/13}/r,r^{-3/10})\},\\
R &\lesssim \min\{1,\ t/\sqrt r+\min(p^{7/13}t^{12/13}/r,r^{-3/10}t^{3/5})\}.
\end{aligned} \tag{1}
$$

The constants can depend on $s,a,b,B$ and the fixed positive size and miss budgets $\alpha,\beta$ with $\alpha+\beta<1$. In particular,

* **For bounded $L$ the sharp Gaussian rate survives**, including when every raw fourth moment matches the Gaussian one. This covers $\max_i|\kappa_i|=O(1/\sqrt r)$ since all row and column sums of $A$ are at most one, giving $\|A\|_{\rm op}\le1$ and $\|K\|_F\le\sqrt r\max_i|\kappa_i|$.
* For $p\le r^{13/14}t^{1/7}$ the order is $\min(1,t/\sqrt r)$, even for growing $L$. For the restriction $\max_i|\kappa_i|\le\delta$ in place of the matrix condition, both bounds apply with $L=\delta\sqrt r$.
* With unrestricted fourth cumulants, consistency fails even at some fixed positive distance. The upper cap one just uses $H\le(b-a)^2$ and permits a vacuous threshold. There is a gap for growing $L$ in the many-row regime.

## Upper bound with a conservative cutoff

Use the [statistic and notation of Section 4](pair-sphericity.md). For a prespecified positive semidefinite weight $C$ of Frobenius norm one set $d=\operatorname{diag} C$, $q_l=x^{\circ2}-l\mathbf1$ and

$$
T(l)=q_l^\top C q_l-4l\,d^\top q_l-2l^2\operatorname{tr}C,\qquad
\widehat\lambda=\|x\|^2/r .
$$

Write $S=\Sigma-\lambda I$, $W=S^{\circ2}$, $u=\operatorname{diag} S$, $D=u^\top C u$. Independence gives $\operatorname{Cov}(x^{\circ2})=2\Sigma^{\circ2}+K$ by expanding fourth moments, hence

$$
\mathbb E T(\lambda)=D+2\langle C,W\rangle+\langle C,K\rangle,\qquad
|\langle C,K\rangle|\le L.
$$

The covariance of $x^{\circ2}$ has uniformly bounded operator norm. Indeed $\Sigma^{\circ2}$ is a compression of $\Sigma\otimes\Sigma$, and $\|K\|_{\rm op}\le\max_i|\kappa_i|$ is bounded in terms of $b,B$ even when $L$ grows.

### Why skewness does not destroy the variance bound

We claim $\operatorname{Var}T(\lambda)\le c_{b,B}(1+D)$. Expand this polynomial of degree four in the independent variables $g_i=z_i/\sqrt{v_i}$ using products of normalized probabilists' Hermite polynomials. As a *polynomial identity* this works for the actual variables. The sum of squares of all coefficients except the constant is the matching Gaussian variance, bounded by $c_b(1+D)$ in [the Gaussian proof](pair-sphericity.md).

Center every positive-degree factor under its actual marginal. Products on distinct index supports are then orthogonal by independence. For each nonempty support there are at most $4^4$ degree patterns. Each product has uniformly bounded second moment by independence and the eighth moment assumption. Cauchy–Schwarz within each support thus bounds the variance of the fully centered products by a constant times the Gaussian variance.

It remains to account for the means subtracted from the factors. Degrees one and two already have mean zero. A degree-four factor can only change a constant. A degree-three factor can contribute a nonconstant correction only in a product of degrees three and one. The resulting linear polynomial in the $z_j$ has coefficients

$$
b_j'=4\sum_{i\ne j}\mathbb E z_i^3\,u_j^\top f_i,\qquad
f_i=u_i\circ(C h_i).
$$

Indeed the coefficient of $z_i^3 z_j$ comes from $(x^{\circ2})^\top C x^{\circ2}$, and the cubic Hermite polynomial differs from a normalized cube by a linear term of mean zero. The normalization cancels in this expression.

Allowing all $i$ first, the coefficient vector divided by four is $U\sum_i(\mathbb E z_i^3) f_i$. By Cauchy–Schwarz in each coordinate and $\sum_i U_{ik}^2=1$,

$$
\left\|\sum_i(\mathbb E z_i^3)f_i\right\|^2
\le \max_i|\mathbb E z_i^3|^2 \sum_i\|C h_i\|^2
=\max_i|\mathbb E z_i^3|^2\|CA^\top\|_F^2\le c_{b,B}.
$$

Removing the terms $i=j$ has bounded squared cost as well since $|u_i^\top f_i|\le\|C h_i\|$. Thus the linear correction has bounded variance. Adding the two parts by the squared triangle inequality proves the claim without any symmetry assumption.

### Substitution and choice of weight

The [scale substitution identity](pair-sphericity.md) uses only algebra. The bounded covariance operator gives $\widehat\lambda-\lambda=O_{\mathbb P}(r^{-1/2})$ and fluctuations of $\mathbf1^\top C q_\lambda$ and $d^\top q_\lambda$ of orders at most $\sqrt r$ and one. Their means are bounded by $\sqrt{rD}$ and $2b\sqrt r$ in absolute value. Thus for any fixed failure budget $\eta>0$,

$$
|T(\widehat\lambda)-\mathbb E T(\lambda)|\le c_\eta(1+\sqrt D)
$$

except on a set of probability at most $\eta$, by Chebyshev and a union bound. The constants are uniform. Reject for the **unscaled** $T(\widehat\lambda)>L+c_\alpha$. This is an existence bound for a conservative cutoff. It does not supply a practical critical value.

Under the null $D$ and $W$ both vanish. Under the alternative it suffices to have $\langle C,W\rangle\ge c t$ for a sufficiently large constant $c$, since $D-c_\beta\sqrt D$ is bounded below. In the [sparse frame inequalities](sparse-frames.md), substituting $J\le c t$ bounds the mass by a constant times

$$
\sqrt r\,t+\min\{p^{7/13}t^{12/13},r^{7/10}t^{3/5}\}.
$$

Above that mass, the same convex separation provides the required $C$. This proves the upper bound. With two independent identically distributed measurements sharing an arbitrary mean, the normalized difference has the same variances, half the fourth cumulants and a bounded standardized eighth moment. The upper bound transfers with changed constants, as does the matching Gaussian lower bound for bounded $L$.

## Lower bound from an exact distributional match

The Gaussian subclass gives the [graph and diagonal lower bounds](polar-mixture.md). For the additional term, use $U$ equal to the identity padded by zero rows. Let $v_0=(a+b)/2$ and choose $h>0$ with $h^2$ a small constant times $\min(1,L/\sqrt r)$ when $L>0$. Under a prior on alternatives take $v_i=v_0+h\epsilon_i$ on active rows, with independent fair signs. Conditionally draw independent $z_i=\sqrt{v_i}\xi_i$ where $\xi_i$ is zero with probability $2/3$ and equals each of $\pm\sqrt3$ with probability $1/6$. Its variance is one, fourth moment three and eighth moment 27. Thus every conditional law has $K=0$.

Under a single spherical null use the independent marginal mixtures over these signs. The variances are all $v_0$ and each fourth cumulant is $3h^2$, hence $\|K\|_F=3h^2\sqrt r\le L$. The standardized eighth moment is $27(1+6h^2/v_0^2+h^4/v_0^4)\le105$ for small enough $h$. Choose the same admissible inactive rows under both laws. The observations have identical marginal joint laws. Under the prior $H=h^2(1-\bar\epsilon^2)$ exceeds $h^2/2$ with probability tending to one by Chebyshev. Hence uniform power $1-\beta$ there would violate size for large $r$. Bounded ranks are covered by reducing the constant in the Gaussian lower bound. The same construction meets the coordinatewise restriction when $L=\delta\sqrt r$.

## Matching fourth moments still allows 16.30% size at nominal 5%

Let $U=I_r$, $C=I_r/\sqrt r$ and $x_i$ have independent uniform signs with independent squared magnitudes $Y_i=11$ with probability $1/51$ and $4/5$ otherwise. Here the variance is one, fourth moment three, eighth moment 287.48 and $K=0$. Use $B\ge287.48$ and an interval containing one. The [Gaussian reference score](pair_sphericity.py) reduces to

$$
T(\widehat\lambda)/\widehat\lambda^2
=\sqrt r\left(\overline{Y^2}/\bar Y^2-3\right).
$$

By the central limit theorem and delta method the limiting variance is $\operatorname{Var}(Y^2-6Y)$. It is 24 for squared standard Gaussians and $2(11+4/5-6)^2=67.28$ here, since $Y^2$ is affine in $Y$ on the two atoms. The Gaussian upper 5% quantile therefore gives limiting size

$$
1-\Phi\!\left(\Phi^{-1}(0.95)\sqrt{24/67.28}\right)=0.16295056\ldots
$$

for the ideal reference or with the number of reference draws tending to infinity. This is the familiar higher-moment dependence of sample kurtosis, applied to this test. See [large-sample distributions for moment summaries](https://www.sciencedirect.com/science/article/abs/pii/S0378375804002216) and [Li and Yao on residual heteroskedasticity](https://arxiv.org/abs/1510.00097). The [checks](check_fourth.py) verify the contractions and this example. The rate proofs are by hand. Priority is unresolved.

At ranks 128, 512 and 2,048, the conditional sizes were 10.81%, 13.62% and 12.25% in one seeded check. At each rank we fixed a set of 19,999 Gaussian reference scores, then summed the binomial probabilities of all counts of high atoms giving rejection by the plus-one rank. These are conditional on noisy cutoffs and the count is discrete. Convergence need not look monotone. Reproduce with `python3 -B -c "from check_fourth import numerical; numerical()"` using NumPy and SciPy.
