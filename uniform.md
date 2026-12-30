# A design condition for uniform adaptation, even at vanishing loadings

**Research draft · 30 December 2026**

[Adaptation criterion](adaptation.md) · [Unbalanced counterexample](imbalance.md) · [Noise estimates](overlap.md)

For some projections the supremum over all positive loading thresholds cannot be taken before the rank limit. Here is a sufficient condition under which it **can**. It covers the identity projection, deletion of rows, and removal of separate within-pair means. The condition allows a singular squared projection. It uses its smallest **positive** normalized eigenvalue.

## 1. Statement and theoretical rule

Use the [factor model and notation](adaptation.md) with $m$ fixed. Set $h_i=P_{ii}$, $D=\operatorname{diag}(h)$ and $B=D^{-1/2}(P\circ P)D^{-1/2}$ after removing zero rows. The trace of $B$ equals $r$ and $0\preceq B\preceq I$. Suppose eventually

$$
\lambda_{\min}^+(B)\ge r^{-1/8}.
$$

**Proposition.** For these designs the optimal asymptotic loss is $R_*$ even with the supremum over **all** $s,t$ inside the rank limit, without any restriction on loading imbalance. In particular with two columns the uniform loss can be zero. A [later construction](design.md) dispenses with the eigenvalue bound and gives an exact two-column criterion.

Use the following modifications to the Gaussian mixture rule in the adaptation note. They are a theoretical construction. The standard [implementation](factor.py) does not apply these extra steps.

1. Reject if any column $y$ satisfies $\|y\|^2>(b+1)r$ or $\sum_i y_i^4/h_i>r^{9/8}$. Under the null these events have probability tending to zero uniformly. Indeed the squared norm has expectation at most $br$ and variance $O(r)$, while the expected fourth-power sum is $O(\sum h_i)=O(r)$.
2. Compute the [capped estimate](cap.md) using $H=r^{1/24}$, $L=\max(3,H)$ and $\tau=H^{-2}$. Also compute the untruncated squared-residual estimate
   $$
   r^{-1}f_j^\top B^+ f_k,\qquad
   f_j=D^{-1/2}Y_j^{\circ2},
   $$
   with the Moore–Penrose inverse. Use the smaller of the two estimates for each edge, clipped to $[a^2,b^2]$.
3. Standardize the original cross products with these estimates. Reject using the limiting Gaussian cutoff for the optimal likelihood mixture. For $m=2$ take the two-sided normal test.

Within-pair demeaning gives blocks of $B$ equal to the averaging matrix on a pair, with nonzero eigenvalue one. Diagonal projections give $B=I$ on retained rows.

## 2. Reduction to bounded cross products

Write $Y_j=PX_j+\mu_j$, $\mu_j=\ell_j u$ with $\|u\|=1$ and $Pu=u$. Reorder the columns by decreasing absolute loading. All arguments below can be applied on further subsequences. If either $\|\mu_1\|/\sqrt r$ or $\sum_i\mu_{1i}^4/(h_i r^{9/8})$ tends to infinity, the corresponding check in step 1 rejects with probability tending to one by the triangle inequality for the ordinary or weighted norm and the null bounds. Otherwise reduce to

$$
|\ell_1|=O(\sqrt r),\qquad \sum_i\mu_{1i}^4/h_i=O(r^{9/8}).
$$

If $|\ell_1\ell_2|/\sqrt r$ diverges, then $|\ell_2|$ diverges and the cross product on edge 12 dominates its noise terms. The mixture score tends to infinity by clipping and coercivity. It remains to study

$$
|\ell_1\ell_2|=O(\sqrt r),\qquad |\ell_j|=O(r^{1/4})\quad(j>1).
$$

The checks in step 1 can only increase power. All estimates and cross products below are analyzed **without conditioning** on passing those checks.

## 3. Why the two fits complement one another

Write $\omega_j$ for the raw variance profile, $a_j=D^{1/2}\omega_j$ and $b_j=D^{-1/2}\mu_j^{\circ2}$. Then $m_j=\mathbb E f_j=Ba_j+b_j$. Moreover $b_j$ belongs to the range of $B$. In fact $B$ is the Gram matrix of $P e_i e_i^\top P/\sqrt{h_i}$ under the Frobenius inner product. The entries of $b_j$ are the inner products of those matrices with $\mu_j\mu_j^\top$. Hence the untruncated estimate in step 2 has mean

$$
V_{jk}+\frac{b_j^\top B^+ b_k}{r},\qquad
V_{jk}=\theta_{jk}+
\frac{\sum_i(\mu_{ji}^2\omega_{ik}+\mu_{ki}^2\omega_{ij})}{r},
$$

where $\theta_{jk}$ is the noise-only variance from [the power proof](power.md). The last term with $B^+$ is nonnegative since all $b_j$ are nonnegative multiples of the same vector. The quantity $V_{jk}$ is the variance of $Y_j^\top Y_k/\sqrt r$.

**Concentration of the untruncated fit.** Let $F_j=\operatorname{Cov}(f_j)$. The noise-only part of the squared vector has covariance bounded by $C B$ as in [the null estimate](overlap.md). The linear term from the shift has covariance bounded by a constant times $\operatorname{diag}(\mu_j/\sqrt h)P\operatorname{diag}(\mu_j/\sqrt h)$. Its trace is $\|\mu_j\|^2$ before that constant and its squared Frobenius norm is $b_j^\top B b_j\le\|b_j\|^2$. The variance inequality for a sum thus gives

$$
\operatorname{tr}F_j=O(r),\qquad
\|F_j\|_{\rm op}\le C(1+\|b_j\|).
$$

We have $\|b_1\|^2=O(r^{9/8})$. For $j>1$, $\|b_j\|^2\le\ell_j^4=O(r)$ because $u_i^2\le h_i$ and $\sum u_i^2=1$. Hence $\|m_1\|^2=O(r^{9/8})$ and the others have squared norms $O(r)$. For $j<k$, the independent bilinear variance expansion bounds the variance of the estimate by

$$
\frac{\|B^+\|^2}{r^2}
\left(\|m_j\|^2\|F_k\|+\|m_k\|^2\|F_j\|+
\operatorname{tr}(F_j)\|F_k\|\right)
=O(r^{-1/8})
$$

using operator norms for matrices. The worst exponent in parentheses is $9/8+1/2$ and $\|B^+\|^2\le r^{1/4}$.

**Concentration of the capped fit.** Even for shifts of norm $O(\sqrt r)$ its squared mean norm and covariance trace are $O(rH^2)$ by Lipschitz continuity of the cap. The covariance operator is $O(H^2)$ by [the same replacement argument](cap.md). Its kernel has norm $O(H^2)$. The variance before clipping is therefore $O(H^8/r)=o(1)$.

* If $|\ell_1|\le r^{3/8}=\sqrt r/H^3$, the capped bias bound is $O(H^{-2})$ as in Section 4 of [the adaptation note](adaptation.md). Also $V_{jk}=\theta_{jk}+o(1)$. Since the untruncated mean is at least $V_{jk}$, the minimum is consistent for $\theta_{jk}$. This includes the null.
* If $|\ell_1|>r^{3/8}$, all products are still $O(\sqrt r)$. For every pair the untruncated fit's extra term satisfies
  $$
  0\le \frac{b_j^\top B^+ b_k}r
  \le \frac{\ell_j^2\ell_k^2}{r}\,
  \frac{r^{1/8}\|b_1\|^2}{\ell_1^4}
  =O(r^{-1/4}).
  $$
  Thus the minimum after clipping concentrates around deterministic values at most $V_{jk}+o(1)$, since $V_{jk}\ge a^2$. The capped estimate alone need not have this property. Both estimates concentrate, so no independence from the cross products is needed.

## 4. Limiting power

Along a further subsequence take limits of the variances, mean cross products divided by $\sqrt r$ and deterministic clipped denominators. The centered cross products in units of $\sqrt r$ converge jointly to independent normals with variances given by the limits of $V_{jk}$. Here is the modification to the conditional argument in [Section 3 of the power proof](power.md).

Add columns in decreasing order of loading magnitude. In a linear combination of centered edges incident to a newly added column $k>1$ the terms $\mu_k^\top P X_j/\sqrt r$ vanish in mean square. The rest is $w^\top X_k/\sqrt r$ with $w=\sum_{j<k} t_j(P X_j+\mu_j)$ for fixed coefficients. The conditional variance is $w^\top\operatorname{diag}(\omega_k)w/r$. Its noise quadratic part concentrates by the previous proof. Its noise times mean part has variance $O(1/r)$ since the deterministic part of $w$ has norm $O(\sqrt r)$. Only the first column can contribute a nonvanishing deterministic variance term since the remaining shifts have norms $O(r^{1/4})$. This gives $\sum_{j<k} t_j^2 V_{jk}+o_p(1)$. Finally $\mathbb E\sum_i w_i^4=O(r+r^{9/8})=o(r^2)$ by the fourth-power bound. Conditional Lyapunov and induction prove the joint limit.

For targets tending to a positive finite strength the bounded product assumption forces all loadings to be $O(r^{1/4})$. Section 3 then gives the original limit and the desired power guarantee. Strengths tending to infinity force divergent products. At strengths tending to zero the benchmark tends to $\alpha$. Every limiting standardized edge variance is at least one, because the limiting estimated denominator squared is at most the true variance in the same units. The limit law is therefore a standard Gaussian vector plus an independent random shift, allowing a deterministic part. By convexity and sign invariance of the acceptance region, its standard Gaussian probability is maximal at zero translation, as proved in [the shift argument](power.md). Average over the random shift. Rejection has limit inferior at least $\alpha$.

This proves the upper bound on the loss by applying the subsequence argument to nearly worst alternatives. The fixed-target prior lower bound still applies. Under the null both estimates are consistent and the extra checks reject with vanishing probability, proving size. $\square$

The rule assumes a known projection and inverse on its positive spectrum. Numerical rank selection and finite-rank risk under this rule are open here. The [newer test](design.py) uses a projection onto a convex set and avoids numerical rank selection.
