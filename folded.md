# How much of a Gaussian factor survives entrywise sign flips?

**Research draft · 30 December 2026**

[Comparison with spherical noise](orbits.md) · [Sign-flip test with sharp power](hub-flips.md) · [Checks](check_orbits.py)

The [independent audit](folded-factors.md) proves the same curve for any fixed number of factors, including pure factor coordinates. A [higher-order expansion](folded-tv.md) explains the finite-sample error in the original two-column simulation and identifies a signed triangle correction. [Direct first-moment proof](folded-audit.md) · [Code](folded_score.py) · [Additional checks](check_folded.py)

Flipping independent fair signs destroys the original signs but keeps *all* the magnitudes. This note gives a sharp total variation comparison with independent Gaussian noise having the same marginal variances. It concerns a fixed alternative at each dimension, so a distinguishing test may know the loadings. It does not give a minimax threshold for unknown directions.

## 1. Model and answer

Let $n\to\infty$ with arbitrary finite $p=p_n$. In each of $n$ iid rows let
$$
X_j=\sqrt{a_j}F+\sqrt{1-a_j}\,e_j,\qquad 0\le a_j\le1,
$$
where $F,e_1,\ldots,e_p$ are independent standard normals. Arbitrary loading signs and nonzero column scales are harmless if the independent Gaussian comparison uses the same marginal variances. Write $P$ for the law of the whole magnitude matrix and $Q$ for the corresponding independent null. Equivalently compare an independently sign-flipped matrix with independent Gaussian noise. Indeed attaching fresh signs and recovering magnitudes are probability kernels in opposite directions, preserving total variation.

Set
$$
D^2=\sum_{j<k}a_j^2a_k^2=\sum_{j<k}\operatorname{corr}(X_j,X_k)^4.
$$

**Theorem.** If $\sqrt n D\to h\in[0,\infty]$, then
$$
\|P-Q\|_{\rm TV}\longrightarrow 2\Phi(h/2)-1 .
$$
For finite $h$ the two experiments along this sequence are mutually contiguous. The local score on one row, in unit-variance coordinates, is
$$
S(X)=\sum_{j<k}a_j a_k H_2(X_j)H_2(X_k),\qquad H_2(x)=(x^2-1)/\sqrt2.
$$
This is also the covariance score for the centered squares. Here $H_m$ always denotes the **orthonormal** Hermite polynomial $\mathrm{He}_m/\sqrt{m!}$.

For $I+\theta vv^\top$ after standardization one has $a_j=\theta v_j^2/(1+\theta v_j^2)$. With fixed $\theta>0$ and equal magnitudes on $k\to\infty$ coordinates,
$$
\sqrt n D \sim \frac{\theta^2\sqrt n}{\sqrt2\,k}.
$$
Thus the entire flipped experiment approaches independent noise for $k\gg\sqrt n$, has nontrivial limiting distance for $k$ comparable to $\sqrt n$, and separates for $1\ll k\ll\sqrt n$. With only one nonzero loading the distance is exactly zero. Even a factor that is strong in the original eigenvalues can leave little information after flipping. Conversely a large distance need not imply that any particular spectral statistic can tell the difference.

**Application to conditional references.** When $\sqrt n D$ is bounded, any event measurable in the magnitude matrix with vanishing independent-null probability still has vanishing probability here. In particular the [conditional sign CDF](orbits.md) and its spherical comparison with the observed lengths differ uniformly by $O_{\mathbb P}(n^{-1/2})$ for any Gram statistic. The conditional CDF, as distinct from the observed signed statistic, is a function of magnitudes alone. For $\sqrt nD\to0$, even bounded errors in probabilities of arbitrary magnitude events transfer by total variation.

## 2. A finite entropy bound

Sort $a_1\ge\ldots\ge a_p$ and allow the largest loading to be arbitrarily strong. Then, for $a_2<1$,
$$
\mathrm{KL}(P\|Q)\le n\sum_{j\ge2}\frac{a_j^2}{1-a_j^2}.
\tag{1}
$$
With one column the sum is empty. Retain the joint law of $(F,X_1)$ in both experiments and replace only the remaining columns by independent noise under the comparison. Discarding $F$ and the signs gives the desired experiments. Conditional on $F=f$ the likelihood ratio of a remaining absolute coordinate against the half-normal, evaluated at $|x|$, is the even part of the Gaussian transition density ratio. By the [Mehler expansion](https://dlmf.nist.gov/18.18#E28),
$$
\ell_a(x;f)=\sum_{m\ge0}a^m H_{2m}(f)H_{2m}(x).
$$
Integrating its squared deviation from one over independent $x,f$ gives $\sum_{m\ge1}a^{2m}$. Bound conditional relative entropy by this divergence after averaging, sum over independent conditional coordinates and use data processing. This proves (1).

## 3. Local likelihood expansion without a spectral norm restriction

Assume $D\to0$, with $D>0$ since zero is trivial. Write $s=\sum_{j\ge2}a_j^2$. Then $a_1^2s\le D^2$ and $s^2\le2D^2$, by bounding $\sum_{j\ge2}a_j^4$ by $a_1^2s$. A direct second moment of the full density can fail. For example, a fixed finite sign mixture of nonsingular centered Gaussian laws against identity has infinite second moment if one component has an eigenvalue at least two. Keeping its positive density term suffices to see this.

Modify one row only on $|F|>s^{-1/8}$, where we replace coordinates $j\ge2$ by fresh independent null variables. This costs $o(D^m)$ in total variation for every fixed $m$, since $s\le\sqrt2D$. Let $\tilde L$ be the resulting one-row magnitude density ratio against the null. We prove
$$
\|\tilde L-1-S\|_{L^2(Q_{\rm row})}=O(D^{3/2}).
\tag{2}
$$

First condition on $F=f$ on the retained range. In the product of the $\ell_{a_j}$ for $j\ge2$, terms of total order $m$ in the $a_j$ are orthogonal across multi-indices in the independent coordinates. The sum of squared norms from orders at least three has square root bounded by
$$
C s^{3/2}(1+f^2)^3 .
$$
Indeed replace every $a_j$ by $z a_j$ for $z=c/(\sqrt s(1+f^2))>1$ and small fixed $c$. The squared norm of the resulting product is bounded by an absolute constant. To check this, for $u(1+f^2)\le c$ and $u\ge0$,
$$
\sum_{m\ge0} u^{2m}H_{2m}(f)^2
=\frac{\exp(u f^2/(1+u))+\exp(-u f^2/(1-u))}{2\sqrt{1-u^2}}
\le 1+C u^2(1+f^2)^2.
$$
This is the even part of Mehler's formula and a Taylor bound. Multiply over $u=z a_j$, then divide the remainder norm by at least $z^3$. Averaging conditionally on $|X_1|$ contracts the joint second norm by Jensen's inequality, leaving $O(s^{3/2})$. In orders one and two the truncation can be removed with superpolynomially small error, by the Gaussian polynomial tails in $f$ and orthogonality in the other coordinates (coefficient squared sums at most $s$ and $s^2$).

For the first-order terms use $\mathbb E[H_{2m}(F)\mid |X_1|]=a_1^m H_{2m}(X_1)$, also valid at $a_1=1$. They give the part of $S$ involving coordinate one. The order-two terms on a single other coordinate have coefficients $a_j^2 a_1^2$ on $H_4(X_j)H_4(X_1)$ and total norm at most $a_1^2s$. The two-coordinate terms have coefficients $a_j a_k$ times the conditional expectation of
$$
H_2(F)^2=1+2\sqrt2 H_2(F)+\sqrt6 H_4(F).
$$
The constant gives exactly the remaining part of $S$. The extra terms cost at most $C a_1s\le C D\sqrt s$ in second norm. Together these estimates prove (2).

## 4. Product limit and separation

Under $Q$, $S$ has mean zero, variance $D^2$ and fourth moment $O(D^4)$ by orthogonality and Gaussian polynomial hypercontractivity. When $\sqrt nD\to h<\infty$, the error in (2) is centered with $n$ times its second moment tending to zero. Thus, for the modified product density under $Q$,
$$
\sum_{i=1}^n\log\tilde L_i
=\sum_{i=1}^n S_i-\tfrac12 nD^2+o_{\mathbb P}(1)
\ \Longrightarrow\ N(-h^2/2,h^2).
$$
Indeed the maximum absolute increment tends to zero by the fourth moment of $S$ and the summed squared errors. The sum of squared increments is $nD^2+o_{\mathbb P}(1)$ by the same bounds, justifying Taylor expansion. The linear score obeys Lyapunov's CLT when $h>0$ and tends to zero for $h=0$. The limiting likelihood ratio is positive and has expectation one. This yields mutual contiguity, and integrating the bounded function $(1-e^x)_+$ against the limiting log likelihood gives the stated total variation. The modification costs $o(1)$ over $n$ rows, so both conclusions transfer to the original law.

For $\sqrt nD\to\infty$ no expansion is needed. Under $P$ write $H_2(X_j)=a_jH_2(F)+W_j$. Given $F$, the $W_j$ are independent, centered and have variances bounded by $C(1+F^2)$. Thus $\mathbb E_P S=D^2$ and
$$
\operatorname{Var}_P S\le C(D^4+D^2\textstyle\sum_j a_j^2+D^2)
\le C'(D^4+D^2).
$$
Indeed the constant term given $F$ is $D^2 H_2(F)^2$. The linear part uses coefficients $a_j\sum_{k\ne j}a_k^2$ times $H_2(F)$ whose deterministic squared sum is at most $2D^2\sum_j a_j^2$. Distinct quadratic products of the $W_j$ are conditionally uncorrelated. Finally $(\sum a_j^2)^2\le2D^2+\sum a_j^2$. Thresholding the average score at $D^2/2$ separates the laws by Chebyshev's inequality, including for singular alternatives.

## 5. Relation to other approaches

The [gamma likelihood comparison](folded-prior.md) gives a direct earlier route for pairs and clarifies the role of the real Gaussian factor assumption. A [nearly singular negative equicorrelation model](folded-negative.md) has a proposed additional contribution when that assumption fails.

[Multivariate folded normal estimation](https://www.mdpi.com/2227-7390/11/23/4860) treats Gaussian absolute values, while [elementwise-transformed spiked matrices](https://arxiv.org/abs/2311.02040) and [critical sparse PCA](https://arxiv.org/abs/2412.21038) address related spectral or recovery problems. The score starts with the classical covariance of two Gaussian squares. The issue here is controlling the whole product experiment for growing, possibly very unequal loadings even when its ordinary second moment is infinite. The result is a hand proof, with selected [numerical and algebraic checks](check_orbits.py). It makes no claim of priority.
