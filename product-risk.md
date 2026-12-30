# A fourth-moment check on the Gaussian approximation to testing risk

**Candidate hand proof · 31 December 2026**

[Folded Gaussian application](folded-audit.md) · [Earlier Fourier argument](folded-tv.md) · [Exact tests](check_folded_audit.py) · [Numerical checks](folded_audit_test.py)

The delicate point in the magnitude calculation was the high-frequency tail of the overlap integral. A pointwise bound on every frequency is more than we need. Two blocks of observations and a comparison of **integrals over translated intervals** suffice, even for discrete likelihoods with exact resonances. This gives an independent way to check the order of the error. It also explains why equal costs hide a term visible at other priors.

## 1. Statement

Consider two simple hypotheses $P=\bigotimes_i P_i$ and $Q=\bigotimes_i Q_i$ with finitely many independent observations. On each coordinate use $M_i=(P_i+Q_i)/2$ and
$$
dP_i=(1+Y_i)dM_i,\qquad dQ_i=(1-Y_i)dM_i.
$$
Thus $|Y_i|\le1$ and $\mathbb E_iY_i=0$, where the expectation uses $M_i$. Set
$$
a_i=\mathbb E_iY_i^2,\quad b_i=\mathbb E_iY_i^4,\quad c_i=\mathbb E_iY_i^3,
\qquad A=\sum_i a_i,\quad B=\sum_i b_i,\quad C=\sum_i c_i.
$$
Here $a_i$ is half the [triangular discrimination](https://arxiv.org/pdf/1508.00335#page=10). These symbols are local to this note. Even mutually singular components are allowed.

**Claim.** With absolute implicit constants and some absolute $c>0$, whenever $A>0$,
$$
\left|\|P-Q\|_{\rm TV}-\{2\Phi(\sqrt A)-1\}\right|
\ \lesssim\ e^{-c A}\frac{B}{A^{3/2}} .
\tag{1}
$$
At $A=0$ the two laws coincide. With iid observations and $b_i=O(a_i^2)$ this error is $O(e^{-c A}\sqrt A/n)$. A bound on the fourth moment of an ordinary likelihood ratio is unnecessary.

Here is the weighted version. For $0<r<1$ put $k=\log(r/(1-r))$ and let $R(r)=\int\min(r\,dP,(1-r)\,dQ)$ be the minimum probability of error at prior $r$ on $P$. Write $\phi_v$ for the **variance** $v$ normal density centered at zero. The Gaussian comparison with separation $2\sqrt A$ has risk
$$
R_G(r)=r\Phi\left(-\sqrt A-\frac{k}{2\sqrt A}\right)
 +(1-r)\Phi\left(-\sqrt A+\frac{k}{2\sqrt A}\right).
$$
Uniformly in $r$,
$$
R(r)=R_G(r)+
\sqrt{r(1-r)}\,e^{-A/2}\frac{C k}{3A}\phi_{4A}(k)
+O\left(e^{-cA}\frac{B}{A^{3/2}}\right).
\tag{2}
$$
At either endpoint both risks are zero. Interchanging the hypotheses changes the signs of both $C$ and $k$. At $r=1/2$ the correction vanishes and $2R=1-\|P-Q\|_{\rm TV}$, giving (1).

## 2. A transform with a bounded input

Use $b(t)=1/4+t^2$ and
$$
\psi_i(t)=\mathbb E_i\left[\sqrt{1-Y_i^2}
                      \exp(2it\operatorname{atanh}Y_i)\right],
\qquad \Psi(t)=\prod_i\psi_i(t).
$$
Set the integrand equal to zero at $Y_i=\pm1$. This is the Fourier transform of a positive finite measure, of mass at most $1-a_i/2$. Fourier inversion of $e^{-|x|/2}$ gives
$$
R(r)=\frac{\sqrt{r(1-r)}}{2\pi}\int_{\mathbb R}
             e^{itk}\Psi(t)\frac{dt}{b(t)} .
\tag{3}
$$
Indeed, the minimum of two positive numbers equals their geometric mean times this exponential at their log ratio. Zero densities contribute zero. Fubini uses the integrability of $1/b(t)$. The corresponding Gaussian transform for means $\pm\sqrt A$ and unit variance is $e^{-2b(t)A}$ by completing the square.

Write $b=b(t)$. For all real $t$,
$$
\psi_i(t)=1-2ba_i-\tfrac43 i t b c_i+O(b^2 b_i).
$$
The first four coefficients in the integrand are $1,2it,-2b,-4itb/3$, as follows by differentiating in $Y_i$. On $|Y_i|\le1/2$ the fourth derivative is $O(b^2)$. Outside, the modulus is at most one and the cubic polynomial is $O(b^2 |Y_i|^4)$. This step tolerates arbitrarily large or undefined log ratios.

Put $g_i=\exp(-2ba_i-\tfrac43 i t b c_i)$. For an absolute $K$,
$$
|\psi_i-g_i|\le K b^2 b_i,\qquad
|\psi_i|\le\exp(-2ba_i+K b^2 b_i).
\tag{4}
$$
If $ba_i\le1$, use the exponential Taylor remainder on the closed left half-plane, $a_i^2\le b_i$, $c_i^2\le a_i b_i$ and $t^2\le b$ to get the first bound. Factor $e^{-2ba_i}\ge e^{-2}$ out of the triangle inequality for the second bound. For $ba_i>1$, both follow from $b^2 b_i\ge(ba_i)^2$ and modulus at most one, increasing $K$.

## 3. Small frequencies

We can assume $B\le\eta\min(A,A^2)$ for a sufficiently small absolute $\eta$. Both risks are at most $e^{-A/2}$ by affinity. The product affinity is at most $\prod_i(1-a_i/2)\le e^{-A/2}$. Their difference is also $O(\sqrt A)$ since each differs from $\min(r,1-r)$ by at most its TV. For affinity $\gamma$ the Cauchy–Schwarz bound is $\mathrm{TV}\le\sqrt{1-\gamma^2}$ and the product affinity is at least $1-A$ by $\sqrt{1-y^2}\ge1-y^2$. The Gaussian bound follows directly. The correction in (2) is $O(e^{-A/2}\sqrt{B/A})$ by $C^2\le AB$ and $|k|\phi_{4A}(k)=O(1)$. For $A\le1$ in the excluded range we have $\sqrt A+\sqrt{B/A}\lesssim_\eta B/A^{3/2}$ since $B>\eta A^2$. For $A>1$ there we have $\eta A<B\le A$, so decreasing $c$ absorbs the factor $\sqrt A$. This proves (2) in the excluded range.

Set $T=\delta\sqrt{A/B}$ with $\delta>0$ sufficiently small. Take $\eta$ small enough that $\max a_i\le\sqrt B\le A/4$ and $K b B\le A/8$ throughout $|t|\le T$. Telescoping the product difference using (4) gives
$$
\left|\Psi(t)-e^{-2bA}\left(1-\tfrac43 i t b C\right)\right|
 \lesssim e^{-bA}\left(b^2B+t^2b^2 C^2\right).
\tag{5}
$$
In each telescoping term the other factors retain total $a_i$ at least $3A/4$. The last term in (5) comes from linearizing the combined imaginary phase. After dividing by $b$ the integral of the right side is at most a constant times
$$
e^{-A/4}\left[B(A^{-1/2}+A^{-3/2})
 +C^2(A^{-3/2}+A^{-5/2})\right]
\lesssim e^{-cA}B A^{-3/2}.
$$
The inverse transform of the comparison in (5) over the whole line gives (2). For the linear phase term use $-\phi'_{4A}(k)=k\phi_{4A}(k)/(4A)$. This also fixes its sign.

## 4. Bounding all other frequencies by two positive measures

Take a set $J$ of indices with $A/4\le\sum_{i\in J}a_i\le A/2$, stopping at the first partial sum reaching $A/4$. The complement also has at least $A/4$. For each of the two sets $I=J,J^c$, define
$$
F_I(t)=\left|\prod_{i\in I}\psi_i(t)\right|^2 .
$$
Each is nonnegative and is the Fourier transform of a positive finite measure by convolution with the reflected measure. We have $2|\Psi|\le F_J+F_{J^c}$. On $[-T,T]$, (4) gives $F_I(t)\le e^{-b A/2}$. In particular the integral there is $O(e^{-A/8}/\sqrt A)$.

For any such $F$ and any $x$, let $w(t)=(1-|t|/T)_+$. Then
$$
\int_{x-T/2}^{x+T/2} F(t)\,dt
\le 2\int w(t-x)F(t)\,dt
\le 2\int w(t)F(t)\,dt
\le 2\int_{-T}^T F(t)\,dt .
\tag{6}
$$
In the middle inequality the Fourier transform of $w$ is nonnegative, so translation only inserts a phase in a positive integral. This is a basic instance of the shifted integral comparisons of [Efimov, Gaál and Révész, Theorem 2](https://arxiv.org/pdf/1612.00235#page=3). Applying it to both squares avoids an unjustified assertion of positive definiteness for $|\Psi|$.

Use (6) on each $[jT,(j+1)T]$ and its reflection for $j\ge1$. The sum of the two contributions beyond $[-T,T]$ is bounded by
$$
\int_{|t|>T}\frac{|\Psi(t)|}{b(t)}\,dt
 \lesssim \frac{e^{-A/8}}{\sqrt A}\sum_{j\ge1}\frac1{j^2T^2}
 \lesssim e^{-A/8}\frac B{A^{3/2}} .
$$
The Gaussian term has the same bound by $1/b\le1/T^2$. The linear correction costs at most a constant times
$$
e^{-A/2}\frac{|C|}{A}\, e^{-2AT^2}
\le e^{-A/2}\frac{B}{A^{3/2}}
 \frac{A}{\sqrt B}e^{-2\delta^2 A^2/B}.
$$
The last factor is bounded since $u e^{-2\delta^2u^2}$ is bounded on $u\ge0$. This proves (2). The bound obtained by using only affinity past $T$ would be proportional to $1/T$ and can lose a factor of order $\sqrt n$.

## 5. Discrete tests and a comparison with earlier results

**Sharpness and failure modes.**

* For complementary coins with respective success probabilities $(1\pm d)/2$, $Y_i=\pm d$ equiprobably under $M_i$. The transform $\sqrt{1-d^2}\cos(2t\operatorname{atanh}d)$ repeatedly reaches its zero-frequency modulus. For equal priors, the optimal majority test with a fair tie has exactly the same error at $2m$ as at $2m-1$ draws. Deleting a uniformly random draw from $2m$ reproduces this decision in distribution. With the same $d=u/\sqrt{2m}$ in both experiments and fixed $u>0$, the two Gaussian TV predictions differ by $\sim u\varphi(u)/(2m)$, with $\varphi$ the standard normal density. At least one error has order $1/m$ by (1). The [two-column calculation](folded-audit.md#4-testing-the-error-order-on-a-single-pair) checks sharpness without a discrete lattice.
* For $P_i=(1-u,u,0)$ and $Q_i=(1-u,0,u)$ we have $a_i=b_i=u$. With $u=1/n$ the TV tends to $1-e^{-1}$, different from $2\Phi(1)-1$. Small individual $a_i$ alone do not control the approximation. In (1) the fourth-moment term stays of constant order.
* Take $Y_i=2d,-d$ with probabilities $1/3,2/3$ under $M_i$, $d=1/(2\sqrt n)$. Now $A=1/2$, $B=6nd^4$, $C=2nd^3$. At any fixed interior $r\ne1/2$ the skew correction in (2) is a nonzero constant times $n^{-1/2}$. Equal-prior TV removes it. A uniform $O(1/n)$ approximation by $R_G$ alone would fail.

**Inhomogeneous randomized response.** Consider complementary coins with $d_i=\tanh(\varepsilon_i/2)$ and $\varepsilon_i\ge0$. Testing the two outcomes in likelihood order gives the two line segments $\max\{1-e^{\varepsilon_i}x,e^{-\varepsilon_i}(1-x)\}$ in the trade-off curve. The break occurs at $x=(1-d_i)/2$. This is the binary experiment associated to pure privacy trade-offs in [Dong, Roth and Su, §3.3, Theorem 3.7 and the discussion immediately below](https://arxiv.org/pdf/1905.02383#page=22). They prove an $O(1/n)$ comparison for equal $\varepsilon_i=\mu/\sqrt n$ and ask about differing sizes. Here $C=0$, $A=\sum d_i^2$ and $B=\sum d_i^4$. Thus (2) gives an $O(1/n)$ comparison for the product with $\max_i\varepsilon_i\lesssim n^{-1/2}$ and $\|\varepsilon\|_2$ in a compact subset of $(0,\infty)$. Indeed $2\sqrt A=\|\varepsilon\|_2+O(\sum_i\varepsilon_i^4)$ there, and the Gaussian risk is uniformly Lipschitz in the separation by the Gaussian TV bound.

To specify the metric, let $f(x)$ be the minimum probability of deciding $P$ under $Q$ given probability at most $x$ of deciding $Q$ under $P$, allowing randomization. Then $R(r)=\inf_x[rx+(1-r)f(x)]$. By closed convexity and monotonicity,
$$
f(x)=\sup_{0\le r<1}\frac{R(r)-rx}{1-r}
$$
at interior points, using a supporting line of slope $-r/(1-r)$. If two risks differ uniformly by at most $e$, their curves satisfy
$$
g(x+e)-e\le f(x)\le g(x-e)+e,\qquad e\le x\le1-e,
$$
since adding $e$ to $R$ in the supremum is equivalent to replacing $x$ by $x-e$ and adding $e$ outside, and likewise for subtraction. At $x=e$ the upper bound follows from $g(0)=1$ for the Gaussian curve, and at $x=1-e$ the lower bound follows from $g(1)=0$. For the Gaussian pair $g(x)=\Phi(\Phi^{-1}(1-x)-\|\varepsilon\|_2)$ when using that separation. This gives the shifted comparison of that question for these independent binary experiments. It makes no claim about arbitrary adaptive mechanisms or an unshifted vertical error near the endpoints.

[Zheng et al., §3](https://proceedings.mlr.press/v119/zheng20a/zheng20a.pdf#page=4) use two log-likelihood distributions for an Edgeworth calculation. Their [public experiments](https://github.com/enosair/gdp-edgeworth#code-organization) include Laplace shifts and Gaussian mixtures. [Wang et al., Lemma 4.3 and Remark 4.4](https://arxiv.org/pdf/2206.04236#page=17) distinguish general and iid rates for distribution function bounds. [Zhu, Dong and Wang](https://arxiv.org/pdf/2106.08567) use characteristic functions for composition. [Cadir, Najib and Shkel](https://arxiv.org/abs/2612.06617) give an exact mixture representation involving heterogeneous products under multiple constraints. Here the integrated minimum carries a quadratic frequency denominator, and the input to the moment estimates is bounded even when the log likelihood is infinite. We have not established priority for this argument or the inhomogeneous comparison. In particular a search of the older literature on comparison of experiments and recent citations of the composition results is incomplete.

**Numerical stress test.** In the first experiment half the log odds are $1/\sqrt n$ and half $2/\sqrt n$. The second is the asymmetric example above. Each error is the largest absolute risk discrepancy on 10,001 equally spaced priors from 0.0001 to 0.9999 and the interior likelihood ties in the calculation. The Gaussian term uses $2\sqrt A$ throughout.

| $n$ | Complementary, $n$ times error | Asymmetric, $\sqrt n$ times error | Asymmetric with skew, $n$ times error |
| ---: | ---: | ---: | ---: |
| 64 | 0.08975 | 0.02018 | 0.09462 |
| 256 | 0.09036 | 0.01624 | 0.09460 |
| 1,024 | 0.09052 | 0.01450 | 0.09459 |
| 4,096 | 0.09055 | 0.01370 | 0.09459 |

[The calculation](folded_audit_test.py) sums the count distributions by direct convolution or binomial probabilities. It uses floating point with possible tail underflow and does not certify the supremum or an absolute constant in (2). [Rational tests](check_folded_audit.py) check the central coefficients and 84 equal-risk identities. The analytic estimates remain hand arguments.
