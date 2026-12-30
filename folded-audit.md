# Independent audit of the folded likelihood and its first signed correction

**Hand derivation and finite checks · 31 December 2026**

[One factor](folded.md) · [Several factors](folded-factors.md) · [Triangle correction](folded-tv.md) · [Product risk](product-risk.md) · [Literature](folded-prior.md)

**Outcome.** The audit recovers the correction and its error bound. Two potential problems can be avoided entirely. A finite polynomial approximates the **original** likelihood in first absolute moment even when its second moment is infinite. An integral bound controls remote frequencies without requiring a pointwise gap there. On a single pair the $1/n$ error for fixed local signal is generally real. Below we compute a candidate limit for the scaled error, including a change of sign.

The observation is the magnitude of every entry in $n$ independent centered Gaussian rows, with known unit variances and a specified alternative correlation matrix $R$. Restore fresh independent signs to represent one row by a density ratio $L$ against the standard Gaussian law $Q_1$. Norms and expectations without a subscript use $Q_1$. Write
$$
D^2=\sum_{i<j}\rho_{ij}^4,\quad \rho_{ij}=R_{ij},\quad
h=\sqrt n D,\quad H_m=\mathrm{He}_m/\sqrt{m!}.
$$
Write $P,Q$ for the two full product laws. We work at small $D>0$, with constants uniform in the number of columns. At $D=0$ the two experiments coincide.

## 1. A finite expansion in first absolute moment

Use [condition (3)](folded-factors.md#1-statement). Before folding, $X_j=b_j^\top F+\sqrt{1-a_j}\,e_j$ where $a_j=\|b_j\|^2\le1$, with independent standard Gaussian factors and independent standard Gaussian noises. For an anchor set $B$ of size at most $K$, let $W$ be its complement and assume $\sum_{j\in W}a_j^2\le KD$.

For clarity, fixed factor dimension $k$ implies this condition. The Gram matrix $G_{ij}=(b_i^\top b_j)^2$ of the symmetric tensors has rank at most $m=k(k+1)/2$. The diagonal matrix with entries $a_i^2$ is within squared Frobenius distance $2D^2$ of $G$. Projecting away the range of $G$ shows that the sum of all but the largest $m$ values of $a_i^4$ is at most $2D^2$, since the removed projection has diagonal weights in $[0,1]$ summing to at most $m$. On the remaining block $\operatorname{tr}G_W\le\sqrt m\|G_W\|_F\le2\sqrt m D$. For $k=1$ the only anchor needed is a strongest loading.

For an integer $s\ge2$ let $J_s$ be the sum of the folded Hermite coefficients through total degree $2s-2$, grouped by half-degree,
$$
J_s=\sum_{l=0}^{s-1}U_l,\qquad
U_l(x)=\sum_{\substack{|\alpha|=2l\\\alpha_i\ {\rm even}}}
       \mathbb E_R H_\alpha(X)\ H_\alpha(x),\qquad H_\alpha(x)=\prod_i H_{\alpha_i}(x_i).
$$
The expectation uses the Gaussian alternative. No Hilbert space projection of $L$ is required. We claim, for each fixed $s$,
$$
\|L-J_s\|_1\lesssim_{K,s}D^{s/2},
\qquad \|U_l\|_4\lesssim_{K,s}D^{l/2}\quad(0\le l<s).
\tag{1}
$$
The term $U_l$ depends only on the off-diagonal correlations. This is a finite-order estimate. It does not assert convergence as $s$ increases.

### Weak coordinates before averaging

Given $F$, put $f_j=b_j^\top F/\sqrt{a_j}$ at positive loading and zero otherwise. For a weak coordinate the even density ratio with $a_j$ replaced by $u$ is
$$
g(u,x,f)=(1-u)^{-1/2}
 \exp\left(-\frac{u(x^2+f^2)}{2(1-u)}\right)
 \cosh\left(\frac{\sqrt u\,xf}{1-u}\right).
$$
This is analytic near zero by the even power series. For $|u|(1+f^2)\le c$ with a small absolute $c$ the Gaussian second norm in $x$ is bounded absolutely. Indeed its modulus is bounded by $C\exp(Cc x^2+C\sqrt c |x|)$ with an absolute $C$ for $c\le1/4$. The Gaussian integral is one by analytic continuation from real nonnegative $u$. Cauchy's estimate on the disk of radius $c/(1+f^2)$ gives on the half disk
$$
\|g(u)-1\|_2\lesssim |u|(1+f^2),\qquad
\|g(u)\|_2^2=1+\|g(u)-1\|_2^2.
$$
This cancellation holds also for complex $u$.

Write $\Gamma^2=\sum_{j\in W}a_j^2(1+f_j^2)^2$. For the product of $g(za_j,x_j,f_j)$ the second norm on $|z|\le c/(2\Gamma)$ is uniformly bounded by multiplication, since $|z|^2\Gamma^2\le c^2/4$. The coefficient of $z^l$ is exactly the conditional Hermite sum of total weak degree $2l$ by [Mehler's identity](https://dlmf.nist.gov/18.18#E28), or by expanding the scalar Gaussian generating function. At $\Gamma=0$ the ratio is one.

Cauchy's estimate bounds the norm of coefficient $l$ by $C(2\Gamma/c)^l$. When $\Gamma\le c/4$, summing the omitted tail at $z=1$ costs $O_s(\Gamma^s)$. When $\Gamma>c/4$, use the **first** norm of the true conditional likelihood, exactly one, plus the first $s$ coefficient bounds. The cost is again $O_s(\Gamma^s)$, even when the Taylor disk misses one. By Minkowski and scalar Gaussian moments $\|\Gamma\|_{L^s(F)}\lesssim_s\sqrt{KD}$. Averaging therefore costs $O_{K,s}(D^{s/2})$ in first norm.

In this step keep the original joint law of $(F,X_B)$ on both sides. Integrating out $F$ and folding the anchors contract the total variation norm of the signed difference. A pure anchor may be determined by $F$. No conditional density for $F$ given the anchors is needed. The anchor covariance is positive definite because $|\rho_{ij}|\le\sqrt D$ off the diagonal and $|B|\le K$. Weak residual variances are positive since $a_j\le\sqrt{KD}$ on $W$. This also proves existence of the full density. The result so far retains all anchor degrees but only weak degrees below $2s$.

### Eliminating the anchor tail by spatial derivatives

Replace each off-diagonal correlation by $z\rho_{ij}$. Denote the anchor covariance by $A_z=I+z(R_B-I)$, its Gaussian density by $p_z$, and the independent anchor density by $p_0$. Write $C_j=(\rho_{aj})_{a\in B}$, $E=R_W-I$. Keep anchor signs for now. For even weak multi-index $\beta$ with $|\beta|<2s$ the retained coefficient as a function of $x_B$ is
$$
F_\beta(z,x_B)=
\frac{\sqrt{\beta!}}{p_0(x_B)}[t^\beta]\,
  e^{z t^\top E t/2} p_z\left(x_B-z\sum_{j\in W}C_j t_j\right).
\tag{2}
$$
Indeed, for $0\le z\le1$ the scaled covariance is a convex combination of $R$ and identity. Tilting by $\exp(t^\top X_W-\|t\|^2/2)$ shifts the Gaussian anchor mean by $z\sum C_jt_j$ and multiplies its mass by the displayed factor. At $z=1$ these are precisely the coefficients retained above by conditioning. Extraction of a fixed coefficient only needs finite Gaussian moments.

The right side of (2) continues analytically to $|z|\le c_K/\sqrt D$, since $\|z(R_B-I)\|_{\rm op}\le K c_K$. Take $c_K$ small so that the inverse is within $1/4$ of identity in operator norm and use the square root of the determinant continued from one. The ratios $\partial^\nu p_z/p_0$ up to order $2s$ have bounded Gaussian second norms there. Their moduli are bounded by $C_{K,s}(1+\|x_B\|^{2s})e^{\|x_B\|^2/8}$ and the anchor dimension is bounded. We continue only the coefficients, without assuming existence of a full Gaussian law for these complex parameters.

Put
$$
u_j=D^{-1/4}\sqrt{a_j}+D^{-1/2}\|C_j\|.
$$
Then $\sum_{j\in W}u_j^4\lesssim_K1$, since $\|C_j\|^4\le K\sum_{a\in B}\rho_{aj}^4$. On the disk, $|z E_{ij}|\lesssim_K u_i u_j$ and $\|z C_j\|\lesssim_K u_j$. Each of the fewer than $2s$ weak indices is paired with another index in the exponential or differentiates the anchor density once. The number of terms per coefficient is bounded in terms of $s,K$. Therefore
$$
\|F_\beta(z,\cdot)\|_2\lesssim_{K,s}\prod_{j:\beta_j>0} u_j^{\beta_j}.
$$
The **evenness** of every $\beta_j$ makes the sum of squared bounds finite uniformly in dimension, by comparison at $|\beta|=2l$ with $(\sum_j u_j^4)^l$. This avoids a sum over all correlation graphs.

By weak Hermite orthogonality the retained function after averaging anchor signs now has bounded second norm on this disk. Its Taylor coefficient at order $l<s$ is $U_l$. Indeed the full Gaussian Hermite generating function is $\exp(z\sum_{i<j}\rho_{ij}t_i t_j)$, so an order-$l$ coefficient has total degree $2l$ and every surviving term is retained. The same identity for each anchor coefficient and completeness under the independent anchor law rule out any additional component. Cauchy's estimate and summation at one give a second-norm remainder $O_{K,s}(D^{s/2})$ and coefficient bounds $O_{K,s}(D^{l/2})$. Gaussian polynomial hypercontractivity multiplies the latter by at most $3^l$ for fourth norm. This proves (1), including empty blocks with the empty product convention.

## 2. Passing from one row to products

Apply (1) with $s=8$ and write $J_8=1+Z$. For $m=2,3,4$ the mixture moments from the [product calculation](product-risk.md#1-statement) are
$$
\mathbb E_M Y^m=\mathbb E\, f_m(L),\qquad f_m(x)=\frac{(x-1)^m}{2(x+1)^{m-1}}\quad(x\ge0).
$$
All three functions have bounded first derivative on this half-line. Replace $L$ by $(1+Z)_+$ at cost $O(D^4)$ since taking the positive part is a contraction. This does not treat $J_8$ as a probability density. With $a,b,c_3$ denoting the second, fourth and third moments under $M$,
$$
4a=\mathbb E Z^2-\tfrac12\mathbb E Z^3+O(D^4),\quad
8c_3=\mathbb E Z^3+O(D^4),\quad b=O(D^4).
\tag{3}
$$
Indeed $U_0=1$, $U_1=0$ by folding and unit variances, so $\|Z\|_4=O(D)$. Taylor expansion on $|Z|\le1/2$ has remainder $O(Z^4)$. On its complement the same bound follows by linear growth of the clipped function and degree at most three of the polynomial.

In the next calculation $A,B,C$ denote the [triangle and edge sums](folded-tv.md#1-statement), replacing the earlier block notation and distinct from the product totals. Explicitly,
$$
A=\sum_{i<j<l}(\rho_{ij}\rho_{il}\rho_{jl})^2,\quad
B=\sum_{i<j}\rho_{ij}^6,\quad
C=\sum_i\sum_{\substack{j<l\\j,l\ne i}}\rho_{ij}^3\rho_{il}^3\rho_{jl}.
$$
Let $Y_j'=H_2(x_j)$. From the Gaussian generating function
$$
S=U_2=\sum_{i<j}\rho_{ij}^2Y'_i Y'_j,\qquad
T=U_3=2\sqrt2\sum_{i<j<l}\rho_{ij}\rho_{il}\rho_{jl}Y'_i Y'_j Y'_l .
$$
Different $U_l$ are orthogonal. Thus $\mathbb E Z^2=D^2+8A+O(D^4)$. In $S^3$ a repeated edge gives $8B$ and three different edges give $6A$ since every vertex must occur at least twice. In $S^2T$ a surviving path through a triangle has two orientations and the repeated vertex contributes $\mathbb E(Y'_j)^3=2\sqrt2$. This gives $16C$. All other cubic terms cost $O(D^4)$ by (1). We recover
$$
4a=D^2+5A-4B-24C+O(D^4)=v+O(D^4).
$$
In particular $4a\sim v\sim D^2$. The signed term comes from the denominator in $f_2$ in this proof. Using only the variance of the score would miss it.

Write $G(u)=2\Phi(u/2)-1$. By [the product bound (1)](product-risk.md#1-statement), the $n$-row TV differs from $G(2\sqrt{na})$ by at most a constant times $e^{-c h^2} nD^4/(nD^2)^{3/2}$. Replacing $4a$ by $v$ costs $O(e^{-c h^2}\sqrt n D^3)$ by the Gaussian derivative. Since $\sqrt n D^3=(h/n)h^2$, decreasing the exponential constant gives
$$
\left|\|P-Q\|_{\rm TV}-G(\sqrt{nv})\right|
 \lesssim_K e^{-c' h^2} h/n.
\tag{4}
$$
This checks [the earlier bound](folded-tv.md) at every row count for small $D$, including $h$ tending to zero. The argument for the high-frequency tail uses only integrated overlap. It bypasses the earlier polynomial lemma, whose pointwise conclusion is stronger than needed.

### Contiguity without a modified likelihood

For bounded $h$ and $n\to\infty$, even $s=5$ suffices in (1). Under $Q$,
$$
\mathbb E\sum_i |L_i-J_{5,i}|\lesssim n D^{5/2}=o(1).
$$
The centered row differences $J_{5,i}-1-S_i$ have summed variance $O(nD^3)=o(1)$. Their sum and the sum of their squares tend to zero in probability, as do the corresponding quantities for $L_i-J_{5,i}$ by the displayed estimate. Also $\mathbb E\sum_i S_i^4=O(nD^4)=o(1)$. Thus $\max_i|L_i-1|\to0$ in probability and $\sum_i(L_i-1)^2$ is $nD^2+o_Q(1)$ by independence and Cauchy–Schwarz. The log expansion gives
$$
\log(dP/dQ)=\sum_i S_i-\tfrac12 nD^2+o_Q(1).
$$
Along $h\to h_0$ the limit is $N(-h_0^2/2,h_0^2)$ by the fourth moment CLT, or convergence in probability for $h_0=0$. The exponentiated limit is positive with mean one. The likelihood ratios are uniformly integrable along this subsequence since they are nonnegative, converge in law, and have the same expectation as their limit (apply bounded truncations). This transfers null-small events to the alternative. Splitting at a small likelihood threshold gives the reverse implication. Subsequence selection proves mutual contiguity. The [large-signal variance argument](folded-factors.md#5-separation-without-a-factor-assumption) is separate.

## 3. A stress test outside the assumptions

The [small eigenvalue in the negative equicorrelation example](folded-negative.md) lies outside the fixed-factor proof. Indeed, for $\lambda\le1/2$ and $w=p-O(1)$ weak coordinates, nonnegativity of $\|\sum_{j\in W}b_j\|^2$ would force $\sum_{j\in W} a_j\ge w(w-1)/(2(p-1))$, violating the weak square-sum bound by Cauchy–Schwarz. One possible failure there would be four sign directions losing rank without any two coinciding up to sign. Here is an exact count refining that step.

Take four independent uniform rows of $p$ signs, $p\ge1$. The unconditional probability of being distinct modulo sign and linearly dependent is
$$
8\,\frac{6^p-3\cdot4^p+3\cdot 2^p}{16^p}.
\tag{5}
$$
Indeed at rank $d$ restriction to $d$ independent columns is injective on the row span, admitting at most $2^{d-1}$ sign classes. Hence the rank must be three. Orient the rows on a basis of three columns so that the first entry is positive. Their restrictions are all four $(1,\pm1,\pm1)$ patterns. The alternating relation has coefficients $\pm1$ and holds on every column. Its normal is unique up to sign.

For each of eight possible normals modulo sign, reverse rows to make the normal all ones. Each column has two plus signs, so lies in one of three antipodal pairs. These three directions are mutually orthogonal and all must occur. Conversely occurrence of all three gives rank three and precludes proportional rows, as their difference or sum would give a second normal. Inclusion-exclusion gives (5). This is the classical four-term dependence pattern. Compare [Arratia and DeSalvo, template 1111](https://arxiv.org/pdf/1105.2834#page=3). Three or fewer distinct sign classes cannot lose rank by the same restriction argument.

In [the reduced determinant (8)](folded-negative.md#4-checking-that-the-second-moment-describes-typical-fluctuations) with $0<\lambda\le1/2$, the three positive Gram eigenvalues have product at least $p^{-3}$ by a positive principal minor. The remaining factor costs $O(\lambda^{-1/2})$ after taking the inverse square root. Thus the contribution is at most
$$
O\left(p^{3/2}(3/4)^p/(2^{p-1}\sqrt\lambda)\right).
$$
It is exponentially small relative to the single coincidence scale. This checks one potential obstruction only. The ordinary overlap expansion and the passage to the fourth centered moment in that example still deserve independent review. There is no uniform extension of (4) to arbitrarily small eigenvalues without a structural condition.

## 4. Testing the error order on a single pair

Let $q=\rho^2=h/\sqrt n$ with $h>0$ fixed. For the two-column experiment $D=q$ and $v=q^2-4q^3$. With $\varphi$ the standard normal density, the proposed limit for the remainder in (4) is
$$
\lim_{n\to\infty} n\left(\|P-Q\|_{\rm TV}-G(\sqrt{nv})\right)
 =\varphi(h/2)h\left(\frac{4523}{144}h^2-\frac{79}{12}\right).
\tag{6}
$$
This centers at the **unexpanded** Gaussian approximation with $v$. Centering at the linear correction in [equation (2) of the earlier note](folded-tv.md#1-statement) subtracts another $\varphi(h/2)(2h^3+h^5/2)$ from this limit. In particular at $h=1$ the order $1/n$ cannot be improved without further correction.

### Local transform

Use $b=1/4+t^2$, $z=1/2+it$, $\psi(t)=\mathbb E L^z$. By the [pair formula](folded-prior.md#1-the-classical-pair-calculation),
$$
L=\sum_{j\ge0}q^j H_{2j}(x)H_{2j}(y).
$$
For small $q$ the series converges even in fifth norm since the norms of the coefficient products are at most $16^j$ by hypercontractivity. With $\Delta=L-1$, orthogonality and $H_2^2=1+2\sqrt2 H_2+\sqrt6 H_4$ give
$$
\mathbb E\Delta^2=q^2+q^4+O(q^6),\quad
\mathbb E\Delta^3=8q^3+18q^4+O(q^5),\quad
\mathbb E\Delta^4=225q^4+O(q^5).
$$
The mixed term is $3(\mathbb E H_2^2 H_4)^2=18$ and the fourth is $(\mathbb E H_2^4)^2=15^2$. Expanding $(1+\Delta)^z$ through the fourth power at fixed $t$ costs $O_t(q^5)$, using bounded derivatives on $|\Delta|\le1/2$ and an $O_t(|\Delta|^5)$ bound outside. Taking the log near one yields
$$
\log\psi(t)= -bv/2-\tfrac43 i b t q^3
 + b q^4\left(-\tfrac{499}{16}+\tfrac{37}{4}t^2+\tfrac{69}{2}it\right)
 +O_t(q^5).
\tag{7}
$$
In particular the real quartic coefficient includes $-b^2/8$ from the logarithm.

Here is an independent way to check the arithmetic. In the exact pair ratio from [the quadrature](folded-tv.md#two-columns), expand the hyperbolic cosine raised to power $z$ first, then integrate the radial Gaussian. With $c_j(z)=[u^{2j}]\cosh(u)^z$ this gives, through order four,
$$
\psi(t)\equiv (1-q)^{1-z/2}\sum_{j=0}^4
      c_j(z)\,((2j-1)!!)^2 q^j (1+(z-1)q)^{-2j-1}
      \pmod{q^5}.
$$
This is coefficient arithmetic only. Each coefficient comes from a polynomial in the coordinates, so it can also be integrated after first expanding the radial factor. The [rational check](check_folded_audit.py) takes the formal log and verifies (7) at nine values of $it$ for coefficients of degree at most eight.

### Passing to an integral over the full line

The TV difference in (6) is the integral of
$(e^{-nbv/2}-\operatorname{Re}(\psi(t)^n))/b$ divided by $2\pi$, where the real part is taken **after** exponentiation. For fixed $t$ the integrand multiplied by $n$ tends by (7) to
$$
e^{-h^2 b/2}\left[
 h^4\left(\tfrac{499}{16}-\tfrac{37}{4}t^2\right)
 +\tfrac89 h^6 b t^2\right].
\tag{8}
$$
The last term comes from squaring the imaginary cubic. On $|t|\le\epsilon/q$ we can instead use (7) through order three with uniform error $O(b^2 q^4)$. Indeed the fourth derivative on $|\Delta|\le1/2$ is $O(b^2)$, the complementary bound is $O(b^2|\Delta|^4)$, and taking the log costs $O(b^2 q^4)$ since $\psi-1=O(b q^2)$. Choosing $\epsilon$ small absorbs this error in the real decay. Comparing the real exponents and using $1-\cos x\le x^2/2$ bounds the scaled integrand there by
$$
C e^{-c h^2 b}\left(h^4 b+h^6 b t^2\right).
$$
This is integrable at fixed $h>0$.

For $T=\epsilon/q$ split the remaining positive frequencies into $[jT,(j+1)T]$, $j\ge1$. The argument of [the translated integral bound](product-risk.md#4-bounding-all-other-frequencies-by-two-positive-measures), splitting the $n$ copies into two almost equal blocks, bounds the integral of $|\psi|^n$ on each such interval by $O_h(1)$. Indeed the centered integral of each block square is bounded by the Gaussian decay just proved. After weighting by $n/b$, the bound is $O_{h,\epsilon}(1/j^2)$.

On each **fixed** such interval the contribution actually tends to zero. Under the null $(\log L)/q$ converges in probability to $H_2(x)H_2(y)$ by the pair series and $\sqrt L\to1$ in first norm. Hence $\psi(u/q)$ converges uniformly on compact $u$-sets to the characteristic function of that product, by truncating the phase difference at two. Its modulus is strictly below one on every compact interval away from zero since the product has a density. For fixed $j$ this yields exponential decay in $n$ against at most a polynomial length and weight. Dominated convergence for the sum over $j$, symmetry and the Gaussian tail justify integrating (8). The Gaussian moments are $1,h^{-2},3h^{-4}$ after normalizing the weight, whose integral divided by $2\pi$ is $\varphi(h/2)/h$. This gives (6).

### Numerical falsification attempt

The table gives $n$ times the signed error in (6). The two-column likelihood is integrated directly.

| $n$ | $h=0.25$ | $h=0.5$ | $h=1$ |
| ---: | ---: | ---: | ---: |
| 4,096 | −0.3572 | 0.3940 | 7.2177 |
| 65,536 | −0.4295 | 0.2982 | 8.2764 |
| 1,048,576 | −0.4502 | 0.2600 | 8.6180 |
| 16,777,216 | −0.4554 | 0.2491 | 8.7095 |
| Proposed limit | −0.4572 | 0.2454 | 8.7405 |

[The diagnostic](folded_audit_test.py) centers the one-row transform before powering. Changing the Gaussian order from 64 to 96 and cutoff from $12/h$ to $16/h$ changed these scaled entries by less than $3\cdot10^{-6}$ with 120 frequency nodes. This is a stability check, without rigorous quadrature bounds. At $h=0.5$ and $n=4096$ the scaled error is still about 60% above its predicted limit.

## 5. Reproduction and limits

```sh
python3 -B check_folded_audit.py
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B folded_audit_test.py
```

The first command uses rational arithmetic. It also checks (2) by 2,916 comparisons against Gaussian conditioning with two pure anchors and two weak coordinates, and (5) by enumerating the 255 nonempty supports of the eight column sign classes. Neither verifies a uniform bound. The second requires NumPy and SciPy and includes the separate product risk diagnostics.

The [Kibble–Slepian coefficients](https://arxiv.org/pdf/1508.01816#page=2) and the [pair expansion](folded-prior.md) are classical. The distinction to investigate is a dimension-uniform finite truncation in first norm for a folded law whose ordinary second moment can be infinite. The [risk comparison](product-risk.md#5-discrete-tests-and-a-comparison-with-earlier-results) records other precedents. These derivations do not establish priority, the unknown-direction testing threshold, or a numerical guarantee for small samples. The uniform estimates and (6) still need review independent of the finite arithmetic.
