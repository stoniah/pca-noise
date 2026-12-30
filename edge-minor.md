# Removing one column at the real Wishart edge

**Hand proof · 30 December 2026**

[Density proof and parity consequence](edge-parity.md) · [Normalization shift](edge-normalization.md) · [Finite checks](check_minor.py) · [Coupled experiment](simulate_minor.py) · [Pfaffian calculation](minor_pfaffian.py)

The largest root and the largest root after deleting a column differ by a random amount on the $n^{-1/3}$ scale in edge units. After recentering, a naive independent-increment calculation would leave a variance correction of order $n^{-2/3}$. That correction cancels. The dependence on the top root, invisible in the joint weak limit, contributes exactly the opposite term.

The leading increment law has a direct precedent. [Barbe, De Bruyne and Allez, Theorem 4](https://arxiv.org/pdf/2511.12623#page=6) give the chi-square scaling and limiting independence for arrays of Wishart edge increments at fixed aspect ratio. Here we estimate the first surviving dependence and use it to compare the **marginal laws** quantitatively.

## 1. Coupled roots and statement

Take $G$ of size $n\times p$ with independent real standard Gaussian entries, $g=p/n$ bounded away from zero and $p\le n$. Delete the last column to form $G_-$. Write $y,z$ for the largest roots of $G^\top G/n,G_-^\top G_-/n$. Define
$$
\begin{gathered}
b=(1+\sqrt g)^2,\quad h=b^{2/3}g^{-1/6}n^{-2/3},\quad
c=\frac{\sqrt g}{1+\sqrt g},\quad N=nc,\quad \tau=(Nh)^{-1},\\
Y=(y-b)/h,\quad Y_-=(z-b)/h,\quad
d=y-z,\qquad B=Nd,\qquad Y_-=Y-\tau B .
\end{gathered}
$$
The two roots use **the same** center and scale in this note. In particular $\tau\asymp n^{-1/3}$. In upper bounds $n^{r+o(1)}$ means $O_\varepsilon(n^{r+\varepsilon})$ for each $\varepsilon>0$, with constants allowed to depend on a lower aspect bound. For tests let $\|u\|_{C^j}=\max_{0\le i\le j}\|u^{(i)}\|_\infty$.

**Theorem.** For $T=Y$ with sign $\sigma=1$ or $T=Y_-$ with sign $\sigma=-1$, and bounded continuously differentiable $v$ with bounded derivative,
$$
\begin{aligned}
\mathbb E[(B-1)v(T)]
 &=\sigma\tau\,\mathbb E v'(T)+O(n^{-2/3+o(1)})\|v\|_{C^1},\\
\mathbb E[(B-1)^2 v(T)]
 &=2\mathbb E v(T)+O(n^{-1/3+o(1)})\|v\|_\infty.
\end{aligned}
\tag{1}
$$
In particular $\operatorname{Cov}(B,Y)=\tau+O(n^{-2/3+o(1)})$ and $\operatorname{Cov}(B,Y_-)=-\tau+O(n^{-2/3+o(1)})$. For smooth tests,
$$
\left|\mathbb E u(Y_-+\tau)-\mathbb E u(Y)\right|
\le n^{-1+o(1)}\|u\|_{C^3}.
\tag{2}
$$
To deduce (2), expand $u(Y-\tau(B-1))$ to second order. The first term after the constant gives $-\tau^2\mathbb E u''(Y)$ and the second gives $+\tau^2\mathbb E u''(Y)$ up to the stated error. The third absolute moment of $B$ stays bounded by Section 2. Expansion from the smaller matrix gives the same cancellation in the other direction. The [uniform argument](edge-parity.md) passes to all thresholds and fixed density derivatives. The covariance statements use the same proof with $v(t)=t$, justified below.

## 2. Two secular equations

Almost surely $y>z>y_2$ where $y_2$ is the second root of the full Gram matrix. We use two representations of the joint law. In each, $\xi_i$ are independent $\chi^2_1$ variables independent of the **starting** spectrum. The two sets of variables need not be coupled to one another.

**Deletion.** Condition on the descending eigenvalues $y=y_1>y_2>\cdots>y_p$. The principal minor characteristic polynomial divided by the full polynomial is the last diagonal entry of the resolvent with denominator $t-y_i$, by the cofactor formula. Its weights are squared entries of a Haar row, distributed as $\xi_i/\sum_j\xi_j$. Its top zero is $z$, so
$$
\xi_1=d\sum_{i=2}^p\frac{\xi_i}{y-y_i-d}.
\tag{3}
$$
In particular $0<d\le y\xi_1/\sum_{i=2}^p\xi_i$. Independence, chi-square integration and the Gaussian norm bound give $\|d\|_q=O_q(n^{-1})$ for every fixed $q$ and large $n$. Thus $d\le n^{-1+\delta}/2$ with high probability for every fixed $\delta>0$. High probability means failure $O_L(n^{-L})$ for every fixed $L$.

**Addition.** Condition on the smaller matrix and work with the $n$ eigenvalues of $G_-G_-^\top/n$, in descending order $z=z_1,\ldots,z_{p-1}$ followed by $n-p+1$ zeros. The new column is independent Gaussian in this basis. The determinant lemma gives
$$
\xi_1=d\left[n-\sum_{i=2}^n\frac{\xi_i}{z-z_i+d}\right].
\tag{4}
$$
The high-probability bound for $d$ holds in this representation too because it is a bound on the same pair of roots.

Write $r$ for the starting root, $m=p$ or $p-1$ for the number of positive starting roots, and $\Delta_i=r-r_i$ in the corresponding list. Include zeros only in (4). Put $\Delta=\Delta_2$.

## 3. Checking the close-gap estimate at all small scales

The real density vanishes linearly at a double root. Untruncated second moments of $1/\Delta$ diverge. We prove
$$
\mathbb E\Delta^{-q}\le n^{2q/3+o(1)}
\qquad (0<q<2).
\tag{5}
$$
This strengthens the fixed-scale estimate used for [the normalization shift](edge-normalization.md#excluding-just-the-very-closest-pairs). It is important to control the exceptional set separately when the integrand is unbounded.

Condition on $r_2,\ldots,r_m$ and write $s=r-r_2$. By the [real Laguerre joint density](https://arxiv.org/pdf/math/0607331#page=5), the conditional density at $s>0$ is proportional to $sR(s)$, where
$$
(\log R)'(s)=\frac{\nu}{r_2+s}-\frac n2+
\sum_{j=3}^m\frac1{r_2+s-r_j},\qquad \nu=(n-m-1)/2.
$$
If this log derivative is bounded below by $-C/L$ on $0<s<2L$, comparison with $[L,2L]$ gives
$$
\Pr(\Delta<t\mid r_2,\ldots,r_m)\le C'(t/L)^2\qquad(0<t\le L).
\tag{6}
$$
Indeed $R(v)\ge e^{-2C}R(s)$ for $s<t$ and $L\le v\le2L$. Integrate the factors $s$ and $v$ separately. Consequently the conditional negative moment is $O_q(L^{-q})$. Conversely $R(0)>0$ almost surely, explaining the divergence at $q=2$.

**A crude global bound.** Take $L=\min(n^{-1},r_2)$. Even at $m=n$ we have $\nu\ge-1/2$, so (6) applies. The second root dominates the smaller eigenvalue of any fixed two-column principal minor. That eigenvalue is bounded below by determinant divided by trace. The determinant has law $\chi_n^2\chi_{n-1}^2/n^2$ with independent factors by Gaussian orthogonalization. The trace has bounded moments and the determinant has bounded fixed inverse moments for large $n$. Thus $\mathbb E\Delta^{-q}=O_q(n^q)$ for $q<2$.

**At the edge.** Set $b_m=(1+\sqrt{m/n})^2$, $\eta=n^{-2/3+\epsilon}$ for arbitrarily small fixed $\epsilon>0$. Use the [averaged local law and dyadic estimates](edge-averaging.md#2-spectral-inputs-and-a-check-of-the-weighted-inverse) at ratio $m/n$. On a high-probability event $|r-b_m|\le\eta/4$, at most $O(n^{2\epsilon})$ roots lie above $b_m-4\eta$, and
$$
\begin{aligned}
\sum_{0<r_i<b_m-4\eta}(b_m-r_i)^{-1}
&=n\frac{b_m-(1-m/n)}{2b_m}+O(n\sqrt\eta),\\
\sum_{0<r_i<b_m-4\eta}(b_m-r_i)^{-2}&=O(n\eta^{-1/2}).
\end{aligned}
\tag{7}
$$
The second bound follows by summing $O(nt^{3/2})$ counts times $t^{-2}$. The first uses [Bloemendal et al., Theorem 2.4 (2.13)](https://arxiv.org/pdf/1308.5729#page=6) at $b_m+i\eta$ after rescaling, with no restriction away from square shape.

Take $L=n^{-2/3-\epsilon}$. For a gap below $L$ on this event, $|r_2-b_m|\le\eta/2$ and (7) holds using only the lower roots. Impose **these latter conditions alone** on the conditioned variables. For $0<s<2L$, discard near roots from the positive sum in $(\log R)'$. Moving far denominators from $b_m$ to $r_2+s$ costs $O(\eta n\eta^{-1/2})$. The order-$n$ terms from the potential and (7) cancel. The resulting lower bound $-C n\sqrt\eta$ suffices for (6). This bounds the contribution from small gaps on the event by $O_q(L^{-q})$. Larger gaps cost at most $L^{-q}$. For the exceptional set use Hölder with the crude bound at some $q'\in(q,2)$. This proves (5) with arbitrarily small power loss.

## 4. Expanding without an inverse squared gap moment

Write
$$
R_0=\sum_{i\ge2}\frac{\xi_i}{\Delta_i},\quad
M=\sum_{i\ge2}\frac{\xi_i}{\Delta_i^2},\qquad
A=\begin{cases} R_0,&\text{deletion},\\ n-R_0,&\text{addition},\end{cases}
\quad R=A-N .
$$
We claim the first-norm expansion and auxiliary bounds
$$
\begin{aligned}
d&=\frac{\xi_1}{N}-\frac{\xi_1 R}{N^2}
+O_{L^1}(n^{-5/3+o(1)}),\\
\mathbb E|d-\xi_1/N|&\le n^{-4/3+o(1)},\qquad
\mathbb E|B^2-\xi_1^2|\le n^{-1/3+o(1)} .
\end{aligned}
\tag{8}
$$
In particular the leading approximation by a chi-square variable is compatible with a smaller systematic dependence on the starting root.

Here are the truncation details. Fix small $\delta>0$, put $t=n^{-1+\delta}$ and restrict first to the spectral event of (7) with $\epsilon<\delta/10$. The far roots in $R_0$ have unweighted inverse sum, evaluated at $r$ in place of $b_m$, equal to
$$
\begin{cases}
N+O(n\sqrt\eta),&\text{deletion},\\
n-N+O(n\sqrt\eta),&\text{addition}.
\end{cases}
$$
In the second line the zeros contribute $(n-m)/r$ and changing $m=p-1$ to $p$ in the leading constant costs $O(1)$. The identities at $g$ are $[b-(1-g)]/(2b)=c$ and $c+(1-g)/b=1-c$. The conditional variance after weighting by the independent $\xi_i$ is twice the far inverse-square sum, $O(n\eta^{-1/2})$. Hence the first absolute and second moments of the centered far contribution on the event are bounded by $O(n^{2/3+\epsilon})$ and $O(n^{4/3+2\epsilon})$.

There are at most $O(n^{2\epsilon})$ near terms. Before imposing any cutoff on the independent weights, their conditional first absolute and second moments are bounded by $O(n^{2\epsilon}/\Delta)$ and $O(n^{4\epsilon}/\Delta^2)$. By (5), using $q<2$ arbitrarily close to two,
$$
\begin{aligned}
\Pr(\Delta<t)&\le n^{-2/3+2\delta+o(1)},\\
\mathbb E[\Delta^{-1}1_{\{\Delta<t\}}]&\le n^{1/3+\delta+o(1)},\\
\mathbb E[\Delta^{-2}1_{\{\Delta\ge t\}}]&\le n^{4/3+o(1)} .
\end{aligned}
$$
For example the last bound uses $t^{q-2}\mathbb E\Delta^{-q}$. Combining the estimates, with Cauchy–Schwarz for the far terms on the close-gap event, gives
$$
\begin{aligned}
\mathbb E|R|&\le n^{2/3+o(1)},\qquad
\mathbb E[|R|1_{\{\Delta<t\}}]\le n^{1/3+\delta+o(1)},\\
\mathbb E[(R^2+M)1_{\{\Delta\ge t\}}]&\le n^{4/3+o(1)}.
\end{aligned}
\tag{9}
$$
Here $\epsilon$ can be arbitrarily small for each fixed $\delta$. Off the spectral event the first moments cost less than every inverse polynomial by Hölder and the crude bound of Section 3. For the second moments on $\Delta\ge t$ all inverse denominators are bounded by $1/t$.

Restrict further to $d\le t/2$ and $\max_i\xi_i\le n^\delta$, again with high probability. On $\Delta\ge t$ the bracket multiplying $d$ in (3) or (4) differs from $A$ by at most $2dM$. The unweighted inverse sum is $O(n+n^{2\epsilon}/t)=O(n)$ there, hence $|R|/N=O(n^\delta)$. Substitute $d=\xi_1/N-dR/N+O(d^2M/N)$ once on the right, giving
$$
|d-\xi_1/N+\xi_1 R/N^2|
\lesssim \frac{d R^2}{N^2}+
\frac{d^2 M}{N}\left(1+\frac{|R|}{N}\right).
$$
By (9) the first norm here is at most $n^{-5/3+3\delta+o(1)}$. On $\Delta<t$ use $d+\xi_1/N=O(t)$ on the restricted event, and independence of $\xi_1$ from $(R,\Delta)$ before restricting to bound the remaining term. This has the same cost by (9). The other exceptional sets are harmless by the crude inverse moments and the moment bound for $d$. Take $\delta$ arbitrarily small. The second line of (8) follows from the first and (9), bounding $B+\xi_1$ by $O(n^\delta)$ except on a set of negligible moments.

## 5. The signed term

For the starting **positive** spectrum set
$$
S=\frac{\nu}{r}-\frac n2+\sum_{i=2}^m\frac1{r-r_i}.
$$
This is its top-coordinate log derivative. Multiplying the joint density by $v(T)$ and integrating in $r$ from $r_2$ to infinity gives
$$
\mathbb E[S v(T)]=-h^{-1}\mathbb E v'(T).
\tag{10}
$$
The gap factor kills the boundary at $r_2$. Integrability follows from Section 3. Only one integration across this gap is used.

Averaging over the independent weights gives exactly
$$
\mathbb E[R\mid (r_i)] =
\begin{cases}
 S+n/2-(n-p-1)/(2r)-N,&\text{deletion},\\
-S+n/2-(n-p+2)/(2r)-N,&\text{addition}.
\end{cases}
$$
For addition, $\nu=(n-p)/2$ and the padded zeros have to be subtracted separately. In both lines the terms after $\pm S$ are $O_{L^1}(n^{1/3+o(1)})$ by the edge tails, bounded inverse moments and $n/2-(n-p)/(2b)=N$.

Multiply (8) by $N v(T)$. The term $(\xi_1-1)v(T)$ has zero expectation. The product $\xi_1 R$ can be replaced inside the expectation by the displayed conditional mean. Equation (10) now gives the first line of (1). For the second use both estimates of (8) and $\mathbb E(\xi_1-1)^2=2$. These calculations allow $v(T)=T$ by restricting to $|T|\le C\log n$ in the error bounds and using fixed polynomial moments on the complement, with Hölder below order two for singular terms. This proves the covariance assertions after subtracting the means.

The opposite signs are a useful check. Since $Y-Y_-=\tau B$, the difference of the two covariances must be $\tau\operatorname{Var}(B)$. Equation (1) gives $2\tau$ at first order by either calculation. Treating the weak independence limit as exact would miss the whole effect.

## 6. Checks and context

[Exact checks](check_minor.py) integrate the top score and the independent radial score over nine rectangular shapes. They expand the Laguerre density polynomial in successive gaps and integrate each exponential moment over the positive orthant. The real square $2\times2$ case instead uses independence of trace and relative gap, whose density is $r/\sqrt{1-r^2}$ for $0<r<1$. Both arcsine mixtures for column deletion are checked against the one-column gamma law. Numerical tests evaluate (3) and (4) in different eigenbases of the same matrix on 320 samples, including padded zeros.

The [coupled experiment](simulate_minor.py) uses the standardized definitions in Section 1. Upper is $\widehat{\operatorname{Cov}}(B,Y)/\tau$ and lower is $-\widehat{\operatorname{Cov}}(B,Y_-)/\tau$. Both limits are one. Parentheses are empirical standard errors, using centered cross products for the covariance estimates. The last column counts full normalized gaps $(y_1-y_2)/h$ below 0.25 and below 0.5 in the same draws.

```text
n p N    mean B (SE)    upper (SE)      lower (SE)     gap counts
16 8 262144 0.9877 (0.0024) 0.8990 (0.0088) 0.6404 (0.0066) 4514/17396
32 16 131072 0.9893 (0.0036) 0.9390 (0.0155) 0.7241 (0.0129) 1993/7666
64 32 65536 0.9856 (0.0052) 0.9721 (0.0272) 0.7782 (0.0245) 914/3610
128 64 32768 0.9926 (0.0074) 0.8332 (0.0463) 0.9807 (0.0460) 443/1739
256 128 8192 1.0025 (0.0153) 0.8348 (0.1147) 1.0731 (0.1180) 111/430
63 63 32768 0.9871 (0.0075) 1.0371 (0.0503) 0.7936 (0.0465) 421/1705
64 63 32768 0.9860 (0.0074) 0.9691 (0.0492) 0.8431 (0.0469) 443/1707
64 64 32768 0.9906 (0.0075) 0.9907 (0.0510) 0.8485 (0.0468) 439/1714
```

At $16\times8$ the lower covariance ratio is still only 0.6404 (SE 0.0066). Even the upper ratio at $128\times64$ lies more than three estimated standard errors below the limit. The gap count ratios are close to a quarter, consistent with quadratic repulsion. They cannot validate the bound down to arbitrarily small widths. The [finite CDF check](edge-parity.md) tests the two marginal laws separately without sampling error.

The secular equation and leading gamma law are well established. Related work includes [Gorin and Shkolnikov](https://arxiv.org/abs/1409.2016) on Hermite corners, [Huang](https://arxiv.org/abs/1907.10214) and [Bao et al.](https://arxiv.org/abs/2503.06549) on Wigner minors. The closest comparison here is the Wishart theorem of [Barbe, De Bruyne and Allez](https://arxiv.org/pdf/2511.12623#page=6). Their multilevel, multiroot limit is broader in that direction. We only need a single pair of roots and quantify the signed dependence that survives at the next order. The search for other proofs of (1)–(2) is incomplete. Run `python3 -B check_minor.py` for exact tests, and with NumPy run `python3 -B -c "from check_minor import numerical; numerical()"` and `python3 -B simulate_minor.py`.
