# A finite change of variables to check local edge averages

**Hand proof · 30 December 2026**

[Normalization shift](edge-normalization.md) · [Earlier transport proof](edge-transport.md) · [Fourth-pair consequence](permutation-curvature.md) · [Checks](check_normalization.py)

We compare local averages at two widths by moving a short window of Gaussian eigenvalues together. This gives another proof of the signed smoothing step, also for the unweighted density. The argument uses one change of variables and Taylor expansion of a smooth likelihood ratio. It never differentiates the top eigenvector. The result will let us resolve a displacement on the $n^{-1/3}$ scale **in density** from estimates on much broader test functions.

## 1. Models and smoothing claim

Take a real $n\times p$ matrix $G$ of independent standard normals, $g=p/n\to\gamma\in(0,\infty)$. Put
$$
W=G^\top G/n=V\operatorname{diag}(y)V^\top,\quad
D=\operatorname{diag}(W),\quad C=D^{-1/2} W D^{-1/2}.
$$
Here $D$ is a diagonal matrix. Use ordered positive roots $y_1>\ldots>y_k$ with $k=\min(n,p)$ and pad by zeros through $p$. Use independent Haar eigenvectors, randomizing signs and the basis at zero. Write
$$
b=(1+\sqrt g)^2,\quad h=b^{2/3}g^{-1/6}n^{-2/3},\quad
X=(\lambda_{\max}(C)-b)/h,\quad Y=(y_1-b)/h.
$$
Let $K$ be a fixed even compactly supported $C^2$ kernel of integral one with vanishing moments of orders 1 through 15. For example multiply $(1-x^2)_+^4$ by an even polynomial of degree at most 14. The constraints on the even moments have a positive definite Gram matrix. [Rational construction](check_normalization.py) verifies the constraints. Use $K_t(x)=K(x/t)/t$ and
$$
w=n^{-2},\qquad \delta=n^{-1/32},\qquad \rho=n^{-1/400}.
$$
For $Z=X$ or $Y$, and $H=1$ or any fixed centered Chebyshev trace $F_j$ of $C$ from [the generator calculation](trace-generator.md#2-a-calculation-on-the-product-of-spheres),
$$
\sup_x\left|\mathbb E H\{K_w(x-Z)-K_\delta(x-Z)\}\right|=O(n^{-2/5}).
\tag{1}
$$
In the narrow term one may use any fixed compactly supported continuous kernel of integral one at a width between $n^{-M}$ and $n^{-1}$ for fixed $M\ge1$.

Writing $f_C,f_W$ for the densities of $X,Y$, respectively, we also have
$$
\|f_C-K_\delta*f_C\|_\infty+\|f_W-K_\delta*f_W\|_\infty=O(n^{-2/5}).
\tag{2}
$$
This statement compares each law with its own local average. In particular it requires no rate for a Tracy–Widom approximation.

## 2. Spectral inputs and a check of the weighted inverse

Fix $\epsilon=1/10000$, $\eta=n^{-2/3+\epsilon}$. High probability means failure $O_L(n^{-L})$ for each fixed $L$. We list the inputs to allow a check of uniformity under the change of variables. With $E=V^\top(D-I)V$ we use
$$
\begin{gathered}
|y_1-b|\le 2h\log n,\quad
\|E\|\lesssim n^{-1/2+\epsilon},\quad
\max_{ij}|E_{ij}|\lesssim n^{-1+4\epsilon},\quad
\max_{ij}|V_{ij}|\lesssim n^{-1/2+\epsilon},\\
\#\{i:y_i\ge b-t\}\lesssim nt^{3/2}\quad
(t=4\eta,8\eta,\ldots\text{ up to a small constant}),\\
\sum_{0< y_i<b-4\eta}(b-y_i)^{-1}
=n\frac{b-|1-g|}{2b}+O(n\sqrt\eta).
\end{gathered}
\tag{3}
$$
These are the [Gaussian concentration estimates](edge-balls.md#3-comparing-gaussian-and-column-normalized-eigenvalues) and [spectral counts](edge-transport.md#2-coupling-and-spectral-counts) with the smaller fixed $\epsilon$. For clarity, at $z=b+it$ the error in the positive-root transform normalized by $n$ is bounded with high probability by $O(n^{\epsilon/2}/(nt))=O(\sqrt t)$ by [Bloemendal et al., Theorem 2.4 (2.13)](https://arxiv.org/pdf/1308.5729#page=6), scaling their eigenvalues by $\sqrt g$ and removing deterministic zeros. The transform with denominator $z-y_i$ has deterministic value
$$
\frac{z-|1-g|-\sqrt{(z-b)(z-(1-\sqrt g)^2)}}{2z}.
$$
Its imaginary part in absolute value bounds the count after multiplication by $O(nt)$ and allowance for the error, since $y_1\le b+\eta$ eventually. At $t=\eta$ each removed near term costs at most $1/\eta$ before normalization. On the other shells changing the real part to the inverse real denominator costs $O(\eta^2\sum_{b-y_i>4\eta}(b-y_i)^{-3})=O(n\sqrt\eta)$. This proves the last line. The error budget uses only the upper soft edge, also at $p=n$. When $p>n$, adding **all padded zeros** to the sum changes its main term to $n\sqrt g/(1+\sqrt g)$.

### A dyadic alternative to the two-block inverse estimate

Partition the labels into the near set $b-y_i\le4\eta$ of scale $\eta$ and shells of scales $s$ with $s<b-y_i\le2s$ outside it, ending with a bounded number of sets at constant scales. Each size is $O(ns^{3/2})$. For positive diagonal weights $B$ comparable to the respective scales, the block of $B^{-1/2}EB^{-1/2}$ between scales $s,t$ has norm at most
$$
C_0\min\left(n^{-1/2+\epsilon}(st)^{-1/2},
                    n^{4\epsilon}(st)^{1/4}\right)
\le C_0 n^{-1/6+3\epsilon}.
\tag{4}
$$
Use the operator norm and the Frobenius bound from the maximum entry, then take the geometric mean with weights $1/3,2/3$. The full norm costs an additional $O(\log n)$ by the matrix of block norms. Any subset of labels is allowed. If on the first set the weights are only bounded below by $c n^{-2/3-3/50}$, the bound gains a cost of at most $C_0 n^{3/50+\epsilon}$ from the two inverse square roots. The resulting full norm is $O(n^{-0.105})$. This last variant is for the [isolated-root calculation](edge-normalization.md#2-averaging-the-generalized-eigenvalue-perturbation). The following speed estimate requires no lower bound on $y_1-y_2$.

## 3. Speed along a straight path

Fix a smooth function $\phi$ equal to one on $[-1,1]$ and zero off $[-2,2]$, with $0\le\phi\le1$. For $|s|\le2\rho$ change the original positive roots by
$$
T_s(y)_i=y_i+s q_i,\qquad q_i=h\phi((y_i-b)/\eta).
$$
Keep $V$ fixed. These maps preserve the chamber and are bijective there, since the scalar derivative differs from one by $O(\rho h/\eta)$. The velocities are frozen at the original roots. Denote evaluation along this map by a subscript $s$. In particular $E_s$ uses the updated diagonal. Uniformly under (3),
$$
\|D_s-D\|\lesssim |s|h\, n^{-1+4\epsilon}.
$$
Indeed at most $O(n^{2\epsilon})$ roots move and every squared entry of $V$ is $O(n^{-1+2\epsilon})$. This preserves the matrix estimates in (3).

Let $r$ be any maximizer in eigenvalue coordinates, so $\operatorname{diag}(T_s(y)) r=\lambda_s(I+E_s)r$ and $r^\top(I+E_s)r=1$, where $\lambda_s$ is the largest root of $C_s$. The first basis vector gives $\lambda_s\ge y_1+s h-O(n^{-1+4\epsilon})\ge b-\eta/4$ eventually. Also $\lambda_s=O(1)$. Write $I_0=\{i:y_i\ge b-\eta\}$, $J=I_0^c$ and $B=\operatorname{diag}_J(\lambda_s-T_s(y)_i)$. These weights have the lower bounds of (4) since $|s|h=o(\eta)$. Upper bounds on weights are unnecessary. Shell summation gives $\operatorname{tr} B^{-1}=O(n)$ and $\operatorname{tr} B^{-2}=O(n^{4/3})$. The equation on $J$ gives
$$
\|B^{1/2}r_J\|\le C_0\|B^{-1/2}(E_s)_{J I_0}\|
\le C_0 n^{-1+4\epsilon}\sqrt{|I_0|\operatorname{tr}B^{-1}}
=O(n^{-1/2+5\epsilon}),
$$
by (4) and $\|r\|=O(1)$. Hence $\|r\|_1=O(n^{5\epsilon})$, by weighted Cauchy–Schwarz on $J$ and $|I_0|=O(n^{2\epsilon})$. Entrywise the equation now yields
$$
|r_i|\lesssim n^{-1+9\epsilon}/B_{ii}\quad(i\in J),\qquad
\|r_J\|^2=O(n^{-2/3+18\epsilon}).
$$
In particular $\|r\|^2=1+O(n^{-1+14\epsilon})$ by bounding $r^\top E_s r$ with the first norm. The Rayleigh quotient and the first test vector give $|\lambda_s-y_1-sh|=O(n^{-1+14\epsilon})$.

The maximum of the generalized Rayleigh quotients is Lipschitz along this short path. At a differentiability point its derivative agrees with that for any maximizing vector held fixed, by the touching inequality from both sides. Thus
$$
\frac{d X_s}{ds}
=\sum_i(q_i/h)r_i^2-\lambda_s\sum_j (Vr)_j^2\sum_i V_{ji}^2(q_i/h)
=1+O(n^{-3/5})
\tag{5}
$$
almost everywhere, using zero velocity at padded zeros. The omitted mass is bounded by $\|r_J\|^2$, and the second term is $O(n^{-1+4\epsilon})$. Also $Y_s=Y+s$. Hence for either statistic $s\mapsto Z_s-Z$ is increasing with Lipschitz inverse and derivative within $O(n^{-3/5})$ of one. This argument covers crossings without any gap derivative.

## 4. Likelihood ratio and the exceptional set

Let $J_s$ denote the density at the changed roots times the Jacobian divided by the original density. By the [real Laguerre joint density](https://arxiv.org/pdf/math/0607331#page=5), with $a_0=(|n-p|-1)/2$,
$$
\log J_s=\sum_{i\le k}\left[\log(1+s q_i')+a_0\log(1+s q_i/y_i)-ns q_i/2\right]
+\sum_{i<j\le k}\log\left(1+s\frac{q_i-q_j}{y_i-y_j}\right).
\tag{6}
$$
Here $q_i'$ is the scalar velocity derivative. In particular no hard-edge term moves near zero. Under (3) the first derivative at zero is $O(n^{3\epsilon})$. Indeed the near-near divided differences and scalar $q'_i$ are $O(h/\eta)$ with $O(n^{4\epsilon})$ terms. For moving $i$, combine the remainder as
$$
q_i\left[\frac{a_0}{y_i}-\frac n2+\sum_{0<y_j<b-4\eta}\frac1{y_i-y_j}\right].
$$
The bracket is $O(n\sqrt\eta)$ by (3), since changing $b$ to $y_i$ costs $O(n\eta+\eta n\eta^{-1/2})$ and the leading terms cancel. There are $O(n^{2\epsilon})$ moving roots and $hn\sqrt\eta=O(n^{\epsilon/2})$.

For derivatives of orders 2 through 16 it suffices to sum squares of the log slopes at zero, with the appropriate multiplicities. All slopes inside the logarithms are bounded, so the denominators at $|s|\le2\rho$ stay away from zero. The potential terms cost $O(n^{2\epsilon}nh^2)$, the near pairs and Jacobian terms $O(n^{4\epsilon}(h/\eta)^2)$, and the distant pairs $O(n^{2\epsilon}h^2 n\eta^{-1/2})$ by shells. Thus each log derivative through order 16 is $O(n^{3\epsilon})$ uniformly, $J_s$ stays bounded since $\rho n^{3\epsilon}=o(1)$, and $|J_s^{(l)}|\lesssim n^{3l\epsilon}$.

For $H=F_j$ include $|H|\le n^\epsilon$ in the good event, valid with high probability by [the fixed moments](trace-generator.md#2-a-calculation-on-the-product-of-spheres). As in (3) we can increase the constant in this bound. The first derivative of $W_s$ has trace norm $O(h n^{2\epsilon})$, higher derivatives vanish, and the same bounds hold for $D_s$. The diagonal entries stay bounded away from zero, so the positive-order derivatives of $C_s$ and hence of $H_s$ through order 16 are bounded in trace norm and absolute value respectively by the product rule. In particular $|H_s|\lesssim n^\epsilon$.

**Why truncation before moving the roots is safe.** Use loose fixed constants in (3) and in the bound on $H$. For each $s$ the inverse image of a tighter good configuration is good with these loose bounds. For example take twice the constants of (3) in the loose version and allow $2n^\epsilon$ for $|H|$. Indeed the inverse changes only the roots within $2\eta$ of $b$, by at most $2\rho h$, leaving the counts and distant sum unchanged. The change in $D$ obeys the same bound as before. The bound for $H$ follows by the same trace-norm perturbation estimate. A tighter configuration uses the same powers with smaller fixed constants and still has high probability. Consequently the image of the bad set lies in the complement of the tighter event. Changing variables there bounds its contribution, including $J_s$, by less than any fixed inverse power for polynomially bounded tests and weights. Here $F_j(C_s)$ is bounded by a polynomial even on the exceptional set since $C_s$ has trace $p$. An estimate on the original bad probability alone would fail to control a large likelihood ratio.

## 5. Averaging the finite change

Let $P$ be the narrow kernel minus $K_\delta$ and take a smooth compactly supported probability density $\psi$ on $(-1,1)$. For every $x$ the signed difference in (1) equals
$$
\mathbb E\int_{-\rho}^{\rho} A(s)P(x-Z_s)\,ds,
\qquad A(s)=\rho^{-1}\psi(s/\rho)H_s J_s.
$$
This is change of variables for each $s$, followed by averaging. Work on the good event by Section 4. Extend $A$ by zero. Its derivatives through order 16 satisfy $|A^{(l)}|\lesssim n^\epsilon\rho^{-1-l}$ since $3\epsilon<1/400$. Substitute $r=Z_s-Z$ in the integral. Replacing the inverse Jacobian by one and $A(s(r))$ by $A(r)$ costs at most $C_0 n^{\epsilon-3/5}\rho^{-1}$, using (5), $|s-r|\lesssim\rho n^{-3/5}$ and $\|P\|_1=O(1)$. There is no boundary error since $\psi$ has support strictly inside the window.

Now integrate $A(r)P(x-Z-r)$ on the line. Both kernels reproduce $A(x-Z)$ up to $O(n^\epsilon\rho^{-1}(\delta/\rho)^{16})$ by Taylor's theorem. For an arbitrary narrow kernel in (1) use instead $O(n^\epsilon\rho^{-2}n^{-1})$ for its error. All bounds are $O(n^{-2/5})$, proving (1). In particular no lower tail probability or limiting density derivative is used here.

To get (2) shrink the narrow convolution. For $X$ use the [finite density modulus](edge-translation.md#2-first-proof-using-the-density) $O(n^{-1/2}\log n+n^{1/3}w^{3/4})$. For $Y$, $T=\operatorname{tr}W$ has law $\chi^2_{np}/n$ independent of $R=y_1/T\ge1/k$ by Gaussian radial symmetry. Its density has bounded derivative for large $n$. Indeed the log derivative is $(np/2-1)/t-n/2$, and the extrema of the derivative occur at $nt/2=np/2-1\pm\sqrt{np/2-1}$. There the log derivative is bounded and the density is bounded by Stirling's formula at the mode. Conditioning on $R$ bounds the derivative of the density of $Y$ by $O((hk)^2)=O(n^{2/3})$. Thus $w=n^{-2}$ suffices. This proves (2).

### Check of the earlier signed estimate

Take $H=F_j$, $Z=X$. At width $\delta$ the [sphere generator](trace-generator.md#4-local-signed-masses-at-the-edge) gives
$$
\mathbb E[F_j K_\delta(x-X)]
=-\frac{\alpha c_j}{2j}\mathbb E K'_\delta(x-X)
+O(n^{-1}\delta^{-1}+\alpha n^{-1/2+\epsilon}\delta^{-2}),
\quad \alpha=1/(nh),\quad c_j=4j^2 b g^{(j-1)/2}.
$$
By Section 3, replacing $X$ by $Y$ in the derivative expectation costs $O(n^{-1/3+14\epsilon}\delta^{-3})=o(1)$. The [Gaussian tail and secant argument](edge-transport.md#5-derivative-on-the-broader-scale) applies unchanged to this polynomial bandwidth. This recovers the earlier signed estimate at width $1/n$ by (1). The finite Gaussian comparison and permutation formula in [the normalization note](edge-normalization.md) avoid that last derivative limit altogether.
