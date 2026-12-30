# Resolving the triangle term with a Tracy–Widom density

**Candidate hand proof · 30 December 2026**

**Later audit.** The [best translation and affine fit](edge-sign-affine.md) use the exact finite correlation CDF. They retain the order $hX$ term in (17) below and give a separate proof for the high-degree sign projections. Sharpness for the limiting density substitution in (2) remains open.

[Sign-flip shifts](edge-triangle.md) · [Normalization](edge-normalization.md) · [Independent Gaussian bound](edge-contraction.md) · [Exact tests](check_sign_profile.py) · [Numerical audit](sign_profile_test.py)

The [earlier Gaussian substitution](edge-global.md#1-statements) had an error larger than the second random shift. This audit asks whether a **single, explicit density** can describe both shifts to an error smaller than the second one. The key step is to eliminate the distant eigenvalues first and retain the whole cluster at the edge. For the remaining eigenvalue perturbation only a first inverse gap is needed.

## 1. Statement

Let $U$ have $p$ independent uniform unit columns in $\mathbb R^n$, $g=p/n\to\gamma\in(0,\infty)$. Put
$$
C=U^\top U,\quad b=(1+\sqrt g)^2,\quad h=b^{2/3}g^{-1/6}n^{-2/3},
\qquad a=\frac b{nh\sqrt g},\quad X=\frac{\lambda_{\max}(C)-b}{h}.
$$
Write $F_C,f_C$ for the exact CDF and continuous density of $X$, and $F_1,f_1$ for the real Tracy–Widom CDF and density. Let $F^*$ denote the exhaustive conditional CDF after independent fair sign changes of every entry. Use $D,E$ for the **standardized** pair and triangle shifts of [equation (1)](edge-triangle.md#1-statement). Equivalently, set $d_{ki}=U_{ki}^2-1/n$, $N=\binom p2$ and
$$
\begin{aligned}
D&=\frac{b\sqrt g\, n(n+2)}{h(n-1)N}\sum_k\sum_{i<j} d_{ki}d_{kj},\\
E&=\frac{36bg}{nh v_T}\sum_k\sum_{i<j<l}d_{ki}d_{kj}d_{kl},\\
v_T&=36\binom p3\left(\frac{2}{n(n+2)}\right)^3
 \frac{(n-1)(n+2)(n-2)(n+4)}{8n}.
\end{aligned}
$$
[The calculator](edge_signs.py) evaluates both in linear time by row sums. Write $O_*(n^r)$ for a deterministic bound $O_\varepsilon(n^{r+\varepsilon})$ for **every** fixed $\varepsilon>0$.

**Claims.** Uniformly over the whole real line,
$$
\|F_C-F_1(\cdot+5a/2)\|_\infty+
\|f_C-f_1(\cdot+5a/2)\|_\infty=O_*(n^{-2/3}),
\tag{1}
$$
$$
\left\|\sup_x\left|F^*(x)-F_C(x)+(D+E) f_1(x+5a/2)\right|\right\|_{L^2}
=O_*(n^{-3/2}).
\tag{2}
$$
The second norm is over the original data. The same bound holds with $D f_1(x)+(5a/2)D f_1'(x)+E f_1(x)$ in the correction. The three respective orders are $n^{-5/6},n^{-7/6},n^{-4/3}$. Thus after just $D f_1(x+5a/2)$ the error in that norm is asymptotic to
$$
n^{-4/3}\frac{4\sqrt3\,b}{b^{2/3}g^{-1/6}\sqrt g}\,\|f_1\|_\infty .
$$
This follows by the reverse triangle inequality and [the exact triangle variance](edge-triangle.md#3-which-harmonics-can-contribute). The gain in (2) requires the **exact fresh CDF** as baseline. The absolute approximation in (1) is much too coarse to replace it. There is no estimate here for simulation error from a finite number of flips or for signs applied after centering in the original coordinates.

Sections 2–4 prove (1) and Section 5 gives (2). The proof reuses the earlier Haar moment, spectral count and harmonic bounds. It gives separate checks of the distant-root error, loss in passing to a density, and CDF transfer. The [companion argument](edge-contraction.md) handles moving Gaussian thresholds independently of the earlier relative determinant proof.

## 2. A scalar estimate within a matrix perturbation

Couple with $W=G^\top G/n=V\Lambda V^\top$ for standard Gaussian $G$ by taking the directions of its columns. Let $D_0=\operatorname{diag}(W)$, $R=V^\top(D_0-I)V$, $y_i=\Lambda_{ii}$ in decreasing order, padded with zeros through $p$ if necessary. Then $C=D_0^{-1/2}W D_0^{-1/2}$. Write $\lambda=\lambda_{\max}(C)$ and $Y=(y_1-b)/h$. Randomize the eigenbasis at zero and the column signs, giving a Haar $V$ independent of the roots.

Fix a sufficiently small $\theta>0$ and $\eta=n^{-2/3+\theta}$. In high probability bounds below $\lesssim_\theta n^r$ allows $C_\theta n^{r+C\theta}$ for an absolute $C$ which may change between lines. Failure probabilities are $O_L(n^{-L})$ for every fixed $L$. We take $\theta$ arbitrarily small at the end. Use the following inputs.

* The [Gaussian spectral bounds](edge-averaging.md#2-spectral-inputs-and-a-check-of-the-weighted-inverse) give $|y_1-b|\le 2h\log n$, $\|R\|\lesssim_\theta n^{-1/2}$, $\max |R_{ij}|\lesssim_\theta n^{-1}$ and $O(nt^{3/2})$ labels within $t$ of the upper edge at dyadic scales from $4\eta$ through fixed constants. These statements use the [averaged local law](https://arxiv.org/pdf/1308.5729#page=6) near the upper edge only. The estimates there work for any sufficiently small fixed $\theta$ by using local-law loss $\theta/2$ and [entry concentration](edge-balls.md#3-comparing-gaussian-and-column-normalized-eigenvalues) with loss $\theta$.
* Put $I=\{i:y_i\ge b-4\eta\}$ and $J=I^c$. With $k=\min(n,p)$,
$$
\sum_{i\in J,\ i\le k}(b-y_i)^{-1}
=\frac{n(b-|1-g|)}{2b}+O(n\sqrt\eta),\qquad
\sum_{i\in J}(b-y_i)^{-1}=\frac{n\sqrt g}{1+\sqrt g}+O(n\sqrt\eta).
\tag{3}
$$
The second sum includes all padded zeros. Also $\sum_{i\in J}(b-y_i)^{-2}=O(n\eta^{-1/2})$ by shells. The [Rayleigh quotient bound](edge-averaging.md#3-speed-along-a-straight-path) gives $|\lambda-y_1|\lesssim_\theta n^{-1}$. It follows there by cutting at $b-\eta$, without a gap restriction.

**First inverse gap, independently.** For $\Delta=y_1-y_2$,
$$
\mathbb E\Delta^{-1}=O_*(n^{2/3}).
\tag{4}
$$
Given all the other positive roots, integrate the derivative of the [real Laguerre density](https://arxiv.org/pdf/math/0607331#page=5) in $y_1$. The density vanishes at $y_2$ and infinity, and the linear factor at $y_2$ makes the first reciprocal integrable conditionally. With $\nu=(|n-p|-1)/2$ this gives
$$
\mathbb E\sum_{i=2}^k(y_1-y_i)^{-1}=n/2-\nu\mathbb E(1/y_1).
$$
The inverse has bounded fixed moments for large dimensions since $y_1\ge\operatorname{tr} W/k$ and $n\operatorname{tr} W\sim\chi^2_{np}$. Hence $\mathbb E(1/y_1)=1/b+O(h\log n)$ by the edge bound and Cauchy–Schwarz. On the good event the sum over $i\in J$, $i\ge3$, $i\le k$ has the first main term in (3) with error $O(n\sqrt\eta)$. Changing denominators costs $O(\eta n\eta^{-1/2})$ and excluding index two costs at most $1/(4\eta)$ if present. This lower bound on the **expectation** of the remaining positive terms cancels the order-$n$ part of the full expectation. It proves (4) also when $p=n$, where $\nu$ is negative. Compare the [conditional short-gap proof](edge-minor.md#3-checking-the-close-gap-estimate-at-all-small-scales). In contrast, $\mathbb E\Delta^{-2}$ diverges by the same linear factor in the conditional density.

**Eliminate $J$ first.** Work on the good event. Put $B=\lambda I_J-\Lambda_J$ with $I_J$ here the identity matrix and $K=B^{-1/2}R_{JJ}B^{-1/2}$. A shell of scale $s$ has $O(ns^{3/2})$ indices and $B_{ii}\asymp s$. The last shell can have constant scale and include zeros. By operator norm and maximum entry,
$$
\|K_{st}\|\lesssim_\theta\min\left(n^{-1/2}(st)^{-1/2},(st)^{1/4}\right).
\tag{5}
$$
Interpolating the two bounds gives $\|K\|\lesssim_\theta n^{-1/6}$ after summation. The matrix $\lambda(I+R)-\Lambda$ is positive semidefinite and singular. Its $J$ block is positive definite. The Schur complement therefore gives an exact relation
$$
\lambda=\lambda_{\max}(\Lambda_I+H),\qquad
H=-\lambda R_{II}+\lambda^2 R_{IJ}B^{-1/2}(I+\lambda K)^{-1}B^{-1/2}R_{JI}.
\tag{6}
$$
For each $i\in I$ let $w^{(i)}=B^{-1/2}R_{Ji}$. On one shell,
$$
\|w^{(i)}_s\|\lesssim_\theta n^{-1/2}s^{1/4}.
\tag{7}
$$
In particular $\|H\|\lesssim_\theta n^{-1}$ by this estimate, the entry bound and $|I|\lesssim_\theta 1$.

Let $w=w^{(1)}$. Bounding the entire inverse error by $\|K\|\|w\|^2$ would give only $n^{-7/6}$ up to small losses. Instead keep the linear term in $K$. Equations (5)–(7) give
$$
|w_s^\top K_{st}w_t|
\lesssim_\theta n^{-1}\min\left(n^{-1/2}(st)^{-1/4},(st)^{1/2}\right)
\le C_\theta n^{-4/3+C\theta}.
\tag{8}
$$
The last inequality uses weights $2/3,1/3$, reversing those for the operator estimate. The quadratic remainder of the inverse costs at most $C\|K\|^2\|w\|^2\lesssim_\theta n^{-4/3}$. Replace $\lambda$ by $b$ in both exterior powers, using $|\lambda-b|=O(\eta)$. In the diagonal inverse this costs at most $C\eta\max_i R_{i1}^2\sum_{i\in J}(b-y_i)^{-2}\lesssim_\theta n^{-4/3}$. This proves
$$
H_{11}=-b R_{11}+b^2\sum_{i\in J} R_{i1}^2/(b-y_i)+O(n^{-4/3+C\theta}).
$$

**Near block.** For any unit vector $x$ on $I$, put $t=(1-x_1^2)^{1/2}$. The trace norm of $xx^\top-e_1e_1^\top$ is $2t$. Thus
$$
0\le \lambda-y_1-H_{11}
\le\max_{0\le t\le1}(-\Delta t^2+2\|H\|t)\le\|H\|^2/\Delta .
\tag{9}
$$
For a singleton block the left side vanishes. By (4), the error on the good event is $O_*(n^{-4/3})$ in first norm. The target expression with cutoff $J$ has polynomial moments on its complement since every displayed far denominator is at least $4\eta$. We do not extend the inverse in (6) to that complement. Together,
$$
\lambda-y_1=-b R_{11}+b^2\sum_{i\in J\setminus\{1\}}\frac{R_{i1}^2}{b-y_i}
+O_{L^1,*}(n^{-4/3}).
\tag{10}
$$
The notation means the first norm obeys the indicated deterministic $O_*$ bound. In particular no near denominator was expanded at a possibly colliding root.

## 3. Conditional drift and the density step

Let $T=\operatorname{tr}W$. By [the two exact Haar moments](edge-normalization.md#two-haar-moments),
$$
\mathbb E_V R_{11}=T/p-1+2(y_1-T/p)/(p+2),\qquad
\mathbb E_V R_{i1}^2=2/(np)+O(n^{-3+C\theta})\quad(i\ne1).
$$
The second estimate holds on the spectral event where $T=p+O(n^\theta)$, $\operatorname{tr} W^2=p(1+g)+O(n^\theta)$ and $\|W\|$ is bounded, including for zero roots. Take the conditional expectation of (10) in first norm **before** imposing any event involving $V$. By (3) and $|y_1-b|=O(h\log n)$, the result is
$$
\mathbb E[\lambda-y_1\mid\Lambda]
=-b(T-p)/p-2b/(n\sqrt g)+O_{L^1,*}(n^{-4/3}).
\tag{11}
$$
Indeed the two constant terms times $n$ are $-2b(b-1)/g$ and $2b^2\sqrt g/[g(1+\sqrt g)]$. The spectral exceptions in this substitution again cost less than any inverse power. This proves the corresponding mean estimate by averaging.

For any bounded twice continuously differentiable test $u$ with bounded derivatives,
$$
\left|\mathbb E u(X)-\mathbb E u(Y-2a)\right|
\le O_*(n^{-2/3})(\|u'\|_\infty+\|u''\|_\infty).
\tag{12}
$$
Taylor expand at $Y$ using the high probability $n^{-1+C\theta}$ coupling and polynomial moments on the complement. The error of (11) is divided by $h$. For its trace term use the exact gamma integration identity $\mathbb E[(T-p)u'(Y)]=2\mathbb E[y_1u''(Y)]/(nh)$ since $y_1/T$ is independent of $T$. Multiplication by $b/(ph)$ costs $O(n^{-2/3})$ in total.

**A quantitative modulus at very small widths.** We need more than the earlier modulus with a floor of order $n^{-1/2}\log n$. Here is a polynomial bound, deliberately crude in $n$. Write $A=UU^\top$, $\lambda=\lambda_{\max}(A)$, $v$ a unit top eigenvector and
$$
z=U^\top v,\qquad r_i=(C^2)_{ii},\qquad
M=\sum_i(\lambda-r_i)z_i^2 .
$$
Use the [directional identity (5) and bounds (3)–(7)](edge-density.md#3-bounding-mass-per-unit-length-on-exceptional-sets) with $Q=\min_i\|Au_i-r_i u_i\|^2\le M$, $\mathbb E Q^{-4}\le C p n^4$. Denote the top gap of $A$ by $G_0$. All polynomial bounds here have fixed exponents independent of the cutoffs. The inequalities already give an $n^{O(1)}$ density bound in eigenvalue units, also with any one column deleted.

* The measure on $Q\le2t$ has density bounded by $n^{O(1)}t^2$ for $0<t<1$. Use a cutoff ending at $4t$ in (7) of that note. Its derivative term in (6) there is bounded by $n^{O(1)}Q^{-2}$ on the transition, and $\mathbb E[Q^{-2}1_{Q\le4t}]\le16t^2\mathbb E Q^{-4}$.
* On $G_0\le2t$ the density is at most $n^{O(1)}\sqrt t$. On an interval $[u,u+t']$ of length $t'\le t$, every leave-one-out largest root lies in $[u-2t,u+t']$ by interlacing. Its probability is bounded by $n^{O(1)}t$. In [the individual column estimate](edge-density.md#4-continuity-even-through-possible-eigenvalue-collisions) apply Cauchy–Schwarz to this event and $L_i(1/Q)$, whose second norm is polynomial by the fourth inverse moment. The event involves only the other columns. Sum and divide by interval length.
* Let $\chi$ be the product of piecewise linear cutoffs in $Q,G_0$ rising from zero at $t$ to one at $2t$. Then $\chi/M$, set to zero where $\chi=0$, has Lipschitz norm at most $n^{O(1)}t^{-3}$. On the active set differentiation of the simple top projector costs at most $n^{O(1)}/t$ by its eigenvector equation. The reciprocal of $M$ costs a further $t^{-2}$ in the derivative. The cutoff vanishes on the boundary, so integration along geodesics gives the global bound. Summing the directional identity with this weight gives the density of the $\chi$-weighted law as a sum of CDFs weighted by $L_i(\chi/M)/2$. Its Lipschitz constant is at most $n^{O(1)}t^{-3}$ by the original density bound.

The affine scaling to $X$ preserves polynomial bounds. Use the continuous density version from [the same proof](edge-density.md), or take uniform limits of the last cutoffs. Taking $t=w^{2/7}$ gives
$$
\sup_{|x-y|\le w}|f_C(x)-f_C(y)|\le n^{O(1)} w^{1/7},\qquad 0<w<1.
\tag{13}
$$
For $Y$ a polynomial Lipschitz bound follows by the [radial gamma calculation](edge-contraction.md#4-beyond-the-window). These bounds suffice to pass to an arbitrarily narrow **fixed inverse power** of $n$.

## 4. Averaging at adjustable precision

Here are details on the exponents when reusing the [finite change of variables](edge-averaging.md#3-speed-along-a-straight-path). Fix $0<\varepsilon<1/10$, choose $\theta>0$ sufficiently small compared with $\varepsilon$, and put
$$
\rho=n^{-\varepsilon/12},\qquad \delta=n^{-\varepsilon/6},\qquad w=n^{-B}
$$
for $B$ large enough in (13). Choose an even smooth compactly supported kernel $K_0$ of integral one and vanishing moments through $m-1$, $m\ge12/\varepsilon$. Multiplying a positive even bump by a polynomial suffices by positive definiteness of its moment matrix. Write $K_t(v)=K_0(v/t)/t$.

Move positive Gaussian roots by $s h\phi((y_i-b)/\eta)$ for $|s|\le2\rho$, with $\phi$ equal to one on $[-1,1]$ and zero outside $[-2,2]$. Freeze velocities at the original spectrum and hold $V$ fixed. The derivation of [speed (5)](edge-averaging.md#3-speed-along-a-straight-path) actually gives almost everywhere
$$
Y_s'=1,\qquad X_s'=1+O(n^{-2/3+18\theta}).
\tag{14}
$$
Indeed the generalized eigenvector normalized in the moving metric has squared mass $O(n^{-2/3+18\theta})$ outside the unit-speed labels, total Euclidean square $1+O(n^{-1+14\theta})$ and metric derivative cost $O(n^{-1+4\theta})$ after division by $h$. These bounds follow there from the shell sums and $\ell^1$ norm $O(n^{5\theta})$. At differentiability the touching Rayleigh quotient gives the derivative even if a maximizer is nonunique.

The [likelihood product (6)](edge-averaging.md#4-likelihood-ratio-and-the-exceptional-set) has first log derivative $O(n^{3\theta})$ at zero by (3). For all higher fixed orders up to $m$ the same bound follows from the sum of squared slopes there since the individual log slopes at zero are bounded and their denominators stay separated from zero. Thus with a smooth probability bump $\psi$ on $(-1,1)$ the product $A(s)=\rho^{-1}\psi(s/\rho)J_s$ of the averaging density and likelihood has derivatives $O_i(\rho^{-1-i})$ through $m$, since $3\theta<\varepsilon/12$. The inverse image of the tighter good set stays in the looser one as in the cited proof. In particular the roots outside $2\eta$ do not move, $D_0$ changes by $O(\rho h n^{-1+4\theta})$ and the top root changes by at most $2\rho h$. This controls the exceptional contribution after change of measure even with the polynomial upper bound on the narrow kernel. Only the spectral and entry events used for the speed and likelihood enter this truncation.

For $Z=X,Y$ change variables from $s$ to $Z_s-Z$ using (14). Replacing the inverse Jacobian by one and the pulled-back $A$ by $A$ costs $O(n^{-2/3+18\theta}\rho^{-1})$ against the difference of the two kernels of bounded first norm. The inverse argument changes by at most $O(\rho n^{-2/3+18\theta})$. Extending $A$ by zero is valid because of the interior support. Taylor expansion against the two kernels now costs $O_m(\rho^{-1}(\delta/\rho)^m)$. Thus
$$
\|f_Z-K_\delta*f_Z\|_\infty
\le O\left(n^{-2/3+18\theta}\rho^{-1}+\rho^{-1}(\delta/\rho)^m+n^{-1}\right),
$$
where $f_X=f_C$, $f_Y=f_W$ and the last cost removes $K_w$ by (13) with $B$ sufficiently large. Constants can depend on $\varepsilon$. Applying (12) to the broad kernel costs $O_*(n^{-2/3})\delta^{-3}$, with the exponent loss in (12) taken below $\varepsilon/4$. For CDFs use its bounded primitive and integrate the density smoothing errors on $[-3\log n,3\log n]$. Equivalently integrate the final density comparison there. The coupling and [Gaussian tails](edge-balls.md#1-statement) bound the omitted probabilities by less than any inverse power. Shrink the initial $\varepsilon$ to absorb logarithms. We have proved
$$
\|F_C-F_W(\cdot+2a)\|_\infty+\|f_C-f_W(\cdot+2a)\|_\infty=O_*(n^{-2/3}).
\tag{15}
$$

Finally $(nb+nhx-\mu)/\sigma=x+a/2+O(n^{-4/3}+n^{-1}|x|)$ with slope $1+O(n^{-1})$. Apply [the global Gaussian estimate](edge-contraction.md#1-target-and-inputs) at this argument. Replacing it by $x+a/2$ costs $O(n^{-1})$ uniformly by the exponential bounds on $f_1,f_1'$ on both tails, using a bounded interval for $|x|\le1$. This proves (1). The [earlier global bound](edge-global.md#1-statements) with small exponent loss would also suffice. Neither proof substitutes a moving threshold into a theorem stated only for a fixed lower bound.

## 5. From a deterministic density to a conditional CDF

Let $P$ denote the exhaustive sign average and $a_Z(x)=\mathbb E[Z1_{\{X\le x\}}]$ for centered $Z$. Use the unit pair $S$ and triangle $T_3$,
$$
\begin{gathered}
c=\sqrt{(n+2)/(2(n-1))},\quad
S=\frac{cn}{2\sqrt N}(\operatorname{tr}C^2-\mathbb E\operatorname{tr}C^2),\quad
m_0=2b\sqrt g,\quad \alpha=\frac c{h\sqrt N},\\
T_3=6\sum_{i<j<l}\operatorname{tr}(B_i B_j B_l),
\qquad B_i=u_i u_i^\top-I/n .
\end{gathered}
$$
In this notation $D=\alpha m_0 PS$ and $E=6bg\,PT_3/(nhv_T)$. Their second norms have orders $n^{-5/6}$ and $n^{-4/3}$, respectively. Write $f_\circ(x)=f_1(x+5a/2)$.

**Improving the pair weight.** We need $|M-m_0|\lesssim_\theta n^{-2/3}$ with high probability. A maximum diagonal bound gives only $n^{-1/2+C\theta}$. Here is where retaining the edge subspace helps again. Set $\mu_0=1+(p-1)/n$, $B_*=\sqrt n\,\operatorname{diag}(r_i-\mu_0)$ and
$$
B_W=\sqrt n\,\operatorname{diag}\left((W^2)_{ii}-\mu_0-(1+\mu_0)((D_0)_{ii}-1)\right).
$$
Two entry estimates suffice,
$$
\|B_*-B_W\|+\max_{i,j}|(V^\top B_W V)_{ij}|\lesssim_\theta n^{-1/2}.
\tag{16}
$$
Here is a check of the dependencies in [the diagonal compression calculation](edge-compression.md#2-conditional-means-and-concentration-in-the-gaussian-eigenbasis). For the first estimate condition on $C$. With $d_j=(D_0)_{jj}-1$ the discrepancy before multiplying by $\sqrt n$ is up to sign
$$
(r_i-\mu_0)d_i+d_i^2+(1+d_i)\sum_{j\ne i}d_j C_{ij}^2 .
$$
The independent radii give conditional second norm $O(n^{-1})$ for the sum when $\sum_{j\ne i}C_{ij}^4=O(n^{-1})$. Gaussian polynomial moments of the radii give all higher fixed norms at this scale. The fourth-power bound and $|r_i-\mu_0|\lesssim_\theta n^{-1/2}$ follow by conditioning on $u_i$ and summing independent cosine powers.

For the second estimate condition instead on the eigenvalues of $W$. The diagonal means are
$$
\sqrt n\left(\frac{\operatorname{tr}W^2+2y_i^2}{p+2}-\mu_0
 -(1+\mu_0)\left(\frac{\operatorname{tr}W+2y_i}{p+2}-1\right)\right)
\lesssim_\theta n^{-1/2}
$$
in absolute value and the other means vanish by column signs. On the common set $\|B_W\|\lesssim_\theta1$, $\max|V_{ji}|\lesssim_\theta n^{-1/2}$ of high conditional probability by Haar row concentration, each entry has Lipschitz constant $O(n^{C\theta})$ in Frobenius norm. The external column changes use the first bound. Changes in the diagonal use its $O(\sqrt n)$ Lipschitz constant against the coordinatewise product of two columns, of norm at most $\max |V_{ji}|$. Extend and clip at the polynomial bound as in the cited proof. [Haar concentration](https://case.edu/artsci/math/mwmeckes/elizabeth/Haar_notes.pdf#page=38) at a sufficiently large multiple of the Lipschitz constant times $n^{-1/2+\theta}$ and a union bound give (16). The two conditionings apply to separate events.

Write $\omega=z/\sqrt\lambda$ and $r=V^\top D_0^{-1/2}\omega$. This is precisely the metric-normalized maximizer in [the speed argument](edge-averaging.md#3-speed-along-a-straight-path) at zero, with $\|r\|_1\lesssim_\theta 1$. Since $\omega=D_0^{1/2}Vr$, (16) and $\|D_0-I\|\lesssim_\theta n^{-1/2}$ give $|\omega^\top B_*\omega|\lesssim_\theta n^{-1/2}$. Consequently
$$
M=\lambda(\lambda-\mu_0)-\lambda n^{-1/2}\omega^\top B_*\omega
=m_0+O(n^{-2/3+C\theta}).
\tag{17}
$$

**Recovering the pair and triangle coefficients.** For a spherical eigenfunction $-\Delta Z=kZ$, spherical integration by parts gives
$$
-a_Z(x)\,dx=(kh)^{-1}\mathbb E[\partial Z\,1_{\{X\in dx\}}],\qquad
\partial Z=\langle\nabla Z,\nabla\lambda\rangle .
$$
This uses only the a.e. gradient of the Lipschitz top root as in [the earlier proof](edge-triangle.md#2-spectral-inputs-and-notation). Thus the weighted density $g_M=-a_S/\alpha$ represents the measure with weight $M$. For the triangle the eigenvalue is $6n$ and
$$
\partial T_3=12\left(\lambda^3-\sum_i(C^3)_{ii} z_i^2\right)-24(1+g-2/n)M
=36bg+O(n^{-1/2+C\theta})
$$
with high probability by [the cubic diagonal estimate](edge-triangle.md#2-spectral-inputs-and-notation), using concentration loss $\theta$. The leading constant uses $\sum_i z_i^2=\lambda$.

Average these identities on $[x,x+n^{-2}]$. For each of $S,T_3$ the cost in its CDF pairing is $O(n^{-1})$ by Cauchy–Schwarz and bounded density from (1). In the averaged measures (17) and the displayed derivative can be used since exceptional probabilities still beat every power after multiplication by $n^2$. Both weights have polynomial bounds. Equation (1) and bounded $f_\circ'$ now give uniformly
$$
g_M=m_0 f_\circ+O_*(n^{-2/3}),\qquad
a_{T_3}=-\frac{6bg}{nh}f_\circ+O_*(n^{-5/6}).
\tag{18}
$$
In the first estimate division by $\alpha$ costs $O(n^{1/3})$. The projections $a_S PS$ and $a_{T_3}PT_3/v_T$ therefore give the two displayed terms of (2) to the required precision.

**The disjoint pair.** One can avoid differentiating an approximate density. Put $\Gamma=|\nabla S|^2/(4n)$, $J(x)=\mathbb E[(S^2-\Gamma)1_{\{X\le x\}}]$. By [the sphere identity (13)](edge-triangle.md#5-the-repeated-pair-and-local-moments),
$$
-J(x)\,dx=\alpha\mathbb E[SM\,1_{\{X\in dx\}}],\qquad
\|\Gamma-1\|_1=O_*(n^{-1/2}).
$$
The second bound follows from the same quadratic and cubic diagonal estimates used above. Average on an interval of length $w=n^{-1/2}$. Replacing $M$ by $m_0$ in the right-hand average before multiplication by $\alpha$ costs $O_*(n^{-2/3})$ by (17), bounded density and $|S|\lesssim_\theta1$ with high probability from fixed-degree moments. The remaining signed average is $m_0[a_S(x+w)-a_S(x)]/w$, of size $O(\alpha)$ by (18) and the bounded derivative of $f_\circ$. The average of $J$ is thus $O_*(n^{-2/3})$. Removing that average costs $O_*(n^{-1/2})$ by the same moment and interval bounds for $S^2,\Gamma$. Hence $\sup|a_{S^2-1}|=O_*(n^{-1/2})$. The four-distinct-label part has norm tending to $\sqrt2$, and the other centered terms have second norm $O(n^{-1/2})$ by [the repeated-label decomposition](edge-triangle.md#5-the-repeated-pair-and-local-moments). Thus the same pairing bound holds for the normalized disjoint pair.

**Other harmonics and the supremum.** The [symmetric list through total degree eight](edge-triangle.md#3-which-harmonics-can-contribute) leaves only these contributions.

* For the unit fourth pair and the unit mixed $4,2,2$ sum, the [reflection bound](orbit-reflection.md#1-degree-and-number-of-columns) with $m=4$ and respectively two and three active columns gives CDF pairings $O(n^{-1}),O(n^{-1/2})$. The indicator depends only on the frame operator. Both sums are symmetric with separately centered kernels. Each sign projection costs a factor $O(n^{-1})$ by the degree-four slot bound. This route bypasses the estimate on the moving cubic matrix.
* For the disjoint pair and four-cycle use the [four-slot Gram estimates](orbit-sharp.md#4-checking-the-four-slot-inequality). The normalized cycle has sign projection norm $O(n^{-3/2})$ and its pairing is bounded. The disjoint pair has projection norm $O(n^{-1})$ and the pairing just bounded. Inverting their unit-diagonal Gram matrix adds only $O(n^{-1})$ to the disjoint pairing since the off-diagonal entry is $O(n^{-1})$.
* These are finitely many projected scores multiplied by deterministic functions bounded simultaneously over $x$. Above total degree eight use [the CDF bracketing estimate](orbit-cdf.md#1-uniform-expansion) of $O(n^{-3/2}\log n)$ in second norm of the supremum. A variance bound at each threshold would not suffice.

This proves (2). For the alternative profile use Taylor's theorem with bounded $f_1''$ and $a^2\|D\|_2+a\|E\|_2=O(n^{-3/2})$. One also gets the same error bound for $F^*(x)-F_C(x-D-E)$ by integrating (1) and using $\|D+E\|_4=O(n^{-5/6})$.

## 6. Prior work and limitations

**A close match for the radial coefficient.** [Yunxiao Ma, Long Yu and Wang Zhou, Proposition 2.12](https://arxiv.org/pdf/2612.24223#page=8) give a deterministic edge displacement $\kappa_N V_N$ and a separate random displacement under quadratic-form concentration. In their notation use $N=p$, identity population and $n$ coordinates. Their [equation (2.3)](https://arxiv.org/pdf/2612.24223#page=6) gives $v_0=-\sqrt g/(1+\sqrt g)$ and $L_0=b/g$. Hence $\kappa_N=-L_0(1+L_0v_0)=b/g^{3/2}$. For Gaussian columns $V_N=2/n$. Multiplication by $g$ to change from division by $p$ to division by $n$ gives **exactly $2b/(n\sqrt g)$**. The sample mean of the radial errors likewise gives $b(T-p)/p$. The signs in (11) reverse because it subtracts the Gaussian top root. This is substantial overlap. Their displayed remainder includes $1/N$, already the size of the deterministic term here. Their comparison concerns self-consistent edges. The question here is whether coupled top roots and their marginal densities follow that displacement to smaller error. The coefficient by itself is weak evidence of originality.

* [Bao, Pan and Zhou](https://arxiv.org/abs/1110.5208), [Pillai and Yin](https://arxiv.org/abs/1112.2381) and [Renyuan Ma, Fan and Misiakiewicz](https://arxiv.org/pdf/2612.21535#page=3) give edge universality results in different models. In particular Example 1.4 of the latter discusses sample correlations. Centered Gaussian columns give uniform directions in the residual subspace. This identifies the unconditional law after reducing the dimension by one. Entrywise sign changes in the original coordinates need not preserve that subspace. [Schnelli and Xu](https://arxiv.org/abs/2108.02728) give a nearly $n^{-1/3}$ convergence rate for independent entries. [Forkman, Josse and Piepho](https://doi.org/10.1007/s13253-019-00355-5) study standardized PCA and practical calibration. [RMTstat](https://github.com/cran/RMTstat/blob/6ac37dc7e63b8db91348d5b920b7377bc42ee131/R/WishartMax.R#L17-L23) uses half-unit centering for real Wishart. [The resampling branch of psych](https://github.com/cran/psych/blob/f0e9e6f5beeaf5206c2b846f45a94edabb294d76/R/fa.parallel.R#L61-L81) samples columns with replacement and recomputes correlations.
* [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) motivate the sign experiment. [Hu, Wang, Zhang and Zhou, Theorem 2.6](https://arxiv.org/pdf/2301.11718#page=6) compare the permutation edge by allowing inverse-power changes to both the threshold and probability. The norm in (2) instead measures the dataset-dependent error of a sign CDF over all thresholds. [Klartag, Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8) is a precedent for the single-sphere projection. The comparison still needed is the **conditional** signed CDF at the first two random orders after angular normalization. No priority claim. None of the checks below constitutes formal verification.

## 7. Attempts to break the estimates

Run `python3 -B check_sign_profile.py` for rational checks of the determinant algebra, 6,561 pairs of shell exponents, five radial coefficients and example bandwidth budgets. Run `python3 -B sign_profile_test.py` with NumPy and SciPy for the following numerical checks.

**Near collisions.** Generate 64 Gaussian spectra per shape, draw independent orthogonal bases, and reduce the top gap to a fraction of its original size by moving the second root. Retain the first two roots in (6) and use the exact $\lambda$ in the eliminated block. This tests deterministic algebra under an altered law. In 576 cases (6) reproduced the top root within $10^{-10}$ and the largest ratio to the upper bound in (9) was 0.918 or less. At $48\times48$ the median absolute error of $y_1+H_{11}$ in edge units was 0.148 at the original gap and 0.675 at a millionth of the gap. Adding $H_{12}^2/\Delta$ reduced the former to 0.033 but raised the latter to about 108,000. The test deliberately evaluates $H$ using the true root. The correction with a single inverse gap is a poor pointwise approximation at a collision.

**Sign coefficient test.** Smooth the CDF by adding an independent normal of standard deviation $1/2$ in edge units. For $s=-1.25$ the table estimates the negative CDF coefficients divided by their shift normalizations. Write $k$ for that normal density. The sampled variables are $M k(s-X)/m_0$ and $\partial T_3\,k(s-X)/(36bg)$. Their common prediction is $(f_1*k)(s+5a/2)$. The unshifted prediction is 0.29496 in every row. Parentheses are ordinary Monte Carlo standard errors.

| $n\times p$ | Draws | Shifted prediction | Pair | Triangle |
|---|---:|---:|---:|---:|
| $16\times8$ | 131072 | 0.12005 | 0.12121 (0.00036) | 0.05298 (0.00020) |
| $32\times16$ | 65536 | 0.16251 | 0.16133 (0.00070) | 0.10085 (0.00047) |
| $64\times32$ | 32768 | 0.19850 | 0.19188 (0.00119) | 0.14559 (0.00093) |
| $128\times64$ | 8192 | 0.22647 | 0.21631 (0.00265) | 0.18331 (0.00229) |
| $64\times64$ | 8192 | 0.21467 | 0.20483 (0.00251) | 0.16809 (0.00211) |
| $32\times64$ | 8192 | 0.19850 | 0.19320 (0.00234) | 0.15048 (0.00188) |

A second estimate pairs $1/2-\Phi(2(s-X))$ directly with $S/(\alpha m_0)$ or $nh T_3/(6bg)$, where $\Phi$ is the standard normal CDF. Among 24 paired differences at $s=-1.25,0$, the largest absolute discrepancy in units of its estimated standard error was 2.50 after rounding. The limiting density convolution used Airy determinant cofactors and Gauss–Hermite quadrature. Increasing the two quadratures from 56 and 24 nodes to 84 and 40 changed predictions by less than $10^{-9}$. This tests smoothed projections, with substantial finite bias especially for the triangle. It supplies no direct simulation certificate for the unsmoothed supremum or the asymptotic rate. Whether the $n^{-3/2}$ power in (2) can be improved remains open here.
