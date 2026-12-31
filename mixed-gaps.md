# Why two normalizations of the same gap detect a disjoint pair

**Proof audit and candidate sharpness result · 31 December 2026**

[Spacing bound (2)](spacing-audit.md#1-statement) · [Joint shift](joint-shift.md) · [Exact tests](check_mixed_gaps.py) · [Finite experiment](mixed_gap_test.py)

The [earlier audit](spacing-audit.md#the-disjoint-pair) left a possible $n^{-7/3}$ error after removing two signed measures from the conditional spacing law. Does the square of the pair score actually contribute at that order? For the ordinary gaps alone the answer appears to be **no**. For the joint vector of gaps and scaled eigenvalue ratios the answer appears to be **yes**.

Here is the distinction. The gap $G$ and the scaled ratio excess $G b/\lambda_2$ approach the same random variable. Their difference divided by the edge width $h$ still records the location of the second root. A Lipschitz test can change its slope across a layer of width $h$ without having a large Lipschitz constant. The residual detects this change in slope. Calculations with a fixed smooth test can miss the entire term.

## 1. Statement

Take $p$ independent uniform unit columns in $\mathbb R^n$, with $g=p/n\to\gamma\in(0,\infty)$ and no sample centering. Write $C=U^\top U$, denote its largest $r=d+1$ roots by $Z=(\lambda_1,\ldots,\lambda_r)$, and fix $d\ge1$. Put
$$
b=(1+\sqrt g)^2,\quad h=b^{2/3}g^{-1/6}n^{-2/3},\quad
\mu=1+g,\quad P_b=b(b-\mu)=2b\sqrt g .
$$
For a fixed list of $s\ge1$ real powers $a=(a_1,\ldots,a_s)$, stack the blocks
$$
V^{(a_j)}_i(Z)=\frac{\lambda_i-\lambda_{i+1}}{h}
     \left(\frac b{\lambda_{i+1}}\right)^{a_j},\qquad 1\le i\le d .
$$
Thus $a=(0,1)$ records the raw gaps in edge units and the successive ratio excesses in units $h/b$. Write $a^\perp=a-\bar a\mathbf1$, $e_j=b+2(1-a_j)\sqrt g$, and $A$ for the block diagonal matrix with blocks $e_j I_d$. Lengths are Euclidean.

Let $P$ denote the exhaustive conditional average over independent signs on every entry. Put $B_j=u_ju_j^\top-I/n$, $q_{ij}=\operatorname{tr}(B_iB_j)$, $N=\binom p2$, $k^2=(n+2)/(2(n-1)N)$ with $k>0$. Use
$$
S=kn\sum_{i<j}q_{ij},\quad T=6\sum_{i<j<l}\operatorname{tr}(B_i B_j B_l),
\qquad R=(kn)^2\sum_{e,f:\ e\cap f=\varnothing}q_e q_f .
$$
The last sum uses unordered edges in **both** orders. Define the signed residual
$$
\mathcal D_n(\phi)=P\phi(V)-\mathbb E\phi(V)
 -(PS)\mathbb E[S\phi(V)]-\frac{PT}{\mathbb E T^2}\mathbb E[T\phi(V)] .
$$
Use $\|\cdot\|_{\rm Lip}$ for the absolute supremum over all 1-Lipschitz tests vanishing at zero. This removes the **exact signed pair and triangle**. Approximating either by a fitted dilation creates other errors. In particular this norm is a signed-measure norm, with no positivity assumption on the approximation.

Let $X_1>\ldots>X_r$ be the negatives of the first $r$ stochastic Airy eigenvalues for $\beta=1$. Write $u_i=X_i-X_{i+1}$, $t=X_r$, and let $f(u,t)$ denote their density in these coordinates. Define
$$
J_d=\int |u|\,|\partial_t f(u,t)|\,du\,dt
   =2\int_{(0,\infty)^d}|u|\sup_{t\in\mathbb R} f(u,t)\,du .
$$
Section 5 shows this is finite and strictly positive.

**Candidate conclusion.** Write $O_*$ for a bound allowing $n^\epsilon$ for every $\epsilon>0$. With $W$ standard normal,
$$
n^{7/3}\|\mathcal D_n\|_{\rm Lip}
\ \Longrightarrow\
4(1+\sqrt\gamma)^{2/3}\gamma^{-5/6}\,|a^\perp|\, J_d\,|W^2-1| .
\tag{1}
$$
Second moments converge as well. If the powers coincide, including a single power, we obtain the stronger bound
$$
\left\|\|\mathcal D_n\|_{\rm Lip}\right\|_{L^2}=O_*(n^{-5/2}).
\tag{2}
$$
The latter upper bound allows the common power to vary in a bounded interval. No sharpness is claimed for (2). The estimates use the earlier hand arguments for the harmonic tail and the Gaussian root change. They remain subject to review. The [finite tests](#8-finite-checks-and-failed-approximations) illustrate very slow convergence, including the wrong sign for one probe at moderate dimension.

## 2. Isolating the correct four-column statistic

Throughout one may smoothly clip denominator roots to a bounded positive range leaving $[b/2,2b]$ unchanged. The [fixed-rank moment and inverse moment bounds](edge-spacings.md#2-simultaneous-control-of-the-first-few-roots) and superpolynomial edge tails make restoration negligible to every order, also for the random signed measures by Jensen and Hölder. Work initially with smooth tests with gradient norm at most one. For each fixed size convolution and subtraction of the value at zero suffice to recover the Lipschitz supremum. All estimates below are uniform without a Hessian bound.

Keeping the disjoint pair in [the harmonic estimate](spacing-audit.md#sign-contraction-and-the-supremum) gives
$$
\left\|\left\|\mathcal D_n-\tfrac12(PR)\mathbb E[R\,\cdot\,(V)]\right\|_{\rm Lip}
\right\|_{L^2}=O_*(n^{-5/2}).
\tag{3}
$$
Here the second measure takes $\phi$ to $\tfrac12(PR)\mathbb E[R\phi(V)]$. To specify the dependencies, use [the fixed-degree estimates (18)](spacing-audit.md#fixed-harmonic-directions) **before** the earlier disjoint-pair bound. Degrees $2j$ with $j\ge5$ through any fixed cutoff cost $O(n^{-1})$ in the test pairing and $O(n^{-3/2})$ after signs. At $j=4$ the directions with a higher slot cost $O(n^{-3/2})$ in the pairing and $O(n^{-1})$ after signs. The four-cycle costs $O(n^{-1})$ and $O(n^{-3/2})$, respectively. Its cross Gram entry with $R$ is $O(n^{-1})$. Since $\mathbb E R^2=2+O(n^{-1})$ and $\|PR\|_2=O(n^{-1})$, using $1/2$ and dropping the mixing costs $O(n^{-3})$ by the same pairing bound. For the infinite tail the earlier Fourier argument gives $O_m(n^{-4}\log n+n^{2+3m-(4m+6)})$ in dimension $m=ds$. This checks the extra margin needed in (3).

**A different calculation for the overlap error.** Use $\mathcal L=-\Delta_{\rm sph}/(2n)$ and $\Gamma(F,G)=\langle\nabla F,\nabla G\rangle/(2n)$. Since $\mathcal L R=4R$, for $H_c=S^2-1-R$ one has exactly
$$
\mathbb E[R\phi(V)]=\tfrac12\mathbb E[S\Gamma(S,\phi(V))]
                    -\tfrac14\mathbb E[(\mathcal L H_c)\phi(V)] .
\tag{4}
$$
This avoids approximating $\Gamma(S,S)$ by its mean. The last expectation costs $O(n^{-2})$. Here is the accounting.

* Repeated edges after centering have total second norm $O(n^{-1})$ by conditional centering at either endpoint and the fourth cosine moments. Their fixed harmonic components pair at cost $O(n^{-1})$ per unit norm.
* For shared edges use
$$
q_{ij}q_{il}=\frac{2q_{jl}}{n(n+2)}
 +\frac4{n+4}\operatorname{tr}(B_i B_j B_l)+L_{i;jl}.
$$
The first two terms have total norm $O(n^{-1})$ after summing and multiplying by $(kn)^2$. The remaining term has degrees $(4,2,2)$, norm $O(n^{-2})$ per triple and $O(n^{-1/2})$ in the sum by orthogonality across label sets. Its cost per unit norm is $O(n^{-3/2})$ by (18). See [the projection in the central slot](edge-sign-affine.md#4-squaring-before-or-after-projection).
* The eigenvalues of $\mathcal L$ on all these components are bounded. The invariant dimension is bounded after label symmetrization. Thus the same estimates apply after acting by $\mathcal L$.

Merely using the second norm of $H_c$ would lose too much. Also, squaring $PS$ in place of forming $PR$ requires centering, as seen in Section 7.

## 3. The pair score as a signed derivative on the whole root vector

Let $X$ be the underlying real standard Gaussian matrix with $n$ rows and $p$ columns, $W_0=X^\top X/n$, with ordered positive roots $y$, padded by zeros as needed. Normalize the columns to obtain $C$ as before. Write $Y=y_{1:r}$ and $F$ for the Haar eigenbasis and all unused roots. In this section $D=\sum_{i\le r}\partial_{y_i}$, $\rho$ is the ordered positive-root density and $\nabla$ acts on the selected variables only. Use
$$
\mu_+=1+(p+1)/n,\qquad
H=\frac{kn}{2}\{\operatorname{tr}W_0^2-2\mu_+\operatorname{tr}W_0+p\mu_+\},
\qquad \mathcal V=\sum_{i\le\min(n,p)} y_i(y_i-\mu_+)\partial_{y_i}.
$$
The independent squared column lengths in $W_0$ have mean one and variance $2/n$. Hence $\mathbb E[H\mid U]=S$ **exactly**. For functions of the Gaussian roots,
$$
\mathbb E[H L(y)]= k\,\mathbb E[\mathcal V L(y)] .
\tag{5}
$$
This follows by Gaussian integration by parts with velocity $X(W_0-\mu_+I)$ as in [the pair calculation](spacing-audit.md#the-pair-score). The divergence of $XW_0$ is $(n+p+1)\operatorname{tr}W_0$. For the full velocity subtract $np\mu_+$ from this divergence. Its inner product with $X$ minus its divergence is therefore $2H/k$. The root velocities are twice those in $\mathcal V$, and almost sure simplicity of positive roots suffices for locally Lipschitz spectral tests of polynomial growth with polynomially bounded weak gradients. One may localize first. All moments of $H$ of fixed order are bounded by centered trace moments.

Use the smooth cutoff $\zeta$ of [joint shift §2](joint-shift.md#2-integrating-up-to-the-collision-boundary). It confines the selected roots to $|y_i-b|<\eta=n^{-2/3+\theta}$ and gaps through rank $r$ to distances above $u_0=n^{-1+K\theta}$, including the gap to the first unused root. Here $K$ is fixed large and $\theta>0$ arbitrarily small. The inputs needed below are
$$
\mathbb E(1-\zeta)=O_*(n^{-2/3}),\qquad
\|\nabla^j(\rho\zeta)\|_1=O_*(n^{2j/3})\quad(j=1,2).
$$
All norms integrate over the full positive spectrum. Set
$$
\Xi_n(L)=-h\int D(\rho\zeta)\,L(Y)\,dy .
$$
We claim, uniformly over Borel $|L|\le1$,
$$
\mathbb E[S L(Z)] = \frac{kP_b}{h}\,\Xi_n(L)+O_*(n^{-2/3}).
\tag{6}
$$
The signed measure on the right annihilates functions of the ordinary gaps exactly. This improves the $O_*(n^{-1/3})$ bound on the pair score for that class.

**Removing the random normalization.** First take smooth compact tests. Put $H^0=H(y^0)$ with all selected roots set to $b$. On the box $H-H^0=O_*(h)$. On a good tail $H^0=O_*(1)$ by concentration of Gaussian traces. Equivalently truncate at $n^\epsilon$ and use all fixed moments, including on bad tails. By the [first line of joint shift (1)](joint-shift.md#1-statements), one can replace $Z$ by $Y+d(F)$ when weighted by $H^0$, at cost $O_*(n^{-2/3})$. With $H$ in place of $H^0$ the replacement has the same cost by subtracting and adding the frozen weight.

Insert $\zeta$, losing $O_*(n^{-2/3})$ by Hölder. Taylor-expand the **density** $\rho\zeta H$ in the selected variables under translation by $d(F)$. This gives
$$
\mathbb E[S L(Z)]=\mathbb E[\zeta H L(Y)]
    +\mathbb E[\zeta H\bar d\,D L(Y)]+O_*(n^{-2/3}),
\tag{7}
$$
where $\bar d$ is the common Haar mean of the displacements at fixed roots. Indeed $d(F)=O_*(n^{-1})$ on the good set. The integrated second derivative costs $O_*(n^{4/3})$ by the cutoff bounds and the bounded selected derivatives of $H$. On exceptional frames or tails the shifts and the ratios of all cutoff density derivatives to $\rho$ on their supports are polynomially bounded in $n$ and the Gaussian norm. In the integral remainder translate back before using these bounds. This discards the exceptional sets at negligible cost, without bounding derivatives of $L$.

By [the tied Haar mean](joint-shift.md#5-what-survives-averaging-the-frame-and-tail), with $T^0=rb+\sum_{j>r}y_j$,
$$
\bar d=-b\left(\frac{T^0-p}{p}+\frac{2(b-T^0/p)}{p+2}\right)
              +\frac{2b^2\sqrt g}{p(1+\sqrt g)} .
$$
Thus $\bar d$ is independent of the selected coordinates as a function on the chamber. Crucially both $\bar d$ and $\mathcal V\bar d$ are $O_*(n^{-1})$ on the good tail. For the latter, the derivative with respect to each unused positive root equals $-b/(p+2)$ and
$$
\sum_{j>r}y_j(y_j-\mu_+)=O_*(1)
$$
by the two Gaussian trace bounds. Summing absolute values instead would lose a power of $n$.

**Moving derivatives off the test.** On a transitioning gap cutoff the velocity difference equals the gap times $y_i+y_{i+1}-\mu_+$. Hence $\mathcal V\zeta$ costs $O(1)$ there away from box transitions, and one selected derivative costs $O(1/u_0)$ on such a transition. This works at the final gap because $\mathcal V$ moves the tail root too. Box transitions have superpolynomially small probability. Consequently
$$
\int\rho|\mathcal V\zeta|=O_*(1),\qquad
\|\nabla(\rho\,\mathcal V\zeta)\|_1=O_*(n^{2/3}).
$$
For the second bound use the first inverse gap estimate of [joint shift (4)](joint-shift.md#2-integrating-up-to-the-collision-boundary) for the individual density scores and the $O_*(n^{4/3}u_0^2)$ probability of a gap transition. These estimates concern the chosen cutoffs individually, so no division by a small value of $\zeta$ is needed.

Apply (5) to $\zeta L$. The cutoff derivative contributes $O_*(k)$. Replacing $y_i(y_i-\mu_+)$ by $P_b$ on the selected roots costs $O_*(k)$ after one integration by parts, since the coefficient changes by $O_*(h)$ and has bounded derivative. The first term of (7) is now the main term in (6). For the second term apply (5) to $\zeta\bar d D L$. The two terms are
$$
k\,\mathbb E[(\bar d\,\mathcal V\zeta+\zeta\,\mathcal V\bar d)D L]
+k\,\mathbb E\left[\zeta\bar d\sum_{i\le r} y_i(y_i-\mu_+)\partial_i D L\right].
$$
Transfer one and two derivatives respectively onto the weights. The bounds are $O_*(k n^{-1}n^{2/3})$ and $O_*(k n^{-1}n^{4/3})$. All selected integrations have compact support inside the chamber. This proves (6) by regularity of finite signed measures. The same proof allows tests bounded on the edge box by $O_*(1)$ with polynomial growth in $n$ and the roots elsewhere, using a larger box for the normalized inputs. In particular it applies to the gradient test below.

## 4. A tangent direction cancels even with a rough gradient

Write $\Phi(y)=\nabla\phi(V(y))\cdot A V(y)$. The pointwise root derivative is
$$
\tfrac12\Gamma(S,\lambda_i)=k\{\lambda_i(\lambda_i-\mu)-\lambda_i a_i'\},
\quad
a_i'=\omega_i^\top\operatorname{diag}((C^2)_{jj}-\mu)\omega_i ,
$$
for a unit eigenvector $\omega_i$ of $C$. This follows from the [sphere calculation](spacing-audit.md#4-checking-both-infinitesimal-dilations). The subtraction in (4) requires one further signed weight. For $|L|\le1$,
$$
|\mathbb E[S(a_i'-a_l') L(Z)]|=O_*(n^{-4/3}).
\tag{8}
$$
Indeed replace $S$ by $H$ by conditioning on the directions. Use [the frozen compression in joint shift §7](joint-shift.md#7-a-second-check-on-the-signed-diagonal-estimate), with $z_i(F)$ of size $O_*(n^{-1})$ and $\mathbb E|a_i'-z_i|=O_*(n^{-4/3})$. Truncate $H$ as above to bound this replacement. Then freeze $H$ at $H^0$ at cost $O_*(h/n)$ and transfer $L(Z)$ to $L(Y)$ by the coarser joint bound $O_*(n^{-1/3})$, multiplied by $O_*(1/n)$. At fixed roots the mean of $z_i-z_l$ over the frame is zero, while $H^0$ is fixed. This proves (8).

Differencing the polynomial velocity and differentiating the denominator power give $e_j$ up to $O_*(h)$ in fixed moments. In the error involving $a_i'$, replacing the outside eigenvalue by $b$ costs $O_*(h/n)$ before dividing by $h$. For the remaining difference use (8) on each gradient component times its bounded denominator power. The derivative of that power uses only the individual size $O_*(1/n)$ of the compression in fixed moments. Equations (4) and (6) give, uniformly in the smooth Lipschitz class,
$$
\mathbb E[R\phi(V)]
=k\,\mathbb E[S\Phi(Z)]+O_*(n^{-5/3})
=\frac{k^2 P_b}{h}\Xi_n(\Phi)+O_*(n^{-5/3}).
\tag{9}
$$

The component of $A$ along a common dilation makes a smaller contribution. Set $\mathcal B=\sum_{i\le r}(y_i-b)\partial_i$. On the box,
$$
\mathcal B V=V+O_*(h),\qquad DV=O_*(1),\qquad [D,\mathcal B]=D .
$$
Since $\|\Xi_n\|_{\rm TV}=O_*(1)$, replace $\nabla\phi(V)\cdot V$ by $\mathcal B(\phi(V))$ inside $\Xi_n$ at cost $O_*(h)$. Then
$$
\Xi_n(\mathcal B(\phi(V)))=h\int\rho\zeta\,(\mathcal B+1)D(\phi(V))\,dy=O_*(h).
$$
Integrate $\mathcal B$ onto $\rho\zeta$ using its $O_*(h)$ coefficients and bounded divergence. No bound on a second derivative of $\phi$ occurs. In particular (9) is $O_*(n^{-5/3})$ for a common power. This already gives (2) by (3). For differing powers one can replace $A$ in (9) by its centered blocks $e_j-\bar e=-2\sqrt g\,a_j^\perp$.

## 5. Convergence of the signed profile

We need more than convergence of the top Gaussian roots. Use **singular values** for the density argument. Write
$$
z_i=\frac{2\sqrt b}{h}(\sqrt{y_i}-\sqrt b),\qquad
y_i=b+h z_i+\frac{h^2 z_i^2}{4b},\quad
u_i=z_i-z_{i+1},\quad t=z_r .
$$
Let $f_n$ be the density of these $r$ scaled singular values, also written in $(u,t)$ coordinates since the Jacobian has absolute value one. Then $z$ converges in law to $X_{1:r}$ of Section 1 by [Ramírez, Rider and Virág, Theorem 1.4](https://arxiv.org/pdf/math/0607331#page=5) and the edge scaling. Here and below $X_{1:r}$ denotes the Airy vector, separate from the Gaussian data matrix in Section 3.

**Support check.** We give details to ensure there is no moving endpoint of the limiting conditional location given the gaps. The support includes every strictly ordered vector. In the [stochastic Airy variational formulation](https://arxiv.org/pdf/math/0607331#page=7), the Dirichlet operator on the half-line has potential $x+2B'$ with standard Brownian motion $B$. Consider a bounded compactly supported deterministic perturbation $v$ and its primitive $A(x)=\tfrac12\int_0^x v(s)\,ds$. For every $\delta>0$ the event
$$
\sup_{j\le x\le j+1}|(B-A)(x)-(B-A)(j)|<\delta\sqrt{1+j}
\qquad\text{for all integers }j\ge0
$$
has positive probability. The requirements are independent by increments. Finitely many prescribed continuous paths each have positive tube probability by Brownian support (or partition the interval and use Gaussian endpoints and Brownian bridges). The remaining failure probabilities are summable by reflection. On that event the quadratic form difference from the operator with potential $x+v$ is at most
$$
C\delta\int_0^\infty \left(|w'|^2+(1+x)|w|^2\right)\,dx .
$$
On each unit interval integrate by parts after subtracting the left endpoint of the path difference. Bound the right endpoint value of $|w|^2$ by the interval integral of $|w|^2+2|ww'|$ and use Young's inequality. First use compactly supported tests and then the energy closure. For fixed $v$ the right side is bounded by $C\delta$ times the deterministic form shifted by $(1+\|v\|_\infty)\|w\|_2^2$. Min-max gives arbitrary accuracy for finitely many eigenvalues as $\delta\downarrow0$.

To prescribe increasing values $l_1<\cdots<l_r$, take disjoint intervals of common length $b_0$ with positive separations inside $(0,M)$, where $M>l_r$. On interval $i$ set the total potential to $l_i-\pi^2/b_0^2$. Choose $b_0$ small enough that every second Dirichlet level exceeds $l_r$. On the rest of $[0,M]$ use a constant barrier tending to infinity, and leave $x$ unchanged beyond $M$. For each finite barrier this is an allowed $v$. The first $r$ levels converge to the prescribed levels. The interval sine functions give the upper bounds. For the reverse bounds take the first $k\le r$ orthonormal eigenfunctions along an increasing barrier sequence. Bounded energy gives compactness in $L^2$ by local compactness and the linear tail. The limits vanish on the barriers, retain orthonormality and have Dirichlet traces at the interval ends. Lower semicontinuity on their span and min-max on the separated intervals and half-line give the lower bound. The tail has spectrum above $l_r$. This proves the support assertion after negating the levels.

**Density and directional derivatives.** With $l=\min(n,p)$ the full ordered singular value density in variables $v_i=\sqrt{y_i}$ is proportional on its chamber to
$$
e^{-n\sum v_i^2/2}\prod_i v_i^{|n-p|}
\prod_{i<j}(v_i-v_j)(v_i+v_j).
$$
All the linear factors are positive and all powers are nonnegative, including at the square shape. It is log-concave. By [Prékopa's theorem](https://arxiv.org/pdf/1404.5886#page=13), so is its top marginal, hence $f_n$. For $l>r$ it is smooth on the open finite chamber and continuous to zero on the walls. Indeed integrate out the remaining variables over their ordered interval ending at $v_r$ and rescale it to a fixed interval. The chamber includes the lower constraint $z_r>-2b/h$.

Here are the compactness details. On each compact subset of $z_1>\cdots>z_r$ the $f_n$ are eventually bounded below by a positive constant. Cover the compact by finitely many small simplices with vertices in the open chamber, leaving room to perturb each vertex. By full support and weak convergence, each vertex neighborhood contains a point where $f_n$ exceeds a fixed positive number. Apply log-concavity to their convex hulls. A fixed ball of such a lower bound gives a global upper bound by integrating the midpoint inequality between the ball and any point. Applying the same argument far out and using tightness gives uniformly small upper bounds outside a fixed radius. Extrapolating the concavity inequality along rays from a fixed interior point now gives $f_n(z)\le C e^{-c|z|}$ with common constants.

On smaller compacts the concave logarithms are equi-Lipschitz by line secants. Every subsequential local uniform limit of the densities gives the same law by the exponential bound and weak convergence, since the chamber walls have Lebesgue measure zero. Thus $f_n$ converges locally uniformly there to a positive log-concave $f$. At differentiability points of $\log f$, difference quotients on the two sides squeeze each first derivative of $\log f_n$. This gives almost everywhere derivative convergence.

On each line at fixed $u>0$ the profiles in $t$ are unimodal and vanish at both ends. Their derivative masses are twice their maxima. The maxima converge by the local convergence and exponential bound. The limit is locally Lipschitz on each such line, so the same mass identity holds there. $\log f$ is differentiable at almost every point on almost every such line by Fubini. Thus for almost every $u$ we have $\partial_t f_n\to\partial_t f$ in $L^1(dt)$ by almost everywhere convergence and convergence of absolute integrals. The exponential bound on the maxima is integrable over $u$, even after weighting by $|u|$. This proves the formula for $J_d$. Also every Cartesian first derivative has uniformly exponentially small integrated tails, allowing any fixed polynomial weight. Indeed on a coordinate line the variation on a unit interval is at most twice its supremum there. Sum unit intervals and integrate the remaining coordinates with the same exponential majorant.

The [comparison at a collision](edge-walls.md#4-a-quadratic-loss-for-the-signed-cutoff) gives an alternative argument for this part of (10). It uses the symmetric quotient by the selected Vandermonde and moves one unused root. It also distinguishes the earlier finite quotient and unitary gap results from the signed calculation. We retain the coarser bound below as an independent route.

**Transferring the cutoff.** In $\Xi_n$ replace $\zeta$ by a smooth box function $\chi(Y)$ equal to one on $[3b/4,5b/4]^r$ and supported in $[b/2,2b]^r$. This changes the signed measure pushed to $z$ by $O_*(n^{-1/3})$ in variation, also with any fixed polynomial weight in $z$. To verify it, on the good spectrum use the individual score bound $O_*(h^{-1}+\Delta^{-1})$ for $\Delta=\min_{i\le r}(y_i-y_{i+1})$. On $\Delta<2u_0$ use [the truncated inverse bound](joint-shift.md#2-integrating-up-to-the-collision-boundary) $\mathbb E[\Delta^{-1}\mathbf1_{\Delta<2u_0}]=O_*(n^{4/3}u_0)$. A cutoff derivative costs at most $C/u_0$ on this set in addition to the box derivatives. Multiply by $h$. Outside the good set, scores on the larger box are at most $C n(1+\Delta^{-1})$. Use Hölder with a fixed inverse moment of order strictly between one and two from the same gap estimate. The uncut first derivative has no wall measure since the Vandermonde vanishes at a collision.

In $z$ coordinates the resulting signed density is
$$
-\sum_{i\le r}\partial_{z_i}\left[
 \frac{\chi(Y) f_n(z)}{1+h z_i/(2b)}\right].
$$
The multipliers are uniformly bounded on the support, with derivatives $O(h)$, and tend to one on compacts. The derivative tail bounds justify replacing them by one in weighted first norm. Since $\sum_i\partial_{z_i}=\partial_t$, we have proved
$$
(z_\#\Xi_n)(du\,dt)=(-\partial_t f(u,t)+o_{L^1(1+|u|)}(1))\,du\,dt .
\tag{10}
$$
This notation uses $(u,t)$ for the image coordinates. The convergence also holds with fixed polynomial weights by the tail bounds. No convergence rate for the Airy density is required.

## 6. Maximizing over Lipschitz tests

Assume $a^\perp\ne0$. At the point $z$ of Section 5, $V^{(a_j)}(Y)\to u$ in every block. On the cutoff box $|V(Y)|\le C|u|$. By (10), the centered part of $\Xi_n(\Phi)$ has absolute value at most
$$
2\sqrt g\,|a^\perp|\,J_d+o(1).
$$
We now construct tests attaining this upper bound. This is necessary because convergence of the inputs to identical blocks does not give convergence of the gradients of the tests.

For $u\ne0$ define the unit vector
$$
N(u)=-\frac{a^\perp}{|a^\perp|}\otimes\frac{u}{|u|}.
$$
For a block vector $v$ use $\bar v$ for its mean block and $\Pi v$ for orthogonal projection off the identical-block subspace. At $v=V(Y)$,
$$
\frac{(\Pi v)_{ji}}h\ \longrightarrow\
-\frac{a_j^\perp}{b_\infty}\,u_i(t+c_i),\qquad
c_i=\sum_{l=i+1}^d u_l,\qquad b_\infty=(1+\sqrt\gamma)^2 .
$$
Indeed the quadratic term from converting singular values back to eigenvalues is common to all powers, and cancels. In particular
$$
\langle N(\bar v),\Pi v/h\rangle\longrightarrow
q(u,t)=\frac{|a^\perp||u|}{b_\infty}
    \left(t+\frac{\sum_i u_i^2 c_i}{|u|^2}\right).
$$
For every fixed $u>0$ this is an increasing affine bijection of $t$. Approximate $\operatorname{sign}(-\partial_t f)$ in $L^1(|u|\,|\partial_t f|\,du\,dt)$ by $\sigma(u,q(u,t))$, where $\sigma$ is smooth, compactly supported inside $(0,\infty)^d\times\mathbb R$, and $|\sigma|\le1$. This follows from density of smooth functions for the finite image measure, with compact truncation inside the open domain.

Set $F_0(u,q)=\int_0^q\sigma(u,v)\,dv$. Choose $0\le\theta_M\le1$ equal to one on the radius-$M$ ball, zero beyond $2M$, with gradient bounded by $C/M$. Use
$$
\phi_n(v)=h\,F_0\big(\bar v,\langle N(\bar v),\Pi v/h\rangle\big)\,
               \theta_M(\Pi v/h),
$$
extending by zero off the compact support in the mean variable. The normal component of the gradient is $\sigma N\theta_M$ up to $O_\sigma(1/M)$ from differentiating the cutoff. The mean component is $O_{\sigma,M}(h)$ since the normal argument is restricted to a bounded ball. This last global Lipschitz check would fail for a variable normal direction without controlling large transverse arguments. Divide by $1+C_\sigma/M+C_{\sigma,M}h$.

The limiting centered velocity is $2\sqrt\gamma\,|a^\perp|\,|u|N(u)$. Apply (10), send $n$ to infinity, then $M$ to infinity, then take the sign approximation error to zero. This proves equality in the limiting supremum. Together with (9),
$$
\frac h{k^2 P_b}\sup_{\phi}|\mathbb E[R\phi(V)]|
\longrightarrow 2\sqrt\gamma\,|a^\perp|\,J_d .
\tag{11}
$$
For a fixed smooth test with bounded continuous gradient the leading integral would vanish because its limiting gradient depends only on $u$ and $\int\partial_t f(u,t)\,dt=0$.

## 7. Returning to the conditional orbit

Put $\xi=2/(n+2)$. The [projected square identity](edge-sign-affine.md#4-squaring-before-or-after-projection) gives
$$
PR=(PS)^2-\xi+O_{L^2}(n^{-3/2}).
$$
In fact the projected edge kernels divided by $\sqrt\xi$ are standardized inner products in dimension $n-1$. In their normalized sum squared, repeated edges contribute one plus an error of second norm $O(n^{-1/2})$. Overlapping pairs cost the same after splitting off their conditional mean, a single edge divided by $\sqrt{n-1}$. On disjoint labels the projections factor exactly. Multiply by $\xi$ to recover the display. Thus $nPR/2\Rightarrow W^2-1$ with convergence of second moments by the [row central limit theorem](orbit-cdf.md#signs) and bounded higher moments.

By (3) the signed norm equals $|PR|/2$ times the deterministic supremum in (11) up to $O_{L^2,*}(n^{-5/2})$. Finally $nk\to1/\gamma$ and $n^{2/3}h\to b_\infty^{2/3}\gamma^{-1/6}$. This gives (1). In particular the limiting root mean square constant is $\sqrt2$ times the coefficient of $|W^2-1|$. This is a statement about the exhaustive conditional sign law relative to the **exact fresh** spacing law after the two signed subtractions. The Airy density enters one coefficient only.

## 8. Finite checks and failed approximations

Run `python -B check_mixed_gaps.py` for the [rational checks](check_mixed_gaps.py). With four columns, integrate a cosine monomial by removing one vertex and pairing its incident slots, retaining every multiplicity. For dimensions 2, 3, 5 and 11, all 406 even-incidence monomials through degree eight per dimension gave $\mathbb E[R L]=\mathbb E[\Gamma(R,L)]/4$, with 253 nonzero comparisons each. This also recovered the exact disjoint-pair variance. In a separate check at $n=4,p=3$, the changes of variables $u=y_1-y_2,v=y_2-y_3,t=y_3$ give density proportional to $uv(u+v)e^{-2u-4v-6t}$. Factorial moments verified 256 instances of (5). Omitting the velocity of the unused root failed on all 63 tests with a nonconstant top monomial differentiated along the common shift and multiplied by $y_3$.

**A smooth probe depending on the dimension.** Take one gap and powers $(0,1)$, $G=(\lambda_1-\lambda_2)/h$, $F_1(x)=\sqrt{1+x^2}-1$ and
$$
\phi_n(v)=h F_1((v_1-v_2)/(\sqrt2 h)),\qquad
s_n=k^2P_b\sqrt{2g}/h .
$$
This is 1-Lipschitz. By (9)–(10), $\mathbb E[R\phi_n(V)]/s_n$ tends to
$$
\int \frac{u^2}{\sqrt2 b_\infty}
 F_1''\left(\frac{ut}{\sqrt2 b_\infty}\right) f(u,t)\,du\,dt>0 .
$$
Indeed the normal derivative gives $u F_1'$ and one integration by parts in $t$ gives the display. For the plain gap $\mathbb E[RG]/s_n\to0$. The profile column below estimates the displayed integral with the paired Gaussian roots and finite $b$. It is a proxy for the limit, without any finite-size accuracy guarantee.

**Two estimators.** The [experiment](mixed_gap_test.py) uses $\Gamma(R,\phi)/4$ to estimate $\mathbb E[R\phi]$. Let $D_{ij}$ sum $q_e$ over edges missing both $i$ and $j$. For any selected root $\lambda$ and its Gram eigenvector $\omega$,
$$
\frac{\Gamma(R,\lambda)}4=k^2 n\lambda
\sum_{i<j} D_{ij} C_{ij}
\big(2\omega_i\omega_j-C_{ij}(\omega_i^2+\omega_j^2)\big).
$$
Differentiate each cosine tangentially in both slots and use both orders of disjoint edges. For the controlled version add the mean-zero variable
$$
-k S B + k^2\sum_{i=1}^2 M_i\partial_{\lambda_i}B,\qquad
M_i=\lambda_i^2-\lambda_i\sum_j(C^2)_{jj}\omega_{ij}^2.
$$
This identity follows exactly from $\mathcal L S=2S$. Use $B=\sqrt{2g}\,G F_1'((V^{(0)}-V^{(1)})/(\sqrt2 h))$ for the mixed probe and $B=(b+2\sqrt g)G$ for the plain gap. The derivatives are justified by clipping and then removing the clipping using inverse moments. For the finite experiments the second root even has a deterministic lower bound given by the second root of any fixed two-column minor. This suffices for the first moments here by its beta tails, or use several independent minors. On 120 random matrices at three shapes, direct finite differences along the two column flows checked 480 derivatives with maximum scaled error below $1.4\cdot10^{-8}$.

Run with NumPy and SciPy using

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B mixed_gap_test.py
```

Entries are sample means with one Monte Carlo standard error in parentheses. Both mixed estimates and the controlled plain gap are divided by $s_n$. The script also prints the raw-product discrepancy and the empirical second moment of $R$.

| $n$ | $p$ | draws | Mixed | Controlled mixed | Profile | Controlled plain gap |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 12 | 40000 | −0.659 (0.004) | −0.659 (0.008) | 0.158 (0.001) | −0.982 (0.020) |
| 32 | 32 | 40000 | −0.579 (0.004) | −0.569 (0.009) | 0.161 (0.001) | −2.331 (0.024) |
| 64 | 64 | 30000 | −0.338 (0.005) | −0.340 (0.010) | 0.162 (0.001) | −2.763 (0.029) |
| 128 | 128 | 15000 | −0.107 (0.014) | −0.119 (0.012) | 0.164 (0.001) | −2.612 (0.040) |
| 256 | 256 | 5000 | −0.072 (0.039) | 0.067 (0.016) | 0.165 (0.002) | −2.174 (0.073) |
| 512 | 512 | 3000 | 0.204 (0.073) | 0.082 (0.017) | 0.167 (0.002) | −1.370 (0.089) |
| 768 | 768 | 1200 | −0.017 (0.147) | 0.138 (0.025) | 0.168 (0.003) | −1.112 (0.143) |
| 128 | 64 | 20000 | −0.286 (0.009) | −0.284 (0.012) | 0.136 (0.001) | −3.409 (0.042) |
| 64 | 128 | 15000 | −0.145 (0.008) | −0.176 (0.012) | 0.186 (0.001) | −2.215 (0.035) |

The two estimates at size 256 disagreed enough to warrant a repeat. The following independent run gave $0.009$ (0.022) and $0.035$ (0.009), with paired difference $-0.026$ (0.031). The substantial disagreement did not repeat. The first run remains in the table.

```python
from mixed_gap_test import np, sample
rng = np.random.default_rng([46735, 256, 256])
x = np.array([sample(256, 256, rng) for _ in range(16000)])
for y in (x[:,0], x[:,5], x[:,0]-x[:,5], x[:,1], x[:,6]):
    print(y.mean(),y.std(ddof=1)/np.sqrt(len(y)))
```

Even the sign of the mixed probe is unreliable as an asymptotic prediction at moderate sizes. The plain gap is still far from zero in these units at 768. These calculations are for individual deterministic coefficients. They do not measure the Lipschitz supremum or certify convergence.

## 9. Prior work and remaining checks

* [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) and [FlipPA.jl](https://github.com/dahong67/FlipPA.jl) motivate the sign reference. [Hu, Wang, Zhang and Zhou, Remark 2.7](https://arxiv.org/pdf/2301.11718#page=6) discuss joint extreme eigenvalues in a sampling-without-replacement comparison. Here the object is the random signed remainder for exhaustive entry signs.
* [Baslingker, Krishnapur and Madiman, Corollaries 5–6](https://arxiv.org/pdf/2412.15116#page=11) already establish log-concavity of joint stochastic Airy levels and discuss the gaps and strong density convergence from Hermite ensembles. [Cule and Samworth, Proposition 2](https://arxiv.org/pdf/0908.4400#page=4) is a general convergence result for log-concave densities. Section 5 uses the finite **singular values** at the real Wishart edge, including the square case, and needs convergence of the signed directional derivative against dimension-dependent tests. Density convergence alone would not justify that step.
* [Perret and Schehr](https://arxiv.org/abs/1312.2966) analyze the first gap for the unitary ensemble. The coefficient $J_d$ here depends on the conditional location profile at fixed gaps in the real ensemble. It cannot be read off from the gap density alone.

No priority claim. In addition to the earlier harmonic and joint shift inputs, the most sensitive checks are the weighted change of variables in (7), the signed compression with an extra copy of $S$, the common derivative near the chamber walls and the global Lipschitz bound in Section 6. The actual first surviving order for a single normalization remains open.
