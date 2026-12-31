# Signed derivatives at collisions of the leading Wishart roots

**Literature comparison and candidate hand argument · 31 December 2026**

[Mixed gaps (10)](mixed-gaps.md#5-convergence-of-the-signed-profile) · [Gaussian cutoff (4)–(5)](joint-shift.md#2-integrating-up-to-the-collision-boundary) · [Exact checks](check_walls.py)

How much of a **signed derivative** is discarded by cutting out very small gaps? The question matters because a first derivative in the normal direction can remove one power of a small gap. The calculation below predicts a smaller error for the particular common translation used in the spacing argument.

* Write $\delta$ for the width removed, in soft-edge units. For a fixed number of leading real Wishart roots the proposed total variation loss in that signed measure is **asymptotic to a positive constant times $\delta^2$**. This includes the gap to the first unused root. The [previous estimate](mixed-gaps.md#5-convergence-of-the-signed-profile) allowed a loss of order $\delta$ up to subpolynomial factors.
* The key is to move **one extra root** while differentiating, then integrate it out. At an internal collision a rescaled signed measure concentrates on a wall. At the final collision its projection has an ordinary density. This difference rules out one tempting claim of convergence in total variation.
* The finite log-concavity after dividing out repulsion already appears in a [prior manuscript](https://github.com/ipitchford/sine-beta-log-concavity/blob/v0.1.0-candidate/manuscript.tex#L159-L166). [Liu](https://arxiv.org/pdf/2611.13666#page=6) gives a sharper explicit small-gap coefficient in the unitary case. [Section 6](#6-what-is-already-in-the-literature) separates the overlaps from the signed calculation.

This is about the **fresh Gaussian reference** inside a proof. It supplies neither an asymptotic for the error of normalizing the columns nor a total variation approximation to a conditional sign orbit. The finite checks do not certify the limiting argument.

## 1. Removing the ordering among the retained roots

Let $y_i$ be the decreasing positive eigenvalues of $X^\top X/n$ for a real standard Gaussian $n\times p$ matrix $X$. Set $g=p/n\to\gamma\in(0,\infty)$ and
$$
 b=(1+\sqrt g)^2,\quad h=b^{2/3}g^{-1/6}n^{-2/3},\quad
 z_i=2\sqrt b\,(\sqrt{y_i}-\sqrt b)/h,\quad
 x_i=(y_i-b)/h=z_i+h z_i^2/(4b).
$$
For fixed $k$ write $f_{n,k}$ for the density of the first $k$ **$z$ coordinates**. Let $f_k$ denote the density of the first $k$ descending Airy points, the negatives of the stochastic Airy eigenvalues. The real case has $\beta=1$.

For comparison the argument of Sections 1–3 also works for the [Laguerre law (1.9)](https://arxiv.org/pdf/math/0607331#page=5) with dimension $\min(n,p)$, parameter $\max(n,p)$, divided by $n$, at fixed $\beta>0$ whenever $\alpha=\beta(|n-p|+1)-1\ge0$ eventually. It works for the Hermite law with weight $\exp(-\beta\sum v_i^2/4)$ in coordinates $z_i=n^{1/6}(v_i-2\sqrt n)$. The needed inputs are joint weak convergence by [Ramírez, Rider and Virág, Theorems 1.1 and 1.4](https://arxiv.org/pdf/math/0607331#page=3) and full support on the strict chamber. For the latter use the [Brownian tube and separated wells argument](mixed-gaps.md#5-convergence-of-the-signed-profile), replacing the primitive of the perturbation by $\sqrt\beta\int_0^x v(s)\,ds/2$ for noise $2B'/\sqrt\beta$. The argument below does not require differentiability of a limiting kernel.

Write $\mathcal C_k=\{z_1>\cdots>z_k\}$ and $V_k(z)=\prod_{a<c\le k}(z_a-z_c)$. Then
$$
 f_{n,k}(z)=\mathbf1_{\mathcal C_k} V_k(z)^\beta Q_{n,k}(z),
 \qquad f_k(z)=\mathbf1_{\mathcal C_k} V_k(z)^\beta Q_k(z).
 \tag{1}
$$
Powers here and below are taken on the ordered side. There are **symmetric log-concave versions of the quotients on the entire space**, with $Q_k$ positive everywhere. For constants $c,C>0$ depending on the sequence and $k$, and all sufficiently large $n$,
$$
 Q_{n,k}(z)\le C e^{-c|z|},\qquad
 \sup_{z\in\mathbb R^k} e^{c|z|/2}|Q_{n,k}(z)-Q_k(z)|\longrightarrow0 .
 \tag{2}
$$
In particular this is convergence at ties, where division of limiting densities alone would be undefined. The normalizer in (1) is for an ordered vector. There is no $k!$ in (2).

**Finite factorization.** In singular values $v_i=\sqrt{y_i}$ the full Laguerre density on the positive descending chamber is proportional to
$$
 \exp(-\beta n\textstyle\sum_i v_i^2/2)
 \prod_i v_i^\alpha\prod_{a<c}(v_a-v_c)^\beta(v_a+v_c)^\beta .
$$
Remove just the differences between the first $k$ variables. Drop their mutual ordering, while requiring **each** to exceed the largest remaining variable. The domain is still convex. Every remaining linear factor is positive on it. The resulting function is log-concave, symmetric in the first $k$ slots and has the required marginal on the original chamber after multiplication back. Apply [Prékopa's theorem](https://arxiv.org/pdf/1404.5886#page=13), absorbing affine scale constants into $Q_{n,k}$. The Hermite calculation omits the one-body powers, sum factors and positivity restriction. The ability to drop this ordering is special. For a selection that skips ranks, intervening particles can be trapped between two retained coordinates.

**Compactness across collisions.** By full support and weak convergence, any small ball strictly inside the chamber has asymptotically positive mass. It contains a point where $Q_{n,k}$ is bounded below uniformly, using an upper bound on $V_k^\beta$ there. Reflect by permutations. For each fixed compact set choose finitely many balls away from all walls whose centers surround that set with a margin, retained under any choice of one point per ball. For example perturb the vertices of a sufficiently large cube off the walls. Log-concavity now bounds the quotients below on the entire compact.

For the upper bound fix a closed ball strictly inside $\mathcal C_k$. For any $z$ sort it decreasingly, then take its midpoints with this ball. The Vandermonde there is bounded below by a positive constant even if $z$ has tied coordinates. Integrating (1) over that translated half-size ball bounds $Q_{n,k}(z)^{1/2}$ uniformly. By tightness the bound becomes uniformly small at infinity. Concavity of $\log Q_{n,k}$ along rays from zero gives the exponential envelope, since $Q_{n,k}(0)$ is bounded below.

On compacts the logarithms are now eventually equi-Lipschitz by secants on larger compacts. Every locally convergent subsequence has the same limit by (1), weak convergence and the envelope, first in the strict chamber, then everywhere by continuity and symmetry. This proves (2). The explicit support and midpoint steps avoid assuming continuity at a wall when invoking a density convergence theorem.

## 2. First derivatives and the role of the boundary

In each fixed direction $e$ of unit length,
$$
 \int e^{c'|z|}\big|\partial_e f_{n,k}-\partial_e f_k\big|\,dz\longrightarrow0
 \tag{3}
$$
for some $c'>0$, using zero extensions. The same holds for the quotients. For all sufficiently large $n$ there is at least one unused singular value, so the finite quotient goes continuously to zero at the hard endpoint of any retained variable. Indeed the remaining ordered positive variables then lie in a shrinking interval, with nonnegative exponents. At order walls the density vanishes by (1). All derivatives here are weak first derivatives, with no singular part.

Here is a general explanation from convex geometry. Local uniform convergence of the quotients and (1) imply epi-convergence of the negative logarithms for the densities and quotients. At zeros use continuity and locally uniform convergence to zero, with $-\log0=+\infty$. [Rotem, (3.2) and Remark 3.3](https://arxiv.org/pdf/2006.16933#page=11) identify the boundary term and the $W^{1,1}$ condition. In [Falah and Rotem, Theorem 1.9](https://arxiv.org/pdf/2502.16929#page=7) use the test $\xi(w)=|\langle w,e\rangle|$ on the moment measure, the image of the density times Lebesgue measure by its negative log-gradient. This test has the required uniform linear recession limit. The spherical boundary terms vanish for the continuous zero extensions. Thus the integrals of the absolute directional derivatives converge. At almost every interior point, convergence of logarithmic derivatives follows by bounding them between forward and backward secants. Together these give unweighted $L^1$ convergence of the signed derivatives. To see the last implication use dominated convergence for the minimum of the two absolute values where the signs agree, dominated by the limiting absolute value.

An elementary second argument also handles the weights. On almost every line parallel to $e$ each density is continuous, unimodal, locally Lipschitz inside its support and zero at either end. Its derivative has integral of the absolute value twice the maximum by exhaustion of the interior interval. The maxima converge by (2). The same holds for the quotients. Apply the preceding minimum argument on each line. On every unit interval the absolute integral of the derivative is bounded by twice the supremum there, with an exponential envelope by (2) absorbing fixed polynomial factors. Summing intervals and integrating over perpendicular coordinates permits the exponential weight in (3) for $c'$ small.

Continuity is important. For $g_j(t)=\exp(-j(|t|-1)_+)$, the functions converge in $L^1$ to the interval indicator but the derivative masses remain two. The limit has endpoint atoms in its weak derivative. This is the obstruction illustrated in [Falah and Rotem, Exercise 1.6](https://arxiv.org/pdf/2502.16929#page=6). In particular the unweighted part of (3) is a consequence of known continuity results once the density at the walls has been dealt with.

## 3. The law at one closing gap

Fix $1\le i<k$. For $a\in\mathcal C_{k-1}$ insert a second copy of $a_i$ immediately after $a_i$ to get $I_i a$. Let $I_i(a,v)$ do the same with $a_i-v$ as the inserted coordinate. Set
$$
 V_{k,i}(z)=\prod_{\substack{j<l\le k\\(j,l)\ne(i,i+1)}}(z_j-z_l),\qquad
 B_{k,i}(a)=V_{k,i}(I_i a)^\beta Q_k(I_i a),\qquad
 T_j=\sum_{l=1}^j\partial_l .
$$
Use zero off the ordered chamber for $B_{k,i}$. These positive integrable profiles have
$$
 M_{k,i}=\int B_{k,i}(a)\,da\in(0,\infty),\qquad
 L_{k,i}=\int |T_{k-1} B_{k,i}(a)|\,da\in(0,\infty).
$$
Indeed common translation fixes every gap. Integrating the absolute derivative in the lowest retained coordinate at fixed gaps gives twice the supremum along that line. The exponential envelope and positivity give finiteness and strict positivity.

Take **any** sequence $\delta\downarrow0$ as $n\to\infty$. Write $d_i=z_i-z_{i+1}$. On $0<s<A$ for fixed $A$, put $z=I_i(a,\delta s)$ and use zero when this is not ordered. Then
$$
\begin{aligned}
 \delta^{-\beta} f_{n,k}(z)&\longrightarrow s^\beta B_{k,i}(a),\\
 -\delta^{-\beta} T_k f_{n,k}(z)&\longrightarrow
              -s^\beta T_{k-1} B_{k,i}(a).
\end{aligned}
\tag{4}
$$
Both convergences are in $L^1(da\,ds)$ with any fixed polynomial weight in $a$. The second is a **tangential** assertion. Use ordinary derivatives along the common translation line where they exist and zero at exceptional points of that line. It does not evaluate arbitrary derivatives at a tie.

To prove the first line cancel $d_i^\beta$ and use (2). For the second, hold $s$ and all adjacent gaps of $a$ fixed, and vary $a_{k-1}$. The relative ordering condition is independent of this last coordinate. The moving lower support endpoint in the Laguerre case is part of the zero-extended quotient. The Vandermonde factors are constant along the line. The remaining one-dimensional quotient is log-concave and converges locally uniformly by (2), even though the line itself varies with $n$. Secants now squeeze its derivative at differentiability points of the **restricted limit**. Ambient almost-everywhere differentiability alone would say nothing on the collision hyperplane. The maximum and unit-interval argument in Section 2 gives the result by integration, since $|I_i(a,\delta s)|\ge|a|$ and the remaining factors have polynomial growth.

Applying the line argument with $s>0$ held fixed gives convergence of the two sections in $L^1(da)$, including at $s=1$. In particular the density of $d_i$ evaluated at $\delta$ is asymptotic to $\delta^\beta M_{k,i}$. The absolute Jacobian from $(a,s)$ to $z$ is $\delta$. Thus
$$
 \Pr(d_i<\delta)\sim \delta^{\beta+1}\frac{M_{k,i}}{\beta+1}.
 \tag{5}
$$
Conditionally on this event the coordinates with $z_{i+1}$ deleted and the rescaled gap $d_i/\delta$ converge in total variation to independent variables of densities $B_{k,i}/M_{k,i}$ and $(\beta+1)s^\beta\mathbf1_{(0,1)}$. The same proof applies to the Airy points themselves by using $Q_k$ throughout. For $\beta=2$ and $k=i+1$, comparison with [Liu, Theorem 1.4 and Corollary 1.5](https://arxiv.org/pdf/2611.13666#page=6) gives $M_{i+1,i}=i/2$ in these units. The argument here alone does not evaluate that integral. In particular no extrapolation of its value to $\beta=1$ is warranted.

## 4. A quadratic loss for the signed cutoff

Return to **real Wishart** and a fixed $r\ge1$. Let $\eta=n^{-2/3+\theta}$ and $u_0=n^{-1+K\theta}$ as in [the joint cutoff](joint-shift.md#2-integrating-up-to-the-collision-boundary), with $0<K\theta<1/3$. Thus $\delta=u_0/h\to0$, $h=o(\delta)$, and $\eta/h$ grows as a positive power. Let $G$ be smooth on the real line with values in $[0,1]$, zero up to 1 and one from 2 onwards. Use
$$
 \zeta=\psi_n(y_1,\ldots,y_r)\prod_{i=1}^{r} G((x_i-x_{i+1})/\delta),
 \qquad A_G=\int_0^2 s(1-G(s))\,ds .
$$
Here $\psi_n$ cuts the selected roots to $|y_i-b|<\eta$, equals one on the half-size box and uses fixed smooth profiles. Let $\chi$ be a smooth larger cutoff on the first $r$ roots as in [mixed gaps §5](mixed-gaps.md#5-convergence-of-the-signed-profile), equal to one on $[3b/4,5b/4]^r$ and supported in $[b/2,2b]^r$ with uniformly bounded derivatives. For smooth compact tests of $z_{1:r}$ write
$$
 \Xi_{n,c}(\varphi)
 = h\,\mathbb E\left[c\sum_{j=1}^r\partial_{y_j}\big\{\varphi(z_{1:r})\big\}\right].
$$
These are exactly the pushed signed measures defined by transferring the derivatives onto the density and cutoff. We take the variation norm to be total mass of the absolute measure, without a factor $1/2$. The candidate asymptotic is
$$
 \boxed{\quad
 \delta^{-2}\|\Xi_{n,\chi}-\Xi_{n,\zeta}\|_{\rm var}
 \ \longrightarrow\ A_G\left(\sum_{i<r}L_{r,i}+L_{r+1,r}\right).
 \quad}
 \tag{6}
$$
An empty sum is zero. In particular the loss in this specific transfer in [mixed gaps (10)](mixed-gaps.md#5-convergence-of-the-signed-profile) is $O(\delta^2)$ even with any fixed polynomial weight on the retained $z$ coordinates. This says nothing about the rate of convergence to the limiting Airy derivative in (3).

**Moving the last member of the pair.** In $z$ variables write $w_j=(1+h z_j/(2b))^{-1}$. The velocity in the expectation is $\sum_{j\le r}w_j\partial_{z_j}$. If a term of the cutoff uses the next root, use $k=r+1$ and add $w_{r+1}\partial_{z_{r+1}}$ at no cost because the test is independent of it. Otherwise take $k=r$. On a box away from zero in all $k$ roots, $\partial x_j/\partial z_j=1/w_j$, so this velocity differentiates every $x_j$ to 1. Hence it annihilates every gap factor under consideration. For a product $P$ of removed profiles $1-G((x_i-x_{i+1})/\delta)$ the density before projection is, apart from box errors,
$$
 -P\,\operatorname{div}(w f_{n,k}).
 \tag{7}
$$
More precisely, for a smooth localization $\omega$ in the box the expression is $-\omega P\operatorname{div}(w f_{n,k})-P f_{n,k} w\cdot\nabla\omega$. The derivative of the last gap profile costs **zero** with this choice of velocity. In the case $k=r+1$ projecting means integrating the resulting signed density over $z_{r+1}$.

Here are details controlling the box and replacing (7) by a constant-velocity expression.

1. Work first with $r+1$ variables, inserting a smooth cutoff to $|y_j-b|<\eta$ through the extra root, equal to one on the half-size box. In estimating the discarded term integrate by parts in the first $r$ variables only. On the original support their velocities and derivatives are bounded. Derivatives of the gap profiles cost $O(1/\delta)$ and derivatives of the boxes cost at most polynomial factors. The weighted density and first derivative estimates from (2)–(3) give superpolynomially small errors, since at least one $|z_j|\gtrsim\eta/h$ in each discarded term. This also permits replacing the two original boxes by the same such cutoff. On terms involving only the first $r$ roots remove the extra box first by the same argument and use the $r$-variable marginal. The remaining derivative of a box in (7) is negligible for the same reason. No velocity at a hard endpoint is used.
2. On these boxes the coefficients $w_j-1$ are $O(h|z_j|)$ with derivatives $O(h)$. For any fixed $C$ and a fixed polynomial weight, the mass of $d_i<C\delta$ is $O(\delta^2)$ by (4). The integral of each $|\partial_j f_{n,k}|$ there is $O(\delta)$. If $j=i,i+1$, slice in $z_j$ over the interval in question. Unimodality bounds its variation by twice its supremum there, which has a factor $\delta$ from (1) and an integrable exponential envelope in the other variables. For every other $j$, the restriction is independent of $z_j$, so the unit-interval estimate gives the same bound. Polynomial weights are absorbed by the envelope. Consequently the error from replacing the divergence in (7) by $T_k f_{n,k}$ is $O(h\delta)=o(\delta^2)$. This replacement is made **after** differentiating with velocity $w$.
3. On the boxes the squared and singular gaps satisfy
$$
 x_i-x_{i+1}=d_i\big(1+h(z_i+z_{i+1})/(4b)\big).
$$
The multiplier tends to one uniformly. Thus each profile can be replaced by $1-G(d_i/\delta)$ with uniform error $o(1)$ on $d_i\le3\delta$ and zero error elsewhere. By (4) the mass of $|T_k f_{n,k}|$ in this strip is $O(\delta^2)$. Remove the boxes from this last, constant-velocity expression using the same exponential tail bound.

**Adding the contributions.** The decomposition used above is
$$
 1-\prod_i G_i
 =\sum_{\varnothing\ne S\subseteq\{1,\ldots,r\}}
   (-1)^{|S|+1}\prod_{i\in S}(1-G_i),
 \qquad G_i=G((x_i-x_{i+1})/\delta).
$$
Use $k=r+1$ precisely when $r\in S$. Every intersection of at least two different strips gives $o(\delta^2)$ in variation. For example, after rescaling the first strip as in (4), a second gap restriction tends to zero almost everywhere in the new coordinates. Strong first-norm convergence there justifies this step even for the derivatives.

For a single internal gap use $k=r$. In the coordinates $(a,s)$ of (4) the signed measure divided by $\delta^2$ converges in variation to
$$
 -s(1-G(s))\,T_{r-1} B_{r,i}(a)\,da\,ds.
$$
This gives $A_G L_{r,i}$ for its limiting norm. For the last gap use $k=r+1$ and integrate $s$ out. The remaining coordinates are exactly $z_{1:r}$. The projected signed density divided by $\delta^2$ therefore converges in $L^1$ to $-A_G T_r B_{r+1,r}$. Its limiting norm is $A_G L_{r+1,r}$.

The internal contributions are asymptotically disjoint in variation by the intersection estimate. More explicitly, keep the $i$th internal term only on $\{d_i\le3\delta,\ d_j>3\delta\text{ for all }j<r,\ j\ne i\}$. This discards $o(1)$ from each scaled norm. The last projected contribution puts vanishing scaled variation on their union by $L^1$ convergence and the shrinking Lebesgue-null limit of the strips. Split into the strips excluding overlaps and their complement to obtain both inequalities in (6). In the original coordinates the internal terms have singular weak limits on distinct tie planes, while the last term has an absolutely continuous limit. For $r\ge2$ the **combined** signed measure divided by $\delta^2$ cannot converge in variation there. Each finite measure is absolutely continuous, and each limiting internal measure is nonzero.

## 5. Exact controls and a hard endpoint counterexample

Run `python -B check_walls.py`. The [rational check](check_walls.py) uses a finite model with no Airy approximation. In this section only, write $X_j=n y_j/2$ for the roots at $n=p+1$. The ordered density is proportional to $\exp(-\sum X_j)V_p(X)$. Use sharp gap removal at width $\varepsilon$ so that the analogue of $A_G$ is $1/2$. Integrate against $\exp(-\sum_{j\le r} a_j X_j)$. Use $p=3,4,5$, $r=p-2$, $a_j\in\{0,1,2\}$, and every nonempty subset of the gaps through $r$.

* For the complementary event translate each constrained gap up by $\varepsilon$. Expand the Vandermonde and the exponential to second order. In coordinates $D_i=X_i-X_{i+1}$ with $X_{p+1}=0$, all moments reduce to factorial integrals of rates $i+\sum_{j\le i}a_j$ (set $a_j=0$ beyond $r$).
* Separately, omit one factor $D_i$ from the Vandermonde and set that gap to zero. Integrate the resulting polynomial and also its derivative under simultaneous translation of the first $r+1$ roots. In this second calculation one more root remains below those moved. The signed coefficient, including the exponential derivative, must be $-\sum_j a_j$ times the removed mass coefficient.

All 219 comparisons of mass and signed derivative passed. For $p=5$ the probability coefficients of the three single gaps in order were $2743/34992$, $512/2187$ and $11/16$. These depend on the finite scaling.

**A failed negative control.** The first check expected freezing the last member of the tied pair in the differentiated quotient to fail on every test. In fact 13 of the 39 last-gap tests missed the defect. At the tie the two partial derivatives of the quotient density coincide by symmetry. A common shift of the tied copies differentiates the single tied coordinate, so shifting just one gives half this derivative. Integrating in that coordinate has zero boundary terms because of the other gap factors. Thus freezing adds exactly $a_r/2$ times the mass coefficient. Only the 26 probes with $a_r>0$ detect it. The check now verifies the defect, including the blind cases.

**Why an extra root below the moving group matters.** Take instead $p=3$, $n=4$, $r=2$, and remove only $X_2-X_3<\varepsilon$. With $d=X_1-X_2>0$, $y=X_2>0$, integrate in $q=X_2-X_3$. The removed two-root density is exactly
$$
 m_\varepsilon(d,y)=4 e^{-d-3y}d
             \int_0^{\min(y,\varepsilon)} e^{2q}q(d+q)\,dq .
$$
The constant is obtained by integrating $D_1 D_2(D_1+D_2)$ at rates $1,2,3$, giving $1/4$ before normalization. The signed density is $-\partial_y m_\varepsilon$. Dividing it by $\varepsilon^2$ gives the weak limit on the closed half-plane
$$
 6 e^{-d-3y}d^2\,dd\,dy
 \ -\ 2e^{-d}d^2\,dd\,\delta_0(dy).
 \tag{8}
$$
Indeed $3m_\varepsilon/\varepsilon^2$ converges in $L^1$ to the first density by domination. Differentiating the upper integration limit contributes $-4 e^{-d-y}d\,y(d+y)\mathbf1_{0<y<\varepsilon}/\varepsilon^2$, which has the second limit by scaling $y$. The masses are $4$ and $-4$. Their overlap tends to zero, so the limiting norm is **8**. Omitting the endpoint would even give a nonzero signed mass. The script checks the interior term and the required correction on 25 exponential tests of $(d,y)$. For $\exp(-a d-b y)$ they give $12/[(1+a)^3(3+b)]$ and $-4/(1+a)^3$. This example has no unused root below the moving group and no lower box cutoff. Formula (6) stays localized far from this endpoint.

## 6. What is already in the literature

The comparison concerns a fixed number of ordered points. The smallest gap over a growing bulk window, an unlabelled correlation function and the density of one top root answer different questions.

* [Baslingker, Krishnapur and Madiman, Corollaries 5 and 6](https://arxiv.org/pdf/2412.15116#page=11) give joint Airy log-concavity, discuss the gaps and state exponentially weighted uniform convergence of the ordered Hermite densities. [Cule and Samworth, Proposition 2](https://arxiv.org/pdf/0908.4400#page=4) require continuity of the limiting density for their weighted supremum conclusion. The argument for (2) supplies a continuous density even at collisions and controls its quotient there. This verifies the continuity hypothesis directly.
* [Johnston, Observation 2 and Proposition 2.2](https://arxiv.org/pdf/2601.04869#page=5) use log-concavity of mean-normalized gaps. A closer match is the anonymous, unrefereed [Sine-beta and Hua–Pickrell manuscript, Theorem 2.6](https://github.com/ipitchford/sine-beta-log-concavity/blob/v0.1.0-candidate/manuscript.tex#L159-L166) and [its proof](https://github.com/ipitchford/sine-beta-log-concavity/blob/v0.1.0-candidate/manuscript.tex#L323-L325). The finite quotient on the ordered chamber already follows there, including a convex potential with several variables. This covers the sum factors in the singular-value law. Its [weighted closure lemma](https://github.com/ipitchford/sine-beta-log-concavity/blob/v0.1.0-candidate/manuscript.tex#L304-L311) works locally where the weight is positive. We specifically need values on its zero set. Removing the mutual ordering of an initial block puts those ties in the interior for the quotient. Compare the [public verification code](https://github.com/ipitchford/sine-beta-log-concavity/blob/v0.1.0-candidate/verification/verify.py#L1-L20) for circular, charged and hard-edge checks. The proof here uses no conclusion from that candidate as an assumption.
* [Perret and Schehr (28)](https://arxiv.org/pdf/1506.00245#page=11) already predict the first-gap density exponent $\beta$ heuristically for general Gaussian ensembles. Their original weight has twice the quadratic coefficient used here, with a matching $\sqrt2$ in their edge coordinate. [Landon and Sosoe, Lemma 3.4](https://arxiv.org/pdf/1905.03317#page=7) give an upper estimate linear in the small width with a size loss and discuss quadratic repulsion. [Landon, Theorem 2.2](https://arxiv.org/pdf/2009.11176#page=6) gives an estimate with powers arbitrarily close to $\beta+1$ on a rigidity event for many Gaussian ranks. Equation (5) here uses fixed ranks, gives a limiting constant by an integral and needs no rigidity cutoff.
* The surface-area continuity results in Section 2 already control the unweighted derivative integrals. The slicing proof gains weights and works on the moving lines in (4). [Perret and Schehr](https://arxiv.org/pdf/1312.2966#page=1) study the first GUE gap. [Liu, (22)–(29)](https://arxiv.org/pdf/2611.13666#page=6) gives the unitary small-gap law with explicit coefficient $i/6$ and a total variation conditional limit, including a gap fraction with density $3s^2$. Thus the ordinary conditional claim following (5) overlaps directly at $\beta=2$. The soft-edge scaling agrees by comparison on Hermite matrices. The real case here has fraction density $2s$ and an implicit coefficient. The signed derivative calculation additionally keeps track of projection onto the observed coordinates.
* Single-root routines such as [TracyWidom](https://github.com/yymao/TracyWidom) evaluate a different marginal. Neither these routines nor the factorial tests above compute the Airy integrals in (6).

No claim of priority. The steps most in need of an independent check are the full-support input, the restriction of the quotient to a moving tie, and the passage from signed measures on different spaces to a norm on the observed coordinates. No uniformity in a growing number of roots, no second derivative estimate across a collision, and no new rate for the full sign-flip approximation is asserted.
