# Which derivatives survive at zero thinning?

**Proof audit by hand · 31 December 2026**

[Original endpoint check](edge-count.md#4-branches-derivatives-and-extraction) · [Ordered identity](edge-ordered.md) · [Wave inputs](wave-saddle.md) · [Exact tests](check_branch_jets.py) · [Numerical test](branch_jet_test.py)

[Bornemann III, (3.4), Hypothesis I and Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15) use two different roles for a parameter denoted by $\xi$. At zero the distinction affects even the **errors** of the expansions. An earlier check found the problem for the first derivative after truncation at order zero. Here we test every order and identify how much must be subtracted.

* One scalar expansion of the odd-count probability at the centered threshold suffices for the differentiated expansion in the **signed square root**. The implication uses the exact wave equation, decay and the finite count identity.
* After truncation at any order, each separate auxiliary branch needs exactly $q$ odd Taylor coefficients of the error to admit $q$ bounded ordinary parameter derivatives through zero. Their threshold profiles are independent on every interval of positive length. In particular the uncorrected $q$th derivative has sharp weight $\xi^{1/2-q}$ for $q\ge1$.
* In the ordinary count the singular terms cancel. The error in **each fixed positive-order derivative throughout the thinning interval** has sharp order $h^{m+1}$ in threshold supremum norm after truncation at $m$. The key nonvanishing check uses the untransformed waves, including the shape $\tau=1/2$ where the generic leading term disappears. It does not assume the proposed linear form or the reduction to $2j$ derivatives.

These are candidate results for classical ensembles. The finite inputs are specified below. No assertion here about division by random column lengths, conditional randomization, or a numerical guarantee for small samples.

## 1. Parameters and inputs

Use the [half-unit conventions](edge-entire.md#1-models-centering-and-claims). For an orthogonal Laguerre source of size $M$ put $n=M+d$, $v=\sqrt{M-1/2}$, $u=\sqrt{n-1/2}$,
$$
 \mu=(u+v)^2,\quad \sigma=(u+v)(1/u+1/v)^{1/3},\quad
 h=(1/u+1/v)^{4/3}/4,\qquad \tau=4uv/(u+v)^2 .
$$
Let $K$ count points above $\mu+\sigma s$ under the orthogonal weight $X^{(d-1)/2}e^{-X/2}$, $d>-1$. For the ordinary orthogonal count $M=N$. Set
$$
 G_M(s,w)=\mathbb E[(1-w^2)^{\lfloor K/2\rfloor}(1-w)^{K\bmod2}].
$$
The branches are $G_M(s,\pm\sqrt{\xi})$. Use $t$ for the ordinary thinning parameter, so the ordinary generating function is $\mathbb E(1-t)^K$. In the symplectic application $M=2N+1$ and the even part of the auxiliary series gives the ordinary symplectic law at $N$ levels with weight $X^{d+1}e^{-X}$, as in (12) below.

Write $a=\operatorname{Ai}$ and use the exact [Laguerre waves](wave-saddle.md#1-statement) $f,q_0$ (there $f,q$) in standardized coordinates. We use the following inputs.

**Ordered identity.** The coefficient $a_p^{[M]}=[w^p]G_M$ is the [ordered integral (3)](edge-ordered.md#1-selecting-ordered-levels) of the Pfaffian with entries
$$
 D(x,y)=\int_0^\infty (f'\wedge q_0)(x+b,y+b)\,db,
$$
last column $-f$ for odd $p$, and prefactor $2^{-p}$. Here $f'\wedge q_0$ is the difference of the two tensor products. In particular $a_1^{[M]}=-\tfrac12\int_s^\infty f(x)\,dx=-\Pr(K\text{ odd})$. The signed series includes zeros above $M$.

**Wave equations.** With $E=1+\tau h x$, $Y=E f$, the exact [equations (11)–(12)](edge-endpoint.md#4-checking-both-normalizations-from-a-compact-expansion) are
$$
 Y''=H Y,\qquad
 H=\frac{x+h x^2-\tau^2 h^2/4}{E^2},\qquad
 q_0=\frac{1+(2-\tau)h x+\tau^3 h^3/2}{g E^2}Y .
 \tag{1}
$$
$Y$ decays at $+\infty$ for each size. The scalar $g$ starts with one and has the [Stirling expansion](edge-wave.md#2-why-only-integer-powers-of-the-expansion-parameter-appear) in $h^3$. Uniformity also follows directly for $0<\tau\le1$ as $\min(u,v)\to\infty$ since $u^{-4}+v^{-4}=O(h^3)$.

**Amplitude input.** For each required order $m$ assume **only at $s=0$** the integrated estimate
$$
 I_M=\int_0^\infty f(x)\,dx
   =1/3+\sum_{j=1}^m h^j I_j(\tau)+O(h^{m+1})
 \tag{2}
$$
with continuous coefficients on the compact shape set in use and a uniform remainder. For sharpness use (2) one order further. The leading value is [DLMF 9.10.11](https://dlmf.nist.gov/9.10.E11).

For comparable integer white Wishart dimensions, (2) is the specialization of [Bornemann II, Theorem B.2, (B.7)](https://arxiv.org/pdf/2503.12644#page=19) at indices $M-1,n-1$, **negated** because the primitive vanishes at infinity. See the [normalization comparison](edge-wave.md#2-why-only-integer-powers-of-the-expansion-parameter-appear). For example $I_1=-(\tau-3)a'(0)/5$. This use of the theorem requires no claim about the derivative of its error.

For unrestricted Laguerre shapes (2) follows under the [candidate uniform wave estimate](wave-saddle.md#1-statement). The continued source $-2<d\le-1$ requires the [direct symplectic identity](edge-confluent.md#1-start-with-the-symplectic-integral) for the even terms. There is no orthogonal probability or odd-count interpretation there. At $\tau=0$ the Gaussian application uses the uniform input and the [fixed-size limit](edge-entire.md#4-count-probabilities-and-the-two-symmetry-classes), with one extra spatial derivative for compactness. These extensions remain conditional on those inputs.

## 2. From one integral to all cut derivatives

For any fixed $s_0$, take the half-line starting at $\min(s_0,0)$. We give the amplitude argument explicitly because differentiating an integrated error directly would be invalid. A perturbation $h^{m+1}\epsilon^{-1}\rho((x-x_*)/\epsilon)$ for a smooth compact bump with $\rho(0)=1$ has every tail integral $O(h^{m+1})$, yet its value at $x_*$ can exceed that scale arbitrarily. The perturbation need not satisfy (1).

Expand (1) formally, starting with $Y_0=a$. At each order the equation $(\partial_x^2-x)Y_j=\sum_{i=1}^j ([h^i]H)Y_{j-i}$ can be solved in Airy derivatives. On contour symbols, $a^{(k)}$ corresponds to $(-z)^k$ and $x$ to $L=z^2+\partial_z$, so $\partial_x^2-x$ acts by $-\partial_z$. These rules follow by differentiating $a''=xa$. Integration in $z$ leaves a constant times $a$. Choose it to make the coefficient of $\int_0^\infty Y/E$ equal to $I_j$. This is a triangular prescription with diagonal $1/3$. Let $A$ be the resulting order-$m$ polynomial in $h$ for $f=Y/E$. In particular $\int_0^\infty A$ is the polynomial in (2).

To justify matching that one number take a fixed large $R$ with $a(R)>0$, and $C_M=f(R)/A(R)$. By construction $(\partial_x^2-H)(E A)$ is $O(h^{m+1}e^{-B x})$ for any fixed $B>0$, also with finitely many derivatives. Indeed clearing $E^2$ leaves polynomial multiples of Airy derivatives and no low orders. On the half-line $E\ge1/2$ eventually. Now $y=E(f-C_M A)$ vanishes at $R$ and at infinity. For $x\ge R$ take $R$ large and then $h$ small so that
$$
 H\ge x/(1+hx)-h^2/4\ge B^2+1.
$$
Compare both signs of $y$ with a large multiple of $|C_M|h^{m+1}e^{-B x}$ by the maximum principle for $H-\partial_x^2$. The equation bounds $y''$ up to polynomial losses. Integrate from infinity for $y'$ (its limit exists and must be zero) and differentiate (1) repeatedly. All fixed derivatives of $H$ have uniform polynomial bounds. Propagate the value and slope at $R$ backwards on the remaining compact interval by the bounded inhomogeneous first-order system. Divide by $E$. Starting with a sufficiently large $B$ gives, for any fixed $b>0$ and $l\ge0$,
$$
 |\partial_x^l(f-C_M A)|\le C|C_M|h^{m+1}e^{-b x}.
$$
This is the [earlier relative comparison](wave-ladder.md#2-an-estimate-relative-to-an-unknown-amplitude) with the constants chosen by the integral. Integrating gives $|1-C_M|\le C' h^{m+1}(1+|C_M|)$ because $\int A\to1/3$. Absorb to get $C_M=1+O(h^{m+1})$. Equation (1) gives the same expansion quality for $q_0$ by expanding its rational factors against the Airy polynomials. No assumption on their constant symbols is needed.

Write $a_{p,j}(s,\tau)$ for the formal order $j$ inserted in the integral of §1. Define the signed errors by
$$
 r_p=a_p^{[M]}-\sum_{j=0}^m h^j a_{p,j},\qquad
 R_m(s,w)=\sum_{p\ge1}r_p(s)w^p .
$$
The coefficient at $p=0$ is exactly one at all sizes with no corrections. For fixed $l$ and every $p\ge1$,
$$
 |\partial_s^l r_p|\le h^{m+1}\frac{C^p e^{-p s_+}}{\lfloor p/2\rfloor!},
 \qquad s_+=\max(0,s).
 \tag{3}
$$
Here is a check on the derivative count. Shift all ordered sites to $s+x_i$. The derivative of an interior pair is exactly $-(f'\wedge q_0)(s+x_i,s+x_j)$ by integration in $b$, also coefficientwise. Further derivatives distribute on this product. Thus derivatives of $f$ through $\max(1,l)$ and of $q_0$ through $\max(0,l-1)$ suffice. Each omitted product costs $h^{m+1}$, with a bound $C^p\exp(-p s_+-\sum x_i)$ after absorbing at most $p^l$ assignments and the choices of wave coefficients. An undifferentiated pair uses $\int_0^\infty e^{-2b}db$. The ordered volume contributes $1/p!$, the number of pairings is $p!/(2^{\lfloor p/2\rfloor}\lfloor p/2\rfloor!)$ for both parities. This handles $p>M$ too. The same bound without $h^{m+1}$ applies to each coefficient.

This gives uniform convergence with any fixed parameter derivatives on compact disks. The leading sum is the [Airy Hankel determinant](edge-entire.md#2-analytic-estimates-before-changing-parameters).

Conversely, an expansion uniform with one signed derivative at $w=0$ and $s=0$ recovers (2) by that derivative. The equivalence concerns the analytic expansion, with leading count function as above and continuous coefficients. It does not determine the normalization constants from the ODE alone or impose a common differential operator.

## 3. Sharpness test on the original contour

Here is the nonvanishing assertion that the upper bound (3) does not give. For every fixed $p\ge1$, $j,l\ge0$, at each **fixed** $\tau$, set $\lambda=\sqrt{s}$. As $s\to+\infty$,
$$
 \partial_s^l a_{p,j}(s,\tau)
 \sim C_p e^{-2p\lambda^3/3}\lambda^{-3p^2/2}
             (-p\lambda)^l \lambda^{d_j} b_{p,j},\qquad C_p\ne0 .
 \tag{4}
$$
The pair $(d_j,b_{p,j})$ is
$$
\begin{cases}
 (5j,\ ((2\tau-1)p/5)^j/j!) & \tau\ne 1/2,\\
 (7r,\ (p/28)^r/r!) & \tau=1/2,\ j=2r,\\
 (7r+2,\ -(p/28)^r(p^2/2+7r/9)/r!) & \tau=1/2,\ j=2r+1.
\end{cases}
\tag{5}
$$
In particular all the multipliers are nonzero. We make no uniform relative claim in a shrinking neighborhood of the exceptional shape. Section 4 will use compactness on a fixed threshold interval instead.

**Untransformed insertion.** Write $P(z),Q(z)$ for the formal symbols of $f,q_0$ in the convention of §2. Use $p$ nodes $z_i$ and put
$$
 S(z,v)=\frac{v-z}{z+v},\quad
 K(z,v)=\frac{Q(z)vP(v)-zP(z)Q(v)}{z+v},\quad
 \Delta=\prod_{i<k} S(z_i,z_k),\qquad
 B=\operatorname{Pf}K[Z]/\Delta .
$$
For odd $p$ append column $P(z_i)$ and the opposite row. For $S$ append ones, so $\operatorname{Pf}S[Z]=\Delta$ by [Schur's identity](https://arxiv.org/pdf/1706.01029#page=4). At each order $[h^j]B$ is a polynomial. Multiplying the Pfaffian by all $z_i+z_k$ clears denominators. The result alternates, so division by the Vandermonde is exact. Each term in a pairing uses one symbol per node. The extra linear numerator per interior pair is balanced by its denominator. Consequently a bound on the total degree of the product of symbols bounds the degree after division. This argument works even without a cancellation identity at $v=-z$ for each individual kernel correction.

For $\Gamma=1+\mathrm i\mathbb R$ oriented upward, $d\nu_s(z)=e^{z^3/3-sz}\,dz/(2\pi\mathrm i)$, the integral is
$$
 a_{p,j}=\frac{(-1)^p}{p!}\int_{\Gamma^p}
    ([h^j]B)\,\Delta^2\prod_i\frac{d\nu_s(z_i)}{2z_i} .
 \tag{6}
$$
Indeed translation integration gives the denominator of $K$. Its numerator uses $\partial_x\mapsto-z$ and the odd column has one minus sign outside the Pfaffian. Antisymmetrize the spatial exponentials to a determinant divided by $p!$. The ordered pair integrals of that determinant use $S(z_i,z_k)/(z_i z_k)$ and the single integrals use $1/z_i$. De Bruijn and Schur thus give the other $\Delta$. The [earlier derivation](edge-entire.md#2-analytic-estimates-before-changing-parameters) treats the leading order. Polynomial factors preserve absolute convergence by the vertical Gaussian bound. The coordinate here is the original one, before the [turning change](edge-contour.md#2-airy-contour-and-density-change).

**Generic degree.** Write $U$ for the symbol of $Y$. By (1),
$$
 -\partial_z U=\sum_{i\ge1}h^i H_i(L) U,\qquad
 H_i(x)=[h^i]\,(H-x).
$$
Here $H_i$ has degree at most $i+1$ and $H_1=(1-2\tau)x^2$. Multiplication by $L$ raises degree by at most two, and integrating in $z$ adds one. A step of order $i$ gains at most $2i+3$ degrees, so the top degree $5j$ requires only steps of size one. Constants of integration at positive order cannot contribute to this degree. The top series is $\exp((2\tau-1)h z^5/5)$ by the scalar equation. The factors from $E^{-1}$ and the multiplier for $q_0$ gain at most $2i$ per order $i$, leaving the same top for both symbols. Factoring out the top symbol for every node reduces the Pfaffian to that of $S$. This gives the first line of (5) upon setting all nodes equal to one.

**Exceptional degree.** At $\tau=1/2$, the step of size one vanishes. The top terms of $H_2,H_3$ are $-x^3/4,+x^4/4$. For order $2r$ the largest degree $7r$ uses only steps of size two. For $2r+1$ the bound is $7r+2$, attained in $U$ by using one step of size three and the rest of size two if $r\ge1$. Indeed the number of integration steps is at most $\lfloor j/2\rfloor$ and the degree gain is at most $2j$ plus three per step. A positive-order integration constant loses at least two degrees. In $P,Q$ one can also spend one order in the multiplier. Replacing $L$ by $z^2$ in these top parts is exact, since taking $\partial_z$ instead loses three degrees.

Consequently, retaining only terms of the indicated degree at each order, the two symbols are
$$
\begin{aligned}
 P(z)&:\quad e^{h^2 z^7/28}\big(1-h z^2/2-h^3 z^9/36\big),\\
 Q(z)&:\quad e^{h^2 z^7/28}\big(1+h z^2/2-h^3 z^9/36\big).
\end{aligned}
$$
The exponential and the cubic insertion come by solving the top scalar equation with derivative multiplier $h^2 z^6/4-h^3 z^8/4$. The linear terms use $E^{-1}$ and $(1+3hx/2)E^{-2}$, respectively. In a product of symbols two odd orders lose three degrees compared with their sum treated as an even order. Retain at most one odd insertion.

Let $P_k=\sum_i z_i^k$ in the next display. The cubic insertion simply sums over the nodes. The linear insertion changes the pair $S(z,v)$ by $-(z+v)^2 S(z,v)/2$ and the extra column by $-z^2/2$. To check the Pfaffian, to first order in $u$ replace every node by $z-u z^3/2$ and multiply its row and column by $1-u z^2/2$. The relative change of $S$ from the node substitution alone is $-u z v$, since $(v^3-z^3)/(v-z)-(v^3+z^3)/(v+z)=2vz$. Schur's product therefore gives the relative derivative $-\sum_i z_i^2/2-\sum_{i<k}z_i z_k=-P_1^2/2$, including the odd case. The required top series for $B$ is
$$
 \exp(h^2 P_7/28)\left(1-h P_1^2/2-h^3 P_9/36\right).
 \tag{7}
$$
Evaluate the polynomial **after** division at the all-ones vector. Both odd contributions are negative. The cubic term contributes $-(p/28)^r(7r/9)/r!$, since it replaces one size-two step. This proves the last two lines of (5). As a separate sign check the [inverse endpoint](edge-contour.md#2-airy-contour-and-density-change) has expansion $s(1-(hs)^2/28+(hs)^3/36+\cdots)$ at this shape. It follows by integrating $\sqrt{1+x}/(1+x/2)$ against $3\sqrt x/2$ from zero to $hs$, normalizing by $(hs)^{3/2}$ and raising to $2/3$. Acting on the leading tail, the two shifts give the same signs as (7).

**Saddle.** Apply $\partial_s^l$ in (6) by multiplication by $(-\sum z_i)^l$. Shift the contours to $z_i=\lambda+\mathrm i y_i/\sqrt\lambda$. No poles are crossed and the horizontal segments vanish by Gaussian decay. The real part of each phase is $-2\lambda^3/3-y_i^2$. After division by $\lambda^{d_j}$ the insertion tends to its top polynomial at ones, with a polynomial majorant for $\lambda\ge1$. Each squared difference ratio supplies $-(y_k-y_i)^2/(4\lambda^3)$ times a bounded factor tending to one. Each measure contributes $\lambda^{-3/2}/(4\pi)$ apart from the exponential and a bounded factor tending to one. Dominated convergence gives (4) with $b_{p,j}$ as computed and
$$
 C_p=\frac{(-1)^{p+\binom p2}}{p!(4\pi)^p4^{\binom p2}}
 \int_{\mathbb R^p} e^{-\sum_i y_i^2}\prod_{i<k}(y_k-y_i)^2\,dy .
$$
This repeats the [leading separation test](schur-bridge.md#5-why-equality-on-the-tests-determines-the-operator) with an insertion. The independence of the leading terms from all positive-order scalar amplitudes is also a limitation. Agreement in this test cannot validate the amplitude in (2).

## 4. What must be removed from a branch

Fix a compact threshold interval $J$ of positive length, a spatial derivative order $l\ge0$, and any finite nonempty set $P$ of positive powers. With constants allowed to depend on these choices and on $m$, for sufficiently large sizes
$$
 c h^{m+1}\|v\|_2
 \le \left\|\sum_{p\in P}v_p\partial_s^l r_p\right\|_{L^2(J)}
 \le C h^{m+1}\|v\|_2 .
 \tag{8}
$$
This is uniform in shape wherever (2) holds uniformly through $m+1$. Indeed the normalized profiles differ uniformly on $J$ from $\partial_s^l a_{p,m+1}$ by $O(h)$ by (3) at that order. The latter are entire in $s$ by (6). A dependence on $J$ would hold on the positive ray, contradicting (4) at the smallest $p$ with nonzero coefficient. The norm on the unit sphere thus has a positive minimum by continuity and compactness in $v,\tau$. This proof takes $s\to\infty$ only in a coefficient identity at a fixed shape. It takes no simultaneous limit in size and threshold. The same proof gives independence of any finite collection of distinct $(p,j)$ coefficient profiles, since $d_j$ strictly increases at each fixed shape.

Take $q\ge1$ and $\epsilon\in\{1,-1\}$. By (3), writing the falling factorial as $(x)_{\underline q}$,
$$
\begin{aligned}
 \partial_s^l\partial_\xi^q R_m(s,\epsilon\sqrt{\xi})
 &=
 \epsilon\sum_{b=0}^{q-1}
 (b+1/2)_{\underline q}\,\partial_s^l r_{2b+1}(s)\,\xi^{b+1/2-q}\\
 &\quad + O(h^{m+1}e^{-s_+}),\qquad 0<\xi\le1 .
\end{aligned}
\tag{9}
$$
All even powers below $2q$ disappear. Each remaining term after the displayed sum has nonnegative exponent and costs at most a polynomial in $p$ times the bound (3). The series for the regular part is uniformly convergent up to zero. Consequently
$$
 \sup_{s\ge s_0} e^{s_+}
 \left|\partial_s^l\partial_\xi^q R_m(s,\epsilon\sqrt{\xi})\right|
 \asymp h^{m+1}\xi^{1/2-q},\qquad 0<\xi\le\xi_0,
 \tag{10}
$$
for a fixed sufficiently small $\xi_0>0$. For the lower bound apply (8) on any $J$ in the half-line to the vector of the singular coefficients in (9) and absorb the bounded term by decreasing $\xi_0$. This is a norm assertion. Individual profiles can vanish at particular cuts.

The subtraction from the undifferentiated branch error that restores $C^q$ regularity is
$$
 \epsilon\sum_{b=0}^{q-1}r_{2b+1}(s)\xi^{b+1/2}.
 \tag{11}
$$
For $l=0$ the finite part of each $r_{2b+1}$ before subtracting its Airy expansion is
$$
 (-1)^{b+1}\mathbb E\left[\mathbf1_{\{K\ {\rm odd}\}}\binom{\lfloor K/2\rfloor}{b}\right].
$$
The correction needs these **errors** exactly. An arbitrarily small nonzero coefficient multiplying a negative power will still diverge. Subtracting finitely many additional powers of $h$ alone just changes $m$ in (10).

There is also a rank statement. Suppose a correction on $J$ is a sum of $d$ products $u_i(s)v_i(\xi)$, allowed to depend on the finite size, and leaves each section in $C^q[0,1]$ as a function of $\xi$. Then $d\ge q$. Modulo the vector space of $C^q$ functions, the $q$ half-integer powers in (11) are independent by their distinct singular derivatives. The sections as $s$ varies span all $q$ classes by (8), since a proper span of the coefficient vectors would give a linear dependence. This proves minimality even without assuming that the $v_i$ have power series. It imposes no such bound on a nonseparated correction. The same reasoning applies after a fixed spatial derivative.

## 5. Ordinary counts and the derivative in Theorem 3.4

For any signed series $G(w)=\sum a_p w^p$ set
$$
 U(y)=\sum_{b\ge0}a_{2b}y^b,\qquad V(y)=\sum_{b\ge0}a_{2b+1}y^b .
$$
Apply the following maps separately to the finite series, every coefficient and the error:
$$
 \mathcal L_1 G(t)=U(t(2-t))+t V(t(2-t)),\qquad
 \mathcal L_4 G(t)=U(t).
 \tag{12}
$$
The first identity follows on each count by the product in §1. The second uses the [symplectic even-rank identity](edge-entire.md#4-count-probabilities-and-the-two-symmetry-classes). Indeed $U$ is the average, $V=(G(w)-G(-w))/(2w)$ for $w^2=y$. The ordinary argument $z=1-t$ therefore gives exactly the [corrected $z-1$ numerator](edge-count.md#1-statement) if the opposite difference is used. At $t=0$ there is no derivative of a free square root in (12).

The series converge on compact complex disks by (3). Thus $|\partial_s^l\partial_t^q\mathcal L_\beta R_m|\le C h^{m+1}e^{-s_+}$ for any fixed $q\ge0$ on $[0,1]$, including at both endpoints. In particular a common differential operator in $s$ for the signed coefficients, **if established**, would pass through unchanged. This calculation supports the differentiation step in [Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=16) even though (10) precludes the literal unweighted interpretation for the separate branches of Hypothesis I.

There is a matching lower bound **uniform in the ordinary thinning parameter**, in interval norm. With $J$ as in (8), for either $\beta$ and every fixed $q,l\ge0$,
$$
 \left\|\partial_s^l\partial_t^q(\mathcal L_\beta R_m)(\,\cdot\,,t)\right\|_{L^2(J)}
 \asymp h^{m+1}
 \begin{cases}
 |t| & q=0,\\
 1 & q\ge1 .
 \end{cases}
 \tag{13}
$$
This holds on any fixed complex disk in $t$, interpreting the first line at zero by division and continuation. At $t=0$ the derivatives of the ordinary function are signed factorial moments. At $t=1$ the $q$th derivative is $(-1)^q q!$ times the probability of exactly $q$ points. Thus the fixed count bound is sharp as well.

**Why the infinite sum cannot hide the leading power.** Consider any family of weights $v_p(y)$ continuous on a compact parameter set with $|v_p|\le A^p$, vanishing below a fixed $p_0\ge1$ and nowhere zero at $p_0$. The norm in (8) for this combination is comparable to $h^{m+1}$ uniformly in $y$. To prove it, (3) at the next order gives uniform convergence after scaling to the combination of order $m+1$, up to $O(h)$ with shape evaluated at its current value. The latter is entire in $s$. Indeed on any complex compact set of $s$ the line of real part one bounds each coefficient wave and its fixed derivatives at $s+x$ by $C e^{-x}$ for $x\ge0$, so §2 applies.

For large positive $s$ and any small $\delta>0$, the shifted Airy contour bounds each coefficient wave and its fixed derivatives at $x\ge0$ by $C_\delta e^{-(2/3-\delta)x^{3/2}}$. Repeat the product estimate of §2 on $s\ge1$, using $(s+x)^{3/2}\ge s^{3/2}+x$. This gives
$$
 |\partial_s^l a_{p,j}|\le C_\delta^p
 e^{-(2/3-\delta)p s^{3/2}}/\lfloor p/2\rfloor! .
$$
Choose $\delta$ with $(2/3-\delta)(p_0+1)>2p_0/3$ and compare with (4). All later terms together are negligible relative to the first one at each fixed shape and $y$. Hence there is no identical cancellation. Use the same compactness argument as for (8), now including $y$.

**Checking the weights.** For $q\ge1$ use the $q$th derivatives of the polynomial multipliers in (12). For $\beta=4$ the first surviving power is $p_0=2q$ and its multiplier is $q!$. For $\beta=1$ the multiplier before differentiation is $t^{p\bmod2}(2t-t^2)^{\lfloor p/2\rfloor}$, of exact degree $p$. Thus $p_0=q$ with multiplier $(-1)^{\lfloor q/2\rfloor}q!$. For $q=0$ divide the error by $t$. The first surviving index is $1$ or $2$ respectively for $\beta=1$ or $4$, both with multiplier one. The weights on a fixed disk satisfy the exponential bound by the binomial theorem and fixed derivative order. This proves (13).

Likewise (10) holds up to $\xi=1$ by multiplying the derivative by $\xi^{q-1/2}$ and applying the argument with $p_0=1$. After subtraction of (11) the regular $q$th derivative still has order $h^{m+1}$ in interval norm uniformly on $[0,1]$ by $p_0=2q$. No lower bound is asserted uniformly in growing $q$ or at one prescribed cut.

## 6. Attempts to break the calculation

**Exact arithmetic.** Run `python3 -B check_branch_jets.py`. On point masses the signed product, endpoint derivatives and odd coefficients agree in 306 cases. A second polynomial test expands at $0,1,3/5,-7/3$ and checks 1,400 coefficients for the two ordinary transformations. It also checks the first surviving weight. Reversing the $P,Q$ split or freezing the odd column fails in 12 negative controls.

The test forms the raw Pfaffian from [the original wave recurrence](check_exterior.py), at distinct nodes $z_i=T+i^2$. The known loose degree bound $5j$ and forward differences in $T$ allow testing the diagonal leading homogeneous term without ever dividing by zero. At three shapes $0,1/2,1$, powers $p=1,\ldots,6$ and orders $1,\ldots,5$, all 90 leading terms agree with (5). As an alternative derivation through order four, take the largest $2a+k$ in each [independently computed differential operator](check_contour.py) with terms $s^a\partial_s^k$. Summing their coefficients times $(-p)^k$ at that degree gives (5) in 168 tests through $p=14$. This test would detect a cancellation at the saddle. The longer check below passed another 36 raw layers through order nine at the exceptional shape and 210 operator values through order five (including the smaller operator test).

```python
from check_branch_jets import Q, layers, operators
print(sum(layers(Q(1, 2), p, 9) for p in (1, 3, 4, 7)), operators(5))
```

**Finite-size diagnostic.** Run `python3 -B branch_jet_test.py` with NumPy, SciPy and mpmath. For $p=1,2,3$ on the five cuts $-4,-2.5,-1,0,1$, integrate finite Laguerre minors against monomial moments. The Airy calculation instead uses the first three Newton identities on a matrix Taylor series for the Hankel kernel, with the [first two explicit operators](edge-linear.md#1-result). The column of power one at cut zero also checks the sign and factor of two in [II, (B.7)](https://arxiv.org/pdf/2503.12644#page=19). The critical test uses real $d=(16+12\sqrt2)(M-1/2)$, since two integer dimensions cannot attain that shape exactly.

For the first omitted order $j=1$ or $2$, compare the matrix $h^{-j}(r_p(s))_{s,p}$ at truncation $j-1$ with $(a_{p,j}(s,\tau))_{s,p}$. The errors are the largest Euclidean column differences relative to the predicted column norms. Singular values are for the unnormalized columns.

| $\tau$ | $M$ | Max relative error, $j=1$ | Smallest singular value, observed / predicted | Max relative error, $j=2$ | Smallest singular value, observed / predicted |
|---:|---:|---:|---:|---:|---:|
| 1 | 9 | 2.389 | .0812 / .0593 | 2.351 | .0968 / .1003 |
| 1 | 18 | .911 | .0812 / .0593 | 1.069 | .0985 / .1003 |
| 1 | 36 | .429 | .0744 / .0593 | .562 | .0993 / .1003 |
| 1/2 | 9 | .667 | .0405 / .0502 | .341 | .0840 / .0788 |
| 1/2 | 18 | .366 | .0441 / .0502 | .192 | .0817 / .0788 |
| 1/2 | 36 | .213 | .0464 / .0502 | .113 | .0805 / .0788 |

Increasing the precision from $5M+55$ to $7M+80$ decimal digits and the Legendre order from 68 to 96 changed the reported statistics by less than $3\cdot10^{-10}$. Both Airy calculations truncate the interval at 20. The finite calculation shares moments with [the earlier signed test](ordered_test.py). This is a stability diagnostic, with no rigorous quadrature error bound. The square example at size 36 has a second-order singular value close to prediction despite a 56% error in one column. A rank check alone would miss this.

## 7. Precedents and scope

* [Bornemann III, pp. 12–17](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=12) explicitly identifies the polynomial dependence on $\sqrt{\xi}$ in (3.4) and the corresponding analyticity of the limiting determinants. Its (3.3) already separates the ordinary parameter. The issue here is the precise norm of the differentiated **omitted terms** in (3.10). The conclusion about unbounded derivatives refers to a literal reading of the uniformity statement for the auxiliary branches. It does not contradict the ordinary differentiation claim in Theorem 3.4.
* [Bornemann, (6.10)](https://arxiv.org/pdf/0904.1581#page=25) already has the symmetric Airy determinant combination. The finite signed representation has [close predecessors](edge-alternating.md) in Forrester–Rains, de Bruijn and Pfaffian minor summation. The first signed coefficient has the [Euler characteristic interpretation](https://arxiv.org/pdf/2308.08228#page=4). No novelty is attributed to the square-root substitution, these formulas, or the elementary subtraction of half-powers.
* [Baslingker, Theorem 1.5](https://arxiv.org/pdf/2610.11239#page=6) gives exponential tail estimates for limiting ordered laws with general $\beta$. Compare only after aligning scales. Formula (4) concerns each fixed signed Taylor coefficient of each finite-size correction. It takes the large-threshold limit after coefficient extraction. It gives no relative finite-size estimate at a moving threshold. [Liu](https://arxiv.org/abs/2611.13666) studies gaps between consecutive points in unitary ensembles.
* [Forrester, Rahman and Shen](https://arxiv.org/abs/2603.22974) use scalar differential equations for edge density expansions. A density can check a derivative of the mean count. The higher signed coefficients need additional information. [Liu, Mao and Zhang](https://arxiv.org/abs/2609.39169) study extreme eigenvalue expansions for unitary ensembles. The [Alexander–Bornemann implementation](https://github.com/Frederik-Alexander/twclosure/blob/58c9cb759814ebc0a9fbf0b0dc9fd1fc8ed977e5/examples/06_lue_to_loe.ipynb) states the assumptions (4.9) and (4.17) in the orthogonal step. The notebook source was inspected without executing it.

The items needing further independent review are the sharpness at every order, particularly (7), the uniformity of (8) and the reduction to the one integrated value. The latter uses exact decaying solutions and the specified multiplier. The present analysis neither proves the shared algebraic reduction nor replaces a proof of (2) outside its cited range. No priority claim. None of the new analytic estimates is formalized in Lean.
