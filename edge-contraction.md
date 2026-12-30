# A global Wishart density bound without dividing by the left tail

**Candidate hand proof · 30 December 2026**

[Normalized PCA consequence](edge-sign-profile.md) · [Earlier relative proof](edge-global.md) · [Signed series](edge-ordered.md) · [Checks](check_sign_profile.py)

The [fixed-half-line estimates](edge-entire.md) do not by themselves justify using a lower endpoint that depends on the dimensions. We need a density bound on the **whole line** to replace the first conditional sign coefficient by a Tracy–Widom profile. Here is a separate absolute comparison. It uses the small determinant of a perturbed positive contraction, with a bound that still works if that contraction has an eigenvalue equal to one.

## 1. Target and inputs

Let $L$ be the top root of the unscaled Gram matrix of an $n\times p$ array of independent standard real normals, with $p/n$ bounded above and away from zero. Write $u=\sqrt{n-1/2}$, $v=\sqrt{p-1/2}$, $\mu=(u+v)^2$, $\sigma=(u+v)(1/u+1/v)^{1/3}$,
$$
H(s)=\Pr(L\le\mu+\sigma s),\qquad h_0=(1/u+1/v)^{4/3}/4 .
$$
For the real Tracy–Widom CDF $F_1$ and each fixed integer $j\ge0$, the claim is
$$
\sup_{s\in\mathbb R}|H^{(j)}(s)-F_1^{(j)}(s)|=O_j(h_0)=O_j(n^{-2/3}).
\tag{1}
$$
This removes the arbitrarily small exponent loss in the derivative line of [the global estimate (1)](edge-global.md#1-statements). No relative comparison follows from this argument.

Transpose first to $n\ge p$. Use the standardized profiles $f,q$ of [the wave proof](wave-branch.md#1-statement) with $N=p$. The inputs are the [ordered formula (3)](edge-ordered.md#1-selecting-ordered-levels) and its [kernel identity (7)](edge-ordered.md#3-a-telescoping-derivative), the [wave comparison](wave-branch.md#4-recovering-a-wave-from-one-positive-tilt) and the [identification at leading order](edge-entire.md#2-analytic-estimates-before-changing-parameters). These apply for both parities, including $n=p$. On $s\ge0$ use the fixed-half-line proof with lower endpoint zero, count zero and order zero. The only task is $s<0$.

## 2. A signed analytic function and a determinant bound

For real $s$ and smooth complex profiles $f,q$ on $[s,\infty)$ with exponential decay at least $e^{-x}$ for the profiles and derivatives used, let $G(f,q)$ be the ordered series at weight one. Its degree $k$ term is $2^{-k}$ times the integral over $x_1>\ldots>x_k>s$ of the Pfaffian with kernel
$$
D=f'\diamond q-q\diamond f',\qquad
(u\diamond v)(x,y)=\int_0^\infty u(x+t)v(y+t)\,dt .
$$
For odd $k$ add the last column $-f$ and opposite row. The empty term is one. On bounded sets of the profiles and first derivatives in this decay norm the terms are at most $C_s^k/\lfloor k/2\rfloor!$ by the ordered volume and number of pairings. Thus $G$ is analytic along complex polynomial families of profiles, also at zeros. For the finite profiles it is $H(s)$ when the physical threshold is positive. For $f=q=a=\operatorname{Ai}$ it is $F_1(s)$.

Put $Tu(x)=\int_x^\infty u(t)\,dt$. Integration by parts gives
$$
B(x,y)=\tfrac12\int_y^\infty D(x,t)\,dt
=\tfrac12(q\diamond f+f\diamond q-f\otimes Tq)(x,y).
$$
On $\mathcal H=L^2([s,\infty),e^{x_+}dx)\oplus\mathbb C$, $x_+=\max(x,0)$, use Lebesgue integration in the kernels and linear functionals, without conjugation. Then
$$
G(f,q)^2=\det M,\qquad
M=\begin{pmatrix}
I-B-f\otimes1/2&-B(\cdot,s)\\
(1-Tf)/2&1-Tf(s)/2
\end{pmatrix}.
\tag{2}
$$

**Check for arbitrary perturbations.** In finite rank write $D(x,y)=4b(x)^\top A b(y)$ with $A$ skew, $f=2b^\top c$, $m=\int_s^\infty b$, $H_b=\int_s^\infty(Tb)b^\top$, $J=2H_b-mm^\top$. Expand the integrand in basis minors. Integration gives the sum of products of matching even principal Pfaffians of
$$
U=\begin{pmatrix}A&-c\\c^\top&0\end{pmatrix},\qquad
V=\begin{pmatrix}J&m\\-m^\top&0\end{pmatrix}
$$
by [ordered integration and the block identity](edge-ordered.md#1-selecting-ordered-levels). The square is $\det(I-UV)$. Conversely the cyclic determinant identity writes $\det M$ as the determinant of
$$
\begin{pmatrix}
I-2AH_b-cm^\top&-2Am\\
m^\top/2-c^\top H_b&1-c^\top m
\end{pmatrix}.
$$
Subtract the last column times $m^\top/2$ from the other columns. Halving the last column and doubling the last row gives $I-UV$. For general profiles approximate $D$ by finite sums in the translation integral, pairing the two terms to preserve skewness. Truncate and use Riemann sums at mesh at most one. For each fixed $s$ the approximants have a common bound $C_s e^{-x-y}$ and converge pointwise, so the signed series converges by domination. They also converge as integrals of tensor products in the product of the two weighted vector norms, by continuity of translations and exponential decay. Taking a primitive on the second factor maps these tensors continuously to trace class kernels and to the endpoint column since $\|Tv\|_\infty\le\sqrt{1+|s|}\,\|v\|_{L^2(e^{x_+}dx)}$ for $s<0$. This proves (2). In particular it holds for the entire complex disks used below. Merely bounding the difference of two squared probabilities could lose a square root in the rate.

**Contraction estimate.** Suppose $0\le P\le I$ is trace class, $W$ trace class and $R$ has rank at most $k$. Then
$$
|\det(I-P+W+R)|\le
\exp(-\operatorname{tr}P+e\|W\|_1)
(1+e\|W+R\|)^k .
\tag{3}
$$
The unmarked norm is operator norm. In finite dimension diagonalize $P$ with eigenvalues $p_i$. In the principal minor expansion in $Z=W+R$, a minor of size $j$ has multiplier $\prod_{i\text{ omitted}}(1-p_i)\le e^{-\operatorname{tr}P+j}$. The sum of absolute principal minors of size $j$ is at most the trace norm of $\bigwedge^j Z$ by taking the diagonal in that basis. This gives $e^{-\operatorname{tr}P}\prod_i(1+e\,s_i(Z))$ with singular values in decreasing order. For $i>k$ use $s_i(Z)\le s_{i-k}(W)$ by rank approximation, giving (3). Finite compressions converging in trace norm prove the general case. This is an elementary variant of the exterior-power determinant bounds used in [Bornemann's quadrature analysis](https://arxiv.org/abs/0804.2543).

## 3. Perturbing the two profiles on a moving interval

Write $s=-r$, $r\ge0$, $\ell=1+r$. On the interval $[s,0]$ take $P$ to be the compression of the Airy kernel $a\diamond a$ and extend by zero on the rest of $\mathcal H$. The space has unweighted norm there. The full-line Airy transform is an isometry by its Fourier multiplier of modulus one, so this is a positive contraction. Moreover
$$
\operatorname{tr} P=\int_{-r}^0\big(a'(x)^2-x a(x)^2\big)\,dx
\ \ge\ c r^{3/2}-C.
$$
Indeed the diagonal integral $\int_x^\infty a^2$ equals the integrand by the Airy equation, and it is asymptotic to $\sqrt{-x}/\pi$ on the left by the [oscillatory Airy formulas](https://dlmf.nist.gov/9.7). The factor $a(x+t)$ for $x\in[s,0]$, $t\ge0$ thus has Hilbert–Schmidt norm $O(\ell^{3/4})$. On $x\ge0$ the analogous norm is $O(1)$ even after multiplying by $e^{x/2}$. The same bounds hold with the reciprocal weight for an input factor.

Consequently, in $M(a,a)$ the part of $a\diamond a$ outside the square $[s,0]^2$ has trace norm $O(\ell^{3/4})$. Each of its three blocks has at least one positive-axis factor. The remaining terms aside from $I-P$ have bounded rank and polynomial norm in $\ell$, since they are single tensors, a row or a column. The sign of $P$ in (2) is essential.

For any pair $b=(b_1,b_2)$ let $b^{[i]}=(\partial_x^i b_1,\partial_x^i b_2)$. Put $A=(a,a)$ and $V=(f,q)$ for the finite profiles. For any fixed $K>0$, whenever $0\le r\le K(\log n)^{2/3}$, each component of
$$
A^{[i]},\qquad h_0^{-1}(V-A)^{[i]}\qquad(0\le i\le j+1)
$$
is bounded by $C_j\ell^{C_j}$ on $[s,0]$ and $C_j e^{-x}$ on the positive axis. For the first component this is the [polynomial energy estimate](wave-branch.md#4-recovering-a-wave-from-one-positive-tilt) through order zero on $[-1/(2h_0),0]$, after determining the scalar. The equation there and its differentiated versions give polynomial bounds for the derivative errors, since $1+\tau h_0 x\ge1/2$ and the residual is $h_0$ times a polynomial bound. The multiplier in (10) of that proof gives the same estimate for the second component. This is the only use of a moving wave estimate.

Apply (2) to the pair
$$
B_{t,z}=\sum_{i=0}^j\frac{t^i}{i!}
\left(A^{[i]}+z h_0^{-1}(V-A)^{[i]}\right).
$$
On $|t|,|z|\le c_j\ell^{-C'_j}$, for sufficiently large fixed $C'_j$, the change in the two diamond terms from the Airy ones has trace norm at most one. Indeed each changed product includes a factor with Hilbert–Schmidt norm at most $(|t|+|z|)$ times a polynomial in $\ell$, by integrating the preceding bounds over $x\ge s,t'\ge0$ at argument $x+t'$. All row, column and tensor terms still have polynomial norm and bounded total rank. Thus in (3) the cost $\|W\|_1=O(1+\ell^{3/4})$ is smaller than the trace gain. By (2)–(3),
$$
|G(B_{t,z})|\le C_j e^{-c r^{3/2}} .
$$
The constant can absorb any fixed power of $\ell$ after decreasing $c$.

Translation of both profiles by $t$ translates the cut by $t$ in the ordered integral. The degree-$j$ Taylor polynomial used here therefore has exactly the same derivatives through $j$ at zero as a real translation, by termwise differentiation at fixed $s$. This needs smoothness on a neighborhood of the half-line, which holds in this window. Cauchy's formula in the two disk variables bounds $\partial_z\partial_t^j G$ at $t=0$, $0\le z\le h_0$, by a polynomial in $\ell$ times $C_j e^{-c r^{3/2}}$, since $h_0$ is eventually below half the disk radius. Integrating in $z$ gives
$$
|H^{(j)}(-r)-F_1^{(j)}(-r)|\le C_j h_0 e^{-c_j' r^{3/2}},
\qquad 0\le r\le K(\log n)^{2/3}.
\tag{4}
$$
With $z=0$ alone the same argument gives $|F_1^{(j)}(-r)|\le C_j e^{-c_j' r^{3/2}}$ for every $r$. No Airy inverse or negative-axis Painlevé estimate enters this argument.

## 4. Beyond the window

For any prescribed $D$ choose $K$ so large that $H(-K(\log n)^{2/3})=O(n^{-D})$ by (4) with $j=0$. Farther left use monotonicity of the CDF. To control derivatives as well, condition on the Gaussian array divided by its Frobenius norm. Then $L=R Z$ with $1/\min(n,p)\le R\le1$ and $Z\sim\chi^2_{np}$ independent of $R$. Every fixed derivative of the gamma CDF is bounded independently of large $n,p$. For order $k\ge1$ differentiate the density $k-1$ times. It gives a fixed linear combination of chi-square densities with degrees $np-2i$, $0\le i<k$, by the gamma recurrence. The modes are bounded by Stirling's formula and the zero extensions are smooth to that order. Thus $\|H^{(k)}\|_\infty=O_k(n^{4k/3})$ by the chain rule.

Use the $j$th backward difference with step $n^{-B}$ divided by the step to power $j$. Its magnitude on the remaining left tail is $O_j(n^{Bj-D})$ and its error is $O_j(n^{-B+4(j+1)/3})$ by the fundamental theorem of calculus. Choose $B>2+4(j+1)/3$ and then $D>Bj+2$. This proves (1), including thresholds outside the physical support. The argument uses positivity and monotonicity of the largest-root CDF only in this last step.

**Checks and scope.** [Exact tests](check_sign_profile.py) compare the block determinant before the shear with the square of a separately integrated ordered series for 80 rational skew inputs, of which 20 gave a negative signed sum. Another 80 principal-minor expansions include unit eigenvalues and nonsymmetric perturbations. The checks test finite identities. The analytic passage uses the displayed bounds. [Ma's rate](https://arxiv.org/pdf/1203.0839#page=4) is stated with a fixed lower endpoint. This proof aims at absolute CDF and derivative errors and uses the [Laguerre input](wave-branch.md) at the same half-unit centering. The earlier [relative estimate](edge-wave.md#4-checking-the-left-endpoint-uniformly) gives more information about small tail probabilities. The contraction bound here is too weak to imply that result.
