# A single Laguerre wave for both Wishart gap probabilities

**Hand proof · 30 December 2026**

[Soft-edge expansion](edge-wave.md) · [Earlier matrix reduction](edge-global.md) · [Rational tests](check_wave.py) · [Quadrature](wave_test.py)

The purpose is to check parity and the square case without transferring a small absolute error into a small tail probability. We start again from the finite ordered density. A derivative in a pair of Laguerre functions cancels exactly, before taking a limit. The calculation also keeps the probability of **one** root above the threshold, which is needed for comparison with [Bornemann's expansion hypothesis (4.9)](https://arxiv.org/pdf/2403.07628#page=29).

**Independent calculation.** [The ordered proof](edge-ordered.md) uses a tridiagonal inverse and integrates by parts on $x b_i$ in a shifted basis, which covers square shape directly. Its telescoping translation identity gives the same skew kernel.

## 1. Statement

Let $n\ge N\ge2$ be the dimensions of a standard real Gaussian matrix, $\alpha=n-N-1$ and $t>0$. Count eigenvalues of its unscaled $N\times N$ Gram matrix above $t$ and denote this number by $K$. With sign $\delta=1$ or $-1$ define
$$
E_\delta(t)=\Pr(K=0)+(1-\delta)\Pr(K=1).
$$
Thus $E_+$ is the largest-root CDF. $E_-$ can exceed one. These signs label the two combinations in [Bornemann (4.6)](https://arxiv.org/pdf/2403.07628#page=28). They have no connection to randomizing the signs of data.

For $x>0$ put
$$
\begin{aligned}
C&=(-1)^{N-1}2^{-1-\alpha/2}
      \frac{\Gamma((N+1)/2)}{\Gamma(n/2)},\\
y(x)&=x^{\alpha/2}e^{-x/2}L_{N-1}^{\alpha+1}(x),\qquad V(x)=2C y(x),\\
W(x)&=\frac{n+N-1-((n-N)^2-1)/x}
 {4\Gamma((N+1)/2)\Gamma((n+1)/2)/[\Gamma(N/2)\Gamma(n/2)]}.
\end{aligned}
\tag{1}
$$
Use the ordinary generalized Laguerre polynomial, $L_j^d(0)=\binom{j+d}{j}$. Let $Tf(x)=\int_x^\infty f(u)\,du$, $(f\diamond g)(x,z)=\int_0^\infty f(x+r)g(z+r)\,dr$, and $f\otimes g$ denote the kernel $f(x)g(z)$. Define
$$
B=\tfrac12\left[(WV)\diamond V+V\diamond(WV)-V\otimes T(WV)\right].
\tag{2}
$$

**Finite identity.** On $[t,\infty)$ with Lebesgue integrals and a scalar last coordinate,
$$
E_\delta(t)^2=
\det\begin{pmatrix}
I-B-\frac{\delta}2 V\otimes1&-B(\cdot,t)\\
\frac12(1-\delta TV)&1-\frac{\delta}2 TV(t)
\end{pmatrix}.
\tag{3}
$$
The lower left entry is a functional. The perturbation of the identity has finite rank. One may use $L^2([t,\infty),e^{\epsilon x}\,dx)\oplus\mathbb R$ for $0<\epsilon<1$, so constants act continuously. After rescaling $x=\mu+\sigma s$, $\sigma>0$, use the new threshold, $V_s=\sigma V(\mu+\sigma s)$ and $W_s=W(\mu+\sigma s)$ in (2)–(3). Indeed $B$ acquires factor $\sigma$ and $TV$ is unchanged at corresponding points, by the change of variables acting on densities in the first space. In scaled variables the weight exponent can be any positive number less than $\sigma$.

## 2. A skew inverse without a parity assumption

For now let $\alpha>0$ be real. Take the column $b$ with entries $b_i(x)=w(x)L_i^\alpha(x)$, $w(x)=x^{\alpha/2}e^{-x/2}$, $0\le i<N$. The ordered LOE density is proportional up to a fixed sign to the determinant of these columns, by the Vandermonde formula. Define
$$
a=\int_0^\infty b(x)\,dx,\qquad
J=\tfrac12\iint_{(0,\infty)^2}\mathrm{sgn}(x-z)b(x)b(z)^\top\,dx\,dz,\qquad e=(1,\ldots,1)^\top .
$$
Use $h_i=\Gamma(i+\alpha+1)/i!$, $A_{ij}=\mathrm{sgn}(i-j)/(2h_{\max(i,j)})$, $\kappa=N/(2h_{N-1})$. We need
$$
A b=-\operatorname{diag}(1/h_i)b'+\kappa e F,\qquad
F(x)=w(x)L_N^{\alpha-1}(x)/x.
\tag{4}
$$
For details, write $P_i=L_i^\alpha$. Then $P_i'=-\sum_{j<i}P_j$, $y=\sum_{j<N}b_j$ and
$$
N L_N^{\alpha-1}=\alpha P_{N-1}-x\sum_{j<N}P_j,\qquad
\frac{P_{k+1}/h_{k+1}-P_k/h_k}{x}
=-\frac{\sum_{j\le k}P_j}{(k+1+\alpha)h_k}.
$$
These follow by comparing polynomial coefficients. Divide the right side of (4) by $w$. Row $i$ is
$$
\frac{P_i/2+\sum_{j<i}P_j}{h_i}
-\frac{\sum_{j<N}P_j}{2h_{N-1}}
+\frac{\alpha}{2x}(P_{N-1}/h_{N-1}-P_i/h_i).
$$
Telescope the last term using $\alpha/[(k+1+\alpha)h_k]=1/h_k-1/h_{k+1}$. The coefficient of $P_j$ is $1/(2h_i)$ for $j<i$, zero for $j=i$, and $-1/(2h_j)$ for $j>i$.

Integrate (4) against $(a/2-Tb(x))^\top$. Its derivative is $b(x)^\top$, the boundary terms vanish and $\int b_i b_j=h_i1_{\{i=j\}}$. Consequently
$$
AJ=I+e r^\top
$$
for some row $r^\top$. Also $Aa=\kappa e\int F$. These facts determine the inverses.

* For even $N$, the rank of the skew $A$ is at least $N-1$, hence $N$. The difference $AJA-A=e r^\top A$ is skew with rank at most one, so vanishes. Thus $A=J^{-1}$. Set $c=-Aa/2$.
* For odd $N$, $a^\top e\ne0$ as computed below. Hence skewness and $Aa\parallel e$ imply $Aa=0$. Multiplying $AJ$ by $a^\top$ gives $AJ=I-ca^\top$ with $c=e/(a^\top e)$. Then $JAJ-J=-Jca^\top$ is skew of rank at most one, giving $Jc=0$. Direct multiplication gives
$$
\begin{pmatrix}J&a\\-a^\top&0\end{pmatrix}^{-1}
=\begin{pmatrix}A&-c\\c^\top&0\end{pmatrix}.
$$

In both cases $c=C e$. For even $N$ use $\int F=2^{\alpha/2}\Gamma((N+\alpha)/2)/\Gamma(1+N/2)$ and gamma duplication. For odd $N$ use
$$
a^\top e=\int y=
2^{1+\alpha/2}\Gamma((N+\alpha+1)/2)/\Gamma((N+1)/2).
$$
The generating functions for these two integrals are $2^d\Gamma(d)(1-z^2)^{-d}$ with $d=\alpha/2,1+\alpha/2$, taking the coefficients at $N,N-1$ respectively. This follows by integrating the Laguerre generating function for small $z$.

**Check at the boundary.** The inverse identities, $Aa=-2c$ in the even case, and the formula for $c$ extend analytically to $\alpha>-2$ for $N\ge2$. The ordered integrals for $a,J$ are analytic there by local domination. The off-diagonal entries of $A$ use only $h_j$ with $j\ge1$. The inverse claims extend as identities of products. In particular this covers $n=N$ and $n=N+1$. The plain integral of $F$ at $\alpha=0$ would lose the endpoint contribution described in [the earlier check](edge-global.md#3-extending-the-kernel-comparison-left-of-zero). We never extend that integration by parts across zero. Formula (4) at positive arguments extends, interpreting $1/h_0=0$ at $\alpha=-1$.

## 3. Separating zero and one exceedances

Define the upper-region moments
$$
m=\int_t^\infty b,\quad H=\int_t^\infty (Tb)b^\top,\quad
J_h=H-mm^\top/2 .
$$
Indeed $H+H^\top=mm^\top$, so $J_h$ is $J$ restricted to two upper variables. The contribution with exactly one upper variable is $(ma^\top-am^\top)/2$.

Write $\mathcal J=J$ for even $N$, or the bordered matrix from Section 2 for odd $N$. Let $U=[I\;\;a/2]$ in the even case. In the odd case append a last row $(0,\ldots,0,1)$ to this $U$. In either case
$$
U^\top\mathcal J^{-1}U=
\mathcal A=\begin{pmatrix}A&-c\\c^\top&0\end{pmatrix}.
$$
For scalars $u,v$ let
$$
L(u,v)=
\frac{\operatorname{Pf}\left(\mathcal J-U
\begin{pmatrix}uJ_h&v m\\-v m^\top&0\end{pmatrix} U^\top\right)}
{\operatorname{Pf}(\mathcal J)}.
$$
By [de Bruijn's ordered determinant formula](https://pure.tue.nl/ws/files/1920642/597510.pdf) in its even and bordered forms,
$$
\mathbb E z^K=L(1-z^2,1-z).
$$
In fact weighting each column by $z$ above $t$ multiplies the upper-upper moments by $z^2$, the cross moments by $z$, and the upper part of the border by $z$. The constant factors in the sign convention for $J$ cancel in the ratio. This also follows by expanding the Pfaffian in pairings and sorting the integration variables. The Pfaffian of the ordered sign matrix with all upper entries equal to one, bordering by ones for odd size, is one by first-row expansion.

For fixed $u$, $L(u,v)$ is affine in $v$, since the perturbation there is a single wedge and its exterior square is zero. At $z=0$ the derivative of $1-z^2$ vanishes. Hence $E_+=L(1,1)$ and $E_-=L(1,-1)$. The parity expectation at $z=-1$ would instead give $L(0,2)$. Squaring and using the rectangular determinant identity gives
$$
E_\delta^2=\det\left(I-\mathcal A
\begin{pmatrix}J_h&\delta m\\-\delta m^\top&0\end{pmatrix}\right).
$$
Make the unit-determinant input change $(x,z)\mapsto(x,z+\delta m^\top x/2)$, then conjugate by $\operatorname{diag}(I,\delta)$. The result is
$$
E_\delta^2=\det
\begin{pmatrix}
I-AH-\delta c m^\top & -A m\\
m^\top/2-\delta c^\top H&1-\delta c^\top m
\end{pmatrix}.
\tag{5}
$$
This is (3) if $V=2 b^\top c$ and $B(x,z)=b(x)^\top A(Tb)(z)$. Indeed restrict the operator to the span of the $b_i$ and the scalar coordinate, which contains the range of its difference from identity. The next step checks (2) for this $B$.

## 4. Cancellation of the extra derivative

Put $Q(x,z)=\sum_{i<N}b_i(x)b_i(z)/h_i$. From (4),
$$
b(x)^\top A b(z)=-\partial_z Q(x,z)+\kappa y(x)F(z).
$$
Use skewness, then integrate the resulting identity for $(\partial_x+\partial_z)Q$ toward infinity. Integrating the displayed identity in $z$ as well gives
$$
Q=-\kappa(y\diamond F+F\diamond y),\qquad
B=Q+\kappa y\otimes TF .
$$
A second Laguerre identity, $(N+\alpha)P_{N-1}=(\alpha+1)L_{N-1}^{\alpha+1}+x(L_{N-1}^{\alpha+1})'$, gives
$$
N(N+\alpha)F=\alpha y'-\tfrac12\left[2N+\alpha-\alpha(\alpha+2)/x\right]y.
$$
The $y'$ term drops out **exactly** because $y'\diamond y+y\diamond y'=-y\otimes y$ and $Ty'=-y$. The remaining multiplier of the square bracket in $W$ is $\kappa/[4N(N+\alpha)C^2]$. Gamma duplication gives (1). This proves the claimed finite identity with no regularized determinant or inverse on an infinite interval.

## 5. What is inherited

[Adler, Forrester, Nagao and van Moerbeke](https://arxiv.org/pdf/solv-int/9907001#page=15) and [Forrester and Mays](https://arxiv.org/abs/0809.5116) treat odd orthogonal ensembles. [Widom](https://arxiv.org/pdf/solv-int/9804005#page=12) handles the Laguerre endpoint by continuation. [Bornemann, Section 3.3, especially (3.5)](https://arxiv.org/pdf/2503.12644#page=11) already unifies the two parities of the level density. His wave functions are the input to the [expansion argument](edge-wave.md). The point of the calculation here is a direct identity for both gap combinations from one wave, including the off-diagonal kernel and border. No priority claim is made.
