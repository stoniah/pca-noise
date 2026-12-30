# An ordered Pfaffian series for the complete edge count

**Candidate hand proof · 30 December 2026**

[Earlier determinant](edge-count.md) · [Uniform wave estimate](wave-branch.md) · [Consequence for the full count law](edge-entire.md) · [Attribution and second proof](edge-alternating.md) · [Exact tests](check_ordered.py) · [Numerical tests](ordered_test.py)

The earlier calculation squared an auxiliary generating function. That is inconvenient for complex parameters where the limiting function can vanish. Here the coefficients of the unsquared function are signed integrals. We derive the finite identity in a different basis and check its signs before any asymptotic approximation.

[Lean verification](formalization.md#signs) covers the finite product in (1), its subset expansion and the crossing signs in the proof of (3). The determinant and Pfaffian steps remain hand arguments.

## 1. Selecting ordered levels

Suppose $X_1>\ldots>X_N$ have density proportional to $\det[b(X_1),\ldots,b(X_N)]$ on this chamber. Take integrable real entries with a nonzero normalizing integral and constant determinant sign. At a cut $s$, write $K=\#\{X_i>s\}$. Define [Bornemann's auxiliary combination](https://arxiv.org/pdf/2506.18673#page=12) with signed variable $w$ by
$$
G(s,w)=\mathbb E[(1-w^2)^{\lfloor K/2\rfloor}(1-w)^{K\bmod 2}]
      =\mathbb E\prod_{j=1}^K (1+(-1)^j w).
\tag{1}
$$
This last product is useful because selecting a term at rank $j$ contributes the sign needed to move the column to the front.

Let $a=\int b(x)\,dx$, $u\wedge v=uv^\top-vu^\top$ and
$$
J=\int_{x>y} b(x)\wedge b(y)\,dx\,dy,\qquad
\widehat J=
\begin{cases}
J & N\text{ even},\\
\begin{pmatrix}J&a\\-a^\top&0\end{pmatrix}& N\text{ odd}.
\end{cases}
$$
Here $J$ is **twice** the skew matrix in [the earlier proof](wave-gap.md#2-a-skew-inverse-without-a-parity-assumption). Write $v(x)=b(x)$ and $e=a$ for even $N$. For odd $N$, append a zero to $b(x)$ to form $v(x)$ and take $e$ to be the new unit coordinate. Define
$$
D(x,y)=4v(x)^\top\widehat J^{-1}v(y),\qquad
f(x)=-2v(x)^\top\widehat J^{-1}e .
\tag{2}
$$
For $m$ ordered arguments let $\mathcal P_m(D,f)$ be the Pfaffian of $[D(x_i,x_j)]_{i,j=1}^m$, appending a final column $-f(x_i)$ and the opposite row if $m$ is odd. The empty value is one. Then
$$
G(s,w)=\sum_{m=0}^\infty (w/2)^m
\int_{x_1>\ldots>x_m>s}\mathcal P_m(D,f)\,dx_1\cdots dx_m .
\tag{3}
$$
The series stops at $N$ here. In particular its first nonconstant coefficient is $-\int_s^\infty f/2$. Reversing the chamber also changes the two-point sign.

**Proof.** In a contribution from $j_1<\cdots<j_m\le K$, move the chosen columns to the front in order. The permutation sign is $(-1)^{\sum j_i-m(m+1)/2}$. Multiplying by the sign from (1) leaves $(-1)^{m(m+1)/2}$. Summing all interlacings leaves two ordered chambers, one for the chosen values above $s$ and one for the remaining values on the entire support. Ties are null.

By [de Bruijn's integration formula](https://pure.tue.nl/ws/files/1920642/597510.pdf) the normalizer is $\operatorname{Pf}\widehat J$. In exterior notation, integrating an ordered list of $2l$ remaining columns gives $J^l/l!$ with wedge powers, and an odd list of $2l+1$ gives the same expression wedged with $a$. Indeed sorting the variables in the expansion gives the Pfaffian of the sign matrix with all strict upper entries one, including the border. This Pfaffian is one by first-row expansion.

Put $2r=m+(m\bmod 2)$ and let $P$ have the chosen $v$ columns, with $e$ appended exactly when $m$ is odd. If $\widehat J$ has size $2L$, the integrated determinant divided by the normalizer is
$$
\frac{[P_1\wedge\cdots\wedge P_{2r}\wedge \widehat J^{L-r}/(L-r)!]_{\rm top}}
{\operatorname{Pf}\widehat J}
=(-1)^r\operatorname{Pf}(P^\top\widehat J^{-1}P).
\tag{4}
$$
For odd $N$ and odd $m$ the last unit column moves past an even number of remaining columns. For odd $N$ and even $m$ exactly one $a\wedge e$ comes from the power of $\widehat J$. For even $N$ and odd $m$ the appended $a$ also moves past an even number. These explain the three border cases. To verify (4), change basis to a direct sum of standard skew pairs with upper entry one. By alternation test lists of basis vectors. Both sides vanish unless complete pairs are present. On ordered pairs the inverse contributes $(-1)^r$, canceled by the displayed sign.

Now $r$ and $m(m+1)/2$ have the same parity. Pulling out $1/2$ per chosen column and matching row in the final Pfaffian gives (3). For $m>N$ the chosen vectors are dependent, which gives zero without (4). In particular (3) fixes the square-root sign at every complex parameter.

**Check against the squared determinant.** For finite data put $A$ equal to the first $N$ rows and columns of $\widehat J^{-1}$ and $-c$ equal to the first $N$ entries of $\widehat J^{-1}e$. Write $J_s,a_s$ for the moments restricted to $(s,\infty)$. Put
$$
U=\begin{pmatrix}w^2 A&-wc\\wc^\top&0\end{pmatrix},\qquad
V=\begin{pmatrix}J_s&a_s\\-a_s^\top&0\end{pmatrix}.
$$
Expanding the integrand in basis minors and integrating those determinants as above gives the sum of $\operatorname{Pf}U_I\operatorname{Pf}V_I$ over even index sets, including the empty set. Squaring gives $\det(I-UV)$ by the [block Pfaffian identity](edge-contour.md#3-scalar-integral-for-each-count-coefficient). Redistribute the factor two by $U\mapsto TUT$, $V\mapsto T^{-1}VT^{-1}$ with $T=\operatorname{diag}(\sqrt2 I,1/\sqrt2)$. This gives exactly the skew matrices in [the determinant reduction](edge-linear.md#2-a-functional-of-skew-data) with $D_*=w^2D$ and border $wf$. This check does not require invertibility of $U$ or $V$.

## 2. A tridiagonal inverse down to the integrability endpoint

For the Laguerre orthogonal ensemble (LOE), take $N\ge2$ levels on the positive half-line, $n>N-1$ real, $d=n-N$, $\eta=(d+1)/2$. The weight is $x^{\eta-1}e^{-x/2}$ and the Vandermonde has power one. Use the basis
$$
b_i(x)=x^{\eta-1}e^{-x/2}L_i^d(x),\qquad
h_i=\Gamma(i+d+1)/i!,\qquad 0\le i<N .
$$
The shift of polynomial parameter from [the previous basis](wave-gap.md#2-a-skew-inverse-without-a-parity-assumption) is essential. The weight for orthogonality is now $x$ times the squared weight. We have
$$
A_{i,i-1}=-A_{i-1,i}=\frac{i}{4h_{i-1}}\quad(1\le i<N),\qquad
c=C e_{N-1},\qquad C=(-1)^{N-1}2^{-\eta}\frac{\Gamma((N+1)/2)}{\Gamma(n/2)},
\tag{5}
$$
with all other entries of $A$ zero.

In fact the Laguerre recurrences give
$$
2(xb_i)'=(i+1)b_{i+1}-(i+d)b_{i-1},\qquad b_{-1}=0 .
$$
Use only rows $i<N-1$, writing $(xb_i)'=(Sb)_i$. The endpoint $xb_i$ vanishes even for $-1<d<0$. Integrating by parts against $\int \operatorname{sgn}(x-y)b(y)^\top\,dy$ gives $(SJ)_{ij}=-2h_i\delta_{ij}$, while $Sa=0$. Thus the first $N-1$ rows of the inverse are $-S_{i,\cdot}/(2h_i)$ with a zero border when needed. Skewness fills the leading block. For even $N$, $-c=Aa$. For odd $N$, the last row of the inverse paired with the last column of $\widehat J$ gives $C a_{N-1}=1$. Finally
$$
\sum_{i\ge0}a_i z^i=2^\eta\Gamma(\eta)(1-z^2)^{-\eta}
$$
by the Laguerre generating function. For even $N$ this yields $C=-(N-1)a_{N-2}/(4h_{N-2})$. Duplication gives (5) in both cases. This uses no integration by parts on the unmultiplied singular wave.

## 3. A telescoping derivative

Let $f=2C b_{N-1}$, $\ell=n+N-1$, $\kappa=d^2-1$ and
$$
B=\frac{4\Gamma((N+1)/2)\Gamma((n+1)/2)}{\Gamma(N/2)\Gamma(n/2)},\qquad
q(x)=\frac{\ell-\kappa/x}{B}\,f(x).
$$
For functions write $g\wedge h=g(x)h(y)-h(x)g(y)$. By (5) the kernel (2) is
$$
D=\sum_{i=1}^{N-1}\frac{i}{h_{i-1}}\,b_i\wedge b_{i-1}.
$$
With $E_i(x)=(2i+d+1-\kappa/x)b_i(x)$ one has
$$
\frac{E_i\wedge b_i'}{2h_i}
-\frac{E_{i-1}\wedge b_{i-1}'}{2h_{i-1}}
=\frac{i}{h_{i-1}}\left(b_i'\wedge b_{i-1}+b_i\wedge b_{i-1}'\right).
\tag{6}
$$
To verify this directly put $a=i+d$, $l=2i+d$, $Y=b_i$, $Z=b_{i-1}$. Then
$$
2Y'=-Y+(l-1)Y/x-2aZ/x,\qquad
2Z'=Z-(l+1)Z/x+2iY/x .
$$
After rearrangement (6) requires $i(E_i+2a Z)\wedge(2Y')=a(E_{i-1}+2i Y)\wedge(2Z')$. In the ordered six wedge coordinates $12,13,14,23,24,34$ of $(Y,Z,Y/x,Z/x)$ the two sides each have coefficients
$$
2ia\,(1,\ 2i,\ -(l+1),\ l-1,\ -2a,\ \kappa).
$$
Here $l^2-1-\kappa=4ia$. The identity works even if these functions are dependent. Now $E_0=-2(d+1)b_0'$ and $4C^2=B/(2h_{N-1})$. Summing gives
$$
(\partial_x+\partial_y)D=q\wedge f',\qquad
D(x,y)=\int_0^\infty(f'\wedge q)(x+r,y+r)\,dr .
\tag{7}
$$
The second equality follows by decay on simultaneous translation. This checks directly the skew kernel shared by the two linear form calculations. Affine change of variables in (3) multiplies $f,q$ by the scale and $D$ by its square. Thus (7) holds in standardized variables with the same conventions.

## 4. Which signs and methods have precedents?

* Even and odd de Bruijn integrals, Pfaffian minors and classical skew kernels are established tools. See [Okada](https://arxiv.org/abs/1706.01029), [Adler, Forrester, Nagao and van Moerbeke](https://arxiv.org/abs/solv-int/9907001) and [Forrester and Mays](https://arxiv.org/abs/0809.5116). In particular [Bornemann II, Theorem 2.1 and Section 3](https://arxiv.org/pdf/2503.12644#page=7) already uses the adjacent-index differentiation rule and a tridiagonal skew matrix.
* The sign at a selected rank records the parity of the number of preceding levels. Compare the [spin observables in the real Ginibre literature](https://arxiv.org/pdf/2308.06841#page=3). Moving selected levels through a Vandermonde also relates these integrals to smaller ensembles with products of characteristic polynomials. [Borodin and Strahov, Theorem 1.2.1](https://arxiv.org/pdf/math-ph/0407065#page=2) give Pfaffian identities for such products. These are close precedents for the mechanism.
* The auxiliary combination itself is [Bornemann III (3.4)](https://arxiv.org/pdf/2506.18673#page=12). The [attribution audit](edge-alternating.md) derives the unsquared scalar series (3) directly from [Forrester and Rains (3.10)](https://arxiv.org/pdf/math-ph/0211041#page=11), de Bruijn integration and [Okada (3.5)](https://arxiv.org/pdf/1706.01029#page=9). Treat (3) as a corollary. The audit also identifies the adjacent basis via partial skew orthogonality. Compare the precise two-wave representation (7) at both parities separately. No priority claim.

## 5. Checks

Run `python3 -B check_ordered.py`. [The rational checks](check_ordered.py) use three different representations.

1. For sizes 2 through 7 on $N+4$ sites, enumerate all configurations with their Vandermonde weights. For each configuration enumerate every subset of ranks with its sign from (1). Compare with the contraction Pfaffians, also checking zero for overfilled subsets through size $N+2$. All 3,975 comparisons pass. Selecting the highest site alone or the two highest sites together gives strictly negative signed masses. Squaring would conceal some sign errors.
2. Compute the full skew integrals in monomials by $x=r(1+t), y=r(1-t)$, $0<t<1$. After antisymmetrization only odd powers of $t$ survive against $(1-t^2)^{\eta-1}$. Gamma and beta integrals and scaling out $2^\eta\Gamma(\eta)$ from the border allow exact rational calculations even at square shape. The 66 inverse and border checks cover $2\le N\le12$ and $d=0,1,2,3,10,31$.
3. Compare all six coefficients in (6) at 84 index and parameter pairs including fractional values and $d=-1$. This last check clears the norms first. The density interpretation requires $d>-1$. The [next proof](edge-entire.md) explains the use of continued coefficients below that endpoint. [A direct symplectic proof](edge-confluent.md#1-start-with-the-symplectic-integral) recovers the even terms from an integrable density throughout the symplectic range.

These are finite algebraic checks, without a formal verification of the full argument.
