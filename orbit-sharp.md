# Sharp variance after subtracting the quadratic pairs

**Hand proof · 30 December 2026**

[Parallel analysis](orbits.md) · [First projection and an independent order bound](orbit-proof.md) · [Whole CDF](orbit-cdf.md) · [Arithmetic certificate](check_orbit_sharp.py)

For entrywise sign flips, exactly how much variance can remain once we account for the overlaps of squared columns? There are two competitors. A pair of degree-four harmonics beats every interaction made from three or more degree-two harmonics.

## 1. Statement

Use $p$ independent uniform unit directions in $\mathbb R^n$, $n\ge4$, with lengths fixed as in [the main setup](orbits.md). Write $P$ for exhaustive independent coordinate-sign averaging in every column. Let $\Pi$ project onto the span of the unit quadratic pair kernels $K_2(U_j,U_k)$, $j<k$. For every centered square-integrable Gram function $f$,
$$
\|Pf\|_2^2\le
\frac{2}{n+2}\|\Pi f\|_2^2+
\frac{12}{(n+1)(n+6)}\|(I-\Pi)f\|_2^2.
\tag{1}
$$
Both constants are optimal with two positive lengths. On the sum of blocks with at least three active columns, each of degree two, the optimal squared-norm multiplier is
$$
\tau=\frac{8}{(n+2)(n+4)}.
\tag{2}
$$
Three positive lengths suffice to attain it.

For a centered threshold indicator, the variance of the residual after the projected pair sum is thus at most
$$
\frac{12}{(n+1)(n+6)}
\left(F(x)(1-F(x))-\sum_{j<k}a_{jk}(x)^2\right)
$$
with the coefficients of [the CDF expansion](orbit-cdf.md). This is a fixed-threshold bound. The supremum over thresholds needs a separate argument.

By [harmonic orthogonality and dimension counting](orbit-proof.md), odd degrees are killed, any degree at least four gives at most the second multiplier in (1), and the quadratic pairs give exactly the first multiplier. The second multiplier is attained by $K_4$. Since $\tau<12/((n+1)(n+6))$, it remains to prove (2).

## 2. Two diagonal projections in the same random basis

Realize degree two as the space $H$ of real symmetric traceless $n\times n$ matrices with Frobenius inner product. The isometry sends $B$ to $\sqrt{n(n+2)/2}\,x^\top Bx$ on the unit sphere. Let $D$ keep the diagonal, the action of sign averaging. Conjugate this orthogonal projection by the action $B\mapsto gBg^\top$ of a Haar orthogonal matrix, giving $D_g$. Write
$$
A_k=\mathbb E_g D_g^{\otimes k},\qquad \Omega=\sum_a E_a\otimes E_a
$$
for any orthonormal basis $(E_a)$ of $H$. A common random basis matters here.

The invariant vector $\Omega$ has eigenvalue $2/(n+2)$ for $A_2$, since $(D_g\otimes D_g)\Omega$ represents the matrix of $D_g$ and its average is scalar of that size. Simply dropping all but two projections therefore loses an order in $n$. An invariant product of two disjoint pair kernels can have a nonzero contraction against $\Omega$ in the first two slots.

**Lemma.** On $\Omega^\perp$, $A_2\le\tau I$.

View $v\in H\otimes H$ as a bilinear form. Put $X=xx^\top-I/n$ for uniform $x$ on the sphere and let $B=B(x)\in H$ represent $v(X,\cdot)$. Define $h(x)=x^\top Bx=v(X,X)$. Then
$$
\mathbb E\|B\|_F^2=\frac{2\|v\|^2}{n(n+2)},\qquad
\mathbb E h=\frac{2\langle v,\Omega\rangle}{n(n+2)}.
$$
Both follow from the degree-two isometry. The diagonal projection uses the frame $g_i g_i^\top-I/n$ of the basis axes $g_i$. It is a Parseval frame on the traceless diagonal space in that basis. Sum squared coefficients in the two slots, separating the $n$ equal-axis terms from the $n(n-1)$ others. Conditional on $x$, a second distinct axis $y$ is uniform in $x^\perp$. Its sphere fourth moment gives
$$
\mathbb E[(y^\top By)^2\mid x]=
\frac{2\|B\|_F^2-4\|Bx\|^2+3h^2}{(n-1)(n+1)}.
$$
Indeed the compression to $x^\perp$ has trace $-h$ and squared norm $\|B\|_F^2-2\|Bx\|^2+h^2$. Thus
$$
\langle v,A_2v\rangle=
\frac{4\|v\|^2}{(n+1)(n+2)}
+\frac n{n+1}\left((n+4)\mathbb E h^2-4\mathbb E\|Bx\|^2\right).
\tag{3}
$$

The slot swap commutes with $A_2$. For antisymmetric $v$, $h=0$ suffices. For symmetric $v\perp\Omega$, the spherical gradient is $4(Bx-hx)$ and $h=h_2+h_4$ has only degrees two and four. The parenthesis in (3) becomes
$$
\sum_{l=2,4}\left(n-\frac{l(l+n-2)}4\right)\|h_l\|_2^2
\le \frac n2\|h_2\|_2^2.
$$
For the map $L:v\mapsto h$, the kernel of $LL^*$ is $((x^\top y)^2-1/n)^2$. Against $y^\top Zy$ for traceless $Z\in H$, the powers $0,2,4$ of $x^\top y$ give respectively $0$, $2/[n(n+2)]$ and $12/[n(n+2)(n+4)]$ times $x^\top Zx$, by spherical moments. Hence
$$
\|h_2\|_2^2\le\frac{8(n-2)}{n^2(n+2)(n+4)}\|v\|^2 .
$$
Substitution in (3) gives exactly the bound $\tau\|v\|^2$.

## 3. Why four invariant slots suffice

We claim $\|A_3\|=\tau$ on the **entire** three-slot space. Suppose there were an eigenvalue $\lambda>\tau$ with orthogonal eigenprojection $E$. Since $0\le A_3\le A_2\otimes I$, the lemma excludes an eigenspace perpendicular to $\Omega\otimes H$. Thus $EJ\ne0$ for $Jz=\Omega\otimes z$. Both $J$ and $E$ intertwine common rotations. It follows that
$$
w=\sum_a EJ(E_a)\otimes E_a
$$
is a nonzero invariant tensor in $H^{\otimes4}$ with $(A_3\otimes I)w=\lambda w$. Its squared norm is the sum of the squared norms of $EJ(E_a)$.

If the first three arguments of $w$ are diagonal, simultaneous coordinate sign changes leave them fixed. Averaging the fourth argument then keeps only its diagonal. Invariance under the whole orthogonal group also removes the average over the choice of diagonalizing basis. Therefore
$$
\lambda\|w\|^2=\|(D^{\otimes3}\otimes I)w\|^2
=\|D^{\otimes4}w\|^2.
$$
Section 4 proves that this is strictly less than $\tau\|w\|^2$ for every nonzero invariant $w$, a contradiction.

For a common-rotation invariant tensor with any number $k\ge3$ of active degree-two slots, replace the last $k-3$ projections by identities and average over the common rotation. Its squared ratio is bounded by $\|A_3\|$. Equality already occurs for the invariant trilinear form $\operatorname{tr}(ABC)$, whose full and diagonal squared norms are
$$
\frac{(n-1)(n+2)(n-2)(n+4)}{8n},\qquad
\frac{(n-1)(n-2)}{n}.
$$
Their ratio is $\tau$. The corresponding Gram function is proportional to the trace of the product of $U_jU_j^\top-I/n$ over three columns. This proves sharpness, including the lower bound on $\|A_3\|$.

## 4. Checking the four-slot inequality

An invariant multilinear form on four copies of $H$ is a combination of six trace forms. Indeed, project each argument of an ambient eight-index tensor orthogonally into $H$. Before restriction the invariant tensors are spanned by pairings, the [orthogonal invariant theorem](https://arxiv.org/pdf/math-ph/0402073#page=9). For this order one can verify it directly. Sign changes kill any coefficient with an odd index multiplicity. Axis permutations identify coefficients of the same equality pattern. Match the coefficients with four distinct indices occurring twice using pairing tensors. In the remaining tensor induct downwards on the number of distinct indices. Rotate an axis used $2r\ge4$ times by $\pi/4$ towards an unused axis. Mixed terms vanish by the induction hypothesis or parity, and the two pure terms give $2^{1-r}$ times the original coefficient. Hence it vanishes. This uses $n\ge4$.

A within-slot pairing vanishes by tracelessness. The remaining degree-two graphs are double edges or four-cycles. For the three matchings $i=(ab)(cd)$ of the four slots let
$$
C_i=\operatorname{tr}(A_a A_c A_b A_d),\qquad
D_i=\operatorname{tr}(A_a A_b)\operatorname{tr}(A_c A_d).
$$
Opposite positions of the cycle correspond to the matched slots. Symmetry of the matrices makes orientation immaterial. Use $G$ for their full Gram matrix and $B$ for the Gram matrix upon restriction to traceless diagonal arguments. Each $3\times3$ submatrix is constant on and off the diagonal by permutation of the arguments. Split the matching coordinates into the unit constant direction $(+)$ and its orthogonal complement $(-)$, giving two identical copies in the latter. In order $(C,D)$ the blocks are
$$
\begin{aligned}
G_+&=(n-1)(n+2)
\begin{pmatrix}
(n^4+5n^3-6n^2-36n+72)/(16n^2)&(2n^2+3n-6)/(4n)\\
 \ast &(n^2+n+2)/4
\end{pmatrix},\\
B_+&=(n-1)
\begin{pmatrix}3(n^2-3n+3)/n^2&3(n-1)/n\\ \ast&n+1\end{pmatrix},\\
G_-&=(n-1)(n+2)
\begin{pmatrix}n(n+2)/16&-n/4\\ \ast&(n^2+n-4)/4\end{pmatrix},\\
B_-&=(n-1)\begin{pmatrix}0&0\\0&n-2\end{pmatrix}.
\end{aligned}
$$
Stars denote reflected entries. The first leading principal minor and determinant of $\tau G_+-B_+$ are
$$
\frac{(n-3)(n-1)(n^2+2n-6)}{2n(n+4)},\qquad
\frac{(n-3)^2(n-2)(n-1)^2}{2(n+4)} .
$$
For $\tau G_--B_-$ they are
$$
\frac{n(n-1)(n+2)}{2(n+4)},\qquad
\frac{n^2(n-2)(n-1)^2}{2(n+4)} .
$$
All four are positive for $n\ge4$, proving the needed inequality.

**Reproducing the algebra.** Expand the traces in the two forms and sum each slot over an orthonormal basis of $H$ using
$$
\sum_a(E_a)_{ij}(E_a)_{kl}
=\tfrac12(\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})
-\delta_{ij}\delta_{kl}/n.
$$
For diagonal inputs replace the half-sum by the indicator $i=j=k=l$. Each free index gives a factor $n$. For example, two double-trace forms give $\dim(H)^2$ for equal matchings and $\dim(H)$ otherwise. Add twice the off-diagonal entry to the diagonal for the plus block and subtract it once for the minus block. The triangle norms use the same summation with three slots.

[The certificate](check_orbit_sharp.py) enumerates these contractions by index identification, using at most $3^4$ summands per inner product. The formulas can be checked by interpolation. Multiplying entries by $n^4$ gives polynomials of degree at most 12 since there are at most eight free trace indices. Clearing the determinant with $n^8(n+2)^2(n+4)^2$ gives degree at most 28, including the claimed formulas. The script compares both sides at 29 distinct integers from 4 through 32 using rational arithmetic. Positivity on the full range follows from the factorizations above. An independent floating-point check constructs the six forms explicitly in an orthonormal basis in dimensions 4, 5 and 6.

**Independent check of both operator norms.** In dimension four identify the coordinate basis with $1,i,j,k$ in the quaternions. The maps $x\mapsto axb/2$ for imaginary basis units $a,b$ give an orthonormal basis of $H$, with diagonal precisely at $a=b$. For independent uniform unit quaternions $u,v$, the transformation $x\mapsto uxv^{-1}$ is Haar on $SO(4)$. Indeed these maps act transitively on the unit sphere, and the stabilizer of $1$ contains all rotations of the imaginary space by quaternion conjugation, using $\cos(\theta/2)+a\sin(\theta/2)$ for unit axis $a$. Thus the homomorphism is onto. A diagonal reflection stabilizes $D$, so the average agrees with that for $O(4)$.

On $H$ the resulting action rotates the two imaginary labels independently. After grouping left and right labels separately this gives
$$
A_k=\sum_{\mathbf i\in\{1,2,3\}^k} M_{\mathbf i}\otimes M_{\mathbf i},
\qquad M_{\mathbf i}=\mathbb E_R R^{\otimes k}e_{\mathbf i}e_{\mathbf i}^\top (R^{\otimes k})^\top
$$
with $R$ Haar on $SO(3)$ and $e_{\mathbf i}$ a tensor basis vector. The even-order average in $M_{\mathbf i}$ is identical for $O(3)$ by multiplying by $-I$. Project the vectorized matrix units onto the pairing span in $2k$ indices. Direct numerical diagonalization gives top two eigenvalues $1/3,1/6$ for $k=2$ and about $0.16666667,0.15265986$ for $k=3$. This test bypasses the two-axis calculation and the four-slot inequality.

```sh
python3 check_orbit_sharp.py
python3 -c "from check_orbit_sharp import numerical; numerical()"  # NumPy
```

## 5. Scope and precedents

[Klartag, Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8) gives the one-sphere sign average. In quantum measurement terminology $D_g$ removes off-diagonal entries in an orthonormal basis. The scalar $2/(n+2)$ on real traceless symmetric matrices also occurs in [West et al., Proposition 1](https://arxiv.org/pdf/2410.23481#page=3) for the global orthogonal measurement channel. The question here concerns the operator norm of the **third tensor power in one shared Haar basis, averaged after taking the power**, and its use for arbitrarily many independent columns. A one-copy average alone does not determine that norm. The earlier [twelve-index argument](orbit-proof.md) gives a separate check on the order. The present argument does not establish priority, and the sharp variance constants do not imply sharp numerical constants for expected Kolmogorov distance.
