# The second sign-flip correction at the correlation edge

**Hand proof · 30 December 2026**

**Later audit.** The [two-shift profile argument](edge-sign-profile.md) sharpens the normalization and conditional sign bounds. A [separate contraction estimate](edge-contraction.md) checks the global Gaussian density comparison.

[First shift](edge-translation.md) · [Eigenvector estimates](edge-compression.md) · [Calculator](edge_signs.py) · [Checks](check_edge_triangle.py) · [Experiment](simulate_edge_triangle.py)

After removing the leading shift, the remaining sign-flip CDF error for equally weighted unit columns has exact order $n^{-4/3}$. Its leading term is another shift, computed by summing products of three centered squared entries in a common row. The largest possible residual for arbitrary Gram statistics is of order $n^{-1}$. The pair of fourth harmonics that attains the worst case becomes negligible here. The same cancellation improves the bound for **permutations**.

## 1. Statement

Let $U$ have $p$ independent uniform unit columns $u_i$ in $\mathbb R^n$. Take $\gamma_n=p/n\to\gamma\in(0,\infty)$. Put
$$
C=U^\top U,\quad \lambda=\lambda_{\max}(C),\quad X=(\lambda-b_n)/h,\quad
b_n=(1+\sqrt{\gamma_n})^2,\quad h=\sigma_n n^{-2/3},\quad
\sigma_n=b_n^{2/3}\gamma_n^{-1/6}.
$$
Write $b,\sigma$ for the limits, $F$ for the exact CDF of $X$, $f_1$ for the real Tracy–Widom density, $P$ for exhaustive averaging over independent entry signs, and $F^*(x)=P1_{\{X\le x\}}$. Use $N=\binom p2$, $c=\sqrt{(n+2)/(2(n-1))}$ and define
$$
\begin{aligned}
B_i&=u_i u_i^\top-I/n,\qquad q_{ij}=\operatorname{tr} B_i B_j=C_{ij}^2-1/n\quad(i\ne j),\\
S&=\frac{cn}{\sqrt N}\sum_{i<j}q_{ij},\qquad
T=6\sum_{i<j<k}\operatorname{tr}(B_i B_j B_k),\\
v_T&=36\binom p3\left(\frac{2}{n(n+2)}\right)^3
 \frac{(n-1)(n+2)(n-2)(n+4)}{8n},\\
\alpha&=\frac{c}{h\sqrt N},\quad m=2b_n\sqrt{\gamma_n},\qquad
D=\alpha m PS,\qquad E=\frac{6b_n\gamma_n}{nh v_T}PT .
\end{aligned}
\tag{1}
$$
In each projected score simply replace each $B_i$ by its diagonal, since the columns in a product are distinct. For the cubic, write $a_{ki}=U_{ki}^2-1/n$ and $L_{kj}=\sum_i a_{ki}^j$. Then $PT=\sum_k (L_{k1}^3-3L_{k1}L_{k2}+2L_{k3})$. Both shifts take linear work in the number of cells.

**Theorem.** On the standardized scale,
$$
\begin{aligned}
\left\|\sup_x |F^*(x)-F(x-D-E)|\right\|_2&=o(n^{-4/3}),\\
\left\|\sup_x |F^*(x)-F(x-D)+E f_1(x)|\right\|_2&=o(n^{-4/3}).
\end{aligned}
\tag{2}
$$
Moreover,
$$
(n^{5/6}D,n^{4/3}E)\ \Rightarrow\
\frac b{\sigma\sqrt\gamma}(2\sqrt2\,G_2,4\sqrt3\,G_3)
\tag{3}
$$
with independent standard normals. In particular $n^{4/3}\|\sup_x|F^*(x)-F(x-D)|\|_2\to 4\sqrt3\,b\|f_1\|_\infty/(\sigma\sqrt\gamma)$. The shift $D$ is exactly the one in [the first translation](edge-translation.md). That note's $O(n^{-1})$ upper bound was not asserted sharp in this model.

**Permutation consequence.** For independent unit columns in the centered subspace of $\mathbb R^{n+1}$, average independent permutations within each column instead. With the same $n$-dimensional fresh CDF, the root mean square supremum distance is $o(n^{-8/3})$. This also holds for independent signed permutations on the uncentered $n$-dimensional spheres. A [later calculation](edge-permutation.md) obtains the first nonzero term at order $n^{-10/3}$. Centering changes the permitted action. Entry signs on the centered subspace in its original coordinates are outside (2).

The statements use the exact finite-dimensional fresh distribution, equal column lengths and exhaustive randomization. They imply no error rate for replacing $F$ by its limiting CDF. For a finite-sample warning see Section 7. A [separate comparison](edge-global.md) quantifies the error from substituting a Tracy–Widom density in the leading conditional effect.

## 2. Spectral inputs and notation

Let $z=U^\top v$ for a unit top eigenvector $v$ of $UU^\top$. Then $Cz=\lambda z$ and $\|z\|^2=\lambda$. Put $r_i=(C^2)_{ii}$, $s_i=(C^3)_{ii}$, $\mu=1+(p-1)/n$, $A_i=\sqrt n(r_i-\mu)$ and
$$
M=\lambda^2-\sum_i r_i z_i^2.
$$
Throughout, high probability means failure $O_K(n^{-K})$ for each fixed $K$. Write $\epsilon=0.001$. We use these inputs from the earlier work.

1. By [the edge comparison](edge-balls.md) and [the pair calculation](edge-pairs.md), $|\lambda-b_n|\le h\log n$ with high probability. The continuous density $g$ of $\mathbb E[M1_{\{X\in dx\}}]$ satisfies
$$
a_S(x)=-\alpha g(x),\qquad \|g/m-f_1\|_\infty\to0,
\qquad a_Q(x)=\mathbb E[Q1_{\{X\le x\}}].
\tag{4}
$$
Here $Q$ is centered. In particular $g$ is uniformly bounded and asymptotically uniformly equicontinuous. We only need probabilities of intervals $I$ bounded by $C_0|I|+O_K(n^{-K})$, which follows already from (4) and $M\ge m/2$ with high probability. The [unweighted density theorem](edge-density.md) also gives this.
2. On the product of spheres, for an eigenfunction $-\Delta Q=kQ$ with $k>0$, set $\partial Q=\langle\nabla Q,\nabla\lambda\rangle$. Integration by parts gives
$$
-a_Q(x)\,dx=\frac{1}{kh}\mathbb E[\partial Q\,1_{\{X\in dx\}}].
\tag{5}
$$
Use a smooth antiderivative as test and integrate in the threshold. The largest eigenvalue is Lipschitz, simple almost surely by the discriminant of the smaller Gram matrix, with weak derivative given by the simple-eigenvalue formula. In particular $\nabla_i\lambda=2z_i(v-z_i u_i)$. This uses no second eigenvalue derivative.
3. All fixed-degree polynomials with bounded second norms have bounded moments of each fixed order by [the homogeneous Gaussian lift](orbit-cdf.md). For high probability estimates the quantities below are polynomially bounded even on exceptional sets, or have polynomial moment bounds in the auxiliary Gaussian model.

We need the following **sharper** bounds, simultaneously with high probability,
$$
\begin{aligned}
\max_i |r_i-\mu|+\max_i|s_i-(1+3\gamma_n+\gamma_n^2)|&=O(n^{-1/2+\epsilon}),\\
\left|\sum_i A_i z_i^2\right|&=O(n^{-0.01}),\\
|M-m|&=O(n^{-0.51}).
\end{aligned}
\tag{6}
$$
For the first line put $W=G^\top G/n$ as in [the eigenvector proof](edge-compression.md). Replacing $C$ by $W$ costs $O(n^{-1/2+\epsilon})$ in operator norm for each fixed power. Conditional on the eigenvalues, all diagonal entries of $W^j$ for $j=2,3$ are within this tolerance of $\operatorname{tr} W^j/p$ by Haar row concentration. The normalized traces fluctuate by $O(n^{-1+\epsilon})$ by Gaussian Poincaré and polynomial moments, using squared gradient $4j^2\operatorname{tr}(W^{2j-1})/n$ for the unnormalized trace. For the cubic, Gaussian pairing gives mean $1+3\gamma_n+\gamma_n^2+O(n^{-1})$. Equivalently for $C$ the mean follows by separating the three index patterns in the trace, with normalized contributions $1,3(p-1)/n,(p-1)(p-2)/n^2$. The second line of (6) is the diagonal estimate of [the compression lemma](edge-compression.md) applied to $z/\sqrt\lambda$. For the last line substitute into $M=\lambda(\lambda-\mu)-n^{-1/2}\sum A_i z_i^2$.

## 3. Which harmonics can contribute?

Use the product spherical decomposition of [the projection proof](orbit-proof.md). Common rotation invariance makes a Gram function a sum of invariant tensors in each multidegree. Within a slot the tensor is traceless and symmetric. Sign averaging removes odd slots. The threshold is symmetric in column labels. Through total degree eight, the remaining positive multidegrees and their **symmetric** invariant spans are as follows.

| Degrees | Spanning polynomials, with all column assignments summed |
| --- | --- |
| $2,2$ | the pair $S$ |
| $2,2,2$ | the triangle $T$ |
| $4,4$ | the degree-four pair |
| $4,2,2$ | one central fourth harmonic joined twice to each leaf |
| $2,2,2,2$ | a cycle of length four and two disjoint pairs |

Indeed each harmonic index must be paired with another slot by orthogonal invariance. A slot of degree exceeding the sum of the others has no such pairing. The symmetric and traceless conditions give precisely the edge multiplicities listed, up to permutation. The [four-slot calculation](orbit-sharp.md#4-checking-the-four-slot-inequality) supplies the Gram matrix in the last line. All omitted higher degrees together give $O_{L^2}(n^{-3/2}\log n)$ in supremum after projection by [the CDF proof](orbit-cdf.md#1-uniform-expansion). This estimate uses bracketing of the original conditional CDF and cannot be inferred by taking a supremum of fixed-threshold variances.

For $T$, distinct triples are orthogonal by centering in every slot. On traceless symmetric matrices, $B_i$ has covariance $2I/[n(n+2)]$ in Frobenius coordinates. The [triangle contraction](orbit-sharp.md#3-why-four-invariant-slots-suffice) thus gives
$$
\mathbb E T^2=v_T\to6\gamma^3,\qquad
\mathbb E(PT)^2=\frac{8v_T}{(n+2)(n+4)} .
\tag{7}
$$
There is an [independent rational check](check_edge_triangle.py) using three scalar cosines. For the derivative, expand $\operatorname{tr}(UU^\top-\gamma_n I)^3$ and remove repeated labels using $B_i^2=(1-2/n)B_i+\mathrm{constant}\cdot I$. This yields
$$
T=\operatorname{tr} C^3-3(1+\gamma_n-2/n)\operatorname{tr} C^2+\mathrm{constant}.
$$
For any positive integer $j$, projecting the ambient gradients onto the column tangent spaces gives $\partial\operatorname{tr}C^j=4j(\lambda^j-\sum_i (C^j)_{ii} z_i^2)$. In particular
$$
\partial T=12(\lambda^3-\sum_i s_i z_i^2)-24(1+\gamma_n-2/n)M
=36 b_n\gamma_n+o(1)
\tag{8}
$$
with high probability by (6). The eigenvalue of $-\Delta$ on $T$ is $6n$.

**Threshold transfer.** In (5) for $k\asymp n$ and bounded-degree $Q$ of bounded second norm, average over $[x,x+n^{-1}]$. Replacing $a_Q(x)$ by this average costs $O(n^{-7/8})$ uniformly by Hölder with the eighth moment. The average of the measure on the right, before the factor $1/(kh)$, is bounded by $O(\eta_n)$ if $|\partial Q|=O(\eta_n)$ with high probability for an inverse power $\eta_n$. If $\partial Q=d_n+o(1)$ there for a bounded deterministic sequence, the average is $d_n f_1(x)+o(1)$ uniformly, using (4), (6) and uniform continuity. Thus
$$
a_T(x)=-\frac{6 b_n\gamma_n}{nh}f_1(x)+o(n^{-1/3})
\tag{9}
$$
uniformly. The degree-six contribution to $F^*-F$ is exactly $a_T PT/v_T$.

## 4. The fourth harmonic and the mixed block

**Two slots.** Use the monic zonal polynomial and a bounded-norm sum
$$
L(t)=t^4-\frac6{n+4}t^2+\frac3{(n+2)(n+4)},\qquad Q=n\sum_{i<j}L(C_{ij}).
$$
The polynomial is orthogonal to $1,t^2$ for a fresh cosine. Distinct pairs are orthogonal and $\mathbb E L(C_{12})^2=24(n-1)(n+1)/[n(n+2)^2(n+4)^2(n+6)]$. Hence $\mathbb E Q^2\to12\gamma^2$. Use $K=K(C)$ of [the compression lemma](edge-compression.md). Direct differentiation gives
$$
\partial C_{ij}=2(2z_i z_j-C_{ij}(z_i^2+z_j^2)),\qquad
\partial Q=8\left(z^\top K z-\sum_i z_i^2\sum_{j\ne i}C_{ij}K_{ij}\right).
$$
The first term in parentheses is $O(n^{-0.35})$ with high probability. For the second, conditional on $u_i$ each row sum has independent terms with common mean $3/(n+2)-3/(n+4)$ and moment norms $O(n^{-1})$. Thus the maximum absolute row sum is $O(n^{-1/2+\epsilon})$ with high probability. Since $k=8(n+2)$, threshold transfer gives
$$
\sup_x|a_Q(x)|=O(n^{-1/3-0.35})=o(n^{-2/3}).
\tag{10}
$$
The sign projection of a unit vector in this pair space has norm $O(n^{-1})$. For centered permutations and signed permutations it has norm $O(n^{-2})$. The statistic is even in every column. In both permutation cases the rest of the [CDF expansion](orbit-cdf.md) is $O_{L^2}(n^{-3})$ in supremum, proving the permutation assertion.

**Three slots.** Consider the statistic
$$
Y=\sqrt n \sum_i\left[(r_i-\mu)^2-\mathbb E(r_i-\mu)^2\right],
\qquad r_i-\mu=\sum_{j\ne i}q_{ij}.
$$
Write $Y_{422}$ for its component of degrees $4,2,2$, summed over choices of center and leaves. We claim
$$
\|Y-Y_{422}\|_2=O(n^{-1/2}),\qquad \mathbb E Y_{422}^2\to8\gamma^3 .
\tag{11}
$$
Indeed, for three different labels the exact projection in the central slot is
$$
q_{ij}q_{ik}=\frac2{n(n+2)}q_{jk}
+\frac4{n+4}\operatorname{tr}(B_i B_j B_k)+R_{i;jk},
$$
where $R_{i;jk}$ is its degree-four component in $i$. Use the fourth and sixth moments of $u_i$ against traceless quadratic forms. In particular the integral of three such forms is $8\operatorname{tr}(ABC)/[n(n+2)(n+4)]$. The two subtracted terms summed over ordered triples have norms $O(n^{-1})$ before multiplying by $\sqrt n$, by the pair and triangle norms. Repeated leaves contribute centered $q_{ij}^2$ of norm $O(n^{-2})$ per pair, orthogonal across pairs by conditioning, also giving $O(n^{-1})$ before scaling. Each $R_{i;jk}$ has variance $\sim4/n^4$ since $\mathbb E(q_{ij}q_{ik})^2=(\mathbb E q_{ij}^2)^2$ and the removed variances are $O(n^{-6})$ and $O(n^{-5})$. Distinct centers or unordered leaf sets are orthogonal by multidegrees. This gives (11), counting each unordered leaf pair twice.

With $A_i$ as in Section 2,
$$
\partial Y=8\sum_i A_i\left\{(2\lambda-1-r_i)z_i^2-\sum_{j\ne i} C_{ij}^2 z_j^2\right\}.
$$
The first part is $O(n^{-0.01})$ with high probability by (6) and $\max |A_i|=O(n^\epsilon)$. For the second we have uniformly in $j$
$$
\sum_{i\ne j} C_{ij}^2 A_i=O(n^{-1/2+\epsilon})
$$
with high probability. To verify this, the constant part of $C_{ij}^2$ uses $\sum_i A_i=2\sqrt n\sum_{i<k}q_{ik}$ of norm $O(\sqrt n)$. The rest is $\sqrt n\sum_{i\ne j,k\ne i} q_{ij}q_{ik}$. For $k=j$ the sum before scaling has norm $O(n^{-1})$ by the triangle inequality. For distinct indices apply the decomposition above with $j$ fixed. The $O(n^2)$ remainders are orthogonal and have norms $O(n^{-2})$ each. The triangles have at most two copies of each unordered triple and coefficient $O(n^{-1})$. The pair term sums to $2(p-2)\sum_{k\ne j}q_{jk}/[n(n+2)]$. These bounds give the same $O(n^{-1})$ or better. Polynomial moments and a union bound finish the estimate.

By (11) and the bounded-degree gradient energy identity, $\|\ |\nabla(Y-Y_{422})|\ \|_2=O(1)$. For the return to (5) we need a **smaller directional derivative**. The repeated-leaf sum is a combination of $S,Q$ and a constant since $q^2=L(t)+(6/(n+4)-2/n)q+\mathrm{constant}$. Thus $Y-Y_{422}$ is exactly a linear combination of $S,T,Q$ with coefficients $O(n^{-1/2})$ by orthogonality and (11). All three directional derivatives are bounded with high probability by (6), (8) and the two-slot calculation. Consequently $\partial Y_{422}=o(1)$ with high probability, and (5) with $k=8n+8$ gives $\sup_x |a_{Y_{422}}(x)|=o(n^{-1/3})$. The sign projection has norm $O(n^{-1})$ by the fourth slot degree bound. This disposes of the mixed contribution.

## 5. The repeated pair and local moments

A separate argument is needed for $S^2-1$. Its derivative contains $S$ itself. Replacing that random weight by an absolute moment would lose the cancellation. We prove
$$
\sup_x|\mathbb E[(S^2-1)1_{\{X\le x\}}]|=o(\alpha),\qquad \alpha\asymp n^{-1/3}.
\tag{12}
$$
This step will also control the small displacements of the CDF.

Write $s=2\sqrt N/(nc)$ so $S=(\operatorname{tr} C^2-\mathbb E\operatorname{tr} C^2)/s$. Then $-\Delta S=4n S$ and
$$
\Gamma=\frac{|\nabla S|^2}{4n}=\frac4{n s^2}\sum_i(s_i-r_i^2)
=1+O(n^{-1/2+\epsilon})
$$
with high probability by (6) and $s^2=4\gamma_n^2+O(n^{-1})$. For smooth bounded tests with bounded derivative, integration by parts gives
$$
\mathbb E[S^{j+1}\psi(X)]
=j\mathbb E[\Gamma S^{j-1}\psi(X)]
+\alpha\mathbb E[S^j M\psi'(X)]
\tag{13}
$$
for $j\ge1$. This uses $\partial S=8M/s$.

**Local control.** Take $\psi(t)=1/(1+((t-x)/\alpha)^2)$ at any $x$. Then $\alpha|\psi'|\le\psi$ and $\mathbb E\psi(X)=O(\alpha)$ by summing the interval bound over cells of width $\alpha$. In (13) with $j=1,3$, we can bound $M,\Gamma$ by a constant up to an arbitrarily small polynomial error, since the test and its scaled derivative are bounded. For even $k=2,4$ the resulting inequality is
$$
\mathbb E[|S|^k\psi]\le C_0\mathbb E[(1+|S|^{k-1})\psi]+O(n^{-10}).
$$
Absorb half of the highest power on the right, using $C_0 |s'|^{k-1}\le |s'|^k/2+C_k$. Thus $\mathbb E[S^4 1_{\{|X-x|\le\alpha\}}]=O(\alpha)$ uniformly. On every interval $I$ of length $\delta\alpha$ with fixed $0<\delta\le1$, Cauchy–Schwarz gives
$$
\mathbb E[(1+S^2)1_{\{X\in I\}}]\le C_0\alpha\sqrt\delta+O(n^{-10}).
\tag{14}
$$

**Cancellation.** Set $J(x)=\mathbb E[(S^2-1)1_{\{X\le x\}}]$ and $J_0(x)=\mathbb E[(S^2-\Gamma)1_{\{X\le x\}}]$. By (13) with $j=1$ the signed measure weighted by $SM$ has density $-J_0/\alpha$, and $\|J-J_0\|_\infty=O(n^{-1/2+\epsilon})=o(\alpha)$. For $I=(x,x+\delta\alpha]$, (4) gives
$$
\mathbb E[S1_{\{X\in I\}}]=-\alpha\{g(x+\delta\alpha)-g(x)\}=o(\alpha)
$$
uniformly at fixed $\delta$. Replacing $S$ by $SM$ keeps this order by (6) and bounded second moments. Therefore the average of $J_0$ over $I$ is $o(\alpha)$ for each fixed $\delta$. By (14) the oscillation of $J$ is at most $C_0\alpha\sqrt\delta+O(n^{-10})$. Taking $n\to\infty$ and then $\delta\downarrow0$ proves (12). In particular
$$
\|J_0/\alpha\|_\infty=o(1).
\tag{15}
$$
Using only convergence of $g$ without local control of $S^2$ would not justify removing the averaging.

**Four distinct slots.** Let $R$ be the sum of terms in $S^2$ with four distinct indices. The other terms after centering have norm $O(n^{-1/2})$ by (11) and the repeated-leaf estimate there, since $c^2 n^2/N=O(1)$. Thus $\sup|a_R|=o(n^{-1/3})$. Also $\mathbb E R^2\to2$. In fact $R$ is $2/N$ times the sum over all unordered disjoint pairs of edges of products of unit quadratic kernels. There are $3\binom p4$ terms. Different four-sets give orthogonal terms, and distinct matchings of the same four-set have inner product $1/\dim\mathcal H_2$ by conditioning using the reproducing kernel.

Normalize $R$ and the symmetric four-cycle sum separately to variance one. In the [four-slot Gram matrices](orbit-sharp.md#4-checking-the-four-slot-inequality) the full plus-block diagonals have order $n^4$ and the off-diagonal order $n^3$. Thus the normalized correlation is $O(n^{-1})$. The projected squared norms of the cycle and the disjoint pair are $O(n^{-3})$ and $O(n^{-2})$ respectively, by the diagonal-restriction plus block. The same ratios apply after summing all four-sets by orthogonality. Inverting the two-by-two Gram matrix changes the pair coefficient by at most $O(n^{-1})$, since the cycle coefficient before inversion is bounded by one. This proves that the four-slot contribution is $o_{L^2}(n^{-4/3})$ in supremum. Ignoring the cross term altogether would not give the exact projection.

## 6. Translation and independent fluctuations

All low-degree coefficient errors multiply a fixed number of random polynomials. Their bounds are simultaneous over thresholds. Combining (4), (7), (9), Sections 4–5 and the higher-degree tail yields
$$
\left\|\sup_x|F^*(x)-F(x)+Dg(x)/m+E f_1(x)|\right\|_2=o(n^{-4/3}).
\tag{16}
$$
Replacing $g/m$ by the limiting density directly in the first shift would require a rate of convergence to Tracy–Widom. Instead, (6) and the interval bound imply for every interval $I$ of length $t$
$$
\left|\Pr(X\in I)-\int_I g/m\right|\le C_0 n^{-0.51}t+O_K(n^{-K}).
$$
Also by (4), (6), (15) and Cauchy–Schwarz,
$$
|g(x+t)-g(x)|
\le \alpha^{-1}\left(o(1)t+C_0n^{-0.51}\sqrt t+O_K(n^{-K})\right).
$$
Indeed $m\mathbb E[S1_{\{X\in I\}}]$ differs from $\mathbb E[SM1_{\{X\in I\}}]$ by at most $C_0 n^{-0.51}\Pr(X\in I)^{1/2}$ up to exceptional tails. It follows for $|u|\le1$ that
$$
\sup_x|F(x-u)-F(x)+u g(x)/m|
\le C_0 n^{-0.51}|u|+\alpha^{-1}\big(o(1)u^2+C_0 n^{-0.51}|u|^{3/2}\big)
 +O_K(n^{-K}).
\tag{17}
$$
By the exact projection variances and polynomial moments, $D=O_{L^q}(n^{-5/6})$ and $E=O_{L^q}(n^{-4/3})$ for each fixed $q$. Substitute $u=D$ or $D+E$ in (17). The exception $|u|>1$ is negligible by these same moments. The quadratic term has second norm $o(n^{-4/3})$ and both other powers are smaller. Finally $\|g/m-f_1\|_\infty=o(1)$ suffices for the term with $E$. This proves (2).

**Two Gaussian limits.** With the same Gaussian columns used to generate $U$, let $W_{ij}=(G_{ij}^2-1)/\sqrt2$. For $k=2,3$ set
$$
H_k=\frac{\sum_{a=1}^n\sum_{|J|=k}\prod_{j\in J}W_{aj}}
{\sqrt{n\binom pk}} .
$$
Each vector of row sums normalized by $\sqrt{\binom pk}$ in coordinate $k$ has covariance identity by centering and bounded fourth moments by hypercontractivity. Hence $(H_2,H_3)$ has an independent standard Gaussian limit by the row CLT. Given $U$, the independent radii replace each factor by $(n U_{aj}^2-1)/\sqrt2$. Thus the conditional expectations are positive multiples of $PS,PT$. Their variances are respectively $n(n-1)/(n+2)^2$ and $n(n-1)(n-2)/(n+2)^3$, using $\mathbb E[a_{ij}a_{kj}]=2(1_{\{i=k\}}-1/n)/(n(n+2))$. Both tend to one, so replacing $H_k$ by its standardized conditional expectation costs $o(1)$ in second norm. Equations (1), (7) and $\mathbb E(PS)^2=2/(n+2)$ now give (3). Taking supremum and second norm in the second line of (2) gives the claimed sharp error.

### Central quantiles

Let $q^*,q$ be the generalized inverses of the exhaustive and fresh CDFs in original **eigenvalue** units. For $0<\delta<1/2$ fixed,
$$
\left\|\sup_{\delta\le u\le1-\delta}
 |q^*(u)-q(u)-h(D+E)|\right\|_2=o(n^{-2}).
$$
With only $hD$ subtracted, the second norm times $n^2$ tends to $4\sqrt3\,b/\sqrt\gamma$. This follows from (2)–(3) with one additional tail check. Write $e=\sup_x|F^*(x)-F(x-D-E)|$. When $e\le\delta/2$, bracket the conditional inverse by shifted fresh inverses at $u\pm e$. The fresh standardized density is bounded below on this central range by [uniform density convergence](edge-density.md) and positivity of $f_1$. Thus the error in standardized units is at most $C_\delta e$, including when the conditional CDF has jumps.

On the exceptional event we need more than the second norm of $e$. In $F^*-F$ the finitely many projected terms through degree eight have supremum of fourth norm $O(n^{-5/6})$ by (4), the projection bounds and polynomial moments. The rest has supremum of second norm $O(n^{-3/2}\log n)$. The change $F(x-D-E)-F(x)$ has supremum of fourth norm $O(n^{-5/6})$ by the interval bound. Hence $\Pr(e>\delta/2)=O_\delta(n^{-3}\log^2 n)$. Both central standardized quantile suprema have bounded 32nd moment by the edge tails. Indeed the conditional one raised to power 32 is bounded by $\delta^{-1}P|X|^{32}$, by the conditional mass beyond each endpoint. The shifts have bounded 32nd moment too. Hölder gives exceptional second norm $O_\delta((n^{-3}\log^2 n)^{15/32})=o(n^{-4/3})$. Multiplication by $h$ proves the assertion. This argument makes no claim for vanishing quantile levels.

## 7. Numerical stress test and limitations

For unit columns, the ratio of the best coefficient on $PT$ for predicting $\mathbb E[X\mid |U|]$ in a linear model with intercept and both projected scores to the one in (1) is exactly
$$
\frac{nh\,\mathbb E[TX]}{6 b_n\gamma_n}
=\frac{\mathbb E[\partial T]}{36 b_n\gamma_n}.
$$
Indeed $\mathbb E[PT\mid C]=8T/((n+2)(n+4))$ by the unique invariant line on each triple and (7). The second equality is (5) with a linear test via integration by parts. The ratio tends to one. Below one half, the shift $E$ worsens prediction of the conditional mean by squared loss even with the linear coefficient on $PS$ optimized. This diagnostic is different from the supremum distance in (2).

[Independent simulations](simulate_edge_triangle.py) compare the derivative estimate with the direct sample covariance. Parentheses are estimated standard errors across iid matrices, using the centered product for the covariance influence function. The last columns are root mean squares of $z^\top K(C) z$ and $\sum A_i z_i^2$, which include the factor $\lambda$ relative to the unit-vector forms in [the lemma](edge-compression.md).

| $n,p$ | Matrices | Derivative ratio | Direct minus derivative | Cubic | Diagonal |
| --- | ---: | ---: | ---: | ---: | ---: |
| 16, 8 | 32,000 | .10802 (.00074) | −.00066 (.00257) | 2.510 | 1.820 |
| 32, 16 | 20,000 | .27264 (.00128) | −.00663 (.00518) | 2.520 | 2.009 |
| 64, 32 | 9,000 | .46794 (.00197) | −.01440 (.01075) | 2.077 | 1.944 |
| 128, 64 | 3,600 | .63644 (.00265) | −.00118 (.02295) | 1.481 | 1.699 |
| 256, 128 | 1,200 | .77301 (.00356) | −.01919 (.05434) | .967 | 1.385 |
| 512, 256 | 360 | .86351 (.00451) | −.02896 (.11980) | .590 | 1.048 |
| 128, 128 | 1,000 | .72049 (.00447) | −.02754 (.05127) | 1.992 | 2.904 |
| 64, 128 | 1,000 | .64335 (.00482) | −.04104 (.04110) | 4.788 | 6.328 |

The two estimates agree within two estimated paired standard errors at all sizes. The derivative estimate is still below one half at $64\times32$. The last columns can remain large at moderate dimensions. These simulations do not certify a rate, a practical size cutoff or a gain in CDF loss.

Use `first, second = correlation_terms(x)` from [edge_signs.py](edge_signs.py) on a matrix with nonzero columns. The calculator normalizes each column separately and returns the two **standardized** shifts. Apply them as $F(x-D-E)$ with a standardized threshold. Multiply by $h$ to convert shifts to eigenvalue units.

```sh
python3 -B check_edge_triangle.py
python3 -B -c "from check_edge_triangle import numerical; numerical()"
python3 -B simulate_edge_triangle.py
```

The first command uses only the standard library. The other two need NumPy. [The checks](check_edge_triangle.py) integrate three cosines using a conditional sphere, verify the quartic and mixed projections and the triangle variance, compare derivatives of all three competing polynomials with centered finite differences along normalized tangent perturbations, and enumerate sign orbits at $3\times3$.

## 8. Prior work and remaining questions

* [Dobriban](https://arxiv.org/abs/1710.00479) and [Hong, Sheng and Dobriban](https://arxiv.org/abs/2012.02985) study component selection by permutations and signs. [FlipPA](https://github.com/dahong67/FlipPA.jl/blob/148ed86e06fd2eab4e129f0a98364b93d7015b31/src/FlipPA.jl#L89-L129) performs direct randomizations. [Hu, Wang, Zhang and Zhou](https://arxiv.org/abs/2301.11718) establish Tracy–Widom limits for finite-population sampling and apply them to parallel analysis. Their [Theorem 2.3](https://arxiv.org/pdf/2301.11718#page=4) and [Theorem 2.6](https://arxiv.org/pdf/2301.11718#page=6) already give polynomial comparisons with shifts of the edge threshold and additive probability errors. They allow finite populations beyond spheres. Here the permutation bound compares the exhaustive CDF with the *finite-dimensional fresh-direction CDF*, averaging its supremum error over random unit columns.
* [Klartag, Proposition 3.2](https://arxiv.org/pdf/math/0312064#page=8) is a direct precedent for the single-sphere projection principle. The [four-slot calculation](orbit-sharp.md), the [uniform CDF argument](orbit-cdf.md) and the [kernel comparison](edge-compression.md#4-what-this-uses-from-the-kernel-literature) serve different roles. Neither a fixed-threshold variance bound nor an unconditional edge limit controls the error in (2).
* [Pillai and Yin](https://arxiv.org/abs/1112.2381) establish edge universality for correlation matrices. Work on [linear spectral statistics](https://arxiv.org/abs/2409.12536) concerns a different distributional question. [Joint results for spikes and the trace](https://doi.org/10.1214/19-AOS1882) treat a generalized spiked model. The cubic spectral score in this note has the same polynomial form to leading order as in [the single matrix sphere calculation](fixed-affine.md). Its projection here is a row sum of triple products after **individual** normalization. The mixed $(4,2,2)$ block and the repeated pair need their own estimates.
* The candidate contribution to check is the second translation and its independent random coefficient for the whole conditional correlation edge CDF, together with the improved permutation upper bound. No claim of priority. The exact error after two sign shifts and general column lengths remain open in this project.
