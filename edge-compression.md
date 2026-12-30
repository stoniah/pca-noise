# Two cancellations along a top correlation eigenvector

**Hand proof · 30 December 2026**

[Second sign correction and permutation consequence](edge-triangle.md) · [Earlier Gaussian counting argument](edge-balls.md) · [Numerical probes](simulate_edge_triangle.py)

Let $U$ have $p$ independent uniform unit columns in $\mathbb R^n$, with $\gamma_n=p/n\to\gamma\in(0,\infty)$. Put $C=U^\top U$ and let $w$ be any unit top eigenvector of $C$. Define
$$
r_i=(C^2)_{ii},\qquad \mu=1+(p-1)/n,\qquad
B=\sqrt n\,\operatorname{diag}(r_i-\mu).
$$
For a symmetric matrix $L$ define the symmetric zero-diagonal matrix $K(L)$ by
$$
K(L)_{ij}=n L_{ij}^3-\frac{3n}{n+4}L_{ij}\quad(i\ne j).
$$
The cubic is $n/4$ times the derivative of the monic degree-four zonal harmonic in [the threshold calculation](edge-triangle.md).

**Lemma.** Outside an event of probability $O_D(n^{-D})$ for every $D>0$,
$$
 |w^\top B w|=O(n^{-0.01}),\qquad
 |w^\top K(C)w|=O(n^{-0.35}).
\tag{1}
$$
Neither matrix needs a vanishing operator norm. We use a Gaussian spectral subspace containing almost all of $w$ and sum the cubic bound over scales. We need no lower bound on an individual eigenvalue gap. The numerical exponents leave slack.

## 1. Returning to a Gaussian matrix

Write $W=G^\top G/n=D^{1/2}CD^{1/2}$ with $G$ standard Gaussian, $D=\operatorname{diag}(1+d_i)$ the squared column lengths divided by $n$, independent of $C$. Set $\epsilon=0.001$. All high probability statements below allow the exceptional probabilities in the lemma. We use
$$
\begin{gathered}
\|W\|+\|C\|=O(1),\qquad
\max_i|d_i|+\|C-W\|+\max_{i\ne j}|C_{ij}|=O(n^{-1/2+\epsilon}),\\
|\operatorname{tr}W/p-1|+|\operatorname{tr}W^2/p-(1+\gamma_n)|=O(n^{-1+\epsilon}).
\end{gathered}
\tag{2}
$$
Here and below matrix norms without a subscript are operator norms. Use Gaussian norm and chi-square concentration, and the spherical cosine moments. For the last trace its mean divided by $p$ is $1+(p+1)/n$ by Gaussian pairing. The squared Frobenius gradient norm of $\operatorname{tr}W^2$ in $G$ is $16\operatorname{tr}W^3/n$ with bounded expectation. Gaussian Poincaré and polynomial hypercontractivity give every fixed centered moment bound, sufficient by Markov's inequality.

Use the Gaussian diagonal substitute
$$
B_W=\sqrt n\,\operatorname{diag}\big((W^2)_{ii}-\mu-(1+\mu)d_i\big).
$$
Then $\|B-B_W\|=O(n^{-1/2+2\epsilon})$. Indeed
$$
(W^2)_{ii}=r_i+(1+r_i)d_i+d_i^2+(1+d_i)\sum_{j\ne i}d_j C_{ij}^2.
$$
Uniformly $|r_i-\mu|=O(n^{-1/2+\epsilon})$ by conditioning on column $i$ and summing independent centered squared cosines. Also $\max_i\sum_{j\ne i}C_{ij}^4=O(n^{-1})$ by the same argument with fourth powers. For either power, normalized by its natural scale, all fixed moments are bounded, so the centered sum has fixed moment norms $O(\sqrt n)$ by expanding even moments. Conditional on $C$, the last sum with the $d_j$ has second norm $O(n^{-1})$ by independence and hence the same order in every fixed moment norm by Gaussian hypercontractivity. More explicitly take $d_j=\sum_{a=1}^n(g_{aj}^2-1)/n$ with fresh normals. This proves the substitution by a union bound. This use of independent radii is unconditional on the eigenvalues of $W$. In the next section the diagonal substitute is analyzed given those eigenvalues. The resulting high probability events are intersected under the original joint law.

For the cubic, let $L^\circ$ denote removal of the diagonal. The entrywise identity
$$
K(W)=D^{3/2} K(C)D^{3/2}
+\frac{3n}{n+4}(D^{3/2} C^\circ D^{3/2}-W^\circ)
$$
gives $\|K(W)-K(C)\|=O(n^{-1/2+5\epsilon})$ once $\|K(W)\|=O(n^{4\epsilon})$, by solving for $K(C)$.

## 2. Conditional means and concentration in the Gaussian eigenbasis

Write $W=V\Lambda V^\top$, with $V$ Haar in $SO(p)$ independent of the ordered eigenvalues, choosing signs freely and randomizing any null space. Condition on eigenvalues satisfying the norm and trace bounds of (2). The following bounds are uniform on that set. We use [Haar concentration, Meckes, Corollary 3.15](https://case.edu/artsci/math/mwmeckes/elizabeth/Haar_notes.pdf#page=38) with Frobenius distance. The deviation probability at distance $t$ from the mean is at most $2\exp(-cpt^2/L^2)$ for Lipschitz constant $L$.

Each Lipschitz estimate can be restricted to a common good set. Extend a scalar test by the infimum of its values plus $L$ times distance, clipping to its original polynomial bound. The mean changes by less than any inverse power. For a net of tests take a union bound on the **extended** deviations and pay for failing the common set just once.

**Global norm.** With the stated probability, all off-diagonal entries of $W$ have magnitude $O(n^{-1/2+\epsilon})$, by concentration conditional on $\Lambda$ and zero mean by row signs. On this set $V\mapsto K(W)$ is $O(n^{2\epsilon})$-Lipschitz in Frobenius norm. Indeed the scalar derivative on that range is $O(n^{2\epsilon})$ and changing $V$ moves $W$ by at most $2\|\Lambda\|$ times the Frobenius change. For each fixed deterministic unit vector $x$, $x^\top K(W)x$ has mean zero by row signs. A $1/4$-net of size at most $9^p$ and concentration at $n^{4\epsilon}$ give the stated global norm bound. The norm is at most twice the maximum absolute quadratic form on the net. This weak polynomial bound suffices here.

**Cubic in the moving basis.** For fixed unit $x$ use $(Vx)^\top K(W)(Vx)$. On the preceding common set, now also imposing the global norm bound, its Lipschitz constant is $O(n^{4\epsilon})$. The extra two vector changes cost twice the global norm times the distance. The conditional mean matrix of $V^\top K(W)V$ is diagonal by column signs, flipping one named column and a third column to eliminate an off-diagonal entry.

For its $a$-th diagonal entry take two distinct rows $u,v$ of $V$ as column vectors and put $q=\Lambda u-(u^\top\Lambda u)u$. Given $u$, $v$ is uniform in $u^\perp$. The second and fourth moments there give
$$
\mathbb E_v[v_a K(W)_{12}\mid u]
=\frac{3n q_a}{p-1}\left(\frac{\|q\|^2}{p+1}-\frac1{n+4}\right)
$$
when the rows are numbered 1 and 2. Multiply by $p(p-1)u_a$ and average. By (2) and concentration of $u^\top\Lambda^j u$ for $j=1,2$,
$$
\|q\|^2=\gamma_n+O(n^{-1/2+\epsilon}),\qquad
\mathbb E|u_a q_a|=O(1/p).
$$
The first estimate is outside the stated exception, the second follows from $q_a=(\Lambda_{aa}-u^\top\Lambda u)u_a$. The bracket is $O(n^{-3/2+\epsilon})$. Thus the conditional mean has norm $O(n^{-1/2+\epsilon})$. This is where subtracting the linear kernel matters.

As a separate [numerical check](check_edge_triangle.py), integrate the remaining first row using the Dirichlet law of its squared coordinates. For three fixed spectra of lengths 5, 6 and 7, including a two-dimensional null space, compare the resulting 18 diagonal expectations with 32,768 independent QR rotations per spectrum. QR column signs cancel from the diagonal tests. The largest absolute discrepancy was 1.512 estimated standard errors.

**Diagonal in the moving basis.** Each entry $(V^\top B_W V)_{ab}$ is $O(n^{-0.49})$ simultaneously. To see the mean bound, off-diagonal entries vanish in expectation by column signs. For diagonal entries the sphere fourth moment gives the mean
$$
\sqrt n\left\{
\frac{\operatorname{tr}\Lambda^2+2\Lambda_{aa}^2}{p+2}-\mu
-(1+\mu)\left(\frac{\operatorname{tr}\Lambda+2\Lambda_{aa}}{p+2}-1\right)
\right\}=O(n^{-1/2+\epsilon}).
$$
With the stated probability, $\max |V_{ia}|=O(n^{-1/2+\epsilon})$ and $\|B_W\|=O(n^\epsilon)$ by row concentration. On that set changes of the external columns cost $O(n^\epsilon)$ times the Frobenius change. For changes of the diagonal use $\|(V_{ia}V_{ib})_i\|_2\le\max_i|V_{ia}|$ against the $O(\sqrt n)$ Lipschitz bound in Frobenius norm for $B_W$. Thus concentration at $n^{-0.49}$ and a union bound over $p^2$ entries suffice.

## 3. Compression and leakage

Let $b_n=(1+\sqrt{\gamma_n})^2$, $t_0=n^{-12/25}$, and $P_t$ be the spectral projector of $W$ on $[b_n-t,\infty)$. Use dyadic $t$ from $t_0$ up to the first value at least $n^{-1/8}$. With the stated probability
$$
\operatorname{rank}P_t=O(nt^{3/2}),\qquad
\|(I-P_t)w\|=O(n^{-1/2+\epsilon}/t).
\tag{3}
$$
The rank bound is the [Gaussian count](edge-balls.md#2-a-coarse-gaussian-count), extending its upper cutoff to $2n^{-1/8}$. Explicitly the resolvent mean equation there has errors $1/(n^2t^3)$ and $1/(nt)$, both at most $t$ throughout this enlarged range. The same quadratic inequality gives imaginary part $O(\sqrt t)$. The concentration exponent $n^2t^{7/2}$ is still at least a positive power, and the Gaussian upper norm cutoff at $b_n+t_0$ is unchanged. For leakage, the [edge tail bound](edge-pairs.md) gives $\lambda_{\max}(C)\ge b_n-t_0/2$. Project $(\lambda_{\max}(C)-W)w=(C-W)w$ to the lower subspace and use (2).

Now $P_{t_0}$ has rank $O(n^{0.28})$. Compressing $B_W$ to it costs at most this rank times the entry bound $O(n^{-0.49})$ in the moving basis. The remaining terms cost at most $2\|B_W\|\|(I-P_{t_0})w\|=O(n^{-0.018})$. Together with the diagonal substitution this proves the first assertion of (1).

For the cubic, simultaneously on the grid
$$
\|P_t K(W)P_t\|\le C n^{0.01}t^{3/4}.
\tag{4}
$$
Condition on eigenvalues also satisfying the count. Apply the moving-basis estimate to a $1/4$-net of unit vectors on the selected eigenvalue indices. The log net size is $O(nt^{3/2})$. The concentration exponent at the displayed scale is at least $c n^{1+0.02-8\epsilon}t^{3/2}$. The conditional mean is smaller than the target even at $t_0$. This gives (4) with superpolynomial probability by the extension argument.

Start with $P_{t_0}w$ and add shells $y=(P_{2t}-P_t)w$ in increasing order. The initial quadratic form costs $O(n^{0.01}t_0^{3/4})=O(n^{-0.35})$. At each step the change is at most
$$
3\|P_{2t} K(W)P_{2t}\|\,\|y\|
\le C n^{-1/2+\epsilon+0.01}t^{-1/4}
$$
by (3)–(4). The geometric sum is $O(n^{-0.369})$. Beyond the last shell use the global norm, costing $O(n^{4\epsilon-1/2+\epsilon+1/8})=O(n^{-0.37})$. The substitution in Section 1 finishes (1).

## 4. What this uses from the kernel literature

For inner-product kernels [Cheng and Singer](https://arxiv.org/abs/1202.3155) analyze the limiting eigenvalue distribution and [Fan and Montanari](https://arxiv.org/abs/1507.05343) control the spectral norm for odd kernels. [Speicher and Wendel](https://arxiv.org/abs/2412.06943) obtain a Gaussian equivalence principle for entrywise transformations of orthogonally invariant matrices. These results motivate separating the linear part. The observable needed here is a quadratic form in a *dependent top eigenvector of the column-normalized matrix*. A global operator bound alone does not give its decay. The proof uses the elementary two-row mean, concentration and the subspace count instead of an independence assumption about the kernel and eigenvector.
