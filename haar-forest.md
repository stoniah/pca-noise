# How sparse can residual contrasts be?

**Research draft · 30 December 2026**

[Sphericity with sparse bases](sparse-frames.md) · [Enumeration](check_sparse.py)

For ordinary mean removal, can one choose an orthonormal residual basis with a fixed number of nonzeros per row as the sample grows? No. A dense nuisance vector forces logarithmic maximum width in that example. The *total* sparsity optimum is already known. We study the distribution of row counts and the equality case of a dyadic inequality, including unbalanced trees.

## A row count inequality

Let $D$ be real $n\times d$ with orthonormal columns. Its orthogonal complement has basis matrix $Q$ with $m=n-d\ge1$ orthonormal columns. Suppose the complement contains a vector $c$ with every coordinate nonzero. Sign rows so that $c>0$. Put $\ell_i=\#\{j:D_{ij}\ne0\}$ and $w_i=2^{-\ell_i}$, including zero rows with weight one. Then for any set of rows $R$,

$$
\sum_{i\in R}w_i\le\operatorname{rank}Q_R,\qquad
\sum_i w_i+\sum_{j=1}^d\left(\sum_{i:D_{ij}\ne0}w_i-1\right)_+\le m. \tag{1}
$$

In particular $\sum_i w_i\le m$. **Equality in this last, basic bound** holds exactly for the weighted Haar forests described below.

Sign all columns independently and uniformly. Select every row with all its entries nonnegative. It is selected with probability $w_i$. On the selected rows $I$ the Gram matrix $D_I D_I^\top$ is entrywise nonnegative and has norm at most one. If it has eigenvalue one it has a nonzero nonnegative eigenvector there, by taking absolute values in the Rayleigh quotient. Since $Q_I Q_I^\top=I_{|I|}-D_I D_I^\top$, this vector annihilates $Q_I$ on the left, contradicting $c_I>0$ for $c$ in the column space of $Q$. Thus the selected $Q$ rows are independent. Averaging the count in $R$ proves the first inequality.

For the second, each signing permits an assignment of distinct rows to all columns, with a negative entry at each assigned position. Indeed, take any set $B$ of columns and let $F$ consist of rows containing a negative entry in $B$. If $|F|<|B|$, the Gram matrix $D_{F,B}^\top D_{F,B}$ is singular and has nonpositive off-diagonals, since the omitted rows on $B$ are nonnegative and the full columns orthogonal. Taking absolute values of a nonzero null vector can only decrease this quadratic form. Thus there is a nonzero nonnegative null vector. Combining the full columns in $B$ with these coefficients gives zero on $F$, a nonnegative vector elsewhere and a nonzero result by independence. This contradicts orthogonality to $c$. Hall's marriage theorem gives the assignment.

Let $a_j$ count rows whose **only** negative entry is at $j$. At most one of them can be assigned. The assignment also misses every selected row, hence

$$
m-|I|\ge\sum_j(a_j-1)_+.
$$

Flipping sign $j$ turns the $a_j$ rows into exactly the selected rows touching $j$ at that neighboring signing. Take expectations and use convexity to prove (1).

## Equality forces a binary forest

A weighted Haar forest consists of $m$ rooted full binary trees with the $n$ row labels as leaves, including possible singletons. Each internal node gives one column supported on its leaves. On each of its two children the column is a constant multiple of $c$ restricted to that child. The two constants give norm one and orthogonality to $c$, uniquely up to overall sign. Columns may be permuted. Disjoint supports and orthogonality on descendants give orthonormality. Row counts are leaf depths and each tree contributes one to $\sum_i2^{-\ell_i}$ by splitting mass equally at every node.

Conversely, suppose $\sum_i w_i=m$.

1. **The complementary directions split into lines.** Every signing selects exactly $m$ rows and $a_j\le1$ for every $j$. By the sign flip observation, the selected supports are disjoint. The corresponding $Q$ rows are pairwise orthogonal, since $QQ^\top=I-DD^\top$, and all are nonzero. Moving along one edge of the sign cube replaces at most one selected row, so any replacement is on the same line as the departing $Q$ row. The cube is connected and every row is selected somewhere. Thus all $Q$ rows lie on $m$ fixed mutually orthogonal lines, with one selected row from each group at every signing.
2. **Each group has a complete set of sign contrasts.** Take a group $G$ of $h$ rows on one line. Write $b_{ij}=\operatorname{sgn}D_{ij}$ before column signing, with zero at missing entries. For every nonempty set $A$ of distinct columns,
   $$
   \sum_{i\in G} w_i\prod_{j\in A} b_{ij}=0.
   $$
   Indeed average the product of those random signs, conditioning on the unique selected row in $G$. On its support the signs are forced, outside it they are independent uniform signs. Thus the active sign columns together with the constant are orthogonal in the weighted inner product on $G$. There are at most $h-1$ active columns. There are also at least $h-1$, since $D_G D_G^\top=I_h-Q_G Q_G^\top$ has rank $h-1$. The squared row lengths on this line sum to one by $Q^\top Q=I_m$. Summing $h-1$ over groups gives $d$, so no column is shared across groups.
3. **Supports form a tree.** In a group, the product of two distinct sign columns lies in their span. Its inner products with the constant and every other sign column vanish by the two- and three-sign identities, and the basis is complete. If both supports had exclusive rows, evaluating there would force both coefficients to vanish, so the supports would be disjoint. Equal supports are impossible too. The product would then be orthogonal to both factors by their zero means, yet nonzero. Thus intersecting supports are strictly nested. Each active support contains at least two rows. Adjoin all singleton sets to this family of nested or disjoint sets. The resulting $2h-1$ sets form a rooted forest under inclusion. Every nonsingleton has at least two children covering it. Counting edges forces one root and exactly two children per internal node.
4. **Recover the coefficients.** For a child containing $k$ leaves its $k-1$ descendant contrasts, including the child's own contrast if internal, form an orthonormal basis orthogonal to the restriction of $c$ there. A parent column is orthogonal to all of them. On each child it must therefore be proportional to $c$. This recovers exactly the weighted Haar columns. Undoing the row signs gives the same description using the original $c$.

## Consequences and comparison

The smallest possible maximum row count over these systems is $\lceil\log_2(n/m)\rceil$. If an orthonormal matrix with $r$ columns includes a dense column and has row width at most $s$, remove that column to obtain $n\le(n-r+1)2^{s-1}$. These bounds are attainable by balanced forests when the complement can be chosen. With a prescribed complement equality in the basic bound requires the line decomposition above.

For total sparsity let $L=\lfloor\log_2(n/m)\rfloor$. For integral $\ell\ge0$ the inequality $\ell\ge L+2-2^{L+1}2^{-\ell}$ is tight exactly at $L,L+1$ by successive differences. Therefore

$$
\sum_i\ell_i\ge nL+2(n-m2^L).
$$

Starting with $m$ complete trees of depth $L$ and splitting $n-m2^L$ leaves attains both optima. Every total minimizer must be an equality forest with depths $L,L+1$ (one depth suffices when $n=m2^L$). By contrast, equality in the basic dyadic bound alone permits a tree of depth $n-1$ when $m=1$.

The total count follows already from [Cheon and Shader, Corollary 4.3](https://doi.org/10.1016/S0024-3795%2899%2900233-5) by adjoining a normalized dense column and transposing. Their [Haar wavelet paper](https://doi.org/10.1016/S0166-218X%2899%2900182-1) studies the square optimum and characterizes minimizers. The sign partitions also connect to [subcube partitions](https://d-nb.info/1278427465/34). This is a hand proof and a separate derivation of the known count. We have not settled priority for the inequalities or the full equality characterization.
