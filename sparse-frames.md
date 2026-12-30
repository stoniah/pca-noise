# Sphericity with a fixed number of nonzeros per row

**Research draft · 30 December 2026**

[Gaussian test and cube bound](pair-sphericity.md) · [Lower bound](polar-mixture.md) · [Beyond Gaussian errors](fourth-match.md) · [Exact checks](check_sparse.py)

The [independent upper bound audit](sparse-audit.md) checks this sign proof and gives a polynomial dependence on growing width by using a different convex constraint. The [leverage test](leverage-test.md) applies even to dense designs.

## Result

Let $U$ be a known real $n\times r$ matrix with orthonormal columns and at most $s$ nonzero entries in each row. Observe one $x=U^\top z$ with independent $z_i\sim N(0,v_i)$, $0<a\le v_i\le b$, $a<b$. Write

$$
\Sigma=U^\top\operatorname{diag}(v)U,\qquad
\lambda=\operatorname{tr}(\Sigma)/r,\qquad
S=\Sigma-\lambda I,\qquad H=\|S\|_F^2/r.
$$

Test $H=0$ against $H$ bounded below. For **every fixed integer $s\ge2$**, $n\ge r\ge8$, the worst-design minimax separation in $H$ has order

$$
\rho_{n,r}=r^{-1/2}+\min\{(n-r)^{7/13}/r,\ r^{-3/10}\}.
$$

As in the [two-coordinate theorem](pair-sphericity.md), fix positive size and miss budgets with sum less than one. A sufficiently large multiple suffices and a sufficiently small multiple fails. Constants can depend on the budgets, $a,b,s$. The same statement holds for two independent Gaussian observations with the same covariance and an arbitrary common mean. For $s=1$ the rate is $r^{-1/2}$ at every $n$.

The intermediate and large-row penalties therefore already occur at width two. A direct count of connected components from the width-two proof breaks down at width four. For instance, multiply two square orthogonal matrices mixing disjoint pairs by 45 degrees, the first on $(1,2),(3,4),\ldots$ and the second on $(2,3),(4,5),\ldots,(r,1)$ for even $r\ge6$. Each row of the product has four nonzeros. Its column co-occurrence graph is connected even with zero extra rows.

## A sign argument for sparse orthogonal columns

Put $p=n-r$. Ignore zero rows. Let $A_i$ be the support of row $i$ and $w_i=2^{1-|A_i|}$. There is a random collection of rows with **pairwise disjoint supports** whose inclusion probabilities $y_i$ satisfy

$$
0\le y_i\le w_i,\qquad \sum_i(w_i-y_i)\le p. \tag{1}
$$

To see this, independently sign the columns with uniform random signs. Mark every row whose nonzero entries now all have the same sign. The marking probabilities are $w_i$. Reverse the negative marked rows. On the marked set $I$ the row Gram matrix $B$ is entrywise nonnegative and $0\preceq B\preceq I_{|I|}$. The rank of $I_{|I|}-B$ is at most $p$, by compression of the complementary projection after row signing.

Each component of the support intersection graph on $I$ gives an irreducible nonnegative block. Eigenvalue one, when present, is its largest eigenvalue and simple by Perron–Frobenius. The same multiplicity bound holds on singletons. Consequently at least $|I|-p$ components occur. Retain one row per component by any fixed tie rule. This discards at most $p$ marks in every outcome and proves (1).

Here is a useful consequence. Put $a_i=\mathbf1_{A_i}$ and $T=\sum_i y_i a_i a_i^\top$. Each realized sum over retained rows consists of disjoint all-ones blocks of size at most $s$, with zeros elsewhere. Hence $T$ is positive semidefinite and $\|T\|_F\le\sqrt{sr}$. Call a row good if $y_i\ge2^{-s}$. There are at most $2^s p$ other nonzero rows by (1).

## Applying the bound to squared covariances

Consider every symmetric matrix in the entrywise box

$$
0\le W\le B_U=(b-a)^2(|U|^\top |U|)^{\circ2}.
$$

This includes $S^{\circ2}$, whose entries sum to $rH$. Define $M=\sum_{jk}W_{jk}$ and $J=\|W_+\|_F$ for the positive spectral part. By [the weighted cube proof, Section 2](pair-sphericity.md), for any set $E$ of ordered positions,

$$
M\le C_s r^{7/10}J^{3/5},\qquad
\sum_E W_{jk}\le C_s |E|^{7/13}J^{12/13}.
$$

Those steps use only the operator bound $\||U|\|_{\rm op}\le\sqrt{s}$ and the box. They adapt [Correia's weighted cube inequality](https://zenodo.org/records/25261405). Here and below $C_s$ may also depend on $a,b$.

On every position covered by a good row, $T_{jk}\ge2^{-s}$. Their total mass is at most

$$
2^s\langle T,W\rangle\le2^s\langle T,W_+\rangle\le 2^s\sqrt{sr}\,J.
$$

All remaining nonzero positions lie in the squares of the other supports, at most $s^2 2^s p$ ordered positions. Thus

$$
M\le 2^s\sqrt{sr}\,J+C_s p^{7/13}J^{12/13}. \tag{2}
$$

In particular $J$ exceeds any fixed constant once $M$ exceeds a sufficiently large multiple of $r\rho_{n,r}$. Minimizing $J^2/2$ over the box with this lower mass constraint supplies a single positive semidefinite separating weight of Frobenius norm one. The [quartic test and scale substitution, Sections 3–4](pair-sphericity.md) now give the upper bound. Neither the sign sampling nor $T$ is needed in the [numerical optimizer](pair_sphericity.py). For two observations take the normalized difference.

The [Gaussian lower bound](polar-mixture.md) uses at most two nonzeros per row, so applies for all these widths. For width one, $W$ is diagonal, $M\le\sqrt r J$, and the identity subdesign with zero padding already gives the diagonal lower bound. This completes the proof.

## Stability under a known approximation

Suppose instead that a known orthonormal basis $V$ of the same dimensions has width at most $s$ and $\|U-V\|_F^2\le\varepsilon$. The observation still uses $U$. A known rotation of the observed coordinates is allowed before this comparison. Separation of order

$$
\rho_{n,r}+\varepsilon/r
$$

suffices for $s\ge2$. This gives the sharp worst-case order over this class when $\varepsilon=O(r\rho_{n,r})$, since exact frames are included. We do not have a matching lower bound for the extra term.

Indeed let $S_0=V^\top\operatorname{diag}(v-\lambda)V$ using the **actual** $\lambda$. Expanding the difference of the two compressions gives $\|S-S_0\|_F\le 2(b-a)\sqrt\varepsilon$. Use the compact convex constraint on symmetric nonnegative $W$

$$
\sum_{jk}(W_{jk}-2(B_V)_{jk})_+\le 8(b-a)^2\varepsilon
$$

where the scalar positive part acts entrywise. It contains $S^{\circ2}$ by $(x+y)^2\le2x^2+2y^2$. Entries exceeding $4(B_V)_{jk}$ have total mass at most $16(b-a)^2\varepsilon$. On the remaining set repeat both bounds with twice the square-root envelope for $V$. In detail, compute the weighted cube sum using the spectral parts of the **whole** $W$ and then restrict its nonnegative summands. In the two Hölder bounds take $\sqrt{W_{jk}}$ zero outside the remaining set, so its operator norm is at most $2s(b-a)$. For the good rows use $\langle T,W\rangle$ on the whole matrix. This avoids any monotonicity assumption on $J$ under entry deletion. The separation argument goes through after allowing for the discarded mass. This relaxation needs a different feasible projection in numerical work.

## Scope

The [checks](check_sparse.py) enumerate signs and small orthogonal systems and include the connected square example. The proofs are by hand. The constants above grow rapidly with $s$. For general dense bases the [unrestricted testing gap](one-gaussian.md) remains. A related [support bound for a dense nuisance direction](haar-forest.md) limits when sparse bases can exist. See also [Krahmer, Kutyniok and Lemvig on sparse frames](https://na.math.uni-goettingen.de/pdf/sparse_matrices_in_frame_theory.pdf) for a different sparsity objective and [Dobriban et al.](https://arxiv.org/abs/1807.00347) on inference via squared projections. Priority for these testing results is unresolved.
