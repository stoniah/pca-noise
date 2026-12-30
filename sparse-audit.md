# Auditing the one-vector upper bound and removing the exponential width cost

**Hand proof · 30 December 2026**

[Original test](pair-sphericity.md) · [Sign proof](sparse-frames.md) · [All designs](leverage-test.md) · [Lower bound audit](polar-audit.md) · [Checks](check_leverage.py)

The earlier random signing proof charges up to $2^s$ times the fitted rank to exceptional rows when each basis row has width at most $s$. That marking probability really can be exponentially small. A different argument uses how little a projection can change a diagonal matrix in rank. It needs a second quartic score and a tighter set of possible squared covariance entries.

## 1. Statement

Use the [centered one-vector experiment](leverage-test.md). Thus $P=UU^\top$ has rank $r\ge8$ in $n$ rows, $U^\top U=I_r$, $p=n-r$, $0<a\le v_i\le b$, $a<b$. Write $d=v-\lambda\mathbf1$, $S=U^\top\operatorname{diag}(d)U$ with $\lambda$ the mean eigenvalue of the observed covariance, and $H=\|S\|_F^2/r$. Keep the fixed error budgets of the earlier theorem.

**Upper bound.** For any integer $s\ge1$ bounding the number of nonzeros per row of $U$, it suffices to have
$$
H\ge\frac{C}{r}
\left(\sqrt r+\min\left\{s^{16/13}p^{7/13},\ s^{4/5} r^{7/10},\ L^{3/4}\right\}\right).
\tag{1}
$$
Here $L=\sum_{i:P_{ii}\le 2/3}P_{ii}$ and $C$ depends only on the variance bounds and error budgets. In particular it is **independent of width**. The last term uses the separate [leverage test](leverage-test.md). The design is known so the choice of bound can be made before observing the vector. All statements apply also to the normalized difference of two observations with arbitrary common mean.

For fixed $s\ge2$ the [matching worst-design lower bound](polar-audit.md) has numerator of order $\sqrt r+\min(p^{7/13},r^{7/10})$. The changes of regime are at $p=r^{13/14}$ and $p=r^{13/10}$. At $p=0$ only the floor remains. At $s=1$ the diagonal test gives the floor for all $p$. For growing $s$ the powers of $s$ in (1) are sufficient and may be improvable. For instance $s=O(\log r)$ at $n=2r$ now costs at most a factor of order $(\log r)^{16/13}$ over the fixed-width worst-case rate.

## 2. A rank calculation for a whole collection of profiles

We need a bound stable under convexification. Take **any** random vector $d$ with second moment matrix $Z\succeq0$, $Z_{ii}\le (b-a)^2$. No mean restriction is needed. This is a deterministic device for choosing test weights. The original alternatives enter via $Z=dd^\top$. Use
$$
A=P\circ P,\quad W_{jk}=\mathbb E S_{jk}^2,\quad M=\sum W_{jk}=\operatorname{tr}(AZ),\quad
y=\operatorname{diag}(P\operatorname{diag}(d)P)=Ad,\quad
Y=\mathbb E\|y\|^2=\operatorname{tr}(A^2 Z).
$$
All these second moments are linear in $Z$. In particular $W_{jk}=t_{jk}^\top Zt_{jk}$ for $(t_{jk})_i=U_{ij}U_{ik}$. In (1) $M=rH$ at an actual profile. With $J=\|W_+\|_F$ for the positive spectral part, we will prove
$$
M\le C s^{4/5} r^{7/10} J^{3/5},\qquad
M\le C\left(Y+s^{16/13}p^{7/13}J^{12/13}\right).
\tag{2}
$$

### Diagonal tails of a low-rank error

For any draw put $D=\operatorname{diag}(d)$ and
$$
E=D-PDP=(I-P)D+PD(I-P),\qquad \ell=\operatorname{diag} E=d-y.
$$
This has rank at most $k=2p$, and $\|\operatorname{off}(E)\|_F\le\|S\|_F$, since $PDP=USU^\top$. Here $\operatorname{off}$ deletes the diagonal. Set $\sigma_i=(\mathbb E\ell_i^2)^{1/2}$. These scales are determined by the diagonal of $(I-A)Z(I-A)$, so changing the law of $d$ while preserving $Z$ leaves them unchanged.

**Lemma.** There is one fixed set $I$ of at most $C p$ rows with
$$
\sum_{i\notin I}\sigma_i\le C\sqrt{pM}.
\tag{3}
$$
It may depend on $Z$. Choosing different exceptional rows for each draw and then taking expectations would not prove this assertion.

First fix a scalar realization and delete the $k$ largest absolute diagonal entries, or all if fewer. The squared diagonal tail is at most $\|\operatorname{off}(E)\|_F^2$. This is the diagonal case of [Eckart–Young](https://doi.org/10.1007/BF02288367), using $E$ as approximant. Directly, project $\operatorname{diag}(\ell)$ off the column space of $E$. The squared residual is $\sum_i(1-\pi_i)\ell_i^2$ for the column projection diagonal $\pi\in[0,1]^n$ of sum at most $k$. This is at least the squared tail and at most the squared approximation error.

On the remaining principal submatrix the rank is still at most $k$ and the Frobenius norm is at most $\sqrt2\|\operatorname{off}(E)\|_F$. Its absolute diagonal sum is at most its nuclear norm, by testing against a diagonal sign matrix. Consequently, for every $T>0$,
$$
\sum_i \min(|\ell_i|,T)\le k T+\sqrt{2k}\|S\|_F.
\tag{4}
$$
For the second-moment problem we are free to realize $d=Z^{1/2}\xi$ with independent fair signs. This artificial draw need not be an admissible variance profile. Each $\ell_i$ is a sign sum, so $\mathbb E\ell_i^4\le3\sigma_i^4$. For nonzero $\sigma_i$, Cauchy–Schwarz on the part with $|\ell_i|\ge\sigma_i/2$ gives probability at least $3/16$. Taking expectations in (4) therefore gives
$$
\frac3{32}\sum_i\min(\sigma_i,T)\le kT+\sqrt{2kM}.
$$
For $pM>0$ choose $T=\sqrt{M/p}$ and $I=\{i:\sigma_i\ge T\}$. This proves (3) with $|I|\le(128/3)p$. For $p=0$ we have $E=0$. For $M=0$ the same truncated inequality divided by $T$ and sent to zero shows at most $(32/3)k$ nonzero $\sigma_i$. This also explains why using the untrimmed norm of $E$ could fail. A diagonal error can be large on a small set even when $S=0$.

## 3. Combining the rank calculation with the weighted cube

Let $R_{jk}=\sqrt{W_{jk}}$. Minkowski gives $0\le R\le (b-a)|U|^\top |U|$ entrywise, so $\|R\|_{\rm op}\le s(b-a)$ by applying rowwise Cauchy–Schwarz to $|U|$. For any set of ordered entries $F$, the [weighted cube bound](pair-sphericity.md) gives
$$
\begin{aligned}
\sum_F W_{jk}&\le C J^{3/5}s^{1/10}\left(\sum_F R_{jk}\right)^{7/10},\\
\sum_F W_{jk}&\le C J^{12/13}s^{2/13}|F|^{7/13}.
\end{aligned}
\tag{5}
$$
For clarity put $a_j=(W_+)_{jj}$, omit zero rows and use the nonnegative arrays $W_{jk}^3/\sqrt{a_j a_k}$ and $R_{jk}a_j a_k$. Their full sums are at most $8J^2$ and $s(b-a)J^2$. The first estimate follows by the Schur cube argument audited below. For the second use $\|a\|\le J$. In Hölder the two powers are $(1/5,1/10)$ followed by $R^{7/10}$, or $(4/13,2/13)$ followed by $1^{7/13}$. These give exactly one power of $W$ and cancel the two $a$ factors. The sums use the positive part of the **original** matrix even for a restricted set. Taking all entries and $\sum R_{jk}\le s(b-a)r$ proves the first inequality in (2).

The positions covered by supports of the rows in $I$ number at most $s^2 |I|$. By the second line of (5) they contribute at most $C J^{12/13}s^{16/13}p^{7/13}$. Outside those positions,
$$
R_{jk}\le V_{jk}+T_{jk},\qquad
V_{jk}=\left(\mathbb E (U^\top\operatorname{diag}(y)U)_{jk}^2\right)^{1/2},\qquad
T_{jk}=\sum_{i\notin I}\sigma_i |U_{ij}U_{ik}|.
$$
The compression is a contraction in Frobenius norm, so $\sum V_{jk}^2\le Y$. Also
$$
\sum T_{jk}=\sum_{i\notin I}\sigma_i\|u_i\|_1^2\le C s\sqrt{pM},
$$
where $u_i^\top$ is row $i$ and $\|u_i\|\le1$. Entries with $R\le2V$ contribute at most $4Y$. On the others $R\le2T$, so the first line of (5) bounds their mass by
$$
C J^{3/5}s^{4/5}p^{7/20}M^{7/20}.
$$
If this term accounts for at least half the total, divide by $M^{7/20}$ and raise to $20/13$. Otherwise the first two contributions control $M$. This proves (2), including boundary cases. The argument does not assert that the original entrywise box has the stronger property. It uses a common second moment of coefficients for all entries.

## 4. How to choose the tests

Split the size budget between the following two tests. Use the full miss budget for each, since one adequate signal suffices.

1. Use [the residual quartic (5)](leverage-test.md) with $g_i=1/\sqrt r$ on nonzero rows. Its true-scale expectation is $\sum_i y_i^2/(h_i\sqrt r)\ge Y/\sqrt r$ for a deterministic profile, where $h_i=P_{ii}$. Hence $Y>K\sqrt r$ suffices for a sufficiently large fixed $K$.
2. On the compact convex set
   $$
   Z\succeq0,\qquad Z_{ii}\le(b-a)^2,\qquad \operatorname{tr}(A^2 Z)\le K\sqrt r,\qquad \operatorname{tr}(A Z)\ge m_0
   $$
   minimize $\|W(Z)_+\|_F^2/2$. Compactness follows from $|Z_{ij}|^2\le Z_{ii}Z_{jj}$. If the set is empty skip this test. Otherwise choose $C_*=(W_*)_+/\|(W_*)_+\|_F$ at a minimizer. The objective is half squared distance to the negative semidefinite cone, with gradient $W_+$ in $W$. Every feasible $W$ therefore satisfies $\langle C_*, W\rangle\ge\|(W_*)_+\|_F$. For positive $m_0$ the latter is positive by the all-ones Rayleigh quotient. By (2) it exceeds any prescribed constant at a sufficiently large multiple of $\sqrt r+\min(s^{16/13}p^{7/13},s^{4/5}r^{7/10})$ for $m_0$. Use the [pair quartic](pair-sphericity.md) with this fixed weight.

The old [box optimizer](pair_sphericity.py) does not solve this second-moment problem. The latter is a convex existence proof. No practical runtime or finite-iteration power guarantee is claimed.

**Known approximation.** If a known orthonormal $V$ of width $s$ has $\|U-V\|_F^2\le\varepsilon$ after alignment, the first two width-dependent bounds in (1) still suffice with an additive $C\varepsilon/r$. Optimize using the actual $U$ in step 2. For the proof compare $S_U,S_V$ using the same random $d$, allowing either compression to have nonzero trace. Then $\mathbb E\|S_U-S_V\|_F^2\le4(b-a)^2\varepsilon$ by expansion and the diagonal bound on $Z$. Likewise $\|P_U-P_V\|_F\le2\sqrt\varepsilon$ and expanding $P_U D P_U-P_V D P_V$ gives $Y_V\le2Y_U+32(b-a)^2\varepsilon$ by the same reasoning. Thus $M_V\le2M_U+8(b-a)^2\varepsilon$. Delete from the mass sum the positions with $R_U>2R_V$. Their $W_U$ mass is at most $16(b-a)^2\varepsilon$ by the reverse triangle inequality in second norm. On the rest use (5) with $J_U$, restricting its sums there and bounding the masked $R_U$ by $2R_V$ for the operator estimate. Apply (3) to $V$ and bound $R_U$ on the retained positions outside its exceptional supports by twice the sum of the two arrays in Section 3 for $V$. When $\varepsilon\le M_U$ we may use $M_V\le C M_U$ and absorb the same power as before. Otherwise the error term alone suffices. Sharpness in $\varepsilon$ is open.

## 5. Adversarial checks on the earlier proof

* **Signs.** For support size $j>0$, the probability of agreement up to global reversal is $2^{1-j}$. After orientation, the row Gram matrix on marked rows is nonnegative, with a strictly positive entry exactly at each support overlap. The signed complementary projection still has rank $p$. The multiplicity of eigenvalue one in that Gram matrix is at least the number of marks minus $p$ and at most the component count by Perron–Frobenius, even when some components have spectral radius below one. This proves the claimed loss of at most $p$ marks in each draw. Zero rows must be excluded. There is no need to assert independence of marks.
* **Cube and width two.** For $W=X-Y_-$ with positive and negative spectral parts, $X_{ii}=0$ forces both corresponding rows zero since $W_{ii}\ge0$. On other rows evaluate the entrywise cube of $Y_-$ at $X_{ii}^{-1/2}$. Its weighted negative absolute cubes cannot exceed the positive ones, bounded in turn by the absolute cubes of $X$. Since $W_{ij}\le|X_{ij}|+(-Y_{-,ij})_+$, the factor eight follows. This is the weighted argument of [Correia, Lemma 2.1](https://zenodo.org/records/25261405) applied to a new envelope. For width two the earlier count also checks out. A connected component of $l\ge3$ columns takes at least $2(l-1)$ rows by orthogonality. For $u$ rows it has at most $l+u\le7(u-l)$ possible ordered positions. Size two components can have no excess and must be charged separately.
* **Independent variance proof.** Write $C$ for a fixed positive semidefinite unit Frobenius weight, $c=\operatorname{diag} C$, $u=\operatorname{diag}S$, $D_0=u^\top C u$. The pair statistic at the true scale has mean $D_0+2\langle C,W\rangle$. Under $x=\Sigma^{1/2}z$, $z$ standard Gaussian, its fourth Hermite component has variance at most $24b^4$ by transporting the symmetrization of $\sum C_{ij}e_i^{\otimes2}\otimes e_j^{\otimes2}$ through the four slots. The second component has coefficient matrix $2\Sigma^{1/2}(\operatorname{diag}(Cu)+2C\circ S)\Sigma^{1/2}$ by contracting two slots against $S$ in all six ways. Its variance is twice the squared Frobenius norm, $O_b(1+D_0)$ since $C^2\preceq C$ and $|S_{ij}|\le b$. Orthogonality recovers the earlier variance bound without Poincaré.
* **Unknown scale.** With $z_\lambda=x^{\circ2}-\lambda\mathbf1$ and $\Delta=\|x\|^2/r-\lambda$, the substitution changes the pair statistic by $-2\Delta(\mathbf1^\top C+2c^\top) z_\lambda+\Delta^2(\mathbf1^\top C\mathbf1+2\operatorname{tr}C)$. The terms linear in $\lambda\Delta\operatorname{tr}C$ cancel. The coefficient of $\Delta$ has fluctuation $O_P(\sqrt r)$ by $\operatorname{Cov}(z_\lambda)=2\Sigma\circ\Sigma$, and mean $O_b(\sqrt{rD_0}+\sqrt r)$ by weighted Cauchy–Schwarz. The quadratic coefficient is at most $r+2\sqrt r$. Since $\Delta=O_P(r^{-1/2})$, this is uniformly $O_P(1+\sqrt{D_0})$, dominated by $D_0+2\langle C,W\rangle$ for a sufficiently large separating value. These probability bounds mean constants for any fixed failure budget. Simulation ranks are conservative at ties. The old upper proof needs no rate correction.

[Checks](check_leverage.py) exercise the matrix inequalities, including vector-valued diagonal tails and the change to a nearby basis, and the score identities. They are separate from the [original enumeration](check_sparse.py). The scalar rank and nuclear norm steps use classical approximation facts. [Masked low-rank approximation](https://doi.org/10.4230/LIPIcs.ITCS.2021.6) also studies fitting the off-diagonal entries. Here the low-rank error comes from a known projection, and a single exceptional set is needed for all the coordinate second moments. The improvement in the dependence on $s$ is relative to our own sign argument. Its originality is unresolved.
