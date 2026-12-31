# A quartic test using overlaps of local eigenvectors

**Candidate hand proof under review · 31 December 2026**

[Earlier reflection test](half-leverage.md) · [Direction lemma](direction-audit.md#1-statements) · [Rational controls](check_gram_score.py) · [Research log](research/log/2026-12-31.md)

## 1. Proposed separation

Let $U$ be a known real matrix with $r\ge8$ orthonormal columns and any finite number $n$ of nonzero rows $\sqrt{h_i}a_i^\top$, where $\|a_i\|=1$. Observe one $x\sim N(0,\Sigma)$ with
$$
 \Sigma=U^\top\operatorname{diag}(v)U,\qquad 0<a\le v_i\le b,\qquad
 \lambda=\operatorname{tr}\Sigma/r,\quad S=\Sigma-\lambda I,\quad H=\|S\|_F^2/r.
$$
Write
$$
 D=\sum_i h_i(1-2h_i)_+,\qquad
 \ell=\log_2(2(r^4+r^2+8r+1)),\qquad A_* = r^{4/7}\ell .
$$
For fixed positive size and miss budgets summing to less than one, the proposed test of $H=0$ has sufficient separation
$$
 \boxed{H\ge C(A_*+\sqrt{D A_*})/r.} \tag{1}
$$
The constant depends only on the variance bounds and budgets. The normalized difference of two independent copies with a common unknown mean works as well.

At $h_i\ge1/2$ throughout, (1) gives $r^{-3/7}\log r$, improving the [earlier sufficient order](half-leverage.md#1-statement) $r^{-2/5}\log r$. This includes stacking any two orthogonal bases scaled by $1/\sqrt2$. Splitting small rows need no longer inflate a logarithm in $n$. The bound beats the [unrestricted upper bound](leverage-test.md) in order when $D=o(r^{13/14}/\log r)$. For $D\asymp r$ it gives only $r^{-3/14}\sqrt{\log r}$, so choose the earlier unrestricted test in that regime. The gap between $r^{-3/10}$ and $r^{-1/4}$ for general designs remains open. There is no matching lower bound here.

## 2. A local spectral inequality

Temporarily let $S$ be **any** random real symmetric matrix of size $r$ with finite second moments, without centering. Put
$$
 K_i=\mathbb E[S a_i a_i^\top S],\quad \rho_i=\|K_i\|_{\rm op},\quad
 \kappa=\|\mathbb E S^2\|_{\rm op},\qquad
 \Psi=\max_T \mathbb E T[S,S].
$$
The maximum is over fully symmetric four-tensors of Frobenius norm at most one with positive semidefinite (PSD) flattening on symmetric matrices. Brackets contract two slots per matrix. For arbitrary unit $a_i$ and positive $c_i$ with $\sum_i c_i a_i a_i^\top\preceq I$, we claim
$$
 R:=\sum_i c_i \rho_i\le r^{4/7}(6\Psi+\kappa). \tag{2}
$$

Fix $0<t\le\kappa$ and keep just the indices with $\rho_i\ge t$. Let $m$ be their total weight, assumed positive, and $L=\kappa/t$. Choose unit top eigenvectors $w_i$ of $K_i$. Then
$$
 t\sum_i c_i w_i w_i^\top\preceq\sum_i c_i K_i\preceq\mathbb E S^2,
 \qquad
 \mathbb E(a_i^\top S w_j)^2=w_j^\top K_i w_j\ge t(w_i^\top w_j)^2.
 \tag{3}
$$
The second inequality earns a contribution from different indices. It uses the eigenvectors of the second moments, common to the entire mixture.

Form matrices $A,B$ with columns $\sqrt{c_i}a_i a_i^\top,\sqrt{c_i}w_i w_i^\top$ respectively, vectorized with the Frobenius inner product. Testing against any symmetric $F$ and using $(a_i^\top F a_i)^2\le\|F a_i\|^2$ gives $\|A\|_{\rm op}\le1$ and similarly $\|B\|_{\rm op}\le\sqrt L$. Both squared Frobenius norms equal $m$. Let
$$
 M=B^\top B,\quad M_{ij}=\sqrt{c_i c_j}(w_i^\top w_j)^2,\quad d=\operatorname{tr}(M^2)/m .
$$
For $W=I$ or $M$ and $\eta>0$ take
$$
 T=\operatorname{sym}\left(\eta AWA^\top+\eta^{-1}BWB^\top+AWB^\top\right),
$$
averaging over all four slots. For $f=A^\top F,g=B^\top F$, pairing slots gives
$$
\begin{aligned}
 3T[F,F]&=\eta f^\top W f+\eta^{-1}g^\top W g+f^\top W g\\
 &+2\sum_{ij}W_{ij}\sqrt{c_i c_j}
 \left(\eta(a_i^\top F a_j)^2+\eta^{-1}(w_i^\top F w_j)^2+(a_i^\top F w_j)^2\right).
\end{aligned}
$$
The first line is nonnegative by PSD Cauchy–Schwarz. The second uses entrywise nonnegativity. Thus the flattening is PSD, and by (3), $\mathbb E T[S,S]\ge 2t\operatorname{tr}(WM)/3$.

* If $d\le L^{2/3}$, use $W=I,\eta=L^{1/6}$. Symmetrizing contracts the norm. Since $\|BB^\top\|_F^2=md$ and $\|AB^\top\|_F\le\sqrt m$, we have $\|T\|_F\le\sqrt m(\eta+\sqrt d/\eta+1)\le3\sqrt m L^{1/6}$. The trace reward is $m$.
* Otherwise use $W=M,\eta=\sqrt L$. Bounding both outer factors in operator norm gives $\|T\|_F\le\sqrt{md}(\eta+L/\eta+\sqrt L)=3\sqrt{mdL}$. Now the trace reward is $md$.

Both give $\Psi\ge(2/9)t\sqrt m L^{-1/6}$. Thus $m(t)\le\min(r,(9/2)^2\Psi^2\kappa^{1/3}t^{-7/3})$, also for $t>\kappa$ when the set is empty. Integrating from zero to infinity, splitting at equality, gives
$$
 R\le \tfrac74(9/2)^{6/7}r^{4/7}\Psi^{6/7}\kappa^{1/7}.
$$
Weighted AM–GM gives (2). If either factor vanishes every positive level is empty.

## 3. Clipping the reflection and reducing the number of labels

Take **any** random vector $d$ on a finite probability space. No box constraint or trace condition is imposed at this stage. Set $S=S(d)=U^\top\operatorname{diag}(d)U$ and regard $d_i$ as a vector $z_i$ in real $L^2$. Define
$$
 M_0=\mathbb E\|S\|_F^2,\quad e_i=(1-2h_i)_+,\qquad
 N=\sum_i h_i e_i \|z_i\|^2 .
$$
We will prove
$$
 M_0^2\le12 A_* (M_0+N)(6\Psi+\kappa). \tag{4}
$$
In (2) use $c_i=h_i$. The $a_i$ there are **unit** row directions. The weight $h_i$ enters once in $R$.

**Reflection on the given frame.** Put $P=UU^\top$, $X=P\operatorname{diag}(d)P=USU^\top$, $Y=(I-P)\operatorname{diag}(d)(I-P)$, and write $x_{ij}$ for the $L^2$ entries of $X$. With inner products summed over entries and averaged over draws, $X\perp Y$ and
$$
 \|X\|^2=M_0,\qquad \|Y\|^2=M_0+\sum_i(1-2h_i)\|z_i\|^2.
$$
Indeed the quadratic forms in $d$ have coefficients $P_{ij}^2$ and $(\delta_{ij}-P_{ij})^2$. The difference $Z=X-Y$ has entries $(P_{ij}-\delta_{ij}/2)(z_i+z_j)$. Set its diagonal to zero wherever $h_i<1/2$, obtaining $\bar Z$. This removes exactly $\sum_i e_i^2\|z_i\|^2$ from the squared norm, giving
$$
 \|\bar Z\|^2\le2M_0+2N,\qquad
 M_0=\langle\bar Z,X\rangle-\sum_i e_i\langle z_i,x_{ii}\rangle.
$$
The minus sign comes from $Z_{ii}=-e_i z_i$ at the removed entries. Since $\|x_{ii}\|^2\le h_i^2\rho_i$, Cauchy–Schwarz bounds the absolute diagonal correction by $\sqrt{NR}$.

For the other term let $\Pi_{ij}$ project onto the line of $z_i+z_j$ (zero for zero sum). Use the [two-vector bound](direction-audit.md#1-statements), or just the [earlier signed-label argument](half-leverage.md#2-a-local-spectral-bound-for-any-mixture), to get PSD matrices $E_i$ with $E_i+E_j\succeq\Pi_{ij}$ including $i=j$, and $\operatorname{tr} E_i\le\frac12\log_2(2n)$. The operator $G_i$ taking $q\in\mathbb R^r$ to $q^\top S a_i\in L^2$ satisfies $G_i^*G_i=K_i$. Tightness gives $\sum_j x_{ij}x_{ij}^*=h_i G_iG_i^*$. Hence
$$
 \sum_{ij}\|\Pi_{ij}x_{ij}\|^2\le2\sum_i h_i \operatorname{tr}(E_iG_iG_i^*)\le R\log_2(2n).
$$
Every entry of $\bar Z$ lies in its corresponding line. Consequently
$$
 M_0\le \sqrt{(2M_0+2N) R\log_2(2n)}+\sqrt{N R}. \tag{5}
$$

**Reducing labels for the proof only.** Project all $z_i$ onto the span of the entries of $S$. This keeps $S$ unchanged by linearity and decreases $N$ weakly. Keep the rows with $h_i\ge1/4$ (at most $4r$). Among smaller rows preserve the sum of
$$
 h_i\big(a_i a_i^\top,\ a_i a_i^\top\otimes z_i,\ \|z_i\|^2\big)
$$
using at most $r^2+r^4+1$ positive coefficients in place of the old weights. Indeed the vector inside the parentheses lies in a space of at most that dimension. Given a dependence, orient it to have a positive component and subtract the largest multiple from the weights preserving nonnegativity. This eliminates at least one term each time. Split any new weight $w>1/4$ into $\lceil4w\rceil$ equal copies. This adds at most $4r$ rows by the trace constraint.

The resulting frame is tight and represents exactly the same random $S$. Its penalty $N'$ is at most $2N$, since originally $e_i>1/2$ on the reduced part and its total weighted squared length was preserved. Apply (5) to this frame, **recomputing** $R'$ on it. Squaring gives $M_0^2\le[4\ell(M_0+2N)+4N]R'$. Equation (2) applies with unchanged $\Psi,\kappa$, proving (4). The reduction may depend on the mixture. The next step removes this dependence from the test.

## 4. A common tensor for the original design

For any fixed $0<u\le1$ there is a fully symmetric PSD flattening $T$ with $\|T\|_F\le6$ and a PSD matrix $J$ with $\operatorname{tr}J\le1$ such that simultaneously for all deterministic $d\in\mathbb R^n$,
$$
 T[S(d),S(d)]+\operatorname{tr}(J S(d)^2)
 \ge \frac{u\|S(d)\|_F^2-u^2\sum_i h_i e_i d_i^2}{12 A_*}. \tag{6}
$$
To see this take the compact convex set of coefficient matrices of left minus right as $T,J$ vary. If disjoint from the PSD cone, strict separation gives a PSD matrix with strictly negative pairing against the entire set. Write this matrix as $\mathbb E dd^\top$ for a finite distribution by spectral decomposition. The maximum expected left side is $6\Psi+\kappa$. For $M_0+N>0$, (4) contradicts separation since
$$
 M_0^2/(M_0+N)\ge 2uM_0-u^2(M_0+N)\ge uM_0-u^2N .
$$
If both vanish the expected right side is zero, again impossible. Thus (6) is a design-only semidefinite feasibility problem.

Take $u=\min(1,\sqrt{A_*/D})$, using one if $D=0$. Now specialize to $d_i=v_i-\lambda$. Then $|d_i|,\|S\|_{\rm op}\le b-a$. Writing $\psi=T[S,S]$ gives
$$
 \psi\ge u rH/(12 A_*)-(1+1/12)(b-a)^2.
$$
Under (1) this can be made arbitrarily large uniformly by increasing $C$.

## 5. One observation and an estimated scale

Reject for large
$$
 Q(\hat\lambda),\qquad Q(t)=T[xx^\top,xx^\top]-6t T[I,xx^\top]+3t^2T[I,I],
 \qquad \hat\lambda=x^\top x/r .
$$
Gaussian Wick expansion at covariance $\Sigma$ gives mean $3\psi$ for $Q(\lambda)$. Its centered terms are the fourth Wick polynomial contracted with $T$ and the second Wick polynomial contracted with $6(T:S)$, where colon contracts a matrix into two slots. By orthogonality their total variance is at most
$$
 24 b^4\|T\|_F^2+72b^2\|T:S\|_F^2,\qquad \|T:S\|_F^2\le6\psi
$$
by the PSD flattening and its norm bound. For $\Delta=\hat\lambda-\lambda$ the exact difference is
$$
 -6\Delta\{T[I,xx^\top-\Sigma]+T[I,S]\}+3\Delta^2T[I,I].
$$
A centered Gaussian quadratic form with matrix $F$ has fourth norm at most $60^{1/4}b\|F\|_F$ by diagonalizing in standard normals and expanding the fourth power. Thus $\|\Delta\|_4=O_b(r^{-1/2})$, and the random term in braces has fourth norm $O_b(\sqrt r)$. Also $|T[I,S]|\le\sqrt{6r\psi}$ and $|T[I,I]|\le6r$. Hölder gives $\|Q(\hat\lambda)-3\psi\|_2\le C_b(1+\sqrt\psi)$. A sufficiently large constant cutoff controls size at $\psi=0$. The same second moment bound controls misses for sufficiently large $\psi$, proving the proposed implication. See also the [scale audit](half-certificate.md#4-checking-the-unknown-scale).

No finite-sample power guarantee with small constants is intended. Equation (6) allows a general tensor and does not follow from the numerical implementation of the earlier restricted weights.

## 6. Controls and prior work

Run `python3 -B check_gram_score.py`. It averages all 24 slot permutations explicitly, checks 72 contractions in dimensions two through four, integrates Gaussian monomials for four tensors at unequal variances (including the bias from scale substitution), and checks 16 clipped reflection examples with repeated rows. These finite checks isolate algebraic steps. They do not verify separation, the asymptotic rate or power.

A failed shortcut explains why (3) matters. In dimension $m+1$ take $S=I$, $a_i=e_i$ for $1\le i\le m$, and $w_i=(4e_0+3e_i)/5$ with unit weights. The individual squared correlations are $9/25$, but the contribution $\sum_{ij}M_{ij}(a_i^\top S w_j)^2$ is just $9m/25$, strictly below $(9/25)\operatorname{tr}(M^2)$ for $m>1$. The script checks three sizes. A lower bound on each diagonal correlation cannot replace eigenvector alignment. Concentrating the $w_i$ increases the cost of the old score. For actual top eigenvectors it also increases the reward of the second score.

The starting point is the squared projection in [Dobriban et al.](https://arxiv.org/pdf/1807.00347#page=19) and the [Hadamard estimator code](https://github.com/dobriban/Hadamard). [Covariance Identification from Regression Residuals](https://arxiv.org/pdf/2610.41722#page=4) studies which functionals can be identified at the population level. Here different raw profiles can agree after projection, so the target is deviation of the residual covariance itself. [Shinkyu](https://arxiv.org/abs/2210.17339) studies Lasso residuals and asymptotic null calibration. Our proposed result concerns uniform power at a design-dependent separation. The fourth-power overlap sum is familiar from frame potentials. The part to check for precedents is the choice between two PSD scores using (3), followed by separation for a single tensor. No originality claim or Lean verification of (1) is intended.
