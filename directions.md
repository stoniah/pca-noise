# Covering every pair direction with a logarithmic trace budget

**Candidate hand proof under review · 31 December 2026**

[Sharper finite-channel proof](direction-audit.md) · [One-vector sphericity application](half-leverage.md) · [Exact checks](check_directions.py) · [Channel quadrature](direction_test.py)

The statistical question was how to find a useful direction at each row of a dense projection without knowing the variances. A geometric lemma emerged that also bears on the conjecture immediately following [Briët, Dvir, Hu and Saraf, Theorem 1.3](https://arxiv.org/pdf/1402.6952#page=3). Section 3 gives the proposed implication for **general two-query approximate LDCs over the reals**, including pairs at arbitrarily different scales. This implication and its originality need independent review.

**Audit update.** A [finite observation argument](direction-audit.md#2-a-finite-experiment-for-the-trace-bound) rederives (1) without Gaussian differentiation. Treating the four signed labels of a pair together improves (5) to $\log_2(2n)\ge2\delta\alpha^2d$. Representatives of antipodal cube vertices attain equality. The original, weaker argument is retained below for comparison.

## 1. The direction inequality

For a vector $z$, let $P_z$ project orthogonally onto its line, with $P_0=0$. Given a list $x_1,\ldots,x_N$ in a real Euclidean space, there exist positive semidefinite matrices $A_i$ satisfying
$$
\boxed{\quad A_i+A_j\succeq P_{x_i-x_j},\qquad
\operatorname{tr} A_i=\tfrac12\log_2(N/m_i) \quad}
\tag{1}
$$
where $m_i$ is the multiplicity of the point $x_i$. The same matrices work simultaneously for all pairs. In particular every directional quadratic form of the left hand side dominates the corresponding squared projection.

The constant $1/2$ cannot be reduced. For the $2^d$ vertices of the Boolean cube, test each edge in its coordinate direction. Sum over the $d$ perfect matchings. The resulting left side is $\sum_i\operatorname{tr} A_i$, and the right side is $2^d d/2$. Here $A_i=I/2$ works.

## 2. A separate budget at every vertex

Write $p_i(y,t)$ for the density of $N(x_i,t I)$, $p=N^{-1}\sum_i p_i$ and $m(y,t)=\sum_i p_i x_i/\sum_i p_i$. Use natural logarithms for the channel calculation. Set
$$
 A_i=\frac1{4\log 2}\int_0^\infty\!\!\frac{dt}{t^2}
 \int p_i(y,t)(x_i-m(y,t))(x_i-m(y,t))^\top\,dy .
\tag{2}
$$

**Trace.** The relevant information identity is [Verdú's mismatched estimation formula](https://ieeexplore.ieee.org/abstract/document/5508632), specialized to a point input estimated using the uniform prior on the list. Here is a derivation checking the endpoints and constant. Put $D_i(t)=\int p_i\log(p_i/p)$. Each density solves the heat equation with generator $\Delta/2$. Differentiate and integrate by parts,
$$
\begin{aligned}
2D_i'(t)
 &=\int (\Delta p_i)\log(p_i/p)-\int (p_i/p)\Delta p\\
 &=-\int p_i\|\nabla\log p_i-\nabla\log p\|^2
 =-t^{-2}\int p_i\|x_i-m\|^2 .
\end{aligned}
$$
On compact intervals of positive times the scores grow at most linearly, the log ratio has at most quadratic growth and $p_i/p\le N$. Gaussian decay justifies these operations. At infinity $0\le D_i(t)\le N^{-1}\sum_j\|x_i-x_j\|^2/(2t)$ by convexity. At zero the upper bound is $\log(N/m_i)$ by the pointwise density ratio. For a lower bound take the binary event of a fixed small ball containing $x_i$ and no other distinct point. Its probabilities under $p_i,p$ tend to $1,m_i/N$. The log-sum inequality gives the matching limit, with the single distinct point case immediate. Integration proves (1)'s trace and makes every entry of (2) absolutely integrable.

**Matrix order.** Fix distinct locations $x_i,x_j$ and write $b=(p_i x_i+p_j x_j)/(p_i+p_j)$. For any predictor $a=a(y,t)$,
$$
\begin{aligned}
 p_i(x_i-a)^{\otimes2}+p_j(x_j-a)^{\otimes2}
 &=\frac{p_i p_j}{p_i+p_j}(x_i-x_j)^{\otimes2}
   +(p_i+p_j)(b-a)^{\otimes2}.
\end{aligned}
\tag{3}
$$
Here $u^{\otimes2}=uu^\top$. With $a=m$ the first term alone is a lower bound. After integration with the weight of (2), this term is exactly the sum of the two matrices calculated for the **two-point list alone**, since its own predictor is $b$. Their sum is supported on the difference line and has trace $1/2+1/2=1$. Hence it is $P_{x_i-x_j}$. Equal locations impose no constraint. This proves (1).

The normalization can also be checked by the [Gaussian I–MMSE identity](https://arxiv.org/abs/cs/0412108) with an equiprobable binary input. Its integral of the average squared error over signal-to-noise ratio $1/t$ is $2\log 2$. The sum in (3) uses twice the average. Averaging over the full list at the start would obscure the individual trace budgets.

## 3. Two-query spans and the approximate code conjecture

Let $v_1,\ldots,v_n\in\mathbb R^d$, with repetitions and zeros allowed. Normalize each nonzero vector to length one to obtain $u_i$, retaining zeros. Apply (1) to the $2n$ labelled points $\pm u_i$ and write $B_i=(A_{i,+}+A_{i,-})/2$. Averaging over simultaneous sign reversal gives both inequalities
$$
B_i+B_j\succeq P_{u_i-u_j},\qquad B_i+B_j\succeq P_{u_i+u_j},
\qquad \operatorname{tr} B_i\le\tfrac12\log_2(2n).
$$
When both vectors are unit, their sum and difference are orthogonal and span the desired subspace. This remains true for collinear unit vectors with the zero projection convention. With one zero vector the two projections coincide, so their sum still dominates the span projection. Thus
$$
 \Pi_{\operatorname{span}(v_i,v_j)}\preceq
 P_{u_i-u_j}+P_{u_i+u_j}\preceq 2(B_i+B_j).
\tag{4}
$$
The factor two on the right arises from adding separate bounds. Dominating two perpendicular projections separately need not give dominance of their sum.

In [Definition 1.2 of the cited paper](https://arxiv.org/pdf/1402.6952#page=3), coordinate $k$ has a matching $M_k$ of disjoint index pairs. On each pair a unit vector in the span has absolute $k$th component at least $\alpha$. Equivalently $\|\Pi_{\operatorname{span}(v_i,v_j)}e_k\|\ge\alpha$. The total number of matched pairs, counted with their labels, is at least $\delta d n$. Test (4) on $e_k$ and sum,
$$
\alpha^2\delta d n
\le \sum_k\sum_{\{i,j\}\in M_k}\|\Pi_{\operatorname{span}(v_i,v_j)}e_k\|^2
\le 2\sum_i \operatorname{tr} B_i\le n\log_2(2n).
$$
Each vertex is used at most once **per coordinate**. No matching condition across different coordinates was used. This yields
$$
\boxed{\log_2(2n)\ge\delta\alpha^2 d.}
\tag{5}
$$
For positive density $n\ge2$, so $\log_2 n\ge\delta\alpha^2d/2$. For simple codes with the original differences already in the required directions, use (1) directly to obtain $\log_2 n\ge 2\delta\alpha^2 d$, with equality on the cube. Normalizing the vectors of a simple code first could destroy its difference property.

**Scope.** The exponent in (5) is the order conjectured just after Theorem 1.3. That paper gives a general exponent proportional to $\alpha\delta\sqrt d$ and treats large $\alpha$ and bounded edge lengths separately. The proof here uses established Gaussian channel identities. The pairwise matrix comparison is the step to check for precedents. Searches included approximate LDCs, two-query span and difference conditions, Gaussian estimation, MMSE and geometric dimension bounds. They are insufficient to establish priority or the current open status of the conjecture. This is a geometric statement for the real-vector model of that definition. It gives no result here for three queries.

## 4. Finite checks

Run `python3 -B check_directions.py` for rational checks of the cube count and the two-line decomposition against a direct Gram inverse through dimension five, also checking collinear pairs. Run `python3 -B direction_test.py` with NumPy and SciPy for independent quadrature of (2) after changing variables to $1/\sqrt t$. At 120 nodes in each variable and cutoff 18 the largest trace discrepancy was below $6\cdot10^{-15}$ for a pair and a square. At 80 nodes an apparent negative eigenvalue around $-6\cdot10^{-9}$ disappeared to roundoff on refinement. A five-point list containing a repeat gave maximum trace error below $3\cdot10^{-10}$ at 120 nodes and minimum pair slack about $0.16715$ on distinct locations. These are finite floating-point checks. The integral identity and all-pair conclusion rely on the hand argument above.

## 5. An independent information calculation for the matching bound

There is a way to check the factor in (5) without assigning a matrix to each vertex. Let $J$ be a uniform label on the original list, $X=x_J$ and $Y_s=\sqrt{s}X+G$ for standard Gaussian noise. For coordinate $k$ define
$$
 E_k(s)=\mathbb E\operatorname{Var}(X_k\mid Y_s).
$$
For any matching of original labels, reveal the pair containing $J$, using singleton sets for unmatched labels. The law of total variance gives a lower bound on $E_k$ by the sum of the binary conditional errors with weights $2/N$. For each distinct pair the error vector lies along the difference. Its integrated squared length is $2\log 2$ by binary I–MMSE, so the integrated coordinate error is $2\log 2$ times the squared directional cosine. A zero difference contributes zero. Now use a different matching for each coordinate and sum. Vector I–MMSE bounds the total integral by $2H(X)\le2\log N$, using discrete entropy in nats. Indeed the integral up to any finite signal-to-noise ratio equals twice the corresponding mutual information. The binary limit reaches the binary entropy because distinct points can be distinguished with probability tending to one. This gives the simple-code estimate directly.

For the span calculation use a uniform label on the $2n$ signed list of normalized vectors. A matching of original pairs yields two matchings on signed labels. One pairs equal signs, the other opposite signs, always using both copies. Each separately gives a lower bound. Average the two lower bounds for each coordinate. Every original edge occurs twice in each lifted matching and every signed edge has probability $1/n$. Its two squared directional cosines sum to at least the squared span projection by (4). Thus $\int E_k(s)\,ds$ is at least $(2\log 2)/n$ times the sum of squared span projections in $M_k$. Summing and bounding by $2\log(2n)$ proves (5) again. The argument uses conditioning on the label partition even when two labels represent the same point. It shares the Gaussian information identity with Section 2 but bypasses pointwise KL and the matrix order argument.
