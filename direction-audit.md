# A sharp bound for two-vector spans from finite observations

**Proof audit and candidate strengthening · 31 December 2026**

[Original direction argument](directions.md) · [One-vector sphericity](half-certificate.md) · [Exact finite checks](check_direction_audit.py)

The [first proof](directions.md#3-two-query-spans-and-the-approximate-code-conjecture) spent a factor of two by considering positive and negative signs separately. This audit recovers that factor. The four signed labels from one pair must be considered **together**. A four-point rectangle uses its entire trace budget on two orthogonal directions. We also replace Gaussian differentiation and the integral over noise levels by finite probability trees and a compactness argument.

## 1. Statements

Let $v_1,\ldots,v_n$ be any labelled list of real vectors in $\mathbb R^d$, $d\ge1$. Write $\Pi_{ij}$ for the orthogonal projection onto their two-vector span, also when the span has dimension zero or one.

**Matrix claim.** There are positive semidefinite matrices $B_i$ such that
$$
 B_i+B_j\succeq\Pi_{ij}\quad(i\ne j),\qquad
 \operatorname{tr} B_i\le \tfrac12\log_2(2n).
\tag{1}
$$
In fact the same bound holds for $i=j$. The matrices are simultaneous for every pair and test direction.

**Matching claim.** Let $M_1,\dots,M_d$ be arbitrary matchings on the labels. Then
$$
 \boxed{\quad
 \sum_{k=1}^d \sum_{\{i,j\}\in M_k}\|\Pi_{ij} e_k\|^2
 \le \frac n2\log_2(2n).\quad}
\tag{2}
$$
Indeed evaluate (1) at $e_k$. Each label is charged at most once for this coordinate. The same label may occur in every other matching. Sum over coordinates to get the trace bound.

For the geometric definition in [Briët, Dvir, Hu and Saraf (BDHS), Definitions 1.1–1.2](https://arxiv.org/pdf/1402.6952#page=3), a witness of weight at least $\alpha$ in coordinate $k$ on the pair implies $\|\Pi_{ij}e_k\|^2\ge\alpha^2$, by normalizing the witness and using Cauchy–Schwarz. With at least $\delta d n$ edges in total, counted with their coordinate labels, the consequence is
$$
 \log_2(2n)\ge 2\delta\alpha^2d,\qquad
 n\ge 2^{2\delta\alpha^2 d-1}.
\tag{3}
$$
The edge condition uses existence of a direction in each **span**, with no bound on its coefficients. It does not require the original differences to work or the individual matchings to have equal sizes. For positive density $n\ge2$, so (3) also implies $n\ge 2^{\delta\alpha^2 d}$. This would give the order proposed directly after BDHS Theorem 1.3. We have not established the current priority status of this result.

**Sharp example.** For $d\ge2$ take all sign vectors whose first coordinate is positive, one representative per antipodal class. For each $k$ flip sign $k$ and then choose the representative. This is a fixed-point-free involution on $n=2^{d-1}$ labels. The difference before choosing the representative is a nonzero multiple of $e_k$. Changing a sign keeps the span unchanged. Consequently $\alpha=1$, $\delta=1/2$ and both (2) and (3) are equalities. This family checks both the leading constant and the subtraction of one bit. It also shows why the ordinary unsigned cube alone misses the length offset.

## 2. A finite experiment for the trace bound

Take any list $x_1,\dots,x_N$ in $\mathbb R^d$. For every nonempty sublist $L$ of labels and $i\in L$ we will construct matrices $C_i^L\succeq0$ with three properties. Write $m_i^L$ for the multiplicity of the **location** $x_i$ in $L$ and $V_L$ for the linear span of all differences within $L$.
$$
\begin{aligned}
 \operatorname{tr} C_i^L&=\tfrac12\log_2(|L|/m_i^L),\\
 \operatorname{range} C_i^L&\subseteq V_L,\\
 \sum_{i\in H} C_i^L&\succeq\sum_{i\in H} C_i^H
                 \qquad(\varnothing\ne H\subseteq L).
\end{aligned}
\tag{4}
$$
The last inequality is a **sum** over $H$. There is no assumed order on the individual summands.

Rescale the whole list once so every coordinate has absolute value at most one. For $0<\epsilon<1$ define the single-observation distribution at $x$ on a coordinate $k$ and sign $s$ by
$$
 p_x(k,s)=\frac{1+s\epsilon x_k}{2d},\quad
 1\le k\le d,\qquad s\in\{-1,1\}.
$$
Given label $i$ take $T$ independent observations with this law at $x_i$. Let $P_i^t$ be the prefix law of length $t$, and $P_L^t$ their uniform mixture over $L$. Given a prefix $y$ let
$$
 m_L(y)=\frac{\sum_{i\in L}P_i^t(y)x_i}{\sum_{i\in L}P_i^t(y)} .
$$
This predictor lives in the convex hull of $L$. Because the observation probabilities are affine, the next conditional law under the mixture is **exactly** $p_{m_L(y)}$.

Use natural logarithms for relative entropy. For two inputs $x,z$ in the cube,
$$
 \frac{\epsilon^2}{2d}\|x-z\|^2\le
 D(p_x\Vert p_z)\le\frac{\epsilon^2}{2d(1-\epsilon^2)}\|x-z\|^2.
\tag{5}
$$
To verify this, condition on $k$. For sign means $u,v$, the divergence as a function of $u$ vanishes with its derivative at $v$ and has second derivative $1/(1-u^2)$. Taylor's theorem on $[-\epsilon,\epsilon]$ and averaging over $k$ give both constants.

Define the finite matrices
$$
 C_i^L(\epsilon,T)
 =\frac{\epsilon^2}{4d\log 2}\sum_{t=0}^{T-1}
 \mathbb E_{P_i^t}\left[(x_i-m_L)(x_i-m_L)^\top\right].
\tag{6}
$$
The range property is immediate. At each prefix and each $H\subseteq L$ the difference between the two weighted sums of squared errors on $H$ is
$$
 \left(\sum_{i\in H}P_i^t(y)\right)
 (m_H(y)-m_L(y))(m_H(y)-m_L(y))^\top .
$$
The cross terms cancel by the definition of $m_H$. This proves the last part of (4) already at finite $T,\epsilon$, with the same observations used for all sublists.

For the trace, expand the log likelihood ratio of a full transcript into the sum over its next-symbol conditional log ratios. By (5),
$$
 (1-\epsilon^2)\frac{D(P_i^T\Vert P_L^T)}{2\log 2}
 \le\operatorname{tr} C_i^L(\epsilon,T)
 \le\frac{D(P_i^T\Vert P_L^T)}{2\log 2}
 \le\tfrac12\log_2(|L|/m_i^L).
\tag{7}
$$
For fixed $\epsilon>0$ the divergence tends to $\log(|L|/m_i^L)$. Indeed the gap is
$$
 \mathbb E_{P_i^T}\log\left(1+
 \frac1{m_i^L}\sum_{j\in L:x_j\ne x_i}\frac{P_j^T}{P_i^T}\right)
 \le\frac2{\sqrt{m_i^L}}\sum_{j\in L:x_j\ne x_i}
 \left(\sum_{k,s}\sqrt{p_{x_i}(k,s)p_{x_j}(k,s)}\right)^T.
$$
Use $\log(1+t)\le2\sqrt t$ and subadditivity of the square root. Every affinity in parentheses is strictly less than one by Cauchy–Schwarz and injectivity. This bound also treats coincident labels without any singular division.

Take $\epsilon$ tending to zero, choosing $T$ for each $\epsilon$ so the maximum gap over the finitely many $i,L$ tends to zero. A common convergent subsequence of the matrices exists by positivity and the trace bounds. Its limits have (4) by closedness. No uniformity over point configurations or separations is required. Taking $T$ fixed while shrinking $\epsilon$ would instead give zero matrices.

## 3. Where the missing factor went

For any two distinct locations in a list, their two-label sublist has total trace one, supported on the difference line, by (4). Thus the sum of their matrices in any larger list dominates the projection onto that line. This proves [the direction lemma](directions.md#1-the-direction-inequality) independently. On equal locations the difference projection is zero.

Normalize the nonzero $v_i$ to unit vectors $u_i$. Replace any zero vector by an arbitrary unit vector. Each original span is contained in the corresponding new span, so this is safe for an upper bound. Apply (4) to the full list $L$ of $2n$ labelled points $\pm u_i$ and put
$$
 B_i=\tfrac12(C_{i,+}^L+C_{i,-}^L).
$$
Two labels of the same index already give $2B_i\succeq P_{u_i}$, with $P_w$ denoting projection onto the line through nonzero $w$. For distinct indices take their four-label sublist $H$, and set $R=\sum_{i'\in H} C_{i'}^H$.

If the two lines coincide, $H$ has two locations of multiplicity two, and $R$ has trace two on that line. Otherwise the four points are distinct and $R$ has trace four on their plane. Pairing equal signs gives $R\succeq 2P_{u_i-u_j}$ and pairing opposite signs gives $R\succeq 2P_{u_i+u_j}$. The directions are orthogonal because the norms agree. In their orthonormal basis both diagonal entries are at least two. The trace forces both to equal two. Subtracting either lower bound leaves a positive semidefinite matrix with a zero diagonal entry, whose row must vanish. Hence in both cases
$$
 R=2\Pi_{\operatorname{span}(u_i,u_j)},\qquad
 2(B_i+B_j)\succeq R .
$$
This proves (1).

The [earlier implication (4)](directions.md#3-two-query-spans-and-the-approximate-code-conjecture) remains valid. Simply adding two lower bounds for the same matrix costs a factor of two. For instance the matrix with both diagonal entries $3/2$ and off-diagonal entries $3/4$ dominates each coordinate projection but fails to dominate the identity. The trace constraint in the **smaller list** is what rules out this obstruction. It is unavailable by merely testing two pairs in the full list.

## 4. Separate Gaussian check

For four labels $\{\pm u,\pm v\}$ with unit vectors, the uniform input has the representation
$$
 X=\xi(u+v)/2+\eta(u-v)/2
$$
for independent uniform signs. Isotropic Gaussian observations separate the two orthogonal directions into independent binary channels. Each nonzero component contributes integrated scalar error $2\log 2$ in its own direction by [Guo, Shamai and Verdú, Theorem 2](https://arxiv.org/pdf/cs/0412108#page=3). Indeed at infinite signal-to-noise ratio a fixed nonzero binary component is recoverable with error tending to zero. Zero components contribute nothing. Thus the integrated **average** error matrix is $2\log 2$ times the span projection. In the normalization of [the original integral (2)](directions.md#2-a-separate-budget-at-every-vertex), summing four labels gives $4/(4\log 2)$ times that average, or twice the span projection as above. The rectangular decomposition requires equal lengths. The finite coordinate experiment in Section 2 need not separate the two bits at any particular step.

## 5. Checks and provenance

Run `python3 -B check_direction_audit.py`. On a rational rectangle with a repeated fifth label it checks (5) with rational log enclosures at every prefix up to length three, and compares the finite matrices for nested pairs, the rectangle and the full list. The rectangle retains a nonzero off-diagonal entry before the limiting argument. The script constructs all matchings of the antipodal example through dimension nine. These are finite checks. The universal claims are hand proofs pending further review.

* The relevant source is [BDHS, pages 3–5](https://arxiv.org/pdf/1402.6952#page=3), also in [the authors' copy](https://homepages.cwi.nl/~jop/ApproxLDCs.pdf#page=3). Their Theorem 1.3 has an exponent of order $\alpha\delta\sqrt d$. Theorem 1.4 concerns large $\alpha$, Theorem 1.7 simple codes with controlled lengths, and Theorem 2.1 gives a different reduction to simple codes. The result here needs neither that reduction nor a condition on lengths. It concerns exactly their real-vector definition.
* The Gaussian inputs have clear precedents in [Verdú's mismatched estimation identity](https://ieeexplore.ieee.org/abstract/document/5508632) and the [matrix error calculations of Palomar and Verdú](https://palomar.home.ece.ust.hk/papers/2006/PalomarVerdu_TransIT2006_gradI_vectorGMMSE.pdf#page=3). The finite experiment uses the ordinary chain rule for log loss, its quadratic expansion and least squares. The point of comparison is simultaneous domination across sublists and its consequence for all pair spans.
* Searches included geometric approximate LDCs, sharp linear two-query bounds, vector Gaussian estimation, projective matchings and code length under approximate recovery. The [preprint](https://openalex.org/W2950179578) and [conference](https://doi.org/10.1007/978-3-662-43948-7_22) records did not supply a reliable citing-paper list. One index reported a citation count without a corresponding retrievable citing work. The search is incomplete. Similar terminology also occurs for decoders allowed to lose some message positions, which is a different condition. No claim of priority or current open status follows.
