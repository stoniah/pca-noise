# A sharp variance ratio for sign flips after projection

**Research draft · 30 December 2026**

[Statistical application](multi.md) · [Two columns](residual-test.md) · [Exact checks](check_profile.py)

Can entrywise sign flips of residuals ever **overestimate** the variance of a column inner product? Yes. Over all orthogonal projections and two variance profiles taking values in $[a,b]$, the sharp threshold in $b/a$ is

$$
3+2\sqrt 2 \simeq 5.8284.
$$

At or below this threshold the reference variance is always smaller or equal **in expectation**. Above it there are examples in both directions. The threshold concerns variances, not standard deviations. This is a deterministic matrix inequality. Its implications for rejection probabilities need a separate distributional argument.

## 1. Statement

Let $P$ be any real orthogonal projection, $h_i=P_{ii}$, $e_i=1-h_i$, $A_{ij}=P_{ij}^2$, and $C=A-A^2$ with ordinary matrix multiplication in the last expression. Define

$$
d=C\mathbf1=Ae,\qquad
\delta=\mathbf1^\top d=\sum_i h_i e_i=\sum_{i\ne j}P_{ij}^2 .
$$

Indeed $A\mathbf1=h$. For independent noise columns with independent centered coordinates and variance profiles $v,u$, the variance of the inner product after projection is $v^\top A u$. The mean conditional variance of its entrywise sign-flipped version is $(Av)^\top(Au)$. The difference is $v^\top C u$.

**Theorem.** Suppose $0<a\le b$, $v,u\in[a,b]^n$, and $b/a\le 3+2\sqrt2$. Write $\eta=(\sqrt2-1)/2$. Then

$$
\big[a^2-\eta^2(b-a)^2\big]\delta+\frac{(b-a)^2}{3000}\sum_i h_i e_i^2\ \le\ v^\top C u
\ \le\ 3b^2\delta.
$$

The upper bound in absolute value holds for every ratio. The threshold for nonnegativity is optimal, with violations even for repeated blocks of ordinary mean subtraction. The small second term matters at equality in the threshold. For positive rank $r$ the sum there is at least $\delta^2/r$ by Cauchy–Schwarz. No sharpness is asserted for the bounding coefficients.

**Why a sign proof is needed.** The Schur product theorem and the row sums give $0\preceq A\preceq I$, hence $C\succeq0$. This handles two identical profiles. For two different profiles the off-diagonal entries of $C$ may have either sign.

## 2. A cut inequality

Use sets and their indicator vectors interchangeably, and write $d(F)=\sum_{i\in F}d_i$. For sets $S,T$ split the indices into $X=S\setminus T$, $Y=T\setminus S$, $J=S\cap T$ and $O=(S\cup T)^c$. Put $F=X\cup Y$. We prove

$$
-S^\top C T\ \le\ \tfrac14 d(F)+\tfrac25 d(J)+\tfrac1{24}d(O). \tag{1}
$$

Write $p=AX$, $q=AY$, $l=p+q=AF$, $s=AJ$. The following three steps keep the intersection and the outside rows separate.

**Disjoint part.** Expand $-X^\top C Y=\sum_i p_i q_i-X^\top A Y$. In the sum on $X$ bound $p_i$ by $h_i$, and on $Y$ bound $q_i$ by $h_i$. Together with the subtraction this gives at most

$$
\sum_{i\in X,j\in Y} A_{ij}(h_i+h_j-1)
\le \sum_{i\in X,j\in Y} K_{ij}h_i h_j
\le \tfrac14\sum_{i\in F} e_i h_i^2 ,
$$

where $K=(I-P)\circ(I-P)$ agrees with $A$ off the diagonal. The first inequality uses $e_i e_j\ge0$. For the second, $K\succeq0$ and $K\mathbf1=e$. The cross term is at most one quarter of the quadratic form on $h$ restricted to $F$, by subtracting the quadratic form with signs reversed on $Y$. Bound that full form by the row sums using $2h_i h_j\le h_i^2+h_j^2$. The remaining sum over $J\cup O$ is at most $\sum_{i\in J\cup O} l_i^2/4$.

**Intersection.** By symmetry the remaining contribution is $-J^\top C(F+J)$. Let $D=\operatorname{diag}(h)$ and ignore zero rows in inverses. Since $0\preceq A\preceq D$ by the row sums, $AD^{-1}A\preceq A$ by squaring the normalized contraction. In particular $J^\top C J\ge\sum_i e_i s_i^2/h_i$. Thus

$$
-J^\top C(F+J)
\le \sum_i s_i(l_i-F_i)-\sum_i e_i s_i^2/h_i
\le \sum_{i\in O}s_i l_i.
$$

Here $F_i$ is the indicator of $F$. Terms on $F$ are nonpositive since $l_i\le1$. On $J$, $l_i\le h_i e_i$ and $s_i\ge h_i^2$ by the diagonal of $A$. Zero rows contribute zero.

**Outside rows.** On $J$, $l_i^2\le e_i l_i$. On $O$ we claim

$$
l_i^2/4+s_i l_i\ \le\ e_i l_i/4+(2/5)e_i s_i+h_i^2 e_i/24.
$$

Omit the index. If $e=0$ both $l,s$ vanish. Otherwise put $x=l/e$, $y=s/e$, so $x+y\le h$ since the sets avoid this row. Subtract the first two terms on the right and divide by $e^2$. The result satisfies

$$
-x(1-x)/4+y(x-2/5)
\le y(3x/4-2/5)
\le \tfrac3{16}(h-8/15)_+^2
\le \tfrac{49}{1200}h^2\le h^2/24 .
$$

The middle bound maximizes a quadratic using $y\le h-x$ when the coefficient is positive. Multiply back and use $e^2\le e$. Finally $\sum_i e_i l_i=d(F)$ with $l_i\ge h_i^2$ on $F$, $\sum_i e_i s_i=d(J)$ and $d_i\ge e_i h_i^2$. This proves (1).

## 3. From sets to profiles

Write $L=b-a$. First take low and high values $\eta L,(\eta+1)L$. By bilinearity the minimum over two boxes occurs at vertices. For high sets $S,T$, dividing the difference by $L^2$ when $L>0$ gives

$$
\eta^2\delta+\eta[d(S)+d(T)]+ S^\top C T\ge0
$$

by (1), since $\eta^2+\eta=1/4$, $\eta^2+2\eta>2/5$ and $\eta^2>1/24$.

**Slack at the threshold.** Both strict inequalities leave at least $1/1000$ in their coefficients. In the disjoint part we can use the row sums of $K$ restricted to $F$, and in the final bound for $d(F)$ we discarded the off-diagonal terms inside $F$. Thus the last display is at least

$$
\frac{d(F^c)}{1000}
+\frac14\sum_{i,j\in F,\ i\ne j}e_i A_{ij}
+\frac14\sum_{i\notin F,j\in F}h_j^2 A_{ij}.
$$

Compare this with $\sum_i h_i e_i^2=\sum_{i\ne j}e_i A_{ij}$. For a pair crossing from $i\notin F$ to $j\in F$, the displayed coefficient of $A_{ij}$ is at least $(e_j+h_j^2)/1000\ge3/4000$, whereas the two orientations in the comparison sum contribute at most two. Pairs on one side are covered by the first or second term. This gives the factor $1/3000$.

Adding $a-\eta L\ge0$ to both profiles increases the difference by at least $(a^2-\eta^2 L^2)\delta$ because $d$ is nonnegative. Constant profiles give the result directly when $L=0$.

For the other direction, $C=A(I-D)+A(D-A)$. The first term has nonnegative entries of total mass $\delta$. The entries of $D-A$ have total absolute mass $2\delta$, and multiplication by $A$ cannot increase this sum since its column sums are at most one. This proves the claimed upper bound.

## 4. Crossing the threshold

On an even block of size $k$, subtract the mean. Then
$A=(1-2/k)I+\mathbf1\mathbf1^\top/k^2$.
Use $v$ alternating between $a,b$ and $u$ in the opposite order. The constant mode and the balanced contrast have eigenvalues $1-1/k$ and $1-2/k$ under $A$. With $\mu=(a+b)/2$ and $\rho=(b-a)/2$,

$$
v^\top C u=(1-1/k)\mu^2-2(1-2/k)\rho^2
\longrightarrow ab-(b-a)^2/4 .
$$

This limit is negative above the threshold. For $a=1,b=6$ the difference is already negative at $k=52$. Repeating a fixed such block keeps the discrepancy per residual degree of freedom negative as rank grows. Equal profiles of value $a$ give $a^2\delta>0$ on the same design. In the two-column Gaussian comparison the reversal implies conservative limiting rejection for the opposed profiles, by the variance-ratio argument in [Proposition 1](residual-test.md). Its proof uses only fixed positive upper and lower variance bounds and a fixed fourth-moment bound, with constants adjusted here.

**Exact cancellation.** With $a=1,b=7,k=10$, the two terms are both $72/5$. Repeated blocks give asymptotic calibration for the two-column Gaussian test even though the projection has off-diagonal squared mass equal to one tenth of its rank. More generally the cancelling ratio is $(1+t)/(1-t)$ with $t=\sqrt{(k-1)/(2(k-2))}$ for even $k\ge4$. It approaches the threshold from above. Thus any larger allowed upper bound on the ratio also permits cancellation.

[Integer checks](check_profile.py) test (1) and the critical ratio including the slack term directly in $\mathbb Z[\sqrt2]$ on 98,288 pairs of high sets across 65 projection designs, then verify reversal and cancellation. These finite checks supplement the hand proof. For related work and search limits see the [session log](research/log/2026-12-30.md).
