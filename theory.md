# How many asymmetric entries can sign-flip PCA tolerate?

**Research draft · 30 December 2026**

[Overview](README.md) · [Calculations](bounds.py) · [Literature and search record](research/log/2026-12-30.md)

## 1. Question and conventions

In [Hong, Sheng and Dobriban, Algorithm 1 and Section 6](https://arxiv.org/pdf/2012.02985), each reference matrix is obtained by independently flipping every entry of the observed matrix. Both stopping rules first ask whether the largest singular value clears the corresponding reference cutoff. Their discussion asks how the method behaves when the noise assumptions fail on rare entries. We study this first decision under a zero-signal null with a specified set of exceptions.

Write $X=A\circ S$ with $A=|X|$ and signs $S$ on its nonzero entries. Unless stated otherwise, **condition on all magnitudes**. A set of sites is a simple bipartite graph on row and column vertices. Let $G=(V,E)$ be the support, $C\subseteq E$ the affected sites, and $F=E\setminus C$. The set $C$ is fixed, or specified by the magnitudes. Selecting it after seeing signs can invalidate the assumptions below.

We consider two different conditional laws.

* **Independent groups (I).** The signs on $F$ are independent fair coins, independent also of the entire vector of signs on $C$. The latter may have any joint law. This includes independent entries symmetric outside $C$.
* **Adaptive signs (II).** The marginal vector of signs on $F$ is uniform on the sign cube. The signs on $C$ may depend arbitrarily on that vector. The locations themselves are still fixed.

For an edge set $D$ write $r(D)=|D|-|V|+c(D)$, where $c(D)$ counts connected components of $(V,D)$ including isolates. Equivalently, $r(D)$ counts edges left over after taking a spanning forest. Define

$$
r=r(E),\qquad M=2^r,\qquad
d=\begin{cases}
r(C)&\text{in I},\\
r(E)-r(F)&\text{in II},
\end{cases}
\qquad L=2^{r-d}.
$$

Let $T(X)=\sigma_1(X)$. With $U$ a fresh vector of independent fair signs on $E$, define the exhaustive upper tail

$$
p(X)=\Pr_U\lbrace T(A\circ U)\ge T(X)\rbrace.
$$

Flipping the signs of $X$ independently gives this same distribution, conditional on $X$. With $B\ge1$ independent draws **with replacement**, let $H$ count the reference statistics at least as large as the observation. The usual plus-one Monte Carlo value is $(1+H)/(1+B)$. Comparisons include ties in both tails. We use zero additive margin and do no further preprocessing inside the test.

## 2. Sharp bounds

**Theorem 1.** At every fixed $A$ in either model, for $0\le\alpha\le1$,

$$
\Pr\lbrace p(X)\le\alpha\rbrace
\ \le\ \frac{\min(\lfloor \alpha M\rfloor,L)}{L}.
\tag{1}
$$

For $0\le h\le B$,

$$
\Pr\lbrace H\le h\rbrace
\ \le\ \frac1L\sum_{j=1}^{L}\Pr\lbrace \operatorname{Bin}(B,j/M)\le h\rbrace .
\tag{2}
$$

If the support is connected after discarding isolates, **one choice of positive magnitudes and one sign law for the chosen model attain both bounds simultaneously** for every $\alpha,B,h$. The law can have fair signs with every triple independent. Sharpness is over magnitudes. A particular magnitude matrix can have substantially smaller risk.

For a nominal Monte Carlo level $\alpha$ take $h=\lfloor\alpha(B+1)\rfloor-1$, with probability zero for $h=-1$. Strictly beating the $k$th smallest of $B$ draws corresponds to $h=B-k$. In particular $h=0$ is the maximum comparison in the paper with quantile one. An interpolated sample quantile need not be an order statistic and is outside this exact identification.

### 2.1. Counting sign patterns

Multiplying rows and columns by signs preserves singular values. Such an operation is called *switching* in signed graph theory. Choose a spanning forest. Starting from a root in each component, switch vertices to make all forest edges positive. Roots are free, but changing a root flips its entire component and has no effect on the edge signs. The remaining $r$ chord signs give a unique representative. Each is the product of the original signs around the chord's fundamental cycle. This is the classical [switching equivalence of signed graphs, Lemma 6](https://people.math.binghamton.edu/zaslav/Tpapers/togs.pdf#page=6).

There are $M$ classes. Conditional on the original forest signs under the reference law, each chord has an independent fair sign. Thus every class has reference mass $1/M$.

**In I**, extend a spanning forest of $C$ to one of $E$. There are $d=r(C)$ affected chords. Each has a forest path entirely in $C$. Conditional on the affected signs and all forest signs, the other $r-d$ chord signs remain independent fair coins. Each class therefore has probability at most $1/L$. Equality on exactly the classes with the first $d$ chords positive follows by taking all affected signs positive and ordering these chords first.

**In II**, extend a spanning forest of $F$ instead. Exactly $r(F)=r-d$ chords are clean and their cycle products involve only clean signs. These products are independent fair coins under the marginal law of $F$. This again gives the cap $1/L$ without conditioning on affected signs. To attain it, sample the clean signs first, set the affected forest edges positive, and choose each affected chord sign to cancel the product on its forest path. Its switched sign is then positive. List these $d$ chords first.

Both constructions can be followed by independent fair vertex switches. In I the conditional clean sign vector stays uniform given the switches and the original affected signs, hence independent of the final affected signs. In II its marginal stays uniform. Every class is unchanged. For any forest of edges the resulting signs are uniform, since any desired edge signs determine the vertex switches up to one choice per tree. A simple bipartite graph has no cycles of length below four, giving the assertion about triples.

### 2.2. From class counts to tails

Order the classes by decreasing $T$, breaking ties arbitrarily. In position $j$ starting at one the exhaustive tail is at least $j/M$, because the whole tied group counts. At most $\lfloor\alpha M\rfloor$ classes can reject. This proves (1).

Given the observation, $H$ is binomial with parameters $B,p(X)$. Its lower-tail probability decreases with $p(X)$, as seen by sharing $B$ uniform random numbers. Consequently the payoff at position $j$ is bounded above by the decreasing sequence in (2). Under a mass cap $1/L$ its expectation is maximized by filling the first $L$ positions at capacity. Indeed, the first $k$ positions can hold at most $\min(k,L)/L$, and any decreasing nonnegative sequence is a nonnegative combination of prefix indicators. This proves (2). [RankBound.lean](RankBound.lean) checks these two counting steps for integer masses and payoffs. The extremal weights are rational, and the binomial probabilities have common denominator $M^B$.

### 2.3. Realizing the order by a singular value

The counting argument alone does not imply sharpness for a spectral statistic. We need an order of actual matrix norms that puts all the designated classes first.

**Lemma 2.** For a connected support, any spanning tree and any order of its chords, one can assign positive integer magnitudes so that $T$ orders the switched sign words strictly lexicographically, with $+$ first.

**Proof.** Give the tree weight one. Enumerate the chords from $1$ to $r$ and give them weights $Q^{-j}$. We give an explicit, deliberately loose choice of $Q$. For $n\ge2$ nonisolated vertices put $b=n^{-n}$ and $Q=1+8n/b^2$. Multiplication by $Q^r$ at the end makes the magnitudes integers.

Use the symmetric dilation with off-diagonal blocks $X$ and $X^\top$ and zero diagonal blocks. Its largest eigenvalue is $T$. Write the dilation as $P+D$, where $P$ is the adjacency matrix of the positive tree and $D$ contains the signed chords. Each unit edge has operator norm one, so $\|D\|\le 1/(Q-1)$.

Let $v>0$ be a unit Perron vector of $P$ and $\lambda$ its eigenvalue. Every $v_i\ge b$. Indeed, some coordinate is at least $1/\sqrt n$, and along an edge $v_j\ge v_i/\lambda$ with $\lambda\le n$, over at most $n-1$ steps. For a unit leading eigenvector $x$ of $P+D$, the variational principle gives

$$
\sum_{\lbrace i,j\rbrace\text{ in tree}}
v_i v_j\left(\frac{x_i}{v_i}-\frac{x_j}{v_j}\right)^2
=\lambda-x^\top P x\le 2\|D\|.
$$

The identity follows by expanding the squares and using $Pv=\lambda v$. By Cauchy–Schwarz along a path, any two ratios $x_i/v_i$ differ by at most $\sqrt{2n/((Q-1)b^2)}=1/2$. Some ratio has absolute value at least one by normalization. After one overall sign choice all coordinates of $x$ are therefore at least $b/2$.

Compare words first differing at chord $j$, using a leading unit eigenvector of the word with a minus there. Changing that chord to plus increases its Rayleigh quotient by $4Q^{-j}x_u x_v\ge b^2 Q^{-j}$. All subsequent changes together can decrease it by at most $2 Q^{-j}/(Q-1)$, strictly less. The maximum Rayleigh quotient thus strictly increases, proving the lemma. $\square$

With the affected chords first in each construction of Section 2.1, the words beginning with $d$ plus signs occupy precisely the top $L$ places. There are no ties across classes. This proves simultaneous attainability in Theorem 1, including $d=0$ and $L=1$. A forest has only one class. For independent signs with small biases, the [companion note](bias.md) gives sharper bounds.

**Second check on the ordering.** At the positive tree the largest eigenvalue is simple. Its derivative in a signed chord coordinate $uv$ is $2v_u v_v>0$. In a sufficiently small cube all these derivatives remain bounded above and bounded away from zero. Geometrically decreasing chord magnitudes then let the first differing coordinate dominate the tail. This gives existence without the explicit integer construction.

## 3. What the bounds imply

### 3.1. A sharp cell budget

In I every affected forest is harmless for these bounds, including an entire row or column. Four sites forming a rectangle can double the bound before saturation. In II even a single affected edge on a cycle can do this. On a $2\times2$ square choose its sign to be the product of the three clean signs. The cycle product is always positive. With equal magnitudes the exhaustive tail is then always $1/2$. Under I a single affected entry leaves the product fair.

Over all rectangular dimensions, the largest possible $r(C)$ for $t\ge1$ affected sites is

$$
d_{\max}(t)=t+1-\lceil 2\sqrt{t}\rceil .
$$

Indeed, identify one row vertex from each nonempty component into a common row. The columns of the original components are disjoint, so this preserves simplicity, the edge count and the cycle rank. The connected graph now has $s=t+1-r(C)$ vertices and at most $\lfloor s^2/4\rfloor$ edges. Conversely split $s=\lceil 2\sqrt t\rceil$ vertices as evenly as possible. The complete bipartite graph has at least $t$ edges and a spanning tree of at most $t$ edges. Take that tree and enough extra edges. The formula requires room for the indicated rectangle to assert attainment. For $t=0$ use zero.

At exhaustive level $1/20$, ten sites give $d\le4$ and rejection probability at most $16/20$. Eleven sites can give $d=5$ and probability one. In II the minimum is five sites if the support has at least five independent cycles. Indeed $d\le |C|$ and any five chords can be designated affected. These statements concern worst cases over magnitudes and laws. They give no estimate of typical inflation.

### 3.2. A small witness with no zero entries

Take

$$
A=\begin{pmatrix}4&4&4&4\\4&4&4&4\\4&4&4&1\end{pmatrix}.
$$

On the eleven fours put $S_{ij}=R_i D_j$ with independent fair row and column signs. Use a fresh independent coin on the one. This is model I. The entries have mean zero, every triple is independent, and the signs have higher-order dependence. Here $M=64$, $d=5$ and $L=2$.

Switch the first row and column positive. The two possible observations have all remaining fours positive, with either sign on the one. Among all 64 representatives their squared norms rank first and second. For the positive one the squared norm exceeds 168. For the negative one it lies between 160 and 168. Every other representative lies below 160.

To check the separation, write the rows as $(4,4,4,4),(4,4a,4b,4c),(4,4d,4e,f)$ with six signs. The diagonal of $XX^\top$ is $(64,64,49)$. At both cutoffs $t$ the first two leading minors of $tI-XX^\top$ are positive. Its determinant is negative precisely for the cases above the cutoff and positive otherwise, by the finite [integer certificate](Witness.lean). Sylvester's criterion gives the claimed strict comparisons. [An independent check](verify.py) works directly on all 4,096 signings.

The exhaustive tail is equally likely to be $1/64$ or $2/64$. Both reject at 5%. Strictly beating **19 fresh flips**, a different test, has probability

$$
\frac12\left[(63/64)^{19}+(62/64)^{19}\right]\approx0.644221 .
$$

The dependence could itself be regarded as structure of interest. The following independent-entry version separates that issue from sign asymmetry.

### 3.3. Independent centered entries with prescribed variances

**Corollary 3.** In I on connected support, both right sides in Theorem 1 are still sharp as **suprema** over mutually independent, mean-zero entries with any prescribed positive variances on the support and symmetric laws on $F$. Magnitudes can now be random. There is no common tail or higher-moment bound across this family.

**Proof.** Such laws satisfy I given the magnitudes. For the reverse inequality let $a_e$ be the sharp magnitudes from Lemma 2 scaled by a common small positive factor, with $a_e^2<V_e$ for the target variance $V_e$. Independently for each $e\in C$ take $+a_e$ with probability $V_e/(V_e+a_e^2)$ and $-V_e/a_e$ otherwise. This has mean zero and variance $V_e$. For $e\in F$ take a fair sign independent of a magnitude equal to $a_e$ with probability $1-\eta$ and

$$
\sqrt{(V_e-(1-\eta)a_e^2)/\eta}
$$

otherwise. On the event all entries take their common-case magnitudes, all affected signs are positive, the clean signs are fair, and the attaining construction applies. The event probability tends to one as the scale and $\eta$ tend to zero on the fixed finite support. Both tests are scale invariant. $\square$

Thus unit variances alone cannot improve the worst-case guarantee. The construction uses increasingly rare large observations. It gives no such conclusion for a uniform tail bound, nor for data empirically centered before sign flipping.

## 4. Calibrating against the violations

With an upper bound on $d$ (capped at $r$), the exhaustive correction is $\min(1,2^d p)$. For the Monte Carlo test evaluate (2) at the observed $h=H$. Each is valid because it maps the observed lower-tail statistic to an upper bound on its own cumulative distribution. These maps are nondecreasing. On connected support, any nondecreasing valid map of the same statistic alone must be at least as large on its grid, by applying validity to the attaining law. This optimality is limited to the information retained by the map. A larger $d$ only increases the bounds since it shortens a prefix of decreasing payoffs.

At *known magnitudes* there is an exact refinement. Write $f(g,c)$ for the score at clean and affected sign patterns $g,c$. At a fixed cutoff $z$ take

$$
q_{\rm I}(z)=\max_c \mathbb E_g\,{\bf1}\lbrace f(g,c)\ge z\rbrace,\qquad
q_{\rm II}(z)=\mathbb E_g\max_c {\bf1}\lbrace f(g,c)\ge z\rbrace .
$$

Here $g$ is uniform. In I the worst mixture over $c$ concentrates at a maximizer. In II one may choose the maximizing completion separately for each $g$. Thus the formulas are sharp at each cutoff. Evaluating at the observed score gives a valid conservative p-value in each model, by the upper-tail argument on a finite ordered set. The function `fixed_tail` in [bounds.py](bounds.py) implements the two orders of maximization for small problems.

## 5. Disconnected support

The upper bounds in Theorem 1 remain valid. For the exhaustive test one can find the exact worst case on any nonempty support by an additional finite optimization. Compute $M_i,L_i$ separately on each nontrivial connected component. Maximize

$$
1-\prod_i (1-\min(1,k_i/L_i))
\quad\text{subject to}\quad
1-\prod_i (1-k_i/M_i)\le\alpha,\qquad
k_i\in\lbrace 0,\ldots,M_i\rbrace .
$$

Indeed $T$ is the maximum of the component norms. If any scores reject, take the smallest rejecting score as a common cutoff. Under fresh signs the component tails are independent with probabilities $k_i/M_i$. Under I, condition on all affected signs. Component clean signs are independent and each conditional tail is bounded by $\min(1,k_i/L_i)$. Under II, each component event requires its own clean sign pattern to admit a successful completion. These feasibility events are independent, and each has probability at most $\min(1,k_i/L_i)$ by the class cap applied to a maximizing completion. This proves the upper bound even with dependence across affected components.

Conversely, construct each component as in Theorem 1 independently, scaling its magnitudes to put exactly the first $k_i$ classes above a common positive cutoff. All component norms are positive, so zero and full counts are both possible. Every observation meeting the cutoff rejects by feasibility, with the displayed objective as its probability. This proves equality. For empty support $p=1$ deterministically. We have no corresponding general sharpness claim for (2) on disconnected supports.

## Scope of verification

The graph, spectral, statistical and sharpness arguments above are hand proofs. Lean verifies the discrete prefix and weighted-sum inequalities and the integer comparisons in the example. The interpretation of the minors, cap derivation and spectral construction are outside that formalization. Exhaustive checks cover small cases. The results address the first decision under zero signal. They do not address later components, power with nonzero signal, post-selection of affected locations, arbitrary data cleaning or the performance of deterministic parallel analysis.
