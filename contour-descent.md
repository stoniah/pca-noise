# What the contour recurrence proves about derivative order

**Lean verification · 31 December 2026**

[Contour calculation](edge-contour.md) · [Proof map and build](formalization.md) · [Comparison test](check_descent.py)

For any product of odd power sums the reduction in [equation (9)](edge-contour.md#5-integration-by-parts-closes-the-calculation) produces a finite differential operator. Its coefficients depend only on the list of exponents. **Lean proves the reduction and its degree bounds for arbitrary lists.** Its interpretation as an identity of contour integrals is conditional on the three equations below.

This addresses the algebra behind the order $2j$ in [Bornemann III, Hypothesis II (3.12)](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15). The [formal argument for insertions](contour-cancellation.md#2-passing-to-the-recurrence) now derives the word hypotheses from pair cancellation and scaling of one stable polynomial. Establishing these inputs for the actual Pfaffian ratio, the integral identities and the asymptotic remainder remains outside the formal proof.

## 1. The input and the conditional theorem

A word $w=[a_1,\ldots,a_m]$ represents $\prod_i P_{2a_i+1}$. Write $L=m$, $E=\sum_i a_i$ and $W=L+2E$. The word length counts factors. It can differ from the dimension of the integral.

In [Descent.lean](Bornemann/Descent.lean), `operator w` returns a list of triples $(c,p,k)$ representing $c\,s^p\partial_s^k$, with integer $c$. The theorem `operator_correct` works over any commutative ring for any $s$, functional $I$ on words and sequence $D_k$ satisfying `Law`.

1. Permuting a word preserves $I$.
2. On $n$ copies of the symbol $0$, representing $P_1^n$, the value is $(-1)^n D_n$.
3. For $r\ge0$, with $A$ any word, the recurrence holds in the form
$$
I(P_{2r+3}A)=s I(P_{2r+1}A)
-\sum_{i=1}^{L(A)} (2a_i+1) I(A^{i,+r})
-2\sum_{i=0}^{r-1} I(P_{2i+1}P_{2(r-1-i)+1}A).
$$
Here $A^{i,+r}$ replaces index $a_i$ by $a_i+r$. The first sum hits each occurrence separately. The second sum is empty at $r=0$. The lemma `hits_product` checks the first sum against the Leibniz rule with tangent $(2a+1)P_{2(a+r)+1}$ for $P_{2a+1}$.

Then $I(w)=\sum_{(c,p,k)\in\mathrm{operator}(w)}c\,s^pD_k$ with multiplicities. Take $D_k=\partial_s^k\mathcal I_m(1)$ for the intended application. The same list works for every count coefficient satisfying these equations. The algorithm chooses the first exponent above one. The order of the input is fixed once for each monomial. The theorem makes no claim that arbitrary choices give identical formal lists.

## 2. Descent and the unique highest weight

A shift contributes $s$ and lowers $W$ by two. A hit or split lowers $W$ by three. The first two operations lower $E$ by one and the split lowers it by two. Each child has positive length. These are formal consequences of the three lists of descendants, independent of `Law`. With $E+1$ recursion levels the fallback for exhausted fuel is unreachable on a live branch, as verified in `expand_correct`.

For every output triple, `expand_support` gives some $d\ge0$ with
$$
W=2p+k+3d,\qquad p+d\le E\le p+2d .
$$
Here $d$ counts hits and splits together. A nonempty word has $k>0$. A loss of one derivative from $W$ is impossible. A loss of two requires $p=1$ and $E=1$, hence a single $P_3$ and otherwise $P_1$.

The stronger theorem [`principal`](Bornemann/Leading.lean) filters the **uncollected** list by $2p+k=W$. It returns exactly one term
$$
(-1)^L s^E\partial_s^L .
$$
This is the path using only shifts. In particular its coefficient cannot disappear by cancellation within the word. As checks of the convention, $P_1P_3$ gives $s\partial_s^2+\partial_s$, $P_5$ gives $-s^2\partial_s-2\partial_s^2$, and $P_3^2$ gives $s^2\partial_s^2+4s\partial_s$.

## 3. Restoring the endpoint

Suppose an input at order $l$ has $W+3b=2l$ for some integer $b\ge0$. Allow the empty word only at order zero. Use the formal coordinate $\chi(s)=\sum_{i\ge0}\gamma_i h^i s^{i+1}$ with $\gamma_0=1$. Taylor expanding a summand picks powers from
$$
\chi(s)^p\,\frac{(\chi(s)-s)^a}{a!}\,\partial_s^{k+a}.
$$
[`Slot`](Bornemann/Leading.lean) encodes the choices by two lists. The $p$ entries of $x$ are orders in $\chi$. The $a$ entries of $y$ are orders **minus one** in $\chi-s$. Thus
$$
j=l+\sum x+a+\sum y,\qquad
P=p+j-l+a,\qquad K=k+a .
$$
The new term is proportional to $s^P\partial_s^K$. The exact identity behind the bound, with $R=2j-K$, is
$$
R=a+2(j-l-a)+2p+3(b+d),\qquad
2R-P=3\bigl(p+j-l-a+2(b+d)\bigr).
$$
The first equality also shows that $R\ge0$. The theorem `taylor_support` gives $1\le K\le2j$, $P\le2R$ and $2P+K\equiv2j\bmod3$ for $j>0$. In the order-zero input case, a positive-order correction must acquire a derivative because a factor with exponent zero offers no slot for a positive power. This matters when $l=0$.

[Coefficient.lean](Bornemann/Coefficient.lean) checks precisely which terms reach the bounds in [equations (1) and (2)](edge-contour.md#1-statement). The filter counts reduction terms admitting a choice of slots. `slot_unique` proves uniqueness of the slot lists in these cases. `leading_factor` includes the sign, powers of $\gamma_i$ and factorial over any field of characteristic zero.

| Requested degree and derivative | Required input | Number of terms if present | Multiplier of the input coefficient |
| --- | --- | ---: | --- |
| $P=2R$, $K=2j-R$ | $R\le j$, $l=j-R$, word $P_1^{2l}$ | 1 | $\gamma_1^R/R!$ |
| $P\ne2R$, $0\le R\le2$ | Only $R=2$, $P=1$, $l=j\ge2$, word $P_1^{2j-3}P_3$ in any fixed order | 1 | $1$ |

For the first row the slot lists are empty and $R$ zeros. For the second they are $[0]$ and empty. In particular the apparent possibility of using one higher-order coordinate coefficient with $p=a=0$ is excluded. No slot exists for it.

**Application still by hand.** The top insertion coefficients in [Section 6](edge-contour.md#6-the-top-degree-pfaffian-is-a-change-of-spectral-coordinate) are $d_0^l/l!$ and $b_0 d_0^{j-2}/(j-2)!$, where $d_0,b_0$ denote that section's $d,b$. If those inputs hold, multiplying by the last column with $\gamma_1=c$ gives the leading terms in (1)–(2). Lean does not derive these insertion coefficients or the Taylor expansion of an analytic function. A zero scalar, for example $c=0$ at $\tau=1/2$, can still kill a contribution.

## 4. Independent checks and limitations

**A model for every weight.** For one contour variable, $P_q=z^q$ and insertion amounts to $(-\partial_s)^q$. The uninserted function is proportional to an integrated Airy function and satisfies $f'''=s f'$. Repeated formal differentiation suggests the signed sequence
$$
F_{n+3}=s F_{n+1}-n F_n .
$$
[`single_law` and `single_correct`](Bornemann/Single.lean) take this recursion as a definition with **arbitrary** first three values. They prove all three laws for $I(w)=F_W$ and $D_n=(-1)^n F_n$. Indeed each hit in a step has the same new weight and its coefficients sum to $W(A)$. The split term contributes $2r$, giving exactly the needed multiplier $W(A)+2r$. This supplies a nontrivial model of the hypotheses without assuming integration by parts. It does not construct the multivariable integrals.

**A check that forces both signs.** Let the hit and pair sums have unknown scalar multipliers. If the recurrence holds on this one-variable model for all initial data, `forced_coefficients` proves that the multipliers are $-1$ and $-2$. Indeed $P_3P_1$ with $(F_0,F_1,F_2)=(0,1,0)$ isolates the hit coefficient. The word $P_5$ with $(0,0,1)$ isolates the pair coefficient. Both calculations allow arbitrary $s$.

**Finite comparison.** After a Lake build, run `python3 -B check_descent.py`. The [Lean driver](CheckDescent.lean) returns every summand for all 987 ordered words of weight at most 14, including the empty word. The [test](check_descent.py) checks the unique principal term and compares the 214,539 summands after collection with [the Python calculation](check_contour.py), which chooses the largest exponent and re-sorts after each move. The first chosen exponents differ for 229 words. All coefficients agree. A [hand proof of confluence](schur-bridge.md#4-a-common-endpoint-rule) uses commutators of the contour relations to handle every overlap in smaller weight. This argument remains outside Lean.

**Comparison with earlier work.** [Bornemann III, §3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15) states the desired differential form and cautions that coefficient computations alone cannot establish it. [Alexander and Bornemann](https://arxiv.org/pdf/2612.24577#page=8) work with Tracy–Widom differential relations. Their [public examples](https://github.com/Frederik-Alexander/twclosure/blob/58c9cb759814ebc0a9fbf0b0dc9fd1fc8ed977e5/README.md#reading-the-calculations) include three orthogonal corrections by superposition. [Edge density expansions, §1](https://arxiv.org/pdf/2603.22974#page=4) discuss the one-point consequences of polynomial differential operators. Here the formal object is a reduction on arbitrary odd-power products. No originality claim follows from this comparison. The proof leaves the contour boundary terms, Pfaffian cancellation, uniform estimates, and the passage to the whole count family open to further verification. It concerns a classical white reference. Column-normalized PCA needs separate arguments.
