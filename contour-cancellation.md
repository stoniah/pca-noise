# From opposite pairs to a derivative bound

**Lean verification · 31 December 2026**

[Contour argument](edge-contour.md#4-why-only-odd-power-sums-remain) · [Proof map and build](formalization.md) · [Cancellation](Bornemann/Cancellation.lean) · [Insertions](Bornemann/Insertion.lean) · [Exact tests](check_cancellation.py)

A polynomial in power sums loses all dependence on the even powers if inserting two opposite nodes never changes its value. Lean now checks this step after (8), including a finite criterion, and carries the resulting monomials through the [contour recurrence](contour-descent.md). The starting assumption is **one polynomial valid for every list size**. The [new Lean proof](contour-stability.md) derives that assumption from bounded degree, symmetry and zero stability at every size. These inputs and cancellation for the specific Pfaffian still require proof in Lean.

## 1. A finite cancellation test

Let $K$ be a characteristic-zero field. Write $P_r(Z)=\sum_{z\in Z}z^r$ for a finite list with repetitions, $r\ge1$. Let $p$ be any polynomial over $K$ in these formal power sums. Let $s$ count the distinct variables occurring in $p$, $e$ count those with even exponent and $D$ be the ordinary total degree in the formal variables. For instance $P_1^2P_{12}$ has $(s,e,D)=(2,1,3)$ and dilation degree 14.

**Theorem.** The following conditions are equivalent.

1. For every $Z,u$, inserting $u,-u$ leaves $p$ unchanged.
2. There is a unique polynomial $q$ with $p=q(P_1,P_3,P_5,\ldots)$ as a formal identity.
3. Condition 1 holds for all $Z$ at just the radii $u=2^k$, $0\le k<e$.
4. Condition 3 holds when $Z$ ranges only over lists with $0,\ldots,D$ copies each of $2^k$ for $0\le k<s$, with no other nodes.

Here "even" refers to the index $r$ of $P_r$, regardless of the multiplicity of that factor. Empty products and lists are allowed. The fourth condition takes at most $e(D+1)^s$ scalar equalities. Efficiency is not claimed. A symbolic polynomial whose variables are explicit can of course be inspected directly.

In [Cancellation.lean](Bornemann/Cancellation.lean) the namespace is `Bornemann.Cancellation`. Lean variable `X i` means $P_{i+1}$. Thus the odd powers have **even** indices in Lean. The assignment `oddPart` sets the other variables to zero and relabels $P_{2a+1}$ by $a$. Theorems `tests_eq`, `cancellation_iff`, `finite_iff`, `odd_representation` and `odd_cancels` give the count and equivalences. `sampled_reduction` identifies $q$ explicitly. The grid predicate is a finite quantification over field equalities. The Lean proofs are general and do not enumerate a grid.

### Why these particular nodes work

For distinct positive exponents $r$ the vectors of moments of $2^k$ have entries $(2^r)^k$. The nodes $2^r$ are distinct in $K$, so the square matrix is Vandermonde. Lean implements elimination directly. Subtract $2^r$ times one column from the next. This kills row $r$ while multiplying every other row $l$ by the nonzero factor $2^l-2^r$. Iteration isolates any desired coordinate. The proof uses only the variables that actually occur, so large gaps between indices cause no problem.

First, if a polynomial vanishes on the moments of all lists, repeat any one node $n$ times. Polynomial interpolation extends vanishing from nonnegative integer $n$ to all field multiples of its moment vector. Keeping arbitrary other nodes in the argument allows this extension for successive directions. Elimination now gives vanishing on all assignments to the formal variables. This is `moments_injective`. It avoids any surjectivity assumption for the moment map of a fixed number of nodes.

Second, an added pair has moment vector zero on odd powers and $2u^r$ on even powers. Repeat the argument on these $e$ coordinates, starting at an arbitrary list. Every change to its even coordinates leaves the value fixed by `arbitrary_even`. In particular set all of them to zero. The first step promotes this equality on lists to an equality of polynomials. Injectivity of renaming gives uniqueness.

Finally, fix a sampled pair. The difference between the two evaluations has degree at most $D$ along every line in base moments. The multiplicities $0,\ldots,D$ are distinct field elements. One-variable interpolation, applied in each base direction, extends the grid identities to arbitrary multiples. The first Vandermonde argument gives every required base assignment. This proves sufficiency of the finite grid.

### Failed shortcuts

* Checking only the empty list misses $P_1P_2$. Inserting $3,-3$ at the base list $[1]$ changes the value by 18.
* The last radius can be necessary even with the degree pattern of the contour problem. For $e\ge1$ set
$$
\sum_{r=1}^e c_r z^r = z \prod_{i=0}^{e-2}(z-64^i),\qquad
p=\sum_{r=1}^e c_r P_{6r}.
$$
  All coefficients are nonzero. The change is twice the displayed polynomial at $z=u^6$ for every base list. It vanishes at the first $e-1$ radii and is nonzero at the last. These weights are $2l-3b$ with $l=3e$. This family is a hand argument about the proposed radii. It supplies no lower bound for the size of the base grid.
* In characteristic five, $P_2^5-P_2$ vanishes on all lists over the prime field and still involves an even power formally. The characteristic-zero assumption in Lean matters.

## 2. Passing to the recurrence

[Insertion.lean](Bornemann/Insertion.lean) takes as input an order $l$ and a polynomial $p$. Its structure `Insertion` asks for three facts about **evaluations on lists**.

* Inserting opposite pairs at the sampled radii gives the same value at every base list. Either full cancellation or the finite grid suffices.
* For every $Z$, the function $t\mapsto p(P_1(tZ),P_2(tZ),\ldots)$ agrees with a univariate polynomial whose nonzero coefficients have indices $2l-3b$ for integers $b\ge0$.
* For $l>0$ the empty list gives zero.

The second assumption concerns scalar dilations. To see why formal weights follow, group the monomials by $n=\sum_r r m_r$ with multiplicities $m_r$. The group of weight $n$ evaluated on $Z$ is exactly the coefficient of $t^n$. If $n$ is forbidden then every such evaluation vanishes. By `moments_injective` the group is the zero polynomial. This proves `degree_support`. It leaves no possibility that different formal monomials hide an illegal weight on all actual lists.

After cancellation expand $q$ in monomials $m$. Let $w(m)$ repeat $a$ exactly $m_a$ times. Then `word_weight` gives
$$
W(w)=|w|+2\sum_{a\in w}a=\sum_a (2a+1)m_a.
$$
The identities `word_eval`, `word_nil` and `insertion_sum` check the product, the constant term and reassembly of $p$ including coefficients. The theorem `inserted_support` gives $W+3b=2l$ for some $b\ge0$ for every surviving word, and excludes the empty word for $l>0$.

For a linear functional $I$ on the polynomial ring, assume the [three conditions of Law](contour-descent.md#1-the-input-and-the-conditional-theorem) on the odd products at parameter $s$ with terminal data $D_k$. Then `insertion_operator` proves
$$
I(p)=\sum_{m\in\operatorname{supp}q}[X^m]q
 \sum_{(c,a,k)\in\operatorname{operator}(w(m))} c\,s^a D_k.
$$
Only sampled cancellation and the stated functional hypotheses are needed for this identity. The support theorem `insertion_bound` uses `Insertion` and the combinatorics of [Taylor slots](contour-descent.md#3-restoring-the-endpoint). For every resulting term of positive final order $j$, degree $a$ in $s$ and derivative index $k$, it proves
$$
1\le k\le 2j,\qquad a\le 2(2j-k),\qquad 2a+k\equiv 2j\pmod3.
$$
This last statement concerns terms before collecting. It requires no analytic interpretation of $I$. The finite proof is conditional on the specified slots representing the endpoint substitution in the application.

## 3. Precedents and scope

The odd-power characterization is classical. [DeWitt, Lemma III.6](https://deepblue.lib.umich.edu/bitstream/handle/2027.42/93841/edewitt_1.pdf%3Bsequence%3D1#page=32) gives the cancellation criterion and points to [Pragacz, Theorem 2.11](https://www.impan.pl/~pragacz/sq.pdf#page=9) and Stembridge. [Ikeda and Naruse, Definition 1.1](https://arxiv.org/pdf/1112.5223#page=2) give a deformation. The grid argument uses the ordinary interpolation principle of [Alon, Lemma 2.1](https://web.math.princeton.edu/~nalon/PDFS/null2.pdf#page=2). The pinned [Mathlib Newton identities](https://github.com/leanprover-community/mathlib4/blob/c44e0c8ee63ca166450922a373c7409c5d26b00b/Mathlib/RingTheory/MvPolynomial/Symmetric/NewtonIdentities.lean) concern the relationship between elementary symmetric polynomials and power sums. The proof here uses interpolation and elimination. Searches for a prior geometric sampling criterion and Lean code were limited. There is no originality claim.

Run `python3 -B check_cancellation.py` for [independent integer checks](check_cancellation.py). Direct list evaluations give 47,760 grid comparisons on 729 polynomials, with exactly the 27 odd-only inputs passing. The missing-radius example was checked for $1\le e\le12$. The [usual build and axiom checks](formalization.md#reproduction) cover both Lean modules.

For [Bornemann III, Hypothesis II (3.12)](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15), the target is the classical white reference. The Pfaffian ratio still needs a formal proof of polynomiality, stability, its dilation degrees, the border and the opposite-pair residue. The functional law, the analytic substitution and the uniform expansion still require independent justification. The finite criterion alone cannot certify stability across sizes or bound an asymptotic remainder. No conclusion for normalized PCA follows here.
