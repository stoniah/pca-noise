# Unique sorted certificates for the exterior reduction

**Lean proof over the rationals · 31 December 2026**

[Exterior (2)–(5)](edge-exterior.md#3-changes-of-variable-and-their-leading-terms) · [Spanning in §4](edge-exterior.md#4-why-these-products-span) · [Derivative bound in §5](edge-exterior.md#5-cutting-the-order-from-five-times-the-index-to-twice-the-index) · [Pinned build and axiom checks](formalization.md#reproduction)

## 1. Statement

Fix any $\tau\in\mathbb Q$. Let $\mathcal E_n$ denote order $n$ of the [canonical skew exponential](exterior-reduction.md#1-the-exponential) in the exterior algebra on $e_0,e_1,\ldots$ over $\mathbb Q$. Each word $u=(r_1,\ldots,r_l)$ of nonnegative indices gives two objects, with the rightmost operator applied first,

$$
q_u=Q_{r_1}\cdots Q_{r_l}1,\qquad
A_u=(s^{r_1}\partial_s)\cdots(s^{r_l}\partial_s),\qquad
c(u)=\sum_i(2r_i+1).
$$

Write $\mathrm{Cert}(d,x,D)$ if $(x,D)$ is in the rational span of $(q_u,A_u)$ over **nonempty nondecreasing** words with $c(u)\le d$. This uses the same finite coefficients in both columns. The second column records the coefficients of $s^p\partial_s^k$ after applying the product rule.

[`solution` and `Solution.bounds`](Bornemann/Unique.lean) in `Bornemann.Neutral.Fock` prove that there is exactly one array $R_n(k,p)$ satisfying

$$
R_0=\mathrm{Id},\qquad
\mathrm{Cert}(2n,\mathcal E_n,(\mathrm{pull}_\tau R)_n)\quad(n>0).
$$

Here [pull](exterior-reduction.md#3-undoing-the-endpoint) is the triangular endpoint substitution using the formal turning coordinate $s\varphi(hs)$. At every order $n>0$ the restored array has support only in

$$
1\le k\le 2n,\qquad p\le\min\{n+k,2(2n-k)\}.
$$

Furthermore, for all $j,r\ge0$,

$$
R_{j+r}(2j+r,2r)=R_j(2j,0)\frac{((1-2\tau)/5)^r}{r!}.
$$

This includes $\tau=1/2$. Propagation leaves the principal values $R_j(2j,0)$ to be determined. The uniqueness concerns the specified sorted expansion. It makes no assertion about independence of derivatives of a particular function.

## 2. Completing the leading span

[`Completeness.lean`](Bornemann/Completeness.lean) proves `Leads` from the [neutral modes](exterior-modes.md#4-extracting-one-coefficient). Flatten an exterior pair word into an even list. Adjacent swaps change its sign, and equal indices can be brought together to give zero. In a surviving word, delete the possible zero and sort the positive indices. This gives a partition into distinct parts of the original mass $d$. Conversely, prepend zero exactly when the number of positive parts is odd. `strict_index` and `word_mem` therefore bound the dimension of this span above by the number of partitions into distinct parts.

For $d>0$, sort an odd partition of $d$ and send $m$ to $\lfloor m/2\rfloor$. Doubling and adding one recovers each part, so the resulting ordered lists are distinct and have cost $d$. The corresponding leading products have exact mass $d$ and are independent. The [Mathlib proof of Euler's partition theorem](https://github.com/leanprover-community/mathlib4/blob/c44e0c8ee63ca166450922a373c7409c5d26b00b/Archive/Wiedijk100Theorems/Partition.lean) equates the two counts. Hence the included spans agree (`modes_eq`). No independence assumption on the sorted exterior monomials is needed.

For $x$ in this span the coefficient of a sorted leading word $u$ of cost $d$ is

$$
\frac{\mathrm{test}_u(x)}{\prod_{m\ {\rm odd}}a_m!(m/2)^{a_m}},
$$

where $a_m$ counts the frequency $m=2r+1$ and the numerator applies the corresponding lowering modes and takes the scalar part. `extract` and `expansion` use the exact pairing. At mass zero a nonempty pair word has two equal zeros and vanishes. Thus `leads_sorted` never needs the empty product for nonempty input.

## 3. Realizing every lower term

[`Action.lean`](Bornemann/Action.lean) defines the full linear maps on the same exterior algebra by

$$
Q_r x=W_r x+\sum_{i\ge0}\sum_{\ell=0}^{i+2r+1}
\left([z^\ell]\,z(z^2-\partial_z)^r z^i\right) E_\ell I_i x .
$$

Here $W_r$ is the [base variation](exterior-profile.md), $E_\ell$ is left multiplication and $I_i$ is contraction. The outer cutoff stabilizes on each vector since all but finitely many contractions vanish. A common cutoff for $x,y,x+y$ proves additivity, and likewise for scaling. The replacement sum kills $1$. Its commutator with $E_j$ follows from $[E_\ell I_i,E_j]=\delta_{ij}E_\ell$. Pushing through each factor in order gives exactly the sum of single replacements (`delta_hits`), including unsorted words and repetitions. Together with the top action this proves `Letters`.

## 4. Existence and uniqueness

[`word_cert`](Bornemann/Certificate.lean) expands the leading layer using §2. For each sorted product subtract its full counterpart **in the same order**. By [`Filtered.products`](Bornemann/Reduction.lean) the error is in the span of nonempty pair words of strictly smaller mass. Strong induction on mass therefore supplies a certificate for every nonempty pair word. The number of pairs need not decrease.

The skew exponential has mass at most $2n$ at positive order, so `exp_cert` applies. The second column of a certificate satisfies $k>0$ and $2p+k\le d$ by the product rule (`Cert.tight`). Choosing one certificate at each order and inverting pull gives `certified` with the support and propagation of §1. The endpoint inversion uses the [restoration theorem](Bornemann/Restoration.lean).

To check uniqueness, `below_zero` shows that a test of cost $d$ annihilates the lower errors of mass below $d$. Thus if $c(v)\le c(u)$, `triangular` gives $\mathrm{test}_u(q_v)=0$ for $u\ne v$ and the nonzero denominator in §2 for $u=v$. In a nonzero finite relation, choose a word of maximal cost in its support and apply its test. This contradiction proves [`full_independent`](Bornemann/Unique.lean), including the empty product. By `Cert.coeffs` and `Cert.unique` the first column fixes the coefficients and hence the second column, even across different cutoffs. The left inverse of pull then gives uniqueness of $R$.

**Conditional step.** To interpret the formal solution, `Solution.eval` requires [`Rules full rep`](exterior-reduction.md#2-three-hypotheses-for-the-bracket). A relation containing the zero and vacuum pairs, closed under joint linear combinations and carrying $(x,D)$ to $(Q_rx,s^r\partial_s D)$, relates $\mathcal E_n$ to the pulled operator at every order. The [Airy bracket audit](exterior-bracket.md#5-from-a-rational-certificate-to-evaluation) gives a separate hand proof for the actual skew bracket in (5) and checks how to extend the formal identity in shape.

## 5. Attempts to break the calculation

For the following examples only, label words by **odd frequencies** $2r+1$ as in the [exact tests](check_certificate.py). Then

$$
q_{(5)}=e_0e_5-2e_1e_4+2e_2e_3-2e_0e_2,\qquad
\mathrm{test}_{(1,1)}(q_{(5)})=-1.
$$

The cost inequality in §4 matters. Applying low tests before subtracting high products can give spurious coefficients. In fact

$$
e_0e_5=\tfrac{2}{15}q_{(1,1,1,1,1)}+\tfrac23 q_{(1,1,3)}
+\tfrac15 q_{(5)}+\tfrac25 q_{(1,1)}.
$$

Dropping the last term leaves an error $-2e_0e_2/5$. Also $Q_1Q_0 1=Q_0Q_1 1-e_0e_1$ in the original indices. Commuting the full letters without a correction fails.

The test uses $A(z)=\exp(tz^2-t^2z+t^3/3)$ and takes $r![t^r]$ in two expressions. The replacement symbol comes from $zA(z)(z-t)^i$. For the upper triangle of (3), take the polynomial part at infinity in $v$ of $v(v-z-t)A(v)/(v+z-t)$. The omitted numerator term contributes only a constant in $v$ to that polynomial part, so it cannot affect $[z^iv^j]$ for $i<j$. The program compares bit operations to [list operations and recurrences](check_exterior.py), the highest layer to [Schur P coefficients](check_schur.py), and descending subtraction to conversion by transposed matrices. The regular check uses mass through 10. Run the extended test with

```sh
python -B -c 'from check_certificate import run; run(21)'
```

Through mass 21 the six letters $r=0,\ldots,5$ gave 2,682 matching actions. All 446 nonempty canonical words gave matching operator expansions. Of those, 440 used lower words. These finite cross-checks use separate implementations of the algebra. They share the enumeration of partitions and the endpoint product rule with the earlier Python code.

## 6. Prior work and scope

The odd modes and basis are classical. Compare [Wang and Li §2](https://arxiv.org/pdf/1807.02259#page=3), [Liu and Yang (15)](https://arxiv.org/pdf/2103.14318#page=7) and the [Schur derivation](schur-bridge.md#4-a-common-endpoint-rule). This proof checks the rational exterior normalization, filtered action and endpoint reduction together. No priority claim.

[Principal coefficient extraction](exterior-principal.md) now gives a Lean formula for the highest derivative as an exterior functional and a conditional evaluation by a factorial. Polynomial dependence on shape, the passage to real parameters, the unconditional factorial evaluation, the analytic identification with the classical white count and uniform asymptotic errors are outside this result. The argument does not certify [Bornemann III, Hypotheses I and II and conditional Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15), give finite-size accuracy, or transfer an expansion to normalized PCA.
