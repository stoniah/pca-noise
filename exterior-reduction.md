# From the skew exponential to derivatives at the original endpoint

**Lean proof and scope · 31 December 2026**

[Exterior argument §5](edge-exterior.md#5-cutting-the-order-from-five-times-the-index-to-twice-the-index) · [Contour formulas (1) and (2)](edge-contour.md#1-statement) · [Proof map and build](formalization.md#reproduction) · [Exact comparison](check_restoration.py)

The main result is [`Exterior.from_letters`](Bornemann/Letters.lean). It gives a **conditional** deduction of the derivative bound for the classical real Wishart count. For each positive formal order $n$, the restored coefficient of $s^p\partial_s^k$ can be nonzero only when

$$
1\le k\le 2n,\qquad p\le\min\{n+k,\,2(2n-k)\}.
$$

The result also determines all coefficients on $p+2k=4n$ from the principal derivatives. The proof splits into three parts. The weight estimate uses the actual formal skew rows. The middle step has three explicit hypotheses. The last step works for every input array with the stated support and constructs its inverse endpoint transformation.

The [sorted certificate theorem](exterior-certificate.md) now constructs the first two hypotheses over the rationals and proves uniqueness for the sorted construction. Its algebraic bounds are independent of the third hypothesis.

## 1. The exponential

Work over a field $K$ of characteristic zero in any associative unital $K$-algebra with elements $e_i$. A list of pairs gives the ordered product of the corresponding $e_i e_j$, with mass the sum of all indices. Write $T_n$ for `skewRows` from the [canonical solution of (6) and (7)](turning-formal.md). Set

$$
V_n=\sum_{0\le i<j\le 2n} T_n(i,j)e_i e_j,\quad
V=\sum_{n\ge1}h^nV_n,\quad
\mathcal E_n=\sum_{q=0}^n\frac{[h^n]V^q}{q!}.
$$

[`biv_stable`, `power_short` and `weighted_power`](Bornemann/Wedge.lean) show that enlarging the summation square has no effect, powers with $q>n$ vanish at order $n$, and the remaining coefficients are linear combinations of words with exactly $q$ pairs and mass at most $2n$. Indeed, prepending a pair from row $i>0$ adds at most $2i$ to the mass and leaves order $n-i$ for the remaining factors. Take the upper triangle once, including index zero.

Thus $\mathcal E_0=1$, and `exponential_weight` puts every positive order in the span of **nonempty** words of mass at most $2n$. Nonemptiness describes a representation in a span. Arbitrary algebras can have nonempty products equal to scalars.

## 2. Three hypotheses for the bracket

Here $B_r$ in Lean denotes $B_{2r+1}$ in [equation (4)](edge-exterior.md#3-changes-of-variable-and-their-leading-terms). A list of operator indices has cost $\sum_r(2r+1)$ counted with multiplicity.

* [`Letters`](Bornemann/Letters.lean) assumes linear endomorphisms $B_r,Q_r$ realizing the two explicit formulas on every pair word, including $1$. The full action adds the upper triangle of $W_r$ on the left and sums over single replacements of $e_i$ with symbol $z(z^2-\partial_z)^r z^i$. The leading action shifts one index by $m=2r+1$ in turn and adds $e_0e_m+2\sum_{j=1}^r(-1)^j e_j e_{m-j}$ on the left. The zero-index coefficient is one.
* [`Leads`](Bornemann/Reduction.lean) assumes that every nonempty pair word is in the span of nonempty products of leading operators applied to $1$, of cost exactly its mass. This includes words with zeros and repetitions. The [neutral fermion proof](exterior-modes.md) now constructs the leading action over $\mathbb Q$, verifies `Letters.top`, and proves exact mass and independence for ordered products. The [formal dimension argument](exterior-certificate.md#2-completing-the-leading-span) now establishes this hypothesis over the rationals.
* [`Rules`](Bornemann/Reduction.lean) uses a relation `rep x D` whose intended meaning is $[x]_s=D(F)$. It contains $(0,0)$ and $(1,\mathrm{id})$, is closed under joint addition and scaling, and carries $(x,D)$ to $(Q_r x,s^r\partial_s\circ D)$ by (5). This assumes the bracket identity. Uniqueness of representatives and independence of derivatives are unnecessary. The relation can be restricted to the even part. To apply the theorem one must supply a relation that implies the intended analytic equality. A relation true of all pairs would satisfy these rules and give no analytic information.

[`letter_match` and `Letters.filtered`](Bornemann/Letters.lean) **derive** the single-step weight comparison. The top variation coefficients and the leading monomial of the drift give mass at most the old mass plus $m$, with strict loss for the difference of the actions. Both statements retain nonempty words. [`Filtered.products`](Bornemann/Reduction.lean) propagates the strict loss to ordered products by expanding their difference one letter at a time. Hence `reduce_word` uses strong induction on mass. Replace each leading product given by `Leads` by the full product, apply (5) repeatedly, then reduce the lower-mass error.

On arrays $D(k,p)$ for $s^p\partial_s^k$, left differentiation has entry $(p+1)D(k,p+1)+D(k-1,p)$ with the last term omitted at zero. Thus $s^r\partial_s$ raises $2p+k$ by at most $2r+1$. The first action on the identity introduces a derivative, and later actions preserve positive derivative order. [`action_tight`](Bornemann/Endpoint.lean) and [`reduce_exp`](Bornemann/Reduction.lean) give representatives $P_n$ for $\mathcal E_n$ with $P_0=\mathrm{id}$ and $k>0,\ 2p+k\le 2n$ at positive orders. This is the entire input needed next.

A [separate hand argument](schur-bridge.md#2-the-leading-spanning-assertion) now gives the leading span by a Schur multiplication rule, with an explicit convention for zero. [A contour calculation](schur-bridge.md#4-a-common-endpoint-rule) realizes the step rule on each scalar test. These arguments have yet to be formalized.

## 3. Undoing the endpoint

For the forward endpoint $s\varphi(hs)$ with $\varphi(0)=1$, define

$$
T_m(D)=\sum_{\ell=0}^m
\frac{[X^m]\,(\varphi(X)-1)^\ell}{\ell!}\,
s^{m+\ell}\partial_s^\ell\circ D.
$$

The upper cutoff follows from the zero constant term of $\varphi-1$. Since $T_0$ is the identity, the equations

$$
P_n=\sum_{i=0}^n T_{n-i}(R_i),\qquad
R_n=P_n-\sum_{i<n}T_{n-i}(R_i)
$$

are mutually inverse on arrays by [`pull_restore` and `restore_pull`](Bornemann/Endpoint.lean). This avoids assuming a reversion series. In `from_letters` the precise representation is `rep` of $\mathcal E_n$ by the **pullback** of $R$ at $n$.

For $m=n-i>0$, any surviving entry comes from some $R_i(b,c)$, with $a$ of the $\ell$ derivatives reaching the function and the others differentiating its coefficient. [`transfer_source`](Bornemann/Endpoint.lean) gives

$$
1\le\ell\le m,\quad a\le\ell\le c+a,\qquad k=b+a,\quad p=c+m+a.
$$

If $b=0$ then $i=c=0$ by induction, so $a=\ell>0$. Also $p-k=c-b+m\le n$ and $p+2k=c+2b+m+3a\le4n$. Since $k\le2i+m<2n$, the principal entries $R_n(2n,p)=P_n(2n,p)$ are unchanged. These are [`restore_bound` and `restore_principal`](Bornemann/Restoration.lean).

## 4. Equality on the boundary

On $p+2k=4n$ the preceding inequalities force $a=\ell=m$ and $c+2b=4i$. The multiplier is $\varphi_1^m/m!$ since only linear terms survive in $[X^m]\,(\varphi-1)^m$. [`transfer_boundary`](Bornemann/Restoration.lean) computes the full entry, retaining possible cancellations. Write

$$
f_j(R)=\sum_{r\ge0}R_{j+r}(2j+r,2r)X^r.
$$

[`pull_front`](Bornemann/Front.lean) gives $f_j(P)=\exp(\varphi_1 X) f_j(R)$. The input bound $2p+k\le2n$ makes $f_j(P)$ constant. Differentiating the product of the two opposite exponential series proves their inverse identity. Hence `restore_front` and the first coefficient of (6) give, for every $j,r\ge0$,

$$
R_{j+r}(2j+r,2r)=R_j(2j,0)\frac{((1-2\tau)/5)^r}{r!}.
$$

[`Exterior.boundary`](Bornemann/Letters.lean) recovers [equation (2)](edge-contour.md#1-statement), including the vanishing for $r>0$ at $\tau=1/2$, **if** $R_j(2j,0)=((\tau-3)/5)^j/j!$ for every $j$. Identification of that sequence is an extra obligation.

## 5. Checks and limits

[The rational test](check_restoration.py) builds (7), multiplies the exterior series, converts to operators, then compares every restored coefficient against direct substitution using $\chi\varphi(X\chi)=1$ and powers of $\chi$ and $\chi-1$. The latter path takes no operator derivatives. Both share the pulled input. The older raw exterior construction supplies another comparison through order four. A probe $s\partial_s$ at order two detects loss of the coefficient derivative at all seven shapes $0,1/4,1/2,3/4,1,-1,2$.

The regular check runs through order five (147 boundary entries). The extended run through nine (385 entries) passed with `python -B -c "from check_restoration import check; check(9)"`. These are finite calculations. The Lean results quantify over all formal orders.

[Bornemann I, (3.13) and Lemma 3.2](https://arxiv.org/pdf/2403.07628#page=22) already use the turning change. The [existing contour formalization](contour-descent.md) counts individual slots after inverse substitution. Here the forward coordinate determines the entire restored array. [Alexander and Bornemann](https://arxiv.org/abs/2612.24577) and [their code](https://github.com/Frederik-Alexander/twclosure#readme) provide a comparison for explicit low-order corrections. No priority claim follows.

The analytic bracket rule, polynomial dependence on $\tau$, the analytic wave identification and uniform remainders still need Lean proofs. [Bornemann III, Hypotheses I and II and conditional Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15) remain under review. This argument gives no small-sample accuracy guarantee or normalized PCA expansion.
