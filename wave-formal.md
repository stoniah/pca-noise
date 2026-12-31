# Lean proof of the mixed Laguerre identity

**31 December 2026** · [Wave manuscript](wave-symbol.md) · [Skew kernel pullback](exterior-pullback.md) · [Proof map and build](formalization.md) · [Rational tests](check_wave_solution.py)

The [earlier formal kernel argument](exterior-pullback.md#1-statement) took one identity between two input profiles as a hypothesis. Lean now constructs both profiles from the scalar Laguerre recurrence and proves the identity at every order. The proof also recovers the scalar recursion from the two-component system. The second equation is essential for the converse at shape zero.

## 1. What is formalized

Work over any field $K$ of characteristic zero with arbitrary $\tau\in K$. Write $p(z),b(z)$ for the symbols of the two densities $f,q$ of [the wave manuscript, §1](wave-symbol.md#1-what-must-be-proved). Write $p_j,b_j$ for their coefficients of $h^j$. The letter $b$ here denotes a profile, separate from the PCA edge location. For the canonical coefficients defined below, Lean proves
$$
 p(0)=b(0)=1,\qquad
 p(z)b(-z)+b(z)p(-z)=2,
 \tag{A}
$$
including the constant $2$ in the full series. The zero arguments mean evaluation at $z=0$, leaving the whole $h$ series. The construction enforces the two individual normalizations. It **derives** the mixed identity. For a check independent of the definition of the diagonal test, the statement of `pairing_coeff` spells out the coefficient at $(h^n,z^i)$,
$$
 \sum_{j=0}^n\sum_{k=0}^i (-1)^{i-k}
 \big(b_{j,k}p_{n-j,i-k}+p_{j,k}b_{n-j,i-k}\big)=2\,\mathbf 1_{\{n=i=0\}},
$$
where $p_{j,k}=[z^k]p_j$ and similarly for $b$.

There is an exact check on the highest possible powers before the turning-point change,
$$
 \deg p_j,\deg b_j\le5j,\qquad
 [z^{5j}]p_j=[z^{5j}]b_j=:c_j,\qquad
 c_0=1,\quad 5(j+1)c_{j+1}=(1-2\tau)c_j.
 \tag{B}
$$
For $\tau=1/2$ the displayed coefficient vanishes at every positive order. The degree bound includes that case. The solution $c_j=((1-2\tau)/5)^j/j!$ follows immediately by induction. Lean checks the recursion, and the rational tests use the factorial expression.

The main outputs are [`normalized_pairing` and `pairing_coeff`](Bornemann/Normalization.lean) and [`primary_bound`, `primary_top`, `secondary_high`, `secondary_bound` and `wave_compatible`](Bornemann/WaveDegree.lean), in the namespace `Bornemann.Profile.Wave`. For **any** coordinate $x\varphi(hx)$ with $\varphi(0)=1$, every transformed numerator in [(7) of the exterior calculation](edge-exterior.md#5-cutting-the-order-from-five-times-the-index-to-twice-the-index) passes the test at the opposite diagonal for the formal density flow. This last assertion needs no degree hypotheses. The sharper kernel weight $2j$ and its border are supplied by `wave_kernel` **conditional on the two transformed scalar bounds** of [the preceding proof](exterior-pullback.md#1-statement). The [turning coordinate proof](turning-formal.md) supplies both for (6) and constructs the unique correction sequence.

## 2. Elimination without dividing by the shape

Let $Z$ denote multiplication by $z^2$ and $M=Z-\partial_z$ as in [the symbol rules (1)](wave-symbol.md#1-what-must-be-proved). In products of operators the rightmost acts first. For an arbitrary input $u$, put
$$
\begin{aligned}
 E u={}&-\partial_z u
 +h(M^2-2\tau MZ-2\tau z)u\\
 &-\tau^2 h^2(M^2Z+2Mz+1/4)u,\\
 R={}&1-\tau^2 hZ,\qquad
 T=1-2\tau hZ+2hRM,\\
 N={}&1+4(1-\tau)hZ+\tau^2h^3 R,\\
 B(u,v)={}&(1+\tau hM)v-(1+(2-\tau)hM+\tau^3h^3/2)u.
\end{aligned}
\tag{C}
$$
Thus $E p=0$ is [the scalar recursion in §4](wave-symbol.md#4-computing-the-wave-without-its-normalization-integrals), and $B(p,g b)=0$ is the multiplier equation after clearing its denominator. Here $g$ is the original scalar normalization, independent of $z$.

The key is a pair of identities **with the residual retained**, valid even on inputs that violate the recursion,
$$
 B(u,Tu)=2\tau h E u,\qquad
 (T^2-N)u=4hR E u .
 \tag{D}
$$
For a direct derivation use $ZM=MZ+2z$ to write
$$
 E=M-Z+h(M^2-\tau(MZ+ZM))-\tau^2h^2(MZM+1/4).
$$
Expand $T^2$ with $A=1-2\tau h Z$. The square contributes $A^2-N=-4hR Z-\tau^2 h^3 R$ and $2hR(AM+MA)+4h^2RMRM$. Factoring $4hR$ gives exactly $E$. Expanding $B$ gives the first identity. [`Laguerre.lean`](Bornemann/Laguerre.lean) proves the commutation, both identities and cancellation of $hR$ by coefficient induction.

In particular $(T^2-N)u=0$ is **equivalent** to $E u=0$. On a solution, $B(u,v)=0$ determines $v=Tu$ by triangularity. At $\tau=0$ the first identity alone says $B(u,Tu)=0$ for every $u$, so an argument that cancels $\tau$ would miss the failure of that shortcut. For instance $u=z$ has coefficient $-1$ at $h^0 z^0$ in $E u$.

To match [(4) in the manuscript](wave-symbol.md#2-a-two-component-transform), remove $e^{t^3/3}$ and put $z=-t$. The derivative on either component is then represented by $M$. Absorb $g$ into the second component $v=g b$. The equations read $Tu=v$, $Tv=Nu$ or, with $d=2hR$, $a=1-2\tau h Z+dZ$,
$$
 d\partial_z u=a u-v,\qquad d\partial_z v=-Nu+a v.
 \tag{E}
$$
[`system_iff`](Bornemann/Transform.lean) proves the equivalence of (E) with $Eu=0$, $B(u,v)=0$. This proof starts in symbol coordinates. Matching the classical spatial functions or their integrals with these symbols remains an analytic step.

## 3. Why the mixed coefficient is constant

The formal proof works for a more general differential system with even entries in $z$,
$$
 d\partial_z Y=A Y,\qquad
 A=\begin{pmatrix}a&b_1\\c_1&a\end{pmatrix},\qquad
 d=2h+O(h^2),\qquad J=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
$$
For any two solutions $Y,U$, differentiate $Y(z)^\top J U(-z)$ and multiply by $d$. The result vanishes since $A(z)^\top J=JA(-z)$. The minus sign from reflection is essential. The two off-diagonal entries can be unrelated. To cancel $d$, the coefficient of order $n+1$ in a product with $d$ determines twice the coefficient at order $n$ of the other factor once the lower orders vanish. Characteristic zero then turns a zero $z$ derivative into constancy in $z$.

[`Series.lean`](Bornemann/Series.lean) proves the two-index Cauchy product rules, the reflection sign and cancellation. [`Pairing.lean`](Bornemann/Pairing.lean) proves the conserved pairing for two solutions and its identification with the alternating diagonal sums of [`Mixed.lean`](Bornemann/Mixed.lean). In particular for a solution whose two order-zero rows are one, the positive-order division tests are equivalent to the product of the two $z$-constant series being one. This statement does not determine either factor separately.

Apply the pairing to $(p,Tp)$ twice. Its value is $2p(0)(Tp)(0)$. [`WaveSolution.lean`](Bornemann/WaveSolution.lean) constructs $p_0=1$ and integrates each positive-order source in $z$ with zero constant. It proves existence and uniqueness for this normalization, with uniqueness also for two arbitrary solutions with the same constant series. Set
$$
 g=(Tp)(0),\qquad b=g^{-1}Tp .
$$
Since $g$ begins at one its formal inverse exists. Multiplication by $g^{-1}$ commutes with reflection and scales the pairing by that same factor when applied to the second component. This gives (A). For (B), $M$ raises the allowed index by two with leading coefficient one. In the first source only $M^2$ and $-2\tau MZ$ can contribute at $5j+4$ from row $j$. The second source raises the index by at most six from row $j-1$. Integration divides by $5j+5$. Neither the positive-order terms of $T$ nor scalar normalization can change the highest coefficient.

**Which initial data are still needed?** [`identify`](Bornemann/Normalization.lean) proves that any triple obeying the scalar recursion, multiplier and individual normalizations must be this triple. The variant `parity_identify` needs only $p_0(0)=b_0(0)=1$ and the two separate comparisons
$$
 p(0)b(0)=b(0),\qquad p(0)b(0)=p(0)
$$
in addition to the recursion and multiplier. These are precisely the conclusions of comparing the two parities [after (6)](wave-symbol.md#3-exact-initial-values-and-the-tilted-comparison). Lean cancels the two units. Neither the positive-tilt remainder nor the passage to the two comparisons is assumed proved by that cancellation. At this stage the gamma ratio from the analytic problem has not been independently identified in Lean.

## 4. Checks and prior work

The [exact tests](check_wave_solution.py) evaluate both identities in (D) on 665 monomial inputs across seven rational shapes. They include zero, $1/2$, one and two values outside the physical range. Removing $1/4$ from the scalar equation fails the square test on all 570 inputs at nonzero shape. At shape zero the multiplier residual vanishes even on the failing inputs. An independent comparison takes the profiles from the [geometric expansion of the spatial multiplier](check_exterior.py), recovers $g b$ by $T$ alone, checks the top coefficients and evaluates both pairings. The standard run goes through order eight. A separate run used order fourteen.

Two changes of normalization stress the assumptions. Multiplying both profiles by $1+h$ preserves the equations but introduces $4h$ in the mixed value. Multiplying $p$ by $1+h$, dividing $b$ by $1+h$ and multiplying $g$ by $(1+h)^2$ preserves the equations and the mixed value but changes the two individual constants in opposite directions. The tests use exact arithmetic.

```sh
sh check.sh
python3 -B -c "from check_wave_solution import test; test(14)"
```

The [pinned build and axiom scan](formalization.md#reproduction) cover the seven modules above. They introduce 271 safe declarations including generated helpers. The only reported dependencies were `propext`, `Classical.choice` and `Quot.sound`.

[Bornemann I, (10.28)](https://arxiv.org/pdf/2403.07628#page=57) gives the differentiated Laguerre expansion for shape bounded below. [Bornemann II, (B.7)](https://arxiv.org/pdf/2503.12644#page=19) gives the primitive expansion relevant to the first constant. The conserved pairing follows from the classical identity for a differential system and its adjoint. [Alexander and Bornemann, p. 19](https://arxiv.org/pdf/2612.24577#page=19) also use polynomial divisibility tests, there for a unitary **hard-edge** kernel. Their [orthogonal soft-edge notebooks](https://github.com/Frederik-Alexander/twclosure#readme) recover three corrections by superposition. Here the exact formal target is (D) and its use for the skew soft-edge numerators at every order. The search did not establish priority.

[Bornemann III, Hypotheses I and II and Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15) concern expansions and derivatives of distribution functions. This Lean result covers one algebraic step. Among the missing links are the actual wave normalizations, the passage from formal Taylor coefficients to analytic substitution, Pfaffian operations and uniform remainders. There is no assertion here about column-normalized PCA.
