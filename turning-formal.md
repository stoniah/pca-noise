# The turning coordinate and the skew kernel in Lean

**31 December 2026** · [Exterior argument, §5](edge-exterior.md#5-cutting-the-order-from-five-times-the-index-to-twice-the-index) · [Proof map and build](formalization.md) · [Exact tests](check_turning.py)

## 1. Statement

The earlier [wave proof](wave-formal.md#1-what-is-formalized) derived divisibility for every normalized coordinate. It left two transformed profile bounds as hypotheses for the weight conclusion. **Both bounds now follow for the turning coordinate (6).** The proof retains a first derivative in the transformed equation. Its factor of $h$ suffices for the induction.

Work over any field $K$ of characteristic zero and take any $\tau\in K$. All theorem names below are in `Bornemann.Profile.Taylor`. Write $f,q$ for the constructed `primary` and `secondary` series of [the wave recursion](wave-formal.md). Let $X=hx$ and set
$$
\psi=x\varphi(X),\quad J=\varphi+X\varphi',\quad
A=1+\tau X\varphi,\quad C=1+X\varphi.
$$
Here primes on series in $X$ mean differentiation in $X$. There is a unique series with $\varphi(0)=1$ satisfying $J^2\varphi C=A^2$. Let $S$ denote the Taylor substitution by $\psi$ specified below.

[`canonical_rows` and `canonical_unique`](Bornemann/TurningSeries.lean) construct the **unique** sequence of corrections $T$ with $T_0=0$ satisfying the pulled recursion (7) with the constructed base variations, velocity $1/J$ for translation, second density $J S q$ and first scalar $S f$. The base Airy kernel is separate. For every $j>0$,
$$
T_j(z,v)=-T_j(v,z),\qquad [z^i v^k]T_j=0\ \text{if }i+k>2j,\qquad
T_j(0,v)=[h^j](J S f)(v).
$$
The theorem specifies the triangular candidate itself. Its inputs require no assumed polynomial cutoffs, division tests, differential equations for unspecified waves or choice of coordinate. Uniqueness is among solutions of this formal recursion with the specified order zero. The statement concerns the data **before** the exterior exponential and endpoint substitution.

To construct the coordinate, compare two normalized series agreeing below $j>0$. At degree $j$ the change in the defect $J^2\varphi C-A^2$ is the change in $\varphi_j$ times $2(j+1)+1$. Indeed the two copies of $J$ each contribute $j+1$, the explicit $\varphi$ contributes one and neither shifted factor sees the new coefficient. [`slope`, `stable`, `turning` and `Turning.unique`](Bornemann/TurningSeries.lean) implement successive corrections, stabilization of each prefix and uniqueness. This includes $\tau=0$ and the vanishing first correction at $\tau=1/2$.

## 2. Identifying the flow

On Airy symbols let $D$ be multiplication by $z$ and $M=z^2-\partial_z$. They represent spatial differentiation and multiplication by $x$. In particular $DM-MD=1$. For any normalized $\varphi$ and any input $a=\sum h^j a_j$ the precise formula is
$$
[h^n]Sa=\sum_{j=0}^n\sum_{k=0}^{n-j}
[X^{n-j}]\frac{(\varphi-1)^k}{k!}\ M^{n-j+k}D^k a_j .
\tag{T}
$$
The extraction acts only on the scalar factor. The order of $M$ and $D$ matters. One $x^k$ comes from the Taylor displacement and another $x^{n-j}$ from $X^{n-j}$.

* [`Multiplier`](Bornemann/Multiplier.lean) represents multiplication by $x^r b(hx)$ by applying $b_i M^{i+r}$ to input row $n-i$ and summing. It proves composition and differentiation laws.
* For a fixed input $a$ independent of $h$, let $P$ denote the [density flow](exterior-pullback.md) and $V=J^{-1}P$. Then $\partial_h P=D(x^2\varphi' V)$ and $DV(a)=J V(Da)$. Since $\partial_h J=\partial_x(x^2\varphi')$, the two product terms involving the derivative of the multiplier cancel. [`value_time`](Bornemann/TaylorFlow.lean) gives $\partial_h V(a)=x^2\varphi' V(Da)$. The fixed-input restriction matters here.
* For $d_k=(\varphi-1)^k/k!$ one has $d_{k+1}'=\varphi' d_k$. Differentiating a Taylor sum through column $l+1$ gives the corresponding right side through column $l$. Induction with **every** cutoff $l\ge n$ gives equality at row $n$. Summing the delayed fixed inputs proves [`scalar_taylor`, `density_taylor` and `chain_rule`](Bornemann/Taylor.lean). The scalar flow is (T), the density flow is $JS$ and $DSa=J S(Da)$.
* [`sub_M`](Bornemann/TaylorAlgebra.lean) proves $S(Ma)=M\varphi(X)Sa$ by commuting $D$ past $M$ in the fixed-input equation. In this expression $M\varphi(X)$ means multiplication by $x\varphi(X)$. Substitution also commutes with delays in $h$ and scalar series in $h$ alone.

## 3. A direct equation for the substituted profile

Assume first that $f$ solves the scalar symbol recurrence. [`raw` and `second_chain`](Bornemann/Turning.lean) give, with $F=S f$ and $G=S(D f)$,
$$
\begin{aligned}
(1+\tau hx)^2 D^2 f
 &=x(1+hx)f-2\tau h(1+\tau hx)D f-\tfrac14\tau^2h^2 f,\\
D^2 F &= J^2 S(D^2 f)+hJ'G .
\end{aligned}
$$
Multiply the second equation by $A^2$ and use the first after substitution. The term $xJ^2\varphi C F$ cancels $xA^2 F$ by (6). Since $D^2-M=\partial_z$, [`Turning.reduced` and `Turning.solve`](Bornemann/Reduced.lean) give
$$
A^2\partial_z F
 = h\left[(A^2J'-2\tau J^2 A)G
          -\tfrac14 h\tau^2 J^2 F\right],\qquad G=J^{-1}D F .
\tag{R}
$$
This avoids the square root and third derivative in the Liouville potential. It proves the required bound directly for $F$. It gives no sharper cancellation for the separately rescaled $Y$ of §5.

[`Turning.profile`](Bornemann/TurningDegree.lean) uses only the scalar equation and (6). Suppose $\deg_z F_i\le 2i$ through $i=j-1$. Any multiplier $b(X)$ preserves a bound $2i+c$ since $M^r$ raises degree by at most $2r$. The single $D$ raises the allowance by one. Divide (R) by the unit $A^2$. At $j>0$ the right side has degree at most $2(j-1)+1$, and at zero it vanishes. Recovering $F_j$ from $\partial_z F_j$ costs at most one degree. An arbitrary constant of integration is harmless.

Now take the [constructed solution](Bornemann/WaveSolution.lean). For the unnormalized transfer $q_*$ the transported multiplier identity is
$$
A S q_* = (1+(2-\tau)X\varphi+\tau^3h^3/2)F .
$$
Normalization by a scalar series in $h$ and multiplication by $J$ preserve the bound. [`Turning.primary_bound`, `Turning.secondary_bound`, `Turning.density_bound` and `Turning.kernel`](Bornemann/TurningDegree.lean) thus supply both inputs of [`wave_kernel`](Bornemann/WaveDegree.lean). The final construction uses uniqueness at each positive order to identify the explicit rows in §1.

## 4. Attempts to break the calculation

[The rational check](check_turning.py) keeps both residuals. Write $E=J^2\varphi C-A^2$ and let $B$ be the right side minus the left side of the raw wave equation. Then the left side minus the right side of (R) should equal
$$
xE F-J^2 S B .
$$
This **test** uses direct Taylor sums, including the factorials. It perturbs the linear coordinate coefficient, replaces the wave by an unrelated polynomial sequence, and does both at once. For $\tau=0,1/101,1/2,100/101,1,-1,2$ the defect identity held in all 28 cases through order ten. The reduced equation alone failed for all 21 perturbed cases. Dropping $hJ'G$ changed every valid example. The routine suite runs through six. These finite checks complement the general proof for $E=B=0$.

The [pinned build and axiom audit](formalization.md#reproduction) cover all eight modules above. Across their 233 safe declarations, including generated helpers, the scan reported only `propext`, `Classical.choice` and `Quot.sound`.

## 5. Attribution and boundary of the proof

The coordinate is classical. [Bornemann I, (3.13) and Lemma 3.2](https://arxiv.org/pdf/2403.07628#page=22) uses the turning change for the unitary Wishart expansion. See also [Dunster, Gil and Segura](https://arxiv.org/abs/1705.01190) on uniform Laguerre asymptotics. [Alexander and Bornemann](https://arxiv.org/abs/2612.24577) and the [associated code](https://github.com/Frederik-Alexander/twclosure#readme) are close comparisons for operator closure and finite corrections. The specific target here is the formal construction of the weighted **skew** rows and their border. No priority claim follows from these comparisons.

The [endpoint audit](edge-endpoint.md) gives a hand argument identifying these rows with the actual white Wishart expansion at comparable dimensions. The analytic normalization, identification and uniform estimates remain outside Lean. The [Lean reduction](exterior-reduction.md) now treats the skew exponential and the inverse endpoint. The degree in $\tau$, the exterior action and leading span, and the analytic Pfaffian identities still require separate arguments. [Bornemann III, Hypotheses I and II and conditional Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15) remain under review. This calculation gives no accuracy guarantee at small sizes and no edge expansion for column-normalized PCA.
