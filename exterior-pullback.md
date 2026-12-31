# Transporting the skew kernel through the Airy coordinate

**31 December 2026** · [Formal proof map](formalization.md) · [Exterior argument, §5](edge-exterior.md#5-cutting-the-order-from-five-times-the-index-to-twice-the-index) · [Independent Taylor tests](check_transport.py)

The [previous proof](exterior-profile.md#3-what-is-required-for-7) had a separate divisibility test at every order of (7). We can now discharge **all** those tests from the single mixed identity of the original profiles. The result is a general Lean proof for the pullback defined by the density flow. The [later Lean proof](wave-formal.md) supplies the original identity for the canonical Laguerre symbols. Identifying the actual wave coefficients and the formal flow with analytic substitution are separate steps.

## 1. Statement

Let $K$ be a characteristic-zero field. Write $p(z)$ and $b(z)$ for the symbols of the two original densities $f$ and $q$, with coefficients that are ordinary series in $h$. Both start at $1$ in order zero. Assume the mixed part of [wave-symbol (2)](wave-symbol.md#1-what-must-be-proved),
$$
 p(z)b(-z)+b(z)p(-z)=2.
 \tag{A}
$$
Take any $\varphi(X)$ with constant coefficient $1$, $X=h x$, and put
$$
 \psi=x\varphi(X),\qquad J=\varphi+X\varphi',\qquad
 u=1/J,\qquad v=\varphi'/J .
$$
Here primes on series in $X$ mean $\partial_X$. Write $P$ for the formal density flow of Section 3 and $\tilde q=Pq$, $\tilde f=Pf$, $g=u\tilde f$. Multiplication by $x$ on a symbol means $M=z^2-\partial_z$. In the two-variable formulas use $y$ for the second symbol variable and $\nabla=z+y$. Let $L_r$ act by $z M_z^r+y M_y^r$.

**[`mixed_compatible`](Bornemann/Mixed.lean).** At every $j\ge1$ construct the numerator
$$
 N_j=[h^j](\tilde q\wedge z g)-u_j W_j
      -\sum_{r=1}^{j-1}u_r L_r T_{j-r},
 \qquad T_j=\operatorname{divide}(N_j).
 \tag{B}
$$
Here $u_j=[X^j]u$, $W_j$ is the [base variation](exterior-profile.md#2-constructing-the-base-variation) and `divide` is the triangular candidate, defined even in case of failure. Then $N_j(z,-z)=0$ identically. Thus $\nabla T_j=N_j$. Lean indexes the numerator at $j-1$. Neither profile degree bounds nor separate constant-symbol normalizations at positive orders enter this conclusion. All identities make sense even for infinite coefficient arrays.

**[`mixed_to_kernel`](Bornemann/Mixed.lean).** Assume also $b(0)=1$ as an identity in $h$ and the two profile bounds $\deg\tilde q_j,\deg g_j\le 2j$ for all $j$. There is a solution of (B), skew at every positive order, with
$$
 \operatorname{wt} T_j\le 2j,\qquad T_j(0,y)=\tilde f_j(y).
$$
The [uniqueness result](Bornemann/Kernel.lean) fixes every positive row. The original symbols need no weight hypotheses. In particular the $2j$ bound on the kernel is conditional on the transformed scalar bounds. [`Airy.dress_bound`](Bornemann/Profile.lean) supplies such bounds given the scalar recurrence and the multiplier representations. The [turning coordinate proof](turning-formal.md) establishes the scalar bounds for the canonical symbols under (6) by a direct equation for the substituted profile.

## 2. Why the base is needed

The undisturbed kernel is not an ordinary two-variable symbol. Represent a scalar multiple $c$ of it plus a correction $F$ by $(c,F)$. The action on a density symbol is $A_r=z M^r$. The action on augmented kernel data is
$$
 B_r(c,F)=(0,c W_r+L_r F).
$$
The first slot here counts copies of the base. The border is separately encoded by the row at $z=0$.

[`Density.lean`](Bornemann/Density.lean) proves $[A_r,A_s]=(s-r)A_{r+s-1}$ by $[M,z]=-1$. The two axes commute, giving the same relation for $L$. The key additional identity is
$$
 L_r W_s-L_s W_r=(s-r) W_{r+s-1}.
 \tag{C}
$$
The zero coefficient at $r=s=0$ removes any negative index. By (2) of the manuscript, $L_0W_s=L_sW_0+sW_{s-1}$ with $W_0=1\wedge z$. This settles the axes. For positive $r,s$ apply $L_0$ to the left side of (C). The commutator on $W_0$ gives $(s-r)L_{r+s-1}W_0$. The two smaller instances of (C) contribute
$$
 \{r(s-r+1)+s(s-r-1)\} W_{r+s-2}
 =(s-r)(r+s-1)W_{r+s-2}.
$$
Together these give $L_0$ of the right side. Injectivity of $\nabla$ finishes the proof. Thus $B$ has the required bracket on the full augmented data. No division by a kernel or analytic decay argument is needed for this identity.

## 3. Transport of translation

For any of these actions $R$ define
$$
 V(h)=\sum_{i\ge0} h^i v_i R_{i+2},\qquad
 U(h)=\sum_{i\ge0} h^i u_i R_i.
$$
The index shift by two comes from $\partial_h\psi/\psi'=x^2v(hx)$. For a fixed input $a$ define $E(a)_0=a$ and
$$
 (n+1) E(a)_{n+1}=\sum_{i=0}^n V_i E(a)_{n-i}.
$$
For an input $d=\sum_j h^j d_j$ put $(Pd)_n=\sum_{j=0}^n E(d_j)_{n-j}$. Evolving the whole input as if fixed would omit changes of the original waves.

[`Coordinate.lean`](Bornemann/Coordinate.lean) constructs the inverse of $J$ and proves
$$
 u'=v X u'-(Xv'+2v)u .
$$
Indeed $J'=2\varphi'+X\varphi''$ and $v=\varphi'u$, so the mixed derivative terms cancel. The coefficient of $v_i u_{n-i}$ on the right is $n-2i-2$, exactly the bracket factor in $[R_{i+2},R_{n-i}]$. Hence $\partial_h U=[V,U]$. By the ordinary product rule, $UE(a)$ evolves with $V$ starting from $R_0a$. Uniqueness and summation over the input rows give
$$
 U P d=P(R_0d).
 \tag{D}
$$
[`Flow.lean`](Bornemann/Flow.lean) proves the coefficient identities and uniqueness. [`Transport.lean`](Bornemann/Transport.lean) proves (D), preservation of the base slot and extraction of the $u_j W_j$ term. [`PairFlow.lean`](Bornemann/PairFlow.lean) proves that a bilinear map respecting the infinitesimal actions intertwines the flows, including the reordering of the four indices of two varying inputs.

## 4. Recovering the flux

For the untransformed problem, the flux at $y=-z$ is $-z$ times the left side of (A). [`raw_iff`](Bornemann/Mixed.lean) proves (A) equivalent to existence of all original correction rows $D_j$ with
$$
 B_0(1,D)=(0,q\wedge z f),\qquad D_0=0.
$$
Here the zeroth correction row excludes the base. The formal proof telescopes the diagonals and uses the exact quotient criterion. The separate statement `diagonal_formula` checks the alternating signs.

Apply (D) to these augmented data. The wedge respects $A$ and $B$ because its image has zero base slot. Applying (D) also to $f$ gives $P(zf)=z(u\tilde f)$. Consequently the right side becomes $(0,\tilde q\wedge z g)$. This is [`pullback_equation`](Bornemann/Pullback.lean). [`forced`](Bornemann/Compatibility.lean) identifies the triangular candidates with the transported solution, proving all the tests in (B). Since each density generator has zero constant coefficient, $P$ preserves $b(0)$. This yields the border under the stated normalization.

## 5. Checks and limits

**Hand link to the manuscript.** For a fixed smooth density $a$, differentiating $\psi'a(\psi)$ in $h$ gives $\partial_x((\partial_h\psi)a(\psi))$. This is the defining flow with the velocity above. The two-variable formula follows by the product rule on the two Jacobians and the chain rule in both arguments. One still needs the representation of the base variations as actual functions and justification of the analytic operations. Lean uses the formal ODE definition and the symbol equations.

[The independent rational test](check_transport.py) compares the flow with Taylor substitution at five shapes, including $\tau=1/2$ where the first coordinate correction vanishes. It computes the original skew rows by division, transports them, then independently divides (B) with Taylor-transformed inputs. It also checks three coordinates on
$$
 p=(1+h)/(1-hz^3),\qquad b=(1+hz^3)/(1+h).
$$
These satisfy (A) but violate the individual normalizations. The first transported kernel row exceeds weight two. Replacing $v$ by $\varphi'$ fails the order-two Taylor check on both controls with nonzero linear coordinate coefficient and passes on the third. The regular suite uses order six. A separate run used order ten.

```sh
python3 -B check_transport.py
python3 -B -c "from check_transport import test; test(10)"
```

The [build and axiom checks](formalization.md#reproduction) covered 190 safe declarations in these seven new modules, including generated helpers. The only reported dependencies were `propext`, `Classical.choice` and `Quot.sound`. The scope is the classical white reference. This does not certify the full [Bornemann III hypotheses or Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15), the exterior spanning argument, any uniform remainder or a claim for normalized PCA.

## 6. Prior work

The action on densities and its Lie bracket are classical. See [Ovsienko and Roger, p. 2](https://ovsienko.perso.math.cnrs.fr/Publis/Indag.pdf#page=2) for the action on tensor densities. [Bornemann I, (3.13) and Lemma 3.2](https://arxiv.org/pdf/2403.07628#page=22) already simplifies the first three unitary kernel corrections by a turning-point change. [Alexander and Bornemann](https://arxiv.org/abs/2612.24577) use operator algebra for unitary corrections. The accompanying [orthogonal examples](https://github.com/Frederik-Alexander/twclosure#readme) recover three corrections by superposition. The specific statement verified here concerns a skew base satisfying (2), its transported wedge and the exact diagonal criterion for every order. The comparison is incomplete and establishes no priority.
