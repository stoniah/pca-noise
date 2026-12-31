# Lean proofs for the transformed Airy profiles and the skew kernel

**31 December 2026** · [Manuscript](edge-exterior.md) · [Proof map and build](formalization.md) · [Rational tests](check_pulled.py)

The [exterior argument, §5](edge-exterior.md#5-cutting-the-order-from-five-times-the-index-to-twice-the-index) needs to cut the input weight at order $j$ from $5j$ to $2j$. The Lean proofs below establish the weight induction for the scalar profiles and the kernel, including the zero row representing the border. They also construct the variation of the undisturbed kernel in [(2)–(4)](edge-exterior.md#3-changes-of-variable-and-their-leading-terms) without division.

The kernel theorem is **conditional**. One can give Lean either a solution of (7), or explicit tests of its right hand sides. The tests are finite through any prescribed order. An obstruction at the very first order shows why one cannot assume that normalized profiles of the right degree automatically pass them.

## 1. Scalar coefficients after (6)

Work over a characteristic-zero field, for instance the rational functions in $\tau$. The formal symbol of $\operatorname{Ai}^{(i)}$ is $z^i$. Lean uses arbitrary coefficient sequences indexed by nonnegative integers. The operations `shift`, `diff` and `spatial` are multiplication by $z$, differentiation in $z$ and $M=z^2-\partial_z$. See the [symbol rules](wave-symbol.md#1-what-must-be-proved).

Write $b_r=[X^r]b_*(X)$ for the potential in $Y''-xY=h^2 b_*(hx)Y$. The hypotheses of [`Airy`](Bornemann/Profile.lean) are the exact coefficient equations
$$
 \partial_z Y_0=\partial_z Y_1=0,\qquad
 \partial_z Y_{j+2}=\sum_{r=0}^j b_r M^r Y_{j-r}.
$$
Given any constants $Y_j(0)$ and any $b$, `profile_exists_unique` constructs the unique solution. No weight hypothesis on the input rows is used. `Airy.bound` and `Airy.top` prove
$$
 \deg Y_j\le\max(2j-3,0),\qquad
 (2j+1)[z^{2j+1}]Y_{j+2}=b_jY_0(0).
$$
Here and below a degree bound means vanishing above the stated index, including for the zero polynomial. Multiplication by $x$ raises the bound by two and preserves the extreme coefficient. Every term with $r<j$ misses the extreme coefficient of the source. These facts give the sharper bound before multiplying by the density factors.

For an arbitrary multiplier $\sum_{r\ge0} h^r\sum_{k=0}^r a_{rk}x^k$, define
$$
 (aY)_j=\sum_{r=0}^j\sum_{k=0}^r a_{rk}M^k Y_{j-r}.
$$
This operation is `dress`. `Airy.dress_bound` gives weight at most $2j$ and `Airy.dress_top` gives $[z^{2j}]\, (aY)_j=a_{jj}Y_0(0)$. In the manuscript the two inputs below are $\tilde q$ and $g=\tilde f/\psi'$. They use different multipliers of the same $Y$. The substitution (6), the transformation of the differential equation, and the identification of those multipliers remain external to Lean.

## 2. Constructing the base variation

[`variation_base` and `base_exists_unique`](Bornemann/Base.lean) solve (2) exactly. Here is a coefficient construction that avoids substituting $v=t-z$ into a quotient. This section uses $v$ for the second symbol variable and **exponential** coefficients in $t$, indexed by $r$. Put
$$
 A_r=M^r1,\quad V_r=M^rz,\qquad
 C_0=0,\quad C_{r+1}=M_z C_r+V_r(v)-zA_r(v).
$$
The commutator $[M,z]=-1$ gives $V_r=zA_r-rA_{r-1}$ and $zV_r=A_{r+1}+rV_{r-1}$. Terms multiplied by zero are omitted. The key invariant of `bridge_div` is
$$
 (z+v)C_r=A_r(v)-A_r(z)+r C_{r-1}.
$$
Indeed $(z+v)M_z=M_z(z+v)+1$. On applying this to the recursion, the extra $C_r$ is precisely what changes $r$ to $r+1$. Thus formally $C(t)$ is the quotient of $A(v,t)-A(z,t)$ by $z+v-t$ in (3).

Set $W_r=vA_r(v)-zA_r(z)-2zv C_r$. The invariant implies
$$
 (z+v)W_r=(zA_r(z))v-z(vA_r(v))
             +vV_r(v)-zV_r(z)+rW_{r-1}.
$$
This is the manuscript's recurrence including the first step. [`Base.bound`, `Base.skew` and `Base.border`](Bornemann/Kernel.lean) show that any such family is skew, has weight at most $2r+1$ and has zero row $W_r(0,v)=vA_r(v)$. Here “zero row” means the row indexed by zero. The last identity uses `pow_shift` and fixes the scalar coordinate. `Base.leading_zero` and `Base.leading` give the upper-triangular coefficients of total weight $2r+1$,
$$
 [z^i v^{2r+1-i}]W_r=
 \begin{cases}1&i=0,\\2(-1)^i&1\le i\le r.\end{cases}
$$
This checks the pair-creation part of (4). The neutral fermion commutators and basis theorem in §4 of the manuscript are separate steps.

## 3. What is required for (7)?

Use $u_r=[X^r]\, (1/\psi')$, with $X=h x$ and $u_0=1$, and write $q=\tilde q$, $f=\tilde f$. Only positive $u_r$ are passed to the recurrence. The leading 1 is incorporated on the left. Here the index $j$ is an **ordinary** power of $h$. On two-variable symbols let
$$
 L_r=z M_z^r+v M_v^r,\qquad
 a\wedge b=a(z)b(v)-b(z)a(v).
$$
[`Pulled`](Bornemann/Kernel.lean) requires at each $j\ge1$
$$
 (z+v)D_j=N_j,\qquad
 N_j=\sum_{i=0}^j q_i\wedge (z g_{j-i})
       -u_j W_j-\sum_{r=1}^{j-1} u_r L_r D_{j-r}.
$$
The undisturbed kernel is handled by $W_j$. No fictitious polynomial $D_0$ enters the calculation. Lean indexes this step by $j-1$ in `forcing`, `residual` and `Passes`.

* `kernel_weight` assumes the two profile representations, the scalar equation, (2) and (7). It proves $\operatorname{wt} D_j\le 2j$ at **every** positive order. The numerator has weight at most $2j+1$ by induction. [`Weight.lower`](Bornemann/Skew.lean) removes one unit by triangular division. Even an infinite coefficient array solving the equation must have this finite support.
* [`Pulled.skew` and `Pulled.border`](Bornemann/Border.lean) recover skewness and $D_j(0,v)=f_j(v)$. For the border one needs $q_i(0)=\mathbf1_{i=0}$, $f_0=1$, and the positive orders of $g=(1/\psi')f$, encoded by `Multiplies`. In row zero the flux is $v g_j(v)$. The $W_j$ term supplies $u_j v M^j f_0$. The remaining velocity terms subtract $u_r v M^r f_{j-r}$ by induction. This is where normalization affects the result.
* [`finite_iff` and `all_iff`](Bornemann/Compatibility.lean) replace assumed solutions by tests. Construct the next candidate from the earlier candidates by $D_{0,k}=N_{0,k+1}$ and $D_{i+1,k}=N_{i+1,k+1}-D_{i,k+1}$, suppressing the order index. For every $m=0,\ldots,2j+1$ check
$$
 \sum_{i=0}^{m}(-1)^{m-i}N_{i,m-i}=0.
$$
This is the coefficient of $z^m$ at $v=-z$. `residual_bound` proves the degree cutoff before assuming **any** of these tests. `forced` shows every solution must coincide at positive orders with the candidate. Passing the tests through order $J$ is equivalent to existence through $J$, including $J=0$. Passing them for every $j$ gives a single solution at all orders.

* `checked_kernel` combines the tests with the profile equations and normalizations. It constructs a solution with the weight bound, skewness and prescribed border, using the proved base variation.

**Failed shortcut.** Let $q_0=g_0=f_0=1$, $q_1=z^2$, $g_1=f_1=0$ and $u_1=0$. This fits the multiplier model with $Y_0=1$, higher rows zero and $b=0$, since $M1=z^2$. The first numerator is $z^2v-zv^2$, which becomes $-2z^3$ at $v=-z$. [`obstruction`](Bornemann/Border.lean) proves no coefficient array solves the division. These data are an algebraic control. They are not the Wishart profiles.

## 4. Independent checks and limitations

Run the [ordinary build and axiom checks](formalization.md#reproduction) or `sh check.sh` after fetching the pinned dependencies. The root module reaches [Compatibility](Bornemann/Compatibility.lean) via [Mixed](Bornemann/Mixed.lean). Compatibility imports the five other profile modules transitively. The audit covered all 294 safe declarations across the six modules, including generated helpers. The only dependencies reported were `propext`, `Classical.choice` and `Quot.sound`.

[`check_pulled.py`](check_pulled.py) takes a second route through the coefficients. Starting with the original Laguerre wave recurrence in [`check_exterior.py`](check_exterior.py), it solves the coordinate equation for $\varphi$, expands $f(x\varphi)$ by Taylor's formula and reconstructs $Y$ by multiplying by the appropriate Jacobian and wave factors. In particular it does **not** generate $Y$ from the differential recurrence under test. It checks that recurrence against the transformed potential, then forms (7), tests the alternating sums, divides from the opposite end of the diagonal to Lean and compares the entire border with the transformed density. The earlier algorithm also computes $W_r$ by division, in contrast to Section 2's recurrence for $C_r$.

The suite passed at $\tau=0,1/8,\ldots,1$ through order seven. The separate order-twelve checks below passed at all four parameters. These are rational checks at finite orders. Zero is a formal shape limit. The numerical size of the remainder for actual matrices is outside these tests.

```sh
python3 -B check_pulled.py
python3 -B - <<'PY'
from check_pulled import Q, check
for t in (Q(1,101), Q(1,2), Q(100,101), Q(1)):
    check(t, 12)
PY
```

Omitting the base contribution $u_1W_1$ broke first-order divisibility at every regular test node except $\tau=1/2$. There $u_1=2(1-2\tau)/5$ is zero, so that single example would be a poor check.

**What remains conditional.** The tests in Section 3 are equivalent to solvability of the formal recurrence. The [formal density pullback](exterior-pullback.md) now proves all these tests from the mixed identity of the original symbols. The [wave calculation](wave-formal.md) supplies the mixed identity for the canonical formal Laguerre symbols. The [turning coordinate proof](turning-formal.md) links the flow to Taylor substitution and proves the two scalar bounds for (6). The identification with actual wave coefficients remains analytic. The exterior exponential, spanning argument, endpoint identity and uniform analytic estimates require separate justification. None of the Lean results certifies [Bornemann III, (3.10), (3.12) or conditional Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15). The intended application is the classical real white Wishart reference. The column-normalized PCA problem involves additional estimates.

## 5. Prior work

* [Bornemann I, (3.13) and Lemma 3.2](https://arxiv.org/pdf/2403.07628#page=22) already uses the turning-point coordinate to simplify the first three unitary kernel corrections. [Bornemann II, Appendix B](https://arxiv.org/pdf/2503.12644#page=19) supplies wave expansions. The formal series calculation here begins after the change of variable.
* [Wang and Li, §2](https://arxiv.org/pdf/1807.02259#page=3) describe the neutral fermion setting. The coefficients in Section 2 check the normalization required for the skew density and border in this manuscript.
* [Alexander and Bornemann, §III](https://arxiv.org/abs/2612.24577) give a computational method using operator identities. Their [public repository](https://github.com/Frederik-Alexander/twclosure#readme) describes deriving three orthogonal corrections by superposition. Here the algebraic question is the transformed skew symbol and when it admits division at each order. The proof of the bound is quantified over all orders and remains conditional on its stated inputs. There is no priority claim.
