# Neutral fermions and independent leading products

**Lean proof · 31 December 2026**

[Exterior (4) and §4](edge-exterior.md#4-why-these-products-span) · [Conditional reduction](exterior-reduction.md#2-three-hypotheses-for-the-bracket) · [Build and axiom checks](formalization.md#reproduction) · [Finite controls](check_modes.py)

The [independence theorem](Bornemann/Separating.lean) proves in Lean that the vectors
$$
B_{m_1}\cdots B_{m_k}1,\qquad 1\le m_1\le\cdots\le m_k,\quad m_i\ \text{odd},
$$
including the empty product, are linearly independent over $\mathbb Q$. This holds simultaneously over all weights in the full exterior algebra. A specific coefficient functional distinguishes each product. The proof constructs both raising and lowering operators and identifies the raising operator with the [leading letter in the existing reduction](Bornemann/Letters.lean). It does not assume adjointness, spanning, or the differential bracket rule.

At weight three the first two competing products are
$$
B_3 1=e_0e_3-2e_1e_2,\qquad B_1^3 1=e_0e_3+e_1e_2.
$$
The two coefficient tests below give the diagonal entries $3/2$ and $3/4$ and both off-diagonal entries zero. The squared monomial norms $1/2$ and $1/4$ reproduce this matrix. Counting index zero as positive would change the cross term to $-1/4$.

## 1. Signs and the zero mode

Use the exterior algebra on a countable rational basis indexed by $i\ge0$. Write $E_i$ for left multiplication by $e_i$, and $I_i$ for left contraction with the coordinate dual. Put $c_j=(-1)^{j+1}$ on the integers and set
$$
\psi_j=E_j,\qquad \psi_{-j}=(c_j/2)I_j\quad(j>0),
\qquad \psi_0=(E_0-I_0)/2.
$$
[`Fock.car` and `Fock.finite_I`](Bornemann/Fock.lean) prove
$$
\psi_i\psi_j+\psi_j\psi_i=\mathbf1_{i+j=0}\,(c_i/2)\,\mathrm{id},
\qquad \psi_i x=0\ \text{for all sufficiently negative }i\text{ depending on }x .
$$
For the second assertion, multiplying by a new vector enlarges the necessary cutoff only by its finite support. The proof uses Mathlib's Clifford algebra with zero quadratic form and its [left contraction](https://github.com/leanprover-community/mathlib4/blob/c44e0c8ee63ca166450922a373c7409c5d26b00b/Mathlib/LinearAlgebra/CliffordAlgebra/Contraction.lean). In particular $\psi_0^2=-1/4$. The zero mode can create or remove index zero. Deleting it would change both the commutator and the leading vacuum term.

## 2. A finite boundary calculation at arbitrary weight

[`System`](Bornemann/Neutral.lean) works in any rational module satisfying the two displayed properties. The [concrete instance](Bornemann/Fock.lean) discharges both. For odd $m$ of either sign define
$$
T_m(j)=c_j\psi_{m+j}\psi_{-j},\qquad
A_m x=\lim_{N\to\infty}\sum_{-N\le j<N}T_m(j)x .
$$
This limit is eventual equality. For any integer $q$, `tails` proves that on a fixed $x$, $T_q(j)x$ vanishes for large positive $j$ and equals $\mathbf1_{q=0}\,x/2$ for sufficiently negative $j$. For the latter, anticommute the slots before applying the annihilation property. Thus a nonzero frequency gives a finite sum on each input. A common cutoff for two inputs and their sum establishes linearity.

In `term_comm` the two contributions to $[T_m(j),\psi_i]$ are each $\psi_{m+i}/2$, one at $j=i$ and the other at $j=-i-m$. This proves `shift`,
$$
[A_m,\psi_i]=\psi_{m+i}\quad(i\in\mathbb Z).
$$
The generalization `shift_of` applies to any operator with the same anticommutators as $\psi_i$. At $i=0$ it applies to $E_0$ itself. This matters when turning the shift identity into a rule for words.

For odd $t$ and positive odd $m$, `difference` now gives
$$
[T_t(j),A_m]=T_{t+m}(j-m)-T_{t+m}(j).
$$
Sum over $-N\le j<N$, taking $N$ large enough for $x$ and $A_m x$ separately. The overlapping terms cancel. The $m$ omitted right terms are zero, while each added left term is $\mathbf1_{t+m=0}\,x/2$. This proves `heisenberg`,
$$
[A_t,A_m]x=\mathbf1_{t+m=0}\frac{m}{2}x .
$$
When $t=-m$ the separate infinite sums on the right of the difference formula would diverge. Translating one of those sums and canceling it against the other would lose the entire scalar. There is no truncation of the vector space in this proof.

## 3. Identification with the manuscript

In [`Modes.lean`](Bornemann/Modes.lean) the index `r` means $m=2r+1$, `up r` means $A_m$, and `down r` means $A_{-m}$. The results `up_comm`, `down_up` and `down_one` give the two commutators and $A_{-m}1=0$.

On the vacuum, only $j=-i$ for $0\le i\le m$ can contribute to $A_m$. Pair $i$ with $m-i$. For a positive smaller index the two contributions add to $2(-1)^i e_i e_{m-i}$. At $i=0$ each contributes $e_0e_m/2$. The proofs `up_one` and `up_E` give
$$
A_m1=e_0e_m+2\sum_{i=1}^{r}(-1)^i e_i e_{m-i},\qquad
A_m(e_i x)=e_{i+m}x+e_i A_m x .
$$
This bivector commutes with each generator. Induction over pairs with an arbitrary prefix now gives `letter_top`, exactly `Letters.top` for this exterior algebra and `up`. It includes unsorted and repeated indices. The [`homogeneous` theorem](Bornemann/Separating.lean) places each nonempty product on $1$ in the span of nonempty pair words of mass **equal** to the sum of its frequencies.

**Relation to adjoints, by hand.** In the orthogonal monomial convention of [§4](edge-exterior.md#4-why-these-products-span), the squared norm is $2^{-p}$ for $p$ strictly positive indices. Inserting a positive index halves the squared norm, while inserting zero leaves it unchanged. Thus $E_i^\dagger=I_i/2$ for $i>0$ and $E_0^\dagger=I_0$. Consequently $\psi_j^\dagger=c_j\psi_{-j}$ and $T_m(j)^\dagger=T_{-m}(m+j)$. The finite support on either test vector permits reindexing in the pairing. This identifies the lowering operator with the manuscript adjoint. The formal proof below uses the algebraic lowering operator directly.

## 4. Extracting one coefficient

Write $v_w$ for the product indexed by a list $w$ of positive odd frequencies, and $a_m(w)$ for the multiplicity of $m$. In [`Separating.lean`](Bornemann/Separating.lean), `reorder` and `down_states` prove
$$
A_{-m}v_w=a_m(w)\frac m2 v_{w\setminus m}.
$$
Erase just one occurrence. If absent, the coefficient is zero. Apply the lowering operators for a list $u$ successively, then apply the algebra map taking every $e_i$ to zero. This defines the linear functional $D_u$. A remaining nonempty product has zero scalar part by the leading action and the existing filtration theorem. The `pairing` theorem proves
$$
D_u(v_w)=\mathbf1_{\{u\text{ is a permutation of }w\}}\,
            \prod_m a_m(u)!\,(m/2)^{a_m(u)} .
$$
Lean expresses the product recursively, multiplying by the current multiplicity times $m/2$ at each removal. The recursive factor is provably nonzero. On ordered lists a permutation forces equality. Applying a single $D_u$ to a finite relation proves `independent`. No linear independence of analytic functions is used.

**Remaining span step.** At positive weight $d$, sort the exterior indices, dropping repetitions as zero. The resulting even words are determined by a partition into distinct positive parts, since the parity fixes whether zero is present. Hence this gives an upper bound on the dimension. The independent family supplies the reverse bound by Euler's odd/distinct partition identity. For a direct bijection, write each multiplicity of an odd part $m$ in binary and replace bit $k$ by a part $2^km$. Unique factorization into an odd part and a power of two reverses this. At mass zero every nonempty pair word contains a repeated zero. This last dimension argument is a hand proof. Formalizing the spanning set and cardinality comparison is still necessary for [`Leads`](Bornemann/Reduction.lean).

## 5. Prior work and checks

The commutator and shift are classical. [Wang and Li (2.2), Propositions 2.3 and 2.6](https://arxiv.org/pdf/1807.02259#page=3) give the neutral Hamiltonian, central coefficient and field shift. Over the complex numbers take their $\phi_i=\sqrt{-2}\,\psi_i$. In $H_{-m}$ put $i=m+j$. The sign change for odd $m$ cancels the scalar from rescaling, giving $A_m$. Lean needs only rational coefficients. [Liu and Yang (12)](https://arxiv.org/pdf/2103.14318#page=6) give the adjoint of multiplication by the odd time in the Schur realization. The change $p_m=mt_m$ gives the same $m/2$ on the power sums. See also the [Schur comparison](schur-bridge.md#2-the-leading-spanning-assertion) and [Wieser and Song on geometric algebra in Lean](https://arxiv.org/abs/2110.03551). The purpose is to verify the normalization and its exact connection to the reduction. No priority claim.

Run `python -B check_modes.py` or `python -B -c "from check_modes import run; run(16)"` for the extended [exact checks](check_modes.py). They evaluate the modes on bit masks, compare with the highest layer of [the original field algorithm](check_exterior.py), and independently transpose that algorithm with the monomial norms. They test both parities.

| Maximal input weight | Raising comparisons | Weighted transposes | Commutators | Vacuum pairs |
| ---: | ---: | ---: | ---: | ---: |
| 10 | 430 | 330 | 4,300 | 1,849 |
| 16 | 1,690 | 1,590 | 16,900 | 28,561 |

Compressing to weights at most one before composing gives $-1/2$ on $e_0e_1$ instead of $1/2$. Retaining only one endpoint of the vacuum sum halves the border coefficient. These are finite failure tests. The general theorems use the [pinned Lean build and axiom audit](formalization.md#reproduction).

The full lower-order action, the analytic bracket, the identification with the real Wishart count, the shape-degree bound and uniform analytic remainders remain separate obligations. This work does not resolve [Bornemann III](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15) or give a finite-sample error estimate for normalized PCA.
