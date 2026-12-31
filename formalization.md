# Lean proofs for the soft-edge count

[Research record](RESEARCH.md) · [Ordered series](edge-ordered.md) · [Count formula](edge-count.md) · [Lean imports](Bornemann.lean)

## What is checked

The [contour proof guide](contour-descent.md) gives the precise recurrence assumptions, weight accounting, endpoint choices, coefficient multiplicities and a separate one-variable consistency theorem.

The [exterior proof guide](exterior-profile.md) covers the transformed profile recurrence, the base variation and the exact hypothesis needed for divisibility at (7). The results are general coefficient identities. The count weights can be arbitrary, even signed, and the support can be any finite subset of the natural numbers. The proofs use neither an eigenvalue distribution nor an asymptotic approximation.

| Manuscript step | Lean result | Scope |
| --- | --- | --- |
| [Ordered series §1, (1)](edge-ordered.md#1-selecting-ordered-levels) | [`weight_parity` and `weight_subsets`](Bornemann/Ordered.lean) | For every count, factor the alternating product into pairs and expand it over all subsets. |
| [Signs before and after (4)](edge-ordered.md#1-selecting-ordered-levels) | [`rank_balance`, `triangular_sign` and `selection_sign`](Bornemann/Ordered.lean) | For any finite set of selected ranks, count crossings of earlier unselected positions. The resulting sign cancels the proposed inverse-pair sign, including the odd border. |
| [Finite auxiliary functions](edge-count.md#1-statement) | [`auxiliary_split`, `ordinary_split` and `branch_difference`](Bornemann/Count.lean) | Decompose the two signed products and extract their exact difference over a commutative ring. |
| [Finite counterpart of (1)](edge-count.md#1-statement) | [`reconstruct_regular`, `numerator_error` and `reconstruct`](Bornemann/Count.lean) | Prove the regular identity, calculate the error of any numerator, then recover the quotient formula for either nonzero root over a field with $2\ne0$. |
| [Scalar profiles after (6)](exterior-profile.md#1-scalar-coefficients-after-6) | [profile_exists_unique, Airy.bound, Airy.top and Airy.dress_bound](Bornemann/Profile.lean) | Solve the potential recurrence with arbitrary constants, then bound the transformed profiles. |
| [Variation (2)–(4)](exterior-profile.md#2-constructing-the-base-variation) | [variation_base, base_exists_unique and Base.leading](Bornemann/Base.lean) | Construct the base symbol and verify its upper-triangular coefficients at maximum weight. |
| [Division in (7)](exterior-profile.md#3-what-is-required-for-7) | [quotient_iff and Weight.lower](Bornemann/Skew.lean) | Prove exact solvability by alternating sums on each diagonal and lower the weight by one. |
| [Kernel induction](edge-exterior.md#5-cutting-the-order-from-five-times-the-index-to-twice-the-index) | [kernel_weight](Bornemann/Kernel.lean), [Pulled.skew, Pulled.border and obstruction](Bornemann/Border.lean) | Prove the conditional weight bound, skewness and normalized border. Exhibit a first-order obstruction. |
| [Solvability of (7)](exterior-profile.md#3-what-is-required-for-7) | [finite_iff, all_iff and checked_kernel](Bornemann/Compatibility.lean) | Use explicit tests in place of assuming a solution, at a fixed truncation or at every order. |
| [Action of the base](exterior-pullback.md#2-why-the-base-is-needed) | [Base.cocycle and Base.augmented_bracket](Bornemann/Density.lean) | Derive the density bracket including the undisturbed kernel directly from (2). |
| [Velocity and transport](exterior-pullback.md#3-transport-of-translation) | [velocity_law](Bornemann/Coordinate.lean), [intertwine](Bornemann/Flow.lean), [Lie.pull_translation](Bornemann/Transport.lean) | Construct the two velocities from any series with constant term one and transport simultaneous differentiation. |
| [Transformed flux in (7)](exterior-pullback.md#4-recovering-the-flux) | [Respects.pull_pair](Bornemann/PairFlow.lean), [pullback_equation](Bornemann/Pullback.lean) | Transport the wedge of two varying inputs and derive (7) for the formal flow from the untransformed flux equation. |
| [Wave identity (2) to kernel (7)](exterior-pullback.md#1-statement) | [raw_iff, mixed_compatible and mixed_to_kernel](Bornemann/Mixed.lean) | The mixed identity gives all transformed division tests without degree hypotheses. Two scalar bounds and the constant-symbol normalization of the second density give the weight and border. |
| [Elimination from (4)](wave-formal.md#2-elimination-without-dividing-by-the-shape) | [scalar_square and transfer_iff](Bornemann/Laguerre.lean), [system_iff](Bornemann/Transform.lean) | Prove two residual identities and equivalence to the scalar recursion with multiplier, including shape zero. |
| [Conservation in (2)](wave-formal.md#3-why-the-mixed-coefficient-is-constant) | [cancel_speed](Bornemann/Series.lean), [constant_pairing and mixed_iff](Bornemann/Pairing.lean) | An even system with equal diagonal entries preserves the reflected pairing. Compute its constant. |
| [Canonical solution of the wave recursion](wave-formal.md#1-what-is-formalized) | [primary_solves and scalar_unique](Bornemann/WaveSolution.lean), [normalized_pairing and parity_identify](Bornemann/Normalization.lean) | Construct and normalize both symbols. Identifying external inputs from parity requires both product comparisons. |
| [Original degree and transformed divisibility](wave-formal.md#1-what-is-formalized) | [primary_top, secondary_high, wave_compatible and wave_kernel](Bornemann/WaveDegree.lean) | Prove the original degree bound and leading recurrence. All transformed division tests follow. For a general coordinate the weight conclusion requires two scalar bounds. |
| [Flow and substitution (T)](turning-formal.md#2-identifying-the-flow) | [value_time](Bornemann/TaylorFlow.lean), [scalar_taylor, density_taylor and chain_rule](Bornemann/Taylor.lean), [sub_M](Bornemann/TaylorAlgebra.lean) | Prove equality of the formal flows with explicit Taylor sums, including the density Jacobian. |
| [Transformed equation (R)](turning-formal.md#3-a-direct-equation-for-the-substituted-profile) | [raw, second_chain](Bornemann/Turning.lean), [Turning.reduced](Bornemann/Reduced.lean), [Turning.profile and Turning.kernel](Bornemann/TurningDegree.lean) | Keeping a first derivative gives the two scalar bounds and the weighted kernel under (6). |
| [Construction for (6) and (7)](turning-formal.md#1-statement) | [slope, turning, Turning.unique, canonical_rows and canonical_unique](Bornemann/TurningSeries.lean) | Construct the unique normalized coordinate and skew correction sequence for each shape in a characteristic-zero field. Prove the border and the $2j$ weight bound at every positive order. |
| [Exponential in exterior §5](exterior-reduction.md#1-the-exponential) | [weighted_power and exponential_weight](Bornemann/Wedge.lean) | The canonical skew exponential at positive order $n$ lies in the span of nonempty pair words of mass at most $2n$. |
| [Exterior (4)–(5) and §4](exterior-reduction.md#2-three-hypotheses-for-the-bracket) | [letter_match and from_letters](Bornemann/Letters.lean), [Filtered.products and reduce_exp](Bornemann/Reduction.lean) | Derive the filtered reduction assuming the actions, leading span and bracket rule. |
| [Neutral commutators in §4](exterior-modes.md#2-a-finite-boundary-calculation-at-arbitrary-weight) | [stable, shift and heisenberg](Bornemann/Neutral.lean), [car and model](Bornemann/Fock.lean) | Construct the odd modes, including the zero fermion, on the full rational exterior algebra. Derive the central coefficient by summing a finite difference. |
| [Leading action (4)](exterior-modes.md#3-identification-with-the-manuscript) | [up_E, up_one, letter_top and down_up](Bornemann/Modes.lean) | Prove the leading letter formula on all pair words with the correct single border term. |
| [Independence in §4](exterior-modes.md#4-extracting-one-coefficient) | [down_states, pairing, independent and homogeneous](Bornemann/Separating.lean) | Separate all products indexed by odd partitions and prove exact mass. |
| [Leading span in §4](exterior-certificate.md#2-completing-the-leading-span) | [modes_eq, expansion and leads](Bornemann/Completeness.lean) | Use Euler's partition theorem and separation to expand all nonempty pair words at exactly their mass. |
| [Full action in §3](exterior-certificate.md#3-realizing-every-lower-term) | [delta_hits, letter_full and letters](Bornemann/Action.lean) | Realize every lower term as a linear operator on the full exterior algebra. |
| [Sorted reduction in §§4–5](exterior-certificate.md#4-existence-and-uniqueness) | [word_cert and certified](Bornemann/Certificate.lean), [full_independent, solution and Solution.bounds](Bornemann/Unique.lean) | Prove existence and uniqueness in sorted order and the bounds for every rational shape. Only the interpretation in Solution.eval assumes a bracket rule. |
| [Principal derivative (1)](exterior-principal.md#1-the-exact-reading) | [Cert.principal, Solution.principal and Solution.edge](Bornemann/Principal.lean) | Extract the highest derivative and the whole boundary for the sorted solution from repeated lowering at frequency one. |
| [Criterion (2)–(3)](exterior-principal.md#2-a-necessary-and-sufficient-scalar-equation) | [Solution.defect_iff and Solution.boundary_of_low](Bornemann/Lowering.lean), [Solution.boundary_of_top](Bornemann/Reciprocal.lean) | Prove equivalence with a scalar recurrence. Deduce the explicit factorial formula conditionally on either of two sufficient exterior relations. |
| [Extreme terms of (R)](exterior-spectral.md#2-top-coefficients-of-the-two-densities) | [top_equation](Bornemann/Extreme.lean), [primary_amplitude](Bornemann/Amplitude.lean), [density_square and secondary_eq](Bornemann/DensityEdge.lean) | Derive the normalized square root and both density amplitudes from the canonical profiles. |
| [Extreme terms of (7)](exterior-spectral.md#3-top-coefficients-of-the-skew-recursion) | [hom_act](Bornemann/Homogeneous.lean), [hom_base and skew_equation](Bornemann/TopRecursion.lean) | Prove the highest-weight equation, retaining the action on the undisturbed Airy kernel. |
| [Spectral formula (4)](exterior-principal.md#3-a-reciprocal-coordinate-for-the-top-layer) | [raw_kernel](Bornemann/Nodes.lean), [spectral_identities and spectral_kernel](Bornemann/Spectral.lean) | Prove the cleared two-node identity as a formal power series over any characteristic-zero field. |
| [Contractions (6)–(7)](exterior-principal.md#4-checking-the-lowering-relation) | [down_word and two_nodes](Bornemann/Reciprocal.lean), [contract_biv and contract_pow](Bornemann/Contraction.lean) | Identify the lowering action on arbitrary exterior words, contract arbitrary powers of rational bivectors, and check the rational simplification over characteristic-zero fields. |
| [Inverse endpoint in §5](exterior-reduction.md#3-undoing-the-endpoint) | [pull_restore and restore_pull](Bornemann/Endpoint.lean), [restore_bound and restore_principal](Bornemann/Restoration.lean) | Invert the triangular transformation and bound all restored slots under the pulled support condition. |
| [Boundary in contour (2)](exterior-reduction.md#4-equality-on-the-boundary) | [restore_front](Bornemann/Front.lean), [boundary](Bornemann/Letters.lean) | Transport the principal sequence. Its explicit value remains an assumption. |
| [Stability after (8)](contour-stability.md#1-stable-representation) | [determined, stable_representation and stable_weight](Bornemann/Stability.lean) | Construct a unique power-sum polynomial of bounded weight from a compatible family. |
| [Cancellation after (8)](edge-contour.md#4-why-only-odd-power-sums-remain) | [`moments_injective`, `sampled_reduction`, `odd_representation` and `finite_iff`](Bornemann/Cancellation.lean) | For a single polynomial over a characteristic-zero field, prove that opposite-pair cancellation on lists, a finite grid test and dependence on odd powers alone are equivalent. |
| [From scalar dilation to derivative bounds](contour-cancellation.md#2-passing-to-the-recurrence) | [`degree_support`, `inserted_support`, `insertion_sum`, `insertion_operator` and `insertion_bound`](Bornemann/Insertion.lean) | Recover the formal weights, expand the surviving monomials into words and apply the recurrence and Taylor theorems under their explicit hypotheses. |
| [Finite node tests](contour-stability.md#2-two-tests-on-node-values) | [pair_grid_iff, dilation_grid_iff and grid_derivative](Bornemann/PairGrid.lean) | Given compatibility and the empty value, deduce the termwise bounds from tests using at most $2l$ nodes. |
| [Pair interaction below (9)](edge-contour.md#5-integration-by-parts-closes-the-calculation) | [`oddPair_telescopes`, `pair_interaction`, `interaction_balance` and `contour_pairs`](Bornemann/Interaction.lean) | Prove the polynomial cancellation for every positive odd exponent and its rational version away from both diagonals. |
| [Weight descent and evaluation of (9)](contour-descent.md#1-the-input-and-the-conditional-theorem) | [`hits_product`, `step_descent`, `operator_correct` and `derivative_support`](Bornemann/Descent.lean) | Construct the integer operator for every word. Evaluation assumes permutation symmetry, the terminal derivative values and the recursion. The weight proof needs none of these. |
| [Endpoint substitution](contour-descent.md#3-restoring-the-endpoint) | [`principal`, `taylor_support`, `extremal_iff` and `near_top`](Bornemann/Leading.lean) | Prove termwise order, degree, congruence and the equality cases, including the order-zero input. |
| [Highest coefficients (1)–(2)](edge-contour.md#1-statement) | [`extremal_terms`, `near_terms`, `slot_unique` and `leading_factor`](Bornemann/Coefficient.lean) | Count the contributing terms per word and compute their scalar factors. The Pfaffian insertion coefficients are external inputs. |
| [One-variable check](contour-descent.md#4-independent-checks-and-limitations) | [`single_law`, `single_correct` and `forced_coefficients`](Bornemann/Single.lean) | Verify all three hypotheses algebraically for the formal integrated Airy recursion with arbitrary initial values and determine both signed multipliers. |

### Signs

Positions $j$ in Lean start at zero. A selected position has rank $j+1$. For a subset $S$ of size $m$, let $A=\sum_{j\in S}(j+1)$ and $B=\sum_{j\in S}|\{i<j:i\notin S\}|$. The second count is the number of selected–unselected inversions when all selected columns move to the front in order. The formal calculation proves
$$
2A=2B+m(m+1),\qquad
(-1)^A(-1)^B=(-1)^{(m+(m\bmod 2))/2}.
$$
The induction adds the largest selected position. This handles the empty subset, gaps and arbitrarily many columns. The equality counts inversions explicitly. Connecting them to a column permutation of a determinant and proving the Pfaffian contraction in (4) are separate steps.

### Count reconstruction and the earlier error

Write $P(z)=\sum p_k z^k$ and $G(w)=\sum p_k\prod_{j=1}^k(1+(-1)^jw)$. Set $O(t)=\sum_{k\ \mathrm{odd}}p_k t^{\lfloor k/2\rfloor}$. For $w^2=1-z^2$ the signed difference is $2wO(z^2)$. With $2w\ne0$, Lean proves
$$
\frac{G(w)+G(-w)}2+\frac{c}{2w}\bigl(G(-w)-G(w)\bigr)-P(z)
=\bigl(c-(z-1)\bigr)O(z^2).
$$
Hence $c=z-1$ works, whereas $c=z$ adds the whole odd polynomial. For a single exceedance with probability one and $z=0,w=1$, the old formula gives one and the correct answer is zero. At $w=0$, the regular identity uses $O(z^2)$ directly. In particular at $z=-1$ the coincident values $G(0)$ alone cannot distinguish even and odd counts.

The corrected finite formula is [Bornemann III, Lemma 3.1, equations (3.4) and (3.5a)](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=12) with $z=1-\xi$ and $w^2=\bar\xi$. The error was in an earlier version of this project's note. The finite proof does not identify a limiting Fredholm determinant. The [780 exact branch tests](check_ordered.py) use point masses through count 64, both signs and the zero parameter. Those tests are separate from the proofs for arbitrary support.

### Odd power sums

The [cancellation proof](contour-cancellation.md) uses actual lists of nodes. Repeating one node and interpolating in its multiplicity allows arbitrary scalar translations. Vandermonde elimination isolates each coordinate. In particular the proof never assumes that every power-sum assignment comes from a list of one fixed size. [Direct grid checks](check_cancellation.py) include a family that passes every radius except the last. The [stability theorem](contour-stability.md) now constructs that representation and supplies a second finite criterion directly on nodes.

### Pair interaction in the contour recurrence

Let $S$ be any finite index set, $P_a=\sum_{i\in S}x_i^a$ and $k=2r+1$. The Lean statement `contour_pairs` is the algebraic part of [the calculation under (9)](edge-contour.md#5-integration-by-parts-closes-the-calculation). Over a field assume $x_i\ne x_j$ and $x_i\ne -x_j$ whenever $i\ne j$. Then
$$
\sum_{i\ne j}\left(\frac{x_i^k-x_j^k}{x_i-x_j}-\frac{x_i^k+x_j^k}{x_i+x_j}\right)
+(k-1)P_{k-1}
=2\sum_{a=0}^{r-1} P_{2a+1}P_{2(r-1-a)+1}.
$$
Each unordered pair occurs twice. Cross multiplication reduces the difference to twice an odd-power sum by telescoping. Completing each off-diagonal sum to a product of power sums adds exactly $P_{k-1}$ for each of the $r$ exponents. The formal polynomial version works even on coincident and opposite arguments, where the original quotients need not be defined. For $r=0$ the sum on the right is empty. This calculation checks the sign and the absence of an extra dimension term. It does not justify differentiation, boundary conditions or integration by parts on the contour.

## Reproduction

Use Lean and Lake from [the pinned toolchain](lean-toolchain). [Lake](lakefile.toml) requests Mathlib `v4.19.0`. [The manifest](lake-manifest.json) pins its exact revision and all indirect dependencies. In a fresh checkout with the toolchain on `PATH`, run

```sh
sh fetch-mathlib.sh
lake --wfail build
lake env lean -DwarningAsError=true CheckAxioms.lean
```

The [first command](fetch-mathlib.sh) runs the pinned cache helper through Lean’s interpreter to download precompiled dependencies. Lake builds the [partition theorem](https://github.com/leanprover-community/mathlib4/blob/c44e0c8ee63ca166450922a373c7409c5d26b00b/Archive/Wiedijk100Theorems/Partition.lean) from the pinned Mathlib archive using those dependencies. Interpreting the helper avoids a native linker incompatibility on some macOS systems. Keep the committed manifest. The ordinary [check script](check.sh) runs the last two commands alongside the Python checks, including a [finite comparison of 987 words](check_descent.py) using the [Lean driver](CheckDescent.lean). [The axiom audit](CheckAxioms.lean) inspects the transitive dependencies of all safe declarations in the imported Bornemann, RankBound and Witness modules, including private helpers. Unsafe compiler specializations are excluded as starting points. The dependency traversal itself is unfiltered. It allows only `propext`, `Classical.choice` and `Quot.sound`. A placeholder or an added axiom fails this check. The two older proofs still import only Std.

## Remaining proof obligations

The [evaluation of the Airy bracket](exterior-bracket.md) verifies the hypotheses of `Solution.eval` and gives a polynomial extension in shape by hand. Both steps remain outside the checked Lean code.

The [reciprocal change of variable](exterior-principal.md#3-a-reciprocal-coordinate-for-the-top-layer) gives a hand derivation of the hypotheses in `Solution.boundary_of_top`. The [top skew formula](exterior-spectral.md) now follows in Lean from the scalar and skew equations. The remaining steps include extracting the two border rows, assembling the exterior exponential at its highest masses and proving the coefficientwise operator identities.

The all-orders argument for the classical white ensembles remains a candidate hand proof. Formalization has yet to reach the skew inverse, Pfaffian identities, derivation of (9) by integration, polynomiality and (8) for the actual Pfaffian insertions, the analytic identification of the canonical symbols with the actual wave profiles, the analytic bracket rule (5), the shape degree for the skew construction, shared wave estimates, endpoint regularity or uniform remainders. Agreement of [the contour](edge-contour.md) and [exterior](edge-exterior.md) algorithms at finite orders gives no bound at arbitrary order. [Hypotheses I and II and conditional Theorem 3.4](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15) remain outside this Lean result. The normalized PCA and conditional randomization estimates require additional arguments.
