# Noise in PCA

Research notes on random matrices, component selection and parallel analysis. The first question comes from the discussion in [Hong, Sheng and Dobriban’s paper on random sign flips](https://arxiv.org/pdf/2012.02985#page=16). How sensitive is the decision to keep the first component when a few noise entries violate sign symmetry?

[Main proof](theory.md) · [Small sign biases](bias.md) · [Calculator](bounds.py) · [Research directions](RESEARCH.md) · [Dated log and prior work](research/log/)

**At zero thinning**, the two auxiliary branches in [Bornemann III](https://sigma-journal.com/2026/047/sigma26-047.pdf#page=15) have singular derivatives even in the approximation error. A [candidate proof](branch-jets.md) gives the sharp loss $\xi^{1/2-q}$ for derivative $q\ge1$ at every truncation. The ordinary count combination cancels the singularities. The argument uses the classical white ensemble and needs only one integrated wave value per order beyond the finite identities. [Exact checks](check_branch_jets.py) · [Finite-size diagnostic](branch_jet_test.py)

[Lean proofs for the soft-edge count](formalization.md) cover the alternating product, selected-rank signs, corrected finite count reconstruction and the pair interaction. The [stable representation proof](contour-stability.md) constructs one polynomial in power sums from separate symmetric polynomials satisfying a common degree bound and stability under inserting zero. For degree at most $2l$ Lean reduces cancellation and dilation to tests on at most $2l$ nodes, then carries the [odd-power reduction](contour-cancellation.md) to the derivative bound given the empty value. The [formal contour reduction](contour-descent.md) gives the derivative bound $2j$ and classifies the highest terms for arbitrary input words satisfying the stated weight conditions. Its application assumes the contour recurrence. The all-orders estimates remain under review.

The [Lean proofs for the transformed Airy profiles](exterior-profile.md) construct the variation of the base kernel and prove the $2j$ weight bound for corrections satisfying the pulled kernel equation. At each order Lean gives a finite test for solvability. A counterexample shows that the degree and normalization conditions alone are insufficient. The [formal density pullback](exterior-pullback.md) now proves every test from the original mixed identity for every coordinate $x\varphi(hx)$ with $\varphi(0)=1$. The [Lean proof of the mixed identity](wave-formal.md) constructs both symbols from the scalar Laguerre recursion, eliminates the second component and proves every transformed division test for these inputs. The [turning coordinate proof](turning-formal.md) identifies the scalar and density flows with Taylor sums and proves both profile bounds. Lean now constructs the unique formal skew corrections with the required border and weight at most $2j$ at every order $j>0$. A [hand audit of the endpoint](edge-endpoint.md) connects these rows to the real white Wishart count at comparable dimensions. Rebuilding the skew kernel by common translation after a nonlinear change gives the wrong mean count. The proof uses the kernel with both Jacobians. [Exact tests](check_endpoint.py) · [Square-matrix diagnostic](endpoint_test.py)

The [Lean proof of endpoint restoration](exterior-reduction.md) bounds the skew exponential, inverts the endpoint change and determines a line of coefficients from the principal derivatives. The [neutral fermion proof](exterior-modes.md) now constructs the leading operators on the full rational exterior algebra. It verifies the zero mode, commutators and linear independence of the ordered products at all weights. The [sorted certificate theorem](exterior-certificate.md) completes the leading span and full action. For each rational shape it gives a unique formal operator array in this convention with derivative order at most $2n$ at every order $n$. The [Airy bracket audit](exterior-bracket.md) gives a hand proof of the analytic rule through zeros and a polynomial extension in shape. The finite count still needs separate asymptotic estimates. [Mode checks](check_modes.py) · [Certificate checks](check_certificate.py)

A [single lowering operator](exterior-principal.md) now reads off the highest derivative directly from the exterior exponential. Lean verifies the reading at every order and gives an exact criterion for the proposed coefficient $((\tau-3)/5)^n/n!$. The [Lean proof of the top skew formula](exterior-spectral.md) derives the change of spectral coordinate from the actual formal Airy rows. The last step from that formula to the lowering equation on the exponential remains a hand argument. [Exact checks](check_principal.py) detect a nonzero scalar that would invalidate the same vector equation on the full exponential.

The [Schur function comparison](schur-bridge.md) explains why the two algorithms agree. It identifies their common algebra in earlier work and gives a hand proof that the order of the contour reductions cannot affect the answer. [Exact tests](check_schur.py) compare arbitrary insertions as well as the Wishart corrections.

## What survives sign flips and permutations?

**Can a nonlinear test pick up more dependence than an eigenvalue threshold?** A [comparison with maximal correlation](edge-dependence.md) suggests that optimizing over all square-integrable tests preserves the $n^{-5/6}$ sign rate and the $n^{-10/3}$ permutation rate for normalized columns. The proposed optimal test uses the location score of the real Tracy–Widom law. Among pairs of events, a single threshold at a mode already gives the conjectured leading constant. The [rare-event audit](dependence-audit.md) derives a second estimate using one positive kernel. The predicted finite score still has a visible error on a threshold test at 128 rows. [Exact two-column checks](check_edge_dependence.py) · [Finite diagnostics](edge_dependence_test.py)

**How much does column normalization change the leading gaps?** For fresh real Gaussian data the [joint shift audit](joint-shift.md) gives a candidate $O_\epsilon(n^{-2/3+\epsilon})$ total variation bound on any fixed number of upper gaps. Keeping the original eigenbasis and remaining eigenvalues in the comparison reveals a larger effect of order $n^{-1/3}$ up to subpower factors. The comparison concerns fresh draws. The conditional sign experiment below has a discrete law.

**At the high-dimensional spectral edge**, the leading change in the sign-flip reference is a random translation. With independent uniform unit columns and comparable dimensions, its CDF fluctuates on the $n^{-5/6}$ scale. Translating the exact fresh-direction CDF by a [shift computed from squared entries](edge-translation.md) leaves a root mean square supremum error of exact order $n^{-4/3}$. A [second shift](edge-triangle.md) from triples of squared entries removes this term. The two standardized shifts have independent Gaussian limits after rescaling. At moderate dimensions this approximation can overstate the change substantially. For raw white Gaussian data, total energy drives a larger $n^{-1/3}$ fluctuation. [Theorem and experiments](edge-signs.md) · [Uniform density limit](edge-density.md) · [Small intervals](edge-balls.md) · [Total energy](edge-trace.md)

**What is lost by excluding near ties?** The [comparison at a collision](edge-walls.md) predicts an exact quadratic loss in cutoff width for the signed common derivative of a fresh real Wishart law. Moving one extra root matters. A [three-root example](edge-walls.md#5-exact-controls-and-a-hard-endpoint-counterexample) shows how omitting an endpoint loses half the variation. This step concerns the reference density inside the proof.

**Can a gap and a ratio together reveal more?** The [disjoint-pair audit](mixed-gaps.md) gives a candidate sharp $n^{-7/3}$ Lipschitz remainder for the joint vector after exact signed pair and triangle subtraction. The leading term cancels for gaps alone. A finite probe has the opposite sign from its predicted limit at $n=p=128$. The proof and finite-size behavior need further scrutiny.

**What happens to gaps between the leading roots?** A [candidate joint law for spacings](edge-spacings.md) predicts an $n^{-3/2}$ random dilation in edge units under exhaustive sign flips. Dividing each gap by a specific power of the lower root cancels the leading change in Wasserstein distance. The [finite regression check](edge-spacings.md#6-a-finite-regression-identity-and-a-stress-test) shows substantial residual dependence even for square matrices of size 128. [Exact tests](check_spacings.py) · [Experiment](spacing_test.py)

**What remains after that cancellation?** A [proof audit](spacing-audit.md) predicts an $n^{-2}$ effect from triples of columns. It uses a [total variation comparison of fresh Gaussian and normalized roots](spacing-audit.md#2-a-joint-change-of-gaussian-roots) restricted to well-separated top eigenvalues. An [exact example](spacing-audit.md#7-tests-and-failure-of-global-inversion) shows why the change of variables fails globally. [Rational tests](check_spacing_audit.py) · [Finite-size checks](spacing_audit_test.py)

**How well can a shift and scale fit the entire sign-flip reference?** A [candidate hand proof for unit columns](edge-sign-affine.md) gives sharp root mean square orders $n^{-3/2}$ for the best translation and $n^{-5/3}$ when a scale change is also allowed. Both use the exact finite fresh CDF. A [smoothed mean check](sign_affine_test.py) still found the opposite sign from the limiting error at one threshold at $128\times64$. [Formula and assumptions](edge-sign-affine.md#1-statement) · [Calculator](edge_signs.py) · [Exact overlap checks](check_sign_affine.py)

A [follow-up proof audit](edge-sign-audit.md) finds a candidate random term of order $n^{-11/6}$ after calibrating the pair and triangle coefficients and subtracting the centered square. A four-edge star and a four-edge path in the table of squared entries both contribute. The [local slope comparison](edge-moving-score.md) uses a window moving with the largest Wishart root. At $8\times4$ the two smoothed coefficients had signs opposite to their limits. [Exact tests](check_sign_audit.py) · [Exhaustive and numerical comparisons](sign_audit_test.py) · [Derivative checks](moving_score_test.py)

**Can the variance profile predict the sign-flip correction?** The [comparison with the free spectral edge](edge-profile-prior.md) recovers the pair and triangle coefficients, along with two fourth-order components. It also finds a single-column term as large as the triangle. Rotation symmetry rules out that term in the conditional law. The candidate lower bound applies even after centering the profile edge. [Numerical comparisons](profile_edge_test.py) show large finite-size errors.

**A check on the trace calculation.** For $p\le n$ comparable, put $r=\sqrt{p/n}$. A [candidate hand proof](determinant-edge.md) gives $-2r(1+r)/n$ as the leading covariance of the log determinant and largest sample correlation eigenvalue. It also gives a [combination with the quadratic sign-flip score](determinant-edge.md#cancellation-with-the-sign-flip-score) canceling the leading covariance at every threshold. The square case exposes a failure of the formal polynomial summation. [Prior work](determinant-edge.md#6-which-parts-are-already-known) · [Numerical probes](degree_transport.py)

The [proof audit](determinant-audit.md) follows the largest root through the loss of one rank. With $n$ unit columns, reducing the dimension from $n$ to $n-1$ gives a candidate displacement of $2/n$ with error $O_\epsilon(n^{-5/3+\epsilon})$ under the specified coupling. At size four [539 of 4,096 draws](determinant-audit.md#8-finite-tests-and-limits-of-the-audit) went in the opposite direction. A [separate interval argument](determinant-audit.md#an-independent-check-of-the-short-interval-input) scales a subset of the bidiagonal columns to check the signed CDF estimate.

**Normalizing the columns** lowers the largest eigenvalue of white Gaussian sample covariance by $2(1+\sqrt{p/n})^2/\sqrt{np}$ to first order in mean. [The same shift works for the CDF and density](edge-normalization.md) when $p/n$ tends to a positive finite constant. At $64\times32$ the shift reduced the CDF discrepancy at the nominal upper edge from 9.46 to 0.85 percentage points in a paired experiment. The mean formula still overstates the change at this size. [Finite averaging proof](edge-averaging.md) · [Checks](check_normalization.py) · [Experiment](simulate_normalization.py)

The [Tracy–Widom correction for unit columns](edge-parity.md) extends to square matrices and odd dimensions at [every real threshold](edge-global.md). Using the unshifted Tracy–Widom density for the conditional sign effect incurs a root mean square supremum error of order $n^{-7/6}$. A [sharper candidate proof](edge-sign-profile.md) resolves both sign shifts using one density evaluated at a corrected argument. For every fixed $\varepsilon>0$ the proposed error for the conditional difference is $O_\varepsilon(n^{-3/2+\varepsilon})$. This retains the exact fresh CDF as the baseline. [Independent global density proof](edge-contraction.md) · [Algebra checks](check_sign_profile.py) · [Smoothed sign experiment](sign_profile_test.py) A [single Laguerre wave](wave-gap.md) gives a candidate [all-orders expansion](edge-wave.md) for the real white Wishart reference. With comparable dimensions, [deleting one column](edge-minor.md) from the smaller dimension changes the top-root CDF by exact order $n^{-5/3}$ when each matrix uses its own centering and scale. The statement concerns the Gaussian reference before column normalization. The [counting argument](edge-count.md) extends the expansion to each fixed top eigenvalue. A [candidate proof](edge-linear.md) gives Bornemann’s first two correction formulas by changing variables in a Pfaffian. An [exterior algebra argument](edge-exterior.md) and [two-profile normalization](wave-symbol.md) give a candidate proof of the linear form at every order. The [ordinary count formula](edge-count.md) has been corrected after a nonsquare test exposed a missing subtraction. A [second proof using contours](edge-contour.md) gives the three highest derivatives and shows why order $2j$ is sharp for a common count operator. [Exact comparison](check_contour.py) · [Sixth-order experiment](contour_test.py) · [Exact reduction](check_exterior.py) · [Finite experiment](exterior_test.py) · [Symbolic verification](check_linear.py) · [Two determinant calculations](linear_test.py) · [Parity checks](check_wave.py) · [Numerical coefficients](wave_test.py) · [Coupled checks](simulate_minor.py) · [Finite CDF calculation](minor_pfaffian.py)

**Can both Laguerre indices vary continuously?** A [candidate proof by shifting both indices](wave-ladder.md) addresses [Bornemann I, Remark 10.5](https://arxiv.org/pdf/2403.07628#page=58) for the Whittaker wave at arbitrarily large dimension ratios. A compact test fixes the two normalizations by summing backward from comparable dimensions. This concerns the classical wave only. [Exact tests](check_ladder.py) · [Nonintegral indices](ladder_test.py)

An [independent audit of the two wave constants](wave-saddle.md) uses a displaced Cauchy circle and a local Gaussian expansion. Dropping the scalar amplitude would introduce a spurious $h^{3/2}$ term invisible at square shape. The proposed error bound is uniform in the aspect ratio and through the singular Laguerre parameter for thresholds bounded below. [Exact tests](check_saddle.py) · [Contour versus finite recurrence](saddle_test.py)

A [separate proof of the Laguerre wave expansion](wave-branch.md) uses the product of two independent chi variables. Its error bound allows arbitrarily large dimension ratios when the smaller dimension is integral and tends to infinity. This gives a candidate justification of the Hermite coefficient limit in [Bornemann II, Remark B.1](https://arxiv.org/pdf/2503.12644#page=20). [Exact tests](check_branch.py) · [Large-ratio experiments](branch_test.py)

An [audit of the error at large counts](edge-count-tail.md) gives a candidate bound summable against $e^{\delta k^2}$ for some $\delta>0$. It uses the uniform wave estimate. At the last possible count $k=N$, a separate argument rules out any higher power than two uniformly over Laguerre shapes. [Rational tests](check_count_tail.py) · [Wave compression](count_row_test.py) · [Interpolation diagnostic](count_tail_test.py)

The [ordered Pfaffian calculation](edge-ordered.md) keeps the signs of the count coefficients. The [finite series follows from earlier identities](edge-alternating.md). Applying the wave estimates gives a [candidate expansion for all count probabilities at once](edge-entire.md), with factorial error bounds in the count index for the Gaussian and Laguerre orthogonal and symplectic ensembles. The threshold must stay bounded below in edge units. The count estimate uses the wave proof. Its representation by a common differential operator additionally uses the linear form argument. [Signed subset checks](check_ordered.py) · [Complex count tests](ordered_test.py) · [Vector experiment](count_vector_test.py) A [direct proof at the singular parameter](edge-confluent.md) avoids both analytic continuations. A scaled tridiagonal calculation recovers an example where 164 digits in a monomial basis failed. [Exact checks](check_confluent.py) · [Numerical audit](confluent_test.py)

For white Gaussian data with total energy fixed, [row and column energy dispersions](edge-margins.md) together explain a shift of order $n^{-5/6}$ in the [full sign reference](fixed-edge.md). The first shift leaves error of order $n^{-4/3}$. A cubic spectral correction reaches the [best possible order for a translation](fixed-affine.md), $n^{-3/2}$. Allowing a scale correction too gives an upper bound $O(n^{-5/3})$. Errors are root mean squared CDF supremum distances from the conditional law, using the exact finite-dimensional reference. In a paired experiment the affine correction performed substantially worse than the unadjusted reference at $16\times8$. [Projection audit](fixed-audit.md) · [Calculator](edge_signs.py) · [Checks](check_fixed_audit.py) · [Experiment](simulate_fixed_affine.py)

A [reusable spectral table](fixed-calibration.md) estimates the two trace coefficients at every threshold. For white Gaussian queries, conservative shrinkage strictly improves expected integrated squared CDF error over the empirical unconditional reference. At $16\times8$ the unshrunk fit reduced that error by $0.0524$ (SE $0.0015$) in a held-out experiment with 64 tables. [How table size affects the gain](fixed-calibration.md#3-two-budgets-and-the-risk-of-reusing-a-table) · [Estimator](fixed_reference.py) · [Experiment](simulate_fixed_reference.py)

Under independent spherical noise, how close is the conditional distribution of the largest singular value to that obtained with fresh directions of the same lengths? The [comparison theorem](orbits.md) gives sharp worst-case orders in expected Kolmogorov distance, $n^{-1/2}$ for independent entrywise sign flips and $n^{-2}$ for permutations of centered columns. The bounds hold with any number of columns. [Projection proof](orbit-proof.md) · [Leading fluctuations](orbit-cdf.md) · [Enumeration](simulate_pa_orbits.py)

For column-even Gram statistics under centered permutations, removing all harmonics through total degree twelve leaves a sharp worst-case CDF error of order $d^{-4}$ in intrinsic dimension $d$. A degree-eight pair attains the exact variance multiplier for $d\ge128$. A mixed triple contributes at the same order with a smaller constant. The result also covers signed permutations. [Proof audit](permutation-tail.md) · [Exact checks](check_permutation_tail.py) · [Kurtosis and eigenfunction sum rules](permutation-coupling.md)

**For centered unit columns at comparable dimensions**, the sharp worst permutation order over spectral statistics is $n^{-3}$. At the largest eigenvalue it is $n^{-10/3}$. The leading displacement has a centered chi-square limit after rescaling and can be computed from the column fourth moments. Its sign can be misleading in small samples. [Permutation edge proof](edge-permutation.md) · [Three-column rotation](orbit-flow.md) · [Calculator](edge_permutation.py) · [Stress test](simulate_edge_permutation.py)

Even the [best translation](permutation-curvature.md) of the exact fresh-direction edge CDF leaves a root mean square supremum error of order $n^{-11/3}$. Its leading distortion is proportional to the derivative of the Tracy–Widom density. A separate variance calculation gives the same coefficient. At $16\times8$ the leading variance term overstates the estimate more than fivefold. [Signed interval proof](edge-transport.md) · [Checks](check_curvature.py) · [Simulation](simulate_curvature.py)

Keeping the **exact fourth-pair coefficient** gives a sharp worst-case residual of $n^{-5}$ for spectral CDFs in these models. A sixth-degree pair and a triple of fourth moments are both needed at that order. [Proof and trace witnesses](permutation-residual.md) · [Independent reflection proof of the projection](orbit-reflection.md) · [Checks](check_reflection.py)

After removing both of those terms exactly, a [second proof and audit](permutation-audit.md) gives a candidate sharp order $n^{-6}$ over spectral CDFs. The seventh trace witnesses this error. The audit also asks how many common output directions are necessary. Two distinct eighth-degree contributions can share a coefficient to leading order, but the ninth trace disproves exact proportionality. [Rational checks](check_permutation_audit.py)

A [matrix binomial comparison](matrix-binomial.md) gives a candidate sharp $1/n$ error for the conditional coefficient identity that holds exactly for Gaussian columns. After the fourth pair and six further common directions, the proposed optimal worst-case CDF error is $n^{-15/2}$ for centered permutations and $n^{-8}$ for signed permutations. The difference comes from the squared cubic sum in one column. The signed contraction already appears in a hypercubic field theory calculation. [Proof and finite-size comparison](matrix-binomial.md#5-the-sixth-harmonic-and-an-exact-precedent-in-field-theory) · [Exact tests](check_matrix_binomial.py)

At the largest eigenvalue the sixth pair and the triple of fourth moments both have order $n^{-16/3}$. Their combination is a [sixth trace with its fourth-pair contribution removed](edge-sixth.md). This rate requires exact subtraction of the leading pair. A direct simulation on over a million $16\times8$ matrices confirmed that the asymptotic fourth-pair correction predicts the wrong sign for the mean at that size. [Trace projection proof](trace-generator.md) · [Calculator](sixth_score.py) · [Numerical checks](check_sixth.py)

For sign flips, subtracting the contribution of the overlaps of squared columns reduces the worst-case error for the whole CDF to order $1/n$. A [sharp variance calculation](orbit-sharp.md) separates the remaining two-column effect from interactions of three or more quadratic factors. The [uniform proof](orbit-cdf.md) also gives sharp residual orders for both permutation procedures.

The [magnitude calculation](folded.md) quantifies the information left after flipping a Gaussian factor. It leads to a [sign-flip calibration](hub-flips.md) of the adaptive correlation scan that retains its sharp Gaussian power and allows abstention under the null. In 500 noise matrices with a strong row variance profile, the sign-calibrated scan rejected **22** times at nominal 5%. An iid Gaussian calibration of the same scan rejected **500** times.

For [any fixed number of Gaussian factors](folded-factors.md), the sum of fourth powers of pair correlations determines the limiting total variation distance from independent matched marginals. The [first correction sensitive to signs](folded-tv.md) distinguishes three-column models with identical pairwise magnitude laws. The [literature comparison](folded-prior.md) recovers the pair case from the classical bivariate gamma likelihood. The leading formula can fail when the number of factors grows. This comparison allows knowledge of the alternative. [Score and calculation](folded_score.py) · [Checks](check_folded.py)

An [independent proof](folded-audit.md) recovers the signed correction even when the likelihood has infinite second moment. For a single pair with $\rho^2=1/\sqrt n$, the proposed error after the correction inside the Gaussian formula is approximately $8.74/n$ for large $n$. A [comparison for independent experiments](product-risk.md) controls the error using bounded moments, including when observations are discrete and unequal. [Rational tests](check_folded_audit.py) · [Numerical diagnostics](folded_audit_test.py)

For [nearly singular negative equicorrelation](folded-negative.md), a candidate proof identifies when the fourth powers miss a second source of information. With $n=p$ and smallest eigenvalue $(p/2^{p-1})^2$, the proposed limiting TV is about **0.326** even though the pair score has no limiting shift. The fixed-row Poisson limit follows from earlier work. [Overlap calculation](folded_negative.py) · [Experiments](folded_negative_test.py)

## What if the dominant coordinate is unknown?

Can we name the variable carrying most of a Gaussian factor? With arbitrary unknown scales, a single correlated pair can have either orientation. Even so, a list of two can cover the dominant variable reliably above the detection threshold. When at most two other variables load on the factor, at the center of the transition the best worst-case chance of naming the right variable tends to **45.44%**. Allowing two guesses raises it to **50%**. [Identification theorem](hub-id.md) · [Selector](hub_id.py) · [Sharp window for slowly growing supports](hub-window.md)

Suppose a Gaussian factor loads almost entirely on one variable and the noise variances are unknown. When $p$ and $n$ are comparable, searching for that variable increases the required norm of the remaining loadings from order $n^{-1/4}$ to $(\log p/n)^{1/4}$ in the unrestricted case. With only a fixed number of other loadings, the norm need only be of order $\sqrt{\log p/n}$. These norms refer to the factor model before arbitrary diagonal rescaling.

The [detection theorem](hub.md) gives sharp limiting power in the fixed and dense regimes and a first-order boundary for growing sparse supports. [One test](hub-test.md) scans rows of the correlation matrix without knowing the number of loadings. In [simulations](simulate_hub.py) it led the comparisons with three other loadings and lost substantial power to the quadratic scan with 127. [Python implementation](hub.py)

## Can an approximation change which components survive?

With 256 independent Gaussian columns and 256 observations, one column had variance three and all others variance one. In [2,000 trials](dpa.md), full deterministic parallel analysis retained at least one component **7 times**. The 100-quantile approximation in the [public MATLAB implementation](https://github.com/dobriban/DPA/tree/3d78c1be3493f620bafbb3cbc25c239cd351b639/Code) did so **1,983 times** in our Python reproduction. The quantiles missed the exceptional column. Neither uninflated rule targets a particular significance level.

The [compression proof](dpa-compress.md) gives two examples where this approximation selects noise with probability tending to one. Keeping the largest variance and matching moments on intervals near it gives a uniform relative edge error bound. The [full threshold analysis](dpa.md) derives the probability of selection for one isolated variance and the shift at the spectral transition.

With one prespecified exceptional column and a common Gaussian background scale, a [conditional eigenvalue test](dpa-conditional.md) gave 106 rejections in those trials at nominal 5%. When a real factor is concentrated on that coordinate, the [power comparison](dpa-local.md) quantifies the advantage of combining its correlations with all the other columns. The correlation test also permits arbitrary diagonal rescaling. [Code](dpa.py) · [Experiment](simulate_dpa.py)

## Testing spherical noise with one residual vector

**At residual leverage one half**, a [candidate quartic test](gram-score.md) improves the sufficient separation in mean squared eigenvalue deviation to $r^{-3/7}\log r$ for any two stacked orthogonal bases. The argument uses overlap between local eigenvectors and allows arbitrarily many additional low-leverage rows with a weighted penalty. The unrestricted gap remains open.

The [earlier test for dense designs](half-leverage.md) has sufficient separation $r^{-2/5}\log r$. The [matrix certificate](half-certificate.md) checks the weights against all variance profiles. In a rank-24 experiment power was only 20.9% even at a strong variance change. [Implementation](half_leverage.py) · [Finite experiment](half_experiment.py)

The [geometric argument behind the test](direction-audit.md) also gives a candidate proof of the [two-query approximate LDC conjecture after Theorem 1.3](https://arxiv.org/pdf/1402.6952#page=3) in the real-vector model. The proposed bound $\log_2(2n)\ge2\delta\alpha^2d$ is attained by choosing one representative from each antipodal pair of cube vertices. The [earlier Gaussian derivation](directions.md) lost a factor of two. Both the proof and its originality remain under review. [Exact tests](check_direction_audit.py) · [Numerical diagnostics](direction_test.py)

For **any known projection**, the [leverage-weighted test](leverage-test.md) reaches the sharp worst-design order $r^{-1/2}$ when $n-r=O(r^{2/3})$. Here $n$ counts raw observations and $r$ counts residual dimensions. On a family of two-dimensional blocks the weighted test has power tending to one while its unweighted version stays at the nominal level. [Code](leverage_test.py) · [Checks](check_leverage.py)

The [upper bound audit](sparse-audit.md) gives a polynomial dependence on the number of nonzeros per basis row. It uses a second test and a stronger constraint on possible covariance entries. The unrestricted rate at large row counts remains open.

How much does a second independent measurement help after regression? Fix a bound of at least two on the number of nonzeros per row of the known projection basis. With twice as many original rows as residual dimensions $r$, the worst-case detection threshold in mean squared eigenvalue deviation has order $r^{-6/13}$ with [one centered Gaussian observation](sparse-frames.md) and $r^{-1/2}$ with [two](replicates.md). A [weighted Haar forest](haar-forest.md) describes the equality case of a sparsity bound when a dense nuisance direction is removed.

The rate survives [controlled departures from Gaussian fourth moments](fourth-match.md) under a bounded eighth moment, using a conservative cutoff. Gaussian calibration can still be misleading. A symmetric distribution matching the first four Gaussian moments gives **16.30% limiting false positives at nominal 5%** for the [quartic test](pair-sphericity.md) with the identity projection.

The [hard examples](polar-mixture.md) use a graph to make random changes in the diagonal variances partially cancel the evidence for random correlations. They also improve the lower bound for unrestricted designs. The [weighted test](pair_sphericity.py) can lose power in specific designs, as the [block simulations](simulate_pair.py) illustrate. The full unrestricted testing rate remains open.

On [repeated polar graph blocks](polar-power.md) we derive the limiting minimax power over all allowed variance profiles for that design. An [independent likelihood calculation](polar-audit.md) bounds every higher Hermite degree together. A [quartic test](polar_power.py) matches the resulting power bound and uses one empirical scale across the blocks.

A [closer look at the jump in power](polar-boundary.md) suggests a plateau just above the largest possible contribution from correlations. Power then rises on a scale of $r^{-1/2}$ in mean squared eigenvalue deviation. The earlier test can miss that rise. The proposed [test for the transition](polar_boundary.py) uses the target separation. This is a candidate hand proof for the repeated graph design. [Exact checks](check_polar_boundary.py) and [small examples](polar_boundary_test.py) also show why estimating the scale matters.

## How many independent measurements do we need?

Suppose repeated measurements share an arbitrary mean vector and a noise variance profile. Under bounded fourth moments, [four replicates suffice and three can fail](small-samples.md) even for deciding whether the noise variances are equal. The proof gives matching rates when the mean has bounded energy. With three **Gaussian** replicates, two independent contrasts suffice.

After a known projection, the [sphericity test](replicates.md) has a detection threshold depending on the original row count, residual rank and replicate count. With unequal Gaussian column scales, conditioning on the contrast lengths gave **4.95%** false positives at nominal 5% in 2,000 trials. Assuming equal scales gave **13.15%**. The conditional test requires uniform directions under the null. [Code](replicates.py) · [Experiments](simulate_replicates.py)

With just [one centered Gaussian residual vector](one-gaussian.md), departures from sphericity can be detected consistently even where their magnitude cannot be estimated consistently. An explicit three-row construction gives identical observation laws with different expected noise targets.

## Calibration under asymmetric noise

For two independent raw columns with centered entries, the worst excess rejection probability of exhaustive sign flips is of order $1/\sqrt n$ under the stated moment bounds. [Three asymmetric rows](smoothing.md) suffice. Adding a small independent Gaussian to each inner product before ranking absolute values reduces the absolute error to $O(1/n)$. The proof gives a sharp threshold for the noise scale.

There is a [cost to detecting highly localized factors](screening.md). With arbitrary variance profiles under fourth-moment constraints, no test with absolute calibration error $O(1/n)$ at every null can attain all the fixed-strength power benchmarks. An extra check for large entries and products recovers the power guarantee with an arbitrarily slowly diverging multiple of $1/n$ in size error. [Two-column code](smooth.py)

The [quantitative tradeoff](tradeoff.md) gives matching rates. Allowing order $n^{-2/3}$ in absolute size error gives optimal worst-case power loss of order $n^{-1/3}$. If each column's variance is constant across rows, even when unknown, a different rule achieves $O(1/n)$ in size error and $O(1/\sqrt n)$ in power loss. This assumption matters. Misapplying the constant-variance test to alternating variances gave 8.09% false positives at nominal 5% in [16,000 simulations](simulate_tradeoff.py).

The [variance estimation proof](shifted.md) gives matching minimax rates for recovering the noise-only variance of the inner product per row from two raw columns with unknown mean vectors. A [sorted estimator](tradeoff.py) attains them without knowing the total signal energy. The lower bound constructs two mixtures with identical data distributions before the energy restriction, even with identical mean vectors in the two columns.

## Detecting a shared factor

When both the strength and number of active columns are unknown, how much power must one give up? The [adaptation proof](adaptation.md) gives an optimal finite mixture for the limiting power curves. With three columns and 5% size the [numerical search](adapt_three.py) estimates the largest loss at **2.80 percentage points** for a two-target mixture, **5.13** for the leading eigenvalue of the standardized off-diagonals and **6.99** for their sum of squares. These are numerical estimates. The finite-support theorem holds for any fixed number of columns above two.

Allowing the weakest loading to vanish as rank grows changes the question. A [two-column counterexample](imbalance.md) shows how a nearly absent loading can push rejection below the nominal level. The [design theorem](design.md) characterizes exactly when a two-column test can attain every fixed-target power benchmark uniformly. With $n$ rows and residual rank $r$, **every design works if $n=o(r^2)$**. At any positive multiple of $r^2$, some designs force a loss. [Random projections and explicit examples](frames.md) show how the covariance geometry controls this difference. A [related regression interval result](https://doi.org/10.5281/zenodo.25630135) has the same critical dimension. [Test implementation](design.py)

**Finite-sample caution.** With centered exponential noise and the identity projection at rank 64, the general projection test gave 9.285% false positives at nominal 5% in [20,000 simulations](simulate_design.py). In [fresh trials](screening.md) the two-column rule with smoothing and a large-entry check brought 9.16% down to 5.61% at rank 64 and 6.77% down to 5.11% at rank 1,024. The new rule assumes independent raw rows. Both guarantees are asymptotic.

How strong must a factor be after fitting nuisance effects? For a fixed number of columns and unknown, possibly unequal noise variances, the [power theorem](power.md) derives the best limiting worst-case detection probability. With at least two active columns, the critical loading scale is the **fourth root of residual rank** for a unit-length factor direction. A single active column can be indistinguishable from a change of noise variance.

The [test](factor.py) averages likelihood ratios over subsets of columns and loading signs. It uses a [capped noise estimate](cap.md) to keep a concentrated factor from distorting calibration. In one two-column Gaussian example at nominal 5%, the usual variance fit gives **3.83%** limiting power and the capped fit gives **17.01%**. Ordinary exhaustive flips have 5% power even if this one-row signal becomes arbitrarily large.

With three or more columns the optimal rule depends on the target strength and number of active columns. The proof gives a strict loss for the leading eigenvalue of the standardized, zero-diagonal matrix and rules out attaining two distinct power envelopes with a single test. These are fixed-dimensional results under the [specified noise and signal model](power.md). [Reproduction script](simulate_factor.py)

## Noise after regression

For a fixed number of columns the [calibration proof](multi.md) gives a design criterion for ordinary entrywise flips of residuals. Assume independent centered errors, a uniform fourth-moment bound and variances in a fixed positive interval. When the ratio of largest to smallest allowed variance is at most **5.828…**, the first-component test is asymptotically calibrated exactly when the sum of squared off-diagonal entries of the residual projection is negligible compared with its rank. Otherwise along subsequences with a nonvanishing fraction the test overselects. The [sharp threshold](profile.md) is $3+2\sqrt2$. Above it, opposing variance patterns can reverse the error or cancel it exactly.

Two [adjusted references](multi.py) keep the observed column lengths and match each pair's cross-product variance. They restore asymptotic calibration for arbitrary known projections under the model. In a [four-column simulation](simulate_multi.py) with Gaussian noise and means removed within pairs, ordinary flips rejected 779 times in 3,000 trials at nominal 5%. Adjusted signs rejected 137 times and the Gaussian reference 156 times.

How accurately can two residual columns determine the variance of their inner product? For a known rank-$r$ orthogonal projection in $n$ rows, the [minimax note](overlap.md) derives matching upper and lower bounds. The worst-case root mean squared error for the variance **divided by residual rank** is of order $\min(\sqrt n/r,r^{-1/3})$. The estimator works even when the entrywise square of the projection is singular. The proof assumes independent centered errors, variances between 0.5 and 1.5, bounded fourth moments and access only to residuals.

The [two-column application](residual-test.md) explains why subtracting means within pairs can make a nominal 5% exhaustive sign-flip test reject about **16.58%** of the time on independent Gaussian noise. A variance-adjusted scalar comparison restores asymptotic calibration under the stated assumptions. [NumPy implementation](overlap.py) · [Simulation](simulate_overlap.py)

## Center once or twice?

[Centering and null calibration](centering.md) studies a fixed number of columns as the sample grows. With independent mean-zero entries, bounded fourth moments and positive pairwise variance overlap, centering once before sign flips gives asymptotically uniform exhaustive p-values. Centering **each flipped reference again** can inflate the false-positive rate even with independent Gaussian columns.

At a variance ratio of ten between two Gaussian columns, a nominal 5% exhaustive test rejects about **17.54%** of the time in the limit under that extra step. Restoring the original column lengths after the second centering repairs calibration under the stated assumptions. The published sign-flip algorithm applies singular values directly to its input and flips. The extra centering step is a separate variant.

## Overlapping cycles

[Parallel paths](theta.md) gives sharp exhaustive and finite-draw bounds for independent conditional sign biases on paths that share two terminals. It covers every connected two-row support with cycles. At a full 2 × 8 grid, allowing each sign probability to range from 30% to 70% gives a worst-case exhaustive 5% rejection probability of **6.68%** over magnitudes. This conditional model differs from the centered noise model above.

## The locations matter

Suppose the magnitudes are fixed. Outside a designated set the signs are independent fair coins, independent of the affected signs. Put a vertex at each row and column, then draw an edge for each affected cell.

* An entire row of affected cells leaves the usual false-positive guarantee intact. Its graph has no cycles.
* Four affected cells at the corners of a rectangle can double the bound. Their signs can look fair even when any three are examined together.
* If the four signs are independent given the magnitudes and each has probability between 40% and 60% of being positive, the multiplier falls to at most $1+0.2^4=1.0016$.

More generally, let $d$ count independent cycles of the affected graph. At nominal exhaustive level $\alpha$, the probability of selecting any component under pure noise is at most $\min(1,2^d\alpha)$. [Theorem 1](theory.md) gives the **exact discrete bound**, the corresponding formula for finitely many random flips, and constructions attaining both on any connected support. If affected signs can depend on clean signs, even a single affected cell on a cycle can matter. The theorem gives a separate count for this setting.

## A reproducible 3 × 4 example

Use eleven entries of magnitude 4 and a bottom-right entry of magnitude 1. On the eleven fours take the sign of each entry to be a random row sign times a random column sign. Use independent fair coins for the row signs, column signs and remaining entry. Every triple of entries is independent. The leading singular value nevertheless lands in one of the two highest sign classes every time.

| Test under this noise law | Probability of keeping a component |
| --- | ---: |
| Exhaustive sign-flip p-value at most 5% | 100% |
| Observed norm strictly exceeds all 19 random reference norms | 64.42% |

These are exact calculations, with the second displayed to two decimal places. They describe a worst-case example outside the independent symmetric null. The difference comes from the finite reference sample. See the [integer certificate](Witness.lean) and [full derivation](theory.md#32-a-small-witness-with-no-zero-entries).

At the exhaustive 5% cutoff, **eleven is the smallest possible affected-site count** for certain rejection under the independent-groups assumption. Under mutually independent mean-zero entries with prescribed variances the same bound is a supremum, approached using increasingly rare large observations. This distinction matters for physical noise models with tail constraints.

## Calculate a sensitivity bound

Python 3.11 with the standard library suffices. For example, take a fully observed matrix and an affected rectangle.

```python
from fractions import Fraction
from bounds import dimensions, exact_bound, mc_bound

support = {(i, j) for i in range(3) for j in range(4)}
affected = {(0, 0), (0, 1), (1, 0), (1, 1)}
r, d = dimensions(support, affected)
print(exact_bound(r, d, Fraction(1, 20)))  # 3/32
print(round(float(mc_bound(r, d, 19, 0)), 4))  # 0.0851
```

Use `adaptive=True` in `dimensions` for the second model. The same functions applied to the observed exhaustive tail or exceedance count give conservative adjusted p-values. `mc_bound` uses power sums to avoid enumerating sign classes. `fixed_tail`, `disconnected_bound` and `cactus_bound` implement the smaller exact problems described in the notes. They use enumeration and are intended for modest inputs. Supply exact rational cutoffs with `Fraction`.

## Reproduce the checks

```sh
python3 -B bounds.py
sh fetch-mathlib.sh
sh check.sh
```

Use Lean 4.19.0 and Lake from `lean-toolchain`. The cache command downloads the required Mathlib dependencies on first setup. The [build instructions](formalization.md#reproduction) describe the pinned versions and axiom checks. The Python checks in the table use only the standard library. Optional NumPy simulations run with `python3 -B simulate_centering.py`, `python3 -B simulate_overlap.py`, `python3 -B simulate_multi.py` and `python3 -B simulate_factor.py`.

| File | What it checks |
| --- | --- |
| [verify.py](verify.py) | All 19,683 support and affected-site pairs on a 3 × 3 grid, all 4,096 signings of the example, and 1,260 direct binomial comparisons. |
| [spectral.py](spectral.py) | The integer construction in Lemma 2 on 205 connected supports spanning all six vertices of a 3 × 3 grid, using one tree and chord order per support. |
| [extensions.py](extensions.py) | Two disjoint squares, independent cycle bias, and a case with overlapping cycles. |
| [check_theta.py](check_theta.py) | Rational checks of the [parallel-path calculator](theta.py), ordering of 32 classes and spectral separation on one weighted grid. |
| [calibration.py](calibration.py) | Angular integration for the Gaussian centering example and a numerical check of the finite-draw limit. |
| [check_overlap.py](check_overlap.py) | Exact frame and mixture identities, asymmetric residual moments, and numerical integration for the paired example. |
| [check_profile.py](check_profile.py) | Exact cut and variance inequalities on 98,288 pairs of profiles, plus a reversal and an exact cancellation. |
| [check_factor.py](check_factor.py) | Signed subset moments, shift averaging, boundary comparison and derivative identities on 21 choices of column count and subset size. |
| [check_adaptation.py](check_adaptation.py) | Exact sign-frame algebra, numerical integration of a posterior likelihood, and the two-column uniform loss bound. |
| [check_design.py](check_design.py) | 494 rational pair-frame witnesses, Gaussian trace identities by exact quadrature and the median constant by integration. |
| [check_lattice.py](check_lattice.py) | Exact sign-flip tail counts for three asymmetric rows, with independent enumeration for sizes 5 through 10. |
| [check_screen.py](check_screen.py) | Rational checks of the spike-mixture derivative identity underlying the power lower bound. |
| [check_shifted.py](check_shifted.py) | Exact three-point mixture matching and the resulting separation of noise targets for 48 parameter choices. |
| [check_replicates.py](check_replicates.py) | Gaussian block determinant moments and 288 exact probability comparisons with one, two or three observations. |
| [check_pair.py](check_pair.py) | Polar graph parameters at three field sizes and both Gaussian likelihood contractions for a four-cycle. |
| [check_polar.py](check_polar.py) | Exact determinant and Hermite coefficients through order twelve with and without conditioning, plus 100 rational checks of the power calculation. |
| [check_sparse.py](check_sparse.py) | Sign assignments for 2,025 small ternary systems, 24 alternating pair systems and 45 weighted forests. |
| [check_leverage.py](check_leverage.py) | Exact partial inversion and low-rank diagonal tail checks on 2,952 profiles across 57 rational projections. |
| [check_folded.py](check_folded.py) | Exact signed Gaussian determinant expansions through order seven for 13 likelihood moments. |
| [check_fourth.py](check_fourth.py) | Skew moment contractions, 125 joint mixture probabilities and the kurtosis example. |
| [check_dpa.py](check_dpa.py) | 2,511 exact checks of the kernel approximation, plus Gaussian conditioning and mixture identities. |
| [check_hub.py](check_hub.py) | 240 signed determinant identities and 4,050 overlaps of candidate stars. |
| [check_calibration.py](check_calibration.py) | Exact cubic projection constants by polynomial interpolation and covariance variance by enumeration. |
| [check_edge_triangle.py](check_edge_triangle.py) | Exact three-cosine integration checks for the triangle variance and the competing fourth and mixed harmonics. |
| [check_determinant.py](check_determinant.py) | 119 gamma crossing integrals, 665 exact two-column tilts, 102 signed Rayleigh deficit tests and a score cancellation. |
| [check_determinant_audit.py](check_determinant_audit.py) | 112 gamma velocity moments, 1,015 entries of a Haar mean, 558 signed block tests, 3,279 path variance tests and 186 raw trace checks. [Rank loss and radius experiment](determinant_boundary.py) uses NumPy and SciPy. |
| [check_profile_edge.py](check_profile_edge.py) | Fifteen exact critical-point and gradient expansions, 100 sphere moment checks and 512 sign matrices. |
| [check_edge_dependence.py](check_edge_dependence.py) | 588 two-column cross moments from signed cycles and Gaussian pairings, plus the first missed kernel moment. |
| [check_dependence_audit.py](check_dependence_audit.py) | 960 translated interval tests across cusps, 30 exact Gaussian divergence checks, kernel moments and bandwidth powers. |
| [check_edge_permutation.py](check_edge_permutation.py) | 108 one-column projections, 48 mixed velocity pairings and 17,280 relative randomizations for the exact fourth trace check. |
| [check_permutation_audit.py](check_permutation_audit.py) | Reflection bounds, harmonic contractions, cyclic words and 64 direct integrations using complex null vectors. |
| [check_matrix_binomial.py](check_matrix_binomial.py) | Fifteen partitions, the ninth trace, 131 rational evaluations of two tensor identities and a direct matrix calculation. |
| [check_gram_score.py](check_gram_score.py) | Symmetric contractions, Gaussian integration, clipped reflection and a counterexample without alignment. |
| [check_direction_audit.py](check_direction_audit.py) | Rational channel divergence bounds, nested lists, antipodal matchings, reflection weights and Wick variance. |
| [check_directions.py](check_directions.py) | Check the cube equality, signed span reduction, projection reflection and mixed fourth Wick term. |
| [check_ladder.py](check_ladder.py) | Verify the physical shifts on polynomials, cancellation in the compact test through cubic order and the differentiated Airy moments. |
| [check_wave_solution.py](check_wave_solution.py) | Test the exact residual formulas on 665 monomials, then check the normalized profiles through order eight at seven shapes with two scaling controls. |
| [check_pulled.py](check_pulled.py) | Solve the turning-point equation and test the transformed profiles, divisibility, border and weights through order seven at nine rational shapes. |
| [Neutral.lean](Bornemann/Neutral.lean) and [Fock.lean](Bornemann/Fock.lean) | Construct the odd modes and prove the shift and central commutators on the full exterior algebra. |
| [Modes.lean](Bornemann/Modes.lean) and [Separating.lean](Bornemann/Separating.lean) | Identify the leading action and prove independence of products indexed by odd partitions. |
| [Principal.lean](Bornemann/Principal.lean) and [Lowering.lean](Bornemann/Lowering.lean) | Principal derivative and scalar criterion for the boundary coefficients. |
| [Spectral.lean](Bornemann/Spectral.lean) and [check_spectral.py](check_spectral.py) | All-order formal two-node identity for the highest total degree, with a separate comparison against the contour computation. |
| [Reciprocal.lean](Bornemann/Reciprocal.lean), [Contraction.lean](Bornemann/Contraction.lean) and [check_principal.py](check_principal.py) | Finite exterior identities at arbitrary size, conditional boundary formula and rational controls. |
| [Unique.lean](Bornemann/Unique.lean) and [check_certificate.py](check_certificate.py) | General sorted exterior reduction over the rationals and finite tests of descending subtraction. |
| [check_branch_jets.py](check_branch_jets.py) | Signed and ordinary count derivatives, exceptional shape, raw Pfaffian and operator checks. [Finite-size comparison](branch_jet_test.py) uses SciPy, NumPy and mpmath. |
| [check_bracket.py](check_bracket.py) | Exact sign forms, cut derivatives, insertions and shape interpolation. The separate [Airy diagnostic](bracket_test.py) needs NumPy and SciPy. |
| [check_modes.py](check_modes.py) | Compare the rational modes to the field algorithm and its weighted transpose, with two failure tests. |
| [Profile.lean](Bornemann/Profile.lean) | Existence, uniqueness and extreme coefficients in the transformed scalar recurrence. |
| [Base.lean](Bornemann/Base.lean) | Construct the base variation and identify its highest-weight coefficients. |
| [check_transport.py](check_transport.py) | Compare density flow with Taylor substitution and independent division through order six, including three controls. |
| [Mixed.lean](Bornemann/Mixed.lean) | Prove all transformed division tests from the original mixed identity, with separate bounds for the weight and normalization for the border. |
| [Compatibility.lean](Bornemann/Compatibility.lean) | Exact divisibility criterion and conditional skew kernel theorem, including its border. |
| [Bornemann/Ordered.lean](Bornemann/Ordered.lean) | Alternating product, signed-subset expansion and inversion sign for every finite subset. |
| [Bornemann/Count.lean](Bornemann/Count.lean) | Exact reconstruction of the ordinary count polynomial and the error for any numerator. |
| [Bornemann/Interaction.lean](Bornemann/Interaction.lean) | Pair interaction and diagonal cancellation for every positive odd exponent in the contour calculation. |
| [Stability.lean](Bornemann/Stability.lean) | Construct a single polynomial in power sums at every size and bound its weight. |
| [PairGrid.lean](Bornemann/PairGrid.lean) | Transfer two finite tests on nodes to the conditional contour derivative bound. |
| [check_stability.py](check_stability.py) | Check the ranks of the grids in the monomial symmetric basis through degree six. |
| [CheckAxioms.lean](CheckAxioms.lean) | Transitive axiom audit of all imported project proof modules. |
| [RankBound.lean](RankBound.lean) | Prefix and weighted-sum inequalities underlying the two tail bounds. |
| [Witness.lean](Witness.lean) | Signs of integer minors at both cutoffs for the 64 switched representatives of the example. |

With NumPy and SciPy run `python3 -B adapt_three.py` for the adaptation search and its independent simulation, or `python3 -B simulate_design.py` for the projection checks, random frames and unbalanced factor experiment.

For the [Gaussian jitter check](check_jitter.py) and [independent calibration study](simulate_smooth.py), run the corresponding Python scripts with NumPy and SciPy.

The [tradeoff experiment](simulate_tradeoff.py) needs NumPy. Its numerical estimator checks can be run separately with `python3 -B -c "from check_shifted import fit_check; fit_check()"`.

The replicate checks and experiments use NumPy. The fourth-moment, deterministic parallel analysis and unknown-coordinate numerical checks also use SciPy.

```sh
python3 -B -c "from check_replicates import numerical; numerical()"
python3 -B one_gaussian.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B simulate_replicates.py
python3 -B -c "from check_pair import numerical; numerical()"
python3 -B -c "from check_polar import numerical; numerical()"
python3 -B -c "from check_leverage import numerical; numerical()"
python3 -B -c "from check_fourth import numerical; numerical()"
python3 -B -c "from check_dpa import numerical; numerical()"
python3 -B -c "from check_hub import numerical; numerical()"
python3 -B -c "from check_hub_id import numerical; numerical()"
python3 -B -c "from check_orbits import numerical; numerical()"
python3 -B -c "from check_folded import numerical; numerical()"
python3 -B -c "from check_orbit_sharp import numerical; numerical()"
python3 -B -c "from check_edge_signs import numerical; numerical()"
python3 -B -c "from check_edge_density import numerical; numerical()"
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B simulate_edge_density.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B edge_dependence_test.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B dependence_audit_test.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B simulate_edge_signs.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B simulate_pa_orbits.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B simulate_hub_flips.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B simulate_hub_id.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B simulate_hub.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B simulate_dpa.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B simulate_pair.py
```

**Research status.** Developed with OpenAI Codex. The results are drafts. Lean verification covers selected general algebraic identities, formal series and discrete results. The analytic arguments are hand proofs under review. The literature search is provisional and the work has not received independent peer review. Topics include first-component decisions, shared factors and noise covariance. The deterministic parallel analysis results concern the first decision under the stated models. Arbitrary centering and later deflation steps need separate analysis.
