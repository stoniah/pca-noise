import Lean
import Bornemann
import RankBound
import Witness

/-! Inspect the transitive dependencies of every safe declaration in the proof
modules, including private helpers. Run on the Lake build on every check. -/

open Lean

run_cmd do
  let env ← getEnv
  let allowed : Array Name := #[`propext, `Classical.choice, `Quot.sound]
  for mod in env.header.moduleNames, data in env.header.moduleData do
    if mod == `RankBound || mod == `Witness || (`Bornemann).isPrefixOf mod then
      -- The native compiler also emits unsafe specializations as axiomInfo.
      -- Start at every safe declaration. Do not filter the dependency graph.
      let roots := (data.constants.filter fun c => !c.isUnsafe).map (·.name)
      let (_, audit) := ((roots.forM CollectAxioms.collect).run env).run {}
      for dep in audit.axioms do
        unless allowed.contains dep do
          throwError "Unexpected axiom {dep} in {mod}"
      logInfo m!"{mod} ({roots.size} safe declarations) uses {audit.axioms}"

#print axioms Bornemann.weight_parity
#print axioms Bornemann.weight_subsets
#print axioms Bornemann.rank_balance
#print axioms Bornemann.selection_sign
#print axioms Bornemann.reconstruct_regular
#print axioms Bornemann.numerator_error
#print axioms Bornemann.reconstruct
#print axioms RankBound.sharp
#print axioms RankBound.exact_count
#print axioms Witness.all_signs
#print axioms Bornemann.pair_interaction
#print axioms Bornemann.interaction_balance
#print axioms Bornemann.contour_pairs
#print axioms Bornemann.Descent.step_descent
#print axioms Bornemann.Descent.operator_correct
#print axioms Bornemann.Descent.derivative_support
#print axioms Bornemann.Descent.endpoint_deficit
#print axioms Bornemann.Descent.principal
#print axioms Bornemann.Descent.taylor_support
#print axioms Bornemann.Descent.extremal_iff
#print axioms Bornemann.Descent.near_top
#print axioms Bornemann.Descent.extremal_terms
#print axioms Bornemann.Descent.near_terms
#print axioms Bornemann.Descent.slot_unique
#print axioms Bornemann.Descent.leading_factor
#print axioms Bornemann.Descent.single_law
#print axioms Bornemann.Descent.single_correct
#print axioms Bornemann.Descent.hits_product
#print axioms Bornemann.Descent.forced_coefficients
#print axioms Bornemann.Cancellation.moments_apply
#print axioms Bornemann.Cancellation.moments_injective
#print axioms Bornemann.Cancellation.tests_eq
#print axioms Bornemann.Cancellation.arbitrary_even
#print axioms Bornemann.Cancellation.sampled_reduction
#print axioms Bornemann.Cancellation.odd_cancels
#print axioms Bornemann.Cancellation.cancellation_iff
#print axioms Bornemann.Cancellation.odd_representation
#print axioms Bornemann.Cancellation.finite_suffices
#print axioms Bornemann.Cancellation.finite_iff
#print axioms Bornemann.Cancellation.degree_support
#print axioms Bornemann.Cancellation.word_eval
#print axioms Bornemann.Cancellation.word_nil
#print axioms Bornemann.Cancellation.word_weight
#print axioms Bornemann.Cancellation.inserted_support
#print axioms Bornemann.Cancellation.insertion_bound
#print axioms Bornemann.Cancellation.insertion_sum
#print axioms Bornemann.Cancellation.insertion_operator
#print axioms Bornemann.Cancellation.eval_realize
#print axioms Bornemann.Cancellation.finite_realization
#print axioms Bornemann.Cancellation.cut_realize
#print axioms Bornemann.Cancellation.realize_cut_degree
#print axioms Bornemann.Cancellation.hyperplanes
#print axioms Bornemann.Cancellation.determined
#print axioms Bornemann.Cancellation.stable_representation
#print axioms Bornemann.Cancellation.stable_weight
#print axioms Bornemann.Cancellation.compatible_defect
#print axioms Bornemann.Cancellation.pair_grid_iff
#print axioms Bornemann.Cancellation.dilation_grid_iff
#print axioms Bornemann.Cancellation.grid_insertion
#print axioms Bornemann.Cancellation.grid_derivative
#print axioms Bornemann.Profile.Airy.bound
#print axioms Bornemann.Profile.Airy.top
#print axioms Bornemann.Profile.Airy.dress_bound
#print axioms Bornemann.Profile.Airy.dress_top
#print axioms Bornemann.Profile.profile_exists_unique
#print axioms Bornemann.Profile.quotient_iff
#print axioms Bornemann.Profile.Weight.lower
#print axioms Bornemann.Profile.Weight.act_bound
#print axioms Bornemann.Profile.pow_shift
#print axioms Bornemann.Profile.variation_base
#print axioms Bornemann.Profile.base_exists_unique
#print axioms Bornemann.Profile.Base.bound
#print axioms Bornemann.Profile.Base.border
#print axioms Bornemann.Profile.Base.leading_zero
#print axioms Bornemann.Profile.Base.leading
#print axioms Bornemann.Profile.Pulled.unique
#print axioms Bornemann.Profile.Pulled.skew
#print axioms Bornemann.Profile.Pulled.border
#print axioms Bornemann.Profile.kernel_weight
#print axioms Bornemann.Profile.obstruction
#print axioms Bornemann.Profile.residual_bound
#print axioms Bornemann.Profile.forced
#print axioms Bornemann.Profile.finite_iff
#print axioms Bornemann.Profile.all_iff
#print axioms Bornemann.Profile.checked_kernel
#print axioms Bornemann.Profile.move_bracket
#print axioms Bornemann.Profile.density_bracket
#print axioms Bornemann.Profile.Base.cocycle
#print axioms Bornemann.Profile.Base.augmented_bracket
#print axioms Bornemann.Profile.Flow.intertwine
#print axioms Bornemann.Profile.Coordinate.speed_eq
#print axioms Bornemann.Profile.Coordinate.velocity_law
#print axioms Bornemann.Profile.Lie.pull_translation
#print axioms Bornemann.Profile.Flow.Respects.pull_pair
#print axioms Bornemann.Profile.scalar_derivative
#print axioms Bornemann.Profile.pulled_source
#print axioms Bornemann.Profile.pullback_equation
#print axioms Bornemann.Profile.pullback_tests
#print axioms Bornemann.Profile.pullback_kernel
#print axioms Bornemann.Profile.diagonal_formula
#print axioms Bornemann.Profile.raw_iff
#print axioms Bornemann.Profile.mixed_compatible
#print axioms Bornemann.Profile.mixed_to_kernel
#print axioms Bornemann.Profile.Wave.cancel_speed
#print axioms Bornemann.Profile.Wave.constant_pairing
#print axioms Bornemann.Profile.Wave.pairing_diagonal
#print axioms Bornemann.Profile.Wave.mixed_iff
#print axioms Bornemann.Profile.Wave.defect_eq
#print axioms Bornemann.Profile.Wave.multiplier_residual
#print axioms Bornemann.Profile.Wave.square_residual
#print axioms Bornemann.Profile.Wave.scalar_square
#print axioms Bornemann.Profile.Wave.transfer_iff
#print axioms Bornemann.Profile.Wave.laguerre_even
#print axioms Bornemann.Profile.Wave.system_iff
#print axioms Bornemann.Profile.Wave.primary_solves
#print axioms Bornemann.Profile.Wave.scalar_unique
#print axioms Bornemann.Profile.Wave.wave_system
#print axioms Bornemann.Profile.Wave.wave_multiplier
#print axioms Bornemann.Profile.Wave.identify
#print axioms Bornemann.Profile.Wave.parity_identify
#print axioms Bornemann.Profile.Wave.wave_mixed
#print axioms Bornemann.Profile.Wave.normalized_pairing
#print axioms Bornemann.Profile.Wave.primary_bound
#print axioms Bornemann.Profile.Wave.primary_top
#print axioms Bornemann.Profile.Wave.secondary_high
#print axioms Bornemann.Profile.Wave.secondary_bound
#print axioms Bornemann.Profile.Wave.wave_compatible
#print axioms Bornemann.Profile.Wave.wave_kernel
#print axioms Bornemann.Profile.Wave.pairing_coeff
#print axioms Bornemann.Profile.Taylor.value_time
#print axioms Bornemann.Profile.Taylor.value_taylor
#print axioms Bornemann.Profile.Taylor.scalar_taylor
#print axioms Bornemann.Profile.Taylor.density_taylor
#print axioms Bornemann.Profile.Taylor.chain_rule
#print axioms Bornemann.Profile.Taylor.sub_M
#print axioms Bornemann.Profile.Taylor.raw
#print axioms Bornemann.Profile.Taylor.Turning.reduced
#print axioms Bornemann.Profile.Taylor.Turning.solve
#print axioms Bornemann.Profile.Taylor.Turning.profile
#print axioms Bornemann.Profile.Taylor.Turning.primary_bound
#print axioms Bornemann.Profile.Taylor.Turning.secondary_bound
#print axioms Bornemann.Profile.Taylor.Turning.density_bound
#print axioms Bornemann.Profile.Taylor.Turning.kernel
#print axioms Bornemann.Profile.Taylor.slope
#print axioms Bornemann.Profile.Taylor.turning
#print axioms Bornemann.Profile.Taylor.Turning.unique
#print axioms Bornemann.Profile.Taylor.canonical_kernel
#print axioms Bornemann.Profile.Taylor.canonical_rows
#print axioms Bornemann.Profile.Taylor.canonical_unique
#print axioms Bornemann.Exterior.biv_stable
#print axioms Bornemann.Exterior.power_short
#print axioms Bornemann.Exterior.weighted_power
#print axioms Bornemann.Exterior.exponential_zero
#print axioms Bornemann.Exterior.exponential_weight
#print axioms Bornemann.Endpoint.action_tight
#print axioms Bornemann.Endpoint.transfer_source
#print axioms Bornemann.Endpoint.pull_restore
#print axioms Bornemann.Endpoint.restore_pull
#print axioms Bornemann.Endpoint.restore_bound
#print axioms Bornemann.Endpoint.restore_principal
#print axioms Bornemann.Endpoint.divided_short
#print axioms Bornemann.Endpoint.transfer_boundary
#print axioms Bornemann.Endpoint.pull_front
#print axioms Bornemann.Endpoint.expRow_inverse
#print axioms Bornemann.Endpoint.restore_front
#print axioms Bornemann.Exterior.Filtered.products
#print axioms Bornemann.Exterior.reduce_word
#print axioms Bornemann.Exterior.reduce_exp
#print axioms Bornemann.Exterior.first_coefficient
#print axioms Bornemann.Exterior.reduction
#print axioms Bornemann.Exterior.drift_bound
#print axioms Bornemann.Exterior.letter_match
#print axioms Bornemann.Exterior.Letters.filtered
#print axioms Bornemann.Exterior.from_letters
#print axioms Bornemann.Exterior.boundary
#print axioms Bornemann.Neutral.System.tails
#print axioms Bornemann.Neutral.System.stable
#print axioms Bornemann.Neutral.System.shift
#print axioms Bornemann.Neutral.System.difference
#print axioms Bornemann.Neutral.System.ends
#print axioms Bornemann.Neutral.System.heisenberg
#print axioms Bornemann.Neutral.Fock.finite_I
#print axioms Bornemann.Neutral.Fock.car
#print axioms Bornemann.Neutral.Fock.model
#print axioms Bornemann.Neutral.Fock.up_comm
#print axioms Bornemann.Neutral.Fock.down_up
#print axioms Bornemann.Neutral.Fock.down_one
#print axioms Bornemann.Neutral.Fock.up_E
#print axioms Bornemann.Neutral.Fock.piece_pair
#print axioms Bornemann.Neutral.Fock.up_one
#print axioms Bornemann.Neutral.Fock.letter_top
#print axioms Bornemann.Neutral.Fock.down_states
#print axioms Bornemann.Neutral.Fock.factor_ne
#print axioms Bornemann.Neutral.Fock.pairing
#print axioms Bornemann.Neutral.Fock.independent
#print axioms Bornemann.Neutral.Fock.homogeneous
#print axioms Theorems100.partition_theorem
#print axioms Bornemann.Neutral.Fock.signed
#print axioms Bornemann.Neutral.Fock.repeated
#print axioms Bornemann.Neutral.Fock.strict_index
#print axioms Bornemann.Neutral.Fock.word_mem
#print axioms Bornemann.Neutral.Fock.indices_injective
#print axioms Bornemann.Neutral.Fock.indices_cost
#print axioms Bornemann.Neutral.Fock.product_independent
#print axioms Bornemann.Neutral.Fock.modes_eq
#print axioms Bornemann.Neutral.Fock.expansion
#print axioms Bornemann.Neutral.Fock.leads_sorted
#print axioms Bornemann.Neutral.Fock.leads
#print axioms Bornemann.Neutral.Fock.delta_E
#print axioms Bornemann.Neutral.Fock.delta_hits
#print axioms Bornemann.Neutral.Fock.letter_full
#print axioms Bornemann.Neutral.Fock.letters
#print axioms Bornemann.Neutral.Fock.Cert.tight
#print axioms Bornemann.Neutral.Fock.Cert.eval
#print axioms Bornemann.Neutral.Fock.word_cert
#print axioms Bornemann.Neutral.Fock.exp_cert
#print axioms Bornemann.Neutral.Fock.certified
#print axioms Bornemann.Neutral.Fock.triangular
#print axioms Bornemann.Neutral.Fock.full_independent
#print axioms Bornemann.Neutral.Fock.Cert.coeffs
#print axioms Bornemann.Neutral.Fock.Cert.unique
#print axioms Bornemann.Neutral.Fock.solution
#print axioms Bornemann.Neutral.Fock.Solution.bounds
#print axioms Bornemann.Neutral.Fock.Solution.eval
