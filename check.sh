#!/bin/sh
set -eu
cd "$(dirname "$0")"
python_bin="${PYTHON:-python3}"
"$python_bin" -B verify.py
"$python_bin" -B spectral.py
"$python_bin" -B extensions.py
"$python_bin" -B check_theta.py
"$python_bin" -B calibration.py
"$python_bin" -B check_overlap.py
"$python_bin" -B check_profile.py
"$python_bin" -B check_factor.py
"$python_bin" -B check_adaptation.py
"$python_bin" -B check_design.py
"$python_bin" -B check_lattice.py
"$python_bin" -B check_screen.py
"$python_bin" -B check_shifted.py
"$python_bin" -B check_replicates.py
"$python_bin" -B check_pair.py
"$python_bin" -B check_polar.py
"$python_bin" -B check_polar_boundary.py
"$python_bin" -B check_sparse.py
"$python_bin" -B check_leverage.py
"$python_bin" -B check_directions.py
"$python_bin" -B check_direction_audit.py
"$python_bin" -B check_fourth.py
"$python_bin" -B check_dpa.py
"$python_bin" -B check_hub.py
"$python_bin" -B check_hub_id.py
"$python_bin" -B check_orbits.py
"$python_bin" -B check_folded.py
"$python_bin" -B check_folded_audit.py
"$python_bin" -B check_folded_negative.py
"$python_bin" -B check_orbit_sharp.py
"$python_bin" -B check_edge_signs.py
"$python_bin" -B check_edge_density.py
"$python_bin" -B check_determinant.py
"$python_bin" -B check_determinant_audit.py
"$python_bin" -B check_margins.py
"$python_bin" -B check_fixed.py
"$python_bin" -B check_fixed_audit.py
"$python_bin" -B check_calibration.py
"$python_bin" -B check_edge_triangle.py
"$python_bin" -B check_edge_permutation.py
"$python_bin" -B check_reflection.py
"$python_bin" -B check_permutation_audit.py
"$python_bin" -B check_matrix_binomial.py
"$python_bin" -B check_sixth.py
"$python_bin" -B check_curvature.py
"$python_bin" -B check_normalization.py
"$python_bin" -B check_minor.py
"$python_bin" -B check_global.py
"$python_bin" -B check_wave.py
"$python_bin" -B check_exterior.py
"$python_bin" -B check_wave_solution.py
"$python_bin" -B check_pulled.py
"$python_bin" -B check_transport.py
"$python_bin" -B check_turning.py
"$python_bin" -B check_ladder.py
"$python_bin" -B check_branch.py
"$python_bin" -B check_saddle.py
"$python_bin" -B check_ordered.py
"$python_bin" -B check_endpoint.py
"$python_bin" -B check_cancellation.py
"$python_bin" -B check_stability.py
"$python_bin" -B check_alternating.py
"$python_bin" -B check_count_tail.py
"$python_bin" -B check_confluent.py
"$python_bin" -B check_sign_profile.py
"$python_bin" -B check_sign_affine.py
"$python_bin" -B check_sign_audit.py
"$python_bin" -B check_profile_edge.py
"$python_bin" -B -c "from check_contour import run; run(4)"
lake env lean --version
lake --wfail build
lake env lean -DwarningAsError=true CheckAxioms.lean
"$python_bin" -B check_descent.py
printf '%s\n' 'All checks passed'
