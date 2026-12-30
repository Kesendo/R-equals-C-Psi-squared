"""R=CΨ² framework — lean cockpit package.

Layered as primitive modules + a Section-18 OOP cockpit on top.

Modules:
  pauli         — Pauli matrices, basis transforms, _build_bilinear
  symmetry      — Π conjugation, F71 chain-mirror, chiral panel, Y-parity panel
  lindblad      — Lindbladian, palindrome residual, ‖M‖² scaling
  observables   — state-conditioned silent census (compatibility API retained)
  lebensader    — cockpit_panel: census + trace + quarter classifier
  chain_system  — ChainSystem (Section 18 cockpit, the workhorse class)
  dephased_system: DephasedSystem (any H + per-site rates + covariance: the system every instrument reads)
  receiver      — Receiver (state-bearing F71-aware wrapper)
  confirmations — Confirmations (registered hardware entries: predictions beside measurements)
  letter_cube   — the letter cube: a string's point (k_Z, k_X, k_Y), its rate, the Hamiltonian's moves
  cube_tables   — the Theodolite's tables: per-site and per-window generator tables, the 192 one-site moves (sympy; import it explicitly, it is not re-exported)

Quick start:
    import framework as fw

    # Registered hardware entries (no doc reading)
    fw.Confirmations.list_names()
    fw.Confirmations.lookup('palindrome_trichotomy')

    # Trichotomy classification (diagnostics package)
    chain = fw.ChainSystem(N=5)
    fw.classify_pauli_pair(chain, [('Y','Z'), ('Z','Y')])  # → 'soft'

    # Is a start its own mirror image? (+1, -1 or None)
    r = fw.Receiver(psi)
    r.signature()['f71_eigenvalue']

    # Full Lebensader analysis
    fw.cockpit_panel(chain, r, terms=[('Y','Z'),('Z','Y')], gamma_t1=0.005)

The legacy primitives (Sections 1-15 of the original framework.py that aren't
part of the cockpit path) live in framework_archive.py — kept in repo for
historical reference, not imported here.
"""

# Primitives
from .pauli import (
    PAULI_LABELS, LABEL_TO_INDEX,
    ur_pauli, pauli_matrix,
    bit_a, bit_b, total_bit_a, total_bit_b_parity,
    pauli_string, site_op, pauli_product,
    _resolve, _k_to_indices, _indices_to_k, _pauli_label,
    _vec_to_pauli_basis_transform, pauli_basis_vector,
    _build_bilinear, _site_op_kron,
    bonding_mode_state, bonding_mode_pair_state,
    polarity_state,
)

from .symmetry import (
    pi_action, pi_squared_eigenvalue, build_pi_full,
    respects_bit_a_parity, respects_bit_b_parity, is_both_parity_even,
    chain_mirror_state, f71_symmetric_projector, f71_antisymmetric_projector,
    f71_eigenstate_class, receiver_engineering_signature, bond_mirror_basis,
    chiral_K_full, k_classify_pauli, k_classify_hamiltonian, chiral_panel,
    y_parity_panel, zn_mirror_state,
    klein_index, KLEIN_LABELS, k_partner,
    max_f1_pairing_distance, f1_distance_in_eps,
)

from .lindblad import (
    lindbladian_general,
    lindbladian_z_dephasing,
    lindbladian_pauli_dephasing,
    lindbladian_correlated_z_dephasing,
    shared_field_kossakowski,
    lindbladian_z_plus_t1,
    bond_perturbation,
    palindrome_residual,
    palindrome_residual_norm_squared_factor,
    palindrome_residual_norm_squared_factor_graph,
    palindrome_residual_norm_ratio_squared,
    dissipator_c1_c2_from_pauli,
    dissipator_d2_from_pauli,
    HARDWARE_DISSIPATORS,
    HARDWARE_DISSIPATOR_D1,
    cpsi_bell_plus,
    CPSI_CUSP_K_PER_CHANNEL,
)

from .observables import pi_protected_observables

from .coherence_block import (
    popcount_states, block_basis, chromaticity,
    block_L_split_xy, hd_channel_basis,
    dicke_block_probe, spatial_sum_coherence_kernel,
    t_peak,
)

from .weight_coherence_block import (
    weight_block_configs, weight_block_hop, weight_block_pencil, weight_block_disagreement_sum,
    weight_block_build, weight_block_zz,
    mask_of_sites, sites_of_mask, combinations_order_permutation,
)

from .sine_slater import (
    sine_mode_matrix, sine_dispersion,
    slater_det, slater_vector, slater_norm_sq_law,
)

# Cockpit OOP layer
from .letter_cube import (
    cube_coords,
    cube_coords_table,
    cube_weight,
    cube_rate,
    cube_rate_per_site,
    cube_points,
    cube_step,
    commutator_coefficient,
    chain_terms,
    cube_moves,
    cube_edges,
    cube_centroid,
    cube_height_weights,
    cube_right_shift,
    cube_right_shift_vector,
    cube_transpose_sign,
    cube_transpose_vector,
)
from .chain_system import ChainSystem
from .dephased_system import DephasedSystem
from .receiver import Receiver
from .confirmations import Confirmations
from .pauli_hamiltonian import PauliTerm, PauliHamiltonian

# Diagnostics: F-theorem readings as free functions
from .diagnostics import (
    classify_pauli_pair,
    predict_residual_norm_squared,
    predict_residual_norm_squared_from_terms,
    predict_M_spectrum_pi2_odd,
    pi_decompose_M,
    recover_H_odd_from_M_anti,
    polarity_coordinates,
    polarity_coordinates_from_L,
    polarity_coordinates_from_hc,
    predict_T1_dissipator_violation,
    estimate_T1_from_violation,
    predict_pi_decomposition,
    predict_pi_decomposition_anti_fraction,
    predict_amplitude_damping_violation,
    estimate_net_cooling_from_violation,
    moment_tower,
    predict_pump_slope,
    f113_bridge_asymmetry_from_slope,
    pt_matrix_elements,
    pt_eigvec_shift,
    polarity_diagnostic,
    stationary_modes,
    d_zero_decomposition,
    sector_populations,
    classify_two_term_palindrome,
    crossover_map,
    is_crossover_pair,
    CROSSOVER_PAIRS,
    product_pi_residual,
    verify_crossover_local,
    odd_word_obstruction,
)

# Workflows: composing primitives and diagnostics into analysis flows
from .workflows import (
    residual_norm_squared,
    zn_mirror_diagnostic,
    gamma_probe_setup,
    estimate_gamma_from_cpsi,
    propagate_with_hardware_noise,
    predict_residual_with_hardware_noise,
    cockpit_panel,
    predict_signature_table,
    diagnose_hardware,
    polarity_fingerprint,
    slow_modes,
    lens_pipeline,
    ptf_alpha_fit,
    ptf_painter_panel,
    perspectives_panel,
    verify_k_partnership,
    bridge_panel,
    bloch_trajectory,
    polarity_crossings,
    bridge_reflection_signature,
)
