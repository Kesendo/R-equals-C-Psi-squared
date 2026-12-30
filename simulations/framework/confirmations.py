"""Registered hardware entries: framework predictions beside what the device measured."""
from __future__ import annotations


class Confirmations:
    """Registered hardware entries by name: a framework prediction beside what the device measured.

    Each entry maps a name to: date, machine, job_id, observable,
    predicted_value, measured_value, hardware_data, experiment_doc,
    framework_primitive, description.

    Methods:
        lookup(name=None) → entry or full dict
        list_names() → list[str]
        by_machine(machine) → filtered dict
    """

    _ENTRIES = {
        'palindrome_trichotomy': {
            'date': '2026-04-26',
            'machine': 'ibm_marrakesh',
            'job_id': 'd7mjnjjaq2pc73a1pk4g',
            'observable': '<X_0 Z_2>',
            'predicted_value': {
                'continuous_lindblad_gamma_Z_0.1': {'truly': 0.000, 'soft': -0.623, 'hard': +0.195,
                                                    'delta_soft_minus_truly': -0.623},
                'trotter_n3_gamma_Z_0.1':         {'truly': 0.000, 'soft': -0.723, 'hard': +0.213,
                                                    'delta_soft_minus_truly': -0.723},
            },
            'measured_value': {'truly': +0.011, 'soft': -0.711, 'hard': +0.205,
                               'delta_soft_minus_truly': -0.722},
            'hardware_data': 'data/ibm_soft_break_april2026/soft_break_ibm_marrakesh_20260426_001101.json',
            'experiment_doc': 'experiments/hardware/MARRAKESH_THREE_LAYERS.md',
            'framework_primitive': 'classify_pauli_pair + predict_M_spectrum_pi2_odd + propagate_with_hardware_noise',
            'description': 'Predicted ⟨X₀Z₂⟩ for one Pauli-pair Hamiltonian of each F87 class (truly XX+YY, soft XY+YX, hard XX+XY) from |+−+⟩ at N=3 on Heron r2. Hardware Δ(soft − truly) = -0.722 matches the Trotter n=3 prediction to 0.0014, NOT the continuous-Lindblad idealization (Δ = -0.623). The soft − truly contrast does not read the soft class: XY+YX is XX+YY with the middle qubit turned by (X+Y)/√2, which keeps the Z-dephasing and leaves q0 and q2 alone, so under Z-dephasing soft from |+−+⟩ is truly from |+,−i,+⟩ on all 16 two-qubit Paulis; the run compares one dynamics at two middle-qubit states (MARRAKESH_THREE_LAYERS, Layer 3). Original interpretation that T1 amplifies the soft-break is REFUTED: T1 monotonically attenuates |Δ| (γ_T1=0.5 gives Δ=-0.44). The hardening is Trotter discretization at δt=0.267 with ‖H‖_op = 2.83·J, where ‖H·δt‖ ≈ 0.75 violates the small-step regime. See marrakesh_t1_amplification_test.py.',
        },
        'f25_cusp_trajectory': {
            'date': '2026-04-26',
            'machine': 'ibm_kingston',
            'job_id': 'd7mu36lqrg3c738lnda0',
            'observable': 'CΨ(t) for Bell+',
            'predicted_value': 'F25: CΨ(t) = f·(1+f²)/6 with f = exp(-4·γ·t)',
            'measured_value': 'RMS residual 0.0097 vs in-situ γ_fit',
            'hardware_data': 'data/ibm_cusp_precision_april2026/cusp_precision_ibm_kingston_20260426_115939.json',
            'experiment_doc': 'experiments/crossing/CRITICAL_SLOWING_AT_THE_CUSP.md',
            'framework_primitive': 'F25 closed-form CΨ(t)',
            'description': 'Bell+ trajectory through CΨ=1/4 cusp confirmed point-by-point on Kingston (19 delay points, qubits 14-15).',
        },
        'f57_kdwell_gamma_invariance': {
            'date': '2026-04-16',
            'machine': 'ibm_kingston',
            'job_id': 'cusp_slowing_kingston_20260416',
            'observable': 'K_dwell / δ for Bell+',
            'predicted_value': 'F57: γ-independent, F25 prefactor 1.0801 for pure Z-dephasing',
            'measured_value': 'Pair A 0.6492, Pair B 0.6937 (two-point secants; 68% shot-noise ranges about 0.5–1.4 and 0.4–1.4)',
            'hardware_data': 'data/ibm_cusp_slowing_april2026/cusp_slowing_ibm_kingston_20260416_212042.json',
            'experiment_doc': 'experiments/crossing/CRITICAL_SLOWING_AT_THE_CUSP.md',
            'framework_primitive': 'K_dwell formula in F57',
            'description': 'Two Kingston Bell+ pairs at a 2.55× ratio of the calibration γ = 1/(2·T2_min) give K_dwell/δ = 0.649 and 0.694, each a secant through two tomographed points around the crossing. Their 68% shot-noise ranges (parametric bootstrap from the stored states, simulations/crossing/k_dwell_hardware_precision.py) are about 0.5–1.4 and 0.4–1.4, and the range of their ratio, about 0.5–2.6, more than a factor five, so the two secants resolve neither the γ-invariance nor the prefactor.',
        },
        'bonding_mode_receiver': {
            'date': '2026-04-24',
            'machine': 'ibm_kingston',
            'job_id': 'multiple (see external pipeline)',
            'observable': 'MI(0, N-1) for bonding:2 vs alt-z-bits',
            'predicted_value': 'before the run, Aer with the Kingston T1/T2 model gave 2.27 and the PeakMI comparison under γ₀ = 0.05 gave 1.39; computed afterwards for comparison, the noiseless 3-step Trotter circuit at t = 0.8 gives 2.32 and the exact evolution at t = 0.8 gives 1.46',
            'measured_value': 'bonding:2 / alt-z-bits = 2.80× on Kingston N=5 (MI 0.205 for bonding:2 and 0.073 for alt-z-bits; 68% shot-noise range of the ratio 2.5–3.0)',
            'hardware_data': 'data/ibm_receiver_engineering_april2026/receiver_engineering_hardware_20260424_154006.json',
            'experiment_doc': 'experiments/hardware/IBM_RECEIVER_ENGINEERING_SKETCH.md',
            'framework_primitive': 'bonding:k receivers (single-excitation sine modes of the uniform open XX chain, F65)',
            'description': 'bonding:2 reads above alt-z-bits on the end-pair MI beyond shot noise (simulations/hardware/receiver_hardware_precision.py). The measured states carry parity-odd end-pair letters (lengths 0.45 for alt-z-bits and 0.36 for bonding:2) that the circuit cannot write and its T1/T2 relaxation keeps near zero; what writes them is not in the data, so the size of the ratio is not read against the 2.32 of the same circuit without noise. Both MI sit at 15–18% of the noiseless circuit, far below the positive branch of the decision matrix of the experiment doc.',
        },
        'chiral_mirror_law': {
            'date': '2026-04-25',
            'machine': 'ibm_marrakesh',
            'job_id': 'k_partnership_marrakesh_20260425',
            'observable': 'Bloch components of K-partner pair states',
            'predicted_value': 'Chiral mirror identity from K=diag((-1)^l)',
            'measured_value': 'site 0 <Z> mirror holds to 0.25 %; site 4 <Z> mirror breaks at 47 % and site purities at 3-19 %; Aer with the Marrakesh noise model holds to 0.04-0.11 %',
            'hardware_data': 'data/ibm_k_partnership_april2026/k_partnership_marrakesh_20260425_140913.json',
            'experiment_doc': 'experiments/hardware/CHIRAL_MIRROR_HARDWARE_PREDICTION.md',
            'framework_primitive': 'K_full chiral conjugation (symmetry module)',
            'description': 'Chiral mirror law (K H K = -H with real H, partner trajectories related by K-conjugation and complex conjugation), read retrospectively on the Marrakesh K-partnership data: it holds in simulation and at site 0, and breaks at site 4 on hardware. The break tracks gate and preparation asymmetry; K commutes with every dephasing and T1 dissipator, so no rate profile can cause it.',
        },
        'pi_protected_xiz_yzzy': {
            'date': '2026-04-26',
            'machine': 'ibm_marrakesh',
            'job_id': 'd7n3013aq2pc73a2a18g',
            'observable': '<X_0 I Z_2>',
            'predicted_value': 'silent (≈0) for YZ+ZY under Z-dephasing: the X^⊗3 parity every Π²-even H from |+−+⟩ obeys, truly XX+YY included',
            'measured_value': '+0.134, −0.051, +0.042, +0.034 at t = 0.8, 1.4, 1.7, 2.2 (one basis, 4096 shots, σ ≈ 0.016)',
            'hardware_data': 'external (raw JSON not in repo; results documented inline in experiment_doc)',
            'experiment_doc': 'review/EMERGING_QUESTIONS.md',
            'framework_primitive': 'pi_protected_observables',
            'description': 'Hardware reading of ⟨X₀IZ₂⟩ on YZ+ZY (EQ-030), a string the cockpit census lists as silent. Under Z-dephasing its zero is the X^⊗3 parity selection rule (H, |+−+⟩ and the Z dephasing keep X^⊗3, and X₀Z₂ reverses under it), shared by every Π²-even H from that start and lifted by T1; it does not single out the soft class (simulations/pi2_lens_and_t1_silence_gate.py G3). The first reading sits 8.6σ from zero, which neither the Z model nor Z + T1 produces (in the continuous model −0.001 at the simulator rate γ_T1 = 0.01 of the run and −0.004 at the calibration-derived 0.046): the X^⊗3 window open on a circuit the Z model leaves idle (YZ+ZY annihilates the start), here through a single-site ⟨Z₂⟩ = +0.153 that ⟨X₀⟩ = 0.89 carries into the product, the shape it has for YZ+ZY on Marrakesh [4, 5, 6] (data/ibm_f83_signature_april2026/README.md) and on Kingston (experiments/hardware/X3_WINDOW_HARDWARE_PREDICTION.md); the truly XX+YY opens it on the Snapshot D runs of that day in the two-site correlation ⟨X₀Z₂⟩ instead. The experiment doc, an event log, keeps the April reading.',
        },
        'marrakesh_transverse_y_field_detection': {
            'date': '2026-04-29',
            'machine': 'ibm_marrakesh',
            'job_id': 'd7ornigror3c73c0c6ug',
            'observable': 'Z⊗N-Mirror max-violation between ρ_a=|+−+⟩ and ρ_b=|−+−⟩',
            'predicted_value': 'h_y=0.05 → max_violation ≈ 0.18 (linear scaling 3.5·h_y); '
                               'h_x=0.05 → max_violation ≈ 0.004 (linear scaling 0.085·h_x); '
                               'clean stack → max_violation < 1e-3',
            'measured_value': 'max_violation = 0.182 (worst Pauli: Z,Z), '
                              'RMS = 0.087.',
            'hardware_data': 'data/ibm_zn_mirror_april2026/zn_mirror_ibm_marrakesh_20260429_102824.json',
            'experiment_doc': 'data/ibm_zn_mirror_april2026/README.md',
            'framework_primitive': 'chain.zn_mirror_diagnostic + zn_mirror_state',
            'description': 'First hardware run of the Z⊗N-Mirror diagnostic, path [48,49,50]: the mirror breaks, 0.182 on Z,Z. In the model of the April prediction (continuous, logical frame) a static Y field h_y = 0.05 gives its largest violation over all 64 three-qubit strings on ZYZ (0.188) at t = 0.8, the time of the flight, and on Z,I and I,Z (0.176) at t = 1, the time of the scalings 3.5·h_y and 0.085·h_x in predicted_value, where the flight read 0.026 and 0.021. At t = 0.8, on the 15 measured strings, it gives at most 0.087 (on I,Z and Z,I) and exactly zero on Z,Z, Y,Z, Y,Y and Z,Y, the four largest readings: X⊗N keeps the chain, the dephasing and both starts and turns the field. An X field lights those four, at 0.002 for h_x = 0.05. So the reading is not a static Y field in the logical frame, nor an X field of that size. In the circuits compiled again, a static detuning of 10 kHz on q0 gives a third of it on Z,Z, and T1 and ZZ far less; the clean-stack prediction is a generator-level model (simulations/zn_mirror_compiled_noise.py).',
        },
        'gamma_0_marrakesh_calibration': {
            'date': '2026-04-29',
            'machine': 'ibm_marrakesh',
            'job_id': 'd7mjnjjaq2pc73a1pk4g',
            'observable': '<X_0 Z_2> for 3 Pauli-pair Hamiltonians (truly XX+YY, soft XY+YX, hard XX+XY)',
            'predicted_value': 'continuous-equivalent γ_Z ≈ 0.05 (continuous Lindblad fit); '
                               'Trotter-modeled γ_Z ≈ 0.1 (the same 0.1 the framework idealized prediction used)',
            'measured_value': 'best-fit γ_Z = 0.05 (sweep over [0.01, 0.15] with 71 points), '
                              'total residual² = 6.4e-4 across 3 Hamiltonians (continuous Lindblad, '
                              'no Trotter modeling). When Trotter n=3 is modeled, the same data fits '
                              'γ_Z = 0.1 exactly via Δ matching to 0.0014 (see marrakesh_t1_amplification_test).',
            'hardware_data': 'data/ibm_soft_break_april2026/soft_break_ibm_marrakesh_20260426_001101.json',
            'experiment_doc': 'data/ibm_soft_break_april2026/README.md',
            'framework_primitive': 'ChainSystem.propagate_with_hardware_noise + 2D fit (continuous Lindblad)',
            'description': 'Continuous-Lindblad fit of γ_Z against Marrakesh ⟨X₀Z₂⟩ data converges to 0.05, which absorbs the Trotter n=3 discretization correction into a lower effective γ_Z. The 2026-04-30 follow-up showed that a Trotter-modeled fit returns γ_Z = 0.1 with Δ-matching to 0.0014, meaning the original framework-idealized γ_Z = 0.1 was correct (not 2× too high). The two values 0.05 (continuous) and 0.1 (Trotter) are the same data through two physics models. T1 contributes negligibly in either model.',
        },
        'lebensader_skeleton_trace_decoupling': {
            'date': '2026-04-26',
            'machine': 'ibm_marrakesh',
            'job_id': 'd7n3013aq2pc73a2a18g + d7n3eqqt99kc73d34qtg',
            'observable': 'Π-protected counts (skeleton) + θ-trajectory tails (trace)',
            'predicted_value': 'Skeleton/trace decouple at N≥4, co-occur at N=3. Under T1, XY+YX and IY+YI keep skeleton (drop ≤ 1) and trace (long θ-tail); YZ+ZY and XZ+ZX drop 28 and 29 strings and lose the trace (no tail).',
            'measured_value': 'On hardware ⟨X₀IZ₂⟩ and the reduced (q0, q2) θ at t = 0.8, 1.4, 1.7, 2.2 for XY+YX, IY+YI and YZ+ZY (tables in the experiment doc); the census and its drop are simulated, not measured. Simulated: Pearson(drop, Δ∫θ) = +0.85; Bures velocity gives no third discriminator.',
            'hardware_data': 'external (raw JSON not in repo; tables of <X_0 I Z_2> per t and basis documented inline in experiment_doc)',
            'experiment_doc': 'review/EMERGING_QUESTIONS.md',
            'framework_primitive': 'cockpit_panel: composes pi_protected_observables + θ-trajectory',
            'description': 'Lebensader (EQ-030): the cockpit census of silent strings (skeleton) beside the θ-trajectory tail (trace). Under T1 the census keeps the silence complex conjugation carries, the reality window of experiments/hardware/REALITY_WINDOW_HARDWARE_PREDICTION.md: a purely imaginary H from a real start under real dissipators (Z dephasing, decay) holds every string with an odd number of Y at zero, so XY+YX (30 → 29) and IY+YI (37 → 37, every string with a Y, each site staying real) keep their skeleton, as do four hard pairs, while the silence a flip carries (X^⊗3, X^⊗3·K) dies: XZ+ZX 30 → 1 (28 of its 30 carried by X^⊗3·K), the truly XX+YY 32 → 1 from |+−+⟩ but 30 → 29 from |+, −i, +⟩ (28 of them by Z₁·K), and YZ+ZY 56 → 28: it annihilates |+−+⟩ (experiments/hardware/X3_WINDOW_HARDWARE_PREDICTION.md), so under Z dephasing at equal rates ρ(t) is the dephased start and every string with a Y or Z stays silent, while T1 moves the state off the start and leaves the 28 of conjugation. The split belongs to a Hamiltonian and its start, not to the F87 class (simulations/pi2_lens_and_t1_silence_gate.py G2); the experiment doc, an event log, keeps the April reading. ChainSystem.cockpit_panel gives the census in one call.',
        },
        'd_zero_sector_trichotomy_marrakesh': {
            'date': '2026-05-01',
            'machine': 'ibm_marrakesh',
            'job_id': 'd7mjnjjaq2pc73a1pk4g',
            'observable': '⟨n⟩ on (q0, q2) reduced state, from Z-basis ZZ counts only',
            'predicted_value': {
                'truly_XXYY': {'p_n': [0.3085, 0.3830, 0.3085], 'mean_n': 1.0000},
                'soft_XYYX':  {'p_n': [0.1692, 0.3830, 0.4478], 'mean_n': 1.2786},
                'hard_XXXY':  {'p_n': [0.3124, 0.5000, 0.1876], 'mean_n': 0.8752},
                'spread_relative_to_truly': {'soft - truly': +0.2786, 'hard - truly': -0.1248},
            },
            'measured_value': {
                'truly_XXYY': {'p_n': [0.2859, 0.4185, 0.2957], 'mean_n': 1.0098},
                'soft_XYYX':  {'p_n': [0.1672, 0.3982, 0.4346], 'mean_n': 1.2673},
                'hard_XXXY':  {'p_n': [0.3040, 0.4839, 0.2122], 'mean_n': 0.9082},
                'spread_relative_to_truly': {'soft - truly': +0.2576, 'hard - truly': -0.1016},
                'max_per_case_deviation_in_mean_n': 0.0330,
            },
            'hardware_data': 'data/ibm_soft_break_april2026/soft_break_ibm_marrakesh_20260426_001101.json',
            'experiment_doc': 'data/ibm_soft_break_april2026/README.md',
            'framework_primitive': 'sector_populations (d_zero diagnostic)',
            'description': 'Z-basis reading of the 2026-04-26 palindrome_trichotomy run: ⟨n⟩ on the (q0,q2) reduced state of |+−+⟩ from the ZZ counts alone. Framework predicts {1.000, 1.279, 0.875} for {truly, soft, hard} under L_H + γ_Z·L_dephase at γ_Z=0.1, t=0.8; hardware reads {1.010, 1.267, 0.908}, max per-case deviation 0.033 (~3% relative), the three Hamiltonians separated by ≥0.10. The value does not read the F87 class: the soft value is the truly value from |+,−i,+⟩ (XY+YX is XX+YY with q1 turned by (X+Y)/√2, which leaves q0 and q2 alone), and in that frame the total excitation is conserved and moves from the middle qubit to the ends. See simulations/d_zero_trichotomy_marrakesh.py for the analysis.',
        },
        'block_cpsi_saturation_kingston_may2026': {
            'date': '2026-05-08',
            'machine': 'ibm_kingston',
            'job_id': 'd7ulfjdpa59c73b4rttg',
            'observable': 'C_block(t) = Σ |ρ_{ab}|² over (popcount-0, popcount-1) on 2-qubit ρ from Dicke initial (|D_0⟩+|D_1⟩)/√2',
            'predicted_value': {
                'theorem_1_t0': 0.25,
                'theorem_3_trajectory_form': '(1/4) * exp(-4 * gamma * t), with gamma = 1/(2*T2) for pure Z-dephasing',
                'gamma_expected_from_T2_min_480us': 1.042e-3,
            },
            'measured_value': {
                't_grid_us': [0.0, 120.0, 240.0, 360.0, 480.0],
                'C_block_n0': [0.2205, 0.1023, 0.0458, 0.0166, 0.0074],
                'fraction_of_quarter_at_t0': 0.882,
                'gamma_fit_per_us': 1.795e-3,
                'R_squared': 0.9977,
                'T2_eff_from_fit_us': 278.5,
                'T2_calibration_min_us': 480.0,
                'T2_calibration_over_T2_eff': 1.72,
            },
            'hardware_data': 'data/ibm_block_cpsi_saturation_may2026/block_cpsi_saturation_hardware_ibm_kingston_20260508T032749Z.json',
            'experiment_doc': 'experiments/hardware/IBM_BLOCK_CPSI_SATURATION.md',
            'framework_primitive': 'BlockCoherenceContent.Compute + BlockCpsiClosedForm.At + IbmBlockCpsiHardwareTable (typed); state-level Theorem 1 + Theorem 3 trajectory of PROOF_BLOCK_CPSI_QUARTER',
            'description': 'The state of the 1/4 ceiling on the (popcount-0, popcount-1) coherence block of a 2-qubit ρ, prepared on hardware: (|D_0⟩+|D_1⟩)/√2, which sits exactly on the ceiling (Theorem 1), reaches 88.2% of it on Kingston q13–q14 (state-prep + tomography fidelity floor). Over the 5 t-points (0, 120, 240, 360, 480 μs) C_block falls log-linearly, the shape of Theorem 3: one exponential with free start and rate fits with R² = 0.9977. Fitted γ_fit = 1.795e-3 μs⁻¹ corresponds to T2_eff = 278.5 μs from the C_block decay alone, vs T2_min = 480 μs from the morning calibration; the block fades 1.72× faster than that T2 says. The rate is the slope of a fit with a free intercept, so a preparation or readout error that scales all five points alike cannot account for it; what does is open. The calibrated T2 is a Hahn-echo value and the run is a free decay, and the two coherences of the block do not fade alike, so 1.72 is a number for the pair.',
        },
        'f83_pi2_class_signature_marrakesh': {
            'date': '2026-04-30',
            'machine': 'ibm_marrakesh',
            'job_id': 'd7pol1e7g7gs73cf7j90',
            'observable': 'Per-category 2-qubit Pauli expectations (q0=4, q2=6) for four Hamiltonians, one per Π²-class (XX+YY, XY+YX, YZ+ZY, XY+YZ)',
            'predicted_value': 'Trotter+γ_Z patterns at the path-fit γ_Z_eff: pi2_odd_pure ⟨X₀Z₂⟩, pi2_even_nontruly ⟨X₀X₂⟩, mixed ⟨Z₀X₂⟩, truly ⟨Y₀Z₂⟩. F83 anti-fractions = {1/2, 0, 1/6} structurally (closed form on H letters, a property of M against Π that the run does not measure).',
            'measured_value': 'Each Hamiltonian shows its fingerprint Pauli (YZ+ZY annihilates the start, so its ⟨X₀X₂⟩ is the dephased start, e^(−4γt) = 0.91 at γ_Z = 0.03): pi2_odd_pure ⟨X₀Z₂⟩=-0.849, pi2_even_nontruly ⟨X₀X₂⟩=+0.919, mixed ⟨Z₀X₂⟩=-0.721, truly ⟨Y₀Z₂⟩=+0.670. Each Hamiltonian is separated from the other three at 21σ or more (σ of a difference of two readings) by at least one Pauli at 4096 shots (the mixed one by ⟨Z₀⟩; its ⟨Z₀X₂⟩ sits 7σ from that of XY+YX). Path-fit γ_Z_eff = 0.03 (vs 0.10 on April 26 [48,49,50]). At γ_Z_eff the Trotter+γ_Z prediction, run in the hardware circuit order (bond loop outside the term loop), matches all four Hamiltonians: RMS over 7 Paulis truly 0.012, pi2_odd_pure 0.036, pi2_even_nontruly 0.014, mixed 0.024. The ⟨Y,Z⟩/⟨Z,Y⟩ asymmetry on truly (+0.670/+0.185) is the circuit order (predicted +0.659/+0.192), and truly ⟨Z,Z⟩ = +0.215 sits on the prediction (+0.231). The T1-sensitive window, truly single-site ⟨Z₀⟩/⟨Z₂⟩ (zero in any Z-only model by X^⊗3 symmetry), reads +0.043/+0.012, below 3σ; the same window on pi2_even_nontruly reads ⟨Z₂⟩ = +0.063 (4.0σ) with ⟨Y₀⟩, ⟨Y₂⟩ near 3σ, not calibration-scale σ⁻, cause unknown.',
            'hardware_data': 'data/ibm_f83_signature_april2026/f83_signature_ibm_marrakesh_20260430_190035.json',
            'experiment_doc': 'data/ibm_f83_signature_april2026/README.md',
            'framework_primitive': 'classify_pauli_pair + predict_pi_decomposition (F83 anti-fraction closed form)',
            'cross_machine': 'Reproduced on ibm_kingston 2026-05-05 (job d7sqjpiudops73976960, path [43,56,63], data/ibm_soft_break_april2026/soft_break_ibm_kingston_20260505_102806.json): pi2_odd_pure ⟨X₀Z₂⟩=-0.774, pi2_even_nontruly ⟨X₀X₂⟩=+0.843, mixed ⟨Z₀X₂⟩=-0.724, truly ⟨Y₀Z₂⟩=+0.642. The same four fingerprints on a second backend. This same Kingston run is registered in the C# ConfirmationsRegistry as regime_uniformity_kingston_uniform_quantum, there read through the F88b-Lens Π²-odd-memory lens (truly=0.0022, XY+YX=0.7409, pi2_even=0.0046, mixed=0.6220).',
            'description': 'F83 four-Hamiltonian fingerprint test on path [4,5,6] (top-ranked by 2026-04-30T16:25Z calibration, score 0.0162 of 223), one Hamiltonian per Π²-class. Each is separated from the other three at 21σ or more (σ of a difference of two readings) by at least one Pauli observable; the run tells four Hamiltonians apart, not the classes: XY+YX is the truly XX+YY with the middle qubit turned by (X+Y)/√2 (experiments/hardware/MARRAKESH_THREE_LAYERS.md), and S on every site carries YZ+ZY onto −(XZ+ZX), a Π²-odd pair whose F83 anti-fraction is 1/2, both frames keeping the Z-dephasing (simulations/soft_frame_turn_gate.py G3, simulations/pi2_lens_and_t1_silence_gate.py G5). All four Hamiltonians match the Trotter+γ_Z model quantitatively at path-specific γ_Z_eff = 0.03 with RMS < 0.04, with the prediction run in the Trotter order of the hardware circuit (gated against the Qiskit synthesis in tests/workflows/test_predict_signature_table.py). γ_Z_eff differs between the two runs (0.03 on [4,5,6] on 2026-04-30 vs 0.10 on [48,49,50] on 2026-04-26), a factor of about three that we cannot yet explain; effective dephasing absorbs coherent gate errors, idle decoherence and crosstalk in path-specific proportions. The truly lens shows no F82/F84 σ⁻ contribution above 3σ in its single-site ⟨Z⟩. See f83_gamma_z_sweep.py and f83_hy_field_check.py for the analysis (h_y=0.05 from zn_mirror was tested as alternative hypothesis and rejected).',
        },
        'f95_angle_steering_kingston_may2026': {
            'date': '2026-05-16',
            'machine': 'ibm_kingston',
            'job_id': 'bxyj5yd4j + bzklqwt7f',
            'observable': 'arg(CΨ_com(t)) where |CΨ_com| first falls through 1/4, under deliberate RZ phase injection at rate Ω (two Ω values: 0.13 and 0.25 rad/μs; per-Ω mapping in measured_value)',
            'predicted_value': {
                'framework_claim': 'The complex-CΨ phase arg(CΨ_com), which shares the square-root form of F95 in its arc length but is not the F95 angle θ, is actively steerable via per-chunk RZ(Ω·Δt) injection on the bra-ket Hermitian off-diagonal',
                'model': 'Lindblad+RZ with γ_per_us = 1/(2·T2_min) from the backend calibration',
                'pair_A_mid_qubits': [82, 83],
                'pair_A_mid_gamma_per_us': 3.3632e-3,
                'pair_A_mid_T2_min_us': 148.67,
                'pair_B_high_qubits': [13, 14],
                'pair_B_high_gamma_per_us': 1.8964e-3,
                'pair_B_high_T2_min_us': 263.66,
            },
            'measured_value': {
                'pair_A_mid_omega_0.13': {'t_cross_us': 1.395, 'arg_measured_deg': -84.70, 'arg_predicted_deg': -100.39, 'residual_deg': 15.69},
                'pair_A_mid_omega_0.25': {'t_cross_us': 1.242, 'arg_measured_deg': -98.64, 'arg_predicted_deg': -107.79, 'residual_deg': 9.15},
                'pair_B_high_omega_0.13': 'no magnitude crossing in delay window: its first sample (t = 1.86 μs) read |CΨ_com| = 0.245, within shot noise of 1/4 like the first samples of the three that crossed (0.253 to 0.256), so the window opened at the threshold',
                'pair_B_high_omega_0.25': {'t_cross_us': 2.814, 'arg_measured_deg': -123.50, 'arg_predicted_deg': -130.31, 'residual_deg': 6.81},
                'residual_shrinks_with_omega': 'on pair A_mid, residual 15.7° → 9.1° as Ω goes from 0.13 to 0.25 (Ω ×1.92); what the residual carries is read in the data README',
                'total_billed_qpu_minutes': 14,
            },
            'hardware_data': 'data/ibm_f95_angle_steering_may2026/cusp_complex_phase_hardware_ibm_kingston_omega0.{130,250}_20260516_*.json (+ matching PNGs and partial-run JSONs; see README.md in that directory for details)',
            'experiment_doc': 'experiments/crossing/CPSI_COMPLEX_PLANE.md (conceptual predecessor; F95 closed form derived 2026-05-16 same day)',
            'framework_primitive': 'complex CΨ_com signed-sum-of-off-diagonals extension (the steered phase arg(CΨ_com)) + F25 Lindblad CΨ trajectory + F95AngleAtQuadraticZero (θ(c;b) = arctan(√(c/b² − 1)), finite b>0; the square-root form the dwell arc length shares)',
            'description': 'Hardware phase response of the complex-CΨ angle arg(CΨ_com), which shares the square-root form of F95 in its dwell arc length but is not the θ of F95 itself (experiments/crossing/CPSI_COMPLEX_PLANE.md), to per-chunk RZ(Ω·Δt) injection on one qubit of each Bell-like pair on IBM Kingston. Two Ω values (0.13 and 0.25 rad/μs) on two qubit pairs (A_mid mid-T2 [82,83], B_high high-T2 [13,14]) in 14 minutes total billed QPU. All four conditions sat at |CΨ_com| ≈ 1/4 by their first sample (0.245 to 0.256, within shot noise of 1/4), where the run model predicted the crossing at 10.8 and 18.6 μs; three were read as crossings inside the first delay interval. The listed arg_predicted is φ₀ − Ω·t_cross at the MEASURED crossing time, so the residuals (6.8° to 15.7°) compare the read phase with the injected phase and contain no γ. In the Bell coherence |00⟩⟨11| the difference between the two Ω runs is 1.04 and 1.00 times the injected one, each run turning slower than its injection against the Z detuning of the chip itself, nearly the values experiments/hardware/F113_T1_EXTRACTION_KINGSTON.md reads off this data. What the residuals carry is read in data/ibm_f95_angle_steering_may2026/README.md.',
        },
        'regime_uniformity_kingston_uniform_quantum': {
            'date': '2026-05-05',
            'machine': 'ibm_kingston',
            'job_id': 'd7sqjpiudops73976960',
            'observable': 'F88b-Lens Π²-odd-memory of the four F83 Hamiltonians on a uniform-quantum chain (path [43,56,63])',
            'predicted_value': 'regime-uniformity hypothesis: a uniform-quantum chain truly-baseline should sit near a uniform-classical one, both well below the regime-mixed value 0.0297 (Marrakesh [0,1,2] framework_snapshots); the Π²-odd memory of XY+YX should stay hardware-substrate-independent at ~0.74.',
            'measured_value': 'truly = 0.0022, pi2_odd_pure (XY+YX) = 0.7409, pi2_even_nontruly (YZ+ZY) = 0.0046, mixed (XY+YZ) = 0.6220; the two Π²-even Hamiltonians, truly and soft alike, read near zero, the lens reading the Π² parity of H, not the F87 class (at equal rates YZ+ZY leaves the start in place, so there its zero comes without dynamics). truly is 1.67× the uniform-classical Marrakesh [48,49,50] soft_break run (0.0013, the same runner script). The 13.3× against the regime-mixed Marrakesh [0,1,2] (0.0297) and the 22.1× between the two Marrakesh rows each pair a soft_break run with a framework_snapshots run, and the same-day repeats put the script difference, not the path, behind most of that factor: within framework_snapshots, minutes apart, mixed [0,1,2] reads 1.64× uniform [48,49,50] (0.0190 against 0.0116). XY+YX sits 3.1% from the Marrakesh value 0.7646.',
            'hardware_data': 'data/ibm_soft_break_april2026/soft_break_ibm_kingston_20260505_102806.json',
            'experiment_doc': 'simulations/f88b_lens_ibm_kingston_uniform_quantum.py',
            'framework_primitive': 'F88b-Lens (kernel projection + Π²-odd Pauli enumeration on reduced 2-qubit ρ)',
            'cross_machine': 'Same Kingston run is also the F83 cross-machine reproduction (see f83_pi2_class_signature_marrakesh cross_machine field), there read through the F83 fingerprint lens instead of this F88b Π²-odd-memory lens.',
            'description': 'The four F83 Hamiltonians on a uniform-quantum CZ-coupled triple. Path [43, 56, 63] on Kingston, all three qubits classified PulseStable across the 91-day biography window (r mean 0.10 / 0.09 / 0.10, below R* on 91 / 91 / 90 days). The run was flown to test the regime-uniformity hypothesis, that a band-mixed path reads a dirtier truly-baseline than a uniform one, and the data do not support it: the order-of-magnitude contrast it rested on is mostly a contrast between two runner scripts: within one script the two band compositions differ 1.64×. Every soft_break run reads clean, on uniform paths on either side of R* and on two chips (Marrakesh [48,49,50] 0.0013, job d7mjnjjaq2pc73a1pk4g, 2026-04-26; Marrakesh [4,5,6] 0.0017, job d7pol1e7g7gs73cf7j90, 2026-04-30; this run 0.0022), and every framework_snapshots run on Marrakesh reads above all of them, whatever the band: uniform [48,49,50] 0.0116 (job d7ml4i2t99kc73d2lek0), mixed [0,1,2] 0.0190 (job d7ml9kc3g2mc7392k9p0, the same script eleven minutes later) and 0.0297 (job d7mt7jbaq2pc73a24220, the same day). Within the one script the mixed path reads 1.64× the uniform one, while the uniform path [48,49,50] reads 8.6× apart between the two scripts on one day and the mixed path 1.57× apart between two runs of one script; the 13.3× and 22.1× quotients pair a soft_break row with a framework_snapshots row and do not isolate the path. R* is a purity-proxy threshold rather than a physical phase boundary, and the nearest calibration (2026-04-25) singles out no culprit: the mixed path is worse on T2 (Q0 41 μs, which is what puts it below R*), not worse on CZ (0.0021, 0.0010 against 0.0088, 0.0041), and not uniformly worse on readout (0.95%, 1.32% against 5.85%, 0.90% on the two sites the lens reads). A band effect, if any, would need several paths of each composition in one job, under one script, each run more than once. Two findings stand on this single 39-second billed run by themselves: the four F83 fingerprints reproduced on a second backend; the Π²-odd memory of XY+YX reproduced on two Heron-r2 chips, 0.7409 vs 0.7646.',
        },
        'gamma0_off_the_lever_kingston_may2026': {
            'date': '2026-05-29',
            'machine': 'ibm_kingston',
            'job_id': 'd8ce8l38ch0s738uorjg',
            'observable': 'Transfer T(t) = P(qubit 1 excited) from |10⟩ under exchange H = J·(XX+YY)/2 + idle Z-dephasing, scanned over J (the only lever); q13-q14',
            'predicted_value': 'The separate ideal two-site model with γ₀=0.05 predicts loss of transfer overshoot near J=γ₀. The four-point hardware scan can test only whether the finite-time transfer maximum lies above or below 1/2; it cannot identify γ₀ or certify critical damping.',
            'measured_value': 'q13-q14, J ∈ {0.05, 0.1, 0.2, 0.4}: max T = {0.335, 0.563, 0.703, 0.779}. Transfer overshoot is present for J ≥ 0.1 and absent at J=0.05; the grid brackets an effective response change, while gate, idle, readout, and finite-time effects are not separated.',
            'hardware_data': 'external (AIEvolution.UI/experiments/ibm_quantum_tomography/results/q_jscan_hardware_ibm_kingston_20260529_025757.json)',
            'experiment_doc': 'experiments/hardware/GAMMA0_IS_ALWAYS_THERE.md',
            'framework_primitive': 'q_basic_jscan.py ideal-model comparator + run_q_jscan.py external finite-grid hardware scan',
            'description': 'Finite-grid transfer-overshoot observation under a J scan. It brackets an effective response change between J=0.05 and 0.1, but does not isolate a local Z-dephasing rate, calibrate UniversalCarrierClaim.DefaultGammaZero, certify critical damping, or anchor the F86 Q-peak. The name is a historical locator, not a direct carrier measurement.',
        },
        'ibm_ep_onset_may2026': {
            'date': '2026-05-31',
            'machine': 'ibm_kingston',
            'job_id': 'd8dr7dfd0j8c73f4man0 (Part A, finite-time population trajectory) + d8drjbfd0j8c73f4mobg (Part B, historical EP-onset runner label)',
            'observable': 'Per-site populations ⟨n_l⟩ of a single-excitation walk on a 3-site chain (q13-q14-q15, Z-basis, no tomography); Part B revival = max ⟨n_0⟩ for t ≥ 2 μs under injected random-Z-twirl dephasing, with runner label Q_label = J/Γ',
            'predicted_value': {
                'se_walk_handover_reading': 'SE-walk population handover: finite-time revival remains near the 1/N = 1/3 reference level through Q_label=1.5 and is larger at Q_label=2.5. The spectral transition of the walk is not at this handover: the one-excitation (1,1) block of the continuous model has a single EP at Q > 0, the coherence horizon Q*(3) = √2 in the Lindblad book (CoherenceHorizonClaim), i.e. Q_label = 1/√2 ≈ 0.71, between the two lowest flown points.',
                'twirl_simulate_revival': '0.28 → 0.84 across the same Q scan (K=16 random-phase twirl simulation, seed 12345 shared with the hardware run)',
                'ideal_sector_target': 'separate ideal-model theorem: number conservation, positive dephasing, and connected hopping give asymptotic uniform 1/N in the one-excitation sector; Part A hardware does not test that asymptote',
            },
            'measured_value': {
                'Q_label_grid': [0.5, 1.0, 1.5, 2.5, 5.0, 20.0],
                'Q_lindblad_grid': [1.0, 2.0, 3.0, 5.0, 10.0, 40.0],
                'rate_book': 'random-phase σ²=2Γdt gives exp(−Γt), while jump √γ Z gives exp(−2γt); therefore γ=Γ/2 and Q_Lindblad = 2 Q_label',
                'revival': [0.2978515625, 0.3623809814453125, 0.34356689453125, 0.4898834228515625, 0.560699462890625, 0.70330810546875],
                'near_reference_through_sample': 'near 1/3 through Q_label=1.5 (0.30, 0.36, 0.34); 1/N is a reference level, not a measured floor',
                'larger_revival_samples': '0.49 → 0.56 → 0.70 at Q_label=2.5 → 5 → 20',
                'part_A_finite_time_marginals': '0.339 / 0.426 / 0.338 at 20 μs (sum 1.103; no readout/leakage correction and no asymptotic claim)',
                'high_Q_discrepancy': '0.703 measured vs 0.842 K=16 twirl simulation (raw 0.8417853730254796) at Q_label=20; consistent with accumulated circuit/gate cost, but the record contains no calibrated model assigning a unique cause',
            },
            'hardware_data': 'data/ibm_ep_onset_may2026/ (Part A ep_onset_hardware_ibm_kingston_20260531_060943.json, Part B ep_onset_hardware_ep_ibm_kingston_20260531_064022.json + same-day simulate JSONs)',
            'experiment_doc': 'experiments/spectral/THE_FLOW_BETWEEN_TWO_SINGULARITIES.md',
            'framework_primitive': 'CoherenceHorizonClaim (the (1,1)-block EP of the walk, Q*(3) = √2, inspect --root horizon) + EpCharacterWitness (inspect --root epcharacter, DEFECTIVE) + EpField hardware node (inspect --axis ep), with the hardware curve converted from runner labels to canonical Lindblad Q',
            'description': 'The single-excitation-walk population handover is a real-chip population-only observation. Part A (job d8dr7dfd0j8c73f4man0) records finite-time site-to-site sloshing; its final three marginals are not a normalized one-excitation distribution and do not certify convergence or an asymptotic fixed point. Part B (job d8drjbfd0j8c73f4mobg) scans the runner label Q_label = J/Γ. Its random-phase variance σ²=2Γdt gives coherence decay exp(−Γt), whereas the repository Lindblad jump √γ Z gives exp(−2γt); therefore γ=Γ/2 and Q_Lindblad = 2 Q_label. The observed bracket Q_label=1.5→2.5 maps to Q_Lindblad=3→5. It is a population handover, and it is not a spectral event. In the continuous model of the flown walk (H = (J/2)Σ(XX+YY), J = 1.5 rad/μs, jump √γ Z on every site, γ = Γ/2) the one-excitation (1,1) block has exactly one EP at Q > 0: the coherence horizon Q*(3) = √2, λ* = −2γ, algebraic multiplicity 2 and geometric 1 by exact rank (simulations/spectral/the_flow_endpoints.py; CoherenceHorizonClaim, Tier1Derived; EpCharacterWitness reads it DEFECTIVE). In runner labels that is Q_label ≈ 0.71, between the flown 0.5 and 1.0, below the bracket. The bracket is a probe-time crossover of the revival amplitude, and the flown circuit places it: the flown Trotter map (dt = 0.5 μs, Jdt = 0.75, the twirl replaced by its exact channel average), which is not the continuous model at the low end (Γdt = 1.5 at Q_label = 0.5), gives revival 0.372 → 0.453 across Q_label 1.5 → 2.5, crossing 0.45 inside the bracket, and its statistic n₀ > 0.45 at every larger Q sets in at Q_Lindblad = 4.94, 9.88, 14.82 when read at 3, 6, 9 μs; the continuous model shows the same drift at the k-th coherent return t_k = k·2π/(√2 J) (Q_Lindblad ≈ 5.65, 10.96, 16.34, the first just above the flown bracket). So the handover moves with the probe time while the EP stays at √2. The slowest mode of the Trotter map itself turns oscillatory at Q_label ≈ 0.359, below every flown point. The populations themselves measured no damping regime, coalescence, or Jordan structure. The faster hardware envelope is consistent with accumulated circuit/gate cost, but the record contains no calibrated error model assigning a unique cause.',
        },
        'f120_moment_tower_kingston_june2026': {
            'date': '2026-06-11',
            'machine': 'ibm_kingston',
            'job_id': 'd8l6c7rqv2lc73863acg (Arm A) + d8l6c832d42s73cb16a0 (Arm B) + d8l6h03nn5bs738rmrug (standard-T1 arbiter)',
            'observable': 'Energy-moment slopes d/dt⟨H_p^j⟩ from the maximally mixed state (8-basis-state average) under pure idle, H_p = X₀+X₀Z₁+0.7·X₁X₂ (rung-2 witness, tower t₁ ≡ 0, t₂ = [0,16,0], H_p² = 2.49·I+2·Z₁+1.4·XXX exact); qubits q149/q13/q9, NO two-qubit gates, dynamical decoupling disabled, τ ∈ {0..150} μs, two arms permuting the middle qubit',
            'predicted_value': {
                'rung_1_null': 'slope⟨H_p⟩ = 0 at all τ (t₁ ≡ 0; evolution-blind, robust against all Z-flavored idle parasitics)',
                'rung_2_fires': 'slope⟨H_p²⟩ = 2·Δγ_mid (t₂ = [0,16,0] fires at the middle site only)',
                'row_identity': '⟨H_p²⟩ = 2.49 + 2⟨Z₁⟩ + 1.4⟨XXX⟩ row by row; ⟨XXX⟩ stays 0',
                'site_tracking': 'the firing follows the middle-qubit identity across arms; per-qubit pump slopes arm-independent',
                'rates_from_calibration': 'Δγ_l = 1/T1_l (the textbook noise-model assumption; this is the layer the chip declined)',
            },
            'measured_value': {
                'rung_1_null': 'slope⟨H⟩ = +2.4e-4/μs (z = +1.47, Arm A) and −6.8e-6/μs (z = −0.04, Arm B): the double null HELD',
                'row_identity': 'holds by construction: the analysis file DERIVES H2 from it, so it is not a check. What the data give is |⟨XXX⟩| ≤ 0.019 throughout, so the rung-2 firing is the middle qubit pump',
                'per_qubit_pump_slopes_per_us': {'q149': [2.327e-3, 2.193e-3], 'q13': [3.029e-3, 3.090e-3], 'q9': [5.794e-3, 5.779e-3]},
                'cross_arm_reproducibility': 'q9 0.3%, q13 1.9%, q149 5.7% (different chain roles, different jobs)',
                'arbiter_T1_us': {'q149': 424.6, 'q13': 430.3, 'q9': 99.9},
                'model_test_in_situ': 'prep-conditioned split of the SAME circuits (pump = (s1+s0)/2, Γ = (s1−s0)/2, bound ⟺ s0 ≤ 0): pump/Γ = 0.972-0.979 (q149), 0.965-0.966 (q13), 0.994-0.996 (q9) : the bound HOLDS everywhere in-situ; margins whose half reads the per-qubit thermal population (q13 1.7%, q149 1.1-1.4%, q9 0.2-0.3%)',
                'corrected_same_day': 'the first reading "q13 violates pump ≤ Γ at 4-6σ" compared the run against the 16-minutes-later arbiter and was an EPOCH ARTIFACT: T1 telegraphs on minute scale (q13 ~315 μs in-run vs 430 at the arbiter; q9 ~172 in-run vs ~75-100 at the arbiter; q149 stable across the two morning epochs). Two-level Lindblad holds within epochs; the protocol self-arbitrates via prep-splitting (no separate T1 experiment needed). Re-analysis: simulations/f120_prep_split_reanalysis.py',
                'telegraph_chase_1002Z': 'job d8l8f7r2d42s73cb3q7g (16 self-arbitrating blocks, ~75 s): within-job Γ flat at the shot-noise floor for all three qubits (no switch caught in 75 s), s₀ ≤ 0 in 47/48 block-cells (1 = expected false-positive rate); ACROSS the day every qubit moved, including the "stable" control (q149: 430 → ~285 μs; q13 in a third state ~200 μs after 430/315; q9 ~108, back near the arbiter state). Verdict: q13 was never special; the device T1 landscape breathes everywhere by 1.2-1.4× in-situ against in-situ, on minute-to-hour scales; the two-level model holds within any ~minute window; the hidden variable was time',
            },
            'hardware_data': 'data/ibm_moment_tower_june2026/ (main + arbiter JSONs + the 06:33Z calibration snapshot)',
            'experiment_doc': 'experiments/hardware/F120_MOMENT_TOWER_KINGSTON.md',
            'framework_primitive': 'moment_tower + predict_pump_slope + f113_bridge_asymmetry_from_slope (diagnostics/f120_moment_tower, called by the pipeline script at startup); MomentTowerPumpChannelClaim (C#); PROOF_MOMENT_TOWER_PUMP_CHANNEL',
            'description': 'F120 first hardware reading, the cleanest protocol we ever sent to a QPU (not one entangling gate). '
                           'The structural law confirmed: the first energy-moment rung stays silent while the second fires as exactly '
                           'twice the middle qubit\'s pump curve, the first nonzero rung read from hardware is 2, and the per-qubit pump rates '
                           'reproduce across arms to 0.3-5.7%. The rate layer told a two-act story: the first reading ("q13 violates '
                           'pump ≤ Γ") was corrected the same day by the prep-conditioned re-analysis — the 8-basis-state preparation '
                           'contains the |0⟩- and |1⟩-branches, so pump AND Γ come from the same circuits, epoch-matched, and the bound '
                           'holds everywhere in-situ (worst 0.996) with 0.4-3.5% margins whose half READS the per-qubit thermal population. What '
                           'the cross-epoch comparison had actually detected is minute-scale T1 telegraphing on q13 (~315 ↔ 430 μs) and '
                           'q9 (~172 ↔ ~75-100 μs), once visible inside a single arm (q13, τ = 75→100). Two lessons banked: the protocol '
                           'is self-arbitrating (pump, Γ, γ↑ from one circuit set, the in-situ model test is s₀ ≤ 0), and the hardness '
                           'rung of a programmed Hamiltonian is now a quantity a chip measures about itself by decaying.',
        },
        'cpsi_quarter_crossing_torino_feb2026': {
            'date': '2026-02-09',
            'machine': 'ibm_torino',
            'job_id': 'tomography_ibm_torino_20260209_131521 (data-file timestamp; no IBM job_id recorded for the Torino calibration-era runs)',
            'observable': 'CΨ(t) = Tr(ρ²)·L₁/(d−1) for |+⟩ under free decoherence; crossing time t* of the CΨ = ¼ boundary',
            'predicted_value': 't*/T₂* = 0.950 (generalized, r = T₂*/T₁ = 0.500 from T₂*(FID) = 110.7 μs of this record and T₁ = 221.2 μs); 0.858 in the pure-dephasing limit (x³+x = ½)',
            'measured_value': 't* = 114.7 μs, t*/T₂* = 1.036 (9.1% above the generalized prediction on the same T₂*); CΨ(0) = 0.885; late purity 0.740 (mean of the last five samples, 746–895 μs, still rising; not an asymptote). Qubit 52: T1 = 221.2 μs, T2_echo = 298.2 μs, T2*(FID) = 110.7 μs',
            'hardware_data': 'data/ibm_tomography_feb2026/tomography_ibm_torino_20260209_131521.json',
            'experiment_doc': 'experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md',
            'framework_primitive': 'F24 closed-form CΨ(t) + the CΨ = ¼ fold (K_fold dose)',
            'description': 'The first CΨ = ¼ crossing ever seen on hardware, found in IBM Torino single-qubit calibration tomography (Heron r1, q52, 2026-02-09), predating the systematic April-June 2026 campaign. A QUALITATIVE confirmation that the ¼ fold is real on a physical device, not a precision match: t*/T₂* = 1.036 = 114.7/110.7 sits 9% above the generalized prediction 0.950 on the same T₂*, and the offset moves with the T₂* fit (9.7% on the all-samples fit, 110.1 μs); the run was a calibration tomography, not a purpose-built sweep. No IBM job_id was recorded for the Torino-era runs; the data-file timestamp is the locator.',
        },
        'absorption_theorem_ratio_torino': {
            'date': '2026-04-04',
            'machine': 'ibm_torino',
            'job_id': 'tomography_ibm_torino_20260209_131521 (data-file timestamp; analysis 2026-04-04 of the 2026-02-09 q52 run; no IBM job_id recorded)',
            'observable': 'Re(λ) / (−2γ⟨n_XY⟩), the excess coherence-decay ratio; effective ⟨n_XY⟩',
            'predicted_value': 'ratio = 1 (Absorption Theorem: Re(λ) = −2γ⟨n_XY⟩, with ⟨n_XY⟩ = 1 for single-qubit coherence); at N = 1 γ* is fitted from the same coherence envelope, so the ratio is 1 by construction up to the T1 each side subtracts',
            'measured_value': 'ratio = 1.03 on the T2* baseline: excess α = 0.006960 μs⁻¹ vs 2γ* = 0.006771 μs⁻¹. The 3% is the gap between the two T1 values the sides subtract, 1.03 = [1/110.7 − 1/(2·241.4)] / [1/110.7 − 1/(2·221.2)] (population-fit T1 in the excess, calibration T1 in 2γ*), exactly 1 with one T1 on both sides. A 2.8% slow tail at the resolution limit, whose static late direction has equal X and Y parts, the pattern of a measurement (SPAM) offset (experiments/hardware/FIXED_POINT_SHADOW.md). (The 6.37 figure quoted elsewhere used the wrong T2_echo baseline.)',
            'hardware_data': 'data/ibm_tomography_feb2026/tomography_ibm_torino_20260209_131521.json',
            'experiment_doc': 'experiments/hardware/IBM_ABSORPTION_THEOREM.md',
            'framework_primitive': 'Absorption Theorem Re(λ) = −2γ⟨n_XY⟩ (PROOF_ABSORPTION_THEOREM); simulations/ibm_absorption_theorem.py',
            'description': 'Retrospective Absorption-Theorem reading of the same 2026-02-09 Torino q52 tomography run (analysis 2026-04-04): the consistency of two fits to one decay, not a test of the rate ladder. At N = 1 the coherence excess matches 2γ* as it must, since γ* is read off the same envelope (AbsorptionTheoremClaim, PROOF_ABSORPTION_THEOREM §3); the content of the theorem beyond one site, additivity of the site rates, needs N ≥ 2, and no registered ratio with an error bar reads it. Predates the systematic registry campaign; shares the Feb-9 q52 data with cpsi_quarter_crossing_torino_feb2026.',
        },
        'cpsi_quarter_crossing_torino_q80_mar2026': {
            'date': '2026-03-18',
            'machine': 'ibm_torino',
            'job_id': 'palindrome_ibm_torino_20260318_191348 (data-file timestamp; no IBM job_id recorded)',
            'observable': 'CΨ = ¼ crossing time t* (8-point single-qubit tomography, q80 the "permanent crosser" of Run 3)',
            'predicted_value': 't* = 15.01 μs (from the same-day in-situ Ramsey T2* = 17.36 μs)',
            'measured_value': 't* = 15.29 μs, deviation 1.9% (0.28 μs). Qubit 80: T1 = 143.1-159 μs, same-day T2* = 17.36 μs (drifted 58% in 6 days from 11.0 μs, which is why the prediction uses the same-day Ramsey, not the stale calibration)',
            'hardware_data': 'data/ibm_run3_march2026/palindrome_ibm_torino_20260318_191348.json',
            'experiment_doc': 'experiments/hardware/IBM_RUN3_PALINDROME.md',
            'framework_primitive': 'F24 closed-form CΨ(t) + the CΨ = ¼ fold; same-day in-situ Ramsey T2*',
            'description': 'The tightest Torino-era CΨ = ¼ confirmation (1.9%): Run 3 on q80, 2026-03-18, with a same-day in-situ Ramsey T2* (17.36 μs). Predates the systematic April-June campaign but is precision-grade because the in-situ T2* removed the calibration-drift error (q80 T2* had drifted 58% in 6 days). The earlier two Torino rows (Feb-9 q52) are looser; this one pins the fold to 0.28 μs.',
        },
        'price_pair_locality_marrakesh_july2026': {
            'date': '2026-07-04',
            'machine': 'ibm_marrakesh',
            'job_id': 'd949n1tgc6cc73fer8sg + d949tgevtlqs73fu1v30 + d94abhvu62ks7395p4ig + d94ajjtgc6cc73fes7bg (the four-run pre-registered campaign)',
            'observable': 'coherence-pattern decay rates Γ(D) for all 7 subsets of a 3-qubit line (quadrature envelopes, readout-mitigated), the pair-sum price Γ(D)+Γ(D̄), the per-bond covariances c_ij (branch splitting), the pointwise shape-free law, and fitted conditional-Ramsey frequency differences (outer arm Δf02 has different gain)',
            'predicted_value': 'F89d fold at the ρ level: Γ(D)+Γ(D̄) = Σγ_j pattern-independent under LOCAL dephasing (all c_ij = 0); deviations decode by the pre-registered table (common-mode / single-bond / ZZ boundary rule / shape misfit)',
            'measured_value': 'dephasing covariances LOCAL in run 3 (all c_ij within 2σ there; one non-recurring 5.1σ outlier in run 2 downgraded, unexplained); coherent NN ZZ supported by three instruments (t² mask, 3:2:3 W fingerprint, conditional shift): run-4 fitted ζ01 = −3.92±0.14 kHz, ζ12 = −3.64±0.10 kHz; the outer-arm fitted Δf02 = +0.01635±0.11981 kHz is zero-consistent and below the pre-registered fitted-shift screen of 0.5 kHz (nominal 95% upper 0.25118). Ideal no-decay half-gain maps it to ζ02 = +0.03270±0.23963 kHz, not a measured bare coupling; a strict physical |ζ02| < 0.5 kHz bound is unresolved (geometry: docs/proofs/PROOF_PRICE_PAIR_OUTER_ZZ_GEOMETRY.md)',
            'hardware_data': 'data/ibm_price_pair_july2026/ (four hardware JSONs + null calibration + Aer parity + ZZ sim validation)',
            'experiment_doc': 'experiments/hardware/PRICE_PAIR_HARDWARE_PREDICTION.md',
            'framework_primitive': 'F89d coherence-pattern fold and F1 spectral palindrome as pure-Z structural context: for Lindblad D[Z_j] coefficients γ_Z,j the pure-Z price is 2·Σγ_Z,j. The measured P = Γ(D)+Γ(D̄) uses total fitted transverse rates, including local T1 contributions 1/(2T1_j), so it is not an exact F1 center measurement. Selected-pattern additivity follows from the local-channel model, not F70\'s partial-trace rule; F82-F84 T1 accounting; run_price_pair.py (external pipeline)',
            'description': 'The local-dephasing premise under the F-formulas, supported by the covariances of run 3 (all c_ij within 2σ; no run returned the registered P2 HOLDS, run 3 read INCONCLUSIVE and the 4× repeat never flew): a four-run pre-registered campaign (runs 1-2 price protocol on two independent lines, run 3 the W discriminator refuting the intermediate anti-correlated-bath reading via the 3:2:3 boundary-rule fingerprint, run 4 conditional Ramsey fitted chain shifts ≈ −3.9/−3.6 kHz supporting coherent NN ZZ). Working noise model: local Z-dephasing (Markovian, its quasi-static part assumed, not decoded) + local T1 + coherent NN ZZ of order 4 kHz; the registered outer-arm fitted-shift screen was met, while a strict physical outer-bond 0.5 kHz bound is unresolved and one non-recurring 5.1σ covariance stays unexplained. The anti-correlated-bath reading was refuted by its pre-registered discriminator (the W run), while the 5.1σ covariance of run 2 did not recur and stays unexplained; runs 2-4 flew on [93,94,95], run 1 on [2,3,4]; the GHZ pattern-not-carrier immunity (XXX commutes with every Z_iZ_j) was derived before the first shot and carried the decoding.',
        },
        'f84_heating_leg_attribution_kingston_july2026': {
            'date': '2026-07-05',
            'machine': 'ibm_kingston + ibm_marrakesh',
            'job_id': 'd951mhkql68s73ca3u0g (Kingston [82,83,13]) + d953ti5gc6cc73ffomig (Marrakesh [93,94,95] repeat, same day)',
            'observable': 'two-legged idle T1 protocol (|111⟩ down-leg + |000⟩ up-leg, 10 delays 0-320 µs, readout-mitigated ⟨Z_l⟩(t)); per-qubit asymptote meeting test, γ↑ from the up leg, the F84 net-cooling attribution; run 2 adds the corrected-recipe V extraction',
            'predicted_value': 'pre-registered two-branch discrimination (committed pre-shot incl. the Kingston amendment): bath heating ⟹ both legs meet at one z∞ < 1 with γ↑ resolved ≥ 10σ (run 2 restated it as ≥ 5σ); leg systematic ⟹ SPLIT with a flat up-leg (γ↑ < 0.0002 /µs, up-leg within ≈ 3% of +1). Instrument validated the same day on the IBM simulator (meeting test, planted-parameter recovery within 2σ, TLS double-flag, conservative error bars).',
            'measured_value': 'SPLIT on all three qubits (13.7σ / 5.1σ / 6.6σ): up-legs flat at z∞ = 0.983/0.994/0.995 (pointwise never below +0.977 over 320 µs) ⟹ p_th = (1−z∞_up)/2 = 0.83/0.31/0.23 % (the clean reading under a SPLIT; the joint-fit γ↑ = (6.8±2.1, 2.7±2.1, 2.1±2.0)·10⁻⁵ /µs is upper-bound-style, biased up by the shared-asymptote mis-specification), the bath is COLD; down-legs still rising at 320 µs with stretched (non-exponential) shape, so the sub-unity down-leg asymptotes (0.59-0.74) are extrapolation artifacts. Post-hoc (labeled as such): pinning z∞ at the up-leg level rejects the single exponential (χ²/dof 19.4/5.9/11.4 with z∞ and z0 pinned (18.3/5.2/11.2 levered; with z0 free 13.3/3.3/6.1, levered 12.6/2.9/6.0, so the rejection on q83 rests on pinning z0)) and accepts a two-rate mixture (1.43/0.32/1.89); q82\'s mixture mean rate reproduces the fresh calibration T1 (206 vs 208 µs; components 57% @ 136 µs + 43% @ 687 µs). RUN 2 (Marrakesh [93,94,95], same day, pre-registered 730ff94): no SPLIT, no χ² flag; γ↑ ≤ 2.2·10⁻⁵ /µs, populations ≤ 0.5% (up legs pointwise ≥ 0.994 over 320 µs; two of three separate up-leg fits asymptote-degenerate, the cold verdict rests on the joint fits + pointwise flatness); P3 resolved to the MOBILE-defect branch: q94 (χ²/dof 12.5 the day before; 12.1 matched-convention) returned clean (0.79) after its in-situ T1 rose 129 → 274 µs on the same estimator overnight (316 µs on the joint fit) (same-day calibration 228 µs); with nothing withheld, the first VALID measurement: V_σ± = 0.02491 ± 0.00015 /µs statistical (RMS velocity 0.00360 /µs), early-rate cross-check +6.9% (0.02663 ± 0.00074), a ≈7% estimator spread from residual mild convexity, both recorded; in-situ γ↓ vs same-day API calibration +7/−28/−22%.',
            'hardware_data': 'data/ibm_heating_leg_july2026/heating_leg_ibm_kingston_20260705_105648.json + heating_leg_ibm_marrakesh_20260705_132609.json (+ same-day simulator-validation JSONs and README in that directory)',
            'experiment_doc': 'experiments/hardware/F81_VIOLATION_HARDWARE_BRIDGE.md',
            'framework_primitive': 'F84 Pauli-channel cancellation + net-cooling closed form √(Σ(γ↓−γ↑)²)·2^(N−1); the identity-escape-velocity grounding (d⟨Z_l⟩/dt at ρ = I/2^N); run_heating_leg.py (external pipeline)',
            'description': 'The f81/F84 bridge\'s attribution question, answered by a pre-registered two-leg protocol in ≈ 1.6 QPU min on the f95/F113 qubits: the depressed T1-leg asymptotes seen on Marrakesh (price_pair Block B) and reproduced here are NOT thermal population (the up leg pins γ↑ ≈ 0) but a down-leg systematic: T1 fluctuates over the job, the ensemble average of exponentials is convex, and a free-asymptote single-exponential fit extrapolates a false z∞ < 1. Consequences recorded in the bridge doc: the one-leg asymptote recipe is biased on these devices; the corrected cold-bath net flux is a ≈ γ↓ with z∞ ≈ 1; the two-leg protocol (up leg for γ↑, fluctuation-robust rate estimate for γ↓) is the honest measurement of the F84 scalar. P1/P2 verdicts landed exactly by the pre-registered rules; the q82 χ² flag fired as designed. The 0-pending queue window and fresh 08:28Z calibration were Tom\'s catch.',
        },
        'concentrator_site_contrast_kingston_july2026': {
            'date': '2026-07-11',
            'machine': 'ibm_kingston',
            'job_id': 'd99a970tcv6s73dn2atg',
            'observable': 'paired-ratio slope difference slope(MP) − slope(E) of ln R_a(t) = ln[coh_a(t)/coh_0(t)] over the depth grid {1,2,3,4,6,8} Trotter steps at J·dt = 0.05; payload |+⟩ on position 2 of the 5-chain [109,108,107,106,105] (payload Q107), 2-basis Ramsey (X,Y), pooled coherence |mean(⟨X₂⟩+i⟨Y₂⟩)|; randomized Z-sink as M = 256 i.i.d. phase bindings per (arm, depth) at per-step retention e^{−0.05}, arm E on position 0 (distance 2), arm MP on the payload; three arms round-robin interleaved in ONE job (46 PUBs, 376,832 shots, billed 119 s ≈ 2.0 QPU min)',
            'predicted_value': 'pre-registered A-sign gate (v3.1, committed pre-shot after a five-round design loop): slope(MP) − slope(E) < 0 at one-sided 99.87% bootstrap AND outside the frozen null band [−0.01050, +0.01310]. From-below dressed central prediction −0.07325/step (7a exact density-matrix sim of the FLOWN circuits, 7a power margin 6.60; the operative margin is the 7b-reconciled 7.95 at projected SE 0.00921; MirrorWorld C# continuous cross-check −0.073618, the 0.5% gap = quantified Trotterization). Operative A-mag band [−0.09167, −0.05482] (7b-reconciled). THIS ENTRY REGISTERS A-SIGN ONLY, per the pre-registered verdict split.',
            'measured_value': 'slope(MP) − slope(E) = −0.05337/step; one-sided 99.87% bootstrap CI [−0.06505, −0.04107] (shot-only realized bootstrap, see description) entirely negative; far outside the null band; ≈ 5.8σ against the pre-registered projected SE 0.00921 ⟹ A-sign CONFIRMED. A-mag OFF-PREDICTION, marginal: 0.00145 above the operative band edge (0.16 projected SE, 0.33 shot-only SE) ⟹ per the committed rule "contrast confirmed, magnitude off-prediction"; the magnitude is NOT registered as confirmed. slope(E) = −0.00585 inside its null band [−0.01235, +0.00829] (L null-consistent, as pre-declared).',
            'hardware_data': 'external (AIEvolution.UI/experiments/ibm_quantum_tomography): results/reloaded_hardware_20260711_221840.json + reloaded_analyze_20260711_221936.json',
            'experiment_doc': 'experiments/hardware/IBM_CONCENTRATOR_RELOADED.md',
            'framework_primitive': 'site-resolved dephasing pricing (F1 palindrome center Σγ read per site, transport-dressed; the registered A-sign confirms the site-resolution, not the theorem magnitude, see description); 7a from-below gate simulations/hardware/concentrator_reloaded_7a.py; MirrorWorld Restless per-site γ + concentrator run mode (C# cross-check, N ≤ 9); run_concentrator_reloaded.py (external pipeline)',
            'description': 'First lifetime-rate contrast of the concentrator arc: the payload pays for a dephasing sink ON its site but not for the same dose two sites away, site-resolved on hardware at ≈ 5.8σ. SCOPE, honest: A-sign is the QUALITATIVE site-resolution, which any local-dephasing model also predicts; the theorem\'s quantitative discriminator was A-mag, which missed marginally (measured = dressed prediction uniformly compressed ≈ 0.73×; at this SNR "bare −2γ survives" and "gate-error compression of the dressed rate" are numerically degenerate, so NO bare-−2γ theorem claim is made). Instrument deviation disclosed: the persisted JSON pooled the M = 256 bindings (SamplerV2 get_counts()), so the realized bootstrap is shot-only and significance is reported against the pre-registered binding+shot projection; point estimates unaffected. The RECORD governs over the runner\'s stale-7a-band verdict printout. Arms E and MP share payload Q107, so its readout confusion and T1/T2 are common-mode and cancel in the verdict statistic. Registered 2026-07-12 (Tom\'s call per the RECORD\'s open Confirmations question): the contrast with the honest band story. Still owed elsewhere: the interior coherence lifetime under the full concentrator PROFILE (a different object).',
        },
        'f129_standing_fringe_kingston_july2026': {
            'date': '2026-07-15',
            'machine': 'ibm_kingston',
            'job_id': 'd9br4vmg26ic73dgbgk0',
            'observable': 'Ramsey fringe phase slopes of three two-triple 3-magnon superpositions on an 8-qubit line (chain [11,12,13,14,15,19,35,34], seed = the better-readout end): each arm prepares (|τ⟩+|c⟩)/√2 in the FLOQUET eigenbasis of the θ = 0.5 Trotter step (GHZ cat on the differing modes + per-arm 28-Givens network), evolves M ∈ 0..8 pure-hopping steps, inverts the network and reads the seed qubit in X/Y; weighted-LSQ slope per arm with pinned predicted-V weights. Arms: A0 = the F129 collision (1,5,7)~(2,4,8) of the n = 9 comb (clean mirror pair), A1 = (2,5,6) near dial, A2 = (1,6,7) verdict clock. ONE Batch, 64 PUBs, 16384 shots each, billed 297 s ≈ 5.0 QPU min.',
            'predicted_value': 'pre-registered (commit 5bf3b79, v2.5, 7a+7b recorded pre-shot): STANDING FRINGE CONFIRMED iff (a) A0 slope within the budgeted window center(θ̂) + [−(3σ_a + b_qs), +(3σ_a + b_zz2 + b_qs)] with center = 0.0213 + 0.1294·(θ̂ − 0.5), σ_a = 0.0034 frozen, b_zz2 = +0.0043 one-sided (the chiral ζ² anti-protection law 0.00257·(ζ/3.8 kHz)²·(τ/1.2 µs)²), b_qs = ±0.008 (quasi-static site disorder); (b) A2 separates ≥ 5σ combined with predicted sign; (c) A2 within ±(3σ + 5|ZZ_Wick|) of nominal +0.3214. Floquet predictions: A0 +0.0213 (= 0.170·θ³, the collision standing), A1 −0.0903, A2 +0.3204; nearest impostor the census permits +0.109.',
            'measured_value': 'A0 = +0.0326 ± 0.0033 (deviation +0.0114 from the θ̂ center, INSIDE the budgeted window [−0.0182, +0.0225]; +3.36σ_a purely statistically, positive as the ζ² law predicts, sized within b_zz2 + b_qs) ⟹ (a) PASS; A2 − A0 separation 61.0σ combined, predicted sign ⟹ (b) PASS; A2 = +0.3199, 0.45σ from nominal, θ̂ = 0.4992 ⟹ (c) PASS; A1 = −0.0928, 0.7σ from its prediction. STANDING FRINGE CONFIRMED; the nearest impostor lies 22.5σ above the measured A0. V(M=8) = 0.33-0.46 vs conservative model 0.215.',
            'hardware_data': 'external (AIEvolution.UI/experiments/ibm_quantum_tomography): results_f129/f129_flight_20260715_222348.json (+ f129_submit_20260715_181658.json; recovered via --recover after a local power failure, job unaffected)',
            'experiment_doc': 'experiments/hardware/IBM_F129_RAMSEY_FRINGE.md',
            'framework_primitive': 'F129 level-collision law (existence half at the smallest firing n; PROOF_F129_LEVEL_COLLISION_LAW.md); design gate simulations/f129_ramsey_fringe_design.py + compiler simulations/hardware/f129_givens_compiler.py + 7a gate simulations/f129_ramsey_7a_gate.py (estimator + verdict = the flown code path); run_f129_ramsey_fringe.py (external pipeline)',
            'description': 'F129 has a hardware sighting: the exact clean-clean level collision (1,5,7)~(2,4,8) of the n = 9 comb, prepared as a two-branch 3-magnon cat in the Floquet eigenbasis, stands still (to its computed θ³ drift and pre-registered systematic budgets) while the verdict clock winds at 61σ and the opposite-winding dial tracks its prediction at 0.7σ. The chiral mirror pair choice retired ZZ and detuning at first order (all-range, Slater-Condon branch-mixing zero); the surviving ζ² anti-protection (the mirror negates the Floquet gaps, so second-order shifts are opposite) and the quasi-static prep-basis pull were found by the 7a gate, budgeted pre-flight, and the measured +0.0114 excess landed inside them with the predicted sign. Post-flight empty round: independent hand recompute from the raw counts matches the RECORD to the digit. The concert hall on silicon: one note that does not beat.',
        },
    }

    @classmethod
    def lookup(cls, name=None):
        """Return all confirmations or one entry by name."""
        if name is None:
            return dict(cls._ENTRIES)
        if name in cls._ENTRIES:
            return dict(cls._ENTRIES[name])
        raise KeyError(
            f"No confirmation named {name!r}. Available: {list(cls._ENTRIES.keys())}"
        )

    @classmethod
    def list_names(cls):
        return list(cls._ENTRIES.keys())

    @classmethod
    def by_machine(cls, machine):
        return {k: dict(v) for k, v in cls._ENTRIES.items() if v.get('machine') == machine}
