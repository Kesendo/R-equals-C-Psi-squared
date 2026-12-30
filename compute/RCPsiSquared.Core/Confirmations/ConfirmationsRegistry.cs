namespace RCPsiSquared.Core.Confirmations;

/// <summary>Registered hardware entries, indexed by name: each a framework prediction beside
/// what the device measured.
///
/// Mirrors <c>simulations/framework/confirmations.py</c>. Each entry binds a framework
/// prediction to a specific IBM Quantum run with measured values, raw-data pointer, and
/// experiment writeup. Used to look up what a prediction met on the device without
/// re-deriving.
/// </summary>
public static class ConfirmationsRegistry
{
    private static readonly IReadOnlyList<Confirmation> _all = new[]
    {
        new Confirmation(
            Name: "palindrome_trichotomy",
            Date: "2026-04-26",
            Machine: "ibm_marrakesh",
            JobId: "d7mjnjjaq2pc73a1pk4g",
            Observable: "<X_0 Z_2>",
            PredictedValue:
                "continuous_lindblad γ_Z=0.1: truly=0.000 soft=-0.623 hard=+0.195 (Δ_soft-truly=-0.623); " +
                "trotter_n3 γ_Z=0.1 (the circuit order, bonds outside): truly=0.000 soft=-0.723 hard=+0.213 (Δ_soft-truly=-0.723)",
            MeasuredValue:
                "truly=+0.011 soft=-0.711 hard=+0.205 (Δ_soft-truly=-0.722)",
            HardwareData: "data/ibm_soft_break_april2026/soft_break_ibm_marrakesh_20260426_001101.json",
            ExperimentDoc: "experiments/hardware/MARRAKESH_THREE_LAYERS.md",
            FrameworkPrimitive: "classify_pauli_pair + predict_M_spectrum_pi2_odd + propagate_with_hardware_noise",
            Description:
                "Predicted ⟨X₀Z₂⟩ for one Pauli-pair Hamiltonian of each F87 class (truly XX+YY, soft XY+YX, hard XX+XY) from |+−+⟩ at N=3 on Heron r2. " +
                "Hardware Δ(soft − truly) = -0.722 matches the Trotter n=3 prediction to 0.0014, NOT the continuous-Lindblad idealization (Δ = -0.623). " +
                "The soft − truly contrast does not read the soft class: XY+YX is XX+YY with the middle qubit turned by (X+Y)/√2, which keeps the Z-dephasing and leaves q0 and q2 alone, " +
                "so under Z-dephasing soft from |+−+⟩ is truly from |+,−i,+⟩ on all 16 two-qubit Paulis; the run compares one dynamics at two middle-qubit states (MARRAKESH_THREE_LAYERS, Layer 3). " +
                "Original interpretation that T1 amplifies the soft-break is REFUTED: T1 monotonically attenuates |Δ| (γ_T1=0.5 gives Δ=-0.44). " +
                "The hardening is Trotter discretization at δt=0.267 with ‖H‖_op = 2.83·J, where ‖H·δt‖ ≈ 0.75 violates the small-step regime.",
            QubitPath: new[] { 48, 49, 50 }),

        new Confirmation(
            Name: "f25_cusp_trajectory",
            Date: "2026-04-26",
            Machine: "ibm_kingston",
            JobId: "d7mu36lqrg3c738lnda0",
            Observable: "CΨ(t) for Bell+",
            PredictedValue: "F25: CΨ(t) = f·(1+f²)/6 with f = exp(-4·γ·t)",
            MeasuredValue: "RMS residual 0.0097 vs in-situ γ_fit",
            HardwareData: "data/ibm_cusp_precision_april2026/cusp_precision_ibm_kingston_20260426_115939.json",
            ExperimentDoc: "experiments/crossing/CRITICAL_SLOWING_AT_THE_CUSP.md",
            FrameworkPrimitive: "F25 closed-form CΨ(t)",
            Description: "Bell+ trajectory through CΨ=1/4 cusp confirmed point-by-point on Kingston (19 delay points, qubits 14-15)."),

        new Confirmation(
            Name: "f57_kdwell_gamma_invariance",
            Date: "2026-04-16",
            Machine: "ibm_kingston",
            JobId: "cusp_slowing_kingston_20260416",
            Observable: "K_dwell / δ for Bell+",
            PredictedValue: "F57: γ-independent, F25 prefactor 1.0801 for pure Z-dephasing",
            MeasuredValue: "Pair A 0.6492, Pair B 0.6937 (two-point secants; 68% shot-noise ranges about 0.5–1.4 and 0.4–1.4)",
            HardwareData: "data/ibm_cusp_slowing_april2026/cusp_slowing_ibm_kingston_20260416_212042.json",
            ExperimentDoc: "experiments/crossing/CRITICAL_SLOWING_AT_THE_CUSP.md",
            FrameworkPrimitive: "K_dwell formula in F57",
            Description: "Two Kingston Bell+ pairs at a 2.55× ratio of the calibration γ = 1/(2·T2_min) give K_dwell/δ = 0.649 and " +
                "0.694, each a secant through two tomographed points around the crossing. Their 68% shot-noise ranges " +
                "(parametric bootstrap from the stored states, simulations/crossing/k_dwell_hardware_precision.py) are about " +
                "0.5–1.4 and 0.4–1.4, and the range of their ratio, about 0.5–2.6, more than a factor five, so the two secants " +
                "resolve neither the γ-invariance nor the prefactor."),

        new Confirmation(
            Name: "bonding_mode_receiver",
            Date: "2026-04-24",
            Machine: "ibm_kingston",
            JobId: "multiple (see external pipeline)",
            Observable: "MI(0, N-1) for bonding:2 vs alt-z-bits",
            PredictedValue: "before the run, Aer with the Kingston T1/T2 model gave 2.27 and the PeakMI comparison under γ₀ = 0.05 gave 1.39; computed afterwards for comparison, the noiseless 3-step Trotter circuit at t = 0.8 gives 2.32 and the exact evolution at t = 0.8 gives 1.46",
            MeasuredValue: "bonding:2 / alt-z-bits = 2.80× on Kingston N=5 (MI 0.205 for bonding:2 and 0.073 for alt-z-bits; 68% shot-noise range of the ratio 2.5–3.0)",
            HardwareData: "data/ibm_receiver_engineering_april2026/receiver_engineering_hardware_20260424_154006.json",
            ExperimentDoc: "experiments/hardware/IBM_RECEIVER_ENGINEERING_SKETCH.md",
            FrameworkPrimitive: "bonding:k receivers (single-excitation sine modes of the uniform open XX chain, F65)",
            Description: "bonding:2 reads above alt-z-bits on the end-pair MI beyond shot noise (simulations/hardware/receiver_hardware_precision.py). " +
                "The measured states carry parity-odd end-pair letters (lengths 0.45 for alt-z-bits and 0.36 for bonding:2) that the circuit cannot write and its T1/T2 relaxation keeps near zero; what writes them is not in the data, so the size of the ratio is not read against the 2.32 of the same circuit without noise. Both MI sit at 15–18% of the noiseless circuit, far below the positive branch of the decision matrix of the experiment doc."),

        new Confirmation(
            Name: "chiral_mirror_law",
            Date: "2026-04-25",
            Machine: "ibm_marrakesh",
            JobId: "k_partnership_marrakesh_20260425",
            Observable: "Bloch components of K-partner pair states",
            PredictedValue: "Chiral mirror identity from K=diag((-1)^l)",
            MeasuredValue: "site 0 <Z> mirror holds to 0.25 %; site 4 <Z> mirror breaks at 47 % and site purities at 3-19 %; Aer with the Marrakesh noise model holds to 0.04-0.11 %",
            HardwareData: "data/ibm_k_partnership_april2026/k_partnership_marrakesh_20260425_140913.json",
            ExperimentDoc: "experiments/hardware/CHIRAL_MIRROR_HARDWARE_PREDICTION.md",
            FrameworkPrimitive: "K_full chiral conjugation (Symmetry/ChiralK)",
            Description: "Chiral mirror law (K H K = -H with real H, partner trajectories related by K-conjugation and complex conjugation), " +
                "read retrospectively on the Marrakesh K-partnership data: it holds in simulation and at site 0, and breaks at site 4 on hardware. " +
                "The break tracks gate and preparation asymmetry; K commutes with every dephasing and T1 dissipator, so no rate profile can cause it."),

        new Confirmation(
            Name: "pi_protected_xiz_yzzy",
            Date: "2026-04-26",
            Machine: "ibm_marrakesh",
            JobId: "d7n3013aq2pc73a2a18g",
            Observable: "<X_0 I Z_2>",
            PredictedValue: "silent (≈0) for YZ+ZY under Z-dephasing: the X^⊗3 parity every Π²-even H from |+−+⟩ obeys, truly XX+YY included",
            MeasuredValue: "+0.134, −0.051, +0.042, +0.034 at t = 0.8, 1.4, 1.7, 2.2 (one basis, 4096 shots, σ ≈ 0.016)",
            HardwareData: "external (raw JSON not in repo; results documented inline in experiment doc)",
            ExperimentDoc: "review/EMERGING_QUESTIONS.md",
            FrameworkPrimitive: "pi_protected_observables",
            Description: "Hardware reading of ⟨X₀IZ₂⟩ on YZ+ZY (EQ-030), a string the cockpit census lists as silent. " +
                "Under Z-dephasing its zero is the X^⊗3 parity selection rule (H, |+−+⟩ and the Z dephasing keep X^⊗3, and X₀Z₂ reverses under it), shared by every Π²-even H from that start and lifted by T1; it does not single out the soft class (simulations/pi2_lens_and_t1_silence_gate.py G3). The first reading sits 8.6σ from zero, which neither the Z model nor Z + T1 produces (in the continuous model −0.001 at the simulator rate γ_T1 = 0.01 of the run and −0.004 at the calibration-derived 0.046): the X^⊗3 window open on a circuit the Z model leaves idle (YZ+ZY annihilates the start), here through a single-site ⟨Z₂⟩ = +0.153 that ⟨X₀⟩ = 0.89 carries into the product, the shape it has for YZ+ZY on Marrakesh [4, 5, 6] (data/ibm_f83_signature_april2026/README.md) and on Kingston (experiments/hardware/X3_WINDOW_HARDWARE_PREDICTION.md); the truly XX+YY opens it on the Snapshot D runs of that day in the two-site correlation ⟨X₀Z₂⟩ instead. The experiment doc, an event log, keeps the April reading.",
            QubitPath: new[] { 0, 1, 2 }),

        new Confirmation(
            Name: "marrakesh_transverse_y_field_detection",
            Date: "2026-04-29",
            Machine: "ibm_marrakesh",
            JobId: "d7ornigror3c73c0c6ug",
            Observable: "Z⊗N-Mirror max-violation between ρ_a=|+−+⟩ and ρ_b=|−+−⟩",
            PredictedValue:
                "h_y=0.05 → max_violation ≈ 0.18 (linear scaling 3.5·h_y); " +
                "h_x=0.05 → max_violation ≈ 0.004 (linear scaling 0.085·h_x); " +
                "clean stack → max_violation < 1e-3",
            MeasuredValue:
                "max_violation = 0.182 (worst Pauli: Z,Z), RMS = 0.087.",
            HardwareData: "data/ibm_zn_mirror_april2026/zn_mirror_ibm_marrakesh_20260429_102824.json",
            ExperimentDoc: "data/ibm_zn_mirror_april2026/README.md",
            FrameworkPrimitive: "chain.zn_mirror_diagnostic + zn_mirror_state",
            Description: "First hardware run of the Z⊗N-Mirror diagnostic, path [48,49,50]: the mirror breaks, 0.182 on Z,Z. In the model of the April prediction (continuous, logical frame) a static Y field h_y = 0.05 gives its largest violation over all 64 three-qubit strings on ZYZ (0.188) at t = 0.8, the time of the flight, and on Z,I and I,Z (0.176) at t = 1, the time of the scalings 3.5·h_y and 0.085·h_x in predicted_value, where the flight read 0.026 and 0.021. At t = 0.8, on the 15 measured strings, it gives at most 0.087 (on I,Z and Z,I) and exactly zero on Z,Z, Y,Z, Y,Y and Z,Y, the four largest readings: X⊗N keeps the chain, the dephasing and both starts and turns the field. An X field lights those four, at 0.002 for h_x = 0.05. " +
                "So the reading is not a static Y field in the logical frame, nor an X field of that size. In the circuits compiled again, a static detuning of 10 kHz on q0 gives a third of it on Z,Z, and T1 and ZZ far less; the clean-stack prediction is a generator-level model (simulations/zn_mirror_compiled_noise.py).",
            QubitPath: new[] { 48, 49, 50 }),

        new Confirmation(
            Name: "lebensader_skeleton_trace_decoupling",
            Date: "2026-04-26",
            Machine: "ibm_marrakesh",
            JobId: "d7n3013aq2pc73a2a18g + d7n3eqqt99kc73d34qtg",
            Observable: "Π-protected counts (skeleton) + θ-trajectory tails (trace)",
            PredictedValue:
                "Skeleton/trace decouple at N≥4, co-occur at N=3. " +
                "Under T1, XY+YX and IY+YI keep skeleton (drop ≤ 1) and trace (long θ-tail); YZ+ZY and XZ+ZX drop 28 and 29 strings and lose the trace (no tail).",
            MeasuredValue: "On hardware ⟨X₀IZ₂⟩ and the reduced (q0, q2) θ at t = 0.8, 1.4, 1.7, 2.2 for XY+YX, IY+YI and YZ+ZY (tables in the experiment doc); the census and its drop are simulated, not measured. Simulated: Pearson(drop, Δ∫θ) = +0.85; Bures velocity gives no third discriminator.",
            HardwareData: "external (raw JSON not in repo; tables of <X_0 I Z_2> per t and basis documented inline in experiment doc)",
            ExperimentDoc: "review/EMERGING_QUESTIONS.md",
            FrameworkPrimitive: "cockpit_panel: composes pi_protected_observables + θ-trajectory",
            Description:
                "Lebensader (EQ-030): the cockpit census of silent strings (skeleton) beside the θ-trajectory tail (trace). Under T1 the census keeps the silence complex conjugation carries, the reality window of experiments/hardware/REALITY_WINDOW_HARDWARE_PREDICTION.md: a purely imaginary H from a real start under real dissipators (Z dephasing, decay) holds every string with an odd number of Y at zero, so XY+YX (30 → 29) and IY+YI (37 → 37, every string with a Y, each site staying real) keep their skeleton, as do four hard pairs, " +
                "while the silence a flip carries (X^⊗3, X^⊗3·K) dies: XZ+ZX 30 → 1 (28 of its 30 carried by X^⊗3·K), the truly XX+YY 32 → 1 from |+−+⟩ but 30 → 29 from |+, −i, +⟩ (28 of them by Z₁·K), and YZ+ZY 56 → 28: it annihilates |+−+⟩ (experiments/hardware/X3_WINDOW_HARDWARE_PREDICTION.md), so under Z dephasing at equal rates ρ(t) is the dephased start and every string with a Y or Z stays silent, while T1 moves the state off the start and leaves the 28 of conjugation. The split belongs to a Hamiltonian and its start, not to the F87 class (simulations/pi2_lens_and_t1_silence_gate.py G2); the experiment doc, an event log, keeps the April reading.",
            QubitPath: new[] { 0, 1, 2 }),

        new Confirmation(
            Name: "block_cpsi_saturation_kingston_may2026",
            Date: "2026-05-08",
            Machine: "ibm_kingston",
            JobId: "d7ulfjdpa59c73b4rttg",
            Observable: "C_block(t) = Σ |ρ_{ab}|² over (popcount-0, popcount-1) on 2-qubit ρ from Dicke initial (|D_0⟩+|D_1⟩)/√2",
            PredictedValue:
                "Theorem 1: C_block(t=0) = 1/4 EXACTLY (universal Mandelbrot-cardioid ceiling). " +
                "Theorem 3 trajectory: C_block(t) = (1/4)·exp(-4γ·t) with γ = 1/(2·T2) for pure Z-dephasing. " +
                "From the 2026-05-08 calibration T2_min = 480 μs on q13–q14: γ_expected ≈ 1.04e-3 μs⁻¹.",
            MeasuredValue:
                "C_block(0) = 0.2205 = 88.2% of 1/4 (state-prep + tomography fidelity floor). " +
                "Trajectory at t ∈ {0, 120, 240, 360, 480} μs: {0.2205, 0.1023, 0.0458, 0.0166, 0.0074}. " +
                "Log-linear fit: γ_fit = 1.795e-3 μs⁻¹, R² = 0.9977. " +
                "T2_eff from C_block decay = 1/(2·γ_fit) = 278.5 μs vs calibrated T2_min = 480 μs (1.72× hardware speedup).",
            HardwareData: "data/ibm_block_cpsi_saturation_may2026/block_cpsi_saturation_hardware_ibm_kingston_20260508T032749Z.json",
            ExperimentDoc: "experiments/hardware/IBM_BLOCK_CPSI_SATURATION.md",
            FrameworkPrimitive:
                "BlockCoherenceContent.Compute + BlockCpsiClosedForm.At + IbmBlockCpsiHardwareTable (typed); " +
                "state-level Theorem 1 + Theorem 3 trajectory of PROOF_BLOCK_CPSI_QUARTER",
            Description:
                "Direct hardware confirmation of the universal-Mandelbrot-cardioid 1/4 ceiling on the (popcount-0, popcount-1) coherence block " +
                "of a 2-qubit ρ. Initial state (|D_0⟩+|D_1⟩)/√2 saturates Theorem 1 at 88.2% of the 1/4 ceiling on Kingston q13–q14. " +
                "The Theorem-3 closed-form trajectory C_block(t) = (1/4)·exp(-4γ·t) fits the 5 t-points with R² = 0.9977 (pristine log-linear decay). " +
                "Fitted γ_fit = 1.795e-3 μs⁻¹ corresponds to T2_eff = 278.5 μs from the C_block decay alone, vs T2_min = 480 μs from the morning calibration; " +
                "the block fades 1.72× faster than that T2 says. The rate is the slope of a fit with a free intercept, so a preparation or readout error that scales all five points alike cannot account for it; what does is open. " +
                "First Tier-2-Verified hardware anchor for the Mandelbrot 1/4 boundary on a state engineered to sit on it.",
            QubitPath: new[] { 13, 14 }),

        new Confirmation(
            Name: "f83_pi2_class_signature_marrakesh",
            Date: "2026-04-30",
            Machine: "ibm_marrakesh",
            JobId: "d7pol1e7g7gs73cf7j90",
            Observable: "Per-category 2-qubit Pauli expectations (q0=4, q2=6) for four Hamiltonians, one per F87 Π²-class (XX+YY, XY+YX, YZ+ZY, XY+YZ)",
            PredictedValue:
                "Trotter+γ_Z patterns at the path-fit γ_Z_eff: pi2_odd_pure ⟨X₀Z₂⟩, pi2_even_nontruly ⟨X₀X₂⟩, mixed ⟨Z₀X₂⟩, truly ⟨Y₀Z₂⟩. " +
                "F83 anti-fractions = {1/2, 0, 1/6} structurally (closed form on H letters, a property of M against Π that the run does not measure).",
            MeasuredValue:
                "Each Hamiltonian shows its fingerprint Pauli (YZ+ZY annihilates the start, so its ⟨X₀X₂⟩ is the dephased start, e^(−4γt) = 0.91 at γ_Z = 0.03): " +
                "pi2_odd_pure ⟨X₀Z₂⟩=-0.849, pi2_even_nontruly ⟨X₀X₂⟩=+0.919, mixed ⟨Z₀X₂⟩=-0.721, truly ⟨Y₀Z₂⟩=+0.670. " +
                "Each Hamiltonian is separated from the other three at 21σ or more (σ of a difference of two readings) by at least one Pauli at 4096 shots (the mixed one by ⟨Z₀⟩; its ⟨Z₀X₂⟩ sits 7σ from that of XY+YX). Path-fit γ_Z_eff = 0.03. " +
                "With the prediction run in the hardware circuit's Trotter order (bond loop outside the term loop), per-Hamiltonian RMS residual over 7 Paulis is 0.036 / 0.014 / 0.012 / 0.024 (pi2_odd / pi2_even / truly / mixed); " +
                "the ⟨Y,Z⟩/⟨Z,Y⟩ asymmetry on truly (+0.670/+0.185) is the circuit order's (predicted +0.659/+0.192), and truly ⟨Z,Z⟩ = +0.215 sits on the prediction (+0.231); the T1-sensitive window, truly single-site ⟨Z₀⟩/⟨Z₂⟩ (zero in any Z-only model by X^⊗3 symmetry), reads +0.043/+0.012, below 3σ; the same window on pi2_even_nontruly reads ⟨Z₂⟩ = +0.063 (4.0σ) with ⟨Y₀⟩, ⟨Y₂⟩ near 3σ, not calibration-scale σ⁻, cause unknown. " +
                "Calibration score of the chosen path: 0.0162 of 223.",
            HardwareData: "data/ibm_f83_signature_april2026/f83_signature_ibm_marrakesh_20260430_190035.json",
            ExperimentDoc: "data/ibm_f83_signature_april2026/README.md",
            FrameworkPrimitive: "classify_pauli_pair + predict_pi_decomposition (F83 anti-fraction closed form); analysis simulations/f83_gamma_z_sweep.py and simulations/f83_hy_field_check.py",
            Description:
                "F83 four-Hamiltonian fingerprint test on path [4,5,6], one Hamiltonian per F87 Π²-class. Each is separated from the other three at 21σ or more (σ of a difference of two readings) by at least one Pauli observable; the run tells four Hamiltonians apart, not the classes: XY+YX is the truly XX+YY with the middle qubit turned by (X+Y)/√2 (experiments/hardware/MARRAKESH_THREE_LAYERS.md), and S on every site carries YZ+ZY onto −(XZ+ZX), a Π²-odd pair whose F83 anti-fraction is 1/2, both frames keeping the Z-dephasing (simulations/soft_frame_turn_gate.py G3, simulations/pi2_lens_and_t1_silence_gate.py G5). " +
                "γ_Z_eff differs between the two runs (0.03 on [4,5,6] on 2026-04-30 vs 0.10 on [48,49,50] on 2026-04-26), a factor of about three not yet explained; effective dephasing absorbs coherent gate errors, idle decoherence, and crosstalk.",
            QubitPath: new[] { 4, 5, 6 }),

        new Confirmation(
            Name: "regime_uniformity_kingston_uniform_quantum",
            Date: "2026-05-05",
            Machine: "ibm_kingston",
            JobId: "d7sqjpiudops73976960",
            Observable: "F88b-Lens Π²-odd-memory of the four F83 Hamiltonians on a uniform-quantum chain",
            PredictedValue:
                "regime-uniformity hypothesis: a uniform-quantum chain's truly-baseline should be near a uniform-classical chain's, both well below the regime-mixed value 0.0297 (Marrakesh [0,1,2] framework_snapshots). " +
                "The Π²-odd memory of XY+YX should remain hardware-substrate-independent at ~0.74.",
            MeasuredValue:
                "truly = 0.0022, pi2_odd_pure (XY+YX) = 0.7409, pi2_even_nontruly (YZ+ZY) = 0.0046, mixed (XY+YZ) = 0.6220; the two Π²-even Hamiltonians, truly and soft alike, read near zero, the lens reading the Π² parity of H, not the F87 class (at equal rates YZ+ZY leaves the start in place, so there its zero comes without dynamics). " +
                "truly is 1.67× the uniform-classical Marrakesh [48,49,50] soft_break run (0.0013, the same runner script). The 13.3× against the regime-mixed Marrakesh [0,1,2] (0.0297) and the 22.1× between the two Marrakesh rows each pair a soft_break run with a framework_snapshots run, and the same-day repeats put the script difference, not the path, behind most of that factor: within framework_snapshots, minutes apart, mixed [0,1,2] reads 1.64× uniform [48,49,50] (0.0190 against 0.0116). XY+YX sits 3.1% from the Marrakesh value 0.7646.",
            HardwareData: "data/ibm_soft_break_april2026/soft_break_ibm_kingston_20260505_102806.json",
            ExperimentDoc: "simulations/f88b_lens_ibm_kingston_uniform_quantum.py",
            FrameworkPrimitive: "F88b-Lens (kernel projection + Π²-odd Pauli enumeration on reduced 2-qubit ρ)",
            Description:
                "The four F83 Hamiltonians on a uniform-quantum CZ-coupled triple. Path [43, 56, 63] on Kingston, all three qubits classified PulseStable across the 91-day biography window (r mean 0.10 / 0.09 / 0.10, below R* on 91 / 91 / 90 days). " +
                "The run was flown to test the regime-uniformity hypothesis, that a band-mixed path reads a dirtier truly-baseline than a uniform one, and the data do not support it: the order-of-magnitude contrast it rested on is mostly a contrast between two runner scripts: within one script the two band compositions differ 1.64×. Every soft_break run reads clean, on uniform paths on either side of R* and on two chips (Marrakesh [48,49,50] 0.0013, job d7mjnjjaq2pc73a1pk4g, 2026-04-26; Marrakesh [4,5,6] 0.0017, job d7pol1e7g7gs73cf7j90, 2026-04-30; this run 0.0022), and every framework_snapshots run on Marrakesh reads above all of them, whatever the band: uniform [48,49,50] 0.0116 (job d7ml4i2t99kc73d2lek0), mixed [0,1,2] 0.0190 (job d7ml9kc3g2mc7392k9p0, the same script eleven minutes later) and 0.0297 (job d7mt7jbaq2pc73a24220, the same day). Within the one script the mixed path reads 1.64× the uniform one, while the uniform path [48,49,50] reads 8.6× apart between the two scripts on one day and the mixed path 1.57× apart between two runs of one script; the 13.3× and 22.1× quotients pair a soft_break row with a framework_snapshots row and do not isolate the path. R* is a purity-proxy threshold rather than a physical phase boundary, and the nearest calibration (2026-04-25) singles out no culprit: the mixed path is worse on T2 (Q0 41 μs, which is what puts it below R*), not worse on CZ (0.0021, 0.0010 against 0.0088, 0.0041), and not uniformly worse on readout (0.95%, 1.32% against 5.85%, 0.90% on the two sites the lens reads). A band effect, if any, would need several paths of each composition in one job, under one script, each run more than once. Two findings stand on this single 39-second billed run by themselves: the four F83 fingerprints reproduced on a second backend; the Π²-odd memory of XY+YX reproduced on two Heron-r2 chips, 0.7409 vs 0.7646.",
            QubitPath: new[] { 43, 56, 63 }),

        new Confirmation(
            Name: "f95_angle_steering_kingston_may2026",
            Date: "2026-05-16",
            Machine: "ibm_kingston",
            JobId: "bxyj5yd4j + bzklqwt7f",
            Observable: "arg(CΨ_com(t)) where |CΨ_com| first falls through 1/4, under deliberate RZ phase injection at rate Ω (two Ω values: 0.13 and 0.25 rad/μs; per-Ω mapping in MeasuredValue)",
            PredictedValue:
                "The complex-CΨ phase arg(CΨ_com), which shares the square-root form of F95 in its arc length but is not the F95 angle θ, is actively steerable via per-chunk RZ(Ω·Δt) injection on the bra-ket Hermitian off-diagonal. " +
                "Lindblad+RZ model with γ_per_us = 1/(2·T2_min) from the backend calibration predicts arg(CΨ_com) at the measured crossing time. " +
                "Pair A_mid [82,83] γ = 1/(2·T2_min) = 3.36e-3 μs⁻¹ (T2_min = 148.7 μs); Pair B_high [13,14] γ = 1/(2·T2_min) = 1.90e-3 μs⁻¹ (T2_min = 263.7 μs).",
            MeasuredValue:
                "Pair A_mid [82,83] Ω=0.13: t_cross = 1.395 μs, arg_measured = -84.70°, arg_predicted = -100.39°, residual = +15.69°. " +
                "Pair A_mid [82,83] Ω=0.25: t_cross = 1.242 μs, arg_measured = -98.64°, arg_predicted = -107.79°, residual = +9.15°. " +
                "Pair B_high [13,14] Ω=0.25: t_cross = 2.814 μs, arg_measured = -123.50°, arg_predicted = -130.31°, residual = +6.81°. " +
                "(Pair B_high Ω=0.13 produced no magnitude crossing in the delay window: its first sample, at t = 1.86 μs, read |CΨ_com| = 0.245, within shot noise of 1/4 like the first samples of the three that crossed (0.253 to 0.256), so the window opened at the threshold.) " +
                "Residuals shrink as Ω increases (15.7° → 9.1° at Ω 0.13 → 0.25 on Pair A_mid); what the residual carries is read in the data README.",
            HardwareData: "data/ibm_f95_angle_steering_may2026/cusp_complex_phase_hardware_ibm_kingston_omega0.{130,250}_20260516_*.json (+ matching PNGs and partial-run JSONs; see README.md in that directory for details)",
            ExperimentDoc: "experiments/crossing/CPSI_COMPLEX_PLANE.md (conceptual predecessor; F95 closed form derived 2026-05-16 same day)",
            FrameworkPrimitive: "complex CΨ_com signed-sum-of-off-diagonals extension (the steered phase arg(CΨ_com)) + " +
                "F25 Lindblad CΨ trajectory + F95AngleAtQuadraticZero (θ(c;b) = arctan(√(c/b² − 1)), " +
                "finite b>0; the square-root form the dwell arc length shares)",
            Description:
                "Hardware phase response of the complex-CΨ angle arg(CΨ_com), which shares the square-root form of F95 in its dwell arc length but is not the θ of F95 itself (experiments/crossing/CPSI_COMPLEX_PLANE.md), to per-chunk RZ(Ω·Δt) injection on one qubit of each Bell-like pair on IBM Kingston. " +
                "Two Ω values (0.13 and 0.25 rad/μs) on two qubit pairs (A_mid mid-T2 [82,83], B_high high-T2 [13,14]) in 14 minutes total billed QPU. " +
                "All four conditions sat at |CΨ_com| ≈ 1/4 by their first sample (0.245 to 0.256, within shot noise of 1/4), where the run model predicted the crossing at 10.8 and 18.6 μs; three were read as crossings inside the first delay interval. " +
                "The listed arg_predicted is φ₀ − Ω·t_cross at the MEASURED crossing time, so the residuals (6.8° to 15.7°) compare the read phase with the injected phase and contain no γ. " +
                "In the Bell coherence |00⟩⟨11| the difference between the two Ω runs is 1.04 and 1.00 times the injected one, each run turning slower than its injection against the Z detuning of the chip itself, nearly the values experiments/hardware/F113_T1_EXTRACTION_KINGSTON.md reads off this data. " +
                "What the residuals carry is read in data/ibm_f95_angle_steering_may2026/README.md.",
            QubitPath: new[] { 82, 83 }),

        new Confirmation(
            Name: "gamma0_off_the_lever_kingston_may2026",
            Date: "2026-05-29",
            Machine: "ibm_kingston",
            JobId: "d8ce8l38ch0s738uorjg",
            Observable: "Transfer T(t) = P(qubit 1 excited) from |10⟩ under exchange H = J·(XX+YY)/2 + idle Z-dephasing, scanned over J (the only lever)",
            PredictedValue:
                "The separate ideal two-site model with γ₀=0.05 predicts loss of transfer overshoot near J=γ₀. " +
                "The four-point hardware scan can test only whether the finite-time transfer maximum lies above or below 1/2; it cannot identify γ₀ or certify critical damping.",
            MeasuredValue:
                "q13-q14, J ∈ {0.05, 0.1, 0.2, 0.4}: max T = {0.335, 0.563, 0.703, 0.779}. " +
                "Coherent swing (overshoot past ½) present for J ≥ 0.1, absent for J = 0.05 (creeps to 0.335). " +
                "First transfer peak at step ∝ 1/J (the H-clock frequency tracks J). " +
                "The finite grid brackets the observed overshoot change between J=0.05 and 0.1; gate, idle, readout, and finite-time effects are not separated.",
            HardwareData: "external (AIEvolution.UI/experiments/ibm_quantum_tomography/results/q_jscan_hardware_ibm_kingston_20260529_025757.json)",
            ExperimentDoc: "experiments/hardware/GAMMA0_IS_ALWAYS_THERE.md",
            FrameworkPrimitive: "q_basic_jscan.py ideal-model comparator + run_q_jscan.py external finite-grid hardware scan",
            Description:
                "Finite-grid transfer-overshoot observation under a J scan. It brackets an effective response change between J=0.05 and 0.1, but does not isolate a local Z-dephasing rate, calibrate UniversalCarrierClaim.DefaultGammaZero, certify critical damping, or anchor the F86 Q-peak. " +
                "The name is a historical locator for the lever experiment, not a direct carrier measurement.",
            QubitPath: new[] { 13, 14 }),

        new Confirmation(
            Name: "ibm_ep_onset_may2026",
            Date: "2026-05-31",
            Machine: "ibm_kingston",
            JobId: "d8dr7dfd0j8c73f4man0 (Part A, finite-time population trajectory) + d8drjbfd0j8c73f4mobg (Part B, historical 'EP onset' runner label)",
            Observable:
                "Per-site populations ⟨n_l⟩ of a single-excitation walk on a 3-site chain (q13-q14-q15, Z-basis, no tomography); " +
                "Part B revival = max ⟨n_0⟩ for t ≥ 2 μs under injected random-Z-twirl dephasing. The runner labels " +
                "Q_label = J/Γ over {0.5, 1, 1.5, 2.5, 5, 20}, where coherences decay as exp(−Γt).",
            PredictedValue:
                "SE-walk population handover reading: the finite-time revival remains near the 1/N = 1/3 reference level through Q_label=1.5 and is larger at Q_label=2.5. " +
                "The spectral transition of the walk is not at this handover: the one-excitation (1,1) block of the continuous model has a single EP at Q > 0, the coherence horizon Q*(3) = √2 in the Lindblad book (CoherenceHorizonClaim), i.e. Q_label = 1/√2 ≈ 0.71, between the two lowest flown points. " +
                "Twirl simulation (K=16 random-phase instances, seed 12345 shared with the hardware run): revival 0.28 → 0.84 across the same Q scan. " +
                "Separate ideal-model theorem: with number conservation, positive dephasing, and connected hopping, the one-excitation sector relaxes asymptotically to its uniform 1/N stationary state; Part A hardware does not test that asymptote.",
            MeasuredValue:
                "Q_label = {0.5, 1, 1.5, 2.5, 5, 20}; Q_Lindblad = 2 Q_label = {1, 2, 3, 5, 10, 40}; " +
                "revival = {0.2978515625, 0.3623809814453125, 0.34356689453125, 0.4898834228515625, 0.560699462890625, 0.70330810546875}. The sampled population handover is bracketed by Q_label=1.5→2.5, equivalently Q_Lindblad=3→5. " +
                "Part A finite-time marginals 0.339 / 0.426 / 0.338 at 20 μs (sum 1.103; no readout/leakage correction or asymptotic claim). " +
                "At Q_label=20 the measured revival 0.703 is below the K=16 twirl-simulation value 0.842 (raw 0.8417853730254796); that discrepancy is consistent with accumulated circuit/gate cost, but the stored record has no calibrated error model that assigns a unique cause.",
            HardwareData:
                "data/ibm_ep_onset_may2026/ (Part A ep_onset_hardware_ibm_kingston_20260531_060943.json, " +
                "Part B ep_onset_hardware_ep_ibm_kingston_20260531_064022.json + same-day simulate JSONs)",
            ExperimentDoc: "experiments/spectral/THE_FLOW_BETWEEN_TWO_SINGULARITIES.md",
            FrameworkPrimitive:
                "CoherenceHorizonClaim (the (1,1)-block EP of the walk, Q*(3) = √2, inspect --root horizon) + EpCharacterWitness (inspect --root epcharacter, DEFECTIVE) + EpField hardware node (inspect --axis ep), with the hardware curve converted from the runner's coherence-rate labels to canonical Lindblad Q",
            Description:
                "The single-excitation-walk population handover is a real-chip population-only observation. " +
                "Part A (job d8dr7dfd0j8c73f4man0) records finite-time site-to-site sloshing and a site-0 revival that falls from 0.84 to 0.43 over 15 μs. " +
                "Its three Z-basis marginals move closer together by 20 μs, but they are not a normalized one-excitation distribution and do not certify convergence or an asymptotic fixed point. " +
                "Part B (job d8drjbfd0j8c73f4mobg) injects dephasing via a random-Z twirl (K=16 instances; the RZ gates are virtual on IBM, so the injection is error-free) " +
                "to scan Q_label = J/Γ. Its random-phase variance σ²=2Γdt gives coherence decay exp(−Γt), whereas the repository Lindblad jump √γ Z gives exp(−2γt). Thus γ=Γ/2 and Q_Lindblad = 2 Q_label. " +
                "The observed bracket Q_label=1.5→2.5 is therefore Q_Lindblad=3→5. It is a population handover, and it is not a spectral event. " +
                "In the continuous model of the flown walk (H = (J/2)Σ(XX+YY), J = 1.5 rad/μs, jump √γ Z on every site, γ = Γ/2) the one-excitation (1,1) block has exactly one EP at Q > 0: the coherence horizon Q*(3) = √2, λ* = −2γ, algebraic multiplicity 2 and geometric 1 by exact rank (simulations/spectral/the_flow_endpoints.py; CoherenceHorizonClaim, Tier1Derived; EpCharacterWitness reads it DEFECTIVE). In runner labels that is Q_label ≈ 0.71, between the flown 0.5 and 1.0, below the bracket. " +
                "The bracket is a probe-time crossover of the revival amplitude, and the flown circuit places it: the flown Trotter map (dt = 0.5 μs, Jdt = 0.75, the twirl replaced by its exact channel average), which is not the continuous model at the low end (Γdt = 1.5 at Q_label = 0.5), gives revival 0.372 → 0.453 across Q_label 1.5 → 2.5, crossing 0.45 inside the bracket, and its statistic n₀ > 0.45 at every larger Q sets in at Q_Lindblad = 4.94, 9.88, 14.82 when read at 3, 6, 9 μs; the continuous model shows the same drift at the k-th coherent return t_k = k·2π/(√2 J) (Q_Lindblad ≈ 5.65, 10.96, 16.34, the first just above the flown bracket). So the handover moves with the probe time while the EP stays at √2. The slowest mode of the Trotter map itself turns oscillatory at Q_label ≈ 0.359, below every flown point. The populations themselves measured no damping regime, coalescence, or Jordan structure. " +
                "The F86a coherence-block 'real-axis EP' this entry formerly cited was retracted 2026-06-21 (genuine non-normality near Q_peak, large but finite Petermann); that retraction's 'no real-axis defective EP' was itself corrected 2026-07-07, F89 locates a real-axis defective seed on the full block (PROOF_F86A section The real-axis EP). This hardware entry depends on neither reading: it measures only the finite-time SE-walk population handover, not the (n,n+1)-block EP. " +
                "The faster hardware envelope than the T1/T2-only simulation is consistent with accumulated circuit/gate cost; without a gate/readout/leakage error model it is not an exclusive causal identification. " +
                "This table is the hardware node of EpField (Diagnostics/Foundation/EpField.cs) and the overlay in simulations/ep_transition.py.",
            QubitPath: new[] { 13, 14, 15 }),

        new Confirmation(
            Name: "f120_moment_tower_kingston_june2026",
            Date: "2026-06-11",
            Machine: "ibm_kingston",
            JobId: "d8l6c7rqv2lc73863acg (Arm A) + d8l6c832d42s73cb16a0 (Arm B) + d8l6h03nn5bs738rmrug (standard-T1 arbiter)",
            Observable:
                "Energy-moment slopes d/dt⟨H_p^j⟩ from the maximally mixed state (8-basis-state average) under pure idle; " +
                "H_p = X₀+X₀Z₁+0.7·X₁X₂ (rung-2 witness, H_p² = 2.49·I+2·Z₁+1.4·XXX exact, tower t₁ ≡ 0, t₂ = [0,16,0]); " +
                "qubits q149/q13/q9, NO two-qubit gates, dynamical decoupling disabled, τ ∈ {0..150} μs, two arms permuting the middle qubit",
            PredictedValue:
                "Rung-1 null: slope⟨H_p⟩ = 0 at all τ (t₁ ≡ 0; evolution-blind, robust against all Z-flavored idle parasitics). " +
                "Rung 2 fires: slope⟨H_p²⟩ = 2·Δγ_mid (t₂ fires at the middle site only); row identity ⟨H_p²⟩ = 2.49 + 2⟨Z₁⟩ + 1.4⟨XXX⟩; " +
                "site tracking across arms. Rates-from-calibration Δγ_l = 1/T1_l was the textbook noise-model assumption (the layer the chip declined).",
            MeasuredValue:
                "Double null HELD: slope⟨H⟩ = +2.4e-4/μs (z = +1.47, Arm A) and −6.8e-6/μs (z = −0.04, Arm B). " +
                "The row identity holds by construction (the analysis file derives ⟨H_p²⟩ from it), so it is not a check; " +
                "what the data give is the X-string staying dark, |⟨XXX⟩| ≤ 0.019. " +
                "Per-qubit pump slopes (Arm A / B, per μs): q149 2.327e-3 / 2.193e-3, q13 3.029e-3 / 3.090e-3, q9 5.794e-3 / 5.779e-3 " +
                "(cross-arm reproducibility 5.7% / 1.9% / 0.3%). Arbiter standard T1: q149 424.6, q13 430.3, q9 99.9 μs. " +
                "IN-SITU model test (prep-conditioned split of the same circuits; bound ⟺ s₀ ≤ 0): pump/Γ = 0.972-0.979 (q149), " +
                "0.965-0.966 (q13), 0.994-0.996 (q9): the bound HOLDS everywhere in-situ; the 0.4-3.5% margins have half reading the per-qubit thermal " +
                "population (q13 1.7%, q149 1.1-1.4%, q9 0.2-0.3%). CORRECTED SAME DAY: the first reading (q13 violates pump ≤ Γ at " +
                "4-6σ) compared the run against the 16-minutes-later arbiter and was an EPOCH ARTIFACT: T1 telegraphs on minute scale " +
                "(q13 ~315 μs in-run vs 430 at the arbiter; q9 ~172 vs ~75-100; q149 stable across the morning epochs). " +
                "Re-analysis: simulations/f120_prep_split_reanalysis.py. TELEGRAPH CHASE (10:02Z, job d8l8f7r2d42s73cb3q7g, " +
                "16 self-arbitrating blocks): within-job Γ flat at the shot-noise floor (no switch in 75 s), s₀ ≤ 0 in 47/48 " +
                "block-cells; across the day EVERY qubit moved, including the stable control (q149 430 → ~285 μs; q13 in a third " +
                "state ~200 μs; q9 ~108). Verdict: q13 was never special, the device T1 landscape breathes everywhere by 1.2-1.4x in-situ against in-situ " +
                "on minute-to-hour scales, the two-level model holds within any ~minute window; the hidden variable was time.",
            HardwareData:
                "data/ibm_moment_tower_june2026/ (moment_tower_hardware_ibm_kingston_20260611T073908Z.json, " +
                "t1_arbiter_20260611T075540Z.json, the 06:33Z calibration snapshot)",
            ExperimentDoc: "experiments/hardware/F120_MOMENT_TOWER_KINGSTON.md",
            FrameworkPrimitive:
                "moment_tower + predict_pump_slope + f113_bridge_asymmetry_from_slope (framework diagnostics f120_moment_tower, " +
                "called by the pipeline script run_moment_tower.py at startup, which lives in the external AIEvolution pipeline and not in this repository); MomentTowerPumpChannelClaim (Core/Symmetry); " +
                "PROOF_MOMENT_TOWER_PUMP_CHANNEL",
            Description:
                "F120's first hardware reading, the cleanest protocol ever sent to a QPU from this project: not one entangling gate " +
                "(X-gate preparation of all 8 basis states = exact I/d, pure idle as evolution, single-qubit basis rotations to read). " +
                "The structural law confirmed: the first energy-moment rung stays silent (the double null) while the second fires as " +
                "exactly twice the middle qubit's pump curve with the X-string dark, the first nonzero rung read from hardware is 2, the firing follows " +
                "the middle-qubit identity across arms, and the per-qubit pump rates reproduce across arms to 0.3-5.7%. " +
                "The rate layer told a two-act story: the first reading (q13 violates pump ≤ Γ) was corrected the same day by the " +
                "prep-conditioned re-analysis — the 8-basis-state preparation contains the |0⟩- and |1⟩-branches, so pump AND Γ come " +
                "from the same circuits, epoch-matched, and the bound holds everywhere in-situ (worst 0.996) with margins whose HALF reads the " +
                "per-qubit thermal population. What the cross-epoch comparison had actually detected is minute-scale T1 telegraphing on " +
                "q13 (~315 ↔ 430 μs) and q9 (~172 ↔ ~75-100 μs), once visible inside a single arm. Two lessons banked: the protocol is " +
                "self-arbitrating (pump, Γ, γ↑ from one circuit set; the in-situ model test is s₀ ≤ 0), and the hardness rung of a " +
                "programmed Hamiltonian is now a quantity a chip measures about itself by decaying.",
            QubitPath: new[] { 149, 13, 9 }),

        new Confirmation(
            Name: "gamma_0_marrakesh_calibration",
            Date: "2026-04-29",
            Machine: "ibm_marrakesh",
            JobId: "d7mjnjjaq2pc73a1pk4g",
            Observable: "<X_0 Z_2> for 3 Pauli-pair Hamiltonians (truly XX+YY, soft XY+YX, hard XX+XY)",
            PredictedValue:
                "continuous-equivalent γ_Z ≈ 0.05 (continuous Lindblad fit); " +
                "Trotter-modeled γ_Z ≈ 0.1 (the same 0.1 the framework idealized prediction used)",
            MeasuredValue:
                "best-fit γ_Z = 0.05 (sweep over [0.01, 0.15] with 71 points), total residual² = 6.4e-4 across 3 Hamiltonians (continuous Lindblad, no Trotter modeling). " +
                "When Trotter n=3 is modeled, the same data fits γ_Z = 0.1 exactly via Δ matching to 0.0014.",
            HardwareData: "data/ibm_soft_break_april2026/soft_break_ibm_marrakesh_20260426_001101.json",
            ExperimentDoc: "data/ibm_soft_break_april2026/README.md",
            FrameworkPrimitive: "ChainSystem.propagate_with_hardware_noise + 2D fit (continuous Lindblad)",
            Description:
                "Continuous-Lindblad fit of γ_Z against Marrakesh ⟨X₀Z₂⟩ data converges to 0.05, which absorbs the Trotter n=3 discretization into a lower effective γ_Z. " +
                "The 2026-04-30 follow-up showed a Trotter-modeled fit returns γ_Z = 0.1 with Δ-matching to 0.0014, so the original framework-idealized γ_Z = 0.1 was correct (not 2× too high). " +
                "The two values 0.05 (continuous) and 0.1 (Trotter) are the same data through two physics models; T1 contributes negligibly in either.",
            QubitPath: new[] { 48, 49, 50 }),

        new Confirmation(
            Name: "d_zero_sector_trichotomy_marrakesh",
            Date: "2026-05-01",
            Machine: "ibm_marrakesh",
            JobId: "d7mjnjjaq2pc73a1pk4g",
            Observable: "⟨n⟩ on (q0, q2) reduced state, from Z-basis ZZ counts only",
            PredictedValue:
                "mean_n {truly_XXYY, soft_XYYX, hard_XXXY} = {1.0000, 1.2786, 0.8752} at γ_Z=0.1, t=0.8; " +
                "spread relative to truly: soft = +0.2786, hard = -0.1248.",
            MeasuredValue:
                "mean_n {truly, soft, hard} = {1.0098, 1.2673, 0.9082}; " +
                "spread relative to truly: soft = +0.2576, hard = -0.1016; max per-case deviation in mean_n = 0.0330 (~3% relative). The three Hamiltonians separated by ≥0.10 in ⟨n⟩.",
            HardwareData: "data/ibm_soft_break_april2026/soft_break_ibm_marrakesh_20260426_001101.json",
            ExperimentDoc: "data/ibm_soft_break_april2026/README.md",
            FrameworkPrimitive: "sector_populations (d_zero diagnostic)",
            Description:
                "Z-basis reading of the 2026-04-26 palindrome_trichotomy run: ⟨n⟩ on the (q0,q2) reduced state of |+−+⟩ from the ZZ counts alone, predicted for the three Hamiltonians and matched to 0.033. " +
                "The value does not read the F87 class: the soft value is the truly value from |+,−i,+⟩ (XY+YX is XX+YY with q1 turned by (X+Y)/√2, which leaves q0 and q2 alone), " +
                "and in that frame the total excitation is conserved and moves from the middle qubit to the ends. See simulations/d_zero_trichotomy_marrakesh.py.",
            QubitPath: new[] { 48, 49, 50 }),

        // --- Torino calibration-era runs (Feb-Mar 2026), registered 2026-06-18 ---
        // These predate the systematic April-June campaign and have no recorded IBM
        // job_id (only data-file timestamps). The first two share the Feb-9 q52 run.
        new Confirmation(
            Name: "cpsi_quarter_crossing_torino_feb2026",
            Date: "2026-02-09",
            Machine: "ibm_torino",
            JobId: "tomography_ibm_torino_20260209_131521 (data-file timestamp; no IBM job_id recorded for the Torino calibration-era runs)",
            Observable: "CΨ(t) = Tr(ρ²)·L₁/(d−1) for |+⟩ under free decoherence; crossing time t* of the CΨ = ¼ boundary",
            PredictedValue:
                "t*/T₂* = 0.950 (generalized, r = T₂*/T₁ = 0.500 from T₂*(FID) = 110.7 μs of this record and T₁ = 221.2 μs); " +
                "0.858 in the pure-dephasing limit (x³+x = ½)",
            MeasuredValue:
                "t* = 114.7 μs, t*/T₂* = 1.036 (9.1% above the generalized prediction on the same T₂*); CΨ(0) = 0.885; late purity 0.740 (mean of the last five samples, 746–895 μs, still rising; not an asymptote). " +
                "Qubit 52: T1 = 221.2 μs, T2_echo = 298.2 μs, T2*(FID) = 110.7 μs",
            HardwareData: "data/ibm_tomography_feb2026/tomography_ibm_torino_20260209_131521.json",
            ExperimentDoc: "experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md",
            FrameworkPrimitive: "F24 closed-form CΨ(t) + the CΨ = ¼ fold (K_fold dose)",
            Description:
                "The first CΨ = ¼ crossing ever seen on hardware, found in IBM Torino single-qubit calibration tomography " +
                "(Heron r1, q52, 2026-02-09), predating the systematic April-June 2026 campaign. A QUALITATIVE confirmation that " +
                "the ¼ fold is real on a physical device, not a precision match: t*/T₂* = 1.036 = 114.7/110.7 sits 9% above the generalized " +
                "prediction 0.950 on the same T₂*, and the offset moves with the T₂* fit (9.7% on the all-samples fit, 110.1 μs); the " +
                "run was a calibration tomography, not a purpose-built sweep. No IBM " +
                "job_id was recorded for the Torino-era runs; the data-file timestamp is the locator.",
            QubitPath: new[] { 52 }),

        new Confirmation(
            Name: "absorption_theorem_ratio_torino",
            Date: "2026-04-04",
            Machine: "ibm_torino",
            JobId: "tomography_ibm_torino_20260209_131521 (data-file timestamp; analysis 2026-04-04 of the 2026-02-09 q52 run; no IBM job_id recorded)",
            Observable: "Re(λ) / (−2γ⟨n_XY⟩), the excess coherence-decay ratio; effective ⟨n_XY⟩",
            PredictedValue:
                "ratio = 1 (Absorption Theorem: Re(λ) = −2γ⟨n_XY⟩, with ⟨n_XY⟩ = 1 for single-qubit coherence); at N = 1 γ* is " +
                "fitted from the same coherence envelope, so the ratio is 1 by construction up to the T1 each side subtracts",
            MeasuredValue:
                "ratio = 1.03 on the T2* baseline: excess α = 0.006960 μs⁻¹ vs 2γ* = 0.006771 μs⁻¹. The 3% is the gap between " +
                "the two T1 values the sides subtract, 1.03 = [1/110.7 − 1/(2·241.4)] / [1/110.7 − 1/(2·221.2)] (population-fit " +
                "T1 in the excess, calibration T1 in 2γ*), exactly 1 with one T1 on both sides. A 2.8% slow tail at the resolution " +
                "limit, whose static late direction has equal X and Y parts, the pattern of a measurement (SPAM) offset " +
                "(experiments/hardware/FIXED_POINT_SHADOW.md). (The " +
                "6.37 figure quoted elsewhere used the wrong T2_echo baseline.)",
            HardwareData: "data/ibm_tomography_feb2026/tomography_ibm_torino_20260209_131521.json",
            ExperimentDoc: "experiments/hardware/IBM_ABSORPTION_THEOREM.md",
            FrameworkPrimitive: "Absorption Theorem Re(λ) = −2γ⟨n_XY⟩ (PROOF_ABSORPTION_THEOREM); simulations/ibm_absorption_theorem.py",
            Description:
                "Retrospective Absorption-Theorem reading of the same 2026-02-09 Torino q52 tomography run (analysis 2026-04-04): " +
                "the consistency of two fits to one decay, not a test of the rate ladder. At N = 1 the coherence excess matches " +
                "2γ* as it must, since γ* is read off the same envelope (AbsorptionTheoremClaim, PROOF_ABSORPTION_THEOREM §3); " +
                "the content of the theorem beyond one site, additivity of the site rates, needs N ≥ 2, and no registered ratio " +
                "with an error bar reads it. Predates the systematic registry campaign; shares the Feb-9 q52 data with " +
                "cpsi_quarter_crossing_torino_feb2026.",
            QubitPath: new[] { 52 }),

        new Confirmation(
            Name: "cpsi_quarter_crossing_torino_q80_mar2026",
            Date: "2026-03-18",
            Machine: "ibm_torino",
            JobId: "palindrome_ibm_torino_20260318_191348 (data-file timestamp; no IBM job_id recorded)",
            Observable: "CΨ = ¼ crossing time t* (8-point single-qubit tomography, q80 the \"permanent crosser\" of Run 3)",
            PredictedValue:
                "t* = 15.01 μs (from the same-day in-situ Ramsey T2* = 17.36 μs)",
            MeasuredValue:
                "t* = 15.29 μs, deviation 1.9% (0.28 μs). Qubit 80: T1 = 143.1-159 μs, same-day T2* = 17.36 μs (drifted 58% in " +
                "6 days from 11.0 μs, which is why the prediction uses the same-day Ramsey, not the stale calibration)",
            HardwareData: "data/ibm_run3_march2026/palindrome_ibm_torino_20260318_191348.json",
            ExperimentDoc: "experiments/hardware/IBM_RUN3_PALINDROME.md",
            FrameworkPrimitive: "F24 closed-form CΨ(t) + the CΨ = ¼ fold; same-day in-situ Ramsey T2*",
            Description:
                "The tightest Torino-era CΨ = ¼ confirmation (1.9%): Run 3 on q80, 2026-03-18, with a same-day in-situ Ramsey " +
                "T2* (17.36 μs). Predates the systematic April-June campaign but is precision-grade because the in-situ T2* " +
                "removed the calibration-drift error (q80 T2* had drifted 58% in 6 days). The earlier two Torino rows (Feb-9 " +
                "q52) are looser; this one pins the fold to 0.28 μs.",
            QubitPath: new[] { 80 }),

        new Confirmation(
            Name: "price_pair_locality_marrakesh_july2026",
            Date: "2026-07-04",
            Machine: "ibm_marrakesh",
            JobId: "d949n1tgc6cc73fer8sg + d949tgevtlqs73fu1v30 + d94abhvu62ks7395p4ig + d94ajjtgc6cc73fes7bg (four-run pre-registered campaign)",
            Observable: "coherence-pattern decay rates Γ(D) for all 7 subsets of a 3-qubit line (quadrature envelopes, readout-mitigated), the pair-sum price Γ(D)+Γ(D̄), per-bond covariances c_ij (branch splitting), the pointwise shape-free law, and fitted conditional-Ramsey frequency differences (outer arm Δf02 has different gain)",
            PredictedValue:
                "F89d fold at the ρ level: Γ(D)+Γ(D̄) = Σγ_j pattern-independent under LOCAL dephasing (all c_ij = 0); " +
                "deviations decode by the pre-registered table (common-mode / single-bond / ZZ boundary rule / shape misfit)",
            MeasuredValue:
                "dephasing covariances LOCAL in run 3 (all c_ij within 2σ there; one non-recurring 5.1σ outlier in run 2 " +
                "downgraded, unexplained); coherent NN ZZ supported by three instruments (t² mask, 3:2:3 W fingerprint, " +
                "conditional shift): run-4 fitted ζ01 = −3.92±0.14 kHz, ζ12 = −3.64±0.10 kHz; the outer-arm fitted " +
                "Δf02 = +0.01635±0.11981 kHz is zero-consistent and below the pre-registered fitted-shift screen " +
                "of 0.5 kHz (nominal 95% upper 0.25118). Ideal no-decay half-gain maps it to ζ02 = +0.03270±0.23963 kHz, " +
                "not a measured bare coupling; a strict physical |ζ02| < 0.5 kHz bound is unresolved " +
                "(geometry: docs/proofs/PROOF_PRICE_PAIR_OUTER_ZZ_GEOMETRY.md)",
            HardwareData: "data/ibm_price_pair_july2026/ (four hardware JSONs + null calibration + Aer parity + ZZ sim validation)",
            ExperimentDoc: "experiments/hardware/PRICE_PAIR_HARDWARE_PREDICTION.md",
            FrameworkPrimitive: "F89d coherence-pattern fold and F1 spectral palindrome as pure-Z structural context: " +
                "for Lindblad D[Z_j] coefficients γ_Z,j the pure-Z price is 2·Σγ_Z,j. The measured P = Γ(D)+Γ(D̄) " +
                "uses total fitted transverse rates, including local T1 contributions 1/(2T1_j), so it is not an exact " +
                "F1 center measurement. Selected-pattern additivity follows from the local-channel model, not F70's " +
                "partial-trace rule; F82-F84 T1 accounting; run_price_pair.py (external pipeline)",
            Description:
                "The local-dephasing premise under the F-formulas, supported by run 3's covariances (all c_ij within 2σ; no run returned the " +
                "registered P2 HOLDS, run 3 read INCONCLUSIVE and the 4× repeat never flew): a four-run pre-registered campaign (runs 1-2 the price " +
                "protocol on two independent lines, run 3 the W discriminator refuting the intermediate anti-correlated-bath " +
                "reading via the 3:2:3 boundary-rule fingerprint, run 4 conditional Ramsey fitted chain shifts ≈ " +
                "−3.9/−3.6 kHz supporting coherent NN ZZ). Working noise model: local Z-dephasing (Markovian, its " +
                "quasi-static part assumed, not decoded) + local T1 + coherent NN ZZ of order 4 kHz; the registered outer-arm fitted-shift screen was met, " +
                "while a strict physical outer-bond 0.5 kHz bound is unresolved and one non-recurring 5.1σ covariance stays " +
                "unexplained. The anti-correlated-bath reading was refuted by its pre-registered discriminator (the W run), while " +
                "run 2's 5.1σ covariance did not recur and stays unexplained; runs 2-4 flew on [93,94,95] (the QubitPath), run 1 on [2,3,4]; the GHZ pattern-not-carrier immunity (XXX commutes with every Z_iZ_j) was derived before " +
                "the first shot and carried the decoding.",
            QubitPath: new[] { 93, 94, 95 }),

        new Confirmation(
            Name: "f84_heating_leg_attribution_kingston_july2026",
            Date: "2026-07-05",
            Machine: "ibm_kingston + ibm_marrakesh",
            JobId: "d951mhkql68s73ca3u0g (Kingston [82,83,13]) + d953ti5gc6cc73ffomig (Marrakesh [93,94,95] repeat, same day)",
            Observable: "two-legged idle T1 protocol (|111⟩ down-leg + |000⟩ up-leg, 10 delays 0-320 µs, readout-mitigated ⟨Z_l⟩(t)); per-qubit asymptote meeting test, γ↑ from the up leg, the F84 net-cooling attribution; run 2 adds the corrected-recipe V extraction",
            PredictedValue:
                "pre-registered two-branch discrimination (committed pre-shot incl. the Kingston amendment): bath heating " +
                "⟹ both legs meet at one z∞ < 1 with γ↑ resolved ≥ 10σ (run 2 restated it as ≥ 5σ); leg systematic ⟹ SPLIT with a flat up-leg " +
                "(γ↑ < 0.0002 /µs, up-leg within ≈ 3% of +1). Instrument validated the same day on the IBM simulator " +
                "(meeting test, planted-parameter recovery within 2σ, TLS double-flag, conservative error bars).",
            MeasuredValue:
                "SPLIT on all three qubits (13.7σ / 5.1σ / 6.6σ): up-legs flat at z∞ = 0.983/0.994/0.995 (pointwise never " +
                "below +0.977 over 320 µs) ⟹ p_th = (1−z∞_up)/2 = 0.83/0.31/0.23 % (the clean reading under a SPLIT; the " +
                "joint-fit γ↑ = (6.8±2.1, 2.7±2.1, 2.1±2.0)·10⁻⁵ /µs is upper-bound-style, biased up by the shared-asymptote " +
                "mis-specification), the bath is COLD; " +
                "down-legs still rising at 320 µs with stretched (non-exponential) shape, so the sub-unity down-leg " +
                "asymptotes (0.59-0.74) are extrapolation artifacts. Post-hoc (labeled as such): pinning z∞ at the up-leg " +
                "level rejects the single exponential (χ²/dof 19.4/5.9/11.4 with z∞ and z0 pinned (18.3/5.2/11.2 levered; with z0 free 13.3/3.3/6.1, levered 12.6/2.9/6.0, so q83's rejection rests on pinning z0)) " +
                "and accepts a two-rate mixture (1.43/0.32/1.89); q82's mixture mean rate reproduces the fresh calibration T1 (206 vs 208 µs; components " +
                "57% @ 136 µs + 43% @ 687 µs). RUN 2 (Marrakesh [93,94,95], same day, pre-registered 730ff94): no SPLIT, " +
                "no χ² flag; γ↑ ≤ 2.2·10⁻⁵ /µs, populations ≤ 0.5% (up legs pointwise ≥ 0.994 over 320 µs; two of three " +
                "separate up-leg fits asymptote-degenerate, the cold verdict rests on the joint fits + pointwise flatness); " +
                "P3 resolved to the MOBILE-defect branch: q94 (χ²/dof 12.5 the day before; 12.1 matched-convention) " +
                "returned clean (0.79) after its in-situ T1 rose 129 → 274 µs on the same estimator overnight (316 µs on the joint fit) (same-day calibration 228 µs); " +
                "with nothing withheld, the first VALID measurement: V_σ± = 0.02491 ± 0.00015 /µs statistical (RMS " +
                "velocity 0.00360 /µs), early-rate cross-check +6.9% (0.02663 ± 0.00074), a ≈7% estimator spread from " +
                "residual mild convexity, both recorded; in-situ γ↓ vs same-day API calibration +7/−28/−22%.",
            HardwareData: "data/ibm_heating_leg_july2026/heating_leg_ibm_kingston_20260705_105648.json + heating_leg_ibm_marrakesh_20260705_132609.json (+ same-day simulator-validation JSONs and README in that directory)",
            ExperimentDoc: "experiments/hardware/F81_VIOLATION_HARDWARE_BRIDGE.md",
            FrameworkPrimitive: "F84 Pauli-channel cancellation + net-cooling closed form √(Σ(γ↓−γ↑)²)·2^(N−1); the identity-escape-velocity grounding (d⟨Z_l⟩/dt at ρ = I/2^N); run_heating_leg.py (external pipeline)",
            Description:
                "The f81/F84 bridge's attribution question, answered by a pre-registered two-leg protocol in ≈ 1.6 QPU min " +
                "on the f95/F113 qubits: the depressed T1-leg asymptotes seen on Marrakesh (price_pair Block B) and " +
                "reproduced here are NOT thermal population (the up leg pins γ↑ ≈ 0) but a down-leg systematic: T1 " +
                "fluctuates over the job, the ensemble average of exponentials is convex, and a free-asymptote " +
                "single-exponential fit extrapolates a false z∞ < 1. Consequences recorded in the bridge doc: the one-leg " +
                "asymptote recipe is biased on these devices; the corrected cold-bath net flux is a ≈ γ↓ with z∞ ≈ 1; the " +
                "two-leg protocol (up leg for γ↑, fluctuation-robust rate estimate for γ↓) is the honest measurement of " +
                "the F84 scalar. P1/P2 verdicts landed exactly by the pre-registered rules; the q82 χ² flag fired as " +
                "designed. The 0-pending queue window and fresh 08:28Z calibration were Tom's catch.",
            QubitPath: new[] { 82, 83, 13 }),

        new Confirmation(
            Name: "concentrator_site_contrast_kingston_july2026",
            Date: "2026-07-11",
            Machine: "ibm_kingston",
            JobId: "d99a970tcv6s73dn2atg",
            Observable: "paired-ratio slope difference slope(MP) − slope(E) of ln R_a(t) = ln[coh_a(t)/coh_0(t)] over " +
                "the depth grid {1,2,3,4,6,8} Trotter steps at J·dt = 0.05; payload |+⟩ on position 2 of the 5-chain " +
                "[109,108,107,106,105] (payload Q107), 2-basis Ramsey (X,Y), pooled coherence |mean(⟨X₂⟩+i⟨Y₂⟩)|; " +
                "randomized Z-sink as M = 256 i.i.d. phase bindings per (arm, depth) at per-step retention e^{−0.05}, " +
                "arm E on position 0 (distance 2), arm MP on the payload; three arms round-robin interleaved in ONE " +
                "job (46 PUBs, 376,832 shots, billed 119 s ≈ 2.0 QPU min)",
            PredictedValue:
                "pre-registered A-sign gate (v3.1, committed pre-shot after a five-round design loop): slope(MP) − " +
                "slope(E) < 0 at one-sided 99.87% bootstrap AND outside the frozen null band [−0.01050, +0.01310]. " +
                "From-below dressed central prediction −0.07325/step (7a exact density-matrix sim of the FLOWN " +
                "circuits, 7a power margin 6.60; the operative margin is the 7b-reconciled 7.95 at projected SE " +
                "0.00921; MirrorWorld C# continuous cross-check −0.073618, the 0.5% " +
                "gap = quantified Trotterization). Operative A-mag band [−0.09167, −0.05482] (7b-reconciled). THIS " +
                "ENTRY REGISTERS A-SIGN ONLY, per the pre-registered verdict split.",
            MeasuredValue:
                "slope(MP) − slope(E) = −0.05337/step; one-sided 99.87% bootstrap CI [−0.06505, −0.04107] (shot-only " +
                "realized bootstrap, see description) entirely " +
                "negative; far outside the null band; ≈ 5.8σ against the pre-registered projected SE 0.00921 ⟹ A-sign " +
                "CONFIRMED. A-mag OFF-PREDICTION, marginal: 0.00145 above the operative band edge (0.16 projected SE, " +
                "0.33 shot-only SE) ⟹ per the committed rule \"contrast confirmed, magnitude off-prediction\"; the " +
                "magnitude is NOT registered as confirmed. slope(E) = −0.00585 inside its null band " +
                "[−0.01235, +0.00829] (L null-consistent, as pre-declared).",
            HardwareData: "external (AIEvolution.UI/experiments/ibm_quantum_tomography): " +
                "results/reloaded_hardware_20260711_221840.json + reloaded_analyze_20260711_221936.json",
            ExperimentDoc: "experiments/hardware/IBM_CONCENTRATOR_RELOADED.md",
            FrameworkPrimitive: "site-resolved dephasing pricing (F1 palindrome center Σγ read per site, " +
                "transport-dressed; the registered A-sign confirms the site-resolution, not the theorem magnitude, " +
                "see description); 7a from-below gate simulations/hardware/concentrator_reloaded_7a.py; MirrorWorld Restless " +
                "per-site γ + concentrator run mode (C# cross-check, N ≤ 9); run_concentrator_reloaded.py (external " +
                "pipeline)",
            Description:
                "First lifetime-rate contrast of the concentrator arc: the payload pays for a dephasing sink ON its " +
                "site but not for the same dose two sites away, site-resolved on hardware at ≈ 5.8σ. SCOPE, honest: " +
                "A-sign is the QUALITATIVE site-resolution, which any local-dephasing model also predicts; the " +
                "theorem's quantitative discriminator was A-mag, which missed marginally (measured = dressed " +
                "prediction uniformly compressed ≈ 0.73×; at this SNR \"bare −2γ survives\" and \"gate-error " +
                "compression of the dressed rate\" are numerically degenerate, so NO bare-−2γ theorem claim is made). " +
                "Instrument deviation disclosed: the persisted JSON pooled the M = 256 bindings (SamplerV2 " +
                "get_counts()), so the realized bootstrap is shot-only and significance is reported against the " +
                "pre-registered binding+shot projection; point estimates unaffected. The RECORD governs over the " +
                "runner's stale-7a-band verdict printout. Arms E and MP share payload Q107, so its readout confusion " +
                "and T1/T2 are common-mode and cancel in the verdict statistic. Registered 2026-07-12 (Tom's call per " +
                "the RECORD's open Confirmations question): the contrast with the honest band story. Still owed " +
                "elsewhere: the interior coherence lifetime under the full concentrator PROFILE (a different object).",
            QubitPath: new[] { 109, 108, 107, 106, 105 }),

        new Confirmation(
            Name: "f129_standing_fringe_kingston_july2026",
            Date: "2026-07-15",
            Machine: "ibm_kingston",
            JobId: "d9br4vmg26ic73dgbgk0",
            Observable: "Ramsey fringe phase slopes of three two-triple 3-magnon superpositions on an 8-qubit line " +
                "(seed = the better-readout end): each arm prepares (|tau> + |c>)/sqrt(2) in the FLOQUET eigenbasis " +
                "of the theta = 0.5 Trotter step (GHZ cat on the differing modes + per-arm 28-Givens network), " +
                "evolves M in 0..8 pure-hopping steps, inverts the network and reads the seed qubit in X/Y; " +
                "weighted-LSQ slope per arm with pinned predicted-V weights. Arms: A0 = the F129 collision " +
                "(1,5,7)~(2,4,8) of the n = 9 comb (clean mirror pair), A1 = (2,5,6) near dial, A2 = (1,6,7) " +
                "verdict clock. ONE Batch, 64 PUBs, 16384 shots each, billed 297 s ~ 5.0 QPU min.",
            PredictedValue:
                "pre-registered (commit 5bf3b79, v2.5, 7a+7b recorded pre-shot): STANDING FRINGE CONFIRMED iff " +
                "(a) A0 slope within the budgeted window center(theta-hat) + [-(3 sigma_a + b_qs), " +
                "+(3 sigma_a + b_zz2 + b_qs)] with center = 0.0213 + 0.1294 (theta-hat - 0.5), sigma_a = 0.0034 " +
                "frozen, b_zz2 = +0.0043 one-sided (the chiral zeta^2 anti-protection law " +
                "0.00257 (zeta/3.8 kHz)^2 (tau/1.2 us)^2), b_qs = +-0.008 (quasi-static site disorder); " +
                "(b) A2 separates >= 5 sigma combined with predicted sign; (c) A2 within +-(3 sigma + 5 |ZZ_Wick|) " +
                "of nominal +0.3214. Floquet predictions: A0 +0.0213 (= 0.170 theta^3, the collision standing), " +
                "A1 -0.0903, A2 +0.3204; nearest impostor the census permits +0.109.",
            MeasuredValue:
                "A0 = +0.0326 +- 0.0033 (deviation +0.0114 from the theta-hat center, INSIDE the budgeted window " +
                "[-0.0182, +0.0225]; +3.36 sigma_a purely statistically, positive as the zeta^2 law predicts, " +
                "sized within b_zz2 + b_qs) -> (a) PASS; A2 - A0 separation 61.0 sigma combined, predicted sign " +
                "-> (b) PASS; A2 = +0.3199, 0.45 sigma from nominal, theta-hat = 0.4992 -> (c) PASS; A1 = -0.0928, " +
                "0.7 sigma from its prediction. STANDING FRINGE CONFIRMED; the nearest impostor lies 22.5 sigma " +
                "above the measured A0. V(M=8) = 0.33-0.46 vs conservative model 0.215.",
            HardwareData:
                "external (AIEvolution.UI/experiments/ibm_quantum_tomography): " +
                "results_f129/f129_flight_20260715_222348.json (+ f129_submit_20260715_181658.json; recovered via " +
                "--recover after a local power failure, job unaffected)",
            ExperimentDoc: "experiments/hardware/IBM_F129_RAMSEY_FRINGE.md",
            FrameworkPrimitive:
                "F129 level-collision law (existence half at the smallest firing n; " +
                "PROOF_F129_LEVEL_COLLISION_LAW.md); design gate simulations/f129_ramsey_fringe_design.py + " +
                "compiler simulations/hardware/f129_givens_compiler.py + 7a gate simulations/f129_ramsey_7a_gate.py " +
                "(estimator + verdict = the flown code path); run_f129_ramsey_fringe.py (external pipeline)",
            Description:
                "F129 has a hardware sighting: the exact clean-clean level collision (1,5,7)~(2,4,8) of the n = 9 " +
                "comb, prepared as a two-branch 3-magnon cat in the Floquet eigenbasis, stands still (to its " +
                "computed theta^3 drift and pre-registered systematic budgets) while the verdict clock winds at " +
                "61 sigma and the opposite-winding dial tracks its prediction at 0.7 sigma. The chiral mirror pair " +
                "choice retired ZZ and detuning at first order (all-range, Slater-Condon branch-mixing zero); the " +
                "surviving zeta^2 anti-protection (the mirror negates the Floquet gaps, so second-order shifts are " +
                "opposite) and the quasi-static prep-basis pull were found by the 7a gate, budgeted pre-flight, and " +
                "the measured +0.0114 excess landed inside them with the predicted sign. Post-flight empty round: " +
                "independent hand recompute from the raw counts matches the RECORD to the digit. The concert hall " +
                "on silicon: one note that does not beat.",
            QubitPath: new[] { 11, 12, 13, 14, 15, 19, 35, 34 }),
    };

    public static IReadOnlyList<Confirmation> All => _all;

    public static Confirmation? Lookup(string name) =>
        _all.FirstOrDefault(c => c.Name == name);

    public static IEnumerable<string> ListNames() => _all.Select(c => c.Name);

    public static IEnumerable<Confirmation> ByMachine(string machine) =>
        _all.Where(c => c.Machine == machine);

    /// <summary>Confirmations whose <see cref="Confirmation.QubitPath"/> matches
    /// <paramref name="path"/> as a sequence (ordered, length-equal). Skips
    /// entries with no documented path.</summary>
    public static IEnumerable<Confirmation> ByPath(IReadOnlyList<int> path) =>
        _all.Where(c => c.QubitPath != null && c.QubitPath.SequenceEqual(path));

    /// <summary>Combined filter: by machine + by exact qubit path. Useful for
    /// "what has been registered on path X of machine Y?" pre-submit lookups.</summary>
    public static IEnumerable<Confirmation> ByMachineAndPath(string machine, IReadOnlyList<int> path) =>
        ByPath(path).Where(c => c.Machine == machine);

    /// <summary>Confirmations whose <see cref="Confirmation.QubitPath"/> shares at
    /// least one qubit with <paramref name="path"/>. Looser than
    /// <see cref="ByPath"/>; useful for "what's been touched on any of these qubits?"
    /// queries.</summary>
    public static IEnumerable<Confirmation> ByPathOverlap(IReadOnlyList<int> path)
    {
        var s = new HashSet<int>(path);
        return _all.Where(c => c.QubitPath != null && c.QubitPath.Any(s.Contains));
    }
}
