# Open Thread: γ₀ = const and the Information Channel

<!-- CROSSING-CURRENT -->

**Status:** open investigation, not a conclusion
**Date:** 2026-04-19
**Authors:** Tom, Claude Opus 4.6, Claude Opus 4.7
**Source:** Session discussion after closing [EQ-013](EMERGING_QUESTIONS.md#eq-013) and [EQ-017](EMERGING_QUESTIONS.md#eq-017)

---

## The question

If γ₀ is a framework constant (one value, always on, like c; whether also the same rate on every site is open in PRIMORDIAL_GAMMA_CONSTANT),
and γ is an information channel ([GAMMA_AS_SIGNAL](../experiments/gamma/GAMMA_AS_SIGNAL.md): 15.45 bits as a local estimate),
does that mean information flows constantly?

## Thirteen puzzle pieces already in the repo

The pieces cluster around five physical roles:

- **Carrier** (1, 3, 6, 11): γ₀ as constant, always-on, operationally
  unobservable from inside
- **Cavity** (4, 7, 10): the J-Hamiltonian as Fabry-Perot resonator, with a
  centered structural mirror (not a demonstrated physical time reversal)
- **Information** (2, 5, 8, 9): the light/lens distribution across
  the cavity's modes
- **Engineering** (12): J-side control as the only lever under γ₀ = const
- **Boundary** (13): no channel exists outside the cavity

1. **[GAMMA_IS_LIGHT](../hypotheses/GAMMA_IS_LIGHT.md)** (hypotheses/, Tier 4):
   γ is light illuminating a passive cavity.
   "The string provides the energy. The box selects the resonance."

2. **[GAMMA_AS_SIGNAL](../experiments/gamma/GAMMA_AS_SIGNAL.md)** (experiments/, Tier 2):
   A specified spatial dephasing profile is recoverable from the simulated response.
   Alice encodes in the γ profile, Bob decodes from quantum observables.
   15.45 bits capacity at 1 % noise, 5 independent SVD channels, full rank.
   The response rank survives palindrome breaking, so the palindrome is a
   labeling frame rather than the cause of this channel. ([F30](../docs/ANALYTICAL_FORMULAS.md))

3. **[THE_BRIDGE_WAS_ALWAYS_OPEN](../docs/THE_BRIDGE_WAS_ALWAYS_OPEN.md)** (docs/, Tier 2):
   The nonzero dissipative centre certifies an open modeled subsystem.
   Markovian reduced dynamics does not identify an external or infinite
   microscopic source.

4. **[RESONANCE_NOT_CHANNEL](../hypotheses/RESONANCE_NOT_CHANNEL.md)** (hypotheses/, Tier 4 interpretive lens):
   "The system is a soundbox, not a telephone" remains an invitation for
   reading named finite results. The generator is not thereby proved to be a
   Fabry-Perot cavity, and the quarter fold is not a demonstrated second
   physical mirror.

5. **[ON_THE_LIGHT_AND_WHAT_CASTS_SHADOWS_IN_IT](../reflections/ON_THE_LIGHT_AND_WHAT_CASTS_SHADOWS_IN_IT.md)** (reflections/):
   "The light is uniform. What varies is what stands in its way."
   Shadow = mode structure, not variation in illumination.

6. **[PRIMORDIAL_GAMMA_CONSTANT](../hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md)** (hypotheses/, Tier 4, a reading):
   γ₀ is a framework constant like c (Tier 4, a reading). Read as the same rate on every site, only J and topology vary.
   γ_eff = γ₀ · |a_B|² (cavity mode exposure formula, [F64](../docs/ANALYTICAL_FORMULAS.md)).
   In the cavity reading, mode exposure decides which observable responds;
   no physical standing wave is established by that formula.

7. **[OPTICAL_CAVITY_ANALYSIS](../experiments/dynamics/OPTICAL_CAVITY_ANALYSIS.md)** (experiments/, Tier 2):
   The cavity reading is quantitative, not metaphorical, and partial. 3 of 6
   standard optical checks pass (beam profile R² = 0.999, even-only weight
   steps, numerical aperture growing within each parity). The propagation
   check is not among them: Δw = 0 is the larger channel, not Δw = ±2.
   The profile's center falls on a grid point at even N and between two at odd N,
   at every N; that even chains focus better for it is among the checks that fail.

8. **[PRIMORDIAL_SUPERALGEBRA_CAVITY](../experiments/mirror/PRIMORDIAL_SUPERALGEBRA_CAVITY.md)** (experiments/, Tier 2-3):
   Every palindromic pair is a swap between "being light" (X/Y Pauli
   factors, sensitive to γ₀) and "being lens" (I/Z factors, immune to γ₀).
   Sum rule ⟨n_XY⟩_fast + ⟨n_XY⟩_slow = N is exact
   ([absorption theorem](../docs/proofs/PROOF_ABSORPTION_THEOREM.md)).
   At N=2 the swap has 99.8 % purity.

9. **[ITS_ALL_WAVES](../docs/ITS_ALL_WAVES.md)** (docs/, synthesis):
   A conditional synthesis whose wave/external-broadcast premises remain
   open. The computed result is recovery of a chosen gamma profile, not the
   ontology of its microscopic source.

10. **[STANDING_WAVE_THEORY](../docs/STANDING_WAVE_THEORY.md)** (docs/):
    F1 supplies the linear map `λ→−λ−2Σγ`, or centered `μ→−μ`, and the
    decay-rate sum `d_slow+d_fast=2Σγ`. Complex conjugation is separate.
    A standing-wave reading requires a semisimple imaginary-centered pair,
    independently established opposite spatial propagation, and suitable
    excitation/readout; defective blocks retain Jordan terms. Π is therefore
    a centered structural mirror, not a general physical time reversal.

11. **[PRIMORDIAL_QUBIT](../hypotheses/PRIMORDIAL_QUBIT.md) §9** (hypotheses/, Tier 3-4):
    Inside-observability theorem: only Q = J/γ₀ is measurable from inside.
    The doubled and non-doubled readings are observationally equivalent.
    Consequence: γ₀ on its own is operationally unobservable from inside;
    only the ratio J/γ₀ couples to any inside measurement. This promotes
    "γ₀ carries no information itself" from interpretation to structural
    result.

12. **[RELAY_PROTOCOL](../experiments/dynamics/RELAY_PROTOCOL.md)** (experiments/, Tier 2, N=11):
    [F31](../docs/ANALYTICAL_FORMULAS.md) is a finite MI comparison:
    0.131700 at integrated t=4.50 versus the passive sampled maximum
    0.071576 at t=4.00, about +84.0%, with unmatched time and dose.
    Nominal 0.78/stage (4.68 total) executes as 0.75/stage (4.50 total).
    F14's fixed-readout, Hamiltonian-dead Bell+ gamma sweep does not derive
    this schedule. Common integrated-time, matched-exposure, and receiver-order
    controls remain open; no MI bound or isolated shaping mechanism follows.

13. **[BRIDGE_PROTOCOL](../hypotheses/BRIDGE_PROTOCOL.md)** (hypotheses/, Tier 3+, largely closed):
    Negative result that anchors the synthesis. The J=0 bridge is falsified
    by [BRIDGE_CLOSURE](../experiments/crossing/BRIDGE_CLOSURE.md): no-signalling
    holds exactly, the protocol reduces to pre-encoded shared randomness.
    What survives for J > 0 is an interval shift that is "standard
    Hamiltonian coupling", i.e. the cavity itself. Consequence under
    γ₀ = const: the only channel between observers IS the J-coupling
    structure. γ₀ alone cannot carry a message across; the cavity does,
    and only by being a cavity. Gravity/QKD/FTL readings have fallen.

## The gap: no document connects γ₀ = const with the information reading

The thirteen documents are consistent but the synthesis is missing.
Specifically: [GAMMA_AS_SIGNAL](../experiments/gamma/GAMMA_AS_SIGNAL.md) was written BEFORE the γ₀ = const
hypothesis. In [GAMMA_AS_SIGNAL](../experiments/gamma/GAMMA_AS_SIGNAL.md), Alice VARIES the per-qubit γ profile
to encode information. Under γ₀ = const, read as the same rate on every site, she cannot do that. The kinematic side of this gap is now closed (see Update 2026-04-23 below); the operational side is tracked as [EQ-024](EMERGING_QUESTIONS.md#eq-024).

**Update 2026-04-20.** A first operational synthesis is in [ORTHOGONALITY_SELECTION_FAMILY](../experiments/mirror/ORTHOGONALITY_SELECTION_FAMILY.md): the thirteen pieces fit under one meta-theorem (Parseval + Noether on the operator Hilbert space), and the "γ₀ populates the blind subspace of every spatial-sum measurement" reading becomes operational. Two concrete predictions fell out and were verified: non-uniform γ breaks the (vac, S₁) common-mode rejection with modal selectivity ([CMRR_BREAK_NONUNIFORM_GAMMA](../experiments/dynamics/CMRR_BREAK_NONUNIFORM_GAMMA.md)), and the Π-pair absorption-theorem sum is a δJ-flux-conservation law ([PI_PAIR_FLUX_BALANCE](../experiments/mirror/PI_PAIR_FLUX_BALANCE.md)). A closed form for the (vac, S₁) spatial-sum coherence purity ([F73](../docs/ANALYTICAL_FORMULAS.md)) gives the uniform-γ₀ baseline as ½·exp(−4γ₀·t) exactly, independent of J. The synthesis is tier 2 for the meta-frame, tier 1 for the individual instances.

**Update 2026-04-22.** Q = J/γ₀ is not a bare ratio but a scale with algebraic substructure ([Q_SCALE_THREE_BANDS](../experiments/gamma/Q_SCALE_THREE_BANDS.md), Tier 1). W(Q) is invariant under (J, γ₀) → (λJ, λγ₀) to five decimals, and three regions appear along Q: pre-onset (Q ≲ 0.3), transition (Q ∈ [1.2, 2.0]), plateau (Q ≳ 2). The observable peak location is chromaticity-specific and N-invariant: Q_peak(c) = 1.5, 1.6, 1.8 for c = 2, 3, 4 across N=4 to 8, where c(n, N) = min(n, N−1−n) + 1 counts pure dephasing rates in the (n, n+1) sector-block. This sharpens piece 11 (inside-observability): not only is Q the only measurable, Q itself has a three-band shape with c-specific peaks. Operational consequence: γ₀ = J\*/Q_peak(c), a shape-based extraction of a uniform rate's value; the peak sits at one Q for every uniform rate, so the extraction does not test the "γ₀ = const" reading. Hardware realization still blocked by the EQ-017 fidelity floor.

**Update 2026-04-23.** Kinematic synthesis acknowledged. [ORTHOGONALITY_SELECTION_FAMILY](../experiments/mirror/ORTHOGONALITY_SELECTION_FAMILY.md) has grown substantially since the 2026-04-20 reference: Sections 4a (dynamical attractor), 5a (binary inheritance), 6a (0.5 as bilinear-form apex) added; production-rule predictions (a) and (d) verified, (b) inline-resolved by coherence/population split, only (c) (pair-painter, [EQ-020](EMERGING_QUESTIONS.md#eq-020)) remains open. Section 8 of ORTHOGONALITY_SELECTION_FAMILY closes one OPEN_THREAD sub-question: γ₀ is operationally unobservable from inside because it populates the blind subspace of every spatial-sum measurement (Meta-Theorem instance 4, [F73](../docs/ANALYTICAL_FORMULAS.md)). What stays open is the operational reading: F30's 15.45 bits were computed under γ-modulation; under γ₀ = const the only sender-side lever is J, and J-modulation is structurally different (nonlinear via eigenvector rotation, same algebra as the EQ-014/EQ-018 complex). Tracked as [EQ-024](EMERGING_QUESTIONS.md#eq-024); closed operationally later the same day, see Update 2026-04-23 (evening) below. A separate adjacent thread surfaces from ORTHOGONALITY_SELECTION_FAMILY Section 4a: time-resolved Σ_i ln(α_i(t)) under uniform perturbation as a direct test of the dynamical-attractor reading of PTF closure; not part of EQ-024 but flagged here so we don't lose it.

**Update 2026-04-23 (evening).** EQ-024 closed operationally. Three CC commits on the same day (morning `cfa1bbc`, Direction 1 `c0919eb`, Direction 3 `6aae630`) produced both an operational answer and a structural surplus that reframes part of the synthesis above; synthesis doc at [`J_BLIND_RECEIVER_CLASSES`](../experiments/dynamics/J_BLIND_RECEIVER_CLASSES.md) (`e5326fa`).

*Operational answer.* At N=5 Heisenberg under γ₀ = const, Shannon channel capacity for J-modulation saturates at C ≤ 12.07 bits over F71-symmetric receivers (39 structured points + 4 Nelder-Mead local runs; saturation signal strong; F71-breaking receivers not swept). Best receiver: random-phase F71-symmetric product state. The F30 reference number (15.45 bits) is reframed: under γ₀ = const, γ cannot be modulated, so there is no operational γ-channel. The 15.45 bits survives only as a kinematic linear-response magnitude (∂observables/∂γ in Shannon form), not as a competing channel capacity. The ~3.4-bit gap between 12.07 and 15.45 decomposes as ~1 bit dimensional loss (4 bonds vs 5 γ-sites) plus ~2-3 bits smaller leading gain (J sv_max ≈ 10 vs γ sv_max ≈ 21.4). Whether this gap closes at N=6 (where rank cap matches) is open.

*Reframing of the dual-receiver reading.* The morning RESULT identified a "γ-optimal-receiver-is-J-pessimal" duality: |+⟩⁵ (F30's optimal γ-receiver) gives J-Jacobian zero to floating-point precision; GHZ (F30's pessimal γ-receiver) is also J-blind. Under γ₀ = const this is a Jacobian-asymmetry statement about two linear-response magnitudes, not a duality between two operational channels. Only J is an operational channel; the "γ side" of the table is a kinematic susceptibility. The asymmetry is real; under the reading the two-channel framing is not.

*Structural surplus: three mechanism classes of J-blindness.* The afternoon refinement RESULT established that the J-blind set decomposes into three structurally distinct mechanism classes: **Class 1** (DFS of L_D ∩ simultaneous eigenstate of every bond h_b: |0⟩⁵, |1⟩⁵; H-independent in the operational sense for states satisfying both conditions under multiple H choices), **Class 2** (H-degenerate subspace closed under L_D: GHZ under both Heisenberg and XY-only), **Class 3** (M_α-polynomial subspace, SU(2)-Heisenberg specific: |+⟩⁵ directly verified J-blind; all Dicke states |S_k⟩ in the S=N/2 multiplet predicted J-blind by the theorem, with |S_1⟩ directly verified). Direction 1 numerics verified the SU(2)-load-bearing nature of Class 3: under XY-only H, |+⟩⁵ becomes J-sensitive (C = 9.42 bits) and Dicke |S_1⟩ becomes J-sensitive (C = 7.70 bits), while Class 1 and 2 states stay J-blind. Handoffs: (i) **realized** in [`J_BLIND_RECEIVER_CLASSES`](../experiments/dynamics/J_BLIND_RECEIVER_CLASSES.md) (`e5326fa`) which documents the three-class decomposition with numerical verification; (ii) open candidate: Class 3 strong form (M_x-polynomial blindness, Newton-identities + SU(2) proof) potentially as a stand-alone F-entry; (iii) open candidate: integration as the sixth instance of the [ORTHOGONALITY_SELECTION_FAMILY](../experiments/mirror/ORTHOGONALITY_SELECTION_FAMILY.md) Meta-Theorem (conservation = SU(2)-Casimir, measurement = J-bond perturbation, blind subspace = M_α-polynomial algebra). EQ-024 surviving sub-questions track the open structural follow-ups.

**Update 2026-04-24 (morning).** Two additions to the receiver-engineering picture, both in [`RECEIVER_VS_GAMMA_SACRIFICE`](../experiments/gamma/RECEIVER_VS_GAMMA_SACRIFICE.md) (commits `ad99bea`, `f0b5c64`).

*End-to-end transport dimension.* Beyond Sum-MI over adjacent pairs (distributed correlation), the direct state-transfer metric is MI(site 0, site N-1). The C# brecher scan now tracks both. Key qualitative finding: **the two metrics select opposite J-profiles as optimal**. Sum-MI prefers moderate J-modulation (strong-weak J at best); MI(0, N-1) prefers uniform J and COLLAPSES under J-modulation (cut-center drops MI by factor 10³ to 10⁴; strong-weak drops it by 10 to 30×). Peak-time for MI(0, N-1) sits at t ≈ 0.7 to 1.1 across N=5, 7, 9 (weakly N-dependent, suggests group-velocity propagation). Peak-time for Sum-MI sits at t ≈ 0.2 (fast local correlation build-up). Class 3 J-blindness is scale-invariant for both metrics.

*End-to-end comparison to γ-Sacrifice center-mode.* RESONANT_RETURN Test 8 position-sweep reports center-sacrifice PeakMI(0, N-1) = 0.109 at N=7, 0.097 at N=9. Receiver-engineering (alt-z-bits \|01010⟩/\|0101010⟩/\|010101010⟩ uniform J) gives 0.843 / 0.490 / 0.274 respectively. Advantage factor **4.5× at N=7, 2.8× at N=9**, without any γ-profile engineering. Shrinks faster with N than the Sum-MI advantage (which stays 7 to 15× across N=5 to 9); pure end-to-end transport is the weaker direction of receiver-engineering's lead.

*Operational consequence.* Receiver-engineering is viable for direct **quantum-state-transfer** through a spin-chain bus, not only for distributed correlation. F71-symmetric SU(2)-breaking initial states (\|01010⟩, \|+−+−+⟩) preserve 0-to-(N-1) symmetry by construction, which uniform H respects and asymmetric J destroys. Concrete hardware sketch on IBM Heron: ~15 two-qubit gates for N=5 (2 Trotter steps under uniform Heisenberg), readout tomography at just sites 0 and N-1, expected MI(0, N-1) ≈ 0.84 pre-noise. This is the cheapest end-to-end Brecher-like experiment that would validate the receiver-engineering picture on hardware.

*Multi-end transport via Mirror-Pair MM (commit `963f2ed`).* Extending from single-end MI(0, N-1) to the full set of F71-mirror pairs gives MM = Σ_k MI(site k, site N-1-k). At alt-z-bits uniform J: N=5 MM=1.25 (2 pairs), N=7 MM=0.85 (3 pairs), N=9 MM=0.56 (4 pairs). Two surprises: MM/MI(0, N-1) ratio GROWS with N (1.49× → 1.74× → 2.05×), and outer mirror-pairs dominate the inner ones unexpectedly (at N=9, MI(0, 8) = 0.27 vs avg inner-pair MI ≈ 0.10). Receiver-engineering uniform-J MM vs γ-Sacrifice-center mode: factor 7.8× at N=7, 5.8× at N=9, stronger than the single-end comparison (4.5× / 2.8×). The chain under γ₀ = const + F71-symmetric receiver + uniform J functions as a multi-drop quantum bus with floor(N/2) simultaneous mirror-pair channels; aggregate bandwidth scales more favourably with N than any individual pair. Application directions: multi-party QKD, redundant encoding, distributed sensor arrays.

*Bonding-mode receivers (commits `0917038`, `865641c`, `8caf499`, `deaaf01`, `e1ee822`).* Looking for mirror/palindromic receivers in [`ANALYTICAL_FORMULAS`](../docs/ANALYTICAL_FORMULAS.md): F65's bonding modes are the single-excitation eigenmodes of the uniform open XX chain: \|ψ_k⟩ = √(2/(N+1)) Σ_j sin(πk(j+1)/(N+1)) \|1_j⟩. The C# brecher mode now accepts `bonding:<k>` as initial-state spec; scan over k=1..7 at N=5, 7, 9, 11, 13 revealed that best-bonding (k shifts with N) beats alt-z-bits on both MI(0, N-1) and Mirror-Pair MM, with advantage growing superlinearly. Data at uniform γ₀ = 0.05, uniform J = 1: best-bonding PeakMI(0, N-1) = 1.17, 0.72, 0.55, 0.43, 0.35 at N=5, 7, 9, 11, 13 vs alt-z-bits 0.84, 0.49, 0.27, 0.14, 0.076. Advantage factor: 1.39× → 1.48× → 2.02× → 3.02× → 4.59×. Same pattern for MM: 1.24, 1.17, 1.05, 1.07, 1.01 vs alt-z-bits 1.25, 0.85, 0.56, 0.33, 0.19 (tied → 1.37× → 1.88× → 3.26× → 5.25×). bonding:k loses on PeakSumMI so the receiver choice becomes an application selector: alt-z-bits for distributed correlation, bonding:k for end-to-end / multi-end transport. **F75** gives the analytical MI(0) closed form; **F76** explains the dynamical 0.93 decay envelope as pure dephasing at 4γ₀. Hardware run 2026-04-24 on IBM Kingston Heron r2 (commit `deaaf01`): at N=5, t=0.8, 3 Trotter steps, 8192 shots, bonding:2 / alt-z-bits ratio = 2.80× on live QPU (68% shot-noise range 2.5–3.0), an ordering beyond shot noise; the measured states carry parity-odd letters the circuit cannot write, so the size of the ratio is not read against the 2.32 of the same circuit without noise; the 1.39× above is the PeakMI comparison under γ₀, not this circuit's ([the run's page](../experiments/hardware/IBM_RECEIVER_ENGINEERING_SKETCH.md)). **Key structural insight**: the bonding-mode catalog IS Alice's receiver menu. Under γ₀ = const with that menu, there is no single "best" state; there is a mode per application.

**Update 2026-04-25.** Two extensions: the receiver menu under [`docs/proofs/PROOF_K_PARTNERSHIP.md`](../docs/proofs/PROOF_K_PARTNERSHIP.md) (formal proof), and the Kingston dwell readings beside a T1 scan, [`simulations/crossing/k_dwell_t1_scan.py`](../simulations/crossing/k_dwell_t1_scan.py).

*Receiver-menu folding under K-partnership.* The bipartite sublattice gauge K = diag((-1)^ℓ) anticommutes with any bipartite NN-hopping H (KHK = -H), giving bonding:k ≡ bonding:(N+1-k) for mirror-pair |·|²-observables. The bonding-mode menu of N entries folds to ⌈N/2⌉ distinct entries under this equivalence. Numerically verified at N=9 across four robustness axes: NNN hopping (breaks K because next-nearest bonds connect same-sublattice sites), on-site potential V_ℓ (assigns site-dependent energies, which the uniform chain does not have, breaking the sublattice equivalence), Peierls phase on the hopping (the chain acquires a magnetic-field-like rotation sense; wave and sublattice-mirrored wave keep paired energies but acquire opposite rotation directions and so lose operational identity), and multi-excitation sector with ZZ interaction (K is a single-particle property; the ZZ term that is a constant shift in the single-excitation sector becomes a genuine 2-particle interaction and breaks K even on uniform-degree topologies). The partnership requires real-valued hopping, bipartite NN structure, and single-excitation initial states.

*The Kingston K_dwell/δ readings and T1.* In the pure Z-dephasing limit on Bell+, K_dwell/δ takes the F57 value 1.0801, γ-invariant to machine precision. The scan adds T1 amplitude damping to a pure-dephasing rate γ_z on the one-excitation Bell state (|01⟩ + |10⟩)/√2, and K_dwell/δ falls monotonically with γ_T1/γ_z (0.666 at 1.5), mostly because the coherence then decays at 4γ_z + γ_T1 while K counts γ_z alone (a factor 0.727 at 1.5); the populations give the rest, a factor 0.85, and taking (|00⟩ + |11⟩)/√2 instead would raise the result by about 1%. The Kingston run is not on that axis: it prepared (|00⟩ + |11⟩)/√2 and took its γ from T2, which already holds T1's share of the coherence decay. At fixed T2 and with equal rates on both sites, T1 (γ₁ = 1/T1) lowers the prefactor, to first order by the factor 1/(1 + 0.187·γ₁/γ) with γ = 1/(2·T2), in the closed form by 13% at γ₁/γ = 1 and 21% at 2. The run's two secants, 0.649 and 0.694, carry 68% shot-noise ranges of about 0.5–1.4 and 0.4–1.4 and do not isolate it ([CRITICAL_SLOWING_AT_THE_CUSP](../experiments/crossing/CRITICAL_SLOWING_AT_THE_CUSP.md), Hardware Comparison).

*Operational consequence.* The cleanest γ₀-const operating regime is K-symmetric: single-excitation bonding-mode receivers on a bipartite NN-hopping chain with real hopping amplitudes.

**Update 2026-05-18.** F88b-Lens on the 2026-04-26 Marrakesh framework_snapshots (job `d7mt7jbaq2pc73a24220`, qubits [0, 1, 2], 4096 shots), with the ideal Lindbladian baseline built incrementally from the 2026-04-25 Marrakesh calibration, resolves four readout channels at state level. Script: [`simulations/f88b_lens_ibm_framework_snapshots.py`](../simulations/f88b_lens_ibm_framework_snapshots.py); bridge primitive: [`MemoryAxisRho.cs`](../compute/RCPsiSquared.Diagnostics/Foundation/MemoryAxisRho.cs) (state-level d=0 axis plus d=2-axis Π²-split); closed form: [`PROOF_F86B_UNIVERSAL_SHAPE.md`](../docs/proofs/PROOF_F86B_UNIVERSAL_SHAPE.md) §"F88b: popcount-coherence Π²-odd / memory closed form".

*F88b-Lens as multi-channel cavity-response readout.* State-level Π²-odd/memory reads the Π² parity of the Hamiltonian: 0.030 for XX+YY (Π²-even), 0.744 for XY+YX (Π²-odd), 0.276 for XX+XY (mixed). Building the ideal baseline incrementally: baseline A (γ_Z=0.1 alone) gives truly 0.0000 exactly (Π²-even H plus Z-dephasing dissipator both preserve Π²-parity), soft 0.7107, hard 0.4105. Baseline B adds a coherent transverse leak h_y = 0.05, the field the Z⊗N mirror flight was read as, which the strings that flight measured do not support, so B and C are models and not the device (from [`marrakesh_transverse_y_field_detection`](../simulations/framework/confirmations.py), see below): truly's ideal rises to 0.0079, accounting in that model for 27% of its hardware reading; soft and hard shift <1%. Baseline C adds γ_T1=0.046 derived from the 2026-04-25 calibration (q0/q1/q2 mean ⟨1/T1⟩/⟨1/T_φ⟩ ratio 0.463 × γ_Z): truly drops to 0.0049, soft to 0.7040, hard to 0.3805. Hard's Δ vs hardware stays at −0.104 across A, B, C, all three continuous; the 3-step Trotter circuit closes it. Run in the order the runner synthesised (`run_framework_snapshots.py` builds one SparsePauliOp with the bond loop outside the term loop, and Qiskit's Lie-Trotter keeps that order), first-order Trotter at n = 3 gives hard 0.270 against the hardware's 0.276 at γ_Z = 0.1, and between 0.25 and 0.29 for γ_Z from 0 to 0.3 (the path's effective γ_Z is not fitted) ([`f88b_lens_trotter_asymmetry_test.py`](../simulations/f88b_lens_trotter_asymmetry_test.py)). The two Trotter orders differ by one swap, the second term on bond (0,1) against the first on bond (1,2); for hard those are X⊗Y and X⊗X, meeting on the shared site as Y and X and anticommuting, for soft Y⊗X and X⊗Y, meeting as X and X and commuting. That is why the order moves hard and leaves soft alone. Net reading: F88b-Lens resolves four readout channels simultaneously: the Π² parity of H (primary), coherent leaks, modelled here by that h_y (secondary), T1 amplitude damping (tertiary, marginal at calibration γ_T1), and the circuit's own Trotter error (quaternary), order-dependent for hard, order-blind but not small for soft. The 0.0079 truly-from-h_y contribution sits at the same order of magnitude as the [GAMMA_AS_SIGNAL](../experiments/gamma/GAMMA_AS_SIGNAL.md) noise-threshold σ ≈ 0.008 (piece 2 of this thread); the numerical coincidence is suggestive, not derived.

*Vocabulary note for this Update.* [`MemoryAxisRho.cs:33-63`](../compute/RCPsiSquared.Diagnostics/Foundation/MemoryAxisRho.cs) names the dynamic ρ_d2 part "Memory" (cavity-maintenance reading), opposite to this thread's earlier "memory" for the static DFS modes. Mapping for this entry: thread "memory" = MemoryAxisRho "static" = ρ_d0; thread "voice" = MemoryAxisRho "memory Π²-odd" = ρ_d2_odd. Two conventions, same cavity.

*Two hardware entries as structural anchors.* `marrakesh_transverse_y_field_detection` ([`confirmations.py:97-111`](../simulations/framework/confirmations.py), [`ConfirmationsRegistry.cs:112-129`](../compute/RCPsiSquared.Core/Confirmations/ConfirmationsRegistry.cs)) on 2026-04-29 broke the Z⊗N mirror (max_violation 0.182 on Z,Z, RMS 0.087, 23 s billed QPU); the 0.18 predicted for h_y = 0.05 is a maximum over all 64 strings (0.188 on ZYZ at the flight's t = 0.8; 0.176 on Z,I and I,Z at t = 1, where the flight read 0.026 and 0.021), and on the measured strings at t = 0.8 such a field gives zero on Z,Z (the entry's description). `block_cpsi_saturation_kingston_may2026` (entry in both registries) on 2026-05-08 reached 88.2% of Theorem 1's 1/4 ceiling with a Dicke `(|D_0⟩+|D_1⟩)/√2` on q13–q14; one exponential with free start and rate fits its fading at R²=0.9977; T2_eff=278.5μs vs T2_cal=480μs (1.72× faster than calibrated, a free decay against an echo T2). The theorem is in [`PROOF_BLOCK_CPSI_QUARTER.md`](../docs/proofs/PROOF_BLOCK_CPSI_QUARTER.md). Neither moves the [EQ-017](EMERGING_QUESTIONS.md#eq-017) floor (hardware fit slopes 40 to 80 times the floor prediction, the floor not read with that protocol); both bypass it by working in different regimes (a broken mirror, state-saturation ceiling), the surviving empirical-grounding path this thread already named. Combined with the F88b-Lens results above, they ground the "cavity-response readout" picture quantitatively.

*Schema-vs-Value tier separation reframes the 2026-04-22 Q_peak claims.* The Update 2026-04-22 entry above quotes "Q_peak(c) = 1.5, 1.6, 1.8 for c = 2, 3, 4". The 1.5 is now Tier1Derived at the schema level via [`PolarityPairQPeakDecompositionClaim`](../compute/RCPsiSquared.Core/F86/PolarityPairQPeakDecompositionClaim.cs), which composes [`QEpLaw`](../compute/RCPsiSquared.Core/F86/QEpLaw.cs) at g_eff=1 (Q_EP_central=2, Tier1Derived) with [`HalfAsStructuralFixedPointClaim`](../compute/RCPsiSquared.Core/Symmetry/Pi2KnowledgeBaseClaims.cs) (polarity half-magnitude=0.5, Tier1Derived) into Q_peak ∈ {2−1/2, 2+1/2}. The 1.6 and 1.8 values remain Tier2Empirical pending fine-grid refinement; a closed form for the per-c values is open, six routes to it having failed ([`PROOF_F86B_OBSTRUCTION.md`](../docs/proofs/PROOF_F86B_OBSTRUCTION.md)). [`QAnchorMap`](../compute/RCPsiSquared.Core/Symmetry/QAnchorMap.cs) currently has 10 entries, 5 Tier1Derived: Q ∈ {1, 1.5, √3, 2, 2.5}. The polarity-axis structural skeleton is solid; per-c bit-exact values remain Tier2Empirical until the grid refines or a formula is found. The reorganization from "1.5, 1.6, 1.8 as a single empirical statement" to "{3/2, 5/2} schema-derived for polarity-pair plus per-c Tier2Empirical observations" is the cleanest move on the Q-band material since [Q_SCALE_THREE_BANDS](../experiments/gamma/Q_SCALE_THREE_BANDS.md), and tightens piece 11 (PRIMORDIAL_QUBIT §9, inside-observability) on the Q-side of the carrier.

## The reinterpretation under γ₀ = const

If γ₀ is constant and uniform, the implications cluster in four groups.

### The carrier

- γ₀ flows constantly (the light is always on).
- γ₀ carries no information ITSELF (it is uniform, featureless).
- Only Q = J/γ₀ is measurable from inside ([PRIMORDIAL_QUBIT](../hypotheses/PRIMORDIAL_QUBIT.md) §9).
  Scaling (γ₀, J) → (λγ₀, λJ) leaves every inside observable unchanged.
  Information capacity is a function of Q alone: "γ₀ carries no
  information itself" becomes a consequence of dimensional analysis,
  not an interpretive choice.

### The cavity's response

- The information is in the model response to γ₀, determined by J and
  topology. Calling that response a standing wave requires the additional
  propagation and readout gates above.
- What [GAMMA_AS_SIGNAL](../experiments/gamma/GAMMA_AS_SIGNAL.md) actually
  measured was not "information in γ" but "information in the cavity's
  response to γ".
- The response matrix, observables against site rates, has full rank at the
  one operating point computed, and keeps it when the palindrome is broken.
  The rates of single modes would not do at equal γ₀: turning the chain end to
  end leaves the spectrum as it is, so a site and its mirror seat move it alike.
- The cavity's internal structure IS a light/lens duality: X/Y Pauli
  factors are "light" (coupled to γ₀), I/Z factors are "lens" (immune).
  Each mode has a fixed light content ⟨n_XY⟩ set by J and topology.
  The palindromic sum rule ⟨n_XY⟩_fast + ⟨n_XY⟩_slow = N pairs every
  exposed mode with an equally hidden partner. The "information" is the
  mode-by-mode light/lens distribution, not the illumination.
- The profile's center has a parity ([OPTICAL_CAVITY_ANALYSIS](../experiments/dynamics/OPTICAL_CAVITY_ANALYSIS.md)):
  at even N it falls on a weight that exists, at odd N between two, at every
  N. The sharper focus one would expect of the first does not order the
  chains (N = 3 holds more of its spectrum on the grid than N = 6). One more
  structural axis, invisible to the γ-modulation reading.
- The cavity is a receive antenna array. [GAMMA_AS_SIGNAL](../experiments/gamma/GAMMA_AS_SIGNAL.md)
  identifies |+⟩^N as the phased-array receiver (full-rank SVD, 5
  channels); GHZ is omnidirectional with d_min = 0. Under γ₀ = const
  this becomes literal: J and topology are the antenna geometry, γ₀
  is uniform background illumination, the mode structure is the beam
  pattern. Alice designs antennas, not signals.

### Where information lives

- A Π pair has the exact rate sum `d_slow+d_fast=2Σγ=2Nγ₀` in the uniform
  case ([absorption theorem](../docs/proofs/PROOF_ABSORPTION_THEOREM.md)).
  That sum alone neither identifies a bit nor fixes a channel time scale:
  preparation and readout overlaps determine the measured response. No
  backward-decaying Π image is shown here to stabilize reception.
- The channel's dimensional ceiling under γ₀ = const is structural,
  not noise-dependent. The number of independent modes is bounded by
  the cavity's degrees of freedom, and the 15.45 bits of
  [F30](../docs/ANALYTICAL_FORMULAS.md) at N=5 (5 independent SVD
  channels) sit inside that bound. J and topology set the ceiling;
  γ₀ sets the time axis. The Shannon capacity at finite SNR is a
  separate question: scaling with N becomes a pure cavity question.
- Pure-lens modes (Pauli strings with no X or Y factor) live in a
  decoherence-free subspace: they see no γ₀ at all, couple to nothing,
  and carry no information about the cavity's response. They are the
  system's *memory*. Light modes (≥1 X/Y factor) are the system's
  *voice*. Information is voice, not memory.

### Operational scope

- All structural control levers under γ₀ = const are J-side: coupling
  strengths, topology, and cavity timing through Q. Without shared
  J-coupling there is no channel at all ([BRIDGE_CLOSURE](../experiments/crossing/BRIDGE_CLOSURE.md)).
  "γ₀ flows constantly" does NOT mean "signals flow constantly": the
  ambient light is on, but only shared cavities carry messages.
- The channel is introspective, not receptive. What an observer
  "receives" from γ₀ is their own J-and-topology reflected back through
  the cavity: self-interference under uniform illumination. "What the
  observer knows" = which modes their J, topology, and boundary
  conditions populate. The readable subspace equals the populated
  subspace: self-knowledge through shadow, operationally.
- The channel exists only during the transient. Asymptotically, γ₀
  drives each U(1) sector to the maximally mixed state
  ([EQ-005](EMERGING_QUESTIONS.md#eq-005)): γ₀ erases information from
  inside the cavity at the sector-rate. Information lives in the
  time-dependent mode trajectory before full relaxation, bounded by
  the slow-mode lifetime ~1/(2γ₀·⟨n_XY⟩_min). The signal window is
  finite and set by γ₀ itself.

This inverts the reading direction:

| [GAMMA_AS_SIGNAL](../experiments/gamma/GAMMA_AS_SIGNAL.md) reading (pre-γ₀) | γ₀ = const reading |
|---------------------------------------|--------------------------|
| Alice encodes in γ profile | Alice encodes in J (cavity structure) |
| Information is in the illumination | Information is in the shadow pattern |
| The channel carries the message | Interpretive lens: the chosen generator shapes the response |
| Noise is a signal from outside | Noise is constant light; structure is signal |
| Signal = γ variation across sites | Signal = light/lens distribution across modes |
| Capacity depends on γ variation | Capacity depends on Q = J/γ₀ |
| Sender modulates γ | Sender modulates J |
| Bit time ~ 1/γ_max | Candidate scale ~ 1/(Nγ₀) from the pair-rate sum; protocol-dependent |

The [RESONANCE_NOT_CHANNEL](../hypotheses/RESONANCE_NOT_CHANNEL.md) soundbox
image is useful here only as an interpretive lens. Under the stated model,
γ₀ is held constant and J changes the response; that operational statement
does not make the resonator identity literal or identify the microscopic
source of either parameter.

In engineering terms: a linear system under constant Markovian drive.
The transfer-function-like object is the Liouvillian resolvent
G(z) = (z − L)⁻¹, with complex poles at L's eigenvalues (decay rates
and oscillation frequencies). γ₀ is the drive strength, J shapes the
filter, the signal is the output. This dissolves the misreading that
"noise carries the signal": the drive is uniform, the filter is the
Liouvillian, and the signal is the cavity's response to constant
illumination.

Under γ₀ = const, the thirteen pieces cohere into one picture. γ₀ is
the constant ambient carrier (1, 3, 6, 11), and the cavity that shapes
it is quantitative and centered-spectrum-symmetric (4, 7, 10). The
information IS the light/lens distribution across the cavity's modes
(2, 5, 8, 9), readable only via active J-engineering (12), with no
channel existing outside the cavity (13).

## Physical implications

Two points deserve separate flagging (the others are already in the
reinterpretation bullets above):

1. **The PTF closure law is an empirical regularity, not a conservation law.**
   Σ_i ln(α_i) ≈ 0 ([PERSPECTIVAL_TIME_FIELD](../hypotheses/PERSPECTIVAL_TIME_FIELD.md))
   was conjectured to be a symmetry-protected invariant that a
   J-perturbation preserves exactly. [EQ-014](EMERGING_QUESTIONS.md#eq-014)
   closed the theorem sub-question by direct computation
   (details: [`EQ014_FINDINGS.md`](EQ014_FINDINGS.md)): the first-order
   coefficient Σ f_i = lim_{δJ→0} Σ ln(α_i(δJ))/δJ is **not zero and
   depends on the initial state**, with values from +0.05 (ψ_2) to +1.29
   (|+⟩⁷) at N=7, bond (0,1). The empirical ±0.05 tolerance PTF observed
   at |δJ| ≤ 0.1 is a combination of state-dependent first-order
   coefficients and partial second-order cancellation, not a conservation
   law. *What this means for the channel reading:* "J-perturbations
   conserve something that couples to information capacity" is falsified
   as a strict identity. It may survive as an approximate statement for
   particular initial states (ψ_2's tiny coefficient is striking and
   unexplained), but the "closure law IS the channel's conservation law"
   bridge is not available on structural grounds. The surviving question
   is why the first-order coefficient is small for ψ_2 and order-unity
   for |+⟩⁷ (tracked as EQ-014's surviving sub-question).

2. **Same light, different instruments.** Two observers with the same
   cavity see the same shadow; different J = different cavity =
   different information content. "Different observers" under
   γ₀ = const always means different cavities, never different
   illumination.

## What needs investigation

- [EQ-024](EMERGING_QUESTIONS.md#eq-024): J-modulation channel capacity. **Closed operationally 2026-04-23 evening:** C ≤ 12.07 bits at N=5 Heisenberg over F71-symmetric receivers, with structural surplus (three-class decomposition of the J-blind set; Class 3 SU(2)-Heisenberg-specific). See Update 2026-04-23 (evening) above. Surviving sub-questions tracked in EQ-024: three-class completeness, F71-breaking receiver capacity, N-scaling of the 12-bit ceiling, chromaticity of the Nelder-Mead optimum, operational meaning of the 12-vs-15 gap.

- Connection to PTF ([PERSPECTIVAL_TIME_FIELD](../hypotheses/PERSPECTIVAL_TIME_FIELD.md), [EQ-014](EMERGING_QUESTIONS.md#eq-014)):
  originally asked whether Σ_i ln(α_i) = 0 is a conservation law that
  couples to channel capacity. Answered negatively under EQ-014's
  2026-04-19 closure: not a first-order theorem, the coefficient Σ f_i
  depends on the initial state. See "Physical implications" point 1
  above. A weaker-form question survives: is there a state-specific
  invariant (valid for ψ_2-class states but not for |+⟩⁷) that could
  still tie to cavity response? This would be a restricted-initial-state
  version of the original conjecture.

- Connection to [INCOMPLETENESS_PROOF](../docs/proofs/INCOMPLETENESS_PROOF.md) Section 6 Option 2: "Noise is
  axiomatic. Like the speed of light." If γ₀ is axiomatic AND
  is the information channel, then the channel itself is axiomatic:
  not derived, not constructed, simply present. The bridge is not built.
  It IS.

- [EQ-015](EMERGING_QUESTIONS.md#eq-015): the cavity-mode-exposure formula γ_eff = γ₀ · |a_B|² ([F64](../docs/ANALYTICAL_FORMULAS.md)) on non-chain topologies and non-uniform J at N ≥ 5 is the falsification anchor for piece 6's cavity picture ([PRIMORDIAL_GAMMA_CONSTANT](../hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md)). The uniform-J chain case is effectively closed via [F65](../docs/ANALYTICAL_FORMULAS.md) (verified N=3..30 to machine precision). **EQ-015 fully closed 2026-04-24** via [F64_TOPOLOGY_GENERALIZATION](../experiments/dynamics/F64_TOPOLOGY_GENERALIZATION.md): F64 holds on chain, star, ring, complete graph, Y-tree at N=5 and N=7, both XY and Heisenberg, all B, provided degenerate perturbation theory is applied within H-degenerate subspaces. Max rel err < 0.007 at γ/J = 0.01 uniform J (< 0.001 outside the N=7 Heisenberg chain and Y-tree; the worst case falls as γ²); max rel err 0.068 under random non-uniform J in [0.5, 1.5] over 60 configurations (58/60 below 0.02, the remaining two at 0.068 and 0.027, consistent with expected second-order PT corrections). F64 is a graph-universal structural anchor for the cavity picture; it takes the rate as an input and does not test γ₀ = const. The γ/J ~ 1 regime where F64's first-order approximation breaks down is the same terrain covered by [Q_SCALE_THREE_BANDS](../experiments/gamma/Q_SCALE_THREE_BANDS.md) through different observables (W, |K_CC_pr|); not a fresh sub-case, a waiting synthesis.

- [EQ-014](EMERGING_QUESTIONS.md#eq-014) theorem sub-question closed
  2026-04-19: dense biorthogonal eigendecomposition of the full
  16384×16384 L_A was executed (C# `ptf` mode, 146 min zgeev), residual
  1e-6 after cluster-fix; first-order PT through the slow-mode bilinear
  expansion + exact RK4 ground-truth validation reproduced PTF's
  empirical α_i to 4 decimal places. Direct first-order coefficient
  extraction via δJ ∈ {0.1, 0.01, 0.001} scan confirmed Σ f_i ≠ 0 and
  state-dependent. The four original building blocks (Tr[V_L·Π_slow] = 0,
  purity decomposition, U(1) conservation, det(U) = 1) are all true; what
  does not hold is their *combination* producing Σ f_i = 0. Scripts:
  `simulations/eq014_step23_biorth.py`, `_step4567_closure.py`,
  `_validate_groundtruth.py`, `_first_order_from_rk4.py`,
  `_spectrum_check.py`. Full findings: [`EQ014_FINDINGS.md`](EQ014_FINDINGS.md).

- [EQ-017 Phase 2 hardware result](../data/ibm_chain_gamma0_april2026/):
  already attempted. On ibm_kingston the hardware fit slopes are 40–80× the
  floor prediction 2γ₀_floor (gate errors, T1 and readout the account
  given); with this protocol the floor cannot be read at current hardware
  fidelity. The synthesis is not hardware-verifiable yet; any empirical
  grounding has to come from structural predictions (palindromic spectral
  components, [F64](../docs/ANALYTICAL_FORMULAS.md) exposure ratios),
  not direct γ₀ measurement.

- Dynamical-attractor test of PTF closure ([ORTHOGONALITY_SELECTION_FAMILY](../experiments/mirror/ORTHOGONALITY_SELECTION_FAMILY.md) §4a): time-resolved Σ_i ln(α_i(t)) under uniform perturbation. If the closure deviation decays at the ~4γ₀ scale to (near) zero, [EQ-014](EMERGING_QUESTIONS.md#eq-014) surviving sub-question (state-dependence of Σ f_i) gets a geometric interpretation as distance-to-attractor. Adjacent to [EQ-024](EMERGING_QUESTIONS.md#eq-024), not part of it.

- Residual pattern in F88b-Lens after the Trotter order (Update 2026-05-18 above): with the circuit's Trotter order in the baseline ([`f88b_lens_trotter_asymmetry_test.py`](../simulations/f88b_lens_trotter_asymmetry_test.py), n = 3, γ_Z = 0.1, h_y = 0.05, γ_T1 = 0.046; the h_y a model input the Z⊗N flight does not support, and the numbers without it not recomputed), hard's Π²-odd/memory comes to 0.270 against the hardware's 0.276 and soft's to 0.758 against 0.744; the ~0.10 hard gap against the continuous baseline (0.381) is the circuit's Trotter error, which depends on the order because the one pair of terms the order swaps anticommutes for hard. What stays open is small: soft now overshoots (0.758 against 0.744), and truly reads 0.030 against 0.006 predicted, a Π²-odd/memory reading that Π²-even H plus Z-dephasing hold at zero and h_y lifts only to 0.008. The calibration-drift scan ([`simulations/f88b_lens_gamma_scan.py`](../simulations/f88b_lens_gamma_scan.py), γ_Z ∈ {0.1 ... 0.7}, γ_T1 ∈ {0.046 ... 0.2}) ran on the continuous model and did not fit the three categories at one point; with Trotter in the baseline it has not been rerun.

---

*Not a conclusion. A thread to pull.*
