# Block-CΨ Saturation on IBM Kingston (Theorems 1 + 3 hardware anchor)

**Tier:** 2 (hardware-verified)
**Date:** 2026-05-08
**Status:** Theorem 1 saturation confirmed at 88.2% of the 1/4 ceiling on Kingston q13–q14. Theorem 3 closed-form trajectory fits 5 t-points with R² = 0.9977.

---

## What this means

The framework's PROOF_BLOCK_CPSI_QUARTER carries three theorems about the block-purity content `C_block` on the (popcount-n, popcount-(n+1)) coherence block of any density matrix. This run anchors two of them:

- **Theorem 1:** the canonical Dicke superposition `(|D_n⟩+|D_{n+1}⟩)/√2` saturates `C_block = 1/4` exactly, in every block; at c = 1, the block flown here, that is two cells of |1/(2√2)|². This is the universal Mandelbrot-cardioid ceiling; the Dicke state is one C_block maximiser of a continuous family, and up to one phase per basis state the unique maximiser of the full CΨ_block.
- **Theorem 3:** under Z-dephasing γ on each site and no bonds, `C_block(t)` is a sum of exponentials `exp(−4γ·(2k+1)·t)`, one per Hamming distance 2k+1 present in the block. At chromaticity c = 1, the block (0,1) flown here at N = 2, every cell has Hamming distance 1 and the trajectory is the single exponential `C_block(t) = (1/4)·exp(−4γ·t)`, from the ceiling down to zero.

(Theorem 2 of the same proof, the universal upper bound `C_block ≤ 1/4` for any density matrix, is not directly tested by this single-state run; the run is consistent with it because the measured value never exceeds 1/4.)

The previous IBM lens runs (2026-04-26 framework_snapshots) probed `|+−+⟩`, which sits structurally far from the Dicke maximiser; the lens never approached the ceiling. This run is the first that puts hardware *on* the ceiling and watches it slide down.

## The protocol

- **Initial state:** `(|D_0⟩+|D_1⟩)/√2 = (|00⟩ + (|01⟩+|10⟩)/√2)/√2` on 2 qubits. Prep via Qiskit `StatePreparation` compiled to native gates by transpiler.
- **Backend:** ibm_kingston, q13–q14 (best 2-qubit pair from the 2026-05-08T02:37:30Z calibration: T2_min = 480 μs, CZ error 1.5e-3, chain score 972).
- **Evolution:** native T2 dephasing during a Qiskit `delay(t, qubits, ns)` instruction between prep and tomography. No active Hamiltonian; the dynamic is decoherence only.
- **Tomography:** 9-Pauli on the 2 qubits per t-point. 16 expectation values reconstructed (15 non-trivial + ⟨II⟩). ρ rebuilt as `ρ = (1/4) Σ ⟨σ_α⊗σ_β⟩ σ_α⊗σ_β`.
- **t-grid:** `[0, 120, 240, 360, 480]` μs (linear from 0 to T2_min, 5 points). 4096 shots per setting.
- **Total:** 45 circuits in one Batch, ~50 s session (job ID `d7ulfjdpa59c73b4rttg`).

## Results

| t (μs) | C_block(0,1) | % of 1/4 | C_block(1,2) | purity Tr(ρ²) |
|--------|--------------|----------|--------------|---------------|
|     0  | 0.2205       | **88.2%** | 0.0001       | 0.914         |
|   120  | 0.1023       | 40.9%     | 0.0001       | 0.707         |
|   240  | 0.0458       | 18.3%     | 0.0000       | 0.670         |
|   360  | 0.0166       | 6.6%      | 0.0000       | 0.717         |
|   480  | 0.0074       | 2.9%      | 0.0000       | 0.772         |

Tr(ρ) = 1.000 at every point (sanity check on the reconstruction).

**Theorem 1 anchor:** C_block(t=0) = 0.2205, that is 88.2% of the 1/4 ceiling. The 12% gap is the state-prep + tomography fidelity floor (q13 readout 0.5%, q14 readout 2.7%, plus `StatePreparation` decomposed to ~3 native gates plus the basis-rotation Hadamard / S†H per qubit).

**Theorem 3 trajectory:** unconstrained log-linear fit on the 5 t-points yields γ_fit = 1.795e-3 μs⁻¹ with R² = 0.9977. The fit's effective t=0 intercept lands at C_block ≈ 0.233 (close to the measured 0.2205, which itself is 88.2% of the algebraic 1/4 ceiling); from that intercept the late-time tail predicts 0.0075 at t = T2_min, against the measured 0.0074 (one-digit residual). The closed-form `C_block(t) = (1/4)·exp(−4γ·t)` is the underlying structural prediction; the prep-fidelity floor shifts the operational intercept down from 0.25 to 0.233 but leaves the slope (and hence γ_fit) intact.

**Conversion to T2:** the formula's γ corresponds to per-site Lindblad Z-dephasing rate. The IBM-calibration T2 maps to γ = 1/(2·T2). From the fitted γ:
- T2_eff = 1/(2·γ_fit) = 278.5 μs.
- T2_min(calibration) = 480 μs.
- T2_min / T2_eff = 1.72.

Hardware decoheres on this protocol about **1.72× faster** than pure single-qubit T2 alone predicts. The gap quantifies the contributions from CZ-gate noise during prep, tomography-basis rotations, readout, and any correlated dephasing channels beyond the per-qubit T2 model.

**Note (2026-08-05): the analysis above is on the right book, but the pre-flight planner was not, and the difference would have inverted this finding.** `simulations/block_cpsi_run_planner_2026_05_08.py` estimated the target rate as γ_eff = 1/T2_min = 2.0833e-3 μs⁻¹, and instructed in as many words to "compare γ_fit against γ_eff from calibration". Run literally, that comparison gives γ_fit/γ_eff = 0.862: the hardware would read as **13.8% better than its own T2**, which a protocol carrying state prep, basis rotations and readout cannot be. The D[Z] rate reproducing T2_min = 480 μs is 1/(2·T2_min) = 1.0417e-3 μs⁻¹, and against that γ_fit/γ_eff = 1.72, which is the number this section already reports, because the conversion `T2_eff = 1/(2·γ_fit)` used here was correct all along. The planner is now on the same book (its pre-flight prediction at t = T2_min moves from C_block = 0.0046 to 0.0338, against the measured 0.0074). Nothing in the measured trajectory, the fit, or the 1.72× conclusion changes. Recorded because the doubled rate happened to land the pre-flight prediction *near* the measurement and so would have hidden the 1.72× overhead entirely: see `docs/GLOSSARY.md`, "The T2 → γ conversion".

What keeps the state from the 1/4 at each of the five times, the purity it lacks and its overlap with the turned copy Z^N·ρ·Z^N, and the relaxation towards |00⟩ that shows in the populations from the start: [Who Sits on the Quarter](../crossing/WHO_SITS_ON_THE_QUARTER.md).

## Reading

This is the first hardware run that places a state *on* the 1/4 ceiling and watches it slide. Three structural takeaways:

1. **The 1/4 ceiling is operationally reachable.** The Mandelbrot-cardioid cusp is not just a Tier-1 algebraic boundary; the specific state `(|D_0⟩+|D_1⟩)/√2` saturates it at the ideal level and reaches 88% of it on Kingston hardware.
2. **The closed-form `(1/4)·exp(−4γt)` is a real prediction, not a model.** R² = 0.9977 across 5 t-points spanning two orders of magnitude in C_block (0.22 → 0.007) is much sharper than typical hardware-vs-prediction comparisons. The trajectory shape is correct; only the rate differs from the pure-T2 prediction by the 1.72× hardware factor.
3. **The 2-qubit Dicke-prep + tomography pipeline has a 1.72× decoherence overhead** beyond the per-qubit calibration T2. This number is now a reusable reference for any future C_block-style measurement on Heron r2 backends.

## Cross-references

- [PROOF_BLOCK_CPSI_QUARTER.md](../../docs/proofs/PROOF_BLOCK_CPSI_QUARTER.md): Theorems 1 and 3, anchored by this run, and Theorem 2, the bound it is consistent with.
- `compute/RCPsiSquared.Core/F86/BlockCoherenceContent.cs`: state-level helper used both in the C# typed claim and (via Python re-implementation) in the analysis here.
- `compute/RCPsiSquared.Core/F86/IbmBlockCpsiHardwareTable.cs`: the existing table for the 2026-04-26 `|+−+⟩` runs (parallel data, different protocol).
- `compute/RCPsiSquared.Core/Confirmations/ConfirmationsRegistry.cs`: entry `block_cpsi_saturation_kingston_may2026`.
- `simulations/framework/confirmations.py`: Python registry mirror.
- `simulations/block_cpsi_run_planner_2026_05_08.py`: calibration-driven run planner.
- `data/ibm_block_cpsi_saturation_may2026/block_cpsi_saturation_hardware_ibm_kingston_20260508T032749Z.json`: raw 16-Pauli expectations + reconstructed C_block per t.
- The submission script that produced the JSON lives in an external IBM Quantum pipeline outside this repository (a separate Qiskit + qiskit-ibm-runtime workspace); the repo carries the data, the writeup, and the typed claim, not the API-bound submitter.
