# Block-CΨ Saturation on IBM Kingston (Theorems 1 and 3 on hardware)

**Tier:** 2 (hardware-verified)
**Date:** 2026-05-08
**Status:** the state of Theorem 1 reaches 88.2% of the 1/4 ceiling on Kingston q13–q14. Over five delays its C_block falls log-linearly (R² = 0.9977 for one exponential with a free start), 1.72 times faster than the smaller calibrated T2 of the pair gives, which is an echo value, while this run has no echo.

---

## What this means

The framework's PROOF_BLOCK_CPSI_QUARTER carries three theorems about the block-purity content `C_block` on the (popcount-n, popcount-(n+1)) coherence block of any density matrix. This run belongs to two of them:

- **Theorem 1:** the canonical Dicke superposition `(|D_n⟩+|D_{n+1}⟩)/√2` saturates `C_block = 1/4` exactly, in every block; at c = 1, the block flown here, that is two cells of |1/(2√2)|². This is the universal Mandelbrot-cardioid ceiling; the Dicke state is one C_block maximiser of a continuous family, and up to one phase per basis state the unique maximiser of the full CΨ_block.
- **Theorem 3:** under Z-dephasing γ on each site and no bonds, `C_block(t)` is a sum of exponentials `exp(−4γ·(2k+1)·t)`, one per Hamming distance 2k+1 present in the block. At chromaticity c = 1, the block (0,1) flown here at N = 2, every cell has Hamming distance 1 and the trajectory is the single exponential `C_block(t) = (1/4)·exp(−4γ·t)`, from the ceiling down to zero.

(Theorem 2 of the same proof, the universal upper bound `C_block ≤ 1/4` for any density matrix, is not directly tested by this single-state run; the run is consistent with it because the measured value never exceeds 1/4.)

The previous IBM lens runs (2026-04-26 framework_snapshots) probed `|+−+⟩`, which sits structurally far from the Dicke maximiser; the lens never approached the ceiling. This run prepares the state of the ceiling on two qubits and watches C_block slide down from there.

## The protocol

- **Initial state:** `(|D_0⟩+|D_1⟩)/√2 = (|00⟩ + (|01⟩+|10⟩)/√2)/√2` on 2 qubits. Prep via Qiskit `StatePreparation` compiled to native gates by transpiler.
- **Backend:** ibm_kingston, q13–q14 (best 2-qubit pair from the 2026-05-08T02:37:30Z calibration: T2_min = 480 μs, CZ error 1.5e-3, chain score 972).
- **Evolution:** free decay, dephasing and relaxation together, during a Qiskit `delay(t, qubits, ns)` instruction between prep and tomography. No gate acts during the delay. The coherences turn all the same, and the populations relax ([F112 lens](F112_HARDWARE_LENS_KINGSTON.md)); C_block adds up |ρ_ab|² and does not see a turn that is the same in every shot. One that differs from shot to shot it reads as fading, because nothing in the delay refocuses it.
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

Tr(ρ) = 1 at every point by construction, since ⟨II⟩ = 1 goes in.

**Theorem 1 anchor:** C_block(t=0) = 0.2205, that is 88.2% of the 1/4 ceiling. The 12% gap is the state-prep + tomography fidelity floor (q13 readout 0.5%, q14 readout 2.7%, plus the native gates of `StatePreparation` plus the basis-rotation Hadamard / S†H per qubit).

**Theorem 3 trajectory:** unconstrained log-linear fit on the 5 t-points yields γ_fit = 1.795e-3 μs⁻¹ with R² = 0.9977. The fit starts at C_block ≈ 0.234, above the measured 0.2205, and ends at 0.0074, the measured value. The closed form `C_block(t) = (1/4)·exp(−4γ·t)` has its start fixed; fitted that way, with γ alone free, R² is 0.9967 and the rate 1.77 times the calibrated one in place of 1.72. R² hardly tells the two fits apart, but the first value does: it lies about 7 standard deviations of the shot noise below 1/4, and 3 below the start of the free fit. With nothing fitted, the start at 1/4 and γ from the calibrated T2, it gives 0.0338 at the last delay.

**Conversion to T2:** in the formula Z-dephasing acts alone, and there γ = 1/(2·T2). The rates here hold relaxation too: with the calibrated T1 (334.7 μs for q13, 293.3 μs for q14) it makes up 72% and 87% of the calibrated 1/T2. So γ_fit stands for the whole fading and is not the Z-dephasing rate of these qubits ([the T₂ → γ conversion](../../docs/GLOSSARY.md#the-t₂--γ-conversion) has the form for that). From the fitted γ:
- T2_eff = 1/(2·γ_fit) = 278.5 ± 12 μs.
- T2_min(calibration) = 480 μs.
- T2_min / T2_eff = 1.72 ± 0.07.

The errors are shot noise alone, from simulated repeats of the tomography with its nine settings. The fit counts the five logarithms alike, and with χ² = 14 on 3 degrees of freedom it does not pass through the values within that noise. Weighted with the noise, one exponential does (χ² = 4): it starts at 0.222 and gives T2_eff = 292 ± 7 μs and a ratio of 1.64 ± 0.04.

Hardware decoheres on this protocol about **1.72× faster** than the smaller calibrated T2 predicts. What makes the gap is open. The nearest candidate is the yardstick: IBM's calibrated T2 is a Hahn-echo value, and here the qubits decay freely. Such a comparison can be far off, and by a different factor each day: on Kingston q14–q15 a Bell pair reached CΨ = 1/4 about 1.3 times sooner than its echo T2 gives on 2026-04-16 and 9 times sooner on 2026-04-26 ([Critical Slowing](../crossing/CRITICAL_SLOWING_AT_THE_CUSP.md)), and on Torino q52 the free decay was 2.7 times faster ([IBM Quantum Tomography](IBM_QUANTUM_TOMOGRAPHY.md)). This run has no separate measurement of the free decay of its two qubits, so it cannot decide it. An error of preparation, basis rotations or readout that multiplies C_block by the same factor at all five delays does not: γ_fit is the slope of a fit with a free intercept, and such a factor moves only the intercept. An offset that is the same at all delays would move the slope.

**The two qubits do not fade alike.** At N = 2 the block between 0 and 1 excitations is made of two coherences, one for each qubit, with the other in |0⟩. One passes for a single exponential, T2 = 358 ± 12 μs (weighted with the noise, χ² = 4 on 3). The other falls faster, and not as one exponential (χ² = 15 on 3): from one delay to the next its T2 is 236, 252, 133 and 129 μs, the last of them from a value with 80% shot noise. So 278.5 μs and 1.72 are numbers for the pair and not the rate of either qubit. The calibration had 480 μs for q13 and 511.5 μs for q14; the file names the pair without saying which qubit is which in the strings.

**Note (2026-08-05): the analysis above is on the right book, but the pre-flight planner was not, and the difference would have inverted this finding.** `simulations/block_cpsi_run_planner_2026_05_08.py` estimated the target rate as γ_eff = 1/T2_min = 2.0833e-3 μs⁻¹, and instructed to compare γ_fit against it. Run literally, that comparison gives γ_fit/γ_eff = 0.862: the hardware would read as **13.8% better than its own T2**. The D[Z] rate reproducing T2_min = 480 μs is 1/(2·T2_min) = 1.0417e-3 μs⁻¹, and against that γ_fit/γ_eff = 1.72, which is the number this section already reports, because the conversion `T2_eff = 1/(2·γ_fit)` used here was correct all along. The planner is now on the same book (its pre-flight prediction at t = T2_min moves from C_block = 0.0046 to 0.0338, against the measured 0.0074). Nothing in the measured trajectory, the fit, or the 1.72× conclusion changes. Recorded because the doubled rate happened to land the pre-flight prediction *near* the measurement and so would have hidden the 1.72× entirely: see `docs/GLOSSARY.md`, "The T2 → γ conversion".

What keeps the state from the 1/4 at each of the five times, the purity it lacks and its overlap with the turned copy Z^N·ρ·Z^N, and the relaxation towards |00⟩ that shows in the populations from the start: [Who Sits on the Quarter](../crossing/WHO_SITS_ON_THE_QUARTER.md).

## Reading

The run prepares the state of the 1/4 ceiling and watches it slide. Three takeaways:

1. **Hardware comes close to the 1/4 ceiling.** The ideal state `(|D_0⟩+|D_1⟩)/√2` is exactly on it, and the state prepared on Kingston reached 88% of it.
2. **C_block falls close to log-linearly.** It drops by a factor of 30 over the five delays, and one exponential describes that. The shape does not single out Theorem 3: relaxation alone, with one T1 for both qubits, gives this block a single exponential too. The rate is fitted and not predicted, and the two qubits, each on its own, do not share one (above).
3. **The block fades 1.72 times faster than the smaller calibrated T2 says.** This number belongs to q13–q14 on that day. It compares a free decay with an echo T2, and what makes it is open (see the conversion to T2 above).

## Cross-references

- [PROOF_BLOCK_CPSI_QUARTER.md](../../docs/proofs/PROOF_BLOCK_CPSI_QUARTER.md): Theorems 1 and 3, anchored by this run, and Theorem 2, the bound it is consistent with.
- `compute/RCPsiSquared.Core/F86/BlockCoherenceContent.cs`: state-level helper used both in the C# typed claim and (via Python re-implementation) in the analysis here.
- `compute/RCPsiSquared.Core/F86/IbmBlockCpsiHardwareTable.cs`: the existing table for the 2026-04-26 `|+−+⟩` runs (parallel data, different protocol).
- `compute/RCPsiSquared.Core/Confirmations/ConfirmationsRegistry.cs`: entry `block_cpsi_saturation_kingston_may2026`.
- `simulations/framework/confirmations.py`: Python registry mirror.
- `simulations/block_cpsi_run_planner_2026_05_08.py`: calibration-driven run planner.
- `simulations/block_cpsi_saturation_fits.py`: the fits on this page, from the raw file.
- `data/ibm_block_cpsi_saturation_may2026/block_cpsi_saturation_hardware_ibm_kingston_20260508T032749Z.json`: raw 16-Pauli expectations + reconstructed C_block per t. Its field `gamma_eff_per_us_calibration` is 1/T2, twice the rate used on this page.
- The submission script that produced the JSON lives in an external IBM Quantum pipeline outside this repository (a separate Qiskit + qiskit-ibm-runtime workspace); the repo carries the data, the writeup, and the typed claim, not the API-bound submitter.
