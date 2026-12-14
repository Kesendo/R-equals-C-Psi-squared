# IBM Kingston Chain γ₀ Test, April 2026

Hardware data for the Phase 2 chain-mode γ₀ consistency test on IBM Kingston
(Heron r2), attempting to discriminate between the two readings of EQ-017:

- **Reading (a):** a uniform floor, 2γ₀_floor on every pair.
- **Reading (b):** the local calibration rates, γ_a + γ_b pair by pair.

These are Phase 2's letters; EQ-017's Phase 1 gives the floor the other
letter (its floor test is reading (b)).

Companion documentation: EQ-017 in [`review/EMERGING_QUESTIONS.md`](../../review/EMERGING_QUESTIONS.md) (Phase 1 analysis and Phase 2 closure); hypothesis at [`hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md`](../../hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md).

## Headline result

**The test is inconclusive at the Heron r2 fidelity level.** The hardware fit
slopes are 24.5 to 43.1 times what reading (b) predicts and 40.0 to 79.5 times
what reading (a) predicts (the analytic predictions of the simulate JSON;
against the Aer pre-scan slopes 28.5 to 55.7 and 61.1 to 109.3 times); these
are fit slopes of a log-ratio the hardware does not follow (see "Slope
comparison"). The account given is gate-error accumulation (240 native
RZZ gates at ~0.001 error each).

## What is in this directory

| File | Description |
|------|-------------|
| `chain_gamma0_hardware_20260419_110200.json` | Hardware run: 9 time points × 4 pairs × 9 Pauli bases = 324 circuits. Includes Aer pre-scan predictions for both readings, per-pair HW trajectories, slope fits, and verdict table. |
| `chain_gamma0_simulate_20260419_104408.json` | Aer density-matrix reference run with three noise profiles (none, pure_floor at γ₀_floor, pure_local at per-qubit γ_phi), at dt 0.25 μs, t_max 30 μs and 8192 shots (the hardware run: 0.5 μs, 15 μs, 2048). Run before hardware submission. |

## Experiment summary

- **Backend:** ibm_kingston (Heron r2, 156 qubits, live calibration snapshot `ibm_kingston_calibrations_2026-04-19T03_47_08Z.csv`)
- **Date:** 2026-04-19, 11:02 UTC
- **Protocol:** Prepare single excitation at chain endpoint, evolve under H = J·∑ (XX+YY)/2 via first-order Trotter, tomograph four adjacent pairs at each time point.
- **Chain:** Q12-Q13-Q14-Q15-Q19 (same 5-qubit sub-chain as Phase 1, anchors Q14/Q15 carried over from the commit 20ef49e CΨ=1/4 crossing run)
- **Trotter:** J = 1.838 MHz (extracted from RZZ gate duration assuming native angle pi/2; stored as `J_rad_per_us` in the JSON, but the value 1.838 is frequency in MHz = cycles/us, not angular frequency in rad/us which would be 11.55), dt = 0.5 us, t_max = 15 us => 30 Trotter steps, 240 native RZZ gates at longest evolution. The unit mismatch does not affect the test: eigenvector amplitudes |a_B|^2 are J-independent for uniform coupling, and the Aer reference uses the same J value, so both sides of the ratio run at one coupling.
- **Tomography:** Full 9-Pauli-basis 2-qubit state tomography on each of four pairs (Q12-Q13, Q13-Q14, Q14-Q15, Q15-Q19) at each of 9 time points
- **Shots:** 2048 per circuit
- **Total circuits:** 324 (9 × 4 × 9) submitted as 36 separate qiskit-experiments StateTomography jobs (one per pair × time point)
- **Total shots:** 663,552
- **Wall-clock:** ~7 min
- **QPU billed usage:** 3 min 30 s (actual, reported by IBM Quantum usage tracker)

The billed usage was ~17x higher than a naive shot-count estimate (663 kShots × ~5 μs/shot ≈ 3 s). The overhead comes from per-job session setup: backend compilation, pulse schedule upload, and teardown are charged per job submission, not per shot. For 36 separate StateTomography submissions that overhead dominates. For future hardware runs on Heron-class backends, budget ~5-6 s per job submission on top of the shot execution time.

## Qubit calibration at run time

| Virt | Phys | T1 (μs) | T2 (μs) | γ_phi = 1/T2 − 1/(2T1) (1/μs) |
|------|------|---------|---------|------|
| 0 | Q12 | 344 | 319 | 0.00168 |
| 1 | Q13 | 387 | 508 | 0.00067 |
| 2 | Q14 | 303 | 397 | 0.00087 |
| 3 | Q15 | 323 | 297 | 0.00182 |
| 4 | Q19 | 315 | 248 | 0.00245 |

Phase-1 γ₀_floor candidate: 0.00073 /μs (min γ_phi over the 129 non-outlier qubits of the 155 Kingston qubits).

## Observable and slope fit

For each adjacent pair (a, b), the differential observable is the log-ratio of
hardware L1(t) to the Aer noise-free Trotter reference L1_ref(t):

    log( L1_HW(t) / L1_ref(t) )  ≈  − (γ_i + γ_j) · t  +  const

The slope is read as the per-pair coherence rate γ_i + γ_j (γ_phi book),
on the premise that the unitary oscillation factors cancel in this ratio. In
the Aer pre-scan of the hardware JSON (pure_floor against none) the ratio
stays within 2.2% of 1 (the size of the floor's own decay over 15 μs, e^(−0.00146·15) = 0.978, so it does not test the cancellation).

## Slope comparison

| Pair | HW slope | Pre-scan reading (a): γ₀_floor | Pre-scan reading (b): γ_phi_local |
|------|----------|-----------------------------|------------------------------------|
| Q12-Q13 | 0.0818 | 0.0013 | 0.0029 |
| Q13-Q14 | 0.0584 | 0.0010 | 0.0020 |
| Q14-Q15 | 0.1160 | 0.0011 | 0.0021 |
| Q15-Q19 | 0.1045 | 0.0011 | 0.0022 |

All slopes in units of 1/μs. The pair-vote verdict nominally picks reading
(b) on all four pairs, but only because reading (b) is marginally closer than
reading (a) in absolute difference. From the unrounded slopes of the hardware
JSON, the hardware slopes are 61.1 to 109.3 times the floor column and 28.5 to
55.7 times the local column.

The slopes are weighted least-squares fits of log(L1_HW/L1_ref) over t > 0,
weights L1_ref, points below L1 = 10⁻³ dropped, the reference being the Aer
pre-scan's noise-free run (`fit_log_slope` in the run script, which lives
outside this repository, beside the other IBM runners in
AIEvolution.UI/experiments/ibm_quantum_tomography/run_chain_gamma0.py); that
fit reproduces the stored fields exactly. The hardware L1 does not follow the
reference's oscillation: the log-ratio sits above zero at most time points
(fitted intercepts +0.87 to +1.36), and L1_HW sits near 0.56 to 0.58 at 15 μs
on every pair. The hardware numbers are fit slopes, not the decay of the
predicted signal, and every ratio in this README is a ratio of those slopes.

## Why the test is inconclusive

Three channels outside either reading's prediction are named:

1. **Accumulated gate errors:** native RZZ on Heron r2 has ~0.001 per-gate
   error. Over 240 RZZ (t = 15 μs run) that compounds to ~21% state-fidelity
   loss before any single-qubit gate errors are counted.
2. **T1 amplitude damping:** Kingston T1 ≈ 300 μs. The circuit wall-clock
   at t = 15 μs (notional) is ~23 μs (240 RZZ × 68 ns + single-qubit
   overhead), giving ~7% amplitude-damping loss.
3. **Readout error:** Heron r2 readout assignment error varies from 1% to
   14% per qubit. Two-qubit tomography compounds this per basis setting.

The floor prediction is 2γ₀_floor = 0.00146 /μs, 40.0 to 79.5 times below the
hardware fit slopes. With this protocol it cannot be read on this device.

The L1 values at peak times reach 1.0 to 1.5. The reconstructed states are
physical (smallest eigenvalue 0.006 to 0.032 wherever L1 > 0.95); the L1
above 1 comes mostly from coherences between the pair's excitation-number
sectors (|00⟩ with |01⟩, |10⟩, and these with |11⟩), which a
single-excitation pair state does not carry.

## Structure of the JSON

```
{
  "mode": "hardware",
  "timestamp": "20260419_110200",
  "backend": "ibm_kingston",
  "chain_phys": [12, 13, 14, 15, 19],
  "pairs_virt": [[0,1], [1,2], [2,3], [3,4]],
  "J_rad_per_us": 1.838,
  "dt_us": 0.5,
  "tmax_us": 15.0,
  "shots": 2048,
  "gamma_0_floor_per_us": 0.00073,
  "qubit_T1_us": [...], "qubit_T2_us": [...],
  "gamma_phi_local_per_us": [...],
  "t_us_grid": [...],
  "aer_prescan_trajectories": {  // Aer reference runs (none, pure_floor, pure_local)
    "none":       { "Q12-Q13": [entries], "Q13-Q14": [...], ... },
    "pure_floor": { ... },
    "pure_local": { ... }
  },
  "aer_prescan_slopes": {...},
  "hw_trajectories": {
    "Q12-Q13": [ { "t_us": ..., "CPsi": ..., "Purity": ...,
                   "L1": ..., "rho2_real": [[...]], "rho2_imag": [[...]],
                   "wall_time_s": ... } ],
    ...
  },
  "hw_slope_fits": {...},
  "verdict_votes": {"floor (a)": 0, "local (b)": 4, "inconclusive": 0}
}
```

Each trajectory entry stores the full reconstructed 4×4 pair density matrix
(real and imaginary parts), enabling re-analysis under alternative
observables (concurrence, negativity, fidelity against specific targets).

## Closure

EQ-017 Phase 2 closed as `inconclusive due to hardware fidelity limit`.
In the Aer pre-scan of the hardware JSON the ratio stays within 2.2% of 1
(pure_floor against none); the hardware L1 does not follow the reference's
oscillation. 2γ₀_floor and γ_a + γ_b are the pair's coherence rates without hopping; the
chain's own prediction under the same rates is the Aer pre-scan, which a
single-excitation Trotter model with those rates reproduces to 4·10⁻⁹
([`eq017_prescan_trotter_model.py`](../../simulations/gamma/eq017_prescan_trotter_model.py)). Its floor slopes
are 0.65 to 0.89 of 2γ₀_floor and its local slopes 0.52 to 1.28 of γ_a + γ_b,
not in their order, because the hopping carries undephased population into the
pair coherence. Heron r2's fit slopes sit 40.0 to 79.5 times
above the analytic floor prediction and 24.5 to 43.1 times above the
analytic local one.

## Re-analysis

The JSON files are self-contained: all parameters, trajectories, density
matrices, and pre-scan predictions are present. Any slope-refit, alternative
observable (concurrence, negativity, fidelity to specific chain modes), or
comparison against a different γ₀ candidate can be performed from these two
files alone without re-running hardware.

The run script (`run_chain_gamma0.py`) and the Aer noise-model builders live
in a private companion IBM experiments repository outside this R=CΨ² tree,
consistent with the separation between theory artefacts and QPU
infrastructure. Re-running the hardware measurement costs ~0.2 min billed
QPU on any Heron r2 backend plus queue time, and requires an IBM Quantum
account with access to that backend family.
