# IBM Hardware: Receiver Engineering on Kingston (Heron r2)

**Status:** Run 1 complete 2026-04-24: bonding:2 above alt-z-bits on MI(0, 4) beyond shot noise (ratio 2.80, 68% range 2.5–3.0). The measured states carry parity-odd letters the circuit cannot write, so the size of the ratio is not read against the 2.32 of the same circuit without noise. Both MI are far below the decision matrix's positive branch.
**Date:** 2026-04-24
**Authors:** Thomas Wicht, Claude (Opus 4.7)
**Pipeline:** `D:\Entwicklung\Projekte\.NET Projekte\AIEvolution\AIEvolution.UI\experiments\ibm_quantum_tomography` (external)
**Budget context:** IBM gifted 180 QPU minutes (April 2026 through April 2027), ~15 min/month average. Every run must be planned to preserve reserve.
**See also:** [Receiver choice beats γ-profile engineering](../gamma/RECEIVER_VS_GAMMA_SACRIFICE.md), [IBM quantum tomography](IBM_QUANTUM_TOMOGRAPHY.md), [F75](../../docs/ANALYTICAL_FORMULAS.md), [primordial gamma as framework constant](../../hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md)

<!-- STAGE 0 SWEEP RECORD (the run read at its precision, 2026-12-12)
docs/ANALYTICAL_FORMULAS.md: F67 (the k = 1 mode beside a reference qubit on an XY chain under endpoint dephasing) and F71 (the c₁ bond mirror) are not this run's prediction; F65 carries the bonding modes of the open XX chain, F75 the mirror-pair MI of a mirror-symmetric single-excitation state, F76 its decay under γ₀; none of them is the Trotter circuit at t = 0.8. F61, the n_XY parity selection rule (the Z⊗N conjugation of docs/SYMMETRY_FAMILY_INVENTORY.md, bit_a), is the rule the section on letters the circuit cannot write applies gate by gate. Before the run the page set itself against the PeakMI comparison of experiments/gamma/RECEIVER_VS_GAMMA_SACRIFICE.md (γ₀ = 0.05) and its own Aer runs and decision matrix.
docs/proofs/, docs/GLOSSARY.md: nothing on this run.
fw.Confirmations: this run is bonding_mode_receiver; chiral_mirror_law reads the Marrakesh run of the next day (data/ibm_k_partnership_april2026), the K-partnership circuit with XX + YY only; marrakesh_transverse_y_field_detection reads the same Z⊗N mirror on Marrakesh and finds it broken; pi_protected_xiz_yzzy reads an X^⊗3 parity zero on Marrakesh hardware.
docs/CAUGHT_ERRORS.md: the entry of 2026-12-12 on the dwell entry's frame left this entry's "Confirms F67 + F71" open. Its neighbour in kind is the Kingston dwell run of 2026-04-16 (entry 2026-12-11), whose page experiments/crossing/CRITICAL_SLOWING_AT_THE_CUSP.md finds weight in coherences that dephasing and damping never fill; no shared cause read.
Zeros forced by a symmetry and read nonzero on hardware, other symmetries, the same kind of reading: README §5 and experiments/hardware/REALITY_WINDOW_HARDWARE_PREDICTION.md, DRIVE_FRAME_HARDWARE_PREDICTION.md (odd-Y readings), X3_WINDOW_HARDWARE_PREDICTION.md, and experiments/hardware/MARRAKESH_THREE_LAYERS.md, a 3-step Trotter circuit at δt = 0.267 on Marrakesh (three qubits, other Hamiltonians), whose symmetry-forced zero letters read at most 0.022, 0.098 and 0.062, against one-site parity-odd letters up to 0.25 here.
experiments/hardware/IBM_K_PARTNERSHIP_SKETCH.md: the Marrakesh run and its K-partner deviations, read off MI values that carry the same kind of letters (the script's section 5).
experiments/mirror/THE_CHANNEL_BOTH_WAYS_ON_A_PATH.md: names this run's end-pair tomography as the nearest instrument for a design not flown; the letters here bear on it.
OpenArcs registry, Claim graph, Diagnostics witnesses: nothing on this run beyond the registry entry; HardwareConfirmationClaim does not wrap it.
-->

---

## What this tests

The receiver-engineering finding (N=5 through N=13 in simulation): under γ₀ = const, uniform J, Heisenberg chain, **the bonding mode k=2 (the single-excitation sine mode |ψ₂⟩ of the uniform open XX chain, one of F65's bonding modes) beats alt-z-bits |01010⟩ on the peak over time of MI(site 0, site N-1)**, the best bonding mode by a factor that grows superlinearly with N (1.39× at N=5, 4.59× at N=13).

The IBM test asks: **does the ordering survive real hardware**? The circuit carries no engineered dephasing: it runs the Trotterised Heisenberg evolution to the fixed time t = 0.8, and the device's own noise is the only decoherence.

Null outcome: both receivers degrade to near-zero MI(0, N-1). Means gate noise dominates; receiver choice doesn't matter.
Positive outcome: bonding:2 measurably beats alt-z-bits.
Intermediate outcome: both give nonzero but reduced MI; receiver advantage shrinks. Quantifies real-hardware overhead.

## Minimum viable experiment (MVE)

**Target:** one decisive comparison at N=5, single evolution time t = 0.8, two receivers.

**Circuit A** (alt-z-bits baseline):
1. State prep: X on qubits 1, 3 (logical sites 1, 3 of the N=5 chain, flipping them to \|1⟩).
2. Trotterised uniform Heisenberg evolution for t = 0.8, 2-3 Trotter steps on bonds (0,1), (1,2), (2,3), (3,4).
3. Basis-rotate qubits 0, 4 according to Pauli setting (one of XX, XY, XZ, YX, YY, YZ, ZX, ZY, ZZ).
4. Measure Z on all 5 qubits, extract 2-qubit marginal on (0, 4).
5. Repeat for 1000 shots × 9 Pauli settings.
6. Reconstruct ρ_{0,4} via linear inversion, compute MI(0, 4).

**Circuit B** (bonding:2 receiver):
1. State prep for |ψ_2⟩ = (|1_0⟩ + |1_1⟩ − |1_3⟩ − |1_4⟩)/2:
   - Prepare |L⟩ = (|1_0, 0_1⟩ + |0_0, 1_1⟩)/√2 on qubits (0, 1): H_0 · CNOT(0, 1) · X_1, 3 gates.
   - Prepare |R⟩ = (|1_3, 0_4⟩ + |0_3, 1_4⟩)/√2 on qubits (3, 4): 3 gates.
   - Create (|L, vac_R⟩ − |vac_L, R⟩)/√2 via ancilla or long-range CNOT. 3-4 extra two-qubit gates.
2. Trotterised Heisenberg evolution as above.
3. Basis rotation + measurement as above.
4. MI(0, 4) reconstruction.

**Shot budget per circuit:**
- 9 Pauli settings × 1000 shots = 9000 shots.
- 9 jobs with ~6s session overhead each = ~55s QPU time + shots themselves.
- Estimate 2-3 QPU minutes per circuit.

**Total MVE QPU budget: 5-7 QPU minutes.** Less than one month's average allocation.

## Hardware result (Kingston Heron r2, 2026-04-24, Run 1)

**Live QPU run** at N=5, path [31, 32, 33, 34, 35], t=0.8, 3 Trotter steps, 8192 shots per Pauli setting, 9 Pauli bases, 2 receivers (alt-z-bits by X gates, bonding:2 by Qiskit's `StatePreparation`), total 18 StateTomography circuits. QPU cost: ~2 minutes, 1.1% of annual budget.

Kingston calibration (2026-04-24, 12:03 UTC, the cached file the run used, in the data folder): T1 267-365 μs, T2 267-454 μs, T2* ~107-182 μs, readout errors 2-3%, SX gate errors <0.03%, 2-qubit (CZ) gate errors 0.16-0.25%.

| Receiver | MI(0, 4) hardware | S(ρ_AB) | Purity |
|----------|-------------------|---------|--------|
| alt-z-bits \|01010⟩ | **0.0731** | 1.479 | 0.425 |
| bonding:2 | **0.2049** | 1.669 | 0.354 |

**Ratio bonding:2 / alt-z-bits = 2.80×** on Kingston.

**Shot noise.** A parametric bootstrap from the two stored states (9 bases × 8192 shots, linear inversion, nearest density matrix; [`receiver_hardware_precision.py`](../../simulations/hardware/receiver_hardware_precision.py), section 2) gives 68% ranges of 0.069–0.080 for alt-z-bits and 0.196–0.215 for bonding:2, and for the ratio 2.53–3.04 (95%: 2.32–3.32). The ordering stands beyond shot noise.

**Like for like.** The run tests the 3-step Trotter circuit at t = 0.8, so that circuit is the comparison (section 3):

| At t = 0.8 | MI(0, 4) alt-z-bits | MI(0, 4) bonding:2 | ratio |
|------------|---------------------|--------------------|-------|
| Heisenberg evolution, exact, no noise | 0.995 | 1.454 | 1.46 |
| The 3-step Trotter circuit, no noise | 0.479 | 1.112 | 2.32 |
| The same circuit in Aer, Kingston T1 and T2 | 0.466 | 1.060 | 2.27 |
| **Kingston** | **0.073** | **0.205** | **2.80** |

The step from 1.46 to 2.32 belongs to the circuit and comes before any noise: three first-order steps of dt = 0.27 stay far from the exact evolution (the operator norm of the difference is 1.25 at t = 0.8). The Aer model, thermal relaxation on the gates and nothing else, keeps 97% and 95% of the noiseless MI. Kingston reads 15% and 18% of it. By the decision matrix below, set from the Aer values, the run sits far below the positive branch (0.3–0.5 and 0.7–1.1) and at the edge of the first, noise-dominated one (both MI < 0.2): alt-z-bits well below 0.2, bonding:2 at 0.205 with about 28% of its bootstrap draws below.

**Letters the circuit cannot write.** Every gate of the evolution, an XX, YY or ZZ rotation, commutes with the parity Z^⊗5 (the n_XY parity of F61's selection rule, here gate by gate), and both prepared states have definite parity, so the end pair's state commutes with Z₀Z₄ and its eight parity-odd letters (IX, IY, XI, YI, XZ, YZ, ZX, ZY) are zero. Dephasing, damping and depolarising acting between any two of these gates keep them zero, since each commutes with conjugation by Z^⊗5 (section 4 puts each after every gate on every qubit, and the length stays exactly 0). In Aer the relaxation acts inside the compiled gates, where a change of basis can turn it into a channel that crosses parity, the damping's arrow I → Z into I → X or I → Y (section 4 shows damping turned into the H frame writing the letters), and in the stored Aer states the eight letters reach a length of 0.004. On Kingston the length is 0.45 for alt-z-bits and 0.36 for bonding:2, where shot noise alone gives about 0.04 (99th percentile). Readout writes almost none of them: the calibration of the day gives the two end qubits offsets of −0.006 and +0.009, which on a parity-even state write a length of about 0.02, and one end qubit reads −0.250 in X under alt-z-bits and +0.011 under bonding:2, where readout puts the same offset in both circuits.

So the measured states are not states this circuit and its relaxation make, and how much of the two MI values, and of their ratio, comes with these letters the data do not settle. Averaging each state with its Z₀Z₄ image removes them and keeps the ordering in the frame the qubits were read in (ratio 1.42, 95% range 1.17–1.73). That is not the circuit's ratio either: the average adds correlation as well as removing it (alt-z-bits rises from 0.073 to 0.086), and the letters it keeps are not the circuit's (the ZZ letter reads +0.010 and +0.203 on Kingston, −0.552 and −0.516 in the noiseless circuit, −0.543 and −0.504 in Aer). What writes the letters is not in the data.

The Marrakesh run of the next day (the [K-partnership run](IBM_K_PARTNERSHIP_SKETCH.md): XX + YY only, bonding:1 to bonding:5, another device and path) carries the same kind of letters, length 0.30–0.45 for every mode against about 0.04 from shot noise (99th percentile, section 5). They are not particular to one device; where they are written, in the preparation, the evolution or the tomography, the data do not say.

Data: [`data/ibm_receiver_engineering_april2026/`](../../data/ibm_receiver_engineering_april2026/README.md).

## Aer predictions (2026-04-24, before the run)

Aer, density-matrix method, with `build_kingston_noise_model` from the 2026-04-24 calibration CSV (thermal relaxation on the gates, no gate depolarising and no readout error), 5-qubit path [31, 32, 33, 34, 35], 3 Trotter steps, t = 0.8; the reduced state is read from the saved density matrix, so it carries no shot noise. The noiseless column is the same circuit without noise, computed for the comparison (script section 3):

| Receiver | MI(0, 4) noiseless circuit | MI(0, 4) Aer+Kingston | Retention |
|----------|----------------------------|------------------------|-----------|
| alt-z-bits \|01010⟩ | 0.479 | **0.466** | 97% |
| bonding:2 | 1.112 | **1.060** | 95% |

**Aer ratio: bonding:2 / alt-z-bits = 2.27×**, beside the noiseless circuit's 2.32: under this model both receivers keep nearly all of their MI.

With T2* correction (divide Hahn-T2 by 2.5): alt-z-bits drops to 0.452, bonding:2 to 1.006, ratio 2.23×. Robust to the T2 vs T2* assumption.

Decision matrix for MVE (actual Kingston hardware):
- Both MI < 0.2: noise-dominated. Escalate to error-mitigation (ZNE, DD).
- alt-z-bits ~ 0.3-0.5, bonding:2 ~ 0.7-1.1 (ratio ≥ 1.5×): **positive, receiver engineering confirmed on hardware**.
- alt-z-bits ≥ bonding:2: framework prediction wrong on hardware. Would need to reconsider.

## Fuller protocol

**Sweep 1: evolution time**. 6 points at t = 0.1, 0.3, 0.5, 0.8, 1.2, 2.0. Confirms the peak-at-t=0.8 prediction.
- Per receiver: 6 × 9 × 1000 shots = 54,000 shots, ~15 min QPU.
- Two receivers: 30 min QPU.

**Sweep 2: receiver menu**. alt-z-bits, bonding:1, bonding:2, bonding:3 at t = 0.8. Reads the mode-k ordering on hardware.
- 4 × 9 × 1000 shots = 36,000 shots, ~10 min QPU.

**Sweep 3: chain length**. N = 5, 7 at bonding:2 + alt-z-bits, t near each peak. Confirms advantage grows with N.
- 2 × 2 × 9 × 1000 = 36,000 shots, ~10 min QPU.

**Total fuller-protocol QPU budget: ~50-60 QPU minutes** (if all three sweeps run). Commits ~1/3 of annual budget; reserve ~120 min for follow-ups.

## Hardware considerations

**State-prep cost.** Alt-z-bits is 2 single-qubit gates. Bonding:2 needs ~6-8 two-qubit gates on Heron's heavy-hex topology (the long-range L-R entanglement is the cost driver). Each two-qubit CZ/RZZ gate adds ~0.5% infidelity; 7 gates give ~3.5% cumulative state-prep error.

**Trotter cost per time step.** Heisenberg on a bond = 3 RZZ gates (one per Pauli pair) or single RZZ if implemented as the full XXZ rotation. Heron r2 native gates include RZZ but Heisenberg XX+YY+ZZ needs basis rotations. Estimate 3-4 two-qubit gates per bond per step.

**Time window for Trotter.** At t = 0.8 with 3 Trotter steps, dt = 0.27 each, the first-order product stays far from the exact evolution: the operator norm of the difference is 1.25 at N = 5, and the noiseless circuit's MI(0, 4) is 0.479 against the exact evolution's 0.995 for alt-z-bits (1.112 against 1.454 for bonding:2). The run tests the circuit, not the exact evolution.

**Total gate count for MVE Circuit B (bonding:2 at t=0.8):**
- State prep: 6-8 two-qubit gates.
- 3 Trotter steps × 4 bonds × 3 two-qubit gates each = 36 two-qubit gates.
- Per-shot total: ~45 two-qubit gates plus single-qubit rotations.

Cumulative two-qubit-gate infidelity ~45 × 0.005 = 22.5% → Kingston fidelity ~0.78 per shot. Shot noise + prep noise stack.

## Integration with existing IBM pipeline

The external pipeline at `D:\Entwicklung\Projekte\.NET Projekte\AIEvolution\AIEvolution.UI\experiments\ibm_quantum_tomography` already provides the infrastructure we need:

- **Kingston calibration CSVs**: daily snapshots cached in `ClaudeTasks/IBM_R2_calibrations/ibm_kingston_calibrations_<date>.csv` (latest 2026-04-23). Each CSV has per-qubit T1, T2 (Hahn echo), readout error, SX gate error, SX gate length, and per-edge CZ/RZZ error and gate length. No live-query needed for MVE.
- **`run_bonding_mode.py`** has a mature `build_kingston_noise_model(cal, path)` that takes a physical qubit path and builds an Aer NoiseModel with per-qubit T1/T2 thermal-relaxation channels on gates and on `id` instructions. The T2 there is the Hahn-echo value from the CSV; for free-induction decoherence we should apply T2* = T2 / 2.5 to 2.7 ([IBM quantum tomography](IBM_QUANTUM_TOMOGRAPHY.md) Run 1). Add a `t2star_factor` argument or override T2 in the noise model.
- **`preflight.py`** queries live backend properties (currently hardcoded to ibm_torino) and reports T1, T2, T2* (estimated as T2/2.5), and "crosser" status. Useful to sanity-check Kingston is online, but the cached CSV is sufficient for the MVE.
- **`run_bonding_mode.py`** also shows the `find_latest_calibration()` pattern, the Aer density-matrix backend wiring, and the Kingston coupling-graph path finder (for mapping our 5-site chain onto 5 adjacent Kingston qubits with the best combined edge fidelity).

A new `run_receiver_engineering.py` would be ~60% copy of `run_bonding_mode.py`:
- No R-qubit (drop one qubit from the register).
- Initial state options: alt-z-bits, bonding:k (k = 1, 2, 3) via `StatePreparation` or explicit Dicke+phase circuits.
- Trotterised Heisenberg evolution (replace `Delay` blocks with RZZ chains).
- Two-qubit Pauli tomography at endpoints (replace R-qubit measurement with 9-setting tomography on sites 0 and N-1).
- Reuse `build_kingston_noise_model`, `find_best_path`, `load_calibration`.

Template for new script: copy `run_bonding_mode.py`, strip the R-qubit block (lines handling R_q and R-C coupling), add Trotter step builder (`for _ in range(n_steps): for b in bonds: append XX+YY+ZZ`), and change measurement from R-C entanglement to (0, N-1) tomography. Estimated ~300 lines of new code, ~2 hours to write and debug against Aer.

## Open questions for hardware

- What writes the parity-odd letters of the end pair, on Kingston and on Marrakesh (the result section)?
- Does bonding:2's node-at-center property protect it from Kingston's worst qubits? Identifies best qubit layout on Heron's 156-qubit lattice.
- Does the advantage over alt-z-bits grow on hardware with N as in simulation? Test at N=7 (if QPU budget permits a second chain length).
- Can the F76 decay envelope (0.93 sim/analytic for PeakMM on ideal propagation) still be seen on hardware after decoherence? Probably not a first-order test; second-order once main MI signal is established.

## Next concrete steps

1. ✅ **Write `run_receiver_engineering.py`** in the IBM pipeline directory; done 2026-04-24.
2. ✅ **Run MVE on Aer simulator** with Kingston noise; done 2026-04-24.
3. ✅ **MVE on Kingston hardware**; done 2026-04-24, ~2 QPU min, ratio 2.80×.
4. ✅ **Receiver menu at N=5, t=0.8**: run 2026-04-25 on ibm_marrakesh as the [K-partnership run](IBM_K_PARTNERSHIP_SKETCH.md), bonding:1 through bonding:5 with XX + YY evolution (no ZZ).
5. **Follow-ups (not yet run):**
   - Evolution-time sweep at bonding:2 vs alt-z-bits (6 points at t = 0.1, 0.3, 0.5, 0.8, 1.2, 2.0), ~12 QPU min. Confirms the peak-at-t~0.8 prediction and rules out coincidence.
   - N-sweep: N=7 bonding:2 vs alt-z-bits at t near respective peaks, ~5 QPU min. Tests whether advantage grows at larger N on hardware.
6. Error-mitigation: ZNE or dynamical decoupling to lift absolute MI values, the decision matrix's step for the noise-dominated branch.

## References

- [Receiver choice beats γ-profile engineering](../gamma/RECEIVER_VS_GAMMA_SACRIFICE.md): the simulation findings that motivate this test.
- [F75](../../docs/ANALYTICAL_FORMULAS.md): the closed-form mirror-pair MI of a mirror-symmetric single-excitation state at t = 0.
- [IBM quantum tomography](IBM_QUANTUM_TOMOGRAPHY.md), [the IBM Run 3 palindrome validation](IBM_RUN3_PALINDROME.md): prior Kingston / Torino Heron hardware runs for methodology.
- [the IBM concentrator run](IBM_CONCENTRATOR.md): hardware realization of γ-profile engineering via DD; compare against receiver-engineering.
- External pipeline: `D:\Entwicklung\Projekte\.NET Projekte\AIEvolution\AIEvolution.UI\experiments\ibm_quantum_tomography\` (Qiskit + Kingston calibration).
