# IBM Kingston Receiver Run, April 2026

Raw data from the receiver run on IBM Kingston (Heron r2), bonding:2 against
alt-z-bits on the end-to-end mutual information of a five-qubit chain, and the
two Aer runs made beforehand with the Kingston T1/T2 model. Companion to
[`experiments/hardware/IBM_RECEIVER_ENGINEERING_SKETCH.md`](../../experiments/hardware/IBM_RECEIVER_ENGINEERING_SKETCH.md);
read by [`simulations/hardware/receiver_hardware_precision.py`](../../simulations/hardware/receiver_hardware_precision.py).

## Files

| File | Description |
|------|-------------|
| `receiver_engineering_hardware_20260424_154006.json` | Live Kingston run: for each receiver the reconstructed two-qubit state of the chain's end qubits, its MI, entropy and purity |
| `receiver_engineering_simulate_20260424_152939.json` | Aer, density-matrix method, Kingston T1 and Hahn T2 from the calibration of the same day |
| `receiver_engineering_simulate_20260424_153002.json` | The same with T2 divided by 2.5 |
| `ibm_kingston_calibrations_2026-04-24T12_03_54Z.csv` | The calibration of the day the runs used (per-qubit T1, T2, readout probabilities, gate errors) |

## Run

- **Backend:** ibm_kingston, path [31, 32, 33, 34, 35], 2026-04-24.
- **Circuit:** state preparation (alt-z-bits: X on qubits 1 and 3; bonding:2: Qiskit `StatePreparation`), then three first-order Trotter steps of H = Σ (XX + YY + ZZ) over the four bonds in order (0,1), (1,2), (2,3), (3,4), total time t = 0.8.
- **Readout:** two-qubit state tomography of qubits 0 and 4 with qiskit-experiments `StateTomography`, 9 Pauli bases × 8192 shots. The files keep the reconstructed state, not the counts.
- **State order:** Qiskit's, the index of the two-qubit state is 2·q₄ + q₀.
- **Aer model:** thermal relaxation (T1, T2) on the gates, no gate depolarising and no readout error; the reduced state is read from the saved density matrix, so it carries no shot noise.
- **Pipeline:** `run_receiver_engineering.py` in the external IBM pipeline (AIEvolution.UI/experiments/ibm_quantum_tomography); the run files were copied from its `results/` folder unchanged, the calibration from the pipeline's calibration cache, also unchanged.
