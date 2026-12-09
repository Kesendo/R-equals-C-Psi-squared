# IBM Marrakesh Z⊗N-Mirror Hardware Test, April 29, 2026

Hardware run of the framework's Z⊗N-Mirror diagnostic on IBM Heron r2.

## Files

| File | Description |
|------|-------------|
| `zn_mirror_ibm_marrakesh_20260429_102824.json` | Raw counts and 16 Pauli expectations on (q0=48, q2=50) for both states ρ_a=\|+−+⟩ and ρ_b=\|−+−⟩ |

## Experiment summary

- **Backend:** ibm_marrakesh (Heron r2)
- **Date:** 2026-04-29, 10:28 UTC
- **Job ID:** `d7ornigror3c73c0c6ug`
- **Path:** [48, 49, 50] (same as soft_break April 26)
- **States:** ρ_a = \|+−+⟩ (X-basis Néel), ρ_b = Z⊗N · \|+−+⟩ = \|−+−⟩
- **Hamiltonian:** Heisenberg XX+YY+ZZ, J = 1.0
- **Evolution:** t = 0.8, n_trotter = 3
- **Tomography:** 9 Pauli bases on (q0, q2), 4096 shots/basis
- **Total:** 18 circuits, **23 s billed QPU** (Batch-mode efficient, faster than the per-job session overhead estimate)

## Results

| Quantity | Value |
|----------|-------|
| Max violation | **0.182** (worst Pauli: Z,Z) |
| RMS violation | 0.087 |

### The model against the reading

The April prediction's model (Heisenberg J = 1, t = 0.8, Z dephasing
γ = 0.05, continuous, in the logical frame), its two field rows recomputed by
[`simulations/zn_mirror_compiled_noise.py`](../../simulations/zn_mirror_compiled_noise.py):

| Scenario | Largest violation, all 64 strings | On the 15 measured strings |
|----------|-----------------------------------|----------------------------|
| Heisenberg + T1 + Tφ + ZZ | 0 (the partnership theorem) | 0 |
| h_x = 0.05 (transverse X-field) | 0.002 | 0.002, on Z,Y, Y,Z, Z,Z, Y,Y |
| h_y = 0.05 (transverse Y-field) | 0.188, on ZYZ | 0.087, on I,Z and Z,I; exactly 0 on Z,Z, Y,Z, Y,Y, Z,Y |

**Conclusion:** the mirror breaks, 0.182 on Z,Z. A static Y field in the
logical frame gives its largest violation on ZYZ at this flight's
t = 0.8, a string the flight did not measure, and on Z,I and I,Z (0.176)
at t = 1, the time of the scalings 3.5·h_y and 0.085·h_x behind the
prediction, where the flight read 0.026 and 0.021. At every t, alone
with the chain and the dephasing, it leaves the four largest readings
here exactly partnered: X⊗N keeps the chain, the dephasing and both
starts and turns the Y field, so on every string whose Y and Z letters
together are even in number the violation is zero at every order. An X field lights those four, at
0.002 for h_x = 0.05. The reading is neither a static transverse Y field
in the logical frame nor an X field of that size.

The clean-stack row holds where its terms act on the generator: there
T₁, dephasing and ZZ keep the identity exactly (the theorem of
[Z_N_PARTNERSHIP](../../experiments/mirror/Z_N_PARTNERSHIP.md), whose
hardware section reads the rest of this paragraph). In a circuit the
native gates carry T₁, ZZ and a static detuning into terms that break
it. These 18 circuits compiled again (Qiskit 2.3.0 against FakeMarrakesh on
this path, level 3; the flown circuits were not stored), each gate at the
middle of its duration and the noise between gates
([`simulations/zn_mirror_compiled_noise.py`](../../simulations/zn_mirror_compiled_noise.py)),
give on Z,Z 3 to 5 · 10⁻³ from T₁ (qubits 48 to 50 on 2026-04-29 in
`data/ibm_history/results/ibm_marrakesh_history.csv`), nothing from pure
dephasing between the gates (2.5 · 10⁻⁴ if it acts during the sx pulses),
2 to 7 · 10⁻³ from a ZZ of −3.9 kHz on both bonds, and from a detuning of
10 kHz 6 · 10⁻² on q0, 1.5 · 10⁻² on q1 and below 10⁻³ on q2. July's
[price-pair runs](../../experiments/hardware/PRICE_PAIR_HARDWARE_PREDICTION.md)
found that ZZ and offsets of 8 to 22 kHz on other paths of this chip. The
ranges are the schedule, every gate as early or as late as it can go, and
for ZZ also whether a cz absorbs its own bond's ZZ. A readout map diagonal
in Z and the same in both runs leaves Z,Z partnered.
[The drive-frame prediction](../../experiments/hardware/DRIVE_FRAME_HARDWARE_PREDICTION.md)
(§2, §7) leaves a letter anchored in a drive frame unseparated on this
path. Which term gives the 0.182 is not read here.

### Top-5 violating Pauli strings

| Pauli | ⟨P⟩_a | ⟨P⟩_b | expected_b | violation |
|-------|-------|-------|------------|-----------|
| Z,Z | 0.085 | 0.267 | 0.085 | **0.182** |
| Y,Z | 0.252 | -0.096 | -0.252 | 0.156 |
| Y,Y | 0.118 | 0.259 | 0.118 | 0.141 |
| Z,Y | -0.237 | 0.124 | 0.237 | 0.113 |
| X,Y | -0.047 | 0.043 | -0.047 | 0.090 |

A static h_y field alone in the logical frame leaves Z,Z, Y,Z, Y,Y and
Z,Y, the four largest here, exactly partnered (Conclusion).

## How to reproduce

Hardware-run script: `AIEvolution.UI/experiments/ibm_quantum_tomography/run_zn_mirror.py`
```
python run_zn_mirror.py --hardware --backend ibm_marrakesh --path 48,49,50
```

Analysis: `simulations/zn_mirror_hardware_analysis.py`
```
python simulations/zn_mirror_hardware_analysis.py \
       data/ibm_zn_mirror_april2026/zn_mirror_ibm_marrakesh_20260429_102824.json
```

Reference: Confirmation entry `marrakesh_transverse_y_field_detection` in
`framework.Confirmations`. Memory: `project_zn_mirror_diagnostic.md`.
