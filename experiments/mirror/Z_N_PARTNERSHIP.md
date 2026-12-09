# Z⊗N-Partnership: Multi-Excitation Néel-Mirror as a Transverse-Field Diagnostic

**Status:** Simulation (Aer/numpy); flown once, on three qubits of ibm_marrakesh (2026-04-29). Sister-finding to K-partnership (single-excitation): different sector, different broken-by-rule.
**Date:** 2026-04-25
**Authors:** Thomas Wicht, Claude (Opus 4.7)
**Pipeline:** `simulations/mirror/neel_mirror_test.py`
**See also:** [the IBM K-partnership sketch](../hardware/IBM_K_PARTNERSHIP_SKETCH.md), [`docs/proofs/PROOF_K_PARTNERSHIP.md`](../../docs/proofs/PROOF_K_PARTNERSHIP.md), [gamma as signal](../gamma/GAMMA_AS_SIGNAL.md), [the CMRR break under non-uniform gamma](../dynamics/CMRR_BREAK_NONUNIFORM_GAMMA.md), [the drive-frame prediction](../hardware/DRIVE_FRAME_HARDWARE_PREDICTION.md), [the X^⊗3 window](../hardware/X3_WINDOW_HARDWARE_PREDICTION.md)

---

## What this tests

Yesterday's K-partnership reads the **single-excitation** sector of the Heisenberg-XXZ chain via the bipartite sublattice gauge K = diag((-1)^l). This finding looks at the **multi-excitation** sector via the X-basis antiferromagnetic Néel state and its Z⊗N-mirror.

Initial states:

```
|N⟩       = |+−+−+⟩       (X-basis Néel)
|N̄⟩       = |−+−+−⟩       (Z⊗N-mirror, what a π rotation about Z on every qubit produces)
```

These are Z⊗N-partners: (Z⊗N) |+⟩ = |−⟩, (Z⊗N) |−⟩ = |+⟩.

The question: does the symmetry Z⊗N survive the Heisenberg-Lindblad dynamics, and what physical perturbations break it?

## Theorem (Z⊗N-Partnership)

For an N-qubit Lindblad evolution `dρ/dt = −i[H, ρ] + Σ_k γ_k D[L_k] ρ`, if every term in H and every jump operator L_k has an **even number of X/Y operators per term**, then Z⊗N = Π_l Z_l is a strong symmetry; under T1, whose jump σ⁻ has one transverse operator (Z σ⁻ Z = −σ⁻) while its dissipator is invariant, it is a weak one. Consequence: if ρ_b(0) = (Z⊗N) ρ_a(0) (Z⊗N), then ρ_b(t) = (Z⊗N) ρ_a(t) (Z⊗N) for all t.

Proof sketch: Z⊗N anti-commutes with X_l, Y_l and commutes with Z_l. A term with k transverse operators (X or Y) picks up (−1)^k under conjugation. Even k preserves the term; T1 dissipator D[σ⁻] picks up two transverse operators per Lindblad action (one in σ⁻, one in σ⁺), so signs cancel.

**Z⊗N is preserved by:**

- XXZ Heisenberg: H = (J/2) Σ (X_iX_{i+1} + Y_iY_{i+1} + Δ Z_iZ_{i+1}); all 2 transverse per term.
- Z-dephasing: D[Z_l]; 0 transverse.
- Z-detuning: Σ_l δ_l Z_l, **uniform or non-uniform**; 0 transverse.
- T1 amplitude damping: D[σ⁻_l]; σ⁻ has 1 transverse, but the dissipator action σ⁻ρσ⁺ has 2 transverse total; signs cancel.
- σ⁻σ⁺-paired Lindblad operators in general (collective decay, σ⁻-pumping).

**Z⊗N is broken by:**

- Single transverse field: H = Σ_l h_l X_l or Σ_l h_l Y_l; 1 transverse.
- σ_z⊗σ_x-type 2-body terms: ZX, ZY; 1 transverse.

## Observables

For Z⊗N-invariant operator O: `⟨O⟩_a = ⟨O⟩_b` always.
For Z⊗N-anti-invariant operator O: `⟨O⟩_a = −⟨O⟩_b` always.

Two probes:

- **MI(0, N−1)**: invariant under Z⊗N (mutual information is unitary-invariant on each subsystem). Symmetry-break ⇒ MI_a ≠ MI_b.
- **M_X = (1/N) Σ_l (−1)^l ⟨X_l⟩**: anti-invariant. M_X(b) = −M_X(a) when symmetry holds; M_X(a) + M_X(b) ≠ 0 measures the break.

The Z-basis Néel order M_AB = (1/N) Σ_l (−1)^l ⟨Z_l⟩ is **identically zero** on X-basis states and Z⊗N-invariant: wrong observable, do not use.

## Simulation results (N=5, t=3.0, γ_z=0.1, J=1, Δ=1)

| Test | Hamiltonian / Lindblad | max\|ΔMI\| | max\|M_X(a)+M_X(b)\| | Z⊗N? |
|------|------------------------|----------|--------------------|------|
| 1 | XXZ + Z-dephasing | 0.000e+00 | 0.000e+00 | preserved |
| 2a | + T1 (γ_T1/γ_z = 0.5) | 0.000e+00 | 0.000e+00 | preserved |
| 2b | + T1 (γ_T1/γ_z = 1.0) | 0.000e+00 | 0.000e+00 | preserved |
| 2c | + T1 (γ_T1/γ_z = 2.0) | 0.000e+00 | 0.000e+00 | preserved |
| 3 | + non-uniform Z-detuning δ_l ∈ [−0.3, 0.3] | 0.000e+00 | 0.000e+00 | preserved |
| 4a | + uniform X-field h_x = 0.05 | 1.98e-03 | 4.64e-04 | **broken** |
| 4b | + uniform X-field h_x = 0.10 | 3.93e-03 | 9.27e-04 | **broken** |
| 4c | + uniform X-field h_x = 0.20 | 7.61e-03 | 1.85e-03 | **broken** |
| 5 | + non-uniform X-field h_l ∈ [−0.1, 0.1] | 3.11e-02 | 3.06e-02 | **broken** |

Initial M_X verifies the partner identity: M_X(t=0) = +1.0000 for |+−+−+⟩, −1.0000 for |−+−+−⟩.

Test 4 confirms first-order scaling: |ΔMI| ≈ 0.04 · h_x and |M_X(a)+M_X(b)| ≈ 0.009 · h_x at t_max = 3.0. Linear in h_x, as expected from first-order perturbation theory in the transverse field.

Test 5 vs Test 4b: at comparable max-amplitude (h_l max ≈ 0.10), the non-uniform profile gives ~33× larger |M_X-sum| break. The non-uniformity adds a second mode of breaking.

## Why this matters: a third orthogonal Hardware-Diagnostic channel

Same chain, three independent symmetry channels reading three different asymmetries:

| Channel | Sector | Observable | Broken by |
|---------|--------|------------|-----------|
| K-partnership (PROOF_K_PARTNERSHIP) | single-exc | bonding-mode k vs N+1−k | on-site potential, NNN hopping, ZZ on the open chain (any γ_l profile and any J_l keep it) |
| (vac, S_1)-CMRR (CMRR_BREAK_NONUNIFORM_GAMMA) | single-exc cross-cohärence | (vac, S_1) coherence kernel | non-uniform γ_l (longitudinal) |
| **Z⊗N-partnership (this)** | **multi-exc Néel** | **MI(0,N−1) and M_X** | **transverse field / X-Y crosstalk** |

K and CMRR both read longitudinal (Z) asymmetry. Z⊗N reads transverse asymmetry, a different physical channel:

- Cross-resonance gate calibration drift
- ZX/ZY two-qubit crosstalk (entangling-gate residue)
- Off-resonant drive bleed-through
- Single-qubit X/Y-rotation calibration error

These are **calibration-side** asymmetries, distinct from the coherence-time and dephasing asymmetries that the γ-profile channels read; that holds in the generator, and in a compiled circuit the gates carry T₁, ZZ and a detuning into terms that break Z⊗N too (the hardware section below).

## Hardware sketch and its flight

A minimum hardware test on IBM Heron-class:

- **Initial state:** prepare |+−+−+⟩ via a Hadamard chain with alternating Z-flip; mirror via Hadamards on opposite-sublattice qubits.
- **Evolution:** uniform J=1, t=0.8, 3 Trotter steps, XX+YY+ZZ Heisenberg (full, no `--xx-only`).
- **Tomography:** 9 Pauli settings on (qubit 0, qubit N−1) for MI; full single-qubit X-readout for M_X.
- **Cost:** ~5 QPU minutes, comparable to the K-partnership run on Marrakesh.
- **Prediction:** Z⊗N-break visible above shot-noise. Hardware ZX/ZY-crosstalk should produce |M_X(a) + M_X(b)| ≈ 10^−2 to 10^−1 (cf. simulation Test 5).
- **Diagnostic value:** the size of |M_X(a) + M_X(b)| is a direct readout of accumulated transverse error per gate-cycle, sensitive in a way that K-partnership and γ-profile reads cannot detect.

Flown on ibm_marrakesh on 2026-04-29 at N = 3 on the path [48, 49, 50], |+−+⟩ against |−+−⟩ with three Trotter steps to t = 0.8 and nine tomography bases on the two end qubits, so on the Pauli strings of those two qubits rather than on M_X: the largest violation of ⟨P⟩_b = (−1)^n_XY(P) ⟨P⟩_a over those strings is 0.182, on Z,Z ([the flight's README](../../data/ibm_zn_mirror_april2026/README.md), fw.Confirmations `marrakesh_transverse_y_field_detection`). The 0.18 predicted for a static Y field h_y = 0.05 is a maximum over all 64 strings: 0.188 on ZYZ at the flight's t = 0.8, 0.176 on Z,I and I,Z at t = 1, where the flight read 0.026 and 0.021. At t = 0.8, on the measured strings, such a field leaves Z,Z, Y,Z, Y,Y and Z,Y, the four largest readings, exactly partnered (X⊗N keeps the chain, the dephasing and both starts and turns the field), so the reading is not a static Y field in the logical frame. [The drive-frame prediction](../hardware/DRIVE_FRAME_HARDWARE_PREDICTION.md) (§2, §7) leaves a letter anchored in a drive frame unseparated on that path.

The theorem above is about the generator. In a circuit each term acts as the gates before it carry it into the logical frame, and native gates need not commute with Z⊗N: an sx pulse carries σ⁻ to letters of both n_XY parities and a static Z term to an odd letter (such carried letters are read for other windows in [the total spin as a check](../verification/THE_TOTAL_SPIN_AS_A_CHECK.md) and [the reality window's §7](../hardware/REALITY_WINDOW_HARDWARE_PREDICTION.md)). The flown circuits were not stored. Compiled again (Qiskit 2.3.0 against FakeMarrakesh, same path), each gate acting at the middle of its duration and the noise acting between gates ([`zn_mirror_compiled_noise.py`](../../simulations/zn_mirror_compiled_noise.py)), they give on Z,Z 3 to 5 · 10⁻³ from T₁ at the values the repository holds for those qubits on the flight's day; nothing from pure dephasing between the gates and 2.5 · 10⁻⁴ if it acts during the sx pulses; 2 to 7 · 10⁻³ from a static ZZ of −3.9 kHz on both bonds, the conditional shift [the price-pair runs](../hardware/PRICE_PAIR_HARDWARE_PREDICTION.md) fitted on another path of this chip in July (the low end if a cz absorbs its own bond's ZZ); and from a detuning of 10 kHz, 6 · 10⁻² on q0, 1.5 · 10⁻² on q1 and below 10⁻³ on q2, where those runs found offsets of 8 to 22 kHz. The ranges are the schedule, every gate as early or as late as it can go, and for ZZ also the cz. A readout map diagonal in Z and the same in both runs leaves Z,Z partnered. Relaxation and ZZ stay far below the 0.182; a detuning of 10 kHz on q0 gives a third of it.

## Caveats

- N=5 is small. The breaking-amplitude scaling with N is not yet measured; multi-excitation states have richer Hilbert space, but the leading-order |⟨O⟩_a + ⟨O⟩_b|-scaling is set by the perturbation strength, not N.
- Single-X, single-Y are the only Hamiltonian generators with one transverse operator. ZX, ZY, ZZX, etc. also break Z⊗N; not tested here.
- The simulation runs at γ_z = 0.1, J = 1; the break-magnitude per unit transverse field has a γ-dependence and t-dependence not yet characterised.
- In the dissipative-symmetry classification (Buča-Prosen 2012), Z⊗N is a **strong symmetry** when the jumps are Z-type, preserved by H and by every L_k. With T1 it is a weak symmetry: Z σ⁻ Z = −σ⁻, so the jump operator changes sign while its dissipator is invariant. Either kind gives the partner identity ρ_b(t) = (Z⊗N) ρ_a(t) (Z⊗N).

## What this run does and does not establish

**Establishes:**

- Z⊗N is preserved by every standard ingredient of NN-Heisenberg + decoherence (T1, T2, Z-detuning) in the generator, uniform or non-uniform.
- Z⊗N breaks first-order in the transverse-field strength.
- Two probes (MI Z⊗N-invariant; M_X Z⊗N-anti-invariant) detect the break consistently.

**Does not establish:**

- What breaks it on the device: which term gives the flight's 0.182 on Z,Z (above) is not read here; a static Y field in the logical frame does not.
- A new physical phenomenon. The Z⊗N argument is a clean restatement of the trivial fact that Lindblad dynamics commute with their global symmetries; the value is in the **observability table** for hardware.

## References

- [the K-partnership proof](../../docs/proofs/PROOF_K_PARTNERSHIP.md): single-excitation K-partnership, the original sister-result.
- [the IBM K-partnership sketch](../hardware/IBM_K_PARTNERSHIP_SKETCH.md): hardware K-partnership on Marrakesh, 2026-04-25.
- [gamma as signal](../gamma/GAMMA_AS_SIGNAL.md), [the CMRR break under non-uniform gamma](../dynamics/CMRR_BREAK_NONUNIFORM_GAMMA.md): companion γ-profile readings via spatial-sum and (vac, S_1)-coherence kernels.
- Buča, B. & Prosen, T. (2012), "A note on symmetry reductions of the Lindblad equation: transport in constrained open spin chains"; strong/weak symmetry classification used here.
- Simulation script: `simulations/mirror/neel_mirror_test.py`.
