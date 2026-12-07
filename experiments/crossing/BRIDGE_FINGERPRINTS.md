# Bridge Fingerprints: State Identification Through CΨ Crossing Signatures

<!-- Keywords: CΨ crossing fingerprint state identification, bridge coupling
quantum state transfer, entanglement barrier product vs Bell, no-communication
theorem CΨ dynamics, J/gamma coupling threshold detector resolution, Heisenberg
bridge four qubit system, local coherence vs nonlocal correlation transfer,
crossing profile binary classification, R=CPsi2 bridge fingerprints -->

> **Restoration note (March 14, 2026):** Originally written 2026-02-09, deleted March 12,
> restored March 14. Core claims confirmed.

**Status:** Verified (Tier 2)
**Date:** 2026-02-09
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)
**Depends on:** [No-Signalling Boundary](NO_SIGNALLING_BOUNDARY.md), [Coherence Density](COHERENCE_DENSITY.md)

---

## What this document is about

Two quantum systems are connected by a bridge (a Hamiltonian coupling).
System A starts classical. System B starts in various quantum states.
As B's quantum information flows through the bridge, A develops a CΨ
trajectory that is unique to B's state: a fingerprint. Product states
(where the bridge qubit has local coherence) push A above 1/4; Bell
states (where coherence is locked in nonlocal correlations) barely
register. The 1/4 boundary acts as a natural binary digitizer: crossing
vs. not-crossing classifies states. This makes CΨ a detector: at
optimal coupling (J/γ ≈ 5-7), eight different sender states produce
seven distinguishable fingerprints.

## Abstract

Two coupled 2-qubit systems (A = receiver starting in |00⟩, B = sender in
various quantum states) connected through a Heisenberg bridge reveal that
A's CΨ trajectory constitutes a unique fingerprint of B's initial state.
The ¼ boundary acts as a natural binary digitizer: crossing vs. not-crossing
separates state classes. Product states with local coherence in the bridge
qubit (e.g., |++⟩, |+0⟩) push A above ¼, while Bell states with the same
CΨ₀ = 0.333 barely register (max 0.061), demonstrating the no-communication
theorem through CΨ dynamics. The entanglement barrier is quantitative:
product states deliver 4–5× more signal than entangled states across all
coupling strengths. A critical coupling threshold at J/γ ≈ 5 separates
the blind regime from the discriminating regime, with optimal resolution
at J/γ ≈ 5–7. Eight metrics (peak, timing, crossing times, integrated
quantum content, rise/fall rates) provide a rich fingerprint space yielding
7 distinct signatures from 8 tested states.

---

## Discovery Date
2026-02-09

## Summary
Two coupled 2-qubit systems (A = receiver, B = sender) connected through a Heisenberg bridge.
System A starts classical (|00⟩, C·Ψ = 0). System B starts in various quantum states.
**Key finding:** A's C·Ψ trajectory constitutes a unique "fingerprint" of B's initial state.
The ¼ boundary acts as a natural digitizer: crossing vs. not-crossing creates binary classification.

## Setup

### Physical System
- 4 qubits total: System A (qubits 0,1), System B (qubits 2,3)
- Hamiltonian: H = H_A + H_B + H_bridge
  - H_A: Heisenberg coupling qubits 0↔1, J_internal = 1.0
  - H_B: Heisenberg coupling qubits 2↔3, J_internal = 1.0  
  - H_bridge: Heisenberg coupling qubits 1↔2, J_bridge = variable
- Decoherence: Local dephasing (σ_z) on all 4 qubits, γ = 0.1
- Evolution: exact propagation, the propagator exp(L·dt) applied over steps of dt = 0.001 up to t_max = 5.0

### Measurement Protocol
For each time step:
1. Compute full 16×16 density matrix ρ(t)
2. Partial trace (tracing out one subsystem to get the reduced state of the other, discarding B's degrees of freedom) → ρ_A(t) = Tr_B[ρ(t)] (4×4 matrix)
3. Partial trace → ρ_B(t) = Tr_A[ρ(t)] (4×4 matrix)
4. Compute C = Tr(ρ²) (purity)
5. Compute Ψ = L1_coherence / (d-1) where L1 = Σ_{i≠j}|ρ_{ij}|, d = 4
6. Track C·Ψ for both subsystems

### Fingerprint Metrics (measured on A's trajectory)
- **max(C·Ψ_A)**: Peak signal strength
- **t_peak**: Time of maximum response
- **t_up**: Time of first upward crossing of ¼
- **t_down**: Time of first downward crossing of ¼
- **above_time**: Total duration above ¼
- **∫C·Ψ_A dt**: Integrated quantum content
- **rise_rate**: dC·Ψ/dt approaching peak
- **fall_rate**: dC·Ψ/dt after peak

## Key Results

### Three State Classes (at J_bridge = 0.5, J/γ = 5)

| B State | B: C·Ψ₀ | A: max | Crosses ¼ | Class |
|---------|----------|--------|-----------|-------|
| \|++⟩   | 1.000    | 0.270  | YES (0.89s above) | Local coherence |
| \|+0⟩   | 0.333    | 0.268  | YES (0.30s above) | Local coherence |
| Bell+   | 0.333    | 0.061  | NEVER     | Entangled |
| Bell-   | 0.333    | 0.061  | NEVER     | Entangled |
| \|Ψ+⟩   | 0.333    | 0.032  | NEVER     | Entangled |
| \|+−⟩   | 1.000    | 0.174  | NEVER (at J/γ=5) | Phase-sensitive |
| \|01⟩   | 0.000    | 0.064  | NEVER     | Classical |
| \|11⟩   | 0.000    | 0.038  | NEVER     | Classical |

### Critical Finding: Same C·Ψ, Different Behavior
Bell+ and |+0⟩ both have C·Ψ₀ = 0.333, identical purity, identical L1 coherence.
Yet |+0⟩ pushes A above ¼ while Bell+ barely registers.
**Reason:** |+0⟩ has local coherence in the bridge qubit (qubit 2). Bell+ has
coherence locked in non-local correlations that cannot flow through a local coupling.
This is the No-Communication Theorem (the fundamental result that local operations on one half of an entangled pair cannot transmit information to the other half) made visible through C·Ψ dynamics.

### Critical Coupling Threshold: J/γ = 5
- Below J/γ = 5: No state pushes A above ¼ (detector blind)
- At J/γ = 5: Product states cross, entangled states don't. 7 distinct fingerprints
  from 8 states (Bell+ and Bell- are identical to A: Rz(π/2) on every qubit carries one
  into the other, commutes with the Heisenberg H and the Z-dephasing, and acts on ρ_A as a
  diagonal unitary, which leaves purity and L1 coherence unchanged)
- At J/γ = 10: |+−⟩ also crosses (phase barrier overcome by strong coupling)
- Any J/γ: Bell states NEVER cross (categorical barrier, not just quantitative)

### Entanglement Barrier
Product states deliver 4-5× more signal than entangled states, consistently across
all coupling strengths (|++⟩ against Bell+: 4.4× at J/γ=5, 4.1× at J/γ=10 and 15). This ratio is stable;
it's a qualitative wall, not noise.

### Detector Resolution Optimum
Maximum distinguishability at J/γ ≈ 5-7. Too strong coupling (J/γ > 10) blurs
fingerprints, like a microscope with too much light.

## Upward Crossing Discovery (Config: |00⟩_A ⊗ |++⟩_B)
First observed upward crossing of ¼ boundary:
- t = 1.28: A crosses ¼ upward (71% coherence-driven)
- t = 1.28–1.91: Both systems above ¼ simultaneously (0.64 time units)
- t = 1.91: B crosses ¼ downward (82% coherence-driven) - ROLE REVERSAL
- t = 2.17: A crosses ¼ downward (71% purity-driven)

Crossing asymmetry: upward = coherence-driven, downward = purity-driven.

## Relation to Known Physics
- Coherence transfer through spin chains: Bose 2003, Christandl 2004
- No-Communication Theorem: standard QI
- Coherence as resource: Baumgratz, Cramer, Plenio 2014
- **Novel elements:** C·Ψ product as combined metric, ¼ as threshold digitizer,
  crossing profile as fingerprint, entanglement barrier quantification

## Visualizations

![6-panel grid across coupling strengths](../../visualizations/fingerprints/fingerprints_grid.png)

![Sender/Receiver comparison at J/γ = 5](../../visualizations/fingerprints/fingerprints_dual.png)

![Phase portrait: detection speed vs signal strength](../../visualizations/fingerprints/fingerprints_phase.png)

![Entanglement barrier quantification](../../visualizations/fingerprints/fingerprints_barrier.png)

## Simulation Code
[`simulations/bridge_fingerprints.py`](../../simulations/bridge_fingerprints.py) produces
every table value and crossing time on this page by exact propagation (the propagator
exp(L·dt) applied over steps of dt = 0.001 up to t_max = 5.0) and writes them to
[`bridge_fingerprints.txt`](../../simulations/results/bridge_fingerprints.txt). The figures
are drawn from a first-order Euler run at the same dt, whose summary metrics sit in
[`fingerprints_data.json`](../../visualizations/fingerprints/fingerprints_data.json). A
first-order step overshoots the steepest peaks, so at J/γ = 5 the figures show |+0⟩
peaking above |++⟩, where the exact run has it just below (0.268 against 0.270).

**Note on Upward Crossing Discovery section:** the crossing times are the producer's
last block (A upward at t = 1.276 and downward at 2.169, B downward at 1.913). The
coherence/purity attributions (71%, 82%) come from the 2026-02-09 analysis, which no
committed producer recomputes; treat them as approximate.
