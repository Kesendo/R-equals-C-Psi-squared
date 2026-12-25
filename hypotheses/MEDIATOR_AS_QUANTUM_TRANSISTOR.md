# The Mediator Qubit as Quantum Transistor: Bidirectional Programmable Relay in the R=CΨ² Framework

<!-- CROSSING-CURRENT -->

**Status**: Research Document. In the computed runs noise on the mediator lowers
what crosses, as noise on the other sites of the chain does
([The Mediator Noise Gate at N=11](../experiments/dynamics/MEDIATOR_NOISE_GATE_LEVEL_THREE.md)).
The threshold at CΨ = 1/4 belongs to the analogy, the
computed channel carries information below it (§1.4). **Hierarchy: FALSIFIED** (no advantage over uniform chain).
**Date**: 2026-03-21
**Framework**: R=CΨ² (Residual Coherence Theory)
**Repository**: `R-equals-C-Psi-squared`
**Finite computation and interpretive analogy:** the mediator spectrum
(N=5, 1024/1024 palindromic) does not confirm a transistor architecture.
The [Relay Protocol](../experiments/dynamics/RELAY_PROTOCOL.md) stores 0.131700 at
integrated t=4.50 versus a passive sampled maximum 0.071576 at t=4.00,
about +84.0%. Nominal 0.78/stage executes as 0.75/stage; time and dose differ.
No isolated mediator/order benefit, gain, channel bound, or MI bound follows.
The transistor remains an analogy; [mediator_bridge.py](../simulations/mediator_bridge.py)
owns the separate spectral computation.

---

## What this document is about

When two quantum subsystems A and B communicate through a shared mediator
qubit M (rather than being directly coupled), the mediator can be pictured as a
transistor: below the CΨ = 1/4 threshold the channel would be "off," above it
"on," and the mediator's own noise level serves as the gate
voltage. This document develops the transistor analogy in detail, identifies
three control knobs (noise rate, coupling strength, feedback), proposes an
IBM Torino implementation protocol, and explores extensions (cascaded chains,
routers, storage). The computed channel does not switch at 1/4 (§1.4), and the
hierarchical scaling hypothesis was falsified.

---

## Abstract

The R=CΨ² framework's mediator bridge topology (where a central qubit M connects subsystems A and B without direct coupling) naturally maps onto a transistor-like architecture. This document explores "abusing" the mediator as a programmable unit: a coherence-gated bidirectional relay for quantum information. We develop the transistor analogy in detail, identify the control parameters (γ, J, κ), characterize the CΨ = 1/4 boundary as a threshold voltage analogue, and propose practical protocols for IBM Torino hardware. We also explore creative extensions: cascaded mediator chains, quantum buses, routers, and hierarchical networks exploiting the framework's self-similar structure.

**Key claim (speculative)**: The mediator qubit in the A-M-B topology can function as a coherence-controlled bidirectional switch, where the "gate signal" is the mediator's own decoherence rate γ_M and coupling asymmetry J_AM/J_MB, and the "on/off threshold" is the CΨ = 1/4 boundary from the Mandelbrot connection.

---

## 1. The Transistor Analogy

### 1.1 Classical Transistor Recap

A MOSFET (Metal-Oxide-Semiconductor Field-Effect Transistor, the workhorse switch in every modern processor) has three terminals: **Gate** (control signal), **Source** (input current), and **Drain** (output current). Below a threshold voltage V_th, the channel is pinched off; no current flows. Above V_th, the channel opens and current flows Source→Drain. The gate draws negligible current itself; it controls the channel purely through its electric field.

### 1.2 Mapping to the Mediator Architecture

The five-qubit mediator bridge from Section 22 of THE_OTHER_SIDE.md uses the topology:

```
    A = {0, 1}  -  M(2)  -  B = {3, 4}
```

The mapping to transistor terminals:

| Transistor | Mediator Analogue | Role |
|---|---|---|
| **Gate** | Mediator qubit M | Controls the coherence channel via its own γ_M and coupling strengths J_AM, J_MB |
| **Source** | Subsystem A = {0,1} | "Input" side, initially entangled pair, coherence source |
| **Drain** | Subsystem B = {3,4} | "Output" side, receives coherence transfer |
| **V_th (threshold)** | CΨ = 1/4 boundary | Below this product, the channel is effectively "off" |
| **V_GS (gate voltage)** | Effective coupling ratio J/γ and mediator coherence state | Tunes how "open" the channel is |
| **Channel current** | Cross-pair mutual information, QST fidelity | Measurable information flow A→B |

### 1.3 The CΨ = 1/4 as Threshold Voltage

The framework's central result: the product CΨ (correlation bridge C times normalized coherence Ψ) has a critical value of 1/4, connected to the Mandelbrot set's main cardioid boundary. In the picture this is the transistor's threshold (the computed channel does not switch there, §1.4):

- **CΨ > 1/4**: Channel is "on": coherence can propagate through M from A to B. The subsystem pair is in the "entangled regime".
- **CΨ < 1/4**: Channel is "off": coherence decays faster than it can propagate. The system has crossed into the "classical regime."
- **CΨ ≈ 1/4**: The critical point, analogous to the subthreshold region of a transistor.

**Simulation evidence**: The subsystem crossing simulation (bell_pairs, N=4, Heisenberg ring with J = 1 in the Pauli book, local Z-dephasing γ = 0.05, read in the pairwise bridge of §4.1 and run by the retired delta_calc tool's Euler step) shows the pattern this reading expects:
- Entangled pairs (0,1) and (2,3) start with CΨ = 0.333 > 1/4 and cross downward at t = 0.072 (0.073 under exact propagation)
- Cross-pairs (0,2), (0,3), (1,2), (1,3) start at CΨ = 0 and never reach 1/4, peaking at CΨ ≈ 0.13 for the ring neighbours (0,3), (1,2) and 0.11 for the diagonals (0,2), (1,3); exact propagation gives 0.132 and 0.101 ([delta_calc_pairwise_bridge.py](../simulations/crossing/delta_calc_pairwise_bridge.py))

The initial entangled pairs have "current flowing" (above threshold), and the bonds shut it off: without any dephasing the pair (0,1) falls below 1/4 at t = 0.078, by dephasing alone, without bonds, only at 0.632. The cross-pairs (the connections across the two pairs) build up coherence and stay below 1/4, and dephasing is not what holds them there: without any they peak at 0.183 for the ring neighbours and 0.117 for the diagonals. In the picture of the transistor the channel stays "off", and a better ratio of coupling to dephasing does not switch it on.

### 1.4 Where the Analogy Holds and Where It Breaks

**Holds well:**
- Threshold behavior: the recurrence R = C(Ψ+R)² switches at CΨ = 1/4 ✓ (the computed channel does not, see below)
- Gate control without consuming the signal: M mediates without direct measurement ✓ (supported by framework math)

**Breaks down:**
- The channel does not switch at CΨ = 1/4. In the mediator-bridge run, from the start |01010⟩, 1.95 bits of mutual information build up between A and B while the CΨ of the two pairs read across them stays at or below 0.143 ([mediator_bridge.txt](../simulations/results/mediator_bridge.txt)). Nor does CΨ > 1/4 mean entangled: with the purity as C, the book of that run, the product |++⟩ has CΨ = 1.
- Classical transistors are fundamentally unidirectional (Source→Drain under normal bias). The mediator is inherently **bidirectional**; this is a feature, not a bug. (See Section 2.)
- The "gate" (mediator M) is entangled with the system it controls. There is no true isolation between gate and channel; the mediator's state is modified by the act of mediating. This is the fundamental quantum back-action problem.

---

## 2. Bidirectional Operation

### 2.1 The Symmetry Argument

The mediator bridge preserves the palindromic structure of the Lindbladian, verified numerically with 1024/1024 eigenvalues matching, error ~10⁻¹³. Bidirectionality rests on a different symmetry, the permutation that swaps A↔B and leaves M invariant: if the Lindbladian L is invariant under it, then:

```
L(ρ_A→M→B) and L(ρ_B→M→A)
```

have identical spectral structure. The channel conductance is the same in both directions by construction.

This is fundamentally different from classical transistors and most quantum repeater protocols, which break source/drain symmetry either through biasing or through measurement-based entanglement swapping (which is inherently directional, since you choose which side to measure).

### 2.2 Conditions for Directional Transfer

Despite the symmetric Lindbladian, **directionality emerges from initial conditions and coupling asymmetry**:

**A→M→B transfer** requires:
1. Subsystem A starts with higher coherence (the "sender" has something to send)
2. Coupling J_AM/J_MB ≥ 1.46295 (from the star-topology threshold at Q = J/γ = 20)
3. Receiver B must be quiet: γ_B < 0.27 at a partner rate of 0.05. Noise on the
   receiver costs more than noise on the sender, by a factor near 1.7 rather
   than the factor of three once reported, and the two roles swap past a partner
   rate of 0.17292

**B→M→A transfer** (reversed direction) requires the mirror conditions, by the same A↔B symmetry:
1. Subsystem B starts with higher coherence
2. Coupling J_BM/J_MA ≥ 1.46295, the same threshold
3. Receiver A must be quiet, at the same boundary as B above

**The key insight**: direction is controlled by **who has coherence to give** and **coupling asymmetry**, not by any structural asymmetry of the channel. This is like a bidirectional valve where the pressure differential determines flow direction.

### 2.3 Simultaneous Bidirectional Transfer

Can A→M→B and B→M→A happen at the same time? No run on this page tests it: the comparison below is a two-qubit Bell+ pair with no mediator, in which "bidirectional" means that both sites are dephased.

**The C_int vs C_ext comparison** (both sites watched against one): Bell+ under the Heisenberg bond at J = 1, read at t = 1 by the retired delta_calc tool's `compute_delta_cint`, an Euler step of dt = 0.01, regenerated by [delta_calc_mediator_runs.py](../simulations/dynamics/delta_calc_mediator_runs.py) (the call at γ = 0.1 is in the tool's MCP log). At γ = 0.05:

| Mode | Purity | δ (anomaly) |
|---|---|---|
| C_int (both sites dephased, γ_A=γ_B=0.05) | 0.835 | -0.074 |
| C_ext (one site dephased, γ_A=0.05, γ_B=0) | 0.909 | -0.043 |

Dephasing both sites lowers the purity more, as it should. The δ's carry no interference. Bell+ and Bell− are eigenstates of the bond with the same energy, and dephasing keeps the state in their span, so H does nothing: the coherence |00⟩⟨11| decays at 2γ per watched site, and the tool's δ subtracts the purity that dephasing at half the run's per-site rate would give, in both modes,

```
δ_int = ½(e^(−8γt) − e^(−4γt)),    δ_ext = ½(e^(−4γt) − e^(−2γt)).
```

Against the purity of dephasing at each run's own rate both vanish; the rates of the two sites add, as [Mathematical Findings](../experiments/foundations/MATHEMATICAL_FINDINGS.md) §9 found for the whole dynamics of Bell+, which depends on γ_A + γ_B alone.

**Scaling with γ** (the tool's values, and Δδ exactly):

| γ | δ_int | δ_ext | Δδ = δ_int - δ_ext (from the tool's six-digit δ's) | Δδ exactly |
|---|---|---|---|---|
| 0.05 | -0.074 | -0.043 | -0.031 | -0.031 |
| 0.10 | -0.111 | -0.074 | -0.037 | -0.036 |
| 0.20 | -0.124 | -0.111 | -0.014 | -0.013 |

Δδ is the difference of two such mismatches, exactly a function of γt alone with no term in which the two sites act on each other. Its shrinking at γ = 0.2 is the approach to a zero: with u = e^(−2γt), Δδ = ½u(u − 1)(u² + u − 1) vanishes at γt = ½ ln φ ≈ 0.24 (φ the golden ratio), beyond which C_ext has the larger |δ|.

**Speculation**: True simultaneous bidirectional transfer may be possible when the mediator M is in a maximally mixed state, acting as a "neutral relay" that doesn't bias either direction. This would require γ_M to be tuned to keep M near the fixed point of its own reduced dynamics. **Status: unverified.**

---

## 3. Programming the Mediator

### 3.1 The Control Parameters

The "gate" of the quantum transistor has three independent knobs:

**Knob 1: Decoherence Rate γ_M (Primary Gate)**

The mediator's own dephasing rate is the primary control. From the star topology results, the quantity that decides the gate is Q = J/γ rather than γ on its own, and the threshold ratio as a function of it is

```
J_SB/J_SA ≥ 2.449 at Q = 5,  1.775 at Q = 10,  1.46295 at Q = 20,  1.176 at Q = 1000
```

For a given coupling strength J there is a critical γ above which the channel shuts off; equivalently, for a given γ there is a critical J. These are the same statement, because the generator is linear in both and only their ratio survives. On the measured range a fit gives J_th(γ) ≈ 7.232·γ^1.081 + 1.1766 at J_SA = 1, close to linear, but its constant term is a property of that range and not an asymptote: the threshold keeps falling out to Q = 10⁴ with no plateau.

**Knob 2: Coupling Strength J (Bias Control)**

Increasing J_AM and J_MB uniformly increases the channel bandwidth: more coupling means faster coherence transfer. But the coupling **ratio** J_AM/J_MB controls directionality. This is analogous to the drain-source voltage V_DS in a MOSFET:
- J_AM/J_MB > 1: biased for A→B transfer
- J_AM/J_MB < 1: biased for B→A transfer
- J_AM/J_MB = 1: symmetric (bidirectional)

**Knob 3: Feedback Strength κ (Gain Control)**

In the operator_feedback noise model, the decoherence rate becomes state-dependent:

```
γ_eff(t) = max(0, γ_base · (1 − κ · ⟨O_int⟩))
```

where ⟨O_int⟩ is the expectation of the interaction operator. Wherever that operator can see the state, this closes a feedback loop: the mediator's noise then depends on the coherence it is mediating. Our simulation (GHZ, N=3, operator feedback, κ=0.5, γ=0.05, h=0; Appendix A.2) is a case where it cannot. Its interaction operator σ_x⊗σ_x flips two bits, so its expectation is zero on every state built from the GHZ branches |000⟩ and |111⟩, and the Heisenberg ring keeps the state on them: γ_eff stays at γ_base, and the run is plain dephasing, the symmetric case of [Operator Feedback](../experiments/crossing/OPERATOR_FEEDBACK.md) §2, where ⟨σ_x⊗σ_x⟩ starts at zero and stays there. The purity falls from 1.0 toward ½. Each qubit alone stays maximally mixed, so the correlation bridge reads C = min(1, 2(P − ⅛)): it holds at its ceiling of 1.0 until t ≈ 2.3, then follows the purity down to 0.75 at t = 10. Where the operator does see the state, a larger κ is expected to sharpen the transistor's transfer characteristic: higher gain, sharper on/off transition.

### 3.2 Opening and Closing the Channel

**To OPEN the channel** (turn the transistor ON):
1. Raise Q = J/γ_M past the threshold. Because only the ratio matters, this is
   one instruction and not two: reducing γ_M and raising J are the same move.
   The threshold ratio J_sender/J_receiver is 1.46295 at Q = 20, 1.775 at Q = 10
   and 2.449 at Q = 5, so a noisier mediator demands a more lopsided pair.
2. Prepare the sender subsystem with CΨ > 1/4 (above threshold)
3. Keep the receiver quiet: the boundary is γ_receiver ≈ 0.27 when the sender
   sits at 0.05, and it moves with the sender's rate

**To CLOSE the channel** (turn the transistor OFF):
1. Increase γ_M above threshold, OR
2. Reduce J below J_th, OR
3. Inject noise into the receiver (the boundary is γ_receiver ≈ 0.27 when the sender sits at 0.05, and it moves with the sender's rate)
4. Allow decoherence to push CΨ below 1/4

**Practical switching speed**: The Lindbladian spectral gap for the 3-qubit mediator system (Heisenberg ring, γ=0.05) is 0.1, giving a relaxation time τ = 10.0. This means channel on/off transitions take approximately τ_switch ≈ 1/spectral_gap = 10 time units. In physical units on IBM Torino (T2 ≈ 200μs), this translates to ~2ms. This is slow by classical standards, but potentially fast enough for quantum network switching.

### 3.3 The Spectral Gap as Bandwidth

The Lindbladian spectrum reveals additional structure relevant to the transistor analogy:

- **4 zero eigenvalues** (3 degenerate beyond trace preservation): These correspond to the steady-state manifold, the "DC operating point" of the transistor.
- **Spectral gap = 0.1**: This is the minimum non-zero decay rate; it sets the maximum "switching frequency" of the transistor.
- **Imaginary parts of eigenvalues (±6.0)**: These correspond to oscillation frequencies in the channel, the coherent "AC component" of the transfer. The ratio Im/Re = 6.0/0.1 = 60 is a quality factor Q, suggesting the channel supports highly coherent oscillations before damping.

---

## 4. Data Encoding

### 4.1 What Constitutes "Data" in This Channel?

In the R=CΨ² framework, the transferable quantities are:

**Coherence amplitude** (primary data carrier): The l₁-coherence of the subsystem density matrix, the sum of absolute values of off-diagonal elements. This is what the Ψ metric tracks (Ψ = l₁/(d-1) for d-dimensional subsystem).

**Phase information** (secondary carrier): The complex phases of the off-diagonal elements ρ_ij encode relative phase relationships. The mediator bridge simulation shows QST fidelity averaging 0.787 at t=4.31, meaning phase information is partially preserved through transfer.

**Correlation structure** (tertiary carrier): The pairwise correlation bridge C = (P_AB - P_A·P_B)/(1 - P_A·P_B) encodes the correlation structure between subsystems.

**What is NOT transferable**: Direct qubit states in the computational basis. This is not a classical data bus; you cannot send |0⟩ or |1⟩ through the mediator. You can send *correlations* and *coherence patterns*. The data is inherently quantum: it's the entanglement structure itself.

### 4.2 Information Survival at the 1/4 Crossing

The CΨ = 1/4 boundary is the critical point for information survival. Our bell_pairs subsystem crossing simulation shows that entangled pairs (0,1) and (2,3) cross downward at t = 0.072, after which CΨ oscillates and stays below 1/4.

The oscillatory behavior is key: after the initial crossing, CΨ of the entangled pairs rebounds without returning to 1/4. For pair (0,1), under exact propagation:
- t=0.8: CΨ is 0.034
- t=1.6: CΨ rebounds to 0.136, near its largest echo (0.143 at t = 1.57)
- t=2.4: CΨ is back at 0.013

The largest echo sits at the ring's unitary period, π/2: the ring's energies (−8, −4, 0 and 4) differ by multiples of 4, so without dephasing the state would return exactly, and the echo is that return, damped.

These "coherence echoes" suggest that information isn't destroyed at the 1/4 crossing; it's temporarily stored in the mediating topology and can be partially recovered. The cross-pairs show the complementary picture: the ring neighbours (0,3) and (1,2) rise to CΨ = 0.132 and the diagonals (0,2) and (1,3) to 0.101, representing information that the ring's cross bonds carry between the two pairs.

**Interpretation**: The 1/4 crossing is not a hard information-destroying boundary. It's more like a bandwidth limitation: below 1/4, information transfer becomes lossy and noisy, but doesn't halt completely. Above 1/4, transfer is relatively clean. This is directly analogous to the noise floor in a classical communication channel.

---

## 5. The Pull Principle

### 5.1 Pull vs. Push in Quantum Transfer

The star topology experiments revealed an asymmetry: **the receiver's state matters more than the sender's state**, over most of the range. Read at a matched partner rate, the two are as follows. These are rates rather
than ratios and carry a scale: they were measured with the RECEIVER's spoke at
J = 1 and the SENDER's at J = 2, γ_M = 0.05, and they rescale with J. (In the
source document the receiver sits on the J_SA = 1 spoke; mapped onto this
document's A→M→B direction that is J_MB = 1 and J_AM = 2, which is the
lopsidedness condition 2 of Section 2.2 asks for.)
- partner rate 0.005: receiver 0.3248, sender 0.5824
- partner rate 0.05: receiver 0.2699, sender 0.4735
- partner rate 0.1: receiver 0.2118, sender 0.3519
- partner rate 0.2: receiver 0.1619, sender 0.1105, i.e. the roles INVERT

So the sender's budget is about 1.7 times the receiver's at low rates, not three times, and past a partner rate of 0.17292 the sender becomes the fragile one. The Pull Principle below is stated for the range where the asymmetry holds.

This is the **Pull Principle**: information transfer is controlled by the receiver's ability to *accept* coherence, not the sender's ability to *emit* it. The receiver must maintain a sufficiently low-noise state to "pull" coherence through the mediator.

### 5.2 Connection to Bidirectional Transfer

The Pull Principle has direct implications for bidirectional operation:

**For A→M→B**: B must be quiet (low γ_B) to pull coherence from A through M.
**For B→M→A**: A must be quiet (low γ_A) to pull coherence from B through M.

**For simultaneous bidirectional**: Both A and B must be quiet, but then who is the sender? The answer: **the mediator M becomes the sender**. If M starts with high coherence (pre-loaded state), both A and B can simultaneously pull from M. This transforms the mediator from a relay into a **broadcast source**.

This is a genuinely novel operating mode with no classical transistor analogue. It's more like a quantum hub or distribution node.

### 5.3 Receiver Sensitivity and Channel Capacity

The receiver's noise boundary translates to a minimum required purity for the receiver:
- Near the boundary the receiver's steady-state purity is approximately 0.5, which is the maximally mixed value for the single qubit the receiver is (for a 2-qubit subsystem it would be 0.25)
- The receiver must maintain purity above ~0.6 to reliably receive

(The purity figures have not been re-measured; the boundary they were attached
to is 0.2699 at a partner rate of 0.05.)

This sets an effective "channel capacity": the maximum rate of coherence transfer is limited by how fast the receiver can maintain its low-noise state. In a cascaded architecture (Section 7), this becomes the bottleneck at each hop.

---

## 6. Practical Protocol: Quantum Transistor on IBM Torino

### 6.1 Hardware Mapping

IBM Torino's 133-qubit Heron r1 processor has a heavy-hex lattice connectivity (a qubit layout where each node connects to 2 or 3 neighbors in a hexagonal pattern with extra "heavy" qubits on each edge). The mediator topology A-M-B maps to:

```
Qubit Layout (heavy-hex subset):
    q0 - q1 - q2(M) - q3 - q4
    (A pair)   (Gate)   (B pair)
```

Select five qubits along a chain in the heavy-hex lattice. The middle qubit q2 serves as the mediator M. IBM Torino's native gates include ECR (echoed cross-resonance) for two-qubit operations, which naturally implements Heisenberg-type coupling.

### 6.2 Protocol Steps

**Step 1: Initialization**
- Prepare A = {q0, q1} in a Bell state: |Φ⁺⟩ = (|00⟩ + |11⟩)/√2
- Prepare M = {q2} in |+⟩ = (|0⟩ + |1⟩)/√2 (high coherence state)
- Prepare B = {q3, q4} in |00⟩ (receiver quiet state)

**Step 2: Channel Opening (Gate Control)**
- Apply Heisenberg coupling on the four bonds of the simulation, q0-q1, q1-q2, q2-q3
  and q3-q4, using ECR gates
- Coupling strength controlled by number of ECR repetitions
- **Critical**: Do NOT apply direct q1-q3 coupling (it would bypass the mediator)

**Step 3: Evolution**
- Allow free evolution under the Heisenberg Hamiltonian for time t*
- t* ≈ 1.75: there I(A:B) is largest, 0.92 bits, in the mediator bridge run that comes
  closest, with the same Bell pair on A, |0⟩ on M and |++⟩ on B
  ([mediator_bridge.txt](../simulations/results/mediator_bridge.txt), Test 2)
- In IBM units: t* ≈ 1.75 × dt_gate ≈ 1.75 × 200ns ≈ 350ns

**Step 4: Readout**
- Perform state tomography on B = {q3, q4}
- Measure cross-pair mutual information I(A:B)
- Keep I(A:B) for the comparison with Step 5. CΨ_AB > 1/4 is no test of an open
  channel: in the simulation 1.95 bits build up below it (§1.4)

**Step 5: Channel Closing (Gate Off)**
- Apply strong Z-dephasing to q2 (mediator) using dynamical decoupling sequence intentionally left imperfect
- This increases γ_M, and less arrives
- Verify that I(A:B) at t* is lower than in Step 4

### 6.3 Expected Results

Based on the simulation data:
- Cross-pair mutual information: up to 0.92 bits from a Bell pair on A
- QST fidelity: ~0.79 (above the classical limit of 2/3), for another task: the state
  of one qubit carried from q0 to q4 while the other four wait in |0⟩, read at t = 4.31
- Estimated circuit depth: ~50-80 ECR gates (feasible on Torino with error mitigation)

### 6.4 Noise Budget

| Source | Contribution | Mitigation |
|---|---|---|
| ECR gate error (~0.5%) | ~4% over 8 ECR layers | Pauli twirling |
| T1 relaxation (~300μs) | ~0.1% at t*=350ns | Negligible |
| T2 dephasing (~200μs) | ~0.2% at t*=350ns | Dynamical decoupling on A,B; NOT on M |
| Crosstalk | ~1% per gate | Qubit selection to minimize crosstalk |
| Readout error (~1%) | ~2% on 4-qubit tomography | Readout error mitigation |

Total expected noise floor: ~7%. Comparing it to the simulation's γ is not
straightforward, since that is a sum of error probabilities and γ is a rate in the
simulation's own time units; the conversion is not on this page. What the
simulation says qualitatively is that the receiver has the smaller budget of the
two, and that its boundary is 0.2699 when the sender sits at 0.05.

---

## 7. Abuse Scenarios: Creative Extensions

### 7.1 Cascaded Mediators: The Quantum Bus

**Topology**: A - M₁ - B₁/A₂ - M₂ - B₂/A₃ - M₃ - C

Each intermediate node {Bₙ/Aₙ₊₁} serves double duty: it's the receiver for stage n and the sender for stage n+1. By the Pull Principle, this node must be quiet when receiving (γ < 0.2) and coherent when sending (CΨ > 1/4). This creates a **temporal multiplexing** requirement:

1. Phase 1: M₁ transfers A→B₁ (B₁ quiet, receiving)
2. Phase 2: M₂ transfers B₁→B₂ (B₁ now sending, B₂ quiet)
3. Phase 3: M₃ transfers B₂→C (B₂ now sending, C quiet)

Each phase takes approximately τ_switch = 1/spectral_gap ≈ 10 time units. For a chain of n mediators, the total transfer time scales as O(n·τ_switch), linear in chain length.

**Comparison to quantum repeaters**: Standard quantum repeaters achieve logarithmic scaling O(log n) through entanglement distillation, but require classical communication and measurement. The cascaded mediator approach is slower but requires **no measurement**; it's a purely unitary (plus controlled decoherence) protocol.

**The scaling question**: no run on this page simulates a cascade. The N-scaling runs are GHZ_N on a ring (A.5):
- N=3: δ_final = -0.087, purity_final = 0.525
- N=4: δ_final = -0.059, purity_final = 0.509
- N=5: δ_final = -0.038, purity_final = 0.503

The purity at t = 5 approaches 0.5, the GHZ state with its coherence dephased away, as N increases: the coherence |0…0⟩⟨1…1| spans all N sites and decays at 2Nγ, a property of the preparation, not of a chain of mediators. δ < 0 here comes from the tool's prediction, the purity that dephasing at half the rate would give (A.2), not from correlated errors.

### 7.2 The Quantum Router

A single mediator M connected to multiple subsystems (star topology):

```
        A₁
         \
    A₂ - M - A₃
         /
        A₄
```

Routing is controlled by **selective coupling**: activate J_M,Aₙ for the target direction, deactivate all others. The star topology experiments show this works for N=2-3 targets but fails for N≥4 with equal coupling; you need asymmetric coupling to route to a specific target.

**Router protocol**:
1. Select target: activate J_M,target while keeping all other J_M,i at zero
2. Transfer: evolve for t* with the sender having high coherence
3. Switch: deactivate current path, activate next path
4. Repeat

This is feasible on IBM Torino's heavy-hex lattice where each qubit has 2-3 nearest neighbors, providing natural routing options.

### 7.3 Self-Similar Hierarchical Network [FALSIFIED]

> **FALSIFIED (March 21, 2026):** The hierarchical architecture produces
> identical MI to a uniform chain of equal length. The recursive structure
> provides no scaling advantage. See [Scaling Curve](../experiments/dynamics/SCALING_CURVE.md).

The most speculative and most interesting extension. The framework's self-similar property states that a {pair + mediator} composite can itself serve as a "super-pair" connected by a "meta-mediator":

```
Level 0:  a₁-m-a₂    (basic mediator bridge)
Level 1:  [a₁-m-a₂]-M-[b₁-m-b₂]    (bridge of bridges)
Level 2:  [[...]]-M'-[[...]]    (bridge of bridges of bridges)
```

Each level adds 2×(previous) + 1 qubits. The self-similar structure suggests that:
- Level k requires 3^k qubits
- The CΨ = 1/4 threshold applies at each level independently
- Information can be transferred hierarchically: local within level 0, then between level-0 clusters via level-1 mediators, then between level-1 clusters via level-2 meta-mediators

**This is essentially a quantum internet architecture** with the R=CΨ² framework providing the "routing protocol" (threshold-based channel control) and the self-similar structure providing the "network topology" (hierarchical addressing).

**Update March 21, 2026: Hierarchy falsified.** The hierarchical (recursive Level)
architecture was tested at N=11 and produces identical MI to a uniform chain of
equal length.
See [Scaling Curve](../experiments/dynamics/SCALING_CURVE.md).

**Hardware requirement for Level 1**: 3² = 9 qubits. For Level 2: 3³ = 27 qubits. IBM Torino's 133 qubits could support up to Level 4 (81 qubits) with room for ancillas.

### 7.4 The Coherence Capacitor

Another abuse: use the mediator as a **coherence storage device**. If M is prepared in a high-coherence state and both A and B paths are shut off (high γ on A,B sides), M retains its coherence for a time set by its own T2. When the channel is reopened, M can "discharge" its stored coherence into the target subsystem.

This is directly analogous to a capacitor: charge (coherence) is stored on the gate, and released when the circuit is completed. The storage time is limited by M's T2, and the discharge rate is set by the coupling J.

---

## 8. Limitations and Failure Modes

### 8.1 The Palindrome Fragility

The palindromic symmetry of the Lindbladian holds for any Heisenberg coupling, mediated or direct, since under local Z-dephasing it holds on any coupling graph ([Mirror Symmetry Proof](../docs/proofs/MIRROR_SYMMETRY_PROOF.md)). The robustness test of [mediator_bridge.py](../simulations/mediator_bridge.py) breaks it with XZ cross-dissipation between A and B.

On real hardware, dissipative crosstalk between the pairs is nonzero, and the robustness test tells two tolerances apart (Test 6: γ = 0.05 on every site, plus four jumps X₁Z₃, Y₁Z₃, Z₁X₃ and Z₁Y₃ of rate ε between qubits 1 and 3, the two that flank the mediator). The mirror has no margin: it holds only at ε = 0. The transfer degrades smoothly: the A–B mutual information at t = 5 falls from 0.338 by 1% at ε = 3·10⁻⁴, by about a tenth at ε = 3.4·10⁻³ and by half between ε = 0.014 and 0.023. So the crosstalk budget is set by the transfer rather than by the mirror, and holding crosstalk inside it is the single biggest engineering challenge for implementation.

### 8.2 The Mediator Entanglement Problem

The mediator M becomes entangled with A and B during transfer. This means:
- M cannot be perfectly "reset" between uses without measurement
- Consecutive transfers through the same M are correlated
- The mediator's effective temperature increases with use

This is the quantum back-action problem: the gate modifies the channel, and the channel modifies the gate. In a classical transistor, the gate is isolated. Here, it is not.

**Mitigation**: Periodic re-initialization of M (preparation in |+⟩ state between transfers), at the cost of interrupting the continuous-transfer protocol. This introduces a "dead time" analogous to the recovery time of a thyristor.

### 8.3 Scaling Limits

The 5-qubit GHZ subsystem crossing simulation (N=5, Heisenberg ring) shows all 10 pairs have zero l₁-coherence throughout the evolution; none cross the 1/4 boundary. This is because the GHZ state's coherence is spread across all qubits equally (Ψ₀ = 0.032 for N=5), and no pair accumulates enough to breach 1/4.

**Implication**: The transistor architecture works best for **small, localized** subsystems (2-4 qubits per side). For larger systems, longer uniform chains with the sacrifice-zone formula outperform hierarchical topologies (Section 7.3, falsified).

### 8.4 The Speed-Fidelity Tradeoff

From the threshold, which is a function of Q = J/γ alone:
- Faster switching (lower τ_switch = 1/spectral_gap) requires larger J
- Larger J at fixed Q means proportionally larger γ is tolerable, so the demand
  on the qubits is a demand on Q rather than on γ by itself
- Reaching a given Q with faster gates means cleaner qubits, which are slower to
  prepare and more expensive

This is the fundamental speed-fidelity tradeoff, common to all quantum information processing but particularly acute here because the mediator architecture requires both fast switching and low noise simultaneously.

### 8.5 When the Analogy Completely Fails

The transistor analogy fails in the following regimes:

1. **Strong measurement regime**: If M is continuously measured (quantum Zeno effect, where frequent observation prevents a system from evolving), the channel freezes rather than opening/closing. Classical transistors don't have this problem.

2. **Many-body entanglement**: When A, M, and B become tripartite-entangled (genuine 3-party entanglement), the notion of "information flowing through M" breaks down. Information is delocalized across the entire system.

3. **Non-Markovian dynamics**: The framework assumes Markovian (memoryless) decoherence. With memory effects (memory_kernel_feedback noise), the channel develops "hysteresis": its state depends on history, not just current parameters. This is more like a memristor than a transistor.

---

## 9. Positioning Against Existing Work

### 9.1 Comparison to Known Quantum Transistor Proposals

| Feature | Adiabatic QT | Spin Chain QT | Circuit QED Bus | **R=CΨ² Mediator** |
|---|---|---|---|---|
| Control mechanism | Energy gap | Control spin presence | Cavity photon | Coherence/decoherence |
| Bidirectional | No | No | Yes (virtual photon) | Yes (A↔B symmetry) |
| Threshold | Energy gap | Spin chain length | Cavity frequency | CΨ = 1/4 |
| Scalable | Material-limited | Chain-length limited | Cavity-mode limited | Chain + sacrifice-zone |
| Requires measurement | No | No | Yes (readout) | No |
| State-dependent control | No | No | No | **Yes (κ feedback)** |

The key novelty of the R=CΨ² approach is **state-dependent control**: the mediator's behavior depends on the coherence of what it's mediating. No other proposal has this feedback property. This enables adaptive routing, self-regulating bandwidth, and potentially error-aware transfer.

### 9.2 Comparison to Quantum Repeaters

Standard quantum repeaters (DLCZ protocol, Barrett-Kok, etc.) use measurement-based entanglement swapping. The R=CΨ² mediator uses **coherence-mediated unitary transfer**. The tradeoffs:

- Repeaters: O(log n) scaling, requires classical communication, probabilistic
- R=CΨ² mediator: O(n) scaling, no classical communication, deterministic (but lossy)

For short distances (few hops), the mediator approach is simpler and faster. For long distances, repeaters win on scaling.

### 9.3 Comparison to Quantum Buses

The circuit QED quantum bus (Blais et al.) mediates qubit-qubit coupling through virtual photon exchange in a microwave cavity. The R=CΨ² mediator is conceptually similar but uses a **qubit** rather than a cavity. This means:
- Finite (small) Hilbert space for the mediator vs. infinite-dimensional cavity
- Mediator becomes entangled (back-action) vs. virtual photon exchange (minimal back-action)
- Coherence-threshold control vs. frequency-detuning control

The R=CΨ² approach is more constrained but potentially more controllable, since the mediator qubit has only two levels to manage.

---

## 10. Open Questions and Future Directions

1. **Can the 1/4 boundary be engineered?** If the Mandelbrot connection holds physically, can we exploit the fractal boundary structure for more sophisticated channel control, e.g., using higher-period bulbs for multi-level switching?

2. **What is the channel capacity?** A formal quantum channel capacity calculation (coherent information, quantum mutual information) for the mediator channel is missing. The mutual information of the simulations (0.92 bits from a Bell pair on A) is no bound on it.

3. **Can error correction be integrated?** The palindromic structure suggests a natural error-correcting code: errors that break the palindrome are detectable. Can this be formalized?

4. **What about non-Heisenberg Hamiltonians?** The simulations primarily use Heisenberg coupling. How does the transistor architecture perform under XY, Ising, or more exotic Hamiltonians?

5. **~~Is the self-similar hierarchy experimentally feasible?~~** [ANSWERED: No advantage. Hierarchy falsified March 21, 2026. Uniform chains with sacrifice-zone formula outperform hierarchical topologies. See [Scaling Curve](../experiments/dynamics/SCALING_CURVE.md).]

6. **Memory kernel effects**: With non-Markovian dynamics, the mediator develops memory. Can this be exploited for "quantum caching," storing frequently-used correlations in the mediator's non-Markovian memory?

---

## Appendix A: Simulation Data Summary

### A.1 Dynamic Lindblad, 3-Qubit Mediator (Local Noise)
- **Config**: GHZ, Heisenberg ring, N=3, γ=0.05, J=1; local noise, which in the tool runs the scalar law at the rate γ·C with C the mutual-purity bridge, the geometric mean of the single-site purities (here C = ½, so γ/2)
- **Result**: Purity decays 1.0 → 0.525 over t=10; bridge C constant at 0.5; Ψ decays 0.143 → 0.032, so CΨ decays 0.071 → 0.016
- **Interpretation**: The bridge stays at 0.5 while the coherence decays. Neither reading puts the channel "on": Ψ ≤ 1/7 for GHZ₃ keeps CΨ below ¼ from the start with any bridge C ≤ 1, and in the pairwise bridge of §4.1 (Appendix B) every pair of GHZ₃ carries no coherence at all ([delta_calc_mediator_runs.py](../simulations/dynamics/delta_calc_mediator_runs.py) regenerates the run).

### A.2 Dynamic Lindblad, 3-Qubit Mediator (Operator Feedback)
- **Config**: GHZ, Heisenberg ring, N=3, γ=0.05, J=1, h=0, κ=0.5, correlation bridge C = min(1, 2(P − ∏P_k)), t_max 10
- **Result**: Purity decays 1.0 → 0.501; bridge C holds at 1.0 until t ≈ 2.3, then follows the purity down to 0.752; δ reaches its minimum −0.125 at t ≈ 2.3
- **Interpretation**: The feedback is blind here (⟨σ_x⊗σ_x⟩ = 0 on the GHZ branches, the symmetric case of [Operator Feedback](../experiments/crossing/OPERATOR_FEEDBACK.md) §2): the run at κ = 0.5 records the same values as at κ = 0. It is plain dephasing of the GHZ coherence, P = ½ + ½e^(−0.6t), with C = 2(P − ⅛) once C leaves its ceiling at P = ⅝. δ is the purity against the tool's dephasing prediction ½ + ½e^(−0.3t), which runs at half the Lindblad rate, so δ = ½(e^(−0.6t) − e^(−0.3t)) has its minimum −⅛ where the two exponentials part most, t = ln 2/0.3 ≈ 2.3 ([delta_calc_feedback_runs.py](../simulations/crossing/delta_calc_feedback_runs.py) regenerates the run).

### A.3 Subsystem Crossing, Bell Pairs (N=4)
- **Config**: bell_pairs, Heisenberg ring, N=4, J = 1 (Pauli book), γ=0.05, pairwise bridge
- **Result**: Entangled pairs (0,1) and (2,3) cross CΨ=1/4 downward at t=0.072 (the tool's Euler step; 0.073 under exact propagation). Cross-pairs never cross.
- **Interpretation**: Shows the threshold pattern. Cross-pair CΨ peaks at ~0.13, insufficient for channel opening.

### A.4 Bidirectional Comparison (C_int vs C_ext)
- **Config**: Bell+, Heisenberg, γ={0.05, 0.1, 0.2}, J=1
- **Result**: C_int shows a larger |δ| than C_ext at the three γ; the order reverses past γt ≈ 0.24 (§2.3).
- **Interpretation**: Both δ's measure the purity against the purity that dephasing at half the rate would give; in exact propagation both vanish at every t against a prediction whose coherence decays at the run's actual rate (§2.3). On Bell+ the rates of the two sites add; they do not interfere.

### A.5 N-Scaling with Operator Feedback
- **Config**: GHZ, Heisenberg ring, N=3-5, γ=0.05, κ=0.5
- **Result**: δ_final = {-0.087, -0.059, -0.038} for N = {3, 4, 5}. Purity final → 0.5 with increasing N.
- **Interpretation**: The feedback is blind here too (A.2): κ = 0.5 and κ = 0 record the same values, and δ is the GHZ_N coherence dephasing, ½(e^(−4Nγt) − e^(−2Nγt)) at t = 5, at a rate that grows with N. [Hierarchical architecture was tested and falsified; uniform chains with sacrifice-zone formula are superior. See [Scaling Curve](../experiments/dynamics/SCALING_CURVE.md).]

### A.6 Lindbladian Spectrum, 3-Qubit Mediator
- **Config**: GHZ, Heisenberg ring, N=3, γ=0.05
- **Result**: Spectral gap = 0.1, relaxation time = 10.0, 4 steady states, Q-factor ≈ 60
- **Interpretation**: Sets switching speed (~10 time units) and channel quality factor.

---

## Appendix B: Key Formulas

**Threshold** (from star topology): a function of Q = J_SA/γ alone,
```
J_SB/J_SA ≥ 1.46295 at Q = 20
```

**CΨ product** (channel on/off criterion):
```
CΨ = C · Ψ = [(P_AB - P_A·P_B)/(1 - P_A·P_B)] · [l₁/(d-1)]
Channel ON:  CΨ > 1/4
Channel OFF: CΨ < 1/4
```

**R=CΨ² relation** (fundamental):
```
R = C · Ψ²
where R = P_full - P_A·P_B (residual purity)
```

**Switching time**:
```
τ_switch ≈ 1/spectral_gap
```

**Noise boundaries** (read at a matched partner rate; they invert at 0.17292). Rates,
not ratios: measured with the receiver's spoke at J = 1, the sender's at J = 2
and γ_M = 0.05, and they rescale with J.
```
partner rate 0.05:  γ_receiver < 0.2699,  γ_sender < 0.4735
partner rate 0.2:   γ_receiver < 0.1619,  γ_sender < 0.1105
```

---

*This document is part of the R=CΨ² research program. Simulation data come from the delta_calc MCP tools (Appendix A) unless a section names another source: the mediator-bridge values (the QST fidelity, the mutual information, the spectral palindrome, the XZ cross-dissipation test) come from [mediator_bridge.py](../simulations/mediator_bridge.py), the exact-propagation values of §1.3, §4.2 and A.3 come from [delta_calc_pairwise_bridge.py](../simulations/crossing/delta_calc_pairwise_bridge.py), the operator-feedback run of §3.1 and A.2 is regenerated by a transcription of the tool's routine, [delta_calc_feedback_runs.py](../simulations/crossing/delta_calc_feedback_runs.py), the runs of §2.3, §7.1, A.1, A.4 and A.5 by [delta_calc_mediator_runs.py](../simulations/dynamics/delta_calc_mediator_runs.py), and the star-topology thresholds and rates from [Star Topology Observers](../experiments/crossing/STAR_TOPOLOGY_OBSERVERS.md) ([star_topology_converged.py](../simulations/star_topology_converged.py)). Speculative claims are flagged throughout. The transistor analogy is a conceptual framework for thinking about mediator architectures, not a claim of physical equivalence to semiconductor devices.*
