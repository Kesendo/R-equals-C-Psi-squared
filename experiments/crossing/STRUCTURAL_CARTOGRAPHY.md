# Structural Cartography: Mapping CΨ Visibility Windows on a 3D Manifold

<!-- Keywords: CΨ visibility window structure, quantum state reduced process,
PCA quantum state trajectory, Bell fidelity vector quantum, Liouvillian eigenmode
Pauli fingerprint, quantum classical separation purity, glide switch transition
mode, star topology structural analysis, parameter sweep robustness quantum,
XX tensor symmetry reduced state, R=CPsi2 structural cartography -->

**Status:** Phase A complete (descriptive cartography), Phase B-C open
**Date:** March 8-10, 2026
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)

---

## What this document is about

When CΨ rises above 1/4 for a qubit pair, a "visibility window" opens:
a time interval where the pair is quantum-correlated enough to cross
the boundary. This document maps what happens inside those windows.
The approach is cartography: measure everything first, interpret later.
The main finding is that the windows are far simpler than they look.
Although a generic two-qubit state needs 15 numbers to describe, these
windows live on a 3-dimensional surface (98% of variance in just three
directions). Two transition modes alternate: "glide" (both qubits rotate
together smoothly) and "switch" (one qubit flips hard, coinciding with
the mediator's coherence dropping to zero). The phase structure is
entirely Hamiltonian; noise only reduces amplitude without rotating
anything.

## Abstract

CΨ visibility windows (time intervals where CΨ > 1/4 for a given
observer pair) are analyzed as a structured reduced-state process. PCA (Principal Component Analysis, a method that finds the few directions of largest variation in high-dimensional data)
on 9 windows of the star topology (Bell_SA ⊗ |+⟩_B, J_SA=1.0, J_SB=2.0,
γ=0.05) reveals that **3 dimensions explain 98% of the variance**: sector
balance (69%), mixedness (22%), and temporal decay (7%). The windows do
not roam through generic 15-parameter two-qubit state space; they live on
a 7-parameter X⊗X-symmetric subspace (re-analyzed 2026-04-29: this is algebraically the n_YZ-even = Π²-eigenstate-(+1) sector of the 16 Pauli-Pairs minus the trivial II; see PROOF_BIT_B_PARITY_SYMMETRY / F63). Two transition modes exist:
**glide** (smooth correlated rotation in YZ/ZY Pauli plane, both qubits
together) and **switch** (hard sector flip via single-qubit-B operation,
coinciding with S-coherence dropping to zero). The phase skeleton is
entirely Hamiltonian (noise mainly damps amplitude; it rotates phase
only from second order in γ on).
Parameter sweeps confirm robustness: the sweeps see no frequency shift at
their resolution, none occurs at first order in γ, and under uniform γ none
at all for a mode whose eigenvector has a single Hamming distance; the
two-sector structure survives all tested perturbations, and four
independent mechanisms are mapped (topology → frequencies, symmetry →
sectors, noise → damping, initial state → visibility).

---

## Principle

Map first. Interpret later.

CΨ visibility windows contain structured reduced states. Before asking what
they mean, we characterize what they are: what varies, what persists, what
predicts the next window, and what part of the evolution is coherent versus noisy.

## Working thesis

The windows do not behave like unrelated snapshots. They look like a
low-dimensional, partially coherent, memory-bearing process observed through
a reduced subsystem view. The right formal question is:

> What is the minimal predictive description of the CΨ window sequence?

## Formal framing

CΨ windows are treated as samples from a **multi-time quantum process** with
structure, memory, and noise. The formal language is process tensor (a mathematical object that encodes the full multi-time correlations of an open quantum system, generalizing the density matrix to sequences of events) / multi-time
open quantum dynamics (Pollock et al. 2018, arXiv:1512.00589).

This lets us ask: what is the minimal predictive description of the CΨ window
sequence?

## Analysis layers

### Layer 1: Per-window state chart

Each window gets embedded in a common feature space:

- **Bell fidelity vector**: F = [F_Phi+, F_Phi-, F_Psi+, F_Psi-]
- **Purity**: Tr(rho^2)
- **Von Neumann entropy** (the quantum generalization of Shannon entropy; measures how mixed a state is, 0 for pure, log₂d for maximally mixed): -Tr(rho log2 rho)
- **Entanglement**: concurrence, CΨ
- **Coherence**: normalized l1, selected off-diagonal magnitudes
- **Phase coordinates**: arg(rho_00,11), arg(rho_01,10), unwrapped across windows
- **Symmetry residuals**: |rho_00 - rho_11| + |rho_01 - rho_10|
- **Gate coordinate**: S-coherence or equivalent gating scalar

### Layer 2: Inter-window transitions

How one window changes into the next:

- Trace distance between adjacent windows
- State fidelity between adjacent windows
- Bell-vector drift: ||F^(n+1) - F^(n)||
- Phase advance: unwrapped phase change per window
- Symmetry drift

### Layer 3: Sequence-level information

The "grammar" layer (used as metaphor, not literal claim):

- **Bell entropy per window**: H = -sum(F_i log2 F_i)
- **Block entropy H(L)**: entropy of L-window blocks after discretization
- **Entropy rate**: h ~ H(L) - H(L-1) = new information per window
- **Excess entropy**: E = I(past; future) = predictive structure
- **Adjacent mutual information**: I(X_n; X_{n+1})
- **Effective memory length**: smallest k where conditioning saturates

### Layer 4: Coherent vs noisy decomposition

- Run at gamma=0 as coherent baseline
- Compare noisy trajectory against baseline
- Quantify residual: trace distance, infidelity, purity loss, phase disruption
- Ask: how much of the window structure is Hamiltonian, how much is noise?

## Terminology

### Use these terms
- multi-time quantum process
- reduced-state process
- CΨ window sequence
- Bell-centered feature chart
- predictive transition structure
- coherent drift / dissipative residual
- structural cartography
- persistent symmetries
- memory length / memory complexity

### These are metaphors (label them as such)
- alphabet = minimal distinguishable feature set
- grammar = transition constraints across windows
- morphology = transform pattern window to window
- utterance = one observation window

### Avoid as primary framing
- protocol, packet, header, payload
- semantic content, meaning of the window
- "the system communicates messages"

## What we already know from today's observations

From WHATS_INSIDE_THE_WINDOWS.md (Tier 2, computationally verified):

- Bell fidelity vector changes window to window (Phi+ dominant, decaying)
- Populations stay symmetric (persistent symmetry)
- Phases rotate systematically (coherent drift)
- Fidelity decays 0.78 -> 0.58 over 8 windows (dissipative contribution)
- S-coherence gates window openness (gate coordinate)
- Phase transport from S to AB is real but standard Heisenberg
- Transport works in both open and closed windows (channel always on)
- Concurrence alone predicts sensitivity better than CΨ (Bridge Test B=-0.024)
- But sensitivity is not comprehension - we do not know what the content is

## Next concrete steps

### Phase A: Descriptive cartography
Compute the full per-window feature chart for the existing star topology run.
Plot all Layer 1 and Layer 2 metrics. Look for low-dimensional structure.

### Phase B: Memory and predictability
Discretize windows into coarse symbols (dominant Bell state, phase bin).
Compute block entropies, entropy rate, adjacent mutual information.
Estimate effective memory length.

### Phase C: Coherent vs noisy split
Run gamma=0 baseline. Compare. Quantify how much structure is Hamiltonian
(predictable, "grammatical") versus noise (unpredictable, "entropic").

## Safe claims

- CΨ windows are treated as a structured reduced-state process
- The analysis distinguishes descriptive metrics from sequence-level information
- The working hypothesis is that windows lie near a low-dimensional coherent
  drift manifold with noise as dissipative residual
- The objective is structural cartography before interpretation

## Phase A Results: Descriptive Cartography (March 2026)

Computed on star topology, Bell_SA x |+>_B, J_SA=1.0, J_SB=2.0, gamma=0.05.
9 CΨ_AB visibility peaks analyzed. Script: [`simulations/cartography_phase_a.py`](../../simulations/cartography_phase_a.py)

### Layer 1: Per-window feature chart

| # | t | CPsi | Phi+ | Phi- | Psi+ | Psi- | H_Bell | Pur | SvN | C | Psi | ph03 | S_coh | XX_norm |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 0.24 | 0.305 | 0.784 | 0.040 | 0.028 | 0.148 | 1.01 | 0.680 | 0.82 | 0.634 | 0.470 | +0.00pi | 0.644 | 8.6e-17 |
| 1 | 0.40 | 0.329 | 0.741 | 0.098 | 0.075 | 0.086 | 1.23 | 0.682 | 0.83 | 0.617 | 0.515 | +0.00pi | 0.656 | 1.0e-16 |
| 2 | 0.70 | 0.123 | 0.223 | 0.301 | 0.292 | 0.184 | 1.97 | 0.470 | 1.20 | 0.228 | 0.489 | +1.00pi | 0.008 | 1.3e-16 |
| 3 | 1.06 | 0.168 | 0.575 | 0.140 | 0.095 | 0.189 | 1.63 | 0.510 | 1.22 | 0.332 | 0.494 | -0.00pi | 0.393 | 1.5e-16 |
| 4 | 1.58 | 0.151 | 0.604 | 0.137 | 0.084 | 0.176 | 1.57 | 0.495 | 1.32 | 0.336 | 0.434 | +0.00pi | 0.462 | 1.8e-16 |
| 5 | 1.96 | 0.036 | 0.244 | 0.299 | 0.263 | 0.194 | 1.98 | 0.423 | 1.42 | 0.077 | 0.421 | +1.00pi | 0.003 | 2.2e-16 |
| 6 | 2.26 | 0.138 | 0.687 | 0.143 | 0.058 | 0.112 | 1.36 | 0.530 | 1.29 | 0.400 | 0.333 | -0.00pi | 0.646 | 2.4e-16 |
| 7 | 2.40 | 0.122 | 0.617 | 0.166 | 0.079 | 0.138 | 1.54 | 0.482 | 1.38 | 0.315 | 0.377 | -0.00pi | 0.525 | 2.9e-16 |
| 8 | 3.06 | 0.083 | 0.553 | 0.212 | 0.112 | 0.123 | 1.67 | 0.447 | 1.46 | 0.225 | 0.351 | -0.00pi | 0.461 | 3.2e-16 |

X tensor X symmetry exact at all windows (norm < 3.2e-16). Confirmed.

### Layer 2: Inter-window transitions

Two distinct regimes of transition:

**Smooth transitions** (small Bell-drift, high fidelity):
- 0->1: TD=0.438, Fid=0.791, BellDr=0.106 (within + sector)
- 3->4: TD=0.359, Fid=0.851, BellDr=0.034
- 6->7: TD=0.298, Fid=0.910, BellDr=0.081
- 7->8: TD=0.184, Fid=0.944, BellDr=0.088

**Hard sector switches** (large Bell-drift, phase jump of pi):
- 1->2: TD=0.648, Fid=0.562, BellDr=0.605, dph=+pi (+ sector to balanced)
- 2->3: TD=0.677, Fid=0.527, BellDr=0.434, dph=-pi (balanced back to + sector)
- 4->5: TD=0.579, Fid=0.657, BellDr=0.434, dph=+pi
- 5->6: TD=0.542, Fid=0.699, BellDr=0.519, dph=-pi

Pattern: the hard switches always involve windows 2 and 5, where the two
X tensor X parity sectors are nearly balanced and S-coherence drops to ~0.

### Layer 4: Coherent vs noisy split

Phase difference between noisy and unitary trajectories at every peak: **0.0000**.

The phase skeleton is perfectly preserved by noise. Purity loss grows with time
(0.037 at t=0.24 up to 0.245 at t=3.06), but the phase structure is entirely
Hamiltonian. Noise damps amplitude, it does not rotate phase.

### Dimensionality: PCA on the feature chart

| PC | Singular Value | Variance % | Cumulative % |
|---|---|---|---|
| 1 | 7.893 | 69.2 | 69.2 |
| 2 | 4.452 | 22.0 | 91.2 |
| 3 | 2.466 | 6.8 | 98.0 |
| 4 | 1.270 | 1.8 | 99.8 |
| 5-9 | <0.4 | <0.2 | 100.0 |

**3 dimensions explain 98% of the variance.** Not 15 (generic 2-qubit), not 7
(X tensor X reduced), but 3.

PC1 (69%): Phi+ vs {Phi-, Psi+}, plus S-coherence and concurrence.
This is the **sector balance** axis - which parity sector dominates.

PC2 (22%): Psi (coherence) vs von Neumann entropy, plus purity.
This is the **mixedness** axis - how pure vs mixed the state is.

PC3 (7%): Likely the **temporal decay** axis (to be confirmed).

### What this means

The CΨ window sequence lives on a 3-dimensional manifold:
1. Which parity sector dominates (+ or balanced)
2. How mixed the state is (pure early, mixed late)
3. How far the decay has progressed

The "grammar" (transition rules) has two modes: smooth drift within a sector,
and hard switches between sectors that coincide with S-coherence dropping to zero.

The phase skeleton is entirely Hamiltonian. Noise only affects amplitude/purity.

### What remains for Phase B

- Discretize windows into coarse symbols using PC1 (sector) and PC2 (mixedness)
- Compute block entropies and entropy rate on the symbolized sequence
- Estimate effective memory length: does window N predict window N+1?
- Test: is the sector-switch pattern periodic or does it drift?

### Window XOR: What is NOT shared between windows?

Overlaying the two sharpest windows (0 and 1) and removing what they share:

**88% of Window 0 is also in Window 1.** Only 12-17% is unique to either.

The difference concentrates in specific matrix elements:

| What | Phase change W0 to W1 | Interpretation |
|---|---|---|
| Diagonal (populations) | **0.000** | Identical. The "who is in what state" is stable. |
| rho_03, rho_30 (Phi+ core) | **0.000** | Identical. The main correlation is the skeleton. |
| rho_02, rho_20, rho_13, rho_31 | **+0.787 pi** | Almost 180 deg rotation |
| rho_01, rho_10, rho_23, rho_32 | **+0.633 pi** | More than half rotation |

**The skeleton stays. The cross-connections rotate.**

The Phi+ correlation (|00> <-> |11>) is the stable backbone shared by all windows.
What changes from window to window is the phase of the cross-couplings - the elements
that connect |00> to |10>, |01> to |11>, etc. And they rotate by nearly the same
amount (~0.7 pi), suggesting a single rotational degree of freedom.

In Pauli space, the difference is 87.3% in just two directions (YZ: 58.5%, ZY: 28.8%).
This is a rotation in one plane, not a generic change.

**Glide-mode differences alternate in direction:**
- 0->1: direction D
- 3->4: direction -D (cos = -0.886, almost exactly opposite)
- 6->7: direction +D again (cos = +0.831)

This is a pendulum in Pauli space. Each glide pushes the state in the opposite
direction of the previous glide. The sector switches (hard transitions) are the
turning points.

**Summary:** The windows share a stable skeleton (Phi+ correlation + populations).
What changes is a single rotational degree of freedom in the cross-coupling phases.
The system is a damped pendulum oscillating in one plane of Pauli space, with
sector switches at the turning points.

Script: [`simulations/window_xor.py`](../../simulations/window_xor.py)

### Shift Analysis: SWAP, YZ/ZY Symmetry, Time-Shift

Three complementary tests on the window structure. Script: [`simulations/shift_analysis.py`](../../simulations/shift_analysis.py)

**SWAP Test: A and B are NOT symmetric.**

Every window shows moderate to strong A/B asymmetry (TD 0.07-0.44). But the
asymmetry DAMPS over time: Window 2 has TD=0.44 (strong), Window 6 has TD=0.07
(nearly symmetric). The system becomes more A/B-symmetric despite asymmetric
coupling (J_SA=1.0 vs J_SB=2.0).

The SWAP difference has exactly four non-zero Pauli components: IX=-0.057,
XI=+0.057, YZ=+0.012, ZY=-0.012. Perfectly antisymmetric: what A has, B lacks,
and vice versa.

**YZ/ZY Symmetry: Glide mode is a SYMMETRIC rotor.**

Decomposing each window's YZ and ZY components into symmetric (c+) and
antisymmetric (c-) combinations:

| Pair | Mode | c+/c- ratio | Type |
|---|---|---|---|
| 0->1 | Glide | 5.7 | Symmetric |
| 1->2 | Switch | 1.7 | Mixed |
| 2->3 | Switch | 0.8 | Mixed |
| 3->4 | Glide | 5.5 | Symmetric |
| 4->5 | Switch | 0.6 | Mixed |

In glide mode, c+ dominates c- by factor 5-6. Both qubits rotate equally -
the rotation respects A/B symmetry despite asymmetric coupling. In switch mode,
the symmetry breaks (c+/c- near 1).

**Time-Shift: a returning pattern in cosine similarity.**

Comparing windows at various lags k:

| Lag | Example pairs | Avg cosine similarity |
|---|---|---|
| k=1 | adjacent | +0.42 |
| k=2 | skip-1 (1 vs 3, 4 vs 6) | +0.43 (cos up to +0.913) |
| k=4 | skip-3 (0 vs 4, 3 vs 7) | +0.44 (cos up to +0.896) |

Windows within the same mode (both glide, or both switch) have very high
similarity even across multiple steps. The first seven transitions repeat with
period 3 (glide, switch, switch); the eighth is a glide where the pattern would
have a switch. Amplitude decays but structure returns.

### Operation Search: Which transform maps one window to the next?

Tested all 16 two-qubit Pauli operations (IxI through ZxZ) plus continuous
rotations on each adjacent window pair. Script: [`simulations/window_operations.py`](../../simulations/window_operations.py)

**Key finding: no single-qubit rotation helps. Only correlated operations work.**

Rz_A alone: 0% improvement at any angle, for any pair.
Rz_B alone: 0% improvement.
Ry_A, Ry_B alone: 0% improvement.
Rz_AB (both qubits together, 180 deg): 32% improvement.

The rotation lives in the correlation space, not in either qubit individually.

**Two different grammar rules for two transition modes:**

| Pair | Mode | Best operation | Improvement | What it means |
|---|---|---|---|---|
| 0->1 | Glide | YxY / ZxZ | 32% | Correlated rotation (both qubits together) |
| 1->2 | Switch | IxZ / XxY | 20% | Single-qubit-B operation (breaks sector balance) |
| 2->3 | Switch | XxY / IxZ | 47% | Single-qubit-B operation |
| 3->4 | Glide | IxI (nothing) | 0% | Windows already maximally similar |
| 4->5 | Switch | IxZ / XxY | 31% | Single-qubit-B operation |
| 5->6 | Switch | XxY / IxZ | 4% | Single-qubit-B operation |
| 6->7 | Glide | ZxZ / YxY | 36% | Correlated rotation |
| 7->8 | Glide | IxI (nothing) | 0% | Windows already maximally similar |

**No universal operation exists.** The best single operation across all pairs is
IxI (identity) - doing nothing is better than any fixed transform applied to every
pair. The grammar is pair-specific.

**Interpretation:**

Glide mode = correlated rotation (ZxZ/YxY). Both qubits must rotate together.
This is an entanglement-preserving operation - it acts on the correlation structure,
not on individual qubits. This confirms the pendulum lives in the correlation space.

Switch mode = single-qubit operation on B (IxZ/XxY). Only B is affected. This
asymmetry makes sense: B is the more strongly coupled observer (J_SB=2.0 > J_SA=1.0).
The sector switch is driven by the strongly coupled side.

Quiet glide (3->4, 7->8) = no operation needed. These are the passages where the
damping has slowed the pendulum almost to a stop. The windows are nearly identical
because the system is approaching its steady state in that sector.

**The grammar in one sentence:** Between windows, the system either rotates both
qubits together (correlated glide in the entanglement space) or flips the strongly
coupled qubit alone (sector switch). There is no universal operation - the rule
depends on which mode the system is in.



## External review: structural metrics (March 2026)

An external reviewer ran the structural metrics on the star topology data.
These are computational results, not interpretations.

### 1. Exact hidden symmetry: X tensor X

The AB reduced state commutes with X⊗X to numerical precision (max commutator
norm 3.94e-16) across the entire noisy trajectory. In the Bell basis, this makes
rho_AB exactly block-diagonal into two uncoupled parity sectors:

- **+ sector**: {Phi+, Psi+}
- **- sector**: {Phi-, Psi-}

The windows do NOT roam through generic two-qubit state space (15 real parameters).
They live in a symmetry-reduced 7-real-parameter family.

Consequences:
- The "alphabet" is not four free Bell letters but two parity sectors plus
  internal mixing within each sector
- Population symmetries (rho_00 = rho_11, rho_01 = rho_10) are exact, not approximate
- Bell-sector cross-couplings vanish
- rho_00,11 and rho_01,10 stay real

### 2. Sequence structure

Dominant Bell state per window:
Phi+ -> Phi+ -> Phi- -> Phi+ -> Phi+ -> Phi- -> Phi+ -> Phi+ -> Phi+

Bell entropy ranges from 1.069 to 1.987 bits. The messy windows (2 and 5) have
nearly balanced parity sectors. Early and late windows lean toward the + sector.

Pattern: mostly + sector, occasional near-balanced transfer, then return.
Not "four states taking turns" but "two sectors with occasional balance shifts."

### 3. S-coherence gating confirmed quantitatively

Over the full time series:
- Pearson correlation CΨ_AB vs S l1-coherence: **0.686**
- Coarse binned mutual information: **0.668 bits**
- Strongest correlation at lag -0.015 time units (essentially synchronous)

The "S coherence gates readability" intuition survives contact with arithmetic.

### 4. Noise damps but does not rewrite the phase skeleton

Comparing gamma=0.05 to gamma=0 at matched peak times:
- Trace distance grows from 0.021 to 0.186
- AB purity loss grows from 0.030 to 0.264
- But the phase of rho_AB[0,3] stays aligned with the unitary reference

Clean split:
- **Coherent part**: keeps timing and phase skeleton (Hamiltonian-driven)
- **Dissipative part**: reduces purity and flattens Bell weights (noise-driven)

### 5. Suggested next step (from review)

Fit a 2-sector hidden-state model in the Bell basis. Test whether it predicts
the next window better than raw Bell-fidelity tracking. This would quantify the
effective memory length and compressibility of the sequence.

## Sources

### Process tensor / multi-time dynamics
- Pollock et al., *Non-Markovian quantum processes* (2018), arXiv:1512.00589
- Milz, Modi, *Quantum stochastic processes and quantum non-Markovian phenomena* (2021), arXiv:2106.11722
- Milz et al., *Operational definition of quantum Markov processes* (2018), arXiv:1801.09811
- Binder et al., *Memory complexity of quantum processes* (2022), arXiv:2203.01492
- Schack, Caves, *Information and entropy in the Baker's map* (2006), arXiv:quant-ph/0611202

### Liouvillian symmetry and mode structure (from external review, March 2026)
- Buča, Prosen, *A note on symmetry reductions of the Lindblad equation: transport in constrained open spin chains* (2012), arXiv:1203.0943
- Kawabata et al., *Symmetry of Open Quantum Systems* (2023), arXiv:2212.00605
- van Caspel, Gritsev, *Symmetry-protected coherent relaxation* (2018), arXiv:1802.05293
- Tezak et al., *Low dimensional manifolds for open quantum systems* (2017), arXiv:1704.05369
- Haga, *Oscillating-mode gap* (2024), arXiv:2405.07132
- Trushechkin, *Unified GKLS master equation* (2021), arXiv:2103.12042

### Pointer states and decoherence-free subspaces (from evening review)
- Zurek, *Decoherence, einselection, and the quantum origins of the classical* (2003), arXiv:quant-ph/0105127
- Lidar, *Review of Decoherence Free Subspaces, Noiseless Subsystems, and Dynamical Decoupling* (2012), arXiv:1208.5791

## External review: connections to known theory (GPT, March 2026)

An external review identified parallels between our findings and established
open-quantum-systems theory. These are noted connections, not replacements
for our terminology. We keep our descriptions. The established names are
documented here so that readers familiar with those fields can find the
overlap.

### Where our observations connect to known work

| What we call it | What established theory calls similar structures |
|---|---|
| Stable skeleton + rotating phase | Liouvillian eigenmode decomposition (damped modes) |
| X tensor X symmetry | Weak symmetry of the Lindblad generator (Buča, Prosen 2012) |
| 3 effective dimensions (PCA) | Low-dimensional effective manifolds (Tezak et al. 2017) |
| Pendulum in YZ/ZY plane | Dominant complex eigenvalue pair of the Liouvillian |
| Populations stable, phases rotate | Population-coherence separation in master equations |

These are parallels, not identities. Our observations came from a specific
setup (star topology, Heisenberg, dephasing). The established theory is
more general. Whether our specific findings are instances of the general
theory or something adjacent requires the spectral verification below.

### Evening update review (March 9, second round)

Five specific questions answered:

**1. Correlation-only operations.** The reviewer clarified: this is not "local
operations are impossible" - rather, the inter-window difference vector has
almost no weight in local Pauli directions (IX, IY, IZ, XI, YI, ZI) and sits
primarily in the correlated block (XX, XY, ..., ZZ). This is stronger than
just having a global symmetry. Concrete test: project each window difference
onto local vs correlated Pauli basis and compare fractions for glide vs switch.

**2. Damping A/B asymmetry.** Equal gamma does NOT automatically force A/B
symmetry when the Hamiltonian breaks SWAP symmetry (J_SA != J_SB). The
observed convergence is better read as **decay of antisymmetric modes** - a
dynamic effect of the specific mode spectrum, not a general theorem.
Test: track antisymmetric observables (ZI - IZ), (XI - IX) and fit their decay.

**3. Symmetric rotor (c+ dominates in glide).** Consistent with the glide mode
projecting onto a **symmetric, underdamped eigenoperator** of the Liouvillian.
Switch mode is where additional odd-sector components become visible.
Repo shorthand: glide = dominant even-sector rotor, switch = mixing event.

**4. Period-3 recurrence.** A candidate frequency formula was derived here from
the star-topology Hamiltonian eigenstructure:

  f_dom = (J_SA + J_SB + sqrt(J_SA^2 - J_SA*J_SB + J_SB^2)) / pi

For J_SA=1.0, J_SB=2.0: f_dom = (3 + sqrt(3)) / pi = 1.506

**It is exact, and it is one of ours.** The expression is the largest Bohr
frequency of the two-spoke star divided by 2*pi:

  dE_max = 2 * (J_SA + J_SB + sqrt(J_SA^2 - J_SA*J_SB + J_SB^2))

in the Pauli convention H = J*(XX+YY+ZZ) per bond. It is an identity rather than
a fit: that H has spectrum J_SA + J_SB fourfold and
-(J_SA + J_SB) +- 2*sqrt(J_SA^2 - J_SA*J_SB + J_SB^2) twice each, so the extremes
differ by the line above for every non-negative pair. Not a float check: on ten
random coupling pairs nine give a residual near 1.8e-15, so `== 0` there would be
reporting the couplings and not the algebra. Under Z-dephasing the dissipative
Liouvillian's max |Im lambda| matches at 1e-14, at every gamma from 0 to 50.

That is [F148](../../docs/ANALYTICAL_FORMULAS.md), the imaginary reach IS the
Hamiltonian spread, which the repo proved in July; this expression is its
closed form for the star with two unequal spokes, a case
[F147](../../docs/ANALYTICAL_FORMULAS.md) does not cover because F147 assumes one
J. Set J_SA = J_SB and it collapses to 6*J_pauli; since S_i.S_j =
(XX+YY+ZZ)/4 we have J_spin = 4*J_pauli, so 6*J_pauli = J_spin * 3/2, which is
F147's J*N/2 at N = 3. The two J's are different symbols and that factor 4 is
the whole content of the check. Let one spoke go to zero and it collapses to
4*J_pauli, the gap of a single Heisenberg bond (+J on the triplet, -3J on the
singlet).

**The comparison against f = J_total/2 (March 10), and why it decided nothing.**

| J_SA | J_SB | f_measured | closed form | J_total/2 |
|---|---|---|---|---|
| 0.5 | 1.0 | 0.7496 | 0.7531 | 0.7500 |
| 1.0 | 1.0 | 0.9495 | 0.9549 | 1.0000 |
| 1.0 | 2.0 | 1.4993 | 1.5063 | 1.5000 |
| 1.0 | 3.0 | 2.0990 | 2.1154 | 2.0000 |
| 2.0 | 4.0 | 2.9985 | 3.0125 | 3.0000 |

The three rows where J_total/2 looks better are the SAME system scaled: 0.5:1,
1:2 and 2:4 are all ratio 2, and the model has no absolute scale, so they carry
one measurement between them, not three. The tally is one case against two, and
the two are the ones where the formulas differ by more than the reading's own
accuracy. At ratio 2 they differ by 0.5% while the FFT resolves 0.025 in f, so
that row could not have decided anything either way.

f/J_total is not a constant at all: it is 3/(2*pi) = 0.4775 at equal coupling,
0.5021 at ratio 2, and rises to 2/pi = 0.6366 as one spoke dominates. J_total/2
sits inside that range and matches the two ratios that were tried.

The sibling document [Star Topology Observers](STAR_TOPOLOGY_OBSERVERS.md) 4.12
measured the same frequency on the same system and read f ≈ J_total/2 off it as
a scaling law. Its own table already carried the refutation, the two
symmetric-coupling rows reading 0.474 where the asymmetric ones read 0.499, and
it now carries the closed form and links here.

The period-3 window recurrence is consistent with this frequency: at f=1.5,
one full cycle takes T=0.667 time units. The glide-switch-switch pattern spans
roughly 3 windows across ~2T, matching the observed period.

Script: [`simulations/frequency_test.py`](../../simulations/frequency_test.py)

**5. Perspective as selection.** Three formal families near this idea:
- Einselection / pointer states (Zurek 2003): environment selects preferred bases
- Decoherence-free subspaces (Lidar 2012): noise algebra determines robust sectors
- Parameterized Lindbladians: different noise parameters = different slices of the
  same reduced dynamics

The reviewer suggests studying {rho_AB(t; gamma_A)} as a surface in state space:
does the window family stay topologically similar? Are there regime transitions?

### Note on terminology

We continue to use our own descriptions (skeleton, rotation, pendulum,
glide/switch modes) in the repo. These emerged from our observations and
carry our specific meaning. The established names are referenced for
cross-disciplinary readers but do not replace our framing.

## Liouvillian Diagonalization Results (GPT computation, March 2026)

The external reviewer diagonalized the full 3-qubit Liouvillian superoperator
(64x64 matrix) and projected the c+, c-, and aX observables onto the eigenmodes.

This was the test that was defined as "the point where the story upgrades from
good structural guess to actual spectral claim."

### Result: Two distinct frequency sectors confirmed

**Fast symmetric rotor (c+ coordinate):**
- Dominant frequency: f = 1.506 cycles/time
- Multiple nearby decay branches (decay rates ~0.10 to ~0.17)
- This is the mode that drives the glide transitions

**Slow antisymmetric/mixing sector (c- and aX coordinates):**
- Frequency: f = 0.404 cycles/time
- Decay rate: 0.100 on its strongest branch, 0.167 on the next (exact projection onto the eigenvalue groups); the 0.133 beside them belongs to a third frequency, 1.103
- This is the mode involved in sector switches

**Effective AB model verification:**
- A reduced model on the active coordinates (IX, XI, XX, YY, YZ, ZY, ZZ)
  independently recovers the fast rotor at f_eff = 1.497
- The dominant eigenmode is clearly c+ dominated

### What this confirms

| Our observation | Spectral confirmation |
|---|---|
| Pendulum in YZ/ZY plane | Dominant complex eigenvalue pair at f=1.506 in c+ |
| Glide mode is symmetric rotor | c+ sector carries the fast oscillation |
| Switch mode breaks symmetry | c-/aX sector has separate, slower frequency |
| Period-3 recurrence | Consistent with f=1.506 sampling at window intervals |
| closed form = 1.5063 | Matches f=1.506 from the Liouvillian. The old rule of thumb J_total/2 gives 1.500 here; it is not a limiting case of the closed form but crosses it, exactly at J_SB/J_SA = 1.932 |

### Important caveat

The exact diagonalization shows multiple nearby oscillatory branches, not a
single clean mode. The robust statement is:
- A dominant fast symmetric frequency block around 1.506
- A separate slow antisymmetric/mixing block around 0.404

The pendulum picture is now a **verified spectral feature**, not just a visual
pattern. But it is carried by a cluster of modes, not one perfect eigenvalue pair.

Script: [`simulations/liouvillian_diagonalization.py`](../../simulations/liouvillian_diagonalization.py) (GPT original, paths adjusted)

### External assessment of the spectral results (GPT, March 2026)

"Not sensational in the popular sense, but scientifically damn useful."

The reviewer's honest assessment:
- The 1.506/0.404 sector separation is real structure, not cherry-picking
- Multiple independent approaches converge on the same value (Hamilton gap,
  exact Liouvillian, reduced AB model, observed window timing)
- The slow 0.404 mode is almost more interesting than the fast one, because
  it confirms the switches are a separate spectral feature, not just noise
- BUT: everything sits on one model, one initial state, one dephasing setup

The decisive next test: **parameter sweeps**. If the two-sector structure
survives under different J_SB, different gamma, different initial states,
and small symmetry breaks, then it has substance beyond this specific case.

Current honest status:
- Strong enough to keep working on. Not strong enough to claim generality.
- The numbers are real. The question is how far they extend.

## Parameter Sweep Results (March 10, 2026)

The decisive robustness test. Does the two-sector structure survive under
parameter changes? Script: [`simulations/parameter_sweep.py`](../../simulations/parameter_sweep.py)

### SWEEP 1: Varying J_SB (J_SA=1.0 fixed, gamma=0.05, Bell+ initial)

| J_SB | f(c+) | f(c-) | Ratio | f_pred (J_total/2) | Error | XX sym |
|---|---|---|---|---|---|---|
| 0.5 | 0.200 | 0.200 | 1.00 | 0.750 | 73% | EXACT |
| 1.0 | 0.949 | 0.300 | 3.17 | 1.000 | 5.1% | EXACT |
| 1.5 | 1.199 | 0.350 | 3.43 | 1.250 | 4.1% | EXACT |
| 2.0 | 1.499 | 0.400 | 3.75 | 1.500 | 0.1% | EXACT |
| 2.5 | 1.798 | 0.400 | 4.50 | 1.750 | 2.8% | EXACT |
| 3.0 | 2.098 | 0.450 | 4.67 | 2.000 | 4.9% | EXACT |
| 4.0 | 2.747 | 0.450 | 6.11 | 2.500 | 9.9% | EXACT |
| 5.0 | 3.347 | 0.450 | 7.44 | 3.000 | 11.6% | EXACT |

The `f_pred` column is the retired rule of thumb J_total/2, kept because the
sweep was run against it; its "Error" is that rule's error and not a measurement
uncertainty. The closed form above replaces it, and the row where the rule is
worst, J_SB = 0.5 at 73%, is the row where the two sectors merge and f(c+) is no
longer the dominant Bohr frequency at all.

**f(c+) scales with J_SB. f(c-) stays nearly constant (~0.4).**
The sectors become MORE separated with increasing coupling asymmetry.
At J_SB=0.5 (nearly symmetric) the sectors merge. At J_SB=5.0 the ratio
reaches 7.4. XX symmetry is EXACT everywhere.

### SWEEP 2: Varying gamma (J_SA=1.0, J_SB=2.0, Bell+ initial)

| gamma | f(c+) | f(c-) | Ratio | amp(c+) | amp(c-) |
|---|---|---|---|---|---|
| 0.001 | 1.499 | 0.400 | 3.75 | 301.5 | 180.6 |
| 0.010 | 1.499 | 0.400 | 3.75 | 240.8 | 159.6 |
| 0.050 | 1.499 | 0.400 | 3.75 | 113.1 | 92.6 |
| 0.100 | 1.499 | 0.400 | 3.75 | 62.7 | 54.1 |
| 0.200 | 1.499 | 0.400 | 3.75 | 32.0 | 27.6 |
| 0.500 | 1.499 | 0.400 | 3.75 | 12.6 | 10.7 |
| 1.000 | 1.449 | 0.300 | 4.83 | 6.1 | 4.9 |

**These two frequencies do not change with gamma over this range.** The
ratio stays 3.75 from gamma=0.001 to gamma=0.500, and gamma=1.0 produces a
small shift. So the shift is present rather than absent, and what this sweep
establishes is that it stays under the reading's resolution until gamma
approaches J. The two-sector structure itself is Hamiltonian.

### SWEEP 3: Different initial states

| State | f(c+) | f(c-) | amp(c+) | amp(c-) | XX sym |
|---|---|---|---|---|---|
| Bell+ | 1.499 | 0.400 | 113.1 | 92.6 | EXACT |
| W-state | 0.000 | 0.000 | 0.0 | 0.0 | 4.7e-01 |
| \|+++> | 1.598 | 0.450 | 0.0 | 0.0 | EXACT |

Bell+ excites both sectors. W-state excites neither and BREAKS XX symmetry.
|+++> preserves XX symmetry but has zero amplitude in both sectors.
The initial state determines WHETHER the sectors are excited, not WHETHER
they exist.

### SWEEP 4: Asymmetric gamma (gamma_A != gamma_B)

| gamma_A | gamma_B | gamma_S | f(c+) | f(c-) | XX sym |
|---|---|---|---|---|---|
| 0.05 | 0.05 | 0.05 | 1.499 | 0.400 | EXACT |
| 0.01 | 0.10 | 0.05 | 1.499 | 0.400 | EXACT |
| 0.10 | 0.01 | 0.05 | 1.499 | 0.400 | EXACT |
| 0.05 | 0.05 | 0.20 | 1.499 | 0.400 | EXACT |
| 0.05 | 0.05 | 0.00 | 1.499 | 0.400 | EXACT |

**Unchanged at this resolution.** Asymmetric gamma, zero gamma_S, high
gamma_S: the table's three decimals show no movement, and the XX symmetry
is untouched.

The reading is a 0.05-wide FFT bin (t_max = 20.0), so its three printed
decimals are decimals of the bin grid, and it cannot settle the frequency
question either way. The immunity does not hold in general.

What decides it is exact and simple. In the coherence basis |i><j| the
Z-dephasing dissipator is diagonal, with entry -2 * sum over the sites
where i and j differ of gamma_l: for uniform gamma that is
-2 * gamma * Hamming(i, j), the same Hamming distance the Absorption
Theorem calls the XY weight. A frequency is therefore unmoved exactly when
the dissipator is a multiple of the identity on an invariant subspace,
which needs the Hamming distance to be CONSTANT there.

Measured at N=5, J=1, uniform gamma = 0.137331 (deliberately non-dyadic),
per joint-popcount block:

| block | Hamming values | max shift of Im |
|---|---|---|
| (0,1), (0,2), (0,3), (0,4), (1,5), (2,5), (3,5), (4,5) | one value | < 2e-14 |
| (1,1), (1,4), (4,4) | {0, 2} | 1.9e-2 |
| (1,2), (1,3), (2,4), (3,4) | {1, 3} | 6.7e-2 |
| (2,2), (2,3), (3,3) | {0, 2, 4} | 7.6e-2 |

So being number-conserving is not the criterion: (1,1) and (2,2) conserve
particle number and move. The immune blocks are the ones with a single
Hamming value, which for a joint-popcount block (p, q) means p or q is 0
or N. That is 4 * 2^N - 4 of the 4^N dimensions, 12.1% at N=5, and the
share shrinks with N.

On the full Liouvillian nothing is immune: at Sigma_gamma = 0.25 and N=5,
uniform dephasing shifts frequencies against gamma = 0 by up to 5.1e-2,
and a profile at the same total shifts them a further 2.8e-2. Away from
the immune blocks the shift is second order in gamma, halving Sigma_gamma
dividing it by four.

### Summary of parameter sweep

The two-sector structure is **robust**:
- f(c+) scales with J_total, f(c-) stays near 0.4 (Hamiltonian property)
- Gamma damps, and it also shifts frequencies wherever it is not a
  multiple of the identity on the block being read (see above)
- Asymmetric gamma leaves the XX symmetry alone, that symmetry being
  Hamiltonian rather than noise-dependent, but it does move frequencies
- Initial state selects which sectors are excited, not which sectors exist
- The sectors become more separated with increasing coupling asymmetry

What DOES change the structure:
- J_SB = J_SA (symmetric coupling): sectors merge (ratio -> 1)
- W-state initial: XX symmetry breaks, sectors not excited
- These are expected: symmetric coupling removes the asymmetry that creates
  the fast/slow separation, and W-state has different symmetry properties

**The structure passes the robustness test.** It is not a property of one
parameter set. It is a property of the Heisenberg star topology with
asymmetric coupling and sigma_z dephasing.

### Correction from external review: f(c-) is not constant

GPT pointed out (correctly) that f(c-) is not truly constant but slowly
drifting: 0.200 -> 0.300 -> 0.350 -> 0.400 -> 0.400 -> 0.450 -> 0.450 -> 0.450.
This is "weakly dispersive" not constant. The drift matches a candidate formula:

  f_+/- = (1 + J_SB +/- sqrt(1 - J_SB + J_SB^2)) / pi

For J_SA=1, this gives two branches:
- f_+ (fast): scales up with J_SB (our c+ rotor)
- f_- (slow): drifts slowly, approaches ~1.5/pi = 0.477 for large J_SB

This is a project-internal derivation, not verified against all sweep points yet.
The branch structure (two coupled frequency arms from the same Hamiltonian
eigenvalue splitting) is more precise than "one constant, one scaling."

### External assessment after parameter sweep

"This is no longer a coincidence. This is a clean spectral picture."

The reviewer's key points:
- Sweep 1 is the strongest: the numbers look like two coupled frequency branches
- Sweep 2 confirms: noise makes the bell quieter but does not retune it
- Sweep 3 separates existence from visibility: modes are a generator property,
  amplitudes are an initial-state property
- Sweep 4 confirms: the structure sits on the Liouvillian symmetry level

Suggested further stress tests:
- Symmetry-breaking Hamiltonian terms (local fields h_A Z_A, h_B Z_B)
- Anisotropic coupling (XXZ instead of isotropic)
- Direct A-B coupling
- Different jump operators (not just sigma_z dephasing)

If the two-branch structure breaks exactly where symmetry theory predicts,
the story becomes fully defensible.

## Stress Tests: Where Does the Structure Break? (March 10, 2026)

Four deliberate symmetry-breaking tests. Script: [`simulations/stress_tests.py`](../../simulations/stress_tests.py)

### TEST 1: Local Z-fields on A and/or B

Adding h_A * Z_A and/or h_B * Z_B to the Hamiltonian.

| h_A | h_B | f(c+) | f(c-) | ratio | XX sym | note |
|---|---|---|---|---|---|---|
| 0.00 | 0.00 | 1.499 | 0.400 | 3.75 | EXACT | baseline |
| 0.01 | 0.00 | 1.499 | 0.400 | 3.75 | 2.2e-02 | XX broken, freqs survive |
| 0.05 | 0.00 | 1.499 | 0.400 | 3.75 | 8.8e-02 | XX broken, freqs survive |
| 0.10 | 0.00 | 1.499 | 0.450 | 3.33 | 9.9e-02 | XX broken, freqs survive |
| 0.50 | 0.00 | 1.499 | 0.300 | 5.00 | 1.7e-02 | XX broken, freqs survive |
| 1.00 | 0.00 | 1.499 | 0.250 | 6.00 | 1.0e-01 | XX broken, freqs survive |
| 0.10 | 0.10 | 1.499 | 0.450 | 3.33 | 8.9e-02 | both fields |
| 0.50 | 0.50 | 1.449 | 0.250 | 5.80 | 7.0e-02 | strong fields |
| 0.10 | -0.10 | 1.499 | 0.400 | 3.75 | 7.6e-02 | opposing fields |
| 1.00 | -1.00 | 0.100 | 0.400 | 0.25 | 9.1e-02 | EXTREME: c+ collapses |

**Result: XX symmetry breaks immediately (even at h=0.01) but f(c+) = 1.499
survives up to h=0.50.** The fast rotor frequency is more robust than the
symmetry that supposedly protects it. Only extreme opposing fields (h=1.0)
destroy the fast rotor. The slow sector f(c-) drifts but survives.

### TEST 2: Anisotropic coupling (Jz != Jx = Jy)

| Jz/Jxy | f(c+) | f(c-) | ratio | XX sym |
|---|---|---|---|---|
| 0.00 | 1.399 | 0.699 | 2.00 | EXACT |
| 0.25 | 0.899 | 0.100 | 9.00 | EXACT |
| 0.50 | 0.350 | 0.200 | 1.75 | EXACT |
| 0.75 | 0.150 | 0.300 | 0.50 | EXACT |
| 1.00 | 1.499 | 0.400 | 3.75 | EXACT |
| 1.50 | 0.300 | 0.649 | 0.46 | EXACT |
| 2.00 | 2.348 | 0.949 | 2.47 | EXACT |
| 3.00 | 1.598 | 1.598 | 1.00 | EXACT |

**Result: XX symmetry stays EXACT at all anisotropies.** The frequencies
change dramatically but two distinct sectors persist for most values.
At Jz/Jxy = 3.0 and 0.75 the sectors merge (ratio near 1). The structure
is anisotropy-sensitive but the symmetry is not.

### TEST 3: Direct A-B coupling

| J_AB | f(c+) | f(c-) | ratio | XX sym |
|---|---|---|---|---|
| 0.0 | 1.499 | 0.400 | 3.75 | EXACT |
| 0.1 | 1.499 | 0.450 | 3.33 | EXACT |
| 0.3 | 1.499 | 0.599 | 2.50 | EXACT |
| 0.5 | 1.548 | 0.699 | 2.21 | EXACT |
| 1.0 | 1.598 | 0.949 | 1.68 | EXACT |
| 2.0 | 1.898 | 1.898 | 1.00 | EXACT |

**Result: XX symmetry stays EXACT.** The sectors smoothly converge as J_AB
increases. At J_AB = 2.0 (equal to J_SB) they merge completely. Direct
coupling makes the mediator redundant - the sectors lose their separation
because A and B no longer need S to communicate.

### TEST 4: Different jump operators

| Jump operator | f(c+) | f(c-) | ratio | XX sym |
|---|---|---|---|---|
| sigma_z | 1.499 | 0.400 | 3.75 | EXACT |
| sigma_x | 1.499 | 0.400 | 3.75 | EXACT |
| sigma_y | 1.499 | 0.400 | 3.75 | EXACT |
| mixed (x on A, z on B,S) | 1.499 | 0.400 | 3.75 | EXACT |

**Result: Robust within all tested jump operator families.** sigma_x, sigma_y,
and mixed operators all produce identical frequencies and exact XX symmetry.
The frequencies are Hamiltonian-dominated; the tested noise channels affect
primarily decay rates, not mode frequencies.

Note: this does not prove immunity against all possible noise channels.
Non-unital channels or strongly symmetry-breaking dissipators have not been
tested and could behave differently.

### What breaks the structure and what does not

| Perturbation | XX symmetry | f(c+) | f(c-) | Sectors |
|---|---|---|---|---|
| Any gamma variation | Survives | Survives | Survives | Survive |
| Any jump operator | Survives | Survives | Survives | Survive |
| Asymmetric gamma | Survives | Survives | Survives | Survive |
| Anisotropic coupling | Survives | Changes | Changes | Mostly survive |
| Direct A-B coupling | Survives | Shifts | Converges | Merge at J_AB ~ J_SB |
| Local Z-fields | BREAKS | Survives (!) | Drifts | Survive until extreme |
| Strong opposing fields | BREAKS | BREAKS | Drifts | Collapse |

**The hierarchy of robustness:**
1. XX symmetry: breaks only under local fields (Hamiltonian symmetry breaking)
2. Fast rotor f(c+): survives even when XX breaks, until extreme perturbation
3. Two-sector separation: survives everything except strong direct coupling or
   extreme Hamiltonian changes
4. Noise: no tested configuration breaks the structure; the frequencies
   shift only from second order in γ on

**Key insight: f(c+) is MORE robust than the symmetry that supposedly
protects it.** This suggests the fast rotor frequency is a deeper property
of the Hamiltonian eigenstructure than the XX symmetry alone.

### Phase Map of Mechanisms

The stress tests separate four independent roles. This is the core diagram
of the project.

```
                    | XX symmetry | Frequencies | Sector separation | Amplitudes |
--------------------|-------------|-------------|-------------------|------------|
Coupling strength   |  preserves  |   SETS      |      SETS         |   sets     |
  (J_SA, J_SB)     |             |  (scales)   |   (widens)        |            |
                    |             |             |                   |            |
Coupling anisotropy |  preserves  |  CHANGES    |     changes       |  changes   |
  (Jz != Jxy)      |             | (reshuffles)|                   |            |
                    |             |             |                   |            |
Local fields        |   BREAKS    |  survives   |     survives      |  changes   |
  (h_A, h_B)       |  (immediate)|  (robust!)  |   (until extreme) |            |
                    |             |             |                   |            |
Direct A-B coupling |  preserves  |   shifts    |     MERGES        |  changes   |
  (J_AB)           |             |  (slightly) |  (sectors fuse)   |            |
                    |             |             |                   |            |
Noise strength      |  preserves  |  preserves  |     preserves     |   DAMPS    |
  (gamma)          |             | (2nd order) |     (immune)      |  (primary) |
                    |             |             |                   |            |
Noise type          |  preserves  |  preserves  |     preserves     |  preserves |
  (sigma_x/y/z)    |  (within    |  (within    |     (within       |  (within   |
                    |   tested)   |   tested)   |      tested)      |   tested)  |
                    |             |             |                   |            |
Initial state       |  depends    |  preserves  |     preserves     |  SELECTS   |
                    | (W breaks)  | (always)    |     (always)      | (excites   |
                    |             |             |                   |  or not)   |
```

Reading the map:

**Column 1 (XX symmetry):** Broken only by local fields. Everything else
preserves it. It is a Hamiltonian symmetry, not a noise property.

**Column 2 (Frequencies):** Set by coupling strengths and anisotropy.
Noise shifts them only from second order in γ on. Survive even when XX symmetry breaks. These are the
deepest property - Hamiltonian eigenstructure.

**Column 3 (Sector separation):** Set by the mediator topology. Merges
when A and B couple directly (mediator becomes redundant). Survives
everything else including symmetry breaking.

**Column 4 (Amplitudes):** Damped by noise, selected by initial state.
The "what you can see" column. The music stays the same; noise makes it
quieter, initial state determines which instruments you hear.

**The separation of roles in one sentence:**

> Topology sets the frequencies. Symmetry cleans the sectors. Noise damps
> the signal. Initial state selects what is visible. These four roles are
> independent.

## README-ready summary

> CΨ windows are analyzed as a structured reduced-state process with persistent
> symmetries, coherent drift, and finite predictive memory. The aim is structural
> cartography: map invariants, transformations, and compressibility first;
> interpret later.

---

*A microscope does not show new physics. It shows known physics that was
previously invisible. Before we can use the microscope, we must learn to
describe what we see.*

---

## See also

- [What's Inside the Windows](WHATS_INSIDE_THE_WINDOWS.md) - The observations that led to this cartography: Bell-state structure, phase transport, bridge test
- [Fixed Point Shadow](../hardware/FIXED_POINT_SHADOW.md) - The fixed-point shadow on IBM hardware, not a boundary effect: Q52's coherence turned straight through the crossing, and its late direction is not the fixed point's but a static offset with the pattern of a measurement (SPAM) offset
- [When Psi Matters](WHEN_PSI_MATTERS.md) - AND-gate justification, noise-type sensitivity, agent benchmark
- [The CΨ Lens](../../docs/THE_CPSI_LENS.md) - Canonical definition of CΨ
- [Localizable Entanglement Benchmark](LOCALIZABLE_ENTANGLEMENT_BENCHMARK.md) - Three-layer separation (CoA/LE/CΨ)
- [Observer-Dependent Visibility](OBSERVER_DEPENDENT_VISIBILITY.md) - Different noise profiles, different windows
- [THE_INTERPRETATION.md](../../docs/THE_INTERPRETATION.md) - Narrative framing of the five regulators; this cartography provides the quantitative backbone
