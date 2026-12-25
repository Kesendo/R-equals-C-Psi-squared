# Noise Is Not the Enemy: How Dephasing Carries Information

<!-- Keywords: quantum decoherence information channel, dephasing rate signal processing,
Lindblad spectral palindrome, open quantum system noise structure, T2 noise correlation,
quantum MIMO channel, bidirectional quantum bridge, spatial decoherence profile,
palindromic Liouvillian symmetry, gamma dephasing channel capacity,
quantum noise is signal not enemy, R=CPsi2 framework -->

**Status:** Tier 2 finite N=5 simulations; local identifiability at one operating point, not global recovery
**Date:** March 22, 2026
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)
**Scripts:** [gamma_signal_analysis.py](../../simulations/gamma_signal_analysis.py),
[bridge_optimization.py](../../simulations/bridge_optimization.py),
[channel_capacity.py](../../simulations/channel_capacity.py)

---

## What this document is about

This is the experiment that changed what this project is about. Before
this result, we had a mathematical symmetry (the palindrome). After
it, we also had a communication channel, one that is read from ordinary
measurements while the palindrome keeps an exact account underneath.
The noise that the entire quantum
computing industry fights to suppress turns out to be able to carry a
structured, readable signal.

If you read one experiment document in this repository, this might be
the one.

## What this document shows

Every quantum computer, every quantum experiment, every quantum system
in nature suffers from noise. The kind this page is about is called dephasing: the quantum
system gradually forgets that it was in a superposition and starts
behaving classically. The entire quantum computing industry is organized
around fighting noise. Better materials, colder temperatures,
error-correcting codes; all designed to suppress it, dephasing included.

We show that this noise can be more than static: a pattern set in its
rates can be read from inside.

Here is the experiment, in plain terms: Alice, standing outside a quantum
system, sets the noise level at each qubit to a specific pattern (louder
here, quieter there). Bob, inside the system with access only to quantum
measurements, reads the system's behavior. Can Bob figure out which
pattern Alice chose?

For the declared four-profile alphabet and noiseless synthetic features, the
answer was yes at every sampled measurement time. This is a finite
classification result, not recovery of an arbitrary profile.

The SVD calculation reports 15.45 bits for a linearized Gaussian-channel model
at one N=5 operating point, read from 25 features at six times, for rate changes of 0.02 per
site and an assumed 1% noise on each reading. That number
is a local model diagnostic, not a demonstrated global capacity or 44,700
validated symbols. The directly tested alphabet contains four symbols.

The response Jacobian has full rank at the tested N=5 point: infinitesimal
per-site rate changes have independent first-order signatures there. This does
not imply global injectivity. The full rank is a generic property of
independent local rate perturbations and not a consequence of the
[palindromic spectral symmetry](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md) (probe:
[gamma_channel_rank_probe.py](../../simulations/gamma/gamma_channel_rank_probe.py)).

---

## Background: What γ Is and How It Is Read

### The dephasing rate in one paragraph

A quantum bit (qubit) can exist as a combination of two states at once:
simultaneously 0 and 1. This is called superposition, and it is what
makes quantum computers potentially powerful. The dephasing rate, written
as γ (gamma), measures how fast this superposition is destroyed by the
environment:

    ρ₀₁(t) = ρ₀₁(0) · exp(−2γt)

The qubit does not forget *whether* it is 0 or 1. It forgets that it was
*both at once*. In this model the coherence is down to 1/e after the time 1/(2γ). On a
chip it fades through relaxation and slow drifts of the phase as well, and a measured
T2* holds those too; which γ belongs to which measured time stands in the
[Glossary](../../docs/GLOSSARY.md#the-t₂--γ-conversion). In the
mathematical framework for open quantum systems (the Lindblad master
equation), γ appears in the dissipator:

    dρ/dt = −i[H, ρ] + γ(σ_z ρ σ_z − ρ)

The first term is the reversible physics (the Hamiltonian, the
interactions between qubits). The second term is the irreversible
dephasing; the factor 2 in the coherence decay above comes from this
dissipator acting on ρ₀₁ from both sides. Standard quantum computing
treats the second term as the enemy.

### Who reads γ already, and what this page adds

The quantum computing industry is organized around minimizing γ.
Error correction codes, dynamical decoupling sequences, decoherence-free
subspaces, better materials, colder cryostats: tools that
fight dephasing. γ is read as well: noise spectroscopy reconstructs the
spectrum of the noise at a qubit, with mature machinery
([Noise Asymmetry as a Symmetry Scalar](../../docs/outbound/NOISE_ASYMMETRY_SYMMETRY_SCALAR.md),
Section 1). What this page reads is a pattern of rates over the sites, through
the chain the sites form. The palindromic symmetry of the spectrum, in the
literature since 2012
([Prosen's PT symmetry of Lindbladians](../../docs/LITERATURE_REVIEW.md#pt-symmetric-liouvillians-prosen-2012)),
is not needed for it.

### The palindromic spectral structure

For a system of N qubits with Heisenberg coupling and local Z-dephasing,
the Liouvillian superoperator L (the master equation that governs the
system's evolution) has a remarkable property: its eigenvalue spectrum is
**palindromically paired**. Every eigenvalue λ with real part −d has a
partner at −(2Σγ − d). The conjugation operator Π that generates this
pairing swaps the immune sector {I, Z}⊗N (populations, slow decay) with
the decaying sector {X, Y}⊗N (coherences, fast decay).

This has been verified for N = 2 through N = 8 in the reported Heisenberg/XXZ
suite (87,376 eigenvalues, zero exceptions) and proven for arbitrary graphs
within that palindromizer-admitting Hamiltonian/channel family
([Mirror Symmetry Proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md)).

**Why this matters for the channel:** At one N=5 operating point, every rate at
0.05, the response Jacobian is **full rank**: infinitesimal changes in the five gamma
coordinates produce linearly independent first-order directions. This is local
identifiability, not global recovery of every per-site profile. The readout
uses observables and no modes, and neither it nor the full rank needs the
palindrome (the rank survives palindrome breaking, see
[gamma_channel_rank_probe.py](../../simulations/gamma/gamma_channel_rank_probe.py)).

### CΨ: the metric

Throughout this document, CΨ = Tr(ρ²) × L₁(ρ)/(d−1), where Tr(ρ²) is
the purity of the state, L₁ is the l1-norm of coherence (sum of absolute
values of off-diagonal elements), and d is the Hilbert space dimension.
The value **CΨ = 1/4** is the discriminant boundary of the
self-referential recurrence R = C(Ψ+R)²: below it the quadratic has real
fixed points and above it the fixed points are complex. It is not a
decoherence or quantum/classical threshold. For example, GHZ_N is a pure
coherent state with CΨ = 1/(2^N−1), below 1/4 for N ≥ 3. For details:
[Uniqueness Proof](../../docs/proofs/UNIQUENESS_PROOF.md).

---

## The Question

Gamma is an input to the reduced Lindblad model. Its microscopic origin and
the placement of the system-bath boundary remain open
([Incompleteness Proof](../../docs/proofs/INCOMPLETENESS_PROOF.md)). In the
model it has one axis, acts on each qubit on its own, takes phase and keeps
no memory, and the spectrum is exactly symmetric. What is
measured is that it differs from qubit to qubit: on IBM hardware the
calibrated T2, an echo time, varies across the chip and fluctuates over time
([181 days of ibm_torino calibration data](../hardware/IBM_HARDWARE_SYNTHESIS.md)).

**Is the spatial variation of γ readable from inside the system?**

If yes in a declared control experiment, the imposed dephasing profile can be
used as an input alphabet and read from chosen observables. The simulation
does not locate the physical source "outside."

---

## Test 1: Random vs Correlated γ Profiles

**Setup:** N=5 chain, Heisenberg coupling J(XX + YY + ZZ) with J=1.0, initial state
|+⟩⁵, read at t = 5. 50 random γ profiles (each γᵢ ∈ [0.03, 0.07]) compared against 8
structured profiles (gradient and reverse gradient, V-shape, peak,
step and reverse step, alternating and reverse alternating).

**Result:** Read as ten numbers (single-qubit purities, pair CΨ values, end-to-end mutual
information), only 1 of 8 structured profiles lies further from the mean of this one draw of 50
than 95 % of the draw does, and by 3 %. It is the V-shape
[0.07, 0.06, 0.05, 0.06, 0.07], and it is also the loudest: its rates add up
to 0.31, those of the other seven to between 0.21 and 0.27.

**Interpretation:** This test shows no spatial structure. What sets the V-shape
apart may be its total alone. Two profiles with the same total are compared in
Test 3.

---

## Test 2: Time-Varying γ Detection

**Setup:** Same system, three scenarios: constant γ, sudden jump (γ₂
doubles at t=10), slow sinusoidal drift, γ₂ = 0.05 + 0.03·sin(2πt/15).

**Result:**
- **Jump:** The purity of qubit 2 falls below that of the constant run, 0.540
  against 0.545 at t = 12. The mutual information of the two ends answers too,
  but by 0.000002 per step of 0.1 at most, far below any noise considered here.
- **Drift:** At t = 4 the purity of qubit 2 lies 0.022 below that of the constant
  run, at t = 12 only 0.001.

**Interpretation:** A change of γ in time shows in the purity of the qubit it
falls on, the only purity read here.

---

## Test 3: The Alice-Bob Channel (Core Result)

This is the central experiment. It operationalizes the question as a
communication problem.

Imagine Alice is outside the quantum system and Bob is inside.
Alice can set the noise level at each of the 5 qubits to whatever she
wants. Bob cannot see what Alice does directly; he can only measure the
quantum state of the system from inside. The question: can Bob figure out
which noise pattern Alice chose, purely from his quantum measurements?

**Setup:** Alice selects one of 4 dephasing profiles for a 5-qubit chain.
Bob reads 10 numbers off the state and uses nearest-neighbor template
matching to classify which profile Alice selected.

**Alice's alphabet (4 symbols, 2 bits):**

| Symbol | γ profile [γ₀, γ₁, γ₂, γ₃, γ₄] |
|--------|----------------------------------|
| Gradient → | [0.03, 0.04, 0.05, 0.06, 0.07] |
| Gradient ← | [0.07, 0.06, 0.05, 0.04, 0.03] |
| Mountain | [0.03, 0.05, 0.07, 0.05, 0.03] |
| Valley | [0.07, 0.05, 0.03, 0.05, 0.07] |

**Bob's feature vector (10 observables):** 5 single-qubit purities
Tr(ρᵢ²), 4 nearest-neighbor CΨ values, 1 end-to-end mutual information.
Nearest-neighbor template matching (Euclidean distance in feature space).

"Observables" on this page are these readings. None of the ten is the mean of one
measured operator: each is computed from the state of a site or of a pair, and to have
that state one measures many runs under one and the same profile. The simulation takes
the states as given. So one reading, and every number of bits on this page, stands for a
whole batch of runs, not for one use of a line.

### Classification Accuracy

| Noise σ | t=1 | t=2 | t=3 | t=5 | t=8 | t=12 |
|---------|-----|-----|-----|-----|-----|------|
| 0.000 | **100%** | **100%** | **100%** | **100%** | **100%** | **100%** |
| 0.001 | 100% | 100% | 100% | 100% | 81.5% | 83% |
| 0.005 | 100% | 100% | 100% | 100% | 74.5% | 78% |
| 0.010 | 100% | 99% | 100% | 95.5% | 72.5% | 66% |
| 0.050 | 59.5% | 49% | 51% | 45.5% | 46% | 35% |

(σ = Gaussian noise added to each feature; 200 trials per configuration.)

### Key Findings

1. **At σ = 0 the four profiles are told apart** at every sampled measurement time.
   What is compared there is the template itself, so the row says that the four
   vectors differ.

2. **Of the six times read, the first three, t = 1 to 3, are the best.**

3. **Noise threshold at t = 5: σ ≈ 0.008**, a third of the smallest template
   distance. Below this, accuracy is near-perfect.
   Above, the closest symbol pair (Gradient → vs ←, distance 0.024) blurs.
   At t = 8 and 12 the two gradients lie closer still, and σ = 0.001 already
   confuses them.

4. **At t = 5 the profiles with the most different totals separate first.**
   Mountain (Σγ = 0.23) vs Valley (0.27), template distance 0.112, survives up
   to σ ≈ 0.04. The left-right gradients (both 0.25, distance 0.024) are much
   harder to distinguish.

### What Bob Actually Sees

What moves most between the profiles sits at the **two ends of the chain**: the
purities of the end qubits and the CΨ of the end pairs (t = 5):

| Feature | Gradient → | Gradient ← | Mountain | Valley |
|---------|-----------|-----------|----------|--------|
| Pur(Q0) | 0.679 | 0.689 | 0.710 | 0.662 |
| Pur(Q4) | 0.689 | 0.679 | 0.710 | 0.662 |
| CΨ(0,1) | 0.241 | 0.253 | 0.277 | 0.222 |
| CΨ(3,4) | 0.253 | 0.241 | 0.277 | 0.222 |

The gradients are asymmetric, and the direction of the asymmetry tells left from
right. Mountain and Valley are symmetric (Pur(Q0) = Pur(Q4)), and the level tells one
from the other.

---

## Channel Existence: Summary

| Property | Status |
|----------|--------|
| Microscopic origin of γ | **Open**; the reduced model takes γ as input |
| γ has per-site structure | **Measured** (IBM T2, an echo time, varies per qubit) |
| Four declared profiles are distinguishable | **Observed in the N=5 simulation** (100% at σ=0) |
| What the four symbols carry at σ = 0 | **2 bits**, the size of the alphabet |
| Practical noise threshold | σ < 0.008 for full alphabet, at t = 5 |

The declared spatial gamma alphabet can function as an information channel in
this simulation. Arbitrary spatial profiles are not shown to be perfectly or
globally recoverable.

---

## What This Does NOT Claim

- Not that anyone "outside" is intentionally sending signals
- Not that the information has "meaning" beyond its mathematical structure
- Not that this violates no-signalling (Alice must physically set the
  dephasing rates, which requires access to the hardware)

What it DOES claim: the four-symbol mathematical channel exists in the stated
simulation, and the N=5 Jacobian is locally full rank at the tested point. The
palindrome is one bookkeeping frame for the readout, not the cause of its
rank: the rank survives the explicit palindrome-breaking control.

---

## Optimization: From Hair-Thin to Walk-Across

The channel exists. But how wide is it? Think of the difference between
a crack in a wall (you can see light through it) and a doorway (you can
walk through). The initial experiment proved the crack exists. This
section widens it into a doorway.

The initial Alice-Bob test proved the channel exists, but it used only
4 symbols and 10 features. How far apart can the four symbols be brought, so that
noise confuses them less?

**Script:** [bridge_optimization.py](../../simulations/bridge_optimization.py)

### Three independent optimizations

| Optimization | d_min | σ_thresh = d_min/3 | Right at σ=0.05, of 200 trials |
|-------------|-------|---------|--------|
| Baseline (10 features, t=2) | 0.059 | 0.020 | 58% |
| Extended features (25) | 0.075 | 0.025 | 64% |
| Time series (6 × 10 = 60 features) | 0.181 | 0.060 | 93% |
| High contrast γ ∈ [0.01, 0.09] | 0.119 | 0.040 | 82% |
| **All combined (150 features)** | **0.515** | **0.172** | **100%** |

The ten features here are the five single-site purities, the CΨ of the four
neighbouring pairs and the purity of the end pair, not its mutual information. The 25 are the
five purities, the CΨ of all ten pairs, and ⟨Z⟩ and ⟨X⟩ of every site. They and the high contrast
are read at t = 2 too; the six times are t = 0.5 to 3 in steps of 0.5, and the last row has the
high contrast as well.

### Result: the closest two symbols lie 21.5× further apart

The optimized configuration classified **all 200 trials of its run right at σ = 0.10**
(10% measurement noise; the table above shows the σ = 0.05 column, the
σ = 0.10 row is in the
[raw data](../../simulations/results/bridge_optimization.txt)). The
minimum template distance
increases to 0.515. Two baselines are in play: against the original
Test-3 minimum distance 0.024 (10 features at t = 5, the "hair-thin
crack"), the factor is **21.5×**; against the optimization table's own
baseline 0.059 (10 features at t = 2), it is 8.7×.

### What works and why

**Six times instead of t = 2 alone move the closest two symbols 3.1× further apart, and
most of that is bought.** 6 time points give 60 numbers instead of 10, each with the same σ as before,
and a run is read once, so six times ask for six sets of runs. With the same number
of runs in all, each reading would be √6 times as noisy, and of the 3.1 only about 1.25
would be left, less than the contrast gives.

**γ contrast scales linearly** with template distance. Doubling the contrast
(the range of γ values Alice can use) approximately doubles the distances.

**Of the three starts compared at t = 2, |+⟩⁵, |01010⟩ and GHZ, |+⟩⁵ is the best, and GHZ is
completely blind here (d_min = 0).** Everything read here belongs to one site or
to two, and every one-site and two-site state of GHZ is diagonal and stands
still, whatever the rates. The one thing that moves is the coherence between
|00000⟩ and |11111⟩. It belongs to all five sites at once and is not read, and
it would tell the total alone: it is a single XOR mode, an exact eigenmode at
−2Σγ ([XOR Space](../spectral/XOR_SPACE.md)). The product state
`|+⟩⁵` exposes site-resolved responses in this protocol.

The ranking of the starts is an operational result of the stated
profile-discrimination protocol.

**The optimizations are multiplicative:** 1.3 × 2.0 × 3.1 ≈ 8× for the
individual factors (each against the t = 2 baseline 0.059), and the
combined configuration reaches 0.515/0.059 = 8.7×, consistent with the
product. The headline 21.5× is the same combined result measured against
the original Test-3 distance 0.024; the extra factor 0.059/0.024 ≈ 2.5
is the baseline change (t = 2 vs t = 5), not an amplification.

---

## Local Linearized Channel Estimate

**Script:** [channel_capacity.py](../../simulations/channel_capacity.py)

The Alice-Bob experiment used 4 symbols (2 bits). A separate calculation asks
how much information a *local linear Gaussian approximation* could carry at
one operating point. It uses the SVD (singular value
decomposition: a way to find the independent "axes" of a communication
channel and how strong each one is) of the channel matrix (the 25 features at the
same six times, answering small changes around γ = 0.05 on every site) and Shannon's
waterfilling theorem (allocate more power to strong channels, less to
weak ones, like filling a pool with an uneven floor: water goes where
there is room).

This does not quantify the full nonlinear profile space. It computes the
Shannon capacity of the linearized gamma-to-observables model via SVD of
the Jacobian matrix (∂observables/∂γ) plus waterfilling power allocation.

### 5 independent spatial channels

The system has 5 qubits, and indeed 5 independent information channels, as
many as there are rates. Each channel corresponds to a spatial
mode: a specific pattern of noise across the sites.

| Channel | Gain | Spatial mode (eigenvector) | Bits |
|---------|------|--------------------------|------|
| 1 (mean γ) | 21.39 | [0.45, 0.45, 0.45, 0.45, 0.45] | 5.45 |
| 2 (gradient) | 4.53 | [0.59, 0.39, 0, −0.39, −0.59] | 3.21 |
| 3 (peak) | 3.22 | [−0.51, 0.20, 0.63, 0.20, −0.51] | 2.71 |
| 4 (zigzag) | 2.83 | [−0.19, 0.51, −0.63, 0.51, −0.19] | 2.53 |
| 5 (alt grad) | 1.44 | [0.39, −0.59, 0, 0.59, −0.39] | 1.56 |

The condition number is 14.8 (this measures how much the weakest
channel differs from the strongest; below ~100 is considered
well-conditioned within this local linearization). All five singular
directions are nonzero. Full rank (5/5) establishes local first-order
identifiability at this N=5 point, not a global inverse.

### Capacity vs measurement noise

| σ_noise | Linearized estimate (bits) | `2^bits` model count |
|---------|----------------|------------------------|
| 0.001 | 31.9 | ~4 billion |
| 0.01 | **15.45** | ~44,700 |
| 0.05 | 6.0 | ~63 |
| 0.10 | 3.6 | ~12 |
| 0.20 | 2.3 | ~5 |

The 15.45-bit row is conditional on the linearization, the power constraint
(rate changes of 0.02 per site), the
Gaussian-noise model and the selected features. It is a local number, not the
capacity of the channel.

### Physical interpretation

- **Channel 1 (gain 21.4):** The mean dephasing rate. Loudest signal but
  carries no spatial information. It tells you "how noisy" the environment
  is overall.
- **Channel 2 (gain 4.5):** Left-right gradient. This is what distinguishes
  Alice's Gradient→ from Gradient←.
- **Channels 3-4 (gain ~3):** Peak/valley and zigzag patterns. Finer spatial
  structure.
- **Channel 5 (gain 1.4):** Alternating gradient. Weakest but still > 1 bit.

---

## Signal Engineering Perspective

If you have a background in signal processing or communications
engineering, everything above has a direct translation into concepts
you already know. This section provides that translation. If you do
not have this background, you can skip to
[What the Palindrome Adds](#what-the-palindrome-adds).

For readers with a signal processing or engineering background, this
result maps directly onto familiar concepts.

**The γ profile is a spatial signal.** Alice modulates the dephasing rate
across N sites. This is amplitude modulation of a spatial carrier. Bob's
quantum observables are receivers, an antenna array of twenty-five: five
purities, ten pair CΨ, five ⟨X⟩ and five ⟨Z⟩, the last of which stay at zero
from |+⟩⁵ and hear nothing.
Their response Jacobian is full rank at the tested point.

**Classical analogues:**

| Quantum system | Signal processing equivalent |
|---------------|----------------------------|
| γ profile across sites | Transmitter modulation pattern |
| The twenty-five observables | Antenna array |
| Their values at the sampled times | Received signal vector |
| Jacobian SVD | Channel estimation |
| Template matching | Maximum likelihood detection |
| Time series measurement | Combining more readings of one signal |

**What a signal engineer would recognize:**

The system is a **MIMO channel** (Multiple-Input Multiple-Output): N
γ-inputs, ~N² observable outputs. Of the 8.7× by which the optimization moves the
symbols apart against its baseline at t = 2, a factor of 4 is **combining gain** (more
times and more features, each at the same σ) and a factor of 2 is contrast.

The GHZ failure (d_min = 0) is a channel of **rank zero** for these receivers:
nothing they read moves (see above).
The product state |+⟩⁵ is the other extreme: its readings answer all five
rates, each in a direction of its own.

---

## What the Palindrome Adds

The channel is read from observables. The palindrome does not carry it; it
keeps an exact account in the spectrum underneath.

Within the F1 Hamiltonian/channel scope, Π pairs every eigenvalue at decay rate
d with a partner rate `2 Sigma gamma-d`, for every γ profile. So when γ is
raised by δ at one site, the two rates of a pair move by amounts that add up to
2δ: what the slow partner does not feel, the fast one does.

The computed response matrix (the Jacobian ∂observables/∂γ) has
**full rank**: perturbing γ at site k moves the observables in a
direction that is **linearly independent to first order at this point** from
perturbations at any other site. The SVD analysis verifies this (5 non-zero
singular values for 5 sites, condition number 14.8). The full rank itself is not
*caused* by the palindrome. The discriminating probe
([gamma_channel_rank_probe.py](../../simulations/gamma/gamma_channel_rank_probe.py))
breaks the palindrome with amplitude damping at 0.05 on every site, beside the light
(palindrome residual ~1e-1 instead of ~1e-14). With the ten observables of the Alice-Bob test at
t = 0.5 to 3 in steps of 0.5 its γ-Jacobian stays full rank at nearly the same conditioning, 17
against 18 with the palindrome whole.

Single modes can read the rates too, each taken in its own block, but it depends on
the start. |+⟩⁵ leaves one direction unread. It is a sum of strings of I and X; those with
k letters X, taken together, are left alone by the bonds and fade at 2kγ when every rate
is γ, so raising all rates together changes how fast they fade and not how much of the
start they are. Neither the
bonds nor the light change the number of ones on either side of ρ, so L falls
into blocks, the same ones for every γ profile. On the four-qubit chain tried,
with every rate at 0.05, (|00⟩ + |11⟩)/√2 on the first two qubits and |0⟩ on the other
two, the start lies in four blocks, which hold 49 modes, and 43 of these stand alone at
their eigenvalue in their block. How much of the start each of the 43 carries, phase
included, answers all four rates (condition number 18.5, read along the same mode at
equal rates, by its left eigenvector, that mode taken at length 1), for small changes
([Reading the 30%](../../simulations/reading_the_30_percent.py), Test 3).

An eigensolver that is not told the blocks sees less. Only 28 of the 256 modes
stand alone in the whole spectrum; the others share an eigenvalue, nearly always
with modes of other blocks, and what it hands back for them is some mixture,
whose amplitudes change with the mixture. The 28 lie in the block with two ones
on each side, the only one that flipping every qubit maps to itself. A chain of
odd length has no such block, and no mode of it stands alone in its whole
spectrum. Here the 28 still answer all four rates (condition number 41). The
chain's mirror and the flip of every qubit, taken together, leave the start's
part in this block as it is, so the six modes odd under the two together are
empty at equal rates and answer the differences of the rates of mirrored sites
(the two ends, the two inner ones), and the 22 even ones answer the sums
([F131](../../docs/ANALYTICAL_FORMULAS.md#f131)).

In simpler terms: the finite alphabet has distinct fingerprints, and the local
Jacobian resolves five infinitesimal directions. Neither result proves that
every profile in a larger domain has a unique fingerprint, and the palindrome
does not guarantee the distinction.

Sorting the modes by their XY-weight is also in the literature: Haga et al.
(2023) call that count the incoherenton number of a mode
([Literature Review](../../docs/LITERATURE_REVIEW.md#incoherentons-haga-et-al-2023)).

---

## Connection to the Framework

This document is part of the R = CΨ² project, which studies the
palindromic spectral structure of open quantum systems under dephasing.
The key prior results that this analysis builds on:

- **Incompleteness Proof:** a nonzero dissipative centre certifies that the
  modeled subsystem is open. The microscopic origin of gamma remains open.
  ([docs/proofs/INCOMPLETENESS_PROOF.md](../../docs/proofs/INCOMPLETENESS_PROOF.md))

- **Mirror Symmetry Proof:** The Liouvillian spectrum is exactly palindromic
  for the stated Heisenberg/XXZ graph family with local Z-dephasing. Verified
  through N=8 in the reported suite (87,376 eigenvalues, zero exceptions).
  ([docs/proofs/MIRROR_SYMMETRY_PROOF.md](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md))

- **Reading the 30%:** With light on every site the steady state keeps nothing of the
  γ profile, so the profile has to be read while the state still moves. Observables read it, and
  so do the modes, taken block by block.
  ([simulations/reading_the_30_percent.py](../../simulations/reading_the_30_percent.py))

- **CΨ = 1/4 boundary:** The discriminant boundary of the recurrence's
  fixed-point quadratic. It does not separate coherent from classical states
  and does not by itself determine a readability window.
  ([docs/proofs/UNIQUENESS_PROOF.md](../../docs/proofs/UNIQUENESS_PROOF.md))

The scoped insight of this document is operational: imposed local dephasing
profiles can leave distinguishable signatures in chosen finite-time
observables. It does not show that destroyed phase information is conserved or
recovered from the palindromic spectrum.

---

## Reproducibility

All results are generated by Python scripts using NumPy and SciPy.
No proprietary tools or closed-source dependencies.

| Script | What it computes | Runtime |
|--------|-----------------|---------|
| [gamma_signal_analysis.py](../../simulations/gamma_signal_analysis.py) | Tests 1-3 (classification) | ~57 min |
| [bridge_optimization.py](../../simulations/bridge_optimization.py) | Optimization sweep | ~124 min |
| [channel_capacity.py](../../simulations/channel_capacity.py) | SVD + Shannon capacity | ~100 s |

All scripts are in [`simulations/`](../../simulations/), all results in [`simulations/results/`](../../simulations/results/).
Repository: https://github.com/Kesendo/R-equals-C-Psi-squared

---

## Where this went

- The channel capacity became registry entry F30 in
  [docs/ANALYTICAL_FORMULAS.md](../../docs/ANALYTICAL_FORMULAS.md) (Tier 2).
- The "communication channel" framing was reframed four days later:
  [Resonance, Not Channel](../../hypotheses/RESONANCE_NOT_CHANNEL.md) (the
  system is a soundbox, not a telephone). This document's
  "What This Does NOT Claim" section already carried the hedge.
- The optimization line, begun in
  [Gamma Control](GAMMA_CONTROL.md) (for the mutual information of the two end
  pairs: less Σγ within a shape, concentration at the centre at fixed Σγ), continued in
  [Resonant Return](RESONANT_RETURN.md) (for the summed mutual information of
  neighbours: SVD-guided profiles at 6 to 10 times its V-shape, then the edge-concentrator closed form), and the time-domain side in
  [Relay Protocol](../dynamics/RELAY_PROTOCOL.md).

---

## References

- Lindblad, G. (1976). "On the generators of quantum dynamical semigroups."
  Commun. Math. Phys. 48, 119-130.
- Haga, T., Nakagawa, M., Hamazaki, R. and Ueda, M. (2023). "Quasiparticles of
  decoherence processes in open quantum many-body systems: Incoherentons."
  Phys. Rev. Research 5, 043225. arXiv:2211.14991.
  (Incoherenton grading = palindromic XY-weight classification)
- Bose, S. (2003). "Quantum communication through an unmodulated spin chain."
  PRL 91, 207901. (Entanglement transport through spin chains)
- Zurek, W.H. (2003). "Decoherence, einselection, and the quantum origins
  of the classical." Rev. Mod. Phys. 75, 715.
- Baumgratz, T., Cramer, M., Plenio, M.B. (2014). "Quantifying coherence."
  PRL 113, 140401. (L₁ coherence monotone)

### Project-internal references

- [Incompleteness Proof](../../docs/proofs/INCOMPLETENESS_PROOF.md): a nonzero dissipative centre certifies an open modeled subsystem; gamma's microscopic origin remains open
- [Mirror Symmetry Proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md): palindromic theorem
- [Reading the 30%](../../simulations/reading_the_30_percent.py): what the
  steady state, single modes and single Pauli observables tell about γ
  (results in
  [reading_the_30_percent.txt](../../simulations/results/reading_the_30_percent.txt))
- [The Bridge Was Always Open](../../docs/THE_BRIDGE_WAS_ALWAYS_OPEN.md): synthesis
- [Gamma Control](GAMMA_CONTROL.md): the two-lever noise law; at Σγ = 0.13, all of it on the centre +46%, [.01, .03, .05, .03, .01] +6%
- [Bridge Optimization](../../simulations/results/bridge_optimization.txt): raw data
- [Channel Capacity](../../simulations/results/channel_capacity.txt): SVD results
