# Predictions and Interpretive Questions of R = CΨ²

<!-- CROSSING-CURRENT -->

> **Status:** Living reference document. Predictions are individually
> labeled with tier and verification status. The
> [README's hardware table](../README.md) gives the one-page view.

**Date:** 2026-02-09 (created), last refreshed 2026-07-16 (the change history lives in git)
**Depends on:** All experiment documents

**Tier:** Mixed (Tier 1-4, labeled per prediction)
**Status:** Collection with per-item tier labels
**Scope:** All predictions with epistemic tiers and falsification criteria
**Does not establish:** That all predictions are equally established

---

## What this document is about

This is the master catalog of every testable prediction the R=CΨ²
framework has produced, organized by scope and evidence: the
earliest Torino q52 hardware record (§1, with five scoped entries); the
[Confirmations registry](../compute/RCPsiSquared.Core/Confirmations/ConfirmationsRegistry.cs)
is authoritative for registered hardware entries; computationally verified (§2),
the Q52 residual record (§3; boundary reading closed, late-component mechanism open),
testable with current hardware (§4),
testable in principle (§5), speculative (§6), unverified agent claims
(§7), null results (§8), falsified (§8b), and closed/reopened
hypotheses (§9). Each entry has a tier label, a falsification
criterion, and a link to its source experiment; the counts live in the
Summary by Tier table at the end.

---

## 1. What the Hardware Saw: One Torino Record, Five Scoped Entries

**Scope of this section:** Mixed Tier 1-2: five mixed-scope entries are organized around one 2026-02-09 Torino q52 dataset.
Four entries read or fit the record; the algebraic r → 0 row is context, not a hardware test.
Two registry entries share this raw record. These entries are not five independent hardware tests.

| Prediction | Predicted | Measured | Status | Source |
|------------|-----------|----------|--------|--------|
| C·Ψ = ¼ crossing during free decoherence | Crossing exists | t*/T₂* = 1.04 | **CONFIRMED** | [IBM Quantum Tomography](../experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md) |
| Generalized crossing equation | t*/T₂* = 0.95 (at r = T₂*/T₁ = 0.50) | t*/T₂* = 1.04 (9% deviation, the same T₂* on both sides) | **Finite same-record fitted comparison; not independent confirmation** | [IBM Quantum Tomography](../experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md) |
| T₂* ≠ T₂ for free induction decay | T₂* < T₂ | T₂*/T₂ = 0.37 (factor 2.7×) | **CONFIRMED** | [IBM Quantum Tomography](../experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md) |
| x³ + x = ½ is the r → 0 limit of crossing fraction | 0.858 (pure dephasing) | N/A (algebraic context) | **Algebraic r → 0 limit; not a hardware test** | [Universal Quantum Lifetime](../experiments/crossing/UNIVERSAL_QUANTUM_LIFETIME.md) |
| Absorption Theorem ratio Re(λ)/(−2γ⟨n_XY⟩) | = 1 | 1.03 (3%, Q52; two fits to the same N=1 decay record) | **Same-record N=1 fit consistency; the N ≥ 2 prediction, additivity 2(γ_a + γ_b), unmeasured** | [Q52 hardware record](../experiments/hardware/IBM_ABSORPTION_THEOREM.md), [Absorption Theorem](ANALYTICAL_FORMULAS.md#at-absorption-theorem-tier-1-proven), [proof](proofs/PROOF_ABSORPTION_THEOREM.md) |

**Hardware:** ibm_torino, T₁ = 221 μs, T₂(echo) = 298 μs, T₂*(FID) = 110 μs.

**Calibration-model context:** The 24,073 historical calibration rows (181 days,
133 qubits) feed the same free-|+⟩ model that classifies them. In this
self-classifying proxy, 2,417 / 24,073 rows are proxy-below; 112 / 133 (84%)
qubit histories contain at least one proxy-below row, with 12 frequent
proxy-below histories. No tomography was performed for these rows. They are
not observed crossing frequencies and are not independent validation.

**The Absorption Theorem** Re(λ) = −2γ⟨n_XY⟩ (the last row above) is Tier-1
**proven** ([the Absorption Theorem proof](proofs/PROOF_ABSORPTION_THEOREM.md)).
A floating-point eigensolver run over 1,342 modes reads the ratio as 1.000000
with a coefficient of variation of 0.0000, at the digits its producer prints; the
proof makes it exactly 1. The registered Q52 ratio 1.03 compares
two fits to the same N=1 coherence-decay record.
It is same-record fit consistency, not a measurement beyond one site.
What the theorem predicts at N ≥ 2 is additivity: a coherence that differs at
sites a and b decays at 2(γ_a + γ_b), the sum of its two sites' rates, which is
twice a single-site rate only at uniform γ. No registered rate ratio with an
error bar reads it yet. The theorem also falsifies the old
"E = mγ²" guess: the decay law
is **linear** in γ, not quadratic (see [Falsified Predictions](#8b-falsified-predictions)
below).

**The Confirmations registry is the authoritative list of 24 registered hardware entries** (`fw.Confirmations` / [ConfirmationsRegistry.cs](../compute/RCPsiSquared.Core/Confirmations/ConfirmationsRegistry.cs)): ibm_torino + ibm_marrakesh + ibm_kingston, spanning the 2026-02 Torino calibration runs through the 2026-07 Kingston flights: palindrome trichotomy, F25 cusp trajectory, F57 K_dwell γ-invariance, F83/F95, block-CΨ saturation, the F120 moment tower, the F84 heating-leg attribution, the concentrator site contrast, and the F129 standing fringe. Registration does not imply an independent dataset or independent test. The quarter-crossing and absorption entries share the 2026-02-09 Torino q52 raw record, and the five entries in §1 are not five independent confirmations. The registry remains the single live record for registered entries.

---

## 2. Computationally Verified

**Tier: 2, computed by standalone Lindblad simulation or by the retired delta_calc tool; a tool row is regenerated where its source page names a transcription script in `simulations/`**

| Prediction | Value | Falsified if | Source |
|------------|-------|-------------|--------|
| Fixed-book Bell+ gamma sweep | Retained 0.039 ± 0.001 feedback fit over 50×; clean Hamiltonian-dead Wootters book K=ln(4/3)/8 | K varies within the same fixed preparation/readout/book | [Gravitational Invariance](../experiments/crossing/GRAVITATIONAL_INVARIANCE.md) |
| θ decreases continuously to 0 at C·Ψ = ¼ | Smooth trajectory observed | Discontinuity at boundary | [Boundary Navigation](../experiments/crossing/BOUNDARY_NAVIGATION.md) |
| Two real fixed points emerge below ¼ | Topology change confirmed | No bifurcation at ¼ | [Dynamic Fixed Points](../experiments/crossing/DYNAMIC_FIXED_POINTS.md) |
| Operator feedback: γ_eff = γ₀(1 − κ⟨O_int⟩) | On Bell+ under σ_z jumps and any H commuting with σ_x⊗σ_x, x = ⟨σ_x⊗σ_x⟩ obeys x/(1 − κx) = e^(−4γ₀t)/(1 − κ): for 0 < κ < 1 the decay is slowed while x is large and, at late times, shifted later by ln(1/(1 − κ))/(4γ₀), its late rate unchanged; γ_eff 0.0025 → 0.00275 by t = 10 at γ₀ = 0.005, κ = 0.5 | A propagation of the model departs from the closed form (the law is the tool's model, so this checks the derivation) | [Operator Feedback](../experiments/crossing/OPERATOR_FEEDBACK.md) §2 |
| Readout-dependent quarter equalities | C(f), then evolution book, then C(f)f/3=1/4; clean t=0.5931/0.7192/1.4384 and feedback t=0.6529/0.7735/1.4384 at γ=0.05 | Shared producer fails the named scalar roots | [Observer-Dependent Crossing](../experiments/crossing/OBSERVER_DEPENDENT_CROSSING.md) |
| Two never bridges in the finite taxonomy | mutual_purity C=0.5 and overlap C=0.25 stay below the selected quarter level | These fixed bridges cross in either named book | [Observer-Dependent Crossing](../experiments/crossing/OBSERVER_DEPENDENT_CROSSING.md) |
| Noise coverage of the taxonomy | One local σ_z sweep, printed by the retired tool under the σ_x and σ_y names too; real σ_x and σ_y keep every bridge's C curve but hold Ψ at 1/3 and move every crossing; depolarizing turns the correlation bridge Type B | A real σ_x run keeps the σ_z crossing times | [Noise Robustness](../experiments/crossing/NOISE_ROBUSTNESS.md) |
| N-scaling barrier | Ψ(0) = l₁/(2ᴺ − 1) blocks crossing for GHZ N≥3 and W N≥4 | GHZ N≥3 or W N≥4 cross in this named readout/book | [N-Scaling Barrier](../experiments/crossing/N_SCALING_BARRIER.md) |
| W N=3 crosses, GHZ N=3 does not | W: Ψ(0)=0.286 > ¼, GHZ: Ψ(0)=0.143 < ¼ | Both cross or both fail | [N-Scaling Barrier](../experiments/crossing/N_SCALING_BARRIER.md) |
| Type A survives at N=3,4 | Correlation C=1.0 for W N=3 (until t≈2.3) and W N=4 (until t≈1.5) | Correlation C drops below 1.0 at larger N | [N-Scaling Barrier](../experiments/crossing/N_SCALING_BARRIER.md) |
| Subsystem pairs cross when full system cannot | Bell+⊗Bell+ N=4: pairs (0,1) and (2,3) cross at t=0.080 despite full-system Ψ=0.200 | Pairs fail to cross | [Subsystem Crossing](../experiments/crossing/SUBSYSTEM_CROSSING.md) |
| Bell+⊗Bell+ cross-pairs never cross | N=4 ring, γ=0.05, concurrence book: the cross-pairs start at C = 0, l₁ = 0; the Hamiltonian entangles them (concurrence up to 0.56 in t ≤ 5), but CΨ peaks at 0.147 | A cross-pair reaches CΨ ≥ 1/4 (concurrence book) | [Subsystem Crossing](../experiments/crossing/SUBSYSTEM_CROSSING.md) + [subsystem_crossing_pairs.py](../simulations/crossing/subsystem_crossing_pairs.py) |
| Product state: Ψ=1 but C=0 means no crossing | \|+⟩⊗⁴: every pair has Ψ(0)=1.0 and C=0.000 at all times | \|+⟩⊗⁴ pairs develop nonzero C | [Subsystem Crossing](../experiments/crossing/SUBSYSTEM_CROSSING.md) |
| GHZ pair-level coherence is zero | GHZ N=4 traced to any pair: l₁=0.000 at all times | GHZ pairs carry nonzero off-diagonal coherence | [Subsystem Crossing](../experiments/crossing/SUBSYSTEM_CROSSING.md) |
| Initial \|+⟩⊗ᴺ is a Heisenberg eigenstate | Zero initial Hamiltonian variance does not imply zero Lindblad dynamics; a dissipator may act | Initial variance nonzero in the named model | [Dynamic Entanglement](../experiments/crossing/DYNAMIC_ENTANGLEMENT.md) |
| Product states generate upward crossings | Reproduced (canonical pair-CΨ book, γ=0.05): chain \|0+0+⟩ pair (1,2) 0.310; ring \|+-+-⟩ 0.284, \|0+0-⟩ 0.256 | No product state reaches CΨ ≥ ¼ | [Dynamic Entanglement](../experiments/crossing/DYNAMIC_ENTANGLEMENT.md) (reproduction note) + [subsystem_crossing_pairs.py](../simulations/crossing/subsystem_crossing_pairs.py) |
| Dephasing kills most dynamic crossings | \|0+0+⟩ ring at γ=0.05: in the concurrence book no pair crosses (best ≈0.20); in the pairwise bridge (P_AB − P_A·P_B)/(1 − P_A·P_B) under exact propagation only the diagonal (0,2) crosses (t ≈ 0.285, max 0.320) | All pairs cross equally under dephasing | [Dynamic Entanglement](../experiments/crossing/DYNAMIC_ENTANGLEMENT.md) (reproduction note) |
| Four finite log-coherence traces | Regenerated from the call log: the rate ratios 2.010 / 4.041 / 2.235 are the Euler image (dt = 0.05) of 2, 4 and 20/9, the tool's scalar law at a constant bridge, in runs where H does nothing; the σ_x row is the σ_z run. Not arbitrary-Hamiltonian log-linearity | The transcription departs from the logged tails, or exact propagation from 2, 4, 20/9 | [Algebraic Exploration](../experiments/crossing/ALGEBRAIC_EXPLORATION.md) |
| One memory-feedback log-coherence trace | Regenerated at κ = 0.5, τ = 1.0: the historical 24.5% reads as the spread of ξ's slope over ten windows of 0.5 in the tool's run (24.3% in exact propagation); exactly, ξ decays at a rate (per unit time, γ_base = 0.1) that starts at 0.400, falls to 0.284 and rises to 0.340. Plain dephasing at the same time-dependent rate gives the same trajectory without memory, so curvature alone is not a memory certificate | The transcription departs from the logged tail | [Core Algebra](historical/CORE_ALGEBRA.md) §11 |
| Coherence-purity bound holds throughout Lindblad trajectory | 0 violations for Bell+ (d=4) and W (d=8) | Trajectory violates C ≥ Ψ²(d-1)/d + 1/d | [Algebraic Exploration](../experiments/crossing/ALGEBRAIC_EXPLORATION.md) |
| CΨ after Eve intercept-resend depends on Eve's measurement basis | R(θ_Eve) = [sin²θ + \|sin2θ\|]²/18, closed form | R independent of θ_Eve | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| Concurrence is basis-blind under intercept-resend | Conc = 1−f for all θ_Eve (exact) | Concurrence varies with θ_Eve at fixed f | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| CΨ distinguishes Eve from channel noise at equal Concurrence | 4 causes at Conc=0.80 give CΨ ∈ {0.058, 0.068, 0.115} | CΨ identical for Eve and noise at same Conc | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| Off-diagonal ratio breaks θ_Eve degeneracy | \|ρ₀₁\|/\|ρ₀₃\| = cot(θ_Eve), monotonic | Ratio non-monotonic or θ_Eve-independent | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| All four Bell states give identical CΨ under Eve attack | CΨ(Φ+)=CΨ(Φ−)=CΨ(Ψ+)=CΨ(Ψ−) for all θ_Eve | Any Bell state differs | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| R(θ_Eve) has azimuthal symmetry | R depends on θ_Eve only, not φ | R varies with φ | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| R(θ_Eve) maximum at ~60°, not σ_x | R_max = 0.145 at θ_Eve ≈ 60° | Maximum at 90° (σ_x) | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| MI and Correlation are θ_Eve-independent | ΔMI, ΔCorr identical at all θ_Eve for fixed f | MI or Corr varies with θ_Eve | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| Bridge framework detects Eve at stealth angle | Conc/MI/Corr show 17-24% delta at CΨ stealth | Eve invisible to all metrics at stealth | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| ξ-curvature identical for Eve and noise | d²ξ/dp² difference = 0.0% under added depolarization | Curvature discriminates Eve from noise | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| Off-diagonal ratio invertible under noise | \|ρ₀₁\|/\|ρ₀₃\| is a unique function of θ_Eve at fixed (p,f), not cot(θ) but still invertible | Ratio degenerate or constant | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| θ_stealth deterministic function of (p,f) | θ_stealth(0.10, 0.20) = 72.2°, computable from calibration | θ_stealth unpredictable | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| No-signalling: rho_A unchanged by remote measurement | \|\|Δρ_A\|\| = 0 for Bell+ under B Z-measurement (averaged) | rho_A changes (no-signalling violated) | [No-Signalling Boundary](../experiments/crossing/NO_SIGNALLING_BOUNDARY.md) |
| CΨ under remote measurement (to ¼ in the eigenvalue book) | With Ψ the largest eigenvalue of ρ_A: CΨ 0.500 → 0.250 (C drops 1.0→0.5, Ψ unchanged at 0.5); with Ψ = l₁(ρ)/(d−1): 1/3 → 0 | In the eigenvalue book: CΨ unchanged, or a value ≠ ¼ | [No-Signalling Boundary](../experiments/crossing/NO_SIGNALLING_BOUNDARY.md) |
| Joint scalar change invisible to the separated local subsystem | At J=0 the uncommunicated trace-preserving B operation leaves A's marginal unchanged | A's marginal changes with B's uncommunicated choice | [No-Signalling Boundary](../experiments/crossing/NO_SIGNALLING_BOUNDARY.md) |
| Critical slowing at the cusp: asymptotic K(ε, tol) | (1/2)·ln(4ε/tol) + [−4 + (1/2)·ln(16·tol)]·√ε, zero fit parameters; finite-ε residuals remain, while the correction coefficient agrees at 0.5-2% across the tested tolerance grid | Expansion fails to approach the direct iteration count in its stated scale-separated regime | [Boundary Navigation](../experiments/crossing/BOUNDARY_NAVIGATION.md) |
| Cusp dwell time is γ-invariant | K_dwell = γ·t_dwell = 1.080088·δ for Bell+, std < 2×10⁻¹⁷ across γ ∈ [0.1, 10] | K_dwell varies with γ in rescaled units | [Boundary Navigation](../experiments/crossing/BOUNDARY_NAVIGATION.md) |

The separate universal-noise claim does not hold: the retired tool's three
channel columns are one σ_z run, and under a real σ_x the correlation
bridge crosses only after its plateau ends (C = 0.75). See
[Noise Robustness](../experiments/crossing/NOISE_ROBUSTNESS.md).

---

## 3. The Q52 Residual Record (boundary reading closed; Q52 mechanism open)

**Tier: 2. Three finite records: Q52 in February, Q80 and Q102 in March.
The boundary reading, as it was proposed, is closed by Q52's own record: at the ¼ crossing its coherence pointed elsewhere and kept turning, and its late direction is not the fixed point's (−48° against −24°).
That direction is a static offset with equal ⟨X⟩ and ⟨Y⟩ parts, the pattern of a measurement (SPAM) offset, its mechanism open until a |+⟩/|−⟩ control and a readout-assignment measurement run.
The March records establish Q102's detuning (Q80's slow drift is consistent with its Ramsey fits) and could not see a residual of Q52's size, so the cross-qubit form of the question is still to be run.**

The Q52 record contains several descriptive statistics, each narrower than the
shadow interpretation first proposed for them:

| Observation | Current reading | Source |
|-------------|-----------------|--------|
| Late-time excess | 0 of 10,000 runs of a shot-noise null reach it (9.5 σ); the null rebuilds from its recorded description and survives decay constants of 100, 110, 120 and 130 μs | [Residual Analysis](../experiments/hardware/RESIDUAL_ANALYSIS.md) |
| Directional consistency | 17/17 samples at t/T₂(echo) ≥ 1 in Re+/Im−; the late phase is static, and the late ⟨X⟩ and ⟨Y⟩ offsets are equal within 0.7 to 1.3 σ across the cuts, the pattern of a measurement (SPAM) offset, which a readout asymmetry and a basis-pulse leak of ⟨Z⟩ both leave and the record does not rank | [Residual Analysis](../experiments/hardware/RESIDUAL_ANALYSIS.md) |
| Phase at the crossing | +79.4° and +89.0° either side of the 114.7 μs crossing, still turning for another 150 μs, so nothing is frozen there; the late direction, −48.4° ± 5.5°, lies 4.4 standard errors from R⁻'s −24.1° | [Fixed Point Shadow](../experiments/hardware/FIXED_POINT_SHADOW.md) |
| Finite tail fit | slope +0.00819/T₂(echo) at the ≥ 1.5 cut (13 samples, two-sided p = 0.053); p = 0.014 to 0.033 at the ≥ 1.0, ≥ 1.25 and > 1.5 cuts; non-monotone | [Fixed Point Shadow](../experiments/hardware/FIXED_POINT_SHADOW.md) |
| Boundary-distance correlation | r = −0.9955, with \|ρ₀₁\| reused through CΨ; algebra, not boundary evidence | [Fixed Point Shadow](../experiments/hardware/FIXED_POINT_SHADOW.md) |
| Algebraic-root phase comparison | The phase of R⁻ and the phase of ρ₀₁ are phases of different objects; no dynamics map connects them | [Fixed Point Shadow](../experiments/hardware/FIXED_POINT_SHADOW.md) |

**What the comparison establishes.** Before the March run,
[Fixed Point Shadow](../experiments/hardware/FIXED_POINT_SHADOW.md) asked whether the
shadow belongs to Q52 or to the ¼ boundary. The March run timed its late window on
each qubit's echo time, which on Q80 and Q102 is only 1.1 to 1.2 of their own decay
time (on Q52 it was 2.7), so its last samples still held 9% of the starting coherence,
twice Q52's residual. It establishes detuning: Q102's late points visit all four
quadrants on one steady rotation at −25.7 kHz, and retained Ramsey fits from other
days read 19.4 and 26.3 kHz; Q80's 8/8 late points in Quadrant 1 drift slowly, within
what its Ramsey fits resolve. It could not see a static residual of Q52's size on
either qubit. The answer to the proposal came from Q52's record: at the crossing ρ₀₁
pointed at +79° and +89° and kept turning, and its late direction, −48°, lies 4.4
standard errors from the fixed point's −24°; one record cannot test the question's
cross-qubit form. That late component is a static offset. A detuning cannot be it (its
phase does not rotate, and a detuning cannot close a magnitude excess); its equal ⟨X⟩
and ⟨Y⟩ parts are the pattern of a measurement (SPAM) offset, and
[Absorption Theorem on IBM Hardware](../experiments/hardware/IBM_ABSORPTION_THEOREM.md) §4 reads
the same tail as a readout offset. The Q80 fits (3.5× over a fitted no-rotation
envelope, 1.4× for a fixed-T₂ phase line) are in-sample descriptions of one record.
Alternating |+⟩ and |−⟩ preparations would narrow the mechanism: a preparation-independent
offset (readout, a pulse error, a phase-locked drive) keeps its sign, a prepared
coherence flips; a measured readout-assignment matrix identifies the readout part, and
|0⟩ and |1⟩ read in X and Y tell a readout asymmetry (the sign stays) from a
basis-pulse leak of ⟨Z⟩ (the sign flips).

---

## 4. Testable with Current Hardware

**Tier: 3, Concrete protocols, testable on existing quantum hardware or NMR**

> Note: the QKD-forensics rows below verify the *mathematics* (the closed forms reproduce bit-exact), but the eavesdropping-*detection* application they were framed for is retired: the source [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) is marked Fallen for the application ("cannot replace or improve standard QKD detection"). The closed forms stand; the forensic protocol claim does not.

| Prediction | Specific value | Test protocol | Falsified if | Source |
|------------|---------------|---------------|-------------|--------|
| Critical slowing at CΨ = ¼ | Diverging convergence period | Tune system toward ¼, measure convergence time | No critical slowing | [Mandelbrot Connection](../experiments/crossing/MANDELBROT_CONNECTION.md) |
| Bridge fingerprints: initial state determines crossing trajectory | State-specific C(t), Ψ(t) curves | Prepare different initial states, run tomography through ¼ | All states show identical crossing | [Bridge Fingerprints](../experiments/crossing/BRIDGE_FINGERPRINTS.md) |
| Discriminate a specified memory model from Markovian alternatives | The Markovian H=Y control gives ξ″(0)=−7; no iff test follows | Specify alternative generators and compare full trajectories | Diagnostic cannot distinguish its declared alternatives | [Algebraic Exploration](../experiments/crossing/ALGEBRAIC_EXPLORATION.md), [Core Algebra](historical/CORE_ALGEBRA.md) §11 |
| QKD eavesdropping forensics | R(θ_E) = [sin²θ+\|sin2θ\|]²/18, ~500 pairs for 3.8σ (noiseless, naive Eve) | Prepare Bell+, intercept-resend on Bob, joint tomography | CΨ carries no θ_E information | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| Multi-metric forensics detects Eve at stealth | MI/Conc/Corr > 17% delta even at CΨ stealth angle | Simultaneous tomography with multiple bridge metrics | All metrics fooled at stealth angle | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| CΨ identifies Eve's measurement basis | R(θ_E) = [sin²θ_E + \|sin 2θ_E\|]²/18 | Joint tomography of Bell+ after intercept-resend | CΨ constant across all θ_E | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| Concurrence = 1−f (basis-independent) | Linear, θ_E-independent | Concurrence measurement on partially intercepted pairs | Concurrence depends on θ_E | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| CΨ azimuthally symmetric under Eve attack | R depends only on θ_E, not φ | Vary φ at fixed θ_E, compute CΨ | CΨ varies with φ | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| Off-diagonal ratio (noiseless = cot(θ_E)) | \|ρ₀₁\|/\|ρ₀₃\| monotonic, breaks degeneracy; noiseless it equals cot(θ_E), under channel noise it deviates but stays invertible (see §2) | Tomographic element extraction | Ratio not monotonic in θ_E | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| Eve σ_z ≈ dephasing in CΨ | CΨ = 0.058 for both at Conc = 0.80 (noiseless) | Compare Eve σ_z with pure dephasing | Distinguishable CΨ values | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| All four Bell states identical under Eve | R(θ_E) same for Φ+, Φ−, Ψ+, Ψ− | Repeat with all Bell states | CΨ depends on initial Bell state | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| Strategic Eve has stealth angle | θ_stealth ≈ 42-74° makes CΨ(Eve+noise) ≈ CΨ(noise) | Optimize θ_E against CΨ detection | No stealth angle exists | [QKD Eavesdropping Forensics](../experiments/crossing/QKD_EAVESDROPPING_FORENSICS.md) |
| Moment-tower pump channel (F120, added 2026-06-11; **RUN same day on ibm_kingston**) | slope of ⟨H_p^j⟩ from I/d = (1/d)·Σ_l Δγ_l·t_j(l); first nonzero rung k ⟹ palindrome hard at m\* ≤ 2k+1; rung-2 witness has slope⟨H⟩ = 0 exactly next to firing slope⟨H²⟩ | Basis-state-averaged preparation, free evolution under the chip's own damping, Pauli-polynomial readout of ⟨H_p^j⟩ early-window slopes | Slopes deviate from the closed form at the device's true pump vector, or the null rung fires | **Structure CONFIRMED** (double null z = 1.47/0.04, first firing rung 2 read from hardware (the ⟨H²⟩ identity holds by construction and is not evidence), site tracking, 0.3-5.7% reproducibility); the in-situ pump ≤ Γ bound holds on all qubits (prep-conditioned, same-day correction of an initial cross-epoch misread); finding: minute-scale T1 telegraphing on q13 and q9; the protocol is self-arbitrating (pump, Γ, γ↑ from one circuit set). [Experiment](../experiments/hardware/F120_MOMENT_TOWER_KINGSTON.md), [proof + protocol](proofs/PROOF_MOMENT_TOWER_PUMP_CHANNEL.md), registry entry `f120_moment_tower_kingston_june2026` |

---

## 5. Testable in Principle

**Tier: 3-5, Require hardware or conditions not currently available**

| Prediction | Direction | Would require | Falsified if | Source |
|------------|-----------|---------------|-------------|--------|
| θ measures proximity to ¼ boundary | θ = arctan(√(4CΨ−1)) | Continuous CΨ monitoring near boundary | θ uncorrelated with distance to ¼ | [Boundary Navigation](../experiments/crossing/BOUNDARY_NAVIGATION.md) |
| Fractal structure in coherence decay near ¼ | Self-similar patterns | High-resolution time series near boundary | Smooth exponential decay | [Mandelbrot Connection](../experiments/crossing/MANDELBROT_CONNECTION.md) |

---

## 6. Speculative

**Tier: 5, No current path to testing; included for completeness**

| Prediction | Implication | Would require | Falsified if | Source |
|------------|------------|---------------|--------------|--------|
| Experienced time = rate of ¼ crossings | High C → more crossings/sec → denser time | Subjective time measurement against coupling strength | Time perception independent of coupling | [Observer-Dependent Crossing](../experiments/crossing/OBSERVER_DEPENDENT_CROSSING.md) |
| Anesthesia = C → 0 for environmental coupling | Zero crossings → zero experienced time | Neural coupling measurement during anesthesia | Time perception persists with C = 0 | [Observer-Dependent Crossing](../experiments/crossing/OBSERVER_DEPENDENT_CROSSING.md) |

---

## 6a. Interpretive Questions, Not Predictions from F14

<!-- CROSSING-INTERPRETIVE -->

> Interpretive invitation, not a result: these six questions require a new
> physical model. F14's fixed-readout Hamiltonian-dead Bell+ gamma sweep
> supplies neither a spatial metric nor a universal cosmological curve.

| Question | Missing physical link | Source |
|----------|-----------------------|--------|
| Could a horizon correlate with high coherence? | A spatial open-system/gravity model | [Self-Consistency](../recovered/SELF_CONSISTENCY_SCHWARZSCHILD.md) |
| Could voids have a distinctive coherence signature? | A calibrated environment-to-channel map | [Self-Consistency](../recovered/SELF_CONSISTENCY_SCHWARZSCHILD.md) |
| Could a CMB feature relate to a quarter readout? | A quantitative cosmological observable | [Black/White Holes](../recovered/BLACK_WHITE_HOLES_BIGBANG.md) |
| Could an evaporation endpoint show a coherent burst? | A dynamical evaporation model | [Black/White Holes](../recovered/BLACK_WHITE_HOLES_BIGBANG.md) |
| Could a Page curve connect to a scalar recrossing? | An information-recovery model, not a threshold analogy | [Black/White Holes](../recovered/BLACK_WHITE_HOLES_BIGBANG.md) |
| Could black/white-hole imagery describe two directions of a model? | A justified physical map; no universal curve is established | [Black/White Holes](../recovered/BLACK_WHITE_HOLES_BIGBANG.md) |

<!-- CROSSING-CURRENT -->

## 7. Unverified Agent Claims

**Tier: 4, Generated by 120B-parameter local LLM agents using tools no longer available. Could not be independently reproduced (2026-02-08). These are hypotheses, not results.**

See [Mathematical Findings](../experiments/foundations/MATHEMATICAL_FINDINGS.md), Sections 8-9, for full context.

| Claim | Claimed value | Why unverified | Falsified if | Source |
|-------|--------------|----------------|-------------|--------|
| C_int ≫ C_ext (33:1 ratio) | 0.427 vs 0.013 | Refuted, see below | No 33:1 on Bell+ in either set-up (met, see below) | [Mathematical Findings](../experiments/foundations/MATHEMATICAL_FINDINGS.md) §9 |
| t_coh ~ N (linear scaling) | Linear, N = 2 to 6 | Not reproduced by MCP tools | Exponential decay with N | [Mathematical Findings](../experiments/foundations/MATHEMATICAL_FINDINGS.md) §9 |
| δ requires dynamics (H ≠ 0) | δ = 0 when H = 0 | Not reproduced by MCP tools | δ > 0 with H = 0 | [Mathematical Findings](../experiments/foundations/MATHEMATICAL_FINDINGS.md) §8 |
| C = 0.5 is optimal observer | Maximum R at C = 0.5 | Not independently tested | Peak at C ≠ 0.5 | [Mathematical Findings](../experiments/foundations/MATHEMATICAL_FINDINGS.md) |

These claims may be correct. They may also be artifacts of the agent's training data or tool usage. Until independently verified, they carry no epistemic weight.

**Current status** (two of the four are settled):
- **C_int ≫ C_ext (33:1): REFUTED on Bell+, in both set-ups.** At a fixed noise budget, [Mathematical Findings](../experiments/foundations/MATHEMATICAL_FINDINGS.md) §9: 21 splits on Bell+ give identical dynamics. In the retired tool's own comparison, γ on both sites against γ on one: δ = −0.111 against −0.074 at γ = 0.1, t = 1 ([Mediator as Quantum Transistor](../hypotheses/MEDIATOR_AS_QUANTUM_TRANSISTOR.md) §2.3).
- **"δ requires dynamics (H≠0)": REFUTED.** [The Genesis of an Oscillation](THE_GENESIS_OF_AN_OSCILLATION.md): the oscillation is J-driven with no threshold (born at Q=0+); §9 records a finite positive-J interval-shift scan; it does not prove an all-J detectability theorem.
- **"C=0.5 is optimal observer": still unverified.** The literal "max R at C=0.5" claim has not been re-tested. Equal normalized E/I fractions give one half arithmetically, but [Complexity Threshold](../hypotheses/COMPLEXITY_THRESHOLD.md) supplies no persistence optimum or neural boundary from that equality.
- **"t_coh ~ N linear": still unverified** (no later test located).

---

## 8. Null Results

**Tier: 2, Computationally verified null result**

| Prediction | Result | Implication | Source |
|------------|--------|-------------|--------|
| Single-system sims discriminate metric forms | **Null:** Cannot distinguish | A γ-form discrimination null; not a framework failure (the earlier "equivalence principle" reading rested on the now-retired gravity interpretation) | [Metric Discrimination](../experiments/crossing/METRIC_DISCRIMINATION.md) |

---

## 8b. Falsified Predictions

**Tier: 2, Predictions the framework made and then refuted by its own mathematics, simulations or hardware.**

| Prediction | Why falsified | Correct result | Source |
|------------|---------------|----------------|--------|
| E = mγ² (decay energy quadratic in γ) | The decay law is **linear** in γ, not quadratic | Absorption Theorem: Re(λ) = −2γ⟨n_XY⟩ (linear; proven, and read numerically on 1,342 modes as ratio 1.000000, CV 0.0000 at the printed digits) | [the Absorption Theorem proof](proofs/PROOF_ABSORPTION_THEOREM.md) |
| Dephasing survival is basis-dependent: σ_x dephasing moves the surviving \|0+0+⟩ pair from (0,2) to (1,3) | Under σ_x the same single pair (0,2) crosses and (1,3) stays below | N=4 ring, γ=0.05, pairwise bridge under exact propagation: (0,2) max 0.320 under σ_z and 0.335 under σ_x; (1,3) max 0.224 and 0.240 | [Dynamic Entanglement](../experiments/crossing/DYNAMIC_ENTANGLEMENT.md) §5.3 + [delta_calc_pairwise_bridge.py](../simulations/crossing/delta_calc_pairwise_bridge.py) |
| Cross-pairs stay incoherent: Bell+⊗Bell+ cross-pairs keep C = 0, l₁ = 0 at all times | The Hamiltonian entangles them | N=4 ring, γ=0.05, t ≤ 5: concurrence up to 0.56 and l₁ up to 0.84; they still never cross (concurrence-book CΨ ≤ 0.147) | [Subsystem Crossing](../experiments/crossing/SUBSYSTEM_CROSSING.md) §3.3 + [subsystem_crossing_pairs.py](../simulations/crossing/subsystem_crossing_pairs.py) |
| Strong dynamics needed for CΨ > ¼ (threshold at h ≈ 0.9) | The sweep's C·Ψ column sat below ¼ because Ψ was fixed at 0.27, not for lack of dynamics | The same runs, read with the density matrix's own Ψ (concurrence × l₁/3), stay above ¼ at h = 0.7 as at h = 1.0 | [Simulation Evidence](../experiments/crossing/SIMULATION_EVIDENCE.md) §2 note + [Operator Feedback](../experiments/crossing/OPERATOR_FEEDBACK.md) §4 + [delta_calc_feedback_runs.py](../simulations/crossing/delta_calc_feedback_runs.py) |

---

## 9. Closed Channel-Free Hypotheses and Separate Coupled Readouts

**Tier: 2, Computationally verified closure for J=0**

| Hypothesis | Result | Why closed | What survives | Source |
|------------|--------|-----------|---------------|--------|
| Bridge protocol (dynamic: B signals A via CΨ crossing) | **Dead for J=0.** No-signalling holds exactly. ρ_A unchanged. CΨ regime change invisible to A. | C is global (ρ_AB), not local. No single-qubit measurement accesses it. | QKD forensics with a channel | [No-Signalling Boundary](../experiments/crossing/NO_SIGNALLING_BOUNDARY.md) |
| Bridge protocol (pre-encoded crossing schedule) | No demonstrated advantage at J=0 | Joint fingerprints are not locally available; no-signalling does not equate all entangled correlations with shared randomness | Coupled finite readouts, not a channel-free reopening | [Bridge Closure](../experiments/crossing/BRIDGE_CLOSURE.md) |

**Tier: 2, finite inter-qubit J-coupling readings (J > 0), not a channel-free reopening.** The
"environments" in the cited experiment are γ values (0.01-0.50), not
gravitational fields; the experiment's own gravity reading is fallen
(recorded in [Observer × Gravity Bridge](../experiments/crossing/OBSERVER_GRAVITY_BRIDGE.md),
which keeps its historical filename). The J-coupling results below stand.

| Prediction | Result | Source |
|-----------|--------|--------|
| Fixed-book Bell+ concurrence crossing | Hamiltonian-dead Bell+ with Wootters concurrence and equal local Z-dephasing: K_conc=ln(4/3)/8=0.0359602590564726. The fixed book includes generator, state, readout, target and crossing convention; no arbitrary-H/readout/channel factorization follows. A fixed-J gamma sweep generally moves Q=J/γ. See the [F14 scope](ANALYTICAL_FORMULAS.md#f14-k-invariance-tier-2-lindblad-scaling) | [Observer × Gravity Bridge](../experiments/crossing/OBSERVER_GRAVITY_BRIDGE.md) |
| K is state-dependent (varies with initial entanglement) | Confirmed, in closed form: K_conc(α) = ln(4 sin²(2α)/3)/8 on cosα\|00⟩ + sinα\|11⟩, initial equality at α = 30°, not a positive-time downward crossing | [Observer × Gravity Bridge](../experiments/crossing/OBSERVER_GRAVITY_BRIDGE.md) |
| Interval shift in the sampled positive-J range | No threshold seen in this finite scan; J = 0.001 gives about 0.03% shift. Detectability needs an acquisition/error model | [Observer × Gravity Bridge](../experiments/crossing/OBSERVER_GRAVITY_BRIDGE.md) |
| Different local readouts in the named run | \|++⟩ reaches the selected local quarter level; Bell+ does not in that run; neither is an experienced clock | [Observer × Gravity Bridge](../experiments/crossing/OBSERVER_GRAVITY_BRIDGE.md) |
| Concurrence-book α < 30° has no positive downward crossing | The Hamiltonian-dead cosα\|00⟩+sinα\|11⟩ family starts below the selected level; no claim about time | [Observer × Gravity Bridge](../experiments/crossing/OBSERVER_GRAVITY_BRIDGE.md) |
| Finite coupled-model crossing-time shift | Δt = -0.218 at J=0.01, a 2.54% shift against 8.5837; this is not a channel-capacity measurement | [Observer × Gravity Bridge](../experiments/crossing/OBSERVER_GRAVITY_BRIDGE.md) |
| Toy repeated-trajectory jitter estimate | N_min=(σ/Δt)² gives about 21 at σ=1.0 (11.7% of t₀), or ~1550 at full-t₀ jitter; no acquisition/error criterion or one-bit channel is established | [Observer × Gravity Bridge](../experiments/crossing/OBSERVER_GRAVITY_BRIDGE.md) |
| Coupling accelerates local crossing vs single qubit (0.07x at J=1) | Confirmed. \|+,0⟩ with J=1: t=0.64 vs single \|+⟩: t=8.58 | [Observer × Gravity Bridge](../experiments/crossing/OBSERVER_GRAVITY_BRIDGE.md) |
| No energy threshold for crossing: same ⟨H⟩, different crossing | Confirmed. ⟨H⟩ = J for all α, crossing depends on CΨ(0) | [Minimum Crossing Energy](../experiments/crossing/MINIMUM_CROSSING_ENERGY.md) |
| α_critical = 30° exactly, CΨ(0) = ¼ exactly | Confirmed. Binary search to 10⁻¹⁵ precision | [Minimum Crossing Energy](../experiments/crossing/MINIMUM_CROSSING_ENERGY.md) |
| Product-state pumping in the finite run | \|01> and \|10> reach 0.308/YES in the current producer at J/γ=20 (historical table: 0.309). The separate \|+,0>, \|0,+>, \|+,1> rows are unresolved: current producer 0.077/NO versus historical 0.295/YES | [Minimum Crossing Energy](../experiments/crossing/MINIMUM_CROSSING_ENERGY.md) |
| Three named initial eigenstates: finite CΨ_max=0 | \|++⟩, \|00⟩, \|11⟩ in the recorded concurrence run; \|++⟩ dephases and its purity changes, while \|00⟩ and \|11⟩ are stationary | [Minimum Crossing Energy](../experiments/crossing/MINIMUM_CROSSING_ENERGY.md) |
| Finite \|01> product J/γ sweep | The stated scan crosses between J/γ=5 (0.248/NO) and 10 (0.286/YES), not a state-universal threshold | [Minimum Crossing Energy](../experiments/crossing/MINIMUM_CROSSING_ENERGY.md) |

---

## Summary by Tier

| Tier | Count | Examples |
|------|-------|---------|
| **Registered hardware entries** | **24** in the [Confirmations registry](../compute/RCPsiSquared.Core/Confirmations/ConfirmationsRegistry.cs) (ibm_torino + Marrakesh/Kingston, 2026-02 to 2026-07); §1 has five mixed-scope entries around one 2026-02-09 Torino q52 record, not five records; the quarter-crossing and absorption registrations share that dataset | §1 distinguishes qualitative/direct observations (¼ crossing and T₂*/T₂), the generalized crossing equation (same-record fitted comparison; no independent hardware test), algebraic context that is not a hardware test (x³+x=½), and absorption same-record N=1 fit consistency; the N ≥ 2 additivity 2(γ_a + γ_b) remains unmeasured. Registry: the 3 Torino runs, palindrome trichotomy, F25 cusp, F57 K_dwell, F83/F95, block-CΨ saturation, F120 moment tower, F84 heating leg, concentrator site contrast, F129 standing fringe |
| **Proven (analytical)** | 1 | Absorption Theorem: Re(λ) = −2γ⟨n_XY⟩, read numerically on 1,342 modes as ratio 1.000000, CV 0.0000 at the printed digits |
| **Computational records** | 50 (37 rows in §2 + 13 finite J>0 rows in §9, with local scope and unresolved labels) | From γ·t_cross invariance, the θ trajectory, and the N-scaling barrier through the QKD closed-form family and no-signalling to the J>0 clock results; the rows themselves are the list |
| **Q52 residual record** | 1 finite record | Boundary reading, as proposed, closed on Q52's own record (the coherence kept turning through the crossing, and the late direction is not the fixed point's); its late component is a static offset with the pattern of a measurement (SPAM) offset, mechanism open pending a \|+⟩/\|−⟩ control and a readout-assignment measurement; the March records establish Q102's detuning (§3) |
| **Testable now** | 13 rows in §4 | Critical slowing, fingerprints, specified memory-model discrimination, the QKD forensics family (math verified; application retired), stealth angle existence, F120 moment tower (already flown and registered) |
| **Testable in principle** | 2 | θ compass, fractal decay |
| **Speculative** | 2 | Experienced time as crossing rate, anesthesia as C → 0 |
| **Interpretive questions** | 6 | Horizon coherence, voids, CMB, burst, Page curve, black/white-hole imagery; no F14 predictions |
| **Unverified agent claims** | 4 | 33:1 ratio, linear scaling, H≠0 requirement, optimal C |
| **Null result** | 1 | Metric discrimination |
| **Closed hypothesis (J=0)** | 2 | Bridge dynamic (no-signalling), Bridge pre-encoded (no demonstrated advantage; not an equivalence of all entangled and classical correlations). Separate J>0 inter-qubit readings, not a channel-free reopening. |
| **Unestablished noise generalization** | 1 | Universal five-bridge noise-independence remains unsupported by the retained coverage |
| **Falsified predictions** | 4 | E=mγ² (wrong: α=2γ⟨n_XY⟩, linear not quadratic); σ_x dephasing moving the surviving \|0+0+⟩ pair to (1,3) (σ_x keeps (0,2)); Bell+⊗Bell+ cross-pairs staying incoherent (the Hamiltonian entangles them); the h ≈ 0.9 field threshold (the sweep's column sat below ¼ through a fixed Ψ) |

---

*This document consolidates predictions from across the R = CΨ² framework.*
*For the proven algebra, see [Core Algebra](historical/CORE_ALGEBRA.md). For the interpretive framework, see [Interpretive Framework](../hypotheses/archive/INTERPRETIVE_FRAMEWORK.md).*
*For the phase boundary analysis, see [Dynamic Fixed Points](../experiments/crossing/DYNAMIC_FIXED_POINTS.md).*
*For weaknesses and honest self-assessment, see [Weaknesses](WEAKNESSES_OPEN_QUESTIONS.md).*
