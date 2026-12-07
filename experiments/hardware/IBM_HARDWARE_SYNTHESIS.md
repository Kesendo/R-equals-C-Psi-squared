<!-- QUARTER-CURRENT -->
# IBM hardware synthesis: finite proxy records and confounded associations

Current reading: the `24,073` calibration records are classified by the
normalized-purity proxy `r=T2/(2*T1)` for a free single-transmon `|+>` model and
the numerical `R*`.  Use below/near/at-or-above `R*`.  The rows do not prove a
phase transition, fold mechanism, or zero fixed point; cross-backend, path, and
date ratios are confounded associations.

<!-- QUARTER-HISTORICAL -->
**Historical record:** the synthesis below preserves measured rows and the
route to the proxy.  Its old regime and causal labels are not current.

# IBM Hardware Synthesis: Theory Meets 24,073 Calibration Records

<!-- Keywords: IBM hardware validation synthesis, r parameter threshold
sharp phase transition, sacrifice zone spatial gradient, permanent
crosser dephasing signature, fold catastrophe one-way crossing,
T2echo vs T2star caveat, 133 qubits 181 days calibration history,
selective DD mutual information gradient, R=CPsi2 hardware proof -->

**Status:** Hardware-observed (synthesis of IBM Torino runs; predictions consistent with single, mostly un-replicated runs, see the per-finding table; r* is a self-consistency classification over 24,073 echo-based records)
**Date:** March 28, 2026
**Authors:** Thomas Wicht, Claude (Anthropic)
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)
**Data sources:**
- [Calibration history](../../data/ibm_history/) (24,073 records, 133 qubits, 181 days)
- [Run 3 palindrome](IBM_RUN3_PALINDROME.md) (March 18, 2026, Q80)
- [Run 1 tomography](IBM_QUANTUM_TOMOGRAPHY.md) (February 9, 2026, Q52)
- [IBM Concentrator](IBM_CONCENTRATOR.md) (March 24, 2026, Q85-Q94)
- [Shadow hunt](../../data/ibm_shadow_march2026/) (March 9, 2026, Q80+Q102)
**Depends on:** [What We Found](../../docs/WHAT_WE_FOUND.md)

---

## Abstract

We applied every testable prediction from the R=CΨ² framework to
IBM Torino quantum hardware data. Five predictions are consistent with
the data (each on a single, mostly un-replicated run, no error bars),
three patterns are newly visible, and four predictions remain
untestable with current data. The strongest result: the r parameter
threshold r* = 0.2128 cleanly separates crossing from non-crossing
qubits across 24,073 calibration records with zero false positives
(the 0.000014 "gap" is the resolution of classifying each record's CΨ
against the crossing equation, not an independently fitted transition
width).

**Critical caveat:** The calibration history uses T2 from Hahn echo,
not T2* from free induction decay. All r values in this document are
r_echo = T2echo/(2T1) unless stated otherwise. Under free decoherence
(the regime the theory describes), r is 1.5-2.5x lower, meaning
significantly more qubits cross the 1/4 boundary than the echo-based
analysis shows.

---

## Background for readers outside quantum computing

A **qubit** is a two-level quantum system. It loses its quantum
properties through two independent processes:
- **T1 (energy relaxation):** how long the qubit retains its energy
  before decaying to the ground state.
- **T2 (dephasing):** how long the qubit retains phase coherence
  (the ability to interfere). Always T2 ≤ 2T1.

**r = T2/(2T1)** measures the balance between these two processes.
At r = 1, dephasing is entirely caused by energy loss. At r << 1,
the qubit loses phase information much faster than energy (pure
dephasing dominates).

**CΨ = C x Ψ** (purity times coherence): a composite measure
of quantum correlation. It combines how pure the qubit's state is
(C = Tr(ρ²)) with how coherent it is (Ψ = L₁/(d−1)). CΨ = 1/4 is the algebraically exact
threshold where the self-referential purity equation R = CΨ² loses
its real solutions. Below 1/4, the qubit has irreversibly left the
quantum regime.

**"Crossing"** means CΨ dropping below 1/4 during free evolution.

---

## 1. The r* threshold is a sharp phase transition

**Prediction:** CΨ crosses 1/4 when r = T2/(2T1) falls below a
critical value r* = 0.2128, derived from the [generalized crossing
equation](IBM_QUANTUM_TOMOGRAPHY.md).

**Data:** 24,073 calibration records, 133 qubits, 181 days.

| r range | Crossing | Not crossing | Crossing rate |
|---------|----------|-------------|---------------|
| 0.000 - 0.150 | 1,369 | 0 | **100.0%** |
| 0.150 - 0.200 | 1,000 | 0 | **100.0%** |
| 0.200 - 0.205 | 77 | 0 | **100.0%** |
| 0.205 - 0.210 | 80 | 0 | **100.0%** |
| 0.210 - 0.2128 | 52 | 2 | **96.3%** |
| 0.2128 - 0.215 | 0 | 63 | **0.0%** |
| 0.215 - 0.220 | 0 | 92 | **0.0%** |
| 0.220 - 0.250 | 0 | 867 | **0.0%** |
| 0.250 - 1.000 | 0 | 20,218 | **0.0%** |

The transition is exact to five decimal places:
- Highest r that crosses: **0.212752**
- Lowest r that does not cross: **0.212766**
- Gap: **0.000014**

This is not a gradual transition. It is a sharp boundary, consistent
with the fold catastrophe predicted by the algebra. Two records near
the boundary (r = 0.210-0.2128) do not cross, likely due to numerical
precision in the CΨ(t) computation.

---

## 2. The fold is one-way and irreversible

**Prediction:** CΨ approaches 1/4 from above, crosses once, and
never returns. The crossing is a fold catastrophe (two real fixed
points merge and vanish).

**Data:** [Run 3](IBM_RUN3_PALINDROME.md) tomography, Q80, 8 delay
points. CΨ = C (purity) x Ψ (coherence), computed from
state tomography (measuring the full quantum state) at each delay.

| t (us) | t/T2* | C | Ψ | CΨ | Distance from 1/4 |
|--------|-------|-------|-------|------|-------------------|
| 0.0 | 0.00 | 0.938 | 0.935 | 0.877 | +0.627 |
| 3.3 | 0.30 | 0.843 | 0.817 | 0.689 | +0.439 |
| 6.6 | 0.60 | 0.761 | 0.701 | 0.534 | +0.284 |
| 9.3 | 0.85 | 0.703 | 0.601 | 0.422 | +0.172 |
| 11.0 | 1.00 | 0.666 | 0.494 | 0.329 | +0.079 |
| 13.2 | 1.20 | 0.644 | 0.449 | 0.289 | +0.039 |
| 19.8 | 1.80 | 0.625 | 0.265 | 0.166 | -0.084 |
| 44.0 | 4.00 | 0.614 | 0.029 | 0.018 | -0.232 |

CΨ starts at 0.877, approaches 0.25 monotonically, crosses between
t = 13.2 and 19.8 us (interpolated: 15.3 us), and decays to near
zero. No return, no oscillation, no recovery. The fold is one-way
on hardware, exactly as predicted.

Using same-day T2* = 17.36 us: predicted crossing at 15.01 us,
measured at 15.29 us. **Deviation: 1.9%.**

---

## 3. Sacrifice zone creates a spatial MI gradient

**Prediction:** Concentrating noise on an edge qubit (sacrifice)
while protecting the interior raises the mutual information the chain
creates. The
information should flow away from the sacrifice qubit.

**Data:** 5-qubit chain Q85(sacrifice)-Q86-Q87-Q88-Q94, three
dynamic decoupling (DD) protocols, mutual information (MI) measured
at 5 time points. DD applies periodic pulses to a qubit to extend
its coherence by canceling slow noise.

Mean MI by pair position:

| DD Protocol | Sac-edge | Near | Center | Far | Gradient |
|-------------|----------|------|--------|-----|----------|
| Selective DD | 0.0111 | 0.0126 | **0.0161** | 0.0139 | **1.26x** |
| Uniform DD | 0.0057 | 0.0088 | 0.0074 | 0.0046 | 0.82x |
| No DD | 0.0129 | 0.0104 | 0.0119 | 0.0102 | 0.79x |

Only selective DD produces a gradient > 1 (MI increases away from
sacrifice qubit). Uniform DD and no DD both show MI decreasing along
the chain (gradient < 1). This is the resonator effect: the sacrifice
qubit acts as a noise absorber, and the protected interior carries
more information.

Total MI (sum over all pairs):

| DD Protocol | Mean total MI | vs Uniform |
|-------------|-------------|------------|
| Selective DD | **0.0537** | **2.02x** |
| No DD | 0.0453 | 1.71x |
| Uniform DD | 0.0265 | 1.00x |

Surprise: no DD beats uniform DD. Applying DD to a bad qubit (Q85,
T2 = 5.2 us) adds gate errors that hurt more than the echo helps.
A gate cost of DD on the bad qubit is the candidate reading (IBM
Concentrator, Interpretation A, not established); it is not a prediction
of the sacrifice-zone formula, a dephasing profile that contains no
gates.

**Long-range correlations (March 29 re-analysis):** The resonator
effect propagates beyond nearest neighbors. Analyzing all 10 qubit
pairs from raw bitstring counts (max MI across 9 measurement bases):

| Pair type | Selective DD | Uniform DD | Ratio | Uni below noise? |
|-----------|-------------|-----------|-------|------------------|
| Nearest-neighbor (4 pairs) | 0.00413 | 0.00212 | 1.95x | 0/4 |
| Next-nearest (3 pairs) | 0.00237 | 0.00117 | 2.02x | **2/3** |
| Long-range (3 pairs) | 0.00372 | 0.00252 | 1.47x | 0/3 |

The standout: pair (2,4), center to far edge, shows 3.71x enhancement
under selective DD. The ratio GROWS from 1.5x at t=1us to 6.7x at
t=5us. Under uniform DD, this pair falls below the noise floor. The
sacrifice zone creates a protected cavity where correlations build
up across the full chain length.

---

## 4. Permanent crossers have a dephasing signature

**Prediction:** The CΨ crossing is controlled by the ratio of pure
dephasing to amplitude damping. Qubits that cross have dephasing-
dominated decoherence.

**Data:** Per-qubit statistics over 181 days.

Dephasing fraction = 1 - r = 1 - T2/(2T1). This is the share of
coherence loss due to pure dephasing (phase noise without energy
loss), as opposed to amplitude damping (energy loss to environment).

| Category | n | Mean T1 (us) | Mean T2 (us) | T1/T2 | r | Dephasing fraction |
|----------|---|-------------|-------------|-------|-------|-------------------|
| Permanent (>50%) | 12 | 187.8 | 55.6 | **3.73** | 0.159 | **84.1%** |
| Occasional (1-50%) | 100 | 181.2 | 147.0 | 1.29 | 0.430 | 57.0% |
| Never (0%) | 21 | 136.1 | 135.7 | 0.96 | 0.596 | 40.4% |

The pattern is clear:
- **Permanent crossers:** T1 is high (long energy lifetime), T2 is
  low (short coherence). Pure dephasing dominates at 84%. These
  qubits lose phase information while retaining energy structure.
- **Never crossers:** T1 and T2 are comparable (T1/T2 ~ 1).
  Amplitude damping and dephasing contribute roughly equally.

The 12 permanent crossers:

| Qubit | r_echo | r/r* | Depth | Cross rate |
|-------|--------|------|-------|------------|
| Q80 | 0.090 | 0.42 | DEEP | 100% |
| Q15 | 0.099 | 0.47 | DEEP | 100% |
| Q71 | 0.101 | 0.47 | DEEP | 99% |
| Q102 | 0.105 | 0.49 | DEEP | 96% |
| Q131 | 0.146 | 0.68 | moderate | 93% |
| Q103 | 0.158 | 0.74 | moderate | 94% |
| Q47 | 0.162 | 0.76 | moderate | 90% |
| Q21 | 0.190 | 0.89 | moderate | 82% |
| Q33 | 0.192 | 0.90 | edge | 81% |
| Q72 | 0.203 | 0.95 | edge | 67% |
| Q98 | 0.209 | 0.98 | edge | 57% |
| Q105 | 0.251 | 1.18 | edge | 57% |

Q105 is instructive: mean r = 0.251 (ABOVE r*), but it crosses
57% of the time because its r fluctuates. When crossing: mean
r = 0.113. When not crossing: mean r = 0.432. The qubit oscillates
between the two regimes, driven by microscopic noise fluctuations
(two-level systems in the substrate, magnetic flux drift).

---

## 5. r is a structural qubit property

**Prediction:** The crossing behavior should be a stable property
of the qubit, not a daily fluctuation.

**Data:** Temporal statistics over 181 days.

| Qubit | Mean r | Std r | CV | Category |
|-------|--------|-------|-----|----------|
| Q80 | 0.090 | 0.020 | 0.22 | Permanent |
| Q15 | 0.099 | 0.020 | 0.20 | Permanent |
| Q88 | 0.541 | 0.121 | 0.22 | Never |
| Q52 | 0.618 | 0.096 | 0.16 | Never |

Coefficient of variation (CV) is 0.16-0.22 for all categories.
The r value fluctuates moderately but stays within its category.
A permanent crosser does not become a non-crosser; a non-crosser
does not spontaneously start crossing. The crossing boundary is a
structural property of each qubit's noise environment.

---

## Critical caveat: T2echo vs T2*

All analyses above use T2 from Hahn echo (IBM calibration default).
The theory predicts crossing during **free decoherence**, which uses
T2* (Ramsey), which is shorter.

Known ratios from direct measurement:
- Q80: T2echo/T2* = 1.55
- Q52: T2echo/T2* = 2.71
- Q102: T2echo/T2* ~ 1.4

Impact on crossing rate:

| Assumed T2echo/T2* | Effective r_echo threshold | Records crossing |
|--------------------|--------------------------|-----------------|
| 1.0 (echo = star) | 0.213 | 2,417 (10.0%) |
| 1.5 (conservative) | 0.319 | 6,854 (28.5%) |
| 2.0 (moderate) | 0.426 | 12,606 (52.4%) |
| 2.5 (aggressive) | 0.532 | 18,222 (75.7%) |

The 12 permanent crossers are the deep crossers that cross even with
the optimistic echo T2. Under free decoherence, the true number of
crossing qubits is likely 3-7x larger.

To resolve this: run Ramsey T2* measurements on all 133 qubits on
the same day. This would give the true r_FID distribution and the
true crossing rate. The Run 3 experience shows this matters: using
stale T2* from 6 days prior gave 61% error; same-day T2* gave 1.9%.

---

## What hardware confirms

| # | Finding | Source | Status |
|---|---------|--------|--------|
| 1 | 1/4 boundary crossing at 1.9% | Run 3, Q80 | **Observed (1 run)** |
| 2 | Sharp r* threshold (precision 0.000014) | 24,073 cal records | **Consistent (24k records, self-classified)** |
| 3 | Fold is one-way, irreversible | Run 3 tomography | **Observed (1 run)** |
| 4 | Selective over uniform DD, 1.4-3.2x Sum-MI | 5-qubit chain | **Observed (1 run)** |
| 5 | Spatial MI gradient under selective DD | 5-qubit chain | **Observed (1 run)** |
| 6 | Permanent crossers: dephasing signature | 181-day history | **Visible** |
| 7 | r is structural (CV ~ 0.20) | 181-day history | **Visible** |
| 8 | 84% pure dephasing in crossers | 181-day history | **Visible** |
| 9 | Fitted edge/interior mean decay ratio ≈1.91x | 5-qubit chain, selective DD | **Protocol-specific observation** |
| 10 | V-Effect: MI enhancement grows with time | 5-qubit chain, selective DD | **Partial** |
| 11 | Resonator propagates beyond neighbors | 10-pair analysis, raw counts | **Visible** |
| 12 | Full palindromic eigenvalue pairing | Requires multi-qubit spectral reconstruction | **Not measured by these runs** |

Finding 9: Fit each pair's five stored `pair_mi` values in the
[selective-DD data](../../data/ibm_sacrifice_zone_march2026/sacrifice_zone_hw_selective_dd_20260324_191523.json)
at t = 1…5 µs by unweighted least squares to MI(t) = A exp(−γt),
with no offset. Average the fitted rates of edge pairs (0,1) and (3,4),
and separately those of interior pairs (1,2) and (2,3). The class means
are approximately 0.2042/µs and 0.1072/µs; their ratio, using unrounded
fits, is **≈1.91x**. The rounded 0.204/µs and 0.107/µs are class
averages, not a common fitted rate for both pairs in each class.
Response fits do not identify a full set of Liouvillian eigenvalue partners.

Finding 10: The MI enhancement ratio (Selective/Uniform) grows from
1-2x at t=1us to 2-4x at t=5us across all pairs. This is a response ratio
for one selective-DD protocol. The neural V-effect is a frequency-bin census
under a different generator and observable, so it neither explains this growth
nor establishes that the hardware protocol creates new correlations. Extending
the hardware description would require MI measurements for all 10 qubit pairs
(including non-adjacent), not just the 4 nearest-neighbor pairs.

## Comparing models and hardware

Each column has its own generator, observables and evidence. An IBM
response-rate ratio does not establish a neural or molecular palindrome;
constructed matrices and molecular calculations are separate model results.

| Prediction | Qubit (IBM) | Neural (WC/C. elegans) | H-Bond | Scope |
|------------|-------------|----------------------|--------|-------------|
| Palindromic pairing | Full eigenvalue pairing not measured | Conditional F36 constructions; full chemical connectome support fails | Two-proton model calculation | Separate algebra and model tests; no cross-domain hardware confirmation |
| Edge/interior response decay | Fitted class-mean ratio **≈1.91x** | No neural 2x law from F36 | Not tested | Specified IBM protocol |
| 1/4 boundary | **1.9% dev**, r* 0.000014 | F36 supplies no neural threshold | 0.46 ps (water model) | IBM observation and separate molecular calculation |
| Sacrifice zone | **2.02x** MI, **3.71x** LR | Not tested | Protein (Tier 4) | Qubit observed (1 run, selective DD) |
| V-Effect census / response | MI enhancement grows with time in the named protocol | Protocol-dependent frequency bins; coupled odd construction fails F36 | Finite generator: 42 frequencies against 12 for the two sides uncoupled; no eigenmode ancestry measured | Distinct response and spectral diagnostics; common mechanism unestablished |
| CΨ oscillation | Qualitative measurement proposal; no committed numeric producer | Not tested | 6 crossings (Zundel) | Proposed measurement (Exp B) |
| GHZ vs W | No supported universal ratio; J=0 pure-dephasing control gives 1.5x | Not applicable | Not applicable | Proposed measurement (Exp A) |
| Long-range MI | **3.71x** (2,4) pair | Not tested | Not tested | Qubit confirmed |

**Evidence types:** Observed IBM entries are hardware measurements;
predicted entries remain proposals for tests. Neural F36/F37
are conditional algebra with constructed computational examples; the
[connectome support test](../substrates/NEURAL_GAMMA_CAVITY.md) is null for the proposed
biological landing. The [neural frequency census](../../docs/neural/V_EFFECT_NEURAL.md)
has an open mechanism. Molecular entries are model calculations. None of
these substitutions extends what the IBM experiments measured.

## What would measure palindromic pairing

**Direct measurement on qubit hardware:** Not performed. Would require
multi-qubit Liouvillian spectroscopy (eigenvalue extraction from process
tomography or Hamiltonian learning).

**The response-rate limit:** The edge/interior fits above do not identify
eigenvalue partners. [Energy Partition](../../hypotheses/ENERGY_PARTITION.md)
explains the quantum range/centre ratio and the effect of discarding zero
roots; neither supplies a theorem assigning all paired modes one decay
rate and all unpaired modes twice that rate.

The [quantum proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md) owns pairing
under its Hamiltonian and dephasing assumptions. The
[neural proof](../../docs/neural/proofs/PROOF_PALINDROME_NEURAL.md) owns F36/F37
under both scalar-diagonal and effective-weight conditions. Its constructed
examples test that algebra, not biological neural circuits or IBM hardware.
The [full connectome support obstruction](../substrates/NEURAL_GAMMA_CAVITY.md) prevents
that model from furnishing a biological example. A molecular-model result
likewise does not substitute for a hardware spectral measurement.

---

The open CΨ-oscillation and GHZ/W comparisons can be turned into IBM
experiments, but the numerical forecasts formerly printed here have no
committed producer. The proposals below therefore specify observables, not
predicted counts or times.

## Proposed IBM experiments

### Experiment A: GHZ vs W decay (3 qubits, proposed)

Prepare GHZ_3 = (|000> + |111>)/sqrt(2) and W_3 = (|100> + |010> +
|001>)/sqrt(3) on a 3-qubit chain. Let each decohere. Measure
coherence (l1-norm of off-diagonal elements) via state tomography at
10 delay points (0 to 100 us).

There is currently no committed producer for the earlier 15 us / 30 us table,
and no supported exact 2x prediction. A separating control already rules out
universality: at J=0 under the repository's local-Z-dephasing convention, the
GHZ off-diagonal has Hamming distance 3 and decays as exp(−6γt), while each W
pair coherence has distance 2 and decays as exp(−4γt). Their normalized 1/e
times therefore obey T_W/T_GHZ = 6/4 = 1.5. Adding amplitude damping and a
device-specific noise model does not preserve a universal exact ratio.

The experiment can still measure the two tomography-derived coherence curves,
but its result must be reported with the actual qubits, delays, coupling,
noise calibration, fit model and uncertainty. Purity and fidelity answer
different questions and must not substitute for the specified coherence
observable.

### Experiment B: CΨ oscillation (3 qubits, proposed)

Prepare Bell pair on Q0-Q1: (|00> + |11>)/sqrt(2). Prepare Q2 in
|+> (coherent bath). Let the system evolve under Heisenberg coupling.
Measure CΨ of the Q0-Q1 pair via partial-trace tomography. A runnable producer
or calibration pass must first set the coupling/noise model, time window and a
sampling grid fine enough for its predicted extrema; the earlier mixture of a
0-10 us grid with an 80 us crossing count was not one executable protocol.

The measurement question is whether CΨ is nonmonotonic and whether it crosses
1/4 under that pre-registered model and grid. A crossing count, period or
settling time is not predicted here until a committed producer and stored
result own those numbers. Observing oscillation would characterize this
multi-qubit protocol; it would not by itself confirm the full Liouvillian
palindrome.

---

## The numbers

- **24,073** calibration records analyzed
- **133** qubits on IBM Torino
- **181** days of continuous data (August 2025 - February 2026)
- **0.000014** precision of r* threshold
- **0** false positives (no crossing above r*)
- **1.9%** deviation from theory (Run 3)
- **2.02x** improvement from selective DD
- **84.1%** pure dephasing in permanent crossers
- **12** permanent crossers (9% of chip)
- **3.73** mean T1/T2 ratio for permanent crossers
- **≈1.91x** edge/interior mean decay-rate ratio from the specified pair-MI fits
- **3.71x** center-to-far-edge MI enhancement under selective DD (non-adjacent pair)

---

## How to read the other IBM documents

- **[IBM Run 3 Palindrome](IBM_RUN3_PALINDROME.md)** - The 1.9%
  validation. T2* drift discovery. Same-day calibration protocol.
- **[IBM Quantum Tomography](IBM_QUANTUM_TOMOGRAPHY.md)** - First
  hardware test. 25-point FID. Three-model error analysis.
  Generalized crossing equation.
- **[IBM Concentrator](IBM_CONCENTRATOR.md)** - Selective DD
  hardware test. 5-qubit chain. Gate count verification.
- **[Calibration history](../../data/ibm_history/README.md)** - 181-day
  dataset. Per-qubit crossing statistics.
