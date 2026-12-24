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
sharp r* threshold, sacrifice zone spatial gradient, permanent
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
four patterns are newly visible, and the full palindromic pairing is not
measured by these runs. The threshold r* = 0.2128 separates
crossing from non-crossing among the 24,073 calibration records
without an exception, as it has to, since both are computed from the
same T1 and T2 (the 0.000014 "gap" is the distance between the two records nearest to the
threshold, not an independently fitted transition width).

**Critical caveat:** The calibration history uses T2 from Hahn echo,
not T2* from free induction decay. All r values in this document are
r_echo = T2echo/(2T1) unless stated otherwise. Under free decoherence
(the regime the theory describes), r is lower by the factor
T2echo/T2*, 1.4 to 2.7 where both were measured, so more records
cross than the echo-based analysis shows.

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
threshold where the self-referential purity equation R = C(Ψ + R)² loses
its real solutions: it has them up to 1/4 and none above.

**"Crossing"**, where this page counts calibration records, means that the
normalized purity 2C − 1 of a free |+⟩ dips below 1/4 on the way to |0⟩.
CΨ itself crosses 1/4 at every ratio of the two times; in Run 3 (section 2) it is CΨ that was
measured to cross.

---

## 1. The r* threshold is sharp

**Prediction:** The normalized purity 2C − 1 dips below 1/4 when
r = T2/(2T1) falls below a critical value r* = 0.2128
([F13](../../docs/ANALYTICAL_FORMULAS.md#f13)).

**Data:** 24,073 calibration records, 133 qubits, 181 days.

| r range | Crossing | Not crossing | Crossing rate |
|---------|----------|-------------|---------------|
| 0.000 - 0.150 | 1,369 | 0 | **100.0%** |
| 0.150 - 0.200 | 839 | 0 | **100.0%** |
| 0.200 - 0.205 | 77 | 0 | **100.0%** |
| 0.205 - 0.210 | 80 | 0 | **100.0%** |
| 0.210 - 0.2128 | 52 | 2 | **96.3%** |
| 0.2128 - 0.215 | 0 | 63 | **0.0%** |
| 0.215 - 0.220 | 0 | 92 | **0.0%** |
| 0.220 - 0.250 | 0 | 867 | **0.0%** |
| 0.250 - 1.000 | 0 | 20,288 | **0.0%** |
| above 1.000 | 0 | 344 | **0.0%** |

The two sides come within 0.000014 of each other:
- Highest r that crosses: **0.212752**
- Lowest r that does not cross: **0.212766**
- Gap: **0.000014**

The threshold is sharp because the model is: whether a record crosses
is decided by its r alone. The gap says how close to r* the chip's
records come. The two records of the
row r = 0.210-0.2128 that do not cross lie between r* = 0.212755 and the
rounded 0.2128. The 344 records with r above 1 break the bound T2 ≤ 2T1,
which the model's qubit has to keep.

---

## 2. Under free decay CΨ crosses 1/4 once

**Prediction:** Under free decay CΨ approaches 1/4 from above, crosses once, and
does not return. The crossing is a fold: above 1/4 the equation
R = C(Ψ + R)² has no real fixed point, and on the way down through 1/4
two of them appear.

**Data:** [Run 3](IBM_RUN3_PALINDROME.md) tomography, Q80, 8 delay
points. CΨ = C (purity) x Ψ (coherence), computed from
state tomography (measuring the full quantum state) at each delay;
t/T2* takes the same-day T2* = 17.36 us.

| t (us) | t/T2* | C | Ψ | CΨ | Distance from 1/4 |
|--------|-------|-------|-------|------|-------------------|
| 0.0 | 0.00 | 0.938 | 0.935 | 0.877 | +0.627 |
| 3.3 | 0.19 | 0.843 | 0.817 | 0.689 | +0.439 |
| 6.6 | 0.38 | 0.761 | 0.701 | 0.533 | +0.283 |
| 9.35 | 0.54 | 0.703 | 0.600 | 0.422 | +0.172 |
| 11.0 | 0.63 | 0.666 | 0.494 | 0.329 | +0.079 |
| 13.2 | 0.76 | 0.644 | 0.449 | 0.289 | +0.039 |
| 19.8 | 1.14 | 0.625 | 0.265 | 0.166 | -0.084 |
| 44.0 | 2.54 | 0.614 | 0.029 | 0.018 | -0.232 |

CΨ starts at 0.877, approaches 0.25 monotonically, crosses between
t = 13.2 and 19.8 us (interpolated: 15.3 us), and decays to near
zero. The record shows no return; two of its samples lie after the crossing.

Using same-day T2* = 17.36 us: predicted crossing at 15.01 us,
measured at 15.29 us. **Deviation: 1.9%.** The measured time is read on a
straight line between the samples at 13.2 and 19.8 us; a cubic spline, the
rule of Run 1, reads 16.1 us (7.2% late), a log-linear line 14.9 us (0.6%
early). The equation's own curve, read on the same straight line, crosses at
15.4 us. The prediction starts from a perfect |+⟩; from the first state as
measured, with CΨ = 0.877, the same equation crosses at 13.9 us, and the
record is 10% late.

---

## 3. Sacrifice zone and the spatial MI gradient

**Prediction:** Concentrating noise on an edge qubit (sacrifice)
while protecting the interior raises the mutual information the chain
creates. The
information should flow away from the sacrifice qubit.

**Data:** 5-qubit chain Q85(sacrifice)-Q86-Q87-Q88-Q94, three
dynamic decoupling (DD) protocols, mutual information (MI) measured
after 2, 4, 6, 8 and 10 Trotter steps, t = 1 to 5 in units of 1/J; how long the
circuits took on the device is not in the files. DD applies periodic pulses to a qubit to extend
its coherence by canceling slow noise.

Mean MI by pair position:

| DD Protocol | Sac-edge | Near | Center | Far | Gradient |
|-------------|----------|------|--------|-----|----------|
| Selective DD | 0.0111 | 0.0126 | **0.0161** | 0.0139 | **1.26x** |
| Uniform DD | 0.0057 | 0.0088 | 0.0074 | 0.0046 | 0.82x |
| No DD | 0.0129 | 0.0104 | 0.0119 | 0.0102 | 0.79x |

The gradient is the far pair over the sacrifice edge. Only selective DD
puts it above 1; under uniform DD and no DD the far pair has less. With
4000 shots per circuit each of these ratios carries a shot noise of 0.1 to
0.2, so the 1.26 lies little more than one noise width above 1: a tendency.
We read it as the resonator effect: the sacrifice qubit acts as a noise
absorber, and the protected interior carries more information. In
between the values do not run evenly: selective and uniform DD peak inside
the chain, no DD zigzags. Two independent qubits would read 0.002 to 0.003
in this table, and the four pairs together 0.009 to 0.010.

Total MI (sum over the four neighbour pairs):

| DD Protocol | Mean total MI | vs Uniform |
|-------------|-------------|------------|
| Selective DD | **0.0537** | **2.02x** |
| No DD | 0.0453 | 1.71x |
| Uniform DD | 0.0265 | 1.00x |

Surprise: no DD beats uniform DD. The candidate reading is a gate cost:
pulses on a bad qubit (Q85, T2 = 5.2 us) add errors that hurt more than
the echo helps (IBM Concentrator, Interpretation A, not established). It is
not a prediction of the sacrifice-zone formula, a dephasing profile that
contains no gates.

**Long-range correlations (March 29 re-analysis):** Beyond nearest
neighbors too, selective DD keeps more than uniform DD; against no DD the three
rows below read 1.33x, 1.12x and 1.34x. Analyzing all 10 qubit
pairs from raw bitstring counts (max MI across 9 measurement bases):

| Pair type | Selective DD | Uniform DD | Ratio | Uni below noise? |
|-----------|-------------|-----------|-------|------------------|
| Nearest-neighbor (4 pairs) | 0.00413 | 0.00212 | 1.95x | 0/4 |
| Next-nearest (3 pairs) | 0.00237 | 0.00118 | 2.01x | **2/3** |
| Long-range (3 pairs) | 0.00372 | 0.00252 | 1.47x | 0/3 |

These values are smaller than those in the first table, which come from
the reconstructed two-qubit states: one basis shows only part of a pair's
mutual information. The two columns compare, the three rows do not: the pairs
(0,2), (1,3), (2,4) and (0,4) were measured in XX, YY and ZZ alone, three
times each, the other six in all nine settings. Two independent qubits would
read 0.0007 here on average, and their mean over the five times stays below 0.0010 in 95 of 100
cases; under uniform DD the pairs (1,3) and (2,4) lie below that.

The standout among the pairs that do not touch: (2,4), center to far
edge, shows 3.71x enhancement under selective DD (its neighbour (3,4)
shows 4.18x). The ratio grows unevenly, 1.5, 3.0, 8.4, 4.8 and 6.7 from t = 1
to t = 5, mostly because the uniform value under it falls, from 0.0015 to
0.0005, into the noise.
The correlations do not build up: summed over all ten pairs they fall from
0.043 at t = 1 to 0.028 at t = 5 under selective DD.

---

## 4. Permanent crossers have a dephasing signature

**Prediction:** Whether the normalized purity 2C − 1 dips below 1/4 is
controlled by the ratio of pure dephasing to amplitude damping. Qubits
that cross in this sense have dephasing-dominated decoherence.

**Data:** Per-qubit statistics over 181 days.

Dephasing fraction = 1 - r = 1 - T2/(2T1). This is the share of
coherence loss due to pure dephasing (phase noise without energy
loss), as opposed to amplitude damping (energy loss to environment).

| Category | n | Mean T1 (us) | Mean T2 (us) | T1/T2 | r | Dephasing fraction |
|----------|---|-------------|-------------|-------|-------|-------------------|
| Permanent (>50%) | 12 | 187.8 | 55.6 | **3.73** | 0.159 | **84.1%** |
| Occasional (1-50%) | 100 | 181.2 | 147.0 | 1.29 | 0.430 | 57.0% |
| Never (0%) | 21 | 136.1 | 135.7 | 0.96 | 0.596 | 40.4% |

T1/T2 is each qubit's mean T1 over its mean T2, averaged over the qubits,
not the ratio of the two columns before it. A record that crosses has r < r*, so its
dephasing fraction is above 78.7% by definition; much of the 84.1% restates that.

The pattern is clear:
- **Permanent crossers:** T2 is low, a mean of 56 us against 145 for the
  other 121 qubits; T1 is much like theirs, 188 us against 173. Pure dephasing dominates at 84%. These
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
57% of the time because its r moved. When crossing: mean
r = 0.113. When not crossing: mean r = 0.432. It is no oscillation: the
mean is 0.118 over the first 90 days and 0.382 over the rest, and on the
last 62 days it does not cross at all. The calibration table does not say
what moved it.

---

## 5. The mean of r belongs to the qubit, and mostly the side of r* too

**Prediction:** The crossing behavior should be a stable property
of the qubit, not a daily fluctuation.

**Data:** Temporal statistics over 181 days.

| Qubit | Mean r | Std r | CV | Category |
|-------|--------|-------|-----|----------|
| Q80 | 0.090 | 0.020 | 0.22 | Permanent |
| Q15 | 0.099 | 0.020 | 0.20 | Permanent |
| Q88 | 0.541 | 0.121 | 0.22 | Never |
| Q52 | 0.618 | 0.096 | 0.16 | Never |

The coefficient of variation (CV) is 0.16-0.22 for these four; over the
101 qubits without a record above r = 1 it runs from 0.07 to 0.73, with a
median of 0.18. The mean of r runs from 0.09 to 0.64 over the same qubits
and tells them apart. The side of r* mostly does so too: 4 of the 133
qubits are below it and 113 above it on at least 95% of the days, and 16
lie between. It is not fixed, though: 2 qubits cross on every day, 21 on
none, and the other 110 do both at least once.

---

## Critical caveat: T2echo vs T2*

All analyses above use T2 from Hahn echo (IBM calibration default).
The theory predicts crossing during **free decoherence**, which uses
T2* (Ramsey), which is shorter.

Known ratios from direct measurement ([Run 3](IBM_RUN3_PALINDROME.md)):
- Q80: T2echo/T2* = 2.45 on March 12 (the echo from March 9), 1.42 on March 18
- Q52: T2echo/T2* = 2.71 on February 9
- Q102: T2echo/T2* = 2.14 on March 12 (the echo from March 9)

Impact on crossing rate:

| Assumed T2echo/T2* | Effective r_echo threshold | Records crossing |
|--------------------|--------------------------|-----------------|
| 1.0 (echo = star) | 0.213 | 2,417 (10.0%) |
| 1.5 (conservative) | 0.319 | 6,854 (28.5%) |
| 2.0 (moderate) | 0.426 | 12,602 (52.3%) |
| 2.5 (aggressive) | 0.532 | 18,220 (75.7%) |

The 12 permanent crossers cross on more than half of the days even with
the optimistic echo T2. If one ratio between 1.5 and 2.5 held for every
qubit, 2.8 to 7.5 times as many records would cross; the ratios above
differ too much from day to day to say how many do.

To resolve this: run Ramsey T2* measurements on all 133 qubits on
the same day. This would give the true r_FID distribution and the
true crossing rate. The Run 3 experience shows this matters: using
stale T2* from 6 days prior gave 61% error; same-day T2* gave 1.9% for a perfect |+⟩
and 10% for the start as measured.

---

## What hardware confirms

| # | Finding | Source | Status |
|---|---------|--------|--------|
| 1 | CΨ crosses 1/4, 1.9% after the equation's time for a perfect \|+⟩, 10% for the start as measured | Run 3, Q80 | **Observed (1 run)** |
| 2 | Sharp r* threshold (nearest records 0.000014 apart) | 24,073 cal records | **Consistent (24k records, self-classified)** |
| 3 | No return after the crossing under free decay | Run 3 tomography | **Observed (1 run, two samples after it)** |
| 4 | Selective over uniform DD, 1.4-3.2x Sum-MI | 5-qubit chain | **Observed (1 run)** |
| 5 | Spatial MI gradient under selective DD | 5-qubit chain | **Tendency (1 run, little more than its shot noise)** |
| 6 | Permanent crossers: dephasing signature | 181-day history | **Visible** |
| 7 | The mean of r belongs to the qubit (median CV 0.18) | 181-day history | **Visible** |
| 8 | 84% pure dephasing in crossers | 181-day history | **Visible (above 78.7% by definition when they cross)** |
| 9 | Fitted edge/interior mean decay ratio ≈1.91x | 5-qubit chain, selective DD | **Not resolved (within its shot noise)** |
| 10 | V-Effect: MI enhancement grows with time | 5-qubit chain, selective DD | **Partial** |
| 11 | Selective over uniform DD beyond neighbors, 1.5-2.0x | 10-pair analysis, raw counts | **Observed (1 run)** |
| 12 | Full palindromic eigenvalue pairing | Requires multi-qubit spectral reconstruction | **Not measured by these runs** |

Finding 9: Fit each pair's five stored `pair_mi` values in the
[selective-DD data](../../data/ibm_sacrifice_zone_march2026/sacrifice_zone_hw_selective_dd_20260324_191523.json)
at t = 1…5 (in 1/J) by unweighted least squares to MI(t) = A exp(−γt),
with no offset. Average the fitted rates of edge pairs (0,1) and (3,4),
and separately those of interior pairs (1,2) and (2,3). The class means
are approximately 0.2042 J and 0.1072 J; their ratio, using unrounded
fits, is **≈1.91x**. The rounded 0.204 J and 0.107 J are class
averages, not a common fitted rate for both pairs in each class.
With the counts redrawn at their shot noise the ratio falls between 0.9 and 3.4 in two
thirds of the cases and below 1 in one of five.
Response fits do not identify a full set of Liouvillian eigenvalue partners.

Finding 10: The MI enhancement ratio (Selective/Uniform) of the four
neighbour pairs grows from 0.8-2.3x at t = 1 to 2.0-3.7x at t = 5. Both totals fall; the
uniform one falls faster, from 0.0475 to 0.0131, close to the 0.009 to 0.010 of independent qubits. This is a response ratio
for one selective-DD protocol. The neural V-effect is a frequency-bin census
under a different generator and observable, so it neither explains this growth
nor establishes that the hardware protocol creates new correlations. All ten
pairs of the same run are read from the raw counts in section 3.

## Comparing models and hardware

Each column has its own generator, observables and evidence. An IBM
response-rate ratio does not establish a neural or molecular palindrome;
constructed matrices and molecular calculations are separate model results.

| Prediction | Qubit (IBM) | Neural (WC/C. elegans) | H-Bond | Scope |
|------------|-------------|----------------------|--------|-------------|
| Palindromic pairing | Full eigenvalue pairing not measured | Conditional F36 constructions; full chemical connectome support fails | Two-proton model calculation | Separate algebra and model tests; no cross-domain hardware confirmation |
| Edge/interior response decay | Fitted class-mean ratio ≈1.91x, within its shot noise | No neural 2x law from F36 | Not tested | Specified IBM protocol |
| 1/4 boundary | **1.9%** late for a perfect \|+⟩, 10% for the start as measured | F36 supplies no neural threshold | 0.46 ps (water model) | IBM observation and separate molecular calculation |
| Sacrifice zone | **2.02x** MI against uniform DD | Not tested | Protein (Tier 4) | Qubit observed (1 run, selective DD) |
| V-Effect census / response | MI enhancement grows with time in the named protocol | Protocol-dependent frequency bins; coupled odd construction fails F36 | Finite generator: 42 frequencies against 12 for the two sides uncoupled; no eigenmode ancestry measured | Distinct response and spectral diagnostics; common mechanism unestablished |
| CΨ oscillation | Qualitative measurement proposal; no committed numeric producer | Not tested | Withheld, the Zundel coupling is [open](../../docs/water/PROTON_WIRE_CROSSING.md#open) | Proposed measurement (Exp B) |
| GHZ vs W | No supported universal ratio; J=0 pure-dephasing control gives 1.5x | Not applicable | Not applicable | Proposed measurement (Exp A) |
| Non-adjacent MI | **1.47x** against uniform DD over the three long-range pairs | Not tested | Not tested | Qubit observed (1 run) |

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
- **181** days in a row (August 2025 - February 2026), 11 of them repeating the day before
- **0.000014** between the two records nearest to r*
- **0** records that cross above r* (both come from the same T1 and T2)
- **1.9%** deviation from theory (Run 3, crossing read on a straight line,
  theory started from a perfect |+⟩)
- **2.02x** the total MI of uniform DD under selective DD (1.18x that of no DD)
- **84.1%** pure dephasing in permanent crossers
- **12** permanent crossers (9% of chip)
- **3.73** mean T1/T2 ratio for permanent crossers
- **≈1.91x** edge/interior mean decay-rate ratio from the specified pair-MI fits, within its shot noise

---

## How to read the other IBM documents

- **[IBM Run 3 Palindrome](IBM_RUN3_PALINDROME.md)** - The crossing on Q80
  beside the equation. T2* drift. Same-day calibration protocol.
- **[IBM Quantum Tomography](IBM_QUANTUM_TOMOGRAPHY.md)** - First
  hardware test. 25-point FID. Three-model error analysis.
  Generalized crossing equation.
- **[IBM Concentrator](IBM_CONCENTRATOR.md)** - Selective DD
  hardware test. 5-qubit chain. Gate count verification.
- **[Calibration history](../../data/ibm_history/README.md)** - 181-day
  dataset. Per-qubit crossing statistics.
