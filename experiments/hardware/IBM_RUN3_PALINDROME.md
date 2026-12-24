# IBM Hardware Run 3: CΨ Crosses 1/4 on Qubit 80, Near the Time the Equation Gives

<!-- Keywords: IBM quantum hardware validation, CΨ quarter boundary measurement,
qubit decoherence crossing, T2 star dephasing measurement, ibm_torino quantum
tomography, single-qubit quarter crossing hardware test, quantum state purity crossing,
single qubit coherence boundary, superconducting qubit T2 drift, open quantum
system experimental validation, R=CPsi2 IBM experiment -->

**Status:** Measured, one run: 1.9% after the time the equation gives for a perfect |+⟩ with the same-day T2*, 10% after its time for the start as measured
**Date:** March 18, 2026
**Backend:** ibm_torino (Heron r1), Qubit 80
**QPU time used:** ~2.8 min total (tomography + Ramsey)
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)
**Name:** the file keeps the run's March name, from the week the ¼ crossing was
filed as the palindrome's hardware test; the registry entry
`cpsi_quarter_crossing_torino_q80_mar2026` and its citers use it. What the run
did and did not test of the palindrome is under
[Connection to the Palindrome](#connection-to-the-palindrome).

---

## Abstract

We measure the CΨ = 1/4 crossing on IBM quantum hardware. The
product CΨ = Tr(ρ²) × L₁/(d−1), where Tr(ρ²) is the state purity and L₁
is the l1-norm of coherence, falls from near 1 to 0 during free decoherence and
passes 1/4 on the way; the single-qubit equation below says when. The value 1/4 is the discriminant zero
of the self-referential purity recursion and corresponds to the cusp of the
Mandelbrot main cardioid.

On IBM Torino (Qubit 80), 8-point state tomography measures the crossing at
t* = 15.29 μs. The theoretical prediction using same-day Ramsey T2* = 17.36 μs
gives t* = 15.01 μs for a perfect |+⟩. **Deviation: 1.9%.** For the start as measured
the same equation gives 13.9 μs, and the record is 10% late. Most of an initial 61% deviation
came from a T2* value six days old; the same-day one is 58% higher. Same-day calibration is essential.

This is the first measurement of the CΨ = 1/4 boundary with a same-day Ramsey
T2*; the [February run on q52](IBM_QUANTUM_TOMOGRAPHY.md) had come out 9.1%
above its prediction (registry entry `cpsi_quarter_crossing_torino_feb2026`), read with a
cubic spline, by which this run comes out 7.2% late.

---

## Background: What CΨ = 1/4 Is

A qubit under free decoherence loses its phase coherence on the timescale
T2*: the off-diagonal elements of the density matrix decay as exp(−t/T2*)
(in the repo's rate form the coherence decays as e^(−2γt) with
2γ = 1/T2* its total rate, T1's share 1/(2T1) included; the pure-dephasing
γ* of [IBM_ABSORPTION_THEOREM](IBM_ABSORPTION_THEOREM.md) subtracts that
share; both predictions below reproduce exactly under this
convention with the T1 population term, committed check
[ibm_run3_crossing_check.py](../../simulations/hardware/ibm_run3_crossing_check.py)).
The product
CΨ = Tr(ρ²) × L₁/(d−1) combines purity (how mixed the state is) with coherence
(how much phase information remains). It starts above 1/4 for any state with
sufficient coherence and decays below 1/4 at a crossing time t* determined by
the start and the decoherence parameters.

The value 1/4 is not arbitrary. It is the discriminant zero of the quadratic
fixed-point equation R = C(Ψ+R)², which arises from the self-referential
structure of purity under decoherence. Below 1/4: the system has a classical
attractor (real fixed points). Above 1/4: no classical attractor exists
(complex fixed points). The crossing is where quantum behavior gives way to
classical convergence.

For full derivation: [Uniqueness Proof](../../docs/proofs/UNIQUENESS_PROOF.md).

---

## The Experiment

8-point single-qubit state tomography on Q80 of ibm_torino (Heron r1,
133 qubits). Q80 was selected as a "permanent crosser": on each of 181 days of
calibration data its echo T2/(2T1) lies between 0.05 and 0.20, below the
R* = 0.2128 under which the normalized purity 2C − 1 of a free |+⟩ dips below 1/4
([F13](../../docs/ANALYTICAL_FORMULAS.md#f13)).

Tomography delays were clustered around the predicted crossing time to
maximize resolution near CΨ = 1/4. The first prediction, 9.47 μs, was locked before the
hardware run; the second, 15.01 μs, was computed after it from the same-day T2*.

---

## The Prediction (locked before hardware run)

```
T1 (calibration):         159.0 μs
T2* (Ramsey, March 12):    11.0 μs    ← 6 days old
r = T2*/T1 = 0.069

Predicted crossing: t* = 9.47 μs
```

With the calibration of the day itself, T1 = 143.1 μs, it stays 9.47 μs.

## The Initial Result: 61% Deviation

```
Measured crossing: t* = 15.29 μs
Deviation from prediction: 61.5%
```

This large deviation prompted immediate investigation.

## The Resolution: T2* Had Drifted

A same-day Ramsey measurement (stamped five minutes after the crossing run) revealed
the problem: T2* had increased 58% in 6 days.

| Date | T2* (Ramsey) | Change |
|------|-------------|--------|
| March 12 | 11.0 ± 4.1 μs | baseline |
| **March 18** | **17.36 μs** | **+58%** |

The March 12 fit is loose, so this change alone is about one and a half times its error.
On Q102, measured in the same two runs, T2* rose by 71%, five times its error. Such
fluctuations are normal for superconducting qubits and commonly put down to two-level
system (TLS) defects and flux noise; the cause was not measured here. Most of the
deviation was the stale input parameter.

## Corrected Prediction: 1.9% Deviation

```
T1 (day-of):               143.1 μs
T2* (same-day Ramsey):      17.36 μs
r = T2*/T1 = 0.121

Predicted crossing: t* = 15.01 μs
Measured crossing:  t* = 15.29 μs
Deviation:          0.28 μs = 1.9%
```

**With the same-day T2* the equation's crossing and the record's lie 1.9% apart.**
How sharp that number is depends on how the gap between two samples is read. 15.29 μs
is the straight line between the samples at 13.2 and 19.8 μs. A cubic spline through
the eight points, the rule of the February run, gives 16.1 μs (7.2% late), a log-linear
line 14.9 μs (0.6% early). The equation's own curve, sampled at the same delays and read
with the same straight line, crosses at 15.4 μs, so read alike the record is 1.0% early.
Shot noise alone moves the straight-line reading by about 2%, and the prediction moves in
step with T2*, whose Ramsey fit came without an error bar.
So the run does not test the equation to 1.9%.

The number also depends on the start. 15.01 μs belongs to a perfect |+⟩, with CΨ(0) = 1;
the record starts at 0.877. The predicted columns of the table below are scaled to that
start, and the one for the same-day T2* passes ¼ at 13.3 μs. The first state as measured,
carried forward with the same two times, passes it at 13.9 μs. Against these the record is
15% and 10% late, or 15% and 8% with the curves read on the same line. The lateness sits in
the populations, which moved toward |0⟩ faster than T1 = 143.1 μs gives
([Model Comparison](#model-comparison)): with the ⟨Z⟩ as measured and the equation's coherence
from the measured start, the straight line between the same two delays reads 15.35 μs. Fitted
alone, ⟨Z⟩ levels off at 0.52 with a time of 16 μs, where the equation lets it relax to |0⟩.

---

## Full Data Table

| t (μs) | t/T2* | CΨ measured | CΨ predicted (T2*=17.4) | CΨ predicted (T2*=11) |
|--------|-------|-------------|------------------------|-----------------------|
| 0.0 | 0.00 | 0.877 | 0.877 | 0.877 |
| 3.3 | 0.19 | 0.689 | 0.611 | 0.503 |
| 6.6 | 0.38 | 0.533 | 0.441 | 0.314 |
| 9.35 | 0.54 | 0.422 | 0.344 | 0.222 |
| 11.0 | 0.63 | 0.329 | 0.299 | 0.184 |
| 13.2 | 0.76 | 0.289 | 0.251 | 0.145 |
| 19.8 | 1.14 | 0.166 | 0.157 | 0.076 |
| 44.0 | 2.54 | 0.018 | 0.037 | 0.009 |

(t/T2* uses same-day T2* = 17.36 μs.)

## Model Comparison

| Model | MAE | Notes |
|-------|-----|-------|
| T2* = 17.4 μs (same-day Ramsey) | 0.043 | A priori |
| T2* = 20.2 μs (fitted from CΨ data) | 0.026 | Best post-hoc fit |
| T2* = 11.0 μs (stale, March 12) | 0.124 | 3× worse than same-day |
| T2echo = 27 μs (IBM calibration) | 0.053 | Close to same-day |

The curves are scaled to the first sample, with T1 = 143.1 μs. The table does not tell T2*
from T2echo: the echo calibration of the day itself, 24.7 μs, gives 0.037. A longer T2 makes
up for the populations: ⟨Z⟩ reads 0.42 at 19.8 μs, where T1 = 143.1 μs carries the first sample
to 0.16. The coherence tells them apart. |ρ₀₁| alone fits T2* = 16.9 ± 1.2 μs, the Ramsey value and neither echo value.

---

## What This Shows

### 1. The crossing comes near the time the equation gives

The single-qubit crossing equation ([F24](../../docs/ANALYTICAL_FORMULAS.md)):

```
[1 − b^r + b^(2r)/2 + b²/2] × b = 1/4
where b = exp(−t/T2*), r = T2*/T1
```

puts the crossing at 15.01 μs with same-day parameters. It is the
single-qubit Lindblad solution with T1 and T2*, purity times coherence for
|+⟩, written out in the committed check
[ibm_run3_crossing_check.py](../../simulations/hardware/ibm_run3_crossing_check.py); the
1/4 it crosses is the fold of the
[Uniqueness Proof](../../docs/proofs/UNIQUENESS_PROOF.md). The run comes 1.9% after
that closed form, or 10% when it starts from the state as measured, with the dephasing
rate as input. The fold itself is algebra, which a crossing does not test.

### 2. T2* (not T2echo) is the correct timescale

IBM's calibration T2 (Hahn echo) removes low-frequency noise components
that are present during free evolution. For free decoherence (no echo
pulses), T2* is the relevant timescale. The coherence of this run confirms it:
alone it fits 16.9 ± 1.2 μs, against 17.4 from Ramsey and 24.7 from that day's echo.

### 3. T2* fluctuates; the theory does not

The 58% T2* drift in 6 days is not a problem with the theory. Most of the 61%
initial deviation was stale input data: with the same-day measurement it is 1.9%
for a perfect |+⟩ and 10% for the start as measured.

As stated during the experiment: *"If it deviates, it's the hardware, not
the math."*

### 4. The crossing is measured, not simulated

Q80 crosses CΨ = 1/4 at t ≈ 15.3 μs under free decoherence. This is not
a numerical artifact, a fitting trick, or a simulation result. It is a
directly measured crossing on production quantum hardware.

---

## T2* Drift: A Cautionary Dataset

| Qubit | Date | T2* (Ramsey) | T2 (echo) | T2/T2* ratio |
|-------|------|-------------|-----------|-------------|
| Q52 | Feb 9 | 110 μs (fit) | 298 μs | 2.7 |
| Q80 | Mar 12 | 11.0 μs | 27 μs | 2.45 |
| Q102 | Mar 12 | 15.4 μs | 33 μs | 2.14 |
| **Q80** | **Mar 18** | **17.4 μs** | **24.7 μs** | **1.42** |
| Q102 | Mar 18 | 26.4 μs | - | - |

The two echo values beside March 12 are IBM's calibration as the files of March 9 carry it.
T2* fluctuates 58% (Q80) and 71% (Q102) over 6 days. The T2/T2* ratio
is not constant (1.42 to 2.7), meaning T2echo cannot be used as a proxy
for T2*. Same-day Ramsey measurement is essential for any experiment that
depends on the free decoherence rate.

---

## The Three Hardware Runs

| Run | Date | Qubit | T2* used | t* predicted | t* measured | Deviation |
|-----|------|-------|----------|-------------|------------|-----------|
| 1 | Feb 9 | Q52 | 110.7 μs (fit) | - | 114.7 μs | 9.1% (the same fitted T2* on both sides) |
| 2 | Mar 9+12 | Q80,102 | - | - | - | Ramsey + shadow only |
| 3 | **Mar 18** | **Q80** | **17.4 μs** | **15.01 μs** | **15.29 μs** | **1.9%** |

In the last row the prediction is the one recomputed after the run with the same-day T2*;
the locked one, 9.47 μs, was missed by 61.5%.

---

## Connection to the Palindrome

The palindrome ([Mirror Symmetry Proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md))
pairs the eigenvalues of an N-qubit Liouvillian around −Σγ: λ + λ' = −2Σγ. At
N = 1 under Z-dephasing the Liouvillian has two eigenvalues at 0 and two at
−2γ, the centre is −γ, and the pairing is 0 ↔ −2γ, the two populations with the
two coherences. The crossing equation above takes the coherence's total
rate 1/T2* as its input (the first paragraph's 2γ, T1's share included); it does not use the pairing, and the rate is what the
same-day Ramsey measured. So this run shows CΨ passing 1/4 near the time the
single-qubit closed form gives with the measured coherence rate fed in. It does not measure
the multi-qubit spectral mirror the proof verifies at N = 2 to 8
([Incompleteness Proof, §1](../../docs/proofs/INCOMPLETENESS_PROOF.md); the
registry entry `cpsi_quarter_crossing_torino_q80_mar2026` in
[confirmations.py](../../simulations/framework/confirmations.py) names the 1/4
fold and a closed-form CΨ(t) as its primitives, not the palindrome).

The palindrome's own hardware readings came later, on more than one qubit,
each a registered confirmation:

- the price pair, the pair-sum of coherence decay rates Γ(D) + Γ(D̄) on a
  3-qubit line (T1 included, so not an exact F1-centre measurement),
  Marrakesh, July 2026
  ([The Price Pair](PRICE_PAIR_HARDWARE_PREDICTION.md), entry
  `price_pair_locality_marrakesh_july2026`);
- the site-resolved rate, the F1 centre read per site, Kingston, July 2026,
  the A-sign confirming the site resolution rather than the magnitude
  ([Concentrator Reloaded](IBM_CONCENTRATOR_RELOADED.md), entry
  `concentrator_site_contrast_kingston_july2026`).

What this run shares with them is the rate. A single qubit's coherence decays
at the floor the Absorption Theorem sets, Re(λ) = −2γ⟨n_XY⟩ with ⟨n_XY⟩ = 1;
on the February q52 data the two fits of that one decay agree at ratio 1.03,
the consistency a single qubit can give
([Absorption Theorem on IBM Hardware](IBM_ABSORPTION_THEOREM.md)). And the T2*
drift measured here, 58% in six days, is the kind of γ variation that
[γ as Signal](../gamma/GAMMA_AS_SIGNAL.md) studies as a signal (its Test 2,
time-varying γ), in Tier 2 simulations at N = 5.

---

## Reproducibility

| Script | Purpose | Location |
|--------|---------|----------|
| run_palindrome_validation.py | Experiment execution | AIEvolution/experiments/ibm_quantum_tomography/ |
| generate_predictions.py | Locked predictions (pre-run) | same directory |
| palindrome_predictions.json | Locked CΨ trajectory | results/ |
| palindrome_ibm_torino_20260318_191348.json | Raw hardware data | results/ |
| palindrome_validation_ibm_torino.png | Comparison plot | results/ |
| ramsey_t2star_20260318_191857/ | Same-day T2* Ramsey | results/ |

The predictions, the hardware data and both Ramsey runs are in
[data/ibm_run3_march2026](../../data/ibm_run3_march2026/README.md).

---

## References

- [Mirror Symmetry Proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md): the N-qubit theorem; this run measures its N = 1 rate, not its pairing (see [Connection to the Palindrome](#connection-to-the-palindrome))
- [Uniqueness Proof](../../docs/proofs/UNIQUENESS_PROOF.md): why 1/4 is the only boundary
- [γ as Signal](../gamma/GAMMA_AS_SIGNAL.md): T2* variation as information channel
- [Crossing Taxonomy](../crossing/CROSSING_TAXONOMY.md): Type A/B/C classification of the crossing
- [Boundary Navigation](../crossing/BOUNDARY_NAVIGATION.md): θ compass for the 1/4 transition
