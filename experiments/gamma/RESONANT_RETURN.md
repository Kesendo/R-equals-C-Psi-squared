# Resonant Return: A One-Line Spatial-γ Formula (139–360× vs V-shape at N=5–9, 68× at N=15, peaks read every 0.5 time units, Heisenberg chain)

<!-- CROSSING-CURRENT -->

<!-- Keywords: sacrifice zone dephasing optimization, spatial gamma profile formula,
edge qubit noise concentration, SVD response matrix observables against site rates,
ratio to a V-shaped profile, ENAQT environment-assisted quantum transport,
spatial dephasing profile optimization, formula and numerical optimizers,
single qubit sacrifice all noise one edge, R=CPsi2 resonant return experiment -->

<!-- STAGE 0 SWEEP RECORD (for the ratio to the V-shape and the optimizer comparison of Test 8)
Hits: docs/CAUGHT_ERRORS.md, entries of 2026-12-25 (the bridge page) and 2027-01-01 (the ENAQT literature), both
naming this ratio's reading grid, sums or search box as open; experiments/gamma/GAMMA_AS_SIGNAL.md, Test 1 (this
V-shape is the loudest of the eight structured profiles there); experiments/gamma/GAMMA_CONTROL.md (arms of different
sums of rates compared once before; another V-shape, start and observable);
experiments/gamma/RECEIVER_VS_GAMMA_SACRIFICE.md (a coarse reading grid missing a peak, for other starts);
simulations/gamma/centre_light_end_to_end.py (the fine reading held against the profile mode, for the light in
the middle and the end-to-end MI); experiments/hardware/CONCENTRATOR_AB_MECHANISM_TEST.md, Downgrades 2 (the ratio
is a transport figure) and 3 (the formula is the corner of an optimization at a fixed sum);
compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs, arcs outbound_label_adapters (the label of this ratio),
one_word_two_objects (two V-shapes of opposite orientation) and compressed_density_laws
(this page's LP sketch named as the undischarged precedent of an extreme-profile
reduction);
experiments/dynamics/J_BLIND_RECEIVER_CLASSES.md, Class 3 (why equal rates leave |+> untouched by Heisenberg bonds,
and the rule for a pair of letters at one bond).
Adjacency: this page's baseline and the V-shape of GAMMA_AS_SIGNAL.md are the same profile; that page states its
larger sum of rates, and the two pages do not cite each other on it.
experiments/gamma/RECEIVER_VS_GAMMA_SACRIFICE.md joins |+> as a Class 3 start of J_BLIND_RECEIVER_CLASSES.md with
this page's Test 8; experiments/dynamics/MEDIATOR_NOISE_GATE_LEVEL_THREE.md ("Grid conventions exist but drift")
quotes this page's metric note on its reading grid.
Searched for a reading of this ratio on a finer grid, at equal sums or outside the optimizer's box, without a hit:
docs/ANALYTICAL_FORMULAS.md, docs/proofs/, docs/GLOSSARY.md, hypotheses/, reflections/, review/, recovered/,
fw.Confirmations, the Claim graph in compute/RCPsiSquared.Core/, the witnesses in compute/RCPsiSquared.Diagnostics/,
compute/MirrorWorld/. -->

**Status:** Analytical formula discovered. Concentrate all noise on one edge qubit, protect the rest. From |+⟩⊗N the profile creates a peak Sum-MI of 0.230 (N=5), 0.434 (N=7), 0.658 (N=9), 0.901 (N=11), 1.151 (N=13), 1.407 (N=15) in simulation (C#, ε=0.0001, N=7 at ε=0; at the practical floor ε=0.001: 0.219, 0.408, 0.619, 0.843, 1.072, 1.309). Against the V-shape, read every 0.5 time units, that is 360×, 180×, 139×, 97×, 105×, 68× (at ε=0.001: 342×, 169×, 131×, 91×, 97.5×, 63.5×); the ratio moves with the reading grid and with the V-shape's sum and step, see [what the ratio to the V-shape depends on](#what-the-ratio-to-the-v-shape-depends-on). On hardware a different comparison, selective over uniform DD, gave 1.4-3.2× (avg 2.0×, see IBM_CONCENTRATOR). The numerical optimizers stopped below the formula: [the optimizers and the formula](#the-optimizers-and-the-formula). [Beside the ENAQT literature](#beside-the-enaqt-literature).
**Label note (2026-07-05):** the 139-360× figure is **peak created summed nearest-neighbour MI** (the optimizer's figure of merit), a TRANSPORT metric, not a coherence-lifetime or "protection" number, none of which was computed here. "Protect the rest" is the design intent (mode-level, by the Absorption Theorem), not a measured lifetime; a perfect protector keeps the interior a product state and creates ZERO MI, so transport and protection pull opposite ways at the extremes. See [the Concentrator A-vs-B Mechanism Test](../hardware/CONCENTRATOR_AB_MECHANISM_TEST.md), Downgrade 2.
**Date:** March 24, 2026 (formula discovery)
**Authors:** Thomas Wicht, Claude (Anthropic)
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)
**Scripts:** [resonant_return.py](../../simulations/resonant_return.py), [v2](../../simulations/resonant_return_v2.py), [v3](../../simulations/resonant_return_v3.py), [v3 N=7 deep](../../simulations/resonant_return_v3_n7_deep.py), [v4 DE](../../simulations/resonant_return_v4_global.py), [sacrifice_zone_ratio.py](../../simulations/gamma/sacrifice_zone_ratio.py) (the ratio's conditions and the optimizer's box)
**Data:** [resonant_return.txt](../../simulations/results/resonant_return.txt), [v2](../../simulations/results/resonant_return_v2.txt), [v3](../../simulations/results/resonant_return_v3.txt), [v4 DE](../../simulations/results/resonant_return_v4_global.txt); Test 7/8 + derivation sweeps: [formula_scaling.txt](../../simulations/results/formula_scaling.txt), [breathing_bridge_test.txt](../../simulations/results/breathing_bridge_test.txt), [v3 N=7 deep](../../simulations/results/resonant_return_v3_n7_deep.txt), [n15_eps0.txt](../../simulations/results/n15_eps0.txt), [formula_scaling_n15.txt](../../simulations/results/formula_scaling_n15.txt); the ratio's conditions: [sacrifice_zone_ratio.txt](../../simulations/results/sacrifice_zone_ratio.txt), [sacrifice_zone_ratio_de.txt](../../simulations/results/sacrifice_zone_ratio_de.txt)
**Hypothesis:** [Resonant Return](../../hypotheses/RESONANT_RETURN.md)

---

## What this document is about

Imagine a chain of quantum particles trying to share information
with each other. Every particle is exposed to noise from the
environment: random disturbances that destroy quantum information.
The first idea is to fight noise everywhere equally: give every particle
the same protection.

This document describes the discovery of a different strategy. Instead
of fighting noise everywhere, you sacrifice one particle at the end of
the chain. You let it absorb all the noise. You let it die. And you
use the noise budget you saved to protect every other particle almost
perfectly.

The result, in simulation, for a chain that starts with every qubit in
|+⟩: lit this way it creates a peak Sum-MI, the mutual information of its
neighbour pairs added up, of 0.23 to 0.66 bits at N=5-9, where the same
noise on every site creates none. Against a hand-designed
V-shaped profile that is 139-360× as Test 8 reads it (68× at N=15),
a ratio that moves with that profile's sum and step and with
how finely the peak is read. And the formula that achieves it is one line:

> *Concentrate all noise on one edge qubit. Protect the rest.*

At N=7 the formula's profile is evaluated in 3 seconds. The numerical
optimizers ran for 34 and 90 minutes there and stopped below it.

If you want to skip the discovery story and go straight to the formula,
see [Test 8](#test-8-the-analytical-formula-work-pc-n5--c-validation-n579).
If you want to understand *why* the formula works, read the
[Signal Engineering Derivation](#signal-engineering-derivation-of-the-formula).
If you want to see how we got here, from wrong guesses through
increasingly right ones, read the tests in order: they document the
full path from first idea to final formula.

---

## Results

**Metric note:** Sum-MI = sum of mutual information between all adjacent
qubit pairs. Two measurement conventions are used below: "Sum_MI@5"
(measured at fixed time t=5.0, used in early tests) and "Peak Sum_MI"
(maximum over all t > 0, used in later tests with C# backend). Peak
values are always higher. The `profile` mode of the C# backend reads the
Sum-MI every 0.5 time units up to t=20, and its peak is the largest of those
readings.
Improvement factors (Nx vs V-shape) use the same convention within each
comparison. Initial state: |+⟩⊗N except
where noted (Bell state for Test 2/6).

Before the tests: a note on what "V-shape" means here. The baseline
profile is edges-hot, center-cold: [0.070, 0.060, 0.050, 0.060, 0.070]
at N=5 (linear V, center γ_base, +0.01 per step outward). Its rates sum
to more than N·γ_base, the total the formula of Test 8 distributes: 0.31
against 0.25 at N=5, 0.65 against 0.45 at N=9. The name
descends from the profile-shaping work in [γ Control](GAMMA_CONTROL.md),
but note two differences: that document's own "V-shape" had the
OPPOSITE orientation (quiet edges, loud center) and improved its metric
by 2.24× over uniform, and its 21.5× figure was a combined-optimization
result, not V-shape. Uniform noise gives Sum-MI = 0 here (no ratio can
be formed against it), so all improvements below are measured against
this document's edges-hot V-shape baseline.

### Test 1: SVD-Optimal γ Profiles (CONFIRMED)

To find the best noise profile systematically, we used a mathematical
tool called SVD (Singular Value Decomposition). SVD takes the
relationship between noise settings and system response and decomposes
it into independent "modes": patterns of noise that each have a
distinct effect on the system. Think of it like decomposing a chord
into individual notes; each note contributes something different.

Response matrix R: 10 observables × 5 sites. The observables, read at t = 5, are
the five site purities, the four neighbour CΨ and the end-to-end MI.
SVD singular values: 6.28, 0.82, 0.50, 0.38, 0.07.

The two dominant modes have completely different character:

| Mode | Pattern | Physical meaning |
|------|---------|-----------------|
| Mode 1 (σ=6.28) | [0.42, 0.46, 0.46, 0.46, 0.42] | Near-uniform. Global noise level. Moves all rates together. |
| Mode 2 (σ=0.82) | [0.47, −0.06, −0.74, −0.06, 0.47] | Edge-hot, center-cold. Differential pattern. Creates contrast. |

Mode 1 has 7.7× higher singular value but is useless for information
transfer because uniform noise creates no spatial contrast. Mode 2
creates extreme contrast: γ_center = 0.018 (almost no noise), γ_edge = 0.070
(40% above baseline). This is far more extreme than V-shape (γ_center = 0.050).

| Profile | γ pattern | Sum MI | vs V-shape |
|---------|-----------|--------|-----------|
| Uniform | [0.050, 0.050, 0.050, 0.050, 0.050] | ~0 | baseline |
| V-shape (hand) | [0.070, 0.060, 0.050, 0.060, 0.070] | 0.000310 | 1.0× |
| SVD mode 1 | [0.068, 0.070, 0.070, 0.070, 0.068] | 0.000003 | 0.01× |
| **SVD mode 2** | **[0.070, 0.047, 0.018, 0.047, 0.070]** | **0.003159** | **10.2×** |
| SVD 1+2 | [0.077, 0.062, 0.042, 0.062, 0.077] | 0.000802 | 2.6× |
| Anti-SVD | [0.039, 0.079, 0.050, 0.021, 0.061] | 0.000295 | 0.95× |

**The matrix knew more than our intuition.** V-shape was accidentally
in the right direction (edges higher than center) but not extreme enough.
The optimal profile has γ_center/γ_edge = 0.26 (V-shape: 0.71).

### Test 2: Frequency-Matched Pulsing (FALSIFIED - redesigned, still falsified)

If the palindrome creates specific oscillation frequencies in the system,
could we amplify information transfer by pulsing the noise at those
frequencies? Like pushing a swing at exactly the right moment? This was
the hypothesis. It turned out to be wrong, but the failure taught us
something important.

**Original test:** MI(0, N−1) from |+⟩⊗5 is identically zero, pulsed or not,
because noise that is the same on every site leaves the chain a product there.
Wrong start for the question.

**Redesigned test (March 24):** Bell(0,1) ⊗ |0⟩³ initial state,
Sum-MI (all adjacent pairs) as observable. RK4 propagation, dt=0.05,
t_max=20.0. Dominant palindromic frequency ω_dom = 4.47.

| Scenario | Sum-MI(t=0) | Sum-MI(t=2) | Sum-MI(t=10) | Sum-MI(t=20) |
|----------|-------------|-------------|--------------|--------------|
| Static γ | 2.000 | 0.661 | 0.073 | 0.018 |
| Resonant (ω_dom) | 2.000 | 0.620 | 0.073 | 0.018 |
| Off-resonant (2.73ω) | 2.000 | 0.662 | 0.072 | 0.018 |

All scenarios decay monotonically from the Bell state's initial MI.
Resonant pulsing slightly *accelerates* early decay (0.620 vs 0.661
at t=2) rather than creating peaks. The hypothesis that γ modulation
at palindromic frequencies amplifies MI is **falsified**.

**Possible explanation:** Uniform γ modulation (same amplitude on all
sites) cannot create spatial contrast. The pulsing hypothesis may
require *spatially structured* time-dependent γ - e.g., SVD mode 2
spatial profile with resonant temporal modulation.

### Test 3: Per-segment spectral timing (DEFERRED)

The full relay comparison is not implemented. Its proposed arms are the
historical baseline, a per-segment spectral-duration candidate and a future
oracle sweep. The baseline requested nominal 0.78 per stage; the C# loop
integrated 0.75, with totals 4.68 nominal and 4.50 executed. The baseline
[about +84.0% stored-value ratio](../dynamics/RELAY_PROTOCOL.md) is a finite unmatched-time,
unmatched-dose comparison, not evidence for a timing optimum.

<!-- CROSSING-HISTORICAL -->

**Historical record:** The sub-segment calculation below retains its candidate
labels and numbers. “Fixed stage time” is nominal, not the duration integrated
by the C# loop. No relay trajectory used π/rate≈31.4.

| Segment | Dominant rate | Palindrome stage time | Fixed stage time |
|---------|--------------|----------------------|-----------------|
| Bridge A/B (5-chain) | 0.100 | 31.4 | 0.78 |
| Meta (3-star) | 0.100 | 31.4 | 0.78 |

<!-- CROSSING-INTERPRETIVE -->

**Interpretive invitation, not a result:** The candidate duration is about
40× the old nominal heuristic. Calling it a “full standing-wave period” was
an untested interpretation of a reciprocal decay rate, not a measured transfer
or oscillation time. The palindrome does not establish that reading.

<!-- CROSSING-CURRENT -->

### Test 4: Scaling (MIXED - non-monotone trend)

| N | SVD modes | MI(V-shape) | MI(SVD mode 2) | Improvement | Mode 2 character |
|---|-----------|-------------|----------------|-------------|-----------------|
| 3 | 3 | 0.000286 | 0.001808 | 6.3× | symmetric: [0.45, −0.78, 0.45] |
| 5 | 5 | 0.000310 | 0.003159 | 10.2× | symmetric: [0.47, −0.06, −0.74, −0.06, 0.47] |
| 7 | 6 | 0.000559 | 0.004774 | 8.5× | **antisymmetric**: [0.42, 0.50, 0.26, 0.00, −0.26, −0.50, −0.42] |

N=7 runtime: 17394s (~290 min, 128 GB home PC).

The trend is **non-monotone**: 6.3× → 10.2× → 8.5×. The improvement
at N=7 drops back because mode 2 changes character from symmetric
(edge-hot, center-cold) to antisymmetric (left-hot, right-cold).
At N=7, modes 2 and 3 have nearly equal singular values (0.852 vs 0.824),
so the "best non-trivial mode" selection becomes ambiguous.

Key insight: **the naive "mode 2 is always optimal" assumption breaks
at larger N.** A proper optimization would search across all modes
(or use a weighted combination). The absolute MI values still grow
monotonically (0.0018 → 0.0032 → 0.0048), confirming SVD-derived
profiles are increasingly powerful - but V-shape also improves with N,
so the *relative* improvement is not guaranteed to grow.

### Test 5: Multi-Mode Optimization (v2 - mode 2 wins, combinations don't help)

At N=7, modes 2 and 3 have nearly equal singular values (0.852 vs 0.824).
Does combining them recover the N=5 improvement? **No.**

| N | Mode 2 | Mode 3 | Mode 4 | Best combo (2+3) | V-shape |
|---|--------|--------|--------|-----------------|---------|
| 5 | **10.2×** | 9.9× | 6.4× | 10.2× (pure m2) | 1.0× |
| 7 | **8.5×** | 5.9× | 6.2× | 8.5× (pure m2) | 1.0× |

Pure mode 2 wins at both N. Mixing modes 2+3 always degrades. The N=7
drop from 10.2× to 8.5× is a genuine scaling effect, not a mode-mixing artifact.

Mode patterns at N=5 (symmetric): Mode 3 = `[-0.31, 0.53, -0.49, 0.53, -0.31]`
Mode patterns at N=7 (mode 2 antisymmetric, mode 3 symmetric center-hot):
Mode 3 = `[-0.41, -0.24, 0.32, 0.58, 0.32, -0.24, -0.41]`

### Test 6: Spatially Structured Pulsing (v2 - FALSIFIED)

Test 2 showed that uniform pulsing does nothing. But what if the pulsing
has spatial structure: louder at the edges, quieter at the center, matching
the SVD mode 2 pattern? This was the last hope for temporal modulation.

Test 2 used uniform spatial γ modulation. Test 6 uses **mode 2 spatial
pattern** with temporal modulation - the mode 2 profile oscillates at
the palindromic frequency.

γ_k(t) = γ_base + ε × V_mode2[k] × sin(ω_dom × t)

| Scenario | Peak Sum-MI | vs Static mode 2 |
|----------|-------------|------------------|
| Static mode 2 (no pulsing) | 2.000 | 1.00× |
| Mode 2 × resonant (w_dom) | 2.000 | 1.00× |
| Mode 2 × slow (w_dom/10) | 2.000 | 1.00× |
| Mode 2 × 2w_dom | 2.000 | 1.00× |

Note: Peak Sum-MI = 2.000 is the Bell pair's own mutual information at t = 0,
so the peak cannot tell the rows apart. The curves can: at t = 2 the static
profile has 0.680 and the pulsed ones 0.658 to 0.671, at t = 20 it has 0.0185
and they have 0.0178 to 0.0179
([v2](../../simulations/results/resonant_return_v2.txt)).

**All predictions of a gain falsified.** Pulsing adds nothing from this start,
even with spatial structure. Every row carries the mode 2 pattern, so the test
says nothing about where the noise should sit.

### Test 7: Numerical Optimization - THE SACRIFICE ZONE (v2/v3)

This is where the discovery happened. We stopped guessing and let the
computer search for the best noise profile directly. What it found
surprised us: the answer is not symmetric. Instead of balancing noise
across the chain, the optimizer dumped almost all the noise onto one
end and left the rest nearly silent. We called this the "sacrifice zone":
one qubit dies so the others can live.

**The key discovery.** Running scipy Nelder-Mead (a gradient-free optimizer that explores
by testing neighboring points, like feeling your way downhill in fog)
with the C# RK4 backend reveals that the SVD mode 2 direction captures
only ~10% of the true optimization landscape. The optimizer breaks
palindromic symmetry.

#### N=5 (v2, Python expm at t=5.0):
| Profile | Sum_MI@5 | vs V-shape |
|---------|----------|-----------|
| V-shape | 0.000310 | 1.0× |
| SVD mode 2 | 0.003159 | 10.2× |
| **Optimizer** | **0.031071** | **100×** |

Optimal profile: `[0.001, 0.026, 0.001, 0.043, 0.178]` - **highly asymmetric**.
Sites 0,2 nearly noiseless (γ≈0.001), site 4 absorbs all noise (γ=0.178).

SVD decomposition: 67.7% mode 4 (antisymmetric) + 26% mode 2 (energy
fractions: the squared amplitude weights 82.3% and 51.0% reported in
`resonant_return_v2.txt`). SVD efficiency: 10.2%.

#### N=5 (v3, C# backend, peak Sum-MI):
| Profile | Peak Sum_MI | Peak time |
|---------|-------------|-----------|
| V-shape | 0.000639 | t=1.0 |
| SVD mode 2 | 0.005144 | t=1.0 |
| **Optimizer** | **0.0918** | **t=1.5** |

(The V-shape value is committed in `formula_scaling.txt`, the mode-2
value and the optimizer row in `resonant_return_v3.txt`; the t=1.0
peak times for the first two rows were read off at run time,
an independent rebuild reproduces both.)

Optimal profile: `[0.001, 0.036, 0.001, 0.034, 0.178]` - same pattern.

#### N=7 (v3 Nelder-Mead + v4 Differential Evolution):
| Profile | Peak Sum_MI | vs V-shape |
|---------|-------------|-----------|
| V-shape | 0.002412 | 1.0× |
| SVD mode 2 | 0.019501 | 8.1× |
| Nelder-Mead (v3, 1156 evals) | 0.14391 | 59.7× |
| **Diff. Evolution (v4, 3975 evals)** | **0.24044** | **99.7×** |

Differential Evolution (DE) is a global optimizer that maintains a
population of candidate solutions and evolves them, like natural
selection: the fittest profiles survive and combine. This run searched
the rates of sites 0 to 5 between 0.005 and 0.20, fixed the rate of site 6
by the sum 0.35, returned a penalty for any rate below 0.001 or above 0.30,
and stopped unconverged at its limit of 30 generations.
Nelder-Mead found a **local** optimum: `[0.130, 0.122, 0.046, 0.050, 0.001, 0.001, 0.001]`.
Differential Evolution found **+67% better**: `[0.009, 0.012, 0.008, 0.008, 0.007, 0.030, 0.279]`.

The DE profile is far more extreme: **one site absorbs 80% of the total noise
budget** (γ₆ = 0.279), while sites 0-4 are nearly noiseless (γ ≈ 0.007-0.012).
DE traversed 5 distinct basins during optimization (0.15 → 0.17 → 0.19 → 0.20 → 0.24),
revealing a rich multi-basin landscape that local optimizers cannot navigate.

**The sacrifice-zone pattern recurs across the tested chain sizes.** Both N=5 and N=7 show the same
strategy: concentrate dephasing on one end, minimize it on the other.
The protected region maintains coherence; the sacrificed region absorbs
the noise budget. This breaks palindromic symmetry but dramatically
improves information transfer.

#### C# Backend Performance

| N | Python expm | C# RK4 | Speedup |
|---|-------------|--------|---------|
| 5 | ~1s | ~1s | 1× |
| 7 | 290 min | ~3s | **~5,900×** |

(The 290 min is committed in `resonant_return.txt`; the C# single-eval
time is back-calculated from v3's measured 1.8 s/eval, no separate
timing log was committed.)

The C# profile evaluator (`dotnet run -c Release -- profile N gammas`)
makes N=7 optimization feasible: 500 evals × 1.8s = 15 min.

### Test 8: The Analytical Formula (work PC, N=5 + C# validation N=5,7,9)

After seeing the optimizer's sacrifice-zone pattern, we asked a simpler
question: what if you take the idea to its logical extreme? Do not
merely concentrate noise on one end. Concentrate *all* of it on exactly
one qubit at the edge. Protect every other qubit as completely as
hardware allows. The answer: this trivially simple rule creates more
Sum-MI than anything the optimizers had found, 0.434 at N=7 against the
0.240 of the Differential Evolution run, from a profile that run's search
box did not contain.

#### Four findings at N=5 (|+⟩⊗N initial state)

1. **Edge sacrifice >> Center sacrifice (2.2×).** Edge qubits have only
   one neighbor; sacrificing them removes the least inter-qubit correlation.
2. **One sacrifice >> two sacrifices (1.9×).** Concentrate ALL noise on
   ONE qubit. Distributing it dilutes the contrast.
3. **Lower ε is monotonically better.** No sweet spot. Protect as hard
   as hardware allows.
4. **Both edges are equivalent** with symmetric initial state (ratio 1.0000).

#### The Formula

```
γ_opt(k) = ε                          for all k ≠ k_edge
γ_opt(k) = N × γ_base − (N−1) × ε    for k = k_edge (either endpoint)
```

In words: **concentrate ALL noise budget on one edge qubit, protect the rest.**

The formula has one free parameter: ε, the protection floor (how quiet
you can make the protected qubits). Lower is better. There is no
optimum to find; you simply go as low as your hardware permits. The
edge qubit absorbs whatever noise budget remains. The total noise
across the chain stays the same, only its distribution changes.

#### Formula vs Optimizers (C# validated)

| N | Method | Peak SumMI | vs V-shape | Compute time |
|---|--------|-----------|-----------|-------------|
| 5 | V-shape | 0.000639 | 1× | - |
| 5 | SVD mode 2 | 0.005144 | 8× | - |
| 5 | **Formula (ε=0.0001)** | **0.230** | **360×** | 1s |
| 7 | V-shape | 0.002412 | 1× | - |
| 7 | Nelder-Mead (1156 evals) | 0.144 | 60× | 34 min |
| 7 | Diff. Evolution (3975 evals) | 0.240 | 100× | 90 min |
| 7 | **Formula (ε=0.001)** | **0.408** | **169×** | 3s |
| 7 | **Formula (ε=0)** | **0.434** | **180×** | 3s |
| 9 | V-shape | 0.004744 | 1× | - |
| 9 | **Formula (ε=0.001)** | **0.619** | **131×** | 30s |
| 9 | **Formula (ε=0.0001)** | **0.658** | **139×** | 30s |
| 11 | V-shape | 0.009 | 1× | - |
| 11 | **Formula (ε=0.001)** | **0.843** | **91×** | ~12 min |
| 11 | **Formula (ε=0.0001)** | **0.901** | **97×** | ~12 min |
| 13 | V-shape | 0.011 | 1× | - |
| 13 | **Formula (ε=0.001)** | **1.072** | **97.5×** | ~5h |
| 13 | **Formula (ε=0.0001)** | **1.151** | **105×** | ~5h |
| 15 | V-shape | 0.021 | 1× | - |
| 15 | **Formula (ε=0.001)** | **1.309** | **63.5×** | ~1h |
| 15 | **Formula (ε=0.0001)** | **1.407** | **68×** | ~1h |

(The N=9 V-shape 0.004744 was re-run 2026-07-20 via
`dotnet run -c Release -- profile 9 0.09,0.08,0.07,0.06,0.05,0.06,0.07,0.08,0.09`;
`formula_scaling.txt` rounds it to 0.005, from which the committed
factors 139×/131× do not reproduce. From the unrounded value:
0.658/0.004744 = 138.7, 0.619/0.004744 = 130.5.)

#### What the ratio to the V-shape depends on

The "vs V-shape" column divides two peaks
([sacrifice_zone_ratio.py](../../simulations/gamma/sacrifice_zone_ratio.py),
[sacrifice_zone_ratio.txt](../../simulations/results/sacrifice_zone_ratio.txt)).

**How the peak is read.** The table reads the Sum-MI every 0.5 time units.
Read every 0.05, and every 0.0005 around the highest value, the V-shape's
peak at N=5 and N=9 lies between two of those readings (formula at ε=0.0001; the readings every 0.5 are RK4 with step 0.05):

| N | V-shape, every 0.5 | V-shape, fine | Formula, every 0.5 | Formula, fine | Ratio, every 0.5 | Ratio, fine |
|---|--------------------|---------------|--------------------|---------------|------------------|-------------|
| 5 | 0.000639 at t=1.0 | 0.000810 at t=0.756 | 0.230395 at t=1.5 | 0.230661 at t=1.473 | 360 | 285 |
| 7 | 0.002412 at t=1.0 | 0.002412 at t=0.997 | 0.431274 at t=2.0 | 0.431788 at t=2.038 | 179 | 179 |
| 9 | 0.004744 at t=1.0 | 0.005211 at t=1.225 | 0.658190 at t=2.5 | 0.661418 at t=2.596 | 139 | 127 |

At ε=0 the formula gives 0.232 at N=5 and 0.663 at N=9, read every 0.5; at
N=7 it gives 0.434053 read every 0.5 and 0.434528 fine, 180 against the
V-shape either way.
N=11, 13 and 15 are read every 0.5 only.

**The V-shape's sum of rates.** The V-shape carries 0.31, 0.47, 0.65 at
N=5, 7, 9, the formula 0.25, 0.35, 0.45. Two plain ways give both the same
sum, and they move the ratio in opposite directions (fine reading, ε=0.0001):
the V-shape multiplied down to the formula's sum, which shrinks its steps to
0.0081, 0.0074, 0.0069, gives 345, 228, 167; the V-shape with its steps of
0.01 kept and every rate lowered by the same amount gives 224, 126, 80. The
formula lifted to the V-shape's sum instead, against the V-shape as it is,
gives 336, 216, 156.

**The V-shape's step.** From |+⟩⊗N, equal rates on every site leave the
chain a product at every time
([J-Blind Receiver Classes, Class 3](../dynamics/J_BLIND_RECEIVER_CLASSES.md#class-3-starts-that-no-exchange-of-two-qubits-changes)),
so its Sum-MI stays zero. As long as two neighbouring sites are a product
with X-lengths x_a and x_b, a Heisenberg bond acts on them through the
difference of the lengths alone, by that page's rule for a pair of letters:

```
[XX + YY + ZZ, x_a X_a + x_b X_b] = 2i (x_a − x_b)(Y_a Z_b − Z_a Y_b)
[XX + YY + ZZ, X_a X_b] = 0
```

With the centre held at 0.05, as the V-shape is built, step and sum move
together: for steps of 0.005, 0.01, 0.02, 0.04 the sum is 0.28, 0.31, 0.37,
0.49 at N=5 and the ratio, read fine at ε=0.0001, is 1019, 285, 87, 30; at
N=7 the sum is 0.41, 0.47, 0.59, 0.83 and the ratio 608, 179, 59, 23.

**Which profile is the baseline.** The V-shape is one hand-designed profile.
The gradient [0.03, 0.04, 0.05, 0.06, 0.07] of
[γ as Signal](GAMMA_AS_SIGNAL.md), which carries the formula's own sum of
0.25, creates 0.0067 at N=5, 10 times the V-shape read every 0.5 and 8
times read fine; against it the formula's ratio at ε=0.0001 is 34.6 read every 0.5 and
34.5 read fine.

#### The optimizers and the formula

At N=7 the Differential Evolution run could not reach the formula's profile.
Its search kept the rates of sites 0 to 5 in [0.005, 0.20], and the rate of
site 6, fixed by the sum 0.35, had to stay at or below 0.30. The formula's
profile lies in that set only for ε ≥ 0.05/6 ≈ 0.0083, and at that ε it
creates 0.265; at ε=0.001 its edge holds 0.344. The run stopped unconverged
at 0.240. Inside its box the profile [0.005, 0.005, 0.005, 0.005, 0.005,
0.025, 0.30] creates 0.300, and every shift of 0.001 from one site to another
that the box allows from there lowers it. With the floor at 0.001 for the six
free rates, their ceiling of 0.20 kept and no penalty above 0.30, the run
with its other settings unchanged reaches 0.335 in its 30 generations. With 300 generations allowed it stops, still not converged, at 0.407574, beside the formula's 0.407596 at the same floor (ε=0.001); that is one seed at N=7. The Nelder-Mead run had the formula's profile at
ε=0.001 in its allowed set (its only penalty was for a rate below 0.001) and
reported convergence at 0.144 from its one start.

From the formula's profile at ε=0.001, moving 0.001 of rate from the edge to
any other site lowers the peak, at N=5 and at N=7. A global-optimum proof
over all γ profiles is open. (Peaks read
every 0.5; [sacrifice_zone_ratio.py](../../simulations/gamma/sacrifice_zone_ratio.py),
[sacrifice_zone_ratio.txt](../../simulations/results/sacrifice_zone_ratio.txt),
[sacrifice_zone_ratio_de.txt](../../simulations/results/sacrifice_zone_ratio_de.txt).)

#### Beside the ENAQT literature

The formula's terms are a fixed sum of rates, the start |+⟩⊗N and the peak
Sum-MI the chain creates. Its factors (360×, 180×, 139×, 97×, 105×, 68×
at N = 5, 7, 9, 11, 13, 15) are ratios to the V-shaped profile,
which carries a larger sum of rates than the formula's budget
([what the ratio to the V-shape depends on](#what-the-ratio-to-the-v-shape-depends-on));
they are not gains over any published figure. What the literature on noise-assisted
transport does with dephasing rates per site, and for what target, is in
the [Literature Review](../../docs/LITERATURE_REVIEW.md#environment-assisted-quantum-transport-enaqt),
with the 2025 IBM coupling optimization beside it.

**For the derivation only:** Skip to [Signal Engineering Derivation](#signal-engineering-derivation-of-the-formula) below. The tests above document the discovery path; the derivation section provides the clean argument.

---

## The Physical Insight

The discovery progressed through three levels of understanding:

**Level 1: SVD (Tests 1-5).** The response matrix showed
that mode 2 (edge-hot, center-cold) creates the spatial contrast needed
for information transfer. Mode 1 (uniform) is useless despite having
the highest singular value. This gave 6-10× improvement over V-shape.

**Level 2: Optimizer (Test 7).** Numerical optimization broke the
symmetric SVD structure and found that concentrating noise on one end
(the "sacrifice zone") dramatically outperforms symmetric profiles.
At N=7 the optimizers found 60-100× improvement over the V-shape in 34 and
90 minutes and stopped short of the formula: Nelder-Mead where it reported
convergence, Differential Evolution at its generation limit, in a search box
whose largest rate was 0.30.

**Level 3: Formula (Test 8).** Analytical testing revealed the optimum
is trivially simple: ALL noise on ONE edge qubit, protect the rest.
Edge beats center (2.2×) because edge qubits have only one neighbor,
so sacrificing them destroys the least inter-qubit correlation. Against
the V-shape the formula gives 139-360× at N=5-9 as Test 8 reads it (68× by
N=15), and it needs one function evaluation.

There is a pattern here that shows up across science: the most powerful
solutions are often the most extreme ones. Not "a little more noise at
the edges" (V-shape). Not "a balanced asymmetry" (SVD mode 2). The
answer is the most radical version of the idea: *all* the noise on
*one* qubit, *none* on the rest. The optimizer spent 90 minutes
approaching this extreme inside a search box that ended short of it. The
formula walks straight to it.

---

## Signal Engineering Derivation of the Formula

The following section explains *why* the formula works, using the
language of signal engineering. If you are comfortable with SVD
(Singular Value Decomposition) and linear algebra, this will make the
logic rigorous. If not, the key idea is this: information transfer
requires *contrast* between different parts of the chain, and the most
contrast you can create with a fixed noise budget is to put all of it
in one place and none everywhere else, the same way a spotlight
creates more contrast than a ceiling lamp using the same electricity.

The SVD analysis from [gamma as Signal](GAMMA_AS_SIGNAL.md) decomposes the
gamma-to-observables channel into independent spatial modes. Two SVD analyses
exist in this repository, both telling the same story from different angles.

### The two mode decompositions

**Jacobian SVD** (GAMMA_AS_SIGNAL, d(observables)/d(gamma), N=5):

| Mode | Gain | Pattern | Role |
|------|------|---------|------|
| 1 | 21.39 | [0.45, 0.45, 0.45, 0.45, 0.45] | Mean gamma - global noise level |
| 2 | 4.53 | [0.59, 0.39, 0, -0.39, -0.59] | Gradient - left/right asymmetry |
| 3 | 3.22 | [-0.51, 0.20, 0.63, 0.20, -0.51] | Peak - center vs edges |
| 4 | 2.83 | [-0.19, 0.51, -0.63, 0.51, -0.19] | Zigzag |
| 5 | 1.44 | [0.39, -0.59, 0, 0.59, -0.39] | Alternating gradient |

**Response matrix SVD** (RESONANT_RETURN Test 1, N=5):

| Mode | sigma | Pattern | Role |
|------|-------|---------|------|
| 1 | 6.28 | [0.42, 0.46, 0.46, 0.46, 0.42] | Mean - 7.7× strongest, zero transport |
| 2 | 0.82 | [0.47, -0.06, -0.74, -0.06, 0.47] | Edge-hot, center-cold: SumMI, symmetric (no directional transport) |

### Why Mode 1 is useless and Jacobian Mode 2 carries all transport

Mode 1 is the "volume knob": it raises or lowers all gamma values together.
It has the highest gain by far (21.4 in the Jacobian, 6.28 in the response
matrix), but it creates no spatial contrast. Uniform noise produces uniform
decoherence. Every qubit pair sees the same environment. SumMI from a
uniform profile = 0 (confirmed at N=5 through N=13, see formula scaling).

Mode 2 is the "contrast knob". In the response matrix it pushes noise
toward the edges and away from the center (or vice versa); in the Jacobian
it is a left-right gradient. Either way it creates a gradient in
decoherence rates across the chain. Adjacent pairs now see different
environments, which generates mutual information.

The two bases sort by reflection parity differently. In the Jacobian,
modes 2 and 5 are antisymmetric (odd under spatial reflection) and modes
1, 3, 4 are symmetric; in the response matrix, modes 1, 2, 3 are symmetric
and modes 4, 5 antisymmetric (`resonant_return_v2.txt`).
Only the antisymmetric modes create directional transport.

### The formula as constrained optimization on Jacobian Mode 2

The physical constraint is fixed mean gamma (noise budget):
mean(gamma_k) = gamma_base = 0.05. This fixes Mode 1.

The optimization problem: maximize Jacobian Mode 2 projection (transport)
subject to Mode 1 = const (budget) and gamma_k >= epsilon >= 0.

The solution is a delta function at the boundary (a "spike": all the
weight concentrated at a single point, like stacking all your chips on
one number): put ALL excess noise on one edge qubit, protect the rest
at epsilon. This is:

```
gamma_edge = N * gamma_base - (N-1) * epsilon
gamma_other = epsilon
```

This is a classical waterfilling result, but inverted: instead of
spreading power equally across channels, the optimal allocation
concentrates ALL contrast on a single spatial mode.

### Why edge beats center: the neighbor argument and the position sweep

Sacrificing an edge qubit destroys correlations with 1 neighbor.
Sacrificing a center qubit destroys correlations with 2 neighbors.

Think of a row of people passing a message down the line. If you
blindfold one person, they cannot pass the message accurately. If
that person is at the end of the line, only one link is broken.
If that person is in the middle, the line is cut in two.

But the effect goes deeper than counting neighbors. A sacrifice at
position k splits the chain into segments with different mode projections.

**Position sweep at N=7** (gamma_sacrifice = 0.344, gamma_other = 0.001):

| Position | Description | SumMI | PeakMI | PeakT | vs Edge |
|----------|-------------|-------|--------|-------|---------|
| 0 | Edge | 0.408 | 0.036 | 2.00 | 100% |
| 1 | Near-edge | 0.208 | 0.025 | 2.00 | 51% |
| 2 | Quarter | 0.153 | 0.029 | 1.00 | 38% |
| 3 | Center | 0.182 | 0.109 | 1.00 | 45% |

**Position sweep at N=9** (gamma_sacrifice = 0.442, gamma_other = 0.001):

| Position | Description | SumMI | PeakMI | PeakT | vs Edge |
|----------|-------------|-------|--------|-------|---------|
| 0 | Edge | 0.619 | 0.037 | 2.50 | 100% |
| 1 | Near-edge | 0.351 | 0.027 | 2.50 | 57% |
| 2 | Quarter | 0.246 | 0.010 | 2.00 | 40% |
| 3 | Near-center | 0.242 | 0.032 | 1.50 | 39% |
| 4 | Center | 0.274 | 0.097 | 1.50 | 44% |

Three observations:

1. **SumMI drops monotonically from edge toward center, with a minimum
   at the quarter position.** Edge is the clear optimum for total network
   mutual information. The quarter position is worst of all: too far from
   the edge for asymmetry, too far from the center for the relay effect.

2. **PeakMI (end-to-end) tells a different story.** Center sacrifice gives
   3× higher PeakMI than edge at N=7 and 2.6× at N=9. Center sacrifice
   creates a classical relay: two short coherent segments connected by a
   classical node. Short paths = less loss per segment. This is the
   mediator bridge from [Relay Protocol](../dynamics/RELAY_PROTOCOL.md), rediscovered
   from the sacrifice-zone perspective.

3. **PeakT reveals the mechanism.** Edge positions peak at t=2.0-2.5
   (signal propagates through the full chain). Center positions peak at
   t=1.0-1.5 (two short paths, faster arrival). The edge creates
   directional flow. The center creates local relay.

### Why two walls fail: dual sacrifice falsified

The breathing bridge hypothesis - sacrificing both ends simultaneously -
was tested as three configurations at N=7:

| Config | SumMI | PeakMI | PeakT | vs Single |
|--------|-------|--------|-------|-----------|
| Single wall [0.344, 0.001x6] | 0.408 | 0.036 | 2.00 | 100% |
| Dual full [0.344, 0.001x5, 0.344] | 0.319 | 0.011 | 1.00 | 78% |
| Dual half [0.172, 0.001x5, 0.172] | 0.177 | 0.008 | 1.00 | 43% |

The dual wall profile is spatially symmetric. Its projection onto every
antisymmetric mode is exactly zero; only symmetric modes survive, which
create local MI at both edges but carry no directional transport. PeakMI
collapsing to 30% while SumMI falls only to 78% confirms it.

At equal noise budget (dual half), two walls achieve only 43% of one wall.
Even with double the budget (dual full), they reach only 78%. The
symmetry kills the transport modes regardless of noise amplitude.

Confirmed at N=9: dual full = 81% of single, dual fair (same budget) = 47%.
The effect scales consistently.

### Why hybrids fail: edge + center mixing destroys both optima

If edge optimizes SumMI and center optimizes PeakMI, can a hybrid
profile achieve both? Tested at N=7 with fixed total budget (mean = 0.05):

| Config | SumMI | PeakMI | Best at... |
|--------|-------|--------|------------|
| Pure edge [0.344, 0.001x6] | **0.408** | 0.036 | SumMI |
| 80/20 edge+center | 0.225 | 0.019 | nothing |
| 60/40 edge+center | 0.121 | 0.011 | nothing |
| 50/50 edge+center | 0.094 | 0.016 | nothing |
| Pure center [0.001x3, 0.344, 0.001x3] | 0.182 | **0.109** | PeakMI |

Every hybrid is worse than BOTH pure profiles at BOTH metrics. The 50/50
split (0.094) is the absolute minimum - worse than pure center at SumMI.

Dual sacrifices at different positions were also tested (double budget):

| Config | SumMI | PeakMI |
|--------|-------|--------|
| Edge+Center [0.344, 0.001x2, 0.344, 0.001x3] | 0.154 | 0.021 |
| Edge+Quarter [0.344, 0.001, 0.344, 0.001x4] | 0.254 | 0.020 |
| Edge+NearFarEdge [0.344, 0.001x4, 0.344, 0.001] | 0.171 | 0.006 |

Even with double the noise budget, no dual-sacrifice profile beats a
single edge at SumMI (0.408) or a single center at PeakMI (0.109).

**This is a phase-boundary effect, not a linear mix.** The sacrifice zone
creates a single phase boundary between quantum (CPsi > 1/4) and classical
(CPsi << 1/4) regions. A chain can sustain exactly one clean boundary.
Every additional sacrifice point fragments the coherent region. Two short
coherent segments interfere less than one long one - not additively, but
destructively.

**Engineering conclusion:** for this start, |+⟩⊗N, the noise profile has two
non-mixable design rules:
1. Maximize total network bandwidth: single edge sacrifice (this formula)
2. Maximize point-to-point throughput: single center sacrifice (relay)

These are fundamentally different engineering problems with fundamentally
different optimal architectures. There is no compromise profile.

### Summary: formula derivation in five steps

1. Mode 1 (uniform) is the budget constraint: mean gamma = gamma_base.
2. Transport requires antisymmetric modes (Jacobian modes 2, 5).
3. Maximizing antisymmetric projection under budget constraint = delta
   function at one edge.
4. Edge beats interior because edge qubits have one neighbor (minimal
   correlation destruction) and maximal Jacobian Mode 2 projection.
5. Symmetric profiles (two walls, uniform) zero out all transport modes.

The formula gamma_edge = N * gamma_base - (N-1) * epsilon follows
directly from the budget constraint once the spatial allocation
(all-on-one-edge) is established.

Note: the SVD decomposition explains only ~10% of the formula's effect
(Test 7 showed 67.7% Mode 4 + 26% Mode 2, energy fractions). The remaining 90% is a
non-linear amplification that the linear SVD cannot capture. The formula
operates in a regime where the sacrifice qubit is far below CPsi = 1/4
while protected qubits remain far above it. This is a phase-boundary
effect, not a small-signal perturbation.

---

## What Remains

1. **Test 3 in C#: DEFERRED.** Compare the nominal-0.78/integrated-0.75 baseline,
   per-segment spectral candidate and future oracle sweep with explicit time/dose controls.
2. ~~Multi-mode optimization~~ **Done (Test 5).** Mode 2 wins; combinations don't help.
3. ~~Spatially structured pulsing~~ **Done (Test 6).** Falsified. Temporal modulation adds nothing.
4. ~~RK4 rewrite for N≥7~~ **Done.** C# profile evaluator: 2.9s at N=7 (5,900× vs Python expm).
5. ~~N=9 optimization~~ **Done (Test 8).** Formula gives 139× vs V-shape as Test 8 reads it. No optimizer needed.
6. ~~Deep N=7 optimizer~~ **Done.** DE stopped at 0.240, the formula gives 0.434 (Test 8).
7. ~~Sacrifice-zone theory~~ **Done (Test 8).** Trivial rule: all noise on one edge, protect the rest.
8. ~~IBM hardware experiment~~ **Done.** Selective DD 1.4-3.2× (avg 2.0×) on ibm_torino. See [IBM Concentrator](../hardware/IBM_CONCENTRATOR.md). A/B test on uniform-T2 chain planned for April 9.
9. **Bell-state initial condition:** Formula verified with |+⟩⊗N. Needs validation with Bell(0,1).
10. ~~Hamiltonian eigenmode projection~~ **Done (Signal Engineering Derivation).** Position sweep confirms edge is optimal. Mode 2 projection + neighbor argument.

---

## References

- [Resonant Return (hypothesis)](../../hypotheses/RESONANT_RETURN.md)
- [γ as Signal](GAMMA_AS_SIGNAL.md): 15.45 bits baseline, SVD mode decomposition
- [γ Control](GAMMA_CONTROL.md): the profile-shaping predecessor (its V-shape is the opposite orientation; its March 2.24× over uniform compared arms with different Σγ, worth ~+6% at matched Σγ; the 21.5× there is combined optimization)
- [Signal Analysis: Scaling](../dynamics/SIGNAL_ANALYSIS_SCALING.md): Formula scaling N=2 through N=15, quadratic growth
- [IBM Concentrator](../hardware/IBM_CONCENTRATOR.md): a DD approximation on hardware, selective over uniform DD 1.4-3.2× (avg 2.0×)
- [Concentrator A-vs-B Mechanism Test](../hardware/CONCENTRATOR_AB_MECHANISM_TEST.md): the 2026-07 reckoning (Downgrades 1-3: created-MI partly classical at partial doses; created MI = transport, not protection; no interior-lifetime figure was ever computed here)
- [IBM Concentrator Reloaded](../hardware/IBM_CONCENTRATOR_RELOADED.md): Kingston 2026-07-11 flight, A-sign ≈5.8σ = Confirmations 23 (site-resolution only, deliberately not the theorem magnitude)
- [Relay Protocol](../dynamics/RELAY_PROTOCOL.md): Mediator bridge, staged gamma relay
- [Mirror Symmetry Proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md): the eigenstructure
- [C# Propagate Engine](../../compute/RCPsiSquared.Propagate/README.md): profile evaluator used for all N >= 5 results
- [Inside and Outside the Sacrifice Zone](../../docs/INSIDE_OUTSIDE_THE_SACRIFICE_ZONE.md): the inside/outside observer reading of the concentration mechanism (appearance-vs-reality, hardware-confirmed)
