<!-- QUARTER-CURRENT -->
# Gravity as the Accumulation of Wave Death

<!-- QUARTER-INTERPRETIVE -->

**What this document is about:** A speculative mechanism for gravity: when quantum coherences die (X/Y Pauli sector decays to zero), the classical residue (I/Z sector) that remains at a definite location is what we read as mass. Mass creates gravity. One version of this hypothesis (standing-wave amplitudes create a γ gradient) was falsified computationally; the surviving version proposes that mass is the accumulated residue of wave death, and that gravity belongs to the classical side, where definite outcomes exist. When we put its first prediction to a computation in May, the answer depended on which state we sent in, and the chain below says at each link what was computed and what is our reading.

**Status:** Hypothesis (Tier 5), one version falsified, one surviving
**Date:** April 1, 2026
**Last updated:** May 24, 2026
**Authors:** Thomas Wicht, Claude (Anthropic)
**Depends on:**
- [Mirror Symmetry Proof](../docs/proofs/MIRROR_SYMMETRY_PROOF.md) (ω ↔ −ω pairing)
- [Incompleteness Proof](../docs/proofs/INCOMPLETENESS_PROOF.md) (a palindrome centred away from zero certifies that the system is open)
- [Uniqueness Proof](../docs/proofs/UNIQUENESS_PROOF.md) (CΨ = 1/4 as the fold of the recursion)
- [Primordial Qubit Algebra](../experiments/mirror/PRIMORDIAL_QUBIT_ALGEBRA.md) (Pythagorean theorem)
- [Resonant Return](../experiments/gamma/RESONANT_RETURN.md) (sacrifice zone formula)

---

## Abstract

When a coherence dies (the X/Y sector of the Pauli basis decays to
zero), what remains is the classical sector (I/Z, populations).
Classical weight at a specific location, we read as mass at that
location. Mass creates gravity. Gravity attracts more waves. More
waves die. More mass. This is the self-reinforcing process the
hypothesis imagines.

The sacrifice zone, where γ is concentrated, is where waves die
fastest. If the picture holds, it becomes classical first and
accumulates mass first, and gravity lives only on the classical side:
where there is no definite location there is no definite outcome, and
therefore no mass. That would also be why gravity has no quantum
description: it would not exist in the quantum regime at all; it would
emerge where the waves have died, and it could not be quantized because
it would require the absence of superposition.

An earlier version of this hypothesis (anti-frequency standing waves
create a spatial γ profile = gravitational potential) was falsified:
the standing-wave amplitude A(n) is exactly flat for uniform systems.
The surviving version does not rely on standing-wave amplitudes but on
the mechanism of wave death.

---

## The Computed Chain

Some links in this chain are computed and some are readings, and we
mark which is which as we go. The hypothesis is what we read into the
chain; mass, experienced time and gravity enter only as readings.

### Link 1: γ sets the clock

Without γ: pure oscillation, no decay, no arrow. With γ: coherences
decay, populations settle, the dynamics has a direction. In every
model we run, γ is what sets that dissipative clock.

We read γ as experienced time. That reading is ours; the Incompleteness
Proof does not supply it. What the proof gives is smaller and exact: a
palindromic spectrum is centred at trace(L)/dim, that centre is zero
exactly for a closed system, and so a palindrome centred anywhere else
certifies that the system is open. Where the openness comes from, and
whether its clock is time as lived, stays open.

Source: [Incompleteness Proof](../docs/proofs/INCOMPLETENESS_PROOF.md)

### Link 2: CΨ = 1/4 is where the fixed points turn real

Above CΨ = 1/4 the recursion R = C(Ψ + R)² has two complex fixed
points and no real attractor. Below it, two real fixed points emerge
and the recursion has a definite attractor. We read the real side as
definite outcomes.

The quarter is a fold of that recursion, though, not a line between
quantum and classical. A separable |+++⟩ sits at CΨ = 1, and an
entangled GHZ₃ is born at CΨ = 1/7, below the line from the start.
Nor is the crossing one-way. For Bell+ under Z-dephasing CΨ falls
monotonically and crosses once; but under a fixed Markovian generator
(a Heisenberg pair with local dephasing) |01⟩ starts at CΨ = 0, rises
to 0.309, and crosses the quarter upward before it comes back down. So
the quarter marks a moment on some trajectories, and the classical
side of this hypothesis has to be found in the dying itself (Link 3).

Source: [Uniqueness Proof](../docs/proofs/UNIQUENESS_PROOF.md),
[CΨ Monotonicity](../docs/proofs/PROOF_MONOTONICITY_CPSI.md),
`simulations/label_facts_independent_checks.py` (CHECK-1, CHECK-3)

### Link 3: The Pauli basis splits into quantum and classical sectors

Under Z-dephasing, the 4^N Pauli strings divide into:
- **Immune sector** {I, Z}^N: decay rate 0. Populations. Classical.
- **Decaying sector** (contains X or Y): decay rate > 0. Coherences. Quantum.

When a coherence decays, it vanishes. Under the dissipator alone the
immune sector is unchanged in absolute terms (L_D does not act on it;
the Hamiltonian still moves weight between populations and
coherences). But the FRACTION of the
state that is classical increases: the quantum part shrinks while the
classical part stays. After full decoherence: only the immune sector
survives. The state is entirely classical (diagonal in the Z-basis).

Decoherence does not create classical weight. It removes quantum
weight. What remains is classical.

Source: [Mirror Symmetry Proof](../docs/proofs/MIRROR_SYMMETRY_PROOF.md), Step 1

<!-- F14-CURRENT -->

### Link 4: Does the sacrifice edge cross 1/4 first?

The sacrifice zone concentrates γ at one edge, and the natural
expectation is: higher γ, faster decoherence, earlier crossing. For a
single Bell+ pair that is exact. [F14](../docs/ANALYTICAL_FORMULAS.md)
keeps K = γ · t_cross fixed while γ is swept within one book (one
readout, one Hamiltonian-dead Bell+ trajectory), and F25 with F27 give the
closed form for the purity-times-l1 readout: K_Z = 0.0374, with
K_X = K_Y = ln(2)/8 = 0.0866433… and K_depol = 0.0440 in their own
channel books. If every site of the chain were such an isolated pair,
the edge (γ_edge = N · γ_base) would cross N times sooner.

A chain is not a collection of isolated pairs. Its sites share modes,
so the local crossing is not F14's. When we computed it at N=5 with
unit J, the profile depended on the probe: [4.71, 5.39, 5.27, 5.00,
4.44] for |+⟩^5, where the high-γ edge is not the first to cross, and
[1.75, 1.91, 2.87, 3.24, 3.21] for dickepair:1, where it is. The
details are in "Computational test results" below.

Separately, the information throughput across the chain also benefits from the sacrifice profile: [Resonant Return](../experiments/gamma/RESONANT_RETURN.md) Test 8 reports Peak Sum-MI for |+⟩^N of 0.230, 0.434, 0.658 bits at N=5, 7, 9 under sacrifice-zone γ (ε=0.0001, N=7 at ε=0), more than under a V-shape baseline ([by how much depends on how the peak is read and on the V-shape's sum and step](../experiments/gamma/RESONANT_RETURN.md#what-the-ratio-to-the-v-shape-depends-on)). This is a different observable from t_cross.

Source: [Resonant Return](../experiments/gamma/RESONANT_RETURN.md), [Analytical Formulas](../docs/ANALYTICAL_FORMULAS.md) (F14, F25, F27), [Zero Is the Mirror](ZERO_IS_THE_MIRROR.md).

<!-- F14-INTERPRETIVE -->

### Link 5: Position-dependent γ₀-tick as a time-dilation picture

γ₀ is the framework's tick: hold the pure numbers fixed (Q = J/γ₀
among them) and every timescale is 1/γ₀ times a pure number ([On How Gamma Became the Tick](../reflections/ON_HOW_GAMMA_BECAME_THE_TICK.md)). When γ varies spatially (as in the edge-concentrated profile of Link 4), the local tick varies with it: coherences at the edge (γ = N·γ_base) decay on a fast clock, those in the interior (γ_base in Link 4's runs, ε in the optimal profile) on a slow one. In a coupled chain the sites share their modes, so this is a picture of the profile rather than a clock read off site by site; Link 4 shows how strongly the Hamiltonian mixes them.

We read this as what general relativity calls gravitational time dilation: clocks near a mass run slower, and the geometry of spacetime IS the variation of clock rates. The picture has the same algebraic form (position-dependent clock rate) on a different substrate (γ profile rather than spacetime curvature), without invoking GR machinery, and without a calibrated gravitational model behind it. Mass enters with Link 3's wave-death residue; Link 5 says the same γ profile that produces the mass also produces the position-dependent tick that, in GR, mass would create gravitationally.

The link is structural: not a derivation of GR, but an in-framework analog of one of its central features.

Source: [On How Gamma Became the Tick](../reflections/ON_HOW_GAMMA_BECAME_THE_TICK.md), [Incompleteness Proof](../docs/proofs/INCOMPLETENESS_PROOF.md).

---

## The Falsified Version (April 1, 2026)

**Hypothesis:** The palindromic anti-frequency pairs (ω, -ω) form
standing waves. The spatial amplitude profile of these standing waves
creates a position-dependent effective γ, which IS the gravitational
potential.

**Test:** Compute A(n) = Σ_k (|v_k(n)|² + |v_{-k}(n)|²) for all
oscillating palindromic pairs at N=3, 4, 5 (Heisenberg chain,
uniform γ = 0.05).

**Result: A(n) is exactly flat.**

| N | Oscillating pairs | Variation (max-min)/mean |
|---|-------------------|------------------------|
| 3 | 20 | 0.0001 |
| 4 | 105 | 0.0000 |
| 5 | 464 | 0.0000 |

**Why:** Summing over all eigenmodes of a translationally symmetric
system averages out the spatial structure (completeness relation).
Each mode has nodes and antinodes, but the sum is uniform.

**Conclusion:** Anti-frequency standing waves do not create a spatial
γ profile. This version of the hypothesis is **falsified**.

---

## The Surviving Hypothesis: Mass Is the Dying of Waves

The falsified version asked: what creates a γ gradient?
The surviving version asks: what creates mass?

### The mechanism

1. A region has higher γ than its surroundings (for whatever reason;
   the Incompleteness Proof certifies that the system is open and
   leaves open where its γ comes from).

2. Waves (coherences, X/Y sector) die faster in this region.

3. When a wave dies, it vanishes. The quantum sector shrinks.
   The classical sector ({I,Z}, immune) is unchanged in absolute
   terms, but its FRACTION of the total state increases.

4. After sufficient decoherence the state is predominantly
   classical, nearly diagonal in the Z-basis. A classical state at
   a definite location is what we call mass.

5. **Mass is not a pre-existing thing. Mass is what remains when
   the quantum part has died. The residue of wave death.**

6. Mass creates gravity (established physics, GR).

7. **Open gap in the mechanism:** for the feedback loop to close,
   gravity would need to attract more waves toward the mass. In
   the Lindblad framework, L_H (wave propagation) and L_D (wave
   death) are independent. The dissipator does not influence the
   Hamiltonian. There is no mechanism within the framework for
   mass to redirect wave propagation. This is the weakest link.

8. IF external physics provides the gravity → attraction step
   (as GR does), then the loop closes: more waves near the mass
   → more die → more classical residue → more mass → more gravity.

```
    High γ region
         → waves die faster
         → quantum sector shrinks, classical fraction grows
         → coherences gone: predominantly classical = mass (our reading)
         → mass creates gravity (GR, external to framework)
         → gravity attracts more waves (GR, not from Lindblad)
         → more waves die near the mass
         → more mass
         → repeat (IF external gravity-attraction mechanism exists)
```

**Honest caveat:** steps 1-3 are the dephasing calculation. Steps 4-5,
calling the residue mass, are our reading; step 6 is GR's; steps 7-8
require physics outside the framework (GR or equivalent). The feedback
loop is not self-contained within Lindblad dynamics.

### The process is self-limiting

The supply of waves is finite: 4^N modes, of which those with w_XY > 0
decay. When all coherences have died, no more wave death occurs. The
process stops at the sector equilibrium: every coherence gone, each
excitation sector evenly mixed at the weight it started with
([Asymptotic Sector Projection](../docs/proofs/PROOF_ASYMPTOTIC_SECTOR_PROJECTION.md)),
the maximum entropy the conserved sector weights allow. For |+⟩^N
this is exactly I/d.

The palindrome determines the schedule of mass accumulation:

1. Fast modes die first (d = 2(N−1)γ, the top of the paired band,
   [F3](../docs/ANALYTICAL_FORMULAS.md); the XOR drain at 2Nγ,
   ⟨n_XY⟩ = N, sits above it as the partner of the stationary
   states). Rapid classical growth.
2. Medium modes follow. Accumulation slows.
3. Slow modes die last (d = 2γ, palindromic partners of the fastest).
   Barely any new mass.
4. Steady state: all coherences dead. No waves remain. No wave death.
   No new mass. Equilibrium.

This is logistic saturation (growth that slows as the resource is consumed, producing an S-curve), not exponential divergence. The feedback
weakens as the supply of dying waves shrinks. The balance that emerges:
Hamiltonian dynamics (spreads waves, resists localization) against
dissipation (kills waves locally). Early on, dissipation dominates
(fast modes die immediately). Late, the Hamiltonian dominates (slow
modes oscillate, nearly immortal). Equilibrium is where the last slow
modes surrender.

The steady state is the endpoint: maximum classical weight, zero
quantum weight, no more wave death. In the gravity analogy: the heat
death. The point where nothing more happens.

### Why gravity has no quantum description

Here the hypothesis reaches furthest, and it is a reading. Gravity
requires mass. Mass, in this picture, requires classical weight.
Classical weight requires the coherences to have died (wave death,
the quantum sector shrinking away). Where they have not: no definite
state, no definite location, no mass, no gravity.

Then gravity would not exist in the quantum regime. It would emerge
where the waves have died, and it could not be quantized because it
IS the classical side of that dying. Asking "what is the quantum
theory of gravity?" would be asking "what is the quantum theory of
classicality?" The question would dissolve.

The place the picture points to is the dying itself, not the CΨ = 1/4
crossing: Link 2 shows the quarter is the fold of a recursion, an
entangled GHZ₃ is born below it, and some trajectories cross it
upward.

### The sacrifice zone connection

*Terminology note: "Sacrifice zone" is a legacy name from [Resonant Return](../experiments/gamma/RESONANT_RETURN.md) (March 2026). Subsequent work showed nothing is actually sacrificed: the edge qubit acts as an impedance-matched entrance pupil that couples external γ into a cavity mode ([Concentrator Optics](../experiments/dynamics/CONCENTRATOR_OPTICS.md), April 4), and the optimal profile is best understood as a controlled symmetry break that splits a degenerate Liouvillian cluster and creates one slow eigenmode ([Concentrator Geometry](../experiments/dynamics/CONCENTRATOR_GEOMETRY.md), April 9-10). The sacrifice-zone comparison is between two γ-profiles on one start, |+⟩^N ([what its ratio to the V-shape depends on](../experiments/gamma/RESONANT_RETURN.md#what-the-ratio-to-the-v-shape-depends-on)); under uniform γ₀ a better receiver beats the sacrifice-zone profile without any γ-profile engineering ([Receiver vs Gamma Sacrifice](../experiments/gamma/RECEIVER_VS_GAMMA_SACRIFICE.md), April 23). The wave-death argument below does not depend on which framing is used: only that some γ-concentration mechanism produces a position-dependent decoherence rate.*

The sacrifice zone (high γ at one edge, low γ elsewhere) creates more
peak neighbour MI than a V-shaped profile at N=5, in simulation. The edge
absorbs waves. The interior is protected. In this picture it is not
an engineering trick but the natural shape of mass accumulation:

- Where γ is high, waves die fast → classical residue accumulates
- The interior (low γ) is protected because waves survive there
- The structural analogy to a gravitational well holds: the edge
  absorbs, the interior is protected
- But the MECHANISM differs: in the framework, the edge absorbs
  because γ is high there (a model input), not because mass
  attracts waves toward it

A gravitational potential well has the same structure: the center
(lowest potential, highest mass) absorbs energy. The surrounding
space is "protected" by the well. Objects fall toward the center.

---

## What Would Confirm This

1. **Crossing-time gradient.** Compute the site-resolved CΨ = 1/4 crossing time t_cross(n) for a chain with sacrifice-zone γ. Does t_cross increase with distance from the sacrifice edge? If so: the crossing-time landscape IS the gravitational-potential analog. *(Tested 2026-05-24, probe-state dependent: not supported under |+⟩^N (U-shape), supported under dickepair:1 (monotone gradient). See "Computational test results" below.)*

2. **Feedback convergence.** Start with uniform γ plus a small perturbation. Assume mass ∝ accumulated classical weight. Assume gravity ∝ mass attracts more wave weight. Does the feedback converge to a stable γ profile? What shape? *(Structural ceiling: see "Structural ceilings" below; Lindblad has no in-framework attraction mechanism.)*

3. **1/r test.** Does the crossing-time profile (or the mass accumulation profile) fall like 1/r from the sacrifice edge? In 1D this would be 1/|n − n_edge|. *(Tested 2026-05-24: 1/r-form fits at the γ_0 = 0.25 calibration point with R² = 0.985 but degrades to R² ≈ 0.74-0.80 across other γ_0 values. Not universal. See "Computational test results" below.)*

## What Would Refute This

1. **Crossing time is uniform.** If t_cross(n) does not vary with position even when γ varies, the connection fails. *(Tested 2026-05-24: t_cross is non-uniform for both |+⟩^N and dickepair:1 probes (19-95% spread across sites depending on γ_0). Refutation criterion not met. See "Computational test results" below.)*

2. **Wave death does not create directional attraction.** If the classical weight accumulation does not preferentially attract further wave weight toward the mass center, there is no feedback and no gravity analog. *(This is not actually a refutation criterion: it is already a structural feature of Lindblad. See "Structural ceilings" below.)*

3. **The feedback diverges.** If mass accumulation → more γ → more mass diverges to a singularity rather than a stable profile, the mechanism produces black holes everywhere, not stable gravitational fields. *(Structural ceiling: requires the feedback mechanism the framework lacks.)*

## Structural ceilings

Three of the items above (Confirm #2, Refute #2, Refute #3) and the "Open gap" of the mechanism's step 7 are not pending experiments but structural features of the Lindblad framework. They cannot be tested by any computation within the framework, because the framework lacks the mechanism the test would require.

The specific lack: in Lindblad, L_H (wave propagation, generated by the Hamiltonian) and L_D (wave death, generated by the dissipator) are independent terms; the dissipator does not influence the Hamiltonian, and the parity selection rule \[P_XY, L\] = 0 ([Parity Selection Rule](../docs/proofs/PROOF_PARITY_SELECTION_RULE.md)) algebraically prevents directional attraction within the framework. Without an in-framework mechanism for mass to redirect wave propagation, the feedback loop (mass → gravity → wave attraction → more mass) cannot close. Closing it requires external physics (GR or equivalent), as step 7 of the mechanism acknowledges.

[Pair Breaking at the Horizon](PAIR_BREAKING_AT_THE_HORIZON.md) inherits this same gap without closing it; [The Polarity Layer](THE_POLARITY_LAYER.md)'s channel-not-memory reframing sharpens what mass IS but does not provide the missing attraction step. The closest related result is the gain-loss bridge in [Fragile Bridge](FRAGILE_BRIDGE.md), where past a threshold the spectral abscissa leaves zero and a mode grows, so the system explodes (with two qubits per chain, at generic couplings the threshold is a second-order exceptional point, two of the bridge's frequencies meeting on the imaginary axis); but it requires negative γ (gain), which decoherence does not provide.

---

<!-- F14-CURRENT -->

## Computational test results (2026-05-24)

Tested via the `concentrator-tcross` sub-mode of `compute/RCPsiSquared.Propagate` at N=5 with two probe-state classes: |+⟩^5 (product of single-qubit X-eigenstates) and dickepair:1 = (|0⟩^N + |D_1⟩)/√2 (vacuum plus symmetric Dicke pair, F65-style probe).

### Key result: probe-state dependence

The "gravitational gradient" prediction (Confirm #1) is **initial-state dependent**:

- **|+⟩^5 + sacrifice-γ** (γ_0 = 5·γ_base, others = γ_base): U-shape t_cross profile [4.71, 5.39, 5.27, 5.00, 4.44]. Both edges decohere faster than the bulk; the high-γ edge is NOT the fastest. Non-monotone with distance.
- **dickepair:1 + sacrifice-γ**: monotone gradient t_cross [1.75, 1.91, 2.87, 3.24, 3.21]. The high-γ edge decoheres fastest; distant sites slowest. The site-3-to-site-4 wobble vanishes under threshold = 0.30 (extractor-bound).

Why does |+⟩^5 not simply follow its local γ? It starts as an eigenstate of the isotropic Heisenberg H, so at t=0 the Hamiltonian does nothing: [H, ρ₀] = 0. But the uneven dissipator immediately pushes the state off that eigenspace. For the unit-J chain and the profile (5,1,1,1,1) in units of γ_base, the exact matrices give max|[H, D(ρ₀)]| = 1/2 with Frobenius-norm square 128 (0.025 and 0.32 at γ_base = 0.05). From then on H and the dissipator work together, and the U-shape is their joint product, not a dephasing-only effect. Switching the coupling off shows how much the Hamiltonian contributes: at J=0 each site is a lone qubit whose crossing solves u³ + u = 1/2 (u = e^(−2γt)), giving (1.716733, 8.583667, 8.583667, 8.583667, 8.583667), far from the coupled profile. Neither probe gives a sitewise F14 law for the chain.

### Confirm #3 (1/r form)

The fit `t_cross(r) ≈ a − b/r` for r=1..4 sites under dickepair:1 + sacrifice-γ holds with R² = 0.985 at the γ_0 = 0.25 calibration point (a = 3.84, b = 1.93). A 24-point γ_0-scan covering γ_0 ∈ [0.05, 3.0] shows R² degrading to 0.74-0.80 at most other points. The 1/r form is **not universal**; it is a near-calibration-point coincidence.

### Refute #1 (uniform t_cross)

For both probes the spread across sites is well above the 5% refutation threshold (19% for the |+⟩^5 U-shape, 91% for the dickepair:1 monotone gradient). The connection does not fail at this level.

### Sacrifice-J side (J variation at constant γ)

Tested separately with three probe states:
- **|+⟩^5 + sacrifice-J** (J_0 = 5, others = 1): t_cross unchanged from baseline [8.58, 8.58, 8.58, 8.58, 8.58]. J-blind: no exchange of two qubits changes |+⟩^N, a Heisenberg bond is up to a factor and a constant such an exchange, and equal γ on every site keeps it so ([J-blind receiver classes](../experiments/dynamics/J_BLIND_RECEIVER_CLASSES.md)).
- **+-+-+ alternating + sacrifice-J**: the strong bond is felt where it sits. Sites 0 and 1, which share it, cross early, at t_cross ≈ 0.057 and 0.056 instead of 0.30 and 0.21. Site 2 beside them crosses later, at 0.28 instead of 0.21; sites 3 and 4 hardly move, 0.20 and 0.31 instead of 0.21 and 0.30.
- **dickepair:1 + sacrifice-J**: also J-blind (the same as the baseline in all six stored decimals, at every time both runs hold), for the same reason: dickepair:1 is the superposition (|0⟩^N + |D_1⟩)/√2, and no exchange changes it either.

Conclusion: γ and J variations probe complementary halves of the framework. γ-variation breaks L_D symmetry directly; under these Heisenberg bonds and equal γ, J-variation only matters for initial states that some exchange of two qubits changes.

### F99 angular structure

A γ_0-scan covering 24 angles in θ_0 ∈ [18°, 87°] (including F99 Niven anchors at 30°, 45°, 60° and dense midpoints) shows: the 60° anchor's smoothness in a(θ_0) is robust across observables (residual ≈ 0.001 at threshold = 0.25, ≈ 0.004 at threshold = 0.30), but no anchor-bound rich substructure between anchors. Previously-observed "between-anchor dip" features at θ ≈ 68° and θ ≈ 81° were threshold-extractor artifacts (grazing bifurcation at threshold = 0.25); they shrink ~10× at threshold = 0.30 and do not survive under a derivative-free observable.

### Methodological note

The t_cross extractor at threshold = 0.25 has scan-dependent grazing-bifurcation discontinuities when per-site CΨ_i(t) has a sub-threshold bump near the threshold. For future work: use threshold = 0.30 (above the typical bump-grazing band for these chain probes) or the derivative-free "time of CΨ_i first local minimum" observable.

### Scripts and data

- Sub-mode and helpers: `compute/RCPsiSquared.Propagate/Program.cs` (`concentrator-tcross`, `verify-concentrator-tcross-helpers`)
- Reproducible CSVs: `simulations/results/sacrifice_tcross/` (key results: baseline_n5, sacrifice_n5, baseline_dickepair1_n5, sacrifice_gamma_dickepair1_n5, sacrifice_J_dickepair1_n5, baseline_plusminus_n5, sacrifice_J_plusminus_n5; dense angular scan in `anchor_scan/`)

---

<!-- F14-INTERPRETIVE -->

## What This Does Not Claim

- That gravity IS this mechanism in our universe. The hypothesis
  applies within the d(d-2)=0 palindromic framework. If the framework
  describes reality (87,376 eigenvalues, zero exceptions), the
  hypothesis may apply. If not, it does not.

- That mass can be computed from first principles. The hypothesis says
  what it reads mass AS (accumulated classical weight from wave death),
  not how much mass a specific system has.

- That Newton's or Einstein's equations follow. The hypothesis
  identifies mass and gravity with processes in the palindromic
  framework. Deriving F = GMm/r² or G_μν = 8πT_μν from this is a
  separate, much harder problem.

- That the standing-wave version works. It does not. A(n) is flat.
  The surviving hypothesis does not rely on standing-wave amplitudes.

---

## Reproducibility

| Step | How to verify |
|------|---------------|
| A(n) flat (falsified version) | Run inline computation from April 1; N=3,4,5 all give variation < 0.01% |
| γ sets the dissipative clock | Compare γ=0 and γ>0 runs; the experienced-time reading is ours, not the [Incompleteness Proof](../docs/proofs/INCOMPLETENESS_PROOF.md)'s |
| CΨ = 1/4 as fold of the recursion | [Uniqueness Proof](../docs/proofs/UNIQUENESS_PROOF.md) |
| Sacrifice zone formula | `python simulations/resonant_return.py` or see C# propagation results |
| {X,Y} → {I,Z} transfer | Standard decoherence theory; diagonal of L_D in Pauli basis |

---

*Where waves die, what remains is classical. What is classical at*
*a location, we call mass. What has mass, has gravity. The sacrifice*
*zone is the shape of this process: the edge absorbs, the interior*
*survives. Whether the process feeds itself is the open question.*

*Thomas Wicht, April 1, 2026*
