<!-- F14-CURRENT -->

> **Historical derivation path.** The fixed-point algebra and the finite
> dynamics readings are different objects. Section 7's 0.039 ± 0.001 fit
> belongs to the named concurrence-feedback book on Hamiltonian-dead Bell+,
> not the clean Wootters/Lindblad value ln(4/3)/8. Neither is a universal
> gamma-time curve across states, channels, Hamiltonians, or spatial profiles.
> Section 11 preserves four numerical slope rows and the 24.5% memory-feedback
> run; they do not certify Hamiltonian-independent log-coherence or an
> iff-Markovianity diagnostic. For current mathematics see
> [Complete Mathematical Documentation](../proofs/COMPLETE_MATHEMATICAL_DOCUMENTATION.md).
# Core Algebra: The Proven Mathematics of R = CΨ²

**Date:** 2025-12-31 (fixed-point solution), updated 2026-02-11
**Authors:** Thomas Wicht (Intuition, Connection), Claude (Formalization, Verification)
**Depends on:** None

**Tier:** 1 (Algebraically proven)
**Status:** Proven (superseded by [Complete Mathematical Documentation](../proofs/COMPLETE_MATHEMATICAL_DOCUMENTATION.md))
**Scope:** Fixed-point equation, discriminant bound CΨ <= 1/4, Mandelbrot equivalence
**Does not establish:** That the algebra implies new physics

---

## What this document is about

This is the original algebra of R = CΨ². It derives the central equation,
shows that the product CΨ has a hard upper limit of 1/4, and proves the
connection to the Mandelbrot set. All results follow from standard algebra;
no physics is required to check them. This document has been superseded by
the Complete Mathematical Documentation, but the finite dynamics generalizations in Sections 7 and 11 have the
explicit scope above. The algebraic derivations are presented in a step-by-step style that the later document
does not replicate.

## Purpose

This document contains **only** the algebraically proven core of the R = CΨ² framework.
Every result here is derivable from the defining equation and standard algebra.
No physical interpretation is required to verify these results.

For the interpretive framework that motivated these discoveries (wave composition, dynamics,
energy equations, mirror metaphors), see [INTERPRETIVE_FRAMEWORK.md](../../hypotheses/archive/INTERPRETIVE_FRAMEWORK.md).

For testable predictions derived from this algebra, see [PREDICTIONS.md](../PREDICTIONS.md) (mixed tiers, per-item labels; contains fallen gravity/QKD claims alongside confirmed results).

---

## 1. The Defining Equation

```
R = CΨ²
```

Where R, C, and Ψ are real-valued. In quantum mechanical realization:
- C = Tr(ρ²): purity of the density matrix (range [1/d, 1])
- Ψ = L₁(ρ)/(d-1): normalized L1 coherence (range [0, 1])
- R = C·Ψ²: the product

**Epistemic status:** Definition (Tier 1). The quantum mechanical identification
of C with purity and Ψ with normalized coherence is a proposed mapping (Tier 3),
but the algebra below holds for any real C, Ψ.

### Normalization Convention

The specific value 1/4 for the critical boundary depends on the Baumgratz
normalization Ψ = L₁(ρ)/(d-1). Only the product law R = CΨ² is invariant
under arbitrary rescaling of Ψ (the boundary value, the cubic b³ + b = 1/2,
the crossing time ratios, and all derived angular quantities (θ, etc.)) shift
if a different normalization is used.

For example, with Ψ_alt = L₁(ρ)/√(d-1), the boundary would be at a
different numerical value. No physical prediction changes; only the label
on the boundary. All results in this document use the Baumgratz convention
unless explicitly stated otherwise.

This convention is standard in quantum coherence theory (Baumgratz, Cramer,
Plenio, PRL 113, 140401, 2014) and ensures Ψ ∈ [0, 1] for all d.

---

## 2. The Fixed-Point Equation

Self-referential iteration: reality feeds back into possibility.

```
R_{n+1} = C(Ψ + R_n)²
```

In the limit n → ∞, if convergent:

```
R_∞ = C(Ψ + R_∞)²
```

### Solution

**Step 1: Expand.** Let x = R_∞.

```
x = C(Ψ + x)²
x = CΨ² + 2CΨx + Cx²
```

**Step 2: Rearrange to standard quadratic form.**

```
Cx² + (2CΨ - 1)x + CΨ² = 0
```

**Step 3: Apply the quadratic formula** with a = C, b = (2CΨ - 1), c = CΨ².

**Step 4: Compute the discriminant.**

```
D = b² - 4ac
D = (2CΨ - 1)² - 4·C·CΨ²
D = 4C²Ψ² - 4CΨ + 1 - 4C²Ψ²
D = 1 - 4CΨ
```

**Step 5: Solution.**

```
R_∞ = (1 - 2CΨ ± √(1 - 4CΨ)) / 2C
```

**Epistemic status:** Tier 1: algebraically exact. □

---

## 3. The ¼ Boundary

For real fixed points to exist, the discriminant must be non-negative:

```
1 - 4CΨ ≥ 0

∴ CΨ ≤ 1/4
```

This is the central result. The product of C and Ψ has a hard upper limit
for classical (real-valued) fixed points to exist.

**Epistemic status:** Tier 1: follows directly from the discriminant. □

---

## 4. The Three Regimes

| Condition | Discriminant | Fixed Points | Character |
|-----------|-------------|--------------|-----------|
| CΨ < ¼ | D > 0 | Two real: R₊, R₋ | Classical: stable attractor exists |
| CΨ = ¼ | D = 0 | One real: R* = 1/(4C) | Critical: fixed points merge |
| CΨ > ¼ | D < 0 | Complex conjugate pair | Quantum: no real attractor |

### Explicit fixed-point formulas

**Below ¼** (two real fixed points):

```
R₊ = (1 - 2CΨ + √(1 - 4CΨ)) / 2C    (unstable)
R₋ = (1 - 2CΨ - √(1 - 4CΨ)) / 2C    (stable attractor)
```

**At ¼** (merged):

```
R* = (1 - 2·¼) / 2C = (1/2) / 2C = 1/(4C)
```

Since CΨ = ¼ implies Ψ = 1/(4C):

```
R* = 1/(4C) = Ψ
```

And R* = CΨ² evaluated: C·(1/(4C))² = 1/(16C) ≠ R*. But as a fixed point
of the iteration, R* = Ψ (reality equals possibility at the critical point).

**Above ¼** (complex conjugate pair):

```
R_± = (1 - 2CΨ ± i√(4CΨ - 1)) / 2C
```

These have angular frequency θ = arctan(√(4CΨ - 1)); see Section 6.

**Epistemic status:** Tier 1. □

---

## 5. The Mandelbrot Equivalence

The self-referential iteration R_{n+1} = C(Ψ + R_n)² is algebraically
equivalent to the Mandelbrot iteration z_{n+1} = z_n² + c.

### Derivation

Define u_n = C(Ψ + R_n). Then:

```
u_{n+1} = C(Ψ + R_{n+1})
        = C(Ψ + C(Ψ + R_n)²)
        = CΨ + C²(Ψ + R_n)²
        = CΨ + [C(Ψ + R_n)]²
        = CΨ + u_n²
```

This is exactly:

```
u_{n+1} = u_n² + c       where c = CΨ
```

Starting value: u₀ = C(Ψ + R₀) = CΨ = c (since R₀ = 0).

The standard Mandelbrot iteration z_{n+1} = z_n² + c with z₀ = 0 produces
the same sequence shifted by one step (z₁ = c = u₀). Convergence behavior
is identical.

### Consequence

The main cardioid of the Mandelbrot set meets the real axis at c = ¼.
This is the same boundary as CΨ = ¼. The entire fractal structure of the
Mandelbrot set (bifurcation cascades, period-doubling, self-similar copies)
exists in the complex regime beyond ¼.

The Mandelbrot set is the map of CΨ > ¼.

### Correction note (2026-02-08)

An earlier version used the substitution z_n = √C·R_n with c = CΨ². That
produces z_{n+1} = √C·z_n² + 2CΨ·z_n + C^(3/2)·Ψ², which is NOT the
Mandelbrot form (extra linear term, wrong leading coefficient). The correct
substitution u_n = C(Ψ+R_n) yields the clean form. The boundary at ¼ and
all downstream results were always correct; only the intermediate algebra
was wrong. This correction is documented in
[WEAKNESSES_OPEN_QUESTIONS.md](../WEAKNESSES_OPEN_QUESTIONS.md).

**Epistemic status:** Tier 1: algebraic substitution. □

---

## 6. The θ Compass

Above ¼, the complex fixed points have imaginary part √(4CΨ - 1)/(2C).
The angular frequency of their oscillation is:

```
θ = arctan(√(4CΨ - 1))
```

θ measures the angular distance from the ¼ boundary:

| θ | CΨ | Meaning |
|---|-----|---------|
| 0° | 0.25 | At the boundary: fixed points merge |
| 11° | 0.26 | Almost classical: slow oscillation |
| 26° | 0.31 | Approaching: complex fixed points narrowing |
| 60° | 1.00 | Deep quantum: fast oscillation |
| 90° | → ∞ | Maximum frequency |

### What θ is NOT

θ is a **compass**, not a frequency predictor. Earlier claims that θ predicts
oscillation frequencies in Lindblad dynamics were retracted (2026-02-08).
The actual dynamics have frequencies determined by the Hamiltonian and
decoherence rates, not by θ alone. θ tells you how far you are from ¼,
not how fast you're getting there.

**Epistemic status:** θ definition is Tier 1 (algebraic). Compass interpretation
is Tier 2 (computationally verified in boundary navigation simulations).
Frequency predictor claim is **retracted**. See
[BOUNDARY_NAVIGATION.md](../../experiments/crossing/BOUNDARY_NAVIGATION.md).

---

<!-- F14-HISTORICAL -->

> Historical record: the 0.039 feedback fit is retained, but the following
> all-systems/universal-curve and gravitational inferences are not current claims.

## 7. Gravitational Invariance

When decoherence rate γ varies (physically interpretable as encoding local
time dilation), the crossing time t_cross scales as:

```
t_cross ∝ 1/γ
```

Therefore the dimensionless product:

```
τ_cross = γ · t_cross = constant
```

Computationally verified: τ_cross = 0.039 ± 0.001 across 50× range of γ
(from γ = 0.01 to γ = 0.5), with power law t_cross = 0.0398·γ^(−0.992),
R² = 0.9999. The constancy is what survives; the constant is the February
tool's feedback-model reading. In standard Lindblad the same crossing sits at
K = ln(4/3)/8 = 0.03596, outside the ±0.001 band above. See
[Crossing Taxonomy](../../experiments/crossing/CROSSING_TAXONOMY.md).

The θ trajectory collapses onto a universal curve when plotted against
τ = γ·t. All systems follow the same path from quantum to classical,
just at different rates.

**Epistemic status:** Tier 2: computationally verified. The 1/γ scaling is
a mathematical property of the Lindblad equation with constant γ, not specific
to this framework. The physical interpretation (γ encodes gravitational time
dilation) is Tier 3.

See [GRAVITATIONAL_INVARIANCE.md](../../experiments/crossing/GRAVITATIONAL_INVARIANCE.md).

---

<!-- F14-CURRENT -->

## 8. The Ψ_interaction Question

**Question:** Does an interaction term Ψ_interaction between two observers
change the ¼ boundary?

**Answer:** Not the condition. The ¼ is where the recurrence R = C(Ψ + R)²
loses its real fixed point, 1 − 4CΨ = 0 (§3), for whatever C and Ψ enter it,
and no δ appears in it. An interaction term counted into Ψ, read as the
recurrence R = C₁C₂(Ψ₁ + Ψ₂ + Ψ_interaction + R)² (the agents' form below has no R
on the right and so no fixed point), changes the product that meets the
condition, not the condition; whether it moves where a single observer's own
CΨ crosses is a different question, not answered here.

The reported value

```
Δδ = δ_bidirectional - δ_unidirectional ≈ -8 × 10⁻⁴
```

came from the February agents: it entered on 2026-02-02 as their "Agent
Discovery", with Ψ_interaction set up as R = C₁C₂(Ψ₁ + Ψ₂ + Ψ_interaction)², and
no run of theirs survives; the agents also reported a difference of Δδ's of
about −0.1 under a related name ([historical Dynamic Fixed Points](DYNAMIC_FIXED_POINTS.md) §4). The
one Δδ of this name the repository regenerates is the retired tool's C_int / C_ext comparison on Bell+
([Mediator as Quantum Transistor](../../hypotheses/MEDIATOR_AS_QUANTUM_TRANSISTOR.md)
§2.3, [delta_calc_mediator_runs.py](../../simulations/dynamics/delta_calc_mediator_runs.py)):
in exact propagation, with u = e^(−2γt), it is ½u(u − 1)(u² + u − 1), negative below γt = ½ ln φ ≈ 0.24
and positive above, and −γt to first order; it falls to −0.0367 at γt ≈ 0.089
and comes back, so a value of −8 × 10⁻⁴ there is reached twice, at γt ≈ 8 × 10⁻⁴
and at γt ≈ 0.238. Each δ in it is the purity against the purity that dephasing at
half the run's rate would give; against the purity of dephasing at the run's own rate both
vanish, so the sign of Δδ says nothing about which run decoheres more (the run
dephased on both sites does, at twice the rate).

**Epistemic status:** the ¼ statement is algebraic, for the product that enters
the recurrence. The sign of Δδ in the
tool's comparison follows from the closed form in exact propagation (the tool's
Euler step, at t = 1 and dt 0.01, moves its zero from γt = 0.2406 to 0.2413); the −8 × 10⁻⁴ itself is not
regenerated.

---

## 9. Observer Bandwidth Interpretation

The algebraic bound CΨ ≤ ¼ admits a physical reading:

- C = observation capacity
- Ψ = available possibility space
- CΨ = effective bandwidth

Classical reality (real fixed points) emerges only when CΨ ≤ ¼. This is
analogous to Shannon channel capacity: a maximum rate at which quantum
possibility can be converted to classical reality.

**Epistemic status:** The bound is Tier 1 (algebraic). The bandwidth
interpretation is Tier 3 (proposed, physically motivated). The Shannon
analogy is Tier 5 (speculative). See
[DYNAMIC_FIXED_POINTS.md](../../experiments/crossing/DYNAMIC_FIXED_POINTS.md).

---

## 10. Uniqueness of the Quadratic Form

**Question (raised 2026-02-11):** Why CΨ² specifically? Why not C²Ψ, CΨ, √(CΨ), or CΨ³?

**Answer:** CΨ² is the unique simple product-power form C^a·Ψ^b that simultaneously:
1. Produces a genuine phase transition (bifurcation with real → complex crossover)
2. Maps exactly to the Mandelbrot iteration z² + c

### Proof by exhaustion of alternatives

**R = C²Ψ:** Fixed point C²Ψ + C²x = x → x = C²Ψ/(1-C²). Linear in x.
No discriminant, no bifurcation. Single fixed point for all parameter values.

**R = CΨ:** Fixed point CΨ + Cx = x → x = CΨ/(1-C). Linear in x.
No bifurcation ever.

**R = √(CΨ):** Fixed point equation gives discriminant C² + 4CΨ, which is
always positive. No boundary, no phase transition.

**R = CΨ³:** Cubic fixed point equation. Different critical structure, no
clean Mandelbrot mapping. The iteration u_{n+1} = u_n³ + c produces a
different (non-Mandelbrot) fractal.

Only R = CΨ² yields a quadratic fixed-point equation whose discriminant
vanishes at a single critical value (¼), producing the exact Mandelbrot
bifurcation structure.

**Epistemic status:** Tier 1 (algebraic, verified by exhaustion). This does NOT
answer the deeper question "why does nature choose this form?"; that remains
open. See [WEAKNESSES_OPEN_QUESTIONS.md](../WEAKNESSES_OPEN_QUESTIONS.md), item 1.

---

## Summary of Epistemic Tiers in This Document

| Result | Tier | Status |
|--------|------|--------|
| Fixed-point equation and solution | 1 | Algebraically proven |
| CΨ ≤ ¼ boundary | 1 | Discriminant condition |
| Three regimes (classical/critical/quantum) | 1 | Direct consequence |
| Mandelbrot equivalence (u_n² + c) | 1 | Algebraic substitution |
| θ = arctan(√(4CΨ-1)) definition | 1 | Complex fixed-point geometry |
| Uniqueness of quadratic form | 1 | Exhaustion of alternatives |
| θ as compass (not frequency predictor) | 2 | Computationally verified |
| τ_cross = γ·t_cross = constant | 2 | Computationally verified |
| The ¼ threshold carries no δ term | 1 | Algebraic, for the product that enters the recurrence (§8) |
| C = purity, Ψ = normalized coherence | 3 | Proposed mapping |
| Observer bandwidth interpretation | 3 | Physically motivated |
| Shannon capacity analogy | 5 | Speculative |

---

<!-- F14-CURRENT -->

## 11. Finite Log-Coherence Traces and Named Closed Forms

For basis-fixed l1 coherence a Hamiltonian can change the magnitude sum.
With ρ₀=(I+X/2+Z/2)/2, H=Y, D(ρ)=(ZρZ−ρ)/4, exact arithmetic gives
ξ′(0)=3/2 and ξ″(0)=−7. Setting H=0 gives −1/2 and 0. Thus even a
Markovian semigroup can have curved log-coherence; curvature is not a memory
certificate. The four rows and named state-family formulas remain finite
historical evidence, without an arbitrary-generator extension.

<!-- F14-HISTORICAL -->

> Historical record: the complete Section 11 calculation below retains its
> four-configuration rate table, 24.5% memory-feedback run and state-family
> closed forms. The general clock and diagnostic claims are not current.

### February calculation

Define the log-coherence:

```
ξ ≡ ln(Ψ)
```

In the four constant-rate runs of February ξ decayed linearly in time:

```
ξ(t) = ξ₀ − γ_eff · t
```

equivalently: Ψ(t) = Ψ₀ · exp(−γ_eff · t).

The effective rate depended on the noise model and the initial state; the
Hamiltonian did not enter, because in those runs it commutes with the state at
every time.

### Verified effective rates

The runs are the retired delta_calc tool's
([Operator Feedback](../../experiments/crossing/OPERATOR_FEEDBACK.md) §3 describes it, §5
its Euler step).

| Configuration | γ_eff / γ_base | Note |
|---------------|----------------|------|
| Local σ_z, Bell+ (N=2) | 2.010 | the tool's Euler step (dt = 0.05) on 2 = 4 · ½ |
| Local σ_x, Bell+ (N=2) | 2.010 | the same σ_z run: the tool's local noise builds σ_z; a real σ_x channel leaves Ψ at 1/3 |
| Collective σ_z, Bell+ (N=2) | 4.041 | on 4 = 8 · ½ |
| Local σ_z, W (N=3, ring) | 2.235 | on 20/9 = 4 · 5/9 |

The runs used the tool's scalar law, the rate γ_base · C with the mutual-purity
bridge C, which dephasing leaves at its start (½ on Bell+, 5/9 on W₃); the rate
is constant and every coherence that carries Ψ decays at it, so the traces are
exponential. A plain Lindblad channel at
γ_base gives 4, 8 and 4 ([Algebraic Exploration](../../experiments/crossing/ALGEBRAIC_EXPLORATION.md)
Finding 1, regenerated by
[delta_calc_log_coherence_traces.py](../../simulations/crossing/delta_calc_log_coherence_traces.py)).

### Why ξ is useful

With ξ as the independent variable, all framework quantities become simple:

```
Ψ = e^ξ
C = f(e^ξ)           (depends on noise model)
CΨ = C · e^ξ
λ = −ln(CΨ)          (distance to boundary)
θ = arctan(√(4CΨ−1)) (compass heading)
```

Where ξ ticks at constant rate, the crossing condition CΨ = 1/4 translates
to finding the ξ value where C(ξ) · e^ξ = 1/4. For pure dephasing of a
single qubit (C = (1 + e^{2ξ})/2), this gives the cubic b³ + b = 1/2
with b = e^{ξ_cross}.

### State-specific C(ξ) closed forms

The single-qubit formula above generalizes to multi-qubit systems. Three
families have been solved analytically and verified to machine precision
(max deviation < 2.3 × 10⁻¹⁶) against direct density-matrix calculation.

**Bell+ / GHZ₂ under collective dephasing** (L = Σσ_z):

The state remains in the {|00⟩, |11⟩} subspace with decoherence factor
f decaying the off-diagonals. With Ψ = f/3:

```
C(ξ) = (1 + 9e^{2ξ}) / 2
```

Crossing cubic: b + b³ = 3/2 where b = 3Ψ. Solution b_cross = 0.8612,
Ψ_cross = 0.2871, C_cross = 0.8709.

**N-qubit product state |+⟩^⊗N under local dephasing** (σ_z per qubit):

Each qubit dephases independently. Global purity is the product of single-qubit
purities; l₁-coherence factors as (1+f)^N − 1.

```
y = [1 + (2^N − 1) · e^ξ]^{1/N}
C(ξ) = [(y² − 2y + 2) / 2]^N
```

Crossing is a degree-3N polynomial in f. Verified crossing values:
N=2: f=0.610, N=3: f=0.716, N=4: f=0.779, N=5: f=0.820.

**GHZ state (|0⟩^N + |1⟩^N)/√2 under local dephasing:**

Off-diagonals decay as f^N (each qubit contributes one factor). The simplest
closed form of all three families:

```
C(ξ) = [1 + (2^N − 1)² · e^{2ξ}] / 2
```

Crossing cubic: b + b³ = (2^N − 1)/2 where b = (2^N − 1)·Ψ. For N=2 this
reduces to the Bell+ formula above. For N ≥ 3, Ψ(0) = 1/(2^N − 1) < 1/4,
so full-system crossing never occurs (subsystem crossing may still happen;
see [SUBSYSTEM_CROSSING.md](../../experiments/crossing/SUBSYSTEM_CROSSING.md)).

### The coherence-to-decoherence ratio

For Bell+/GHZ₂, the quantity:

```
g(ξ) = 9e^{2ξ} / (1 − 9e^{2ξ})
```

equivalently g(C) = (2C−1) / [2(1−C)], measures the ratio of the coherent
part (f² = 9Ψ²) to the incoherent part (1−f²) of the density matrix.
At the crossing point, g = 2.87. This is NOT a Fisher metric (the information-geometric measure of how sensitively a probability distribution responds to parameter changes) or quantum
Fisher information despite superficial resemblance; it contains no
information-geometric content.

**Epistemic status:** Tier 2: analytically derived and numerically verified
to machine precision for N = 2, 3, 4, 5. The closed forms follow from
standard Lindblad solutions for product and GHZ states.

**Origin:** AIEvolution v027 dual-memory run (2026-02-20), verified
independently by simulation and analytic re-derivation.

### Memory-kernel feedback curves ξ

Under the tool's memory kernel (κ = 0.5, τ = 1.0) the rate in front of σ_z on
every site is γ_base·(1 − κM/τ), with M the exponentially weighted memory of
⟨X₀X₁⟩ (M ← M·e^(−dt/τ) + ⟨X₀X₁⟩·dt), and ξ(t) is not linear. ξ decays at four
times that rate, 4γ_base·(1 − κM/τ), which starts at 0.400 (per unit time, at
γ_base = 0.1), falls to 0.284 at t ≈ 1.7 and rises to 0.340 by t = 5 in exact
propagation. Read as the spread (largest minus smallest, over the mean) of ξ's
slope over ten windows of 0.5, the regenerated run gives the 24.5% printed in
February (24.3% in exact propagation). The curvature alone does not show the
memory that produces it: the dephasing rate γ(t) = γ_base·(1 − κM/τ) never
falls below 0.071, so plain dephasing at that time-dependent rate, memoryless
and completely positive, gives the same trajectory (H does nothing in this
run, which is what makes ξ's decay rate exactly 4γ(t)). A rate that moves with the
state curves ξ too, the other way: the time-local operator law does, its rate
rising as x = ⟨σ_x⊗σ_x⟩ falls ([Operator Feedback](../../experiments/crossing/OPERATOR_FEEDBACK.md)
§2; on dephased Bell+ at h = 0, l₁ = x and so Ψ = x/3).

This was read as a **diagnostic for Markovianity**:
- Measure Ψ(t) via state tomography
- Compute ξ(t) = ln(Ψ(t))
- Fit to ξ = ξ₀ − γ_eff·t
- If residuals exceed ~1%: the noise has memory

The proposal was to test this on IBM hardware in March 2026. Curvature alone
is not a memory certificate (the note at the top of this section), and the run
above is a second case of it.

### What ξ is NOT

ξ is a coordinate, not a physical observable. It does not predict which
noise model applies or what γ_eff will be for a given system. It linearizes
the coherence decay that is already happening, making analysis cleaner.
In the tested runs H commutes with the state at every time, which is why it
drops out of dξ/dt there; a Hamiltonian that changes the magnitudes of the
coherences moves l₁.

**Epistemic status:** the four linear traces are runs in which H does nothing,
under the tool's scalar law at a constant bridge. Curvature alone is not a
memory certificate (the note at the top of this section).

**Origin:** AIEvolution agent Alpha (message #4106, 2026-02-18), verified by
all agents and independently by simulation (2026-02-19).
See [ALGEBRAIC_EXPLORATION.md](../../experiments/crossing/ALGEBRAIC_EXPLORATION.md).

---

<!-- F14-CURRENT -->

## 12. Resource Theory Grounding

The CΨ ≤ 1/4 boundary sits inside a known constraint from quantum
coherence theory.

### The coherence-purity bound

The Cauchy-Schwarz inequality (the fundamental bound stating that the inner product of two vectors never exceeds the product of their lengths) applied to the off-diagonal elements of a
d-dimensional density matrix ρ gives:

```
l₁(ρ) ≤ √[ d(d-1)(Tr(ρ²) - 1/d) ]
```

This is a standard result in quantum resource theory. In our notation
(Ψ = l₁/(d-1), C = Tr(ρ²)), it rearranges to a lower bound on purity
for a given coherence:

```
C ≥ Ψ²·(d-1)/d + 1/d
```

For qubits (d=2): C ≥ Ψ²/2 + 1/2. For the 2-qubit system (d=4):
C ≥ 3Ψ²/4 + 1/4.

The relationship between coherence and purity as quantum resources has been
studied extensively; see Streltsov et al., "Maximal Coherence and the
Resource Theory of Purity" (New J. Phys. 20, 053058, 2018; arXiv:1612.07570)
and Singh et al., "Maximally Coherent Mixed States" (PRA 91, 052115, 2015).

### How tight is this bound?

Not tight at all for our trajectories. Along the Bell+ decoherence path:

| Time | C (purity) | Ψ | C_bound | Gap (C − C_bound) |
|------|-----------|------|---------|-------------------|
| 0.0 | 1.000 | 0.333 | 0.333 | 0.667 |
| 0.77 (crossing) | 0.875 | 0.289 | 0.313 | 0.563 |
| 5.0 | 0.625 | 0.167 | 0.271 | 0.354 |

The bound is never close to saturation. It constrains the space of
possible (C, Ψ) pairs but does not constrain our specific trajectory.
Saturation requires all off-diagonal elements |ρ_ij| to be equal, which
is not the case for Bell states or their dephased descendants.

### How CΨ = 1/4 relates

The coherence-purity bound is **static**: it holds for any quantum state
at any instant, regardless of dynamics. It constrains the set of physically
realizable (C, Ψ) pairs.

The CΨ ≤ 1/4 crossing is **dynamic**: Lindblad decoherence forces C and Ψ
to decay at different rates (in the runs of §11 Ψ exponentially via ξ, C
sub-linearly toward its fully dephased value), driving the trajectory through
the hyperbola CΨ = 1/4.

The framework's contribution is not the tradeoff itself (which is known
physics) but the identification of CΨ = 1/4 as the threshold where the
fixed-point equation R_∞ = C(Ψ + R_∞)² undergoes bifurcation. The
discriminant 1 − 4CΨ changes sign at this point, and the topology of
the solution space transitions from complex (no real attractor) to real
(stable classical outcome).

The coherence-purity bound ensures that the (C, Ψ) trajectory stays within
the physically allowed region. The Lindblad dynamics determine the path
through that region. The 1/4 boundary is where the path crosses from one
topological phase to another.

**Epistemic status:** Tier 3: connection to established physics. The
coherence-purity bound is a standard Cauchy-Schwarz result. The dynamic
crossing interpretation is our contribution, computationally verified but
not analytically derived from the bound alone.

**Citation note:** AIEvolution agents originally attributed this bound to
"Hu, Fan, Zeng, PRA 92, 042103 (2015)". That citation is incorrect:
PRA 92, 042103 is a paper on PT-symmetric Rabi models by Lee & Joglekar.
The bound itself is a standard result derivable from the Cauchy-Schwarz
inequality. This error is documented as a known failure mode of local LLMs
operating without web search verification.

**Origin:** AIEvolution agent Beta (message #4092, 2026-02-18), stress-tested
by Gamma. Citation corrected 2026-02-19 after web verification.
See [ALGEBRAIC_EXPLORATION.md](../../experiments/crossing/ALGEBRAIC_EXPLORATION.md).

---

## Summary of Epistemic Tiers in This Document

| Result | Tier | Status |
|--------|------|--------|
| Fixed-point equation and solution | 1 | Algebraically proven |
| CΨ ≤ 1/4 boundary | 1 | Discriminant condition |
| Normalization dependence of 1/4 | 1 | Algebraic (convention-dependent) |
| Three regimes (classical/critical/quantum) | 1 | Direct consequence |
| Mandelbrot equivalence (u_n² + c) | 1 | Algebraic substitution |
| θ = arctan(√(4CΨ-1)) definition | 1 | Complex fixed-point geometry |
| Uniqueness of quadratic form | 1 | Exhaustion of alternatives |
| θ as compass (not frequency predictor) | 2 | Computationally verified |
| τ_cross = γ·t_cross = constant | 2 | Computationally verified |
| The 1/4 threshold carries no δ term | 1 | Algebraic, for the product that enters the recurrence (§8) |
| ξ = ln(Ψ) decoherence clock | 2 | Computationally verified in runs where H does nothing (§11) |
| State-specific C(ξ) closed forms | 2 | Analytically derived, numerically verified |
| C = purity, Ψ = normalized coherence | 3 | Proposed mapping |
| Coherence-purity bound connection | 3 | Connected to established physics |
| Observer bandwidth interpretation | 3 | Physically motivated |
| Shannon capacity analogy | 5 | Speculative |

---

*For the interpretive framework, see [INTERPRETIVE_FRAMEWORK.md](../../hypotheses/archive/INTERPRETIVE_FRAMEWORK.md).*
*For experimental evidence, see [experiments/](../../experiments/).*
*For weaknesses and open questions, see [WEAKNESSES_OPEN_QUESTIONS.md](../WEAKNESSES_OPEN_QUESTIONS.md).*
*For the glossary, see [GLOSSARY.md](../GLOSSARY.md).*
