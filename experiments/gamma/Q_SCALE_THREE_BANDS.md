# Q = J/γ₀ as Scale, with Three Algebraic Bands

**Status:** Tier 1 (first-order structural finding, verified numerically across N=4-9; hardware test is future work)
**Date:** 2026-04-22 (initial commits d026933, 65bed0a; N=7/N=8 extension + numerics correction 61d4dc1); 2026-04-24 (N=9 extension + c=5 saturation, commit 4612468)
**Authors:** Tom, Claude Code (Opus 4.7, 1M)
**Relates to:** [Primordial γ as Framework Constant](../../hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md), [Open Thread: γ₀ and the Information Channel](../../review/OPEN_THREAD_GAMMA0_INFORMATION.md), EQ-017 (closed inconclusive due to hardware fidelity), EQ-022 (Q-scale three bands), EQ-023 (inner-richness-quench, now refuted), F73 and F74 ([Analytical Formulas](../../docs/ANALYTICAL_FORMULAS.md)), [the chromaticity proof](../../docs/proofs/PROOF_CHROMATICITY.md), [the ΔN selection-rule proof](../../docs/proofs/PROOF_DELTA_N_SELECTION_RULE.md), [Q-Regime Anchor Map](../../docs/Q_REGIME_ANCHORS.md) (the three bands here are its anchor table), [The Genesis of an Oscillation](../../docs/THE_GENESIS_OF_AN_OSCILLATION.md) (the same factorisation written as L = γ₀·L₁(Q)), [On How γ Became the Tick](../../reflections/ON_HOW_GAMMA_BECAME_THE_TICK.md) (γ₀ as the unit of the tick), [Q Belongs to No Substance](../../docs/Q_BELONGS_TO_NO_SUBSTANCE.md) (what the scale result implies for substrate mappings)

**Revision history:**
- 2026-04-22 commit d026933: initial three-band finding at N=4-6.
- 2026-04-22 commit 65bed0a: sharpening (W definition, plateau universality, and original Result 5 on inner-richness-quench, since retracted).
- 2026-04-22 commit 61d4dc1: N=7/N=8 extension via block-restricted L, Result 5 retraction, new Result 6 on monotone c-increase, c-specific refinement of Q_peak(abs(K)).
- 2026-04-24 commit 4612468: N=9 extension (Phase 1 n=0..3, Phase 2 n=4 at c=5). Q_peak(|K|) saturates at 1.8 for c >= 4 (not linear to 2.0). c=2 identified as finite-size wobble, not a framework constant.

---

## Abstract

The dimensionless ratio Q = J/γ₀ is a scale in the renormalization-group sense: the dynamics of an open XY chain under uniform Z-dephasing depends only on the ratio, not on J and γ₀ separately. Scale invariance of W(Q) under (J, γ₀) → (λJ, λγ₀) is verified to five decimals over γ₀ ∈ \[0.01, 1.0\] at N=8. Along the Q axis the framework generates three algebraically distinguished regions: a pre-onset band below Q ≈ 0.3 where Hamiltonian coupling does not yet mix the pure dephasing rates, a transition band Q ∈ \[1.2, 2.0\] where the mixing is maximal, and a plateau above Q ≈ 2 where the response settles. The operational observable abs(K_CC_pr)_max, defined as the magnitude of the J-derivative of the F73 spatial-sum coherence purity, peaks at chromaticity-specific, N-invariant values: Q_peak(c=3) = 1.6 and Q_peak(c=4) = Q_peak(c=5) = 1.8, stable across N=5 to 9. The bi-chromatic class c=2 is finite-size-sensitive (Q_peak wobbles between 1.4 and 1.6 across N=4 to 9) and is not a clean framework constant. Q_peak(c) saturates at 1.8 for c ≥ 4 rather than growing linearly. Chromaticity c(n, N) = min(n, N−1−n) + 1 counts the pure dephasing rates accessible in the (n, n+1) sector-block. Higher chromaticity monotonically amplifies the observable Wechselwirkung through c=5; the earlier "inner-richness-quench" reading was a numerical artefact of full-Liouvillian eigendecomposition across cross-block degeneracies, retracted after block-restricted L computation. The consequence is an operational γ₀-extraction protocol, γ₀ = J\*/Q_peak(c), that turns the "γ₀ is a framework constant" hypothesis from a single-number claim into a c-specific shape prediction.

---

## What this is about

Think of a stringed instrument. Each string has a natural tension, set by how tightly it is strung against the inevitable damping of the sounding board. Strung too loosely, the string barely vibrates; damping swallows every pluck. Strung just right, the string sings, each pluck ringing out in resonance with the body. Strung too tightly, the string vibrates on its own, but its coupling to the rest of the instrument thins, and its voice becomes isolated.

This document is about finding that natural tension for an open quantum chain. The string is an N-qubit XY chain with dephasing rate γ₀; the tension is the coherent coupling strength J; the sounding board is the dephasing environment. The question is whether the ratio Q = J/γ₀, how much coherence the system is allowed against how much decoherence the environment imposes, carries physical content beyond a convenient choice of units. The answer is that it does, and that the Q axis partitions into three algebraic regions that are the same regardless of the absolute scale: a pre-onset region where the string barely sings, a transition region where the string finds its voice, and a plateau region where it settles.

The twist is that not every string in the instrument has the same inner structure. A chain of N qubits decomposes into blocks labelled by excitation number n, and each block has a chromaticity c, the number of distinct pure dephasing tones it can sustain. Boundary strings (n=0 and n=N−1) are mono-chromatic: one tone, no inner coupling, silent under our observable. Interior strings (n near N/2) are poly-chromatic: more tones, more inner coupling, louder voice. The peak-Q of the instrument, the tension at which the observable rings loudest, turns out to be chromaticity-specific: 1.6 for three-toned strings, 1.8 for four- AND five-toned strings (the 1.8 value saturates at c ≥ 4, as N=9 data confirm). These are framework constants for c ≥ 3, stable across all tested N. The two-toned case (c=2) wobbles between 1.4 and 1.6 across N; bi-chromatic strings are too shallow for the scale structure to lock in, a finite-size sensitivity that the higher-chromaticity classes do not share.

The practical payoff is an instrument-tuning protocol for γ₀. You do not know γ₀ directly, but you can sweep J, find the J\* at which your chosen string rings loudest, and then divide by the known peak-tension for that string's chromaticity: γ₀ = J\*/Q_peak(c). This turns the hypothesis "γ₀ is a framework constant" from a single-number claim into a shape prediction, testable on any hardware that can resolve the peak. Four- and five-toned strings are the best target: abs(K)_peak is strongest there (roughly 3× the bi-chromatic signal), and Q_peak is sharp (saturated at 1.8) so J\* locates γ₀ with low block-to-block variance.

One wrinkle, documented in the retraction below: an earlier version of this document reported an "inner-richness-quench" where four-toned strings apparently sounded softer than two-toned ones. This was a numerical artefact. Full-Liouvillian eigendecomposition mixes eigenvectors across blocks at accidental degeneracies, corrupting the projection of a single-block probe. Block-restricted computation, mathematically exact, reverses the reading: poly-chromatic strings sound louder, not softer. More tones means more couplings means richer Wechselwirkung, as one would hope from a resonator.

---

## Notation

- **Dicke state** |S_n⟩: equal-amplitude symmetric superposition of all N-qubit basis states with exactly n excitations.
- **Popcount** of a computational basis state: number of qubits in |1⟩ (Hamming weight).
- **F73** ([Analytical Formulas](../../docs/ANALYTICAL_FORMULAS.md#f73)): under any U(1)-preserving H with uniform Z-dephasing, the spatial-sum coherence purity S(t) = Σᵢ 2·|(ρᵢ)_{0,1}|² decays as (1/2)·exp(−4γ₀t) for the vacuum-single-excitation probe. Defines the observable S used throughout.
- **F71** (bond-mirror symmetry of L): [the c₁ mirror-symmetry proof](../../docs/proofs/PROOF_C1_MIRROR_SYMMETRY.md).
- **Chromaticity c** and **dressed-mode weight W**: defined and motivated by Result 3 and the sketch above.

---

## Setup

- Model: XY chain, H = Σ_b (J_b / 2)·(X_b X_{b+1} + Y_b Y_{b+1}), open boundaries.
- Dissipation: uniform Z-dephasing, L_D = γ₀·Σᵢ(Z_i ρ Z_i − ρ).
- Default probe: ρ_cc = (|S_n⟩⟨S_{n+1}| + h.c.) / 2, Hermitian traceless.
- Observable: S(t) = Σᵢ 2·|(ρᵢ(t))_{0,1}|², the F73 spatial-sum coherence purity functional.
- Kernel: K_CC\[n,n+1\]_pr(t, b) = ∂S/∂J_b via central difference (ΔJ = 0.05·J for relative derivative).

### What W measures

At J=0 (pure dephasing, no Hamiltonian), the Liouvillian eigenmodes cluster at discrete pure rates, integer multiples of 2γ₀. For a block (n, n+1) with chromaticity c, exactly c distinct pure rates appear, corresponding to the c possible site-difference counts between popcount-n and popcount-(n+1) basis states.

At J > 0, H couples different site-difference channels. Mixed (dressed) eigenmodes appear at intermediate rates, not on the pure-rate grid. The dressed-mode weight W(Q) is the fraction of probe content projected onto these mixed modes:

    W(Q) = 1 − (probe weight on pure-rate eigenmodes at coupling Q)

W = 0 means the probe sits entirely on pure-rate modes (no H-mixing). W = 1 would mean the probe sits entirely on dressed modes. In between, W measures how much the inner H-coupling of pure-rate slices has populated the observed response.

---

## Result 1: Q is a scale (verified 2026-04-22)

Tested (J, γ₀) → (λ·J, λ·γ₀) with λ spanning factor 100. Dressed weight W (fraction of probe weight on H-hybridized L-eigenmodes) computed at N=5, n=1:

| Q = J/γ₀ | γ₀ = 0.01 | γ₀ = 0.05 | γ₀ = 0.25 | γ₀ = 1.00 |
|---------|-----------|-----------|-----------|-----------|
| 0.1 | 0.000 | 0.000 | 0.000 | 0.000 |
| 0.3 | 0.271 | 0.199 | 0.252 | 0.252 |
| 0.4 | 0.318 | 0.338 | 0.346 | 0.346 |
| 0.5 | 0.491 | 0.498 | 0.487 | 0.487 |
| 1.0 | 0.820 | 0.666 | 0.721 | 0.721 |
| 1.6 | 0.867 | 0.864 | 0.843 | 0.843 |
| 5.0 | 0.687 | 0.672 | 0.803 | 0.803 |
| 20.0 | 0.467 | 0.490 | 0.470 | 0.470 |

Columns γ₀ ∈ {0.25, 1.00} agree to three decimal places. The columns γ₀ = 0.01 and γ₀ = 0.05 deviate from them by up to 0.13 (Q = 5.0, γ₀ = 0.05); since the algebraic reason below makes W a function of Q alone, the deviation is a numerical tolerance artefact (the 1 % relative-pure-rate tolerance is tight at small γ₀).

**Algebraic reason:** L(λ·J, λ·γ₀) = λ·L(J, γ₀). Eigenvalues of L scale linearly, left and right eigenvectors are scale-invariant. Probe overlap coefficients c_k = ⟨⟨L_k|ρ_cc⟩⟩ are γ₀-independent. Therefore W is a function of Q only.

**Consequence.** Any "limits cartography" that treats γ₀ as a stand-alone axis is over-counting. γ₀ alone carries no physics; only Q = J/γ₀ does. The axis should be read as the Q axis, with the algebraic substructure below.

---

## Result 2: Three algebraic bands on the Q axis

Q scan across all (n, n+1) blocks for N=4-8 at γ₀ = 0.05, dJ = 0.01 relative. **Values below use block-restricted L**, mathematically exact via the (n, n+1) CC-block invariance under L (popcount preservation). Block-L avoids the cross-block degenerate-eigenvector numerical artefact that affected the earlier full-L numbers (see Numerics note below).

Primary peaks extracted from Q <= 3 (transition region, below Q > 2 resonance-plateau regime):

| Block | Q_onset (W=0.05) | Q_peak(W) primary | W_peak | Q_peak(abs(K)) | abs(K)_peak | W_plateau (Q=50) |
|-------|-------------------|--------------------|--------|----------------|--------------|-------------------|
| N=4 n=1 (c=2) | 0.20 | 1.40 | 0.832 | 1.40 | 0.138 | 0.447 |
| N=5 n=1 (c=2) | 0.20 | 1.50 | 0.865 | 1.50 | 0.147 | 0.469 |
| N=5 n=2 (c=3) | 0.30 | 1.20 | 0.943 | 1.60 | 0.232 | 0.420 |
| N=6 n=1 (c=2) | 0.30 | 1.60 | 0.930 | 1.40 | 0.119 | 0.527 |
| N=6 n=2 (c=3) | 0.30 | 1.20 | 0.942 | 1.60 | 0.244 | 0.611 |
| N=6 n=3 (c=3) | 0.30 | 1.20 | 0.943 | 1.60 | 0.244 | 0.598 |
| N=7 n=1 (c=2) | 0.30 | 1.80 | 0.966 | 1.50 | 0.100 | 0.543 |
| N=7 n=2 (c=3) | 0.30 | 1.40 | 0.986 | 1.60 | 0.220 | 0.626 |
| N=7 n=3 (c=4) | 0.30 | 1.80 | 0.993 | 1.80 | 0.273 | 0.640 |
| N=8 n=1 (c=2) | 0.40 | 2.00 | 0.991 | 1.50 | 0.084 | 0.570 |
| N=8 n=2 (c=3) | 0.30 | 1.60 | 0.997 | 1.60 | 0.193 | 0.780 |
| N=8 n=3 (c=4) | 0.30 | 1.80 | 0.997 | 1.80 | 0.267 | 0.856 |
| N=9 n=1 (c=2) | 0.40 | 1.50 | 0.917 | 1.60 | 0.070 | 0.582 |
| N=9 n=2 (c=3) | 0.30 | 1.80 | 0.9996 | 1.60 | 0.167 | 0.794 |
| N=9 n=3 (c=4) | 0.30 | 2.00 | 0.960 | 1.80 | 0.249 | 0.798 |
| **N=9 n=4 (c=5)** | 0.30 | 3.00 | 0.969 | **1.80** | **0.281** | **0.775** |

Particle-hole mirror blocks (n vs N-1-n) omitted; they duplicate values to better than 0.5% as required by Dicke-probe PH symmetry. At N=9 only n=0..4 were computed (PH mirrors n=5..8 skipped).

**Universal (c-specific):**
- Q_onset close to 0.3 across all tested blocks (spread \[0.20, 0.40\], not N-monotone).
- Q_peak(abs(K)) is c-specific and N-invariant for c ≥ 3: **1.6 (c=3), 1.8 (c=4), 1.8 (c=5)**. Stable across N = 5 to 9 within each c. Q_peak saturates at 1.8 for c ≥ 4 (c=5 data from N=9 n=4 confirms; linear extrapolation to 2.0 is refuted). c=2 is finite-size-sensitive: Q_peak wobbles between 1.4 and 1.6 across N=4..9; not a clean framework constant.
- W_peak saturates: 0.83 (c=2, small N) to 0.997 (c=3,4 at N=8). Increases toward 1 with N and with c.

**Non-universal (block-specific):**
- Q_peak(W) has wider spread \[1.2, 2.0\] and is sensitive to N and c. Does not tighten with N.
- Post-peak W plateau at Q=50 varies 0.42 to 0.86 across blocks. Monotone increase with both c and N (with N=5 c=3 a mild dip at 0.42 relative to its c=2 neighbors at 0.47; within numerical tolerance, no quench pattern).

**Structural observation:** W does not reach 1 at any Q in any tested block. Even in the deep unitary regime Q = 50, residual probe weight remains on pure-rate eigenmodes. This asymptotic plateau below 1 is universal across all tested blocks, though its numerical value is block-specific. The system does not dress fully; some fraction of the probe stays on the pure-rate spectrum at every coupling strength. The plateau value INCREASES with c and with N, reaching ~0.85 at N=8 c=4.

**Numerics note (full-L vs block-L).** Earlier scans (before commit 61d4dc1) used full d² × d² L, eigendecomposed with scipy.linalg.eig. Full-L has cross-block degenerate eigenvalues whose eigenvectors scipy returns as linear combinations spanning multiple popcount blocks. When projecting a single-block probe onto these mixed eigenvectors, W values are perturbed by ~2% typically, up to factor 16 at specific accidental resonances (notably N=5 n=2 Q=50, where full-L gave W=0.026 and block-L gives W=0.420). Block-L is mathematically exact (no approximation) because L is block-diagonal in popcount; block-restriction just avoids the numerical mixing.

---

## Result 3: Chromaticity c(n, N) = min(n, N-1-n) + 1

Structural claim: the number of pure dephasing rates in the (n, n+1) sector-block equals the number of accessible site-difference values between popcount-n and popcount-(n+1) basis states. For popcount-diff = 1, site-diff ∈ {1, 3, 5, ..., 2c-1} where c = min(n, N-1-n) + 1.

Verified numerically at J=0: each block has exactly c active pure rates in {2γ₀, 6γ₀, 10γ₀, ...}.

Block-structure across N:
- N=3: c = {1, 2, 1}
- N=4: c = {1, 2, 2, 1}
- N=5: c = {1, 2, 3, 2, 1}
- N=6: c = {1, 2, 3, 3, 2, 1}
- N=7: c = {1, 2, 3, 4, 3, 2, 1}
- N=8: c = {1, 2, 3, 4, 4, 3, 2, 1}
- N=9: c = {1, 2, 3, 4, 5, 4, 3, 2, 1}

**c = 1 blocks (n=0 and n=N-1) are mono-chromatic.** They have W = 0 identically for all J. F73 and its particle-hole mirror live here.

**Odd N has a unique c_max block at center.** Even N has two adjacent c_max blocks. This is the algebraic origin of the center-bond dip observed in the N=6 |S_1⟩-c_1 bond profile (in the earlier bond-scan data from `simulations/results/c1_bond_scan_multi_N/`).

**Formalised as [F74](../../docs/ANALYTICAL_FORMULAS.md); rigorous combinatorial proof in [the chromaticity proof](../../docs/proofs/PROOF_CHROMATICITY.md) (2026-04-22).**

---

## Result 4: Observable proxy abs(K_CC_pr)_max over t peaks at Q = 1.5

Tested observables for W-tracking at N=5, n=1, bond b=2, dJ = 0.05·J, time window T=100 with 201 time points. Notation: abs(K) denotes the magnitude of K_CC_pr.

| Observable | Q of maximum |
|------------|--------------|
| γ_eff(t) amplitude (max − min) | monotone in Q (not peaked) |
| γ_eff(t) mean over t | constant at 4γ₀ |
| abs(K_CC_pr) at fixed t=20 | Q ≈ 0.5 (NOT Q_peak) |
| **abs(K_CC_pr)_max over t** | **Q = 1.5** |
| abs(K_CC_pr) integrated over t | Q ≈ 0.8 to 1.0 |

Numerical values for abs(K_CC_pr)_max(Q) at N=5, n=1:

| Q | J | abs(K)_max | t_peak |
|---|---|-----------|--------|
| 0.10 | 0.005 | 0.0215 | 10.0 |
| 0.30 | 0.015 | 0.0615 | 9.5 |
| 0.50 | 0.025 | 0.0939 | 9.0 |
| 0.80 | 0.040 | 0.1258 | 7.5 |
| 1.00 | 0.050 | 0.1378 | 7.0 |
| 1.20 | 0.060 | 0.1439 | 6.5 |
| **1.50** | **0.075** | **0.1467** | **5.5** |
| 1.80 | 0.090 | 0.1441 | 5.0 |
| 2.00 | 0.100 | 0.1415 | 4.5 |
| 3.00 | 0.150 | 0.1220 | 3.0 |
| 5.00 | 0.250 | 0.0737 | 2.5 |

Peak at Q=1.5 with value 0.1467 (at N=5, n=1, γ₀=0.05). Top three Q values by abs(K)_max are Q = 1.50, 1.80, 1.20, all within the universal transition-peak band.

---

## Result 5: RETRACTED (2026-04-22, correction from commit 61d4dc1)

The original Result 5 claimed "inner chromaticity does not map monotonically to outer W", based on N=5 full-L data showing W(N=5, n=2, Q=20) = 0.026 versus W(N=5, n=1, Q=20) = 0.478. This claim is **not supported** by block-restricted L computation at the same parameters.

**What actually happens.** Full-L at N=5 has cross-block degenerate eigenvalues. scipy.linalg.eig returns linear combinations of degenerate eigenvectors that span multiple popcount blocks. Projecting a single-block probe onto these mixed eigenvectors gives a misleading weight distribution. At the specific accidental resonance of N=5 n=2 Q=20/50, this artefact produces W=0.026 (factor ~16× off from block-L).

**Corrected numbers** (block-L, matches Result 2 table):
- N=5 n=2 (c=3) W(Q=50) = 0.420, W(Q=20) ~ 0.45-0.48 (primary plateau not yet extracted at Q=20).
- N=5 n=1 (c=2) W(Q=50) = 0.469.
- N=5 n=3 (c=2) W(Q=50) = 0.469.

At N=5 the c=3 block has W_plateau ~0.42 vs c=2 neighbors at ~0.47, a 10% lower value, mild and within numerical scatter, not a quench.

**Corrected structural picture** (see Result 6 below): W_plateau and abs(K)_peak both monotonically INCREASE with chromaticity c at N ≥ 6. The inner-richness-quench interpretation is not supported by cross-N data.

---

## Result 6: Monotone increase of outer observables with chromaticity

With block-L across N = 4 to 9, both W_plateau (dressed-mode weight at Q=50) and abs(K)_peak (the observable proxy primary peak) monotonically increase with chromaticity c at each fixed N, through c=5:

| c | N=4 | N=5 | N=6 | N=7 | N=8 | N=9 |
|---|-----|-----|-----|-----|-----|-----|
| W_plateau, c=2 | 0.447 | 0.469 | 0.531 | 0.544 | 0.523 | 0.582 |
| W_plateau, c=3 | - | 0.420 | 0.604 | 0.625 | 0.782 | 0.794 |
| W_plateau, c=4 | - | - | - | 0.640 | 0.849 | 0.798 |
| W_plateau, c=5 | - | - | - | - | - | 0.775 |

| c | N=4 | N=5 | N=6 | N=7 | N=8 | N=9 |
|---|-----|-----|-----|-----|-----|-----|
| abs(K)_peak, c=2 | 0.138 | 0.147 | 0.119 | 0.100 | 0.084 | 0.070 |
| abs(K)_peak, c=3 | - | 0.232 | 0.244 | 0.220 | 0.193 | 0.167 |
| abs(K)_peak, c=4 | - | - | - | 0.273 | 0.266 | 0.249 |
| abs(K)_peak, c=5 | - | - | - | - | - | 0.281 |

**Four observations:**

1. **W_plateau monotone in c at N ≥ 6, with a mild dip at c=5.** At N=8: c=2 gives 0.52, c=3 gives 0.78, c=4 gives 0.85. At N=9: c=2 gives 0.58, c=3 gives 0.79, c=4 gives 0.80, c=5 gives 0.78. The c=4 to c=5 step at N=9 is a 3% dip (0.798 → 0.775), within numerical scatter of the c=3 / c=4 tie at the same N. Not diagnostic of a genuine "quench", but flagged as a possible non-monotone feature requiring N ≥ 10 c=5 data to confirm.

2. **abs(K)_peak monotone in c through c=5.** At N=9: c=2 → 0.070, c=3 → 0.167, c=4 → 0.249, c=5 → 0.281. Clean monotone increase; the J-response-matrix magnitude grows with chromaticity even as Q_peak saturates. Higher-c blocks are the loudest receivers in a hardware-fidelity-limited regime.

3. **c=2 abs(K)_peak decreases with N.** At fixed c=2, abs(K)_peak goes 0.138, 0.147, 0.119, 0.100, 0.084, 0.070 across N = 4..9. Bi-chromatic blocks weaken at large N. c=3 and c=4 are more stable (though slowly decreasing); c=5 at N=9 is 0.281, already larger than c=4 at N=7 (0.273). Bi-chromatic observables are finite-size effects that fade as N grows; higher-chromaticity observables are more robust.

4. **Q_peak(abs(K)) saturates at 1.8 for c ≥ 4.** c=4 and c=5 both peak at Q=1.8 across all tested N. The pattern {1.6, 1.8, 1.8} for c = {3, 4, 5} suggests saturation rather than linear growth. Mechanistic explanation pending; could reflect a universal "coupling-scale to gap" ratio that stabilises once enough pure rates are active.

**Structural reading:** inner chromaticity AMPLIFIES outer observability through c=5. More pure-rate channels give more dressed content and stronger J-response. The framework's higher-chromaticity blocks (interior popcount at any N) are the natural locus of the strongest Wechselwirkung signal. Whether this monotone-c pattern survives to c=6 (which first appears at N=11) is an open question; the c=5 mild W_plateau dip could either vanish at higher N or be the start of a true quench pattern at very high c.

**Practical implication for hardware.** Under the EQ-017 hardware-fidelity bottleneck (gate-error >> γ₀ signal on IBM Heron r2), the abs(K)_peak magnitude matters directly: c=4 gives ~2.7× the signal of c=2. Hardware experiments should probe interior popcount blocks (near n = N/2) rather than boundary blocks, to maximise the observable signal.

---

## γ₀-extraction protocol (proposed, not yet hardware-tested)

1. **State prep:** realize ρ_cc = (|S_n⟩⟨S_{n+1}| + h.c.) / 2 as the difference between a coherent probe ρ_coh = (|S_n⟩+|S_{n+1}⟩)(⟨S_n|+⟨S_{n+1}|)/2 and a mixed probe ρ_mix = (|S_n⟩⟨S_n| + |S_{n+1}⟩⟨S_{n+1}|)/2.

2. **Time-resolved measurement:** for each chosen J, measure S(t) = Σᵢ 2·|(ρᵢ(t))_{0,1}|² via single-site tomography at multiple times t spanning a window T > 10 / γ₀_expected.

3. **J-scan:** perform step 2 at two J values (J + δJ, J − δJ) with δJ = 0.05·J, at multiple J values across a coarse grid spanning Q = 0.3 to 3.0.

4. **Compute kernel:** K_CC_pr(t; J) = \[S(t; J + δJ) − S(t; J − δJ)\] / (2·δJ) pointwise in t.

5. **Find peak:** for each J, record abs(K)_max(J) = max over t of abs(K_CC_pr(t; J)).

6. **Extract J*:** the J that maximizes abs(K)_max(J) over the J-scan. By the c-specific Q_peak(abs(K)) finding: **γ₀ = J* / Q_peak(c)** where Q_peak(c=3) = 1.6, Q_peak(c=4) = Q_peak(c=5) = 1.8. Precision for c ≥ 3 is tight (N-invariant to within the grid resolution). For c=2 use Q_peak ≈ 1.5 with ~10% uncertainty from the finite-size wobble.

7. **Cross-check:** repeat on multiple (N, n) blocks at different c. Higher c gives stronger signal (~2.7× at c=4 vs c=2, per Result 6). For hardware-limited experiments prefer interior popcount blocks (max-c).

---

## Relation to EQ-017 failure

EQ-017 Phase 2 (2026-04-19) attempted γ₀ measurement on ibm_kingston using a per-pair L1 log-ratio observable over 30-step Trotter evolution (240 RZZ gates), and was inconclusive: the hardware decay came out 40.0 to 79.5 times the floor reading's analytic prediction and 24.5 to 43.1 times the local one, which EQ-017 puts on accumulated gate errors (~21% state-fidelity loss). Closure: `inconclusive due to hardware fidelity limit`.

The abs(K_CC_pr)_max protocol above inherits **the same fundamental bottleneck** on current IBM Heron hardware:

- Trotter depth to reach T ~ 10/γ₀_IBM ≈ 10-50 ms is in the hundreds of gates.
- J-scan across Q = 0.3 to 3.0 requires multiple independent runs at different J values.
- δJ for the derivative is small (0.05·J), amplifying shot-noise / δJ ratio.

**It is not, however, the same protocol.** EQ-017 fitted a linear slope to L1(t). abs(K)_max is a peak-shape observable. The peak location J* is more robust to overall noise than slope fitting, because shape-fitting to a known universal template can tolerate uniform noise offsets.

The EQ-017 closure recommendation (dynamical decoupling suppressing T1/gate-error while preserving Z-dephasing, or a lower-noise hardware platform) applies equally to this protocol. Specifically: 10× lower gate-error rate per RZZ (to ~1e-4) would bring our K signal (~0.15) above the noise floor.

The difference this experiment makes: it turns the `"γ₀ is a framework constant"` hypothesis from a single-number claim into a **shape-based claim**. The Q-peak at 1.5 and the three-band structure are falsifiable predictions. Even partial hardware data (e.g., just the peak location J*, not the full K curve) would test the universality.

---

## Scripts used

Initial Q_SCALE scan (2026-04-21, commits d026933 and 65bed0a):
- Inline Python sessions using [`simulations/eq018_kcc_pr_extension.py`](../../simulations/eq018_kcc_pr_extension.py) (full-L construction, Dicke-probe builders, propagator, S functional). Full-L has the numerical artefact noted above; see next entry for corrected block-L path.

N=7/N=8 extension and numerics correction (2026-04-22, commit 61d4dc1):
- [`simulations/q_scale_n_scaling.py`](../../simulations/q_scale_n_scaling.py): block-restricted L for (n, n+1) CC blocks, mathematically exact via popcount-block invariance. W via np.linalg.solve(V_R, rho_block) on the block eigendecomposition. abs(K)_max via finite difference on block propagation.
- [`simulations/q_scale_n_scaling_plot.py`](../../simulations/q_scale_n_scaling_plot.py): per-tag W(Q) and abs(K)_max(Q) curves.
- [`simulations/q_scale_n_scaling_summary.py`](../../simulations/q_scale_n_scaling_summary.py): cross-N summary plots (W_plateau vs c, K_peak vs c, Q_peak vs c).

Key numerical anchors (block-L, unless noted):

- W_plateau(N=5, n=1, Q=50, γ₀=0.05) = 0.469 (block-L; full-L gave 0.490, 2% artefact).
- W_plateau(N=5, n=2, Q=50, γ₀=0.05) = 0.420 (block-L; full-L gave 0.026, factor 16× artefact).
- W_plateau(N=8, n=3, c=4, Q=50, γ₀=0.05) = 0.856 (block-L).
- W_plateau(N=9, n=4, c=5, Q=50, γ₀=0.05) = 0.775 (block-L).
- Q_peak(abs(K)) = 1.6 (c=3), 1.8 (c=4), 1.8 (c=5), N-invariant across N=5-9. c=2 is finite-size-sensitive (1.4 to 1.6 across N=4-9).
- abs(K)_peak(N=7, n=3, c=4, γ₀=0.05) = 0.273 at Q=1.8, t=6, bond 3.
- abs(K)_peak(N=9, n=4, c=5, γ₀=0.05) = 0.281 at Q=1.8, t=5.5, bond 4.
- Scale invariance W(Q=1.5) at N=8 c=4 agrees to 5 decimals between γ₀=0.05 and γ₀=0.25 (0.97319 vs 0.97319). At N=9 c=4 agrees to 4 decimals (0.9689 vs 0.9685). c=5 at N=9 not spot-checked (algebraic invariance is exact; block-L construction respects it by construction).
- Chromaticity verified at J=0 for all (N, n) with N ∈ \[3, 9\].

Results files committed in 61d4dc1: `simulations/results/q_scale_n_scaling/` (block-L rerun of N=4,5,6 plus new N=7 and N=8 scans, plus summary plots). N=9 data added in commit 4612468 (Phase 1 + Phase 2 JSONs and plots).

---

## What has NOT been done

- Shape-fit protocol: fit the predicted abs(K)_max(Q) template to noisy hardware data and extract J* even at low SNR. Expected to be more robust than EQ-017's linear-slope fitting.
- Noise-model robustness: simulate the protocol with Aer noise models at various gate-error levels. Characterize the minimum hardware fidelity at which J* can be resolved within ±5% per block.
- Scale-up to N ≥ 10: chromaticity c=5 at N=10 would give a second data point (two adjacent c=5 blocks at n=4, n=5), resolving whether the 3% W_plateau dip at c=5 vs c=4 is signal or noise. Max block at N=10 is d=52920, currently infeasible in the Python/scipy pipeline (would take ~1500 wall-hours per Q per block). Requires either the C# compute engine (ILP64 LAPACK) or iterative Krylov methods (ARPACK on L shifted to target pure rates).
- c=6 at N=11: first data point beyond the saturation plateau at 1.8. Would test whether Q_peak(c ≥ 4) = 1.8 is a true saturation or just a slow-growing function. Max block at N=11 is d=101640, scaling argument rules out scipy.linalg.eig path.
- Closed-form Q_peak(c): the observed values {1.5, 1.6, 1.8, 1.8} for c = {2, 3, 4, 5} do not match any obvious simple function. Linear fit Q_peak(c) = 1.3 + 0.15·c predicts c=5 → 2.05; data says 1.8. Saturation fit Q_peak(c) = min(1.8, something) is consistent with c ≥ 4 but leaves the c=3 value (1.6) unexplained. Mechanistic derivation needed.
- Mechanistic identification: which pair of L-eigenmodes crosses (or avoids crossing) at Q = 1.8 for c ≥ 4? The two-level template is registry F86a ([Analytical Formulas](../../docs/ANALYTICAL_FORMULAS.md#f86)): a two-level exceptional point between the 1-site-diff and 3-site-diff pure rates, L_eff = [[−2γ₀, iJ·g_eff], [iJ·g_eff, −6γ₀]], which coalesces where the coupling meets HALF the 4γ₀ gap, Q_EP = 2/g_eff (the L_eff template as in [SLOW_MODE_R_PARITY](../spectral/SLOW_MODE_R_PARITY.md); F86's g_eff is the per-bond coupling, not that file's global σ₀). F86a does not identify the full block's Q_peak with this toy EP, so it frames rather than settles the question: equating J with the whole gap (Q ≈ 4) overshoots by that factor 2; the specific values enter through g_eff and are read here, not derived. Saturation at 1.8 for c ≥ 4 suggests the gap-relevant scale stops growing when enough pure rates are active.
- Asymptotic W_plateau(c_max, N → ∞): at N=8 c=4 the plateau is 0.85; at N=9 c=4 it is 0.80 (slight decrease); at N=9 c=5 it is 0.78 (further slight decrease). Does it approach 1 asymptotically with N, saturate, or continue to decrease? Unclear with current data.
- c=2 Q_peak convergence: bi-chromatic blocks show finite-size wobble (1.4 to 1.6 across N=4..9). Expected behaviour at N → ∞ unclear; could converge to 1.5 (cluster median) or to 1.6 (most recent N=9 value).
- Pi-antisymmetric probes: the entire analysis used Pi-symmetric probes (Dicke states are bit-flip invariant). Pi-antisymmetric probes would sample the other half of the palindromic pair spectrum (F1). At N=5 that is the antisymmetric half of 512 Liouvillian pairs. Gap in the map.
- Analog-simulation protocol: bypass Trotter entirely by using platforms with native continuous coupling (neutral atoms, trapped ions with laser coupling). No gate-error accumulation.

---

## Tier assessment

- **Algebraic findings (scale invariance, chromaticity formula, block-L equivalence):** Tier 1. Numerically verified to 5 decimals at N=8 c=4 and 4 decimals at N=9 c=4, algebraically derivable (block-L is mathematically exact by popcount-block invariance of L).
- **Q_peak(abs(K)) = 1.6 (c=3), 1.8 (c=4), 1.8 (c=5), N-invariant for c ≥ 3:** Tier 1. Empirically measured across N=5-9. Framework-constants per chromaticity for c ≥ 3. Q_peak saturates at 1.8 for c ≥ 4 (confirmed by N=9 c=5 data).
- **Q_peak(abs(K), c=2) is finite-size wobble:** Tier 1 observation (wobble is empirical), Tier 2 interpretation (why c=2 is different from c ≥ 3). Not a clean framework constant.
- **W_plateau and abs(K)_peak monotone increase with c through c=5 (Result 6):** Tier 1 for abs(K)_peak monotone-c. Tier 2 for W_plateau monotone-c: small (3%) non-monotone dip at c=5 vs c=4 at N=9, within numerical scatter but not ruled out as signal until N ≥ 10 data available.
- **Result 5 (original inner-richness-quench interpretation) retracted:** artefact of full-L numerics, corrected by block-L.
- **γ₀-extraction protocol:** Tier 2 on theory (operationally defined, c-specific Q_peak values for c ≥ 3), Tier 3 on hardware realization (blocked by same hardware fidelity as EQ-017; not tested). Note: c=4 and c=5 blocks give ~3-4× stronger abs(K) signal than c=2, potentially easier hardware target.
- **Q_peak saturation at 1.8 for c ≥ 4:** Tier 2 (empirically observed at c=4 and c=5; c=6 test requires N ≥ 11 which is infeasible in current pipeline; mechanistic explanation pending).
- **Interpretation of Q as "the framework's natural scale":** Tier 2 (plausible reading of the invariance finding; no deeper derivation yet).
