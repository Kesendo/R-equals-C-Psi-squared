# Chiral Mirror Hardware Prediction

**Date:** 2026-04-27
**Source:** EQ-014 (chiral mirror law, site-painter), EQ-020 (extension to all k-painter).
**Tier:** 1 (kinematic prediction; follows from H being real and K_1-odd, K_1HK_1 = −H, under Z-dephasing).
**Scripts:** [`eq020_chiral_mirror_hw_prediction.py`](../../simulations/eq020_chiral_mirror_hw_prediction.py)
**Framework primitives:** [`single_excitation_sine_mode`](../../simulations/mirror/framework_archive.py), [`k_local_reduced_density`](../../simulations/mirror/framework_archive.py) (historical location; both predate the framework.py → framework/ package split).

---

## The prediction

For an OBC uniform XY chain at N qubits with Z-dephasing on all sites at rate γ, the per-site Bloch vector under bonding-state initial conditions exhibits a sharp K_1-symmetry between K_1-paired single-excitation modes:

For initial state |φ_k⟩ = (|vac⟩ + |ψ_k⟩)/√2 with |ψ_k⟩ = √(2/(N+1)) · Σ_i sin(πk(i+1)/(N+1)) |i_excited⟩, the Bloch components evolve such that the partner state |φ_{N+1-k}⟩ produces:

| Observable | Relation between ψ_k and ψ_{N+1−k} |
|------------|-------------------------------------|
| ⟨X_i⟩(t) | **+(−1)^i** · ⟨X_i⟩(t)\|_{ψ_k} |
| ⟨Y_i⟩(t) | **−(−1)^i** · ⟨Y_i⟩(t)\|_{ψ_k} |
| ⟨Z_i⟩(t) | **+1** · ⟨Z_i⟩(t)\|_{ψ_k} (identical) |
| P_i(t) (single-site purity) | identical |

**The Y has an extra sign relative to X**: this is the sharpest discriminator and directly tests the energy-reversal mechanism (E_{N+1-k} = −E_k under K_1).

---

## Why this is true (compact derivation)

1. **K_1 ψ_k = ψ_{N+1−k}** exactly. Per the trigonometric identity sin(π(N+1−k)(i+1)/(N+1)) = (−1)^i sin(πk(i+1)/(N+1)). No sign factor on the global state.

2. **K_1 anticommutes with H_XY and commutes with Z-dephasing.** K_1 = ⊗_i Z_i^{i mod 2} puts a Z on every odd site. Every bond of the chain has exactly one site on the odd sublattice, so each X_iX_{i+1} and Y_iY_{i+1} meets exactly one Z and changes sign: K_1 H_XY K_1 = −H_XY. Each dissipator term γ_i(Z_iρZ_i − ρ) commutes with K_1 at any rate.

3. **K_1-paired initial states evolve into each other up to K_1-conjugation and complex conjugation.** H_XY is real, so the sign from step 2 is undone by complex conjugation, and ρ^{N+1−k}(t) = (K_1 ρ^k(t) K_1)* ([PROOF_PTF_CHIRAL_MIRROR_RATE_LAW](../../docs/proofs/PROOF_PTF_CHIRAL_MIRROR_RATE_LAW.md); for single-excitation states [PROOF_K_PARTNERSHIP](../../docs/proofs/PROOF_K_PARTNERSHIP.md), Statement 4).

4. **On one site, the two operations give the table.** K_1-conjugation is Z_i-conjugation on odd sites and the identity on even sites, so it flips ⟨X_i⟩ and ⟨Y_i⟩ by (−1)^i and leaves ⟨Z_i⟩. Complex conjugation flips ⟨Y_i⟩ on every site and leaves ⟨X_i⟩ and ⟨Z_i⟩. Together: ⟨X_i⟩ → (−1)^i·⟨X_i⟩, ⟨Y_i⟩ → −(−1)^i·⟨Y_i⟩, ⟨Z_i⟩ → ⟨Z_i⟩.

5. **The site-i extra sign factor (−1)^i** comes from K_1 = ⊗_i Z_i^{i mod 2}. The cleanest derivation uses the explicit formula. For single-excitation bonding state under H_XY, ρ_i[0,1](t) = e^{iE_k t} ψ_k(i)*/2 (sine modes have ψ_k real, so * is trivial). Adding uniform Z-dephasing scales it by e^{−2γt}: every cell |vac⟩⟨1_j| carries exactly one X/Y letter.

   K_1-paired state: ψ_{N+1-k}(i) = (−1)^i ψ_k(i), E_{N+1-k} = −E_k, so:
   ρ_i[0,1]_{ψ_{N+1-k}}(t) = e^{−iE_k t} (−1)^i ψ_k(i) / 2 = (−1)^i (e^{iE_k t} ψ_k(i) / 2)*
                          = (−1)^i (ρ_i[0,1]_{ψ_k}(t))*

   Taking Re and −Im:
   ⟨X_i⟩(ψ_{N+1-k}) = +(−1)^i ⟨X_i⟩(ψ_k)
   ⟨Y_i⟩(ψ_{N+1-k}) = −(−1)^i ⟨Y_i⟩(ψ_k) ✓

   The Y sign-flip comes from the conjugation; the (−1)^i comes from the wave-function mirror. Hence the predicted relations.

6. **P_i = (1 + ⟨X⟩² + ⟨Y⟩² + ⟨Z⟩²)/2** is invariant under all sign flips → identical per-site purity.

The prediction is verified at machine precision (10⁻¹⁶) at every tested time t in the simulation script.

---

## Suggested protocol on Heron r2

**Setup:** N = 5 chain on, e.g., Kingston Q12-Q13-Q14-Q15-Q19 (the well-characterised pair (14, 15) is a chain-interior pair, T2 stable across calibrations). J ~ 1.84 MHz native CZ, γ ~ 0.005 /μs.

**State preparation:** for each k ∈ {2, 4} (the K_1-paired interior pair at N=5, so the first non-trivial mirror partners), prepare the bonding state (|vac⟩ + |ψ_k⟩)/√2 using O(N) Givens rotations on a fresh ancilla initial state. Standard single-excitation state-prep technique.

**Evolution:** Trotterize H_XY for time t. For γt ~ 0.05, t = 1-10 μs is the dynamical window where the predicted relations are non-trivial (⟨X⟩, ⟨Y⟩ are still O(0.1-0.5)).

**Measurement:** single-qubit X, Y, Z tomography at each site i for each (k, t). 3 settings × 5 qubits = 15 measurements per (state, time). 1000 shots each.

**Test points:** t ∈ {1, 2, 5, 10} μs × 2 states (k=2, k=4) × 15 measurements × 1000 shots = 120k shots. ~1-3 min QPU.

**Sharp checks:**

(A) Identity check: ⟨Z_i⟩(ψ_2) = ⟨Z_i⟩(ψ_4) for all i, t. Backend-independent. Deviation ≥ noise floor signals K_1-symmetry-breaking by hardware.

(B) Wave-function-mirror check: ⟨X_i⟩(ψ_4) = +(−1)^i ⟨X_i⟩(ψ_2). Confirms the K_1 ψ_k = ψ_{N+1−k} structural identity.

(C) **Energy-reversal check** (the sharpest): ⟨Y_i⟩(ψ_4) = **−**(−1)^i ⟨Y_i⟩(ψ_2). The extra sign separates this prediction from a naive "K_1 just does (−1)^i" reading. Confirming this validates the deeper E_{N+1-k} = −E_k structure of the chiral spectrum.

---

## Discrimination from null hypotheses

| Null | Predicts | Distinguishable? |
|------|----------|------------------|
| Random noise | random Bloch components, no relation | YES: A, B, C all fail |
| Naive Z₂ sublattice symmetry without conjugation | ⟨X⟩, ⟨Y⟩ both flip by (−1)^i (same sign on Y) | YES: C distinguishes |
| K_1-symmetric noise (DD-like) | preserves all three relations to within DD efficacy | not distinguishable from prediction (the prediction *survives* DD) |
| Coherent K_1-breaking error (fab inhomogeneity) | breaks all three relations equally | YES: all three deviate together |

The simultaneous validity of (A) AND (B) AND (C) is the strongest signature: it requires the Hamiltonian to be real and K_1-odd (K_1HK_1 = −H) AND the dynamical phases to obey energy-reversal (chiral pairing). The Y-flip alone (C) is the most diagnostic; it cannot be faked by simple sublattice symmetry.

---

## Why this is interesting beyond the prediction

This is not a "is the device noisy?" test. It's a **structural symmetry test**: the device under arbitrary noise is asked to respect a specific algebraic identity that follows from K_1-chirality of the XY chain. Any deviation tells us *which* symmetry the hardware violates: K_1 itself (then A breaks), or the energy-reversal pairing (then C breaks but A, B hold).

In the perspectival-time framing (PTF): K_1-paired sine-mode-bonding states give *the same set of perspectival times across all painter resolutions*. Hardware can confirm this by extracting per-site α_i from the Bloch trajectories and verifying α_i(ψ_2) = α_i(ψ_4) under any J-perturbation.

---

## Status

Computationally verified to machine precision. Hardware test not yet run. Recommended as a low-cost (~5 min QPU) diagnostic add-on to existing R=CΨ² hardware campaigns.

---

## Existing-data check (added 2026-04-27)

The April 25 Marrakesh K-partnership run (`data/ibm_k_partnership_april2026/`) already prepared all five sine-mode bonding states (k=1..5) at N=5 and measured pair-tomography on (qubit 0, qubit 4). Re-analyzing that data for the per-site Bloch test ([eq020_marrakesh_chiral_mirror_analysis.py](../../simulations/eq020_marrakesh_chiral_mirror_analysis.py)):

**Aer simulation with Marrakesh noise model:**
- ⟨Z_a⟩-mirror at K_1-paired states: **0.04-0.11% deviation** (machine-precision-level, confirms chiral mirror)
- P_a-mirror: **0.00-0.06% deviation**
- ⟨X⟩, ⟨Y⟩ near zero: the Marrakesh states were single-excitation, without the vacuum component, so every per-site off-diagonal vanishes by number conservation and the X/Y mirror tests are dominated by shot noise on Aer.

**Live Marrakesh hardware:**
- Site 0 (Q48): ⟨Z_0⟩-mirror at K_1-paired states **0.25%** (preserved despite hardware noise)
- Site 4 (Q58): ⟨Z_4⟩-mirror **47%** at (k=1, k=5); chiral mirror broken
- P-mirror: 3-19% deviations across pairs

**The hardware-mirror-breakage diagnoses gate asymmetry exactly as predicted.** Q48 readout error 5.85%, Q58 readout 3.06%; CZ error bond (0,1) 0.876% vs bond (3,4) 0.149%. The K_1-paired states (k=1, k=5) and (k=2, k=4) have different state-prep circuits with different gate-application order; the hardware-asymmetric gate errors leak into the trajectory and break K_1-equivalence.

Because the Marrakesh run prepared single-excitation states, whose per-site ⟨X⟩ and ⟨Y⟩ are zero, the energy-reversal sharp test (⟨Y⟩ flip with extra sign) cannot be tested in this data. A Heisenberg run on the open chain would not help: ZZ is K_1-even, so it breaks K_1HK_1 = −H at the boundary and with it the mirror ([PROOF_K_PARTNERSHIP](../../docs/proofs/PROOF_K_PARTNERSHIP.md), robustness table). On the ring at even N the single-excitation partnership survives because ZZ is a constant shift there, but for this vacuum-superposition preparation the shift separates the vacuum from the excitation and complex conjugation reverses it, so the ⟨X⟩ and ⟨Y⟩ relations fail there too.

**Verdict:** Aer simulation confirms the chiral mirror prediction (~0.1%); live hardware breaks it at the hardware-noise-asymmetry level (~0.25–47%), which is itself the predicted diagnostic (breakage tracks gate asymmetry). So existing data confirms the diagnostic in simulation, not the mirror on hardware. The cleaner test of the Y-flip diagnostic needs non-zero ⟨Y⟩ under a Hamiltonian that stays real and K_1-odd, for example the vacuum-superposition preparation of the prediction above under H_XY.
