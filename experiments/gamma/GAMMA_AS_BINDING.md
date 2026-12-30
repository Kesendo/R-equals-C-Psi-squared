# Gamma as Binding Parameter: Per-Sector Rate Sensitivity

> **Superseded by [Light Dose Response](LIGHT_DOSE_RESPONSE.md)** (V2), which follows the modes and says why the rates bend. The per-sector rates and the 134% nonlinearity measured here stand.

**Status:** Superseded. EQ-008 closed via V2.
**Date:** April 12, 2026
**Authors:** Thomas Wicht, Claude (Opus 4.6)
**Script:** `simulations/gamma_sector_sensitivity.py`
**Data:** `simulations/results/gamma_binding/`
**Related:** [Symmetry Census](../mirror/SYMMETRY_CENSUS.md) (sector enumeration), [Absorption Theorem](../../docs/proofs/PROOF_ABSORPTION_THEOREM.md) (rate formula)

---

## Motivation (EQ-008)

The V2 boundary straddling analysis showed that the Bell-pair coherence (cross-sector block) and the slow-mode coupling (SE block) are orthogonal: they do not see each other. But both are shaped by the same physical parameter: the dephasing profile γ. EQ-008 asks: how does γ act on each sector, and is this "binding" a simple linear scale or something richer?

---

## Frage 1: Per-sector slowest rates at N=5

Three γ profiles with matched sum Σγ = 2.608 (so differences come from spatial distribution, not total noise):

### Diagonal sectors (w = w', contain the N+1 steady-state exits)

| w | Uniform | Sacrifice (IBM) | Moderate gradient |
|---|---------|-----------------|-------------------|
| 0 | 0.000 | 0.000 | 0.000 |
| 1 | 1.502 | 0.318 | 1.564 |
| 2 | 1.154 | 0.375 | 1.131 |
| 3 | 1.154 | 0.375 | 1.131 |
| 4 | 1.502 | 0.318 | 1.564 |
| 5 | 0.000 | 0.000 | 0.000 |

Under the sacrifice profile the slowest rate of the SE sector is far lower (0.318 vs 1.502 for uniform). This is the lens effect, and it is not one mode's: 15 of the sector's 24 decaying modes are slower there than the slowest under uniform dephasing. All three profiles have w=0 and w=5 as trivially stationary (one-dimensional sectors, nothing to decay).

The palindromic symmetry rate(w) = rate(N−w) holds exactly for all three profiles. This follows from spin-flip symmetry (X⊗N conjugation commutes with L for any γ profile, mapping sector (w,w) to (N−w,N−w) with identical spectra).

### Off-diagonal sectors (w ≠ w', coherence sectors)

The slowest rate in each coherence sector says how long a cross-sector coherence can last. Under uniform dephasing it is exactly 2γ|w − w'|, and under the gradient it grows with the distance too. Under the sacrifice profile the distance alone does not order the sectors: (2,3) has 0.525 and (1,3) has 0.518. The (0,5) and (5,0) sectors always have rate = 2Σγ (the maximum), because they connect maximally distant sectors (the single basis element |00...0⟩⟨11...1| changes its sign under every Z_k).

The sacrifice profile lowers the slowest rate of every coherence sector but (0,5) and (5,0) (at matched Σγ). It does not slow down the entire Liouvillian: the rates of a sector add up to a number that depends on Σγ alone, so what some modes lose others gain. In the SE sector the fastest rate goes from 2.09 to 4.33.

---

## Frage 2: Scaling with α (γ_k → α·γ_k)

If rates scaled linearly with α, the ratio rate(α) / (α × rate(1)) would be 1.0 everywhere.

### Linearity deviations

| Profile | Max deviation from linearity | Where | rate(α) / (α × rate(1)) there |
|---------|------------------------------|-------|------|
| Uniform | 0.94 (94%) | (1,1), α = 4 | 0.062 |
| Sacrifice | 1.34 (134%) | (1,2), α = 0.5 | 2.34 |
| Moderate | 0.94 (94%) | (1,1), α = 4 | 0.059 |

**Scaling is massively nonlinear.** A rate that falls below the line can never deviate by more than 100%, so the percentages do not rank the profiles: under uniform light and under the gradient the SE sector ends up sixteen and seventeen times below the linear prediction, while the 134% are a rate 2.3 times above it.

### Why: what a mode is made of changes with the light

As α changes, each mode's Pauli content shifts, making Re(λ) = −2α Σ γ_k ⟨1_XY(k)⟩ nonlinear because ⟨1_XY(k)⟩ itself depends on α. In four of the five sectors that [Light Dose Response](LIGHT_DOSE_RESPONSE.md) (V2) followed first, another mode also takes over as the slowest on the way.

The Liouvillian is L(α) = L_H + α·L_D. At small α, the Hamiltonian dominates; at large α, the dephasing dominates. The eigenvector structure changes with α, rotating the Pauli content of each mode and making individual rates nonlinear.

### Per-sector scaling pattern (sacrifice profile)

| Sector | rate(0.5)/expected | rate(4.0)/expected | Behavior |
|--------|--------------------|--------------------|----------|
| (1,1) SE | 1.72 | 0.37 | Goes dark at high gamma |
| (2,2) interior | 1.60 | 0.26 | Same pattern, farther down |
| (0,1) edge | 1.67 | 0.74 | Moderate deviation |
| (0,5) extremal | 1.00 | 1.00 | Exactly linear (trivial sector) |

At weak dephasing (α = 0.5): rates are HIGHER than linear prediction (the Hamiltonian shapes the eigenvectors toward higher XY-weight content).

At strong dephasing (α = 4.0): rates are LOWER than linear prediction (the slowest modes settle on few lit sites, in (1,1) and (2,2) on none).

The only perfectly linear sector is (0,5): this sector has dimension 1 and its rate is 2Σγ, which scales trivially.

---

## Conclusion: gamma as binding parameter (EQ-008 answer)

Gamma connects the sectors not by coupling them (sector conservation is exact), but by **differentially modulating** their dynamics:

1. The spatial profile of γ (which sites get more noise) determines the rate hierarchy across sectors. This is the sacrifice effect.

2. The global scale of γ determines the balance between Hamiltonian (coherent) and dissipative (dephasing) dynamics within each sector. This is nonlinear: doubling γ does NOT double all sector rates.

3. Different sectors respond with different sensitivity to γ scaling. At α = 4 the rates of (2,2), (2,3) and (1,1) stand farthest below the line, at 0.26, 0.34 and 0.37 of it. As the light grows further, the share goes to zero where the ket holds as many ones as the bra, in (1,1) and (2,2), whose modes can go dark ([V2](LIGHT_DOSE_RESPONSE.md)); elsewhere it settles above zero. The edge sectors (0,1) show moderate nonlinearity. The extremal sector (0,5) is trivially linear.

γ is therefore a **nonlinear common modulator**: it shapes all sectors simultaneously but with sector-dependent sensitivity. It does not couple sectors (no population transfer), but the fact that different sectors respond differently to the same γ change means there is a structural relationship between sectors mediated by γ.

---

## Files

- `simulations/gamma_sector_sensitivity.py` (computation)
- `simulations/results/gamma_binding/gamma_binding_results.json` (raw data)
- `simulations/results/gamma_binding/sector_rate_heatmaps.png` (heatmaps)
- `simulations/results/gamma_binding/scaling_loglog.png` (scaling plot)
- [Absorption Theorem](../../docs/proofs/PROOF_ABSORPTION_THEOREM.md) (per-mode linear scaling)
- [Symmetry Census](../mirror/SYMMETRY_CENSUS.md) (sector enumeration)

---

*April 12, 2026. EQ-008 closed: γ is a nonlinear common modulator, not a linear scale parameter. The mechanism is in [V2](LIGHT_DOSE_RESPONSE.md).*
