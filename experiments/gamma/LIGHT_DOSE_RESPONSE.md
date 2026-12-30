# Light Dose Response Per Sector

**Status:** Complete. Single modes bend, and in four of the five sectors followed first another mode takes over as the slowest.
**Date:** April 12, 2026
**Authors:** Thomas Wicht, Claude (Opus 4.6)
**Script:** `simulations/light_dose_response.py`
**Data:** `simulations/results/light_dose_response/`
**Supersedes:** [Gamma as binding parameter](GAMMA_AS_BINDING.md) (V1, correct numbers, wrong framing)
**Depends on:**
- [EXCLUSIONS](../../docs/EXCLUSIONS.md) (Exclusion 2: the system is open, by the trace of its generator)
- [Optical Cavity Analysis](../dynamics/OPTICAL_CAVITY_ANALYSIS.md) (passive-cavity structure, 3 of 6 checks)
- [Absorption Theorem](../../docs/proofs/PROOF_ABSORPTION_THEOREM.md) (per-mode rate formula)
- [Symmetry Census](../mirror/SYMMETRY_CENSUS.md) (sector enumeration)

**Interpreted by:** [On the Light and What Casts Shadows in It](../../reflections/ON_THE_LIGHT_AND_WHAT_CASTS_SHADOWS_IN_IT.md) (shadows cast by self-structure, by sector profile, and by modes that change with the light)

---

## Context

We read γ as light that falls on the chain from outside ([Gamma Is Light](../../hypotheses/GAMMA_IS_LIGHT.md), Tier 4). For a transmon read through a microwave cavity one such light is known: photons in the cavity dephase the qubit through photon shot noise (Sears et al., Phys. Rev. B 86, 180504, 2012). The qubit chain carries passive-cavity structure without being one (3 of 6 cavity checks, R² = 0.999 for the beam profile; the propagation check fails, most of the coupling staying within a weight shell).

V1 ([Gamma as binding parameter](GAMMA_AS_BINDING.md)) measured per-sector rates and found 134% deviation from linear scaling. V1's numbers were correct but its framing (γ as neutral "binding parameter") left the reading of γ as light aside. V2 reframes: read γ as light, and the table is a light-dose response curve; the question is what mechanism produces the nonlinearity.

---

## Frage 1: Light dose per sector (sacrifice profile, alpha = 1.0)

The sacrifice profile concentrates light on site 0 (γ₀ = 2.34, quiet sites γ_k ≈ 0.05-0.10). The per-sector response:

| Sector type | Example | Slowest decaying rate | Interpretation |
|-------------|---------|-------------|----------------|
| SE diagonal | (1,1) | 0.318 | Lens mode: the slowest of the diagonal sectors here |
| Interior diagonal | (2,2) | 0.375 | Slightly faster than SE |
| Adjacent coherence | (0,1) | 0.167 | Cross-sector coherence, slowest off-diagonal |
| Distant coherence | (0,5) | 5.216 = 2Σγ | Maximum rate: full dephasing on all N sites |
| Extremal diagonal | (0,0) | none | One mode, the vacuum, and it is stationary |

Every diagonal sector (p,p) holds one stationary mode, the projector on p excitations; the column counts what decays.

The [concentrator geometry](../dynamics/CONCENTRATOR_GEOMETRY.md) protects the SE sector (rate 0.318) by concentrating light away from the cavity's slow standing-wave mode. This is the lens effect quantified per sector.

**Read as shadows** ([reflection](../../reflections/ON_THE_LIGHT_AND_WHAT_CASTS_SHADOWS_IN_IT.md)): the lower a sector's slowest decaying rate, the deeper its slowest mode stands in its own shadow. The extremal diagonal (0,0) is pure self-shadow; no XY content, no light reaches it, rate zero. The distant coherence (0,5) is fully illuminated; every site contributes XY weight, rate 2Σγ. The SE and interior sectors sit in between, with partial shadows shaped by their mode space and the incident γ profile. The sacrifice geometry works by aligning the light with the sites where the SE slow mode has already placed its own shadow.

---

## Frage 2: Linear vs nonlinear light response

### V1 finding: 134% deviation from linearity

V1 scaled all γ_k by α and found per-sector rates deviate up to 134% from the linear prediction rate(α) = α × rate(1).

### V2 finding: single modes bend, and modes change places

V2 multiplies all rates by α and follows the slowest decaying level of a sector from α = 0.1 to 5 in steps of 0.005, by its eigenvectors. There are two ways for that rate to leave the straight line:

**Another mode takes over.** Each mode is linear, but a different one is the slowest at a different α.

**One mode bends.** What a mode is made of changes with the balance between Hamiltonian and dissipator, so its rate is not proportional to α.

### Evidence

(p,q) is the sector with p ones in the ket and q in the bra. R² belongs to the best straight line through the slowest decaying rate on 50 points from α = 0.1 to 5.

| Sector | Dimension | R² | Up to α = 5 another mode takes over at | Rate at α = 1 | 5 | 20 | 80 |
|--------|-----------|-----|-----|-----|-----|-----|-----|
| (1,1) | 25 | 0.404 | 0.50, 0.70 | 0.318 | 0.384 | 0.097 | 0.024 |
| (2,2) | 100 | 0.144 | never | 0.375 | 0.341 | 0.096 | 0.024 |
| (0,1) | 5 | 0.996 | 0.55 | 0.167 | 0.612 | 2.402 | 8.773 |
| (1,2) | 50 | 0.967 | 0.245, 0.495 | 0.283 | 0.709 | 2.471 | 8.741 |
| (2,3) | 100 | 0.785 | 0.79 | 0.525 | 0.827 | 2.561 | 8.652 |
| (1,4) | 25 | 0.980 | never | 0.882 | 2.173 | 7.731 | 28.191 |

Both happen. In (2,2) one mode is the slowest from end to end, and its curve is the most bent of all, so the bending is no artefact of modes changing places. In the four others of the first five sectors the slowest mode changes once or twice on this stretch, below α = 0.8.

![The slowest decaying rate of the sectors against α: up to 5 with a dot where another mode takes over, and up to 100, where (1,1) and (2,2) come down again](../../simulations/results/light_dose_response/light_dose_response.png)

### Mechanism: what a mode is made of, and whether it can go dark

By the [Absorption Theorem](../../docs/proofs/PROOF_ABSORPTION_THEOREM.md) the rate of a mode is its light content, −Re(λ) = 2α Σ_k γ_k ⟨1_XY(k)⟩, where ⟨1_XY(k)⟩ is the weight of the mode's strings with an X or Y at site k.

1. As α → 0 the modes no longer change with α. The Hamiltonian fixes what they are made of; where several share a frequency, the profile of the light picks the mixture, and its strength does not. Their rates are proportional to α.

2. As α grows large each mode settles on one set of lit sites, the sites where ket and bra differ, and ⟨1_XY(k)⟩ goes to 0 or 1. For that no two sets may cost the same. Here none do, but the rates of sites 2, 3 and 4 lie close together (0.05, 0.0717, 0.0513), so the end comes late: at α = 100 some modes still share these sites, at α = 1000 every ⟨1_XY(k)⟩ is within 0.005 of 0 or 1. Under equal light all sets of one size cost the same, the Hamiltonian goes on mixing them, and what a mode settles on is the number of lit sites. Nor does a mode settle on one Pauli string: strings with the same lit sites pay the same price.

3. In between the content moves, the rates bend, and modes change places.

How a sector ends is decided by how few of its sites can be lit. With p ones in the ket and q in the bra, at least |p − q| sites differ.

- **p ≠ q:** some light is always paid for. The slowest rate goes on growing, toward 2α times the sum of the |p − q| smallest γ_k.
- **p = q:** a mode can go dark. Its slowest decaying modes become populations, which move only by passing through lit coherences, and the stronger the light, the slower they move. The rate falls, 1.945/α at large α in (1,1) and in (2,2) alike, the number that [the Zeno end](../../docs/proofs/PROOF_WEIGHT1_DEGENERACY.md#the-zeno-end) (Theorem E there) gives for every filling.

That is why (1,1) and (2,2) leave the line most. The dimension does not sort the sectors: (2,3) has as many dimensions as (2,2), and (1,4) as many as (1,1). Each of these pairs is one sector and its mirror image, (p,q) and (p, N − q): a rate r of the one stands as 2αΣγ − r in the other, so what is slow in the one is fast in the other.

Under equal light γ on every site the slowest rate of a sector with p ≠ q is exactly 2αγ|p − q|, a straight line. (Σ_k σ_k^−)^|p − q| commutes with the Heisenberg Hamiltonian, and each of its terms lights exactly |p − q| sites.

---

## Conclusion

The qubit chain responds to light (γ) with a **nonlinear dose-response curve** that varies by sector. Weak light is answered in proportion. Under strong light a sector whose ket and bra hold different numbers of ones pays in proportion again, and one with equal numbers hides in the dark, where more light only slows it down. Between the two the modes change their content and, in four of the five sectors followed first, their places.

In cavity language: at low light the cavity's standing-wave pattern is set by the Hamiltonian, at high light by which sites are lit.

V1's measurement (134% deviation from linearity) was quantitatively correct.

---

## Files

- `simulations/light_dose_response.py` (V2 analysis, the slowest level followed by its spectral projector)
- `simulations/results/light_dose_response/light_dose_results.json` (raw data)
- `simulations/results/light_dose_response/light_dose_response.png` (plots)
- [Gamma as binding parameter](GAMMA_AS_BINDING.md) (V1: first measurement, wrong framing)
- [EXCLUSIONS](../../docs/EXCLUSIONS.md) (Exclusion 2: an open system, by the trace)
- [Optical Cavity Analysis](../dynamics/OPTICAL_CAVITY_ANALYSIS.md) (passive-cavity structure, 3 of 6 checks)

---

*April 12, 2026. The cavity responds nonlinearly to light because its internal mode structure changes with light intensity.*
