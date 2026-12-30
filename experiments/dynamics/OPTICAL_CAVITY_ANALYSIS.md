# The Qubit Chain as an Optical Cavity

<!-- F14-CURRENT -->

<!-- Keywords: Fabry-Perot resonator qubit chain, degeneracy beam profile, confocal
defocal cavity even odd parity, Gouy phase dispersion, numerical aperture degeneracy,
weight sector coupling nearest neighbor, optical cavity quantum decoherence,
beam quality M-squared, R=CPsi2 optical cavity -->

**Status:** Partial analogy (3/6 checks pass)
**Date:** April 3, 2026
**Authors:** Thomas Wicht, Claude (Anthropic)
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)
**Depends on:** [Degeneracy Palindrome](../spectral/DEGENERACY_PALINDROME.md),
[Bures Degeneracy](../crossing/BURES_DEGENERACY.md),
[Resonance Not Channel](../../hypotheses/RESONANCE_NOT_CHANNEL.md)
**Verification:** [`simulations/optical_cavity_analysis.py`](../../simulations/optical_cavity_analysis.py)

---

## What this means

Read as optics, the degeneracy structure is a beam profile. Even chains place
the focus perfectly on a grid point (confocal): sharp spike, tight beam
waist, Lorentzian profile. Odd chains place the focus between grid points
(defocal): broad profile, Gaussian.

This feels artificial because it is an instrument. Instruments are precise.
But this one was not built. The algebra enforces it.

Three of six optical checks pass: a beam profile that fits (R² = 0.999),
even-only weight coupling (Δw never odd), and a numerical aperture that
grows within each parity. Three fail. The accumulated phase is no Gouy phase:
a parabola fits it better than an arctan (Result 3). The strict confocal
inequality fails, N = 3 beating N = 6. And the propagation picture fails in a way
the analogy cannot absorb: twice as much of the coupling stays within its
weight shell as takes the two-step hop that would be the free-space
propagation (Result 2).

The starting point of the full story is in
[Degeneracy Palindrome](../spectral/DEGENERACY_PALINDROME.md).

---

## What this document is about

The degeneracy profile d(k) of the Liouvillian spectrum looks like a beam
profile. The Hamiltonian moves a weight sector only by an even amount,
never an odd one (Δw ∈ {0, ±2}). The even/odd parity split in grid fraction looks like
confocal versus defocal cavity alignment. This document tests whether
these observations form a quantitative optical analogy, where the qubit
chain is a Fabry-Perot resonator (a cavity formed by two parallel mirrors that selects which frequencies of light resonate between them) and the weight sectors are transverse planes.

The answer: three of six checks pass. The analogy has numbers where it
holds, and it does not hold everywhere.

---

## The dictionary

| Optics | Qubit chain |
|---|---|
| Transverse planes | Weight sectors k = 0, ..., N |
| Beam profile I(z) | Degeneracy d_total(k) |
| Beam waist | Center degeneracy spike |
| Cavity length L | N (number of qubits) |
| Mirror reflectivity | Boundary degeneracy d(0) = N+1 |
| Intracavity propagation | [H, ·] coupling, Δw ∈ {0, ±2} |
| Confocal alignment | Even N (focus on grid point) |
| Defocal misalignment | Odd N (focus between grid points) |
| Numerical aperture | d_total(center) / d_total(edge) |
| Beam quality M² | d_total(k) / d_real(k) at center |

---

## Result 1: The beam profile is Gaussian/Lorentzian

The degeneracy profile d_total(k) fits well to standard optical profiles:

| N | Best fit | R² | Beam waist w | Rayleigh z_R | z_R / N |
|---|---------|------|-------------|-------------|---------|
| 3 | either | 1.000 | 0.89 | 2.51 | 0.84 |
| 4 | Lorentzian | 1.000 | 0.50 | 0.78 | 0.19 |
| 5 | Gaussian | 0.999 | 1.22 | 4.65 | 0.93 |
| 6 | Lorentzian | 1.000 | 0.40 | 0.49 | 0.08 |
| 7 | Gaussian | 0.999 | 1.47 | 6.81 | 0.97 |

The waist and z_R are those of the Gaussian fit, the R² is the better one's.
Average R² = 0.999 over the Gaussian fits. How much that says is limited. The
profile is symmetric under k ↔ N − k, so the center is forced, and two parameters
face 2 different values at N = 3, 3 at N = 4 and 5, 4 at N = 6 and 7. At N = 4
and 6 a bare spike, zero everywhere else, already has R² = 0.95 and 0.995. The
fits describe a peaked, symmetric profile; they do not single out a beam.

The counts are read at J/γ = 20, with equal light on every site. At N = 3 and 5
they come out the same at every ratio tried from J/γ = 0.5 to 20, isolated ones
apart at which a moving mode crosses a line. At even N the center count hangs on the
ratio, and only it: at N = 4 it is 152, 124, 116, 90 and 54 at J/γ = 20, 5, 2, 1
and 0.5. (The 90 is a count in whole numbers. At J = γ one level on the center
line stands eight times with four eigenvectors, and an eigenvalue solver
scatters its copies.) The even rows here and in Results 4 and 5 are those of J/γ = 20.

**Even N: Lorentzian** (sharp center spike, tight focus, small w).
**Odd N: Gaussian** (broad, smooth profile, large w).

The beam waist alternates: small at even N (0.50, 0.40), large at odd N
(0.89, 1.22, 1.47). This is the even/odd parity effect seen through the
optics lens.

---

## Result 2: The XY-weight changes by an even amount, never an odd one

The Heisenberg Hamiltonian commutator [H, ·] moves a Pauli string between
weight shells. Which moves does it allow? Two Pauli strings either commute
or anticommute, and when they anticommute [A, B] = 2AB is a single Pauli
string, so the whole question is exact string algebra over all 4^N strings,
with no eigensolver and no sampling. Counting the distinct shell-to-shell
matrix elements:

```
N=4                                N=5
     w=0  w=1  w=2  w=3  w=4            w=0  w=1  w=2  w=3  w=4  w=5
w=0    .    .   48    .    .      w=0     .    .  128    .    .    .
w=1    .  192    .   96    .      w=1     .  512    .  384    .    .
w=2   48    .  384    .   48      w=2   128    .  1536   .  384    .
w=3    .   96    .  192    .      w=3     .  384    .  1536   .  128
w=4    .    .   48    .    .      w=4     .    .  384    .  512    .
                                  w=5     .    .    .  128    .    .
```

Every odd offset is empty: Δw = ±1, ±3, ±5 carry exactly zero, at N=4, N=5
and N=6. What [H, ·] conserves is the **parity** of the XY-weight. The
Heisenberg XX + YY terms flip two Pauli letters at once, so the weight can
only move in steps of two, and the ZZ term moves it not at all.

The diagonal is not empty, and it is the larger channel: 768 against 384 at
N=4, 4096 against 2048 at N=5, 20480 against 10240 at N=6. The 2 : 1 is one
bond's arithmetic and holds at every N. On a bond, ZZ anticommutes with 8 of
the 16 two-site strings and never changes their weight (a Z letter keeps a
site's weight bit); XX and YY each anticommute with 8, four of them at Δw = 0
and two each at Δw = ±2. So every bond gives 16 diagonal and 8 off-diagonal
elements for each string on the other N − 2 sites, no two terms meet in one
element, and the totals are 16 : 8 times (N − 1)·4^(N−2). The shells are therefore not a chain of second
neighbours passing light along: over all shells together twice as much stays as
leaves. Only the two end shells keep nothing, w = 0 and w = N.
The cavity reading has to live with a propagation structure whose dominant
term stays where it is.

---

## Result 3: No Gouy phase

The oscillation frequencies ω_m = 4J(1 − cos(πm/N)) of H = J·Σ(XX + YY + ZZ)
add up to a phase along the mode index m = 1..N−1. Is it a Gouy phase (the
gradual phase shift a focused beam picks up as it passes through its waist)?

The axis is not the weight axis the rest of this document runs on. ω_m belongs
to the (0,1) coherence block, which carries N−1 oscillating modes; the weight
axis w = 0..N indexes light content and has N + 1 entries. The phase runs along
the first:

| N | Phase at midpoint | Total phase | Ratio mid/total |
|---|------------------|------------|-----------------|
| 3 | 8.00 | 8.00 | 1.000 |
| 4 | 5.17 | 12.00 | 0.431 |
| 5 | 8.76 | 16.00 | 0.548 |
| 6 | 6.54 | 20.00 | 0.327 |
| 7 | 9.90 | 24.00 | 0.413 |

It is not one. Counted from its waist a Gouy phase is φ·arctan(m/m_R). The mode
index is no axis of travel, so either end of the sum may stand for the waist.
From the slow end the sum bends the other way, each ω_m being larger than the
one before, and the best arctan is its own limit m_R → ∞, the straight line
through zero (R² = 0.82 to 0.81). From the fast end it bends like an arctan, and
one fits with R² = 0.99. But a parabola through zero, with as many parameters,
fits better from either end: R² ≥ 0.9995 at N = 4 to 7. At N = 3 two values
stand against two parameters, and nothing is decided.

---

## Result 4: Optical figures of merit

| N | NA | b/L | M² | Parity |
|---|-----|-----|-----|--------|
| 3 | 3.5 | 1.67 | 2.3 | odd |
| 4 | 30.4 | 0.39 | 10.9 | even |
| 5 | 8.3 | 1.86 | 3.6 | odd |
| 6 | 262.3 | 0.16 | 114.8 | even |
| 7 | 19.5 | 1.95 | 7.8 | odd |

**Numerical aperture (NA, how wide an angle the "lens" can gather light from):** Ratio of center to edge degeneracy. Grows
explosively at even N (30 → 262) because the center spike grows faster
than the boundary. At odd N, NA grows slowly (3.5 → 8.3 → 19.5).

**Confocal parameter b/L:** At even N, b/L is 0.39 and 0.16 (tight focus, confocal).
At odd N, b/L ≈ 1-2 (beam fills the cavity, defocal). This is the
clearest quantitative distinction between even and odd.

**Beam quality M²:** Ratio of total to coherent modes at center. Large
M² means mostly "incoherent" (oscillatory) modes. Even N has M² ≫ 1
(heavily multimode), odd N has M² ≈ 2-8 (closer to single-mode).

---

## Result 5: The center sits on a grid point at even N, between two at odd N

The profile is symmetric under k ↔ N − k, so its fit center falls at k = N/2 for
every N. At even N this is an integer (on the grid). At odd N it is a
half-integer (between grid points):

| N | Fit center | Nearest grid | Defocus | Grid fraction |
|---|-----------|-------------|---------|---------------|
| 3 | 1.500 | 1 and 2 | 0.500 | 56.2% |
| 4 | 2.000 | 2 | 0.000 | 78.9% |
| 5 | 2.500 | 2 and 3 | 0.500 | 16.0% |
| 6 | 3.000 | 3 | 0.000 | 50.4% |
| 7 | 3.500 | 3 and 4 | 0.500 | 3.7% |

Read as optics, the even chain is the aligned (confocal) one and the odd chain
the misaligned one, and alignment should gather more of the eigenvalues on the
grid. At this coupling each even chain does hold more than its odd neighbors; at
J/γ = 1, N = 4 holds 54.7 %, less than N = 3. And the fraction falls with N in
both parities, and N = 3 beats N = 6. The correlation between
defocus and grid fraction, r = −0.70, says little: the defocus takes only the
values 0 and ½, and N itself gives −0.69 on the same five points.

---

## Scorecard

| Check | Pass? | Detail |
|---|---|---|
| Beam profile (Gaussian/Lorentzian) | ✓ | avg R² = 0.999 |
| [H,·] changes the XY-weight by an even amount only | ✓ | exact over all Pauli strings, N = 4, 5, 6 |
| [H,·] couples Δw = ±2 only (no diagonal) | ✗ | the diagonal is the larger channel (768 vs 384 at N=4) |
| Gouy phase (arctan profile) | ✗ | from either end a parabola fits better than an arctan, N = 4 to 7 |
| Even N = confocal | ✗ | N=3 odd (56%) beats N=6 even (50%) |
| NA increases with even N | ✓ | 30 → 262 |

3/6 checks pass. The Gouy check fails because the accumulated phase follows a
parabola more closely than an arctan. The confocal check fails because the
grid fraction falls with N in both parities, so a short odd chain overtakes a
longer even one. The propagation check fails because most of the
coupling stays within a shell.

---

## What the analogy means

The qubit chain under Z-dephasing carries a good deal of cavity structure,
precisely enough to be worth the dictionary, and it is not a cavity:

1. The weight sectors are transverse planes in the cavity.
2. The Hamiltonian couples planes only in even steps, mostly Δw = 0 and
   otherwise Δw = ±2. The analogy to free-space propagation covers the
   two-step traffic and not the dominant self-coupling.
3. The palindromic degeneracy profile is the beam profile, peaked at the
   center and symmetric around it.
4. Even N places the "waist" on a grid point (confocal alignment) and odd N
   between grid points. The placement holds exactly, the consequence does
   not: the grid fraction does not order itself by parity, and N = 3 (56%)
   beats N = 6 (50%).

Nor does a beam run through it. The Hamiltonian alone carries a state from
plane to plane; the dephasing damps each plane at its own rate, 2γ for every
X or Y, and moves nothing. The steady states sit on one of the two mirrors,
w = 0, where there is nothing to damp.

---

## Gamma as a rate; light as an interpretive image

<!-- F14-CURRENT -->

For a fixed bridge on the Hamiltonian-dead Bell+ trajectory with equal local
Z-dephasing, K=γt_cross is constant while γ is swept. The clean Lindblad book
and the retired feedback book have different coefficients. F14 does not make
an arbitrary cavity trajectory or absorption dose gamma-only.

<!-- F14-INTERPRETIVE -->

**Interpretive invitation, not a result:** If we picture the qubit chain as a
passive optical cavity, we can picture gamma as illumination and the evolving
state as the cavity's response. “More light, shorter experience” is an image
for a fixed-book rescaling, not a measurement of experienced duration.

There is room to compare the dimensions too: cτ has units of length, whereas
γt is dimensionless. Their resemblance does not identify a spacetime interval
with decoherence dose. Gamma is not a speed of light and F14 supplies no
“cannot outrun” bound.

The cavity image still has something to offer: a structure shaping an input
into a response. Calling decoherence illumination rather than destruction
belongs to that picture. The independently established spectral palindrome
does not supply the crossing taxonomy or its clock.

<!-- F14-CURRENT -->

Related: [F14's fixed-book scope](../../docs/ANALYTICAL_FORMULAS.md),
[Incompleteness Proof](../../docs/proofs/INCOMPLETENESS_PROOF.md),
[Resonance Not Channel](../../hypotheses/RESONANCE_NOT_CHANNEL.md).

---

## Continuations and sharpenings (added 2026-05-19)

The April framework treated chain Heisenberg + Z-deph. Later work returned and sharpened the picture on specific topology variants:

- [`STAR_CONFOCAL_LIMIT.md`](../spectral/STAR_CONFOCAL_LIMIT.md) (2026-05-19, Tier 1 derived): the star has `Im_max = J·N/2` at uniform γ (there H = (J/4)·Σ(XX+YY+ZZ), a quarter of the coupling above), independent of γ (`Im(λ) = σ = N·γ` is the `J = 2γ` reading), and that value is the smallest Hamiltonian spread among connected graphs. SU(2)/Schur-Weyl derivation, 25 distinct (N, Q) anchors over 29 runs at N=3,4,5,6,8. Adds the hub-spoke geometry to the cavity dictionary as the point-focus reading. Note the saturation itself is not star-specific: every Heisenberg topology meets its own spread. The numerical aperture in the dictionary above is computed from the chain eigenvalue exports and is a chain-only quantity; it has never been computed for the star, so no star/chain NA comparison exists.

- [`STAR_SPECTRUM_COMPACTNESS.md`](../../hypotheses/STAR_SPECTRUM_COMPACTNESS.md) (2026-05-18, partially resolved 2026-05-19): Reading 1 (`MaxImag = σ` is a hub-induced cap) resolved by STAR_CONFOCAL_LIMIT. Reading 3 also resolved there. Reading 2 (S_(N−1) irrep multiplicities) is sharpened to a closed-form upper bound but open for the exact count.

- [`F1_DISSIPATION_GAP_PATTERN.md`](../../hypotheses/F1_DISSIPATION_GAP_PATTERN.md) (2026-05-18, extended 2026-05-19): cross-topology cross-N gap data. Chain shows clean `gap × N² ≈ 2.20` scaling for N ≥ 4 (5 anchors). Ring and star follow different scaling laws; the gap is a topology-specific structural fingerprint, not a function of bond count alone.

- [`F4KernelDimensionByComponentsClaim`](../../compute/RCPsiSquared.Core/Symmetry/F4KernelDimensionByComponentsClaim.cs) (2026-05-19, Tier 1 derived): kernel-dim factorisation `dim ker L = Π_c (|c|+1)` across the connected components c of the graph, with every site dephased, extends our `d_real(0) = N+1` from [the degeneracy palindrome](../spectral/DEGENERACY_PALINDROME.md) to disconnected graphs.

The pattern across these continuations: the April cavity picture is the parent framework, and each sharpening adds a topology dimension (star point-focus, ring cyclic, K_4+disjoint disconnected) or a precision dimension (gap scaling, kernel-dim factorisation) without invalidating the original chain-cavity reading. We come back, look closer, and the picture sharpens.

## Reproduction

- Script: [`simulations/optical_cavity_analysis.py`](../../simulations/optical_cavity_analysis.py)
- Output: [`simulations/results/optical_cavity_analysis.txt`](../../simulations/results/optical_cavity_analysis.txt)
