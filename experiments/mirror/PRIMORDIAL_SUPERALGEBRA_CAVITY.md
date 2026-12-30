# Primordial Superalgebra: Light and Lens as One

**Tier:** 3-4 (mathematical structure of M_{2|2} superalgebra, not physical proof)
**Date:** April 4, 2026
**Status:** Computed, N=2-6 (anticommutator), N=2-5 (sector decomposition)

---

## What this means

A camera lens has two jobs: focus the image and transmit the light.
A perfect lens does both without one job interfering with the other.
A real lens has aberrations: the focusing and the transmission
interact, blurring the image.

The quantum cavity also has two jobs. The Hamiltonian (the internal
coupling J) creates the modes, the vibration patterns. The dissipator
(the external light γ) absorbs them. Square the two together, and beside
the two squares a cross term comes out, their anticommutator. Where it is
zero, neither job shows up in the other's square. Where it is not, we say the
instrument has aberrations.

We measured that cross term, with the dissipator shifted by Σγ. At N = 2 qubits
it is exactly zero. From N = 3 on it is there, and a larger cavity does not get
rid of it: beside the Hamiltonian's part it grows, as 2γ√(N−2). Its size against
both parts multiplied, 2^(1−N)·√((N−2)/N) (F49), roughly halves with each
additional qubit, because the size of the shifted dissipator grows as 2^N. This
last number is what the page calls the aberration ε. It says how large the cross
term is, not how sharply the cavity resolves anything.

The quantum state splits naturally into two halves: "lens" (the {I,Z}
components that survive dephasing, the structure) and "light" (the
{X,Y} components that decay, the signal). Π maps weight sector `k` to
`N-k`, so linear F1 partners have complementary dephasing exposure. This is
an algebraic sector swap, not evidence that the pair forms a physical standing
wave or dynamically oscillates between the two eigenmodes.

---

## Summary

The Pauli basis (the natural coordinate system for qubit states) splits
into two sectors under Z-dephasing: {I,Z} (immune to dephasing,
populations, "lens") and {X,Y} (decaying under dephasing, coherences,
"light"). This split defines a Z₂-graded superalgebra (a mathematical
structure where the two halves have different symmetry properties). The
mirror operator Π exchanges the two on every site, so a string with k
factors in {X,Y} goes to one with N−k.

We verify that the Hamiltonian's part and the (shifted) dissipator anticommute
exactly at N=2, so that the square of the two is Pythagorean, and measure their
anticommutator at N=3-6. Four results:

1. **The anticommutator is exactly zero at N=2.** From N=3 to N=6 it grows
   (2.77 → 70.11 at J = 1, γ = 0.05), while its relative size ε, the
   "aberration", falls (14.4% → 2.6%)
2. **Aberration is perfectly γ-independent** (CV < 10⁻¹⁵ across 5 γ values)
3. **A mode and its image under Π have complementary sector weights**,
   `slow[k] = fast[N-k]` (palindromic weight inversion): the slow one of the
   two holds fewer X and Y factors on average, the fast one more
4. **Seidel decomposition**: inside the pure sectors (k=0, k=N) the
   aberration is zero; it sits inside the interior sectors and between sectors
   two apart, in a perfectly palindromic profile

The connection between light and lens is symmetry (Π), not temperature.

---

## 1. The Pythagorean Square

### Definition

Decompose the Liouvillian into Hamiltonian and dissipative parts:

    L = L_H + L_D
    L_H = -i[H, ·]         (unitary, creates modes)
    L_D = Σ_k γ_k D[Z_k]   (dissipative, absorbs modes)

Shift the dissipator to center the palindrome at zero:

    L_D^s = L_D + Σγ · I

The cross term of the square (L_H + L_D^s)² is the anticommutator

    A = {L_H, L_D^s} = L_H · L_D^s + L_D^s · L_H

If A = 0, the square is L_H² + (L_D^s)², as in Pythagoras' theorem. A is not an
angle between the two: in the Frobenius inner product they are perpendicular at
every N, since the dissipator is diagonal on the Pauli strings and L_H has no
diagonal there. The relative size

    ε = ||A||_F / (||L_H||_F · ||L_D^s||_F)

(the size of the anticommutator relative to the sizes of its two
components, measured using the Frobenius norm: the sum of all squared
matrix entries, then square-rooted) is dimensionless; it is the "aberration"
of this page.

### Results (N=2-6)

| N | dim | Σγ | \|\|A\|\|_F | ε (relative) | Interpretation |
|---|-----|-----|---------|---------------|----------------|
| 2 | 16 | 0.10 | 2.72 × 10⁻¹⁶ | < 10⁻¹² | **Exact** |
| 3 | 64 | 0.15 | 2.77 | 14.43% | Aberration onset |
| 4 | 256 | 0.20 | 9.60 | 8.84% | Decreasing |
| 5 | 1024 | 0.25 | 27.15 | 4.84% | Decreasing |
| 6 | 4096 | 0.30 | 70.11 | 2.55% | Decreasing |

**Source:** [`simulations/primordial_superalgebra.py`](../../simulations/primordial_superalgebra.py) Step 1

At N = 2 the part that creates modes and the part that absorbs them anticommute
exactly. From N = 3 on they do not, and ‖A‖ grows with N, faster than ‖L_H‖ does:
‖A‖ = 2γ√(N−2)·‖L_H‖. ε falls all the same, because ‖L_D^s‖ = γ·2^N·√N grows
faster still.

### Scaling

| Transition | Ratio ε(N+1)/ε(N) |
|-----------|-------------------|
| N=3 → 4 | ×0.612 |
| N=4 → 5 | ×0.548 |
| N=5 → 6 | ×0.527 |

Every number in the table is the closed form of
[F49](../../docs/ANALYTICAL_FORMULAS.md#f49-cross-term-formula-tier-1-proven),
proven in [the cross-term proof](../../docs/proofs/PROOF_CROSS_TERM_FORMULA.md):

    ε(N) = √((N−2)/(N·4^(N−1))) = 2^(1−N)·√((N−2)/N)

which gives 14.43%, 8.84%, 4.84%, 2.55% at N = 3..6, then 1.32% at N = 7
and 0.68% at N = 8. The ratio ε(N+1)/ε(N) = ½·√((N−1)N/((N+1)(N−2))) tends
to ½ exactly, and ε → 0 as N → ∞.

---

## 2. Gamma Independence

### The test

The relative deviation ε = ||A||/(||L_H|| · ||L_D^s||) was computed at
five γ values for each N.

| N | γ=0.01 | γ=0.05 | γ=0.1 | γ=0.5 | γ=1.0 | CV |
|---|--------|--------|-------|-------|-------|-----|
| 2 | 0 | 0 | 0 | 0 | 0 | exact |
| 3 | 0.14434 | 0.14434 | 0.14434 | 0.14434 | 0.14434 | 1.5 × 10⁻¹⁶ |
| 4 | 0.08839 | 0.08839 | 0.08839 | 0.08839 | 0.08839 | 1.9 × 10⁻¹⁶ |
| 5 | 0.04841 | 0.04841 | 0.04841 | 0.04841 | 0.04841 | 4.6 × 10⁻¹⁶ |
| 6 | 0.02552 | 0.02552 | 0.02552 | 0.02552 | 0.02552 | 1.5 × 10⁻¹⁵ |

**Source:** [`simulations/primordial_superalgebra.py`](../../simulations/primordial_superalgebra.py) Step 2

CV < 10⁻¹⁵ at every N: the aberration is **exactly γ-independent**.

### Why

The dissipator L_D = γ M where M is the γ-free structure operator. The
shifted dissipator L_D^s = γ(M + NI) = γC. The anticommutator
A = γ{L_H, C}, so both numerator and denominator scale identically
with γ. The ratio ε depends only on the geometry of L_H and C in
operator space, not on the illumination intensity.

The 14.4% at N=3 is not "a lot of dephasing." It is a ratio from which γ
cancels, set by N and the Pauli algebra alone: the same value on every graph
(F49). A stronger γ enlarges the cross term in step with the dissipator.

---

## 3. Sector Decomposition of Eigenmodes

### Method

Each Liouvillian eigenmode |v⟩ is decomposed in the N-qubit Pauli basis.
For each Pauli string P = σ₁ ⊗ ... ⊗ σ_N, we compute:

    c_P = ⟨vec(P)|v⟩ / √d

where d = 2^N. The weight in sector k (k = number of X/Y factors) is:

    w_k = Σ_{P: n_XY(P) = k} |c_P|²

Sector k=0 contains only {I,Z}^N strings: the fully immune (lens) sector.
Sector k>0 contains coherences: the light sector.

### Global correlation

| N | active modes | corr(\|Re(λ)\|, light fraction) |
|---|-------------|-------------------------------|
| 2 | 13 | +0.234 (weak) |
| 3 | 60 | +0.215 (weak) |
| 4 | 251 | +0.310 (moderate) |
| 5 | 1018 | +0.336 (moderate) |

**Source:** [`simulations/primordial_superalgebra.py`](../../simulations/primordial_superalgebra.py) Step 3

The correlation is positive: modes with larger absorption rates carry more
light (X,Y) character. It is loose because the light fraction, 1 − w₀, asks
only whether a string holds an X or a Y at all, and the rate asks how many:
for every eigenmode

    Re(λ) = −2γ · Σ_k k·w_k

exactly ([the Absorption Theorem](../../docs/proofs/PROOF_ABSORPTION_THEOREM.md)).
Against that mean the correlation is 1. The third digit of the loose one at
N = 4 hangs on which vectors the solver takes where several modes share an
eigenvalue: 0.310 to 0.312 on six orders of the basis.

### Palindromic pair analysis: the light-lens swap

For each palindromic pair, the *slow* partner (Re ≈ 0, long-lived) and
*fast* partner (Re ≈ -2Σγ, short-lived) have their sector weights compared.

**N=2 (7 pairs):**

| k | slow (Re ≈ 0) | fast (Re ≈ -2Σγ) | Δ |
|---|--------------|-------------------|-----|
| 0 | 0.4286 | 0.0000 | +0.4286 |
| 1 | 0.5714 | 0.5714 | 0.0000 |
| 2 | 0.0000 | 0.4286 | -0.4286 |

**N=3 (32 pairs):**

| k | slow (Re ≈ 0) | fast (Re ≈ -2Σγ) | Δ |
|---|--------------|-------------------|-----|
| 0 | 0.2292 | 0.0208 | +0.2084 |
| 1 | 0.5417 | 0.2083 | +0.3334 |
| 2 | 0.2083 | 0.5417 | -0.3334 |
| 3 | 0.0208 | 0.2292 | -0.2084 |

**N=4 (115 pairs):**

| k | slow (Re ≈ 0) | fast (Re ≈ -2Σγ) | Δ |
|---|--------------|-------------------|-----|
| 0 | 0.1013 | 0.0047 | +0.0966 |
| 1 | 0.3652 | 0.1913 | +0.1739 |
| 2 | 0.3401 | 0.3349 | +0.0052 |
| 3 | 0.1913 | 0.3652 | -0.1739 |
| 4 | 0.0021 | 0.1039 | -0.1018 |

**N=5 (512 pairs):**

| k | slow (Re ≈ 0) | fast (Re ≈ -2Σγ) | Δ |
|---|--------------|-------------------|-----|
| 0 | 0.0569 | 0.0053 | +0.0516 |
| 1 | 0.2264 | 0.0859 | +0.1406 |
| 2 | 0.3689 | 0.2565 | +0.1124 |
| 3 | 0.2565 | 0.3689 | -0.1124 |
| 4 | 0.0859 | 0.2264 | -0.1406 |
| 5 | 0.0053 | 0.0569 | -0.0516 |

**Source:** [`simulations/primordial_superalgebra.py`](../../simulations/primordial_superalgebra.py) Step 3

### The palindromic weight inversion

Π exchanges I ↔ X and Z ↔ iY at each site, so it takes a Pauli string with k
factors in {X,Y} to one with N-k. A mode v and its image Πv, a mode at the
mirrored eigenvalue, therefore have each other's weights read backward,

    slow[k] = fast[N - k]

exactly, at every N. The tables show it in all four printed decimals at
N = 2, 3 and 5. At N = 4 they miss it by up to 0.0052: more than half of the
pairs there lie on the centre line Re(λ) = −Σγ, where neither partner is the slow
one, and the script sets two modes of one eigenvalue side by side that are not
each other's image. Which vectors stand there is the eigensolver's choice, and
the third decimal of that table with it.

**At the two spectral edges:** The slow partner (long-lived, nearer zero
decay) occupies the lens edge `k=0`; the fast partner (short-lived, nearer the
maximal decay edge) occupies the light edge `k=N`.

    Slow edge = more lens weight, less light weight
    Fast edge = more light weight, less lens weight

The pair comparison exchanges the light/lens labels. It does not describe a
trajectory bouncing between the two eigenmodes; "trapped light becomes mass"
remains an analogy outside this calculation.

---

## 4. Seidel Aberration Decomposition

### Method

The anticommutator A = {L_H, L_D^s} is transformed to the Pauli basis:

    A_pb = U† A U

where U has normalized Pauli basis vectors as columns. For each weight
sector k, the diagonal block ||A_{kk}||_F measures the intra-sector
aberration. The fraction ||A_{kk}||/||A|| gives the contribution of
sector k to total aberration.

### Results

At N=2, A = 0 (exact Pythagorean). No aberration to decompose.

**N=3 (dim = 64):**

| k | dim_k | \|\|A_{kk}\|\| | fraction |
|---|-------|-----------|----------|
| 0 | 8 | 0 | 0 |
| 1 | 24 | 1.600 | 0.5774 |
| 2 | 24 | 1.600 | 0.5774 |
| 3 | 8 | 0 | 0 |

Cross-sector: k=0 ↔ k=2 (0.289), k=1 ↔ k=3 (0.289)

**N=4 (dim = 256):**

| k | dim_k | \|\|A_{kk}\|\| | fraction |
|---|-------|-----------|----------|
| 0 | 16 | 0 | 0 |
| 1 | 64 | 5.543 | 0.5774 |
| 2 | 96 | 0 | 0 |
| 3 | 64 | 5.543 | 0.5774 |
| 4 | 16 | 0 | 0 |

Cross-sector: k=0 ↔ k=2 (0.289), k=2 ↔ k=4 (0.289)

**N=5 (dim = 1024):**

| k | dim_k | \|\|A_{kk}\|\| | fraction |
|---|-------|-----------|----------|
| 0 | 32 | 0 | 0 |
| 1 | 160 | 13.576 | 0.5000 |
| 2 | 320 | 7.838 | 0.2887 |
| 3 | 320 | 7.838 | 0.2887 |
| 4 | 160 | 13.576 | 0.5000 |
| 5 | 32 | 0 | 0 |

Cross-sector: k=0 ↔ k=2 (0.250), k=1 ↔ k=3 (0.144), k=2 ↔ k=4 (0.144),
k=3 ↔ k=5 (0.250)

**Source:** [`simulations/primordial_superalgebra.py`](../../simulations/primordial_superalgebra.py) Step 4

### Structure of the aberration

Three properties are exact at every N tested:

1. **Nothing happens inside a pure sector.** The fully immune sector (k=0,
   all I/Z) and the fully coherent sector (k=N, all X/Y) have exactly zero
   diagonal blocks, because no move of the Hamiltonian starts and ends in one
   of them. They are not left alone: from N = 3 on the anticommutator joins each
   to the sector two steps away.

2. **The aberration profile is perfectly palindromic.**
   ||A_{kk}|| = ||A_{N-k,N-k}|| for all k. The aberration itself
   respects the palindromic symmetry.

3. **Cross-sector coupling connects k to k±2.**
   Not k±1. This matches the Hamiltonian's selection rule: XX and YY each
   swap {I,Z} and {X,Y} on both sites of their bond, ZZ on neither, so a
   move changes k by 0 or ±2.

### Optical analogy

In classical optics (Seidel theory), lens aberrations come in types:
- Spherical: uniform across the aperture
- Coma: asymmetric, strongest off-center
- Astigmatism: orientation-dependent

The cavity's aberration is **interior-dominated**: the diagonal blocks of the
pure sectors (edges of the aperture in mode space) are zero, and those of the
mixed sectors (interior) hold exactly two thirds of ‖A‖²; the last third stands
between sectors two apart. The two thirds are a count, the same at every N ≥ 3
and on every graph under equal light: of the moves a Heisenberg bond makes, two
in three keep k, and those that change it carry the same mean square. At even N
the diagonal block of the center sector k = N/2 is also zero, because the
centered light is zero there; at N=4, k=1 and k=3 hold the two thirds.

This is closest to **coma**: the aberration is off-center, concentrated
just inside the edge of the "mode aperture."

---

## 5. Light and Lens: Two Faces of One Coin

### What connects light and lens

Not temperature. Not coupling strength. Not noise.

**Symmetry.**

On every site the Π operator exchanges the two sectors of the superalgebra:
{I,Z} ↔ {X,Y}, lens ↔ light. Its linear transport sends a generalized
eigenspace to the complementary one. The slow member is lens-weighted and the
fast member light-weighted at the spectral edges. This algebra does not make
the two members a physical standing wave.

### What temperature does NOT do

The current finite-N thermal-channel census ([THERMAL_BLACKBODY.md](../spectral/THERMAL_BLACKBODY.md))
adds spontaneous emission and absorption to the spin-chain generator. At
`N=4`, `n_bar=10` has 212/256 tolerance-classified oscillating modes and
`Q_max=4.235`; the `n_bar=0` endpoint already includes spontaneous emission.
These spectral counts do not measure thermal photons, brightness, or an image,
and they do not establish a connection between light
and lens.

The surviving statement is algebraic: Π is an operator identity of the Pauli
algebra under local Z-dephasing. The thermal-channel producer is a different
generator, and no temperature endpoint or heat-production statement follows
from Π alone.

### Why the cross term is zero at N=2 and not beyond

The cross term comes from the spectators. Every Heisenberg bond move
joins two strings whose XY-weights at the bond sites sum to 2, so the bond
sites cancel against the dissipator's centre; what remains is the XY-weight
of the N − 2 other sites, whose variance grows as N − 2 (F49's spectator
variance). At N = 2 there are no spectators, and nothing remains. From N = 3 on
‖{L_H, L_D^s}‖ is 2γ√(N−2)·‖L_H‖ on every graph alike. Of the square itself it
stays a part that does not fade: on the chain at γ = 0.05 J its norm is 1.8, 2.1
and 2.2 % of the norm of (L_H + L_D^s)² at N = 3, 4 and 5.

### What the palindromic weight swap means

The equation `slow[k] = fast[N-k]` says: whatever the slow mode is
(in terms of its {I,Z} vs {X,Y} composition), its image under Π is its
exact complement. If the slow mode has weight concentrated at low k
(lens-like), the fast mode has weight concentrated at high k
(light-like), and vice versa.

This is not a statistical tendency. It is an exact algebraic identity,
a consequence of Π mapping weight sector k to weight sector N-k.

Π transports the partner generalized eigenspace to the complementary sector.
That static relation does not show a single mode oscillating between sectors
or a physical exchange of structure and signal.

### The dynamic counterpart (April 5, 2026)

The face-swap above is a static algebraic identity: `slow[k] = fast[N-k]`
holds exactly between a mode and its image, independently of time or trajectory. But a Lindblad flow
carries a mode through this face-swap at a finite rate, and near the
cusp at CΨ = 1/4 that passage has a measurable duration.

[Boundary Navigation](../crossing/BOUNDARY_NAVIGATION.md) closed the
critical slowing question with a closed-form dwell-time formula: for
Bell+ under Z-dephasing, K_dwell = γ·t_dwell = 1.080088·δ, where δ is
the half-width of a window around the crossing. This is exact to machine
precision across γ ∈ [0.1, 10]. The same δ-window is traversed in a fixed
K-interval regardless of how fast γ is driving the flow.

This dwell-time calculation follows a Bell+ trajectory through a chosen CΨ
window. It does not show one eigenmode oscillating between Π partners or a
standing wave dissolving into a classical attractor. `K_dwell` measures the
window-crossing duration for that trajectory and threshold.

The prefactor 1.080088 is Bell+ specific. Other initial states produce
different |dCΨ/dt| at the crossing and therefore different prefactors.

**Resolved (April 5, 2026):** The prefactor IS a pure function of the
light-face sector weight for Bell+: prefactor = (2+4W₂)/(1+6W₂), where
W₂ is the k = 2 weight at the crossing. This works because Bell+ has only
even-weight Pauli content, so Ψ = √(2W₂)/3 connects coherence directly
to the sector weight. For states with odd-weight content (e.g. |+⟩^{⊗2},
prefactor = 1.725), the relationship requires Pauli coefficient magnitudes
beyond the sector weights. See
[Dwell Prefactor from Weights](../crossing/DWELL_PREFACTOR_FROM_WEIGHTS.md).

### Pair-level finite readings (corrected September 6, 2026)

The perturbation run in
[F1 Pair-Rate Balance](PI_PAIR_FLUX_BALANCE.md) supports one narrow result: at
`N=5`, ten unambiguously continued complementary-rate matches preserve
`Re(lambda_slow)+Re(lambda_fast)=-2 Sigma_gamma` to machine precision after a
bond-0 perturbation. Degeneracies prevent the greedy matching from supporting a
global mode-by-mode perturbation claim. No transported flux was measured.

The later full census also separates two operations that the original account
merged:

1. Linear F1, `lambda -> -lambda-2 Sigma_gamma`, has 10,903 unordered
   two-member orbits and 34 fixed eigenvalues at `lambda=-Sigma_gamma` across
   `N=2,...,7`.
2. The conjugate-composite map
   `lambda -> -conj(lambda)-2 Sigma_gamma` has 9,921 unordered two-member
   orbits and 1,998 fixed eigenvalues on `Re(lambda)=-Sigma_gamma`.

Both counts include algebraic multiplicity and account for all 21,840
eigenvalues. Fixed multiplicities obey the ordinary involution identity
`total = 2*(two-member orbits) + fixed multiplicity`; they are not a separate
binary-inheritance law. The earlier golden-ratio/mod-10 mechanism concerned
the wrong fixed locus and is withdrawn.

---

## Methodology

- Heisenberg chain H = J Σ(X_a X_b + Y_a Y_b + Z_a Z_b), J = 1.0
- Z-dephasing: D[Z_k] at rate γ per site
- Liouvillian constructed as 4^N × 4^N superoperator matrix
- Anticommutator computed via direct matrix product
- Sector decomposition via projection onto N-qubit Pauli basis
- Pauli strings classified by number of X/Y factors (k = 0..N)
- Full eigendecomposition (numpy.linalg.eig) for Steps 3-4

Computation: N=2-6 (Step 1-2), N=2-5 (Steps 3-4).
Total runtime: 35 s on a single core.

## Source

- Simulation: [`simulations/primordial_superalgebra.py`](../../simulations/primordial_superalgebra.py)
- Results: [`simulations/results/primordial_superalgebra.txt`](../../simulations/results/primordial_superalgebra.txt)
- Theory: `hypotheses/PRIMORDIAL_QUBIT.md`
- Standing waves: `experiments/mirror/FACTOR_TWO_STANDING_WAVES.md`
- Optical cavity: `experiments/dynamics/OPTICAL_CAVITY_ANALYSIS.md`
- Thermal analysis: `experiments/spectral/THERMAL_BLACKBODY.md`
- Π definition: `docs/proofs/MIRROR_SYMMETRY_PROOF.md`
