# Symmetry Census: How Many Exits Does This System Have?

**Status:** Enumeration complete for N=3-7 chain, and at N=4-5 for four connected topologies (chain, ring, star, complete). Disconnected graphs are not surveyed here and do not obey the counts below.
**Date:** April 12, 2026
**Authors:** Thomas Wicht, Claude (Opus 4.6)
**Script:** `simulations/symmetry_census.py`
**Data:** `simulations/results/symmetry_census/census_results.json`
**Perspective:** Zeiss/Abbe: enumerate the surfaces before building more instruments.

---

## 1. Symmetries of the Heisenberg + Z-dephasing Liouvillian

Four symmetries were checked. Three commute with the Liouvillian as a superoperator. One (Π) relates eigenvalues but does not block-diagonalize.

### 1.1 U(1) excitation-number conservation

**Generator:** N_bra = Σ |1⟩⟨1|_k acts on the bra side; N_ket on the ket side.

The Heisenberg Hamiltonian conserves total excitation number (XX+YY swaps but does not create/annihilate). Z-dephasing is diagonal and preserves excitation number. Therefore the Liouvillian superoperator preserves (w_bra, w_ket) for each operator basis element |i⟩⟨j|, where w = popcount(i).

This decomposes the operator space into (N+1)² sectors labeled by (w_bra, w_ket) with w ∈ {0, ..., N}.

### 1.2 n_XY parity: redundant with U(1)

**Finding:** The n_XY parity of the operator basis element |i⟩⟨j| is popcount(i ⊕ j) mod 2, which equals |w_bra − w_ket| mod 2. This is entirely determined by the excitation-number sector (w_bra, w_ket).

**Proof sketch.** The Hamming distance d(i, j) = popcount(i ⊕ j) has the same parity as |popcount(i) − popcount(j)|, because each bit flip changes the weight by exactly ±1, so reaching weight w' from weight w requires at least |w − w'| flips, and any additional flips come in cancel-pairs (flip and unflip), preserving parity.

**Consequence.** The [n_XY parity selection rule](../../docs/proofs/PROOF_PARITY_SELECTION_RULE.md) is correct and valuable operationally (it proves SE states cannot reach odd-parity modes), but it does not provide block-diagonalization beyond what U(1) conservation already gives. The "even" and "odd" subspaces V_even, V_odd are simply the unions of sectors (w, w') with |w − w'| even or odd, respectively.

### 1.3 Spin-flip X⊗N

**Symmetry:** U = X₁ ⊗ X₂ ⊗ ... ⊗ X_N conjugation. UHU† = H (the Heisenberg Hamiltonian is spin-flip invariant). UL_kU† = −L_k (since XZX = −Z), but the dissipator is quadratic in L_k, so the overall Liouvillian is invariant.

**Action on sectors:** Maps (w, w') to (N−w, N−w'). For odd N (like N=5), no sector maps to itself. For even N (like N=4), the sector (N/2, N/2) is self-conjugate.

**Block-diagonalization:** Pairs sectors into {(w, w'), (N−w, N−w')}. Within each paired space, the ± eigenspaces of the spin-flip superoperator are invariant subspaces of L. But this does not increase the sector count for odd N (it just identifies related pairs).

### 1.4 Spatial reflection (reflection-symmetric gamma profile)

For the chain with γ_k = γ_(N−1−k), including non-uniform palindromic profiles, the reflection k ↔ N−1−k is a symmetry. It acts within each (w, w') sector (since reflection preserves excitation numbers). This further splits each sector into ± eigenspaces. The typed layer holds the iff, the refinement exact if and only if γ_l = γ_(N−1−l), as `InhomogeneousGammaF71BreakingWitness`, whose tests check it on the XY chain at N = 4, 5, 6, together with the size of the breaking, exactly 2^(N−1) times the asymmetry norm.

**Verified numerically:** For N=5 uniform gamma, max eigenvalue multiplicity is 14. For IBM sacrifice gamma (reflection broken), max multiplicity drops to 6. The reduction comes from both the loss of reflection symmetry and the shift in eigenvalue structure caused by the non-uniform gamma profile (different absorption theorem rates lift accidental degeneracies).

### 1.5 Π conjugation (spectral mirror, not block-diagonalizing)

The [Π operator](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md) satisfies LΠ = −Π(L + 2Σγ·I), which implies that for every eigenvalue λ, the value −λ − 2Σγ is also an eigenvalue. This produces the palindromic spectrum but does NOT block-diagonalize L (Π does not commute with L; it anti-commutes up to a shift).

**Verified:** 1024/1024 eigenvalues are palindromic-paired at N=5 (zero unpaired).

### Summary table

| Symmetry | Independent? | Block-diagonalizes? | Broken by sacrifice gamma? |
|----------|-------------|--------------------|-----------------------------|
| U(1) excitation number | Yes | Yes: (N+1)² sectors | No |
| n_XY parity | **No** (implied by U(1)) | No additional structure | n/a |
| Spin-flip X⊗N | Yes | Pairs sectors, ± split | No |
| Spatial reflection | Yes (reflection-symmetric rates) | Yes: ± within sectors | **Yes** |
| Π conjugation | Yes | No (spectral pairing only) | No |

---

## 2. Sector enumeration

### Sector counts for chain topology

| N | D | d² | Basic sectors (w_bra, w_ket) | With spin-flip |
|---|---|-----|------------------------------|----------------|
| 3 | 8 | 64 | 16 | 16 |
| 4 | 16 | 256 | 25 | 26 |
| 5 | 32 | 1024 | 36 | 36 |
| 6 | 64 | 4096 | 49 | 50 |
| 7 | 128 | 16384 | 64 | 64 |

The basic sector count is always (N+1)². For even N, one additional spin-flip sector appears from the self-conjugate sector (N/2, N/2).

### N=5 sector dimensions

The largest sectors are the "interior" ones near w_bra = w_ket = N/2:

| Sector (w, w') | Dimension | Notes |
|-----------------|-----------|-------|
| (2,2) | 100 | Largest; 2-excitation coherence sector |
| (3,3) | 100 | Mirror of (2,2) under spin-flip |
| (2,3) and (3,2) | 100 each | Cross-sector coherences |
| (1,2) and (2,1) | 50 each | SE-to-2exc coherences |
| (1,1) | 25 | SE sector (home of the lens exit) |
| (0,0) and (5,5) | 1 each | Extremal sectors (vacuum and fully excited) |

---

## 3. Asymptotic attractors per sector (N=5, uniform gamma)

### Steady states

**Total: 6 steady states, one per diagonal sector (w, w) with w = 0, ..., 5.**

Each steady state is the maximally mixed state within its excitation sector: ρ_∞(w) = (1/C(N,w)) Σ_{|i⟩, popcount(i)=w} |i⟩⟨i|. No sector has multiple steady states, limit cycles, or dark states.

Off-diagonal sectors (w ≠ w') have zero steady states, and under the uniform positive dephasing of this census all their modes decay, so cross-sector coherences are destroyed asymptotically (ring and star surveyed below). The two halves of that sentence part under a single dephased seat. The first still holds on the open Heisenberg chain at every seat measured at N = 5 and 7 and fails on the N = 4 ring, where a float SVD measures cross-sector weight 4 at every seat ([The Seat That Cuts](../seats/THE_SEAT_THAT_CUTS.md) §5). The second fails on the chain at the blind seats of F157: a coherence between the vacuum and a Hamiltonian eigenmode with a node at the dephased seat is never charged, so it oscillates undamped forever ([The Blind Site](../seats/THE_BLIND_SITE.md) §5, the (0,1) block of F152).

### Sector dynamics summary

| Sector type | Steady states | Oscillatory modes | Decay modes | Slowest rate |
|-------------|---------------|-------------------|-------------|-------------|
| (w, w), diagonal | 1 per sector | Yes (Hamiltonian oscillations) | Yes | 0.318 (w=1,1) |
| (w, w'), off-diag | 0 | Yes | Yes | 0.200 (adjacent sectors) |
| (0, N) and (N, 0) | 0 | No | 1 only | 2Σγ = 1.000 |

### Exit count

**A connected system with positive dephasing at every site has exactly N+1 exits.** Each excitation sector w = 0, ..., N has one attractor (the maximally mixed state within that sector). No "hidden exits" were found in this uniform-rate census. Dephasing at every site is sufficient, not necessary: [the asymptotic proof's scope](../../docs/proofs/PROOF_ASYMPTOTIC_SECTOR_PROJECTION.md#scope-and-limitations) certifies six of seven sparse supports at N = 5 with the same N+1 exits, while the seventh, the centre seat alone, keeps a twelve-dimensional stationary space ([The Seat That Cuts](../seats/THE_SEAT_THAT_CUTS.md) §5, where a GF(p) read and a construction meet) and an undamped space of exactly 24 dimensions around it, closed by the same scope section.

The [lens exit](../dynamics/CONCENTRATOR_GEOMETRY.md) is the approach to the w=1 attractor via the slow mode. The [cusp exit](../crossing/CUSP_LENS_CONNECTION.md) is the simultaneous thermalization within multiple occupied sectors. These are not two exits of a system with two attractors; they are two dynamical paths through a system with N+1 attractors.

---

## 4. Which sectors are reachable from physical initial states?

| Initial state | Sectors populated | (w, w') pairs | Exit path |
|---------------|-------------------|---------------|-----------|
| \|0⟩⊗N | 1 | (0,0) | Trivially at attractor |
| \|1⟩⊗N | 1 | (5,5) | Trivially at attractor |
| Neel \|01010⟩ | 1 | (w,w) diagonal only | Single-sector, at attractor |
| W_N | 1 | (1,1) | Lens exit (SE sector) |
| GHZ | 4 | (0,0), (0,5), (5,0), (5,5) | Cusp exit (multi-sector) |
| Bell+(2,3)\|0⟩ | 4 | (0,0), (0,2), (2,0), (2,2) | Cusp exit |
| \|+⟩⊗N | 36 | All | Populates every sector |

Product states and W states are already "pre-sorted" into a single sector and reach their attractor without drama. Multi-sector states (GHZ, Bell+, |+⟩⊗N) exhibit cusp-like dynamics as coherences between sectors decay at rates proportional to the sector separation.

The off-diagonal sectors (w ≠ w') carry the coherences between excitation sectors. These always decay, and the Absorption Theorem sets the scale: a coherence at Hamming distance m decays at 2γm, so the sector's SLOWEST rate is 2γ·|w − w'|. Adjacent sectors (|w − w'| = 1) are the slowest, floored at 2γ = 0.200 for uniform γ = 0.1 at N=5; the fully separated sector (|w − w'| = N) is a single coherence at distance N and sits at 2γN = 1.000. Only the two end sectors (0,1) and (N−1,N) are flat at their floor. The interior ones spread above it: measured at N=5, γ = 0.1, the (1,2) sector runs 0.200 to 0.600 and (2,3) runs 0.200 to 1.000.

---

## 5. Topology comparison (N=4, 5; uniform gamma = 0.1)

### N=4

| Topology | Bonds | Stationary | Distinct eigenvalues | Max degeneracy | Extra symmetry |
|----------|-------|------------|---------------------|----------------|----------------|
| Chain | 3 | 5 | 127 | 14 | Reflection ℤ₂ |
| Ring | 4 | 5 | 73 | 24 | Cyclic C₄ |
| Star | 3 | 5 | 75 | 16 | Leaf permutation S₃ |
| Complete | 6 | 5 | 43 | 36 | Full permutation S₄ |

### N=5

| Topology | Bonds | Stationary | Distinct eigenvalues | Max degeneracy |
|----------|-------|------------|---------------------|----------------|
| Chain | 4 | 6 | 488 | 14 |
| Ring | 5 | 6 | 276 | 22 |
| Star | 4 | 6 | 202 | 30 |
| Complete | 10 | 6 | 100 | 54 |

**Universal across connected topologies: exactly N+1 = 6 stationary states.** The four surveyed above are all connected, and the number of exits does not depend on which connected topology it is. It does depend on connectivity, which this census does not vary: by F4's component factorisation Π_c (|c| + 1), a disconnected N = 5 graph has 12 stationary states when it splits 2 + 3 and 32 when it has no bonds at all, against the 6 tabulated above ([F4 kernel dimension by components](../../docs/proofs/PROOF_F4_KERNEL_DIMENSION_BY_COMPONENTS.md); those two are formula values, not measurements of this survey).

**Topology-dependent: the degeneracy structure.** Higher symmetry (complete graph has S_N permutation group) produces higher degeneracies and fewer distinct eigenvalues. This means the transient dynamics (approach to equilibrium) depends strongly on topology, even though the set of attractors is the same across connected topologies.

The chain has the fewest degeneracies (488 distinct out of 1024) and the richest transient structure. The complete graph is maximally degenerate (100 distinct, max degeneracy 54) and has the simplest transient.

---

## 6. Open questions from this census

1. **When does n_XY parity add structure?** The n_XY count of |i⟩⟨j| is the Hamming distance, whose parity is that of w_bra − w_ket, so wherever excitation number is conserved the parity adds nothing (§1.2). Amplitude damping does not change that: σ₋ρσ₋† lowers both weights together, so the joint (w_bra, w_ket) grading breaks while w_bra − w_ket stays a symmetry, and the parity is again its shadow ([the parity selection rule](../../docs/proofs/PROOF_PARITY_SELECTION_RULE.md), its amplitude-damping paragraph). A transverse field breaks the parity outright ([F61](../../docs/ANALYTICAL_FORMULAS.md), Breaks for; [the direct sum](../../docs/proofs/DIRECT_SUM_DECOMPOSITION.md)). The parity is independent information for a Hamiltonian that changes the excitation number in steps of two, XX bonds alone for instance. Counted on the chain at N = 3, 4 with amplitude damping and Z dephasing: the XXZ Liouvillian falls into 2N + 1 blocks, one per value of w_bra − w_ket; with XX bonds alone into exactly two, the two parities; with a transverse X field on one site into one ([`simulations/mirror/cube_old_questions_gate.py`](../../simulations/mirror/cube_old_questions_gate.py) G9).

2. **High degeneracies explained.** For the N=5 uniform chain, max multiplicity is 14. The known block-diagonalizing symmetries predict at most 4× degeneracy, while the [absorption theorem](../../docs/proofs/PROOF_ABSORPTION_THEOREM.md) gives Re(λ) = −2γ·⟨n_XY⟩_v for a full eigenmode v. The measured degenerate modes on a common rate grid value therefore share the same average light content, not necessarily one integer-weight basis sector. SU(2) is broken by dephasing. See [Degeneracy Hunt](../spectral/DEGENERACY_HUNT.md) for the full analysis.

3. **Does the exit count change for non-Markovian dynamics?** The N+1 exits are a consequence of the Lindblad (Markovian) framework. Under non-Markovian dephasing (memory effects), the sector conservation might be approximate rather than exact.

4. **Block-resolved spectral form factor.** The existing SFF producer groups full-spectrum eigenvalues into approximate decay-rate/average-light bands; [D09](../../docs/proofs/derivations/D09_SECTOR_SFF_PAIRING.md) proves equality for reflected bands. Those bands are not invariant fixed-XY-weight eigenspaces. The Census instead supplies exact joint-popcount blocks labeled by (p,q). An unfolded SFF within irreducible pieces of those blocks could test for block-specific spectral statistics without conflating the two decompositions.

5. **The topology knob.** Chain has 488 distinct eigenvalues, complete graph has 100. This 5x difference in spectral complexity means the approach to equilibrium is qualitatively different. Is there a topology-dependent "optical" structure (cavity modes, standing waves) that explains the extra complexity of the chain, or is it simply the absence of permutation symmetry?

---

## Files

- `simulations/symmetry_census.py` (enumeration and analysis)
- `simulations/results/symmetry_census/census_results.json` (raw data)
- [Parity Selection Rule](../../docs/proofs/PROOF_PARITY_SELECTION_RULE.md) (n_XY parity proof)
- [Mirror Symmetry Proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md) (Pi conjugation)
- [Cusp-Lens Connection](../crossing/CUSP_LENS_CONNECTION.md) (two-exit framework)
- [Concentrator Geometry](../dynamics/CONCENTRATOR_GEOMETRY.md) (lens exit)

---

*April 12, 2026. Enumeration, not interpretation. The Zeiss questions are answered; what we build next depends on what the data say.*
