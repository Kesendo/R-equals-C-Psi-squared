# Proof: Block-CΨ at 1/4 (chromaticity-universal inheritance from R=CΨ²)

*Date: 2026-05-07 (last refreshed 2026-12-28; the change history lives in git)*
*Authors: Thomas Wicht + Claude*
*Tier: Tier 1 derived (algebraic identity)*

---

## Theorem 1: CΨ_block(0) = 1/4 on the Dicke superposition

For any number N of qubits and any n from 0 to N−1, the maximally-coherent pure-state
superposition

$$|\psi\rangle = \frac{|D_n\rangle + |D_{n+1}\rangle}{\sqrt{2}}$$

(with |D_k⟩ the popcount-k Dicke state) has, on the (popcount-n, popcount-(n+1))
coherence block, the identity

$$C_\text{block}(t=0) = \sum_{(a,b) \in \text{block}} |\rho_{ab}|^2 = \frac{1}{4}$$

**exactly**, independent of N and n, and so of the chromaticity c = min(n, N−1−n) + 1,
which counts the Hamming distances that occur in the block
([F74](../ANALYTICAL_FORMULAS.md#f74)). With Ψ_block = ℓ₁/ℓ₁_max, where ℓ₁ = Σ|ρ_{ab}|
over the M_block cells of the block and ℓ₁_max = √M_block/2 is the most any state gives
it, Ψ_block = 1 here, and

$$C\Psi_\text{block}(t=0) = \frac{1}{4} \quad \text{for any } N \text{ and } n.$$

The same 1/4 Mandelbrot-cardioid boundary that R=CΨ² instances at the
single-qubit level (Layer 1, [Quarter-Boundary Roadmap](PROOF_ROADMAP_QUARTER_BOUNDARY.md))
and at the 2-qubit subsystem level (Layer 2) **also** instances at every
coherence-block level from a single combinatorial identity.

## Proof of Theorem 1

The (popcount-n, popcount-(n+1)) block is the set of matrix entries ρ_{ab} where
popcount(a) = n and popcount(b) = n+1. The block dimension is

$$M_\text{block} = \binom{N}{n} \cdot \binom{N}{n+1}.$$

For our chosen initial state, every block entry equals

$$\rho_{ab}(0) = \frac{1}{2}\langle a | D_n\rangle \langle D_{n+1} | b\rangle
= \frac{1}{2 \sqrt{\binom{N}{n} \binom{N}{n+1}}}
= \frac{1}{2\sqrt{M_\text{block}}}.$$

Hence

$$C_\text{block}(0) = \sum_{(a,b) \in \text{block}} |\rho_{ab}(0)|^2
= M_\text{block} \cdot \frac{1}{4 M_\text{block}}
= \frac{1}{4}.$$

The result depends only on the count of block entries (M_block) and the
uniform amplitude (1/(2√M_block)). It is independent of the chromaticity
c. The way the M_block entries split across HD-channels matters for the
**dynamics** under dephasing, but not for the t = 0 algebraic identity.

For the ℓ₁ side: the M_block equal entries add up to ℓ₁ = √M_block/2. No state has
more, because Cauchy-Schwarz over the cells gives ℓ₁² ≤ M_block · C_block, and
C_block ≤ 1/4 by Theorem 2. So Ψ_block = 1, and the product CΨ_block(0) = 1/4 follows.

∎

## Theorem 2: 1/4 as block-purity maximum (universal over all states)

The 1/4 above is the **tight upper bound** of C_block over ANY density
matrix ρ on the full 2^N N-qubit Hilbert space, not just pure states,
not just states with support in popcount-{n, n+1}, but all states.

**Statement.** For any density matrix ρ on the N-qubit Hilbert space, the
(popcount-n, popcount-(n+1)) coherence block content satisfies

$$C_\text{block} = \sum_{(a,b) \in \text{block}} |\rho_{ab}|^2 \leq \frac{1}{4}$$

with equality iff ρ is a **balanced two-sector pure state** (|φ_n⟩+|φ_{n+1}⟩)/√2,
where |φ_k⟩ is ANY normalized state in popcount-k (the within-sector amplitudes are
free, see the saturation analysis). The bare C_block bound is realised by this whole
continuous family; the canonical Dicke superposition (|D_n⟩+|D_{n+1}⟩)/√2 is a member
that also maximises the ℓ₁-factor Ψ_block, and with it the full **CΨ_block** ("On Ψ_block"
below names the others that do).

**Proof.** Let p_k = Σ_{popcount(a)=k} ρ_{aa} be the weight on popcount-k
states. Then Σ_k p_k = Tr(ρ) = 1 and each p_k ≥ 0.

Cauchy-Schwarz on density-matrix entries gives |ρ_{ab}|² ≤ ρ_{aa} · ρ_{bb}
for any (a, b). Summing over the (popcount-n, popcount-(n+1)) block:

$$C_\text{block} = \sum_{(a,b) \in \text{block}} |\rho_{ab}|^2
\leq \sum_a \rho_{aa} \cdot \sum_b \rho_{bb}
= p_n \cdot p_{n+1}.$$

By AM-GM applied to (p_n, p_{n+1}) with p_n + p_{n+1} ≤ 1,

$$p_n \cdot p_{n+1} \leq \left(\frac{p_n + p_{n+1}}{2}\right)^2 \leq \frac{1}{4}.$$

Hence C_block ≤ 1/4. Equality needs three things:

1. **p_n + p_{n+1} = 1**: ρ has support only in popcount-{n, n+1} sectors
   (no other popcount weight).
2. **p_n = p_{n+1} = 1/2**: balanced sector amplitudes.
3. **|ρ_{ab}|² = ρ_{aa} · ρ_{bb} for all block (a, b)**: Cauchy-Schwarz
   saturation, meaning ρ restricted to popcount-{n, n+1} has **rank 1** (write
   ρ_{ab} = ⟨v_a, v_b⟩; equality makes every v_a parallel to every v_b, so all of them
   lie on one line), i.e. it
   is a pure two-sector state (|φ_n⟩+|φ_{n+1}⟩)/√2. This rank-1 condition saturates
   the per-entry Cauchy-Schwarz for ANY normalized |φ_n⟩, |φ_{n+1}⟩; it does **not**
   require uniform (Dicke) within-sector amplitudes. (Indeed `ρ_{ab} = ½·φ_n[a]·φ_{n+1}[b]*`
   gives Σ_{ab}|ρ_{ab}|² = ¼·(Σ_a|φ_n[a]|²)(Σ_b|φ_{n+1}[b]|²) = ¼ regardless of the
   within-sector shape.)

The three conditions together force ρ to be a **balanced two-sector pure state**
(|φ_n⟩+|φ_{n+1}⟩)/√2 (conditions 1+2 fix the sector weights at ½ each; condition 3
fixes purity + rank-1 cross-block). The within-sector components remain free, so the
C_block maximiser is a continuous family, not unique; the canonical Dicke state is one
member. ∎

**Remark on Theorem 1.** The Dicke state of Theorem 1 is ONE C_block maximiser (one
member of the balanced-two-sector-pure-state family). Theorem 1 is the special case of
Theorem 2 at the bound; Theorem 2 says no state exceeds ¼.

**Reading.** 1/4 is not "the value where this initial happens to land". It
is the **tight upper bound** on the (popcount-n, popcount-(n+1)) block
coherence content over ALL density matrices on the full N-qubit Hilbert
space, achieved at the Dicke state for the full CΨ_block (and by any balanced
two-sector pure state for the bare C_block). The Mandelbrot-cardioid-cusp
boundary is a hard ceiling at this reading, and the Dicke symmetric
superposition is the canonical realiser. No clever choice of state (mixed,
pure, restricted, or fully general) can exceed 1/4.

**On Ψ_block and the full CΨ_block.** Theorem 2 bounds C_block (the block-
purity content). Multiplying by Ψ_block = ℓ₁/ℓ₁_max ≤ 1 gives
CΨ_block ≤ C_block ≤ 1/4. Equality needs both factors: C_block = ¼ pins the balanced
two-sector pure state (a whole family), and Ψ_block = 1 then needs all |ρ_{ab}| of the
block equal, which makes the moduli within each sector equal. Both factors read moduli
only, so the phases stay free: **CΨ_block = ¼ iff ρ is the canonical Dicke superposition
up to one phase per basis state** (a Z on one qubit gives another member).

The bound once more, from the overlap of a state with its copy Z^N·ρ·Z^N, what the states at C_block = 1/4 are like, and why
Z-dephasing on every site lets none of them stay: [Who Sits on the Quarter](../../experiments/crossing/WHO_SITS_ON_THE_QUARTER.md).

## Theorem 3: Closed-form trajectory under Z-dephasing alone

<!-- STAGE 0 SWEEP RECORD for this section (for us, not for the reader)
Starts that no exchange of two qubits changes: experiments/dynamics/J_BLIND_RECEIVER_CLASSES.md, the others of that kind in its record. The curve at c = 1: F73; flown on two qubits, experiments/hardware/IBM_BLOCK_CPSI_SATURATION.md, `block_cpsi_saturation_kingston_may2026` in both Confirmations registries.
A bond with another ZZ strength: F50, "Breaks for". H projected onto the uniform vectors, one per distance, is diagonal: compute/RCPsiSquared.Core/Symmetry/HdChannelBasis.cs, review/EMERGING_QUESTIONS.md, EQ-022 (b1). The bonds mix the distances: docs/proofs/PROOF_CHROMATICITY.md, C3.
The N operators at distance 1: docs/proofs/PROOF_CHAIN_GAP_DOMINANCE.md §2 and §3, docs/STERILE_BIRTHCANAL_AND_THE_JUNCTION.md, docs/proofs/PROOF_CODIM1_BY_ADDITIVITY.md Theorem B (F125), docs/proofs/PROOF_GREY_GLASS_LADDER_IMAGES.md (F171: these at k = 1, and such a set at every other distance k of the block, in which the start has a share too, not used here); live in compute/RCPsiSquared.Diagnostics/Foundation/FreeFermionFloorWitness.cs and FloorSplitWitness.cs.
The same operators and their adjoints as a meter for light while the bonds run, all of them multiplied into a volume: experiments/gamma/THE_LIGHT_METER_OF_A_RUNNING_CHAIN.md, Laws 2 and 3. What the family does without its signs, one step within distance 1 and the next to the dear cells: docs/CAUGHT_ERRORS.md, 2026-11-03, the floor reflection. A share that a closed set keeps, for another start: experiments/spectral/XOR_SPACE.md.
The start's overlap with them: which modes it reads at all, by their parity, docs/STERILE_BIRTHCANAL_AND_THE_JUNCTION.md; at n = 1, site by site, FloorSplitWitness (s_l = N−1−2l) and the record of reflections/ON_WHAT_CLOSES_ALONE.md; mode by mode, F89, compute/RCPsiSquared.Core/Symmetry/F89AmplitudeLayerClaim.cs, whose |S_c|² on a path of N sites sum to N(N−1)·R(N, 1). The sum of the signs: compute/RCPsiSquared.Core/Symmetry/PopcountCoherencePi2Odd.cs, Krawtchouk.
The same start under the same bonds, its weight sorted by rate: experiments/gamma/Q_SCALE_THREE_BANDS.md, Result 2. The curve live: `inspect --root c2cpsi`, `c2cpsi-scan`. A c = 2 block under any H that conserves the excitation number: docs/proofs/PROOF_DEPHASING_FRONT_RENEWAL.md (F126). The distances 1 and 3 of such a block read on four idle qubits: experiments/hardware/FOLD_SHADOW_IN_EXISTING_HARDWARE.md.
What this section said of the bonds before: docs/CAUGHT_ERRORS.md, 2026-12-28.
Adjacency: this theorem and the pages of the floor treat one block; the text links to them, and of them docs/STERILE_BIRTHCANAL_AND_THE_JUNCTION.md links back. F89 has the same block and the same start and reads another quantity, S(t); no link either way. The light meter page has the same operators and the same question, light read while the bonds run, and names neither this page nor those of the floor.
Searched without a hit on C_block(t) under bonds or on R: docs/GLOSSARY.md, compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs, docs/EXCLUSIONS.md, docs/PREDICTIONS.md, docs/SYMMETRY_FAMILY_INVENTORY.md, docs/LITERATURE_REVIEW.md, hypotheses/, compute/MirrorWorld/.
-->

Under local Z-dephasing γ on each site and no bonds,
|ρ_{ab}(t)| = |ρ_{ab}(0)| · exp(−2γ·HD(a,b)·t), where HD(a,b) is the Hamming distance between basis states a and b. For the
(popcount-n, popcount-(n+1)) block, HD ∈ {1, 3, 5, ..., 2c−1}.

Counting block entries at HD = 2k+1 for k ∈ {0, ..., c−1}:

$$M_{HD=2k+1} = \binom{N}{n-k}
\cdot \binom{N-n+k}{k}
\cdot \binom{N-n}{k+1}.$$

(Choose the n−k shared bits between a and b; from the remaining N−(n−k) sites
choose k bits for a-only; from what remains choose k+1 bits for b-only.)

From the start of Theorem 1, where all entries of the block are equal, the block-purity
trajectory is this formula, from here on called the box:

$$\boxed{C_\text{block}(t) = \frac{1}{4} \cdot \sum_{k=0}^{c-1}
\frac{M_{HD=2k+1}}{M_\text{block}} \cdot \exp(-4\gamma \cdot (2k+1) \cdot t)}$$

where the rate 4γ·(2k+1) on |ρ|² follows from |ρ_{ab}|² ∝ exp(−4γ·HD·t).

For c = 2 (n = 1) this reduces to

$$C_\text{block}(t) = \frac{1}{2N} e^{-4\gamma t} + \frac{N-2}{4N} e^{-12\gamma t}.$$

For c = 3 (n = 2) it becomes a three-exponential sum with weights determined by
the binomial counts above.

**Which bonds leave this curve alone.** The box counts the light alone, the Z-dephasing.
An exchange (Heisenberg) bond changes nothing in it: XX + YY + ZZ = 2·SWAP − 1, so up to a factor
and a constant the bond swaps its two qubits. The start is the same after every swap.
Swapping two qubits in ket and bra at once takes each cell to one of the same Hamming
distance, so light that is equal on every site keeps the state the same after every swap.
The bonds then never act, whatever their strengths and on any graph, and γ alone sets
the curve.
([J-Blind Receiver Classes](../../experiments/dynamics/J_BLIND_RECEIVER_CLASSES.md)
sorts the starts for which this happens.) At c = 1, where one side of the block is a
single state, more is true. A Hamiltonian that conserves the number of excitations
can only turn the other side, the light charges every cell the same, and the curve
holds for all these Hamiltonians ([F73](../ANALYTICAL_FORMULAS.md#f73) is this at n = 0).

**What XX + YY bonds do to it.** These are the bonds of F86 and of the code below, on an
open chain: H = Σ_b (J_b/2)·(X_bX_{b+1} + Y_bY_{b+1}). Such a bond is an exchange without
its ZZ, XX + YY = 2·SWAP − 1 − ZZ. Either part alone would keep the curve on the box: the
swaps find equal cells, and ZZ only turns phases. So does one bond, and so do bonds that
share no site, because a swap feels neither the ZZ of its own two qubits nor that of two
others. For c ≥ 2 it is otherwise where two bonds share a site. To the cell (a, b) a swap
brings the cell with a swapped, less the cell with b swapped. These two lie at the same
distance, and as long as they are equal nothing arrives. The ZZ of the neighbouring bond can
turn their phases apart. Then something does arrive, and (a, b) may lie two nearer or two
farther than they do, where the light charges another price. So the curve leaves the box.
One cell shows it. Applied to the matrix with a 1 in every cell at distance 1,
[H, [H, ·]] puts −4·J_b·J_{b+1} into the cell whose ket has the middle one of three
neighbouring sites filled and whose bra has the outer two, at distance 3.

And the curve cannot hide it. What never leaves distance 1 fades at the slowest rate, and
everything else dies out faster. Nothing else flows into it either: the bonds act unitarily,
and the light moves nothing from cell to cell and takes from all its cells at one rate. In
it lies only a part of the start's weight at distance 1, so late in the run the curve lies
below the box.

A short run hardly shows this. The first step of the bonds stays at its distance, where the
light takes one price from every cell, and only turns phases. Reaching another distance
takes a second step, and what it brings there has no overlap with the start:
⟨u_d, K²u_{d′}⟩ = ⟨Ku_d, Ku_{d′}⟩ = 0 for d ≠ d′, with K = [H, ·] and u_d the matrix with a 1
in every cell at distance d. So at second order in J no distance gains, and since the bonds
keep the sum Σ|ρ_{ab}|², none loses. Third order cancels because reversing J only conjugates
the state. So the curve cannot move before the fourth order in J. On the open chain of
N = 5, at n = 1 and J = 5γ on every bond:

| γt | 0.1 | 0.25 | 0.5 | 1 | 2 | 4 |
|---|---|---|---|---|---|---|
| C_block(t) divided by the box | 0.9996 | 0.947 | 0.672 | 0.537 | 0.501 | 0.500 |

At γt = 0.05 it still stands above the box, by four parts in a million: at first the bonds
can bring more weight nearer than they carry away. How soon it falls depends on their
strength: at J = 0.2γ on every bond the ratio is still 0.966 at γt = 4.

**On other networks.** Let XX + YY bonds join any pairs of sites, J_ij between i and j and 0
where there is no bond. The cell that shows the change is the one from above: site m filled in
the ket only, p and q in the bra only. Into it [H, [H, ·]] puts
−2·(2J_pm·J_mq − J_pq·(J_pm + J_mq)). Let this be zero whichever of three sites stands in the
ket. Subtract the condition for q from the one for m: J_mq·(J_pm − J_pq) = 0, and likewise
for the other two. So among any three sites either all three bonds are equal or at most one is
there, two sites joined to a third are joined to each other as strongly, and every connected
piece of the network is a complete graph with one strength on all its bonds. On such a network
the curve does stay on the box. The ZZ that an XX + YY bond lacks adds up, within a piece, to a
number that depends only on how many excitations the piece holds. No swap changes that, so the
cells that swaps bring together turn their phases alike, and nothing arrives. On every other
network the curve ends below the box, for the reason given above. For c ≥ 2 these networks keep
the curve and no others do. One bond is the smallest of them, three sites in a triangle with
equal bonds the next, and an open chain of three or more sites is none.

**What these bonds cannot carry away, on the open chain.** Let c_l take away the excitation
at site l, with a factor −1 for every excitation to the left of l (the Jordan-Wigner
operator), and let P_n project onto n excitations. Every cell at distance 1 belongs to
exactly one of the N operators P_n·c_l·P_{n+1}, l = 0 … N−1. The commutator of H with c_l
is a sum of the c of the neighbouring sites, so XX + YY bonds of any strengths carry these
operators only into one another. The light lets them all fade at the one rate 2γ, and by
the reasons above nothing else ever flows into them. They are the slowest layer, the floor,
of [Chain Gap-Dominance](PROOF_CHAIN_GAP_DOMINANCE.md) §2, read block by block in
[the sterile and the birth canal](../STERILE_BIRTHCANAL_AND_THE_JUNCTION.md);
Theorem B of [the spectator-intertwiner proof](PROOF_CODIM1_BY_ADDITIVITY.md) has them
for bonds of any strengths.

So the part of the start that lies in them is kept, fading at that one rate. The operator
at l has C(N−1, n) cells, each with a sign, and the start has the same entry in all of
them, so its overlap with the start is this entry times the sum of the signs, K_n(l). All
N operators together hold the share

$$R(N,n) = \frac{1}{N}\sum_{l=0}^{N-1}\left[\frac{K_n(l)}{\binom{N-1}{n}}\right]^2,
\qquad K_n(l) = \sum_{j}(-1)^j\binom{l}{j}\binom{N-1-l}{n-j}$$

of the start's weight at distance 1. Hence, for every N, every t and any strengths,

$$C_\text{block}(t) \geq R(N,n)\cdot\frac{M_{HD=1}}{4 M_\text{block}} e^{-4\gamma t}.$$

At n = 1 the share is (N+1)/(3(N−1)), at N = 5 the one half the table ends on. The
curve ends on the fraction R of the box whenever nothing else in the block stays at
the rate 2γ. For equal bonds this is counted at N = 2 … 6
(`inspect --root fermionfloor`); at N = 7, n = 1, and for one set of unequal bonds in each
of four blocks, the tests below run the curve onto R.

The light can still be read from the late slope. The bonds do not change the sum
Σ|ρ_{ab}|², and the light takes from it at 4γ times the mean distance, each cell counted
by its |ρ_{ab}|² ([the budget](../THE_ONE_SQUARE.md#the-budget)). That is at least 4γ, so
C_block(t) ≤ ¼·e^{−4γt}. And R(N, n) is never zero, because at either end of the chain all
the signs are equal. Between the two bounds the late rate is 4γ, on an open chain of any
length and for any strengths. At c = 1 the N operators are the whole block, R = 1, and the
two bounds meet.

## Numerical verification

Implemented as `compute/RCPsiSquared.Core/F86/BlockCpsiTrajectory.cs` (numerical
EVD-based time evolution, with XX + YY bonds) and
`compute/RCPsiSquared.Core/F86/BlockCpsiClosedForm.cs` (the closed form and R).

| Test | Verified at | Tolerance |
|------|-------------|-----------|
| Theorem 1 (canonical Dicke), c=2 | N = 5, 6, 7, 8, 9, 10 | 1e-10 |
| Theorem 1 (canonical Dicke), c=3 | N = 5 (n=2), 6, 7 | 1e-10 |
| Theorem 1 (canonical Dicke), c=4 | N = 7 (n=3), 8 | 1e-10 |
| Theorem 2 (asymmetric Dicke pure states) | N = 5 with α² = 0.5, 0.6, 0.7, 0.8, 0.9; N = 7 with α² = 0.5 | 1e-10 |
| Which states reach CΨ_block = 1/4: one phase per basis state changes nothing, uneven moduli in a sector keep C_block and lower Ψ_block | (5,1), (5,2) | 1e-12 |
| Theorem 2 upper bound C_block ≤ 1/4 | every case of the row above, and equal weight on three sectors (1/9) | 1e-10 |
| Theorems 1 and 2 on the density matrix itself: the canonical Dicke superposition; 50 random pure states per size and 50 random mixed ones | N = 2 (n = 0, 1), N = 4 (n = 1); pure N = 2, 3, mixed N = 2 | 1e-12, at N = 4 1e-9 |
| Closed-form at t=0, c=2..6 | N = 5, 7, 9, 11 | 1e-12 |
| Closed-form vs numerical, no bonds, c=2, 3, 4 | (N, n) = (5,1), (8,1), (5,2), (6,2), (7,3), γt = 0.025 … 8 | 1e-12, relative |
| Exchange bonds give zero on every distance class | (5,1), (5,2), (6,2), (7,3), unequal strengths | exact |
| XX + YY bonds leave the box exactly where two of them share a site: two steps of the bonds in whole numbers, and the curve at γt = 1 | N = 5, n = 1, 2, all 16 patterns of live bonds | exact; 1e-9 on the ratio |
| XX + YY bonds on a network keep the box exactly where every connected piece is complete with one strength: two steps in whole numbers, and the curve at γt = 1 | all 1024 networks of equal bonds at N = 5, n = 1, 2; all 729 with strengths 0, 1, 2 at N = 4, n = 1; the curve on four networks at N = 5 | exact; 1e-9 on the ratio |
| End of the curve, γt = 8: the box with exchange bonds, R times the box with XX + YY bonds | (5,1), (5,2), (6,2), (7,1), equal and unequal strengths | 1e-9 on the ratio |
| R counted over the cells of the block | (3,1), (4,1), (5,1), (5,2), (6,2), (7,1), (7,2), (7,3) | exact |
| XX + YY bonds leave the box at fourth order in J | (5,1), γt = 0.1 | halving J divides the difference by 16; over three halvings what is missing to 16 falls fourfold each time, to 0.05 |

Tests in `compute/RCPsiSquared.Core.Tests/F86/BlockCpsiTrajectoryTests.cs`; those on the
density matrix in `BlockCoherenceContentTests.cs` beside it, N = 4 in
`compute/RCPsiSquared.Diagnostics.Tests/Foundation/PostEpFlowFieldTests.cs`.

## What this adds to the Roadmap

The [Quarter-Boundary Roadmap](PROOF_ROADMAP_QUARTER_BOUNDARY.md) has two
instances at small d where 1/4 emerges:

- **Layer 1**: single qubit (d = 2). Discriminant of R = C(Ψ + R)² vanishes at
  CΨ = 1/4 (Mandelbrot cardioid cusp).
- **Layer 2**: 2-qubit subsystem (d = 4). Bell pairs cross 1/4 downward under
  dephasing.

The Roadmap's Layer 3 (N-qubit systems) examines full-system and subsystem-pair
crossings as N grows. The present proof works at a different lens of the same
N-qubit system:

- **Coherence-block reading (this proof)**: at any (popcount-n, popcount-(n+1))
  coherence block of N qubits, the maximally-coherent superposition initial state
  sits exactly on the 1/4 boundary by combinatorial identity, and its C_block then
  decays under Z-dephasing alone per the closed form above.

This is a third documented instance of 1/4, parallel to Layers 1–2 rather than
a vertical extension. The proof structure (algebraic identity + closed-form
trajectory) is closer to Layer 1's Mandelbrot anchoring than to Layer 2's
crossing dynamics. What Layer 1 and the block share is one parabola, x·(1 − x), with
its top 1/4 at x = 1/2: there CΨ = u·(1 − u) for the fixed point u = C(Ψ + R), here
C_block ≤ p_n·p_{n+1} with p_n + p_{n+1} ≤ 1. What the top does is not the same. There CΨ
may lie above it, and u turns complex; here x is a weight between 0 and 1, and nothing
lies above. So the number is the same because the parabola is; a common mechanism behind
it the Roadmap does not claim.

## Reading: 1/4 is half of half

The synthesis identity behind all three layers is a single calculus fact:

$$\max_{p \in [0, 1]} p(1-p) = \tfrac{1}{4} \quad \text{at} \quad p = \tfrac{1}{2}.$$

This single fact ties together the layer where 1/2 is anchored and the two
layers where 1/4 emerges as its maxval:

- **Pi2KnowledgeBase: `BilinearApexClaim`** (Tier 1 derived,
  [`Pi2KnowledgeBaseClaims.cs`](../../compute/RCPsiSquared.Core/Symmetry/Pi2KnowledgeBaseClaims.cs)):
  p·(1−p) is maximal at p = 1/2, anchored on
  [the Orthogonality-Selection Family](../../experiments/mirror/ORTHOGONALITY_SELECTION_FAMILY.md).
  The synthesis claim `HalfAsStructuralFixedPointClaim` then closes 1/2's
  three faces (bridge / horizon / substrate) on this primitive.
- **Theorem 2 (this proof).** C_block ≤ p_n · p_{n+1} ≤ 1/4 with maximum at
  p_n = p_{n+1} = 1/2 by AM-GM. The 1/4 is the maxval; the 1/2 is the
  argmax that achieves it.
- **R = CΨ² Mandelbrot cardioid (Layer 1).** Discriminant 1 − 4CΨ = 0 at
  CΨ = 1/4, with the factor 4 from completing the square in the quadratic.
  Equivalent reading: CΨ = (1/2)² where 1/2 emerges as the natural "half"
  from the quadratic's completed-square form.

1/4 inherits across layers because every layer instances the same quadratic
form, and that form's argmax/maxval pair is invariant. The single qubit's
R=CΨ² discriminant, the 2-qubit subsystem's bifurcation crossing, and the
c-block's tight upper bound: three readings, one parabola.

The proof itself does not adjudicate which layer is "deepest". Each layer
where the quadratic-discriminant algebra applies produces 1/4 as its
boundary by inheritance from the universal complete-the-square structure.
The c-universal extension is the strongest form of this so far: the same
number, the same algebra, three documented layers, none privileged as
the deepest instance.

This is consistent with the framework-internal reading that the
classical/quantum dichotomy is a mode of reading (a Lese-Modus), not a world-separation
([Exclusions](../EXCLUSIONS.md)). 1/4 is a transition value in any
reading where R = CΨ² applies; what makes it "the transition" rather than
"a transition at this layer" is the inheritance, not the layer.

## Cross-references

- [Quarter-Boundary Roadmap](PROOF_ROADMAP_QUARTER_BOUNDARY.md):
  Layers 1, 2 (single qubit and 2-qubit subsystem), to which this reading
  runs parallel.
- [F95 angle at the quadratic zero](PROOF_F95_ANGLE_AT_QUADRATIC_ZERO.md):
  the angle-side closed form of the same quadratic-discriminant-zero
  object that Theorem 2 bounds from the magnitude side. F95 gives
  θ(c) = arctan(√(4c − 1)) for c > 1/4 (the framework specialization at
  b = 1/2; this c is the quadratic's constant term, not the chromaticity);
  this proof gives C_block ≤ 1/4 with the maximum attained at the same
  threshold. The two meet at 1/4 and only there: the angle lives above it,
  the block at or below it.
- [On How Two Sides Meet at the Quarter](../../reflections/ON_HOW_TWO_SIDES_MEET_AT_THE_QUARTER.md):
  the geometric reading of "1/4 is half of half" as the polarity-fold
  apex: both ±1/2 sides project to 1/4 under squaring; two distinct
  middles of the polarity pair (arithmetic 0 vs quadratic 1/4).
- [F86a](PROOF_F86A_EP_MECHANISM.md): F86 Statement 1 (Q_EP = 2/g_eff); the
  4-mode reduction of the c=2 block is in
  [the obstruction proof](PROOF_F86B_OBSTRUCTION.md).
- `compute/RCPsiSquared.Core/F86/BlockCpsiTrajectory.cs`: implementation.
- `compute/RCPsiSquared.Core/F86/BlockCpsiClosedForm.cs`: closed-form helper.
- `compute/RCPsiSquared.Core.Tests/F86/BlockCpsiTrajectoryTests.cs`: the tests.
- Memory: `project_rcpsi_to_f86_open_questions` (Question B closure path),
  `project_one_world_two_readings`, `project_algebra_is_inheritance`,
  `project_two_anchors_at_d2`.
