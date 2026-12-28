# J-Blind Receiver Classes

**Status:** Tier 2 (which starts are blind is argued here for the whole state, at every N; the capacities are numerical, at N = 3 to 7)
**Date:** 2026-04-23 (last refreshed 2026-12-26; the change history lives in git)
**Authors:** Thomas Wicht, Claude (Opus 4.7 chat + Opus 4.7 1M Code)
**Source:** closure pass of [EQ-024](../../review/EMERGING_QUESTIONS.md#eq-024), three CC commits on 2026-04-23: `cfa1bbc` (morning: J-channel-capacity sweep, Heisenberg baseline), `c0919eb` (afternoon, Direction 1 of its task list: H-scope, XY-only bifurcation), `6aae630` (Direction 3: receiver optimization). The random samples are from 2026-04-28, the sizes N = 3 to 7 and the search for good starts from 2026-12-26.

---

## What this document is about

Some starts of a qubit chain (receivers, in the words of EQ-024) never feel how strong its bonds are. A sweep at N=5, with Heisenberg bonds and equal light (the same dephasing rate on every qubit), found four: |+⟩⁵, |0⟩⁵, GHZ and the Dicke state |S_1⟩, one excitation spread evenly over the five qubits. One reason covers all four. Up to a factor and a constant a Heisenberg bond is the exchange of its two qubits, XX + YY + ZZ = 2·SWAP − 1. No exchange changes any of the four states, and equal light keeps it so. The bonds have nothing to do, however strong they are.

With XY-only bonds, XX + YY, that reason is gone, and the four part ways: |+⟩⁵ and |S_1⟩ respond ([channel capacities](#what-j-blind-means-here) 9.42 and 7.70 bits), |0⟩⁵ and GHZ stay blind. These two have a second reason, which needs neither the exchange nor equal light. They are built from |00000⟩ and |11111⟩ alone, every bond multiplies both by the same number, and dephasing adds no third state.

This document sorts the blind starts into three classes by what makes them blind, says where each class ends, and keeps the capacities computed around them. Class 1 lies in Class 2, and Class 2 in Class 3.

What the repo says of GHZ elsewhere, how fast its coherence fades and where its CΨ (purity times coherence) starts, is another matter than its blindness to the bonds; the links are under Class 2.

<!-- STAGE 0 SWEEP RECORD (for us, not for the reader)
The sums of all strings with equal letter counts, which every Heisenberg bond leaves alone: docs/proofs/PROOF_UNIFORM_LAW.md, Lemma A1 (every graph, every strength); experiments/spectral/DEGENERACY_PALINDROME.md, "A lower bound at every k", with its exact gate simulations/spectral/dreal_lower_bound_gate.py (G1); docs/quantum/SPIN_TRANSLATED.md §4; at weight 1 docs/proofs/PROOF_WEIGHT1_DEGENERACY.md and F50, at weight 2 experiments/spectral/WEIGHT2_KERNEL.md. In the typed layer, beside F50 and F168: at weights 2 and N−2 compute/RCPsiSquared.Core/BlockSpectrum/FrozenDivisorClaim.cs and compute/RCPsiSquared.Diagnostics/Foundation/FrozenDivisorWitness.cs, and the uniform law in compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs.
Starts with the same reason: experiments/crossing/OPERATOR_FEEDBACK.md, section 2, for every state that no permutation of the sites changes, on any graph; single ones in hypotheses/THE_OTHER_SIDE.md §22; experiments/mirror/THE_CAT_UNDER_A_TURNED_FIELD.md (F168); experiments/gamma/K_DOSIMETRY.md, experiments/gamma/GAMMA_AS_SIGNAL.md and experiments/hardware/CONCENTRATOR_AB_MECHANISM_TEST.md (|+⟩^N); experiments/crossing/OBSERVER_GRAVITY_BRIDGE.md (two qubits); experiments/mirror/THE_REFLECTION_KEEPS_PAST_AND_FUTURE_APART.md §6; reflections/ON_THE_WAVE_RECOGNIZING_THAT_IT_IS_NOT_ALONE.md, in its record (the cat).
The same reason read on the readout: experiments/verification/THE_TOTAL_SPIN_AS_A_CHECK.md; the string X…X, which a bond of either kind leaves alone at any rates: experiments/gamma/THE_LIGHT_METER_OF_A_RUNNING_CHAIN.md, Law 1.
What commutes with the sum of the bonds and not with each: docs/proofs/PROOF_WEIGHT1_UPPER_BOUND.md; DEGENERACY_PALINDROME, "The uniform chain". A bond with another ZZ strength, and Δ = −1 as the exchange in a turned frame: F50, "Breaks for". The reasons that stood on this page before: docs/CAUGHT_ERRORS.md, 2026-12-26. The older name for a trajectory that H does not move, Hamiltonian-dead or H-dead: F14, docs/PREDICTIONS.md and experiments/crossing/CROSSING_TAXONOMY.md (Bell+), the OpenArcs registry (Bell+), experiments/mirror/LATTICE_OPENING_LAW.md and compute/MirrorWorld/Lattice.cs (the cat).
The two edges that XY-only bonds leave: F4 (P_k), F22 and experiments/spectral/XOR_SPACE.md (X^⊗N·P_k); docs/THE_ONE_SQUARE.md §8, "The two ends as two edges". What a bond does to two letters: §8, "Which steps change the rate". One blind operator for each rate of a block (n, n+1): F74, docs/proofs/PROOF_CHROMATICITY.md. Equal XY bonds with an exchange-symmetric start: F89, the graph's type is felt, the place is not. What one and two qubits can show: F70 and its generalisation to k sites.
Adjacency: of these, F14 and THE_TOTAL_SPIN_AS_A_CHECK cite this page in their text, THE_CAT_UNDER_A_TURNED_FIELD, ON_THE_WAVE_RECOGNIZING_THAT_IT_IS_NOT_ALONE and THE_LIGHT_METER_OF_A_RUNNING_CHAIN in their own records. docs/proofs/PROOF_BLOCK_CPSI_QUARTER.md Theorem 3 has the same reason for the start (|D_n⟩ + |D_{n+1}⟩)/√2, says what XY-only bonds do to it, and links here.
Searched without a hit on the object: fw.Confirmations, docs/EXCLUSIONS.md, docs/SYMMETRY_FAMILY_INVENTORY.md, docs/LITERATURE_REVIEW.md. docs/GLOSSARY.md points here.
-->

## What "J-blind" means here

Pick an initial state ρ_0 and an observable map M (e.g. site-resolved purity, ⟨σ_α^i⟩, or any finite-dim feature vector). Build the Jacobian

    ∂M[ρ(t)] / ∂J_b   at uniform J = J_ref, b = 0, ..., N-2

evaluated over a time grid. If this Jacobian is identically zero at every t, every b, every observable component, the state is J-blind under that observable family. At N=5 the runs of this document read 25 numbers at each of 6 times, 150 in all (`simulations/eq024_j_channel_capacity.py`): the purity of each qubit, CΨ (purity times coherence) of each of the ten pairs, ⟨σ_z⟩ and ⟨σ_x⟩ of each qubit; at another N, the same of every qubit and every pair. The three classes below are blind in the strongest sense: the whole state ρ(t) does not respond, so no M does.

This is a statement about the response, not about the steady state. A J-blind state can decay (its purity drops, its coherences vanish) at rates set by the dephasing; what J-blind means is that those decay rates and trajectories do not depend on J. The same initial state under J = 1 and J = 1 + δJ gives the same observable trajectories to first order in δJ, and for the three classes below exactly.

The morning run computed a channel capacity from the singular values of the Jacobian, with the input power split over the directions in the best way (waterfilling). It is Shannon's capacity of a linear model, the one [F30](../../docs/ANALYTICAL_FORMULAS.md#f30-gamma-as-signal-channel-capacity-tier-2-svd--shannon) takes: changes of 0.02 per bond, and on every number an independent Gaussian noise of 0.01. J-blind states have rank-zero Jacobian, hence channel capacity zero. In the runs |0⟩⁵ and GHZ give zero exactly (no numerical noise), |+⟩⁵ and |S_1⟩ give zero to floating-point precision; there too the true value is identically zero, by the argument of Class 3.

## Class 1: DFS of L_D, with per-bond eigenstate condition

**Definition.** ρ_0 satisfies TWO joint conditions:
(i) L_D[ρ_0] = 0 (ρ_0 is in the decoherence-free subalgebra, DFS).
(ii) Every bond multiplies ρ_0 by one number, h_b ρ_0 = λ_b ρ_0. Here h_b is the bond between the sites b and b+1, XX+YY+ZZ (Heisenberg) or XX+YY (XY-only).

Condition (i) alone is NOT sufficient for J-blindness: the mixture ρ_0 = (|00000⟩⟨00000| + |00110⟩⟨00110|)/2 lies in the DFS, but the bonds lead it out, into coherences that the light fades, and its trajectory depends on J.

**Mechanism.** Under uniform Z-dephasing on all sites, L_D[ρ] = -(γ₀/2) Σ_i [σ_z^i, [σ_z^i, ρ]] (equivalently, L_D[ρ] = γ₀ Σ_i (σ_z^i ρ σ_z^i - ρ)). The DFS kernel is exactly the diagonal-in-Z subspace: ρ_0 with [σ_z^i, ρ_0] = 0 for all i, i.e. ρ_0 in the algebra spanned by {I, σ_z}^⊗N. Given (i), L_D[ρ(t)] = 0 only if ρ(t) stays in the DFS, which is not automatic. Given (ii), [h_b, ρ_0] = 0 at every bond, hence [H, ρ_0] = 0 for any J, and the J-perturbation [δJ_b h_b, ρ_0] is also zero. Hence dρ/dt = 0 at t=0 under any J in a neighborhood, and by iteration ρ(t) = ρ_0 for all t. J-derivative zero exactly.

**N=5 examples.** |0⟩⁵, |1⟩⁵. Both are σ_z eigenstates with all sites aligned, so [σ_z^i, |0⟩⁵⟨0|⁵] = 0 trivially (condition (i)). Both are also eigenstates of every bond (condition (ii)). Hence J-Jacobian zero exactly, for both kinds of bond.

**H-robustness.** Condition (i) is H-independent. Condition (ii) is H-form-dependent: it picks out states that are eigenstates of whichever bond operators the Hamiltonian is built from. On |00⟩ and on |11⟩ the XX and the YY of a bond cancel, so |0⟩⁵ satisfies (ii) for both kinds of bond, with eigenvalue +1 for Heisenberg, from ZZ, and 0 for XY-only. They cancel because they are equally strong: a bond XX + 0.7·YY moves |0⟩⁵, and GHZ with it.

## Class 2: H-degenerate subspace closed under L_D

**Definition.** ρ_0 is an operator on a subspace V of states on which every bond h_b has one single eigenvalue, AND L_D keeps the operators on V among themselves.

**Mechanism.** Then ρ(t) is an operator on V for all t, and [h_b, ρ(t)] = 0 for every bond b. The J-dependent part of L is −i Σ_b J_b [h_b, ·], which acts trivially on the entire orbit, whatever the J_b. Only L_D drives any dynamics; L_D is J-independent; so the J-Jacobian of ρ(t) is zero.

**The closed-under-L_D condition matters.** A state in such a subspace at t=0 can leave it if L_D couples it to outside states. The class condition requires that L_D respects the subspace, which guarantees the orbit stays inside.

**N=5 example: GHZ.** GHZ_5 = (|00000⟩ + |11111⟩) / √2. Both |0⟩⁵ and |1⟩⁵ are H-eigenstates (under both Heisenberg and XY-only) and the only two basis states reachable from them under uniform Z-dephasing: the only off-diagonal coherence in the GHZ density matrix is |0⟩⁵⟨1|⁵ + h.c., which decays at rate 2γN to the diagonal mixture (1/2)(|0⟩⁵⟨0|⁵ + |1⟩⁵⟨1|⁵). The four-dimensional operator block span{|0⟩⁵⟨0|⁵, |1⟩⁵⟨1|⁵, |0⟩⁵⟨1|⁵, |1⟩⁵⟨0|⁵}, induced by the two-dimensional Hilbert subspace V = span{|0⟩⁵, |1⟩⁵}, is closed under L_D, and on V every bond has one eigenvalue, +1 for Heisenberg and 0 for XY-only. J-Jacobian is zero on the entire orbit, including after the coherence has fully decayed. The same holds for every superposition and mixture of |0⟩⁵ and |1⟩⁵, and at any dephasing rates, equal or not.

**Connection to existing repo characterisations of GHZ.** GHZ is documented under several lenses elsewhere in the repo:

- **[XOR space](../spectral/XOR_SPACE.md):** the GHZ off-diagonal operators connect
  supports at Hamming distance N and receive the maximal dissipative charge
  `2Σγ`. Those XOR modes are left and right eigenvectors at once, so GHZ's
  coherence lies 100% in the XOR sector, an invariant share, and decays at
  exactly `2Σγ`.
- **[F60](../../docs/ANALYTICAL_FORMULAS.md#f60-ghz_n-born-below-the-fold-tier-1-geometric-corollary):** CΨ(0) = 1/(2^N - 1) for GHZ_N, below the fold at 1/4 from N = 3 on.
- **[GHZ + W sector mix](../crossing/GHZ_W_SECTOR_MIX.md) (F69):** at N=3, sector-mixing GHZ with W lifts pair-CΨ above 1/4 via an irreducible sextic optimum.
- **[Main README](../../README.md) Section 6 Rule 1:** use W, not GHZ, for coherence that has to outlast independent local dephasing.

These descriptions address distinct quantities. The charge `2Σγ` ([F22](../../docs/ANALYTICAL_FORMULAS.md#f22-ghz-maximum-disagreement-support-tier-2-verified-n2-5))
says how fast the GHZ coherence fades; the Class 2 reading
concerns the response of the stated trajectory to bond-J perturbations. A blind
start can fade fast or slowly.

**Nothing else is in Class 2,** on a chain with light on every qubit. Take a state |v⟩ of V. L_D turns |v⟩⟨v| into the sum of the terms γ_i σ_z^i|v⟩⟨v|σ_z^i, minus a multiple of |v⟩⟨v|. Each term is a positive operator, so if their sum is an operator on V, each of them is, and every σ_z^i carries V into itself. Then V is spanned by computational basis states, and a basis state with two unequal neighbours is moved by the bond between them. Only |0…0⟩ and |1…1⟩ remain. The Dicke states show the light leading out: under Heisenberg bonds each of them has the eigenvalue +1 at every bond, but σ_z^i|S_1⟩ = |S_1⟩ − (2/√N)|1_i⟩, where |1_i⟩ has its one excitation on site i, is no longer a combination of Dicke states. They are blind all the same, by Class 3.

## Class 3: starts that no exchange of two qubits changes

**Definition.** Exchanging any two qubits leaves ρ_0 as it is. Such a start is blind when every bond is a Heisenberg bond XX+YY+ZZ, of whatever strength, and the dephasing rate is the same on every qubit.

**Mechanism.** A bond 2·SWAP − 1 commutes with every operator that the exchange of its two qubits leaves as it is. Equal light treats all qubits alike, so it keeps ρ(t) unchanged by every exchange. Hence [h_b, ρ(t)] = 0 at every bond and every time, and ρ(t) = exp(L_D t) ρ_0 whatever the couplings are: any size, either sign, on any graph. J-Jacobian zero exactly. Any other noise that is the same on every qubit, loss for example, would do in place of the light, and a field that is the same on every qubit changes nothing of this. [The total spin as a check](../verification/THE_TOTAL_SPIN_AS_A_CHECK.md) reads the same reason on the readout instead of the start.

**In letters.** On its two sites a Heisenberg bond does this to a pair of Pauli letters: [h_b, a⊗b] = 2·SWAP·(a⊗b − b⊗a), so a⊗b + b⊗a rests. The sum of all strings with the same numbers of I, X, Y and Z therefore rests at every bond. The light charges every letter X or Y the same, and all strings of such a sum have equally many of these, so the sum fades at one rate. There is one sum for each point of the [letter cube](../../docs/THE_ONE_SQUARE.md#7-the-cube-three-squares-at-once) that a string reaches, C(N+3, 3) of them, 56 at N=5, and their combinations are everything that no exchange changes ([the same sums as modes of the chain](../spectral/DEGENERACY_PALINDROME.md#a-lower-bound-at-every-k-and-the-chains-commutant-counts)).

**N=5 examples.** The four blind starts of the sweep, and every superposition and mixture of the Dicke states |S_0⟩, ..., |S_N⟩, where |S_k⟩ is the equal sum of all basis states with k ones. As a density matrix |+⟩⁵ is 2⁻⁵(I + σ_x)^⊗5, whose strings hold only the letter X beside I; those of |0⟩⁵ hold only Z. The starts of Class 3 with one letter beside I, along any axis α, are the polynomials in one component M_α = Σ_i σ_α^i of the total spin. GHZ and |S_1⟩ are not of this kind for any axis α: their shortest strings beside the identity (ZZ on each pair, and Z on each site) hold only Z, which leaves only the axis z, and both also hold strings with X and Y.

**Nothing else is blind, if the whole state is read at every time.** Right after the start the response to bond b is −i t [h_b, ρ_0], to first order in t. If it is zero at every bond, no exchange of two neighbours changes ρ_0, and on a chain, as on any connected graph, these make up every exchange. For pure starts with N ≥ 3 this leaves exactly the superpositions of the N+1 Dicke states: an exchange can at most turn the sign of |ψ⟩; either all of them turn it or none does, since exchanging qubits makes any one exchange out of any other; and three or more qubits have no state whose sign every exchange turns. All this asks that the start stay blind to every bond by itself. If only the common strength of all bonds is turned, four more operators of the uniform chain stay blind at N=5, 60 instead of 56 ([The uniform chain](../spectral/DEGENERACY_PALINDROME.md#a-lower-bound-at-every-k-and-the-chains-commutant-counts)). A trajectory that the Hamiltonian as a whole does not move has an older name here, Hamiltonian-dead ([F14](../../docs/ANALYTICAL_FORMULAS.md#f14-k-invariance-tier-2-fixed-book-scaling)).

**What the readings can miss.** The start (1/32)(1 + |11100⟩⟨00000| + |00000⟩⟨11100|) responds to every bond, and none of the 25 numbers ever shows it. Its coherence has three excitations more on one side than on the other, bonds and light keep that difference, and two qubits show a difference of two at most ([F70](../../docs/proofs/PROOF_DELTA_N_SELECTION_RULE.md)). Read at the six times of the runs, with their light, the states of single qubits and of pairs answer to no bond exactly when the start is a combination of such coherences, three or more excitations apart, and of the sums above (a rank, computed at N = 3, 4, 5; [run](../../simulations/results/eq024_capacity_by_size.txt)). A pure start outside Class 3 is no such combination: it contains |ψ_p⟩⟨ψ_p| for its part ψ_p with p excitations, where the difference is zero, and if no exchange changes any of these, every ψ_p is a multiple of a Dicke state. The 25 numbers are less than these states, and whether a pure start can hide from them is open.

**Without the exchange, or without equal light.** XX + YY = 2·SWAP − 1 − ZZ is no exchange. What commutes with it commutes with its square, 2 − 2ZZ, hence with ZZ and with the exchange itself, so with XY-only bonds no new start becomes blind to every bond. Of the sums only those stay that are made of I and Z alone (the polynomials in M_z) or of X and Y alone (σ_x^⊗N times these), because a⊗b + b⊗a rests at such a bond only if both letters are from {I, Z} or both from {X, Y}. These are 2(N+1) of the sums, 12 of the 56 at N=5, on [two opposite edges of the tetrahedron](../../docs/THE_ONE_SQUARE.md#the-two-ends-as-two-edges) that the strings fill in the letter cube, and they stay blind at any dephasing rates: the light does not touch the sums of I and Z, and it fades those of X and Y all at the one rate 2Σγ. One of these, X…X, is the string that [the light meter of a running chain](../gamma/THE_LIGHT_METER_OF_A_RUNNING_CHAIN.md) reads. Under Heisenberg bonds the same 12 are left as soon as two dephasing rates differ, because the strings of every other sum then fade at different rates. For N ≥ 3 the pure starts among their combinations are the superpositions of |0…0⟩ and |1…1⟩, Class 2. This is what the sweep saw: |0⟩⁵ and GHZ lie on these two edges, |+⟩⁵ and |S_1⟩ do not. A bond XX + YY + Δ·ZZ leaves the same 2(N+1) sums at every Δ but 1 and −1, by the same argument with its square, 2 + Δ² − 2Δh_b − 2(1 − Δ²)ZZ. At Δ = −1 it is an exchange again, up to a factor and a constant, once every second qubit of the chain is turned half round about z, and with equal light all C(N+3, 3) sums stay, turned in the same way.

## Overlap structure of the three classes

A start of Class 1 is a mixture of basis states that every bond only multiplies, so it is in Class 2. Class 2 is built on |0…0⟩ and |1…1⟩, which an exchange leaves as they are, so it lies in Class 3. Class 1 ⊂ Class 2 ⊂ Class 3. At N=5: |0⟩⁵ and |1⟩⁵ are in all three; GHZ is in Classes 2 and 3, and not in Class 1, because the light fades its coherence; |+⟩⁵ and the |S_k⟩ with 0 < k < N are in Class 3 only.

## H-robustness table

| Class (equal light on every qubit) | Heisenberg (SU(2)) | XY-only (U(1)) | Mechanism survives H change? |
|-------|--------------------|----------------|------------------------------|
| Class 1 (DFS + per-bond eigen) | blind | blind | yes: \|0…0⟩ and \|1…1⟩ are eigenstates of both kinds of bond, and the DFS part (i) is H-independent |
| Class 2 (one eigenvalue per bond, L_D-closed) | blind | blind | yes: the block is the same for both kinds of bond, only its eigenvalue differs |
| Class 3 (no exchange changes the start) | blind | **sensitive**, except on the two edges | no: XX+YY is no exchange |

**Direction 1 verification at N=5.**

| State | Class | Heisenberg J-cap | XY-only J-cap |
|-------|-------|------------------|----------------|
| \|0⟩⁵ | 1, 2, 3 | 0 | 0 |
| GHZ | 2, 3 | 0 | 0 |
| \|+⟩⁵ | 3 | 0 | 9.42 bits |
| Dicke \|S_1⟩ | 3 | 0 | 7.70 bits |

All four match the robustness table above: the two starts that are in Class 3 alone lose their blindness under XY, the two in Class 2 keep it.

## Operational consequence: J-modulation channel capacity

EQ-024 asked for the channel capacity of Alice modulating J at fixed γ₀, comparable to F30's 15.45 bits at N=5 for γ-modulation, from the start |+⟩⁵. Under γ₀ = const, read as the same rate on every site, γ cannot be modulated; F30's number survives only as a linear-response magnitude, not a competing channel capacity. The operational answer for J-modulation comes from receiver optimization over receivers that are NOT J-blind: with Heisenberg bonds, as in the runs below, a start in any of the three classes closes the channel.

The afternoon run swept 39 F71-symmetric receivers (the same read from either end of the chain; mostly outside the three classes) plus 4 Nelder-Mead local runs and found at most 12.07 bits; a search from many more starts reaches 13.70 (sub-question 2 below). Best receiver of the sweep: random-phase F71-symmetric product state with θ ≈ (3.02, 1.14, 3.26), φ ≈ (5.30, 0.62, 1.72) on the first three qubits, mirrored on the other two (reduced mod 2π; raw optimizer output φ_c = 8.01). The four local runs, stopped after 40 steps each, ended between 11.56 and 12.07 bits.

Against F30's 15.45 bits two things differ, for changes of the same size, 0.02 per bond or per rate. (The same size is not the same share: it is 2 % of a bond and 40 % of a rate. For changes of 2 % the light would carry 2.3 bits, [run](../../simulations/results/eq024_capacity_by_size.txt).)

- **One direction fewer.** Bond input is 4-dim (N-1 bonds at N=5); γ-input is 5-dim (N sites). This makes most of the difference to the best start found, 13.70 bits: the four strongest γ-directions alone would carry 13.8.
- **Another spread of the gains.** The singular values of the J-Jacobian at that start are 9.52, 6.80, 5.27 and 2.35, those of the γ-Jacobian at |+⟩⁵ are 21.39, 4.53, 3.22, 2.83 and 1.44, the first of them for all rates turned together ([Gamma as Signal](../gamma/GAMMA_AS_SIGNAL.md#5-independent-spatial-channels)).

The receiver-pairing duality from the morning run ("γ-optimal receiver |+⟩⁵ is J-pessimal") is reinterpreted under the three-class structure: |+⟩⁵ is in Class 3, hence J-blind under Heisenberg, while it is the best γ-receiver of the three starts compared at t = 2 in [Gamma as Signal](../gamma/GAMMA_AS_SIGNAL.md). The duality is not a two-channel statement (only J is operational under γ₀ = const); it is a Jacobian-asymmetry statement about how this receiver couples to the two different perturbation directions.

## Connection to ORTHOGONALITY_SELECTION_FAMILY

The Meta-Theorem in [`ORTHOGONALITY_SELECTION_FAMILY`](../mirror/ORTHOGONALITY_SELECTION_FAMILY.md) gives the template "conservation + measurement → blind subspace", and Class 3 is its Instance 6. What is kept is a symmetry of the start, that no exchange of two qubits changes it; Heisenberg bonds and equal light both keep it; the measurement is the response to a bond; the blind subspace is spanned by the 56 sums. Classes 1 and 2 lie inside it.

## Connection to chromaticity

EQ-024 sub-question (c) asked whether the J-modulation channel structure decomposes along chromaticity c(n, N) = min(n, N-1-n) + 1 the way Q_peak(c) does in [`Q_SCALE_THREE_BANDS`](../gamma/Q_SCALE_THREE_BANDS.md). Chromaticity counts the dephasing rates of a block (n, n+1), the coherences between n and n+1 excitations, which are 2γ₀·{1, 3, ..., 2c−1} ([F74](../../docs/ANALYTICAL_FORMULAS.md#f74)).

- What no exchange changes does decompose this way. The block (n, n+1) holds one such operator for each of its c rates: for the rate 2γ₀·k the sum of all |x⟩⟨y| with n and n+1 excitations that differ on k sites, since exchanges carry any such pair x, y into any other.
- A start that does respond does so in the blocks it occupies, because bonds and light keep the number of excitations on the ket side and on the bra side. Of the readings ⟨σ_x⟩ sees the blocks (n, n+1), which chromaticity numbers, and ⟨σ_z⟩ the blocks (n, n), which it does not ([F72](../../docs/ANALYTICAL_FORMULAS.md#f72-block-diagonal-ddcc-structure-of-site-local-purity-tier-1-corollary-of-f70)). Bond-input space at N=5 is 4-dim whatever the chromaticity.

Sub-question (c) is deferred in EQ-024.

## What is open

Five sub-questions, lifted to EQ-024 in `review/EMERGING_QUESTIONS.md`, with what is known by now (EQ-024 itself keeps its text of April 2026):

1. **Three-class completeness.** Decided for the whole state under Heisenberg bonds with equal light: Class 3 holds every blind start (above). The states of all pairs of qubits hide no pure start outside it either (above, computed at N = 3, 4, 5). Open for the 25 numbers of the runs: whether a pure start outside Class 3 can hide from them. None of the 400 random pure starts below does; the smallest of their capacities is 5.74 bits. That is no floor: near a blind start the capacity is as small as one likes, and a start can be quiet without being near one. At N=4, (|+−−+⟩ − |−++−⟩)/√2 is orthogonal to every Dicke state and carries 0.04 bits; without light it would carry none.
2. **F71-breaking receiver capacity.** The afternoon sweep was F71-symmetric only. F71-breaking receivers do not unlock additional rank (max rank for bond inputs at N=5 is 4 regardless of receiver), but on average they answer more evenly ([below](#what-the-mirror-does-to-the-response-at-n5)). Among product starts the best one found breaks the mirror, 12.65 bits against 12.48; among all pure starts the best one found is F71-symmetric, 13.70 bits (sub-question 2 below). That one of them is the maximum is not shown. Why two equal qubits that are no neighbours raise the total response is open too (end of sub-question 3 below).
3. **N-scaling of the 12-bit ceiling.** At N=5 already there is no ceiling at 12 bits (item 2). Random product starts, every qubit drawn on its own, carry on average 5.9 bits at N=3, with two bonds to set, and 13.9 at N=7, with six (sub-question 3 below). Good starts were searched for at N=5 only.
4. **Chromaticity of a good receiver.** Direction 3's best start (above) has the qubits 0, 2 and 4 almost at |1⟩, so 99 % of it holds three excitations or more. What ⟨σ_z⟩ sees of its response (49 % of the square) comes almost only from the blocks (3, 3) and (4, 4), and what ⟨σ_x⟩ sees (40 %) from (3, 4) and (4, 5), of chromaticity 2 and 1. X on every qubit carries a start from one end to the other, the block (p, q) to (5−p, 5−q), and changes neither the capacity nor the chromaticity. The best F71-symmetric product start found also lies near one end, nearly nine tenths of it with two excitations or fewer, but answers mostly in ⟨σ_x⟩ (75 %, against 11 % in ⟨σ_z⟩; [run](../../simulations/results/eq024_capacity_by_size.txt)). Whether a rule says which blocks a good start should occupy is open.
5. **The J-vs-γ gain gap.** At N=5 the strongest direction gains 9.5 for J at the best start found and 21.4 for γ at |+⟩⁵, for changes of the same size; for changes of the same share it is 9.5 against 1.07. Fixed ratio across N, or N-dependent? For γ the square of this gain, all rates turned together at |+⟩^N, grows linearly with N, because every qubit sits in N−1 of the pairs read. How it goes for J is open.

## Sub-question 1: random F71-symmetric product starts

Empirical test of three-class completeness within F71-symmetric product states at N=5 (Heisenberg, γ₀=0.05, J=1.0). Script: [eq024_three_class_completeness.py](../../simulations/eq024_three_class_completeness.py). Results: [eq024_three_class_completeness.json](../../simulations/results/eq024_three_class_completeness.json), [eq024_three_class_completeness.txt](../../simulations/results/eq024_three_class_completeness.txt) (run log).

**Method.** Random sample F71-symmetric product states ψ = |a⟩|b⟩|c⟩|b⟩|a⟩ via 6 random Bloch angles (θ ∈ [0, π], φ ∈ [0, 2π)). Run output: [eq024_three_class_completeness.txt](../../simulations/results/eq024_three_class_completeness.txt). For each sample, classify in/out of Classes 1-3:

- Class 1 or 2 test: ‖ψ‖² on span{|0⟩⁵, |1⟩⁵} > 1 − 10⁻⁶. Among product states this leaves |0⟩⁵ and |1⟩⁵, the only ones in that span.
- Class 3 test: rotate ψ to z-basis via U_α^† (single-qubit rotation taking α-basis eigenstates to z-basis) for α ∈ {x, y, z}, project onto Dicke-state subspace, check norm preserved within 10⁻⁶. The three rotations leave that subspace as it is, so this is one test, of the symmetry under every exchange.

For samples outside all three classes, compute the full J-Jacobian and Shannon channel capacity via waterfilling (same setup as Direction 3: 25 features × 6 time points = 150-dim observable, dJ = 10⁻⁴, spread = 0.02, σ = 0.01, P_total = 4·spread²).

**Result.** 100 random samples, seed 0, total runtime 39 minutes:

| metric | value |
|---|---|
| in-class samples | 0 |
| outside-class samples | 100 |
| capacity range (bits) | 7.54 – 12.41 |
| capacity mean | 10.48 |
| capacity median | 10.50 |
| std | 0.99 |
| samples with C < 0.05 bits (J-blind candidates) | **0** |

The minimum capacity 7.54 bits is well above the 0.05 bits below which the program lists a start as a candidate for a blind one. Direction 3's search found at most 12.07 bits over 39+4 F71-symmetric receivers; the random sweep here reaches 12.41 bits.

**Verdict.** None of the 100 F71-symmetric **product** starts is J-blind at N=5 Heisenberg. A random draw misses the blind starts whether or not there are more of them than Class 3 holds, since they have measure zero among all starts, so the sample shows typical capacities and does not decide completeness, whatever the last lines of the run logs say.

**Open generalisation.** Non-product F71-symmetric pure states live in a 20-dim Hilbert subspace (38 real parameters modulo norm and phase). They are sampled as a separate sub-question (1b below).

### Sub-question 1b: random F71-symmetric starts that are no products

The product starts above cover the 6-parameter Bloch family. The full F71-symmetric Hilbert subspace at N=5 is the +1 eigenspace of the chain-mirror operator R (|a₀a₁a₂a₃a₄⟩ → |a₄a₃a₂a₁a₀⟩), dimension 20 (8 self-mirror computational-basis states + 12 mirror-pair symmetric combinations). Non-product F71-symmetric pure states span this 20-dim subspace, 38 real parameters modulo norm and phase. (The 12-dimensional −1 eigenspace gives mirror-symmetric states ρ as well; it was not sampled.)

**Empirical test.** Same pipeline as the product version but with Haar-uniform sampling on the 20-dim symmetric subspace: draw a random Gaussian vector in C^32, project via P_sym = (I + R)/2, normalise. Script: [eq024_three_class_completeness_nonproduct.py](../../simulations/eq024_three_class_completeness_nonproduct.py). Results: [eq024_three_class_completeness_nonproduct.json](../../simulations/results/eq024_three_class_completeness_nonproduct.json), [eq024_three_class_completeness_nonproduct.txt](../../simulations/results/eq024_three_class_completeness_nonproduct.txt).

**Result.** 100 Haar-random samples, seed 1, total runtime 38 minutes:

| metric | non-product (sub-q 1b) | product (sub-q 1) |
|---|---|---|
| sample-space real dim | 38 | 6 |
| in-class samples | 0 | 0 |
| outside-class samples | 100 | 100 |
| capacity range (bits) | 5.74 – 10.26 | 7.54 – 12.41 |
| capacity mean | 7.46 | 10.48 |
| capacity median | 7.40 | 10.50 |
| std | 0.87 | 0.99 |
| samples with C < 0.05 bits | **0** | **0** |

The non-product distribution is tighter and lower than the product-slice distribution. Haar-uniform superpositions tend to be J-sensitive at a typical level around 7.5 bits, with min 5.74 bits, well above those 0.05. In these draws the product starts reach higher and spread wider.

**Verdict.** None of the 200 starts drawn from the F71-symmetric pure-state subspace at N=5, 100 from the 6-dim product slice and 100 from the full 20-dim space, is J-blind (the smallest capacity is 5.74 bits). F71-breaking is the natural next question (sub-question 2).

## Sub-question 2: starts that break the mirror (F71-breaking)

**Question.** Direction 3 swept only F71-symmetric receivers and found max capacity 12.07 bits. Do F71-breaking receivers unlock additional gain spectrum (different singular-value distribution, possibly higher max), or is F71-symmetry capacity-irrelevant?

**Method.** Same N=5 Heisenberg setup, two F71-breaking sample modes:
- **Product (10 indep Bloch angles):** 5 sites × 2 angles, no chain-mirror constraint. Generically F71-breaking.
- **Non-product (Haar on C^32, 62 real params):** Haar-uniform pure state in the full Hilbert space. Generically F71-breaking by measure.

For each sample, classify (Classes 1-3 are all F71-symmetric, so F71-breaking samples are automatically outside) and compute J-Jacobian + Shannon capacity.

Script: [eq024_f71_breaking_capacity.py](../../simulations/eq024_f71_breaking_capacity.py). Results: [eq024_f71_breaking_product.json](../../simulations/results/eq024_f71_breaking_product.json) + [eq024_f71_breaking_product.txt](../../simulations/results/eq024_f71_breaking_product.txt), [eq024_f71_breaking_nonproduct.json](../../simulations/results/eq024_f71_breaking_nonproduct.json) + [eq024_f71_breaking_nonproduct.txt](../../simulations/results/eq024_f71_breaking_nonproduct.txt).

**Result.** 100 samples per mode, summary across all four sub-q-1+2 sweeps:

| receiver class | C range (bits) | mean | median | std | sample-space dim (real) |
|---|---|---|---|---|---|
| F71-sym product (sub-q 1) | 7.54 – 12.41 | 10.48 | 10.50 | 0.99 | 6 |
| F71-sym non-product (sub-q 1b) | 5.74 – 10.26 | 7.46 | 7.40 | 0.87 | 38 |
| F71-breaking product (sub-q 2) | 8.43 – 11.99 | 10.19 | 10.18 | 0.74 | 10 |
| F71-breaking non-product (sub-q 2) | 6.35 – 8.80 | 7.78 | 7.80 | 0.56 | 62 |

F71-asymmetry ‖ψ − Rψ‖ of the F71-breaking samples: mean about 1.2 in both modes, where 0 is symmetric and √2 orthogonal to its own mirror image.

**Three observations:**

1. **The largest capacities drawn are F71-symmetric ones.** Product: 12.41 against 11.99 bits. Non-product: 10.26 against 8.80.
2. **F71-breaking distributions are tighter** (lower std). F71-symmetric receivers have more spread in their capacity distribution, with both higher maxima and lower minima. F71-breaking concentrates around the typical mean.
3. **Means are comparable.** 10.48 (sym) vs 10.19 (breaking) for product, 7.46 vs 7.78 for non-product: 0.3 bits apart, in opposite directions.

**Verdict.** The draws do not find the best starts. A search that climbs from random starts ends at 12.65 bits among all product starts, with a start that breaks the mirror, and at 12.48 among the F71-symmetric ones. Among pure starts of any kind it ends at 13.70 bits, with a start that is F71-symmetric. None of these is shown to be the maximum. Program: [eq024_capacity_by_size.py](../../simulations/eq024_capacity_by_size.py); the starts: [eq024_capacity_by_size.json](../../simulations/results/eq024_capacity_by_size.json); its run, which evaluates them: [eq024_capacity_by_size.txt](../../simulations/results/eq024_capacity_by_size.txt).

Combined sub-q 1 + 2 result: **400 random samples across F71-symmetric (product + non-product) and F71-breaking (product + non-product), smallest capacity 5.74 bits, none of them J-blind**.

## What the mirror does to the response at N=5

On average the F71-symmetric product starts above carry 0.3 bits more than the F71-breaking ones, although the symmetry is a constraint and not a freedom. What does it do to the response?

**Structure.** F71-symmetry splits the J-Jacobian into 2+2 blocks. The 4-dim bond-input space (J_0, J_1, J_2, J_3) splits under the chain-mirror permutation R̄ : J_b → J_{N-2-b} into:

- 2-dim R̄-symmetric subspace: J_0 + J_3, J_1 + J_2
- 2-dim R̄-antisymmetric subspace: J_0 − J_3, J_1 − J_2

For F71-symmetric ψ, the Jacobian respects this block structure: rows split into R-symmetric features (with P_i the purity of site i, e.g., P_2 alone, P_0 + P_4) and R-antisymmetric features (e.g., P_0 − P_4), and only the matching column-block contributes. The two 2-dim blocks are independent. SVD then sees two independent sub-spectra rather than a unified 4-dim spectrum.

For F71-breaking ψ as drawn here, no block structure; all 4 singular values are generic and tend to a flatter distribution.

**Empirical test** ([eq024_f71_optimality_svd.py](../../simulations/eq024_f71_optimality_svd.py)). 30 random F71-symmetric product samples + 30 random F71-breaking product samples; for each, the full SV vector of the J-Jacobian is recorded. Run output [eq024_f71_optimality_svd.txt](../../simulations/results/eq024_f71_optimality_svd.txt), data [eq024_f71_optimality_svd.json](../../simulations/results/eq024_f71_optimality_svd.json).

**Result.**

| | sv₁ mean | sv₂ mean | sv₃ mean | sv₄ mean | sv₁/sv₄ mean | sv₁²/Σsv² mean |
|---|---|---|---|---|---|---|
| F71-symmetric | 6.25 | 3.80 | 2.76 | 1.66 | 4.06 | 0.593 |
| F71-breaking | 4.27 | 3.19 | 2.46 | 1.74 | 2.50 | 0.478 |

Four observations:

1. **F71-sym sv₁ is 46% larger** (6.25 vs 4.27); sv₄ is similar (1.66 vs 1.74). The leading singular value differs most.
2. **F71-sym SV spectrum is 62% more peaked** (sv₁/sv₄ ratio 4.06 vs 2.50). Pairwise comparison: F71-sym ratio exceeds F71-breaking ratio in **80.6%** of (sym, breaking) sample pairs.
3. **F71-sym leading SV holds a larger share of the total response** (sv₁²/Σsv² = 0.59 vs 0.48). Pairwise wins for F71-sym: 79.6%.
4. **F71-sym total response is larger**: Σsv² = 67.7 against 38.7 on average, from the stored singular values.

The mean capacities are 10.73 bits (F71-symmetric) and 9.91 (F71-breaking). Thirty draws of each kind show the signs and not yet the sizes: over 4000 of each (next section) the difference is 0.31 bits and not 0.8, and the total responses are 66.9 and 44.3.

**Reading.** The larger total carries the capacity, not the concentration. In each of the 60 samples the same total, spread evenly over the four directions, would give more bits, so its uneven spectrum costs an F71-symmetric start something. The next section weighs the two against each other, size by size.

## Sub-question 3, N-scaling: from N=3 to N=7

The same two kinds of random product starts were drawn at N=6 Heisenberg, where the bond-input dim is 5 and the mirror permutation R̄: J_b → J_{N-2-b} has bond 2 as a self-mirror fixed point. Block decomposition becomes 3+2 (R̄-symmetric: J_0+J_4, J_1+J_3, J_2 self; R̄-antisymmetric: J_0−J_4, J_1−J_3) instead of N=5's balanced 2+2.

Script: [eq024_f71_optimality_n6.py](../../simulations/eq024_f71_optimality_n6.py). Results: [eq024_f71_optimality_n6.json](../../simulations/results/eq024_f71_optimality_n6.json), [eq024_f71_optimality_n6.txt](../../simulations/results/eq024_f71_optimality_n6.txt). 10 samples per mode (smaller than N=5's 30 due to ~12 min per sample at d² = 4096); spectral propagation via eig(L) replaces direct expm.

**Result.** The spectra of the F71-symmetric starts are again the more peaked ones (sv₁/sv_min 3.55 against 2.11 on average), and here the F71-breaking starts carry more, 12.55 against 11.91 bits. Ten draws of each kind do not settle such a difference. 4000 of each kind do, at five sizes, with J, γ₀, times, spread and noise as at N=5 (program and run linked under sub-question 2):

| N | F71-symmetric (bits) | F71-breaking (bits) | difference | from the total response | from its unevenness |
|---|---|---|---|---|---|
| 3 | 5.73 | 5.94 | −0.21 ± 0.02 | +0.30 | −0.51 |
| 4 | 7.51 | 9.02 | −1.52 ± 0.03 | −0.86 | −0.65 |
| 5 | 10.48 | 10.17 | +0.31 ± 0.02 | +1.00 | −0.69 |
| 6 | 11.71 | 12.35 | −0.63 ± 0.03 | −0.16 | −0.47 |
| 7 | 14.20 | 13.88 | +0.32 ± 0.02 | +0.58 | −0.26 |

Up to rounding, the last two columns add up to the difference. "From the total response" is what the two kinds would differ by if every start spread its Σsv² evenly over the N − 1 directions; "from its unevenness" is the rest.

**Reading.** At every size an F71-symmetric product start answers less evenly, on average, than an F71-breaking one, and that costs bits. At N=3, 5 and 7 its total response is larger, and that gains some. At N=5 and 7 the gain is the larger of the two, at N=3 the cost is. So blocks of equal size, which every odd N has, do not by themselves let the F71-symmetric starts carry more.

**What even N adds.** There the mirror makes two neighbours equal, the two middle qubits, and under equal bonds and equal light it keeps them so: an exchange of the two never changes their common state. The bond between them therefore never acts on that state, for the reason that keeps |+⟩⁵ blind, but only through what the two share with the others. At N=6 its squared response is 4.4 on average, against 9.9 in the F71-breaking starts. This pair makes the whole loss. If only these two qubits are drawn apart and everything else stays mirrored, the starts carry more than the F71-breaking ones, by 0.46 bits at N=4 and by 0.35 at N=6, and their total response is the larger one, as at odd N. Why equal qubits that are no neighbours raise the total is open.

---

## Numerical verification anchor

The capacities up to "What is open" trace to two CC sessions on 2026-04-23 where no other run is named, those after it to the outputs linked there. The two sessions:

- **Morning (commit `cfa1bbc`).** Heisenberg baseline, four states (|+⟩⁵, |0⟩⁵, GHZ, Dicke |S_1⟩) all J-blind to floating-point precision. Three receivers that some exchange changes (|01010⟩, |+0+0+⟩, |+−+−+⟩) gave non-trivial Jacobians with capacities 11.53, 10.95, 11.92 bits. Committed numerics in `simulations/results/eq024_j_channel_capacity/`.
- **Afternoon (commits `c0919eb`, `6aae630`).** Direction 1 H-scope: under XY-only, |+⟩⁵ → C = 9.42 bits, |S_1⟩ → C = 7.70 bits, |0⟩⁵ and GHZ stay J-blind. Direction 3 receiver optimization: 39 F71-symmetric points + 4 Nelder-Mead runs, at most 12.07 bits. Committed numerics in `simulations/results/eq024_refinement/`.

Standard parameters across both sessions: N = 5, γ_0 = 0.05 per site, J = 1.0 per bond uniform, spread = 0.02, σ_noise = 0.01, t_points = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0], 25 features per time × 6 = 150-dim observable vector.

---

*Under Heisenberg bonds and equal light one reason covers all four. Take the ZZ out of the bonds, and two of them turn out to have a second one.*
