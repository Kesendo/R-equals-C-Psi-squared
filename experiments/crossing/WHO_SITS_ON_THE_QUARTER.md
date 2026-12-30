# Who Sits on the Quarter

**Status:** the statements about the ceiling are derived below, and the script checks them, except two that rest on the text alone: that the curve forces the ceiling, and that no state arrives; the Kingston numbers are a new reading of a stored run, no new run
**Date:** 2026-12-30
**Authors:** Thomas Wicht, Claude
**Script:** [`who_sits_on_the_quarter.py`](../../simulations/who_sits_on_the_quarter.py)

---

<!-- STAGE 0 SWEEP RECORD (for us, not for the reader)
Hits on the ceiling:
docs/proofs/PROOF_BLOCK_CPSI_QUARTER.md, Theorem 2 (the bound and who reaches it), Theorem 3 (the fading of the Dicke start, at most ¼·e^(−4γt)), "What this adds to the Roadmap" (one parabola, two meanings)
compute/RCPsiSquared.Core/Symmetry/DickeSuperpositionQuarterPi2Inheritance.cs, compute/RCPsiSquared.Core/F86/BlockCoherenceContent.cs and QuarterAsBilinearMaxvalClaim and ArgmaxMaxvalPairClaim in compute/RCPsiSquared.Core/Symmetry/Pi2KnowledgeBaseClaims.cs, the typed homes; compute/RCPsiSquared.Diagnostics/Foundation/PostEpFlowField.cs, the ceiling live
docs/ANALYTICAL_FORMULAS.md F73, exact fading of the same kind from n = 0
hypotheses/UNIVERSAL_PALINDROME_CONDITION.md, a single |ρ_ab|² at most ¼ at every dimension
reflections/THE_VIEW_ONTO_THE_MEMORY.md, the bilinear p(1 − p) as sector weight
docs/ANALYTICAL_FORMULAS.md F98, another ¼, a late share of half-filled states of this family in the limit of many qubits
docs/CAUGHT_ERRORS.md, two entries on the equality case of Theorem 2
Hits on the hardware:
experiments/hardware/IBM_BLOCK_CPSI_SATURATION.md, F112_HARDWARE_LENS_KINGSTON.md and `block_cpsi_saturation_kingston_may2026` in both Confirmations registries, the run read here
experiments/hardware/FOLD_SHADOW_IN_EXISTING_HARDWARE.md and compute/RCPsiSquared.Core/F86/IbmBlockCpsiHardwareTable.cs, C_block of other runs, the first resolved by height
experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md, a purity that falls and climbs again by relaxation
Hits on the turn by Z^N and the parity of the height:
compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs, one_diagonal_mirror_group, the light parity as the character of the turn
docs/THE_ONE_SQUARE.md §7 to §9, the height as a sign, the budget, the turn as a move; docs/GLOSSARY.md, letter cube and polarity cube
docs/ANALYTICAL_FORMULAS.md F61 (corollary on Z^N) and F63 (the three turns)
Hits on the turns about Z by any angle: docs/THE_ONE_SQUARE.md §10 (the rotations about Z, their charge d on the cells, Z^N as d mod 2); d as the coherence order in docs/ANALYTICAL_FORMULAS.md F137 and in experiments/nmr/; experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md, two scans that differ by a turn about z; nearest by the question, reflections/ON_THE_WAVE_RECOGNIZING_THAT_IT_IS_NOT_ALONE.md and experiments/mirror/THE_CAT_UNDER_A_TURNED_FIELD.md, the overlap of a state with its own past, asked there whether it reads the same backwards. Without a hit: that overlap over all angles as the mark of the ceiling
compute/MirrorWorld/MirrorGroup.cs (AdZ), LetterCube.cs (the turn by Z^N) and Block.cs (the parity of the disagreement in a block)
compute/RCPsiSquared.Core/SymmetryFamily/ZGlobalMirrorRefinement.cs; docs/proofs/DIRECT_SUM_DECOMPOSITION.md with compute/RCPsiSquared.Diagnostics/Foundation/DirectSumDecompositionWitness.cs
compute/RCPsiSquared.Core/Symmetry/ZGlobalEigenstateMirrorBitAInheritance.cs and docs/proofs/PROOF_F86B_UNIVERSAL_SHAPE.md, the share (1 − γ²)/2 of a pure state under the turn by Z^N and by X^N
experiments/mirror/Z_N_PARTNERSHIP.md, states and their Z^N-turned partners, flown on Marrakesh; experiments/verification/THE_TOTAL_SPIN_AS_A_CHECK.md, a start and its turned image run as a pair, which leaves the odd part
Hits on the level:
docs/THE_DOUBLE_ROOT.md; docs/LITERATURE_REVIEW.md Direction 3, which asks what yes/no process the fixed point stands for; experiments/crossing/DYNAMIC_FIXED_POINTS.md, "Why ¼ specifically?"
experiments/crossing/COHERENCE_DENSITY.md and docs/proofs/PROOF_SUBSYSTEM_CROSSING.md, CΨ against entanglement, and there Case C, a state at rest above ¼; compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs, the arc subsystem_crossing_separable_fixed_point_characterization, separable states above ¼; experiments/crossing/UNIVERSAL_QUANTUM_LIFETIME.md, the cubic x³ + x = ½ as a crossing time; docs/NAVIGATING_THE_DIMENSIONS.md and compute/RCPsiSquared.Core/Symmetry/ApproachFamilyCarrierClaim.cs, the start at sin 2α = ¾
docs/WHAT_WE_FOUND.md, the same verdict on the level (concurrence in place of purity), and docs/THE_CPSI_LENS.md; experiments/crossing/INFORMATION_GEOMETRY.md, review/EMERGING_QUESTIONS.md EQ-028 (the crossing as an event in the state, none in the spectrum of the generator)
experiments/crossing/CRITICAL_SLOWING_AT_THE_CUSP.md, the slowing belongs to the iteration; experiments/crossing/CUSP_LENS_CONNECTION.md, which starts cross
experiments/foundations/ENTROPY_PRODUCTION.md, a variance ¼ of one site's occupation, another quantity
Hits on the heights: reflections/ON_THE_WAVE_RECOGNIZING_THAT_IT_IS_NOT_ALONE.md and experiments/crossing/BURES_DEGENERACY.md, the weights of a state on the heights
Adjacent: the block's ceiling and the turn by Z^N are about the same half of ρ; joined here.
Searched without a hit: experiments/nmr/, by the block's name (there the blocks of neighbouring counts are coherence order ±1, experiments/nmr/THE_SHARED_FIELD_IN_A_CRYSTAL.md). The literature, one web search on 2026-12-30: the overlap of a state with its copy turned about Z is measured there under the name multiple-quantum coherences (Gärttner, Hauke, Rey, arXiv:1706.01616; Gärttner et al., arXiv:1608.08938). Seen as search results, the papers not opened; no bound ¼ on the first order seen in them.
-->

## The question

In number theory ¼ is the lowest value that a certain family of waves is believed to take, and
people ask what is special about a wave that sits exactly there
([The Double Root](../../docs/THE_DOUBLE_ROOT.md#the-same-quadratic-outside-waves-on-the-hyperbolic-plane)).
We have a ¼ too, so we borrowed the question: what is special about a state that sits exactly on ours?

The answer depends on which ¼ is meant. The ¼ of CΨ is a level: there are states above it, below it and
on it. The ¼ of a coherence block is a ceiling: no state gets above it. About the states on the level we
found nothing special. About the states on the ceiling there is something to say.

## On the level: nothing found

CΨ is here the purity Tr ρ² of the whole state times its normalized coherence, the sum of all |ρ_ab| with a ≠ b
divided by the largest value it can take, which is 3 for two qubits. The number ¼ is exact in the recurrence
R = C(Ψ + R)², with C the purity and Ψ the normalized coherence: its two fixed points meet there. In the states themselves we found nothing
of the kind. ([What We Found](../../docs/WHAT_WE_FOUND.md) had looked at other quantities at the crossing, with concurrence in the place of the
purity, and says the same.) Take
cos α and sin α with sin 2α = ¾, and put them on |00⟩ and |10⟩, or on |00⟩ and |11⟩. Both states are pure and both
have CΨ = ¼. The first is two separate qubits, the second is entangled, with concurrence ¾ on a scale from 0 to 1.
CΨ adds up the coherences of a state and does not ask between which basis states they stand
([Coherence Density](COHERENCE_DENSITY.md)).

Among the states on |00⟩ and |11⟩ alone, only those with a concurrence above ¾ cross the level as they fade under Z-dephasing
([Navigating the Dimensions](../../docs/NAVIGATING_THE_DIMENSIONS.md)). For states in general that says nothing: on |00⟩
and |10⟩ the states with sin 2α above ¾ cross it just the same, with no entanglement at all. And where we followed a
state through the level, a fading Bell pair, the distance between neighbouring states passes it smoothly
([Information Geometry](INFORMATION_GEOMETRY.md)).

## On the ceiling: the state is orthogonal to its turned copy

Count the excitations, the qubits that are in |1⟩. C_block is the sum of |ρ_ab|² over the coherences
between the basis states a with n excitations and the basis states b with n + 1.
[Theorem 2 of the block proof](../../docs/proofs/PROOF_BLOCK_CPSI_QUARTER.md) says that it never exceeds ¼,
and that it reaches ¼ exactly for the pure states with half their population on each of the two counts.

What such a state is like shows when every qubit is turned half way round about Z. That gives the turned copy
T(ρ) = Z^N·ρ·Z^N, where Z^N stands for a Z on each of the N qubits. Sort the entries ρ_ab by their height, the number of qubits in which a and b differ; the
populations are at height 0. The turn keeps every entry at an even height and changes the sign of
every entry at an odd height. The weight of a height is the sum of |ρ_ab|² over its entries. Write *even* and *odd*
for the weight of all even and of all odd heights. Then

    Tr ρ²          =  even + odd,
    Tr(ρ·T(ρ))     =  even − odd.

The first is at most 1. The second is the overlap of two states and never negative. So odd is at
most even, and at most ½.

Two basis states whose counts differ by one always differ in an odd number of qubits. So the whole block
lies at odd heights, and ρ holds it twice, once on each side of the diagonal: 2·C_block ≤ odd ≤ ½.
That is the ceiling, reached by another way than the proof's, and it holds for all blocks together: the
sum of C_block over all n is at most ¼. It also shows what the ceiling asks for. C_block = ¼ exactly when

- the state is pure,
- it is orthogonal to its turned copy, Tr(ρ·T(ρ)) = 0, and
- everything it has at odd heights lies in this one block and its transpose.

The third comes by itself when only the counts n and n + 1 occur. In general it does not:
(|000⟩ + |111⟩)/√2 is pure and orthogonal to its turned copy, and each of its blocks is empty.

Orthogonal does not mean that the two have nothing in common. The even half is the same in both, the
populations with it, so whoever only counts excitations cannot tell them apart. But the measurement that asks
"is it this state?" always says yes to the one and no to the other.

**One curve in place of the three.** Turn every qubit about Z by an angle θ, not only half way round. An entry ρ_ab then
takes on a phase e^(±idθ), with d ≥ 0 the difference between the excitation counts of a and b. So the overlap of the
state with its copy turned by θ is

    Σ_d W_d·cos(dθ),    W_d the weight of all entries whose counts differ by d,

and W₁ is twice the sum of C_block over all n. C_block is ¼ for some n exactly when this overlap is cos²(θ/2) at every θ.
On the ceiling W₀ and W₁ are ½ each, and ½ + ½·cos θ is cos²(θ/2). The other way round: at θ = 0 the overlap is Tr ρ² = 1, so
the state is pure, and W_d for d ≥ 1 is twice the sum of p_n·p_(n+d), with p_n the population on the count n. There is no term with
d ≥ 2, so no two counts that occur differ by more than one, which leaves at most two of them, n and n + 1, with
populations p and 1 − p. And W₁ = 2p(1 − p) = ½ leaves only p = ½.

cos²(θ/2) is the curve of a single qubit in a pure state with nothing along Z. So when nothing acts but a field along Z, equally strong on all qubits, a state on the
ceiling leaves its start and comes back to it just as a single qubit would, however many qubits it has. The half turn alone cannot tell
(|000⟩ + |111⟩)/√2 from such a state, but a turn by 60° can: there its overlap is 0, and that of a state on the ceiling
is ¾. ([The One Square](../../docs/THE_ONE_SQUARE.md#the-quarter-turn-about-z) has these turns and the number they read, there with its sign; in nuclear
magnetic resonance it is called the coherence order.)

**How far a state is from the ceiling.** For any state

    1 − 4·C_block = (1 − Tr ρ²) + Tr(ρ·T(ρ)) + 4·(odd/2 − C_block):

the purity it lacks, the overlap with its turned copy, and twice the weight at odd heights outside the block and its
transpose. No part is ever negative.

**The two populations.** Take a pure state with population p on the count n and 1 − p on n + 1. Then C_block = p(1 − p),
and the overlap with the turned copy is (1 − 2p)² = 1 − 4·C_block. The same number stands under the root when one solves
u(1 − u) = C_block for u. The two solutions are the two populations p and 1 − p, and they meet exactly where the state
becomes orthogonal to its turned copy. The fixed points u = C(Ψ + R) of the recurrence solve the same equation with CΨ on
the right. There u is not a population, and CΨ can lie above ¼
([the block proof](../../docs/proofs/PROOF_BLOCK_CPSI_QUARTER.md#what-this-adds-to-the-roadmap) sets the two side by side).
What u stands for there stays open.

For a pure state *odd* is (1 − ⟨ψ|Z^N|ψ⟩²)/2. [The proof of F86b](../../docs/proofs/PROOF_F86B_UNIVERSAL_SHAPE.md) has the same
form for the turn about X, there for the part of ρ whose sign that turn changes.

## One qubit, and more than one

[A reflection on waves](../../reflections/ON_THE_WAVE_RECOGNIZING_THAT_IT_IS_NOT_ALONE.md#how-far-the-look-at-itself-reaches)
singles out, by another question and for light alone at one rate on every qubit, the states whose weights are symmetric in the heights, as much at height k as at
height N − k. For one qubit there are only the heights 0 and 1, so this is the balance of even and odd, and the states
are the same as here: the pure states on the equator of the sphere of states, with nothing along Z.

For more qubits a state can be on the ceiling without being symmetric in the heights, and the other way round. Write
|D_n⟩ for the equal superposition of all basis states with n excitations:

| state | qubits | weight at heights 0, 1, 2, … | on the ceiling | symmetric in the heights |
|---|---|---|---|---|
| (\|D₀⟩ + \|D₁⟩)/√2 | 2 | 3/8, 1/2, 1/8 | yes | no |
| (\|00⟩ + \|11⟩)/√2 | 2 | 1/2, 0, 1/2 | no, the turn leaves it as it is | yes |
| (\|D₁⟩ + \|D₂⟩)/√2 | 3 | 1/6, 1/3, 1/3, 1/6 | yes | yes |

## Nobody stays, and nobody arrives

Now let the light act on every qubit. By light we mean Z-dephasing, γ_l·(Z_l·ρ·Z_l − ρ) with a constant rate γ_l > 0 on
qubit l. An entry ρ_ab fades at 2γ_l summed over the qubits in which a and b differ, and |ρ_ab|² at twice that.

A state on the ceiling has half its weight at odd heights. An odd height is at least 1, so this half fades at
4·γ_min or faster, with γ_min the smallest of the rates, and the purity falls at 2·γ_min or faster. (With one rate on all
qubits this is [the budget](../../docs/THE_ONE_SQUARE.md#the-budget) read at the ceiling.) The Hamiltonian does not change
the purity. Further processes of the Lindblad kind can raise the purity of a mixed state, but not that of a pure one,
which is 1 already. So on the ceiling the purity falls, whichever of these run beside the light, and no state stays there.

**This is not special to the ceiling.** It takes only a pure state with some weight above height 0. Summed over the entries
of any pure state, the light alone changes the purity at the rate

    −2·Σ_l γ_l·(1 − ⟨Z_l⟩²),

which is 0 only when every qubit is surely in |0⟩ or surely in |1⟩. So under light every pure state loses purity, those on the level
included, except the single basis states.

**What the ceiling adds** is that every state on it is pure. The level holds mixed states too, and a pump can keep one of those
there. Take one qubit under light γ, and let a jump throw it from (|0⟩ − |1⟩)/√2 to (|0⟩ + |1⟩)/√2 at the rate κ. Its
component x along X is lost at 2γ·x and fed at κ·(1 − x), and the other two components only fade. So it comes to rest at
x = κ/(κ + 2γ), with C_block = x²/4: the nearer to ¼ the stronger the pump, and never at ¼. For one qubit the largest value the
coherences can add up to is 1, so there CΨ = x·(1 + x²)/2. That is ¼ when x³ + x = ½, at x ≈ 0.424, and a pump with κ/γ ≈ 1.471
holds the qubit exactly there. (The same cubic gives [the time](UNIVERSAL_QUANTUM_LIFETIME.md) at which a qubit that starts on the
equator crosses the level as it fades.) So a state can rest on the level under light, and none on the ceiling.

**None arrives on the ceiling either**, as long as all rates are bounded. How fast the purity changes depends continuously on the state, so it
falls not only on the ceiling but also close to it. To arrive, a state would have to come close and then gain
purity up to 1. A gate that takes time is a Hamiltonian and changes nothing about that. Only something outside this evolution can put
a state there, for example a measurement, or, from a state that is still pure, a gate so fast that no light acts meanwhile. And then it leaves.

Where a qubit is dark, both can fail. With no light at all, a qubit that starts along Y and turns about X leaves the ceiling and arrives there
again with every half turn. And if of two qubits the right one is dark and nothing else acts, (|00⟩ + |01⟩)/√2 stays, because its two
terms differ only there.

## Kingston, read again

On 2026-05-08 the state (|D₀⟩ + |D₁⟩)/√2 was prepared on two qubits of ibm_kingston and left alone for up to
480 μs ([the run](../hardware/IBM_BLOCK_CPSI_SATURATION.md)). At the start its block between 0 and 1 excitations had
88.2 % of the quarter. The heights show where the rest was:

| t (μs) | height 0 | height 1 | height 2 | purity lacking | overlap with the turned copy | both together, 1 − 2·odd |
|---|---|---|---|---|---|---|
| 0 | 0.365 | 0.441 | 0.108 | 0.086 | 0.032 | 0.118 |
| 120 | 0.476 | 0.205 | 0.026 | 0.293 | 0.297 | 0.590 |
| 240 | 0.573 | 0.092 | 0.006 | 0.330 | 0.487 | 0.817 |
| 360 | 0.683 | 0.033 | 0.000 | 0.283 | 0.650 | 0.933 |
| 480 | 0.757 | 0.015 | 0.001 | 0.228 | 0.743 | 0.971 |

The last column is the distance from the ceiling, except that *odd* here also holds the block between 1 and 2 excitations. That one is empty in the ideal
state, and 4·C_block of it stays below 0.0006. The shot noise, from simulated repeats of the tomography with
4096 shots per setting, is about 0.017 (one standard deviation) in the noisiest cell. Errors of the preparation and of the readout are not taken out.

At the start the state was nearly orthogonal to its turned copy, and at the end nearly equal to it (an overlap of 0.743, where two equal
copies of this purity would have 0.772), because height 1 faded.
Light fades height 1, and relaxation does too; the table does not separate the two. That there was relaxation from the start shows in
the populations, which light cannot change: that of |00⟩ was 0.485, 0.643, 0.734, 0.817 and 0.865 at the five times
([its first and last value on their own page](../hardware/F112_HARDWARE_LENS_KINGSTON.md)). In the purity it shows late: that is
lowest at 240 μs, 0.670, and has climbed to 0.772 at the last time.

## And the waves

None of this says anything about the waves we borrowed the question from. Their ¼ is believed to be a floor, that of the block is a
ceiling. A wave keeps its value, and a state on the ceiling loses it at once when there is light on every qubit. What the two have in
common is the quadratic x(1 − x), with its double root ½ at the value ¼, and the question.
