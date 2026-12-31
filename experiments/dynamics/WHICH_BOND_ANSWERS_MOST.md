# Which Bond Answers Most: Bonds That Pull Outwards or Inwards, and Middle Seats That Answer Less

<!-- Keywords: closure-breaking coefficient, c_1, bond profile, bonding mode, site purity, time rescaling, mirror pair,
eigenvector response, density arrival, middle seat, letter cube, two edges, beats -->

**Status:** computed, 2026-12-31, for chains of 4 to 12 qubits. The pair rule and the two zero sums of §1, the closed
form of §3 and the sum to 1 of §4 are exact; the seat factors of §2, their two parts in §3 and the split of §4 are measured,
by [`c1_bond_pull.py`](../../simulations/c1_bond_pull.py), which prints the numbers below.

<!-- STAGE 0 SWEEP RECORD (for us, not for the reader)

Hits. review/EQ021_FINDINGS.md: the profiles, the strongest bond per N, the common change of all bonds and its beats.
docs/proofs/PROOF_C1_MIRROR_SYMMETRY.md (F71): the pair rule. experiments/dynamics/THE_BOND_AND_THE_SEAT.md: the density
at a seat after a bond change, without light; its long-time mean is the arrival of section 1.
experiments/dynamics/THE_BOND_AND_THE_SEAT_AT_FIXED_GAMMA.md: the same slopes in light.
experiments/dynamics/THE_DECODER_AND_THE_FRONT.md section 4: the letters of all bonds add up to the common change, which is
time minus light. hypotheses/HANDSHAKE_GEOMETRY.md: the mirror-odd "seesaw" among the painted letters.
hypotheses/PERSPECTIVAL_TIME_FIELD.md: the per-site pattern of one bond at N = 7, the magnitudes puzzle.
compute/RCPsiSquared.Diagnostics/Foundation/SingleExcitationPainterDictionary.cs: per bond and seat, for ψ_1 without the
vacuum. compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs, the stone-survivor closure: Σ ln α by defect bond for the
survivor mode, near zero at the ends, largest inside. docs/ANALYTICAL_FORMULAS.md F73: the sum of |φ|² over the seats
does not see a bond; the squared density gradient (SurvivorDiffusionGradientClaim): a bond's shift of the slowest rate.
docs/CAUGHT_ERRORS.md: the entries of 2026-12-31 on c_1. docs/GLOSSARY.md: the α_i of the painters, the letter cube. docs/THE_ONE_SQUARE.md sections 7 to 9: the two edges.

Adjacency: THE_BOND_AND_THE_SEAT and the c_1 pages are about the same density slope and did not name each other; joined in
section 1. The survivor's closure and this page read the same sum for different starts and get opposite profiles; not
joined, no reason known.

Searched without a hit: fw.Confirmations.
-->

## What this is about

A chain of qubits holds one excitation in its smoothest wave, and the whole chain stands in light. Make one bond a
little stronger, and every seat of the chain runs a little faster or a little slower than before. Add that up over the
seats, and each bond gets one number, its answer. In the light read here most, the end bonds have the largest one in
short chains, the middle bond or the one next to the end in longer ones, and the sign changes along the chain. This
page takes that pattern apart.

One part of the answer is the same for every bond. The rest follows a pull, closely though not exactly. A stronger
bond draws the excitation towards itself, the way one pulls a blanket. A bond near the end, together with its mirror
image at the other end, pulls it outwards; a bond near the middle pulls it inwards. The blanket does not grow: what
arrives outside is missing in the middle. If all seats answered alike to what arrives or leaves, nothing of the pull
would remain in the sum. But the middle seats answer less. Their own slow motion nearly cancels, a small trembling is
most of what they still do, and what a bond changes there runs partly against that trembling. So what arrives outside
counts, and what the middle loses counts less.

That is the picture in weak light. In strong light it fails, and how large the common part and the rest are is
measured here, not derived.

## 1. The pull of a bond

The setting is that of [the EQ-021 findings](../../review/EQ021_FINDINGS.md): the uniform XY chain, H = (J/2) Σ (X_i
X_{i+1} + Y_i Y_{i+1}) with J = 1, light on every seat at rate γ₀, the start (|vac⟩ + |ψ_1⟩)/√2 with ψ_1 the sine mode
of the uniform chain without a node. α_i is the factor by which the purity curve of seat i has to be sped up to meet
the curve of the changed chain, and c_1(b) is the slope of Σ_i ln α_i when bond b changes. Where nothing else is said,
γ₀ = 0.05 and the curves are compared on 0 ≤ t ≤ 20.

**A bond counts as half of its mirror pair.** Write a bond as half the sum and half the difference of itself and its
mirror image. The difference changes sign when the chain is reflected, so its answers at mirrored seats are opposite
and drop out of the sum. What is left is c_1(b) = the answer to bond b and its mirror image, half each. This is [the
mirror law of c_1](../../docs/proofs/PROOF_C1_MIRROR_SYMMETRY.md) read seat by seat.

**The pull.** Such a pair changes ψ_1, the mode of the chain. Call N times the first-order change of its density
ψ_1(i)² the *arrival* at seat i. The start is still the old ψ_1, so at t = 0 nothing has arrived. Without light the
density then swings, and the mean of the swing is the arrival, divided by N ([the slope
formula](THE_BOND_AND_THE_SEAT.md#the-connection)); in light it fades again as the populations level out. Two sums of
the arrivals are exactly zero: over the seats, because the mode stays normalised; and over all bonds, because a common
change of all of them leaves ψ_1 as it is.

## 2. What the seats make of it

Dividing the answer of a seat by its arrival (least squares over the mirror pairs, each counted once) gives one factor
per seat, from the end to the middle:

| N | end | | | | | middle |
|---|---|---|---|---|---|---|
| 6 | 1.24 | 1.05 | | | | 0.37 |
| 7 | 1.16 | 1.18 | 0.95 | | | 0.07 |
| 8 | 1.08 | 1.16 | 0.75 | | | 0.29 |
| 9 | 1.07 | 1.10 | 1.03 | 0.84 | | 0.06 |
| 10 | 1.02 | 1.02 | 1.12 | 1.19 | | 0.12 |
| 11 | 1.01 | 0.93 | 1.10 | 1.15 | 0.30 | −0.07 |
| 12 | 0.96 | 0.85 | 1.05 | 1.16 | 0.65 | −0.11 |

Outside, an arrival makes the seat run faster, about one for one; the middle seats answer much less, and follow what
arrives there only loosely (as a cosine over the bonds 0.44 to 0.94 in size, against 0.90 to 0.99 at all other seats).
Because the arrivals add up to zero, a share common to all factors drops out of the sum, and only their differences
matter.

In weak light the factors settle once the light has acted for about 1/γ₀. A window twice as long, up to t = 40, hardly
moves them. Weaker light read for as long, γ₀ = 0.01 up to t = 100 or 0.002 up to t = 500, gives nearly the same
outside, 0.89 to 1.15, and 0.11 to 0.36 in the middle, which is more than at γ₀ = 0.05 for the longest chains: 0.36
and 0.31 instead of −0.11 at N = 12 (N = 6 to 12, the seat beside the middle left out). Read for less, γ₀ = 0.01 up to
t = 20, they are larger, 1.58 to 2.19 and 0.59 to 1.24. In stronger light, γ₀ = 0.1, the middle goes further down,
−0.49 to −0.01 against 0.54 to 1.26 outside, and at N = 11 and 12 the seat beside the middle lies lowest. The gap
between outside and middle is there each time.

## 3. Why the middle answers less

On [the letter cube](../../docs/THE_ONE_SQUARE.md#7-the-cube-three-squares-at-once) a seat has two edges. On the quiet
one, {I, Z}, stands the population, on the far one, {X, Y}, the coherence with the empty chain. Let n be the
population of the seat and φ its amplitude, both counted within the excitation, so that n = |φ|² = ψ_1(i)² at the
start. The purity of the seat is then P = 1 − n + n²/2 + |φ|²/2. The light takes the coherence away everywhere, which
lowers P. The population levels out to 1/N at every seat. At the end it rises, from almost nothing, and P falls for
both reasons. In the middle it falls, from 2/(N+1) or a little less, and that raises P. From start to finish the
purity falls by

    1/N − ψ_1(i)²/2 + ψ_1(i)⁴/2 − 1/(2N²),

which in a long chain goes to 1/N at the end and to 5/(2N²) in the middle, where the two edges cancel to leading
order.

**The cancelling alone would do the opposite.** α_i measures a change against the seat's own motion, t·dP/dt, and
against a small motion a change is large, not small. But the own motion has a second part, the beats: small swings of
the populations while the light levels them. At the end the slow fall is the larger part: the beats are 0.49 to 0.70
of it (N = 6 to 12, sizes over the window). In the middle, where the slow fall has mostly cancelled, they are 1.2 to
2.9 times as large as what is left. Weaker light does not take them away: it makes the beats lower and the slow fall
slower in the same measure, and α_i reads the slopes. At γ₀ = 0.01 up to t = 100 and at 0.002 up to t = 500 the beats
are 0.33 to 0.53 of the slow fall at the end and 1.3 to 2.3 times it in the middle.

**The beats lower the factor twice.** The factor of a seat is ⟨change per arrival, own motion⟩ / ⟨own motion, own
motion⟩ over the window, and so it splits exactly into what the slow part and what the beats of the own motion give to
it (N = 6 to 12):

| | from the slow fall | from the beats | factor |
|---|---|---|---|
| end | 0.85 to 1.04 | +0.11 to +0.19 | 0.96 to 1.24 |
| middle | 0.58 to 0.99 | −0.57 to −0.73 | −0.11 to 0.37 |
| middle, no beats in the own motion | 2.3 to 4.5 | | 2.3 to 4.5 |

First by their size: they make the own motion larger, and the 2.3 to 4.5 that the slow fall alone would give comes
down to 0.58 to 0.99, near what it gives at the end. Then by their sign: at the end what a bond changes goes a little
way with the beats, in the middle it runs against them, and that takes away most of the rest, or all of it. The signs
are the same at γ₀ = 0.01 and 0.002 with the window at 1/γ₀. Why the change goes against the beats in the middle is
open.

At the end the sign of the whole answer can be read directly. An arrival raises n, which lowers P, and raises |φ|²,
which lifts it by half as much for small n. So P comes out lower, and a seat whose own motion is mostly a fall looks
further along: faster.

## 4. Which bond leads

Take the mean of c_1 over all bonds as the common part, and the rest of each bond beside it. The rest is what the pull
has to explain. (End, second and middle are bonds in this section.)

| N | common part | rest, from the end bond to the middle | leads in c_1 | leads in the rest |
|---|---|---|---|---|
| 4 | 0.50 | 0.41, −0.81 | end | middle |
| 5 | 0.36 | 0.57, −0.57 | end | tie |
| 6 | 0.42 | 0.60, 0.24, −1.67 | middle | middle |
| 7 | 0.43 | 0.54, 0.93, −1.47 | second | middle |
| 8 | 0.45 | 0.49, 1.43, −0.65, −2.53 | middle | middle |
| 9 | 0.44 | 0.26, 1.54, 0.46, −2.27 | second | middle |
| 10 | 0.47 | 0.30, 1.96, 1.51, −1.59, −4.37 | middle | middle |
| 11 | 0.50 | 0.43, 2.33, 2.50, −0.20, −5.06 | middle | middle |
| 12 | 0.52 | 0.48, 2.64, 3.39, 1.64, −4.29, −7.71 | middle | middle |

(At N = 4 and 5 there are only two different bonds and the rests add up to zero, so nothing is learned from their
shape.) From N = 6 on the middle leads in the rest every time. The common part lifts the bonds that pull outwards and
weakens those that pull inwards, and where that is enough, an outer bond leads in c_1.

**How well the pull explains the rest.** If the middle seat (two at even N) did not answer at all and the others
alike, the rest would be proportional to what leaves the middle. As a shape that meets the rest with a cosine of 0.966
to 0.993 at N = 6 to 12. Three other candidates do worse at every one of these N: how much the wave becomes broader
(0.90 to 0.92), a straight line from the end to the middle (0.69 to 0.90), and the density of ψ_1 on the bond (0.62 to
0.78). It is not exact. At the end bond it says too much for every N from 6 to 12, scaled to fit best 0.77 where the
rest is 0.60 at N = 6, 1.20 where it is 0.48 at N = 12, and at N = 7 it is the same for the end and the second bond,
whose rests are 0.54 and 0.93. So it tells the outer bonds from the inner ones, and not which of the outer ones leads.
The pull does best of the four at each of the eight settings of light and window tried, and the middle leads in the
rest at all of them but γ₀ = 0.5.

**The common part.** It is the (N − 1)-th share of the answer to a common change of all bonds. Multiplying all bonds
and the light by one factor is running time faster by that factor, so at every seat the answer to all bonds together
and the answer to the light add up to exactly 1 ([the same sum in the decoder's
words](THE_DECODER_AND_THE_FRONT.md#4-a-tendency-not-a-law-how-many-modes-the-carrier-holds)). How the two share that
1 is measured: the bonds have 0.21 at the end and 0.59 in the middle at N = 6, 0.41 and 1.03 at N = 12. To this common
change the middle seat answers more than the end seat; it is to an arrival that it answers less.

## 5. Where it ends

- In strong light, γ₀ = 0.5, the shape no longer fits (cosine 0.63 to 0.85), and from N = 7 on an outer bond leads in
  the rest as well. The two edges no longer keep step there: the populations move only through the currents on the
  bonds, which strong light fades, so they level late. When |φ|² has faded to 0.14 of its start, the middle of seven
  seats still holds 0.83 of its excess population, against 0.16 at γ₀ = 0.05.
- Only the shape fits, and that not exactly (§4); the size does not. The factor between the rest and what leaves the
  middle lies between 0.77 and 1.89 and is larger at each odd N than at the even N beside it (N = 6 to 12). The seats
  are not silent in the middle and alike elsewhere, as §2 shows.
- Read for ψ_1 only. Under [ψ_2](../../review/OBC_SINE_BASIS_FINDINGS.md#phase-4-sign-patterns-and-state-dependence)
  the profile is another one from N = 5 on, and this page does not say why.
- Open: why the change goes against the beats in the middle and with them at the end; why the factor outside settles
  so close to one in weak light; what makes the end bond answer less than its pull; why the common part per bond stays
  between 0.36 and 0.52 from N = 4 to 12.

## Reproduce

    python simulations/c1_bond_pull.py

prints the own fall, and for eight settings of light and window the profile, the common part, the rest, the pull, the
factors with their two parts, and the cosines (under a minute).
