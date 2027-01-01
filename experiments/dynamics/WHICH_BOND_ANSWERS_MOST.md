# Which Bond Answers Most: Bonds That Pull Outwards or Inwards, and Middle Seats That Answer Less

<!-- Keywords: closure-breaking coefficient, c_1, bond profile, bonding mode, site purity, time rescaling, mirror pair,
eigenvector response, density arrival, middle seat, letter cube, two edges, beats, three-humped wave, weak light -->

**Status:** computed, 2026-12-31, for chains of 4 to 12 qubits, the seat factors and their parts from 6 on. The pair rule
and the two zero sums of §1, the closed form of §3 and the sum to 1 of §4 are exact; the rule of §5 is derived in the
limit of weak light and checked there; the seat factors of §2 and the splits of §3 and §4 are measured, by
[`c1_bond_pull.py`](../../simulations/c1_bond_pull.py), which prints the numbers below.

**Authors:** Thomas Wicht, Claude (Opus 5.6)

<!-- STAGE 0 SWEEP RECORD (for us, not for the reader)

Hits. review/EQ021_FINDINGS.md: the profiles, the strongest bond per N, the common change of all bonds and its beats.
docs/proofs/PROOF_C1_MIRROR_SYMMETRY.md (F71): the pair rule. experiments/dynamics/THE_BOND_AND_THE_SEAT.md: the
density at a seat after a bond change, without light; its long-time mean is the arrival of section 1.
experiments/dynamics/THE_BOND_AND_THE_SEAT_AT_FIXED_GAMMA.md: the same slopes in light.
experiments/dynamics/THE_DECODER_AND_THE_FRONT.md section 4: the letters of all bonds add up to the common change,
which is time minus light. hypotheses/HANDSHAKE_GEOMETRY.md: the mirror-odd "seesaw" among the painted letters.
hypotheses/PERSPECTIVAL_TIME_FIELD.md: the per-site pattern of one bond at N = 7, the magnitudes puzzle.
compute/RCPsiSquared.Diagnostics/Foundation/SingleExcitationPainterDictionary.cs: per bond and seat, for ψ_1 without
the vacuum. compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs, the stone-survivor closure: Σ ln α by defect bond
for the survivor mode, near zero at the ends, largest inside. docs/ANALYTICAL_FORMULAS.md F73: the sum of |φ|² over
the seats does not see a bond; the squared density gradient (SurvivorDiffusionGradientClaim): a bond's shift of the
slowest rate. docs/ANALYTICAL_FORMULAS.md F126: the walk in the light as a wave caught and released, where the beats
come from. docs/proofs/PROOF_WEIGHT1_DEGENERACY.md, the plane crossing: the overlap matrix of the sine modes and its heights, the
rates of section 5. review/EQ021_FINDINGS.md, the end bond's split: its "energies, in the populations" are the tempo.
docs/CAUGHT_ERRORS.md: the entries of 2026-12-31 on c_1. docs/GLOSSARY.md: the α_i of the painters, the
letter cube. docs/THE_ONE_SQUARE.md sections 7 to 9: the two edges.

Adjacency: THE_BOND_AND_THE_SEAT and the c_1 pages are about the same density slope and did not name each other;
joined in section 1. F126 and the beats in review/EQ021_FINDINGS.md (N = 3) are one object; joined in section 3. The
survivor's closure and this page read the same sum for different starts and get opposite profiles; not joined. The
survivor is one decaying mode, which has no beats, and its sum follows the shift of its rate (OpenArcs).

Searched without a hit: fw.Confirmations.
-->

## What this is about

A chain of qubits holds one excitation in its smoothest wave, and the whole chain stands in light. Make one bond a
little stronger, and every seat of the chain runs a little faster or a little slower than before. Add that up over the
seats, and each bond gets one number, its answer. In the light read here most, the end bonds have the largest one in
size in short chains, the middle bond or the one next to the end in longer ones, and the sign changes along the chain.
This page takes that pattern apart.

One part of the answer is the same for every bond. The rest follows a pull, closely though not exactly. A stronger
bond draws the excitation towards itself, the way one pulls a blanket. A bond near the end, together with its mirror
image at the other end, pulls it outwards; a bond near the middle pulls it inwards. The blanket does not grow: what
arrives outside is missing in the middle. If all seats answered alike to what arrives or leaves, nothing of the pull
would remain in the sum. But the middle seats answer least, so the outside decides: a plus for bonds near the end, a
minus for bonds near the middle.

The reason is a trembling. The light is there at full strength from the first moment, while the smooth wave is still
at rest, and that sets the excitation trembling a little, between the smooth wave and a wave with three humps. The
stronger bond is there from the first moment too, and it sets off a swing of the same shape and the same beat. The two
run in step, and what they give together has the same sign at every seat, outside and in the middle, although what
arrives there has opposite signs. In the middle it therefore works against the rest of the seat's answer.

That is the picture in weak light that is there at once. In strong light it fails. If the light rises slowly, nothing
trembles, and it is the middle seats that answer most. If it comes half a beat late, the two run against each other,
and what they give together turns its sign round; a whole beat late, it is back.

## 1. The pull of a bond

The setting is that of [the EQ-021 findings](../../review/EQ021_FINDINGS.md): the uniform XY chain, H = (J/2) Σ (X_i
X_{i+1} + Y_i Y_{i+1}) with J = 1, light (Z-dephasing, γ₀(ZρZ − ρ)) on every seat, the start (|vac⟩ + |ψ_1⟩)/√2 with
ψ_1 the sine mode of the uniform chain without a node. α_i is the factor by which the purity curve of seat i has to be
sped up to meet the curve of the changed chain, and c_1(b) is the slope of Σ_i ln α_i when bond b changes. Where
nothing else is said, γ₀ = 0.05 and the curves are compared on 0 ≤ t ≤ 20.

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

Outside, an arrival makes the seat run faster, about one for one; the middle seats answer much less, and most of them
follow what arrives there only loosely (as a cosine over the bonds −0.72 to 0.94, against 0.90 to 0.99 at all other
seats). Because the arrivals add up to zero, a share common to all factors drops out of the sum, and only their
differences matter.

In weak light the factors settle once the light has acted for about 1/γ₀. A window twice as long, up to t = 40, hardly
moves them. Weaker light read for as long, γ₀ = 0.01 up to t = 100 or 0.002 up to t = 500, gives nearly the same
outside, 0.89 to 1.15, and 0.11 to 0.36 in the middle, from N = 7 on more than at γ₀ = 0.05: 0.36 and 0.31 instead of
−0.11 at N = 12 (N = 6 to 12, the seat beside the middle left out). Read for less, γ₀ = 0.01 up to t = 20, they are
larger, 1.58 to 2.19 and 0.59 to 1.24. In stronger light, γ₀ = 0.1, the middle goes further down, −0.49 to −0.01
against 0.54 to 1.26 outside, and at N = 11 and 12 the seat beside the middle lies lowest. The gap between outside and
middle is there each time.

## 3. Why the middle answers less

On the letter cube a seat has [two edges](../../docs/THE_ONE_SQUARE.md#the-two-ends-as-two-edges). On the quiet
one, {I, Z}, stands the population, on the far one, {X, Y}, the coherence with the empty chain. Let n be the
population of the seat and φ its amplitude, both counted within the excitation, so that n = |φ|² = ψ_1(i)² at the
start. The purity of the seat is then P = 1 − n + n²/2 + |φ|²/2. The light takes the coherence away everywhere, which
lowers P. The population levels out to 1/N at every seat. At the end it rises, from almost nothing, and P falls for
both reasons. In the middle it falls, from 2/(N+1) or a little less, and that raises P. From start to finish the
purity falls by

    1/N − ψ_1(i)²/2 + ψ_1(i)⁴/2 − 1/(2N²),

which in a long chain goes to 1/N at the end and to 5/(2N²) in the middle, where the two edges cancel to leading
order.

So at the end an arrival, which lowers P further, makes the seat look further along: faster.

**The own motion has two parts.** α_i measures a change against the seat's own motion, t·dP/dt. One part of it is this
slow fall. That it nearly cancels in the middle does not make the answer small there, on the contrary: against the
slow fall alone the middle would answer 2.3 to 4.5 per arrival, the end 1.3 to 1.4. The other part is the beats, a
small trembling of the populations while the light levels them. At the end they are 0.49 to 0.70 of the slow fall
(N = 6 to 12, sizes over the window), in the middle 1.2 to 2.9 times as large as what is left of it. Weaker light does
not take them away: it makes the beats lower and the slow fall slower in the same measure, and α_i reads the slopes.

The factor of a seat is ⟨change per arrival, own motion⟩ / ⟨own motion, own motion⟩ over the window, so it splits
exactly into what the two parts of the own motion give to it (N = 6 to 12):

| | from the slow fall | from the beats | factor |
|---|---|---|---|
| end | 0.85 to 1.04 | +0.11 to +0.19 | 0.96 to 1.24 |
| middle | 0.58 to 0.99 | −0.57 to −0.73 | −0.11 to 0.37 |

The beats lower the middle in two ways. They make the own motion larger, which the answer is divided by, and so the
2.3 to 4.5 of the slow fall comes down to 0.58 to 0.99, near what it gives at the end. And what they give themselves
is negative there, which takes away most of the rest, or all of it.

**Where the beats come from.** ψ_1 rests under the bonds. The light catches the excitation on the seats and [lets it go
again](../../docs/ANALYTICAL_FORMULAS.md#f126); just caught, it has the density of ψ_1 but no longer its phases, and it
starts to move. What is caught in the first moment moves in step. What is caught later starts at other times, out of
step, and leaves no beat. So the beats are the trace of the start, and they fade.

That density is ψ_1(i)² = (1 − cos 2θ_i)/(N+1) with θ_i = πi/(N+1), seats counted from 1, and it joins each sine mode
only to the one two further on: ψ_1 to ψ_3, ψ_2 to ψ_4. The beat between ψ_1 and ψ_3 has at seat i the size
ψ_1(i)·ψ_3(i): out of the middle and back. (At N = 3 it is [the only
one](../../review/EQ021_FINDINGS.md#what-is-different-at-n3).)

**What a bond adds.** The start is still the old ψ_1, so in the changed chain the excitation swings between ψ_1 and the
modes that the bond mixes into it: ψ_3, ψ_5 and so on for a mirror pair. The swing with ψ_3 has the frequency of that
same beat, and its size at seat i is again ψ_1(i)·ψ_3(i). α_i compares it with the rate of the own motion, and since
light and bond are both there from t = 0, the rate of the beat is in step with the swing. Together they give
ψ_1(i)²·ψ_3(i)², which is negative nowhere. In weak light the other swings have other frequencies and average out (§5).

**The minus comes from the arrival.** What arrives through ψ_3 is itself proportional to ψ_1(i)·ψ_3(i): positive
outside, negative in the middle, where ψ_3 has its opposite hump. The factor divides by the arrival, and this puts the
minus into the table. The sign changes at the node of ψ_3, one third of the way into the chain, so at N = 7 and from
N = 9 on it is a minus beside the middle too. A seat on that node hears no swing. At γ₀ = 0.05 the beats give it −0.07
(N = 8) and −0.09 (N = 11), and −0.03 to the fourth seat of N = 12, just outside the node.

## 4. Which bond leads

Take the mean of c_1 over all bonds as the common part, and the rest of each bond beside it. The rest is what the pull
has to explain. (In the tables end, second and middle are bonds, and the one that leads is the largest in size.)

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
whose rests are 0.54 and 0.93. The pull does best of the four at each of the eight settings of light and window tried,
and the middle leads in the rest at all of them but γ₀ = 0.5.

**What the sum keeps.** Summed over the seats, c_1 splits into the slow fall and three things the beats hear of a bond:
the *swing*, its entry ⟨ψ_1|V|ψ_3⟩ between the modes (V the change of the hopping); the *tempo*, its diagonal entries,
which make the beats run faster or slower; and everything else. At γ₀ = 0.05:

| | N = 7: end | second | middle | N = 12: end | second | third | fourth | fifth | middle |
|---|---|---|---|---|---|---|---|---|---|
| slow fall | −0.21 | 0.16 | 0.03 | −0.55 | −1.15 | −0.30 | 1.44 | 0.66 | −0.94 |
| swing | 1.00 | 0.41 | −1.42 | 1.91 | 3.64 | 2.92 | −0.56 | −4.67 | −6.49 |
| tempo | 0.23 | 0.72 | 0.37 | −0.03 | 0.68 | 0.77 | 1.00 | 0.58 | 0.50 |
| other | −0.04 | 0.07 | −0.03 | −0.32 | 0.00 | 0.51 | 0.28 | −0.34 | −0.25 |
| c_1 | 0.97 | 1.36 | −1.04 | 1.00 | 3.16 | 3.91 | 2.16 | −3.77 | −7.19 |

The swing carries the pull: for bond b, from seat b to b+1, and its mirror image it goes as ψ_1(b)ψ_3(b+1) +
ψ_3(b)ψ_1(b+1), positive outside and negative inside. Swing and tempo together have the shape of c_1 with a cosine of
0.95 to 0.99 (N = 6 to 12). The end bond gets the least tempo (N = 6 to 12). At N = 7 that and the slow fall put the
second bond ahead, although the end bond has the larger swing. At N = 12 the fourth bond lies where the swing has
already turned; its plus comes from the slow fall and the tempo.

**The common part.** It is the (N − 1)-th share of the answer to a common change of all bonds. Multiplying all bonds
and the light by one factor is running time faster by that factor, so at every seat the answer to all bonds together
and the answer to the light add up to exactly 1 ([the same sum in the decoder's
words](THE_DECODER_AND_THE_FRONT.md#4-a-tendency-not-a-law-how-many-modes-the-carrier-holds)). How the two share that
1 is measured: the bonds have 0.21 at the end and 0.59 in the middle at N = 6, 0.41 and 1.03 at N = 12. To this common
change the middle seat answers more than the end seat; it is to an arrival that it answers less.

## 5. The rule in weak light

**In weak light that is there from the start, and for N up to 16, the beats hear two things of a mirror pair of bonds:
its entry between ψ_1 and ψ_3, the swing, which counts with one sign at every seat, and its diagonal, the tempo.**

*Why.* Let γ₀ go to zero and keep γ₀ times the window fixed. The light then acts over many swings, and in the overlap of
two motions only swings of the same frequency survive. Write E_k = 2 cos(πk/(N+1)) for the energies, s = 4γ₀t, and
|·|² for the integral of a square over s.

- *The slow parts.* |φ_i|² fades as e^{−s}, and the populations level at every seat alike, n_i = 1/N + (ψ_1(i)² −
  1/N)·e^{−sN/(N+1)}. This rate and that of the swing below are [heights of the XY chain in weak
  light](../../docs/proofs/PROOF_WEIGHT1_DEGENERACY.md#the-count-as-a-plane-crossing).
- *The beats.* The light feeds the coherence between ψ_k and ψ_l at the rate 4γ₀·⟨ψ_k|diag n|ψ_l⟩, and at the start
  n = ψ_1² joins only l = k ± 2, with the value −1/(2(N+1)). This gives t·dP/dt at seat i the beats
  (1 − n_i)·(s/(N+1))·Σ_k ψ_k(i)ψ_{k+2}(i)·cos((E_k − E_{k+2})t), k = 1 to N − 2, each fading. What the light feeds
  later follows the populations slowly.
- *The swings.* The change V of the hopping adds 2ψ_1(i)ψ_m(i)·⟨ψ_m|V|ψ_1⟩/(E_1 − E_m)·(1 − cos((E_1 − E_m)t)) to the
  density and to |φ_i|², for every m ([the slope formula](THE_BOND_AND_THE_SEAT.md#the-connection)). For m = 3 the
  frequency is that of the beats k = 1 and k = N − 2, which have the same shape, since ψ_{N−2}ψ_N = ψ_1ψ_3.
- *The tempo.* The diagonal of V shifts the frequencies. Over a time 1/γ₀ that adds up, and each beat answers with
  δ(E_k − E_{k+2})/(E_k − E_{k+2}) times itself.
- All other entries turn the modes a little, which changes the beats by an amount smaller by a factor γ₀/J.

So the swing's share in the answer of seat i is ψ_1(i)²·ψ_3(i)²·⟨ψ_1|V|ψ_3⟩/(E_1 − E_3), times 2/((N+1)·|own motion|²)
at that seat, times the integral over s·(1 − n_i)·f·((1 − n_i)·f − e^{−s}/2), with f = e^{−s(N−1)/(N+1)} the fading of
the swing. The integral is positive: f is larger than e^{−s}, because part of the swing stays on the quiet edge, and
n_i ≤ 2/(N+1) < ½ from N = 4 on.

**The common part.** For a common change of all bonds the swing is zero, the tempo is 1 for every beat, and the slow fall
does not change. So the bonds together have the beats' share of the seat's own motion, |beats|²/(|slow|² + |beats|²),
and the light has the rest. Summed over the seats and divided by N − 1 this is the common part, 0.34 to 0.49 for N = 4
to 12 when read up to t = 1/γ₀. At γ₀ = 0.05 the share is 0.19 at the end and 0.60 in the middle at N = 6, 0.33 and 0.90
at N = 12, near the values of §4 and no longer equal to them.

**Checked.** Computed from this limit, without a fitted number, what the beats give to the answer to ⟨ψ_1|V|ψ_3⟩ = 1
meets the computed value at γ₀ = 0.0005, read up to t = 2000, within 0.002 at N = 5, 7, 8 and 12; the largest of these
is 1.0 to 4.8. (The slow fall answers the same entry too, in the middle with the other sign, −0.7 to −5.5.) The same
argument says what the beats hear from other starts: for ψ_q the entry between ψ_q and ψ_{3q}, folded back at N + 1.
That is ψ_6 for ψ_2 at N = 7 and 9, ψ_7 for ψ_3 at N = 7, ψ_9 for ψ_3 at N = 9, and none for ψ_2 at N = 5 and ψ_3 at
N = 8, where 3q = N + 1. At γ₀ = 0.002, read up to t = 500, each of these came out: the beats give 0.41 or more in
size to the predicted entry at its loudest seat, and 0.005 or less to every other entry that a mirror pair can have
off the diagonal, and to all of them where none was predicted. The entries were set here one at
a time. A changed bond need not have them: at N = 7 ψ_6 is the partner of ψ_2, and no bond has that entry. The starts for
which no bond has the entry with ψ_{3q} are [the waves whose lit half
closes](../../docs/proofs/PROOF_PTF_LIT_HALF_CLOSURE.md#which-waves-these-are).

**Where another entry is heard.** That happens when another swing meets a beat, E_1 − E_m = E_k − E_{k+2}. For odd m >
3 and N up to 60 this is so at N = 17 only: E_1 − E_5 = E_7 − E_9, since cos 10° − cos 50° = cos 70°. There the beats
do hear the entry between ψ_1 and ψ_5, with −2.71 in the middle (γ₀ = 0.002, up to t = 500). Away from the limit a
near miss counts too. Up to N = 12 the closest is 0.28 at N = 12, and the swing with ψ_3 comes within 0.19 of the beat
between ψ_2 and ψ_4. Both are no longer far from 4γ₀ = 0.2 in the light of §4.

**It hangs on the start.** The bond sets its swing going with the wave, the light sets the beats going when it comes. If
the reason is right, it matters when that is, counted in periods 2π/(E_1 − E_3) of the beat, 5.8 at N = 7. A second
solver, N = 7, γ₀ = 0.01, read up to t = 100:

| light | c_1: end | second | middle | common part |
|---|---|---|---|---|
| from the start | 0.92 | 1.27 | −1.03 | 0.386 |
| half a period later | −0.64 | 0.52 | 1.13 | 0.337 |
| a whole period later | 0.75 | 1.00 | −0.88 | 0.292 |
| rising smoothly over 20 | −0.97 | −0.51 | 1.48 | −0.001 |

Half a period later beat and swing run against each other, a whole period later in step again. The common part asks
for beats, not for the step, and does not turn. Light that rises over 20 leaves no beats: the common part goes, and
the middle seat answers more to an arrival than the end, 1.59 against 0.95, as the slow fall alone would have it. At
N = 6 and 8 the end and the middle bond turn in the same way in both cases. At N = 7, 9 and 12 a rise over one period
turns them too, at γ₀ = 0.01 and at 0.05; what it leaves of the beat, 3/π² of its size, runs against the swing.

**Other starts.** In weak light without any beats the first orders of ln α, added up over the seats, give zero at every
bond for the starts ψ_k whose zeros, the two just beyond the ends counted with them, stand two, three or four bonds
apart: [the whole canvas in slow light](../../docs/proofs/PROOF_PTF_SLOW_LIGHT_CLOSURE.md). The page also says what the
beats add when the light is there at once. They add it as long as the change is small against the light. When it is
[large against the light](../../docs/proofs/PROOF_PTF_CHANGE_AGAINST_LIGHT.md) and still small against J, each seat
follows the slow fall alone.

## 6. Where it ends

- In strong light, γ₀ = 0.5, the pull no longer gives the shape of the rest (cosine 0.63 to 0.85), nor do swing and
  tempo that of c_1, and from N = 7 on an outer bond leads in the rest as well. The populations move only through the
  currents on the bonds, which strong light fades, so they level late: when |φ|² has faded to 0.14 of its start, the
  middle of seven seats still holds 0.83 of its excess population, against 0.16 at γ₀ = 0.05.
- In light that rises slowly, or comes half a period of the beat later than the wave, the pattern is another one (§5).
- The pull gives the shape of the rest, not exactly (§4), and not its size. The factor between the rest and what
  leaves the middle lies between 0.77 and 1.89 and is larger at each odd N than at the even N beside it (N = 6 to 12).
- The profile is read for ψ_1 only. Under
  [ψ_2](../../review/OBC_SINE_BASIS_FINDINGS.md#phase-4-sign-patterns-and-state-dependence) it is another one from
  N = 5 on; §5 says which entry the beats hear there, where a bond has it, and the profile has not been taken apart.
- Open: why the factor outside settles so close to one in weak light; what the slow fall leaves in the sum over the
  seats, up to 1.44 of 2.16 at the fourth bond of N = 12; what makes the common part per bond 0.36 to 0.52 at
  γ₀ = 0.05, where the formula of weak light gives 0.34 to 0.49.

## Reproduce

    python simulations/c1_bond_pull.py

prints the own fall, the checks of §5, and for eight settings of light and window the profile, the common part, the rest,
the pull, the factors with their two parts, the split of c_1, and the cosines (about a minute).
