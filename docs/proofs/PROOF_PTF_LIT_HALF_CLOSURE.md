# For which waves the lit half of the painters' canvas closes

**Date**: 2027-01-01 · **Status**: the criterion is proven for every N and every start (|vac⟩ + |ψ_k⟩)/√2 of
the uniform XY chain with equal Z-dephasing on every site, at first order in the change of one bond
**Authors:** Thomas Wicht, Claude (Opus 5.6)
**Script**: [`ptf_lit_half_closure.py`](../../simulations/ptf_lit_half_closure.py)

<!-- STAGE 0 SWEEP RECORD
hypotheses/PERSPECTIVAL_TIME_FIELD.md, "Which observables close": where the closure was first stated
simulations/ptf_final_canvas.py, part 3: its first gate; docs/CAUGHT_ERRORS.md, entry of 2027-01-01: the rule told by the number of pieces
docs/ANALYTICAL_FORMULAS.md: F73 (the sum of the lit halves over the sites), F65 (rational sine squares), F75 (its table holds waves of one height, bonding:2 at N = 5 and bonding:4 at N = 7 among them), F124 (the zero column of the partner)
compute/RCPsiSquared.Core/Symmetry/F73SpatialSumPurityClosurePi2Inheritance.cs, compute/MirrorWorld/Formulas.cs: F73 typed and adopted
experiments/mirror/ORTHOGONALITY_SELECTION_FAMILY.md: the same sum by Parseval
the partner's zero: compute/RCPsiSquared.Diagnostics/Ptf/KPartnerSelectionRuleClaim.cs and hypotheses/HANDSHAKE_GEOMETRY.md (ψ_1 and ψ_N), review/OBC_SINE_BASIS_FINDINGS.md (every pair)
docs/proofs/PROOF_K_PARTNERSHIP.md, docs/proofs/PROOF_PTF_CHIRAL_MIRROR_RATE_LAW.md: the sign on the even places
experiments/dynamics/THE_BOND_AND_THE_SEAT.md, "The connection": the slope of one site without light, for ψ_1
review/EQ021_FINDINGS.md, "What is different at N=3": the zeros of ψ_1 at N = 3, by the mirror of the chain
experiments/seats/THE_SEAT_THAT_CUTS.md, F157: (N + 1)/gcd for a site instead of a wave
docs/proofs/PROOF_NODE_PAIR_RESOLVENT.md: the middle wave under a changed bond
experiments/dynamics/THE_CRACKED_BELL.md: the level waves of a ring under a changed bond
simulations/framework/confirmations.py, bonding_mode_receiver: a wave of one height on a device, read for something else
Adjacent: experiments/dynamics/WHICH_BOND_ANSWERS_MOST.md §5 (the entry between ψ_q and ψ_3q) and this closure single out the same waves and did not cite each other
Searched, nothing on which waves close: docs/GLOSSARY.md, compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs, the rest of the Claim graph, compute/RCPsiSquared.Diagnostics/ and compute/MirrorWorld/, reflections/, recovered/
-->

## What this is about

Painters sit along a chain, one at each site, and each paints the purity of her own site
([Perspectival Time Field](../../hypotheses/PERSPECTIVAL_TIME_FIELD.md)). When one bond of the chain is changed a
little, some of them hurry and some linger, and a factor α on each one's clock says by how much. Do the hurrying and the
lingering cancel, Σ ln α = 0? For the whole canvas that is no law. For some waves Σ ln α, measured against the change,
goes to zero in two limits of weak light, over a window that grows as 1/γ: [light that comes up
slowly](PROOF_PTF_SLOW_LIGHT_CLOSURE.md), and light that is there at once when [a small change is large against
it](PROOF_PTF_CHANGE_AGAINST_LIGHT.md). Away from these it nearly holds for some waves and bonds, and why it does we do
not know.

The purity of a site is ½ + ½z² + ½(x² + y²), with x, y and z the expectation values of its Pauli letters: every
canvas has a shadow, ½z², and a lit half, ½(x² + y²). For the lit half alone it *is* a law, for some waves, at first
order in the change and with the same light on the whole chain. One can see the reason on the weight ψ² of the wave at
each place:

    ψ_4 of seven     ●  ○  ●  ○  ●  ○  ●         ●  one height, ○  zero
    ψ_3 of eight     ●  ●  ○  ●  ●  ○  ●  ●      the same
    ψ_2 of seven     ◐  ●  ◐  ○  ◐  ●  ◐         places 2 and 6 high, places 1, 3, 5 and 7 half as high

Where the wave is zero there is no lit half to paint, and those painters are not counted.

A changed bond shifts the weight of the wave from place to place, but the total stays. And at first order the odd
places together keep their share, and so do the even ones. So in ψ_2, what place 6 gains place 2 loses. The two stand
equally high, so the one lingers by as much as the other hurries. Places 1, 3, 5 and 7 settle it among themselves in
the same way.

Where the odd places that count, or the even ones, stand at different heights, the same weight is a large share for a
low place and a small one for a high place, and the cancelling has no reason any more. On this chain it then fails, at
one bond at least. The waves that close at every bond are exactly those whose zeros, the two just beyond the ends
counted with them, stand two, three or four bonds apart.

## Setting

The places are j = 1, …, N (the painters' page counts its sites from 0). The chain is H = (J/2) Σ_j (X_jX_{j+1} +
Y_jY_{j+1}) with J = 1. Light is Z-dephasing, γ(t)·(Z_jρZ_j − ρ) on every site. Its rate γ(t) ≥ 0 is the same at every
place, may change in time and is positive somewhere in the window. The start is (|vac⟩ + |ψ_k⟩)/√2 with

    ψ_k(j) = √(2/(N+1)) · sin(πkj/(N+1)),    energy E_k = 2 cos(πk/(N+1)).

One bond (b, b+1) is changed by δJ. In the space of one excitation that is δJ times the matrix V with a 1 at (b, b+1)
and at (b+1, b). Between two waves it has the entry V_mk = ψ_m(b) ψ_k(b+1) + ψ_m(b+1) ψ_k(b).

The wave is zero at the multiples of **d = (N+1)/gcd(k, N+1)**; 0 and N+1 are among them. These places are its *nodes*.
Write x_j and y_j for the expectation values of X_j and Y_j. At a node the lit half L_j = ½(x_j² + y_j²) is zero without
the change and grows only as δJ². A curve that is not there has no time to stretch, so the sums over painters run over
the places that are not nodes. Numbers, where they are given, are for γ = 0.05 and 0 ≤ t ≤ 20.

**The light is one common factor.** x_j and y_j are read from the cell |j⟩⟨vac|. Its two sides differ at one site, j.
On [the letter cube](../THE_ONE_SQUARE.md#7-the-cube-three-squares-at-once) k_Z counts such sites, so all these cells
lie at k_Z = 1. The hopping gives zero on the vacuum and moves them only among themselves, and the light takes the
same from each:

    L_j(t) = ½ |φ_j(t)|² e^{−Λ(t)},    Λ(t) = 4 ∫₀ᵗ γ,

where φ(t) is the wave of one excitation that starts as ψ_k and runs without any light. Without the change
|φ_j(t)|² stays ψ_k(j)², the *height* of the place, and the curves of all painters are one curve times that height.

**The first order.** Let g_j(t) be the gain of place j in proportion to its height, the derivative of |φ_j(t)|² by δJ at
δJ = 0, divided by ψ_k(j)². Fitting L_j(α_j t) to the changed curve by least squares over any window gives

    f_j = d ln α_j / dδJ = − ∫ g_j · tΛ′ e^{−2Λ} dt / ∫ (tΛ′)² e^{−2Λ} dt.                    (1)

A place that gains lingers, a place that loses hurries. The weight under the integral is the same for every painter. So
if the gains add up to zero at every time, the f_j add up to zero, whatever the window and the course of the light.

## The theorem

**If d is 2, 3 or 4, then Σ_j g_j(t) = 0 at every time and Σ_j f_j = 0, for every bond. For every other d there is a
bond with Σ_j f_j ≠ 0.**

### Why these close

*The heights.* ψ_k(j)² is 2/(N+1) times sin²(πk′j/d), with k′ = k/gcd(k, N+1) coprime to d. Off the nodes this sine
square is 1 for d = 2 and ¾ for d = 3. For d = 4 it is ½ at the odd places and 1 at the even ones.

*The total.* Σ_j |φ_j(t)|² = 1, changed bond or not ([F73](../ANALYTICAL_FORMULAS.md#f73)). So Σ_j ψ_k(j)² g_j = 0. For
d = 2 and d = 3 the height is one and the same number, it can be taken out, and the theorem is there.

*Odd against even.* For d = 4 the same is needed on the odd and on the even places separately. At first order

    φ(t) e^{iE_k t} = ψ_k + δJ Σ_m a_m(t) ψ_m,    a_m(t) = V_mk (e^{−iω_m t} − 1)/ω_m,    ω_m = E_m − E_k,       (2)

and a_k = −it V_kk. The chiral partner of ψ_k is ψ_k with its sign changed at every even place, ψ_{N+1−k}(j) =
(−1)^{j+1} ψ_k(j). So the weight on the odd places minus the weight on the even ones changes by Σ_j (−1)^{j+1} ·
2ψ_k(j) · δJ Re Σ_m a_m ψ_m(j) = 2δJ Re a_{N+1−k}. No bond mixes in the partner (for ψ_1 and ψ_N this is [the K
partnership as a selection
rule](../../hypotheses/HANDSHAKE_GEOMETRY.md#the-k-partnership-is-a-selection-rule-tier-1-derived)):

    V_{N+1−k, k} = ψ_{N+1−k}(b) ψ_k(b+1) + ψ_{N+1−k}(b+1) ψ_k(b) = ((−1)^{b+1} + (−1)^{b+2}) ψ_k(b) ψ_k(b+1) = 0.

Both totals stay as they are at first order, on each of them the height is one number, and the gains add up to zero. ∎

### Why no other does

Let d be 5 or more. Put w(j) = 1/ψ_k(j) off the nodes and w(j) = 0 at them, and W_m = Σ_j w(j) ψ_m(j). By (2) the gain is
g_j = 2 Re Σ_m a_m ψ_m(j)/ψ_k(j), where m = k drops out because a_k is imaginary. With (1) this gives

    Σ_j f_j = Σ_{m ≠ k} G_m V_mk W_m,    G_m = (2/ω_m) ∫ (1 − cos ω_m t) tΛ′ e^{−2Λ} dt / ∫ (tΛ′)² e^{−2Λ} dt.

No G_m is zero: the energies are all different, and the integrand is never negative and not zero throughout.

1. *Some W_m with m different from k and N+1−k is not zero.* Otherwise w would be a combination of ψ_k and its
   partner, w(j) = (A + (−1)^j B) ψ_k(j), and ψ_k² would take one value on the odd places off the nodes and one on the
   even ones. The heights at j = 1, …, ⌊d/2⌋ are all different. If d is odd, j and d − j stand equally high and one of
   them is odd and one even, so the odd places already show at least two heights. If d is even, it is at least 6, and
   the odd places 1 and 3 have different heights.
2. Let u = Σ G_m W_m ψ_m over those m. It is not zero, and at right angles to ψ_{N+1−k}. The partner itself drops out
   of Σ_j f_j, so the sum at the bond (b, b+1) is u(b) ψ_k(b+1) + u(b+1) ψ_k(b).
3. Suppose it were zero at every bond. With v(j) = (−1)^{j+1} u(j) this reads v(b) ψ_k(b+1) = v(b+1) ψ_k(b). So v is
   zero at the nodes, and between two of them it is a multiple of ψ_k.
4. *It is the same multiple everywhere.* ψ_k is odd about every node, and so is w. The functions with this property
   are fixed by their first d − 1 values; the d − 1 waves ψ_m with m a multiple of (N+1)/d have it, so they span these
   functions, and W_m = 0 for every other m. Hence u is odd about the nodes, and v too. That carries the multiple from
   each stretch to the next: v = Cψ_k.
5. Then u = Cψ_{N+1−k}, and u is at right angles to that wave. So u = 0, against step 1. ∎

## Which waves these are

d = 2 is the middle wave of an odd chain, k = (N+1)/2. d = 3 gives k = (N+1)/3 and its partner, d = 4 gives
k = (N+1)/4 and its partner. A chain has at most five of them, and none if N + 1 is divisible neither by 2 nor by 3.

| N | waves whose lit half closes at every bond |
|---|---|
| 2, 3 | all |
| 4, 6, 10, 12 | none |
| 5 | ψ_2, ψ_3, ψ_4 |
| 7 | ψ_2, ψ_4, ψ_6 |
| 8 | ψ_3, ψ_6 |
| 9 | ψ_5 |
| 11 | ψ_3, ψ_4, ψ_6, ψ_8, ψ_9 |

It is the distance of the nodes that counts, not the number of pieces. ψ_2 cuts nine places into two equal halves, but
its nodes are five bonds apart and the places between them stand at two heights, 1 : 2.6 : 2.6 : 1. Σ_j f_j is −0.42,
+0.83, −0.42 and 0 at the bonds from the end inwards.

**The wave of three times the number.** Since sin 3x = 3 sin x − 4 sin³x, at every place

    √(2/(N+1)) · sin(3πkj/(N+1)) = (3 − 2(N+1) ψ_k(j)²) ψ_k(j).

Up to a sign the left side is zero or one of the N waves again; call it ψ_{3k}. So off its nodes ψ_k has one height on
the odd and one on the even places exactly where ψ_{3k} is no new wave: it is ψ_k itself for d = 2, zero for d = 3 and
the partner for d = 4. For these waves no bond has an entry between ψ_k and ψ_{3k}: for d = 2 that is V_kk, and of two
neighbours one is a node; for d = 3 there is no such wave; for d = 4 it is the partner's zero. For every other wave
some bond has one, by steps 3 to 5 with u = ψ_{3k}. [Which bond answers
most](../../experiments/dynamics/WHICH_BOND_ANSWERS_MOST.md#5-the-rule-in-weak-light) meets the same entry from
another side, in the beats that weak light gives the purity.

How the weight moves in ψ_2 of seven places, bond (2, 3), at t = 3: the change of |φ_j|² per unit of δJ, measured by
the height of the highest place and read from the evolved density matrix of the whole chain:

| place | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| weight gained | −0.58 | −0.85 | −0.37 | 0 | +1.10 | +0.85 | −0.15 |

Places 2 and 6 cancel, and 1, 3, 5 and 7 cancel.

## What it needs, and what it does not say

- **Which change.** For d = 2 and 3 only the total was used, so every change of the Hamiltonian that keeps the number
  of excitations closes: an energy added at one place, a new bond between any two. For d = 4 the gains add up to zero
  at every time exactly when the change V has no entry between ψ_k and its partner. A new bond of real strength
  between an odd and an even place has none. An energy added at a place has one, unless the place is a node.
- **Which light.** It may rise, fall or flicker, as long as it is the same at every place that is not a node. On the
  nodes any light will do: ψ_k and its partner are zero there, so both remain eigenwaves and both totals still stay.
  With twice the light on the first of seven places ψ_2 and ψ_4 no longer close.
- **How small.** It is a statement about the first order. At δJ = ±0.1 the sums of ln α_j for ψ_2 and ψ_4 of seven
  places lie between 0.02 and 0.10, positive on both sides, and at ±0.05 they are about a quarter of that.
- **Not only the chain.** The argument works for every eigenwave that stands at one height. And it works for every real
  one with one height on each of two sides, if all bonds run between the sides, all with real strength, and no place has
  an energy of its own. The uniform wave on a ring of six is of the first kind, the top wave of a star with four leaves
  of the second (½ in the middle, ⅛ on each leaf).
- **The shadow is another matter.** In ½z² the light and the hopping mix, and nothing here speaks about it. The middle
  wave ψ_4 of seven shows how far apart the two are. Its lit half closes at every bond, and at the end bond its whole
  purity, summed over all seven places, has the largest first order of the seven waves, 2.1. So this page does not
  explain why the whole sum stays small for other waves at some bonds. The 2.1 is for light that is there at once. In
  the limit of weak light that comes up slowly the shadow does join in, for the same waves: [the whole canvas in slow
  light](PROOF_PTF_SLOW_LIGHT_CLOSURE.md). In weak light that is there at once it does so when [a small change is
  large against it](PROOF_PTF_CHANGE_AGAINST_LIGHT.md). Both are for a window that grows as 1/γ.
