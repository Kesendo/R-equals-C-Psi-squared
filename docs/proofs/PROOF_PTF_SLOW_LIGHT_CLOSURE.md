# In weak light that comes up slowly, the whole canvas closes for the waves whose lit half does

**Date**: 2027-01-01 · **Status**: proven for every N in the limit of weak light without beats, for the uniform XY
chain with equal Z-dephasing and the starts (|vac⟩ + |ψ_k⟩)/√2, at first order in the change of one bond; that slowly
rising light goes to this limit is checked at N = 7. That no other wave closes is computed up to N = 12, not proven
**Authors:** Thomas Wicht, Claude (Opus 5.6)
**Script**: [`ptf_slow_light_closure.py`](../../simulations/ptf_slow_light_closure.py)

<!-- STAGE 0 SWEEP RECORD
The matrix A: docs/ANALYTICAL_FORMULAS.md F143 (index the modes), docs/proofs/PROOF_R90_FROZEN_DIVISOR.md Lemma 5 (index the sites), docs/proofs/PROOF_WEIGHT1_DEGENERACY.md, "The count at p = 1, every N" (its eigenvalues as decay rates), compute/RCPsiSquared.Core/BlockSpectrum/FrozenDivisorClaim.cs (R90 typed), docs/proofs/PROOF_N11_COMPRESSED_DENSITY.md (any rates balanced about the middle)
Typed: compute/RCPsiSquared.Diagnostics/Foundation/SeedRungGramClaim.cs with SeedRungGramWitness.cs (A for any bonds, not its first order), CompressedDensityLocusClaim.cs, StoneSurvivorClosureClaim.cs (a start without beats whose sum follows a rate); compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs, the survivor's closure
experiments/dynamics/WHICH_BOND_ANSWERS_MOST.md §5: the slow fall, the beats, swing and tempo of ψ_1 in weak light, the table with later and rising light, the sum over all bonds without beats
hypotheses/PERSPECTIVAL_TIME_FIELD.md, "The first-order coefficient" and "Open questions" (ψ_4 in light that rises over 3 to 8), simulations/ptf_shifts_and_closure.py, simulations/framework/workflows/ptf.py (the fit of α); review/EQ014_FINDINGS.md: the sum is no law in light at once
docs/proofs/PROOF_PTF_LIT_HALF_CLOSURE.md: the same waves, the lit half; docs/proofs/PROOF_PTF_CHIRAL_MIRROR_RATE_LAW.md: ψ_k and its partner have the same sum
F77 (the sum of the squared heights, two values for the middle wave), compute/MirrorWorld/Formulas.cs (its closed forms), review/EMERGING_QUESTIONS.md, EQ-014, "Building block 3" (the change of that sum under a bond, not zero in general; it is zero for these waves)
docs/proofs/PROOF_DEPHASING_FRONT_RENEWAL.md (F126), compute/MirrorWorld/Renewal.cs: the same block at any strength of light
docs/CAUGHT_ERRORS.md, entries of 2026-12-31 (beats told as lasting, a rise over 4 told too widely) and 2027-01-01 (free light on the nodes)
Adjacent: F77 and F143 (the squared heights are the diagonal of its matrix) do not cite each other
Searched, nothing on a closure without beats: docs/GLOSSARY.md, the rest of the Claim graph in compute/RCPsiSquared.Core/, the rest of simulations/framework/ with confirmations.py, the rest of compute/MirrorWorld, recovered/, reflections/
-->

## What this is about

Painters sit along a chain, one at each place, and each paints the purity of her own place. When a bond is changed a
little, some hurry and some linger. [The page before this one](PROOF_PTF_LIT_HALF_CLOSURE.md) asks when the hurrying and
the lingering cancel, and answers it for the lit half of the canvas: for the waves whose zeros, the two just beyond the
ends counted with them, stand two, three or four bonds apart. For the whole canvas, shadow included, that is in general
not so when the light is there at once.

When the light is weak and comes up slowly it is so, for the same waves. Light that is there at once strikes the chain
like a bell: the weight of the excitation begins to beat between the places, and every painter paints the beats along
with the rest. Light that is weak and comes up slowly leaves no beats. Then the lit half fades, at the same pace
everywhere, and in the shadow the weight levels out: high places lose, low ones gain.

    ψ_2 of seven     ◐  ●  ◐  ○  ◐  ●  ◐        ●  high, ◐  half as high, ○  zero

How that goes at a place depends on nothing but how high the wave stands there. So the painters at places 2 and 6 paint
the same picture, and so do those at 1, 3, 5 and 7. Place 4 is empty at first and fills up. The changed bond gives to
one place of a group what it takes from the others of the same group, and it does nothing at place 4. Equal pictures and
a change that adds up to zero: the hurrying and the lingering cancel, group by group.

## Setting

As on [the page before](PROOF_PTF_LIT_HALF_CLOSURE.md#setting): the uniform XY chain with J = 1, places j = 1, …, N,
Z-dephasing with the same rate γ(t) ≥ 0 at every place, positive somewhere in the window, the start (|vac⟩ + |ψ_k⟩)/√2,
and the waves

    ψ_m(j) = √(2/(N+1)) · sin(πmj/(N+1)),    E_m = 2 cos(πm/(N+1)),    h_m(j) = ψ_m(j)².

h_m(j) is the *height* of wave m at place j, its weight there and not a height on the cube. The *nodes* are the places
where ψ_k is zero, d = (N+1)/gcd(k, N+1) bonds apart. Write s(t) = 4∫₀ᵗγ for the light that has fallen so far (Λ on the
page before), n_j for the weight of the one excitation at place j, φ for the wave that runs without light. The purity of
place j is

    P_j = ½ + ½(1 − n_j)² + ½ |φ_j|² e^{−s},                                                    (1)

the shadow and the lit half. Here every painter is counted, those at the nodes too: their lit half is empty, but the
shadow is not.

**Weak light without beats.** The light takes the coherence between two places and leaves the weight at each place as it
is: on [the letter cube](../THE_ONE_SQUARE.md#7-the-cube-three-squares-at-once) the cells |j⟩⟨j| lie at k_Z = 0, where
there is no price, and the cells |a⟩⟨b| at k_Z = 2, where the light takes its share. Weight moves from place to place
only by way of k_Z = 2. Written in the waves ψ_m, the excitation has weights p_m and coherences that turn with
E_a − E_b. Let γ come up from zero, stay small against these differences and change slowly against them, and let the
window, measured in s, stay what it is, so that it reaches over many of their swings. Then the coherences average out
and only the p_m go on. In s the light alone gives dρ/ds = −ρ + diag ρ, so dp_m/ds = −p_m + h_m · n, and with n =
Σ_m p_m h_m

    dn/ds = −n + A n,    A = Σ_m h_m h_mᵀ.                                                      (2)

[Which bond answers most](../../experiments/dynamics/WHICH_BOND_ANSWERS_MOST.md#5-the-rule-in-weak-light) takes ψ_1
through weak light that is there at once, with its slow fall and its beats. Every first order below is the one of this
limit: the changed chain has its own waves, its own heights and its own A, and the start has all its weight on the
changed ψ_k. What is left of ψ_k on the other waves is a coherence that swings; against a slow w_j in (3) it counts for
nothing.

With light that is there at once it is different, however weak it is. The coherences it drives are small, of the size of
γ, but they swing at their own pace, and so their slope is of the size of γ too, like the slope of the slow fall. A
painter's clock is read from slopes. So these beats stay in the sum when γ goes to zero.

**The first order.** α_j is the factor on the clock of painter j that fits her old curve to the new one. Let
w_j = t · dP_j/dt be what a painter's canvas does when her clock is stretched, and D_j the first order of P_j by the
change δJ·V of the chain, V the matrix of one bond as on the page before. By least squares over the window

    f_j = d ln α_j / dδJ = ∫ D_j w_j dt / ∫ w_j² dt.                                            (3)

## The theorem

**Let d be 2, 3 or 4. In weak light without beats, and for any bond: f_j = 0 at every node, and over the places of one
height the f_j add up to zero. So Σ_j f_j = 0 over all N places, for every window in s.**

### 1. Places of one height paint one picture

For the heights themselves ([F143](../ANALYTICAL_FORMULAS.md#f143), wave against wave; place against place it is Lemma 5
of [the R90 proof](PROOF_R90_FROZEN_DIVISOR.md))

    h_m · h_l = (1 + ½δ_{m,l} + ½δ_{m,N+1−l}) / (N+1),    A = (𝟏𝟏ᵀ + ½(1 + R)) / (N+1),                 (4)

with δ_{m,l} = 1 for m = l and 0 otherwise, 𝟏 the vector of ones and R the mirror of the chain; the two are one
statement, since h_m(j) = h_j(m). Hence A𝟏 = 𝟏, and A v = (Σ_j v_j · 𝟏 + v)/(N+1) for every v that is the same on both
sides of the middle. The heights h_k are, and Σ_j h_k(j) = 1, so

    n(s) = 1/N + (h_k − 1/N) e^{−Ns/(N+1)}.                                                     (5)

With |φ_j|² = h_k(j), everything in (1) depends on the place through h_k(j) alone. So w_j is the same function of time
at all places of one height. This holds for every k.

Among the places of one height, Σ f_j is then the integral of w times Σ D_j, over one and the same ∫w². Writing δ for
the first order in the change, D_j = −(1 − n_j) δn_j + ½ e^{−s} δh_k(j), and n_j is one number on the group too. What
has to be shown is that Σ δh_k(j) and Σ δn_j are zero over each group, and that both are zero at each node.

### 2. The change of the start

δh_k = 2ψ_k δψ_k is zero at the nodes. Over the other places it adds up to zero because Σ_j h_k(j) = 1 stays. For d = 2
and 3 these are all of one height. For d = 4 there are [two heights](PROOF_PTF_LIT_HALF_CLOSURE.md#why-these-close), one
on the odd places and one on the even ones. A bond joins an odd place to an even one. Whatever its strength, changing
the sign at every even place turns a wave of energy E into one of energy −E, at right angles to it if E ≠ 0. So each
wave with E ≠ 0 has half its weight on the odd places, and the wave with E = 0, which an odd chain has, has all of it
there. Both stay so when the bond is changed.

The same holds for the partner ψ_{N+1−k}: it has the same heights and the same nodes.

### 3. The change of the levelling

From (2), with δn = δh_k at the start,

    dδn/ds = −δn + A δn + δA n.                                                                 (6)

Σ_j δn_j = 0 at all times, since the weight of the excitation stays 1. A group G of one height is its own mirror image,
so by (4) the sum over G of A δn is that of δn divided by N+1. At a node j it is ½(δn_j + δn_{N+1−j})/(N+1). So if δA n
adds up to zero over G, and is zero at the nodes, then δn, which starts with these sums at zero, keeps them there.

*Ones are not changed.* At each place the heights of all waves add up to 1, Σ_m h_m = 𝟏, and over the places each h_m
adds up to 1, for the changed chain too. So Σ_m δh_m = 0, 𝟏·δh_m = 0 and δA 𝟏 = 0. By (5) only δA h_k is left:

    δA h_k = Σ_m δh_m (h_m · h_k) + Σ_m h_m (δh_m · h_k).                                       (7)

*The first sum.* By (4) and Σ_m δh_m = 0 it is ½(δh_k + δh_{N+1−k})/(N+1), and step 2 settles it.

*The second sum: only the nodes are left.* Write 𝟏_node for the vector with ones at the nodes and zeros elsewhere, and
𝟏_even, 𝟏_G likewise. h_k is a multiple of 𝟏 − 𝟏_node for d = 2 and 3, and of 𝟏 + 𝟏_even − 2·𝟏_node for d = 4. Now
𝟏·δh_m = 0, and 𝟏_even·δh_m = 0 by step 2. So up to a factor the second sum is

    Σ_m h_m (δh_m · 𝟏_node).                                                                    (8)

*The nodes see a short chain.* Put g = (N+1)/d. At the node rd, r = 1, …, g − 1, the wave ψ_m is √(2/(N+1)) sin(πmr/g):
on the nodes the waves look like those of a chain of g − 1 places. Call m and l of one family if l = ±m modulo g. On the
nodes the waves of a family have the same heights (their signs may differ from node to node), waves of different
families are at right angles, and the family of the multiples of g is zero. With V_lm the entry of the change between
two waves, the first order of a wave is δψ_m = Σ_{l≠m} C_lm ψ_l, C_lm = V_lm/(E_m − E_l). Write (ψ_l · ψ_m)_node for the
product taken over the nodes only. Then

    δh_m · 𝟏_node = 2 Σ_{l ≠ m in the family of m} Re C_lm · (ψ_l · ψ_m)_node.

Re C changes its sign when l and m are exchanged, (ψ_l · ψ_m)_node does not. So over each family

    Σ_{m in the family} δh_m · 𝟏_node = 0.                                                      (9)

*At a node* h_m(j) is the same for all m of a family. So (8) is zero there, family by family.

*Over a group of one height* (8) becomes Σ_m (𝟏_G · h_m)(δh_m · 𝟏_node). The weight of ψ_m on the nodes, 𝟏_node · h_m,
is 1/d, or 0 for the family of the multiples of g. For d = 2 and 3 the group is everything off the nodes, its weight 1 −
𝟏_node · h_m is one number on each family, and (9) gives zero. For d = 4 the group of the odd places has the weight ½ in
every wave but the middle one. The middle wave is zero at all even places, the nodes among them, so δh_m · 𝟏_node = 0
for it. With ½ for all the others the sum is zero by (9). The even places off the nodes are what remains of 𝟏 when the
odd places and the nodes are taken away, and for all three the sum is zero. ∎

## With the excitation evolved

N = 7, Σ_j f_j over all seven places, for the bond at the end, the second and the third, read until s = 4. *Slowly*
means that the light rises from zero to γ over the time 1/(2γ), as 3x² − 2x³, and then stays:

| start | γ | light at once | light slowly |
|---|---|---|---|
| ψ_2 | 0.02 | 0.11, 0.50, 0.43 | 0.002, −0.005, 0.000 |
| ψ_2 | 0.005 | 0.12, 0.53, 0.41 | 0.000, 0.000, 0.000 |
| ψ_4 | 0.02 | 0.91, 0.15, 0.61 | −0.003, 0.001, −0.001 |
| ψ_4 | 0.005 | 0.79, 0.27, 0.60 | 0.000, 0.000, 0.000 |
| ψ_1 | 0.005 | 0.91, 1.27, −1.02 | −0.709, −0.363, 1.072 |

For ψ_1 the limit (2), taken along the same rise, gives −0.707, −0.362 and 1.070. Place by place, for these three waves,
the largest distance from the limit is about 0.04 at γ = 0.02 and 0.004 at γ = 0.005.

One by one the painters are far from still. For ψ_4 and the bond at the end the limit gives −5.35, 0, 2.05, 0, 2.05, 0
and 1.24, if s grows evenly in time up to 4.

Taken in the same way, every other wave up to N = 12 has a bond where the sum in the limit is at least 0.28. And up to
N = 16 every other wave has a bond that feeds a node or a group of one height, δA h_k in step 3, so the reason given
here is not there.

## What the beats leave in light that is there at once

Let the light now be there at once, weak and steady. The beats come back, each with its own frequency ω = E_a − E_b. A
changed bond shifts that frequency by δω. Over the long time weak light takes, the shift adds up, and the beat does just
what it would do on a faster clock: it answers with δω/ω. Which bond answers most calls this the *tempo*. In (3)
different frequencies do not meet. So what a painter reads is an average, each part with its share in ∫w_j²:

    f_j = (1 − Σ_ω b_j(ω)) f_j° + Σ_ω b_j(ω) δω/ω,                                              (10)

f_j° the value without beats, b_j(ω) the share of the beat ω. The tempos of a changed bond have no reason to add up to
zero, and they do not. At N = 7 the three bonds get from (10)

| start | (10) | evolved, γ = 0.002 |
|---|---|---|
| ψ_2 | 0.115, 0.528, 0.413 | 0.115, 0.528, 0.413 |
| ψ_4 | 0.827, 0.231, 0.596 | 0.824, 0.234, 0.596 |

and place by place the two agree within 0.003. At N = 7 the beats together have the same share at places of one height
off the nodes, and at the nodes f_j° is zero, so the f_j° still cancel and the whole sum is made of tempos. It is not so
at every N: for ψ_3 of five the slow fall leaves −0.21 and 0.21 of the sums at the first two bonds.

A wave can hear one thing more of a bond, the *swing*: an entry of V that turns with the frequency of a beat. The entry
with ψ_{3k} is one, and the waves of this page are [the ones for which no bond has
it](PROOF_PTF_LIT_HALF_CLOSURE.md#which-waves-these-are). Among them, up to N = 60, only those with d = 4 and N + 1 a
multiple of 12 hear another, the entry with the middle wave, and there not all pairs of waves that beat with one
frequency shift alike. (10) is not written for these.

## What it needs, and what it does not say

- **Which change.** For d = 2 and 3 no step used that V is a bond: every change of the Hamiltonian that keeps the number
  of excitations will do, an energy at one place or a hop between any two. For d = 4 it is enough that the entry of V
  between ψ_k and its partner has no real part. Hops between odd and even places have none, nor has an energy at a node.
  An energy at place 2 of seven has one, and ψ_2 does not close under it. (Step 2 needs the entry for δh_k. In the
  second sum of (7), where 𝟏_even·δh_m stands for every wave, m and its partner cancel: h_m is the same for both, and
  Re C changes its sign.)
- **Which light.** Weak, coming up from zero, slowly changing, and the same at every place. Its course between does not
  matter, nor does the window, as long as it reaches over many swings. Light that starts at half its strength and rises
  slowly from there will not do: the sums for ψ_2 and ψ_4 of seven then do not go to zero with γ. At the nodes any light
  seems to do, as it does for the lit half: with other light there the sums for ψ_2 and ψ_4 of seven still go to zero.
  That is computed, not proven. With twice the light on the first place they do not.
- **How small.** It is the first order in the change of the bond. In light that is there at once the shift of a beat
  adds up over a time of the order 1/γ, so in (10) the change has to be small against γ. When it is large against
  γ and still small against J the painters follow the slow fall alone, and for the waves of this page the sum, measured
  against the change, goes to zero there too: [the next page](PROOF_PTF_CHANGE_AGAINST_LIGHT.md).
- **The other waves.** For some of them the whole sum is small at some bonds in light that is there at once. Why, this
  page does not say.
