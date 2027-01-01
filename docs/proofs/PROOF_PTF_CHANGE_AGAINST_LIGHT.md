# When a small change is large against weak light, the painters follow the slow fall alone

**Date**: 2027-01-01 · **Status**: proven for every N, for the uniform XY chain with equal Z-dephasing that is there at
once and steady, the starts (|vac⟩ + |ψ_k⟩)/√2, one changed bond and a window fixed in s = 4γt, in this order of limits:
first the light and the change go to zero with their ratio held, then the ratio grows. What the first limit gives is
derived by averaging over the swings and checked at N = 7 against the chain evolved and fitted
**Authors:** Thomas Wicht, Claude (Opus 5.6)
**Script**: [`ptf_change_against_light.py`](../../simulations/ptf_change_against_light.py)

<!-- STAGE 0 SWEEP RECORD
hypotheses/PERSPECTIVAL_TIME_FIELD.md, Section 2.1 (the sums at a change of 0.1 and their course with the light), "The first-order coefficient" and "Open questions"; review/EQ014_FINDINGS.md (the sum per change at 0.1, 0.01 and 0.001)
docs/proofs/PROOF_PTF_SLOW_LIGHT_CLOSURE.md: the slow fall, its first orders, the tempos, "the change has to be small against γ"; docs/proofs/PROOF_PTF_LIT_HALF_CLOSURE.md: which waves
experiments/dynamics/WHICH_BOND_ANSWERS_MOST.md §5: beats, swing and tempo of ψ_1
simulations/results/pi_pair_closure_investigation/FINDINGS.md: ψ_1 of three, a wave of this page, scanned in the change at one light
compute/RCPsiSquared.Diagnostics/Foundation/Symphony.cs (tempo certification), its plan docs/superpowers/plans/2026-06-12-symphony-clock-movement.md and compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs, the clock movement: sums stay when the change is scaled along with coupling and light
docs/CAUGHT_ERRORS.md, entry of 2027-01-01 on the painters' closure: ψ_1 leaves its first order between 0.05 and 0.1
experiments/dynamics/THE_CRACKED_BELL.md with compute/MirrorWorld/Warble.cs, and hypotheses/HANDSHAKE_GEOMETRY.md: a split by a changed bond against the light, on a ring and for resolution
Adjacent: the cracked bell and the tempos of the slow-light page do not cite each other. Not joined: the jump of site 3 in PERSPECTIVAL_TIME_FIELD.md at a light of 0.0125; (1) taken on that window has one valley
Searched, nothing on this ratio for the painters: docs/GLOSSARY.md, docs/ANALYTICAL_FORMULAS.md, simulations/framework/ with confirmations.py, the Claim graph in compute/RCPsiSquared.Core/, the rest of compute/RCPsiSquared.Diagnostics/ and of compute/MirrorWorld, recovered/, reflections/, the rest of docs/superpowers/, docs/outbound/
-->

## What this is about

Painters sit along a chain, one at each place, and each paints the purity of her own place. When a bond is changed a
little, some hurry and some linger. In weak light that comes up slowly the hurrying and the lingering cancel, [for some
waves and at every bond](PROOF_PTF_SLOW_LIGHT_CLOSURE.md). Each painter then has nothing but a slow fall on her canvas.
Where the wave stands equally high the canvases are the same, and the changed bond gives to one of these places what it
takes from the others.

Light that is there at once strikes the chain, and a beat lies over the fall. A changed bond makes the beat faster or
slower, and every painter who hears it is drawn the same way. That does not cancel.

So it is for a change that is small even against the light. What if it is not?

Each painter has one stretching of time. The beat asks for one, the slow fall for another. What she misses by not
following the fall grows with the change. What she misses by not following the beat grows with the change too, but never
far beyond the size of the beat itself, and the beat is as large as the light.

- **A change small against the light.** She minds both.
- **A change large against the light.** She lets the beat go and follows the slow fall alone.

So when the change grows against the light, the hurrying and the lingering, measured against the change, in the end
cancel again, for the same waves and at every bond. It does not go there straight. The change itself has to stay very
small against the strength of the bonds, and the painters have to paint until a fixed amount of light has fallen, so
longer in weaker light.

On [the painters' own page](../../hypotheses/PERSPECTIVAL_TIME_FIELD.md) the change is 0.1 in light of 0.05. That is
twice the light, neither small against it nor large. Three waves have small sums there when the bond at the end is
changed, and one of them is a wave for which the slow falls cancel.

## Setting

As on [the page before](PROOF_PTF_SLOW_LIGHT_CLOSURE.md#setting): the uniform XY chain with J = 1, places j = 1, …, N,
the start (|vac⟩ + |ψ_k⟩)/√2, the waves ψ_m with the energies E_m = 2 cos(πm/(N+1)), and Z-dephasing with the same rate
at every place. The *height* of place j is ψ_k(j)², not a height on the letter cube, and the *nodes* are the places
where ψ_k is zero. Here the rate γ is steady from the first moment on. One bond is changed by δJ, V is its matrix, and

    x = δJ/γ.

Time is counted in s = 4γt, and the window is a fixed stretch of s, from 0 on. α_j is the factor on the clock of
painter j that fits her old curve to the new one best over the whole window. It is found by a search over a range that
holds 1 and stays away from 0 and ∞, not by a slope. We ask for

    u_j = ln α_j / δJ.

**The limit.** γ goes to zero and x stays what it is, so δJ goes to zero too. Then the curve of place j has two parts,
and a smooth remainder of the size of γ that is alike in both chains and drops out.

- *The slow fall* p_j(s), as if there were no beats. The changed bond adds δJ·D_j(s) to it, and a stretching of time by
  1 + u·δJ adds δJ·u·w_j(s), w_j = s·dp_j/ds. What fits it best is the first order f_j° = ∫D_j w_j ds/∫w_j² ds of [the
  page before, (2) and (3)](PROOF_PTF_SLOW_LIGHT_CLOSURE.md#setting), taken with the steady light.
- *The beats.* The light that is suddenly there strikes coherences between the waves, of the size of γ, and they swing
  with the frequencies ω = E_a − E_b > 0. On the canvas of painter j that is the real part of γ·B(s) e^{−iωt}, and in the
  changed chain that of γ·B′(s) e^{−iωt}. B′ differs from B because the frequencies have moved by amounts of the size of
  δJ, and over the long time t = s/(4γ) that makes phases of the size of x·s/4. Besides, the start is no longer a wave of
  the chain. What is left of it on the other waves swings too, and where that has the frequency of a beat it adds the
  real part of δJ·C(s) e^{−iωt}. That is the *swing* of [Which bond answers
  most](../../experiments/dynamics/WHICH_BOND_ANSWERS_MOST.md#5-the-rule-in-weak-light).

A fixed factor a other than 1 is never the best in the limit: the misfit goes to ∫(p_j(as) − p_j(s))² ds, and that is
zero only for a = 1, since p_j falls at the start (shown below). At α = 1 the misfit is of the size of δJ², and near
1 it grows with the square of the distance, because ∫w_j² ds is not zero (also below). So the best factor is no farther
from 1 than a multiple of δJ, and u_j stays bounded.

A stretching by 1 + u·δJ turns the old beat by the phase ωuxs/4. Different frequencies do not meet over the window, nor
does a beat meet the slow fall. So the misfit of place j, divided by δJ², goes to

    M_j(u) = ∫ (u w_j − D_j)² ds + ½ Σ_ω ∫ | B′/x + C − (B/x) e^{−iωuxs/4} |² ds,                (1)

up to a part in which u does not occur, and u_j is the place of its smallest value, or one of them if there are two.
(1) is the same for x and −x: B′/x and C turn into their conjugates, and B/x, which is imaginary, does too.

## The theorem

**In this limit, when x grows, u_j goes to f_j° at every place, for every wave ψ_k and every bond, and Σ_j ln α_j/δJ
goes to Σ_j f_j°. Let d be the number of bonds between two neighbouring zeros of ψ_k, the two zeros just beyond the ends
counted with them. For d = 2, 3 and 4 the sum goes to zero at every bond: at every node by itself, and over the places
of one height.**

*Proof.* Write W_j = ∫w_j² ds and multiply out (1). Up to terms without u it is

    W_j (u − f_j°)² − r_j(u),    r_j(u) = Re Σ_ω ∫ (B′/x + C)* (B/x) e^{−iωuxs/4} ds,

and whatever u is, |r_j(u)| ≤ R_j = Σ_ω ∫ |B′/x + C| |B|/x ds. At the best u the first expression is not larger than at
f_j°, so

    |u_j − f_j°| ≤ √(2R_j/W_j).                                                                  (2)

*B, B′ and C are bounded, whatever x is.* They are struck at the start. From then on the light takes each coherence at
one rate and leaves the part that lies in the cells |j⟩⟨j|, at k_Z = 0 on [the letter
cube](../THE_ONE_SQUARE.md#7-the-cube-three-squares-at-once), where it has no price. That part is never larger than the
whole, so the squares of the beats of one frequency, taken together, do not grow. The moved frequencies only turn them.
So R_j falls at least like 1/x, and like 1/x² where there is no swing.

*W_j is not zero*, because every p_j falls at the start. Its slope there is N/(N+1)·(1 − h)(h − 1/N) − h/2 with h =
ψ_k(j)² ≤ 2/(N+1). For h = 0 that is −1/(N+1), and otherwise it is negative because h − 1/N is smaller than h/2.

Hence u_j → f_j°. For d = 2, 3 and 4 the f_j° cancel as stated, by [the theorem of the page
before](PROOF_PTF_SLOW_LIGHT_CLOSURE.md#the-theorem). ∎

Where there is no swing, (2) says |u_j − f_j°| ≤ K/x. Over the window to s = 4, and over all places and bonds, K is 7.1
for ψ_2 of seven and 7.6 for ψ_4. Among the waves with d = 2, 3 and 4 a swing meets a beat [only for d = 4 and N + 1 a
multiple of 12](PROOF_PTF_SLOW_LIGHT_CLOSURE.md#what-the-beats-leave-in-light-that-is-there-at-once), as far as N = 60;
where it is heard (2) falls like 1/√x.

For small x the phases in (1) are small. Where there is no swing, its smallest value then lies at the average of the slow
fall and the beats' own shifts δω/ω, (10) of the page before. Where there is one, as for ψ_1 and ψ_3 of seven, the swing
joins the average.

## Between the two

Σ_j ln α_j/δJ for seven places, window to s = 4, from (1). The bonds are counted from the end, the other three are their
mirror images, and ψ_5 to ψ_7 are as ψ_3 to ψ_1. The last column is Σ_j f_j°.

| wave | bond | x = ¼ | 1 | 2 | 4 | 8 | 16 | slow fall |
|---|---|---|---|---|---|---|---|---|
| ψ_1 | 1 | 0.91 | 0.85 | 0.58 | −0.18 | −0.37 | −1.74 | −1.61 |
| | 2 | 1.26 | 1.07 | 0.44 | 0.53 | −0.88 | −0.91 | −0.91 |
| | 3 | −1.01 | −0.87 | 0.02 | 2.91 | 2.65 | 2.54 | 2.51 |
| ψ_2 | 1 | 0.11 | 0.03 | 0.02 | 0.05 | 0.00 | −0.11 | 0 |
| | 2 | 0.53 | 0.48 | −0.05 | 0.08 | 0.06 | 0.03 | 0 |
| | 3 | 0.41 | 0.30 | −0.03 | 0.05 | 0.04 | 0.02 | 0 |
| ψ_3 | 1 | 0.21 | 0.09 | −0.19 | −0.02 | 0.05 | 0.05 | 0.02 |
| | 2 | −0.23 | −0.23 | −0.21 | 0.98 | 0.95 | 0.93 | 0.91 |
| | 3 | 1.18 | 1.14 | −0.54 | −0.75 | −0.88 | −0.92 | −0.93 |
| ψ_4 | 1 | 0.80 | −0.98 | −0.72 | −0.40 | −0.07 | 0.02 | 0 |
| | 2 | 0.25 | 1.30 | 0.91 | 0.62 | 0.08 | −0.01 | 0 |
| | 3 | 0.58 | 0.12 | −0.16 | 0.06 | 0.05 | 0.02 | 0 |

For ψ_1 at bond 1, ψ_2 at bond 2 and ψ_4 at bond 1 the chain was also evolved at γ = 0.0005, and every painter's α was
searched for at +δJ and at −δJ. Half the difference of the two ln α, divided by δJ, agrees with (1) within 0.01 for all
seven painters at each of the six x. The value at +δJ alone, or at −δJ alone, is farther off, at x = 16 by up to 0.11.

The way from one end to the other is not smooth. (1) can have several valleys, and when another one becomes the deepest,
a painter jumps: for ψ_1 and bond 1 the one at place 4 goes from −0.05 to −1.55 between x = 8.5 and 9. And for the
middle wave it gets longer with the chain. At x = 10 its largest sum over the bonds is 0.006, 0.016, 0.040, 0.097 and
0.254 for N = 3, 5, 7, 9 and 11.

## The three waves of the painters' page

There N is 7, γ = 0.05, the window t ≤ 20, which is s = 4, and δJ = ±0.1. So x is 2, and the sums for the end bond lie
within 0.05 of zero for ψ_1, ψ_2 and ψ_3. This light is not weak enough and the change not small enough for (1) to give
the numbers. So here they are from the chain evolved in that light: half the difference of the sums of ln α_j at +δJ and
−δJ, divided by δJ, and in the last column the *even part* at 0.1, half the sum of the two and not divided by δJ.

| wave, bond | δJ = 0.01 | 0.05 | 0.1 | 0.15 | even part at 0.1 |
|---|---|---|---|---|---|
| ψ_1, 1 | 0.97 | 0.87 | 0.26 | −0.10 | 0.022 |
| ψ_2, 1 | 0.04 | −0.14 | −0.20 | −0.27 | 0.021 |
| ψ_3, 1 | 0.35 | 0.16 | −0.24 | 0.02 | 0.026 |
| ψ_1, 3 | −1.02 | −0.59 | −0.44 | 2.77 | 0.040 |
| ψ_2, 3 | 0.43 | −0.22 | 0.05 | 0.29 | 0.209 |
| ψ_3, 3 | 1.14 | 1.26 | −0.74 | −0.83 | 0.185 |

- **ψ_1 at the end bond** is on its way from plus to minus, and 0.1 is not far from where it passes through zero. Nothing
  we know holds it there. In the limit it goes on to −1.61.
- **ψ_2** has d = 4. In the limit its sum goes to zero.
- **ψ_3** has d = 8, and the slow falls need not cancel. In the limit its sum at the end bond goes to 0.02, and why that
  is so small we do not know.

So the three small sums have no common reason here either. At the third bond the sums of ψ_2 and ψ_3 reach 0.2 on the
painters' page, and there most of it is the even part, 0.209 and 0.185 against 0.005 and 0.074. It has no place in the
limit, where +δJ and −δJ give the same u_j. At 0.1 it is positive for ψ_1 to ψ_4 at all three bonds. We do not know why.

## What it does not say

- **How small is small.** The change has to be small against J, and 0.1 is not small enough: there the even part is often
  larger than the part this page speaks of. The proof takes the light and the change to zero together. A change that
  stays while the light alone goes to zero is not covered by it. Computed at N = 7 and the end bond, with δJ = 0.02 in
  light of 0.0002, half the difference of +δJ and −δJ lies within 0.01 of the slow fall at every place, for ψ_1 and ψ_4.
- **How large is large.** (2) is a bound. Where the jumps lie, this page does not say.
- **Other light.** Strong light is not covered, nor is light that changes in time.
- **Other waves.** For them the sum goes to that of the slow fall. Up to N = 12, over the window to s = 4, each of them
  has a bond where that is [at least 0.28](PROOF_PTF_SLOW_LIGHT_CLOSURE.md#with-the-excitation-evolved).
