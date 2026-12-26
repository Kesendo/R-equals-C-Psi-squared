# What a Running Chain Pays for Light That Lasts: it listens at its own frequencies

**Date:** 2026-12-26
**Authors:** Thomas Wicht, Claude (Opus 5.6)
**Status:** Two formulas, derived here to second order in small random phases, for the volume and for the string of [the light meter page](THE_LIGHT_METER_OF_A_RUNNING_CHAIN.md). Both are checked against averages worked out without drawing, for light that changes from step to step and is shared between seats, with the gap closing as it must. Both are also held against averages over many runs with light that is new, forgets or stays. Each has its limits (*Where it stops*). Nothing has been flown for this page.
**Script:** [`light_meter.py`](../../simulations/gamma/light_meter.py), part `slow`, with its run [`light_meter.txt`](../../simulations/results/gamma/light_meter.txt).

## What this is about

A chain of qubits stands in light: something acts on the qubits and makes what is delicate about them fade. An excitation that is there only halfway, neither quite present nor quite absent, runs along the chain, and how fast it runs, J, is what we can change. This in-between is what the light takes. Let it start in turn at every place, and lay what is left of it each time side by side as the edges of a box. Does the box shrink less, or more, when the chain runs faster?

If the light is new at every moment, the answer is: neither. At every moment such light presses the box together by a fixed share along each place, and running only turns the box. How much it shrinks does not depend on how it is turned. That is the volume of [the light meter of a running chain](THE_LIGHT_METER_OF_A_RUNNING_CHAIN.md). A single start can still fare better or worse, if some places are lit more than others.

But light can also last. Think of a place in the chain where something is a little off, and stays so for a while. In a single run nothing fades there. Whoever stands at that place is only turned a little, again and again the same way, and by how much we do not know. Over many runs with different turns the average fades. Whoever runs through is soon somewhere else, with another turn, and the turns partly cancel. Such light asks whether the excitation is still there, or there again. That does depend on the speed.

On this page the light is given, and the hand that sets J does not change it. Even so the chain can pay differently. If each place has its own steady turn, and the turns stay small, the running chain as a rule pays less. If the turn is the same everywhere, running does not help at all. And if each place turns to and fro by itself, the chain at rest can pay almost nothing, because every turn is taken back a little later, while a chain that runs in step with it pays a lot.

For light that each place has to itself, alike at all of them, this becomes one sentence about the box. Over a long run the chain listens to the light at the frequencies at which it moves itself, and at frequency zero, where the light stands still. If the light is equally strong at all of them, the speed drops out, as far as our formula reaches. The other reading of the meter page, one string for the whole chain, has a formula of the same shape.

<!-- STAGE 0 SWEEP RECORD (for us, not for the reader: hidden on GitHub, read by every session, agent and hook)

Hits:
- docs/proofs/PROOF_OUTSIDE_WRITTEN_DOWN.md: §2 and §3, new lights against lights that stay, at one site that is turned over.
- docs/ANALYTICAL_FORMULAS.md: F73, its lit-site corollary holds the return probability |⟨1_l|exp(−iHt)|1_l⟩|² and that H gives a curvature and no second rate; F64 (the weight |a|² with which a mode feels a seat's light); F77 (the sum of sin⁴ over a mode of the uniform chain); F166 (light shared by the seats).
- docs/proofs/PROOF_DEPHASING_FRONT_RENEWAL.md (F126): the coherent front of the excitation under equal light.
- experiments/nmr/THE_NUCLEUS_AS_A_KEY.md, SODIUM_ONE_POOL_OR_MORE.md and THE_SODIUM_NUCLEUS_TWO_MIRRORS.md: spectral densities J₀, J₁, J₂ read from relaxation, extreme narrowing.
- compute/RCPsiSquared.Core: CorrelatedZDephasingPriceClaim (light shared between seats), with experiments/mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md.
- experiments/nmr/THE_SHARED_FIELD_IN_A_CRYSTAL.md: light new at every moment against a field frozen during the decay, put to NMR data.
- docs/THE_ONE_SQUARE.md §8: the budget of ‖ρ‖², which J does move at fixed light; docs/PREDICTIONS.md: a memory-feedback trace whose curvature is no certificate of memory.
- docs/GLOSSARY.md: T₂, echo and Ramsey, the factor-two books.
- hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md: the reading that γ₀ is a constant; experiments/gamma/Q_SCALE_THREE_BANDS.md: the joint homogeneity in J, γ and t, which needs a third number once the light has a time of its own.

Adjacency: F73's return probability, PROOF_OUTSIDE's lights that stay and the spectral densities of the sodium pages are about one thing, what a mover pays for light with a time of its own, and do not cite each other. This page joins them.

Searched without a hit, for a memory of the light weighed with the return probability and for narrowing by exchange: compute/MirrorWorld, compute/RCPsiSquared.Diagnostics, OpenArcs, fw.Confirmations, docs/CAUGHT_ERRORS.md, reflections/.
-->

## The two formulas

A *seat* is a place in the chain, one qubit. Every step turns the chain by the same U, and after it seat j picks up a small random phase δ_j(t), zero on average. Let C_jl(t − t') be the mean of δ_j(t)·δ_l(t'): how much the light at seat j in step t still resembles the light at seat l in step t'. For light that is new at every step, C is zero unless t = t'. In the examples the chain is an open line whose bonds act all at once, U = exp(−iθ/2·Σ(XX + YY)), and θ is the *bond angle*. With ZZ bonds added the formulas stay as they are, but the numbers of the examples change.

**The volume.** Start each qubit in turn in (|0⟩ + |1⟩)/√2, the others in |0⟩, let U keep the number of excitations, and collect the averaged coherences in an N × N table M ([Law 2](THE_LIGHT_METER_OF_A_RUNNING_CHAIN.md) there). Let P_jl(m) = |⟨j|U^m|l⟩|² be the probability that the one excitation stands on seat j when it stood on seat l m steps before. To second order in the phases,

    −ln|det M(n)| = ½ · Σ_{t,t'} Σ_{j,l} C_jl(t − t') · P_jl(t − t').

**The string.** Start every qubit in |+⟩, let U commute with X…X, and average the product of all X answers (Law 1 there). Let Z_j(t) be the Z of seat j carried along by the steps up to t. To second order,

    −ln⟨X…X⟩(n) = ½ · Σ_{t,t'} Σ_{j,l} C_jl(t − t') · Re⟨Z_j(t)·Z_l(t')⟩,     the mean taken in |+…+⟩.

*Why.* Carry every phase factor back to the start with the steps before it. For the volume, step t becomes 1 + iA_t − ½A_t², where A_t is the diagonal of the phases, carried along. The logarithm of a determinant is a trace. The first order averages to zero, and the second is −½ΣΣ of the averaged real part of Tr(A_t·A_t'). The trace of two projectors on seats j and l, the one carried t − t' steps further than the other, is P_jl(t − t'). For the string, X…X turns every Z around. So the phases on its two sides add up instead of cancelling, and to second order the mean is 1 − ½⟨S²⟩ with S = Σ_t Σ_j δ_j(t)·Z_j(t). ∎

In both, C belongs to the light and the other factor to the chain. The hand that sets J never touches C. It changes only what C is weighed with.

How good is second order? For three seats, five steps, a random U and normally distributed phases that change from step to step and are shared between the seats at random, the average can be worked out without drawing. The distance between it and the formula, divided by the fourth power of the spread, stays the same to within one percent from spread 0.04 down to 0.01, as it must if second order is right and the next order is the fourth. With the two seats in P_jl exchanged it does not.

## Four lights

- **New at every step.** Only t = t' counts. In no time the excitation goes nowhere, P_jl(0) is 1 for j = l and 0 otherwise, and what remains is ½Σ_j C_jj(0) per step, without U. For the volume this is so even if neighbours share the light. The string can feel light that two seats share: ⟨Z_j·Z_l⟩ of two seats at one time is built up by bonds XX + YY, from three seats on. If each seat has its own light, it does not.
- **Kept for a run, each seat its own, with spread s.** What counts for the volume is P_jj(m), the chance to be there again. At rest it is 1, and the volume pays N·s²n²/2, a parabola in n. A chain that runs is there less often, unless its bonds bring everything back at every step, as the angle π does on two seats. Over long times P_jj averages to Σ_k |φ_k(j)|⁴, φ_k being the modes of the chain, as long as no two of their levels coincide. (The level ε_k is the angle by which mode k turns in one step, counted modulo 2π.) For the uniform chain with all bonds at once the sum of this over the seats is 3N/(2(N + 1)) for even N and (3N + 1)/(2(N + 1)) for odd N, always below 3/2. So in a long run the chain pays as if at most one and a half of its seats were at rest; for five seats it is 4/3 in place of 5. The longer the chain, the longer this takes: at 18 steps with bond angle 0.9 the chain of five has reached 1.35, a chain of twenty only 2.37.
- **Kept for a run, the same for all seats.** Then all P_jl(m) of a column are added, and they sum to 1. The chain pays the full N however fast it runs, and with bonds that keep the number of excitations the string does not feel the speed either. Nobody runs away from a light that is the same everywhere: the chain hears it at frequency zero, whatever its own frequencies are.
- **Swinging, each seat its own.** With C(m) = 0.0025·cos(m) at each of two seats, independently, the pair at rest never pays more than 0.011, however long the run, since every turn is taken back half a swing later; after 18 steps it stands at 0.0018. At the bond angle where the two levels of the pair lie just this frequency apart, it stands at 0.204 by then, by the formula, and it goes on paying.

## What the chain hears

The last case shows the general rule for the volume. Let the light be each seat's own, with the same spectrum S(ω) = Σ_m C(m)·e^{iωm} at every seat, and let it forget in the end. Then the volume of a long run loses per step

    ½ · Σ_{k,k'} S(ε_k − ε_k') · Σ_j |φ_k(j)|²·|φ_k'(j)|².

This is the formula above, with P written in the modes. The chain hears the light at the differences of its own levels, zero among them, and J sets where on the spectrum these lie. Light that is new at every step has a flat spectrum, and there J drops out. A flat spectrum alone is enough only to second order: an offset with a random sign at every step has one too, but its size lasts. Two seats with offsets of size 0 or 0.3 of this kind have lost 1.37 after 100 steps at rest and 2.39 at bond angle 0.2; the formula says 4.5 for both. For light that forgets with C(m) = 0.01·e^{−m/5}, a chain of five loses 0.2508, 0.1251, 0.0835 and 0.0732 per step at the bond angles 0, 0.2, 0.5 and 0.9; drawn runs give 0.1243 ± 0.0005, 0.0835 ± 0.0002 and 0.0728 ± 0.0003 for the last three, between the steps 40 and 80.

The nuclei of [our sodium pages](../nmr/THE_NUCLEUS_AS_A_KEY.md) do the same with the motion around them: they read its spectral densities at three frequencies, and in extreme narrowing, where the three are equal, no frequency shows.

## Against exact averages

Five seats, all bonds at once, each seat's phase kept for a whole run, normally distributed with spread 0.1. The averages are worked out without drawing. The numbers are slopes of the best line through the depths 0, 4, 8, 12 and 18.

| | bond angle 0 | 0.2 | 0.5 | 0.9 |
|---|---|---|---|---|
| new at every step, volume and string | 0.025 | 0.025 | 0.025 | 0.025 |
| kept, volume | 0.4525 | 0.1725 | 0.1229 | 0.1213 |
| kept, volume, by the formula | 0.4525 | 0.1758 | 0.1232 | 0.1215 |
| kept, string | 0.4525 | 0.0648 | 0.0598 | 0.0588 |
| kept, string, by the formula | 0.4525 | 0.1249 | 0.1086 | 0.1070 |

Once the chain runs, this spread is too large for the string's formula. At a spread of 0.05 the formula is still about a quarter too high. At 0.01 it gives 0.00452, 0.00125, 0.00109 and 0.00107, and drawn runs 0.00452, 0.00124, 0.00107 and 0.00106. By the formulas the string of the running chain pays between seven and nine tenths of what the volume pays; the wider gap in the table comes from beyond second order.

## What this says about γ and J

In the formulas of this repository γ is a fixed rate, and that means a light that is new at every moment. There J does not enter the two readings of this page, the volume and, with each seat's own light, the string. Other losses do move with J even then: a whole excitation that stands still on one qubit loses nothing, and one that runs does. Should one of the two readings on a real chain move with J, that would not yet mean that the light itself depends on J. The light may last, and the chain then stands at another place on its spectrum. Or our own gates bring more light along the further they turn, which is the question of the [meter page](THE_LIGHT_METER_OF_A_RUNNING_CHAIN.md). Whether it moves at all, we do not know.

## Where it stops

- **Second order, the volume.** For normally distributed phases, each seat its own, the formula can stay good when the loss is large: two seats at bond angle 0.9 with offsets of spread 0.01 lose 4.500 in 300 steps, by the formula and by the exact average. In our examples it is off where the levels of the chain lie as close together as the spread: by 21 % for two seats at bond angle 0.025 and spread 0.05 after 60 steps. For other distributions this need not be so: two seats at rest with offsets of +0.02 or −0.02 have lost 9.06 after 78 steps, and the formula says 2.43.
- **Second order, the string.** With C(m) = 0.01·e^{−m/5}, each seat its own, the string of five seats has lost 1.50 after 40 steps at bond angle 0.5, and the formula says 2.55. Two seats at rest that share a phase show it with light that is new at every step: at spread 0.2 the string has lost 0.48 after 18 steps, and the formula says 0.72. Such light does not only shrink the string. It turns a pair XX partly into YY, and a later step brings some of it back. Under new light the averaged table of the volume has nowhere else to go: every step multiplies it by one N × N matrix.
- **Where both are exact.** For normally distributed phases, each seat its own, if they are new at every step or the chain is at rest.
- **A spread must exist.** If the offsets scatter so widely that their square has no mean, there is no C. For kept offsets that follow a Lorentz curve of width g, every path of the excitation through the chain pays the same factor e^{−gn}, since the times spent at the seats add up to n. The averaged table is then e^{−gn}·Uⁿ, and the volume gains nothing from running. The string does gain: with g = 0.02 the string of five seats has lost 1.8 after 18 steps at rest, and about 0.6 at the bond angles 0.2, 0.5 and 0.9.
- **Opposite light at two seats, kept for a run,** can make the volume grow again: with spread 0.1 and bond angle 0.5 the pair has lost 0.042 after three steps and 0.005 after six, by the exact average.
- **Random flips.** With a random sign at every step this light looks new within each run; the [meter page](THE_LIGHT_METER_OF_A_RUNNING_CHAIN.md) says what remains of it.

## Where it meets other work

**In our own pages.** [The outside written down](../../docs/proofs/PROOF_OUTSIDE_WRITTEN_DOWN.md) has new lights and lights that stay at a single site that is turned over; the formulas here are that difference for a chain that moves by itself. [The shared field in a crystal](../nmr/THE_SHARED_FIELD_IN_A_CRYSTAL.md) puts the same choice to measurements on nuclear spins: there light that is new at every moment, in the families tried, fails on the growth with the size of a cluster, and a field frozen during the decay gets it. The return probability of one site is in the corollary of [F73](../../docs/ANALYTICAL_FORMULAS.md).

**What others state.**

- **Coupling narrows a line, if the surroundings last.** For chains of coupled molecules this is called exchange narrowing. Roden and Eisfeld ([1101.3558](https://arxiv.org/abs/1101.3558), 2011, abstract) state that it occurs for surroundings with a memory, and in the Markovian case, light that is new at every moment, not at all. Vlaming, Malyshev and Knoester ([0905.0984](https://arxiv.org/abs/0905.0984), 2009) have the open chain with a fixed random offset at each molecule, and state that a Gaussian spread is narrowed and a Lorentzian one is not.
- **A rate as the overlap of two spectra,** that of the outside and one that the hand sets, is Eq. (7) of Kofman and Kurizki ([quant-ph/0107076](https://arxiv.org/abs/quant-ph/0107076), 2001), for one decaying state.
- **The volume as a sign of memory.** Lorenzo, Plastina and Paternostro ([1302.6673](https://arxiv.org/abs/1302.6673), 2013) take |det| of the map as the volume of the states still reachable, and read a growing volume as memory. In our formula, light that is kept for a run, each seat its own, only ever makes the volume shrink, though it lasts. So a volume that does not grow does not show that the light is new.

We have not found the two formulas themselves, and we have not searched long.

## Open

- **The string beyond second order**, and with it what the string loses over a long run under light that forgets or is shared.
- **A chain on a chip**: whether the echo times of its qubits, which tell how the light lasts, are enough to say in advance what a running chain loses. Not tried.
- **No live witness** recomputes this; it is in the script only.
