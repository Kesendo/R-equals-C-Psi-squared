# The Light Meter of a Running Chain: one string the bonds leave alone, and a volume they only turn

**Date:** 2026-12-26
**Authors:** Thomas Wicht, Claude (Opus 5.6)
**Status:** Three laws for light that is new at every step and each qubit's own, checked in rational numbers on full density matrices of two to four qubits, with cases that must fail and do. The first is the repository's own, from [the verification pages](../verification/README.md). A dry run on one imitated chip of five qubits, whose error sizes are assumed. Nothing has been flown for this page.
**Script:** [`light_meter.py`](../../simulations/gamma/light_meter.py), about a minute and a half for everything, with its run [`light_meter.txt`](../../simulations/results/gamma/light_meter.txt).

## What this is about

A chain of qubits stands in light: something acts on the qubits all the time and makes what is delicate about them fade. In our formulas the strength of that light, γ, and the strength J with which neighbouring qubits exchange what they hold stand side by side as two free numbers. That J is what we can change, and that γ comes from outside, is how we read them. The formulas say how fast something fades, not from where.

On a real chip we make J with pulses, pulses have errors, and an error can make a qubit fade just as light does. So the question is whether our own hand brings light along. It grew out of a bet by one of us, Tom, that γ is not simply a constant.

To ask a chip, one has to measure the fading while the chain is running, and the running must not disturb the measurement. This page has two kinds of meter for that.

**One reading that the exchange leaves alone.** Prepare every qubit in the same state, let the chain run, then ask every qubit the same yes-or-no question and note only whether the number of no's is even or odd. At the start it is always even. The exchange only ever changes the answers of two neighbours together, so even stays even, however strong it is. Light changes the answer of a single qubit now and then. So the average of this one reading fades by what the light does, all qubits together, as long as the light is new at every moment, each qubit has its own, no qubit's frequency is off, and the readout errs on both answers alike. On a chip flips drawn at random take care of the last two. The repository had this meter already, and it has been read on IBM's chips, though never while J was changed. In a simulation of a chip, with errors whose sizes we assumed, it finds fading that was tied to the strength of the exchange, and finds none where none was put in. For our question a real chip must also have gates whose strength sits in the pulse and not only in the software.

**A volume.** Excite one qubit halfway, so that it is neither quite at rest nor quite excited. This in-between is what light takes away. Leave the others at rest, let the chain run, and read at every qubit how much of the in-between has arrived there. Do this once for each qubit. The results fill a square table; think of its columns as the edges of a box. The exchange only turns the box, light makes it smaller. The box also shows why the exchange leaves no trace in the volume: at every moment light presses the box together by a fixed share along each qubit, however the box is turned. But on the imitated chip it is too delicate a meter, because the gate errors make it read wrong. A larger table tolerates them there, within limits, at a hundred times the circuits of the first reading.

Light that lasts for a while is another matter. It asks whether the excitation is still there, or there again, and that the exchange can change. What the chain then pays has [a page of its own](WHAT_A_RUNNING_CHAIN_PAYS_FOR_LIGHT_THAT_LASTS.md).

<!-- STAGE 0 SWEEP RECORD (for us, not for the reader: hidden on GitHub, read by every session, agent and hook)

Hits:
- experiments/verification/README.md: "The law tried", the string with X or Y on every seat decays at the sum of 1/T₂ whatever H does, the drift under asymmetric readout; Test 1, the string read at five depths on Kingston in July 2026 (simulations/results/verification/kingston_ab_full_weight.txt, data/ibm_ab_test_july2026); Test 2, step by step in a Trotter circuit, and its limit with length.
- experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md and docs/GLOSSARY.md: the string is a colouring; compute/RCPsiSquared.Core PalindromeTwoEndCountClaim (F158) and compute/RCPsiSquared.Diagnostics PalindromeStringSpanWitness (root twoendstrings).
- experiments/hardware/PRICE_PAIR_HARDWARE_PREDICTION.md, fw.Confirmations price_pair_locality_marrakesh_july2026: Block A, X on all three qubits of |+++⟩ against a delay on ibm_marrakesh, July 2026; experiments/hardware/F120_MOMENT_TOWER_KINGSTON.md: ⟨XXX⟩ from a mixture where it stays dark.
- experiments/dynamics/J_BLIND_RECEIVER_CLASSES.md: starts that do not feel J; |+⟩⁵ is not one of them under XX + YY.
- docs/proofs/INCOMPLETENESS_PROOF.md §3: the commutator part has no trace.
- docs/WHERE_T_GOES.md: the same read of X on every seat, at 2σ; docs/ANALYTICAL_FORMULAS.md: F158 (the far element), F1 (the price 2σ).
- experiments/hardware/X3_WINDOW_HARDWARE_PREDICTION.md: §1, §5 and §7, the string on three qubits in November 2026, read as a scale.
- docs/ANALYTICAL_FORMULAS.md: F152 (the generator of the volume's block, on any graph and any profile) and F153 (its trace constant); F73 (the same start under equal light, with its breaks); F132 (the conserved Majorana degree); F77 (the sum of sin⁴ over a mode of the uniform chain); F64 (the weight |a|² with which a mode feels a seat's light).
- compute/RCPsiSquared.Core: the claims on F73, F132 (DeadSetLawClaim), the absorption theorem.
- compute/RCPsiSquared.Diagnostics: VacuumBlockReductionClaim (the XY block with a γ profile), BlockSpectrumWitness (F152's block, live at the inspect root blockspectrum); IsingChainCascadeWitness (a determinant of evolved directions that the light empties, on another chain).
- experiments/verification/THE_TOTAL_SPIN_AS_A_CHECK.md: "The coherence of one excitation", the volume's start and readout, with counts of a flown five-qubit chain that leaves the room.
- experiments/mirror/LATTICE_DEAD_SET_RULE.md and docs/GLOSSARY.md: the 2N Majorana strings; T₂, echo and Ramsey, the factor-two books.
- docs/proofs/PROOF_OUTSIDE_WRITTEN_DOWN.md: §2 and §3 (new lights against lights that stay), §6 (one step of a chain and the determinant of the step), §7.
- compute/MirrorWorld/instruments/ENDCOUNT.md: the centre −σ as the mean eigenvalue; hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md: the reading that γ₀ is a constant.
- docs/THE_BRIDGE_WAS_ALWAYS_OPEN.md, experiments/hardware/IBM_HARDWARE_SYNTHESIS.md: echo against T₂* on ibm_torino.
- docs/CAUGHT_ERRORS.md: "the determinant sees how much is taken and not that the site is turned"; "the coupling moves volume and only dephasing takes it", where volume is ‖ρ‖² and falls with J, another object than the volume here.
- experiments/gamma/K_DOSIMETRY.md (the dose of a state the Hamiltonian cannot touch), Q_SCALE_THREE_BANDS.md (the joint homogeneity), GAMMA_AS_SIGNAL.md (a profile read from inside).
- experiments/hardware/GAMMA0_IS_ALWAYS_THERE.md and fw.Confirmations gamma0_off_the_lever_kingston_may2026: the J scan of May; data/ibm_chain_gamma0_april2026 and EQ-017 in review/EMERGING_QUESTIONS.md: the running chain of April; EQ-014 there names det U = 1 as volume preservation.
- experiments/hardware/ABSORPTION_RUNG_LADDER_HARDWARE_PREDICTION.md: a draft, the additive law at J = 0, its stage C a running chain; experiments/hardware/RECORD_PARITY_HARDWARE_PREDICTION.md: the reported length of the fractional gate; experiments/hardware/IBM_CONCENTRATOR_RELOADED.md and experiments/spectral/THE_FLOW_BETWEEN_TWO_SINGULARITIES.md: running chains with programmed light.
- OpenArcs: substrate_q_provenance, gamma_book_enforcement_boundary (which book a rate is in).

Adjacency: the string of verification/README.md and F152's generator are about the same number, the summed light of a running chain, one read in one string and one as a trace, and do not cite each other; K_DOSIMETRY's dose is that number for a chain that does not run. This page joins them.

Searched without a hit, for a determinant of the evolved block read as light: compute/MirrorWorld (F39, a determinant of Π, is another object), compute/RCPsiSquared.Core, hypotheses/, reflections/.
-->

## One string

A *seat* is a place in the chain, one qubit. A *word* is a product of the letters I, X, Y, Z, one for each seat. All three laws of this page take light that is new at every step: whoever knows what it did in all the other steps knows nothing about this one. ([The outside written down](../../docs/proofs/PROOF_OUTSIDE_WRITTEN_DOWN.md), section 2, draws such light as a fair coin.) For Law 1, light that turns the qubits by random angles must also be each seat's own. *Light that lasts* says what else can happen.

Take N qubits with bonds between any of them, start them all in |+⟩ = (|0⟩ + |1⟩)/√2, let a circuit run n steps, and read X on every qubit. Multiply the N answers ±1: that is the string X…X, and its mean is 1 at the start.

**Law 1.** Let the steps consist of turns by words that commute with X…X, that is, words with an even number of Y and Z letters, such as the bonds XX, YY and ZZ, at any angles; of Z light, decay |1⟩ → |0⟩ and heating |0⟩ → |1⟩ at single seats; and of Pauli channels, random mixtures of words on any number of seats. Then

    ⟨X…X⟩(n) = the product of one factor for each of these losses, over all seats and all steps,

and the turns do not appear.

*Why.* A turn by a word that commutes with X…X leaves it as it is. Each loss gives X…X back, times a number: the factor by which it fades a coherence of its seat for light, decay and heating, and 1 − 2q for a Pauli channel, where q is the probability of the words with an odd number of Y and Z letters. ∎

On the [letter cube](../../docs/THE_ONE_SQUARE.md) the string sits at the far edge, where ket and bra disagree at every seat. So it pays every seat's price, all at once. The edge alone would not hold it there: X, Y, X on three neighbours is at that edge too, and the bonds move it. X…X stays because every bond commutes with it. In the repository's word it is a [colouring](../mirror/THE_PALINDROME_AS_A_COLOURING.md).

For a pause of length t, −ln⟨X…X⟩ grows by Σ_j t/T₂,j, with 1/T₂ = 2γ + 1/(2T₁) at each seat. With Z light alone this is 2σt, σ = Σγ_j: the price 2σ of [F1](../../docs/ANALYTICAL_FORMULAS.md), twice the dose γt of [K-Dosimetry](K_DOSIMETRY.md) summed over the seats. If all steps are alike, −ln⟨X…X⟩ is a straight line in n, and its slope is what one step costs: light, and with it decay and whatever a gate error does to the string.

What it does not see is every error with an even number of Y and Z letters: X flips, the ZZ phase that neighbours in the chain pick up while they wait, flips that come as a pair of Z's. What it cannot bear:

- **Turns by words with an odd number of Y and Z letters**, above all a field along Z, a frequency that is a little off. A ZZ phase with an idle qubit beside the chain is one too. With a field along Z at every seat the exact check misses the product by 24 to 72 %. For this one puts a random word before a gate or a pause and takes it back afterwards, run by run a different one; below these are called the random flips. The error of that gate or pause then acts on average as a Pauli channel, and Law 1 holds again. A field along Z becomes Z light by it, and is counted. (For some gates only half of the words can be used; see *What an angle has to be*.)
- **Light that neighbours share.** A random turn about Z that is new at every step but the same at two seats, or opposite, is not in Law 1, and the bonds show: in 18 steps such a light, with angles of standard deviation 0.2, falling on two neighbours in the middle of a chain of five, brings −ln⟨X…X⟩ to 0.48 at rest, and with all bonds acting at once, exp(−iθ/2·Σ(XX + YY)) with θ = 0.5, to 0.54 if it is the same at both and to 0.83 if it is opposite. The random flips repair this too. The volume below does not need them for it.
- **A readout that errs more often on one answer than on the other.** It mixes in shorter strings, and those the bonds do move. With the readout errors of the dry run below and nothing else but Z light and decay, the slope over 20 steps comes out at 0.01177, 0.01015 and 0.00975 for θ = 0.2, 0.5 and 0.9, in place of 0.00751. A random flip of each qubit just before it is read, undone when counting, brings it back to 0.00751 at all three.

The law is not new here. It stands in [our page on checking quantum computers](../verification/README.md), together with its price: the signal fades with the sum over all seats, so on a long chain nothing is left of it. And the string has been read on chips. In July 2026 it was read on [three qubits of ibm_marrakesh](../hardware/PRICE_PAIR_HARDWARE_PREDICTION.md) that only waited, and on five qubits of ibm_kingston that ran, at five depths ([the counts read](../../simulations/results/verification/kingston_ab_full_weight.txt)). With echoes on all idle qubits it fell from 0.773, 0.785 and 0.783 at the second step to 0.323, 0.328 and 0.175 at the tenth, in three runs and with the readout corrected, about 0.11 to 0.19 per step. Without echoes it was gone by the tenth step, while the single qubits turned about Z by up to 72°: the field it cannot bear. In November it was read once on [three qubits of ibm_marrakesh and of ibm_kingston](../hardware/X3_WINDOW_HARDWARE_PREDICTION.md); −ln|⟨XXX⟩| came out about seven times what T₁ and T₂ of the calibration alone give, and that page weighs the rest against gate errors and that day's own coherence. In the flights that ran, the start was one that the bonds of that circuit leave where it is, and the strength of the bonds was never changed. Whether the string's loss moves with it we have not asked a chip yet.

## A volume

Now start qubit l alone in |+⟩ and all others in |0⟩, and read

    M_jl(n) = ⟨X_j⟩ + i⟨Y_j⟩        (row j the qubit read, column l the qubit started).

At n = 0 this is the unit table. (*Quantum volume*, a benchmark of such chips, is something else.)

**Law 2.** Let every step consist of pieces that keep the number of excitations, bonds XX + YY of any strength, ZZ phases and fields along Z, the same in every run, and of Z light and decay at single seats, which multiply the coherence of seat j by a factor f_j. Then

    |det M(n)| = the product of all factors f_j, over all seats and all steps.

*Why.* The start lies on |0…0⟩ and the N states |j⟩ with one excitation, and nothing in the list leads out of them. M is made of the N coherences |j⟩⟨0…0|. A piece of the first kind multiplies them by a unitary N × N matrix, whose determinant has modulus one. Light at seat j multiplies the j-th of them by f_j and leaves the others. A decay takes |j⟩⟨j| to |0…0⟩⟨0…0| and brings nothing back into the coherences. The determinant of a product is the product of the determinants. ∎

On the cube: the cell |j⟩⟨0…0| disagrees at one seat, its own, and pays that seat's price. One side stays empty, on the other the number of excitations stays one, so the bonds only pass such cells among themselves, and the prices of all N seats multiply to the same number however they are passed.

For light and decay it is the same number as in Law 1, paid seat by seat instead of all at once. In continuous time M(t) = e^{Gt}, and |det M(t)| = e^{t·Re Tr G}. For Heisenberg bonds G is, up to complex conjugation, the generator of [F152](../../docs/ANALYTICAL_FORMULAS.md), and the real part of its trace is −2σ. Under equal light every column of M alone keeps its length but for e^{−2γt} ([F73](../../docs/ANALYTICAL_FORMULAS.md)). When the seats lose unequally, the box is deformed as well, and the volume is what remains.

The volume bears a field along Z, which Law 1 does not, and Z flips. It does not bear X and Y flips. Where nothing turns, X flips leave it as it is. With the bonds and fields of four random circuits of three seats and two steps, 2 % X flips at every seat after every step take away another 14 to 18 %. A tilted gate leads out of the N coherences as well. On a chip they are left: in the [five-qubit chain of the concentrator flight](../verification/THE_TOTAL_SPIN_AS_A_CHECK.md), started this way at one seat, two or more of the four other qubits read 1 in 0.95 % of the shots after one step and in 12.2 % after eight, where the circuit allows one and the readout errors alone give 0.04 and 0.7 %.

## The volume of 2N strings

There is a volume that bears all flips. Take, on an open line, the 2N strings

    Z…Z X_j   and   Z…Z Y_j        (Z on all seats before j, nothing after it),

start qubit l in (|0⟩ + |1⟩)/√2 and in (|0⟩ + i|1⟩)/√2, the others in |0⟩, and read all 2N strings each time. This is a real table K of size 2N × 2N, again the unit table at n = 0.

**Law 3.** On an open line, let every step consist of bonds XX and YY of any strengths between neighbours, fields along Z, and Pauli channels, which multiply each of the strings g by a number λ(g). Then

    det K(n) = the product of λ(g), over the 2N strings and all channels in the n steps.

*Why.* The strings are the Majorana operators of the line ([glossary](../../docs/GLOSSARY.md)), and every Pauli word is, up to a phase, a product of some of them. The bonds and fields of the list are quadratic in them: they turn the 2N strings among themselves by a rotation, and take products of k strings to products of k strings. This is the conserved degree of [F132](../../docs/ANALYTICAL_FORMULAS.md). A Pauli channel multiplies each word by a number. So nothing passes between the 2N strings and the other words, which the start states also contain. A rotation has determinant one. ∎

It counts more than light. A Z flip at seat j shrinks two of the strings. An X or Y flip shrinks one of the seat's own two and all 2(N − j) strings that carry a Z there: 7, 5, 3 and 1 on four seats. A pause whose errors have been made into Pauli channels costs Σ_j [2/T₂,j + 2(N − j)/T₁,j], so decay weighs more the longer the line, and it matters from which end one counts.

A ZZ phase and a bond that closes the line to a ring are not quadratic in this sense and not in the list. As long as the XX and YY of every bond are equally strong and all flips are Z flips, det K still equals the product, for then the number of excitations is kept and there is never more than one. With X flips it does not: with 6 % of them it comes to 1.06 and 1.03 times the product in the exact check. With unequal XX and YY it fails even without any flip, at 0.77 and 0.54 times. Decay belongs to the law only once the random flips have made it a Pauli channel.

Laws 2 and 3 have one reason. In a set that the steps keep together the turns are rotations, whose determinant has modulus one, so only the losses can make it smaller. In continuous time the turns add nothing real to the trace of the generator. For the whole space this is the sentence that [the commutator has no trace](../../docs/proofs/INCOMPLETENESS_PROOF.md).

## The dry run

**The chip.** Five qubits with the T₁ and T₂ of the chain flown on ibm_kingston in April ([data](../../data/ibm_chain_gamma0_april2026/README.md)). The rest is assumed, and drawn once: each bond exp(−iθ/2·(XX + YY)) made of two CX; 0.2 to 0.35 % depolarizing per CX and a little per single-qubit gate; fixed tilts of every CX, of the size 0.01 rad in each of the fifteen Pauli directions; bond angles off by a few percent; a pause of 0.25 μs after each of the two layers of a step; a ZZ phase between neighbours in the pauses, 0.01 rad per μs; a readout that errs by 0.4 to 2 % on |0⟩ and 1 to 5 % on |1⟩. There is no light that lasts in it. Around every two-qubit gate, every pause and before the readout random flips are drawn, except for the plain volume. For that one, each qubit is started in |+⟩ and in |−⟩, and half the difference is read.

**The question** is the one a flight would ask, though a flight would need other gates than these (*What an angle has to be*). In half of the runs a fading of the two qubits of a bond was put in that grows with the angle θ of the bond, 0.004 for each qubit and unit of angle. Does the meter find it, and does it find nothing where nothing was put in? Under *read* stands the average over many drawn flips without shot noise, and beside it the scatter that one experiment would have. What is read is the slope over the steps, at θ = 0.9 less that at θ = 0.2, divided by 0.7; the slopes go to step 20 for the string, 30 for the plain volume and 18 for the large table.

| meter | circuits, shots | put in per unit of angle | read | scatter of one experiment |
|---|---|---|---|---|
| X…X | 400, 200,000 | 0 | −0.0002 ± 0.0004 | 0.002 |
| | | 0.032 | 0.0323 ± 0.0006 | 0.003 |
| volume, no flips | | 0 | −0.073 | |
| | | 0.032 | −0.042 | |
| volume of 2N strings | 40,000, 1,000,000 | 0 | 0.001 ± 0.003 | 0.022 |
| | | 0.064 | 0.062 ± 0.003 | 0.023 |

The one string finds what was put in, at eleven times its scatter. The large table finds it on average; there the same fading counts double, but one experiment, with a hundred times the circuits and five times the shots, reads 0.062 ± 0.023. On this chip the plain volume reads that turning takes light away. The fixed tilts alone make it read −0.050. Its points then lie on no line, so what it reads depends on how deep one reads, and with 1000 shots per circuit it reads something else again.

Waiting 3 μs longer per step, the string reads 0.0150 ± 0.0001 per μs, and the sum of 1/T₂ is 0.0150. The large table reads 0.098: 0.030 from T₂, 0.058 from the extra weight of T₁, and the rest is of the size the ZZ phase gives.

On the imitated chip the string loses 0.0375 per step, four fifths of it to the gates themselves, and none of that asks how far the gate turns. That is what we put in, not a finding about a chip. The flight of July lost three to five times as much per step where all idle qubits had echoes, and much more without echoes; its steps carried ZZ bonds as well.

## What an angle has to be

A bond built from two CX carries its angle in the turns of single qubits between them, and on the IBM chips we have used such a turn is two fixed pulses with the angle in the phases around them. The angle is then a number in the software. Finding no light tied to it would say nothing.

The question needs gates whose angle sits in the pulse. On IBM's Heron chips these are the [fractional gates](https://quantum.cloud.ibm.com/docs/en/guides/fractional-gates), with 0 < θ ≤ π/2 for the two-qubit one. The guide says that their gate times are those of the ordinary gates, and on the one line read for [the record-parity design](../hardware/RECORD_PARITY_HARDWARE_PREDICTION.md) the reported time was 68 ns at every angle. So as far as reported times go, a larger angle is not more time in the light. What the pulse does with the angle we have not found stated. The guide also says that the chip's own service for random flips does not cover these gates, and that no error rates of their own are reported for them. The flips would have to be written into the circuits by hand.

The bond is then two such gates, one for XX and one for YY. By hand, only half of the flips can be used: for each gate the eight Pauli words that commute with it. The other eight turn the angle around, and negative angles are not native there. Half the flips leave a remainder of the tilt. So Laws 1 and 3 do not hold exactly for such gates; for X…X the error is of the order of the tilt squared, and at tilts of the size assumed here it does not show: the string reads 0.0006 ± 0.0004 where nothing was put in, and 0.0326 ± 0.0004 for 0.032. Aharonov and co-workers ([2508.10997](https://arxiv.org/abs/2508.10997), 2025, Appendix A.4) take the same half for turns by ZZ.

## Light that lasts

A chip also has light that is not new at every step: a qubit's frequency sits a little off, by an amount that stays during one run and differs in the next. Under such light the three laws do not hold, and what the chain loses can depend on how it runs. [What a Running Chain Pays for Light That Lasts](WHAT_A_RUNNING_CHAIN_PAYS_FOR_LIGHT_THAT_LASTS.md) has the formulas. For the meter, two things follow.

**The random flips do not take such light away.** They give the small turn of each qubit a random sign at every step, so what stayed now looks new, and it is counted as new light. Its size still lasts for the run. For the string that does no harm: within each run Law 1 holds, with the factor cos δ_j per step at a seat whose offset turns it by δ_j, so the bonds stay out. The volume is less lucky: its reading rises with the angle, from 0.0231 to 0.0245 per step for offsets of spread 0.1 per step.

**The pause tells them apart.** New light grows with the length of the pause between two flips: every μs costs the same. Everything steady, a drift from run to run as well as an offset that never changes, begins with its square, if the squares of the offsets have a mean at all. It only begins so: a detuning and nothing else, on five seats, the slope over 20 steps that also hold the two pauses of 0.25 μs, costs the string 0.0089 per step and μs in the first half of a wait of 3 μs and 0.0221 in the second at a spread of 0.05 rad/μs, but 0.0803 and 0.0811 at a spread of 0.2, where −ln⟨X…X⟩ has come to 5.3. In the dry run, waits of 0, 1.5 and 3 μs give the string 0.0153 and 0.0146 ± 0.0003 per step and μs over the two halves; with a detuning of spread 0.05 rad/μs, drawn anew for each run, they give 0.024 and 0.039 ± 0.001. The ZZ phase does not enter the string.

## What it does not say

- The slope adds up everything that fades the string in a step and does not say where it comes from. The random flips make light of a tilted gate too. If the tilt grows with the angle, the meter reports light that grows with the angle, and it is right, but the cause is then the gate and not something that falls on it.
- It does not decide whether γ is constant, or what γ is. It counts per step; to call it a rate one needs a clock from outside.
- The error sizes of the dry run are ours, and it is one drawn chip.

## Where it meets other work

**In our own pages.** Two more flights came near the question. The [chain of April](../../data/ibm_chain_gamma0_april2026/README.md) did not follow its prediction, and the account given there is that the errors of 240 gates added up. The [J scan of May](../hardware/GAMMA0_IS_ALWAYS_THERE.md) states that gate, idle and readout effects remain combined. A draft, the [rung ladder](../hardware/ABSORPTION_RUNG_LADDER_HARDWARE_PREDICTION.md), would read the additive law with the hopping off and leaves the running chain to a later stage.

**What others state.**
- **One string against depth:** Erhard and co-workers ([1902.08543](https://arxiv.org/abs/1902.08543), 2019) repeat a cycle of Clifford gates with random words around it and read how a string decays. Here the angle is free, because the turns leave the string alone.
- **Error against angle:** Chertkov and co-workers ([2410.10794](https://arxiv.org/abs/2410.10794), 2024) measured it for the gate exp(−iτZZ) on Quantinuum's H1-1. The infidelity is 2.7·10⁻⁴ + 9.4·10⁻⁴·|τ| (their Eq. 12): on that chip the hand does bring errors along. That is the whole error of the gate, not its fading alone.
- **The determinant of a channel:** Wolf and Cirac ([math-ph/0611057](https://arxiv.org/abs/math-ph/0611057), 2006, Section III) state that it is multiplicative and has modulus one for a unitary, and write, in the proof of Theorem 6, "The Hamiltonian part of the generator does not contribute to the trace". Law 2 is this on one closed block, which takes N starts.
- **The table's reading on a chip:** Neill and co-workers ([2012.00921](https://arxiv.org/abs/2012.00921), 2020) start one qubit of a ring of 18 in |+⟩, repeat cycles of hopping gates and read ⟨X⟩ + i⟨Y⟩ of that qubit. For equal rates they state that all these coherences decay at one rate (Appendix D.2).
- **The 2N strings on a chip:** Helsen, Nezami, Reagor and Walter ([2011.13048](https://arxiv.org/abs/2011.13048), 2020) benchmark circuits of random matchgates. For unital Gaussian noise their decay numbers are the normalized symmetric polynomials of the eigenvalues of the 2N × 2N matrix on these strings, and the last of these polynomials is the determinant.
- **Flips for gates of any angle:** Santos, Bar and Uzdin ([2401.09040](https://arxiv.org/abs/2401.09040), 2024) use all words and run the gate with −θ where the word turns the angle around.

We have not found the slope of ln|det| over a repeated circuit read as light, and we have not searched long.

## Open

- **The flight.** The string makes it small, but it needs a design of its own, with a start state that the bonds move, the gate, the flips, the order of the settings, three lengths of the pause and the rule of the verdict fixed before the run. None is registered.
- **The three strings together.** The bonds leave Y…Y and Z…Z alone as well (Z…Z needs the random flips, since decay does not only shrink it). What the three together say about the kind of an error is not worked out.
- **A bound for the half flips** of gates whose angle sits in the pulse.
- **No live witness** runs a circuit through these laws; that is in the script only. In continuous time the generator behind Law 2 is live (`inspect --root blockspectrum`), and so are strings of the kind of X…X (`inspect --root twoendstrings`).
