# Optimal QST Encoding: The Waiting Qubits and the Bonds Have to Be Chosen Together

<!-- Keywords: quantum state transfer encoding optimization, waiting qubits preparation,
singlet of hub and receiver, equal Heisenberg bonds whole transfer, exchange identity three spins,
topology coupling optimization, average fidelity linear in the waiting state,
fixed turn at sender or receiver, 2:1 coupling ratio, coherent information lower bound,
Holevo quantity, R=CPsi2 optimal QST encoding -->

**Status:** Computed on chains of three and four qubits; the bound over the waiting qubits is exact at each time read; the whole transfer through equal bonds without noise is derived by hand (Section 2)
**Date:** March 19, 2026
**Authors:** Thomas Wicht, Claude (Anthropic)
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)
**Depends on:** [QST Bridge](QST_BRIDGE.md)

---

## What this document is about

Quantum state transfer (QST) sends the state of one qubit, Alice's, to another,
Bob's, through the qubits between them. Alice puts the state in, the bonds carry
it, and Bob reads his qubit at an agreed time. Could the two do better by
preparing something differently at their ends, with the chain left as it is? On
the smallest chain, three qubits in a row, the answer depends on the bonds. If
one bond is twice as strong as the other and the noise is weak, there is little to
gain: the plain state is the best the two waiting qubits can be in, and only a turn
at one of the ends, with another waiting pair, adds a little. If the two bonds are
equal, the plain state is a poor choice: let the two that wait be entangled with each
other, as a singlet, and without noise Alice's state arrives whole.

---

## Abstract

Three qubits: Alice's sender, a hub, Bob's receiver, joined by two Heisenberg
bonds, with Z-dephasing γ on each qubit, which we call its light: a lone coherence
fades at 2γ. The figure is F_avg, the fidelity averaged
over all pure states Alice may send, for Bob's qubit taken as it comes unless a turn
is named. At γ = 0.05 and bonds 1 (sender to hub) and 2
(hub to receiver) it reaches 0.8862 at t = 1.311 with hub and receiver waiting in
|0⟩, and no preparation of the two, entangled ones included, gives more at any time
up to 20. At bonds 1 and 1 the same plain preparation reaches 0.8520, and the singlet
of the two reaches 0.9576, sooner too, at t = 0.777. Without noise that singlet
gives exactly 1: on the states it leads to, the two bonds together act as one bond
between Alice and Bob. A fixed turn of the state at Alice's or Bob's end adds 0.0009
at bonds 1 and 2 if the pair stays in |0⟩|0⟩, 0.0086 if the pair is chosen anew with
it, 0.025 at bonds 1 and 1 with the pair in |0⟩|0⟩, and nothing there with the singlet.
So the bonds and the waiting pair have to be chosen together.

---

## 1. The Waiting Qubits: Three Preparations Compete

Alice's qubit carries the state that is sent. What can be prepared differently is
the rest, the hub and the receiver, in a common state ω. At a given time
everything Bob reads is linear in ω, and so is the average:

    F_avg(t) = Tr[W(t) ω],

with one 4×4 matrix W(t) for each time. The best over every ω, product states and
entangled ones alike, is therefore the largest eigenvalue of W(t).

Its eigenstates never change. Turning all three qubits about z by the same angle
leaves the bonds, the light and the average as they are, and so does turning every
bit over. That fixes them, for any two bonds and any Z-dephasing: |00⟩ and |11⟩, which
share one value (and so does everything made of the two), the singlet
(|01⟩ − |10⟩)/√2, and its partner (|01⟩ + |10⟩)/√2. The best preparation is always
among these, and which of them it is, bonds, light and time decide.

At bonds 1 and 2 and γ = 0.05 it is the plain one. Up to t = 20 the largest
eigenvalue is never above 0.886200, which it reaches at t = 1.311, and |0⟩|0⟩ has
exactly that. Some preparations, each at its own best time:

| Hub, receiver | best F_avg | at t |
|---|---|---|
| \|0⟩, \|0⟩ | 0.8862 | 1.311 |
| \|1⟩, \|1⟩ | 0.8862 | 1.311 |
| \|+⟩, \|+⟩ | 0.8804 | 1.312 |
| \|+i⟩, \|+i⟩ | 0.8804 | 1.312 |
| (\|01⟩ + \|10⟩)/√2 | 0.8745 | 1.314 |
| \|+⟩, \|0⟩ | 0.8582 | 1.324 |
| \|+⟩, \|−⟩ | 0.8368 | 1.335 |
| \|0⟩, \|1⟩ | 0.8312 | 1.337 |
| \|1⟩, \|0⟩ | 0.8312 | 1.337 |
| the singlet (\|01⟩ − \|10⟩)/√2 | 0.8143 | 0.448 |

The singlet is the last in this table, and at equal bonds it is the first:

| Bond at Bob's end (Alice's is 1) | \|0⟩, \|0⟩ | at t | singlet | at t |
|---|---|---|---|---|
| 1 | 0.8520 | 1.130 | **0.9576** | 0.777 |
| 1.25 | 0.8408 | 1.003 | **0.9392** | 0.678 |
| 1.5 | 0.8633 | 1.586 | **0.8984** | 0.587 |
| 1.75 | **0.8803** | 1.436 | 0.8544 | 0.511 |
| 2 | **0.8862** | 1.311 | 0.8143 | 0.448 |

(γ = 0.05, t up to 8.)

---

## 2. Equal Bonds: The Singlet Carries the State Whole

A Heisenberg bond exchanges its two qubits: XX + YY + ZZ = 2·SWAP − 1. With A for
Alice's qubit, M for the hub and B for Bob's, two bonds of strength J make

    H = 2J (SWAP_AM + SWAP_MB) − 2J.

Hub and receiver in their singlet have no spin, so whatever Alice puts in, the three
together have total spin ½, and the bonds keep the total spin. On total spin ½ the
three exchanges of three qubits add up to zero (the fact behind
[the triangle's two extra operators](../../docs/proofs/PROOF_WEIGHT1_DEGENERACY.md#the-triangles-two-extra-operators)).
So SWAP_AM + SWAP_MB = −SWAP_AB there, and

    H = −2J · SWAP_AB − 2J.

The two bonds that exist act as the one that does not, between Alice and Bob. At
t = π/(4J) that bond has exchanged its two qubits: Bob holds Alice's state, exactly,
and the singlet is now shared by Alice and the hub. A direct bond of strength J
would take the same time.

With light a share is lost here as well. Bonds 1 and 1, the singlet waiting:

| γ | best F_avg | at t |
|---|---|---|
| 0 | 1 | π/4 ≈ 0.785 |
| 0.01 | 0.9911 | 0.784 |
| 0.05 | 0.9576 | 0.777 |
| 0.1 | 0.9197 | 0.769 |
| 0.2 | 0.8549 | 0.752 |

With light the best bonds are a hair off equal. If every preparation is allowed and
the weaker bond is 1, the best stronger one is 1.01, 1.03, 1.06 and 1.13 at γ = 0.01,
0.05, 0.1 and 0.2, at Alice's end each time, and it gives 0.9912, 0.9580, 0.9212 and
0.8596 (t up to 4). The best preparation is the singlet in every one of these.

What it asks for: hub and receiver have to be brought into their singlet, and that just
before Alice's state goes in. While it waits the singlet fades at 4γ, |0⟩|0⟩ not at all.

---

## 3. A Fixed Turn at Either End

Alice has one qubit, so an encoding, for her, is a fixed turn of the state before
it goes in, and Bob can turn what arrives. With the plain preparation there is a turn
to take back: the coherence reaches Bob turned about z, by an angle that bonds and
time fix, the same for every state Alice sends. With p the probability that a flipped
qubit arrives and c the factor on the coherence,

    F_avg = ½ + p/6 + Re(c)/3,

and one fixed turn about z at Bob's end, or a field along z of one strength on every
qubit, makes Re(c) into |c|. Bose's average (2003) is read that way, with the field set
for it. What it is worth differs from shape to shape, and Section 4 has it beside each.

At bonds 1 and 2 and γ = 0.05, with the plain preparation, it is the best turn there
is, and it gives 0.8871 at t = 1.322, 0.0009 more than none. Turn and preparation
chosen together reach 0.8948 at t ≈ 1.31, 0.0086 more.
That was searched from several random starts at 200 times, 0.1 apart, up to 20, and
every 0.004 around the best of them, and again with 20000 turns drawn at random at
the best time, each with its own best waiting state; neither found more. At equal
bonds with the singlet waiting a turn adds nothing.

---

## 4. Couplings and Shapes

Best value up to t = 8, and the time it is reached. Bob's qubit is taken as it comes,
except in the column "turned back", where one fixed turn about z has taken back the
angle it arrives with. "Best" allows every preparation of the qubits that wait,
entangled ones included:

| Configuration | all in \|0⟩, γ = 0.05 | the same, turned back | best, γ = 0.05 | all in \|0⟩, no noise | best, no noise |
|---|---|---|---|---|---|
| One bond, no hub | 0.9687 (0.777) | 0.9687 (0.773) | the same | 1.0000 (0.785) | the same |
| Three qubits, bonds 1 and 2 | 0.8862 (1.311) | 0.8871 (1.322) | the same | 0.9367 (1.315) | the same |
| Three qubits, bonds 1 and 1 | 0.8520 (1.130) | 0.8772 (1.036) | 0.9576 (0.777) | 0.8878 (1.137) | 1.0000 (0.785) |
| Three qubits, bonds 2 and 2 | 0.8693 (0.567) | 0.8949 (0.521) | 0.9782 (0.391) | 0.8878 (0.569) | 1.0000 (0.393) |
| Four in a row, bonds 1, 2, 1 | 0.8724 (1.568) | 0.8957 (1.474) | 0.9201 (1.330) | 0.9959 (6.283) | 0.9997 (6.336) |
| Four in a row, bonds 1, 1, 1 | 0.8335 (3.159) | 0.8428 (3.223) | 0.9307 (1.155) | 0.9931 (7.841) | 0.9997 (1.166) |
| Four in a row, bonds 2, 2, 2 | 0.8911 (1.583) | 0.9031 (1.615) | 0.9636 (0.580) | 0.9931 (3.920) | 0.9997 (0.583) |

A star of three is a chain of three with the hub in the middle. With everything
waiting in |0⟩, bonds 1 and 2 give 0.034 more than bonds 1 and 1 at γ = 0.05, and
0.049 more without noise. Turned back, the lead is 0.010 and 0.024, so the rest was the
angle, and at γ = 0.05 two bonds of 2 and the chain 1, 2, 1 are both ahead of bonds 1
and 2. With the best preparation bonds 1 and 1 are ahead of bonds 1 and 2.

**Which ratio is the best for |0⟩|0⟩ depends on the noise.** One bond is 1, the other
between 1 and 5, t up to 8; the last two columns are for Bob's qubit turned back:

| γ | best other bond | F_avg | at t | bonds 1 and 2 | bonds 1 and 1 | turned back: best other bond | F_avg |
|---|---|---|---|---|---|---|---|
| 0 | 1.42 | 0.9807 | 6.818 | 0.9367 | 0.8878 | 1.41 | 0.9810 |
| 0.001 | 1.42 | 0.9744 | 6.818 | 0.9356 | 0.8870 | 1.41 | 0.9747 |
| 0.005 | 1.55 | 0.9527 | 4.008 | 0.9313 | 0.8840 | 1.54 | 0.9532 |
| 0.01 | 1.56 | 0.9357 | 3.990 | 0.9260 | 0.8803 | 1.54 | 0.9360 |
| 0.02 | 1.95 | 0.9158 | 1.337 | 0.9156 | 0.8729 | 1.85 | 0.9182 |
| 0.05 | 2.01 | 0.8862 | 1.306 | 0.8862 | 0.8520 | 1.95 | 0.8873 |
| 0.1 | 2.11 | 0.8434 | 1.258 | 0.8426 | 0.8201 | 1.07 | 0.8454 |
| 0.2 | 2.28 | 0.7767 | 1.182 | 0.7723 | 0.7662 | 1.14 | 0.7920 |
| 0.3 | 1.17 | 0.7275 | 1.014 | 0.7196 | 0.7229 | 1.21 | 0.7495 |
| 0.5 | 1.29 | 0.6679 | 0.946 | 0.6495 | 0.6596 | 1.37 | 0.6875 |

With little light it pays to wait for a later, higher maximum, and that one asks for
another ratio. 2:1 is the right one around γ = 0.05 as long as the weaker bond stays at
1. Two bonds of 2, turned back, give more there, 0.8949.

**Which end has the strong bond** makes no difference when both wait in |0⟩ and the two
ends have the same light: 2 at Alice's end and 1 at Bob's give the same curve. The average
is then made of two numbers, how much of one flipped qubit gets from Alice to Bob and
how much of its coherence does, and each of them is the same there and back, for any
two bonds and any light on each qubit
([the channel's two ends](../../docs/proofs/PROOF_ANTILINEAR_TRIANGLE.md#7-one-level-up-the-generators-transpose-and-the-two-ends-of-a-channel),
reading 3). Some preparations do tell the ends apart under light: with
both in |+⟩ it is 0.8804 with the strong bond at Bob's end and 0.8815 with it at
Alice's.

---

## 5. Readout Timing

At bonds 1 and 2, with both waiting qubits in |0⟩, the average fidelity swings:

| Maximum | t | F_avg, γ = 0.05 | without dephasing, same time |
|---|---|---|---|
| 1st | 0.745 | 0.7451 | 0.7610 |
| 2nd | 1.311 | **0.8862** | 0.9366 |
| 3rd | 1.851 | 0.6496 | 0.6654 |
| 4th | 2.720 | 0.5376 | 0.5272 |
| 5th | 3.376 | 0.7598 | 0.8480 |
| 6th | 3.938 | 0.7802 | 0.8974 |
| 7th | 4.526 | 0.5746 | 0.5766 |
| 8th | 5.430 | 0.5843 | 0.5989 |

The second maximum, at t = 1.311, is the largest up to t = 20. The maximum itself
hardly moves with the noise: from 1.315 at γ = 0.001 to 1.266 at γ = 0.5. Which
maximum is the largest can change, though. In the chain of four with bonds 1, 2, 1 it
is the one at 6.283 without noise and the one at 1.568 at γ = 0.05 (Section 4). On
the star itself, read up to t = 20, it is without noise the one at 18.588, 0.9418.

---

## 6. How the Noise Takes Its Share

Bonds 1 and 2, both waiting in |0⟩, t up to 8; without dephasing F_avg is 0.9367 at
t = 1.315. The last column names the best of all preparations.

| γ | F_avg, both in \|0⟩ | at t | loss | loss / γ | the best preparation |
|---|---|---|---|---|---|
| 0.001 | 0.9356 | 1.315 | 0.0011 | 1.086 | both in \|0⟩ |
| 0.005 | 0.9313 | 1.315 | 0.0054 | 1.079 | both in \|0⟩ |
| 0.01 | 0.9260 | 1.315 | 0.0107 | 1.071 | both in \|0⟩ |
| 0.02 | 0.9156 | 1.314 | 0.0211 | 1.056 | both in \|0⟩ |
| 0.05 | 0.8862 | 1.311 | 0.0505 | 1.010 | both in \|0⟩ |
| 0.1 | 0.8426 | 1.306 | 0.0941 | 0.941 | both in \|0⟩ |
| 0.2 | 0.7723 | 1.296 | 0.1644 | 0.822 | both in \|0⟩ |
| 0.3 | 0.7196 | 1.286 | 0.2171 | 0.724 | the singlet, 0.7382 at 0.425 |
| 0.4 | 0.6798 | 1.276 | 0.2570 | 0.642 | the singlet, 0.7147 at 0.416 |
| 0.5 | 0.6495 | 1.266 | 0.2872 | 0.574 | the singlet, 0.6943 at 0.408 |

There is no threshold. The loss begins at about 1.09·γ and grows a little more
slowly than γ from the start. At γ = 0.5 the plain pair gives 0.6495, less than the
2/3 that measuring the qubit and sending the outcome would give. In that much light
the singlet does better on these bonds too; its best moment comes three times as
early.

---

## 7. What the Channel Carries

F_avg is a fidelity, not a count of what gets across. Two counts, each read at the
time of the best F_avg: the Holevo quantity of six states, the two ends of each axis,
sent equally often, in bits, and the coherent information of the channel for a
completely mixed input, which asks how much of the entanglement of the sent qubit
with a partner that stays behind arrives with it.

| | γ | at t | Holevo quantity | coherent information |
|---|---|---|---|---|
| Bonds 1 and 2, both in \|0⟩ | 0 | 1.315 | 0.7040 | +0.5357 |
| | 0.01 | 1.315 | 0.6642 | +0.4442 |
| | 0.05 | 1.311 | 0.5369 | +0.1876 |
| | 0.1 | 1.306 | 0.4233 | −0.0393 |
| | 0.2 | 1.296 | 0.2792 | −0.3350 |
| Bonds 1 and 1, the singlet | 0 | 0.785 | 1.0000 | +1.0000 |
| | 0.01 | 0.784 | 0.9269 | +0.8775 |
| | 0.05 | 0.777 | 0.7473 | +0.5597 |
| | 0.1 | 0.769 | 0.5973 | +0.2815 |
| | 0.2 | 0.752 | 0.4036 | −0.0958 |

Both are lower bounds on what the channel could carry per use, of classical bits the
one and of qubits the other, not its capacities. Where the coherent information is
positive, codes over many uses can send qubits through this channel with an error as
small as one likes. A negative value says nothing: this one input at this one time
does not show that they can.

---

## What This Means

The bonds and the waiting pair are one choice, not two. Take γ = 0.05, the weaker bond
at 1, and Bob's qubit as it comes. Hold the pair at |0⟩|0⟩, and the best ratio is 2:1.
Hold the bonds at 2:1, and the best preparation is |0⟩|0⟩. Each is the best answer to
the other, together they give 0.8862, and equal bonds with a singlet give 0.9576. From
the first, turning one knob at a time leads nowhere, and the second is never seen.

The bounds over the preparations are computed for the bonds and shapes named on this
page and no others.

---

## References

- Bose, S. (2003). "Quantum communication through an unmodulated spin chain." PRL 91, 207901: the average fidelity, with the arriving angle taken back by a field
- [QST Bridge](QST_BRIDGE.md): the QST benchmarks
- [Error Correction](../mirror/ERROR_CORRECTION_PALINDROME.md): optimal survival state (different goal)
- [Standing Wave Analysis](STANDING_WAVE_ANALYSIS.md): oscillation patterns
- [The count at −2γ](../../docs/proofs/PROOF_WEIGHT1_DEGENERACY.md#the-triangles-two-extra-operators): where the three exchanges of three qubits add up to zero
- Script: [`simulations/dynamics/optimal_qst_encoding.py`](../../simulations/dynamics/optimal_qst_encoding.py)
- Results: [`simulations/results/optimal_qst_encoding.txt`](../../simulations/results/optimal_qst_encoding.txt)

---

*The two bonds that exist can act as the one that does not.*
