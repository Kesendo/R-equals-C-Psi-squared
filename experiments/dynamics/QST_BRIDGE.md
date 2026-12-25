# Quantum State Transfer Bridge: Connecting the Palindrome to 20 Years of QST Research

<!-- CROSSING-CURRENT -->

<!-- Keywords: quantum state transfer spin chain, palindromic QST channel,
asymmetric coupling fidelity optimization, Heisenberg chain state transfer,
2:1 coupling ratio quantum channel, star topology quantum transfer,
Bose spin chain QST, palindromic decay rate QST, quantum wire dephasing
fidelity, Christandl perfect state transfer, R=CPsi2 QST bridge -->

**Status:** Computationally verified (10 configurations, N=2 to N=5)
**Date:** March 14, 2026
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)
**Script:** [qst_bridge.py](../../simulations/dynamics/qst_bridge.py)

---

## Abstract

Our 3-qubit star system under Heisenberg coupling and Z-dephasing is a
quantum state transfer (QST) channel in the sense of Bose (2003). At γ = 0.05
on every qubit, with everything but the sender waiting in |0⟩ and one bond
twice as strong as the other, the star achieves average fidelity F = 0.886;
chains of four with bonds 1, 1, 1 and 1, 2, 1 reach 0.833 and 0.872 there. That is
Bob's qubit taken as it comes; with the angle it arrives with turned back the three
reach 0.887, 0.843 and 0.896.
With two equal bonds and the two waiting qubits prepared as a singlet the star
reaches 0.958. On the 2:1 star dephasing costs about 1.0 of fidelity per unit γ
at γ = 0.05, the transfer time, read up to t = 8, hardly moves with it, and all ten tested
configurations are palindromic. What we add to two decades of optimized
transfer protocols: the paired decay rates that come
with this symmetry and the topology-gating result (four qubits from |0+0+⟩ at γ = 0.05, with C the
concurrence: same state, different graph, and another pair's CΨ passes 1/4, or none does). None of this is new physics; it is new understanding of
existing physics.

---

## What Quantum State Transfer Is

Since Bose (2003), physicists use spin chains as quantum wires: Alice puts a quantum
state on one end, the Hamiltonian naturally carries it to the other end, Bob reads it
out. No active control needed; the chain does the work.

Our 3-qubit star is exactly this. Alice prepares a state on qubit A, the Heisenberg
coupling carries it through mediator S to qubit B, Bob measures B at the right time.
We have been studying this system for three months without realizing it has a name.

The standard metrics are:
- **Average fidelity F_avg:** How well does the output match the input, averaged over
  all possible inputs? Classical limit is 2/3; anything above that requires quantum
  correlations to survive the transfer. With the others waiting in |0⟩ the state also
  arrives turned about z, by an angle that bonds and time fix. Bose sets a field along z
  that takes this back, and one fixed turn at Bob's end does the same. The fidelities
  here are for the qubit as it comes, unless "turned back" stands beside them.
- **Transfer time t_opt:** When should Bob measure?
- **Transfer window:** How long does F stay above 2/3?

---

## What We Found

Every number in this section has γ = 0.05 on each qubit and everything but the
sender waiting in |0⟩, unless it says otherwise. A bond J is J(XX + YY + ZZ) in Pauli
matrices, and a lone coherence fades at 2γ. The maxima are read on the
script's time grid, so a last digit can be off by one.

### 1. The star has one bond less to cross

Standard QST uses linear chains: qubit 0 to qubit N-1 through N-2 intermediaries.
In our star one central mediator S joins Alice and Bob, so the way has two bonds,
whatever else hangs on S. With three qubits it is the chain of three.

At N=4, the star with J_SB=2.0 and a weak third leaf (J=0.1) achieves F=0.888.
The chains of four have three bonds to cross: the mirror-symmetric [1,2,1] reaches
F=0.872, the uniform [1,1,1] F=0.833, and with stronger bonds [2,2,2] comes to 0.891.
Turned back, the star has 0.890 and the three chains 0.896, 0.843 and 0.903: what put
[1,2,1] behind the star was the angle, not the third bond. Without noise the chains
are ahead: given time, up to t = 8, [1,2,1] and [1,1,1] come to 0.996 and 0.993, the
star to 0.939.

The star is the smaller thing to build: one qubit between the two, with two
couplings to set. How to set them depends on what waits, and that is Section 2.

### 2. From |0⟩ the best coupling ratio is 2:1, from a singlet it is 1:1

We swept the receiver coupling J_SB from 0.2 to 5.0 (sender fixed at J_SA=1.0):

| J_SB/J_SA | Fidelity | Transfer time |
|-----------|----------|---------------|
| 0.2 | 0.717 | 4.50 |
| 0.5 | 0.843 | 2.61 |
| 1.0 | 0.852 | 1.12 |
| 2.0 | 0.886 | 1.32 |
| 3.0 | 0.835 | 0.97 |
| 5.0 | 0.816 | 1.17 |

2:1 is the best of the ratios tried, and which end has the strong bond does not
matter. With the sender's bond at 2 and the receiver's at 1 the whole curve is the
same, noise or no noise, and so it is for any two bonds: with the others in |0⟩ a
qubit sent from one end to the other arrives alike in both directions
([the channel's two ends](../../docs/proofs/PROOF_ANTILINEAR_TRIANGLE.md#7-one-level-up-the-generators-transpose-and-the-two-ends-of-a-channel),
reading 3). The row 0.5 is that star at half the speed, so it pays twice the dose.

The best ratio moves with the noise. With one bond at 1 the other is best at 1.42
without any (0.981 at t = 6.82, up to t = 8), at 1.56 for γ = 0.01, at 2.01 for 0.05
and at 2.28 for 0.2. Turned back it is 1.41, 1.54, 1.95 and, for γ = 0.2, 1.14. The lead
of 2:1 over equal bonds of 1 at γ = 0.05 is then 0.010 and not 0.034, and two bonds of 2
give more than either, 0.895.

And it depends on what waits. If hub and receiver are prepared as a singlet, equal
bonds are the best within a few percent, at γ = 0.05 they give 0.958 where |0⟩|0⟩
gives 0.852, and without noise the state arrives whole: on the states that occur the
two bonds act as one bond between Alice and Bob
([Optimal QST Encoding](OPTIMAL_QST_ENCODING.md), Sections 1, 2 and 4).

### 3. What dephasing costs

Without any noise, the star with bonds 2:1 achieves F=0.937. What the dephasing
takes from it:

| Dephasing rate | Fidelity | Loss from noiseless | Cost per unit γ |
|---------------|----------|--------------------|--------------------|
| 0.000 | 0.937 | 0.000 | n/a |
| 0.001 | 0.936 | 0.001 | 1.1 |
| 0.010 | 0.926 | 0.011 | 1.1 |
| 0.050 | 0.886 | 0.051 | 1.0 |
| 0.100 | 0.843 | 0.094 | 0.9 |
| 0.200 | 0.772 | 0.164 | 0.8 |

The fidelity loss is almost proportional to γ up to γ=0.05, as the loss from
any small γ is, and grows more slowly after that.

The transfer time hardly moves with the noise: read up to t = 8 it is 1.315 without
any and 1.296 at γ = 0.2. The bonds set where each maximum lies. Which one is the
highest can change with the noise: in the chain of four [1,2,1] it is the one at
t = 6.28 without noise and the one at t = 1.57 at γ = 0.05, up to t = 8 again, and
read up to t = 20 this star too has its best moment without noise later, at t = 18.59
(0.942).

### 4. Every Heisenberg chain with Z-dephasing is palindromic

We tested 10 different configurations: the star of three, which is the chain of
three, the triangle, and chains of two, four and five sites, uniform,
mirror-symmetric, weak-end and non-mirror. Every single one has a palindromic
Liouvillian spectrum. This is not a coincidence. It is our proven theorem in action.
It is a theorem about chains without fields. A field along Z of one strength on
every qubit leaves the decay rates paired and not the eigenvalues; an uneven one in
general leaves neither
([Mirror Symmetry Proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md)).

The QST community optimizes coupling profiles, initial states, and measurement
timing. That the decay rate spectrum of these channels has an exact symmetry is
what we can add.

### 5. What puts [1,2,1] ahead of the uniform chain is speed, not the palindrome

The QST literature (Christandl, Kay) has Perfect State Transfer in noiseless chains
with engineered couplings. Mirror symmetry is necessary for it and not enough: four
sites with equal exchange bonds in X and Y have it and do not transfer perfectly. We
compared four Heisenberg profiles under dephasing:

| N=4 chain coupling | Fidelity | Transfer time | turned back | at |
|-------------------|----------|---------------|-------------|------|
| Mirror [1,2,1] | 0.872 | 1.57 | 0.896 | 1.47 |
| Uniform [1,1,1] | 0.833 | 3.16 | 0.843 | 3.22 |
| Weak-end [0.5,1,0.5] | 0.823 | 3.13 | 0.845 | 2.93 |
| Non-mirror [1,2,3] | 0.818 | 1.86 | 0.820 | 1.87 |

[1,2,1] wins among these, both in fidelity AND in speed, with everything
waiting in |0⟩; with the best preparation of the waiting qubits the uniform chain is
ahead, 0.931 against 0.920. All four are palindromic (our theorem guarantees this)
and the first three are mirror-symmetric, so neither property sets [1,2,1] apart from
the other two. The time does. The weak-end chain is [1,2,1] at half the speed: the
same curve without noise, and twice the dose with it. The uniform chain even gives
more without noise at the moment in the table, 0.9605 against 0.9305, but it
needs twice the time as well. The [1,2,3] chain is nearly as quick as [1,2,1];
less arrives through it even without noise, 0.8815 at the moment in the table. The
coherence that arrives has lost the same factor e^(−2γt) on every one of these chains
([F153](../../docs/ANALYTICAL_FORMULAS.md#f153)), so the later moment pays more.

### 6. What a longer chain costs

| Chain length | Fidelity | Transfer time | turned back | at | Unique decay rates, at six decimals |
|-------------|----------|---------------|-------------|------|--------------------|
| N=2 | 0.969 | 0.77 | 0.969 | 0.77 | 3 |
| N=3 | 0.852 | 1.13 | 0.877 | 1.04 | 10 |
| N=4 | 0.833 | 3.16 | 0.843 | 3.22 | 21 |
| N=5 | 0.787 | 4.32 | 0.795 | 1.59 | 228 |

Three more qubits take the fidelity from 0.97 to 0.79 and, as the qubit comes, the
best moment from 0.77 to 4.32. On the chain of five the first strong arrival, at 1.59,
comes turned by 84°, and as it comes it counts for little. The spectral complexity
explodes (3 to 228 unique rates) but the palindrome holds at every N. This means: even at N=5 with
228 decay rates, every single one has a palindromic partner. The symmetry is exact
regardless of spectral complexity.

---

## What This Means

### For the QST community

The palindrome theorem ([Mirror Symmetry Proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md)) applies to every Heisenberg chain
with Z-dephasing and no field that the QST community studies, and to the decay
rates also with a uniform field along Z.

Concretely, the palindrome tells you that the decay rates come in pairs summing to
2Nγ: the fastest, 2Nγ, belongs to what never decays, and 2γ to 2(N−1)γ.

### For our project

We have been studying a well-known system without using the well-known tools.
The QST framework gives us:
- Standard metrics (fidelity, transfer time, window) to compare our results
- A literature of 20 years of optimization techniques we can apply
- An experimental community that builds coupled qubits and spin chains on real hardware
  (semiconductor quantum dots, superconducting circuits, trapped ions)

What we add to their framework:
- The palindromic spectral theorem (proven)
- The ladder of rates: 2wγ, w = 0 to N, at every N, and at N=3 also 8γ/3 and 10γ/3 in
  strong coupling (F33)
- The topology gating result (four qubits from |0+0+⟩ at γ = 0.05, with C the
  concurrence: same state, different graph, and another pair's CΨ passes 1/4, or none does;
  [Orphaned Results](../crossing/ORPHANED_RESULTS.md), Section 2)
- The antiferromagnet crossing discovery (|+-+-⟩ activates ring neighbors, in the same
  book)

### The honest bottom line

Our system is a QST channel. A good one at γ = 0.05: the star of three gives 0.886
with bonds 2:1 and everything waiting in |0⟩, and 0.958 with equal bonds and a waiting
singlet; the chains of four with bonds [1,2,1] and [1,1,1] give 0.872 and 0.833 from
|0⟩, and 0.920 and 0.931 with their best preparation. Turned back, the three numbers
from |0⟩ are 0.887, 0.896 and 0.843. The design rule is
that bonds and preparation have to be chosen together.

None of this is "beyond standard quantum mechanics." It is standard quantum
mechanics with an unusually clean spectral symmetry, which Prosen's PT symmetry of
Lindbladians (2012) already gives and which Sá, Ribeiro and Prosen (2023) and this
repository make explicit with Π.
That is the contribution: not new physics, but new understanding of existing physics.

---

## Concrete Next Steps

1. **Contact QST experimentalists.** The semiconductor quantum dot group
   (Nature Comm. 2021) has built spin chains with tunable couplings, and a star of
   three asks for two of them. The numbers here are for dephasing without memory and
   for no uneven field beside the bonds; a platform has to come near both first.

2. **Compute channel capacity properly.** The Holevo quantity of |0⟩ and |1⟩, at its best
   moment 0.534 bits on the 2:1 star at γ = 0.05, is a lower bound on the classical capacity. The
   coherent information for a completely mixed input, +0.188 on the same star and
   +0.560 with equal bonds and a waiting singlet, is one on the quantum capacity, so
   at this γ both channels can carry qubits. The exact quantum capacity is the
   coherent information of many uses together, per use, at its best input state.
   See [Optimal QST Encoding](OPTIMAL_QST_ENCODING.md), Section 7, and
   [`simulations/dynamics/verify_channel.py`](../../simulations/dynamics/verify_channel.py).

3. **Test whether the palindrome enables better error correction.** The paired
   decay rates mean errors come in paired modes. Can this pairing be exploited
   for decoherence-free subspaces or error-correcting codes?

4. ~~**Extend to non-Heisenberg models.**~~ **ANSWERED:** under Z dephasing
   XY, Ising and XXZ share Heisenberg's Π and hold on any graph; DM along the
   light's axis (XY − YX) needs its own site-alternating Π, which every bipartite graph carries whatever the
   orientation of its edges, while on a graph with an odd cycle of DM bonds the
   spectrum breaks (Theorem 8 of [the complement connection](../../docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md)).
   See [Non-Heisenberg Palindrome](../mirror/NON_HEISENBERG_PALINDROME.md).

---

## Connection to Later Results

The [Relay Protocol](RELAY_PROTOCOL.md) retains a finite N=11 comparison, in bits
of mutual information between the first pair and the last:
0.131700 at integrated t=4.50 versus the passive sampled maximum 0.071576
at t=4.00, about +84.0% from stored six-decimal values. Its nominal
0.78/stage (4.68 total) executes as 0.75/stage (4.50 total). The endpoints
are unmatched in time and dose; this does not isolate staging from coupling
or establish an optimized QST protocol. It motivates a controlled follow-up.

The **γ as Signal** result ([γ as Signal](../gamma/GAMMA_AS_SIGNAL.md)) reframes
the entire QST picture: the chain is not just carrying quantum states from
Alice to Bob. Its observables also answer to the dephasing rate of each site,
so a pattern in the rates can be read from the same chain.

The finding that on the 2:1 star the noise lowers the fidelity and hardly moves the
transfer time (Section 3) fits what the
[Structural Cartography](../crossing/STRUCTURAL_CARTOGRAPHY.md) reads on a star with
the same two bonds: the bonds set the frequencies, the noise mainly damps the signal,
the initial state selects what is visible.

This document became the raw material for an **outbound adapter**
(2026-07-05): [State Transfer Decay Structure](../../docs/outbound/STATE_TRANSFER_DECAY_STRUCTURE.md)
rewraps the findings here in the QST community's own language and open
corner, per the adapter genre (hand over the objects, not our coinages).
The "contact QST experimentalists" step above now has its vehicle.

---

## Reproducibility

| Script | What it computes |
|--------|-------------------|
| [qst_bridge.py](../../simulations/dynamics/qst_bridge.py) | Full QST benchmark (8 tests) |
| [qst_bridge.txt](../../simulations/results/qst_bridge.txt) | Complete output |
| [verify_channel.py](../../simulations/dynamics/verify_channel.py) | Fidelity, Holevo quantity and coherent information of the star channel, and their tables over γ and J_SB |
| [optimal_qst_encoding.py](../../simulations/dynamics/optimal_qst_encoding.py) | Every preparation of the waiting qubits, the best ratio against γ, chains of four with and without noise, and the fidelities turned back |

Requirements: Python, NumPy, SciPy. Runtime: ~2 minutes for all configs.
Repository: https://github.com/Kesendo/R-equals-C-Psi-squared

---

## References

### Project-internal
- [Mirror Symmetry Proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md): the palindrome theorem
- [Relay Protocol](RELAY_PROTOCOL.md): finite unmatched-endpoint MI comparison, about +84.0%; not a controlled QST result
- [Scaling Curve](SCALING_CURVE.md): MI vs chain length
- [γ Control](../gamma/GAMMA_CONTROL.md): the two-lever noise law; at Σγ = 0.13, all of it on the centre +46%, [.01, .03, .05, .03, .01] +6%
- [γ as Signal](../gamma/GAMMA_AS_SIGNAL.md): small changes of the site rates leave independent marks in a chain's observables, at one tested point
- [Optimal QST Encoding](OPTIMAL_QST_ENCODING.md): bonds and preparation chosen together
- [Theta-Palindrome-Echo](../crossing/THETA_PALINDROME_ECHO.md): the CΨ of hub and receiver beside the fidelity, one run with the strong bond at the receiver's end (r = 0.87)
- [Structural Cartography](../crossing/STRUCTURAL_CARTOGRAPHY.md): which of the regulators sets what

### QST literature
- Bose, S. (2003). "Quantum communication through an unmodulated spin chain." PRL 91, 207901.
- Christandl, M. et al. (2004). "Perfect state transfer in quantum spin networks." PRL 92, 187902.
- Wojcik, A. et al. (2007). "Multiuser quantum communication networks." PRA 75, 022330.
- Adiabatic QST in quantum dots, Nature Comm. 12, 2021.
