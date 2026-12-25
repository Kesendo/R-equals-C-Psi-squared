# The Exact Decay-Rate Structure of Spin-Chain State Transfer under Dephasing

<!-- CROSSING-CURRENT -->

<!-- Keywords: quantum state transfer dephasing decay rates, spin chain QST fidelity
noise, Liouvillian spectral symmetry state transfer, asymmetric coupling star
receiver, unequal bonds and waiting qubits in |0>, equal bonds and a waiting singlet,
Bose spin chain quantum wire, transfer time under dephasing, outbound adapter QST
community, R=CPsi2 decay structure -->

**PARKED (2026-07-06), not outreach-ready.** The whole docs/outbound arc is
parked (no outreach plan, gated on Tom; the S2 concentrator adapter was found
hollow on review). This adapter has NOT itself had an empty-review round, so
treat it as an unvalidated draft; every result it cites lives in its home
claim/proof/theorem regardless. See [README](README.md).

**Status:** Outbound adapter (draft). This document translates a repository
result into the quantum-state-transfer community's language and open corner.
The decay-rate identity and the spectral pairing rest on Tier-1 theorems
(machine-verified); every transfer benchmark quoted here is **simulation only**
(NumPy/SciPy / C# RK4, N = 2 to 11); the two rates in Section 5 are the
falsifiable handover. External citations are drawn from the underlying study
and should be verified against the primary sources before any outreach.
**Date:** July 5, 2026
**Authors:** Thomas Wicht, Claude (Anthropic)
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)
**Related:** [QST Bridge](../../experiments/dynamics/QST_BRIDGE.md) (the underlying study,
10 configurations), [Mirror Symmetry Proof](../proofs/MIRROR_SYMMETRY_PROOF.md)
(the spectral theorem), [Absorption Theorem](../proofs/PROOF_ABSORPTION_THEOREM.md)
(the per-mode rate law), [Relay Protocol](../../experiments/dynamics/RELAY_PROTOCOL.md)
(the finite unmatched-endpoint comparison), [Selective Decoupling Selection Rule](SELECTIVE_DECOUPLING_SELECTION_RULE.md),
[Shifted Order-4 Chiral Symmetry](SHIFTED_ORDER4_CHIRAL_SYMMETRY.md) and
[Noise Asymmetry Symmetry Scalar](NOISE_ASYMMETRY_SYMMETRY_SCALAR.md)
(the sister adapters), [Combination Valence](../../hypotheses/COMBINATION_VALENCE.md)
(why this adapter hands over objects, not words)

---

## What this document is about, and who it is for

This is the second entry of the repository's **outbound arc**: where the
translation series in `docs/quantum/` carries a community label into our
stance, this carries a result of ours out to a community's stance. It is
written for one audience, the **spin-chain quantum-state-transfer (QST)
community** in the line of Bose (2003), and it is aimed at one corner of that
field: what happens to engineered transfer when the chain dephases.

It follows the same rule as its sister adapter (see
[Combination Valence](../../hypotheses/COMBINATION_VALENCE.md)): a new
combination is unlocked by an object, a representation, or a number a reader
can stand in, not by a coined word. Our in-house names for what follows
("the palindrome", "the relay", "the 2:1 pull") stay home;
what travels is a spectral identity, a design point, and two decay rates to measure.

One collision is worth disarming immediately, because it would route this
document to the wrong shelf. **The symmetry below is not the mirror-symmetric
coupling condition of perfect state transfer** (Christandl et al. 2004; Kay's
reviews). That condition is spatial: a coupling profile J_i = J_{N−i}
engineered so the chain transfers perfectly in the noiseless limit. The
symmetry here lives on a different axis: it is a reflection of the
**decay-rate spectrum** of the open (dephasing) chain, it holds for every
coupling profile including deliberately non-mirror ones, and it says nothing
about transfer amplitudes. The two constrain different halves of your problem:
the coupling profile constrains the transfer, this symmetry constrains the
decay.

---

## 1. Your open problem, in your words

Perfect-state-transfer theory is exact in the noiseless limit, and the
engineering of coupling profiles, boundary control, and timing has been
optimized for two decades. The open corner is the noisy half: how does an
engineered transfer channel degrade under dephasing, which design advantages
survive noise, and what can be diagnosed about channel quality in situ,
short of full process tomography?

Today the decay side of a transfer channel is treated numerically per
configuration: pick a chain, add Lindblad dephasing, integrate, read off the
fidelity. What is missing is structure: which decay rates a given channel can
have at all, how they are organized, and which of them bound the usable
transfer window.

That corner is the socket. This document hands over an exact spectral law
that organizes every decay rate of every such channel, and a consequence of it that
can be measured.

---

## 2. The structure: every decay rate, organized by one identity

Take any spin chain (or star, ring, tree; any coupling graph) with
Heisenberg/XY/XXZ couplings, no field, and local Z-dephasing at rates γ_i,
the standard QST-under-dephasing setup. Two exact statements hold for the Liouvillian
spectrum, both proven analytically and machine-verified (the reflection over
N = 2 to 8, 87,376 eigenvalues, zero exceptions; the per-mode rate law over
N = 2 to 5, 1,342 modes, zero variance):

1. **The per-mode rate law** ([Absorption Theorem](../proofs/PROOF_ABSORPTION_THEOREM.md)):
   every eigenmode decays at exactly

       Re(λ) = −2 Σ_i γ_i ⟨n_i⟩,

   where ⟨n_i⟩ is the share of the mode, counted in squared weight, whose operator
   at site i anticommutes with the dephasing axis. At one common rate γ that is −2γ ⟨n_XY⟩, with
   ⟨n_XY⟩ the average number of such sites. The Hamiltonian contributes exactly
   zero to the decay rate *at fixed mode*: it is anti-Hermitian in Liouville
   space and drops out of the real part.

   That is easy to over-read, so state the limit too. It does **not** say the
   spectrum is coupling-independent. ⟨n_XY⟩ is a property of the mode, and the
   modes move with J/γ. On the chain of three with both couplings at one fixed J, the lowest mixed level ABOVE 2γ runs
   2.6666γ at J/γ = 100, 2.4607γ at J/γ = 1.5 and 2.0133γ at J/γ = 0.2: a 25%
   swing in Re(λ)/γ.

2. **The spectral reflection** ([proof](../proofs/MIRROR_SYMMETRY_PROOF.md)):
   the full set of decay rates is symmetric about Σγ_i. Rates come in pairs
   summing to 2Σγ_i (for uniform dephasing, 2Nγ): the fastest, 2Σγ_i, belongs to
   the rate 0 of what never decays, the slowest nonzero rate to the fastest one
   below 2Σγ_i, and so on, exactly, at every N and on every coupling graph.
   A field along Z of one strength on every site leaves this standing for the
   rates; an uneven one in general does not.

Neither statement depends on mirror-symmetric couplings. In the underlying
study, a deliberately non-mirror chain ([1,2,3] couplings) carries the same
exact reflection as the engineered mirror profile ([1,2,1]); all 10 tested
configurations do (chains of 2 to 5 sites, uniform, weak-end and uneven, and the
triangle).

---

## 3. What the structure buys you (the objects we hand you)

- **A fidelity-cost law instead of a per-run number.** Each rate is linear in γ
  at fixed mode, and the coherence floor 2γ, which is the UNIFORM-rate floor and
  not the per-site one this document's §2 setup allows, is linear in γ at every
  coupling, so the fidelity loss of a transfer channel is proportional to γ as long as
  it is small. (The mixed levels are not: their ⟨n_XY⟩ moves with
  J/γ, as §2 notes, so a fit that spans a wide J/γ range will see curvature.) In the benchmark star channel the
  average fidelity falls by 1.0 to 1.1 times γ up to γ ≈ 0.05 (γ in units of the
  weaker coupling). About three quarters of that is the arriving coherence, which
  fades at 2γ at every coupling. The rest is the arriving population, and only there
  do the rates between 2γ and 4γ enter, 8γ/3 among them on three qubits (the
  strong-coupling value; a narrow band at moderate J/γ, F33).

- **Timing and quality, nearly separate on the benchmark star.** With bonds 1 and 2
  and both waiting qubits in |0⟩ the best readout time up to t = 8 hardly moves with the
  dephasing, from t = 1.315 without any to 1.296 at γ = 0.2, while the fidelity falls
  from 0.937 to 0.772. That is no general law: the bonds set where each maximum lies,
  the dephasing which one is the highest. In the four-site chain with bonds 1, 2, 1 it
  is the one at t = 6.28 without dephasing and the one at t = 1.57 at γ = 0.05, up to
  t = 8 as well, and read up to t = 20 the star too has its best one without dephasing
  later, at t = 18.59 (0.942).

- **A design point: the bonds and the waiting pair go together.** On the three-qubit
  star at γ = 0.05, with both waiting qubits in |0⟩ and one bond at 1, the best
  strength of the other is **2**, whichever end has the strong one: average fidelity
  F = 0.886, against 0.852 with two bonds of 1, for the receiver taken as it comes. With
  the phase of the arriving coherence taken back, by a field along Z as in Bose's average
  or by one fixed turn at the receiver, the best strength is 1.95, the two values are
  0.887 and 0.877, and two bonds of 2 are ahead of both, 0.895. With two bonds of 1 and the waiting
  pair prepared as a singlet it is **0.958**, and exactly 1 without dephasing: on the
  states that occur, the two bonds then act as one bond between the ends. The
  four-site chains with bonds 1, 2, 1 and 1, 1, 1 reach 0.872 and 0.833 with everything
  waiting in |0⟩ (0.896 and 0.843 with the phase taken back), and 0.920 and 0.931 with the
  best preparation; with all three bonds at 2, the star's strong one, 0.891 (0.903) and 0.964
  ([Optimal QST Encoding](../../experiments/dynamics/OPTIMAL_QST_ENCODING.md)). A star of
  three is the three-site chain with the hub in the middle, so it takes one qubit fewer.
  What the singlet costs is its preparation, its waiting (before the start it fades at
  4γ, |0⟩|0⟩ not at all), and a faster fade on the way: with |0⟩|0⟩ the travelling
  coherence has n_XY = 1 throughout and fades at 2γ, with the singlet part of it has 3.

- **A bound on the usable window.** On a chain of equal Heisenberg bonds the
  slowest nonzero rate is 2γ for uniform dephasing, once the coupling ratio Q = J/γ is
  above a threshold Q*_gap(N); below it, and with uneven or XXZ bonds at any Q, the
  spectral gap can lie under 2γ. That does NOT lengthen the
  coherent window, and the distinction matters for design. The modes that fall
  below 2γ live in the |Δpopcount| = 0 block, which mixes populations with
  equal-popcount coherences and is where strong dephasing freezes transport;
  **at one common rate** every coherence sector keeps its minimum at or above
  its own rung 2|Δp|γ at every coupling. Under the per-site rates §2 allows,
  the rung becomes 2 × the sum of the |Δp| smallest rates. Both readings are
  [the Absorption Theorem](../proofs/PROOF_ABSORPTION_THEOREM.md), §4.3 and
  Theorem 2. So the
  coherent window is 1/(2γ) at most, which is a time; divide by the cycle period
  for a cycle count. Lowering J/γ buys no transfer window. The reflection constrains where the rate sits: rates pair to
  2Σγ, so the 2γ level is pinned opposite 2(N−1)γ, while the fastest rate 2Nγ
  is the partner of the frozen kernel at 0.

---

## 4. The evidence, tiered honestly

- **The two spectral statements** are theorems: analytic proof plus the
  machine checks named in Section 2. They are
  the load-bearing handover.
- **The transfer benchmarks** (F = 0.886 star, 0.872 mirror chain, 0.833
  uniform, all from |0⟩ and for the receiver as it comes; 0.958 with equal bonds and a singlet; the cost per γ; the
  readout times) are **Python simulation** (NumPy/SciPy), N = 2 to 5
  ([QST Bridge](../../experiments/dynamics/QST_BRIDGE.md) and
  [Optimal QST Encoding](../../experiments/dynamics/OPTIMAL_QST_ENCODING.md),
  scripts and outputs linked there). That equal bonds and a singlet carry the state
  whole without dephasing is three lines of algebra, given in the second of the two.
  No hardware run of ours backs these numbers.
- **The time-staged candidate:** the N=11 C# RK4
  [Relay record](../../experiments/dynamics/RELAY_PROTOCOL.md) stores a mutual
  information between the first pair and the last of 0.131700 bits at
  integrated t=4.50 versus the passive sampled maximum 0.071576 at t=4.00:
  about +84.0%, not a matched-time or matched-dose comparison. Nominal
  0.78/stage (4.68 total) executes as 0.75/stage (4.50 total). This is not
  current evidence for a state-transfer bound, an isolated schedule effect,
  or an optimized transfer protocol.
- **What the channel carries:** the coherent information for a completely mixed
  input is a lower bound on the quantum capacity. On the star with bonds 1 and 2 and
  both waiting in |0⟩ it is **+0.188** at γ = 0.05 and −0.039 at γ = 0.1; with equal
  bonds and the singlet it is +0.560 and +0.282
  ([Optimal QST Encoding](../../experiments/dynamics/OPTIMAL_QST_ENCODING.md),
  Section 7). So at γ = 0.05 the quantum capacity is
  positive for both; where the bound is negative it decides nothing. The Holevo
  quantity of |0⟩ and |1⟩, at its best moment 0.534 bits at bonds 1 and 2 and γ = 0.05
  ([`verify_channel.py`](../../simulations/dynamics/verify_channel.py)), is a lower
  bound on the classical one.

---

## 5. The falsifiable prediction we hand you

The couplings of the three-qubit star can be set on platforms with gate-tunable
exchange, for instance the semiconductor quantum-dot chains used for adiabatic
transfer (Nature Comm. 12, 2021). A coupling J is here J(XX + YY + ZZ) in Pauli
matrices, a quarter of the constant in front of S·S. The noise of the model is
dephasing along Z that hits each of the three qubits on its own, without memory, at one
rate for all three, the same whatever the bonds do; there is no relaxation in it and no
uneven field along Z. Two runs with the bonds off show how near a device comes. The
coherence of one qubit fades exponentially at 2γ, so γ is half of what a Ramsey run
shows, and the coherence between |01⟩ and |10⟩ of any two qubits fades at 4γ. Under slow
noise the first does not fade exponentially; noise that two qubits share leaves the
second one standing. On a device that comes near the model our structure predicts:

> **Two rates in one coherence.** Take the star with two equal couplings J, far above γ.
> Flip the sender, |1⟩, with mediator and receiver in |0⟩, and follow the coherence
> between sender and mediator, ⟨XX + YY⟩ and ⟨XY − YX⟩. The parts of it that stand still
> or turn at the angular frequencies 2J and 6J fade at **8γ/3**, the part that turns at
> 4J at **10γ/3**.

The reason is short. The one flipped qubit has three levels, and two of them, k and l,
lose their coherence at 4γ(1 − Σ_i k_i²l_i²). That is 8γ/3 when one of the two is
(1, 1, 1)/√3, and 10γ/3 between the other two, (1, 0, −1)/√2 and (1, −2, 1)/√6 in the
order sender, mediator, receiver, which lie 4J apart. From this start the populations of
the levels even out at 8γ/3. The maxima of the entanglement (concurrence), which is
twice the size of that coherence, mix the two rates, so one line through them gives
neither.

If this fails on a device, the device has more in it than the model: noise with memory,
noise the qubits share, relaxation, or fields. The readout time and the best ratio of
the bonds in Section 3 are there to tune by and do not test the structure: a weak loss of
any kind moves a sharp maximum only a little.

---

## 6. What we are not claiming

Weak coupling, deliberately: this adapter adds a decay-side structure to a
mature field, it does not compete with its transfer-side canon.

- **Transfer optimization stays yours.** Bose, Christandl, Kay, Wojcik own
  the noiseless engineering; mirror-engineered profiles can win the
  transfer (in our own benchmark, everything waiting in |0⟩ at γ = 0.05, the four-site
  chain 1, 2, 1 beats the uniform 1, 1, 1 in both fidelity and speed). The theorem constrains decay, not transfer amplitudes; the two
  advantages are complementary, not competing.
- **The symmetry is not the PST mirror condition** (the collision disarmed
  in the opening section, restated once because it is the likely misroute):
  it is a reflection of the decay-rate spectrum, present with or without
  engineered couplings.
- **Z-dephasing only.** The theorems are proven for the phase-only channel.
  Amplitude damping (T₁) is a different object; the rate law is not claimed
  for it.
- **All transfer numbers are simulation** (N = 2 to 5 benchmarks, N = 11 for
  the time-staged unmatched-endpoint comparison). The hardware content of this adapter is a
  *prediction* (Section 5), not a result.
- **8γ/3 and 10γ/3 are strong-coupling values.** At finite coupling each is a
  narrow band, and which such fractions a system has depends on its size, its graph
  and its bonds. What stands at every N is the even ladder of pure-weight rungs 2wγ.
  The prediction in Section 5 is stated for the geometry it holds on.

---

## 7. The stance-objects (what to take with you)

If one thing survives this document, let it be the objects, not the phrasing:

- **The rate law:** Re(λ) = −2 Σ_i γ_i⟨n_i⟩, at one common rate −2γ⟨n_XY⟩, exact per
  mode. The Hamiltonian drops
  out of the real part at fixed mode, but it sets which modes exist, so the
  spectrum itself is not coupling-independent.
- **The reflection:** decay rates pair to 2Σγ_i; at uniform γ the 2γ level lies
  opposite 2(N−1)γ, the fastest rate 2Nγ opposite 0.
- **The design point:** three-qubit star at γ = 0.05 of the weaker bond (simulation): one
  bond twice the other and both waiting in |0⟩, F = 0.886; equal bonds and a waiting
  singlet, F = 0.958.
- **The separation:** on the 2:1 star, read up to t = 8, the bonds set the readout time
  and the dephasing hardly moves it.
- **The experiment:** one flipped qubit on the star with two equal bonds, and two decay
  rates in one coherence (Section 5).

Our in-house names for these, "palindrome" for the reflection, "relay" for
the time-staged control, "2:1 pull" for the design point, are left behind on
purpose; they were painted true at our stance (2026) and would only route
you wrong ("relay" is not a repeater; nothing is amplified). The objects
outlive the names. They are yours to use, rename, and test in your own
language; that is what an adapter is for.
