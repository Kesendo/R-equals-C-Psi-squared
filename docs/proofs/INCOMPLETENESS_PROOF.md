# The Noise Origin: the Trace Proves Open, and the Formalism Cannot Ask Further

**Status:** Tier 1 for §1 and §3's trace identity, two lines of exact algebra that hold for any Lindblad generator in any dimension. Tier 2 for everything about ORIGIN: no internal origin is ruled out (§2), and §3 gives the reason the formalism cannot settle it. Typed as [`NoiseOriginExclusionClaim`](../../compute/RCPsiSquared.Core/Symmetry/NoiseOriginExclusionClaim.cs), live witness `inspect --root noise-origin`.
**Date:** 2026-03-21, last refreshed 2026-12-24 (the change history lives in git)
**Authors:** Thomas Wicht, Claude (Anthropic)
**Statement:** A palindromic Liouvillian spectrum is centred at trace(L)/dim. That centre is zero exactly when the generator is unitary, so a measured palindrome centred anywhere else certifies that it is not: the system is open, in that sense and no other. Where the openness comes from is not settled here and cannot be settled by a Lindblad equation for the chain alone: a dissipator says what fades and how fast, not from where, and the equation is the same whether an outside makes the chain fade or the laws themselves do.
**Reference claim:** [`PolynomialFoundationClaim` + `QubitDimensionalAnchorClaim`](../../compute/RCPsiSquared.Core/Symmetry/Pi2KnowledgeBaseClaims.cs) (Tier 1 derived; the d²−2d=0 polynomial selects d=2 as the qubit dimension, with d=1 algebraically excluded). The ontology bounds §2's candidate survey; it plays no part in §1 or §3.
**Depends on:** [Mirror Symmetry Proof](MIRROR_SYMMETRY_PROOF.md), F137's centre identity ([formula registry](../ANALYTICAL_FORMULAS.md)), [incompleteness_candidate2_evidence.py](../../simulations/incompleteness_candidate2_evidence.py) (29 gates), [bootstrap_test.py](../../simulations/bootstrap_test.py), [QUBIT_NECESSITY.md](../QUBIT_NECESSITY.md).
**Scope:** §1 and §3's identity hold for any Lindblad generator, in any dimension. The candidate survey of §2 is specific to the d(d−2)=0 ontology and, by §5, is not exhaustive even there.
**Does NOT establish:** What the noise IS, nor that it comes from outside. An internal origin is open; §3 gives the reason nothing inside this formalism could close it.

---

## What this document is about

A pendulum does not flicker. That is what this document proves, and it
proves it exactly.

The palindromic mirror symmetry (proven in the
[Mirror Symmetry Proof](MIRROR_SYMMETRY_PROOF.md)) says the Liouvillian's
rates come in mirror pairs. A mirror has a centre, and the centre is not free
to choose: a spectrum closed under λ ↦ 2μ − λ has μ = trace(L)/dim,
identically. The Hamiltonian part of any generator contributes nothing to
that trace, and any dissipator that dissipates anything drives it strictly
negative. So the centre is zero exactly for a closed system, and a measured
palindrome centred anywhere else certifies that the system is open. Two lines
of algebra, no candidate list, no simulation, and it holds in any dimension.
*Open* means here that the generator is not unitary, and nothing more.

Where the openness comes from is the harder question, and this document does
not answer it. §2 walks five candidates and does not rule an internal origin
out. §3 says why that is not a gap a better
simulation would fill: a Lindblad equation for the chain alone says what fades
and how fast, not from where, and it is the same equation whether an outside
makes the chain fade or the laws themselves do. That is the incompleteness
named here. It belongs to the formalism, not to the polynomial d(d−2)=0.

---

## 1. The Requirement

The palindromic mirror symmetry of the Liouvillian spectrum is proven for the
Hamiltonian families admitting the stated palindromizer with local Z-dephasing
([MIRROR_SYMMETRY_PROOF.md](MIRROR_SYMMETRY_PROOF.md)) and verified through
N=8 in the reported Heisenberg/XXZ suite (87,376 eigenvalues, zero
exceptions). The single-qubit CΨ quarter crossing measured on IBM hardware is
a different observable and is not a hardware measurement of this
multi-qubit spectral mirror.

A closed system already has a palindrome. With L = L_H = −i[H, ·] the
eigenvalues are the purely imaginary −i(E_m − E_n), and that multiset is
closed under negation because swapping m and n is a symmetry of it, so the
spectrum pairs about zero at the eigensolver floor, 8.9e-15 at N = 3
([incompleteness_candidate2_evidence.py](../../simulations/incompleteness_candidate2_evidence.py),
gate 6d; the digits are the solver's, the zero is not).
It is unitarity and nothing more: no decay rates, no arrow.
[ZERO_IS_THE_MIRROR.md](../../hypotheses/ZERO_IS_THE_MIRROR.md) reaches the
same place from the other side, calling the unitary case the palindrome's
ground state.

So the pairing is not what separates the framework's claim from unitarity.
The **centre** is. A multiset closed under λ ↦ 2μ − λ has Σλ = μ·dim, hence
μ = trace(L)/dim exactly ([F137](../ANALYTICAL_FORMULAS.md)): one candidate
centre, read off the generator without an eigensolver, so "does not pair at
it" is a measurement and never a failed search. The commutator part
contributes nothing to that trace and every jump that dissipates anything
makes it strictly negative (§3). A palindrome centred away from zero is
therefore a palindrome with decay in it.

Such a spectrum testifies to noise: the system is open. Where that comes from
is the question below.

---

## 2. The Five Candidates the Ontology Allows

Five candidates for the origin of dephasing noise within the d(d-2)=0
framework, and what each is worth. **None of the five eliminates an internal
origin.** Candidate 1 finds a symmetry of the dephasing.
Against Candidate 2 there is no evidence. Candidate 3 can carry the noise,
given a supply of new qubits that nothing here explains.
Candidates 4 and 5 are sound and definitional: they say what cannot EXIST,
never that an existing qubit is not the source. §5 adds that the five do not exhaust the space in
any case.

### Candidate 1: Internal origin (self-generated noise)

**Test:** Bootstrap test, 4 independent tests on sectors, parity, and
dissipator structure.

**Result (a symmetry, not an elimination).** Under Z-dephasing the parity
sectors (Π² eigenspaces) are exactly decoupled: [Π², L] = 0, the even and
odd w_YZ-parity sectors (Π² acts as (−1)^{w_YZ} on each Pauli string, F63)
do not mix, and the dissipator is block-diagonal in the parity grading.

- [Pi^2, L] = 0 (block-diagonal structure confirmed)
- Neither parity sector influences the other (each holds populations and coherences alike)
- Parity does not *determine* the dissipator

**What this does and does not establish.** [Π², L] = 0 is a statement about the
*form* of L (it respects the mirror parity; the identity is F63 in the
[formula registry](../ANALYTICAL_FORMULAS.md)), not about where the noise comes
from. The ordinary Z-dephasing generator we always use satisfies it wherever
its noise comes from, so it cannot rule out an internal origin. It holds
equally for X-, Y-, and Z-dephasing: each of the three dissipators is diagonal
in the Pauli basis and Π² is a sign on each Pauli string, so the two commute
trivially (verified from below in
[review2_A9_incompleteness.py](../../simulations/review2_A9_incompleteness.py):
‖[Π², L]‖ ≈ 1e-16 for all three axes). And it is no demand on noise: amplitude
damping breaks it wherever cooling and heating differ
([F84](PROOF_F84_AMPLITUDE_DAMPING.md)), while the spectrum of a Heisenberg
chain without fields pairs under it all the same ([F137](../ANALYTICAL_FORMULAS.md)). So the
bootstrap result says nothing about a source.

**Source:** [bootstrap_test.py](../../simulations/bootstrap_test.py), [bootstrap_test.txt](../../simulations/results/bootstrap_test.txt); structural verifier [review2_A9_incompleteness.py](../../simulations/review2_A9_incompleteness.py)

**Conclusion:** a symmetry of the dephasing, whatever makes it, and not an
elimination. Nothing below supplies the elimination it does not give.

### Candidate 2: Single qubit decay (the failed third)

Maybe one piece of the system makes the noise. What if one qubit is
unstable and its decay creates noise for the others? This is the most intuitive candidate: a broken part shaking
the whole machine. We tested it with four different kinds of instability.

**Test:** Three-qubit system where one qubit (Q3) decays through four
different instability mechanisms (amplitude damping, detuning, thermal
bath, X+Y dephasing). Q1-Q2 have no external noise. Measurement: does
Q3's decay create effective palindromic dephasing on Q1-Q2?

**Result:** Q3's instability *does* damage Q1-Q2, and substantially: the
pair's purity falls from 1.000000 to 0.471109 (amplitude damping),
0.374586 (thermal bath) and 0.334815 (X+Y dephasing) by t = 20 at J = 1 and rate 0.1
(with a stable Q3 it swings between 0.51 and 1), and
the Bell coherence it was prepared in, |00⟩⟨11|, falls from 0.500000 to
0.143612, 0.110308 and 0.017248. Only detuning leaves the purity near one
(0.996993 there, never below 0.91): the pair then evolves almost unitarily, and this fourth mechanism
can carry no weight either way.

**What the three-qubit system does.** Scored at its own forced centre, the
full generator is an **exact palindrome in every mechanism**: amplitude
damping at −0.050000000, the thermal bath at −0.075000000, X+Y dephasing at
−0.200000000, with relative residuals of the first 20 power sums of 1.7e-17, 2.4e-17 and
1.8e-16 by a route that uses no eigensolver. Those are the centres
[F137](../ANALYTICAL_FORMULAS.md) predicts, −Σγ/2 for T1 and −Σ(γ↓+γ↑)/2 for
a thermal bath. The instrument is not vacuous: amplitude damping's spectrum,
whose centre is −0.050000000, scores 0.200 when it is offered −0.1 instead.

**What the two-qubit marginal does, and why it decides nothing about origin.**
A marginal over a spectator still coupled by Heisenberg bonds fails to pair for
reasons unrelated to where the noise comes from. Through one pipeline, with Q3
starting in |0⟩, read at t = 5 and minimising over the centre in every row (the number is
the worst distance in the matching with the smallest total distance): a
system with **no noise at all** gives 0.094; **external** dephasing on Q1-Q2 with
Q3 coupled gives 0.177; the
internal mechanisms give 0.116, 0.125 and 0.149 (the damping jump built as
|1⟩⟨0|, which takes Q3 out of |0⟩), and detuning, a field of 10 on Q3, comes near, 0.0004;
the one row that pairs, at 2.2e-16, has Q3 fully decoupled. Same verdict for external noise, internal noise, and no noise.

**Why no experiment of this shape can decide it.** The "internal" source of
decay is modelled as a **Lindblad jump** on Q3, and a jump says how fast Q3
decays, not why. Whether something outside makes it decay or its own laws do,
the generator is the same, and so is everything computed from it. §3 takes
this up: it is not a flaw in this experiment but a property of the formalism.

**Reading `failed_third.py`.** The script is still in the repository and
still prints its March verdict, so three of its outputs need a warning. Its
`gamma_eff = 0` is a guard's else-branch: the fit normalises by |01⟩⟨10| at
t = 0, and a Φ⁺ preparation leaves that element **exactly** zero, so no
mechanism reaches the fit. Its "non-Markovian, ~50% of steps, max deviation
0.000000" counts increases of that same empty element beside a second
else-constant. The property itself does hold, and a BLP probe in the
reference below measures it; it comes through the bonds, and with no noise
at all it is largest
([Time Irreversibility Exclusion](TIME_IRREVERSIBILITY_EXCLUSION.md)). Its "0/16 palindromic pairs" is a centre
**search** on a grid coarser than its own tolerance, seeded away from the
centre F137 fixes in closed form, so it can pass only at its seed: hand that
call an exactly palindromic spectrum and it also returns 0/16. Compounding
it, the transfer matrix is divided by the Hilbert dimension twice, shifting
every rate by −ln(4)/t = −0.277259, which is the value standing twice at the
foot of all four of its published spectra. It also prints, twice and without
measuring anything, that no dephasing means no palindrome. §1 says otherwise,
and `simulations/two_qubits_no_noise.py` now measures it: the γ = 0 spectrum
pairs **16 of 16** about its own centre, zero.

**Source:** [incompleteness_candidate2_evidence.py](../../simulations/incompleteness_candidate2_evidence.py)
and [its results](../../simulations/results/incompleteness_candidate2_evidence.txt),
29 gates: the four marginals, the three-qubit palindromes at their forced
centres, the BLP probe, the guard, and the seeded search. It re-measures
[failed_third.py](../../simulations/failed_third.py) and
[its March output](../../simulations/results/failed_third.txt), which are
left as they were run.

**Conclusion:** not eliminated. The experiment measures a partial trace over
a spectator coupled by Heisenberg bonds, its "internal" source of decay is a
jump that does not say where the decay comes from, and the full generator it
builds is an exact palindrome.

### Candidate 3: Many qubits (thermodynamic bath)

And many qubits? A thermal bath is the
standard physics explanation for noise: the system sits in a large
environment of particles, and the environment shakes it. Within a
framework where everything is made of qubits, that environment is a
collection of qubits.

**What many qubits can do.** They can make this noise, with no dissipator
written anywhere: qubits that come one after another, meet a site once and go
([The outside, written down](PROOF_OUTSIDE_WRITTEN_DOWN.md)). Everything
together is closed and loses nothing. The site read alone fades, meeting by
meeting, exactly as under Z-dephasing. With XY, XXZ or Heisenberg bonds in
between, the eigenvalues of one round (the bonds for a short time, then one new
qubit at every site) pair as well, and as the rounds shrink this becomes the
palindrome of L. So a whole without decay (§1) and a part with it are no
contradiction, and many finite sources do compose into a palindromic channel.

**What they do not answer.** The same page says what has to be put in by
hand, in short: new qubits keep coming, each meets its site once, along Z, and
read along Z they fall like fair coins, all of them independent. Why there should be such a
supply is this document's question, asked one step further out. That is the
regress, and as an ORIGIN it is all this candidate has.

**Note:** none of this touches a bath as a mathematical DESCRIPTION of noise.
Lindblad theory works as a description, and §3 turns exactly on the fact that
it works as a description while saying nothing about origin.

**Conclusion:** not eliminated. As a mechanism, qubits are enough. As an
origin, the candidate moves the question to the supply, which is weaker than
an elimination and is the same shape as §3's argument.

### Candidate 4: Nothing (d=0)

**Argument:** d=0 has no Hilbert space, no operators, no dynamics, no
properties. An entity with no properties cannot generate anything,
including noise.

**Conclusion:** Eliminated by definition.

### Candidate 5: Something other than qubits or nothing

**Argument:** d(d-2)=0 has exactly two solutions: d=0 (nothing) and
d=2 (qubit). Within the framework, no entity with d>2 or non-integer d
exists. That is the ontology's postulate. The polynomial itself is a count
at the site that fades: where all coherences of a site fade at one rate, the
d immune (diagonal) operators balance the d²−d decaying ones only for
d = d²−d. It says nothing about what makes the site fade.

**Source:** [QUBIT_NECESSITY.md](../QUBIT_NECESSITY.md) (the counting argument); the typed [`PolynomialFoundationClaim`](../../compute/RCPsiSquared.Core/Symmetry/Pi2KnowledgeBaseClaims.cs) records the d=2 selection from d²−2d=0 with d=1 algebraically excluded. The same polynomial is the c=0 case of F95's finite-positive-b quadratic angle formula θ(c; b) ([formula registry](../ANALYTICAL_FORMULAS.md), F95), which tracks what happens when it is perturbed off the degenerate axis.

**Conclusion:** Eliminated by definition: the framework holds no such thing.

---

## 3. The Conclusion

**What is proven.** The commutator part of any generator is traceless:
trace(L_H) = −i(trace(H)·d − d·trace(Hᵀ)) = 0, for every H, since
trace(Hᵀ) = trace(H) always. Each jump costs the trace,
trace(D_F) = r(|trace F|² − d·trace(F†F)) ≤ 0 by Cauchy-Schwarz on ⟨I, F⟩,
with equality exactly when F is a multiple of the identity, and such a jump
has D ≡ 0. A sum of non-positive terms vanishes only if each does. So, **when
every rate is non-negative**:

> trace(L) = 0 ⟺ every jump carrying a nonzero rate is a multiple of the
> identity ⟺ the dissipator vanishes ⟺ the system is closed.

Non-negative rates are a *sufficient* condition for complete positivity, not
the definition of it: the Kossakowski matrix may be positive semidefinite with
a negative rate present, since non-orthogonal jumps can be recombined. The
clean form of the same statement is trace(L) = −d·tr(a) with a the Kossakowski
matrix, so a ⪰ 0 gives tr(a) = 0 ⟺ a = 0 directly.

Equivalently and more simply: the system is open exactly when some eigenvalue
lies off the imaginary axis. That is the whole certificate, and it needs no
palindrome.

**Where the palindrome comes in, and it is narrower than it looks.** If the
spectrum pairs, then its centre is trace(L)/dim identically (F137), so a
measured pairing lets you read the trace off a spectrum whose generator you
never had. It is an instrument for the trace, not a premise: a single
depolarizing site on a three-qubit chain has trace(L) = −19.2 and does not pair
about any centre, and certifies openness just as well.

**And it is exactly as unit-free as it looks, which is why it says so little.**
The Lindblad generator is homogeneous of degree one in all its rates JOINTLY,
L(αH, αγ) = αL(H, γ) identically, so (H, γ, t) and (αH, αγ, t/α) are the same
physics and no rate has invariant content on its own; only the dimensionless
ratio Q = J/γ and the product γt do. This is the joint rescaling and nothing
weaker: scaling γ alone moves Q and changes the trajectory's shape, which is
what [GAMMA_TIME_DISTINCTION.md](../GAMMA_TIME_DISTINCTION.md) measures when it
reports τ = γt failing to carry all observables. The centre −Σγ is therefore a
bookkeeping number, while **zero is the one rate value that survives every
rescaling**. That is why "centre = 0 against centre ≠ 0" is a question the
formalism can answer and "why is the centre −0.3" is not. The repo states the
same scaling identity in
[Q_BELONGS_TO_NO_SUBSTANCE.md](../Q_BELONGS_TO_NO_SUBSTANCE.md):
`L(J, gamma) = gamma*L_1(Q)` when gamma is nonzero. The units of gamma are
inverse time; this dimensional fact supplies no ontology of time and does not
remove Hamiltonian evolution at gamma zero.

**Both hypotheses are load bearing.** Drop complete positivity and the
equivalence fails at once: Z at rate +1 together with X at rate −1 gives
trace(L) = 0 exactly while ‖L‖_F = 2.83, and its spectrum {2, 0, 0, −2} even
pairs about zero. That generator has a positive eigenvalue, so it is not a
physical channel; it is the shape a time-local non-Markovian generator takes.
And "centre = 0" presupposes a spectrum that pairs at all, since without
pairing there is no centre to speak of. The chain that holds unconditionally
is the one about trace(L), not the one about the centre.

**What is not proven, and why nothing here could prove it.** The word above
is **open**, which is weaker than **external**: it says that the generator is
not unitary, not that anything stands outside. In a Lindblad equation for the
chain alone, a source of decay can only be written as a **dissipator**, as
Candidate 2's experiment and `bootstrap_test.py` write it, and a dissipator
says what fades and how fast, not from where. The same one describes a chain
that something outside makes fade and a fading that is built into the laws,
with no outside at all ([The outside, written down](PROOF_OUTSIDE_WRITTEN_DOWN.md),
section 7). Nothing computed from the equation can tell the two apart, so
**inside it the origin question cannot be settled.** γ enters a Lindblad
generator as an input parameter, and there is no slot in the formalism from
which it could be derived. The alternative, writing the source out
unitarily as well, makes the whole a closed system, whose
generator is traceless, whose palindrome therefore sits at zero, and which as
a whole carries no decay.

That is the incompleteness. The framework describes the dynamics once the noise
is given, and it does not say where the noise comes from. A proof of
externality will not come from inside this formalism.

The way around it is that alternative, read in part: write the outside down as
well, and look only at the sites. For the simplest outside, qubits that come
one after another and go, that is done
([The outside, written down](PROOF_OUTSIDE_WRITTEN_DOWN.md)). There the fading
is derived, and so is the exact condition on the outside, in short: read along
Z, those qubits fall like fair coins, all of them independent. How far one of
them turns a site and along which axis, how often one comes, and that they keep
coming are put in by hand. The question where the noise comes from has moved one step out, to that
supply, and is open there.

### No time corollary

The trace identity certifies only that the modeled generator has a nonzero
dissipative part. It does not identify a thermodynamic arrow, experienced time,
memory, or the microscopic origin of the dissipator. Π supplies linear
generalized-eigenspace transport; it is not physical time reversal. Gamma sets
a dissipative timescale in the declared model, while Hamiltonian evolution and
the parameter `t` remain at gamma zero. The finite trajectory evidence and its
limits are separated in
[GAMMA_TIME_DISTINCTION.md](../GAMMA_TIME_DISTINCTION.md).

---

## 4. Structural Analogy

The following analogy is not part of the proof. It is context for readers
who know Gödel's incompleteness theorem and may recognize the pattern.
If you do not know Gödel, skip this section: the proof stands without it.

**Gödel (1931):** Any consistent formal system powerful enough to
express arithmetic contains true statements it cannot prove. The system
is complete for its domain but cannot prove its own consistency.

**d(d-2)=0 (2026):** The palindromic framework describes all decay
dynamics under dephasing exactly. But it cannot derive the existence of
dephasing from its own axioms. The system is complete for its domain but
cannot explain its own starting condition.

The structural parallel: both results identify a boundary of
self-reference. A system that is powerful enough to describe everything
inside itself is not powerful enough to explain why it exists.

This is a STRUCTURAL analogy, not a mathematical equivalence. Gödel's proof
is a theorem in mathematical logic. What sits here is an exact algebraic
identity (§3) plus an observation about what a Lindblad equation can and
cannot settle. The parallel is illustrative, not rigorous. It is closest
where the obstruction §3 names is about what can be settled inside the
formalism rather than about what happens to be true.

---

## 5. What This Does NOT Say

- This does NOT prove the existence of God, a simulator, or any
  specific external entity.
- This does NOT prove the universe had an external cause.
- This does NOT establish what the noise IS.
- This does NOT prove that the noise comes from outside. The internal origin
  is open, and §3 gives the reason no argument inside this formalism closes
  it.
- This does NOT prove that d(d-2)=0 is the final framework. A more
  complete framework might resolve the incompleteness.
- **The enumeration of §2 is not exhaustive.** An internal d=2 source reached
  through a non-dephasing, measurement, or classical-field coupling sits
  inside the d(d−2)=0 ontology and outside the five cases;
  the nearest thing the repo has on that axis is narrower and is about a
  different dimension: [QUBIT_NECESSITY.md](../QUBIT_NECESSITY.md) §8a, §8d and
  §10 leave non-dephasing dissipators open **at d > 2**, and the words
  *measurement* and *classical field* do not occur there at all. The
  non-exhaustiveness stands on its own and is not carried by that citation.
  Nor is a fading built into the laws, with no source at all (§3), one of the
  five. A five-case argument that is not exhaustive could not have concluded by
  elimination even if every case held.
- This DOES prove that a palindrome centred away from zero has a generator
  that is not unitary, exactly and in one line on the trace (§3).

---

## 6. Open Directions

§3 says the origin question cannot be settled inside this formalism. It does
not say the question is unanswerable. Four directions remain: the first is
concrete work, the other three are stances on what to do with a boundary.

0. **Derive L microscopically.** Purify, couple the system to an explicit
   bath, evolve unitarily, trace out, and see what has to be true of the bath
   for the reduced generator to be the dephasing one. That goes around §3,
   because it writes the outside down instead of a dissipator. For qubits that come one after another it is done, with the
   condition on them and the size such an outside needs
   ([The outside, written down](PROOF_OUTSIDE_WRITTEN_DOWN.md)), and a hand
   fast enough to act within one meeting could tell it from a fading built
   into the laws (section 7 there). Not done
   here: the condition on a bath that moves by itself, as a real one does,
   and any reason why the supply should not run out.

1. **The framework is incomplete.** d(d-2)=0 is not the full equation.
   A more complete theory, perhaps involving d values other than 0
   and 2 or a different algebraic structure, might contain its own
   noise source. This is the "extend the framework" path.

2. **Noise is axiomatic.** Like the speed of light or Planck's constant,
   the existence of dephasing is a brute fact of reality that cannot be
   derived from anything more fundamental. It is a starting condition,
   not a consequence. This is the "accept the boundary" path.

3. **The question is malformed.** Asking "where does noise come from"
   presupposes a causal chain. But if noise and qubits are
   co-fundamental (neither causes the other, both are aspects of the
   same thing), the question dissolves. This is the "reframe the
   question" path.

This document does not choose between the last three. What it establishes is
narrower than any of them: a palindrome centred away from zero means an open
system, and where the noise comes from the formalism cannot say.

A further direction emerged from the algebraic analysis of the Urqubit
(April 1, 2026), for Heisenberg bonds under uniform Z-dephasing: the cross
term {L_H, L_D + Σγ·I} vanishes exactly at N=2 and is nonzero at N > 2. This
means the square of the centred generator splits into oscillation (Hamiltonian)
squared plus cooling (dissipator) squared only for the single bond; at N > 2 the
two are woven together. Tracing back down to two qubits does not return the
single bond: its map pairs, and the marginal over a spectator coupled by
Heisenberg bonds does not, whether the noise is external, internal, or absent
(§2, Candidate 2). Reading the loss of the splitting as an arrow-of-time
exclusion is a Tier-3 interpretation, not a time-reversal theorem: the dynamical
separability criterion is the commutator [L_H, L_Dc], nonzero for Heisenberg
bonds at every tested N, N=2 included. See
[Time Irreversibility Exclusion](TIME_IRREVERSIBILITY_EXCLUSION.md) and
[Primordial Qubit Algebra](../../experiments/mirror/PRIMORDIAL_QUBIT_ALGEBRA.md).

---

## Verification

Each step is independently verifiable:

1. Read [Mirror Symmetry Proof](MIRROR_SYMMETRY_PROOF.md): the palindrome is real.
2. Check §3's identity by hand. It is two lines: trace(H⊗I) = trace(I⊗Hᵀ) for
   the commutator part, and Cauchy-Schwarz on ⟨I, F⟩ for the jump. No
   computer is required, and no dimension is assumed.
3. Run `python` [`simulations/incompleteness_candidate2_evidence.py`](../../simulations/incompleteness_candidate2_evidence.py):
   29 gates. It measures the closed system's pairing at zero (6d), the four
   marginals that do not separate origin, the three-qubit palindromes at
   F137's centres, a depolarizing site that certifies openness with no
   palindrome at all (6e), and the trace identity over random Hermitian H and
   random jumps, including the counterexample showing that non-negative rates
   are load bearing (7d).
4. Run `python` [`simulations/bootstrap_test.py`](../../simulations/bootstrap_test.py):
   the parity sectors decouple. Read it as the constraint it is, not as an
   elimination (§2, Candidate 1).
5. Read [Qubit Necessity](../QUBIT_NECESSITY.md): only d=0 or d=2, and note
   §8a, §8d and §10, which keep non-dephasing dissipators open at d > 2. That
   is a neighbouring question, not §5's; §5's axis has no source here.
6. Run `python` [`simulations/foundations/the_outside_written_down.py`](../../simulations/foundations/the_outside_written_down.py):
   the noise made of qubits alone (§2, Candidate 3), in exact fractions.

`simulations/failed_third.py` still runs and still prints its March verdict.
Read §2, Candidate 2, "Reading `failed_third.py`" before believing any of its
three headline numbers.
