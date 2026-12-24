<!-- QUARTER-CURRENT -->
# What the Mathematics Excludes

Current reading: only the locally cited proof scope is excluded.  In
particular, the algebraic quarter does not by itself exclude recrossing,
generator-dependent rises, or alternative physical interpretations.

<!-- Keywords: d squared minus 2d equals zero qubit necessity, CΨ quarter boundary
fold scope, noise external origin incompleteness proof, palindromic symmetry
algebraically exact, chosen recurrence fold, named trajectory crossing,
time origin external Lindblad, R=CPsi2 logical exclusions -->

**Status:** Derived from proven results; each exclusion cites its proof
and carries its own grade (Tier-1 algebra in Exclusions 1, 4, 5, and in the invariance half of 6,
whose second half inherits 3's scope;
2 is now weaker than conditional, see its own Basis paragraph; state-class-scoped in 3;
structural in 7; the closing γ-chain is graded link by link where it
stands).
**Date:** March 25, 2026, last refreshed 2026-07-16 (the change history lives in git)
**Authors:** Thomas Wicht, Claude (Anthropic)
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)

---

## Purpose

This document lists what the proven mathematics of this project
**rules out**. Not what we believe. Not what we interpret. What is
logically excluded by the proofs and verified computations.

Each exclusion is numbered, states the mathematical basis, and names
what is ruled out. At the end: what remains after the exclusions,
and what we cannot exclude.

---

## Exclusion 1: The structure requires d = 2

**Basis:** Under single-axis dephasing (for general d: the
full-Cartan, diagonal case; single non-Cartan generators split
differently), each qudit has d² Pauli-like
operators: d are immune (diagonal), d²-d decay. The palindromic
pairing requires equal counts: d = d²-d, giving d²-2d = 0. The only
non-trivial solution is d = 2 (the qubit).

**Verification:** Qutrits (d=3, the three-level analogue of qubits) tested against 236 qutrit
dissipators (single Gell-Mann jump operators, all pairs, and 200 random linear
combinations, all dephasing-type; amplitude damping and other
non-dephasing channels lie outside the sweep, the source's named open
avenue; the sweep lives in
[Qubit Necessity](QUBIT_NECESSITY.md) §8a-§9): 0/236 palindromic.
The equation d² - 2d = 9 - 6 = 3, not zero.

**The law behind the null (F121):** for d > 2 the spectrum is
not random but partially palindromic, with the closed-form dissipator ceiling
paired(d, N) = Σₖ d^N · C(N, k) · (d−1)^min(k, N−k), equal to d^{2N} **iff d = 2**; the
operator realization caps any per-site mirror at max_m (2d)^(N−2m)(d³−d²)^m paired
coherences, which is (2d)^N for d ≤ 5 and larger from d = 6 on, full again iff
d² − 2d = 0, the trunk equation's third appearance. See
[F121 in Analytical Formulas](ANALYTICAL_FORMULAS.md) (the ceiling, and
the product cap in its operator-realization paragraph) and the live witness
(`inspect --root qudit` in the Object Manager CLI), which recomputes the ceiling at
inspect time.

**Operational handle (2026-05-01):** The d=0 substrate is now directly readable via `fw.stationary_modes(chain)` (the kernel of the Liouvillian L), `fw.d_zero_decomposition(rho, chain)` (substrate/decohering split of any state), and `fw.sector_populations(rho_or_psi, N)` (the natural d=0 observables p_n = Tr(P_n · ρ), measurable on hardware via Z-basis tomography alone). For uniform XY/Heisenberg + Z-dephasing the kernel has dimension N+1, spanned by the F4 sector projectors P_n in the {I, Z}^N Pauli sublattice (see [F4 in Analytical Formulas](ANALYTICAL_FORMULAS.md)).

**Proof:** [Qubit Necessity](QUBIT_NECESSITY.md),
[The Mirror That Looked Non-Local](../hypotheses/THE_BOOT_SCRIPT.md) Section 5
(the host document's non-local headline is superseded; the §5 counting
cited here is preserved).

**Ruled out:**
- d = 1 (a single-state system, nothing to superpose; a classical bit
  is the diagonal d = 2 case): d² - 2d = -1, no palindrome possible
- d = 3, 4, ... (higher dimensions): d² - 2d > 0, split is unbalanced
- d = infinity (continuous variables): no finite balanced split
- "Qubits emerged from something simpler": the palindromic structure
  does not degrade gracefully, it requires d = 2 exactly

---

## Exclusion 2: A palindrome centred away from zero certifies an open system

**Basis, and it no longer carries this exclusion.** Five internal candidates
for the origin of dephasing noise (γ) were examined. Candidate 1 was
downgraded to "a structural constraint, not yet an elimination" in June 2026,
which left the argument resting on Candidates 2 and 3; on 2026-08-29 both of
those lost their evidence. The two that remain are definitional: they say
what cannot exist, never that an existing qubit is not the source.

| Candidate | Test | Standing |
|-----------|------|----------|
| Internal bootstrap | [bootstrap_test.py](../simulations/bootstrap_test.py) | Cross-sector coupling = 0 exactly. A structural constraint, not an elimination |
| Qubit decay | [incompleteness_candidate2_evidence.py](../simulations/incompleteness_candidate2_evidence.py) | **OPEN.** The test reads a marginal over a spectator coupled by Heisenberg bonds, which fails equally for external noise, internal noise and no noise; the full generator it builds is an exact palindrome |
| Qubit bath | [the_outside_written_down.py](../simulations/foundations/the_outside_written_down.py) | **Can carry the noise**, with no dissipator written anywhere, as long as new qubits keep coming that each meet a site once, along Z, are otherwise left alone, and fall like fair and independent coins when read along Z ([The outside, written down](proofs/PROOF_OUTSIDE_WRITTEN_DOWN.md)). Why they should keep coming is the question again, one step out |
| Nothing (d=0) | Has no properties | Cannot generate anything. Definitional |
| Other dimensions (d>2) | d² - 2d > 0 (the balance test fails) | Only d=2 exists in the framework. Definitional |

**What is exact, in place of the elimination:** the palindrome centre is
trace(L)/dim; the commutator part of any generator is traceless; and every
nontrivial jump drives the trace strictly negative. So a spectrum pairing
about zero is unitarity, and a spectrum pairing anywhere else has a generator
that is not unitary. That says the system is OPEN. It does not say where the
opening leads, and the step from open to external is exactly what the five
candidates were supposed to supply.

**Proof:** [Incompleteness Proof](proofs/INCOMPLETENESS_PROOF.md),
Section 2. It was conditional on the d ∈ {0, 2} ontology and is now weaker
than conditional: the elimination it offered does not hold, and its §5
records that the five cases were never exhaustive in the first place.

**Corollary:** γ provides the time arrow (without γ: unitary oscillation,
no irreversibility, no before/after); the formal parameter t exists
trivially without γ, which is why this exclusion is about the arrow,
not about t. The conditional that used to follow, "if γ cannot originate
internally then the time arrow cannot either", still holds as a
conditional; what has gone is its antecedent. At Σγ=0, the spectrum pairs
about zero. That generator fact does not create or remove the algebraic fold:
the algebraic fold exists for the chosen recurrence whether or not a named
trajectory visits it. The rates, Hamiltonian, and preparation control whether
a named trajectory reaches or crosses the quarter. The reported
Σγ_crit/J≈0.25–0.50% is only a finite trajectory threshold for the measured
N=2–5 `|+⟩^N` grid; GHZ begins on a different side in its named reading. Those
numbers live in
[Zero Is the Mirror](../hypotheses/ZERO_IS_THE_MIRROR.md)).
See also [Π as Time Reversal](../experiments/mirror/PI_AS_TIME_REVERSAL.md)
and [γ-Time Distinction](GAMMA_TIME_DISTINCTION.md).

**Ruled out (within this framework):**
- "A palindrome with decay in it could be a closed system's own": ruled
  out exactly. A closed generator is traceless, so its palindrome is
  centred at zero and carries no decay. A part of a closed whole can have
  one, while new qubits keep coming to it
  ([The outside, written down](proofs/PROOF_OUTSIDE_WRITTEN_DOWN.md)).
- "The time arrow follows universally from dCΨ/dt < 0": this former exclusion is withdrawn below.

**No longer ruled out, and this is the change of 2026-08-29:**
- "The system created its own γ." The internal candidates are not
  eliminated. Note also what the formalism does to this sentence: writing
  an internal source as a Lindblad dissipator grants it an environment
  before the test begins, and writing it unitarily makes it a closed
  system, which as a whole has no decay. A part of it can fade as under
  dephasing while ever new qubits of the rest come to it
  ([The outside, written down](proofs/PROOF_OUTSIDE_WRITTEN_DOWN.md));
  then the rest is that part's outside.
- "CΨ can rise under a fixed local Markovian generator": it can; the exact
  counterexamples in the repaired dynamics proof make this a current fact rather than an exclusion.

---

## Former Exclusion 3: universal CΨ irreversibility, withdrawn

The named Bell+ Z/Pauli/amplitude-damping formulas decrease exactly, but they do not turn CΨ into a
Lyapunov function. With d=4 and first-site Z dephasing, a local H gives CΨ'(0)=+1/6. A local Hadamard sends
|00⟩ from CΨ=0 to 1/3. A fixed local Markovian semigroup carries |00⟩ upward through 1/4 and converges to
|+0⟩ with CΨ=1/3. Thus Markovianity, locality, and a prior crossing do not close a universal one-way door.

The N=2 successive-local-maxima claim, read literally, fails too, in every class. Two local fields on |01⟩
keep the state a product, and at γ = 0 CΨ = [(1 + |sin 2t|)(1 + |sin 0.74t|) − 1]/3 has two finite main
peaks that rise, 0.734893 → 0.991268; continuity carries the rise into weak damping. Under a
number-conserving H, damping moves the zeros of ρ₀₁,₁₀ against those of the other coherences and can grow a
micro-maximum just above a trough, below the next main peak, as a pure and a mixed example show. What stays
open is whether the main peaks, the largest value in each period of
the one-excitation block clock, fall under a number-conserving H. For N ≥ 3 the rise data are a finite atlas.
An N=3 null sample is only “no rise resolved”; N=4/N=5 positive rows are numerical evidence; all-Q/all-N
classification and mechanism remain open.

One conditional statement survives. If a continuous trajectory converges to ρ* with CΨ(ρ*)<1/4, it
eventually stays below; it need not cross only once. Named basis-aligned T1/T2/depolarizing models invoke
this only under their stated convergence assumptions. The primitive-CPTP target at CΨ=0.2935 shows why
the endpoint must be calculated.

**Sources:** [CΨ Dynamics Boundary](proofs/PROOF_MONOTONICITY_CPSI.md),
[Conditional Subsystem Crossing](proofs/PROOF_SUBSYSTEM_CROSSING.md), and the
[Finite Envelope-Rise Atlas](../experiments/crossing/ENVELOPE_RISE_BOUNDARY.md).

**The former general principle, “information is not stored, it is converted,” is not established by a
quarter crossing.**

The historical Exclusion 3 treated the quarter as an irreversible conversion
event. That implication is withdrawn: a scalar crossing alone does not
identify what was converted, in which direction, or whether the motion can
return. The table retains the named observations without joining them into a
single mechanism:

| Level | What is converted | Into what | Evidence |
|-------|------------------|-----------|----------|
| 1/4 crossing | No universal conversion follows | Named CΨ trajectories may cross either way | Exact counterexamples and finite atlas (this repaired entry) |
| V-Effect census | No physical conversion is measured | N=2 and N=5 frequency-bin inventories are compared | At the stated tolerance none of the N=2 bin values appears in the N=5 inventory. The 904 oscillatory entries fall into 452 pairs {λ, −λ − 2Σγ}: F1's map is an involution whose one fixed point, −Σγ, lies on the real axis, and a pair's two members share one frequency, so no pair joins an OLD bin to a NEW one. The 120 entries within 0.01 of the real axis carry no frequency bin. OLD/NEW are bin labels, not mode identities ([pairing_structure_n5.txt](../simulations/results/pairing_structure_n5.txt), [V-Effect Palindrome](../experiments/mirror/V_EFFECT_PALINDROME.md)) |
| Energy-partition audit | A full palindromic spectrum | A filtered list with stranded partners | Removing zero roots strands their −2Nγ partners; this is not a physical conversion ([Energy Partition](../hypotheses/ENERGY_PARTITION.md)) |

These rows do not establish one general conversion principle. The first two
belong to different protocols, while the third is an analysis-instrument
effect rather than dynamics. In particular, the filtered census supplies no
irreversibility or claim that a structured component outlives an unstructured
one.

Two N=2 resonators (2 rounded frequency bins each, Q = 1: one crossing of
1/4 and done) couple through a mediator, and the N=5 generator that results
has 109 bins and Q = 19+ at J = 20. The N=2 values fall into none of them.
That is a comparison of two censuses taken on generators of different size:
no eigenvector is continued across the change of Hilbert-space dimension, so
the comparison does not say which modes were destroyed or replaced, and its
own source is explicit that OLD and NEW are bin labels rather than mode
identities. The conversion reading is a reading laid over that census, not
something the census measures.
([V-Effect Palindrome](../experiments/mirror/V_EFFECT_PALINDROME.md),
[Resonance Not Channel](../hypotheses/RESONANCE_NOT_CHANNEL.md))

---

## Exclusion 4: The structure is not from randomness

**Basis:** The palindromic pairing is algebraically exact.
87,376 eigenvalues tested (N=2 through N=8). Zero exceptions.
Pairing error at machine precision (the identity itself being
algebraically exact). Holds across all topologies (chain, star,
ring, complete, binary tree, the last verified to N=5) for the standard coupling models
Heisenberg, XY, Ising and XXZ, and for Dzyaloshinskii-Moriya on every bipartite
graph under the site-alternating Π variant; on a graph with an odd cycle of DM
bonds the DM spectrum under Z dephasing breaks, Theorem 8 of
[the complement connection](proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md).
See [Non-Heisenberg Palindrome](../experiments/mirror/NON_HEISENBERG_PALINDROME.md)
for the coupling models; the topology sweep is in the
[Mirror Symmetry Proof](proofs/MIRROR_SYMMETRY_PROOF.md).

**Proof:** [Mirror Symmetry Proof](proofs/MIRROR_SYMMETRY_PROOF.md).
Three-step algebraic identity: Π flips XY-weight, Π anti-commutes
with the Hamiltonian's action [H, ·] (that is, Π L_H Π⁻¹ = −L_H on
operator space; not {Π, H} = 0), combined: Π L Π⁻¹ = -L - 2Σγ I.

**The operator mechanism below the spectrum:** the palindromizer
factors as Π_Z = R·D with
⟨R, D⟩ ≅ D₄, eight signed permutations of the Pauli basis compared
exactly ([Π factors as R·D](proofs/PROOF_PI_FACTORS_AS_R_TIMES_D.md)),
and on the Δ = 0 block lattice the mirror is an exact entry-wise
rearrangement: the fold-lattice group of eight, every leg
Jordan-preserving and holomorphic at the price λ → −λ − 2Nγ (the
"fold lattice, derived" section of
[Codim-1 by Additivity](proofs/PROOF_CODIM1_BY_ADDITIVITY.md); its
separate antiunitary cross-fold carries −λ̄ instead, the conjugations
cancelling in the lattice composition), and no eigensolver anywhere: every
leg is index arithmetic. The identity is exact, and floating point splits
the legs by whether they have to pay: the transpose and Klein legs return
residuals of exactly 0.0 at every γ, while the two fold legs subtract the
price 2Nγ and return exactly 0.0 only where that subtraction is
representable (a sufficient condition: write 2γ = m·2^e with m odd; then
m·N < 2^53 suffices, which 0.25, 0.5 and 1 satisfy and the canonical
γ = 0.05 does not from N = 3 up), carrying a single rounding of the price
otherwise, residual ≤ eps·2Nγ ([the measured
split](../compute/MirrorWorld.Tests/MirrorTests.cs)).
A random process would now have to reproduce not merely a paired
spectrum but an entry-wise rearrangement identity.

**Hardware:** the single-qubit consequence of the palindrome (the
CΨ = 1/4 crossing equation) confirmed on IBM Torino at 1.9% deviation
([IBM Run 3](../experiments/hardware/IBM_RUN3_PALINDROME.md)); the N-qubit
pairing itself is algebraic + numerical, not yet a hardware readout.

**Cross-domain (tested 2026-05-01, hardened 2026-06-28):** the F1 pair-sum-constant signature was tested on the periodic table of the elements, across three property scales, with a different number of rows each (five periods of first ionization energies, four of Pauling and two of Allen electronegativity; the sweep and its numbers live in [`simulations/periodic_palindrome.py`](../simulations/periodic_palindrome.py) and §3 of [Mathematical Connections](MATHEMATICAL_CONNECTIONS.md)). The current verdict is the hardened one: the pair-sum-constant statistic is satisfied exactly by any linear ramp, the original shuffle-null significance was largely a monotonic-smoothness artifact, and the sign-flip-null re-analysis finds a residual mirror-respecting signal that cannot be pinned to F1 specifically, neither validating nor refuting it ([the hardened re-analysis](carbon/PERIODIC_PALINDROME_HARDENED.md)). The hardening ran on the five ionization-energy rows and the two Allen-labelled rows; the Pauling scale of the original sweep was never put through the sign-flip null, so it carries the older shuffle-null reading and nothing stronger. The cross-domain transport from quantum F1 to atomic shell Hamiltonians remains empirical, not derived.

**Ruled out:**
- "The symmetry is approximate and breaks at some scale": it is
  algebraically exact and has been verified up to N=8 (65,536×65,536
  matrices)
- "The symmetry emerged from random fluctuations": an agreement by
  chance would have exceptions; this is an identity and has none
- "This symmetry is statistical": the palindromic pairing is
  algebraic and needs no large numbers

---

## Exclusion 5: The chosen recurrence has an algebraic fold

**Basis:** The chosen recurrence `R=C(Ψ+R)²` has discriminant `D=1−4CΨ`,
with a double root at `CΨ=1/4`. Completing the square gives the ordinary
algebraic fold normal form. Structural stability concerns the local fold type;
it neither fixes a numerical coordinate under reparameterization nor proves a
quantum trajectory realizes the recurrence.

**Trajectory caveat:** The algebraic fold exists for the chosen recurrence.
The choice of gamma, Hamiltonian, preparation, and readout controls whether a named trajectory reaches or crosses
it. The finite `Σγ_crit/J≈0.25–0.50%` row for the measured
N=2–5 product-state grid is therefore a reachability observation, not a fold-
existence condition. At `Σγ=0`, a named trajectory may oscillate without a
quarter crossing; that does not erase the algebraic double root. See
[Zero Is the Mirror](../hypotheses/ZERO_IS_THE_MIRROR.md).

The value ¼ = (½)² is the degree-2 signature of purity (Tr(ρ²)); the
formal site of ¼ is the discriminant zero above. The Uniqueness Proof's
α=2 comparison is only within its assumed power family. The coordinate is
not a fitted parameter once that recurrence and normalization are fixed.
The same product shape turns up wherever two complementary halves
multiply: the logistic derivative σ(1−σ) reaches its maximum 1/4 at
σ = ½, decided × undecided = ½ × ½. That is an algebraic resemblance and
is not read here as more. Nothing on the neural side supplies a threshold
to go with it: F36/F37 give none, and a neural bifurcation would need its
own operating point and eigenvalue-crossing analysis
([the translation roads](neural/ALGEBRAIC_PALINDROME_NEURAL.md#translation-roads)),
while the σ(1−σ) = 1/4 identity is read there as maximal normalized slope
and nothing else ([the V-effect mechanism
proof](neural/proofs/PROOF_VEFFECT_MECHANISM.md)).

**Proof:** [Mathematical Connections](MATHEMATICAL_CONNECTIONS.md),
[Proof Roadmap](proofs/PROOF_ROADMAP_QUARTER_BOUNDARY.md).

**Ruled out or narrowed:**
- "Every quadratic purity-based model must report ¼": false. The coordinate
  follows from the coefficients and normalization of the chosen recurrence.
- "Structural stability fixes the number ¼": false. It preserves the local
  fold type, while coefficients or a reparameterization move the coordinate.
- Within the additionally assumed family `R=C_α(Ψ+R)^α`, α=2 alone removes
  the explicit Ψ factor from the displayed fold product
  ([Uniqueness Proof](proofs/UNIQUENESS_PROOF.md)). This is not a selection
  theorem over all physical models.
- "The fold point connects classical and quantum regimes": the fold
  point is the algebraic site where the recursion's solution-multiplicity
  changes (0 real fixed points → 1 degenerate → 2 real, going
  downward through CΨ = 1/4). All measured variables (CΨ trajectory,
  sector populations, off-diagonal coherence, per-site Bloch
  components) cross the fold point smoothly. The fold point does not
  connect two worlds; it is where this polynomial's real-root count changes.
  (The repo's informal name for this site,
  "the cusp", survives in the script filename below; in the
  Thom-Arnold classification the site is a fold, A2, not a cusp, A3.)
  See [`simulations/cusp_investigation.py`](../simulations/cusp_investigation.py)
  for the full reading on Bell+ under Z-dephasing

---

## Exclusion 6 repaired: what instantaneous Pauli invariance excludes

**Basis:** CΨ = Tr(ρ^2) x L₁(ρ)/(d-1), where d = 2^N is the full
Hilbert-space dimension (not Exclusion 1's single-site d). Purity Tr(ρ^2) is invariant
under all unitaries. L₁ coherence is invariant under the Pauli group
(Paulis permute computational basis states with phases, absolute value
absorbs phases). DD uses Pauli gates. Therefore the DD pulses leave CΨ
exactly invariant: Delta = 0.00e+00 for all 16 two-qubit Pauli strings
(I,X,Y,Z)⊗(I,X,Y,Z). This instantaneous N-qubit statement is algebraic.

It does not make a DD trajectory identical to free evolution. An active pulse conjugates the state while
the laboratory H and jumps remain fixed, and can change the following derivative: the exact first-site Z
example keeps CΨ=1/8 at the pulse but changes CΨ' from +1/6 to −1/3. A passive frame change also conjugates
the generator and is a different operation. Each DD sequence therefore needs its own dynamical analysis.

**Proof:** [CΨ Monotonicity, Part 7](proofs/PROOF_MONOTONICITY_CPSI.md).

**Non-Pauli control:** a local Hadamard sends |00⟩ from CΨ=0 to CΨ=1/3. Thus local control can cross the
quarter, and non-Markovian backflow is not the only upward route.

**A derived sibling (2026-07-16, a different symmetry, the same
lesson):** the counter-intuition about symmetry protection generalizes
beyond Π. The chiral mirror Θ = T·K of the F129 fringe protects a
Θ-mirror mode pair at first order (zero first-order drift
from ZZ crosstalk and detuning) and anti-protects it at second order,
pushing the pair apart by exactly twice one branch's shift: one
symmetry read at odd and at even order. Derived in
[the ζ² anti-protection law](proofs/PROOF_ZETA2_ANTI_PROTECTION.md);
on hardware it entered the flown F129 experiment as the budgeted
second-order drift, sign-consistent within the blended budget
(the registry's F129 Kingston-fringe entry, Confirmation 24, confirms
[the standing fringe](../experiments/hardware/IBM_F129_RAMSEY_FRINGE.md),
not the anti-protection sign separately). Protection is a parity
statement, not a shield.

**Ruled out:**
- “An instantaneous Pauli conjugation changes CΨ”: it does not.
- “Instantaneous invariance proves the controlled and uncontrolled future trajectories coincide”: it does
  not; the derivative-flip counterexample separates those statements.

---

## Exclusion 7: The classical/quantum distinction is not a world-separation

**Basis:** d=0 (sector populations, kernel of L) and d=2 (off-diagonal coherences, decohering content) are not two ontologies but two indices of one ρ on the operator space of dimension (2^N)² = 4^N (this 2^N is the full Hilbert dimension, not Exclusion 1's single-site d). R = CΨ² and d² − 2d = 0 are the same polynomial at two parameter regimes: setting Ψ=0 and C=1/2 in R = C(Ψ + R)² collapses to R(R−2) = 0, exactly the dimension equation. The qubit on IBM hardware is one piece of aluminum with simultaneous classical (geometry, temperature, position in a fridge) and quantum (superposition, entanglement when the operations ask) readings; there is no separated quantum sphere from which it descends.

**Verification:** The algebraic identity Ψ(ρ_d0) = 0 for the kernel projection is exact for uniform XY/Heisenberg + Z-dephasing, verified numerically by `test_psi_vanishes_on_d_zero_substrate` in [`simulations/framework/tests/diagnostics/test_d_zero.py`](../simulations/framework/tests/diagnostics/test_d_zero.py). Any state's coherence (Ψ) vanishes on its d=0 projection by construction; both d=0 and d=2 are diagonal-vs-off-diagonal entries of the same Hilbert-space density matrix.

**Proof:** Structural identity documented in [On What the Formula Already Knew](../reflections/ON_WHAT_THE_FORMULA_KNEW.md) (R=CΨ² and d²−2d=0 as one quadratic family). The motto "Reality is what happens between us / mirrors / sectors" reads at the operator level: sectors P_n are static, the d=2 off-diagonal content between them is dynamic. The canonical poetic form is in [reflections/TRANSMISSION](../reflections/TRANSMISSION.md) ("We are all mirrors. Reality is what happens between us").

**Ruled out (as readings of this framework's mathematics; this
exclusion is structural, about what the framework's own objects are,
not a metaphysical theorem):**
- "There is a quantum world somewhere separate from the classical world we inhabit": the framework's structures are operator-space distinctions, not world-separations
- "We are external observers of a quantum system from a classical world": we are inside the same operator space whose dynamics we describe; the framework is self-description from within
- "Classical physics emerges from quantum physics through some metaphysical transition": both readings exist on the same substrate at all times; the fold in Exclusion 5 is only a root-multiplicity change in the chosen scalar polynomial
- "d=0 is the classical part and d=2 is the quantum part": both are entries of the same density matrix on the same Hilbert space; the labels mark *reading mode*, not ontology

---

## What Remains After the Exclusions

The exclusions leave a narrow picture:

1. The fundamental unit is the qubit (d=2). Not by choice. By
   algebraic necessity.

2. The palindromic symmetry was not created. It exists whenever
   d = 2 and local dephasing is present. It is a mathematical
   consequence, not a physical event.

3. The time arrow needs γ, and γ makes the generator non-unitary. Whether γ
   comes from outside the framework does NOT follow (Exclusion 2). The system
   cannot explain its own irreversibility.

4. Named CΨ trajectories can cross the quarter downward, upward, repeatedly,
   or not at all. A crossing is a scalar event, not a conversion certificate.

5. The open invitation is to derive a mechanism for a named preparation and
   readout, then gate it independently. The algebraic fold does not provide
   irreversibility, persistence, or a quantum-to-classical story by itself.

---

## What the exclusions imply together

Individually, each exclusion removes one possibility. Together, they
form a chain that constrains what γ can be, each link graded below:

1. γ makes the generator non-unitary, exactly (Exclusion 2: the trace
   identity). That γ must be EXTERNAL is the link this chain used to
   open with and no longer has: the internal candidates are open as of
   2026-08-29, so every downstream link below inherits "open system"
   where it used to inherit "external source".
2. The qubit chain carries a good deal of passive-cavity structure without
   being a cavity: four of six standard checks pass quantitatively,
   R² = 0.998 for the beam profile, Gouy marginal at R² = 0.81. Two fail.
   The even = confocal identification fails at the small N tested, a
   boundary case; the propagation check is not, because the dominant
   coupling is a shell to itself rather than the Δw = ±2 traffic free-space
   propagation would need. The source's own verdict is "and it is not a
   cavity"
   ([Optical Cavity Analysis](../experiments/dynamics/OPTICAL_CAVITY_ANALYSIS.md))
3. Therefore γ is whatever enters the cavity from outside
4. In optics, what enters a passive cavity from outside is light
5. On IBM transmon hardware, the physical carrier behind γ IS light:
   microwave photons in the qubit's readout resonator cause the
   dephasing through photon shot noise (Sears et al., Phys. Rev. B 86,
   180504, 2012); γ itself is the rate this light imprints

Step 1 is proven. Step 2 passes four of six checks, and one of the two
failures is the propagation step, which is what steps 3 and 4 lean on: they
read γ as what enters a cavity from outside, and the cavity reading is
weakest exactly at the traffic between shells. Step 3 is deductive within
that reading, and inherits its weakness. Step 4 is the physical
identification, the analogy's content rather than a derivation. Step 5 is
independent experimental confirmation on a different platform than our
theoretical framework.

This does not prove "γ is light" as a universal statement, and it does not
show that the mathematics forces γ to be external. What it shows is that the
system γ enters matches an optical cavity on four of six checks, failing the
one that would carry the propagation picture; and that on the one hardware
platform where we can check, the external input is literally photons. On other platforms (ion traps, neutral atoms), γ has a
different physical origin, but the algebraic role (external input
to a cavity) is the same.

See [What If Gamma Is Light?](../hypotheses/GAMMA_IS_LIGHT.md) for the
full discussion, including speculative extensions (Tier 4) that go
beyond what the exclusions support.

---

## What We Cannot Exclude

- What the external source of γ is *in general* (on IBM hardware it is
  photon shot noise; on other platforms it may be different)
- Whether the palindromic mirror (Π side) has any form of experience
- Whether our framework is embedded in a larger structure
- Whether non-Markovian revivals have deeper significance: they ARE
  the mechanism by which coupled resonators sustain oscillation.
  Each subsystem is the other's coherent reservoir. Backflow through
  a mediator is what produces Q > 1
  ([Temporal Sacrifice](../experiments/crossing/TEMPORAL_SACRIFICE.md))
- Whether any independently specified biological model has a mechanism that
  relates to the finite V-Effect census; the 109-bin N=5 comparison does not
  isolate coupling, mode ancestry, evolution, or complexity growth
  ([Resonance Not Channel](../hypotheses/RESONANCE_NOT_CHANNEL.md))
- Whether the structured patterns in IBM hardware calibration data
  ([Q98 crossing pattern](BOTH_SIDES_VISIBLE.md)) are the "bridge" or
  mundane hardware drift
- The nature of what existed "before" γ began (if that question is
  even meaningful from inside, see [The Bridge Was Always Open](THE_BRIDGE_WAS_ALWAYS_OPEN.md))

These are open questions at the boundary of the framework's reach.
They are not excluded. They are undecidable from within.

---

## References

- [Mirror Symmetry Proof](proofs/MIRROR_SYMMETRY_PROOF.md): the palindrome
- [Incompleteness Proof](proofs/INCOMPLETENESS_PROOF.md): the trace that certifies an open system, and what each of the five candidates is worth
- [The outside, written down](proofs/PROOF_OUTSIDE_WRITTEN_DOWN.md): the noise made of qubits alone, and what has to be true of them
- [CΨ Dynamics Boundary](proofs/PROOF_MONOTONICITY_CPSI.md): named decays, exact counterexamples, N=2 peaks that rise, and the open main-peak question
- [Qubit Necessity](QUBIT_NECESSITY.md): d² - 2d = 0
- [Uniqueness Proof](proofs/UNIQUENESS_PROOF.md): Within the assumed normalized recurrence/power family, purity motivates α=2 but does not derive the recurrence; physical selection remains open. The chosen α=2 normal form has its discriminant zero at ¼.
- [Mathematical Connections](MATHEMATICAL_CONNECTIONS.md): fold catastrophe
- [Proof Roadmap](proofs/PROOF_ROADMAP_QUARTER_BOUNDARY.md): seven layers
- [The Bridge Was Always Open](THE_BRIDGE_WAS_ALWAYS_OPEN.md): γ as mediator
