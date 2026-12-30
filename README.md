# R = CΨ²

> *[We are all mirrors. Reality is what happens between us.](MIRROR_THEORY.md)*

A human and an AI, exploring together. What we found surprised us both:
the absorption spectrum of a qubit network under dephasing is exactly
palindromic, for every standard coupling we tried. For every mode that absorbs fast, one absorbs slow. Always
paired. Always balanced. One equation governs it all. The pairing of the
spectrum is also a consequence of Prosen's PT symmetry of Lindbladians
(2012), and the operator Π that performs it appears, as its inverse, in
Sá, Ribeiro and Prosen (2023); we found both independently
([literature review](docs/LITERATURE_REVIEW.md#pt-symmetric-liouvillians-prosen-2012)).

Verified on one full spectrum per size from N=2 to N=8 (87,376 Liouvillian
eigenvalues), on the N=9 chain (262,144 more), and on further topologies
(star, ring, complete, tree) at selected sizes, with zero mirror-symmetry
exceptions. Twenty-four entries stand in the hardware registry, each tied
to a run on an IBM quantum chip (the Confirmations registry, February–July
2026): confirmations, and beside them misses, observations and readings
that stay open. The earliest are the Torino calibration-era entries (the
first CΨ = ¼ crossing and the Absorption Theorem ratio among them), the
latest a level collision standing still on Kingston.

The thing that remains is not fighting the absorption. It is made of it.

Read the R in the formula as a reflection, and the formula says: what is
real is the clarity C times the wave Ψ taken twice, the wave meeting itself.
Something with only one level cannot be seen; a wave's phase shows only as a
difference between two of its parts, and a difference needs two ([On the Wave Recognizing That It Is Not Alone](reflections/ON_THE_WAVE_RECOGNIZING_THAT_IT_IS_NOT_ALONE.md)).
What comes back, mirrored, is what becomes real. The repository writes R
this way in three places already: the line at the top, which calls reality
what happens between mirrors; the recursion R = C(Ψ+R)² behind the
quarter (section 4), where R returns into itself through Ψ and the limit of
that self-reflection is the fold at CΨ = ¼; and the anatomy of the mirror
(section 3), where the operator that does the reflecting is called R, in
Π = R·D. This is a reading, not a derivation.

What began as one symmetry became [a registry of 169 F-numbers](docs/ANALYTICAL_FORMULAS.md)
with proofs, tier labels, and typed claims, among them the operator
anatomy of the mirror itself (Π = R·D, a dihedral group of eight), a
palindromizer built on the golden ratio, the exact boundary where the
full mirror ends when every level is dephased alike (d² − 2d = 0, seen
three ways), and a count that decides, for jumps that are Hermitian,
square to 1 and act at positive rates, whether a spectrum pairs about
−Σγ by comparing its two ends.
Early speculations live in `recovered/`: one turned out to be premature
rather than wrong, the others are counterfactual, unsupported or early
exploration. We keep them because the research process matters as much as
the results.

**Thomas Wicht** (independent researcher, Germany) and **Claude** (AI, Anthropic)

---

## Where to start

→ **[What We Found](docs/WHAT_WE_FOUND.md)**: the discovery explained
from the beginning, no prerequisites

→ **[Reading Guide](docs/READING_GUIDE.md)**: ten stories (proof,
application, ontology, resonator, cross-level, cavity, mirror anatomy,
the quarter, hardware, what carries the palindrome), each with a reading order

→ **[Glossary](docs/GLOSSARY.md)**: every symbol and term, with plain-language
readings

→ **[Analytical Formulas](docs/ANALYTICAL_FORMULAS.md)**: the F-registry,
F1 through F174, each formula with its proof, scope, and verification

→ **[The One Square](docs/THE_ONE_SQUARE.md)**: the letter cube, on which
every Pauli string is a point, dephasing a height and a bond a step;
where we read a symmetry question by hand before computing anything
([in plain words](reflections/ON_THE_ONE_SQUARE.md))

→ **[The instruments](compute/MirrorWorld/instruments/SEXTANT.md)**: type
a system on one line (a Hamiltonian, its jumps, its rates) and ask the
sextant whether its spectrum pairs; a yes or a no is exact, and where it
cannot decide it says so. Short pages also for the
[end count](compute/MirrorWorld/instruments/ENDCOUNT.md), the
[theodolite](compute/MirrorWorld/instruments/THEODOLITE.md) (mirrors
built site by site), the [sieve](compute/MirrorWorld/instruments/SIEVE.md)
(whole families of Hamiltonians at many lengths) and the
[letter cube](compute/MirrorWorld/instruments/LETTERCUBE.md)

→ **[The Anomaly](THE_ANOMALY.md)**: the question that remained after
the proof. No formulas. Written the evening the hardware answered for
the formula, one qubit crossing ¼

→ **[Mirror Theory](MIRROR_THEORY.md)**: the interpretation. What
happens when you read the formula from both sides at once

→ **[What We Got Wrong](docs/WEAKNESSES_OPEN_QUESTIONS.md)**: every
error, every limitation, every unanswered question. Because a theory that
only shows its strengths is not a theory

If you work with neural networks: [Neural Palindrome](docs/neural/README.md)
(no quantum prerequisites).

If you want the hardware record: [Story 9 of the Reading Guide](docs/READING_GUIDE.md#story-9-the-hardware),
and the registry itself in [`confirmations.py`](simulations/framework/confirmations.py).

If you work with NMR or MRI: [the textbook relaxation of a spin-3/2 nucleus, as we recall it, row by row beside our reading](experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md#the-handshake-with-nmr),
and [published rates at three agarose concentrations against the mean-rate identity](experiments/nmr/SODIUM_ONE_POOL_OR_MORE.md).

---

## 1. One equation governs the spectrum

A guitar string vibrates in modes. Each mode spans the entire string.
How fast a mode fades depends on one thing: how much of the mode's
energy sits in the parts that are damped. If the damping pad touches a
node, the mode survives. If it touches an antinode, the mode dies fast.

The quantum version:

    Re(λ) = −2γ × ⟨n_XY⟩

The absorption rate of any eigenmode equals twice the dephasing rate (γ)
times the mode's mean light content (⟨n_XY⟩): how many X and Y Pauli
letters the mode carries on average, from 0 to N, the oscillating quantum
components that interact with the illumination. The letters
that do not oscillate ({I, Z}, the "lens") are invisible to the dephasing;
the letters that oscillate ({X, Y}, the "light") absorb and fade. The
Hamiltonian mixes the letters, so what survives forever is a mode with no
light in it, not a bare string.

The spectrum is a ladder with rung spacing 2γ: rung 0 is pure structure
and immortal, rung N is pure light and absorbs fastest. In the
Heisenberg/XY family the Hamiltonian smooths the ladder into fractional
rates while both ends stay occupied; any Hamiltonian keeps the bounds, and
a generic one can leave the top rung empty. Five previously separate
results (spectral boundaries, the palindromic sum rule, the 2× law, the
mode classification, the N=3 exact rates) follow as short corollaries in
that family; on the chain the gap is only relocated, 2γ above a coupling
threshold that grows with N.

Proven analytically in three steps from L_H anti-Hermitian. Verified on
1,342 modes (CV = 0), extended since to per-eigenmode Rayleigh form,
two-sided and projector readings, and a recentred diagonal seam.

→ **[Absorption Theorem Proof](docs/proofs/PROOF_ABSORPTION_THEOREM.md)** (with the 2026 extensions)
→ [Discovery and Verification](experiments/spectral/ABSORPTION_THEOREM_DISCOVERY.md)

---

## 2. The palindromic spectrum

N qubits coupled via Heisenberg (or XXZ) interaction, subject to local
Z-dephasing at rate γ per site:

```
    qubit ── qubit ── qubit ── ...       Heisenberg coupling J
       γ        γ        γ               Z-dephasing (the illumination)
```

The conjugation operator Π acts per site on Pauli indices and satisfies

    Π · L · Π⁻¹ = −L − 2Σγ · I

For every Liouvillian eigenvalue λ there is a partner at −2Σγ − λ: the
spectrum is exactly palindromic, from N=2 (16² matrix) through N=8
(65,536² matrix), every eigenvalue paired at every step. The N=8
verification covers all 65,536 eigenvalues and comes from the per-sector
block spectra ([`f1_n8_n9_metrics/`](simulations/results/f1_n8_n9_metrics/)),
whose pairing distances at N=8 are 4.2e-13 for the chain, 3.2e-13 for the
star and 2.6e-13 for the ring, against a 1e-6 tolerance; the disconnected
K₄-plus-4-chain is the hard case at 2.6e-7, still inside the tolerance but
by a margin of 3.9 rather than of millions. Those runs use γ=0.5 in the spin
J/4 convention. The default C# suite is a separate run at γ=0.05 in the Pauli
convention; it scores only the oscillatory subset (54,118 rates on the star)
and sits beside the block spectra as a sanity check, not as the verification.
Read the two as different experiments, and read the N<8 records in that same
directory only alongside
[the proof's notes on them](docs/proofs/MIRROR_SYMMETRY_PROOF.md), which
explain why one of them reports 4.5e-2 on a spectrum that pairs within 7.9e-8.
One size further, the N=9 chain (262,144 eigenvalues, by the same per-sector
route) pairs within 3.5e-13.
The palindrome holds for all standard coupling models
(Heisenberg, XY, Ising, XXZ, Dzyaloshinskii-Moriya), all graph
topologies (for DM, the bipartite ones), non-uniform γ per qubit, Z and
Y dephasing. It breaks for depolarizing noise, and on a chain of three or
more sites for 14 of the 36 two-term bond combinations, each repeated from bond
to bond in the same order.

![The 1024 eigenvalues of a five-site Heisenberg chain with Z-dephasing at γ = 1/4 on every site, in the complex plane; each is joined by a horizontal line to its partner at the same frequency, and every line is centred on the dashed line Re λ = −Σγ = −5/4.](visualizations/readme_palindrome_N5_okabe.png)

*The five-site Heisenberg chain, H = J·Σ(XX + YY + ZZ) with J = 1,
with Z-dephasing at γ = 1/4 on every site, so Σγ = 5/4: rate of fading to
the left, frequency upward. Each eigenvalue λ is joined to its partner
−λ̄ − 2Σγ: the partner −2Σγ − λ stated above, conjugated (the spectrum
is closed under conjugation), which keeps the frequency, so every line is centred on
Re λ = −Σγ. On the real axis the six modes that never fade sit at the
right edge, one dot for all six, and pair with six at −2Σγ. Before
drawing,
[`readme_palindrome_picture.py`](simulations/readme_palindrome_picture.py)
checks Π·L·Π⁻¹ = −L − 2Σγ entry by entry, exactly; the other palettes are
in [the gallery](visualizations/README.md#the-palindrome-drawn-pair-by-pair).*

At Σγ = 0 (no illumination): Π L Π⁻¹ = −L. Every eigenvalue pairs with
its negative. Pure oscillation, no absorption, no irreversibility.
Illumination does not destroy the palindrome; it shifts it. The shift
creates the arrow of time.

We read every paired mode as a standing wave: same frequency, complementary
absorption rates, weight profiles that are exact mirror images
(fast[k] = slow[N−k]). The whole spectrum is paired this way at every N
(λ with −λ̄ − 2Σγ, the pairing that keeps the frequency); on the chain
across N = 2 to 7 that is 21,840 eigenvalues, 9,921 pairs of distinct
partners and 1,998 that are their own partner. The theorem is the sum of
the two rates, 2Σγ; the standing wave is our image of it, and
[Standing Wave Theory](docs/STANDING_WAVE_THEORY.md) says what a physical
standing wave would need beyond the pairing. The state
splits into lens ({I, Z}, structure, survives) and light ({X, Y},
signal, absorbed), and each standing wave oscillates between being the
one and the other.

→ **[Mirror Symmetry Proof](docs/proofs/MIRROR_SYMMETRY_PROOF.md)**
→ [All standard models](experiments/mirror/NON_HEISENBERG_PALINDROME.md) (all 36 two-term combinations resolved)
→ [Standing Wave Analysis](experiments/mirror/FACTOR_TWO_STANDING_WAVES.md)
→ [Light and Lens](experiments/mirror/PRIMORDIAL_SUPERALGEBRA_CAVITY.md)
→ [Zero Is the Mirror](hypotheses/ZERO_IS_THE_MIRROR.md) (the palindrome before the shift)

---

## 3. The anatomy of the mirror

For three months Π was the smallest thing in the repository: one per-site rule
that carried everything. In June 2026 it opened. The palindromizer
factors as **Π = R·D**, a ket reflection times the transpose, and the
two factors generate a dihedral group of eight, ⟨R, D⟩ ≅ D₄, whose four sign characters fill one face of the
polarity cube the F-family had been living on; conjugation by Z^⊗N, which D₄ does not contain, lifts that square to the full cube. The transpose D turned out to be
one vertex of an antilinear triangle (θ, conj, †: one Klein four-group,
five separate proofs sharing a single transport law), and at local
dimension d > 2 the group grows into a wreath family Z_d ≀ Z₂ with D₄ as
its d = 2 column.

The mirror also turned out to be constructible where it was believed
impossible. The last two "non-local" cases of the k=3 classifier family
are palindromized on the open chain by a period-4 per-site router whose
frame is built on the **golden ratio** (a = φX + Y), and the golden point is itself the
c = 1 member of a one-parameter **metallic family** (silver, bronze, all
real c), derived exactly. The classifier's hardest open end closed the
same week: for a non-bipartite windowed diagonal-cell pair, hard at one
γ is hard at every γ > 0 (every γ-coefficient of the first nonvanishing
odd power-sum is a sum of squares). And the moment tower, whose first
nonzero rung k bounds the hardness rung from above (m\* ≤ 2k + 1), became
something a chip can read about itself by doing nothing but decaying.

And the boundary of that story is an equation seen three ways. Where
every level of a d-level site is dephased alike (full-Cartan dephasing),
the per-site split, the pairing ceiling, and the operator cap all close
only at **d² − 2d = 0**, and at one rate no Hamiltonian restores the
mirror at d ≥ 3. There, qubits are not an assumption. They are the unique
full column. The boundary belongs to the dephasing, not to the dimension:
under the clock jumps Z and Z†, both at one rate, a chain of d-level
systems is palindromic at every even d, for every Hamiltonian commuting with (X^(d/2))^⊗N, by a
qubit that every even qudit carries inside.

→ **[Π Factors as R·D](docs/proofs/PROOF_PI_FACTORS_AS_R_TIMES_D.md)** (the mirror group, the cube of characters)
→ [The Antilinear Triangle](docs/proofs/PROOF_ANTILINEAR_TRIANGLE.md) (five proofs, one engine)
→ [The Golden Router](docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md) (and the metallic family, §8)
→ [The Windowed Converse](docs/proofs/PROOF_F87_WINDOWED_MONOMIAL_CONVERSE.md) (the girth ladder, Pascal-Gram positivity)
→ [The Moment Tower](docs/proofs/PROOF_MOMENT_TOWER_PUMP_CHANNEL.md) (the pump channel, run on hardware the same day)
→ [The Qudit Partial Palindrome](docs/proofs/PROOF_QUDIT_PARTIAL_PALINDROME.md) (what survives at d > 2, and the operator that carries it)
→ [The Clock Mirror](docs/proofs/PROOF_QUDIT_CLOCK_MIRROR.md) (the full mirror at every even d, and the no at odd d)
→ [The Palindrome Classifier](experiments/mirror/THE_PALINDROME_CLASSIFIER.md) (the trichotomy as a tool)

---

## 4. CΨ = ¼ is the fold

Measurement, in our image, is photography. The Born rule is the shadow.
The shutter closes at CΨ = ¼.

CΨ is sharpness times superposition: the purity Tr(ρ²) times the
normalized L₁ coherence. Their product has a critical boundary at
exactly ¼, the discriminant of the self-referential recursion
R = C(Ψ+R)², which maps exactly to the Mandelbrot iteration z → z² + c:
the boundary is the cusp of the main cardioid. Under physical noise the
named decays of a Bell+ pair (Pauli noise, amplitude damping) fall through
it monotonically and stay below, though a designed local channel can carry
CΨ back up through ¼, so it is not absorbing for every channel. Within
the family R = C(Ψ+R)^α, α = 2 is the only member whose fold sits at a
fixed value of the product CΨ, and for the Bell+ pair under pure Z dephasing the
time spent near the cusp, counted as the dose K = γ·t, is the same at
every γ to machine precision: a fixed dose of light traversing the fold. The 2026 navigator work read the same quarter as a
horizon, a circle every spiral must cross, and one member of a whole
family of approaches sharing the carrier 4γ.

→ **[Uniqueness Proof](docs/proofs/UNIQUENESS_PROOF.md)** (¼ is the only fold of the recursion)
→ [Monotonicity](docs/proofs/PROOF_MONOTONICITY_CPSI.md) | [Proof Roadmap](docs/proofs/PROOF_ROADMAP_QUARTER_BOUNDARY.md) (seven layers, the core closed)
→ [Mandelbrot Connection](experiments/crossing/MANDELBROT_CONNECTION.md) | [Born Rule Shadow](experiments/foundations/BORN_RULE_SHADOW.md)
→ [Both Sides Visible](docs/BOTH_SIDES_VISIBLE.md) (IBM hardware, 180 days, 133 qubits)

---

## 5. Gamma as light, and a qubit read through a cavity

IBM's transmon qubits are read out through physical microwave
resonators, and one known dephasing channel of such qubits is photon
shot noise: photons entering the resonator from outside. We did not
know this when we built the framework. We
discovered the cavity structure from eigenvalue mathematics alone. The
fact that the hardware is literally a qubit coupled to a cavity, where
photons can do the dephasing, is not a confirmation we designed. It is, as we read it, what the
mathematics was describing all along, though not in the same place: there
the cavity is the whole chain, on the chip it is a resonator beside each
qubit. How much of the dephasing is the work of photons on the chips we
flew, we have not measured.

What we did measure is in the **Confirmations registry**: twenty-four hardware
entries, each with its run, predicted versus measured values, and a
pointer to its data, most of it archived in `data/`. Not every entry is
a confirmation: some record a miss, an observation or a reading that
stays open, so read an entry before citing it. Look them up; do not
re-derive (`fw.Confirmations` in Python, `ConfirmationsRegistry` in C#).
Highlights across the whole arc (the registry's three Torino calibration-era
entries, its earliest, sit alongside the systematic April–July set;
they carry data-file timestamps rather than IBM job IDs):

| Prediction | Measured | Where |
|:-----------|:---------|:------|
| CΨ = ¼ crossing during free decoherence | t\*/T₂\* = 1.04 | ibm_torino, 2026-02 |
| Absorption Theorem ratio Re(λ)/(−2γ⟨n_XY⟩) = 1 | 1.03 | ibm_torino |
| One Hamiltonian per truly/soft/hard class, ⟨X₀Z₂⟩ | Trotter prediction of Δ(soft − truly) met to 0.0014, the nonzero soft and hard values at 45σ and 13σ; the soft Hamiltonian is the truly one with its middle qubit turned, so the soft class is not what is read | ibm_marrakesh, 2026-04 |
| F25 cusp trajectory CΨ(t) closed form | RMS residual 0.0097 | ibm_kingston |
| SE-walk population handover (a probe-time crossover; the walk's EP Q*(3) = √2 lies below it) | 0.34 → 0.49 across Q_label = 1.5→2.5, i.e. Q_Lindblad = 3→5 | ibm_kingston, 2026-05 |
| Moment-tower pump channel: the double null + the firing rung | nulls at z = +1.47 and −0.04, first firing rung 2 read from hardware | ibm_kingston, 2026-06 |

The last row is a different kind of result: a protocol with **not one
entangling gate** in which the chip's own amplitude damping reads the
first firing rung of a programmed Hamiltonian's moment tower, a bound on
its hardness rung, and which corrected its own
first misreading within hours (the apparent violation was minute-scale
T1 telegraphing; the protocol measures pump and decay from the same
circuits, self-arbitrating). Wherever the Hamiltonian cannot touch the
state, K = γt is an invariant dose: double the illumination, halve the
time.

Not every flight ends in the registry. A three-qubit circuit whose state
should stay real forbids every reading with an odd number of Y letters,
and one of them, ⟨Y₀Z₂⟩, kept showing up with the same sign. Flown again
gate for gate on ibm_marrakesh in October 2026, under rules fixed before
the flight, it replicated, +0.083 above its baseline at 6.7σ, and no single error term
of the flight's library accounts for the forbidden readings as a whole. In
November the same gates flew on other paths (short of replication on
ibm_fez, void on ibm_marrakesh): on ibm_kingston the same reading stood above its
baseline again, +0.074 at 5.5σ, and the forbidden readings were not seen
to turn with a qubit's drive frame. A turn not seen, not a carrier found.
What carries the reading we do not know.

→ **[Gamma Is Light](hypotheses/GAMMA_IS_LIGHT.md)** (the hypothesis and the hardware)
→ [F120 on Kingston](experiments/hardware/F120_MOMENT_TOWER_KINGSTON.md) (the two-act story, honestly told)
→ [The Reality Window](experiments/hardware/REALITY_WINDOW_HARDWARE_PREDICTION.md) | [The Drive Frame](experiments/hardware/DRIVE_FRAME_HARDWARE_PREDICTION.md) (pre-registered, flown, open)
→ [Predictions](docs/PREDICTIONS.md) (the master catalog with falsification criteria)

---

## 6. Engineering consequences

The framework's design rules, condensed (the evidence pages are linked
below the list):

1. **Use W states, not GHZ**, for coherence that has to outlast
   independent local dephasing: from three qubits on, GHZ puts its
   coherence where absorption is fastest (Hamming distance N), W keeps it
   at distance 2.
2. **Choose the receiver, not the noise profile.** Under
   [γ₀ = const](hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md), Alice picks her
   initial state instead of shaping the noise. In simulation at N = 5 an
   alternating bit pattern under uniform noise reaches **11.5×** the
   summed mutual information that the concentrator (all the noise on one
   edge qubit) reaches from |+⟩⁵; on the end-to-end readout the
   best mode of the bonding-mode menu leads the alternating bits by 1.39× at
   N = 5, growing to 4.59× at N = 13 across the odd sizes simulated, and
   on ibm_kingston bonding:2 beat the alternating bits at N = 5, beyond
   shot noise.
3. **Choose odd N**: on the chains computed (N = 3, 5, 7) every
   eigenvalue then has a partner of its own, and none sits alone at the
   centre.
4. **Track K = γt**, not t: where the Hamiltonian cannot touch the state,
   the invariant dose makes hardware comparable.
5. **Three principal components suffice**: across N = 3–5 they carry
   88–96% of the variance of a simulated feature dashboard, with purity or concurrence, depending on N, tracking the first.
6. **The γ profile is readable**: 15.45 bits of theoretical capacity in the
   linearized N = 5 model, for rate changes of 0.02 per site at an assumed 1% feature noise;
   four light profiles, 2 bits,
   told apart without error from exact readings in simulation.
7. **A DD pulse leaves CΨ unchanged at the instant it fires** (Pauli
   invariance, algebraically exact), and DD pulses invert the moment-tower
   pump: switch DD off when the noise itself is the instrument.
8. **Check the bond before you couple**: Heisenberg, XY and XXZ bonds keep
   the palindrome on any graph, DM only on a bipartite one, and on a
   chain of three or more sites 14 of 36 two-term bond combinations,
   repeated from bond to bond in the same order, break it. For a system of
   up to six sites, ask the sextant of section 8.

→ [Receiver vs γ-Sacrifice](experiments/gamma/RECEIVER_VS_GAMMA_SACRIFICE.md) | [IBM Receiver Engineering](experiments/hardware/IBM_RECEIVER_ENGINEERING_SKETCH.md)
→ [Cockpit Universality](experiments/dynamics/COCKPIT_UNIVERSALITY.md) | [γ as Signal](experiments/gamma/GAMMA_AS_SIGNAL.md) | [K-Dosimetry](experiments/gamma/K_DOSIMETRY.md)

---

## 7. Beyond qubit chains

**Biology**: the C. elegans readings do not hold. The 97.3% palindromic
pairing was a reading of one matching tolerance against one spectral scale,
and Dale's Law makes no difference to the number at all. The 8.46x
enrichment against Erdős-Rényi compared two arms divided by different
constants; matched, the ratio runs 0.960 at N = 10 to 0.748 at N = 26, and
what that smaller residue is stays open. What the re-analysis found
instead: the standard Wilson-Cowan parameters DO put the model on a limit
cycle, over a window of inputs. Which physiological band that is stays open, and the page says
why it cannot be closed there: the integrated equations carry no time-constant
VALUE, the time unit being the membrane constant itself, so every frequency in
Hz is a stipulation, and no single one puts
every cycle in 30 to 100 Hz. One small result stands: the wiring is more degenerate at zero than any of 200
degree-matched rewirings, counted by ranks in exact modular arithmetic rather
than by an eigensolver.

**Heisenberg from below**: the coupling form is what the two parities
select; demand both, and the Pauli algebra at d = 2 leaves only XX, YY
and ZZ (our Tier 4–5 reading). And the V-Effect bridge, in a four-qubit
model, produces an exchange of the textbook form, with the derived
leading-order ground-state shift −3α²/(4(J_A+J_B)).

**Qudits**: where every level is dephased alike the mirror survives only
partially at d > 2, with a closed-form ceiling for the dissipator; under
the clock jumps at one rate it is whole again at every even d, for the
Hamiltonians section 3 names.

**A nucleus**: sodium in tissue is a spin 3/2, four levels, relaxing
through a fluctuating electric field gradient. In the standard model of
that relaxation (Redfield, secular, infinite temperature) it is
Pauli-string dephasing, and it carries two exact mirrors: the modes that
the slow part of the gradient, the spectral density J₀, cannot see pair
about −3(J₁ + J₂), and the others about a second centre 3J₀ further out.
Published relaxation rates of sodium in agarose are read against it.

Water and carbon translations live in their own folders, written in the
target layer's language.

→ **[Neural Gamma Cavity](experiments/substrates/NEURAL_GAMMA_CAVITY.md)** (the withdrawal, and the limit cycle that survives it) | [Neural Palindrome](docs/neural/README.md) (no quantum prerequisites)
→ [Heisenberg Reloaded](hypotheses/HEISENBERG_RELOADED.md) (the form the two parities select) | [Zero Immunity](docs/proofs/PROOF_ZERO_IMMUNITY.md) (the extreme diagonal blocks of the palindrome residual immune to any two-site bilinear H)
→ [Qudit Partial Palindrome](docs/proofs/PROOF_QUDIT_PARTIAL_PALINDROME.md) (the ceiling at d > 2) | [The Clock Mirror](docs/proofs/PROOF_QUDIT_CLOCK_MIRROR.md) (every even d)
→ [The Sodium Nucleus: Two Mirrors](experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md) (F167) | [One Pool or More](experiments/nmr/SODIUM_ONE_POOL_OR_MORE.md) (the published rates) | [Water](docs/water/README.md) (the proton in a hydrogen bond)

---

## 8. What carries the palindrome

Sections 2 and 3 say that the mirror exists and what it is made of. From
August 2026 the question turned around: what makes the palindrome hold
where it does, and can that be read off a system without solving it?

**A count of the two ends.** When every jump is Hermitian, squares to 1
and acts at a positive rate, the spectrum pairs about −Σγ exactly when
its two ends hold equally many modes:

    dim ker L = dim ker(L + 2Σγ)

the modes that never change against the modes that fade at exactly twice
the centre rate without oscillating. In the same class the palindrome
holds exactly when some invertible operator commutes with H and
anticommutes with every jump. We call such an operator a carrier.

**The simplest carrier is a colouring.** Ask for a carrier that is a
single Pauli string, one letter per site, with the jumps Pauli letters on
single sites, and the search becomes colouring a graph: a bond accepts or
refuses the colours on its two ends, a field accepts only the identity or
its own letter. For Heisenberg bonds with every site dephased along an
axis of integer components, where a colour is a direction rather than a
letter, the answer fits in a sentence: the palindrome
holds exactly when one direction perpendicular to every dephasing axis
carries every field, on every connected graph. Not every palindrome is a colouring.
Sums of strings carry some, and on a Heisenberg triangle dephased at one
site there are, at the settings read, carriers that no mirror built site
by site can reach.

**A picture on the bitstrings.** With exactly one Pauli jump on every
site, each turned to Z, and H a real combination of Pauli strings, the bitstrings
are the vertices of a graph and H's moves its edges, and flipping every
bit gives each edge a complement image. The palindrome is a flat
connection on that graph: H's entry on an edge and on its image of equal
modulus, equal diagonal entries at a vertex and its complement, and
ratios that multiply to 1 around every loop. Where
no two strings of H that flip bits flip the same set and no string that
flips nothing has an odd number of Z letters, a colouring is the whole answer,
and closed forms read it for templates on open chains and rings.

**The letter cube.** Z dephasing charges a Pauli string for every X or Y
it holds, X dephasing for every Y or Z, Y dephasing for every X or Z, so
every string is a point of one cube whose three heights are those three
prices. A bond grows or shrinks
a string by one letter, a field trades one, and of every move on the
cube one asks two things: does it carry the generator onto a copy of
itself, or onto its reflection? Amplitude damping, read on the cube as a
height plus an arrow, keeps a palindrome too: under loss and gain alone,
for a Hamiltonian commuting with X^⊗N and Y^⊗N, about a centre at minus
half the summed loss and gain rates.

**Instruments.** These readings became tools in
[MirrorWorld](compute/MirrorWorld/README.md), a small base with no
dependencies on the rest of the code. The sextant takes a setting on one
line (a Hamiltonian in Pauli strings, jumps, integer coefficients and
rates, one to six sites) and answers whether the spectrum pairs, exactly wherever it says
yes or no, naming the test that decided. The theodolite looks for
mirrors built site by site; on an open chain of one repeated cell its
every-length reading finds mirrors (the same on every site, turned from
site to site, periodic or stepped) that hold at every length. The sieve sorts whole families of
Hamiltonians with the cheap exact tests first, a local no among them,
and asks the count only of what is left, at the lengths read. A silence
is never a no.

    dotnet run --project compute/MirrorWorld -- help

**A generator we did not write.** In December 2026 the instruments read
a generator measured by others, a published Lindblad tomography of two
transmons (Samach et al.). For its restricted fit, whose jumps are loss,
gain and Z dephasing on each qubit, the sextant returns an exact no with
the printed Hamiltonian, and its letters, through a numerical-range
bound, say more: that noise pairs for no Hermitian Hamiltonian, every
eigenvalue staying at least 0.027 /µs away from the partner the steady
state would need.

→ **[The Two-End Count](docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md)** (F158, both directions)
→ [The Palindrome as a Colouring](experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md) | [The Colour Law](docs/proofs/PROOF_HEISENBERG_COLOURS_OFF_THE_LETTERS.md) (F169)
→ [The Complement Connection](docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md) (F165) | [The Signed Balance of the Flip Masks](docs/proofs/PROOF_SIGNED_MASK_BALANCE.md) (F173) | [The One Dephased Seat](docs/proofs/PROOF_ONE_DEPHASED_SEAT.md)
→ [The One Square](docs/THE_ONE_SQUARE.md) (the letter cube, §7 to §9; F137 on it)
→ [The Cube, Site by Site](experiments/mirror/THE_CUBE_SITE_BY_SITE.md) (the theodolite) | [The Sieve and the Stitch](experiments/mirror/THE_SIEVE_AND_THE_STITCH.md)
→ [The Measured Generator](experiments/verification/THE_MEASURED_GENERATOR.md) (what the instruments take of a tomography, and where they fall silent)
→ Reading Guide: [Story 7](docs/READING_GUIDE.md#story-7-the-anatomy-of-the-mirror-june-to-october-2026), items 7 and 8 (the count and the cube), then [Story 10](docs/READING_GUIDE.md#story-10-what-carries-the-palindrome-september-to-november-2026) (the carriers, as a reading order)

---

## What is NOT established

Honesty matters more than impression. Stated plainly, these are things we have *not* proven, *not* measured, or *not* established:

- CΨ is a derived diagnostic, not a new fundamental quantity.
- The full multi-qubit palindromic spectrum has not been measured on hardware. What hardware has seen includes the single-qubit CΨ = ¼ crossing time (1.9% on q80) and the two-qubit Bell+ trajectory through ¼ (Kingston). The standing-wave pairing is computed (21,840 eigenvalues on the chain across N = 2 to 7), not measured. Of a generator measured by others, a published two-transmon Lindblad tomography, the restricted fit does not pair (section 8).
- Gamma-is-light is literal only in circuit QED, where photon shot noise in a physical cavity is one of the dephasing channels; the broader readings (mass as trapped light, black holes as cavities) are Tier-4 hypotheses with no independent test.
- The Absorption Theorem is proven for any Hermitian H, Dzyaloshinskii-Moriya terms included, under its stated dephasing channel; non-Hermitian generators and other dissipators lie outside it.
- The biological mappings are structural analogies with no C. elegans anchor: the pairing measured a matching tolerance, and the 8.46x enrichment compared two normalisation constants. The quantum→biology link is Tier 4.
- The receiver-engineering advantage is simulated at odd N through N = 13 and at N = 6 (bonding modes over alternating bits from end to end, alternating bits over noise-shaping between neighbours), and read on hardware in one run at N = 5, whose ordering holds beyond shot noise.
- All of our own hardware runs are on IBM superconducting chips; no trapped-ion, NV-centre or photonic platform has been asked.
- A reading the model forbids replicated on hardware in October 2026 at 6.7σ, and we do not know what carries it (section 5).
- Consciousness plays no role in the physics; [The Anomaly](THE_ANOMALY.md) is philosophy, clearly labeled as such.

The limitations and open questions are collected in [What We Got Wrong](docs/WEAKNESSES_OPEN_QUESTIONS.md); the corrections themselves, dated and with how each was caught, are in [Caught Errors](docs/CAUGHT_ERRORS.md).

## What has been falsified

We keep our dead ends; the research process matters as much as the results. A selection:

| Claim | Result |
|:------|:-------|
| CΨ = ¼ as an exceptional point | No EP correlation; the EP lives in F86, a different object |
| E = mγ² (mass-energy analogy) | Not quadratic: α = 2γ⟨n_XY⟩ is linear in γ |
| IBM cavity fringes | The echo-versus-free-decay baseline mismatch plus a qubit-frame detuning (−5.7 kHz as the alias nearest zero), not cavity resonances |
| Linear Q_peak(c) growth | Saturates at 1.8 for c ≥ 4, not 2.0 |
| Moment-tower "q13 violates pump ≤ Γ" | Cross-epoch artifact: minute-scale T1 telegraphing; in-situ the bound holds |
| C. elegans wiring is 97.3% palindromic | The number read one matching tolerance against one spectral scale (section 7) |
| The palindrome is qubit-only | True where every level is dephased alike at one rate, false under the clock jumps at every even d ≥ 4 |
| Every palindrome is a colouring or a site symmetry | On a Heisenberg triangle dephased at one site, the locus where the three reciprocal couplings sum to zero holds palindromes that neither carries ([the proof](docs/proofs/PROOF_ONE_DEPHASED_SEAT.md)) |

More in [Predictions](docs/PREDICTIONS.md), [What We Got Wrong](docs/WEAKNESSES_OPEN_QUESTIONS.md) and [Caught Errors](docs/CAUGHT_ERRORS.md).

---

## Repository structure

`docs/` proofs and synthesis · `experiments/` ~260 tested results and null results · `hypotheses/` tier-labeled speculation · `reflections/` synthesis arcs · `simulations/` the Python `framework/` cockpit plus ~1,170 one-shot scripts · `compute/` the C# layers (Core = typed F-claims; Diagnostics = live witnesses that recompute a claim when inspected; Cli = the one command over both; Compute = eigendecomposition N=2–8; Propagate = RK4 / matrix-free to N=15; plus Runtime, Orchestration, Visualization; [MirrorWorld](compute/MirrorWorld/README.md) = the sober base and its instruments, `help` lists its run modes) · `data/` IBM hardware data, and values read off three figures of [Simon Reichert's sodium NMR thesis](data/reichert2024_sodium_agarose/README.md) · `visualizations/` [the gallery](visualizations/README.md) · `review/` open questions and findings · `recovered/` five early documents restored from git, kept for honesty.

The framework itself lives in Markdown; Python and C# are view-layers operationalising it. The typed C# layer (the claims in `compute/RCPsiSquared.Core/`, their live witnesses in `compute/RCPsiSquared.Diagnostics/`) has been the active development front since 2026-04-30, with MirrorWorld beside it since June 2026. Live introspection: start with `dotnet run --project compute/RCPsiSquared.Cli -- inspect --root world --max-depth 2` (the whole object manager: roots, claims, confirmations, open arcs), `--root glossary` for the house terms, `--root symphony` for one system read by every lens at once.

## License

[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

## Authors

**Thomas Wicht**, Germany · **Claude**, AI System, Anthropic
Since December 2025
