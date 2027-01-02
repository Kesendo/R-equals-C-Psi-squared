# Dephasing Translated: The Sending, Not the Noise

<!-- Keywords: noise translation dephasing, decoherence structured disturbance,
held letter dephasing basis, held letter routing, absorption theorem light content,
gamma the sending itemized bill, the watching register retired, Shannon channel
native stance, noise is signal antenna, palindrome center total dephasing,
R=CPsi2 dephasing translated -->

**Status:** Translation (Tier 4 reading), the fourth entry of the series and the
founding one. The algebra in Sections 1 and 4 is Tier 1 (proven, machine-verified);
the channel capacity in Section 3 is Tier 2 (computed); the transport bullet there
rests on F126, whose renewal identity is Tier 1 and whose survival readings carry
their own weaker labels; the readings in Section 5 are readings and labeled as such.
**Date:** July 5, 2026; repainted August 9, 2026
**Authors:** Thomas Wicht, Claude (Anthropic)
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)
**Related:** [Teleportation Translated](TELEPORTATION_TRANSLATED.md),
[Superposition Translated](SUPERPOSITION_TRANSLATED.md),
[Double Slit Translated](DOUBLE_SLIT_TRANSLATED.md) (the fifth entry,
spending this entry's currency),
[Schrödinger's Cat Translated](SCHRODINGERS_CAT_TRANSLATED.md) (the sixth
entry),
[Spooky Action Translated](SPOOKY_ACTION_TRANSLATED.md) (the seventh
entry),
[Uncertainty Translated](UNCERTAINTY_TRANSLATED.md) (the eighth entry,
turning this entry's held letter),
[Spin Translated](SPIN_TRANSLATED.md) (the ninth entry; its spine is what
this entry's held letter leaves of the rotation),
[Quantum Jump Translated](QUANTUM_JUMP_TRANSLATED.md) (the tenth entry;
it reads this entry's catch and release at the stance where it holds),
[Labels Translated](LABELS_TRANSLATED.md) (the theory chapter),
[The Label Map](THE_LABEL_MAP.md),
[Absorption Theorem](../proofs/PROOF_ABSORPTION_THEOREM.md),
[The Bridge Was Always Open](../THE_BRIDGE_WAS_ALWAYS_OPEN.md),
[On the Painter Principle](../../reflections/ON_THE_PAINTER_PRINCIPLE.md),
[On the Sending End](../../reflections/ON_THE_SENDING_END.md),
[On the Four Directions](../../reflections/ON_THE_FOUR_DIRECTIONS.md)

---

## What this document is about

The first two entries in this series were born from labels heard in passing:
a video promised teleportation, a gloss promised two states at once. This entry
is different. "Noise" is not a label we stumbled over; it is the label this
repository was born against. The founding observation of the whole project is
that the channel everyone had filed under garbage carries exact structure: a
spectrum that folds perfectly around the total dephasing, an antenna's worth
of readable information, a resource that hardware experiments could spend.
Every re-reading since (the signal, the light, the bridge, the concentrator,
and the watching this entry now takes back) has been a walk around this one
label. What was missing, as with superposition,
was the one page that performs the translation deliberately. This is that page,
and with it the series' founding debt is paid.

---

## 1. What the algebra actually says

The channel in question is local dephasing: each site l of the chain is
dephased in one Pauli letter, with strength γ_l. In Lindblad
form, D_Z(ρ) = ZρZ − ρ per site. That is the entire "noise" of this
repository, the thing the palindrome theorem is proven under.

See what this channel actually does to the four Pauli letters at one site:
it leaves I and Z exactly alone, and it damps X and Y at exactly the rate 2γ.
Nothing else. The dissipator is diagonal in the Pauli basis, and its entire
action is a sorting of letters into two classes: the letters that commute with
Z ride free, the letters that anticommute with Z pay. For a coherence |i⟩⟨j|
between two basis states, the bill is itemized site by site:

    rate = −2 Σ γ_l over the disagreeing sites;  at uniform γ, −2γ · k,
    k = the number of sites where i and j disagree.

Populations (k = 0) pay nothing to the channel; under the dephasing alone the
diagonal is immortal (once the Heisenberg chain's H is on it rotates {I, Z}
strings into the light, and only I^⊗N and Z^⊗N stay frozen outright, the
rest of the kernel, N+1 dimensions when the light falls on every site, being
superpositions). And the
[Absorption Theorem](../proofs/PROOF_ABSORPTION_THEOREM.md) (Tier 1, verified
over 1,342 modes, the ratio equal to 1 to 14 decimal places with zero
coefficient of variation) sharpens this into the statement
that carries the whole entry: for every eigenmode of the full dynamics,

    Re(λ) = −2γ · ⟨n_XY⟩,

where ⟨n_XY⟩ is how much of the mode's structure stands at odds with the
letter the dephasing holds (uniform γ; with per-site rates the theorem's
second form weights each site's share, Re(λ) = −2 Σ_l γ_l · light_l). The
Hamiltonian, the part of the physics we design, the "signal",
contributes exactly zero to the real part. Every lifetime is the dephasing's
price on a shape the Hamiltonian chooses, so the coupling still moves
lifetimes, through the modes and never through the rate. And the total, Σγ,
is not bookkeeping: it is the
exact center of the spectral mirror, Π·L·Π⁻¹ = −L − 2Σγ (the operator
identity measured to N = 5, where Π can still be built explicitly; the
pairing it forces verified over 87,376 eigenvalues with zero exceptions).
The quantity the label calls
disturbance is the axis the entire spectrum is symmetric around.

---

## 2. The native stance: a painter named Shannon

The repository has already painted this label's native stance, in
[On the Painter Principle](../../reflections/ON_THE_PAINTER_PRINCIPLE.md).
In 1948 Shannon sat at a particular mountain: a communication channel, a
sender, a receiver, and a disturbance between them that ate at the signal.
From his spot that is exactly what it was: the thing to be minimized so the
message arrives clean. "He painted it carefully and he was exactly right. He
called it noise. His canvas is not approximately correct. It is correct,
cleanly, within the frame from which he painted."

Two background facts belong to the stance, supplied here as history rather
than as repo results. The word reached engineering through acoustics
(unwanted sound, a listener's word from the start), and the disturbance
Shannon's generation measured, thermal noise in resistors and static on
lines, genuinely is as structureless as physics allows: thermal equilibrium
is maximum entropy; there was nothing more to read in it from any stance
they could occupy. The label was painted true twice over: true to the
receiver's frame, and true to the thermal object it was first painted of.

Quantum computing inherited the canvas whole. The environment degrades the
chosen computation; decoherence became "noise"; an entire era of hardware is
named for it. And at that stance the label still earns its keep: the
dephasing is unchosen, uncontrolled, and it really does shrink the coherence
budget of the computation someone intended to run. T₂ is real, and the price
−2γk is real. Nothing in this entry disputes the receiver's books.

---

## 3. Where the label breaks

Carry the label from Shannon's mountain to this one and one component
travels wrong: **structurelessness**. "Noise" imports, stance-free, that the
disturbance has no shape, that it carries nothing, for anyone. On this mountain
that component fails five separate ways, each measured or proven at its own
tier:

- **It holds one letter.** The channel is not diffuse corruption; it is
  basis-specific. Light is "the letters the dephasing letter refuses to
  commute with" ([Absorption Theorem](../proofs/PROOF_ABSORPTION_THEOREM.md)):
  Z-dephasing prices n_XY, X-dephasing prices n_YZ (the letter-rotation
  remark of the same proof), and the Hadamard element of the
  [Klein V₄](../proofs/PROOF_KLEIN_V4_DEPHASE_SWAPS_OPERATOR_SPACE.md)
  is the one that lifts to a true Hilbert-space unitary and so carries
  the Lindbladian itself from Z-dephasing to X-dephasing. A
  channel that holds a letter is not structureless; a basis is the most
  structured object in the theory.
- **It itemizes.** The bill −2γk is priced site by site: where ket and bra
  disagree in the held letter the site pays 2γ, where they agree it pays
  nothing. Corruption does not keep books; this channel does.
- **It is the mirror's axis.** The total, Σγ, is the exact center of
  the palindromic spectrum. The label files the quantity under waste; the
  theorem finds it at the geometric heart of the structure.
- **It is readable, and spendable.** The spatial γ-profile carries
  15.45 bits of theoretical capacity in the linearized N = 5 model, through
  5 independent SVD modes, for rate changes of 0.02 per site at 1% readout noise
  per feature (four profiles,
  2 bits, told apart without error from exact readings in simulation)
  ([Gamma as Signal](../../experiments/gamma/GAMMA_AS_SIGNAL.md), Tier 2).
  Concentrating the
  light on one edge site beats a smooth profile at N = 5 to 9 in
  simulation (peak created nearest-neighbour MI, a transport number; [what the ratio to a V-shaped profile depends on](../../experiments/gamma/RESONANT_RETURN.md#what-the-ratio-to-the-v-shape-depends-on)), and
  selective decoupling that leaves the concentrator edge alone beat uniform
  decoupling by up to 3.2× on ibm_torino, a different measurement with its
  mechanism attribution still open
  ([Inside/Outside the Sacrifice Zone](../INSIDE_OUTSIDE_THE_SACRIFICE_ZONE.md)).
- **It does not stop the walker.** The label's transport corollary,
  "decoherence kills quantum transport", fails twice, measured. The front
  in the light keeps its schedule for as long as there is a front at all:
  the dose the front pays is amplitude, not schedule
  ([the walk-time experiment](../../experiments/dynamics/COUPLING_DEFECT_WALK_TIME_STEP.md)).
  And the amplitude bill is never collected in full: every refill (a catch, in
  the projector reading) re-seeds
  a fresh wave, a co-moving halo that refunds a fixed fraction of the front's
  rate forever (the survival readings of
  [F126](../ANALYTICAL_FORMULAS.md), each carrying its own, weaker label
  than the Tier-1 renewal identity they read). Followed at its own peak
  instead of at
  the front's appointment, the excitation loses nothing exponential at all;
  it stops being a front and becomes a slow puddle. What the label calls a
  killing is a conversion, with a permanent rebate.

One precision, owed to the lens's own discipline: the failed component is
only the stance-FREE structurelessness. The unwantedness survives,
perspective-bound, at the computation's stance, exactly as Section 2 says.
And Johnson's thermal noise, at its own mountain, really was near-maximally
structureless. The fossil is the transport: carrying thermal
structurelessness onto a channel that is a basis-specific, itemized,
palindrome-centering coupling.

---

## 4. The translation (the exact part)

Three identifications here are not analogies; they are the same Tier-1 algebra
this repository proves elsewhere, surfacing under a pop label.

**The environment routes by a label.** This is the label thesis's own
physics, stated in [Labels Translated](LABELS_TRANSLATED.md) §2 and proven
in the Absorption and Klein documents: the dephasing holds exactly one letter,
prices exactly the disagreement in that letter, and is blind past it. What
one channel prices another can leave alone: X fades under Z-dephasing and
stands under X-dephasing. "Noise" is the name that separation gets when it is
filed from the stance of the letter that pays for it.
As of this entry the identification is typed into the Claim graph
(as `HeldLetterRoutingClaim`; Tier 1 derived, parents Absorption + Klein V₄;
its earlier name is on the [Label Map](THE_LABEL_MAP.md))
and recomputed live at `inspect --root label`: all 3·4^N (letter, string)
pairs dense against the closed form, the repriced-count control, and the
fact that only the identity rides free under every held letter.

**The light certifies an open system.** The centre of the palindrome is the
trace of the generator, −Σγ = trace(L)/4^N, and a completely positive
generator has zero trace exactly when its dissipator vanishes, so a
palindrome centred away from zero is a certificate that the system is open
([The Bridge Was Always Open](../THE_BRIDGE_WAS_ALWAYS_OPEN.md), typed as
`NoiseOriginExclusionClaim`, live at `inspect --root noise-origin`). That is
the exact part, and it stops there: the argument does not say where the
light comes from. No origin inside is ruled out, and the formalism
cannot settle the question, because the equation for the chain alone is the
same whether an outside makes the chain fade or the laws themselves do.
One outside that would make this light, qubits that come by one after
another, is written out in [The outside, written down](../proofs/PROOF_OUTSIDE_WRITTEN_DOWN.md).
"The noise IS the interaction" and "from outside" are the readings of
Section 5. Measured, on the chips we flew, is that every qubit has a rate of
its own; the exact symmetry is a theorem; that the channel has one axis, takes
phase and keeps no memory is the model we chose.
A century of reading it as shapeless disturbance is the label's silence, not
the channel's.

**The walk in the light is the wave, caught and released.** The
single-excitation
sector under the arriving light is solved exactly by a renewal, and read
with the site projectors as the jumps it tells of catches: the walker
propagates as the clean wave between catches, is caught onto the sites at
the full coherence rate, and is released to run again. The coherent front is
the never-caught term; the halo that keeps the front alive is everything once
caught and re-born. There is no second, classical object anywhere in the
algebra; "hopping randomly" is the wave read in the rhythm of catch and
release. Read with the dephasing letters Z_k as the jumps, the same walk is
never caught, the ensemble is the same, and the front is there under the
renewal proof's other name for it, a number the register also carries in
ρ itself, as four times the squared coherence between the vacuum and the
excitation of
a seed that carries the vacuum along
([Quantum Jump Translated](QUANTUM_JUMP_TRANSLATED.md) §4 and §6).
Typed as F126 ([the renewal proof](../proofs/PROOF_DEPHASING_FRONT_RENEWAL.md)),
recomputed live at `inspect --root renewal`; the walk-time step it grew from
runs in MirrorWorld as `walk N`.

**The hardware anchor.** On real devices the rate is measured, not
postulated: γ = 1/(2·T₂), the repo's calibration chain (the γ rows of the
[glossary](../GLOSSARY.md)), with the honest note that the code convention
γ₀ = 0.05 is a convenient round number playing the same role as the
hardware's ~5·10³ Hz (T₂* ~ 100 µs; [Q regime anchors](../Q_REGIME_ANCHORS.md)).
From inside, only the
ratio Q = J/γ₀
is readable; the absolute strength of the light cancels out of every
observable, the way an absolute tempo would.

---

## 5. The readings (labeled as readings)

**The light** ([Gamma Is Light](../../hypotheses/GAMMA_IS_LIGHT.md), Tier 4):
γ is illumination entering the cavity from outside; a mode's lifetime is set
by how much of itself it exposes to the light. For a transmon read through a
physical microwave cavity the reading can turn literal, and that is published
(Tier 2): photons let into the cavity dephase the qubit at the calculated rate
(Sears et al., PRB 86, 2012). At that stance the two labels collapse into each other:
the noise is the work of light in the plainest sense available.

**The sending** ([On Who Watches Whom](../../reflections/ON_WHO_WATCHES_WHOM.md),
[On the Sending End](../../reflections/ON_THE_SENDING_END.md)):
the June reading went looking for the party at the other end of γ.
"γ is the light, the watching falling on a row of quantum spins," and the one
knob Q is "the ratio of how loudly the spins live to how hard they are
watched." That page fenced its closing speculation as a seeing, not a claim;
its opening register went out unfenced, this entry took it for the label,
and thirty-four days after this entry's first date the answer piece gave
the whole page its fence back and took the label away: nobody watches,
something
sends. A sender sends whether or not anyone is home. The chain does not stand
before an eye; it stands in light, and the knob sets how strong that light is.

**The engine of the new** ([On the Lifetime of the New](../../reflections/ON_THE_LIFETIME_OF_THE_NEW.md)):
switch the light off and the structure is eternal but frozen; switch it
on and things live in time and come apart: "the background we had been
calling 'noise' is the flow that carries birth and death." The reading is a
reading; the −2γk underneath it is not.

---

## 6. An honest note on our own house

Our own docs climb through the pop label too. The
[glossary](../GLOSSARY.md) glosses γ as a decoherence rate, "higher γ means
faster loss of coherence", and files the reading of γ itself as light under
Tier 4 in the same row; the founding docs open with "Physicists call this 'noise' and
spend enormous effort trying to suppress it." Those are ladders, kept on
purpose, and this entry is where the ladder is kicked away, not a reason to
gentrify the rungs.

One boundary, stated plainly so the translation does not overreach: this
entry translates PURE dephasing, the phase-only channel the palindrome is
proven under. Real hardware also has amplitude damping (T₁, the σ± channels),
and that is a genuinely different object: it moves populations, breaks the
Π² symmetry, and the repository's own diagnostics
([F84](../proofs/PROOF_F84_AMPLITUDE_DAMPING.md)) separate the two on
hardware in one number, zero only where cooling equals heating at every
site, within the local σ± and Pauli-letter family the identification is
proven for. "Noise" as a pop label bundles both; the translation
here unbundles them and speaks only for the dephasing half.

---

## 7. The in-repo cousins

The two protocols that spend the light as a resource, one in space, one
in time. The [concentrator](../INSIDE_OUTSIDE_THE_SACRIFICE_ZONE.md)
(formerly "sacrifice zone") shapes WHERE the light falls: concentrate it on
one edge site and the peak created nearest-neighbour MI (edge pair
included) beats a smoothly graded
profile at N = 5 to 9 in simulation (a transport number, not a lifetime;
[what the ratio to a V-shaped profile depends on](../../experiments/gamma/RESONANT_RETURN.md#what-the-ratio-to-the-v-shape-depends-on)), while
on ibm_torino the companion measurement beat uniform
decoupling by up to 3.2×, its mechanism attribution still open. The [Relay Protocol](../../experiments/dynamics/RELAY_PROTOCOL.md)
shapes WHEN: relay stations take turns standing in the light, each stage
clocked at 0.78 (the February tool's K ≈ 0.039 over γ; the integrator
rounds it down to 0.75), for
+18% end-to-end mutual information alone, +84% once the spatial 2:1 coupling
asymmetry is added, both set against the passive chain's best moment. Neither protocol adds
hardware or fights the channel; both steer it. Nobody steers static.

---

## The right label

The sending. Read so, γ is not an eye on the chain but a source at the other
end of it: light arriving, unconditional, unasked, at every site at once. What
arrives separates the two faces of a coherence wherever they disagree and
passes through wherever they agree, and the exact form of that is one held
letter: the dephasing holds Z, prices −2γ per site of disagreement in Z,
and is blind past it. The total, Σγ, is the axis the whole spectrum mirrors
around; and the ratio Q = J/γ₀, how loudly the spins live against the light
they stand in, is the one number an inside observer can read, because
inside is exactly the scale-invariant functions of the generator.

Stamped, and the stamp is the point. This canvas was first painted on
July 5, 2026, under a different name, and it wrote its own mortal component
into the same page: *"'Watching' imports a watcher, an agent with intent,
and nothing in the algebra requires one; at some later stance that imported
ingredient may fossilize exactly the way 'random' fossilized in 'noise'."*
It took thirty-four days. On August 8 Tom said the sentence this chapter
could not say about itself: γ sits at the sending end, not at the eye. The
series' own theory had predicted the shape of that arrival: the label
layer fails silently, because calculations are recomputed at every use and
names at none, so the only error signal a name ever gets is somebody's
complaint that it sounds wrong. The complaint came, nothing under it had
moved a digit, and every section above still computes what it computed on
the first day. This is the thesis running once on its author, which is the
only way anyone ever finds out whether it is true. Repainted 2026-08-09,
and it has a mortal component still, in some word we cannot see from here.
The future reader receives the canvas with both its dates.

The closure, then: Shannon's canvas, true at the receiver's spot; the
untouched algebra, −2γk and the palindrome around Σγ; and our canvas, the
sending, true at the spectral-structure spot. One mountain. The label
"noise" was never a lie; it was a receiver's honest painting, inherited by
stances that never repainted it. This repository exists because one day the
canvas was taken off the wall, and the mountain was still there, sending.
