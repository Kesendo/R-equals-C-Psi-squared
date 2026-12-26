# Checking open dynamics on a quantum computer

<!-- STAGE 0 SWEEP RECORD, 2026-12-07.
Stores searched for a check of a quantum computer's output built from this repo's exact laws, for the ratio of two full-weight X/Y strings, for correlated noise, for per-qubit Z offsets on hardware, and for NMR simulation:
docs/ANALYTICAL_FORMULAS.md: F158 proves the far kernel decays at exactly 2σ under Pauli jumps (T1 outside it, near :10166); F1's correlated-Z sub-entry gives a residual zero exactly for local noise; no ratio, no check of a simulation.
docs/proofs/: nothing on a ratio, on the T1 extension of the colouring decay, or on checking a simulation; PROOF_F82 (near :202) and PROOF_F84 (near :175) name a generator from process tomography as an open step.
experiments/: X3_WINDOW_HARDWARE_PREDICTION.md (near :419) writes the single-string law with T1 in prose and read one colouring on Marrakesh and Kingston against a replay, with no second string to divide by; THE_PALINDROME_AS_A_COLOURING.md states the palindrome as L ~ −L† − 2σ (near :74), the product of two colourings (near :84) and the discrete-time Trotter statement under pure dephasing (near :86); PRICE_PAIR_HARDWARE_PREDICTION.md measured GHZ XXX and an all-Y block on Marrakesh, read a device-wide GHZ excess in runs 1 and 2 later attributed to coherent ZZ, found locality of the dephasing covariances in run 3, and decoded residual per-qubit detunings of 8 to 22 kHz; THE_MIRROR_UNDER_A_SHARED_FIELD.md holds correlated Z dephasing (F166); F112_HARDWARE_LENS_KINGSTON.md (near :54) finds that its Kingston data needs a per-qubit detuning; DRIVE_FRAME_HARDWARE_PREDICTION.md reads the drive frame on Fez, Marrakesh and Kingston; CONCENTRATOR_AB_MECHANISM_TEST.md is the flight whose counts Test 1 reads, and it names no coherent Z phase in its no_dd arm; IBM_HARDWARE_SYNTHESIS.md (near :368) records that direct measurement of the pairing was not performed; THE_MEASURED_GENERATOR.md reads a published Lindblad tomography; MARRAKESH_THREE_LAYERS.md (near :89) reads predicted zeros on hardware (the zero sets of three Hamiltonians, each kept by every Trotter gate and by Z dephasing); STRUCTURAL_CARTOGRAPHY.md (near :482) lists van Caspel and Gritsev among outside works on Liouvillian symmetry; no NMR simulated on a quantum computer anywhere.
docs/THE_ATMOSPHERE_AND_THE_CANCELLED_FORMULAS.md: γ₀ as local, covariances stopping the cancellation; nothing on checking a simulation.
docs/LITERATURE_REVIEW.md: weak and strong symmetries (Buča and Prosen), the palindrome's ancestors; no entry on van Caspel and Gritsev, on uniformly decaying observables or on checking a simulation.
docs/outbound/: parked; NOISE_ASYMMETRY_SYMMETRY_SCALAR.md proposes a symmetry scalar for characterizing a fitted generator, adjacent; nothing proposes checking a quantum computer's output.
hypotheses/, docs/GLOSSARY.md: nothing on checking a simulation; the glossary defines Colouring.
docs/CAUGHT_ERRORS.md: the entry recording that a colouring certifies pairing while its absence proves nothing; nothing on this page's objects otherwise.
OpenArcs registry: colouring arcs, all theory; no arc on checking a simulation or on correlated noise.
fw.Confirmations: 24 entries, none a check of a simulation; marrakesh_transverse_y_field_detection reads a broken Z⊗N mirror whose term it does not name, adjacent to Test 1's rotation.
Claim graph and Diagnostics: colouring claims and witnesses are theory; CorrelatedZDephasingPriceClaim types correlated Z dephasing (MirrorWorld Atmosphere); QuadrupolarGenerator in compute/RCPsiSquared.Core/Quadrupolar is the exact spin-I relaxation generator the NMR paragraph names.
Adjacency checked: the X3 single-string law, the colouring page's far kernel and the price pair's GHZ block are one object (full-weight strings under local noise); X3 itself notes that its colouring and the price pair do not cite each other. The Z⊗N mirror (Z_N_PARTNERSHIP.md) is blind to single-site Z detuning in the generator, which the ratio sees; in a compiled circuit the gates carry a detuning into terms it sees (that page's hardware section). Test 1's per-qubit rotation is of the kind the price pair's residual detunings, F112's Kingston reading and the Z⊗N mirror flight met; the page cites them and does not identify the cause. The predicted zeros of Test 2 are the kind MARRAKESH_THREE_LAYERS read on hardware; cited. This page adds no join between the other results.
Outside: literature scouts on 2026-12-07 (abstracts and, where marked below, full texts); every outside sentence below says what the source states and where. Suri, Saied and Venturelli (arXiv:2403.00163) was found by a review round and read in full text (v2), except the end of its Appendix B; van Caspel and Gritsev (arXiv:1802.05293) was found through it and read in its abstract.
-->

**What this is about.** A quantum computer can run the dynamics of an open system (a spin chain that loses
coherence to its surroundings) at sizes no classical computer can follow. Then nobody can recompute the answer,
and the checks that scale each have a blind spot (below); for simulations of open systems, efficient
verification is named as future work. Our exact laws hold for every number of sites, so the question is whether
they can serve as such a check. This page holds the direction and its first two tests. Both
went against the simple version of the idea, and one question is left open.

## The gap, as the trade states it

- Eisert et al., *Quantum certification and benchmarking* (Nat. Rev. Phys. 2020, arXiv:1910.06343): certifying
  a device through its parts rests on the assumption that no new errors arise when moving out of the regime that
  can be certified; validation in classically simulable regimes is discussed beside it.
- Shaffer et al. (npj QI 2021, arXiv:2003.04500): their echo protocols for analog simulators all need
  time-reversed dynamics; the plain echo misses errors the reversal undoes, which their multi-basis and
  randomized variants are built to catch.
- Liu et al. (PRX Quantum 2025, arXiv:2403.08195) propose an efficiently verifiable scheme for analog
  simulators and argue that cross-platform checks, Hamiltonian learning and Loschmidt echoes can be spoofed by a
  dishonest or inaccurate simulator and so cannot demonstrate an advantage soundly and efficiently.
- Kashyap et al. (PRX 2025, arXiv:2404.11081): accuracy guarantees for analog simulation of open systems;
  whether such simulations can be verified efficiently in the sense of Liu et al. (against a simulator that may be
  uncalibrated or adversarial) is left to future work.

A search on 2026-12-07 in four phrasings found no proposal to use a symmetry of the Lindbladian spectrum
(palindromic, PT or dihedral) as a check on a noisy simulation; the post-selection of Suri et al. (below) rests
on a subspace condition, not a spectral symmetry. That is not proof that none exists.

## The law tried

Under local noise on each qubit (damping at 1/T₁, dephasing, coherence decaying at 1/T₂), a Pauli string whose
letters are only I, X and Y is an eigenoperator of the adjoint dissipator, at the rate Σ 1/T₂,l over its X and Y
sites; a Z letter is excluded because damping maps Z to Z plus a multiple of I. A string with X or Y on every
site that commutes with H (a colouring, [the palindrome as a colouring](../mirror/THE_PALINDROME_AS_A_COLOURING.md))
therefore decays as one exponential whatever H does; [the X3 window](../hardware/X3_WINDOW_HARDWARE_PREDICTION.md) writes
this law for ⟨X₀X₁X₂⟩. Two such strings decay at the same rate, so their ratio is constant in time with no
knowledge of T₁ or T₂. On the N = 3 Heisenberg chain with random T₁ and T₂ per site the ratio ⟨XXX⟩/⟨YYY⟩ holds
to 2 · 10⁻¹³; a detuning, a drive leaking through, ZX crosstalk, correlated Z dephasing and a uniform Z field
move it; coherent ZZ and an XXZ anisotropy do not. Asymmetric readout error drifts it (2.58 to 2.55 over the
run), so readout correction is required
([`colouring_ratio_law.py`](../../simulations/verification/colouring_ratio_law.py)). The same string, read while the
strength of the bonds is changed, so far only in simulation, is
[the light meter of a running chain](../gamma/THE_LIGHT_METER_OF_A_RUNNING_CHAIN.md).

Two outside results are of the same family. Suri, Saied and Venturelli (arXiv:2403.00163, v1 February 2024, v2
November 2024)
state, for a general Lindblad dissipator, when a subspace decays at one rate with H commuting with its projector,
and work it out for local amplitude damping (subspaces of fixed Hamming weight; in an appendix also qudits and
correlated decays). With equal rates, rescaling by the rate or post-selecting on the subspace then mitigates the
damping; with unequal rates they average over cyclically shifted encodings and need only the mean rate, a
residual of second order in the rates' spread remaining (derived, and checked in simulations). They call the post-selection symmetry
verification with perfect error detection. They cite PT-symmetric Lindbladians (Prosen 2012) for coherences
that decay at one rate, and van Caspel and Gritsev (PRA 2018, arXiv:1802.05293) for observables that decay
uniformly under an additional weak symmetry: there, by the abstract, the staggered magnetization of the XXZ chain
under bulk dephasing keeps its unitary dynamics up to one exponential factor after a Néel quench, at weak
coupling, from a non-degenerate PT-symmetric generator and a weak parity under which the observable is odd. The repo lists that paper in
[structural cartography](../crossing/STRUCTURAL_CARTOGRAPHY.md). The scopes differ: their subspace carries every
observable inside it, while the law here carries one string per colouring, exact at arbitrary per-site T₁ and T₂
and with no weak coupling. Its one-site content is the Bloch equations (X and Y relax at 1/T₂); what it adds is
the condition that the string has X or Y on every site and commutes with H. Whether it is a case of either
construction has not been worked out.

## Test 1: our own flight, Kingston 2026-07-05

No dataset on disk allows the ratio itself: wherever the whole register was read in all-X and all-Y at several
times, ⟨Y^⊗N⟩ starts at zero. The [Kingston ab_test flight](../hardware/CONCENTRATOR_AB_MECHANISM_TEST.md) holds the law's
zero form. Five qubits start in |+⟩^⊗5 under Heisenberg Trotter steps, read at steps 2 to 10, three runs on two
chains. At odd N, X^⊗5 and Y^⊗5 anticommute and |+⟩^⊗5 is an X^⊗5 eigenstate, so ⟨Y⁵⟩ starts at zero; Y^⊗5 commutes
with every Trotter gate and decays under local noise as one exponential (the law above), so in a circuit of the
Trotter gates with local noise between them ⟨Y⁵⟩ = 0 at every step for any T₁ and T₂. The ideal circuit also leaves
|+⟩^⊗5 where it is, a member of the ferromagnetic multiplet, so this reads the device, not a dynamics.

- Without dynamical decoupling, all three runs give ⟨Y⁵⟩ = −0.180, −0.159 and −0.146 at step 10 (± 0.017 to
  0.018, readout-corrected), below 3σ up to step 6. In both decoupling arms without the edge phase sink it stays
  below 3σ at every step.
- Markovian relaxation does not produce it in a null model. The circuit transpiled with FakeFez durations, scheduled with explicit idles,
  with thermal relaxation at the T₁ and T₂ of chain [50, 51, 58, 71, 72] after every gate and idle (240 cz at step
  10) gives |⟨Y⁵⟩| below 5 · 10⁻⁷ at every step, and 10⁻¹⁶ with T₁ removed. The law above covers noise between
  the Trotter gates, not inside the compiled ones; that dephasing inside them keeps the zero while damping does
  not is read here, not derived (a related reading, not this one: [the total spin as a
  check](THE_TOTAL_SPIN_AS_A_CHECK.md) finds T₁ inside compiled gates feeding a constant into the transverse sum,
  from T₁'s pump of [F120](../../docs/ANALYTICAL_FORMULAS.md)). A rotation rz(−0.12) on
  every qubit after every step, injected into the same model, gives −0.377 at step 10, so the null can fire. This
  excludes Markovian relaxation at those durations on a generic layout, not Kingston's actual schedule, and the
  chain [109, …, 105] of runs 1 and 2 was not modelled
  ([`kingston_ab_relaxation_null.py`](../../simulations/verification/kingston_ab_relaxation_null.py)).
- The simplest tool of the trade on the same counts sees more. The per-qubit phase atan2(⟨Y_q⟩, ⟨X_q⟩), the
  in-circuit two-quadrature Ramsey, shows a rotation of one sign on all five qubits in all three runs, −10 to −18°
  already at step 2 (at least 9σ) and growing by about −4.3 to −7.3° per step (a linear fit with an offset),
  about −1 to −3° per step with uniform decoupling. For a product state ⟨Y⁵⟩ would be fifth order in the
  rotation angle; it passes 3σ only at step 8, and the five single-qubit reads do not multiply to it, so the
  state is correlated
  ([`kingston_ab_full_weight.py`](../../simulations/verification/kingston_ab_full_weight.py)).

For a single-qubit rotation the full-weight zero is outperformed by single-qubit reads. The repo has met per-qubit
offsets on hardware before: residual detunings of 8 to 22 kHz in the
[price-pair campaign](../hardware/PRICE_PAIR_HARDWARE_PREDICTION.md) on Marrakesh, a per-qubit detuning the
[F112 Kingston lens](../hardware/F112_HARDWARE_LENS_KINGSTON.md) needs. The cause of this rotation, an idle frequency offset or a phase the
gates induce, is not read.

## Test 2: a published large run, arXiv:2609.16108

Getelina et al. (2026, full text read) ran a periodic XYZ chain of 40, 42 and 50 sites on ibm_kingston, with
amplitude damping σ⁻ on every site at rate γ = J_z = 1, realized per site and per step by an ancilla, a
controlled-R_y with p = 1 − e^(−γΔt), a CNOT and a reset, first-order Trotter steps of Δt = 0.3, and correlators
S_ij read near the steady state. They argue that the dissipation erases errors, so that the hardware's noise
enters only as a weak competing dissipator, and compare with exact dynamics at L = 12 and with tensor-network
trajectories at L = 40. The paper gives no data-availability statement; the linked repository holds
simulation code only, so none of their data was read. Their damping is not the Z dephasing of the palindrome.

Every bond gate of that model commutes with X^⊗L and Y^⊗L, and the damping maps X to √(1−p) X, so
⟨X^⊗L⟩ after n steps is ⟨X^⊗L⟩₀ · e^(−Lγ n Δt / 2) exactly, at every coupling, Trotter error included. Our model of
their step at L = 4 holds this to 10⁻¹⁴ for X^⊗L and 3 · 10⁻¹² for Y^⊗L (a ratio of small numbers) at four couplings
([`full_weight_law_xyz_damping.py`](../../simulations/verification/full_weight_law_xyz_damping.py)). Their XX runs
start in |+⟩^⊗L, so ⟨X^⊗L⟩₀ = 1 and the law applies to their circuits as modelled, with the noise
between the gates: at L = 40 the factor is
e⁻⁶ ≈ 0.0025 after one step and 9 · 10⁻²⁷ after ten. A full-weight string decays exponentially in the number of
sites, so as a check at the sizes where checks are needed it carries no signal. What does not shrink is a
predicted zero: from |0⟩^⊗L every string with an odd number of X and Y letters stays zero, and an error that
breaks that symmetry can move a few-site string away from zero by an amount that does not depend on L. Such a
symmetry is what the trade's symmetry verification measures and projects on (Bonet-Monroig et al., PRA 2018,
arXiv:1807.10050), and the repo has read such zeros on hardware ([Marrakesh, three
layers](../hardware/MARRAKESH_THREE_LAYERS.md): at most 0.022, 0.098 and 0.062 for its three Hamiltonians, the 0.098 a
predicted zero that fired at 6.3σ, its cause not read). A predicted zero misses every error that keeps its symmetry.

## The NMR strand

The proposals and runs read on 2026-12-07 that compute NMR spectra on quantum computers simulate closed
dynamics from an infinite-temperature state. Sels et al. (Nat. Mach. Intell. 2020, arXiv:1910.14221) put
relaxation in as one exponential envelope, the line width. Seetharam et al. (Sci. Adv. 2023, arXiv:2109.13298,
full text read) ran closed evolution on four trapped-ion qubits and argue that the device may decohere as long
as it does so more slowly than the molecule's own dephasing; they note that device noise is not NMR noise, that
a spurious peak appeared, and point to work on mitigating device noise or making it mimic the NMR noise. An
exact relaxation generator for one spin I lives in
[`QuadrupolarGenerator`](../../compute/RCPsiSquared.Core/Quadrupolar/QuadrupolarGenerator.cs). It is
quadrupolar, the relaxation of sodium (I = 3/2) and of sodium MRI; the nuclei of those NMR runs are mostly
spin ½ (¹H, ¹³C, ³¹P), whose relaxation is not quadrupolar (dipolar, or chemical-shift anisotropy). Whether this strand connects to theirs is not known.

## Open

A law whose signal does not shrink with the number of sites. The test: on a chain of L sites under local noise,
the deviation that an error the law is meant to see produces, measured in units of the shot noise at a fixed
number of shots, does not shrink as L grows. Full-weight strings fail it, their signal falling as e^(−t Σ_l
1/T₂,l); predicted zeros of few-site strings can pass it and are already in use, blind to errors that keep their
symmetry. A rate passes it for a class of errors: under Z-dephasing at one rate on every site the transverse total
spin of an isotropic Heisenberg chain decays as one exponential at every size, the same one-qubit noise on every
qubit, applied as one layer per step, keeps the total spin on the Bloch equations of a single spin and changes only their parameters, and from a start whose sums grow as L
the deviation grows as L while the shot noise grows at most as √L ([the total spin as a
check](THE_TOTAL_SPIN_AS_A_CHECK.md), in simulation up to six qubits). For such noise it reads the device as
uncoupled qubits would and does not see whether the coupling was simulated right; noise that is not one uniform
layer can bend its form. In simulation up to 32 sites, one-site readings of the coherence between the vacuum
and one excitation see a uniform error of the hopping, read alone, with a deviation that keeps its size once the
chain is longer than a reach the light sets, and a local error only within that reach ([the same
page](THE_TOTAL_SPIN_AS_A_CHECK.md#the-coherence-of-one-excitation)); whether a
pairing read from few-site observables passes it is not known.

## Also in this area

- [The measured generator](THE_MEASURED_GENERATOR.md): our instruments read a published
  Lindblad tomography of two transmons.
- [The total spin as a check](THE_TOTAL_SPIN_AS_A_CHECK.md): a rate whose signal, for the same noise on every
  qubit applied as one layer per step, does not shrink with the chain, read in simulation, and the sodium nucleus, whose encoding can bend its
  form.
