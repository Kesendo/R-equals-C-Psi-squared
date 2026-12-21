# The total spin as a check

**Date:** 2026-12-07 to 2026-12-10
**Authors:** Thomas Wicht, Claude (Opus 5.5)
**Status:** Simulation. Trotter circuits with the model's relaxation applied exactly as a channel and device noise
on the qubits, read in units of the shot noise; and one full step of each circuit read exactly as a map on the
operators, at four qubits and at two nuclei, which decides whether an error bends the law or only changes its
parameters; the same with the noise after each gate, at three to six qubits, and whether its bend can be seen; T₁, and pure dephasing in its place, inside the compiled gates at four to eight qubits (lumped after each gate), read with the whole step (three angles at four qubits) and, at four qubits, its frames for six orders of the bond's terms (θ = 0.25; their couplings at three angles and four pairs of gate durations), T₁ also placed before each gate and in 64 slices of it, and gain in its place (XYZ, one step at four qubits, θ = 0.25, light 0), and static crosstalk at four and six; T₁ inside the compiled gates at two sodium nuclei (four qubits, longitudinal), and equal T₁, with no gate, on every labelling of their levels on the basis states of two qubits each; the coherence of one excitation, read against n up to 32 in its exact subspace and in concentrator reloaded's stored counts, those read against the day's calibration; and the dynamics under the sum without device noise. No hardware run with programmed light on the transverse sum; the overview page's Kingston counts are read again.
**Scripts:** [`total_spin_trotter.py`](../../simulations/verification/total_spin_trotter.py) (the shot-noise
tables, about two minutes), [`total_spin_one_step.py`](../../simulations/verification/total_spin_one_step.py) (one
step exact, seconds), [`total_spin_dynamics.py`](../../simulations/verification/total_spin_dynamics.py) (the
dynamics under the sum); those three import [`total_spin_model.py`](../../simulations/verification/total_spin_model.py).
[`total_spin_layers.py`](../../simulations/verification/total_spin_layers.py) (noise after each gate: the layer rule
and whether its bend can be seen, seconds),
[`total_spin_compiled_gates.py`](../../simulations/verification/total_spin_compiled_gates.py) (T₁ and static
crosstalk inside the compiled gates, the whole step and its frames, about half a minute; Qiskit's transpiler) and
[`one_excitation_coherence.py`](../../simulations/verification/one_excitation_coherence.py) (the coherence of one
excitation, about twenty seconds) stand alone, and
[`sodium_compiled_gates.py`](../../simulations/verification/sodium_compiled_gates.py) (two sodium nuclei through
compiled gates, about two minutes; Qiskit's transpiler) imports the model;
[`reloaded_one_excitation_room.py`](../../simulations/verification/reloaded_one_excitation_room.py) reads the stored
counts of concentrator reloaded's arm without a sink, and
[`reloaded_departure_reading.py`](../../simulations/verification/reloaded_departure_reading.py) reads them against
the day's calibration (seconds; Qiskit and Qiskit Aer).

<!-- STAGE 0 SWEEP RECORD (2026-12-07 to 2026-12-09; three scouts, the pointers below read at the source)

docs/ANALYTICAL_FORMULAS.md: F50, whose c = 0 pair is the total transverse spin 2S_x, 2S_y, an exact mode at
−2γ under uniform Z-dephasing for the isotropic Heisenberg coupling, in its proven lower bound, linking back to
SPIN_TRANSLATED §4 and the Degeneracy Hunt §3; searched for a collective quantity of known rate used as a check
of a simulation: none found.
docs/proofs/: PROOF_WEIGHT1_DEGENERACY.md, "The 2N conserved operators, explicitly"; PROOF_UNIFORM_LAW.md,
Lemma A1 (every S_N orbit sum commutes with every SU(2)-invariant H); PROOF_ABSORPTION_THEOREM.md (the 2γ per X or
Y letter the page uses).
experiments/: verification/README.md, its "Open" criterion (a law whose signal does not shrink with the number of
sites), "The law tried" (a full-weight colouring decays at one rate at any per-site T₁ and T₂, signal
e^(−t Σ 1/T₂,l)) and the outside family it places beside that law (subspaces or observables decaying at one rate,
used for rescaling or post-selection); spectral/DEGENERACY_HUNT.md §2 and §3 (letter-multiset orbit sums commute
with every SU(2)-invariant H and are exact eigenvectors of uniform Z-dephasing; S² is not a symmetry of L);
spectral/DEGENERACY_PALINDROME.md, "A lower bound at every k" (the same sums, one per point of the letter cube,
through Lemma A1, the k = 1 sums named there as the Z-count operators of the weight-1 proof); nmr/THE_SODIUM_CHAIN_SHARP_SUBSPACES.md near :58 (at two nuclei with identical
rates I_z,tot is an eigenoperator of L, in the cells with no bright nucleus, where J₁ = J₂); nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md near :28 (the
rates, at ω_Q = 0 satellites 3(J₀ + J₁), central transition 3(J₁ + J₂)), near :256 (the central transition's rate as the mean
of the two longitudinal rates, offered as a check of the model on one sample) and near :367 to :371 (at
ω_Q = ω = 0 the rank-3 part grown from transverse rank 1 vanishes exactly when J₀ = J₂);
hardware/CORNER_BEAT_HARDWARE_PREDICTION.md near :803 and :816 (total magnetization carries no beat;
post-selection on total excitation removes leakage); dynamics/J_BLIND_RECEIVER_CLASSES.md, Class 3, and
mirror/ORTHOGONALITY_SELECTION_FAMILY.md, instance 6 (a start in the polynomial algebra of one total-spin
component never feels J under SU(2) Heisenberg and uniform dephasing, through Newton's identities; the glossary's
J-blind entry); mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md, F166, "The blockwise pairing" (a coherence that
disagrees at one site pays its own rate whatever the covariances); nmr/THE_SODIUM_CHAIN_SHARED_GRADIENT.md, "A shared gradient"
(correlated quadrupolar relaxation of two nuclei, read for the spectrum's pairing, not for the total spin);
hardware/ABSORPTION_RUNG_LADDER_HARDWARE_PREDICTION.md (an unflown draft, k = 1, 2, 3) and
STAIRCASE_NULLTEST_HARDWARE_PREDICTION.md (its additivity P2 read HOLDS in two flights, both voided on the reference block, the claim neither confirmed nor falsified), the repository's rate
readings per X or Y letter on devices.
docs/quantum/SPIN_TRANSLATED.md §4: the total spin's operators sorted by XY-weight, each part an exact mode,
⟨S⟩ following single-spin Bloch equations.
fw.Confirmations: no entry uses a collective quantity of known rate as a check; d_zero_sector_trichotomy_marrakesh
names conserved excitation in its reading; absorption_theorem_ratio_torino (one site, the consistency of two
fits to one decay); price_pair_locality_marrakesh_july2026 measured the locality of dephasing covariances
on a device, the covariances this page's check is blind to.
OpenArcs registry: the total-spin ladder S⁻P_m on the −2γ line at residual exactly 0 (arc `site_resolved_vacuum_block`, its NextStep, written `S^-P_m` there).
Brickwork and idle qubits, searched across docs/ and experiments/: PROOF_ZETA2_ANTI_PROTECTION and
PROOF_MIRROR_ORDER_SORTING read a symmetry that commutes with the noiseless brickwork step, layer by layer, the
nearest object to the layer rule and not the same one; experiments/mirror/THE_CHANNEL_BOTH_WAYS_ON_A_PATH.md
reads where noise sits around the gates for F119's identity, and near :193 T1 alone leaking through the sx pulses of
the native placement (1.3·10⁻⁴ and 7.1·10⁻⁵), not for a sum's form (noise inside the gates: below).
The coherence of one excitation: THE_CRACKED_BELL near :24 (the (0,1) block, phi(t) = e^(-2 gamma t) e^(-i H t)
phi(0)), F152 (its generator), CORNER_BEAT_HARDWARE_PREDICTION near :261 (on Heisenberg the graph Laplacian),
F153 (the blocks with no excitation on one side lie in one plane for any number-conserving H; F152's closure holds
at every Delta, its Laplacian form at the isotropic point), the live inspect root blockspectrum,
VacuumBlockReductionClaim (Diagnostics), the OpenArcs arc site_resolved_vacuum_block; docs/THE_GREY_GLASS.md (rooms
at one light value; near :115 its two flights on the block and "a grey block of more than one cell with the hopping
at work under equal light has not been flown") and docs/proofs/PROOF_GREY_GLASS_LADDER_IMAGES.md (the room's images
in the blocks with more excitations); MirrorWorld greyroom 4 certifies the room of the block (1, 0) at height 1 as
the whole block, on the XY chain its run mode builds. PROOF_BLOCK_CPSI_QUARTER Theorem 2 (the bound p0 p1 <= 1/4)
and IBM_BLOCK_CPSI_SATURATION (the block at N = 2, no Hamiltonian, flown). IBM_CONCENTRATOR_RELOADED with
CONCENTRATOR_OPTICS (this start and readout flown on one site, light unequal by design; uniform light shifts the real
part only; its hardware JSON copied from the external pipeline to data/ibm_concentrator_reloaded_july2026/) and CHIRAL_MIRROR_HARDWARE_PREDICTION near :38 (the same coherence with e^(-2 gamma t), unflown).
Adjacency: THE_DECODER_AND_THE_FRONT and COUPLING_DEFECT_WALK_TIME_STEP with MirrorWorld WalkTime read the same walk
of one excitation in its populations, where the light is not one number; the overview page's "The law tried" holds
the outside family (Suri, Saied and Venturelli; van Caspel and Gritsev). Nothing reads the coherence as a check.
The departure from the vacuum and one excitation: PROOF_DEPHASING_FRONT_RENEWAL and F126 (this start is the
renewal's seed, the coherence its coherent front through F73, the populations half those of its renewal equation;
the flight is not read through the renewal, its light being the device's and unequal; the two joined at the seed)
and docs/WHERE_T_GOES.md (the phase of a coherence in a grey room turns free of the light, the statement of the grey
glass); the external reloaded runner's build_reloaded_skeleton and its transpile call (optimization level 1, no
fractional gates, the transpiled circuit not stored); the backend calibration for 2026-07-11 as IBM serves it,
copied to data/ibm_concentrator_reloaded_july2026/. experiments/hardware: X3_WINDOW replays its flight with the
vendor's gate errors against readout-corrected joint outcomes, the method used here, and finds the device above
both its replays (Kingston 0.0014 against 0.0001 for the one with local decay, T₁ and T₂ divided by seven), where here the share of two
or more has the model's size and the places do not; REALITY_WINDOW states the mechanism, noise inside the compiled circuit's intermediate frames conjugated by
the gates around it, for its own zero, and with X3_WINDOW names leakage at the cz as a candidate and reads it not; DRIVE_FRAME puts leakage at the
cz and its residual swap in its turning class and read frame-blind on Kingston and Fez, at a yardstick it calls no
bound; CORNER_BEAT_HARDWARE_PREDICTION models an out-of-sector fraction and was never flown, and reads the
properties file's CZ error as an isolated-gate number with layered error on Heron about 1.3 to 2 times it, where
here the error as served has the size of the departure and the doubled one does not; README Test 1 (the same five qubits six days earlier,
another circuit, turns of one sign on every qubit differing between them), joined in the body;
IBM_CONCENTRATOR_RELOADED's far-sink verdict is null-consistent. fw.Confirmations: ibm_ep_onset_may2026 (Kingston),
one excitation over three sites whose marginals sum to 1.103 at 20 µs without readout or leakage correction, its
revivals fading faster than a T₁ and T₂ model, read without a gate-error model (experiments/spectral/
THE_FLOW_BETWEEN_TWO_SINGULARITIES.md, docs/CAUGHT_ERRORS.md near its entry on that flight). docs/CAUGHT_ERRORS.md
held the errors that leave the room as open. Nothing in docs/GLOSSARY.md, docs/proofs/ beyond the renewal, the
OpenArcs registry, the claim graph or the Diagnostics witnesses on number non-conservation on a device.
Claim graph and Diagnostics: F50WeightOneDegeneracyPi2Inheritance; SodiumChainWitness.IzTotalIsEigenoperator
(n = 2); QuadrupolarGenerator, the exact spin-I relaxation generator.
docs/GLOSSARY.md, docs/SYMMETRY_FAMILY_INVENTORY.md: searched for total spin and the uniform weight-one mode;
neither holds an entry on the transverse total spin (the inventory's "The substrate: U(1) × U(1)" holds the
conservation of S_z; the glossary holds J-blind, above).
docs/LITERATURE_REVIEW.md: searched for symmetry verification and for conserved quantities as checks; nothing as
checks (it holds Albert and Jiang 2014 on symmetries and conserved quantities of Lindbladians).
docs/CAUGHT_ERRORS.md: the 2026-12-08 entry on SPIN_TRANSLATED §4 (the square sorts like the sum).
Adjacency: THE_SODIUM_CHAIN_SHARP_SUBSPACES's I_z,tot and F50's c = 0 pair are one mechanism (a collective operator H keeps,
charged one rate by the noise) and do not cite each other; this page cites both. The two-mirrors page's
one-nucleus check and this page's chain check are one idea at two sizes. The covariance blindness is the shared-field page's single-disagreement blindness, adopted
in MirrorWorld as Atmosphere (compute/MirrorWorld/Atmosphere.cs near :17), both cited; the page's blindness is
wider (any one-site Hermitian jumps with a real symmetric covariance). The coupling-blind readout is the J-blind
receiver classes' Class 3 read on the readout instead of the start, cited. This page's law is of the
one-rate family the overview page's "The law tried" places beside its colouring; the page sets itself beside that
colouring and leaves the outside family where the overview page holds it. Noise that differs between qubits, this
page's bend, is what verification/THE_MEASURED_GENERATOR.md reads from a published tomography and what the
price-pair campaign's per-qubit detunings measured on a device; not cited, the page reads no device beyond the
overview page's Kingston counts.
Outside: searches on 2026-12-08 in three phrasings. arXiv:2603.13060 (GUESS, v1 13 March 2026), HTML v1 read to
its appendices: symmetry decay learned for mitigation of a closed simulation, weight matching, quoted.
arXiv:2601.05952 (v1 9 January 2026), HTML v1 read in part: total magnetization of a Heisenberg model as the target
of a mitigated closed simulation, not a check; not cited. IUPAC Gold Book M03681 on magnetic equivalence, only
through a search excerpt (the page refused the fetch); the body names the term and cites no source for it.
Inside the compiled gates (2026-12-09; one scout and two review rounds, the pointers read at the source):
docs/ANALYTICAL_FORMULAS.md F120 (T₁'s pump, D[σ⁻](I) = +Z, typed as MomentTowerPumpChannelClaim in
compute/RCPsiSquared.Core/Symmetry) and experiments/hardware/F81_VIOLATION_HARDWARE_BRIDGE.md (the identity's
velocity, the affine constant a = z∞/T₁) are where the constant comes from; F82 and F84 read the T₁ correction to the
palindrome as a norm, whose Π²-antisymmetric content is the entry (Z, I) F120 names, and docs/proofs/
PROOF_F82_T1_DISSIPATOR_CORRECTION.md near :183 reads σ⁻ in a turned frame as where a compiled circuit puts the
damping. MirrorWorld LetterCube holds the damping as two lights and the arrow I → Z (LetterCubeTests,
Damping_Is_A_Height_And_One_Arrow), and TheodoliteTests In_The_Quarter_Turn_Frame_The_Damping_Arrow_Lands_On_Y
the carried arrow; REALITY_WINDOW_HARDWARE_PREDICTION §7 reads on the cube the arrow carried by an
sx as I → Y, the trace feeding the odd letter at 1/T₁, and a Z letter, one leg of a ZZ, as a Y field inside an sx
frame; its replay (§4) spreads static ZZ through finite 36 ns sx pulses and decay through all time, where the script
here puts each sx moment's crosstalk in one lump and damps after each timed gate. DRIVE_FRAME_HARDWARE_PREDICTION
joins Z_N_PARTNERSHIP's bleed-through, the zn_mirror README's reading and REALITY_WINDOW §7 as one transverse letter
in a drive frame, and records ZZ of −3.9 kHz on a chip near :172, the size used here. The framework's f82 and f84
diagnostics compute norms, its f120_moment_tower diagnostic the pump slope at I/d; its propagate_with_hardware_noise workflow carries the damping in the logical frame,
with no gates. README Test 1 reads, without deriving it, that damping inside the compiled gates breaks the zero of
⟨Y⁵⟩ where dephasing keeps it. Pairs of preparations: F120's first hardware reading (an X flip, |0⟩ and |1⟩);
experiments/mirror/Z_N_PARTNERSHIP.md with simulations/framework/workflows/zn_mirror.py and fw.Confirmations
marrakesh_transverse_y_field_detection (a start and its Z^⊗n image, the sum of the two readings as the page's detector of what breaks Z^⊗n, which its
model has T₁ keep, near :122; the flight in data/ibm_zn_mirror_april2026 and the Confirmation read 0.182 as a
largest violation over Pauli strings against a clean-stack floor below 10⁻³; that README and the partnership page's
hardware section read simulations/zn_mirror_compiled_noise.py, which puts T₁ in the flight's recompiled circuit at
3 to 5 · 10⁻³ on Z,Z, pure dephasing between the gates at nothing (2.5 · 10⁻⁴ during the sx pulses), static ZZ of
−3.9 kHz at 2 to 7 · 10⁻³ and a detuning of 10 kHz on q0 at 6 · 10⁻², and leave unread which term gives the reading;
the script prints the circuit's 2.34 µs, 0.0135 of the shortest T₁, the kind of budget REALITY_WINDOW §7 near :643
sets for its window);
X3_WINDOW_HARDWARE_PREDICTION §3 replays such a sign twin on a compile and finds that comparing signs of single-site
readings does not sort coherent letters from damping and readout, and leaves open near :215 what incoherent gate errors
inside the compiled circuit do to its window's mean; RECORD_PARITY_HARDWARE_PREDICTION near :1455 reads a
half-difference over a control qubit's two states. Decoupling has flown as X-X (CONCENTRATOR_AB_MECHANISM_TEST,
README Test 1's decoupling arms). docs/CAUGHT_ERRORS.md: the 2026-12-09 entry on the departure from the one-excitation room records a
ring bracket of unital noise only, which missed T₁ inside the compiled bond. OpenArcs, the glossary and the
Diagnostics witnesses: nothing on noise inside compiled gates. PRICE_PAIR reads its ZZ by a fingerprint and then by a
conditional Ramsey (its run 4, the −3.9 kHz DRIVE_FRAME quotes); no store reads ZZ on gated against idle bonds.
compute/RCPsiSquared.Diagnostics/F87/F87OpenQuestions.cs holds an open offset in Δ⟨X₀Z₂⟩, read by XX+YY, which
Z + T1 on the circuit's Trotter step moves by at most 0.014, and MARRAKESH_THREE_LAYERS near :180 names a floor from noise inside the compiled frames;
both adjacent, neither read here. Adjacency: this page's constant is REALITY_WINDOW §7's arrow carried by the frames, read on a sum, and the
breaking of the turn by Z^⊗n that the F82 proof's rule and F61's letter rule give for a single jump whose letters
mix that parity. docs/proofs/PROOF_PARITY_SELECTION_RULE.md near :205 to :225 and the typed
F61BitAParityPi2Inheritance (Core/Symmetry) say that amplitude damping keeps the n_XY grading of the generator; the
proof adds that in a circuit the noise keeps it where the gates before it commute with Z^⊗N and that native gates
can carry its letters across the parity, pointing to the F82 proof's rule under the turn by Z^⊗N, here and to REALITY_WINDOW §7; the typed
claim, about the generator alone, carries no such pointer; the body cites both, F120, the F82 proof and the Z^⊗N
partnership's pair. Whether the
broken zero in README Test 1's null model comes from the same arrow is not read; README Test 1 points here.
The step whole and its frames (2026-12-10; one scout, the pointers read at the source): no store sums over a compiled
gate the time a letter spends on Z at the damped qubit. One frame at a time it is MirrorWorld's: LetterCubeTests
Damping_Is_A_Height_And_One_Arrow (heights 0, 2, 2, 4 over four on I, X, Y, Z) and TheodoliteTests
In_The_Quarter_Turn_Frame_The_Damping_Arrow_Lands_On_Y (in the sx frame the full height on Y, the letter carried onto
Z). REALITY_WINDOW §7 near :629 takes a frame's time over T₁ as the budget of an odd letter, not as a factor;
IBM_CONCENTRATOR_RELOADED near :119 pins a matched-depth ratio of two arms, in which a shared factor cancels, not an
added constant. Nothing on the even part of a start feeding the sums nearly through the trace and ⟨Z_tot⟩ alone; OpenArcs, the glossary,
fw.Confirmations, docs/CAUGHT_ERRORS.md and the Diagnostics witnesses: nothing on a letter's time on Z or on
compiled frames setting a factor. Adjacency: README Test 1 near :93 reads, in a null model of thermal T₁ and T₂ on its
own cz compiles, dephasing inside the compiled gates keeping its zero, and this page reads dephasing inside its rzz
compile giving X_tot and Y_tot different factors from the frames' timeline; both are dephasing seen through compiled
frames, and the README's Test 1 cites this page for the constant alone.
Where the damping sits in a gate (2026-12-10): simulations/zn_mirror_compiled_noise.py sets each gate at the middle
of its duration with the noise through every interval, an sx as eight slices in its sx-pulse cases (the dephasing
figures above); THE_CHANNEL_BOTH_WAYS_ON_A_PATH places its noise around whole bond gates or after each whole native
pulse (channel_both_ways_gate.py near :288), and near :8 runs the way back with each error before its gate; this
page's before-and-after reading sits beside that reverse and is not joined to it here.
Two sodium nuclei through compiled gates (2026-12-10, searched by the writer and one reader): nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md
holds the string classes the five groups are built of (IX the satellites, XX + YY the central transition), and
nmr/THE_SODIUM_CHAIN.md near :59 writes the secular dipolar coupling as 22 strings, eight of them carrying √3 (the
satellite–central groups here); nothing in experiments/nmr, the OpenArcs registry, docs/proofs, the F-registry or the
Diagnostics compiles the coupling of two spin-3/2 nuclei into qubit gates or reads T₁ inside such a compile;
compute/RCPsiSquared.Core/Quadrupolar builds one nucleus from spin matrices (QuadrupolarGenerator) and from strings
(Spin32Strings), with no gates. Adjacency: the qubit chain above, under T₁ in its gates, also leaks off its span (3 · 10⁻⁴ per
row); its exact keep with sx in the compile, for static crosstalk on the gated bonds, comes through the turns'
characters (each rz a quarter turn, the same single-qubit gates on both qubits), not through gates that keep the sum.
THE_SODIUM_NUCLEUS_TWO_MIRRORS's two labellings hold a second encoding (I_z as IZ + ½ZZ, the central transition a
flip of b controlled by a), read here with the other 22 labellings on the basis states of two qubits; Souza et al.'s labelling is the one the
counting is written in.
-->

**What this is about.** The page on [checking open dynamics](README.md) asks for a law whose signal does not
shrink as the chain grows: an error the law should see must stay visible, in units of the shot noise at a fixed
number of shots, at every number of sites. The total spin of a qubit chain answers it in simulation, for a class of
errors. An isotropic coupling never moves the total spin, and where every site stands in the same light (Z-dephasing
at one rate, this repository's word for it) the light charges its transverse part one rate, so the transverse sum
of the sites' spins decays as one exponential, turning at the frequency of a uniform field along z, whatever the coupling
does inside. The same one-qubit noise on every qubit, applied as one layer per step, coherent errors included,
keeps the total spin on the Bloch equations of a single spin and changes only their parameters, so the check compares them with the programmed values. The
deviation then follows the start's sums, which grow as n from the starts the table uses, while the shot noise
grows at most as √n, so the error's visibility grows as √n (simulated up to six qubits). Such noise also keeps
every operator that is symmetric under exchanging the sites, and those commute with an isotropic coupling: for it
the check reads the device as n uncoupled qubits would and does not see whether the coupling was simulated right.
Noise that is not one uniform layer, other coherent errors and the sodium nucleus's encoding can bend the form;
which do and which do not is read below, one step at a time. At 10⁴ shots, with |+⟩ and |+i⟩ on alternate sites
and the largest of sixty values as the test, a Z rotation of a tenth of the model's rate stands out in every run,
while T₁, dephasing and flips at a fiftieth of the model's rate or less cross the level that noise alone reaches in
at most a quarter of the runs up to six qubits; for them the finding is the scaling, and the shares depend on the
start and on the test.

## The law, read on the cube

Every string in Σ_j X_j has one X letter, so the transverse total spin sits on one height of the [letter
cube](../../docs/THE_ONE_SQUARE.md), XY-weight one (S_z, with Z letters only, sits at height zero). Under
Z-dephasing at rate γ on every site, the light the chain stands in, in this repository's word for it, each X or
Y letter costs 2γ (the [Absorption
Theorem](../../docs/proofs/PROOF_ABSORPTION_THEOREM.md)), so every string of the sum is charged the same 2γ. An
isotropic Heisenberg coupling, at any bond strengths on any graph, commutes with the sum (not with a single X_j).
So 2S_x and 2S_y are exact modes at −2γ (with no field), S_z is conserved, and ⟨S⟩ follows the Bloch equations of a single spin;
a uniform field h along z turns the transverse part at the frequency 2h. The repository holds this: F50's c = 0 pair
([F50](../../docs/ANALYTICAL_FORMULAS.md#f50),
[proof](../../docs/proofs/PROOF_WEIGHT1_DEGENERACY.md#the-2n-conserved-operators-explicitly)), the letter-count
sums of the [Degeneracy
Palindrome](../spectral/DEGENERACY_PALINDROME.md#a-lower-bound-at-every-k-and-the-chains-commutant-counts), each an
exact mode, and the sorting of everything built from the total spin by XY-weight in [Spin
Translated](../../docs/quantum/SPIN_TRANSLATED.md) §4.

The same reading holds for any noise that charges each single-site letter by itself, X and Y alike where a
field turns the pair. Depolarizing at strength g
on every site, (g/3)(XρX + YρY + ZρZ − 3ρ), charges each letter 4g/3, and Z_tot and X_tot follow that one
exponential to 5 · 10⁻¹⁴ at three to five sites (random isotropic bonds, no field, |0⟩ and |+⟩ on alternate sites), while the single sites' ⟨Z_k⟩, which run from −1 to 1, leave it
by 0.06 to 0.30. What it needs is the same rate on every site.

Set beside [the law tried](README.md#the-law-tried) on the overview page, the two sit at height N and at height
one of the cube. A full-weight colouring, at height N, holds one rate at any per-site T₁ and T₂, and its signal
falls as e^(−t Σ 1/T₂,l). The transverse total spin, at height one, keeps a signal per site that does not fall
with N, and holds one rate only where every site carries the same rate. The colouring has the robustness to
unequal rates; the total spin pays it for the signal.

## As a check

In a simulation of an open chain the light is part of the target model, programmed with one rate on every site,
and the device adds its own noise. The prediction is the law itself,
⟨Σ X_j⟩(t) = e^(−2γt)·(X₀ cos 2ht − Y₀ sin 2ht), X₀ and Y₀ the start's sums. An error that acts on every qubit and
keeps the law's form changes the step's map on the total spin, and the sum follows the changed map, so its
deviation is set by the start's vector (X₀, Y₀, Z₀) and, for a constant term, by n. Where that deviation grows as n and
the shot noise of the sum as √n, the deviation in units of the shot noise grows as √n. An error that bends the form need not scale so.

The start decides the vector (X₀, Y₀, Z₀) of the sums. Under the same one-qubit noise on every qubit, as one
layer, the coupling enters neither the sum's law nor its shot noise, since (Σ X_j)² is built from the total spin
too: every operator built from the total spin commutes with an isotropic coupling, and a channel acting the same on
every qubit maps such operators among themselves (for qubits every operator symmetric under exchanging the sites is
a polynomial in the total spin, by Schur–Weyl). The run with the couplings switched off gives the same numbers (the row under
dephasing in the table). Read on the start instead of the readout, Class 3 of the [J-blind receiver
classes](../dynamics/J_BLIND_RECEIVER_CLASSES.md) is a case of it: under uniform dephasing a start in the
polynomial algebra of one total-spin component never feels the coupling. From |+⟩^⊗n the sums are largest and grow as n (dephasing on every qubit: z = 0.55·√n,
crossing the noise level in 10 % of the runs at one qubit and 45 % at six). From sites pointing in random
directions they grow on average only as √n, like the noise, and in the draw used (the first n − 1 directions kept
as n grows) the transverse sum |(X₀, Y₀)| is 0.6, 0.4, 0.9, 1.3, 0.9, 0.1 for n = 1 to 6; z does not grow
(dephasing on every qubit: 0.29, 0.17, 0.29, 0.34, 0.21, 0.04), and the Z rotation, whose deviation follows the
transverse sum, crosses in 5 % to 93 % of the runs. That start has a part along the z axis, which a coherent X
over-rotation tilts into the sum (crossing in 98 % of the runs or more), and from it the stray ZZ on every bond,
which bends the form, crosses in 28 % to 99 % of the runs at two to six qubits (z 2.41, 2.24, 2.80, 1.18,
1.67).
The table starts from |+⟩ and |+i⟩ on alternate sites: the sums grow with n, the coupling moves each site, by up to 0.9 away
from its own law at three sites and more, and the sum keeps the prediction to 10⁻¹⁴. Where the coupling matters
is in the rows that bend the form.

**On the qubit chain** (isotropic Heisenberg bonds of random strength, a field h Σ_j Z_j with 2h = 1.4, programmed Z light with 2γ = 1,
sixty steps of 0.05, 10⁴ shots). Device rates are in the model's time units and in the model's convention, so
dephasing at 0.01 charges the transverse sum 0.02, a fiftieth of the model's rate; they are applied over each
step. Rotations are angles per step, so −0.005 per step is 0.1 per unit time, a tenth of the model's rate. z is
computed from exact expectation values, no shots drawn: the largest, over the sixty times, of the deviation from
the prediction divided by the shot noise of Σ X_j at that time. The third column frees the rate alone, over the
range 0.2 to 2 (amplitude, frequency and a zero constant term stay programmed), and gives the smallest such largest z it
finds. The fourth adds
unit Gaussian noise to the sixty values and gives the share of 20 000 such runs whose largest value crosses 3.3,
the point that the largest of sixty values of pure noise crosses in one run in twenty.

| device error | z, n = 1 … 6 | z with the rate freed | runs crossing 3.3, n = 1 → 6 |
|---|---|---|---|
| none | 0.00 | 0.00 | 0.05 (noise alone) |
| T₁ at 0.01, every qubit | 0.14, 0.16, 0.19, 0.23, 0.25, 0.28 | 0.00 | 0.05 → 0.06 |
| dephasing at 0.01, every qubit | 0.55, 0.65, 0.76, 0.91, 0.98, 1.12 | 0.00 | 0.10 → 0.24 |
| the same, couplings switched off | 0.55, 0.65, 0.76, 0.91, 0.98, 1.12 | 0.00 | 0.10 → 0.24 |
| X flips at 0.01, every qubit | 0.31, 0.43, 0.52, 0.61, 0.67, 0.75 | 0.21 … 0.40 | 0.06 → 0.12 |
| Z rotation −0.005, every qubit | 3.65, 3.66, 4.87, 5.18, 6.05, 6.35 | 3.49 … 6.05 | 1.00 |
| X over-rotation 0.005, every qubit | 0.26, 0.32, 0.41, 0.45, 0.52, 0.55 | 0.21 … 0.55 | 0.06 → 0.10 |
| dephasing at 0.05, qubit 0 only | 2.67, 1.55, 1.27, 1.03, 0.94, 0.87 | 0.60 at most | 0.99 → 0.17 |
| couplings 10 % off | 0.00 | 0.00 | 0.05 |
| 0.05·Z_jZ_(j+1) added to every bond | 0.00, 0.27, 0.57, 0.24, 0.52, 0.31 | 0.51 at most | 0.08 at most |

Under the errors on every qubit that keep the form the deviation follows the start's vector, which here grows
as n (dephasing: 0.0045 per site at every even n, 0.0044 to 0.0050 at odd n), and z grows as √n (dephasing at
even n: 0.46·√n). The X over-rotation is small (about 0.23·√n): this start has no part along the z axis for it to tilt into the
sum. The stray ZZ, which bends the form, does not grow
steadily, and from this start it stays below the noise level; from random directions it does not (above). The
one-qubit row falls with n: an error on one site moves the sum by an amount that does not grow, and is diluted.
With unit noise added, the Z rotation crosses 3.3 in every run from one qubit on; dephasing on
every qubit crosses it in 10 % of the runs at one qubit and 24 % at six, against 5 % for noise alone. These shares
belong to this test, the largest of sixty values. A freed
rate absorbs T₁ and dephasing on every qubit entirely: what survives a free rate is the frequency (the Z
rotation) and the parts that are no rate.

**What a deviation is.** One full step, the coupling's gates, the model's light and the device's noise, read
exactly as a map on the operators, applied to the sums and decomposed by least squares on the sums and the
identity. The factor is the modulus of the step's eigenvalue on the transverse pair (on S_z its coefficient), the
residual is the norm of what is left, relative to the norm of the image. Four sites, isotropic bonds of other
random strengths, the same field, light and step:

| device error | the transverse pair (S_x, S_y) | S_z |
|---|---|---|
| none | factor 0.95122942 = e^(−2γΔt), residual 8 · 10⁻¹⁶ | factor 1 |
| T₁ at 0.01, every qubit | factor 0.95099165, residual 8 · 10⁻¹⁶ | factor 0.99950012, constant 1.0 · 10⁻³ (on S_z = Z_tot/2) |
| dephasing at 0.01, every qubit | factor 0.95027867, residual 8 · 10⁻¹⁶ | unchanged |
| X flips at 0.01, every qubit | factor 0.95075393, residual 1 · 10⁻¹⁵ | factor 0.99900050 |
| Z rotation −0.005, every qubit | angle per step (the argument of the pair's eigenvalue) 0.070 → 0.065, factor unchanged | unchanged |
| X over-rotation 0.005, every qubit | residual 5 · 10⁻³ off the pair's own span, 9 · 10⁻¹⁶ off (S_x, S_y, S_z, 1) | residual 5 · 10⁻³ off its own span |
| dephasing at 0.01, one qubit only | residual 4 · 10⁻⁴ | unchanged |
| X over-rotation 0.005, one qubit only | residual 2 · 10⁻³ off (S_x, S_y, S_z, 1) | in the same reading |

On the cube the reason is one line: a channel acting on one qubit at a time, the same on every qubit, applied as
one layer, sends each
one-site letter to a combination of one-site letters and the identity, so it sends S_x, S_y, S_z into their
own span. Such noise, a coherent rotation included, keeps the law's form exactly and changes the step's map on
(S_x, S_y, S_z, 1): a rate, a constant term, a frequency, the axis (the X over-rotation tilts it), or the balance of the
two transverse rates (X flips keep X and charge Y; the field mixes them, and the factor is the modulus of the
pair). The check is the comparison with the programmed map. A coherent error keeps the form exactly when it is a
term that commutes with every rotation (on any number of sites) plus a uniform field: a Hamiltonian whose
commutator maps the rotations' generators among themselves respects their commutators, every such map of the generators is that of
a rotation, and so the Hamiltonian is a uniform field up to such a term. The form can bend where the noise differs between qubits at some point of the step, even
when every qubit receives the same in total: the next bond gate then meets two qubits whose weight-one
coefficients differ, and it carries aX₁ + bX₂ into two-site strings unless a = b or the gate is a swap or the identity. On a ring of four with the gates one after another, each qubit in two
bonds, the programmed light applied after each bond gate on that gate's two qubits at half the rate leaves 2.6 ·
10⁻³ per step off (S_x, S_y, S_z, 1), and device dephasing at 0.01 per qubit and step so placed (0.005 after each gate) 5 · 10⁻⁵, against 10⁻¹⁵ for either as
one layer. For one-qubit noise placed with the gates, the form is kept when every qubit receives the same channel over the
step and the two qubits of each bond gate receive the same composed channel, order included, from that gate to the
end of the step
([`total_spin_layers.py`](../../simulations/verification/total_spin_layers.py)): walked backward through the step,
each gate then meets two qubits whose X, Y and Z have become the same combinations with the same constant, and an
isotropic bond commutes
with the pair's total spin. Every case read in which it fails bends. A brickwork step on a ring of four or six, each
qubit in one gate per layer, keeps the form to 10⁻¹⁵ with dephasing, T₁, a Z rotation or an X over-rotation after
each gate, and with the programmed light itself after each gate at half its rate. A chain of four, whose end qubits stand
idle in every second layer, bends (5 · 10⁻⁴ per step with dephasing at 0.01 after each gate and noiseless idle
qubits, the end qubits receiving less over the step), and keeps the form (10⁻¹⁵) when the idle qubits receive what
a gate gives or when the end qubits receive their missing dose in the first layer, after their gate; a ring of three with one gate per
layer bends (6 · 10⁻⁵) unless its idle qubit receives the same. Gate noise that differs from gate to gate (factors
0.5 to 1.5) bends the brickwork ring (3 · 10⁻⁴), and so does noise on two qubits at once (a coherent two-qubit
rotation e^(−0.01i Z⊗Z) after each gate, 3 · 10⁻²).

Where the rule holds the coupling is hidden again: walked backward, every gate meets an operator it commutes with and
does nothing to it, so the mean of the sum is what uncoupled qubits give (on the brickwork ring of four the mean and
the variance agree with the gates removed to 3 · 10⁻¹⁴).

Inside the compiled gates the layer rule does not reach: it walks the step backward through whole isotropic bonds,
and inside a bond the noise meets single terms, which do not all commute with the pair's total spin. [`total_spin_compiled_gates.py`](../../simulations/verification/total_spin_compiled_gates.py)
compiles each bond of the brickwork ring (θ = 0.25, no field) into three native rzz, one per term XX, YY and ZZ, each after
single-qubit basis changes (Qiskit at optimization level 1; 68 ns per rzz, the fractional rzz's length on a
transpiled schedule in RECORD_PARITY, and 32 ns per sx, assumed, where the reality window's replay uses 36 ns; rz virtual;
600 ns per step), and reads one step, with the light keeping e^(−0.1) of each transverse letter per step, on the operators. T₁ of 200 µs after
each timed gate gives the transverse sums a constant term, on X_tot 3.6 · 10⁻³ at n = 4, 5.4 · 10⁻³ at n = 6 and
7.2 · 10⁻³ at n = 8 (0.90 · 10⁻³ per site and step), on Y_tot 0.79 · 10⁻³ per site and step, beside a residual of
3 · 10⁻⁴ off (S_x, S_y, S_z, 1) at each n; pure dephasing in its place gives no constant (10⁻¹⁶), though it bends
Y_tot (residual 5.9 · 10⁻⁴) and gives X_tot and Y_tot different factors. The constant is
T₁'s pump D[σ⁻](I) = +Z ([F120](../../docs/ANALYTICAL_FORMULAS.md), the identity's velocity of
[the F81 bridge](../hardware/F81_VIOLATION_HARDWARE_BRIDGE.md)) carried by the basis changes onto a transverse
letter (on the letter cube the damping is two lights and the arrow I → Z): in the frames of the XX and YY terms
the arrow points onto X and, with weight cos 2θ, the XX term before it having turned the frame, onto Y, which is
why the constant on Y_tot is about 0.88 times that on X_tot; the trace feeds it for as long as the frame holds, the cube's reading of an sx frame in [the
reality window's §7](../hardware/REALITY_WINDOW_HARDWARE_PREDICTION.md) and σ⁻ seen in a turned frame in [the F82
proof](../../docs/proofs/PROOF_F82_T1_DISSIPATOR_CORRECTION.md). σ⁻ keeps conjugation by Z^⊗n (the turn by Z^⊗N of [the three
turns](../../docs/proofs/PROOF_BIT_B_PARITY_SYMMETRY.md#the-three-turns)), its two letters being odd under it; in
such a frame its letters mix even and odd, and a single jump with such a mixed pair breaks the turn (the F82
proof's rule for other dissipators; F61's letter rule), so the trace, even under the turn, feeds the sums, which
are odd. The grading so broken is the n_XY parity of [the parity selection
rule](../../docs/proofs/PROOF_PARITY_SELECTION_RULE.md), which damping keeps in the generator. The start
|+⟩, |−⟩ on alternate sites, whose sums the law puts at zero (below), reads the constant: 2.6 · 10⁻² in ΣX after
twelve steps at n = 4 and 5.2 · 10⁻² at n = 8, with T₁ at 200 µs and the light as above (their size in units of
the shot noise is not read here).

Half the difference of the sums from a start and from its image under Z^⊗n (|+⟩, |+i⟩ against |−⟩, |−i⟩), the
same circuit run twice, holds none of the constant: the two starts share the part that conjugation by Z^⊗n keeps (the even part) and have
opposite odd parts, so by linearity half the difference is what the circuit makes of the odd part alone, and the
constant, fed from the trace, is gone with everything else fed from the even part. What T₁ does to the odd part
stays. With an X flip in place of Z^⊗n the same move is F120's first hardware reading, which took the pump as the
half-sum and the decay rate as the half-difference of the slopes from the |0⟩ and |1⟩ preparations. The pair itself,
a start and its Z^⊗n image, is that of [the Z^⊗N partnership](../mirror/Z_N_PARTNERSHIP.md). Read as a dose response, in which the device's own rate drops out (the
rate λ fitted to steps 0, 2, …, 12 at light 0 and at 0.1 per step, and λ(0.1) − λ(0) − 0.1), T₁
inside the gates moves λ(0.1) − λ(0) − 0.1 by −1.1 · 10⁻³ at n = 4 and 6 from the start alone and by 2 · 10⁻⁶ or less
from half the difference.

Read whole at light 0, one step with T₁ of 200 µs inside the gates is, projected on (X_tot, Y_tot, Z_tot, 1), a
constant per site of 1.0 · 10⁻³ on X_tot and Z_tot and 0.88 · 10⁻³ on Y_tot, one diagonal entry 0.997772 for all
three sums (the three differ by 6 · 10⁻⁹), a symmetric part between X_tot and Z_tot (−2.4 · 10⁻⁴; 5 · 10⁻⁸ or less on
the other two pairs; across the six orders below it sits, at the same size, between the sums of the first and the
last term handed to the transpiler) and an antisymmetric part on all three pairs (up to 2.9 · 10⁻⁴); the constants per site and
every other entry are the same at n = 4, 6 and 8, and each row leaves a residual of 3 · 10⁻⁴ off the span. No field
stands behind the antisymmetric part: the damping's arrow makes it, as it makes every off-diagonal entry (below); with the entries to and from Z_tot the map's eigenvalues are 0.997975 and
0.997671 ± 2.8 · 10⁻⁴ i, so the equal diagonal is not an equal decay of every direction. With gain at the
same rate in place of the loss (σ⁺, the arrow reversed; XYZ, θ = 0.25, n = 4), the constants and every off-diagonal
entry change sign and the diagonal stays: the sum of the two runs leaves at most 1.4 · 10⁻⁷ on the off-diagonal entries,
the smallest of which is 1.3 · 10⁻⁴, and 1.5 · 10⁻⁶ on the constants summed over the four sites, against up to
4.0 · 10⁻³, both second order in 1/T₁, and the diagonals differ by 2 · 10⁻¹¹, third order; loss and gain at half the
rate each, as one channel, have no arrow, and leave the constants and the off-diagonal entries exactly zero (2.5 · 10⁻¹⁶ in floating point). Pure
dephasing of 200 µs in its place gives no constant and no off-diagonal part, and the factor 0.998002 on X_tot and
Z_tot against 0.997544 on Y_tot. At θ = 0.1 and 0.4 (n = 4) the factor under T₁ is again one for all three sums to the
digits printed (0.997962, 0.997488) on the diagonal, the constant on Y_tot is again about cos 2θ times that on X_tot, and the
symmetric part grows with θ (−1.0 and −3.6 · 10⁻⁴). To first order in 1/T₁ these entries are read again in the frames.
The whole bond keeps the pair's total spin, so the gates after a point pull a pair sum P_a + P_b back to what the
gates before it make of it; the script carries each pair sum through the compiled bond and, after each timed gate on
each qubit it takes, splits the damping (lumped after the gate) into the heights its two lights charge and its arrow,
I → Z on the states and Z → I on the operators. The heights cost
a transverse letter at the damped qubit half of what they cost a Z, so they take half the time the carried sum sits on
Z there plus half the time it is off the identity (each a weight times a duration, summed over the gates and both
qubits; a qubit spends 300 ns in a bond's gates in the nine-gate compiles below); beside it the reality window's §7
takes the time in such frames over T₁ as a budget for an odd letter. In every compile read here each rz is a multiple of π/2 and
both qubits take the same single-qubit gates (the script asserts both), so wherever both qubits have taken the same
gates the pair turns by XX, YY and ZZ (the three turns above, on the pair) are carried onto the same three in some
order, each commuting with every rzz, and the three pair sums keep three different characters under them, each even
only under its own letter's turn. Between the two qubits' gates of one moment the reading still holds: damping on one
qubit commutes with a gate on the other and, being covariant under rotations about z, with an rz on its own qubit, so it
can be read as if both had taken the same gates. The heights
commute with every turn and so give nothing off the diagonal. The arrow keeps the character of the turn whose letter
at the damped qubit is Z and flips the other two, so on the operators it carries the sum whose letter the frame puts on Z onto the
identity, the constant, and each of the other two into the other's character, and no sum onto itself: it gives the
constants (from the frames 1.0000 · 10⁻³ per site on X_tot and Z_tot and cos 2θ times that on Y_tot, at each of the
three θ), every off-diagonal entry (into X_tot from Z_tot −3.26 · 10⁻⁴, against −3.25 · 10⁻⁴ exact) and nothing on
the diagonal, gate by gate as the script prints. Each pair sum carries a two-site part, of amplitude sin 2θ, only
between the two rzz that mix it (its window): the last term's sum from the first term's rzz to the middle term's, the first term's
sum from the middle term's rzz to the last term's, and the middle term's sum from the first term's rzz to the last
term's. The arrow takes the Z at the damped qubit off such a part and lands the rest on the one-site part of another
sum. The middle sum's couplings come both ways at the same gates with opposite signs, each coupling antisymmetric: with the last sum at the
first term's rzz and with the first sum at the two sx before the last term's rzz, each landing on a sum inside its own
window, whose one-site part has the amplitude cos 2θ. The windows of the first and the last sum never overlap, so their
coupling comes one way at the middle term's rzz (on both qubits) and the other way at the two sx before it (one qubit
each), each time landing on a sum outside its window, at amplitude one, and with the same sign: it is mostly symmetric.
The signs come from the letters: a term P⊗P, the gate e^(−iθ P⊗P) carried as U·O·U† and ε(X,Y,Z) = +1, takes a sum
Q⊗I + I⊗Q into cos 2θ·(Q⊗I + I⊗Q) + ε(P,Q,R)·sin 2θ·(R⊗P + P⊗R), with R the third letter, and the arrow passes that
sign on, times the amplitude of the one-site part it lands on, landing on R's sum where the frame puts P on +Z and on
P's sum where it puts R there (every frame of these compiles puts its letter on +Z). So the two directions of each of
the middle sum's couplings carry opposite signs, and the two directions of the first and the last sum's coupling the
same sign.
Per step, to first order and with the damping after each gate, the first and the last sum's coupling has a symmetric part of size |sin 2θ|·(t_rzz + t_sx)/T₁ and an
antisymmetric part of size |sin 2θ|·|t_rzz − t_sx|/T₁, and the middle sum's antisymmetric couplings have the size
|sin 4θ|·t_rzz/T₁ with the last and |sin 4θ|·t_sx/T₁ with the first (t_rzz = 68 ns and t_sx = 32 ns here; the script checks these forms for the six orders at the three θ and four pairs
of durations, the couplings gate by gate, and the signs the letters give at θ = 0.1, 0.25, 0.4, 1.0 and −0.25). The exact map meets the frames on all nine entries, the gap falling as 1/T₁² from 0.2 to 2 ms. At
θ = 0.25, in the compile read here, the loss comes to 223 ns over T₁ per bond for each of X, Y and Z, so a diagonal
entry 1 − 2 · 223 ns/T₁ per step of two layers, though the parts differ: the carried Y sits on Z for 100 ns and off
the identity for 346 ns, the carried X and Z for 123 and 323 ns (at θ = 0.1 and 0.4 the sums are again equal, 204 and
251 ns, and Y's time on Z is again 100 ns). Pure dephasing costs the time the carried sum is off the identity and not
on Z, which gives its factors from the same frames (0.998000 and 0.997540 against 0.998002 and 0.997544 exact). Of
the six orders in which the three terms can be handed to the transpiler (θ = 0.25, n = 4), the four that compile to
nine timed gates give one diagonal entry to first order, the exact entries differing by 2 · 10⁻⁸ or less; XZY and YZX
compile to eleven, ending on a pair of sx gates, where the carried Z sits on Z 9 ns and off the identity 23 ns longer
than X and Y, and its entry is lower (0.997453 against 0.997613). The count of sx is the letters': an rz never changes which letter the
frame puts on Z and an sx always does, and the frame starts with Z on Z, holds each term's letter on Z through its rzz
and, since the whole bond keeps each pair sum, ends with Z on Z again, so each qubit needs at least one sx for each change
along Z, first, middle, last, Z: three when Z is the first or the last term and four when it is the middle one, as in
XZY and YZX (these compiles have exactly that many on each qubit; the script checks it at the five θ above). The windows give the parts. After each timed gate a
carried sum is off the identity at the damped qubit with weight ½ + w/2, w its two-site weight (sin²2θ inside its
window, 0 outside), and on Z with weight (1 − w)/2 if its own letter is the one on Z there and w/2 if not; in the nine-gate compiles, on each
qubit the frame puts each term's letter on Z for one sx and one rzz, t_sx + t_rzz = 100 ns, from the sx before its rzz through
that rzz (where a compile opens on an rzz, the first term's sx comes at the close). The first and the last sum are
inside their windows for 100 ns per qubit, never with their own letter on Z; the middle sum for 200 ns, half of it with
its own letter on Z. So, over the two qubits, the first and the last sum sit on Z for 100 ns + a and off the identity
for 300 ns + a, and the middle sum on Z for 100 ns and off the identity for 300 ns + 2a, with a = 100 ns·sin²2θ: what
the middle sum's own letter gives up on Z inside its window, against the first and the last sum, its longer window adds
off the identity, and the heights,
half of the two, cost 200 ns + a for each. In XZY and YZX the closing pair of sx, outside every window, puts Z, there
the middle term's letter, on Z for 32 ns more and every sum 32 ns more off the identity, which gives the 9 ns (32 ns − a)
and the 23 ns (a) above (the script checks these weights gate by gate, and these times for the six orders at the three
θ and four pairs of durations, 100 ns standing for t_sx + t_rzz and 32 ns for t_sx). The same windows give the
constants. The arrow takes a sum's one-site Z onto the identity while the sum's own letter is on Z, t_sx + t_rzz per
qubit; there the first and the last sum are outside their windows, at amplitude one, and the middle sum inside its own,
at amplitude cos 2θ. So, to first order, the constant per site and step is 2(t_sx + t_rzz)/T₁ = 1.0000 · 10⁻³ on the first and the last
sum and cos 2θ times that on the middle one, Y_tot in XYZ, and in XZY and YZX the closing pair of sx adds 2 t_sx/T₁ on
Z_tot (the script checks this for the six orders at the three θ and four pairs of durations, and at θ = 1.0, where
cos 2θ < 0, and −0.25).
One frame at a time the heights are the
theodolite's reading of the damping in an sx frame, its full height on the letter the frame puts on Z (TheodoliteTests,
In_The_Quarter_Turn_Frame_The_Damping_Arrow_Lands_On_Y); summed over the step, the full height for the time on Z and
half of it for the time off the identity and not on Z set the diagonal.

The constant reaches the sums from the even part of the start, and the even part feeds ΣX nearly through the trace
and ⟨Z_tot⟩ alone, the second through the arrow's entries above. At n = 4 and over twelve steps, at light 0 or 0.1,
the even parts of the zero-sum start, of |0101⟩, of the maximally mixed state and of |+⟩, |+i⟩ give ΣX within
3 · 10⁻⁵ of the projected map fed with ⟨Z_tot⟩ = 0 (0.0472 at light 0, 0.0262 at light 0.1 after twelve steps); those
of |0000⟩ and |1111⟩ (⟨Z_tot⟩ = ±4) stay within 1.2 · 10⁻⁴ of the map fed with their ⟨Z_tot⟩, and those of three
random product states and a random state within 7 · 10⁻⁵. Without its off-diagonal entries the map would put
|0000⟩ at 0.0473 rather than 0.0320 (light 0; the exact run gives 0.0321). The light, one layer at the end of the
step in the script, takes each transverse letter to e^(−ℓ) and so multiplies the constant on X_tot by exactly
e^(−ℓ); it does not charge Z_tot. From the maximally mixed start only the constant feeds ΣX at first (the pump's slope at I/d of F120, carried back
through the gates); the constant on
Z_tot then builds up ⟨Z_tot⟩ nearly alike in both arms, and it returns through the entry into X_tot. The ratio of two
arms run at different light reads mostly the light, falling with the steps because the two arms' sums level off at
different heights: ΣX at light 0.1 stands at 0.784, 0.655 and 0.555 of ΣX at light 0
after 4, 8 and 12 steps, the map meeting the exact run to 10⁻⁵, and the constant on X_tot and the diagonal entry
alone would give 0.55514 at twelve steps. At twelve steps, T₁ of 100 µs in place of 200 moves the ratio by
1.3 · 10⁻³, pure dephasing of 200 µs added by the same and of 50 µs by 5.2 · 10⁻³. These are far below the shot
noise: from this start ΣX has a variance of 4.00 = n after twelve steps, so 10⁴ shots resolve it to 0.02, against sums of 0.05
and 0.03, and at that budget the ratio itself is not resolved.

Every reading from total_spin_compiled_gates.py of T₁, gain or pure dephasing inside the compiled gates before this
paragraph, pure dephasing's zero off-diagonal part among them, lumps the damping after each gate; how the frames run inside a gate depends on the pulses. For XYZ at θ = 0.25, n = 4, T₁ of 200 µs and
light 0, with T₁ placed before each gate instead, the diagonal entry, the constants and the symmetric part stay to the
digits given above (the three diagonal entries now differing by 3 · 10⁻⁸), the antisymmetric part between X_tot and Z_tot changes sign, and the other two pairs exchange the
sizes of their antisymmetric parts, the one between X_tot and Y_tot becoming 2.9 · 10⁻⁴ per step. After each of 64 equal slices of every
timed gate, a constant generator through each and so one model of a pulse, the diagonal entry is 0.997821, the constant per
site 1.09 · 10⁻³ on X_tot and Z_tot, the symmetric part −3.1 · 10⁻⁴ between X_tot and Z_tot and −4.5 · 10⁻⁵ on the
other two pairs, and the antisymmetric parts between X_tot and Y_tot and between Y_tot and Z_tot 2.4 · 10⁻⁴ per step each.

Static ZZ crosstalk acting through the step bends the law less than the same angle as one layer at the end of the
step. In the script the crosstalk of each moment acts after that moment's gates, that of an sx moment as one lump in
the frame of the rzz that follows. On the bonds gated in a layer it then keeps the law exactly (residual 10⁻¹⁵):
both qubits take the same single-qubit gates, so in the programmed frame it is XX, then YY, then ZZ for 100 ns
each, which commute with the bond's three terms, an isotropic coupling added to the bond. The residual comes
from the ring bonds not gated in that layer. At 4 kHz (H = (2π · 4 kHz / 4) Z_aZ_b) the residual off (S_x, S_y, S_z, 1) is 1.4 to
2.5 · 10⁻³ per step at n = 4 and 6, against 1.1 · 10⁻² for the same angle as one layer at the end of the step,
and the dose response (from |+⟩, |+i⟩ alone, no T₁) moves by 2 · 10⁻⁵ or less against 2.0 · 10⁻⁴; at 16 kHz the residual is 5.7 · 10⁻³ to
1.0 · 10⁻² against 4.3 · 10⁻², and the dose response moves by 7 · 10⁻⁵ at n = 4 and 6 against 3.7 · 10⁻³ at n = 4 and 2.5 · 10⁻³ at n = 6.

Whether a bend can be seen at 10⁴ shots over 60 steps depends on the start and on the draw, and is not settled here.
Three bends were read at n = 4 and 6: dephasing at 0.05 after each gate times factors 0.5 to 1.5 on the brickwork
ring, the chain with noiseless idle qubits at the same dephasing, and a Z phase of 0.075 to 0.13 per step differing
between the qubits (one step of that circuit taken as one step of the model, dt = 0.05 at 2γ = 1). From |+⟩ and
|+i⟩ on alternate sites the programmed law reads them at 6 to 104 in units of the shot noise, mostly as the shift
of rate and frequency. From |+⟩ and |−⟩ on alternate sites (n even) every sum is zero, and so is the law's
prediction for every error that keeps the form and adds no constant term, and for T₁ alone after the gates, whose
constant term stays on S_z (T₁ beside an X over-rotation tilts it into the sum; T₁ inside the compiled gates puts
a constant there through the frames, above). Nothing is fitted there. With unit noise added at n = 4, five draws
of the gate factors on the brickwork ring stay at the 5 % of runs that noise alone crosses; the phase spread crosses in 15 % to 100 % of the runs over five draws of the phases, in 12 % to 100 % for one
of them over four draws of the couplings, and in 8 % to 40 % with its sign turned.

It bends where a coherent error is not a uniform field plus a term that commutes with every rotation
(the stray ZZ above), and where noise is correlated in some other ways than the covariances of
the next paragraph: collective amplitude damping D[Σ_k σ⁻_k] at 0.01 leaves 8 · 10⁻⁴ off the span, though it keeps
every operator symmetric under exchanging the sites, so the coupling stays hidden under it; Pauli-string jumps
that cover every site alike, such as Z_kZ_(k+1) on every bond of a ring, keep the form, since each string is
charged by itself.

**Blind.** Where the rest of the step keeps the form, every unitary error that commutes with the total spin: a wrong strength or a wrong bond of the isotropic
coupling, a stray SWAP, the Trotter error of the coupling's gates. And the covariances of correlated dephasing
whose jumps are one-site Hermitian operators with a real symmetric covariance: on a one-site operator the cross
terms of sites k and l cancel pairwise. With the same variance 0.01 on every qubit and a covariance of 0, 0.008 or
−0.003 on every pair, the transverse factor is 0.9502786705 each time along Z and 0.9507539287 each time along X,
residuals below 10⁻¹⁵. For Z this is the single-disagreement blindness of [the mirror under a shared
field](../mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md#the-blockwise-pairing) (F166): a coherence that disagrees at
one site pays its own rate whatever the covariances, as MirrorWorld's
[`Atmosphere.cs`](../../compute/MirrorWorld/Atmosphere.cs) adopts it ("a disagreement at one site alone is blind
to it").

The overview page's [Test 1](README.md#test-1-our-own-flight-kingston-2026-07-05) read the parts of the transverse
sum on Kingston, each qubit in X and in Y, with no programmed light and from a state the coupling does not move:
the rotation of one sign on all five qubits it found is, in this page's terms, a turn of each qubit's transverse
spin by a phase that differs between the qubits (−72° to −46° accumulated by step 10 without dynamical decoupling,
[`kingston_ab_full_weight.py`](../../simulations/verification/kingston_ab_full_weight.py)): a common turn, which this
check reads as a frequency error, and a spread between the qubits, which bends the form.

**Read as verification**, a known closed form is a prediction, not a proof of anything a simulator does: a
simulator that prints the formula passes it. Against an inaccurate simulator it is a scaling test of its rates,
frequencies and axes; against a dishonest one, of the kind the overview page names from Liu et al., it is none.

## The coherence of one excitation

The transverse sum is blind to errors that commute with the total spin, under noise that keeps its form (above).
[The grey glass](../../docs/THE_GREY_GLASS.md) says where the light passes whole while the coupling moves
something: on a subspace the Hamiltonian keeps and the light charges with one number. Start from |+⟩ on one site
and |0⟩ on every other. This start is the seed (|vac⟩ + |1_s⟩)/√2, s the start site, of [the dephasing front
renewal](../../docs/proofs/PROOF_DEPHASING_FRONT_RENEWAL.md) ([F126](../../docs/ANALYTICAL_FORMULAS.md#f126)): under
Z light, equal on every site and alone, four times the squared modulus of each coherence |1_n⟩⟨vac| below is the renewal's
coherent front at that site ([F73](../../docs/ANALYTICAL_FORMULAS.md#f73)), and the populations of the sites are half the ones
its renewal equation solves, the other half of the start staying in the vacuum. On the cube the coherence |1_j⟩⟨vac| between the excitation on site j and the vacuum is
|1⟩⟨0| on site j beside |0⟩⟨0| on every other site, the strings X_j and Y_j dressed with I and Z: one X or Y letter
each, height 1, one light 2γ. A bond's XX + YY carries it to the neighbour at height 1, and ZZ adds a phase. Under equal
light every block with no excitation on one side lies in one plane for any Hamiltonian that keeps the number of excitations
([F153](../../docs/ANALYTICAL_FORMULAS.md#f153)), so the n coherences evolve as e^(−2γt) e^(−i(H₁ − E₀)t), H₁ the
coupling read on one excitation and E₀ the vacuum's energy, the block whose generator
[F152](../../docs/ANALYTICAL_FORMULAS.md#f152) gives (the graph Laplacian at the isotropic point); step by step the
same holds in the Trotter circuit, whose gates keep the number of excitations, with the light one number per step.
Z light, T₁ and the noiseless gates keep the state on the vacuum and one excitation, so ⟨X_j⟩ and ⟨Y_j⟩ read the coherences,
in the same two bases as the transverse sum. This start and this readout have flown: [concentrator
reloaded](../hardware/IBM_CONCENTRATOR_RELOADED.md) read them on one site of a five-qubit chain, with programmed
light that differs between the sites by design, for a contrast of sites and not as a check; [the chiral mirror
prediction](../hardware/CHIRAL_MIRROR_HARDWARE_PREDICTION.md) writes the same coherence with its factor e^(−2γt).
That flight's arm without a sink, a Heisenberg chain of five, stored every other qubit read in Z, and read again
([`reloaded_one_excitation_room.py`](../../simulations/verification/reloaded_one_excitation_room.py)) its step as run
leaves the vacuum and one excitation. The programmed circuit allows at most one of the four other sites to be
excited in a shot; two or more read 1 in 0.95 % of the shots at step 1 and 12.2 % at step 8, where the readout
errors alone give 0.04 % and 0.7 %. Read with the readout corrected, their excitation reaches 0.64 by step 8,
against 0.40 programmed and above the one half the start holds.

Read against that day's calibration, the departure has the size the calibration gives the compiled step as rebuilt
([`reloaded_departure_reading.py`](../../simulations/verification/reloaded_departure_reading.py)). The start sits on
site 2 of the sites 0 to 4. The runner transpiled at optimization level 1, without fractional gates, and the job ran
with the sampler's defaults, no dynamical decoupling and no twirling; rebuilt offline from it with Qiskit 2.3.0 (the
flown circuit was not stored, the flight's version not recorded), that level compiles each of the three factors of a
bond, rxx, ryy and rzz, on its own: six CZ gates per bond and 24 per step. The calibration IBM serves for the
backend, last updated at 21:54 (+02:00), 22 minutes before the job, and holding the T₁ values the flight file stores,
gives CZ errors of 0.18 to 0.20 % on the four pairs and 2 to 4 · 10⁻⁴ on the one-qubit gates. With those numbers,
two-qubit depolarizing on each CZ at its reported error, one-qubit depolarizing on each sx, and T₁ and T₂ over each
step (the CZ length from the calibration, the sx length assumed, two sx taken in parallel), nothing fitted, the
circuit puts two or more of the four other sites at 0.98, 2.06, 3.28, 4.65, 7.75 and 11.02 % at steps 1, 2, 3, 4, 6
and 8, against 0.86, 1.93, 2.80, 4.46, 7.61 and 11.75 % read with the readout corrected, the two differing most at
step 3, where the model is higher, and at step 8, where it is lower; the calibration of 11:44 the same day gives
10.85 % at step 8. The comparison speaks for the size of the error more than for its kind, and coherent errors were
not run: with the gate errors halved and doubled the model gives 5.68 and 20.59 % at step 8, and at the same error
per CZ two independent one-qubit channels give 9.53 %, the Paulis with an X or Y letter alone 11.46 % and IZ, ZI and
ZZ alone 9.23 %, the sx noise and the relaxation kept in each (without CZ noise they give 2.30 %). The basis changes
around a CZ change its frame, so a Z error there does not keep the number of excitations: noise inside the compiled
circuit's intermediate frames is conjugated by the gates around it, as [the reality
window](../hardware/REALITY_WINDOW_HARDWARE_PREDICTION.md) puts it for its own zero. After one step both sites of a
bond are excited together far more often than independent flips allow: the readout-corrected probability is 0.48 ±
0.05 % for the end bond (3, 4) and 0.24 ± 0.04 % for the end bond (0, 1), against 0.05 and 0.01 % for independent
flips matched to each site's excitation, and the calibration circuit with every qubit in |0⟩ shows neither pair in
8192 shots (it does not test readout crosstalk from an excited neighbour). The model's two-qubit errors make such
pairs too, and the model is close to mirror symmetric: after one step sites 0 and 4 both at 0.96 %, the pair (0, 1)
at 0.48 % and the pair (3, 4) at 0.45 %. The device is not: it holds the model's share on (3, 4) and half of it on
(0, 1) after one step, less than the model on (0, 1) at every step; sites 1 and 3 sit below the model (site 1 at
every step, by 23 to 37 %, site 3 from step 2 on) and sites 0 and 4 above it (site 4 at every step, site 0 from step
2 on). The phase of ⟨X⟩ + i⟨Y⟩ on the start site is set by the ZZ energy (with no ZZ it is 0 at every step; with the
hopping halved it is 91.7° at step 8, against 91.1° programmed), and it lags the model's: 7.0°, 13.5°, 28.9°, 49.9°
at steps 1, 2, 4 and 8 against 11.3°, 22.4°, 43.9°, 82.5°. The model with the ZZ factor at 0.6 of its angle and the
model with a common Z turn of −0.075 rad per step on every qubit come within 3° of it at steps 1, 2, 4 and 8; a Z
turn on the start qubit alone, all three matched to the first steps, misses step 8 by 14°. Six days earlier, on the
same five qubits in another circuit started from |+⟩ on every site and without decoupling, the overview page's [Test
1](README.md#test-1-our-own-flight-kingston-2026-07-05) read turns of one sign on every qubit that differ between the
qubits. Leakage out of a qubit's two levels, read as 1, is not separated from a flip here.

[`one_excitation_coherence.py`](../../simulations/verification/one_excitation_coherence.py) runs it on an open
chain of isotropic Heisenberg bonds started at its end (θ = 0.25, light 0.1 per step, the loss each coherence pays,
twenty steps, 10⁴ shots per basis; device dephasing and Z phases are given the same way, T₁ as the excitation's loss), exactly in the n + 1 dimensions of the vacuum and one excitation, which meet the full density matrix at
n = 4 below 5 · 10⁻¹⁶. The largest deviation from the programmed run over steps, sites and the two bases, in units
of the shot noise, noise-free, and at n = 32 the same with one common rate and one common phase per step fitted
freely:

| error | n = 4 | n = 12 | n = 32 | n = 32, rate and phase freed |
|---|---|---|---|---|
| the hopping 5 % strong on every bond, ZZ kept | 6.38 | 5.37 | 5.37 | 3.99 |
| every bond 5 % strong | 9.58 | 8.44 | 8.44 | 4.35 |
| the ZZ part 5 % strong on every bond | 10.10 | 9.54 | 9.54 | 1.71 |
| bond (2,3) 5 % strong | 4.01 | 1.84 | 1.84 | 1.57 |
| the middle bond 5 % strong | 3.73 | 1.35 | 0.35 | 0.29 |
| device Z phase 0.01 per step on every site | 3.05 | 2.05 | 1.98 | 0.00 |
| device dephasing 0.01 per step on every site | 2.83 | 1.95 | 1.92 | 0.00 |
| device dephasing 0.005 to 0.02 per step, one draw per n | 3.84 | 2.76 | 2.18 | 0.43 |
| T₁ 0.01 per step on every site | 1.47 | 1.01 | 0.99 | 0.00 |

A common rate and a common phase commute with the motion inside the block, so noise of the kinds read here (dephasing, a Z
phase, T₁) that is the same on every site, applied as one layer per step, goes to zero once they are freed. The hopping error is what they cannot absorb
(3.99 at n = 32; no share was computed for the freed column); the ZZ error leaves 1.71 on this open chain started at its end. Local errors fade with their
distance from the start, at a reach the light sets, about ten sites here: bond (2,3) keeps 1.84 from n = 6 on,
below the level noise alone reaches, and the middle bond falls from 3.73 at n = 4 to 0.35 at n = 32. So, with the programmed rate and phase, in this one
setting and up to n = 32, a uniform error of the hopping keeps its size once the chain is longer than the reach (5.37
from n = 12 on), which is the overview page's criterion. For a local error the
deviation does not shrink within the reach of a start, but the largest value over all sites gathers sites without
signal: for bond (2,3) the share of runs with unit noise crossing the level noise alone crosses in 5 % of the runs
falls from 54 % at n = 6 to 14 % at n = 32, as that level rises from 3.70 to 4.11. These shares assume noise
independent from site to site, while one setting reads every site from the same shots. Dephasing that differs from
site to site bends the coherences. X flips, over-rotations, leakage and readout errors, which take the state off
the vacuum and one excitation, were not read here, nor errors inside the compiled gates, where a Z error takes it
off as well (above).

The price: the coherences carry one excitation, and Σ_j |⟨1_j|ρ|vac⟩|² ≤ p₀p₁ ≤ 1/4, p₀ and p₁ the weights of the
vacuum and of one excitation (Theorem 2 of [the block coherence bound](../../docs/proofs/PROOF_BLOCK_CPSI_QUARTER.md)),
so the signal does not grow with n as the transverse sum's does. Whether some reading at one light height both
grows with n and sees the coupling is not known. The law of one excitation is computable at any size: the reading
checks the couplings a simulator compiles, not the many-body dynamics they produce. The two starts need the same
readout and complement each other: the transverse sum grows with n and is blind to errors that commute with the
total spin, the coherence of one excitation sees a uniform error of the hopping at a size that does not shrink past its
reach. The
grey glass notes that a grey block of more than one cell with the hopping at work under equal light has not been
flown; with the programmed light equal on every site, this reading would fly it, seen through the device's own
light, which differs between the qubits.

## With the spin

The sodium nucleus, spin 3/2, sits on two qubits, |00⟩ the level m = +3/2. Its quadrupolar relaxation, Redfield
and secular, with the dynamic frequency shift set to zero
([`QuadrupolarGenerator`](../../compute/RCPsiSquared.Core/Quadrupolar/QuadrupolarGenerator.cs)), has three
spectral densities J₀, J₁, J₂, at zero, once and twice the Larmor frequency. In the string labelling of [the two mirrors
page](../nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md) (Souza et al.'s), I_z = ZI + ½IZ and I_x = (√3/2)IX + ½(XX + YY), the first bit
the high one. Rates below are in the normalization of `QuadrupolarGenerator` and of the sodium pages; the scripts'
dissipator is twice it.

**Where the law holds.** I_z is a mode of one nucleus's relaxation exactly where J₁ = J₂, at rate 6J₁; I_x exactly
where J₀ = J₂, at rate 3(J₀ + J₁), 9 at densities (1, 2, 1) and at (2, 1, 2), residual below 10⁻¹⁴; off those lines
the residual is not zero. The reason is the angle between the two bases on [the two mirrors
page](../nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md#the-irreducible-tensors-in-strings): I_z is turned between the string
classes ZI and IZ, whose rates meet only where J₁ = J₂. I_x is turned in the same way between IX, the satellites at 3(J₀ + J₁) at
ω_Q = 0, and XX + YY, the central transition at 3(J₁ + J₂), which meet where J₀ = J₂ (the [two mirrors
page](../nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md)'s rates); at ω_Q = ω = 0 relaxation turns the transverse rank-1
part into rank 3 only off that line. For n nuclei, I_z,tot follows one exponential where J₁ = J₂ and the coupling keeps it (offsets,
splittings, the secular dipolar coupling, Ising terms), which [the sodium chain](../nmr/THE_SODIUM_CHAIN_SHARP_SUBSPACES.md) holds
at two nuclei, as an eigenoperator among its cells with no bright nucleus; I_x,tot follows one exponential, turning at the offset, where J₀ = J₂, with no splitting, one offset
for all nuclei and the isotropic coupling (the secular dipolar coupling, not isotropic, does not commute with
it). Both need the same densities on every
nucleus.

**The dynamics under the sum.** With every nucleus started differently, so that the coupling moves magnetization
between them, the sum keeps the prediction to 4 · 10⁻¹⁴ (two and three nuclei, longitudinal, and transverse with
the nuclei pointing in random directions), while single nuclei leave their own exponential by 0.23 to 0.48 and
their free precession by 0.27 to 0.73 (in units of the spin, whose m runs from −3/2 to 3/2). With densities that
differ from nucleus to nucleus, each nucleus at extreme narrowing with its own scale (longitudinal, dipolar, two
and three nuclei), the sum leaves the sum of each nucleus's own exponential by 0.080 and 0.153, and by 10⁻¹⁴ once the couplings are removed: the exchange carries magnetization
between rates. These runs have no device noise.

**What the encoding changes.** One step of 0.05 at two nuclei, read off I_z,tot and the identity
(longitudinal) or off I_x,tot, I_y,tot and the identity (transverse). I_z is two strings with a single Z letter each, ZI and IZ. Under the same noise on every qubit, T₁ changes the rate and
the constant term and flips the rate alone (residuals below 10⁻¹⁴), dephasing and a Z rotation are not seen at all, and the form bends where the qubits differ (T₁ at 0.01 and
0.02 on the two qubits of a nucleus, residual 2 · 10⁻⁴ per step) or under an X over-rotation, which on two qubits
is no rotation of the spin: it leaves 5 · 10⁻³ per step off the span (4.5 · 10⁻³ off the whole total spin and the identity), first order in the angle, while the
sum's own factor moves only at second order (0.9512175 against 0.9512294). I_x mixes IX, with X or Y on the low
bit alone, and XX + YY, on both bits. Errors that treat the two parts alike keep the transverse law: dephasing of
the low bit (residual 9 · 10⁻¹⁶) and Z rotations of −0.010 on the high bit and −0.005 on the low, which are the
rotation e^(−iφI_z) of the spin (a frequency shift, residual 9 · 10⁻¹⁶). Errors that treat them differently bend
it: dephasing of the high bit, which charges XX + YY and not IX (residual 5 · 10⁻⁴ per step, the whole of the
uniform dephasing's), the same Z rotation on both bits (2.4 · 10⁻³), T₁ (1 · 10⁻⁴) and flips (8 · 10⁻⁴). In the
step's map the spin turns much of the rate test into a test of the form; whether that bend can be seen at a given
number of shots is the table's question. For a qubit the total spin's letters and the identity are the whole
one-site algebra, so the same one-site channel on every qubit, applied as one layer, keeps the form; a spin 3/2 carries ranks 2 and 3 beside them, and a
channel on it keeps the form only where it sends the rank-1 part into ranks 0 and 1. The device's noise is not the nucleus's relaxation, as Seetharam et al. note
in the overview page's [NMR strand](README.md#the-nmr-strand); here the encoding is what makes the difference
visible in the step's map.

**Through compiled gates.** On a device the coupling is compiled, and T₁ acts inside the gates
([`sodium_compiled_gates.py`](../../simulations/verification/sodium_compiled_gates.py): two nuclei, the longitudinal
step above with one draw of its couplings, T₁ = 200 µs linear per gate, 68 ns per two-qubit gate and 32 ns per sx).
In strings I·S is 22 Pauli strings in five groups: the four ZZ strings, and four flip-flops, of the satellites (carried
by the low bit) with each other, of a satellite with the other nucleus's central transition |01⟩ ↔ |10⟩, both ways
(the eight strings that carry √3 in [the sodium chain](../nmr/THE_SODIUM_CHAIN.md)), and of the central transitions
with each other. Each group commutes within itself and with I_z,tot, so a step compiled group by group, a Trotter split
of the coupling since the groups do not all commute, keeps the longitudinal law exactly without device noise (residual
5.5 · 10⁻¹⁵). A whole step takes 99 two-qubit gates and 321 sx with the coupling compiled as one unitary in cz, and 88
rzz and 127 sx group by group, where the four qubits are busy for 2.7 to 5.6 µs. In that compile T₁ as one layer,
equal on every qubit, changes only the rate and the constant (residual 5.5 · 10⁻¹⁵); at each qubit's busy time it bends
the law by 5.3 · 10⁻³ per step, and after each gate on every qubit, the gates one after another and the idle qubits
decaying too, by 1.3 · 10⁻². To first order, every qubit decaying through every gate, the factors made of rz and rzz
alone, each nucleus's own gates and the zz group, leave nothing off the span, their frames keeping every letter of
I_z,tot on Z; the flip-flop groups bend, by heights and arrow, the central transitions' with each other most
(1709 ns of heights and 1242 ns of arrow off the span per step, over T₁). Each group gives I_z,tot back as a whole, so
only frames inside a group bend. In this labelling, where every native gate commutes with I_z,tot and every qubit decays alike at every moment,
the law holds; that condition cannot be met for the satellite–central groups with gates on one or two qubits. Such a gate
commutes with the weighted sum of its two bits, which has four distinct levels unless both bits are high or both low,
so it is diagonal, and for two equally weighted bits free only on |01⟩ and |10⟩, and it keeps the high bits' count and
the low bits' count apart; the satellite–central groups change both. For the central transitions' group, which keeps
them, this is not decided here. No other labelling of the levels on the basis states meets that condition either. Of the 24 ways to put a nucleus's four levels on the
basis states of its two qubits, eight make I_z a sum of single Z letters, the bits weighing 1 and ½ as here: they are this
labelling with its bits swapped or flipped, so the counting holds for them after that relabelling, a swap and an X on each
flipped qubit. In each of the other sixteen I_z carries the string ZZ, and T₁ equal on every qubit, with no gate at all, bends the
law. ZZ decays twice as fast as a single Z, and on the operators its arrow lands on single Z letters; the only
combinations with single Z letters where the two make up for each other are, by the three equations on the coefficients, multiples of ZI + IZ − ZZ, one less four times the projector on the
all-excited state, which has three equal levels. In the bits a, b of
[the two mirrors](../nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md#the-one-bit-the-slow-field-reads), a the parity of Souza et al.'s two bits as in
that page's two labellings, so 0 on the outer levels, and T₁ decaying toward |0⟩, I_z = IZ + ½ZZ and the part off the span, over the
norm of I_z,tot, is √(14/25) · p(1 − p) for the decay probability p, and every gate on two qubits that commutes with I_z,tot is
diagonal. Of the 576 choices for two nuclei, equal T₁ keeps exactly the 64 with both labellings among the eight. Labellings
on other product states, on entangled states or on more qubits are not read. On this compile T₁ also moves the step's factor on I_z,tot from 0.951 to between 0.933 and
0.899, by the placement, 0.4 to 1.1 times the programmed decay of 4.9 % per step, and bends the law by 5.3 · 10⁻³ to
1.3 · 10⁻²: with these gates on such a device the simulated step of two nuclei is not the model's step.

**In units of the shot noise.** Longitudinal runs couple the nuclei by the secular dipolar coupling with offsets
and splittings, all of random strength; transverse runs by isotropic Heisenberg terms of random strength, with one
offset, ω = 2, for all nuclei; "coupling
10 % off" scales every coupling strength by 1.1, "Ising crosstalk" adds 0.05·I_zI_z on every bond. Every nucleus
starts at m = +3/2 (longitudinal) or at m_x = +3/2 (transverse), a state the coupling does not move at the start;
the moving starts above are the dynamics without device noise. Model rate 1 (the
I_z rate in the scripts' units), sixty steps of 0.05, device rates 0.01 in the same units, 10⁴ shots, z and the
freed rate as on the qubit chain; n = 1, 2, 3, 4 longitudinal, n = 1, 2, 3 transverse.

| | z by n, programmed rate | z by n, rate freed |
|---|---|---|
| model alone, both | 0.00 (deviations below 10⁻¹³) | 0.00 |
| longitudinal, model at J₂ = 0.6 J₁ against the J₁ = J₂ rate | 18.9, 27.9, 34.3, 39.7 | 1.06, 1.49, 1.87, 2.15 |
| longitudinal, device T₁ | 1.10, 1.56, 1.91, 2.20 | 0.74, 1.04, 1.28, 1.47 |
| longitudinal, device flips | 1.07, 1.51, 1.85, 2.13 | 0.00 |
| longitudinal, device dephasing, coupling 10 % off, Ising crosstalk | 0.00 | 0.00 |
| longitudinal, X over-rotation 0.005 per qubit and step | 0.15, 0.08, 0.09, 0.09 | 0.04 at most |
| transverse, device dephasing | 1.33, 1.82, 2.22 | 0.00, 0.03, 0.04 |
| transverse, device T₁ | 0.34, 0.46, 0.57 | 0.01 at most |
| transverse, device flips | 0.71, 0.95, 1.16 | 0.17, 0.22, 0.27 |
| transverse, Z rotation −0.005 per qubit and step | 2.52, 3.78, 4.62 | 2.50, 3.74, 4.56 |
| transverse, couplings 10 % off | 0.00 | 0.00 |
| transverse, offset error +0.05 on nucleus 0 | 2.51, 1.78, 1.45 | 2.51, 1.77, 1.45 |
| transverse, model at J₂ = 0.6 J₀ against the J₀ = J₂ rate | 5.36, 6.50, 7.83 | 0.21, 0.23, 0.35 |

The longitudinal T₁ row divided by √n is 1.10 at every n, its deviation per nucleus 0.0123 at every n; the X
over-rotation, which bends the form, does not grow. A freed
rate absorbs the flips entirely, the transverse dephasing and T₁ almost entirely, and the transverse flips in
part: the encoding's bend, exact in the step's map, is too small to be seen at these shots and times. What a
freed rate leaves: the constant term T₁ puts into the longitudinal law (a constant freed too would absorb it, the step's
map closing on I_z,tot and 1), still growing as √n; the transverse Z rotation, a frequency shift that on two bits
also bends the form; the longitudinal model run off its density line, growing as √n (1.05 to 1.08 times √n), while the
transverse one stays small; and the one-site offset error.

Sodium ions in solution carry no isotropic coupling between them: the chain here is a target for a simulator,
not a description of brine, and so are the density lines: a spectral density that falls strictly with
frequency reaches J₁ = J₂ or J₀ = J₂ only in the limit of extreme narrowing.

## At the seam

The overview page holds, beside its colouring, the outside family of subspaces and observables that decay at one
rate. Of the newer uses, GUESS (arXiv:2603.13060, v1 March 2026) reads the decay of a quantity the ideal dynamics
keeps constant on hardware to mitigate noise in a closed simulation, and states that symmetry and target must
match in weight ("observables with different weights exhibit different decays"); here the decay is part of the
target and programmed, and the sum sits at weight one. The Hamiltonian half of the law is what NMR meets as
magnetic equivalence: a scalar coupling between magnetically equivalent nuclei does not show in their spectrum.

## Open

- For the transverse sum, noise inside the compiled gates other than T₁, pure dephasing and static crosstalk, other
  compilations than three native rzz (the six orders of the bond's terms are read for T₁ alone and at
  n = 4, their exact maps at θ = 0.25), how the frames run inside a gate, which the pulses set, crosstalk spread through the sx pulses (the reality window's replay runs it so), the
  durations a device serves on the day, and whether the virtual rz that prepares a start's Z^⊗n image changes the
  coherent errors of the gates after it; the bends of noise placed with the
  gates at more than six qubits, in other draws and on a device; readout assignment and preparation errors, which the programmed amplitude would read
  as decoherence; a noisy readout rotation for the transverse sum; the cost on
  a device (each site read in two bases).
- Device noise during real exchange in the sodium chain, from starts the coupling moves (the qubit chain's table
  has it).
- For the sodium nuclei through compiled gates: whether gates that each commute with I_z,tot build the central
  transitions' group (the satellite–central groups need a native gate on three qubits or more), labellings of the levels on other product states than the basis states, on entangled states or on more qubits, and the transverse law, which these five groups do not keep one by
  one; whether another split of I·S keeps I_x,tot, or exp(−iθ I·S) must be compiled whole, is not read.
- Whether a rate and a form read together, the qubit chain's comparison of parameters and the spin's bend of the
  form, separate the device's noise from errors of the programmed relaxation as it is compiled.
- Under a shared gradient ([the sodium chain](../nmr/THE_SODIUM_CHAIN_SHARED_GRADIENT.md#a-shared-gradient), correlated quadrupolar
  relaxation of two nuclei), whether I_z,tot and I_x,tot still follow one exponential.
- Device noise of the size the overview page's Kingston counts show, a phase of 0.075 to 0.13 per step of that
  circuit and different from qubit to qubit: whether it can be seen, read above for a few draws at n = 4 and 6 with
  one Kingston step taken as one model step, is open, and so are other programmed rates and a device.
- For the coherence of one excitation: starts along a chain longer than its reach, or a test restricted to the reach,
  for local errors; errors that take the state off the vacuum and one excitation, in the simulation; in concentrator
  reloaded, the kind of the gate error (which Paulis, coherent or not), what places the excitation where the
  calibrated model does not (all four other sites), what makes the phase lag (a common Z turn, Test 1 having read
  turns of one sign with a spread between the qubits, or a weaker effective ZZ, which would have to come through the
  CZ and sx gates, rz being a frame change rather than a pulse), and leakage out of a qubit's two levels.
- No hardware run with programmed light on the transverse sum; Test 1's Kingston counts hold it without (above).
  The coherence of one excitation flew in concentrator reloaded with light unequal by design; with equal light it has
  not flown.
