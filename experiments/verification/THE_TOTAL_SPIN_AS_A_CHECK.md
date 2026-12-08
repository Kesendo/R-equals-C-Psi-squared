# The total spin as a check

**Date:** 2026-12-07 and 2026-12-08
**Authors:** Thomas Wicht, Claude (Opus 5.5)
**Status:** Simulation. Trotter circuits with the model's relaxation applied exactly as a channel and device noise
on the qubits, read in units of the shot noise; and one full step of each circuit read exactly as a map on the
operators, at four qubits and at two nuclei, which decides whether an error bends the law or only changes its
parameters; the same with the noise after each gate, at three to six qubits, and whether its bend can be seen; the coherence of one excitation, read against n up to 32 in its exact subspace and in concentrator reloaded's stored counts; and the dynamics under the sum without device noise. No hardware run with programmed light; the overview page's Kingston counts are read again.
**Scripts:** [`total_spin_trotter.py`](../../simulations/verification/total_spin_trotter.py) (the shot-noise
tables, about two minutes), [`total_spin_one_step.py`](../../simulations/verification/total_spin_one_step.py) (one
step exact, seconds), [`total_spin_dynamics.py`](../../simulations/verification/total_spin_dynamics.py) (the
dynamics under the sum); those three import [`total_spin_model.py`](../../simulations/verification/total_spin_model.py).
[`total_spin_layers.py`](../../simulations/verification/total_spin_layers.py) (noise after each gate: the layer rule
and whether its bend can be seen, seconds) and
[`one_excitation_coherence.py`](../../simulations/verification/one_excitation_coherence.py) (the coherence of one
excitation, about twenty seconds) stand alone;
[`reloaded_one_excitation_room.py`](../../simulations/verification/reloaded_one_excitation_room.py) reads the stored
counts of concentrator reloaded's arm without a sink.

<!-- STAGE 0 SWEEP RECORD (2026-12-07 and 2026-12-08; two scouts, the pointers below read at the source)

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
through Lemma A1, the k = 1 sums named there as the Z-count operators of the weight-1 proof); nmr/THE_SODIUM_CHAIN.md near :112 (at two nuclei with identical
rates I_z,tot is an eigenoperator of L, in the cells with no bright nucleus, where J₁ = J₂); nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md near :28 (the
rates, at ω_Q = 0 satellites 3(J₀ + J₁), central transition 3(J₁ + J₂)), near :256 (the central transition's rate as the mean
of the two longitudinal rates, offered as a check of the model on one sample) and near :366 to :370 (at
ω_Q = ω = 0 the rank-3 part grown from transverse rank 1 vanishes exactly when J₀ = J₂);
hardware/CORNER_BEAT_HARDWARE_PREDICTION.md near :803 and :816 (total magnetization carries no beat;
post-selection on total excitation removes leakage); dynamics/J_BLIND_RECEIVER_CLASSES.md, Class 3, and
mirror/ORTHOGONALITY_SELECTION_FAMILY.md, instance 6 (a start in the polynomial algebra of one total-spin
component never feels J under SU(2) Heisenberg and uniform dephasing, through Newton's identities; the glossary's
J-blind entry); mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md, F166, "The blockwise pairing" (a coherence that
disagrees at one site pays its own rate whatever the covariances); nmr/THE_SODIUM_CHAIN.md, "A shared gradient"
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
OpenArcs registry: the total-spin ladder S⁻P_m on the −2γ line at residual exactly 0 (near :5049).
Brickwork and idle qubits, searched across docs/ and experiments/: PROOF_ZETA2_ANTI_PROTECTION and
PROOF_MIRROR_ORDER_SORTING read a symmetry that commutes with the noiseless brickwork step, layer by layer, the
nearest object to the layer rule and not the same one; nothing on noise placed with the gates.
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
Claim graph and Diagnostics: F50WeightOneDegeneracyPi2Inheritance; SodiumChainWitness.IzTotalIsEigenoperator
(n = 2); QuadrupolarGenerator, the exact spin-I relaxation generator.
docs/GLOSSARY.md, docs/SYMMETRY_FAMILY_INVENTORY.md: searched for total spin and the uniform weight-one mode;
neither holds an entry on the transverse total spin (the inventory's "The substrate: U(1) × U(1)" holds the
conservation of S_z; the glossary holds J-blind, above).
docs/LITERATURE_REVIEW.md: searched for symmetry verification and for conserved quantities as checks; nothing as
checks (it holds Albert and Jiang 2014 on symmetries and conserved quantities of Lindbladians).
docs/CAUGHT_ERRORS.md: the 2026-12-08 entry on SPIN_TRANSLATED §4 (the square sorts like the sum).
Adjacency: THE_SODIUM_CHAIN's I_z,tot and F50's c = 0 pair are one mechanism (a collective operator H keeps,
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

Whether a bend can be seen at 10⁴ shots over 60 steps depends on the start and on the draw, and is not settled here.
Three bends were read at n = 4 and 6: dephasing at 0.05 after each gate times factors 0.5 to 1.5 on the brickwork
ring, the chain with noiseless idle qubits at the same dephasing, and a Z phase of 0.075 to 0.13 per step differing
between the qubits (one step of that circuit taken as one step of the model, dt = 0.05 at 2γ = 1). From |+⟩ and
|+i⟩ on alternate sites the programmed law reads them at 6 to 104 in units of the shot noise, mostly as the shift
of rate and frequency. From |+⟩ and |−⟩ on alternate sites (n even) every sum is zero, and so is the law's
prediction for every error that keeps the form and adds no constant term, and for T₁ alone, whose constant term
stays on S_z (T₁ beside an X over-rotation tilts it into the sum). Nothing is fitted there. With unit noise added at n = 4, five draws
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
and |0⟩ on every other. On the cube the coherence |1_j⟩⟨vac| between the excitation on site j and the vacuum is
|1⟩⟨0| on site j beside |0⟩⟨0| on every other site, the strings X_j and Y_j dressed with I and Z: one X or Y letter
each, height 1, one light 2γ. A bond's XX + YY carries it to the neighbour at height 1, and ZZ adds a phase. Under equal
light every block with no excitation on one side lies in one plane for any Hamiltonian that keeps the number of excitations
([F153](../../docs/ANALYTICAL_FORMULAS.md#f153)), so the n coherences evolve as e^(−2γt) e^(−i(H₁ − E₀)t), H₁ the
coupling read on one excitation and E₀ the vacuum's energy, the block whose generator
[F152](../../docs/ANALYTICAL_FORMULAS.md#f152) gives (the graph Laplacian at the isotropic point); step by step the
same holds in the Trotter circuit, whose gates keep the number of excitations, with the light one number per step.
Z light, T₁ and the gates keep the state on the vacuum and one excitation, so ⟨X_j⟩ and ⟨Y_j⟩ read the coherences,
in the same two bases as the transverse sum. This start and this readout have flown: [concentrator
reloaded](../hardware/IBM_CONCENTRATOR_RELOADED.md) read them on one site of a five-qubit chain, with programmed
light that differs between the sites by design, for a contrast of sites and not as a check; [the chiral mirror
prediction](../hardware/CHIRAL_MIRROR_HARDWARE_PREDICTION.md) writes the same coherence with its factor e^(−2γt).
That flight's arm without a sink, a Heisenberg chain of five, stored every other qubit read in Z, and read again
([`reloaded_one_excitation_room.py`](../../simulations/verification/reloaded_one_excitation_room.py)) its step as run
leaves the vacuum and one excitation. The programmed circuit allows at most one of the four other sites to be
excited in a shot; two or more read 1 in 0.95 % of the shots at step 1 and 12.2 % at step 8, where the readout
errors alone give 0.04 % and 0.7 %. Read with the readout corrected, their excitation reaches 0.64 by step 8,
against 0.40 programmed and above the one half the start holds. Which process carries the state out, coherent,
incoherent or leaked, the counts do not say.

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
the vacuum and one excitation, were not read here.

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
splittings, the secular dipolar coupling, Ising terms), which [the sodium chain](../nmr/THE_SODIUM_CHAIN.md) holds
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
(longitudinal) or off I_x,tot, I_y,tot and the identity (transverse). I_z is two strings with Z letters only. Under the same noise on every qubit, T₁ changes the rate and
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

- Noise inside the compiled gates (the layer rule above reads noise after them); the bends of noise placed with the
  gates at more than six qubits, in other draws and on a device; readout assignment and preparation errors, which the programmed amplitude would read
  as decoherence; a noisy readout rotation for the transverse sum; the cost on
  a device (each site read in two bases).
- Device noise during real exchange in the sodium chain, from starts the coupling moves (the qubit chain's table
  has it).
- Whether a rate and a form read together, the qubit chain's comparison of parameters and the spin's bend of the
  form, separate the device's noise from errors of the programmed relaxation as it is compiled.
- Under a shared gradient ([the sodium chain](../nmr/THE_SODIUM_CHAIN.md#a-shared-gradient), correlated quadrupolar
  relaxation of two nuclei), whether I_z,tot and I_x,tot still follow one exponential.
- Device noise of the size the overview page's Kingston counts show, a phase of 0.075 to 0.13 per step of that
  circuit and different from qubit to qubit: whether it can be seen, read above for a few draws at n = 4 and 6 with
  one Kingston step taken as one model step, is open, and so are other programmed rates and a device.
- For the coherence of one excitation: starts along a chain longer than its reach, or a test restricted to the reach,
  for local errors; errors that take the state off the vacuum and one excitation.
- No hardware run with programmed light on the transverse sum; Test 1's Kingston counts hold it without (above).
  The coherence of one excitation flew in concentrator reloaded with light unequal by design; with equal light it has
  not flown.
