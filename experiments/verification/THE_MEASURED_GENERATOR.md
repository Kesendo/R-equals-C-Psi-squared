# The measured generator: our instruments on a Lindblad tomography

**Date:** 2026-12-03 and 2026-12-04
**Authors:** Thomas Wicht, Claude (Opus 5.5)
**Status:** One published two-transmon Lindblad tomography (Samach et al.) read by the sextant, the
repository's exact instrument for pairing, on the letter cube and in floating point. The restricted fit is taken exactly, the free fit in floating point; the paper's Fig. 8 is read against both through a
semidefinite program for the diamond norm. Boulant et al. (liquid NMR) is not yet read.
**Scripts:** [`measured_generator_samach.py`](../../simulations/measured_generator_samach.py) (seconds, needs sympy)
and [`measured_generator_samach_fig8.py`](../../simulations/measured_generator_samach_fig8.py) (about 70 minutes, needs
cvxpy with the Clarabel solver).

<!-- STAGE 0 SWEEP RECORD (2026-12-03 and 2026-12-04; four scouts and two readers, the pointers read at the source marked "read")

docs/ANALYTICAL_FORMULAS.md: "tomograph" appears for state tomography in our hardware rows and, in F167's open
list, for one published NMR tomographic data set, in which F167's rate identity holds within the printed errors
(ONE_NUCLEUS_TWO_BASES.md, read); nothing on Lindblad or process tomography of a generator, Pauli transfer
matrices, gate-set tomography or Pauli fidelities (grep). The entries that bear on a measured generator: F1's
Breaks-for list (depolarizing and correlated Kossakowski noise), F82, F84, F137 (the centre is an identity: one
candidate centre, the trace over the dimension, so a large distance there means no centre works; the lab frame can keep the
rates paired and lose the single centre of the complex spectrum, read), F158, F166 (correlated Z dephasing: the
price becomes an anticommutator and the single centre fails; a Kossakowski matrix that is not real breaks it).

docs/proofs/: PROOF_F82_T1_DISSIPATOR_CORRECTION.md, open generalization 2, and PROOF_F84_AMPLITUDE_DAMPING.md,
its open list, both name an L extracted by process tomography as not yet done: f81_violation evaluated on it
would be a T₁ readout blind to every Pauli channel, and with F84 a temperature independent vacuum rate (read).
INCOMPLETENESS_PROOF.md, §6 item 0: the condition on a bath that moves by itself, not done (read).

docs/outbound/NOISE_ASYMMETRY_SYMMETRY_SCALAR.md, section 2: the object handed outward is exactly this case, "any
N-qubit Lindbladian L (a fitted one, from process tomography or Lindblad estimation)", with the scalar
V(L) = 2^(N−1)·√(Σ_l (Γ↓_l − Γ↑_l)²) for independent per-qubit emission and absorption, the net one-way flux and
not 1/T₁, zero for every Pauli channel, computed on a raw fitted generator as the fit residual of
recover_H_odd_from_M_anti in simulations/framework/diagnostics/f81_pi_decomposition.py; its section 5: on a fit
whose channels are exactly dephasing and σ⁻ it equals the fitted rate by construction, and as a norm it is biased
upward by fit noise, to be read against a refit-noise null (read). The outbound arc is parked
(docs/outbound/README.md, read); its un-park conditions name a reason to contact a community, a clean review and
verified citations.

experiments/: apart from this page, no generator measured by someone else. IBM_HARDWARE_SYNTHESIS.md, "What would measure palindromic
pairing": direct measurement on qubit hardware not performed, it would need process tomography or Hamiltonian
learning (read). F81_VIOLATION_HARDWARE_BRIDGE.md: the number is the net flux γ↓ − γ↑ = z∞/T₁, not 1/T₁; the
identity-velocity identification is exact for the local σ± and Pauli-channel family only, and tilted-axis
dephasing registers (an axis in the Y-Z plane does not); correlated non-unital channels write into the same odd cells with either sign; its recipe needs a
diagonal idle Hamiltonian, the scalar itself being independent of H (read). F112_HARDWARE_LENS_KINGSTON.md (55 fits, identifies no noise channel; a runaway
fit value must not be read as a rate) and F113_T1_EXTRACTION_KINGSTON.md (four fits; a fit-against-calibration T₁
gap is not separable from epoch drift, read): our own fitted generators. IBM_QUANTUM_TOMOGRAPHY.md: single-qubit
STATE tomography on ibm_torino, a reconstructed trajectory, not a generator; there the free-induction T₂* came out
2.7 times shorter than the published echo T₂ (read). Earlier tests against outside data:
THE_SHARED_FIELD_IN_A_CRYSTAL.md (multiple-quantum NMR; the Markovian reading fails) and the sodium pages
(ONE_NUCLEUS_TWO_BASES.md with a published tomography, the agarose pages) (a reader). Our own flights:
REALITY_WINDOW_HARDWARE_PREDICTION.md (a library of nineteen fitted error terms did not account for the forbidden
readings) (a reader).

OpenArcs registry: "tomograph" and "Kossakowski" return nothing (grep); outbound_label_adapters is the adapters'
own arc; gamma_book_enforcement_boundary asks for an explicit conversion at every ingestion boundary; the arc
site_resolved_vacuum_block measured, at the Torino profile, a factor 4 between the Pauli normalization of the
Hamiltonian and the J/4 one (read).

fw.Confirmations: 24 entries, all IBM, the latest dated 2026-07-15; "tomograph" there means state tomography in
our own flights; none comes from an outside dataset. The entries that bear on noise models:
price_pair_locality_marrakesh_july2026 (not an exact F1 centre measurement),
f84_heating_leg_attribution_kingston_july2026, f120_moment_tower_kingston_june2026 (T₁ telegraphs on minute scales),
gamma_0_marrakesh_calibration, f83_pi2_class_signature_marrakesh, chiral_mirror_law
(a reader; the count, through fw.Confirmations.list_names, and the dates checked).

docs/GLOSSARY.md: the T₂ → γ section (the factor-2 trap; T₂ > 2T₁ as a broken record; echo and Ramsey times are
not Lindblad rates); nothing on Kossakowski matrices or Pauli fidelities (grep).

docs/CAUGHT_ERRORS.md: the traps an outside generator meets: σ⁻ written as |1⟩⟨0| (the process tomography of
failed_third.py read a different slowest rate under the two labels), a row-stacked generator against a
column-stacked state, γ = 1/T₂; and the 2026-08-29 entry, a "palindromic pairs" count on a marginal decided by the
code rather than the physics (read in part).

Claim graph (compute/RCPsiSquared.Core): no claim takes a measured generator; CalibrationChain converts T₂ to
γ = 1/(2T₂) for Z dephasing only; F1SpectrumStatistics reads a pairing distance on rates alone; F166's
CorrelatedZDephasingPriceClaim (a reader). Live witnesses (compute/RCPsiSquared.Diagnostics): none takes a fitted
L; T1DissipatorPrediction holds F82's prediction and its inverse; CorrelatedZDephasingPriceWitness takes a Z
covariance (a reader).

The instruments and the builders (a scout, from code; checked where used): the setting line takes Pauli templates with integer
coefficients, the one-site jumps loss, gain, X, Y and Z at integer rates, and Pauli-string jumps; the Sextant in
code also takes one-site jumps with Gaussian-integer entries. No instrument takes an error bar. Of a correlated
entry across two sites only a covariance among the Z_l is taken (MirrorWorld's Atmosphere at one common site rate,
the sharedfield witness, the framework's correlated Z dephasing); the other cross-site entries of a generic
two-qubit Kossakowski matrix fit no setting. Floating-point builders take any H and any jumps (lindbladian_general,
LindbladianBuilder.Build), and spectrum_pairing_error reads the distance of a spectrum from pairing at a centre
passed to it.

The objects of the section on Fig. 8 (grep over the stores and the code): outside this page's own files (its Fig. 8
script and data files, its index row in experiments/README.md, docs/CAUGHT_ERRORS.md), "diamond norm" appears
only in D06_SPECTRAL_GAP.md and its gate simulations/d6_time_reading.py, where the dual side of the same program
bounds how far a run is from its long-time state (half the diamond norm of e^(tL) minus the projection onto the
kernel); the repository's own "diamond" names other objects, among them the containment diamond of sectors under
F125 (docs/ANALYTICAL_FORMULAS.md, PROOF_CODIM1_BY_ADDITIVITY.md, the OpenArcs registry). The Helstrom phrase
appears for states in PROOF_RECORD_PARITY_LAW.md ("the Helstrom single-shot readout quality"), beside a trace
distance between two states that is a product of factors bounded by 1, so the halved norm (the OpenArcs registry calls the phrase a gloss): the same half against full
question, on the side of states (read).
Besides this page and its Fig. 8 script, the word Choi appears in 32 tracked files, among them as the Choi-Jamiolkowski
map in KMS_DETAILED_BALANCE.md, as a positivity check in
PROOF_F112_CROSS_DEPHASE_VIA_KLEIN_V4.md, as a rank in THE_LABEL_MAP.md and CrossoverMirrorSqrtNinetyClaim, and in
SodiumExperimentInStringsWitness with the input factor first, where the Fig. 8 script puts the output first; of those
read, none besides D06 and its gate (named above) measures a distance between two channels (simulations/verification/choi_jamiolkowski_test.py compares the Choi
matrices of Π and of the transpose, neither of them a channel). Watrous' semidefinite program and cvxpy: no other
committed file imports cvxpy than D06's gate, named above.

Outside literature (a scout, arXiv pages): no downloadable continuous-time Lindbladian of one to three qubits with
error bars was found. Printed as numbers without error bars: Samach et al. (two transmons), Boulant et al. (two
protons in liquid NMR); Howard et al. (one NV centre) prints its jump operators in the text and only plots its
dissipation matrix. With error bars and data, but per
gate rather than idle: gate-set tomography error generators (Mądzik et al., arXiv:2106.03082; Blume-Kohout et al.,
arXiv:1605.07674). Sparse Pauli-Lindblad models (van den Berg et al., arXiv:2201.09866) only in figures. Not opened:
Chen et al., arXiv:2111.04754, exceptional points of a transmon's Liouvillian. The authors' public code
(github.com/jborregaard/Lindblad_tomography; its 35 code and readme files grepped, the two-qubit driver Lindbladian.m
and its likelihood likelihood_Lindblad1.m read, and the single-qubit pair): no file computes δ, a diamond norm or Fig. 8, and none fits the
restricted model. Its two-qubit parameter file Lindblad2020.mat, created 16 April 2021 and stored in the order B ⊗ A,
holds rates 0.102, 0.068, 0.058 and 0.054 and an exchange entry of magnitude 0.016 rad/µs, so it is not the printed
fit, and it holds a1 and a2 and no maxL, so the driver's save line, which writes maxL, did not write it. The driver and the likelihood place H at different ends of the parameter vector, and the likelihood sets H(3,2)
to conj(H(3,2)) where the driver sets conj(H(2,3)). The likelihood (with likelihood_Lindblad2.m, read too) builds
the generator for row stacking and applies it to MATLAB's column-major reshape, so it evolves the transposed model
ρ ↦ Φ(ρᵀ)ᵀ (the complex-conjugate one where H is Hermitian), which leaves the diamond norm of a difference of two
such channels as it is, the Choi matrix being transposed whole, and under which a Hermitian H acts as −Hᵀ,
so a fit made with it would print the real part of every entry of H with its sign reversed and the jumps
complex-conjugated; and in all six likelihood files, one- and two-qubit, the preparation of |−⟩ is the matrix of
|+⟩ (hadm = hadp); and the likelihood replaces a time step's negative log-likelihood by 10¹⁰ times its modulus when the imaginary part exceeds 10⁻⁶ of the real part, while a one-sided
entry makes the evolved matrices non-Hermitian and the probabilities complex.

The pairing distance of the real parts (a scout; the four pointers read): F5's row on Pauli channels holds the
floor as its rate shortfall, 2·Σ_l min_P γ_P^l, attained at H = 0; F173's paragraph on amplitude damping
(PROOF_SIGNED_MASK_BALANCE_BREAK_SIZE.md) the far edge's miss Σ_l κ_l/2 at H = 0 with the one-site rates; F137 the one-site
thermal dissipator, triangular in the Pauli basis, its net rate moving no eigenvalue; the sextant's page the one-site
eigenvalues and (3/2)·a²·b. A saturation at T₂ ≤ T₁ is stated nowhere (searched by T₂ ≤ T₁ and its spellings,
saturat, crossover, min( beside the damping). The OpenArcs arc bit_exact_vocabulary measured a slope that is Nγ/2
before its division by the spectral radius, the branch Σ_l a_l/2 on a star, without that reading (the scout's
reproduction, not checked here). The greedy meters (F1SpectrumStatistics, the framework's symmetry.py) take the sum
of the Z rates as their centre and match greedily, so on these generators they could read another number.

The letters and the numerical-range bound (read; a reader with the repository lens): F172's proof §4 (the bound
for any dissipator and any H, one way only, adding up over sites); the absorption theorem's remark on generality (the
Rayleigh mean, damping's values (−1 ± √2)γ/2 and −γ/2); F158's strip; F5's row and its closing lines (no operator
anticommutes with all three Pauli operators of a site); NumericalRangeBound and Spin32QuadrupolarMirrorsClaim in
compute/RCPsiSquared.Core, SodiumTwoMirrorsWitness in compute/RCPsiSquared.Diagnostics, THE_SODIUM_NUCLEUS_TWO_MIRRORS.md
(the same bound); the sextant's loss paragraph (no pairing at any H without the arrow, the case with an arrow left to
the rates); LETTERCUBE.md (heights and the arrow; the cube decides nothing about a spectrum) and THE_ONE_SQUARE.md §9.
This instance, loss, gain and co-axial Z light with an arrow, was not found (searched: numerical range, Bendixson,
self-adjoint part, partner of the steady state, for any H). Adjacent: the sodium page reads the same bound and does
not cite this page.

Adjacency: the instrument pages cite the fitted-generator line (SEXTANT.md cites F81_VIOLATION_HARDWARE_BRIDGE.md
for the temperature split and F113_T1_EXTRACTION_KINGSTON.md), but none of that line (the bridge, the adapter,
F112, F113) cites an instrument page, so the link runs one way (read, grep in both directions).
IBM_QUANTUM_TOMOGRAPHY.md bears on any comparison with a published T₂ (free induction against echo). F5's row on
Pauli channels holds the same one-site object as F137, F173's paragraph on amplitude damping and the sextant's loss
paragraph. F5 cites none of them; F137 and the sextant's page do not cite F5; F173's document does, its far edge's
shortfall being F5's error, but not in that paragraph. F173's paragraph and the sextant's, which state the same
one-site spectrum and third trace, both cite F137 and not each other (grep).
-->

## What this is about

Everything our instruments know, they learned from generators we wrote down ourselves. This page takes one we did
not write: a Lindblad generator measured on a real device by Lindblad tomography, a Hamiltonian, jump operators and
rates, published by the group that measured it. We ask the instruments what they can take of it, what they say
about it, and where they fall silent. The page is a notebook: it grows as the trial goes on, and its last section
holds what is open.

Two words carry the page. The spectrum of a generator L of N qubits, its 4^N eigenvalues, **pairs** when it is carried onto itself by λ ↦ −λ − c with
c = −2·Tr L/4^N, so that it is symmetric about its centre Tr L/4^N: the palindrome of
[F1](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md). Whether a spectrum pairs is the question the
[sextant](../../compute/MirrorWorld/instruments/SEXTANT.md) answers from a one-line input, its setting line, exactly
where it returns a yes or a no. **V** is the noise asymmetry scalar of the
[adapter](../../docs/outbound/NOISE_ASYMMETRY_SYMMETRY_SCALAR.md), a note of this repository written for outside
readers: the norm of the part of a generator that the square of F1's mirror turns odd, left after the Hamiltonian
commutators are projected out; under loss and gain on each qubit, Γ↓·D[σ⁻] + Γ↑·D[σ⁺], it is 2^(N−1) times the
2-norm of the net fluxes Γ↓ − Γ↑ of the qubits.

The repository has asked for this before, in three places: two proofs name a generator extracted by process
tomography as their open hardware step ([F82](../../docs/proofs/PROOF_F82_T1_DISSIPATOR_CORRECTION.md),
[F84](../../docs/proofs/PROOF_F84_AMPLITUDE_DAMPING.md)), and the [IBM synthesis](../hardware/IBM_HARDWARE_SYNTHESIS.md) records
the direct measurement of the pairing as not performed. The
[noise asymmetry adapter](../../docs/outbound/NOISE_ASYMMETRY_SYMMETRY_SCALAR.md) was written for exactly this object;
it had read our own parameterized fits, never a free-form fit or one made by someone else.

What came out, in short:

- **The restricted fit,** whose jumps the paper fixes to loss, gain and Z dephasing on each qubit, **goes into the
  instruments' setting line exactly,** every convention written down, and the sextant decides it. The free fit,
  whose jumps are free-form and, as printed, on one qubit depend on the state of the other, is outside that grammar
  and is read in floating point only; there V gives its first reading of a free-form fit made by someone else,
  0.07196 /µs with the rates in 1/µs and its jumps as printed, its difference from the restricted fit's not read without a refit-noise
  null.
- **The restricted fit's noise pairs for no Hamiltonian:** its letters on the letter cube, through the
  numerical-range bound, keep every eigenvalue at least Σ_l 1/(2T₁,l), T₁ = 1/(Γ↓ + Γ↑) of the fit, 0.027 /µs in the
  reading Fig. 8 selects, from the partner the steady state would need, whatever Hermitian H is. With the printed H
  the sextant returns an exact no, which the exact odd trace keeps at any common scale of the rates, its jump
  operators normalized or bare (the paper fixes them only up to a factor), and in that reading the real parts miss
  pairing by 0.02704 /µs. V on it is a readback of its rates, twice the 2-norm of the net fluxes Γ↓ − Γ↑.
- **The fits differ from the paper's Table 1,** another estimator on other data: in the reading Fig. 8 selects,
  the restricted fit's qubit A relaxes in about 36 µs against 26 µs, and in both fits each qubit's coherence, the other qubit in |0⟩, decays 29
  to 42 % faster than the Ramsey times there.
- **The paper's Fig. 8,** read with the printed numbers, plots half of the diamond norm that its caption, its axis
  label and its Eq. (19) name, and decides the restricted fit's normalization and the unit of the rates, the free
  fit's own jumps then checking the normalization and Table 1 the unit. The alternatives computed that keep the full norm, a misprint of the exchange
  entry (the |01⟩⟨10| element of the free fit's H) or that entry set on one side of the diagonal only, as in the
  authors' public two-qubit likelihood, come no nearer than an rms of 0.0052 (the misprint, its size fitted; the entry one-sided 0.081, halved 0.0059) against 0.0021,
  and the factor ½ rests on the exchange entry as printed.

## How the trial is run

1. **A verdict is the instruments' when it comes out of a run,** with the command and its output on this page.
   What a paper says is marked as read at the source; what someone else computed is used only after it has been
   recomputed here. Every number below that comes from the printed generators is printed by one of two scripts:
   [`measured_generator_samach.py`](../../simulations/measured_generator_samach.py), which reads the matrices the paper
   prints from [a data file](../../simulations/results/measured_generator/samach_2021_printed.json) holding the printed
   tokens unchanged, and, for the paper's Fig. 8,
   [`measured_generator_samach_fig8.py`](../../simulations/measured_generator_samach_fig8.py) (it needs cvxpy with the Clarabel solver), which
   also reads [the figure's markers](../../simulations/results/measured_generator/samach_2021_fig8.json), read off the
   figure's own file, and an example of two generators within ±0.0005 of every printed number, Eq. (12) by its Hermitian part (the
   section on Fig. 8). The verdicts come from
   the sextant runs shown.
2. **The translation is part of the trial.** Every step from a paper's numbers to an instrument's input is written
   down: units and frame, scale and rounding, the conventions mapped term by term (the rate in front of the
   dissipator, the normalization of the jumps, σ⁻ = |0⟩⟨1|, the order of the qubits), and what is left out. Where a
   paper can be read more than one way, every reading is carried until one of the paper's own numbers decides
   between them, and a number that decided a reading is not then counted as a check of it.
3. **Every verdict of an instrument gets a second route that shares none of its code:** the generator built in
   floating point from the paper's numbers ([`lindbladian_general`](../../simulations/framework/lindblad.py)) and its
   spectrum computed by an eigensolver. V, which no instrument computes, is read on that route alone, against its
   closed form where the fit has one.
4. **What a frame, a normalization or a convention can move is reported with what moves it.**

## The data

- **Two transmons, idle** (read at the source): Samach et al., *Lindblad tomography of a superconducting quantum
  processor*, Phys. Rev. Applied **18**, 064056 (read in arXiv:2105.02338v5). Both of its two-qubit generators are
  maximum-likelihood fits, the state-preparation and measurement errors extracted first from the data at zero
  duration. A free fit, Eq. (12)
  for H and Eqs. (29) to (32) for four jump operators normalized to Tr(L L†) = 1 at rates 0.071, 0.097, 0.042 and
  0.055 "MHz"; a restricted fit, Eq. (33) for H, with jumps "∝" σ_z ⊗ 𝕀, 𝕀 ⊗ σ_z, σ⁻ ⊗ 𝕀, 𝕀 ⊗ σ⁻, σ⁺ ⊗ 𝕀, 𝕀 ⊗ σ⁺ at
  0.071, 0.091, 0.055, 0.048, 0.001 and 0.004 "MHz". Fig. 8 compares the two fits' channels at 161 durations up
  to 80 µs (from t = 0 every 0.2 µs to 20 µs, then every µs). Table 1 gives T₁ = 26 µs and 35 µs and Ramsey T₂ = 25 µs and
  24 µs, from fits of the raw data of subsets of the single-qubit tomography sequence with no pulses on the
  neighbouring qubit: another estimator on other data. Appendix D gives single-qubit jump operators and rates for
  qubit A, Eqs. (35) and (36), with no Hamiltonian. The paper computes the ZZ shift from the free fit's H as 416 kHz,
  against 425 kHz from the device parameters.
- **Two protons in liquid NMR** (not yet read at the source): Boulant, Havel, Pravia and Cory, quant-ph/0211046.

## What the repository says before the numbers go in

Samach et al. measured nothing about pairing (Boulant et al. is not yet read), and what the repository can say in
advance follows from the model class rather than from the data:

- **A lone qubit under loss and Z light (Z dephasing) does not pair:** at a loss rate a > 0 and a Z-light rate b it
  pairs only at b = 0, the third trace of M, the generator shifted by its centre, being (3/2)·a²·b
  ([the sextant's page](../../compute/MirrorWorld/instruments/SEXTANT.md), the loss paragraph, with no Hamiltonian);
  [F137](../../docs/ANALYTICAL_FORMULAS.md#f137)'s co-axial row reads the same break on the Heisenberg chain of three
  sites, at one point of its rates. With a Hermitian Hamiltonian, on any number of
  qubits, the numerical-range bound of [F172's proof](../../docs/proofs/PROOF_QUDIT_CLOCK_MIRROR.md), §4, excludes a
  pairing from the rates alone wherever the margin it gives is positive, and says nothing elsewhere (the section on the letters and
  the bound).
- **The asymmetry scalar is a readback on a restricted fit.** On a generator whose channels are exactly dephasing,
  emission and absorption on each qubit, V equals the closed form of the fitted rates by construction
  ([the adapter](../../docs/outbound/NOISE_ASYMMETRY_SYMMETRY_SCALAR.md), sections 5 and 6). Within the local σ± and
  Pauli-channel family it reads the net flux Γ↓ − Γ↑, not 1/T₁ ([the hardware bridge](../hardware/F81_VIOLATION_HARDWARE_BRIDGE.md));
  outside it, a jump that mixes axes can register too (the adapter, section 6; the bridge's class scope, which
  exempts axes in the Y-Z plane). It can say
  more than the fitted rates only on a free fit, and only against a refit-noise null.
- **Pauli channels give V = 0 by construction,** every mixture of them included; a unital channel that is not a
  Pauli channel need not (the adapter, section 6).

So the trial is about reach: what of a measured generator the instruments can take, what they say, and where the
translation or the grammar ends.

## The translation

Samach et al., free and restricted fit:

- **Units.** The paper labels H "in units of 2π×MHz", but converts qubit A's detuning in Eq. (12), 0.258, into
  0.258/2π MHz = 41.1 kHz, so the entries are angular frequencies in rad/µs; the ZZ shift read this way, 416 kHz in
  the paper and 416.2 kHz recomputed here, lies 2.1 % below the 425 kHz the paper derives from the device
  parameters (read at the source), in magnitude: under ρ̇ = −i[H, ρ], its Eq. (8), Eq. (12)'s H gives
  4·h_ZZ = +416.2 kHz, h_ZZ its coefficient of Z ⊗ Z (Eq. (33)'s +416.5 kHz), and its Eq. (34) with Table 1's values −425.5 kHz. The signs differ; the sign
  of a fitted H rests on how the fit was implemented, which the paper does not state (Open).
  The rates, labelled "MHz", are in 1/µs, the reading Fig. 8 decides when read with the printed numbers (the next
  section); read as cyclic frequencies, 2π times the printed number per µs, they would grow by 2π against H, and the
  restricted fit's T₁ would be about 6 µs against Table 1's 26 and 35 µs (the second route).
- **The free fit's jumps are used as printed.** Their Tr(L L†) is 1.0000, 1.0006, 0.9992 and 1.0008 rather than the
  stated 1; renormalized, they move its centre, real-part distance, V and slowest rates in the fifth decimal (V 0.07194 against
  0.07196).
- **The dissipator.** The paper's master equation, its Eq. (8), puts each rate γ in front of
  D[L]ρ = LρL† − ½{L†L, ρ}, the form the sextant and the floating-point route below take as well.
- **A misprint.** Eq. (12) prints the entries (2,4) and (4,2) both as −0.019 + 0.004i, so it is not Hermitian.
  Three readings are carried: its Hermitian part, which sets both to −0.019, and the two that keep one printed
  entry and conjugate the other. They move the free fit's centre, distances and slowest rates in the fifth decimal at most, V not at all,
  and the rms residual against Fig. 8 (the next section) by less than 10⁻⁴; the table shows the Hermitian part.
- **Frame.** H is written relative to the frame of the driving pulses (the paper at Eq. (12), read at the source), the frame the fits
  were made in; everything below is read in it.
- **The restricted fit's normalization is not printed** ("∝"); Fig. 8 decides it when read with the printed numbers
  (the next section): the operators
  are normalized as two-qubit operators, Tr(L L†) = 1 over both qubits like the free fit's, σ_z ⊗ 𝕀/2 and
  σ⁻ ⊗ 𝕀/√2, so a printed rate γ stands as γ/4 in front of D[σ_z ⊗ 𝕀] and as γ/2 in front of D[σ⁻ ⊗ 𝕀]. The free fit's own
  jumps check it: weighed on these six operators O_k, Σ_j γ_j |Tr(O_k† L_j)|², they give 0.0710, 0.0842, 0.0544,
  0.0495, 0.0007 and 0.0053 against the printed 0.071, 0.091, 0.055, 0.048, 0.001 and 0.004, while read with
  one-qubit operators the restricted fit would put twice the printed rates on them, and read bare twice (σ±) and four
  times (σ_z).
- **Into the setting line, exactly.** Every Pauli coefficient of Eq. (33) is a multiple of 1/4000 rad/µs, and every
  rate of the restricted fit becomes an integer at the same scale, so at scale 4000 nothing is rounded. In the
  sextant's conventions (`Z` light at rate r is r·D[Z], `loss` is r·D[σ⁻], `gain` is r·D[σ⁺]; the rates are written
  loss/gain/Z for each site, the sites separated by a comma) it is the first line under "What the instruments say";
  the identity term is left out.
- **The free fit does not fit the grammar.** Read off the printed tokens, its L1 is close to σ_z ⊗ 𝕀/2 and its L4
  is close to −i(0.703 σ⁻ − 0.078 σ⁺) on qubit A, but L2 and L3 mix dephasing, emission and absorption on qubit B, and their blocks for qubit A at 0 and at
  1 differ by 1.5 % and 4.2 % in norm (up to 17 % in a single entry): jumps across both sites that are not Pauli
  strings.

## What the paper's Fig. 8 decides

The paper compares its two fits by δ(t) = ‖Φ(𝕃free, t) − Φ(𝕃restricted, t)‖◇, its Eq. (19), with Φ(𝕃, t) "the
Choi-matrix representation of e^{𝕃t}" (𝕃 the generator): the diamond-norm distance
between the channels e^(𝕃t) of the two fits, the quantity Fig. 8's caption and axis name. Its text adds
"For t≤80 μs, we find that δ(t)≤0.2", "δ(∞)=0.06", and (1−δ/2)/2 as the minimum error probability of telling the
two channels apart in one shot (read at the source). The figure's 161 markers are read off its own file in the
arXiv HTML version (v5), `Sfig_Diamond_v3.svg`, to about 10⁻⁶ in value
([the markers](../../simulations/results/measured_generator/samach_2021_fig8.json), with checksum and calibration).
[`measured_generator_samach_fig8.py`](../../simulations/measured_generator_samach_fig8.py) computes the diamond norm
itself, with no factor ½, of the difference between the two printed generators' channels by Watrous' semidefinite
program (cvxpy, Clarabel), after reproducing three closed forms with it. For the reading the figure
selects, taken with Eq. (12) by its Hermitian part, each of the 161 values is held between a lower bound from an explicit
input state and an upper bound from a feasible dual point, within 10⁻⁶; the other two readings of
the misprint, the comparison of readings and, below, the alternatives, the draws within ±0.0005 and an example within
their bounds use the solver's values.

- **One reading follows the figure, at half the norm.** A factor k is fitted to "figure = k × distance" at 41 of
  the markers (every fourth), for two distances and for the 24 combinations of four choices. Two of them are
  readings still open: the restricted fit's operators normalized as two-qubit operators, as one-qubit operators or
  not at all; the rates in 1/µs or 2π/µs. Two others are tested beside them: H in rad/µs or 2π times that,
  decided before by the paper's conversion; the exchange entry |01⟩⟨10| = 0.098i of Eq. (12) as printed or removed
  (Eq. (33) prints 0.007 + 0.003i there). Eq. (12) is taken by its Hermitian part. The distances are the diamond
  norm and the trace norm of the difference of the two Choi matrices over 4 (the Choi distance). One
  combination follows the figure's shape: the restricted fit normalized as two-qubit operators, the rates in 1/µs,
  H in rad/µs and the exchange entry as printed. Refitted at all 161 markers, it gives k = 0.506 with the diamond
  norm, an rms residual of 0.0017, and 0.0021 at k = ½ exactly; with the Choi distance it follows the shape at
  k = 0.647 (rms 0.0037), a factor that is neither ½ nor 1, and misses by 0.026 at ½. At the 41 markers every other
  combination misses by an rms of 0.027 or more at its own best k, with either distance, and no combination, the
  selected one included, comes closer than 0.0347 at k = 1, the full norm. Read with the printed numbers, the
  convention of Fig. 8 is half the diamond norm.
- **The alternatives computed that keep the full norm come no nearer than 0.0052.** With the exchange entry of Eq. (12)
  scaled by λ = 0.487 (fitted at the 41 markers), as if misprinted, the full norm follows the figure at an rms of
  0.0052 over the 161 markers, against 0.0021 for half the norm with the entry as printed. With the entry one-sided, as the authors' public two-qubit
  likelihood sets it (see Open), the generator −i(Hρ − ρH) no longer preserves Hermiticity; Watrous' general program,
  held to two closed forms for such maps, puts the full norm off the figure by an rms of 0.081 with the entry
  as the upper entry 0.098i or the lower −0.098i, both printed (X ↦ Φ(X†)† carries one into the other, at the
  same norm), and the restricted fit's 0.007 + 0.003i as printed or treated
  alike, and by 0.0059 and 0.0071 with the entry halved to its Hermitian part. Since a full norm also moves farther
  under rounding, the factor ½ rests on the exchange entry as printed.
- **The residual of 0.0021 is not read.** The paper prints three decimals almost everywhere (four tokens have two
  or four, drawn alike). Moving every printed
  number of both fits (H, Eq. (12) by its Hermitian part, the jumps and the rates) within ±0.0005 of itself, independently and uniformly, with H kept Hermitian and the jumps not renormalized,
  moves half the norm by an rms of 0.0011 at the 41 markers (the median of 160 draws); 8 of the 160 draws move it as
  far as the figure lies from it there, 0.00215, or farther. One choice of the two generators within those bounds,
  found by a least-squares search, kept as an example with
  [its numbers](../../simulations/results/measured_generator/samach_2021_fig8_witness_pair.json), meets the figure at
  half its norm with an rms of 0.0009 over all 161 markers.
- **The paper's values and its labels sort into the two conventions.** Eq. (19) writes the full norm, and the
  caption of Fig. 8 ("calculated as the diamond norm of the difference between the two superoperators, as in
  Eq. (19)") and the figure's axis label ("Diamond Norm") point to it; so do δ(∞) = 0.06 and the error probability.
  Read with the printed numbers, the plotted values and "δ(t)≤0.2" are half of it, to the paper's one decimal. In the selected reading the full norm reaches
  0.404 at 3.6 µs, its largest at the 161 marker times; half of it is 0.202, the figure's largest marker
  0.2015. At long times each channel prepares its own steady state and the
  full norm becomes the trace norm of their difference: 0.0594 in that reading (0.05469 to 0.07437 over the
  draws), half of it 0.030; the figure's last marker, 0.049 at 80 µs and still falling, already lies below 0.06.
- **What it decides, and what it still checks.** Read with the printed numbers, Fig. 8 decides three things: what it
  plots (half the diamond norm rather than the Choi distance), the restricted fit's normalization and the unit of the rates,
  and it is no check of these. It still checks two things it did not decide, each at the 41 markers, at its own
  best k. The unit of H, decided by the paper's conversion of 0.258 into 41.1 kHz: every combination with H
  as 2π times rad/µs misses by an rms of 0.027 or more. And the presence of the exchange entry of Eq. (12): every
  combination without it misses by an rms of 0.030 or more. Its size and the factor ½ go together (the alternatives
  above).

## What the instruments say

```
dotnet run --project compute/MirrorWorld -- sextant decide 2 IX:-22,IY:-40,IZ:-553,XI:-28,XX:32,XY:30,XZ:40,YI:6,YX:18,YY:-4,YZ:2,ZI:-2101,ZX:26,ZY:-40,ZZ:2617 110/2/71,96/8/91 loss+gain+Z
  ->  Obstructed: Tr(M^3) is not zero modulo 998244353
dotnet run --project compute/MirrorWorld -- sextant decide 2 IX:-22,IY:-40,IZ:-553,XI:-28,XX:32,XY:30,XZ:40,YI:6,YX:18,YY:-4,YZ:2,ZI:-2101,ZX:26,ZY:-40,ZZ:2617 220/4/142,192/16/182 loss+gain+Z
  ->  Obstructed: Tr(M^3) is not zero modulo 998244353
dotnet run --project compute/MirrorWorld -- sextant decide 2 IX:-22,IY:-40,IZ:-553,XI:-28,XX:32,XY:30,XZ:40,YI:6,YX:18,YY:-4,YZ:2,ZI:-2101,ZX:26,ZY:-40,ZZ:2617 220/4/284,192/16/364 loss+gain+Z
  ->  Obstructed: Tr(M^3) is not zero modulo 998244353
```

The restricted fit's two coupled qubits, as printed, do not pair: an exact no, reached by the odd centred trace. The
second route agrees: the real parts alone miss pairing (the table below). The second and third lines carry the other two
normalizations, one-qubit operators normalized (the first line
at twice the rates) and bare operators; both are obstructed too, and on
the second route their real parts miss pairing by 0.05408 and 0.05416 /µs, so the no does not rest on that
decision. Nor does it rest on the unit of the rates: with the rates scaled by a common s, the odd centred trace is
exactly 3s·Tr(L_H² D_c) + s³·Tr(D_c³), L_H the Hamiltonian part and D_c the dissipator shifted by its centre (the
terms in 1 and in s² are exactly zero), with both coefficients positive on all three lines (the coefficients of s and s³ are 0.992073 and 0.00017577 on the first, exact rationals), so it is
nonzero at every s > 0, 2π among them. The line at every value (the sextant's reading
of which inputs a yes survives) prints nothing, being printed only below a yes.

## The letters and the numerical-range bound

On the [letter cube](../../compute/MirrorWorld/instruments/LETTERCUBE.md) each qubit of the restricted fit carries all
three lights. Its loss and gain, Γ↓·D[σ⁻] + Γ↑·D[σ⁺], are light along X and along Y at a/4 each, a = Γ↓ + Γ↑, with
one arrow from I to Z of weight δ = Γ↓ − Γ↑, and its Z light at rate b charges X and Y. The letters stand at the
heights 0 (I), a/2 + 2b (X and Y) and a (Z), and no letter is charged by all three lights: each of X, Y and Z
anticommutes with two of them, I with none, as the closing lines of
[F5](../../docs/ANALYTICAL_FORMULAS.md#f5-depolarizing-error-tier-1-proven)'s row on Pauli channels say of the three
Pauli operators of a site. The steady state, at height 0, would need a partner at −c in a pairing, the full height
a + 2b on every qubit, and no letter has it: the highest, X and Y where the fit's T₂ ≤ T₁ (T₁ = 1/a and
1/T₂ = a/2 + 2b; T₁ = 35.7 and 38.5 µs), falls a/2 short of it.

The cube decides nothing about a spectrum by itself; the numerical-range bound does. For a Hermitian H, −i[H, ·] is
skew-adjoint, so every eigenvalue's real part is a mean of the dissipator's self-adjoint part over its mode (the
remark on generality in [the absorption theorem](../../docs/proofs/PROOF_ABSORPTION_THEOREM.md)), and no H brings a
mode below that part's lowest value. On X and Y that part is minus the height, −(a/2 + 2b); on I and Z the arrow turns it into the
values (−a ± √(a² + δ²))/2. The bound runs one way: it excludes a pairing wherever the summed margin
Σ_l min(a_l/2, (a_l + 4b_l − √(a_l² + δ_l²))/2) is positive, which each term is while b > (√(a² + δ²) − a)/4, and
says nothing otherwise; a term is a/2 = 1/(2T₁) while b ≥ √(a² + δ²)/4. The fit's Z light, 0.0178 and 0.0228 /µs,
clears both, the second at 0.0097 and 0.0085. So for every Hermitian H every eigenvalue's real part lies at least
Σ_l 1/(2T₁,l) = 0.02700 /µs above −c, in the reading Fig. 8 selects (0.054 or more in every reading it excludes):
the restricted fit's noise pairs for no Hamiltonian, and its real parts miss pairing by at least that. With H dropped
or only the diagonal of Eq. (33) kept they miss by exactly that, with the printed H by 0.02704, and over 3000 random
H, scaled from 10⁻³ to 10², the lowest real part never comes nearer to −c than that.

This is the bound of [F172's proof](../../docs/proofs/PROOF_QUDIT_CLOCK_MIRROR.md), §4 ("No palindrome, for any H"),
whose argument holds for any dissipator, as [the sodium nucleus's page](../nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md) says,
which reads it on a self-adjoint dissipator and holds it typed there (NumericalRangeBound in
compute/RCPsiSquared.Core); without the arrow it is F5's row, and the sextant's
"does not pair at any H" in its loss paragraph, which leaves the case with an arrow to the size of the rates: the case
this measured noise is. The free fit's dissipator, whose jumps are not letters, gives by the same bound, from the
lowest eigenvalue of its self-adjoint part, at least 0.01824 /µs for every Hermitian H; its printed H gives 0.02710.
The reading needs only that H be Hermitian, so the size of the exchange entry and the sign of the printed H do not
touch it.

## The second route

The generators built in floating point (`lindbladian_general`, H in rad/µs, rates in 1/µs, basis |AB⟩ with σ⁻ =
|0⟩⟨1|, the restricted fit normalized as two-qubit operators, Eq. (12) by its Hermitian part). The pairing distance of the real parts is the bottleneck distance between the real parts of the spectrum
and their reflection about the centre Tr L/16:

| | centre Tr L/16 | pairing distance, real parts | V |
|---|---|---|---|
| free fit | −0.06627 /µs | 0.02710 /µs | 0.07196 /µs |
| restricted fit | −0.06750 /µs | 0.02704 /µs | 0.06966 /µs |

- **V on the restricted fit is the readback the adapter warns of:** 0.06966 /µs, equal to the closed form
  2·√(Σ (Γ↓ − Γ↑)²) to all printed digits, Γ being the coefficient of D[σ±], half the printed rate.
- **On the restricted fit the pairing distance of the real parts is nearly a readback as well.** In both fits it equals its floor, the distance
  from the eigenvalue 0 to the reflection of the fastest real part about the centre (what
  [F5](../../docs/ANALYTICAL_FORMULAS.md#f5-depolarizing-error-tier-1-proven)'s row on Pauli channels calls the rate
  shortfall). For independent qubits at H = 0 the floor is the distance: on one qubit the four sorted gaps all
  equal its floor, and the floors, of one sign under loss, gain and Z light, add, so the product of the one-qubit
  matchings meets the floor from above. F5's bound, loss and gain read as X and Y light at a/4 each (their difference moves no eigenvalue, [F137](../../docs/ANALYTICAL_FORMULAS.md#f137)),
  makes it Σ_l min(a_l/2, 2b_l), with a_l = Γ↓_l + Γ↑_l = 1/T₁,l, b_l the Z-light rate and 1/T₂,l = a_l/2 + 2b_l. Where T₂ ≤ T₁ on every
  qubit this is Σ_l 1/(2T₁,l), the far edge's miss Σ_l κ_l/2 of
  [F173's paragraph on amplitude damping](../../docs/proofs/PROOF_SIGNED_MASK_BALANCE_BREAK_SIZE.md), and more dephasing does not
  move it. The restricted fit has T₂ ≤ T₁ on both qubits; its dissipators give 0.02700 /µs, with its
  Hamiltonian dropped or only the diagonal of Eq. (33) kept, and the off-diagonal part of Eq. (33) adds 0.00004.
  For every Hermitian H it is at least 0.02700, the fit's Z light exceeding √(a² + δ²)/4 (the section on the
  letters and the bound).
  V and this distance are norms of the same rates: twice the 2-norm of the net fluxes Γ↓ − Γ↑, half the 1-norm of
  the totals Γ↓ + Γ↑.
- **V on the free fit,** 0.07196 /µs, is the scalar's first reading of a free-form fit made by someone else. It is
  not read as a net flux: L2 and L3 mix σ_z with σ± on B, and such jumps can register in V beside the net flux
  (the adapter, section 6). The net-flux form 2·√(Σ_l n_l²) of the fluxes read straight off L(𝟙), n_l = Tr(Z_l L(𝟙/4)), is 0.06950 /µs on the
  free fit, 0.00247 /µs below its V. The residual whose norm is V is linear in the generator and splits with it:
  with L2 and L3 stripped to their σ± parts on B and their dependence on A dropped, it has norm 0.069657 /µs
  against that generator's net flux of 0.069495 /µs. The rest of the free fit carries a part of norm 0.0148 /µs,
  nearly all of it from the mixing inside L2 and L3 of their σ± parts with what was stripped (the stripped pieces
  as jumps of their own give 0.0012), and nearly orthogonal to the stripped generator's (cosine 0.05), it adds only
  0.0023 to V. On
  the restricted fit the two coincide at 0.06966 /µs. With no refit-noise null, the difference between the two fits
  is not read.
- **Relaxation and coherence, fit by fit.** The free fit's two slowest real rates are 0.02605 and 0.03165 /µs as
  printed, relaxation times of 38.4 µs and 31.6 µs; the exchange entry of Eq. (12), |01⟩⟨10| = 0.098i, moves both,
  the faster one most, and without it they are 0.02547 and 0.02757 /µs (39.3 µs and 36.3 µs). The restricted fit,
  in the reading Fig. 8 selects, relaxes in 35.65 µs (A) and 38.34 µs (B), the real modes carrying most of Z_A and
  of Z_B (35.71 and 38.46 µs in closed form, 1/(Γ↓ + Γ↑), without the Hamiltonian). Each qubit's coherence, with the
  other in |0⟩, decays in 19.41 µs (A) and 16.95 µs (B) on the restricted fit (20.20 and 17.09 µs in closed form without the
  Hamiltonian, 19.42 and 16.95 µs with the other qubit's gain added, which the ZZ splitting turns into dephasing) and
  in 19.36 µs and 17.82 µs on the free fit. Table 1 gives T₁ = 26 µs and 35 µs and Ramsey T₂ = 25 µs and 24 µs,
  "recording the decay time of the fit" to single-qubit subsets of the sequence with no pulses on the neighbour,
  without a decay shape or a window: another estimator on other data. Against those Ramsey times both generators
  lose coherence 29 to 42 % faster; for its single-qubit fit of qubit A the paper notes that it "slightly
  underestimates the decay time" of that Ramsey trace (Appendix D, read at the source). The readings Fig. 8 excludes
  lie further from Table 1 in T₂ and in B's T₁ (in closed form, one-qubit normalized: T₁ 17.9 and 19.2 µs, T₂ 10.1 and 8.5 µs;
  bare: T₂ 5.9 and 4.8 µs; rates in 2π/µs: T₁ 5.7 and 6.1 µs), while A's 26 µs lies between the selected 35.7 µs
  and the one-qubit reading's 17.9 µs.
- **The pairing distance of the complex spectrum is not a measurement here: it moves with the frame.** It is the
  bottleneck distance between the spectrum and its image under λ ↦ −λ − c. On the
  diagonal part of Eq. (33), where frames that differ by fields describe the same physics, it reads 0.081 /µs in the
  drive frame, 0.048 /µs in the resonant frame diag(0, 0, 0, ζ) and 0.027 /µs with ZZ alone, while the real parts'
  distance stays at 0.027 /µs in all three: a field on each qubit adds an imaginary constant for that qubit's
  coherence order and leaves the real parts, as a uniform field does in the lab-frame paragraph of [F137](../../docs/ANALYTICAL_FORMULAS.md#f137). On the full generators no field h_A·Z_A + h_B·Z_B commutes with L
  (relative to L the commutator is at least 0.054 on the free fit and 0.037 on the restricted for every such
  field with h_A² + h_B² = 1), so only the drive frame is read.

## Where they are silent

- **The free fit,** whose jumps on B depend on A's state as printed: the sextant's setting takes none of the off-diagonal
  entries of a Kossakowski matrix that join two sites (a Pauli-string jump is a diagonal entry and is taken); one
  kind, a covariance among the Z_l, is taken by MirrorWorld's Atmosphere (at one common site rate), the
  sharedfield witness and the framework. The floating-point route and V take the free fit whole.
- **Error bars:** no instrument takes one, and the paper prints none.
- **A refit-noise null** for V on the free fit is not built here. A parametric one needs the measurement design,
  which the paper and its public driver largely give (36 initial states and 9 measurement bases, 1000 shots per
  setting), and a working fit of the free model, where the public two-qubit driver and likelihood disagree on where
  H sits in the parameter vector; one from the data themselves needs the raw data, which the paper
  says "may be made available upon reasonable request of the corresponding authors and with the permission of the
  US Government sponsors" (read at the source).

## Open

- Boulant et al. at the source: the Hamiltonian, the Lindblad operators and rates, their units, frame and
  normalization, and the inversion-recovery T₁ and CPMG T₂.
- Appendix D's single-qubit jump operators for qubit A (Eqs. 35 and 36, at rates 0.029 and 0.037 "MHz", no
  Hamiltonian printed), fitted to the single-qubit sequence whose subsets give Table 1: the comparand that would
  separate the estimator from the data in the comparison with Table 1, not yet computed here.
- What the exchange entry of Eq. (12) represents: 0.098 rad/µs, about 16 kHz, static in the drive frame between
  two qubits idling 522 MHz apart and coupled at g/2π = 12 MHz (Table 1). Fig. 8 checks that the free fit the paper
  compares carries such an entry, whose size goes with the factor ½ (the section on Fig. 8). The paper says that its Lindblad-tomography code "can be found in the public GitHub
  repository" (github.com/jborregaard/Lindblad_tomography; read at the source). There the two-qubit likelihood function
  (likelihood_Lindblad1.m) carries that element on one side only: the entry H(3,2), counted from 1, is set to its
  own conjugate and so stays zero, where the two-qubit driver script (Lindbladian.m) sets it to the conjugate of
  H(2,3); read that way, the full norm misses the figure (the section on Fig. 8). Whether the printed fit came from
  such a model, the files cannot say: that driver writes H into one end of
  the vector of fit parameters and that likelihood reads it from the other (the single-qubit driver and likelihood
  agree on where H sits), and the two-qubit parameter file there was not written by the driver's save line. That likelihood also builds
  its generator for row stacking and applies it to MATLAB's column-major vector, so it evolves the transposed model,
  under which a fit would print the real part of every entry of H with its sign reversed; whether the printed ZZ
  shift's sign follows that convention or another, the files cannot say.
- Why, read with the printed numbers, the plotted values of Fig. 8 are half of what Eq. (19), its caption and its
  axis label point to. The paper's
  own distance between states, D(ρ, σ) = |ρ − σ|/2 (read at the source), carries a ½ (maximized over inputs with an ancilla, it gives
  exactly half the diamond norm); its public code holds no computation of δ, a
  diamond norm or Fig. 8, and none for the restricted fit.
- Whether a choice of the two generators within ±0.0005 of the printed numbers (Eq. (12) by its Hermitian part)
  meets Fig. 8 at half its norm to within the reading of its markers: the printed numbers leave an rms of 0.0021,
  the best choice found within those bounds 0.0009, with 122 of its 170 numbers within 10⁻⁶ of the bounds.
- Chen et al., arXiv:2111.04754, exceptional points of a transmon's Liouvillian: the only named source that may have
  measured a spectrum, and a measured spectrum is what could check a pairing verdict against the device itself.
- A parametric refit-noise null for V on the free fit (what it needs: "Where they are silent").
- The outbound arc's un-park conditions name a reason to contact a community, a clean review and verified
  citations. Whether the scalar can read a generator measured by someone else is not among them, and it is what this
  page tries.
