# The measured generator: our instruments on a Lindblad tomography

<!-- STAGE 0 SWEEP RECORD (2026-12-03; three scouts and two readers, the pointers read at the source marked "read")

docs/ANALYTICAL_FORMULAS.md: "tomograph" appears for state tomography in our hardware rows and, in F167's open
list, for one published NMR tomographic data set, in which F167's rate identity holds within the printed errors
(ONE_NUCLEUS_TWO_BASES.md, read); nothing on Lindblad or process tomography of a generator, Pauli transfer
matrices, gate-set tomography or Pauli fidelities (grep). The entries that bear on a measured generator: F1's
Breaks-for list (depolarizing and correlated Kossakowski noise), F82, F84, F137 (the centre is an identity: one
candidate centre, the trace over the dimension, so a distance there is a measurement; the lab frame can keep the
rates paired and lose the single centre of the complex spectrum, read), F158, F166 (correlated Z dephasing: the
price becomes an anticommutator and the single centre fails; a Kossakowski matrix that is not real breaks it).

docs/proofs/: PROOF_F82_T1_DISSIPATOR_CORRECTION.md, open generalization 2, and PROOF_F84_AMPLITUDE_DAMPING.md,
its open list, both name an L extracted by process tomography as not yet done: f81_violation evaluated on it
would be a T₁ readout blind to every Pauli channel, and with F84 a temperature independent vacuum rate (read).
INCOMPLETENESS_PROOF.md: no N-qubit bath built and tomographed (a reader).

docs/outbound/NOISE_ASYMMETRY_SYMMETRY_SCALAR.md, section 2: the object handed outward is exactly this case, "any
N-qubit Lindbladian L (a fitted one, from process tomography or Lindblad estimation)", with the scalar
V(L) = 2^(N−1)·√(Σ_l (Γ↓_l − Γ↑_l)²) for independent per-qubit emission and absorption, the net one-way flux and
not 1/T₁, zero for every Pauli channel, computed on a raw fitted generator as the fit residual of
recover_H_odd_from_M_anti in simulations/framework/diagnostics/f81_pi_decomposition.py; its section 5: on a fit
whose channels are exactly dephasing and σ⁻ it equals the fitted rate by construction, and as a norm it is biased
upward by fit noise, to be read against a refit-noise null (read). The outbound arc is parked
(docs/outbound/README.md, read); its un-park conditions name a reason to contact a community, a clean review and
verified citations.

experiments/: no generator measured by someone else. IBM_HARDWARE_SYNTHESIS.md, "What would measure palindromic
pairing": direct measurement on qubit hardware not performed, it would need process tomography or Hamiltonian
learning (read). F81_VIOLATION_HARDWARE_BRIDGE.md: the number is the net flux γ↓ − γ↑ = z∞/T₁, not 1/T₁; the
identity-velocity identification is exact for the local σ± and Pauli-channel family only, and tilted-axis
dephasing registers; correlated non-unital channels write into the same odd cells with either sign; its recipe needs a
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
our own flights; none comes from an outside dataset. The entries that bear on noise models: price_pair (not an
exact F1 centre measurement), f84_heating_leg, f120 (T₁ telegraphs on minute scales), gamma_0, f83, chiral_mirror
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

Outside literature (a scout, arXiv pages): no downloadable continuous-time Lindbladian of one to three qubits with
error bars was found. Printed as numbers without error bars: Samach et al. (two transmons), Boulant et al. (two
protons in liquid NMR); Howard et al. (one NV centre) prints its jump operators in the text and only plots its
dissipation matrix. With error bars and data, but per
gate rather than idle: gate-set tomography error generators (Mądzik et al., arXiv:2106.03082; Blume-Kohout et al.,
arXiv:1605.07674). Sparse Pauli-Lindblad models (van den Berg et al., arXiv:2201.09866) only in figures. Not opened:
Chen et al., arXiv:2111.04754, exceptional points of a transmon's Liouvillian.

Adjacency: the instrument pages cite the fitted-generator line (SEXTANT.md cites F81_VIOLATION_HARDWARE_BRIDGE.md
for the temperature split and F113_T1_EXTRACTION_KINGSTON.md), but none of that line (the bridge, the adapter,
F112, F113) cites an instrument page, so the link runs one way (read, grep in both directions).
IBM_QUANTUM_TOMOGRAPHY.md bears on any comparison with a published T₂ (free induction against echo).
-->

## What this is about

Everything our instruments know, they learned from generators we wrote down ourselves. This page takes one we did
not write: a Lindblad generator measured on a real device by Lindblad tomography, a Hamiltonian, jump operators and
rates, published by the group that measured it. We ask the instruments what they can take of it, what they say
about it, and where they fall silent. The page is a notebook: it grows as the trial goes on, and its last section
holds what is open.

Two words carry the page. A spectrum **pairs** when it is carried onto itself by λ ↦ −λ − c with
c = −2·Tr L/4^N, so that it is symmetric about its centre Tr L/4^N: the palindrome of
[F1](../docs/proofs/MIRROR_SYMMETRY_PROOF.md), which the [sextant](../compute/MirrorWorld/instruments/SEXTANT.md)
answers from a one-line input, its setting line, exactly where it returns a yes or a no. **V** is the noise asymmetry scalar of the
[adapter](../docs/outbound/NOISE_ASYMMETRY_SYMMETRY_SCALAR.md): the norm of the part of a generator that the
mirror's square turns odd, left after the Hamiltonian commutators are projected out.

The repository has asked for this before, in three places: two proofs name a generator extracted by process
tomography as their open hardware step ([F82](../docs/proofs/PROOF_F82_T1_DISSIPATOR_CORRECTION.md),
[F84](../docs/proofs/PROOF_F84_AMPLITUDE_DAMPING.md)), and the [IBM synthesis](IBM_HARDWARE_SYNTHESIS.md) records
the direct measurement of the pairing as not performed. The
[noise asymmetry adapter](../docs/outbound/NOISE_ASYMMETRY_SYMMETRY_SCALAR.md) was written for exactly this object;
it had read our own parameterized fits, never a free-form fit or one made by someone else.

## How the trial is run

1. **A verdict is the instruments' when it comes out of a run,** with the command and its output on this page.
   What a paper says is marked as read at the source; what someone else computed is used only after it has been
   recomputed here. Every number below that comes from a published generator is printed by
   [`measured_generator_samach.py`](../simulations/measured_generator_samach.py), which reads the matrices the paper
   prints from [a data file](../simulations/results/measured_generator/samach_2021_printed.json) holding the printed
   tokens unchanged; the verdicts come from the sextant runs shown.
2. **The translation is part of the trial.** Every step from a paper's numbers to an instrument's input is written
   down: units and frame, scale and rounding, the conventions mapped term by term (the rate in front of the
   dissipator, the normalization of the jumps, σ⁻ = |0⟩⟨1|, the order of the qubits), and what is left out. Where a
   paper can be read more than one way, every reading is carried until one of the paper's own numbers decides
   between them, and a number that decided a reading is not then counted as a check.
3. **Every reading gets a second route that shares none of the instruments' code:** the generator built in
   floating point from the paper's numbers ([`lindbladian_general`](../simulations/framework/lindblad.py)) and its
   spectrum computed by an eigensolver.
4. **What a frame, a normalization or a convention can move is reported with what moves it.**

## The data

- **Two transmons, idle** (read at the source): Samach et al., *Lindblad tomography of a superconducting quantum
  processor*, Phys. Rev. Applied **18**, 064056 (read in arXiv:2105.02338v5). Both of its two-qubit generators are
  maximum-likelihood fits, the state-preparation and measurement errors extracted first from the data at zero
  duration. A free fit, Eq. (12)
  for H and Eqs. (29) to (32) for four jump operators normalized to Tr(L L†) = 1 at rates 0.071, 0.097, 0.042 and
  0.055 "MHz"; a restricted fit, Eq. (33) for H, with jumps "∝" σ_z ⊗ 𝕀, 𝕀 ⊗ σ_z, σ⁻ ⊗ 𝕀, 𝕀 ⊗ σ⁻, σ⁺ ⊗ 𝕀, 𝕀 ⊗ σ⁺ at
  0.071, 0.091, 0.055, 0.048, 0.001 and 0.004 "MHz". Table 1 gives T₁ = 26 µs and 35 µs and Ramsey T₂ = 25 µs and
  24 µs, from fits of the raw data of subsets of the single-qubit tomography sequence with no pulses on the
  neighbouring qubit: another estimator on other data. Appendix D gives single-qubit jump operators and rates for
  qubit A, Eqs. (35) and (36), with no Hamiltonian. The ZZ shift from the fit, 416 kHz, against 425 kHz from the device parameters.
- **Two protons in liquid NMR** (not yet read at the source): Boulant, Havel, Pravia and Cory, quant-ph/0211046.

## What the repository says before the numbers go in

Samach et al. measured nothing about pairing (Boulant et al. is not yet read), and what the repository can say in
advance follows from the model class rather than from the data:

- **A lone qubit under loss and Z light (Z dephasing) does not pair:** at a loss rate a > 0 and a Z-light rate b it
  pairs only at b = 0, the third trace of M, the generator shifted by its centre, being (3/2)·a²·b
  ([the sextant's page](../compute/MirrorWorld/instruments/SEXTANT.md), the loss paragraph, with no Hamiltonian);
  [F137](../docs/ANALYTICAL_FORMULAS.md#f137)'s co-axial row reads the same break on the Heisenberg chain of three
  sites, at one point of its rates. For two coupled qubits with fields the repository has no exact statement; the
  sextant answers where it can take the setting.
- **The asymmetry scalar is a readback on a restricted fit.** On a generator whose channels are exactly dephasing,
  emission and absorption on each qubit, V equals the closed form of the fitted rates by construction
  ([the adapter](../docs/outbound/NOISE_ASYMMETRY_SYMMETRY_SCALAR.md), sections 5 and 6). Within the local σ± and
  Pauli-channel family it reads the net flux Γ↓ − Γ↑, not 1/T₁ ([the hardware bridge](F81_VIOLATION_HARDWARE_BRIDGE.md));
  outside it, a jump that mixes axes can register too (the adapter, section 6; the bridge's class scope, which
  exempts axes in the Y–Z plane). It can say
  more than the fitted rates only on a free fit, and only against a refit-noise null.
- **Pauli channels give V = 0 by construction,** every mixture of them included; a unital channel that is not a
  Pauli channel need not (the adapter, section 6).

So the trial is about reach: what of a measured generator the instruments can take, what they say, and where the
translation or the grammar ends.

## The translation

Samach et al., free and restricted fit:

- **Units.** The paper labels H "in units of 2π×MHz", but converts its own 0.258 into 41.1 kHz, so the entries are
  angular frequencies in rad/µs; the ZZ shift of 416 kHz read this way meets the 425 kHz from the device parameters.
  The rates, labelled "MHz", are read as 1/µs. Read as 2π×1/µs instead, they grow by 2π against H: V grows by
  exactly 2π and the pairing distances change. The verdict does not: the odd centred trace is a polynomial in a
  common scale s of the rates with rational coefficients, nonzero at s = 1 (the runs below), so it vanishes at no
  transcendental s such as 2π or 1/(2π); in floating point it is s·(a·s² + b) with a, b > 0 on both lines, zero
  at no s > 0.
- **A misprint.** Eq. (12) prints the entries (2,4) and (4,2) both as −0.019 + 0.004i, so it is not Hermitian.
  Three readings are carried: its Hermitian part, which sets both to −0.019, and the two that keep one printed
  entry and conjugate the other. They move the free fit's numbers below in the fifth decimal at most, and V not at
  all; the table shows the Hermitian part.
- **Frame.** H is written relative to the frame of the driving pulses (the paper, at Eq. (12)), the frame the fits
  were made in; everything below is read in it.
- **The restricted fit's normalization is not printed** ("∝"). Both readings are carried: the operators normalized
  to Tr(L L†) = 1 (σ_z ⊗ 𝕀/2, σ⁻ ⊗ 𝕀/√2), and the bare operators, a factor 4 on the dephasing and 2 on emission and
  absorption between them.
- **Into the setting line, exactly.** Every Pauli coefficient of Eq. (33) is a multiple of 1/4000 rad/µs, and every
  rate of the restricted fit becomes an integer at the same scale, so at scale 4000 nothing is rounded. In the
  sextant's conventions (`Z` light at rate r is r·D[Z], `loss` is r·D[σ⁻]) the two readings are the lines below; the
  identity term is left out.
- **The free fit does not fit the grammar.** Its L1 is close to σ_z ⊗ 𝕀/2 and its L4 is close to −i(0.703 σ⁻ − 0.078 σ⁺) on
  qubit A, but L2 and L3 mix dephasing, emission and absorption on qubit B, and their blocks for qubit A at 0 and at
  1 differ by 1.5 % and 4.2 % in norm (up to 17 % in a single entry): jumps across both sites that are not Pauli
  strings.

## What the instruments say

```
dotnet run --project compute/MirrorWorld -- sextant decide 2 IX:-22,IY:-40,IZ:-553,XI:-28,XX:32,XY:30,XZ:40,YI:6,YX:18,YY:-4,YZ:2,ZI:-2101,ZX:26,ZY:-40,ZZ:2617 110/2/71,96/8/91 loss+gain+Z
  ->  Obstructed: Tr(M^3) is not zero modulo 998244353
dotnet run --project compute/MirrorWorld -- sextant decide 2 IX:-22,IY:-40,IZ:-553,XI:-28,XX:32,XY:30,XZ:40,YI:6,YX:18,YY:-4,YZ:2,ZI:-2101,ZX:26,ZY:-40,ZZ:2617 220/4/284,192/16/364 loss+gain+Z
  ->  Obstructed: Tr(M^3) is not zero modulo 998244353
```

The first line is the normalized reading, the second the bare one. Both are obstructed: the restricted fit's two
coupled qubits, as printed, do not pair, an exact no reached by the odd centred trace. The second route agrees:
the real parts alone miss pairing (the table below). The line at every value (the
sextant's reading of which inputs a yes survives) prints nothing, being printed only below a yes.

## The second route

The generators built in floating point (`lindbladian_general`, H in rad/µs, rates in 1/µs, basis |AB⟩ with σ⁻ =
|0⟩⟨1|). The pairing distance of the real parts is the bottleneck distance between the real parts of the spectrum
and their reflection about the centre Tr L/16:

| | centre Tr L/16 | pairing distance, real parts | V |
|---|---|---|---|
| free fit | −0.06627 /µs | 0.02710 /µs | 0.07196 /µs |
| restricted, normalized | −0.06750 /µs | 0.02704 /µs | 0.06966 /µs |
| restricted, bare | −0.21600 /µs | 0.05416 /µs | 0.13931 /µs |

- **V on the restricted fit is the readback the adapter warns of:** 0.06966 /µs in the normalized reading and
  0.13931 /µs in the bare one, each equal to the closed form 2·√(Σ (Γ↓ − Γ↑)²) to all printed digits, Γ being the
  coefficient of D[σ±] in each reading (half the printed rate in the normalized one).
- **V on the free fit,** 0.07196 /µs, is the scalar's first reading of a free-form fit made by someone else. It is
  not read as a net flux: L2 and L3 mix σ_z with σ± on B, and such jumps can register in V beside the net flux
  (the adapter, section 6). The net-flux form 2·√(Σ_l n_l²) of the fluxes read straight off L(𝟙), n_l = Tr(Z_l L(𝟙/4)), is 0.06950 /µs on the
  free fit, 0.00247 /µs below its V; with L2 and L3 stripped to their σ± parts on B and their
  dependence on A dropped, V and the net flux come to 0.069657 and 0.069495 /µs, so most of the excess sits in
  those two features of L2 and L3 together. On
  the restricted fit the two coincide at 0.06966 /µs. With no refit-noise null, the difference between the two fits
  is not read.
- **Relaxation, fit by fit.** The free fit's two slowest real rates are 0.02605 and 0.03165 /µs as printed,
  relaxation times of 38.4 µs and 31.6 µs; the exchange entry of Eq. (12), |01⟩⟨10| = 0.098i, moves both, the
  faster one most, and without it they are 0.02547 and 0.02757 /µs (39.3 µs and 36.3 µs). The normalized restricted fit implies 35.7 µs (A) and 38.5 µs (B), the bare one 17.9 µs and
  19.2 µs. Table 1, from its other estimator on other data, says 26 µs and 35 µs.
- **The pairing distance of the complex spectrum is not a measurement here: it moves with the frame.** On the
  diagonal part of Eq. (33), where frames that differ by fields describe the same physics, it reads 0.081 /µs in the
  drive frame, 0.048 /µs in the resonant frame diag(0, 0, 0, ζ) and 0.027 /µs with ZZ alone, while the real parts'
  distance stays at 0.027 /µs in all three ([F137](../docs/ANALYTICAL_FORMULAS.md#f137): the lab frame can keep the
  rates paired and lose the single centre). On the full generators no field Z_A, Z_B or Z_A + Z_B commutes with L
  (the script prints the commutators), so only the drive frame is read.

## Where they are silent

- **The free fit,** whose jumps on B depend on A's state as printed: the sextant's setting takes none of the off-diagonal
  entries of a Kossakowski matrix that join two sites (a Pauli-string jump is a diagonal entry and is taken); one
  kind, a covariance among the Z_l, is taken by MirrorWorld's Atmosphere, the sharedfield witness and the
  framework. The floating-point route and V take the free fit whole.
- **Error bars:** no instrument takes one, and the paper prints none.
- **A refit-noise null** for V on the free fit is not built here. A parametric one needs the authors' fitting code,
  which is public, and their measurement design; one from the data themselves needs the raw data, which the paper
  says "may be made available upon reasonable request of the corresponding authors and with the permission of the
  US Government sponsors".

## Open

- Boulant et al. at the source: the Hamiltonian, the Lindblad operators and rates, their units, frame and
  normalization (a factor 2 between the printed relaxation matrix and the stated T₁ and T₂ was reported by two of
  our reviewers from the same printed matrix, so it is one route, not two), and the inversion-recovery T₁ and CPMG T₂.
  Two of our reviewers report its largest operator to be a correlated dephasing across both spins.
- Appendix D's single-qubit jump operators for qubit A (Eqs. 35 and 36, at rates 0.029 and 0.037 "MHz", no
  Hamiltonian printed): the like-for-like comparand for qubit A, not yet computed here.
- The paper's δ(t), the diamond-norm distance between the channels of its two fits (its Fig. 8, and "For
  t≤80 μs, we find that δ(t)≤0.2"), against the printed generators. A reviewer reports that half the diamond norm of the printed
  generators, the restricted fit normalized and the exchange entry |01⟩⟨10| = 0.098i of Eq. (12) as printed,
  reproduces Fig. 8, its oscillation of about 7.8 µs being that entry's signature, while the paper's error
  probability (1 − δ/2)/2 and its δ(∞) = 0.06 take the full norm; not yet verified here. If it holds, Fig. 8
  decides the normalization, and the question becomes what a static exchange of that size in the drive frame
  represents between qubits 522 MHz apart.
- Chen et al., arXiv:2111.04754, exceptional points of a transmon's Liouvillian: the only named source that may have
  measured a spectrum, and a measured spectrum is what could check a pairing verdict against the device itself.
- A parametric refit-noise null for V on the free fit, with the authors' public fitting code
  (github.com/jborregaard/Lindblad_tomography).
- The outbound arc's un-park conditions name a reason to contact a community, a clean review and verified
  citations. Whether the scalar can read a generator measured by someone else is not among them, and it is what this
  page tries.
