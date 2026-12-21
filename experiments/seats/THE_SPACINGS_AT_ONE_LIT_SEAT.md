# The Spacings at One Lit Seat: equal light, patterns of light, and light on one seat

**Date:** 2026-12-21 (the runs of 2026-12-20)
**Authors:** Thomas Wicht, Claude
**Status:** Exact: Lᵀ = L for the generators read here (derived below for every N; checked exactly at N = 3 in `ComplexSpacingRatioTests`); the kernel N + 1 under light with every rate positive (derived below); the kernels and blind counts the instruments certify. Agreement in double precision: the reduction of one lit seat to its Krylov chain, re-read on the spectra at two seats with no blind mode (cluster means to 2·10⁻¹³), and the anchors of the weight reassignment (couplings to 4.4·10⁻¹⁶). Read: every spacing statistic, at N = 8 to 10 and the couplings named; a spacing statistic neither proves nor excludes integrability.
**Scripts:** [`one_seat_spacings.py`](../../simulations/seats/one_seat_spacings.py) with [`one_seat_spacings_lib.py`](../../simulations/seats/one_seat_spacings_lib.py); the tables in [`simulations/results/one_seat_spacings/`](../../simulations/results/one_seat_spacings/README.md).

<!-- STAGE 0 SWEEP RECORD (2026-12-20/21)
- experiments/seats/THE_CENTRE_LINE_AT_ONE_SEAT.md: the reduction of one lit seat to 4^blind frequency-shifted copies of its Krylov chain, lit at its end; the two ladders at one seat; its record names Alba's open question and found no paper on the Liouvillian spectrum. Typed OneLitSeatKrylovChainClaim (inspect --root litseat). hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md: the one-seat map that page reads.
- docs/ANALYTICAL_FORMULAS.md: F157 (the blind seat; on the uniform open XY chain gcd(j+1, N+1) − 1), F142 (the two ladders), F151 (the bipartite gauge and its real form; the site reflection), F119 (ρ ↦ ρ†), F171 (the grey rooms, the single-height blocks under equal light). docs/proofs/PROOF_BLIND_SEAT_SPAN_AND_NODE_LEMMA.md, PROOF_FROZEN_BAND_SO4.md (the ladders at any rate profile), PROOF_ONE_DEPHASED_SEAT.md (F165).
- docs/GLOSSARY.md: "The blind seat (F157)"; "Free fermions (and where they stop)", the imaginary-U Hubbard reading of Medvedyeva, Essler and Prosen; "The coupling ratio q and Q".
- hypotheses/DIABOLIC_BY_INTEGRABILITY.md: where the Lindbladian of the XX chain under Z light is known to be integrable, no ZZ term, uniform hopping and uniform rates (the same sentence in OpenArcs zeros_connecting_structure). hypotheses/F1_DISSIPATION_GAP_PATTERN.md: the Bethe gap of the dephased XX ring.
- reflections/ON_THE_WILD_PATH_OF_A_CALM_THING.md: the dilute coherence block of IntegrabilityBreakingCsr that does not stir under twist and randomness.
- simulations/results/xy_spin4_spectrum/README.md: the solver and its routes; the single-height components as free fermions at any profile (its test); the N = 11 run on the reflected route.
- compute/RCPsiSquared.Core/Numerics/ComplexSpacingRatio.cs: the statistic and its references, the transposition-symmetric one added with this page (docs/CAUGHT_ERRORS.md, 2026-12-21).
- Diagnostics GaloisSpectralChaosWitness: the same model under equal light at Δ = 0, one coherence block, Poisson-like. IntegrabilityBreakingCsr, FillingThresholdCsr and experiments/spectral/FILLING_THRESHOLD_CHAOS.md: F89 coherence blocks against GinUE. experiments/spectral/RANDOM_MATRIX_THEORY.md: the Heisenberg chain's real gap ratios, the complex ratio in its Result 5.
- MirrorWorld (instruments.txt): theodolite with one seat lit at N = 5, 6, 8, 9, 10 and on three rate patterns at N = 6; endcount at N = 5 and 6; blind at N = 8, 9, 10. compute/MirrorWorld/instruments/THEODOLITE.md, "What it cannot do".
- OpenArcs: centre_line_at_one_seat, f89_galois_open_doors. docs/LITERATURE_REVIEW.md (Medvedyeva, Essler and Prosen).
- Searched without a hit: fw.Confirmations.
-->

## What this is about

Put a chain of qubits in light: the repository's word for dephasing along Z, under which every coherence between two configurations fades at a rate set by the sites where they disagree ([what the light does](../../docs/quantum/DEPHASING_TRANSLATED.md)). A **seat** is a site in light; the sites are counted from 0. The chain's state evolves under a generator, the Hamiltonian's turning plus the light's fading, and splits into modes that each change as e^(λt): λ is a point in the complex plane, its real part minus the mode's decay rate, its imaginary part its frequency.

How those points sit beside each other tells something about the chain. Where hidden conserved quantities sort the modes into many independent families, neighbouring points do not know of each other, and they look scattered at random, uncorrelated. Where the dynamics mixes everything with everything, the points push each other apart. The complex spacing ratio tells the two apart: for each point λ, the complex number z = (λ₁ − λ)/(λ₂ − λ), λ₁ its nearest and λ₂ its next-nearest neighbour, so that |z| is the ratio of the two distances and arg z the angle between the two directions. Uncorrelated points read ⟨|z|⟩ ≈ 0.66 and ⟨cos arg z⟩ ≈ 0, the chaotic class of these generators about 0.72 and −0.17 at these sizes, and points that crowd into clusters read ⟨cos⟩ above 0, the clustered side. Each reading below also carries its share s of the way from its own uncorrelated reference (s = 0) to its own chaotic one (s = 1), in ⟨cos⟩ unless named.

The XY chain under equal light is a solvable model: the dephased hopping chain is a Hubbard model with an imaginary interaction ([the glossary](../../docs/GLOSSARY.md), "Free fermions (and where they stop)"). Two questions were asked of it. Does the *pattern* of the light alone, every hop kept equal, make the chain mix? And [Alba](https://arxiv.org/abs/2309.12978) leaves open whether the chain with localized dephasing can be solved; read here as the light on one seat alone, is it still solvable?

What the readings say:

- **Equal light**, at Q = 2, reads s = −0.04 at N = 10 and s = −0.16 at N = 9, at or on the clustered side of the uncorrelated reference.
- **Each pattern read** at Q = 2 (a random profile of relative spread 0.29 at N = 10 and 0.30 at N = 9, a reflection-symmetric profile of the same spread, one site at twice the rate) reads s = 0.66 to 0.97 at N = 9 and 10: the end site at twice the rate 0.68 and 0.78, site 3 at twice the rate 0.91 and 0.92. On the middle site of N = 9 a change of 3 % is not seen; at 10 % the reading leaves equal light's interval.
- **Light on one seat alone**, at the seat's rate γ = 1 (Q = 1): seat 4 reads s = 0.83 at N = 10; the end seat reads s = 0.00 at N = 10 and s = −0.07 and −0.25 at N = 9 and 8. Whether the end seat is solvable stays undecided.
- **Symmetries.** Under light with every rate positive the strong symmetries are the N + 1 excitation-number projectors at every N (derived below). With one seat lit, the end count finds the same at the three seats of N = 6, and the theodolite reads the same site-local maps for the end seat as for the seats inside compared at N = 5, 6, 8, 9 and 10; the middle seats of N = 5 and 9 add the site reflection. Conserved quantities of the Bethe kind are outside what either counts.

## The setting and the reading

The chain is H = Σ_b (J_b/2)(X_b X_(b+1) + Y_b Y_(b+1)), so one excitation hops with amplitude J_b, under light at the rates γ_l: L(ρ) = −i[H, ρ] + Σ_l γ_l(Z_l ρ Z_l − ρ), with σ = Σ γ_l. The chain's hops are J = 1, except for the Krylov chains run in the section on one seat and the chains lit at their end in the section on them. γ names, per setting, the rate of equal light, the mean rate of a profile, the rate of the other sites where one site is at twice it, and the seat's rate where one seat alone is lit; Q = J/γ is the carrier clock's Q in [the glossary](../../docs/GLOSSARY.md) ("The coupling ratio q and Q"; the doubled book's q is Q/2). Equal light and the patterns are read at Q = 2 unless named; light on one seat and the chains lit at their end at the lit site's rate γ = 1 unless named.

The spectra are the C# solver's, `block-spectrum --refine spin4` ([`XyChainSpin4Spectrum`](../../compute/RCPsiSquared.Core/BlockSpectrum/XyChainSpin4Spectrum.cs), [its results page](../../simulations/results/xy_spin4_spectrum/README.md)): one spectrum per component (j_η, j_spin) of the two commuting ladders of [F142](../../docs/ANALYTICAL_FORMULAS.md), which survive any rate profile ([PROOF_FROZEN_BAND_SO4](../../docs/proofs/PROOF_FROZEN_BAND_SO4.md) Lemmas 2.1 to 2.3), and, where hops and rates read the same from both ends, one per half of the site reflection (on the solver's complex-half route only one half, the other being its conjugate). Each piece is read on a fundamental domain of its own symmetries: the upper half plane where its spectrum is closed under conjugation, one side of the centre line Re λ = −σ where the antilinear fold of [The Centre Line across the Light](../spectral/THE_CENTRE_LINE_ACROSS_THE_LIGHT.md) carries it onto itself, the whole plane where it has neither. The ratios z are pooled over pieces, never the eigenvalues. The intervals are 95 % over whole pieces drawn again; with nine pieces (N = 8, and N = 9 where the reflection is broken) they are rough.

This H is real and symmetric in the computational basis, and every term of the vectorized generator, −i(H⊗1 − 1⊗Hᵀ) and γ_l(Z_l⊗Z_l − 1), is its own transpose: the generator is complex symmetric, Lᵀ = L, and so is every piece cut out by a real orthogonal basis, which the solver's pieces are: the component bases are real and orthonormal, the reflection a signed permutation. The bulk of such a generator belongs to the transposition-symmetric class AI† (Hamazaki, Kawabata, Kura and Ueda 2020), not to Ginibre's. Each graded run has its own references, drawn per piece in Python and cut as the piece is ([`grades.txt`](../../simulations/results/one_seat_spacings/grades.txt)): uncorrelated points in a disk, a half or a quarter disk as the piece is cut, and for the chaotic side a complex symmetric Gaussian matrix A + Aᵀ (the ensemble of [`ComplexSpacingRatio.TransposeSymmetricReference`](../../compute/RCPsiSquared.Core/Numerics/ComplexSpacingRatio.cs)), or a real matrix S·N with N real symmetric and S a diagonal of signs where the piece's spectrum is closed under conjugation, of the piece's size, capped at 3 000 rows at N = 10. A share s carries the spread of its reference draws, larger the fewer points a run holds; small differences in s are not read. At N = 10 under the random profile the bulk reads 0.719/−0.167, against 0.723/−0.173 for this reference and 0.737/−0.225 for Ginibre's, both capped alike ([`references.txt`](../../simulations/results/one_seat_spacings/references.txt)).

The components with 2j_η + 2j_spin = N are free fermions at every rate profile (the single-height test of the solver) and are left out of every reading. The halves of the site reflection are read apart: the two halves of the reflection-symmetric profile at N = 10 read 0.717/−0.151 apart and 0.676/−0.073 joined.

## Equal light and patterns of light

The random profile is γ_l = γ(1 + 0.5u_l), u_l uniform in [−1, 1] from a fixed seed and centred; the reflection-symmetric profile has the same relative spread, 0.30 at N = 9 and 0.29 at N = 10 ([`construction.txt`](../../simulations/results/one_seat_spacings/construction.txt)). ⟨|z|⟩/⟨cos⟩ of the components that are not single-height, the 95 % interval of ⟨cos⟩, and s ([`patterns.txt`](../../simulations/results/one_seat_spacings/patterns.txt), [`grades.txt`](../../simulations/results/one_seat_spacings/grades.txt)):

| light | N = 9 | N = 10 |
|---|---|---|
| equal, Q = 2 (halves apart) | 0.661/+0.045 [+0.031, +0.066], s = −0.16 | 0.669/+0.023 [+0.011, +0.040], s = −0.04 |
| equal, Q = 1.5 (halves apart) | | 0.671/+0.026 [+0.016, +0.040], s = −0.08 |
| random profile, Q = 2 | 0.716/−0.157 [−0.174, −0.116], s = 0.89 | 0.719/−0.167 [−0.178, −0.149], s = 0.97 |
| random profile, Q = 1.5 | | 0.717/−0.150 [−0.158, −0.135], s = 0.91 |
| reflection-symmetric profile (halves apart) | 0.715/−0.102 [−0.116, −0.084], s = 0.66 | 0.717/−0.153 [−0.163, −0.136], s = 0.88 |
| the end site at twice the rate | 0.710/−0.116 [−0.126, −0.097], s = 0.68 | 0.714/−0.137 [−0.150, −0.114], s = 0.78 |
| site 3 at twice the rate | 0.717/−0.160 [−0.177, −0.127], s = 0.91 | 0.719/−0.165 [−0.174, −0.150], s = 0.92 |
| the middle site at twice the rate (halves apart) | 0.714/−0.122 [−0.140, −0.093], s = 0.80 | |

In ⟨|z|⟩ the patterns read s = 0.78 to 0.95.

**How small a change shows.** Only the middle site changed, at N = 9, the reflection kept and the halves read apart ([`middle_site_series.txt`](../../simulations/results/one_seat_spacings/middle_site_series.txt)): at 1.001, 1.003, 1.01, 1.03, 1.1, 1.3 and 2 times the rate it reads ⟨cos⟩ = +0.044, +0.045, +0.043, +0.038, +0.015, −0.037 and −0.122, against +0.045 [+0.031, +0.066] under equal light. At 1.1 the reading lies outside equal light's interval, its own interval [+0.001, +0.036] still overlapping it.

**Weak light.** At Q = 20 the pieces' clouds are about 340 and 230 times longer than wide, and equal light and the profile both read on the clustered side (0.592/+0.226 and 0.661/+0.127, N = 10). No reference in two dimensions fits such clouds; at weak light the reading is undecided.

## Light on one seat

With the light on one seat B alone, [The Centre Line at One Seat](THE_CENTRE_LINE_AT_ONE_SEAT.md) reduces the whole spectrum to the seat's Krylov chain: the one-body modes with a node at B never meet the light, and the spectrum is 4^blind copies, shifted only in frequency, of the spectrum of a shorter chain lit at its first site, with the Lanczos couplings of B. On the uniform chain blind(B) = gcd(B + 1, N + 1) − 1 ([F157](../../docs/ANALYTICAL_FORMULAS.md)). At N = 10, with 11 prime, no seat is blind and every seat's Krylov chain has ten sites; the end seat's is the chain itself, seat 4's has the couplings √2, 1, 1, 1, 1/√2, 1/√2, 1, 1, 1, the chain's two sides of the seat merged into one, the two 1/√2 where the shorter side ends ([`construction.txt`](../../simulations/results/one_seat_spacings/construction.txt)).

The reduction was re-read on the spectra at two seats with no blind mode: the seat run and its Krylov chain run, their eigenvalues joined component by component into clusters (single linkage at distance 10⁻³), give every cluster as many eigenvalues from one run as from the other, with the two runs' means within 1.8·10⁻¹³ at N = 8 (seat 3) and 1.3·10⁻¹³ at N = 9 (seat 2); another seat as control puts 12 277 and 31 725 clusters out of balance. Single eigenvalues matched one to one agree only to 1.0·10⁻⁴ at N = 8, where near-coalescing eigenvalues form clusters up to 16 strong ([`krylov_gate.txt`](../../simulations/results/one_seat_spacings/krylov_gate.txt)). The 4^blind copies are not re-read here.

At γ = 1 ([`one_seat.txt`](../../simulations/results/one_seat_spacings/one_seat.txt), [`grades.txt`](../../simulations/results/one_seat_spacings/grades.txt)):

| seat | N = 8 | N = 9 | N = 10 |
|---|---|---|---|
| the end | 0.677/+0.056 [+0.015, +0.077], s = −0.25 | 0.683/+0.029 [+0.006, +0.054], s = −0.07 | 0.682/+0.017 [+0.002, +0.031], s = 0.00 |
| inside (seat 3, 2, 4) | 0.705/−0.076 [−0.098, −0.036], s = 0.57 | 0.705/−0.060 [−0.099, +0.009], s = 0.38 | 0.716/−0.137 [−0.147, −0.118], s = 0.83 |

In ⟨|z|⟩ the end seat reads s = 0.19, 0.33 and 0.26. Seat 4 of N = 10 at γ = 0.7 reads 0.702/−0.068, s = 0.46; the end seat at N = 10 was read at γ = 1 only. At N = 8, over γ = 0.5, 1, 2, 4 and 8, seat 3 reads ⟨cos⟩ = +0.063, −0.076, +0.079, +0.133, +0.252 and the end seat +0.107, +0.056, +0.126, +0.241, +0.268: seat 3 reads on the chaotic side of the uncorrelated value at γ = 1 only, the end seat at none. The blind middle seat of N = 9 (four modes with a node there) reads 0.661/+0.051, and 2 818 of its eigenvalues on the domains read coincide with another to 10⁻⁹: the copies of its Krylov chain, which the components do not resolve, so this is a reading of the copies.

## Three tests on chains lit at their end, and two predictions that failed

For a seat with no blind mode the problem is a chain lit at its end, the same length for every seat; only the couplings differ, and they are fixed by the spectral measure of the lit site, the one-body energies ε_k and the weights w_k with which the modes meet the light. At N = 10 the end seat and every seat inside have the same energies and the same set of weights, since k ↦ (B + 1)k mod 11 permutes the modes; only which energy carries which weight differs. At the end the weight falls off toward the band edges, w = (2/11)(1 − ε²/4).

**The weights reassigned.** Keeping the energies and the set of weights, the weights were moved onto the energies in every pairwise way (in pairs ε, −ε, so the chain keeps no diagonal), and each chain rebuilt by inverse Lanczos; the identity gives the end seat, a seat's permutation that seat's Krylov chain (both to 4.4·10⁻¹⁶, [`construction.txt`](../../simulations/results/one_seat_spacings/construction.txt)). With ρ the rank correlation of |ε| and w (−1 at the end seat) and |ρ| how smooth the assignment is ([`weights.txt`](../../simulations/results/one_seat_spacings/weights.txt)):

| over the 24 chains | corr(ρ, ⟨cos⟩) | corr(ρ, ⟨\|z\|⟩) | corr(\|ρ\|, ⟨cos⟩) | corr(\|ρ\|, ⟨\|z\|⟩) |
|---|---:|---:|---:|---:|
| N = 9 | −0.81 | +0.67 | −0.03 | −0.15 |
| N = 8 | −0.28 | +0.44 | +0.52 | −0.44 |

For N = 10 three chains were read against predictions written down first: ρ = −0.9 near the end seat (0.680/+0.020, s = −0.05: as predicted); ρ = −0.5 between the end seat and the chaotic side (0.693/+0.002, s = 0.51 in ⟨|z|⟩ and 0.03 in ⟨cos⟩: apart from the end seat in ⟨|z|⟩, not in ⟨cos⟩, whose interval [−0.011, +0.023] holds the end seat's +0.017); ρ = +1 with ⟨cos⟩ ≤ −0.10 (0.711/−0.076, interval [−0.100, −0.033], s = 0.44: missed). The seats inside at N = 10 have ρ = +0.2 and +0.3, and seat 4 (ρ = +0.3) reads s = 0.83.

**One channel.** The middle seat of an odd chain meets the modes of one parity only, those of the other having a node there. On the 19-site chain it has nine blind modes, and its Krylov chain is ten sites long, with the couplings √2, 1, …, 1 and equal weights. The prediction written before the run, from the solvable continuum picture (one channel, a coupling that does not depend on the momentum), was the end seat's reading; it reads 0.711/−0.111, interval [−0.124, −0.091], s = 0.65.

**The first coupling.** That chain differs from the end seat's only in its first coupling, the one at the light. With the first coupling V and the rest 1, at N = 9 ([`end_lit_chains.txt`](../../simulations/results/one_seat_spacings/end_lit_chains.txt)):

| V | 0.6 | 0.8 | 0.9 | 0.95 | 1 | 1.05 | 1.1 | 1.2 | √2 | 1.6 |
|---|---|---|---|---|---|---|---|---|---|---|
| ⟨\|z\|⟩ | 0.611 | 0.666 | 0.659 | 0.672 | 0.683 | 0.684 | 0.683 | 0.683 | 0.707 | 0.712 |
| ⟨cos⟩ | +0.219 | +0.104 | +0.077 | +0.051 | +0.029 | +0.021 | +0.017 | +0.006 | −0.062 | −0.103 |

⟨cos⟩ falls with V over the whole range at N = 9, and at N = 8 except between 0.9 and 0.95 (+0.081, +0.083); the readings at V = 1 show no feature at this resolution. Six chains at N = 9 with every coupling changed at random, two each by up to 5, 10 and 20 % (first couplings 0.905 to 1.005), read 0.675 to 0.698 and −0.005 to +0.041. Two chains with couplings drawn from [0.5, 1.5] read 0.667/+0.100 and 0.623/+0.177, their first couplings 1.012 and 0.762; not explained here.

## What the instruments say

All from [`instruments.txt`](../../simulations/results/one_seat_spacings/instruments.txt).

**The kernel.** For these jumps the kernel of L, the near end that [the end count](../../compute/MirrorWorld/instruments/ENDCOUNT.md) reads, is the commutant of H and the jumps, the strong symmetries ([F158](../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md), Lemma 1). Where every rate is positive, a strong symmetry commutes with every Z_l and is diagonal; commuting with the hopping, which joins all configurations of one excitation number on a connected chain, it is constant on each excitation number: the kernel is spanned by the N + 1 projectors on the excitation numbers, at every N, under equal light and under every pattern. The end count reads it so at N = 6, under equal light and under the integer patterns 1, 2, 3, 3, 2, 1 and 2, 3, 1, 1, 2, 2 (7, exact). With one seat lit it reads, at N = 6, 7 as an upper bound at seats 0, 1 and 2, which the N + 1 projectors meet from below; at N = 5, exactly 6, 20 and 24 at seats 0, 1 and 2, the numbers of [The Seat That Cuts](THE_SEAT_THAT_CUTS.md) §5, seats 1 and 2 being blind. The blind seat's counts agree with gcd(B + 1, N + 1) − 1 at every seat of N = 8, 9 and 10.

**The site-local maps.** [The theodolite](../../compute/MirrorWorld/instruments/THEODOLITE.md) asks for maps that commute with L or carry it onto −L − c or −L† − c, as sandwiches with one-site factors, site-local, after a relabelling of the sites and in a turned frame (a fourth way, conditioned on sites without light where H uses one letter only, cannot read on this chain), and prints the first reading of each way. With one seat lit it prints the same readings, block for block, for seats 0 and 1 at N = 5, 0, 1 and 2 at N = 6, 0 and 3 at N = 8, 0 and 2 at N = 9, and 0 and 4 at N = 10; the middle seats of N = 5 and 9 add the relabelled readings, the site reflection, which the solver resolves into halves. Equal light and the integer reflection-symmetric pattern 1, 2, 3, 3, 2, 1 read alike at N = 6; the profile 2, 3, 1, 1, 2, 2 reads every block equal light reads except the three relabelled ones. What it does not read decides nothing: at N = 5 it reads seats 0 and 1 alike, while their kernels are 6 and 20.

Within these reaches, no strong symmetry beyond the excitation number and no site-local map sets equal light apart from the reflection-symmetric pattern, or the end seat apart from the seats inside compared that have no blind mode. Conserved quantities of the Bethe kind are not strong symmetries, and neither instrument counts them.

## Where it meets other work

[Alba](https://arxiv.org/abs/2309.12978) (SciPost Phys. Core 8, 011 (2025)) solves the hopping chain under dephasing on every site with boundary losses by Bethe ansatz in its two-point sector and leaves open whether the chain with localized dephasing can be solved. Medvedyeva, Essler and Prosen (Phys. Rev. Lett. 117, 137202 (2016)) map the dephased chain to a Hubbard model with imaginary interaction; on one site that is a single Hubbard site with an imaginary U in a free chain. Sá, Ribeiro and Prosen (Phys. Rev. X 10, 021019 (2020)) introduced the complex spacing ratio, with a boundary-driven XX chain under bulk dephasing among their uncorrelated benchmarks. Hamazaki, Kawabata, Kura and Ueda (Phys. Rev. Research 2, 023286 (2020)) separate the transposition-symmetric classes from Ginibre's, and Hamazaki, Nakagawa, Haga and Ueda ([arXiv:2206.02984](https://arxiv.org/abs/2206.02984)) read a dephasing chain with the class AI†.

A single interacting site in a free host is an Anderson impurity. In the continuum, with a linearized dispersion and a coupling that does not depend on the momentum, such models are solvable by Bethe ansatz, also with complex couplings: Nakagawa, Kawakami and Ueda ([arXiv:1806.04039](https://arxiv.org/abs/1806.04039), a Kondo model with two-body loss), Yamamoto, Nakagawa and Kawakami ([arXiv:2510.20186](https://arxiv.org/abs/2510.20186), an Anderson model with complex hybridization), Kulkarni ([arXiv:2604.21547](https://arxiv.org/abs/2604.21547), finite U, whose abstract names band curvature as outside the theorem). On a discrete chain, solvable impurities come with couplings tuned to the algebra, as in Song et al. ([arXiv:2509.07799](https://arxiv.org/abs/2509.07799), an impurity at the boundary of an interacting Hubbard chain). None of these names a free uniform chain with one plain U site as solvable, and none connects to Lindblad dephasing.

In the repository, [DIABOLIC_BY_INTEGRABILITY](../../hypotheses/DIABOLIC_BY_INTEGRABILITY.md) names uniform hopping and uniform rates as what the Bethe solution assumes; this page reads what unequal rates do to the spacings. The same model under equal light, in one coherence block, reads Poisson-like in `GaloisSpectralChaosWitness`. The statistic reads other models and cuts in [the filling crossover](../spectral/FILLING_THRESHOLD_CHAOS.md) (the coherence blocks of F89, against Ginibre as a comparison ensemble with the class left open) and in Result 5 of [Random Matrix Theory](../spectral/RANDOM_MATRIX_THEORY.md), whose main statistic is the real gap ratio of the Heisenberg chain's decay rates.

Neighbours not read: Turkeshi and Schiró ([arXiv:2106.13180](https://arxiv.org/abs/2106.13180), dephasing on part of the sites), Dolgirev, Marino, Sels and Demler (Phys. Rev. B 102, 100301(R) (2020), the chain with dephasing at one site as a dissipative impurity), [arXiv:2102.13452](https://arxiv.org/abs/2102.13452), [arXiv:2412.16041](https://arxiv.org/abs/2412.16041), [arXiv:2602.22878](https://arxiv.org/abs/2602.22878).

## Open

- The end seat at larger N. N + 1 = 12 makes several seats blind, the end never. The uniform chain at N = 11 took 80 minutes on the reflected route; with one seat lit there is no reflection to halve the components.
- What orders the chains lit at their end: at N = 9 the sign of ρ correlates with the reading; at N = 8 the smoothness |ρ| correlates more strongly in ⟨cos⟩ and as strongly in ⟨|z|⟩; the first coupling orders ⟨cos⟩ within its own family.
- Seat 4 of N = 10 across the rate, and the end seat at N = 10 beyond γ = 1.
- Weak light: a reading for clouds far longer than wide.
- Alba's own setting, with losses at the ends, lies outside this solver.
- The two chains with couplings drawn from [0.5, 1.5].
