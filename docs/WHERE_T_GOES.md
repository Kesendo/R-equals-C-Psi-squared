# Where t Goes

**Status:** Synthesis. What becomes of the time parameter t in the repository's results, sorted from the one place it enters. The sorting and the short steps that join the cited results are this page's own; each example rests on the result it cites; the section on MirrorWorld records an open question and settles nothing.
**Date:** 2026-12-05
**Authors:** Thomas Wicht, Claude (Opus 5.5)

<!-- STAGE 0 SWEEP RECORD
Swept 2026-12-05 by three readers, one per part of the repository, each told to search by the primitive (the exponential e^(λt), the spectrum and its pairing, the dose K = γt, ratios, angles, steady states, crossings, timing laws free of γ or J, the price e^(−2σt)) and not by words.
docs/ANALYTICAL_FORMULAS.md: read through in three ranges; the results below and the places where t stays; Niven's comb is static and carries no t.
docs/proofs/ and docs/proofs/derivations/: searched by formula shape (e^(tL), γt, dose, 2σt, t → ∞, arctan, t*, "for all t"), about twenty files read in their matching sections and six whole; Lemma 2b of PROOF_GREY_GLASS_LADDER_IMAGES, the Jordan prefactor of PROOF_ABSORPTION_THEOREM, the Master Lemma of PROOF_SVD_CLUSTER_STRUCTURE, the scope of PROOF_ASYMPTOTIC_SECTOR_PROJECTION, TIME_IRREVERSIBILITY_EXCLUSION and the F86 proofs among them.
docs/GLOSSARY.md: read whole; the homogeneity sentence, time rates per perspective, three K for one state and channel.
experiments/: Q_SCALE_THREE_BANDS (the home of the scaling identity), PI_AS_TIME_REVERSAL, THE_PAIRING_CONDITION, GAMMA_FOLD_PAIR_OF_MIRRORS, THE_CRACKED_BELL, COUPLING_DEFECT_WALK_TIME_STEP, LATTICE_OPENING_LAW, K_DOSIMETRY, and the hardware pages of the time-free predictions that were flown.
hypotheses/: PERSPECTIVAL_TIME_FIELD, Q_AS_THE_EXCHANGE_RATE. reflections/: ON_WHOSE_TIME_THE_CLOCK_KEEPS, ON_HOW_GAMMA_BECAME_THE_TICK, ON_HOW_THE_CARRIER_SHOWS_ITSELF, ON_LEAVING_THE_CIRCLE.
docs/ (the rest): GAMMA_TIME_DISTINCTION, THE_ATMOSPHERE_AND_THE_CANCELLED_FORMULAS, THE_GREY_GLASS, THE_GENESIS_OF_AN_OSCILLATION, THE_BRIDGE_WAS_ALWAYS_OPEN.
docs/CAUGHT_ERRORS.md: entries where t was dropped wrongly (three named under "Where t stays"), entries beside them where H or γ was dropped, and the entry of 2026-11-21 that keeps the dial of one mode in its own rates apart from the chain's geared angle.
The typed layer: in Core F1PalindromeIdentity, UniversalCarrierClaim, ClockHandLadderClaim, ShiftedGeneratorSectorwisePClaim, TPeakLaw and the F25, F55 and F57 inheritance claims; in Diagnostics PinnedBlockFloorClaim, the Symphony witness (its scaling check on lens curves at matched K), MirrorSystem and DephasingFrontRenewalWitness; in MirrorWorld Crack, Clock, Pair, Survivor, WalkTime, Warble, GammaFold, Lattice, Mirror and Formulas.D6_MixingTime, with no Own list holding a duration.
The OpenArcs registry: mirrorworld_owns_no_time (open), felt_time_dimensions (retired), gamma_is_the_sender_not_the_watching (t = K/γ₀, only Q and K readable from inside), and noise_origin_after_candidate_two, which records the step "all observables depend on tau = gamma*t" as false, the scaling symmetry being joint (cited on the page).
simulations/framework/confirmations.py: the 24 entries listed; several flown predictions are time-free (a dose, a ratio, a pair sum, a fringe that does not beat).
Adjacency: the scalar light of the section on γ is gathered by PROOF_DEPHASING_FRONT_RENEWAL (which cites THE_CRACKED_BELL, Warble, F73, F89's AT-lock and F89e's rate, and PinnedBlockFloorClaim), THE_CRACKED_BELL cites Warble and that proof, and THE_GREY_GLASS cites THE_CRACKED_BELL; THE_ATMOSPHERE_AND_THE_CANCELLED_FORMULAS asks the matching question for γ₀; it and GAMMA_TIME_DISTINCTION do not cite each other, and this page cites both.
-->

## What this is about

For a generator L that does not itself change in time, t enters the solution of the master equation only through the exponential e^{tL}. Many results in the repository carry no t. This page sorts what became of it: it never entered the result, an event fixed it, a limit removed it, or a read kept it, in the simplest case as a single exponential. In the words of one of the page's authors, Tom: time is what remains everywhere, and "time" is a label.

The symbols: γ is the rate of the Z dephasing on a site, which the repository calls its light (γ₀ when every site has the same rate, σ = Σγ the sum over the sites); J is a coupling of the Hamiltonian H, and Q = J/γ; N is the number of sites; L_H and D are the Hamiltonian and the dissipative parts of L. Π is the conjugation of F1, which, where F1 holds, pairs every eigenvalue λ with −λ − 2σ; the shift 2σ is what the repository calls the price. A read is a number taken linearly from the state, such as Tr(O·ρ(t)). The dose K = γt counts time in ticks of the light. MirrorWorld is the repository's sober base world (`compute/MirrorWorld`), in which every output of an object is either its own or inherited from its parent.

## The one place t enters

For a diagonalizable L with eigenvalues λ_k, right eigenvectors R_k and left eigenvectors W_k chosen as the dual basis, Tr(W_j† R_k) = δ_jk,

    ρ(t) = e^{tL}ρ₀ = Σ_k e^{λ_k t} · R_k · Tr(W_k† ρ₀).

t stands only beside λ, and a statement about the λ alone is a statement without t. A Jordan block adds powers of t, and a generator that changes in time adds more.

The generator is homogeneous: "L(J, γ)·t = τ·L(J/γ, 1) with τ = γt, so every trajectory is a function of τ **and** of Q = J/γ" ([GAMMA_TIME_DISTINCTION](GAMMA_TIME_DISTINCTION.md); its home is the algebraic reason of [Q_SCALE_THREE_BANDS](../experiments/Q_SCALE_THREE_BANDS.md), L(λ·J, λ·γ₀) = λ·L(J, γ₀), and the factorization L(J, γ₀) = γ₀·L₁(Q) is in [THE_GENESIS_OF_AN_OSCILLATION](THE_GENESIS_OF_AN_OSCILLATION.md)). The glossary puts it as "only Q carries physics and the absolute rate cancels". So, for one coupling and one rate γ ≠ 0, t never stands alone: it is counted in ticks of the light, K = γt, or equally, where J ≠ 0, in radians of the hop, Jt = Q·K; with more couplings or rates, their ratios join Q. The arc `noise_origin_after_candidate_two` in the OpenArcs registry records the step this rules out, "all observables depend on tau = gamma*t", as false, the scaling symmetry being joint. Diagnostics' `MirrorSystem` says it from inside: "the carrier γ₀ that sets the tick cancels out of the view".

## What becomes of t

**It never enters the result.** The result is a statement about L and its eigenvalues. F1, Π·L·Π⁻¹ = −L − 2Σγ·I for the Hamiltonians it covers ([MIRROR_SYMMETRY_PROOF](proofs/MIRROR_SYMMETRY_PROOF.md)), pairs the exponents for the whole flow at once; in its centred form, with L_c = L + σ·I, it reads Π·L_c·Π⁻¹ = −L_c, and so "Pi exp(L_c t) Pi^-1 = exp(-L_c t)" ([PI_AS_TIME_REVERSAL](../experiments/PI_AS_TIME_REVERSAL.md), which calls this a centred structural mirror and, by itself, not physical time reversal). Under uniform Z dephasing the [Absorption Theorem](proofs/PROOF_ABSORPTION_THEOREM.md) gives each eigenmode its rate, Re λ = −2γ·⟨n_XY⟩, with ⟨n_XY⟩ the mode's mean number of X and Y letters. F158's two ends are kernels ([F158](ANALYTICAL_FORMULAS.md#f158)). Angles of eigenvalue parts belong here: the dial of one mode, the arctangent of its own rotation over its own decay ([F95](ANALYTICAL_FORMULAS.md#f95); MirrorWorld's `Clock`), and the geared angle of the open XY chain under uniform Z light between its two hands, arctan(Q·cos(π/(N+1))) for N ≥ 3 and arctan(√(Q² − 1)) at N = 2 for Q ≥ 1, where `ClockHandLadderClaim` says when the chain shows those hands. MirrorWorld's `Crack` solves its quantization curve with the comment "NO TIME IS OWNED HERE". On [the letter cube](THE_ONE_SQUARE.md), with one Z rate on every site, a string's rate is 2γ times its height, an integer, and a statement about which letters sit at which height is a statement about a lattice.

**An event fixes it.** At fixed Q, the time at which a quantity of the run does something, crosses, peaks or vanishes, is a number of ticks with no free t. F14 states it, "K = gamma * t_cross = constant within a fixed dimensionless evolution book", the book being the law, the state, the readout, the target and the crossing convention; a sweep of γ alone meets it on the Bell pair under isotropic Heisenberg coupling, which does not move it. Which number depends on the readout: F14 lists one for each bridge it puts into its crossing equation, and under pure X or pure Y noise F27 gives K = ln(2)/8, where CΨ = (1 + v²)/6 with v = e^{−4γt} crosses ¼ at v² = ½ (all in the [F-registry](ANALYTICAL_FORMULAS.md)).

**A limit removes it.** With Z light on every site, as t → ∞ only e^{0·t} survives, for any H. The page's own short argument: an X or Y letter on site l costs a mode 2γ_l, so an eigenvalue with Re λ = 0 needs an eigenvector with no X or Y letter, a diagonal operator; L_H carries a diagonal operator off the diagonal, so such an eigenvalue is 0, and it has no Jordan block, the semigroup being bounded. For the Heisenberg Hamiltonian on a connected graph, [PROOF_ASYMPTOTIC_SECTOR_PROJECTION](proofs/PROOF_ASYMPTOTIC_SECTOR_PROJECTION.md) names the stationary states.

**It shrinks to one exponential.** By the expansion above a read is a sum of exponentials, one for each mode that both the observable and the initial state reach; it is one exponential for every initial state when the observable is a left eigenvector, Tr(W_k†ρ(t)) = e^{λ_k t}·Tr(W_k†ρ₀). At the far end of the pairing it is the price's clock: where H commutes with X^⊗N, under local Z dephasing on independent sites, "Tr(X^⊗N ρ(t)) decays as e^{−2σt} for every state" ([THE_PAIRING_CONDITION](../experiments/THE_PAIRING_CONDITION.md)). A product of two forward runs, a two-copy quantity rather than a read, needs less than F1: for a U that commutes with H and anticommutes with every Z_l, Tr(ρ_B(t)†·U·ρ_A(t)) "is constant under L_c and decays as e^{−2σt} under L" (THE_PAIRING_CONDITION). Where the spectrum pairs, the exponentials of two paired eigenvalues multiply to e^{λt}·e^{(−λ−2σ)t} = e^{−2σt}, the frequencies cancelling; on the cube, with one Z rate on every site, heights k and N − k pair the same way whatever k is.

## Where t stays

Every other read keeps t, as a sum of exponentials over the modes it reaches. The repository names cases where t stays in more than that:

- **A Jordan block.** A defective eigenvalue carries "a polynomial prefactor" t^k·e^{Re λ·t} ([PROOF_ABSORPTION_THEOREM](proofs/PROOF_ABSORPTION_THEOREM.md)): at the sodium bright pairs' exceptional point, on resonance, the satellite part of the transverse signal goes as (1 + 3J₂t)·e^{−c₂t} ([F167](ANALYTICAL_FORMULAS.md#f167), where J₂ is a spectral density of the relaxation and c₂ the bright sector's centre).
- **A response to a coupling.** The derivative of e^{tL} along J carries terms t·e^{λt} wherever an eigenvalue moves with J.
- **Per-site time rescalings.** The perspectival time field's α_i ([PERSPECTIVAL_TIME_FIELD](../hypotheses/PERSPECTIVAL_TIME_FIELD.md)) are fitted so that a site's purity in a run with a defect looks locally like the clean run's at a rescaled time; they depend on the state and the observable, and they are not a clock a site owns.

[CAUGHT_ERRORS](CAUGHT_ERRORS.md) holds cases where t was dropped wrongly, among them a zero at t = 0 read as a zero at all times, a peak read at a fixed-t slice, and verdicts taken from snapshots at t = 5.

## Free of t, free of γ

[THE_ATMOSPHERE_AND_THE_CANCELLED_FORMULAS](THE_ATMOSPHERE_AND_THE_CANCELLED_FORMULAS.md) asks where γ₀ leaves a calculation. Free of t and free of γ are different properties of a number derived from a run: F1's centre −σ is a rate, with no t in it, that keeps γ; the zeros of a read on which the light is one number are times that do not depend on γ.

That last case is a scalar light. "e^{tL}ρ = e^{μt}e^{tL_H}ρ for every t exactly when D = μ on the span of the L_H^k ρ" (Lemma 2b of [PROOF_GREY_GLASS_LADDER_IMAGES](proofs/PROOF_GREY_GLASS_LADDER_IMAGES.md), whose proof holds for any operator in place of ρ). For a whole density matrix it forces μ = 0, the trace being kept, so the case that carries a rate is a component of the state that the read sees, and "a positive factor cannot move a sign change" ([THE_CRACKED_BELL](../experiments/THE_CRACKED_BELL.md)). Where the light on the component takes more than one value, the zeros can move: on the (1,1) block of the cracked ring the zero crossing moves with γ at fixed J (the same page, which calls the uneven light what makes such dressing possible, not certain). On the open XY chain under uniform light, the coherence |vac⟩⟨ψ_k| of [F2b](ANALYTICAL_FORMULAS.md#f2b)'s corollary, from the vacuum to the k-th one-excitation mode, is an eigenoperator of D and of L_H at once, so its frequency E_k is free of γ; whether the band edge, k = 1, is the chain's coherence hand is what N ≥ 3 and the regime decide.

The two pages share the dissipator's half of F1, ΠDΠ⁻¹ = −D − 2σ, the Master Lemma of [PROOF_SVD_CLUSTER_STRUCTURE](proofs/PROOF_SVD_CLUSTER_STRUCTURE.md) that the atmosphere page's Mechanism B uses. Its Mechanism A counts results in Q alone among those where γ₀ leaves; read at fixed J, such a result keeps γ.

## Time in MirrorWorld

The open arc `mirrorworld_owns_no_time` in the OpenArcs registry records that no object of MirrorWorld owns a duration: rates are owned everywhere (`Pair` owns its rate −2γk) and thresholds in `Survivor`, while the time readings of `WalkTime` and `Warble` and a few time faces of `Formulas`, D6's duration bound among them, sit in static classes outside the world's two buckets, and `Crack` says "NO TIME IS OWNED HERE". The arc sets this against t = K/γ₀ ([ON_WHOSE_TIME_THE_CLOCK_KEEPS](../reflections/ON_WHOSE_TIME_THE_CLOCK_KEEPS.md): "t is the shadow that face casts at our local tick"), which makes t derived.

Homogeneity says what any answer has to respect, as [ON_HOW_GAMMA_BECAME_THE_TICK](../reflections/ON_HOW_GAMMA_BECAME_THE_TICK.md) and [Q_REGIME_ANCHORS](Q_REGIME_ANCHORS.md) already say for 1/γ₀ (and [THE_BRIDGE_WAS_ALWAYS_OPEN](THE_BRIDGE_WAS_ALWAYS_OPEN.md) as a reading): every duration the model computes is a function of dimensionless ratios times a unit time, 1/γ or equally 1/J where that rate is not zero, once thresholds, windows and step sizes count among the ratios; which unit is a choice. Whether such a duration belongs in an object's own bucket, as a rate does, is open, and this page does not settle it.

## References

- [GAMMA_TIME_DISTINCTION](GAMMA_TIME_DISTINCTION.md) and [Q_SCALE_THREE_BANDS](../experiments/Q_SCALE_THREE_BANDS.md): the three levels of time and the homogeneity identity.
- [THE_ATMOSPHERE_AND_THE_CANCELLED_FORMULAS](THE_ATMOSPHERE_AND_THE_CANCELLED_FORMULAS.md): where γ₀ goes.
- [PI_AS_TIME_REVERSAL](../experiments/PI_AS_TIME_REVERSAL.md) and [THE_PAIRING_CONDITION](../experiments/THE_PAIRING_CONDITION.md): the centred structural mirror, the far-end read and the conserved product of two runs.
- [PROOF_GREY_GLASS_LADDER_IMAGES](proofs/PROOF_GREY_GLASS_LADDER_IMAGES.md) (Lemma 2b), [THE_CRACKED_BELL](../experiments/THE_CRACKED_BELL.md) and [PROOF_DEPHASING_FRONT_RENEWAL](proofs/PROOF_DEPHASING_FRONT_RENEWAL.md): the light as one number on a component, and the blocks where it is not.
- [ON_WHOSE_TIME_THE_CLOCK_KEEPS](../reflections/ON_WHOSE_TIME_THE_CLOCK_KEEPS.md), [ON_HOW_GAMMA_BECAME_THE_TICK](../reflections/ON_HOW_GAMMA_BECAME_THE_TICK.md): the readings of γ₀ as the tick, of t as derived from it, and of the two clocks.
- `compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs`, arcs `mirrorworld_owns_no_time` and `noise_origin_after_candidate_two`.
