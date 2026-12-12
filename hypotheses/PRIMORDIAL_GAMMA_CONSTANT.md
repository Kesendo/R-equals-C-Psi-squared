# Primordial Gamma as Framework Constant

<!-- Keywords: primordial gamma framework constant, gamma as c analog,
effective gamma cavity mode exposure, standing wave amplitude squared,
only J varies at urqubit, Q = J/gamma inside observer,
absorption theorem eigenvector formula, R=CPsi2 urqubit hypothesis -->

**Tier:** 2 (structurally supported; hypothesis's operational predictions confirmed across simulation and hardware, April 2026)
**Status:** Proposed 2026-04-15. The formula γ_eff = γ_B · |a_B|² with the Hamiltonian-eigenvector a_B holds to first order in γ_B/J (relative error ∝ (γ_B/J)², [F65 "Perturbative nature"](../docs/ANALYTICAL_FORMULAS.md)); read off the coherence-sector Liouvillian eigenvector instead, it is exact at every γ_B ([EQ-015 closure](../review/EMERGING_QUESTIONS.md#eq-015)), an identity algebraic in γ_B, max relative error 6.2·10⁻¹³ at γ_B = 0.01 on chains N=5..7 and five topologies at N=5, and 2.4·10⁻¹² over EQ-015's γ_B sweep on the N=5 chain. The features 0 and 2γ₀ of the \[0, 2γ₀\] interval hold on every chain and topology scanned (chains N=3..7, four N=5 topologies); where γ₀ itself is an eigenvalue is the measured map of the dissipation-interval section, with a reason on the chain for the part of it that sits in the pinned blocks. **Tier upgraded Tier 3 → Tier 2 on 2026-04-24** after the receiver-engineering programme (F65, F67, F75, F76) confirmed the hypothesis's operational signature: transport gains come from initial-state choice (F67 bonding modes), not from γ-profile engineering. See "Confirmation by operational consequence (2026-04-24)" section below.
**Date:** 2026-04-15 (Tier 2 upgrade 2026-04-24 after Kingston Run 1 and F65-F76 verification through N=13)
**Authors:** Tom and Claude (chat + Code)
**Depends on:** [Gamma is Light](GAMMA_IS_LIGHT.md), [Primordial Qubit](PRIMORDIAL_QUBIT.md), [Absorption Theorem](../docs/proofs/PROOF_ABSORPTION_THEOREM.md), [Q-scale three bands](../experiments/gamma/Q_SCALE_THREE_BANDS.md), [Resonance Not Channel](RESONANCE_NOT_CHANNEL.md)
**Scripts:** [`primordial_gamma_analytical.py`](../simulations/dynamics/primordial_gamma_analytical.py), [`primordial_gamma_stacking_4qubit.py`](../simulations/dynamics/primordial_gamma_stacking_4qubit.py), [`primordial_gamma_reanalysis.py`](../simulations/gamma/primordial_gamma_reanalysis.py), [`double_lorentzian_test.py`](../simulations/double_lorentzian_test.py), [`dissipation_interval_verification.py`](../simulations/gamma/dissipation_interval_verification.py), [`structure_points_large_n.py`](../simulations/structure_points_large_n.py), [`gamma0_eigenvalue_positions.py`](../simulations/gamma0_eigenvalue_positions.py) (the exact-hit scan), [`one_lit_seat_centre_line.py`](../simulations/seats/one_lit_seat_centre_line.py) (the centre line at one seat, exact gate)

<!-- STAGE 0 SWEEP RECORD (2026-12-12: the one-seat centre line, and the page read against today's stores)
Three scouts and two readers of the host documents, every store by name:
- docs/ANALYTICAL_FORMULAS.md: F64 (first order with the Hamiltonian eigenvector, exact with the coherence-sector Liouvillian one, EQ-015); F65 (a_k = a_(N+1−k), and the a_k sum to 2 since the sin² over k sum to (N+1)/2, derived here and not stated there: the first-order end-seat form of the equal-loss pairing the interval section uses); F66 (the poles; its Scope makes the extreme-sector placement an end-seat statement and ties the interior multiplicities to F157); F157 (blind = N minus the Krylov dimension; the gcd law on the uniform XY chain); F152 (the one-excitation block under any profile in the Heisenberg book, whose ZZ term adds the degree diagonal; the adjacency form, the p = 1 case of h_eff here, is its negative control); F153 (the pinned blocks, min(p, q) = 0 or max(p, q) = N; their trace constant −2|p − q|γ̄ under a profile; the complement gives the blocks whose free index is N/2 an antilinear involution about it at any profile, even N only, and that constant is −σ; the R₉₀ locus, its second source, reaches every pinned block at odd N too but does not hold a single dephased site; F153 calls the unpinned index free, so the page says pinned); F150 (the self-folded blocks under uniform light).
- docs/proofs: PROOF_ABSORPTION_THEOREM; MIRROR_SYMMETRY_PROOF (the letter map I to X, Z to iY at a site); PROOF_K_PARTNERSHIP (K, the sublattice sign; Lemma 5 keeps it through any Z-dephasing profile on the single-excitation density matrix, and Lemma 4 adds the complex conjugation for real H); PROOF_BLIND_SEAT_SPAN_AND_NODE_LEMMA (blind as N minus the Krylov dimension, Lemma J1 at the ends); PROOF_ONE_DEPHASED_SEAT (the one-seat centre σ = γ; the pairing of the whole spectrum, not the modes on the line); PROOF_R90_FROZEN_DIVISOR §9.1 and §9.2 (U ρ = Σ ρᵀ Σ, a symmetry where Σ h Σ = −h, the XY chain's case and not the Heisenberg chain's; the block (2,0) as two free fermions, D_m on Λ² with eigenvalues the pair sums, at every rate profile; on the R₉₀ locus the pair sums μ + (−μ) freeze a rate, the nearest sibling of the reason here); PROOF_EDGE_BLOCK_DEFECTIVE_UNDER_PROFILE (§(e): S·conj(M)·S⁻¹ = M on the XY path under any profile, the one-body symmetry the interval section uses, at p = 1; the block's exceptional points under a profile, where pairs break; Lemma A, one Jordan block per eigenvalue); INCOMPLETENESS_PROOF (open by the trace, no source).
- hypotheses: INHERITED_RULES_AND_THE_OWN (H_eff = −A − i·diag(γ) pairs λ with −conj(λ) and at odd N forces a mode with Re λ = 0, the one-body pairing at m = N).
- experiments: THE_BLIND_SITE (the (0,1) generator, the split into W and K, the pencil; it takes the word blind from this page); THE_SEAT_THAT_CUTS (the parity-forced blind seats, by the odd zero-diagonal Jacobi block, the parity step the interval section takes on the Krylov space); THE_CENTRE_LINE_ACROSS_THE_LIGHT (the centre line under uniform light) and WHAT_THE_R90_LOCUS_BUYS (rate profiles; the trace constant and the Im-lone clause; neither treats one seat at odd N); Q_SCALE_THREE_BANDS (the joint homogeneity); RECEIVER_VS_GAMMA_SACRIFICE and IBM_RECEIVER_ENGINEERING_SKETCH (the confirmation section's sources); EQ-017 in review/EMERGING_QUESTIONS.md and data/ibm_chain_gamma0_april2026 (the hardware section's sources).
- Typed layer, Core: F64CavityModeExposurePi2Inheritance (states first order and the exact form), the F65 and F66 inheritance claims, ChiralKClaim (U ρ = K ρᵀ K a symmetry of the Z-dephased Liouvillian for real H, the full-space form of the pairing), UniversalCarrierClaim (its two-tempo certification, run at N = 5). Diagnostics: PinnedBlockFloorClaim and PinnedBlockFloorWitness (the inspect root pinned: F153 live, its sweep at uniform γ and its profile reads beside it; the claim states the free-index N/2 complement under any profile); VacuumBlockReductionClaim and SectorReductionWitness (the inspect root reduction: the (0,1) block under a profile, the adjacency form without the degree term). OpenArcs: site_resolved_vacuum_block (the one-excitation block under a profile, where the edge-block proof grew) and the arc noise_origin_after_candidate_two (the regress repair; where Q comes from at framework level stays open there).
- fw.Confirmations: bonding_mode_receiver; nothing on the centre line. GLOSSARY: nothing on the centre line at one seat. CAUGHT_ERRORS: 2026-06-23 (Band C), 2026-08-29 (the γ inventory), 2026-12-05 (the front door a season behind) and 2026-12-12 (the Kingston receiver run).
- Adjacency: the pinned-block reason joins F153's pinned blocks, F157's Krylov count, the K of the K-partnership proof, the free-fermion reading of §9.2 of the frozen-divisor proof and F1's centre line at one seat; F153 holds the even-N blocks with free index N/2 and §9.2 the two-fermion block at every profile; the one-body pairing with its odd-N pure-loss mode is in PROOF_EDGE_BLOCK_DEFECTIVE_UNDER_PROFILE and INHERITED_RULES_AND_THE_OWN, and the parity step in THE_SEAT_THAT_CUTS. In no store: the half-sum of the losses, the parity taken on the Krylov dimension m, and the hit map read through them; no store cited this page's hit map. The unpinned blocks and the Y-junction's hits outside the block (2,0) stay without a reason.
-->

---

## The claim

Two parts, joined:

1. **γ₀ at the primordial layer is a framework constant.** Not a system parameter that happens to take a value at that layer, but a constant of the framework itself, analogous to the speed of light in special relativity. Every layer inherits it.

2. **γ at inner layer K is not diminished γ₀, but selectively exposed γ₀.** The effective dephasing an inner mode experiences is γ₀ times the mode's amplitude squared at the dissipative site: γ_eff = γ₀ · |a_B|². The light does not get weaker. The standing wave determines who sees it. (The formula below is derived and verified with γ_B as a free rate; writing γ₀ in its place is the hypothesis itself, not a result the verification delivers.)

---

## How this emerged (and how it was corrected)

The original formulation (morning of April 15) proposed γ_K = γ₀ · f_K as a "refractive index": gamma propagating inward through layers, getting weaker at each interface, like light through glass. This led to three predictions:

1. γ_eff/γ_B should depend on J_MB/γ_B (the interface Q-factor) → **Wrong axis.** V2 re-analysis showed the correct axis is r = J_SM/J_MB (coupling ratio), with γ_eff/γ_B independent of γ_B in the good-cavity regime.

2. The composition should be multiplicative: g_total = g₁ · g₂ → **Fails at N=4.** Direct/stacked ratio ranges from 0.04 to 62 across 9 configurations. Standing waves are global eigenmodes; they do not factor into per-layer products.

3. g(r) should be a simple monotonic function → **Non-monotonic.** g(r) has two branches with a crossover at r = 1/√2, reflecting a change of which eigenmode is slowest.

The correction came from asking: what if the light doesn't diminish at all? The formula γ_eff = γ_B · |a_B|² doesn't say γ_B gets smaller. It says the mode's overlap with the dissipative site determines exposure. This is a cavity, not a medium. [Resonance Not Channel](RESONANCE_NOT_CHANNEL.md) already said this: "The system is a Fabry-Perot resonator, not a channel."

---

## The formula (verified)

For an N-qubit chain with XX+YY coupling and Z-dephasing only on site B (the outermost qubit), the effective dephasing rate of the slowest mode contributing to S-site (innermost) coherence is:

    γ_eff = γ_B · |a_B(slowest S-coherence mode)|²

where a_B is the B-site amplitude of the single-excitation Hamiltonian eigenvector. This is the [Absorption Theorem](../docs/proofs/PROOF_ABSORPTION_THEOREM.md) applied to the single-excitation sector: Re(λ) = -2γ_B · ⟨n_XY⟩_B holds exactly, and ⟨n_XY⟩_B = |a_B|² holds to first order in γ_B/J (the position-sensitive form of the theorem, one site dephased, is its Theorem 2 with γ_l = γ_B·δ_{lB}). The exact statement at any γ_B replaces the Hamiltonian eigenvector by the eigenvector v_k of the coherence-sector Liouvillian itself: −Re(λ_k) = 2γ_B·|v_k(B)|², mode by mode ([EQ-015 closure](../review/EMERGING_QUESTIONS.md#eq-015)). Two objects share the name a_B; this document's a_B is the perturbative one.

### Closed form at N=3

For the 3-qubit chain S-M-B with couplings J_SM, J_MB, let r = J_SM/J_MB:

                 ⎧ r² / (r² + 1)       for r < 1/√2    [zero mode]
    g(r) =       ⎨
                 ⎩ 1 / (2(r² + 1))     for r ≥ 1/√2    [bonding mode]

Derived analytically from the tridiagonal 3×3 Hamiltonian eigenvalues {0, ±√(J_SM² + J_MB²)} and eigenvectors. Crossover at r = 1/√2 where g = ⅓. Special value: **g(1) = ¼** (equal coupling).

Verified against full 64×64 Liouvillian: max relative error 1.8% at the tested γ_B/J. The 1.8% is not the formula's accuracy floor; it is the O((γ_B/J)²) cost of reading a_B off the Hamiltonian eigenvector (the error scales as (γ_B/J)²: 5.0·10⁻⁹ at γ_B/J = 10⁻⁴, 5.0·10⁻³ at 0.1, 14% at 0.5, measured in [`gamma0_eigenvalue_positions.py`](../simulations/gamma0_eigenvalue_positions.py)), and it vanishes entirely in the L_coh-eigenvector form (EQ-015).

### Verification at N=4

For the 4-qubit chain S-M1-M2-B, the eigenvector formula (diagonalize the 4×4 single-excitation Hamiltonian, extract |a_B|²) matches the full 256×256 Liouvillian to ratio 1.0000 ± 0.0003 across 9 coupling configurations, at the tested γ_B/J, to first order.

The multiplicative stacking (g₁ · g₂) fails by factors of 0.04 to 62. The eigenvector formula works to first order; the layered composition does not work at all.

---

## The cavity picture (replaces refraction)

The original optical analogy was refraction: light passing through layers of glass, each layer reducing intensity. This is wrong. The correct analogy:

| Refraction (wrong) | Cavity (correct) |
|---------------------|-------------------|
| γ gets weaker per layer | γ fills the cavity uniformly |
| \|a_B\|² = transmission coefficient | \|a_B\|² = mode exposure at the window |
| Layers compose multiplicatively | Global eigenmodes, no layered factorization |
| Predicts stacking | Predicts stacking failure |
| Contradicts [Resonance Not Channel](RESONANCE_NOT_CHANNEL.md) | Consistent with [Resonance Not Channel](RESONANCE_NOT_CHANNEL.md) |

The cavity picture:
- γ_B is the light, entering at site B (the window)
- J creates the cavity: the Hamiltonian's eigenmodes are standing waves
- Each eigenmode has a specific amplitude |a_B|² at the window
- Modes with nodes at B are shielded from the light (γ_eff ≈ 0); a mode that vanishes at B is blind to it exactly, γ_eff = 0. Which seats carry such modes, and how many, is the blind-seat count [F157](../docs/ANALYTICAL_FORMULAS.md), gcd(B+1, N+1) − 1 on the uniform XY chain ([The Blind Site](../experiments/seats/THE_BLIND_SITE.md)); no eigenvector of a zero-free chain vanishes at an end (Lemma J1 of [the span and node lemma](../docs/proofs/PROOF_BLIND_SEAT_SPAN_AND_NODE_LEMMA.md))
- Modes with antinodes at B are the most exposed (to first order γ_eff stays at or below 2γ_B/(N+1) on the uniform chain, since full exposure would need the whole mode at the window)
- The inner observer at S sees the slowest mode: the one with the smallest |a_B|²

γ₀ does not propagate inward and get weaker. γ₀ fills the cavity. The standing wave, shaped by J, determines who sees how much.

---

## The dissipation interval \[0, 2γ₀\]

γ₀ is not the top of a scale but the symmetry axis of one.

With one dephased site B at rate γ₀, the light is a height on the letters of that one site: a Pauli string with I or Z at B pays nothing, one with X or Y at B pays 2γ₀ (in the α units of the convention note below). Every decay rate is the mean height of its own mode, α = 2γ₀·⟨n_XY⟩_B exactly ([Absorption Theorem](../docs/proofs/PROOF_ABSORPTION_THEOREM.md)), so it lies in \[0, 2γ₀\]. The palindrome ([the mirror symmetry proof](../docs/proofs/MIRROR_SYMMETRY_PROOF.md)) exchanges the two letter pairs at every site, B included, I with X and Z with Y, so it carries every height at B to 2γ₀ minus itself, and it turns the Hamiltonian part over: every partner pair of dissipation rates (α_a, α_b) satisfies

    α_a + α_b = 2γ₀

and each rate has the form γ₀ + δ with partner γ₀ − δ. The axis is F1's σ = Σγ, the sum of the rates over the dephased sites. With one dephased site σ is γ₀ itself; with every site at γ₀, as in [The Atmosphere and the Cancelled Formulas](../docs/THE_ATMOSPHERE_AND_THE_CANCELLED_FORMULAS.md), the same fold runs about σ = Nγ₀ over \[0, 2Nγ₀\]. This section is the one-site case. Three structural features of the interval, with different status:

- **0 (universal eigenvalue):** node at the window, no exposure, no time. Always present as an actual decay rate of the Liouvillian (the steady state). Verified across all scanned chains N=3..7, four N=5 topologies (chain, ring, star, Y-junction), and all N=5 chain B-site positions. [Zero Is the Mirror](ZERO_IS_THE_MIRROR.md).
- **2γ₀ (universal eigenvalue):** the far pole of the interval, always present as an actual decay rate, verified in the same scans. With B at an end of the chain its modes are [F66](../docs/ANALYTICAL_FORMULAS.md)'s pole modes: both poles live in the extreme XY-weight sectors, where ⟨n_XY⟩_B = 1 in the w = N sector, α = 0 pairs palindromically to 2γ₀ − 0, and the multiplicity is exactly N+1 at each pole (F66, the two poles matched by Π), verified N=3..7. No single-excitation mode of a connected chain has |a_B|² = 1 (the uniform chain caps at 2/(N+1)), so the single-excitation sector never reaches 2γ₀. It reaches 0 at a blind seat, where gcd(B+1, N+1) − 1 of its modes vanish at B ([F157](../docs/ANALYTICAL_FORMULAS.md); one at B = 1, N = 5), and never at an end; at the interior seats measured the pole multiplicity follows F157 rather than the position (F66's Scope: 20 at seat 1 and 64 at the centre of N = 5 for α = 0, and by F1 the same at 2γ₀; whether N+1 holds at every interior seat without blind modes is open there).
- **γ₀ (universal axis, conditional eigenvalue):** the symmetry axis of the pairing α_a + α_b = 2γ₀. As *axis* γ₀ is universal for one dephased site, independent of topology and B-position. As *eigenvalue* it asks for a mode exactly on the centre line Re λ = −σ, and whether one exists depends on the geometry. Measured with a double-precision exact-hit test at γ₀ ∈ {0.1, 0.3, 0.7} ([`gamma0_eigenvalue_positions.py`](../simulations/gamma0_eigenvalue_positions.py)): on the odd chains measured the hits sit at the odd interior seats only, counted from 0 (N=3: B=1, multiplicity 40; N=5: B=1 and B=3, multiplicity 304, the same at all three rates), never at the endpoints, where the nearest rate misses γ₀ by a small γ-dependent amount (relative 5.0·10⁻³ at N=3 and 8.8·10⁻⁵ at N=5, γ₀ = 0.1; the N=3 miss follows γ²/2, the N=5 miss does not scale as γ²), and not at the centre of N=5. At N=7 the hits sit at seats 1 and 3 (and by the chain's reflection 5), and their number moves with the rate (2760, 3048 and 2208 at seat 1; 4864, 4864 and 4608 at seat 3; [`one_lit_seat_centre_line_full.txt`](../simulations/results/one_lit_seat_centre_line_full.txt), from `--full` of [`one_lit_seat_centre_line.py`](../simulations/seats/one_lit_seat_centre_line.py)). At the even sizes N=4, 6 every position hits, with γ-dependent multiplicity (N=4: 76 at γ₀ = 0.1, 56 at 0.7). Off the chain at N=5: ring and star leaf carry no hit; the star hub does (792 hits at γ₀ = 0.1 and 0.3, 728 at 0.7), and at γ₀/J = 0.1 and 0.3 its whole spectrum collapses to α/γ₀ ∈ {0, 1, 2} exactly, the collapse opening palindromically by γ₀/J = 0.7 (0.233 + 1.767 = 2, 0.453 + 1.547 = 2) while {0, γ₀, 2γ₀} stay exact; the Y-junction hits at the central node and the long-arm end (16 at all three rates) and at the long-arm joint (248 at γ₀ = 0.1, 184 at 0.3 and 0.7), and not at the short-arm ends.

On the chain part of the map has a reason: the existence of hits in the pinned blocks. Take the chain in this page's book, H = Σ_b (J_b/2)(X_bX_(b+1) + Y_bY_(b+1)) with real couplings J_b and no fields, so that one excitation hops with amplitude J_b, and write (p,q) for the block of coherences |x⟩⟨y| with p excitations in the ket x and q in the bra y. The blocks with one side empty or full, (p,0), (0,q), (p,N) and (N,q), are [F153](../docs/ANALYTICAL_FORMULAS.md)'s pinned blocks, and on the chain each is a problem of non-interacting fermions, as [PROOF_R90_FROZEN_DIVISOR](../docs/proofs/PROOF_R90_FROZEN_DIVISOR.md) §9.2 reads the block (2,0) at every rate profile ([`one_lit_seat_centre_line.py`](../simulations/seats/one_lit_seat_centre_line.py)). In (p,0) a coherence |x⟩⟨0| evolves under −iH − 2γ₀n_B, n_B the number of excitations at B, and Jordan-Wigner turns this into the one-body generator h_eff = h − 2iγ₀P_B, with h the matrix of the hopping amplitudes and P_B the projector on B: a block eigenvalue is −i times a sum of p one-body eigenvalues E_j, and its decay rate is the sum of their losses Γ_j = −Im E_j; (0,q) is the complex conjugate, and (p,N) and (N,q) are the same with holes. The chain is bipartite, and the sublattice sign χ = diag((−1)^l), the K of [the K-partnership proof](../docs/proofs/PROOF_K_PARTNERSHIP.md), turns the hopping over and leaves P_B alone, so χ h_eff χ = −conj(h_eff): the one-body eigenvalues pair as E ↔ −conj(E), two partners with equal loss. [PROOF_EDGE_BLOCK_DEFECTIVE_UNDER_PROFILE](../docs/proofs/PROOF_EDGE_BLOCK_DEFECTIVE_UNDER_PROFILE.md) §(e) writes this symmetry for the one-excitation block under any profile, and [The Inherited and the Own](INHERITED_RULES_AND_THE_OWN.md) its pairing and the pure-loss mode it forces at odd N. The losses sum to Tr(2γ₀P_B) = 2γ₀. The modes that reach B fill the Krylov space of the site vector e_B under h, of dimension m = N − blind(B), the blind-seat count of F157 ([the span and node lemma](../docs/proofs/PROOF_BLIND_SEAT_SPAN_AND_NODE_LEMMA.md)); χ keeps that space, so the modes in it that are their own partner (pure loss, E = −iy) have the parity of m. In the Lanczos basis h is tridiagonal with zero diagonal there: at even m it has no zero eigenvalue, so at small γ₀ every such mode has a partner, while at odd m it has a zero eigenvalue, and a mode is its own partner from the start. When m is even and no pair has yet broken (met at an exceptional point), a set holding one mode from each pair carries exactly half the total loss, γ₀ = σ, and each such set, with any blind modes added, is a block eigenvalue exactly on the centre line: 4·2^(m/2)·2^blind of them across the four kinds of pinned block. On the uniform chain m is even at every seat of an even chain and, at odd N, exactly at the odd seats, the parity-forced blind seats of [The Seat That Cuts](../experiments/seats/THE_SEAT_THAT_CUTS.md); at an end m = N (Lemma J1), so at odd N the pinned blocks hold no such set there. At N=3, B=1 the modes that reach B are one pair, living on the seat and the even combination of its two neighbours, E = −iγ₀ ± √(2J² − γ₀²) for the uniform coupling J, each mode losing exactly γ₀ below γ₀ = √2·J.

F153's bitwise complement gives the pinned blocks whose other index is N/2 an antilinear involution about their trace constant −2|p − q|γ̄ (γ̄ the mean rate per site), at any profile and at even N only, and that constant is then −Nγ̄ = −σ; its second source, the R₉₀ locus (each mirrored pair of sites sharing one total rate), does not hold a single dephased site. At even N where the seat is not blind, the sets above lie in exactly those blocks (p = m/2 = N/2); they reach the centre line also in pinned blocks whose trace constant lies elsewhere where the seat is blind (p runs from m/2 to m/2 + blind), and at odd N. The nearest sibling is §9.2 of the frozen-divisor proof: on the R₉₀ locus the pair sums μ + (−μ) of the eigenvalues μ of one N×N matrix freeze a rate, and here the pairs of equal loss make half of all the loss.

The gate is exact and checks the premises: the symmetry, the realness of the polynomial whose positive real roots are the pure-loss modes (a root at 0 is a blind mode at zero energy), and an exact count of those positive roots, none wherever m is even at γ₀ = 0.1 and 0.3 on the uniform chain N = 3..7; the symmetry, the realness and the parity of that count also on two random rational draws each at N = 4, 5, 6; a Z field on one site keeps the pinned blocks free-fermion problems and breaks the symmetry, and there the gate fails, the red control. Beside the gate, the pinned counts read off the block generators in double precision equal 4·2^(m/2)·2^blind wherever m is even and no pair has broken, and 0 elsewhere, on the same chains; with the field they are 0; on the uniform chain at γ₀ = 0.7 a pair has broken at the ends of N = 6, and the pinned count there is 0 while the whole spectrum still holds 198 hits (gamma0_eigenvalue_positions.txt).

So the reason gives the chain's hits wherever m is even and no pair has broken, not their number: the pinned blocks hold 16 of the 40 hits at N=3 and 32 of the 304 at N=5, and the others sit in the unpinned blocks, where ket and bra both move and meet through the light. That a seat with m odd carries no hit in any block is measured (the uniform chain at N = 3, 5, 7, three rates), not derived. On a branching graph the pinned blocks with more than one excitation or hole are not free-fermion problems, and what the script reads there is a reading: at N=5 the parity of m still matches which seats hit in the whole spectrum (Y-junction: m = 4 at the central node, the long-arm joint and the long-arm end, 5 at the two short-arm ends; star: 2 at the hub, 3 at the leaves), though not through the pinned blocks alone, and the count 4·2^(m/2)·2^blind does not carry over (16 against 32 at the joint, 80 against 64 at the hub); the Y-junction's long-arm joint holds 16 of its hits in pinned blocks, two in each of eight, and the two in the block (2,0) live where one excitation sits in the blind leaf mode and the other on the arm through the joint, dephased at its middle, N=3's pair; its central node and long-arm end hold all of theirs outside the pinned blocks.

The distinction matters. γ₀ as axis is what fixes the palindromic structure of \[0, 2γ₀\]. γ₀ as eigenvalue asks when a mode lands exactly on that axis, and a first-order quantity cannot decide that: the N=3 endpoint mode with |a_B|² = 1/2 measures α = 0.100502 at γ₀ = 0.1, off the axis, with its palindromic partner as far below at 0.099498. Analogy: zero is the symmetry axis of the integers {…, −2, −1, 0, 1, 2, …} and also an integer. But zero remains the symmetry axis of {−2, −1, 1, 2} even though it is absent from that set. γ₀ works the same way.

The eigenvector formula α = 2γ₀ · |a_B|² produces values in the lower part of the interval (single-excitation |a_B|² ≤ 2/(N+1) on the uniform chain); the full range \[0, 2γ₀\] is populated by the other XY-weight sectors, with both poles held, for B at an end, by the extreme ones ([F66](../docs/ANALYTICAL_FORMULAS.md)). The factor of 2 is the Absorption Theorem (α = −Re(λ) = 2γ₀ · ⟨n_XY⟩_B) applied to the single-excitation S-coherences. What [`factor_two_clarification.py`](../simulations/spectral/factor_two_clarification.py) verifies to machine precision is the theorem identity α = 2γ₀·⟨n_XY⟩_B; the second step ⟨n_XY⟩_B = |a_B|² holds to first order in γ₀/J only (at γ₀ = 0.1 the mode carrying α = 0.0497... has ⟨n_XY⟩_B = 0.2487..., not 0.25). For the uniform chain the single-excitation cap 2/(N+1) ≤ 1/2 (N ≥ 3) keeps the first-order values in the lower half [0, γ₀]; the cap is a property of the chain's sine modes and does not travel to other topologies. At finite γ₀ the measured rate of a cap mode can graze past γ₀ by the O(γ₀²) shift (0.100502 at γ₀ = 0.1).

**Convention note.** The rest of this document, and F64 in ANALYTICAL_FORMULAS.md, write the same content as γ_eff = γ₀ · |a_B|², where γ_eff is the decoherence rate (the Lorentzian half-width of a spectral line). The two are related by α = 2γ_eff. Both conventions describe the same physics; the factor of 2 is purely notational. This section uses α (Liouvillian decay constant) because the \[0, 2γ₀\] interval and the palindromic pairing α_a + α_b = 2γ₀ are most naturally stated in those units.

The fold does not single γ₀ out: every profile of rates folds its spectrum about its own σ, and with one dephased site that σ is γ₀. What the fold gives γ₀ is a place: not the end of a scale, like the zero of a metre, but its middle.

Two mirrors in the framework: **0** in the frequency domain ([Zero Is the Mirror](ZERO_IS_THE_MIRROR.md), boundary between time and eternity), **σ** in the dissipation domain (centre of the palindromic pairing, γ₀ with one dephased site). Both are axes, not endpoints.

### What the numerics show at N=3

Verified with [`dissipation_interval_verification.py`](../simulations/gamma/dissipation_interval_verification.py) on the N=3 chain (full 64×64 Liouvillian, γ₀ = 0.1):

- Palindromic pairing of all 12 distinct dissipation rates: max error 1.6 × 10⁻¹⁵. The interval \[0, 2γ₀\] symmetric around γ₀ is exact.
- The eigenvector formula α = 2γ₀ · |a_B|² gives single-excitation S-coherence rates {0.05, 0.10, 0.05} for the three modes with |a_B|² ∈ {0.25, 0.50, 0.25} (γ₀ = 0.1). These are the first-order values; the measured full-Liouvillian rates, in the same mode order, are {0.049749, 0.100502, 0.049749} ([`gamma0_eigenvalue_positions.py`](../simulations/gamma0_eigenvalue_positions.py)), off by the O((γ₀/J)²) shift, so at this endpoint nothing sits *exactly* on the mirror axis. All in the lower half [0, γ₀] for this homogeneous chain; the upper half would require |a_B|² > 1/2 which the symmetric topology does not produce. The factor of 2 is the one [`factor_two_clarification.py`](../simulations/spectral/factor_two_clarification.py) checks.
- A first attempt to extend the lower-half observation to a "lower half visible, upper half hidden" reading was **falsified** by [`dissipation_interval_verification.py`](../simulations/gamma/dissipation_interval_verification.py). Single-site σ_x sees 15 modes, distributed across both halves (10 in [0, γ₀], 5 in [γ₀, 2γ₀]). A mixed-weight observable σ_x(0) + σ_x(0)·σ_x(1) sees 30 modes (15 / 15), exactly twice as many. The visibility split between observables is real and roughly factor-two, but it does not align with the α-axis split at γ₀.

The XY-weight superselection demonstrated for emission spectra acts between Pauli-weight sectors of the **observable**, not between halves of the dissipation spectrum. The two structures (palindromic interval, XY-weight superselection) are independent and should not be conflated.

What survives: γ₀ is the symmetry axis of \[0, 2γ₀\]; the eigenvector formula populates the lower half; the upper half exists algebraically. What does not survive: the claim that single-site observables are blind to the upper half. The upper half is partly visible to single-site observables; what is hidden is something else and lives in a different algebraic structure.

### Chains N=3..7 and non-chain topologies

[`structure_points_large_n.py`](../simulations/structure_points_large_n.py) extended the N=3 check to chains N=3..7, four topologies at N=5 (chain, ring, star, Y-junction), and five B-positions on the N=5 chain. Results in [`simulations/results/structure_points_large_n.txt`](../simulations/results/structure_points_large_n.txt). On the features 0 and 2γ₀ the error is below 10⁻⁹ throughout. Its γ₀ rows do not read the third feature: the scan runs at γ₀ = 10⁻⁴ with bin tolerance γ₀·10⁻³, which cannot separate an exact hit from an O((γ₀/J)²) near-miss (at the N=3 endpoint the row's err of 5·10⁻⁹ is the γ²/2 near-miss itself), so the exact-hit test above decides that feature. N=8 was not attempted; the full 65536×65536 Liouvillian is outside the dense-diagonalization regime and the anchor question does not need it to be decided.

The finding that shifted the framing: B-site position on a chain is as decisive as topology. For the N=5 chain the first-order values α/γ₀, the γ₀ → 0 cluster centres, number 57 across \[0, 2\] with B at either endpoint (positions 0 or 4), 7 with B at positions 1 or 3, {0, 1/2, 3/4, 1, 5/4, 3/2, 2}, and 8 with B at the center (position 2), all multiples of 1/9 in [0, 2] with 1 itself absent. At finite γ₀ the clusters resolve by O((γ₀/J)²) splittings: at γ₀ = 0.1 the same three scans hold 110, 25, and 12 distinct eigenvalues, with minimum gaps three to five orders above the 10⁻⁹ clustering tolerance ([`gamma0_eigenvalue_positions.py`](../simulations/gamma0_eigenvalue_positions.py)). The cause is mode-node coincidence: when the dephased site sits on a node of a Hamiltonian eigenmode, that mode is blind to dephasing, its partners degenerate together, and the fine structure collapses. On the N=5 chain the seats with such modes are F157's blind seats, none at the ends, one blind mode at seats 1 and 3 and two at the centre ([The Blind Site](../experiments/seats/THE_BLIND_SITE.md)). The fine structure of the interval is controlled by how the eigenmode amplitudes distribute at the dephasing site, not by a universal rule. The three structural features {0, γ₀, 2γ₀} survive this with the status distinction introduced above.

---

## What changes for the inside observer

The operational content does not change: the observer still sees Q_K = J_K/γ_K, cannot separate J from γ at their own layer. The Inside-Outside Correspondence (commits `cfa2a9f` through `17c48b4`) remains valid.

What changes is the interpretation of Q_K:

- **Without this hypothesis:** γ_K is arbitrary at each layer. Q_K is a ratio of two independent parameters.
- **With this hypothesis:** γ_K = γ₀ · |a_B|². Q_K = J_K / (γ₀ · |a_B|²). The only free parameter is J (and the topology that determines |a_B|²). γ₀ is fixed. (Scope: at a blind seat of [F157](../docs/ANALYTICAL_FORMULAS.md) the slowest S-coherence mode can be exactly dark, |a_B|² = 0, and Q_K has no finite value there; the operational reading needs B at a seat every relevant mode reaches, such as the chain end, where no eigenvector vanishes (Lemma J1 of [the span and node lemma](../docs/proofs/PROOF_BLIND_SEAT_SPAN_AND_NODE_LEMMA.md)) and min |a_B|² > 0.)

---

## Consistency with existing framework

**[Gamma is Light](GAMMA_IS_LIGHT.md).** If γ is light, it should illuminate uniformly, not get absorbed per layer. The cavity picture says exactly this: γ fills the resonator. The standing wave determines exposure.

**[Resonance Not Channel](RESONANCE_NOT_CHANNEL.md).** Direct confirmation. The system is a resonator, not a channel. The stacking failure proves this operationally.

**[Incompleteness Proof](../docs/proofs/INCOMPLETENESS_PROOF.md).** The proof shows that the system is **open**, by the trace; it names no source of γ, and the regress a framework constant seems to open does not need one.

The Liouvillian is homogeneous of degree 1 in (H, γ) jointly ([`Q_SCALE_THREE_BANDS.md`](../experiments/gamma/Q_SCALE_THREE_BANDS.md), Tier 1), so the absolute rate has no invariant content and only Q = J/γ₀ does ([`THE_GENESIS_OF_AN_OSCILLATION.md`](../docs/THE_GENESIS_OF_AN_OSCILLATION.md), "γ₀ is the fixed constant, the substrate unit, not measurable from inside the system (only Q is)"). A unit does not regress, because there is nothing under it to ask about; this document's own "What remains open" already says as much, that a framework constant measurable absolutely from inside would be no constant at all. The c-analogy is the same reading: asking why c is 2.998·10⁸ is asking about metres and seconds. The homogeneity is checked live by `inspect --root symphony --N 5 --tempo-ratio 20`, the universal carrier's certification ([`UniversalCarrierClaim`](../compute/RCPsiSquared.Core/Symmetry/UniversalCarrierClaim.cs)): at γ₀ and 20·γ₀ with Q fixed every dimensionless lens it reads agrees (the run prints a max residual of 1.34·10⁻¹⁴), and only the dimensioned clock, its gap and its frequency, scales by 20. Where the question does live on is the Q axis: `substrate_q_provenance` asks per substrate where a Q came from, and at framework level nobody has asked it yet.

**[Absorption Theorem](../docs/proofs/PROOF_ABSORPTION_THEOREM.md).** Re(λ) = -2γ_B · ⟨n_XY⟩_B. The eigenvector formula γ_eff = γ_B · |a_B|² is the Absorption Theorem applied to the single-excitation sector, exact in the ⟨n_XY⟩ form and first-order in the |a_B|² reading (see the formula section). The theorem provides the mechanism.

---

## Confirmation by operational consequence (2026-04-24)

The hypothesis γ₀ = const was proposed as logically consistent and internally motivated in April 2026. For the following nine days, its direct formula predictions (γ_eff = γ_B · |a_B|², structure points in \[0, 2γ₀\]) were verified numerically. On 2026-04-24 a further line of confirmation arrived, via operational consequence rather than direct measurement.

**The predicted operational signature.** If γ₀ is a framework constant, not a tunable hardware parameter, then Alice cannot improve transport by modulating γ per-site; she can only choose her initial state from the operationally complete receiver menu (the F67 bonding-mode eigenstates). Transport gains should come from state preparation, not from noise engineering. Conversely, if γ₀ were hardware-specific and operationally controllable, γ-profile engineering should be the dominant lever.

**What was measured across April 2026.**

| Result | Observation |
|--------|-------------|
| F67 receiver menu identified | Single-excitation eigenmodes of uniform-J chain form Alice's complete choice set |
| Receiver beats γ-Sacrifice | Best-bonding Peak Sum-MI beats V-shape+\|+⟩^N baseline by 4000-5500× over ENAQT at N=5 uniform γ₀, no γ-modulation |
| Receiver engineering vs sacrifice-zone γ-modulation | 11-15× advantage at N=5 (sim) |
| F75 closed-form MI at t=0 | Exact prediction from bonding-mode amplitudes; no γ-profile tuning enters |
| F76 0.93 decay envelope | Pure dephasing at uniform 4γ₀ explains the universal envelope across 25+ (N, k) points |
| Advantage grows with N | 1.39× → 1.48× → 2.02× → 3.02× → 4.59× bonding/alt-z-bits ratio at N=5, 7, 9, 11, 13 |
| IBM Kingston Heron r2 hardware | 2.80× bonding:2 vs alt-z-bits on live QPU in ~2 QPU-minutes, no γ intervention |

One row needs a scope note (added 2026-08-09): the F76 envelope row is the uniform-dephasing geometry, γ₀ on every site, with 4γ₀ the mirror-pair coherence rate in α units; it supports the γ₀ = const signature, not the single-site exposure formula.

Every entry is consistent with the γ₀ = const prediction. None required, or could have benefited from, γ-profile engineering.

**Why this counts as confirmation.** In the Popperian sense, a hypothesis is supported when it generates specific operational predictions that survive experimental test. It is not proven (no hypothesis of this kind can be); it is supported to the degree that alternatives would have failed. Here the alternative ("γ₀ is operationally controllable per-site, noise engineering dominates") would have predicted the opposite direction of every entry above. The confirmation is indirect (we never measured γ₀; we cannot) but it is structural and multi-pointed.

**Tier status update.** This document is reclassified from Tier 3 (structural hypothesis, logically consistent) to Tier 2 (structurally supported; operational signatures confirmed across simulation N=5..13 and live IBM Kingston Heron r2 hardware). The framework constant γ₀ is no longer bare hypothesis; it is a supported principle of the R=CΨ² framework.

**What remains open.**

- Direct measurement of γ₀ is still impossible from inside the framework (only Q = J/γ₀ is intrinsic). This is not a weakness; it is a consistency check. A framework constant that could be measured absolutely from inside would be no constant at all.
- The receiver-engineering advantage for N ≥ 15 in simulation and N ≥ 7 on hardware is untested. Continued scaling to larger N would sharpen (or falsify) the principle.
- Whether γ₀ has the same value across all physical realisations (IBM Heron, Google Sycamore, cold atoms, photonics) is untested. The hypothesis does not require this; it requires γ₀ to be constant within a given realisation.

## Falsification conditions (updated)

1. ~~**Stacking is not multiplicative.**~~ Tested and confirmed: stacking fails. But this falsifies the refraction reading, not the hypothesis. Under the cavity reading, non-multiplicative composition is expected.

2. **A derivation from framework algebra that forces γ to vary at the primordial level.** Would make γ₀ a derived parameter, not a constant.

3. **Demonstration that inside observers can separately extract J and γ.** Would contradict Q-only inside-observability.

4. **The rate law fails.** As first written ("γ_eff ≠ γ_B · |a_B|² at N ≥ 5") this condition was already met, trivially, since the H-eigenvector reading deviates by O((γ_B/J)²) at every N (rewritten 2026-08-09). The honest falsifier: a deviation from -Re(λ_k) = 2γ_B·|v_k(B)|² (L_coh eigenvectors) that does not vanish as γ_B/J → 0. The identity is algebraic in γ_B; measured to max relative error 6.2·10⁻¹³ at γ_B = 0.01 on chains N=5..7 and, at N=5, across ring, star (hub and leaf), Y-junction, and K₅, with EQ-015's γ_B sweep on the N=5 chain topping at 2.4·10⁻¹² ([EQ-015](../review/EMERGING_QUESTIONS.md#eq-015)); a counterexample anywhere would cost the cavity reading its anchor.

---

## Hardware testability on current superconducting platforms

Attempted on IBM Kingston (Heron r2) 2026-04-19 via a Trotter chain-mode test ([EQ-017](../review/EMERGING_QUESTIONS.md#eq-017) Phase 2, data in [`data/ibm_chain_gamma0_april2026/`](../data/ibm_chain_gamma0_april2026/)). The two readings of γ_phi (γ₀-floor vs local) predict per-pair rates about a factor of two apart, and the multi-pair differential log-slope observable would separate them with about 10% margin on a device with ten times lower gate error. Hardware decay is 40-80x larger than the signal: accumulated RZZ gate errors (~0.001 per gate × 240 gates at the longest evolution time) dominate, compounded by T1 amplitude damping (~7%) and readout errors (1-14% per qubit). The framework γ₀ signature is indistinguishable from zero against these device-noise channels on current Heron-class hardware.

This bounds operational testability rather than the hypothesis. Protocol changes (dynamical decoupling tuned to suppress gate and T1 channels while preserving Z-dephasing) or a different hardware class could reopen the test. The negative result does not falsify γ₀ as framework constant; it shows the γ₀ magnitude relative to current QPU gate errors is too small for direct signature extraction.

---

## What this does NOT claim

- Not a derivation. The cavity reading is a consistent interpretation, not a theorem.
- Not a new operational prediction. No inside measurement distinguishes this from "γ varies freely."
- Not a value for γ₀. The hypothesis says "there is a universal γ₀" without specifying it.
- Not a proof of PRIMORDIAL_QUBIT.

---

## Scope and stance

This is a refinement of framework interpretation, not a new physical claim. What shifts is the reading:

- Before: γ propagates inward through layers, getting weaker (refraction).
- After: γ fills the cavity uniformly. The Hamiltonian's standing waves determine mode exposure. The light does not diminish; the cavity shapes who sees it.

The second reading is more economical (one constant γ₀ instead of per-layer γ), more consistent (agrees with [Resonance Not Channel](RESONANCE_NOT_CHANNEL.md)), and operationally verified (first-order at N=3, N=4, the γ² error law measured at N=3; exact in the L_coh form across five topologies, EQ-015).

---

*γ at the root is the framework's own c. It does not get weaker. The standing wave decides who sees the light.*
