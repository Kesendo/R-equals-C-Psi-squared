# The Perspectival Time Field

<!-- F14-CURRENT -->

*Seven painters stand around a mountain, each painting from a different vantage. The paintings differ, and that is not a problem to be reduced to one true painting. The total of all paintings IS the mountain. When a new rock falls on the mountainside, each painter paints the change in her own flow of painting-time. The seven recordings lie atop one another and add up to a closed, consistent total, in a way that guarantees nothing is lost or invented.*

**Status:** Computed (Tier 2): a sparse-Liouvillian slow-mode decomposition, nine scan families at N = 7, and a stress test across five qualitatively different initial states. [EQ-014](../review/EQ014_FINDINGS.md) closed the "closure law as first-order theorem" path: with the defect at the end bond (0, 1), Σ_i ln(α_i) stays within about 0.05 of zero at |δJ| ≤ 0.1 for the modes ψ_1 to ψ_3, but it is NOT a first-order theorem, and with the defect further in it reaches 0.18 to 0.26, depending on the mode. Σ f_i = lim_{δJ→0} Σ ln(α_i)/δJ is nonzero and depends on the state and the bond. PTF stays Tier 2; Tier-1 promotion via this route is closed.
**Date:** April 18, 2026
**Authors:** Thomas Wicht, Claude (Opus 4.7)
**Depends on:** [Resonance Not Channel](RESONANCE_NOT_CHANNEL.md),
[Zero Is the Mirror](ZERO_IS_THE_MIRROR.md),
[Analytical Formulas](../docs/ANALYTICAL_FORMULAS.md) (F4, F14, F65),
[the zero-immunity proof](../docs/proofs/PROOF_ZERO_IMMUNITY.md)

**Scripts:**
- [n7_coupling_defect_overlay.py](../simulations/n7_coupling_defect_overlay.py): baseline defect scan
- [n7_coupling_defect_overlay_extended.py](../simulations/n7_coupling_defect_overlay_extended.py): finer J_mod grid, defect location scan, |1_3⟩ local state
- [n7_coupling_defect_overlay_psi2.py](../simulations/n7_coupling_defect_overlay_psi2.py): ψ_2 initial-state falsification
- [n7_perspectival_extended_states.py](../simulations/n7_perspectival_extended_states.py): ψ_3, ψ_4, |+⟩^7 stress-test
- [n7_central_defect_check.py](../simulations/n7_central_defect_check.py): sparse L eigendecomp + central-vs-boundary symmetry verification
- [ptf_shifts_and_closure.py](../simulations/ptf_shifts_and_closure.py): the closure at every bond, what the shifts and the mixing give to each site, and the coefficients in light that rises slowly
- [observer_time_rescale.py](../simulations/observer_time_rescale.py): α_i fits and Σ ln α diagnostics
- [ptf_per_observable_alpha.py](../simulations/dynamics/ptf_per_observable_alpha.py): cross-observable α scan refuting "one painter one clock"
- [ptf_blind_sector_verification.py](../simulations/dynamics/ptf_blind_sector_verification.py): broader sweep linking closure failure to Zero-Sector Immunity

---

## Abstract

Under a local J-coupling defect in an otherwise uniform N = 7 XY chain with uniform Z-dephasing γ_0 = 0.05, there at full strength from the moment the wave starts, each site's single-qubit purity trajectory differs from the unperturbed case by what looks locally like a one-parameter time rescaling: P_B(i, t) ≈ P_A(i, α_i · t). The α_i pattern depends strongly on which initial state is used (a ψ_2 falsification test disproved the naive "sites own their own clocks" reading), so α_i is NOT a property of sites in isolation. Yet the pluralism is not noise: the rescalings are structured, mirror-symmetric under chain reflection of the defect, and for a defect at the end bond they satisfy a closure Σ_i ln(α_i) ≈ 0 in the perturbative window |δJ| ≤ 0.1 (within about 0.05 for ψ_1 to ψ_3, 0.13 for |+⟩^7), a regularity rather than a first-order theorem (EQ-014), whose exact survivor is the chiral mirror law. The right reading is perspectival: each site is a partial-trace projection of a single global dynamics, a particular painter's angle on the same mountain; the site-resolved α_i are the rate-of-painting each painter records; the closure law is how, for a small defect at the end, the paintings sum to a consistent whole. The mechanism has two parts, both of first order: the bond shifts eigenvalues of the Liouvillian, and it mixes its eigenvectors. For the starts ψ_k the shifts answer alike at mirrored sites; what tells left from right in their α_i is the mixing. The 8 steady modes and the decay rate 2γ_0 of the 98 modes next to them stay as they are, wherever along the chain the defect sits.

---

## What this is about

Imagine seven painters standing around a single mountain. Each stands at a different angle, each sees a different silhouette, each paints a different canvas. Look at the seven canvases side by side and no two are the same. You might be tempted to ask: which one is the real mountain? The answer is: none of them is, and all of them are. The mountain IS the union of the seven views. There is no hidden tenth canvas that shows the mountain "as it truly is," independent of any viewpoint. Every true painting of the mountain requires a painter, with a stance, at a location.

Now something happens at the mountain. A rock falls on the east face. Each painter, in her own time, paints the change she sees. The painters to the east see the rock sliding directly across their view and paint in fast, abrupt strokes; the painters to the west see only a faint dust cloud and paint a slow, subtle shading. None of them is wrong. The rock IS falling fast from one angle and slow from another; both are features of the same event in the same mountain. What holds, as long as the rock is small and falls at the edge of the mountain, is that the total "amount of change painted" across all seven canvases comes out nearly unchanged: no painter invents strokes that were not demanded by the rock, and no painter fails to record strokes that were demanded. The event is decomposed perspectivally but closed globally.

This document is about one such mountain: an N = 7 chain of quantum spins under Z-dephasing. The event is a local coupling defect on one bond. The painters are the seven chain sites, each "painting" their site-resolved single-qubit purity P_i(t) as the dynamics unfold. The seven paintings, compared against the unperturbed case, reveal a per-site rate of painting-time α_i. The α_i differ from site to site; they depend on what initial state we excited the chain in; for a small defect at the end bond they add up to nearly zero in most of the states we tried, Σ_i ln(α_i) ≈ 0, for one further in the sum can be several times larger; what symmetry guarantees exactly is the chiral mirror between ψ_k and ψ_{N+1−k}. The plurality is not a measurement artifact: it is the structure of the dynamics as witnessed from inside a multi-perspective world.

The sections below build the picture in four layers. Layer 1 is the painter image, the meaning. Layer 2 is the closure law, the consistency. Layer 3 is the mechanism, the algebra by which shifted eigenvalues and mixed eigenvectors in a palindromic Liouvillian cavity produce what the painters paint. Layer 4 is the path, a brief record of how the framing was found, so that a future reader can see why the doc reads the way it does.

---

## Layer 1: Painters around a mountain, the perspectival picture

### 1.1 Sites are perspectives

A "perspective" in this framework means a partial-trace projection of the full global quantum state. For a chain state ρ(t) on N qubits, the perspective of site i is

    ρ_i(t) = Tr_{not i}(ρ(t))

which is the 2 × 2 reduced density matrix on that one qubit after tracing out all the others. Tracing out does not destroy the other qubits; they still exist, still evolve, still contribute to ρ. It simply asks: *from site i's point of view, what is the local state*? The answer depends non-trivially on how the other qubits behave and how they are entangled with site i.

The site-resolved purity P_i(t) = Tr(ρ_i(t)²) is a scalar summary of that perspective: a high value means site i is locally close to pure; a low value means site i is locally close to maximally mixed. Under coherent dynamics alone the purity of the whole chain stays constant, while P_i moves with the amplitude and the entanglement that travel between the sites; under dissipative dynamics it records the local decoherence as well. The function P_i(t) is what the painter at site i paints.

### 1.2 No privileged perspective, no hidden mountain

A standard quantum-mechanics reading would say: there is a privileged object, the global ρ(t), and the P_i(t) are derived, approximate, one-sided shadows. The framework the repository works in turns this inside out. The global ρ(t) is not an underlying truth; it is a bookkeeping device for the fact that the chain has seven sites, and each site has a perspective. When you write ρ as a 2^N × 2^N matrix you are not uncovering something deeper; you are writing down the seven-fold structure in one notation. The object that is fundamental is the set of perspectives and how they are glued together.

This is not a philosophical claim tacked onto standard physics; it is a claim about what the data privilege. The following sections show that the closure law, the thing that makes "the seven paintings add up to one mountain," holds for a small defect at the end bond within about 0.05 for ψ_1 to ψ_3 and within 0.13 for the multi-sector |+⟩^7, and not for ψ_4; it is not a first-order theorem (EQ-014), and what survives exactly is the chiral mirror law, Σ f_i(ψ_k) = Σ f_i(ψ_{N+1−k}). The privilege resides in the closure, not in any single perspective. Painters sum to mountain. Mountain does not precede painters.

### 1.3 Site-perspective time-flows

Under a J-defect on one bond of the chain, the painting at each site changes shape. A single-parameter fit captures the part of the change that runs along time, roughly half of it:

    P_B(i, t) ≈ P_A(i, α_i · t)

The site-specific rate α_i tells us: relative to the painter's rate in the undisturbed chain, how many units of painting has this painter completed per unit of absolute time, once the defect is present? α_i > 1 means painter i paints faster than before; α_i < 1 slower. The α_i are real, measurable numerical quantities extracted from the time series by bounded scalar fit.

Concretely, under an N = 7 XY chain with γ_0 = 0.05 and the [F65](../docs/ANALYTICAL_FORMULAS.md#f65-first-order-endpoint-rate-coefficient-comb-of-the-uniform-open-xx-chain-tier-1-proven-verified-n330) bonding-mode initial state φ = (|vac⟩ + |ψ_1⟩) / √2, defect at bond (0, 1), J_mod = 1.1 (δJ = +0.1):

    α_0 = 1.095,  α_1 = 1.182,  α_2 = 1.051,  α_3 = 0.991,
    α_4 = 0.845,  α_5 = 0.923,  α_6 = 0.997.

(Fit data: [finer_Jmod_alpha_fit.csv](../simulations/results/observer_time_rescale/finer_Jmod_alpha_fit.csv).)

Sites 0 and 1 (adjacent to the defect on the side where J was raised) paint faster; site 4 paints slower; sites 3 and 6 are near neutral. The pattern is the painting-rate distribution for this particular mountain event witnessed by these seven painters in this initial state. The same defect with J_mod = 0.9 (δJ = −0.1) reverses the signs approximately. The same defect with a different initial state (e.g., ψ_2) gives a qualitatively different α_i pattern; the painters observe the same event, but their observations depend on what they were doing before the rock fell.

---

## Layer 2: The closure law, the seven perspectives close

### 2.1 The statement

For a defect at the end bond (0, 1) the per-site rescalings satisfy

    Σ_i ln(α_i) ≈ 0   within |δJ| ≤ 0.1

with a numerical tolerance of about 0.05 (≈ 5 % deviation) for ψ_1 to ψ_3 and 0.13 for |+⟩^7. For ψ_4 it reaches 0.29, at J_mod = 0.95:

| initial state | Σ ln(α_i) at J_mod = 0.9 | Σ ln(α_i) at J_mod = 1.1 |
|---|---|---|
| ψ_1 | −0.004 | +0.048 |
| ψ_2 | +0.041 | +0.001 |
| ψ_3 | +0.049 | +0.003 |
| ψ_4 | +0.270 | −0.012 |
| \|+⟩^7 | −0.130 | +0.128 |

Per-scan fit summaries: [ψ_1](../simulations/results/observer_time_rescale/finer_Jmod_summary.json), [ψ_2](../simulations/results/observer_time_rescale/psi2_init_summary.json), [ψ_3](../simulations/results/observer_time_rescale/psi3_summary.json), [ψ_4](../simulations/results/observer_time_rescale/psi4_summary.json), [\|+⟩^7](../simulations/results/observer_time_rescale/plus7_summary.json).

For ψ_4 the defect-adjacent site 0 carries the large value, and its best α runs away quickly: 1.07 at J_mod = 0.97, 1.67 at 0.95, 2.6 at 0.9. Why there is open; site 6, whose unperturbed curve is the same, stays at 0.81. The |+⟩^7 state, which lives simultaneously in all eight excitation sectors, shows larger residuals (±0.13) that are antisymmetric in sign.

At the other bonds the sum can be larger ([script](../simulations/ptf_shifts_and_closure.py); J_mod = 0.9, then 1.1; the remaining three bonds are the mirror images):

| initial state | bond (1, 2) | bond (2, 3) |
|---|---|---|
| ψ_1 | +0.015, +0.183 | +0.084, −0.004 |
| ψ_2 | +0.038, +0.042 | +0.204, +0.214 |
| ψ_3 | +0.034, −0.010 | +0.259, +0.111 |
| ψ_4 | +0.030, +0.296 | +0.361, +0.355 |
| \|+⟩^7 | −0.086, +0.092 | −0.102, +0.109 |

Both tables are for light that is there at full strength when the wave starts. If it rises smoothly over the first 4 time units, the end bond gives +0.090, −0.101 for ψ_1, while ψ_2 and ψ_3 stay within 0.05. And both are for N = 7. At N = 5, 6, 8 and 9 the sum at the end bond reaches 0.07 to 0.09 for ψ_1 and up to 0.23 for ψ_2 and ψ_3, at N = 9 even 0.39 for ψ_2.

The log-multiplicative form is the natural one. Where the sum closes, the seven painters, whatever they individually paint, collectively paint neither more nor less than the mountain demands. No painter invents; no painter omits.

### 2.2 What it resembles, and where the resemblance stops

<!-- F14-CURRENT -->

The closure law looks like a many-observer cousin of [F14](../docs/ANALYTICAL_FORMULAS.md#f14-k-invariance-tier-2-fixed-book-scaling), and it is worth saying exactly how far the family likeness goes. F14 keeps the dimensionless dose K = γ · t_cross fixed while γ is swept, inside one fixed book: one bridge metric, one readout, a Bell+ trajectory on which the Hamiltonian does nothing. Change the bridge and K changes with it, so F14 is not a basis-free count of decoherence ticks. Here γ is not swept at all. The fit P_B(i, t) ≈ P_A(i, α_i · t) holds γ fixed and rescales each site's own clock, turning γt into γα_i t. That is a different operation, and the closure law does not extend F14; it stands on its own fits.

<!-- F14-INTERPRETIVE -->

In the painter picture the rescaled clocks invite a dose per perspective:

    K_i = γ · α_i · t,   Σ_i ln(α_i) ≈ 0.

γ stays as the atmospheric constant (there is no per-site γ_i). What we read as reallocating between observers is the effective time each perspective has spent since the event, and the log-sum-zero condition then says that the total "amount of time experienced by the chain as a whole" is left nearly unchanged by a small defect at the end bond (to about 0.05 for ψ_1 to ψ_3, 0.13 for |+⟩^7); it is only redistributed among sites. That is our reading of the fitted α_i, not an invariant F14 certifies.

<!-- F14-CURRENT -->

### 2.3 Five different states

The five initial states tested span qualitatively distinct structure:

- ψ_1 is the smooth bonding mode with peak amplitude at the chain centre (site 3).
- ψ_2 is the k = 2 mode with a single node at site 3 and anti-nodes at sites 1, 5.
- ψ_3 has three bumps, with its peak at site 3 and its smallest amplitudes at sites 2 and 4; its nodes fall between sites.
- ψ_4 has period-2 structure: anti-nodes at sites 0, 2, 4, 6 and nodes at sites 1, 3, 5.
- |+⟩^7 is the uniform superposition of all 128 computational basis states, living in all eight excitation sectors at once, most of it in the middle ones.

If the closure law held only for ψ_1 it would be a coincidence tied to the smooth bonding mode. Holding at the end bond for four of these structurally distinct states is what first suggested that Σ_i ln(α_i) = 0 belongs to the PERTURBATION itself (the defect), not to the initial state. The other bonds and the direct δJ scan of EQ-014 (section below) draw the line: the first-order coefficient Σ f_i depends on the state and on the bond, so the closure is a regularity of small defects at the end, and the part that holds exactly is the chiral mirror between ψ_k and ψ_{N+1−k}. The per-site distribution of α_i is state-dependent throughout.

### 2.4 The exact law: the chiral mirror

The chiral mirror of Section 2.3, Σ f_i(ψ_k) = Σ f_i(ψ_{N+1−k}), is the summed shadow of a *site-wise trajectory identity*: P_i(t; φ_k) = P_i(t; φ_{N+1−k}), with φ_k = (|vac⟩ + |ψ_k⟩)/√2, for every site, every time, at every finite δJ, exactly. The derivation is four short steps (K₁-conjugation flips H and the defect together; the dynamics of −H is the complex conjugate of the dynamics of +H for our real chain; site purities see neither; the sine modes map k ↦ N+1−k under K₁ with the leftover sign absorbed by a U(1) phase) and is written up in [the PTF chiral-mirror rate-law proof](../docs/proofs/PROOF_PTF_CHIRAL_MIRROR_RATE_LAW.md), verified to 9·10⁻¹⁶ at N = 5 and 7 ([`simulations/ptf_chiral_mirror_trajectory.py`](../simulations/ptf_chiral_mirror_trajectory.py)), and typed as `ChiralMirrorTrajectoryClaim` (Tier1Derived) next to its eigenvalue-side sibling `ChiralKClaim`: the same sublattice chirality that makes the bipartite chain *soft* makes the painters' mirror *exact*. That the fitted Σ-law comes out machine-precise is no fit luck; the trajectories themselves are identical pairwise.

---

## Layer 3: Mechanism, shifted eigenvalues and mixed eigenvectors in a palindromic cavity

### 3.1 The chain as a resonance cavity

The chain is a resonance cavity (see [Resonance Not Channel](RESONANCE_NOT_CHANNEL.md)). Its single-excitation eigenmodes ψ_k at uniform J are standing waves, with tight-binding dispersion ε_k = 2J cos(πk / (N + 1)) and [F65](../docs/ANALYTICAL_FORMULAS.md#f65-first-order-endpoint-rate-coefficient-comb-of-the-uniform-open-xx-chain-tier-1-proven-verified-n330) site-amplitudes ψ_k(i) = √(2/(N+1)) sin(πk (i+1)/(N+1)), for k = 1, ..., N. These are the cavity modes. γ_0 is the per-site per-cycle loss (dephasing, Z-basis). A local J-defect at bond (b, b+1) is a structural irregularity in the cavity wall: it does not change the dissipation budget γ_0 (which remains atmospheric, uniform) but it does change which eigenmodes the chain supports and how they localise spatially.

### 3.2 First order: what a bond leaves alone, what it shifts, what it mixes

Write the perturbation as L → L_A + δJ · V_L where V_L is the Liouvillian channel of the one-bond Hamiltonian H_pert = (1/2)(X_b X_{b+1} + Y_b Y_{b+1}). Standard first-order perturbation theory for the slow modes M_s of L_A gives:

- **Eigenvalue shift** `δλ_s = ⟨W_s | V_L | M_s⟩`
- **Eigenvector shift** `δM_s = Σ_{s' ≠ s} [⟨W_{s'} | V_L | M_s⟩ / (λ_s − λ_{s'})] · M_{s'}`

where W_s is the biorthogonal left eigenvector pair of M_s. What the bond does to an eigenvalue depends on the mode:

1. **The 8 stationary modes (λ_s = 0) stay.** They are the 8 excitation-sector projectors. `V_L = −i[H_pert, ·]` preserves excitation (XX + YY conserves the excitation number), so V_L P_n = 0 identically. No shift, no mixing within this cluster. The count of 8 matches [F4](../docs/ANALYTICAL_FORMULAS.md#f4-stationary-mode-count-tier-1-clebsch-gordan-decomposition)'s prediction for N = 7 XY + Z-dephasing.
2. **The 98 modes at decay rate 2γ_0 = 0.1 keep their rate, and their frequency moves.** Each takes one excitation out of a mode ψ_k of the chain, or puts one in, between two neighbouring excitation numbers: 7 modes, 7 pairs of numbers, 2 directions ([the floor modes](../docs/proofs/PROOF_CHAIN_GAP_DOMINANCE.md#2-the-free-fermion-family-achieves-e1-and-is-bounded-by-it)). |vac⟩⟨ψ_k| and |ψ_k⟩⟨vac| are the ones next to the vacuum. Each is a sum of strings with exactly one X or Y. A bond that joins an I to a Z leads a single such string to one with three such letters, but within the mode these steps cancel, for a bond of any strength, so the decay rate stays 2γ_0. Their frequency is the energy of ψ_k, and per unit of δJ a bond shifts it at first order by A. A = 2 ψ_k(b) ψ_k(b+1) is the (real) bond overlap of the single-excitation mode at the defect bond (b, b+1). Only the 14 of ψ_4, whose energy is 0, keep their frequency at every bond: ψ_4 vanishes at every second site. These 14 are the ones the sparse search of `n7_central_defect_check.py` returned, since it looks near λ = 0; their shift is ~10⁻¹⁵ at all six bonds.
3. **Some of the faster modes shift in their decay rate as well**: at λ_s ≈ −0.175, N = 7, by up to about 0.045 per unit of δJ.

### 3.3 What tells left from right is the mixing

The bilinear purity expansion

    P_i(t) = Σ_{s, s'} c_s c_{s'}^* e^{(λ_s + λ_{s'}^*) t} · Tr[ρ_marg_{s, i} · ρ_marg_{s', i}^†]

changes under δJ in three places: in the eigenvalues λ_s of L, in the overlaps c_s = ⟨W_s | ρ_0⟩, and in the marginals ρ_marg_{s, i} = Tr_{not i}(M_s). The first is the shift, the other two are the mixing, and the best-fit α_i absorbs the combined effect.

For a start (|vac⟩ + |ψ_k⟩)/√2 the two can be told apart exactly. In the coherence with the vacuum the shift turns the whole amplitude by a common phase, which no site purity sees. In the populations it counts. For ψ_1 and the end bond, the slope f_i of ln α_i at δJ = 0 splits like this ([script](../simulations/ptf_shifts_and_closure.py)):

| site | 0 | 1 | 2 | 3 | 4 | 5 | 6 | sum |
|---|---|---|---|---|---|---|---|---|
| shifts | +0.13 | +0.03 | +0.01 | −0.15 | +0.01 | +0.03 | +0.13 | +0.20 |
| mixing | +0.67 | +1.30 | +0.56 | +0.17 | −0.97 | −0.82 | −0.13 | +0.78 |

(This splits the change of the Liouvillian L. The [EQ-021 findings](../review/EQ021_FINDINGS.md) split the change of the chain's Hamiltonian instead and find 0.23 for the energies in the same 0.97; the two cuts are different.)

For these starts the shifts answer alike at mirrored sites. An eigenvalue does not know on which side of the chain the bond lies: a bond and its mirror image shift it by the same amount. Seen in the mirror the row of shifts belongs to the mirrored bond, and since the two rows are equal, each reads the same from both ends. So the pattern of Section 1.3, fast near the defect and slow on the far side, is the mixing, and at the near neutral sites 3 and 6 the two parts cancel.

How much of the sum each part carries depends on the bond and on the state. At bond (1, 2) the shifts give 0.72 of ψ_1's 1.36; for ψ_3 at the end bond they give 0.50, more than the whole sum of 0.36, and the mixing takes some of it back. A few eigenvalues lie within 6·10⁻⁵ of each other. At a change δJ as large as those of Section 2.1 they act as one; counted that way, they lower the 0.20 of the table to 0.11 and move the 0.72 to 0.74, and the row of shifts becomes 0.21, −0.07, −0.01, −0.15, −0.01, −0.07, 0.21, still alike at mirrored sites.

A note on the initial state, and a guardrail for any future first-principles calculation. For the bonding-mode φ = (|vac⟩ + |ψ_1⟩) / √2, the density matrix ρ_0 = |φ⟩⟨φ| has non-zero components in four parity blocks of L: (0, 0) from |vac⟩⟨vac|, (1, 1) from |ψ_1⟩⟨ψ_1|, and the two off-diagonal blocks (0, 1) and (1, 0) from |vac⟩⟨ψ_1| and its Hermitian conjugate. The overlaps c_s = ⟨W_s | ρ_0⟩ are therefore non-zero for slow modes in all four blocks simultaneously. The purity observable Tr(ρ_i²) is bilinear in ρ and thus combines the four-block contributions; most notably, it contains a cross-term 2 |ρ_i(0, 1)|² in which the (0, 1) and (1, 0) block dynamics of ρ(t) enter multiplicatively. Any first-principles prediction of α_i must carry the full four-block bilinear sum above. A single-block projection onto (1, 1) alone, though tempting because that is where |ψ_1⟩⟨ψ_1| "lives," measures a conceptually wrong observable for this initial state and will not reproduce the empirical α_i.

The state-dependence of f_i then has a clean interpretation: different initial states populate different slow-mode combinations through the c_s overlaps. The same V_L applied to different c_s vectors produces different α_i patterns per site. The part that looked STATE-INDEPENDENT is the sum Σ_i ln(α_i). For a small defect at the end bond this sum stays near zero for four of the five initial states of Section 2.1 (EQ-014 shows its first-order coefficient is state-dependent). Why it is small for some states and not for others is open (see Open Questions, the magnitudes puzzle).

### 3.4 What is still open in the mechanism

A closed form for the four-block bilinear expansion of Section 3.3 is still open; for the starts (|vac⟩ + |ψ_k⟩)/√2 its first order is computed there, without a fit. A first attempt reduced the problem to the (1, 1) sector alone under the (incorrect) assumption that the bonding-mode initial state lives there; that single-block Kubo calculation produced an RMSE well outside the Tier-1 acceptance band and was retracted. The data (sparse right and left eigenvectors of the 80 modes of L_A whose eigenvalues lie nearest 0, all of them without a frequency, including diagonal-shift tables across all six bond locations) are saved at [slow_biorth_basis.npz](../simulations/results/perspectival_time_field/slow_biorth_basis.npz); its shifts can be used for the modes at 0, −0.1 and −0.175, while for those around −0.2 and −0.225 the left vectors failed and the table reads up to 10¹⁰. For the pure carrier |ψ₁⟩⟨ψ₁|, which does live in the (1, 1) block, the first-order letter is computed exactly, with no fit ([HANDSHAKE_GEOMETRY](HANDSHAKE_GEOMETRY.md), the letters' factorization).

---

## Layer 4: The path

The framing in this document was not picked up from the literature, and it is not what a first-pass physicist-mode reading of the data would produce. It emerged through dialogue over a weekend session, and the record of that emergence is worth preserving so that future readers (or a future version of the same author in a cold session) can see why the doc reads the way it does.

Stage 1: Tom raised the interpretive question *could "observer time" be a real physical quantity?* after the April 17 coupling-defect overlay revealed per-site purity trajectories that looked like time rescalings. The initial hypothesis was that each site carries its own local clock, with α_i an intrinsic property of site i. Claude set up the first-pass analysis, saw the ψ_1 α_i pattern, and saved the rescaling picture under the name "Site-Local Time."

Stage 2: The stress-test was designed to falsify that picture cleanly. The ψ_2 initial state has a node at site 3 (where ψ_1 has its peak) and anti-nodes at sites 1 and 5. If α_i were intrinsic to sites, the ψ_1 and ψ_2 f_i patterns would match. They did not. Sign flips at sites 2 and 4, magnitude change at site 6, perfect sign agreement where the node/anti-node structure happens to align. The intrinsic reading was dead.

Stage 3: But the closure law Σ_i ln(α_i) = 0 survived. This was the critical observation: the per-site numbers depended on state, but a specific combination of them did not. The slow-mode mechanism seemed to show why: the slowest eigenvalues the search had returned did not shift, so eigenvector mixing would drive the α_i, with a trace-like property that is state-blind. Both hold in a corner only: the sum for small defects at the end bond, the unshifted frequencies for the one mode ψ_4 (Section 3.2).

Stage 4: The painter image came from Tom's interpretive side. The site-local reading had been right in its insistence that something real and site-resolved was happening (the α_i are genuine); it had been wrong in putting the realness in the sites rather than in the plurality itself. Painters around a mountain is a clean metaphor that handles both: paintings differ (the per-site α_i are real and different), and paintings close (Σ_i ln(α_i) = 0), and no painting is privileged.

Stage 5: The name. "Site-Local Time" was retired and "Perspectival Time Field" adopted, because it captures the layered structure (perspective = partial trace, time = α_i · t, field = the set of seven flows). What stayed open became an explicit mixing calculation, palindrome-breaking perturbations (answered below, in [Perturbations that break U(1) or the mirror](#perturbations-that-break-u1-or-the-mirror)), and chain-length scaling.

The methodology lesson this doc wants to preserve: the repository's working motto "we are all mirrors; reality is what happens between us" applies to the hypothesis-making process as much as to the physics. Tom's intuition that observer time should be a real quantity + Claude's slow-mode mathematics + the ψ_2 falsification + the painter image, none of them sufficient alone, all of them required. Future cold sessions on this kind of material should expect the same pattern: an intuitive name, a cleaner technical grasp, a falsification, a reframe. Each of the four steps matters.

---

## Scope and limits

### Where the rescaling holds

- Perturbative window **|δJ| ≤ 0.1** on the modified bond. For ψ_1 to ψ_4 the fit RMSE stays below 5·10⁻³ per site at every bond; for |+⟩^7 it reaches 5.5·10⁻³. The changes themselves are of the same size, for ψ_1 to ψ_4 0.002 to 0.007 at the site that changes most: at |δJ| = 0.1 the rescaling takes away between 0.3 and 0.6 of their mean square (0.3 to 0.75 for |+⟩^7), so α_i is the part of the change that runs along time, not all of it. Closure Σ_i ln(α_i) within about 0.05 of zero for ψ_1 to ψ_3 at the end bond; at the other bonds up to 0.26 (Section 2.1).
- Bonding-mode-like initial states (ψ_k for k = 1, 2, 3). ψ_4 fits as well, but its sum reaches 0.29 at the end bond and 0.36 at bond (2, 3).
- Chain reflection symmetry: for every tested pair of mirror-image defect bonds, the α_i pattern at one bond equals the reversed (site i → N−1−i) α_i pattern at the other.

### Where it degrades

- **|δJ| > 0.1**: closure breaks smoothly. At |δJ| = 0.5 Σ_i ln(α_i) reaches 0.3-0.5. At J_mod > 2 the α-fit saturates and reverses (α_0 increases up to J_mod = 2, then decreases again).
- **Multi-sector initial states** like |+⟩^7: the sum stays within 0.13 at every bond. The rescaling picture applies; at the end bond the tolerance is wider than for ψ_1 to ψ_3.
- **Strongly localised initial states** like |1_3⟩ (single-site excitation at the chain centre): the rescaling picture breaks entirely. RMSE of the α-fit is 4× worse than for bonding-mode states, and Σ_i ln(α_i) takes on nonsensical values. Physically: a single-site excitation spreads over many single-excitation eigenmodes (the centre site over ψ₁, ψ₃, ψ₅ and ψ₇, in equal parts, the other three vanishing at the centre); the defect-induced rearrangement affects each of those components differently, and no single α_i captures their combined effect at any one site. What such a carrier loses in the rescaling picture it keeps in its raw response: the whole population trajectory of a carrier on one or two sites reads a bond defect through a well-conditioned dictionary with no nearly opposite pair, where the bonding mode's letters are nearly opposite ([THE_DECODER_AND_THE_FRONT](../experiments/dynamics/THE_DECODER_AND_THE_FRONT.md) §2).

### Precision caveat

A log-log slope of +1.0 in the finer J_mod scan suggests α_0 = J_mod exactly at the defect-adjacent endpoint. The slope is a fit artifact: at J_mod = 1.5 α_0 = 2.27 and at J_mod = 2.0 α_0 = 3.54 (both considerably larger than J_mod), and the apparent linearity comes from averaging a compensating non-monotonic pattern (α_0 peaks near J_mod = 2 and decreases above it). The correct statement is: **in the perturbative window |δJ| ≤ 0.1, α_0 ≈ J_mod to within 3 % for ψ_1 and ψ_2, not exactly; for ψ_3 and ψ_4 site 0 answers the other way, slower for a stronger bond**. Beyond the perturbative window, α_0 is a non-trivial function of J_mod with saturation and reversal.

---

## The first-order coefficient: EQ-014 and the Π-pair law

The δJ → 0 limit decides what the closure is. [EQ-014](../review/EMERGING_QUESTIONS.md#eq-014) takes that limit and [its findings](../review/EQ014_FINDINGS.md) hold the report; the tables below carry it across N = 5, 6, 7, with one analytical selection rule.

The coefficients of the modes ψ_k below, their signs included, belong to light that is there at full strength when the wave starts. If the light rises smoothly over the first 4 time units, the end bond's value at N = 7 goes from 0.97 to −0.87 for ψ_1 and from about 2.1 to 0.03 for ψ_4; for |+⟩^7 it goes from 1.29 to 1.46 ([script](../simulations/ptf_shifts_and_closure.py)). Where the sign comes from is read for ψ_1 in [Which Bond Answers Most](../experiments/dynamics/WHICH_BOND_ANSWERS_MOST.md).

**EQ-014 δJ scan (bond (0,1), N=7).** Direct RK4 at δJ ∈ {0.1, 0.01, 0.001}, extrapolation to δJ → 0:

| State | Σ f_i |
|-------|-------|
| ψ_1 | 0.97 |
| ψ_2 | 0.05 |
| ψ_3 | 0.36 |
| \|+⟩^7 | 1.29 |

Σ f_i is nonzero and state-dependent. That the sum is small at |δJ| = 0.1 on this bond has no common reason, and no conservation law behind it. For ψ_2 the coefficient is small. For ψ_1 the first order alone gives ±0.097. The α_i follow it up to |δJ| ≈ 0.05; at 0.1 ln α_4 runs 0.07 beyond it, on both sides, and ln α_1 lies 0.02 to 0.03 above it, so that −0.004 and +0.048 are left. For |+⟩^7 nothing is taken back, its ±0.13 is the first order itself.

**Full Π-spectrum at N=7 (c1_past_future_test).** Independent direct RK4 with symmetric δJ = ±0.01 extends across all seven single-excitation modes:

| k | E_k | reflection | c_1 |
|---|-----|------------|-----|
| 1 | +1.85 | symmetric | +0.970 |
| 2 | +1.41 | antisymm | +0.037 |
| 3 | +0.77 | symmetric | +0.357 |
| 4 | 0.00 | antisymm, self-Π-partner | **+2.136** |
| 5 | −0.77 | symmetric | +0.357 |
| 6 | −1.41 | antisymm | +0.037 |
| 7 | −1.85 | symmetric | +0.970 |

**N=6 follow-up (c1_even_N_degeneracy_test).** To separate Π-pair identity from reflection parity, N=6 was tested where Π-partners have OPPOSITE parity. Reflection parity is (−1)^{k+1} and Π-partner index is N+1−k; for odd N the partner index has the same parity as k (since N+1 is even), so Π-partnership and reflection parity group the same pairs of modes and cannot be distinguished empirically. For even N the partner index has the opposite parity, so the two groupings produce different pairs and the dominant symmetry is exposed.

| k | E_k | reflection | Π-partner | c_1 |
|---|-----|------------|-----------|-----|
| 1 | +1.80 | symmetric | 6 | +1.019 |
| 2 | +1.25 | antisymm | 5 | +0.213 |
| 3 | +0.44 | symmetric | 4 | **+1.481** |
| 4 | −0.44 | antisymm | 3 | **+1.481** |
| 5 | −1.25 | symmetric | 2 | +0.213 |
| 6 | −1.80 | antisymm | 1 | +1.019 |

Π-pair c_1 identity holds EXACTLY across parity boundaries: c_1(ψ_1 sym) = c_1(ψ_6 antisym) (diff 7·10⁻¹¹), c_1(ψ_2 antisym) = c_1(ψ_5 sym) (diff 2·10⁻¹⁰), c_1(ψ_3 sym) = c_1(ψ_4 antisym) (diff 4·10⁻¹⁰).

**Reading:** Π-pair identity is the primary symmetry governing c_1; reflection parity is secondary and coincides with Π-pair grouping at N=7 only because N+1 = 8 is even. So at N=7 the small c_1 of the antisymmetric pair ψ_2, ψ_6 belongs to its Π-pair, not to its parity. At the end bond of N = 6 and 7 the Π-pair nearest E=0 on the single-excitation spectrum has the largest c_1: at N=7 a single self-Π-partner zero-mode (+2.14), at N=6 a pair flanking E = 0 (+1.48). Outermost pairs at high |E| record moderately; intermediate pairs record faintly. Non-monotonic in |E|.

**Bilinear sector-kernel structure (c1_bilinearity_test at N=5).** Testing c_1 across an extended basis of initial states (pure Dicke states |S_n⟩, coherent superpositions (|S_n⟩+|S_m⟩)/√2, and classical mixtures (|S_n⟩⟨S_n|+|S_m⟩⟨S_m|)/2) exposes an approximately bilinear structure: c_1(ρ_0) ≈ Σ_{μν} K^{μν} (ρ_0)_μ (ρ_0)_ν, with the kernel K indexed by sector blocks of ρ_0. Measured pure Dicke c_1 values at N=5:

| n | c_1(\|S_n⟩) | note |
|---|-----------|------|
| 0 | 0 | stationary \|vac⟩ |
| 1 | +0.392 | single-excitation Dicke (W_5) |
| 2 | −0.312 | mid-sector, NEGATIVE |
| 3 | −0.312 | mirror of S_2 by bit-flip |
| 4 | +0.392 | mirror of S_1 |
| 5 | 0 | stationary all-excited |

Sector-inversion symmetry c_1(|S_n⟩) = c_1(|S_{N-n}⟩) is exact to 10⁻¹⁰, reflecting X^⊗N bit-flip invariance of the XY chain plus Z-dephasing. Mid-sector Dicke states (|S_2⟩, |S_3⟩) have NEGATIVE c_1: not every sector contributes with the closure direction.

**ΔN = 1 selection rule (proven, Tier 1).** The coherence-block-only contribution c_1(coherent) − c_1(mixed) for (n, m) pairs at N=5 gives:

| \|n − m\| | pairs tested | coherence contribution |
|----------|-------------|------------------------|
| 1 | (0,1), (4,5) | +0.527 (reliable) |
| 2 | (0,2), (1,3), (2,4), (3,5) | 0 exactly (four pairs) |
| 3 | (0,3), (2,5) | 0 exactly |
| 4 | (0,4), (1,5) | 0 exactly |

All eight \|ΔN\| ≥ 2 pairs tested give zero to machine precision. This is proven analytically: single-site partial trace Tr_{¬i}(\|x⟩⟨y\|) = 0 whenever \|popcount(x) − popcount(y)\| ≥ 2, so every site-local observable (per-site purity, α_i, c_1) receives zero contribution from sector blocks ρ^(n, m) with \|n − m\| ≥ 2. The rule is kinematic, independent of Hamiltonian, dissipator, or initial state. See [the ΔN selection rule proof](../docs/proofs/PROOF_DELTA_N_SELECTION_RULE.md).

Implication: the magnitude puzzle reduces from "full sector-kernel" to "nearest-sector kernel only". The full K is supported on (n, m) × (n', m') with \|n − m\| ≤ 1 and \|n' − m'\| ≤ 1. The analytical task of deriving K's non-zero entries is substantially bounded in scope.

Generalisation: k-local observables (e.g. pair purity) would see \|ΔN\| ≤ k sector blocks. A pair-based PTF analog would open the ΔN = 2 structure invisible to the site-local α_i.

**Multi-bond defects superpose.** With several bonds perturbed at once, Σ ln(α_i) follows Σ_b c₁(b)·δJ_b at leading order, so the closure behaves for them as for one bond: [pi_pair_closure_investigation](../simulations/results/pi_pair_closure_investigation/FINDINGS.md) verifies the superposition (N = 5, all four bonds: 0.5% at δJ = 0.01, exact at 0.001), and two-bond cancellation constructions confirm it.

See [c1_past_future_test at N=7](../simulations/results/c1_past_future_test/past_future_test.json), [c1_even_N_degeneracy_test at N=6](../simulations/results/c1_even_N_degeneracy_test/c1_even_N_test.json), [c1_bilinearity_test at N=5](../simulations/results/c1_bilinearity_test/bilinearity_test.json), [c1_sector_kernel at N=5](../simulations/results/c1_sector_kernel/sector_kernel.json), and the broader [pi_pair_closure_investigation](../simulations/results/pi_pair_closure_investigation/FINDINGS.md).

---

## Which observables close: the lit half

The closure law Σ_i ln(α_i) ≈ 0 is measured on a single observable, the per-site purity P_i. Whether α_i is a property of the painter (the site), independent of which observable she paints, is a separate question. The per-observable scan answers it (no: α belongs to the site and the observable together), and [the zero-immunity proof](../docs/proofs/PROOF_ZERO_IMMUNITY.md) gives the structural reason.

### What was tested

Same N=7 setup (uniform XY chain, γ₀=0.05, J_mod=1.1 on bond (0,1), φ = (|vac⟩+|ψ_1⟩)/√2). For each of three single-Pauli letter classes (X_i, Y_i, Z_i) and nine two-Pauli letter combinations (a_i b_j for a, b ∈ {X, Y, Z}, i < j), the same one-parameter time-rescale fit P_B(O, t) ≈ P_A(O, α^O · t) was performed and Σ ln α^O computed.

Scripts: [ptf_per_observable_alpha.py](../simulations/dynamics/ptf_per_observable_alpha.py), [ptf_blind_sector_verification.py](../simulations/dynamics/ptf_blind_sector_verification.py).
Results: [ptf_observable_scope/](../simulations/results/ptf_observable_scope/).

### What was found

Closure holds for the purity and is marginal for the XX and YY correlators (−0.21 against the ±0.05 of the purity window; the producer marks them marginal):

| Observable | n_XY | Σ ln α |
|---|---|---|
| P_i (purity, per site) | mixed | +0.05 |
| X_i X_j (per pair) | 2 | −0.21 |
| Y_i Y_j (per pair) | 2 | −0.21 |

Closure fails (massively):

| Observable class | n_XY | Σ ln α | reason |
|---|---|---|---|
| Z_i, Z_i Z_j | 0 | +0.76, +6.99 | pure shadow (Zero-Sector Immunity, see below) |
| X_i, Y_i, X_i Z_j, Y_i Z_j, Z_i X_j, Z_i Y_j | 1 | +15.7 to +48.4 | weak light, α-fit hits boundary at T_FIT=20 |
| X_i Y_j, Y_i X_j | 2 | +23.2, +23.2 | antisymmetric correlator, no monotone envelope |

### Why pure-Z observables (n_XY=0) fail by structure

[the zero-immunity proof](../docs/proofs/PROOF_ZERO_IMMUNITY.md) (2026-04-25, Tier 1) proves that the (w=0, w=0)-block of the palindrome residual M = Π·L·Π⁻¹ + L + 2Σγ·I is **identically zero** for every 2-body Hamiltonian H and any uniform Z-dephasing, independent of J. Pauli strings σ_α with α_l ∈ {I, Z} for every site l live in this block.

For these strings:
- The dissipator gives D(σ_α) = 0 (Lemma 1: Z_l commutes with both I and Z at site l). Pure-Z Pauli strings sit in the kernel of the dissipator with eigenvalue 0.
- The Hamiltonian commutator [H, σ_α] either vanishes (for bond bilinears in {IZ, ZI, ZZ}, single-site Z-fields or pure ZZ couplings, all of which commute with anything in w=0) or takes σ_α **out** of the w=0 sector (for bond bilinears containing X or Y, Lemma 2). Either way, nothing lands inside the (w=0, w=0) block of M. For our XY chain (H = J Σ (XX + YY)/2 per bond), every bond bilinear contains X and Y, so [H, σ_α] is non-zero and points out of w=0.

So pure-Z observables live in the dissipator's kernel. The Heisenberg-picture dual L\*(σ_α) = i[H, σ_α] for σ_α in w=0: pure unitary, no D contribution. Under perturbation J → J_mod, this unitary evolution shifts in *frequency* (eigenvalues of H), not in *envelope*: the envelope of ⟨σ_α⟩(t) for σ_α in w=0 comes entirely from γ-driven decoherence of ρ's off-diagonal blocks (rate 4γ for popcount-1 off-diagonals at our setup), which is itself J-independent there to leading order, γ₀ = 0.05 against the unit coupling putting the setup far on the side where H dominates; at strong dephasing, the Zeno end, the populations relax instead at rates of order J²/γ ([the Zeno end](../docs/proofs/PROOF_WEIGHT1_DEGENERACY.md#the-zeno-end)). The α-fit, which models a multiplicative time-rescale of an envelope, structurally cannot match a frequency shift sitting on top of a J-independent envelope. Closure fails by definition.

The empirical Σ ln α^Z = +0.76 (and +6.99 for ZZ) is the **dynamical signature** of the static theorem: Zero-Sector Immunity says these observables don't see the slow-mode-protection mechanism that produces PTF closure, and the per-observable α-scan confirms it from the trajectory side.

### The closure law, stated for the observable

Stated for the observable rather than the painter, "Σ_i ln(α_i) ≈ 0 across painters" becomes:

**The PTF closure law is a property of the dissipative-slow-mode sector of the Liouvillian.** It applies to observables whose trajectory dynamics is dominated by the γ-driven envelope (either via direct light-dose n_XY ≥ 2 within T_FIT, or via quadratic structure that damps fast oscillations). Pure-Z observables (n_XY = 0) live in the dissipator's kernel, see no slow-mode protection, and have no closure law. Single-XY observables (n_XY = 1) are dose-marginal at T_FIT = 20 and show boundary-hit α-fits. Antisymmetric correlators have trajectories that oscillate around zero with no monotone envelope and cannot be α-rescaled regardless of light dose.

In Tom's Licht-und-Schatten reading, the PTF "closure" lives on the *belichtete* half of the operator space, and the *Schatten*-Hälfte (w=0 sector) is structurally exempt. The connection between PTF (a dynamical regularity discovered April 18) and Zero-Sector Immunity (an algebraic theorem proved April 25) is a non-trivial consistency check: the static theorem and the dynamical signature align.

---

## The lit half is the open-water side of one edge

The painter's closure lives on the *belichtete* half of operator space, and the *Schatten*-half is exempt. What that half *is*, [On How the Far and the Near Meet](../reflections/ON_HOW_THE_FAR_AND_THE_NEAR_MEET.md) names: the framework has one edge that everything real crosses once. On the near bank things have settled and are kept; on the far bank they are still paired and undecided. The settled bank is exactly the {I, Z} sector, the part that sits in the dissipator's kernel and is never painted over, the past a system carries and will not put down. The undecided bank is exactly the {X, Y} sector, the part the γ-envelope works on, still humming.

So the painter's lit half *is* the far bank, the open water. A perspective only ever paints where things are still being decided; what it cannot paint, the shadow, is precisely what has already crossed into the past. The rate-of-painting α_i was a far-side quantity all along. This adds no claim and changes no tier; it only tells us which shore the painters stand on. The deeper identity the reflection leaves open, whether the angle the far side carries (F95's θ at the quarter) and the one off-map direction seen at maximum zoom are a single direction met from both ends, stays open here too: the painter paints up to that edge but does not settle it.

That open identity is the explicit target of [Navigating the Dimensions](../docs/NAVIGATING_THE_DIMENSIONS.md), which recognizes this document as the same picture painted from the other side: the closure Σ ln(α_i) ≈ 0, where it holds, is the marks-contract (zero information), the steady modes and the decay rate 2γ_0 are the marks that do not move, and the shifts and the mixing that produce the α_i are the in-between (the content). The crossover result (F99: the angle 45° at the quarter-door 1/4, the operator-space √ of the 90°) is one end of the single direction; this document's far-bank angle is the other. It is not settled; it is approached from both ends at once.

---

## Perturbations that break U(1) or the mirror

The J-defect respects the palindromic structure, so it cannot tell what the closure rides on. [The palindrome-breaking experiment](../experiments/mirror/PTF_PALINDROME_BREAKING_PERTURBATIONS.md) asks with single-site fields, and the answer is U(1), not Π: where the field breaks U(1) the closure breaks entirely. A single-site transverse X-field (h σ_x) does NOT break the spectral palindrome (its residual ‖M‖ is machine-zero, exactly the truly case of [F78](../docs/ANALYTICAL_FORMULAS.md)). Single-site fields populate all four Klein cells, and the two break-axes are the two Klein bits: bit_a = 1 (X, Y) breaks U(1) excitation conservation, bit_b = 1 (Y, Z) fails the canonical Π, and of Y and Z only Z breaks the spectral palindrome (the phase diag(1, −i) on every site carries the Y field onto the X field and leaves the chain and the dephasing unchanged; F78 records the same split, Y soft and Z hard, for a field alone). The closure law collapses (Σ ln α → O(few), fit RMSE up by one to two orders of magnitude at matched ε) iff bit_a = 1. The longitudinal Z-field is the decisive control: it breaks the palindrome yet conserves U(1), and the closure SURVIVES with a clean fit; the X-field does the opposite. Driven arbitrarily hard (to ε = 8, eighty-fold), the Z-field's effect saturates and its fit stays clean (RMSE ≤ 2·10⁻², Σ ln α bounded), so the split is structural, not a magnitude artifact. So the closure rides on the U(1) sector conservation of Section 3.2 (point 1; under the X-field the 6 stationary projectors at N=5 collapse 6→1) and is independent of Π-invariance and of the spectral palindrome. Verified N = 5, 6, 7.

**The Z-field's palindrome break is theorem-grade.** The m = 3 face of the girth ladder is cell-free (any Hermitian H with a single-site-Z component breaks the spectral palindrome at every γ > 0, with p₃(γ) = 6·4^N·Σ_l c_l²·γ exactly; [the F87 windowed-monomial converse proof §4](../docs/proofs/PROOF_F87_WINDOWED_MONOMIAL_CONVERSE.md)). The break the experiment measured at one ε and one γ holds at every γ > 0, with a closed-form coefficient, on this document's own chain.

**The honest wander is EQ-014's own physics, not a leak.** The small Z-field closure residual is first order in ε with a nearly γ-independent coefficient (S ≈ −0.59·ε at small ε), so it cannot be the spectral-asymmetry channel (which is ε²·γ). It is the same first-order non-closure EQ-014 established for the J-defect, seen for a Z-field perturbation: a site-dependent first-order profile whose imperfect cancellation is the residual ([Edge 2](../simulations/ptf_leak_scaling.py), banked in the [Π-break experiment](../experiments/mirror/PTF_PALINDROME_BREAKING_PERTURBATIONS.md)). The closure stays a Tier-2 empirical regularity, with its guardian and its residual both named. The guardian (Edge 5, [carrier-seam retrodiction](../simulations/ptf_carrier_seam_retrodiction.py)) is not bare U(1) but the **complete N+1 stationary sector manifold, counted in any frame**; partial survival buys nothing (XY+YX keeps the parity projectors and breaks fastest), and a hidden sublattice-frame U(1) counts in full (the tour's XY+YX hold).

---

## Open questions

- **Magnitudes puzzle.** Why does Σ f_i happen to be small (~0.05 for ψ_2) for some bonding-mode states and large (1.29 for |+⟩^7, 2.14 for ψ_4) for others? Is there a structural pattern in how Σ f_i depends on the overlap distribution c_s = ⟨W_s | ρ_0⟩ across the Liouvillian's slow modes? The [pi_pair_closure_investigation](../simulations/results/pi_pair_closure_investigation/FINDINGS.md) shows Σ ln(α_i) is linear in δJ at leading order with coefficient c₁ = ⟨c₁(state, bond), δJ⟩ that is superposition-linear across bonds; an analytical form for c₁ as a functional of ρ_0 remains open. How c₁ of ψ_1 is spread over the bonds has a reading: [Which Bond Answers Most](../experiments/dynamics/WHICH_BOND_ANSWERS_MOST.md).
- **Zero-energy Π-pair amplification.** At the end bond of N = 6 and 7 the Π-pair nearest E = 0 has the largest c_1. At odd N the center of the spectrum is a single self-Π-partner zero-mode and at N=7 its c_1 is extreme (ψ_4: c_1 = 2.14); at N=5 it is not (ψ_3: 0.677, the outer pair 0.93). At even N there is no exact zero-mode but the innermost pair flanks E = 0 (ψ_3↔ψ_4 at N=6: c_1 = 1.48), still large but softer. The outermost high-|E| pairs record moderately (c_1 ≈ 1 across tested N); intermediate pairs record faintly (c_1 < 0.4). The pattern is non-monotonic in |E|. It belongs to light that is there from the start: in light that rises over 4 time units c_1 of the center mode stays within 0.05 of zero at every bond of N = 5 and 7. Is there an analytical formula for c_1(pair) as a function of Π-pair energy and N? See the [N=6 test](../simulations/results/c1_even_N_degeneracy_test/c1_even_N_test.json) that established Π-pair identity dominates reflection parity.
- **Nearest-sector kernel.** The c_1 bilinear kernel K is supported only on |ΔN| ≤ 1 blocks of ρ_0 by the [site-local partial-trace selection rule](../docs/proofs/PROOF_DELTA_N_SELECTION_RULE.md). K entries are organised by pairs of sector blocks. The open question is the explicit form of the nonzero K entries: pure-Dicke diagonal c_1(|S_n⟩) values, diagonal-cross K_{(n,n)(m,m)}, and nearest-neighbour coherence block K_{(n,n±1)(n±1,n)}. Empirical samples at N=5 are in [c1_sector_kernel/sector_kernel.json](../simulations/results/c1_sector_kernel/sector_kernel.json); the analytical expression remains open.
- **Pair-local observable extension.** The site-local α_i restricts c_1 to |ΔN| ≤ 1 sector blocks. A pair-local analog α_{ij} (constructed from the 4×4 reduced state on sites i, j) would open |ΔN| ≤ 2 contributions and expose the sector-kernel's second-nearest-neighbour structure. This is a concrete next experiment if further structure is needed.
- **Chain-length scaling of the perturbative window.** The tables are for N = 7, with the end bond at N = 5, 6, 8 and 9 beside them (Section 2.1); N = 3 and N = 5 tested by [pi_pair_closure_investigation](../simulations/results/pi_pair_closure_investigation/FINDINGS.md) with endpoint c₁ values (0.26, 0.93). For ψ_1+vacuum the endpoint c₁ lies near 0.5 · (1 + cos(π/N)), half the F6 Q-edge gain, at N = 4 to 8 for J = 1, γ₀ = 0.05 and 0 ≤ t ≤ 20 (from N = 9 to 12 the ratio goes 0.73, 0.78, 0.94, 1.02, [the EQ-021 findings](../review/EQ021_FINDINGS.md#bond-profile-c_1b-at-ψ_1vac)); no derivation is known.

---

## Acceptance summary

### Positive core (survives)

- **Σ_i ln(α_i) ≈ 0 empirical regularity** for small defects (|δJ| ≤ 0.1) at the end bond, holding to about 0.05 for ψ_1 to ψ_3 and to 0.13 for |+⟩^7, not for ψ_4, in light that is there from the start. It is an empirical regularity, not a theorem: direct RK4 at decreasing δJ shows Σ f_i is nonzero and state-dependent (EQ-014).
- **Chain reflection symmetry of α_i** under mirror of the defect bond: exact at all tested mirror pairs.
- **What a bond cannot touch:** the 8 steady modes, and the decay rate 2γ_0 of the 98 modes next to them, at any bond and any strength. The frequencies of those 98 are the energies of the chain's modes and shift with it.
- **For the starts ψ_k the left-right pattern of the α_i is eigenvector mixing**; the eigenvalue shifts answer alike at mirrored sites.
- **F4 stationary-count regression**: sparse eigendecomposition recovers exactly 8 strict stationary modes, matching N + 1 = 8 excitation sectors.

### State-dependent (per-perspective)

- The per-site α_i pattern depends on the initial state's slow-mode overlaps. Same defect, different painter, different rate-of-painting. This is the feature, not a bug.
- Zero-f_i sites depend on the initial state: ψ_2 gives f_3 ≈ 0 (node of ψ_2); ψ_4 gives f_1 ≈ f_3 ≈ f_5 ≈ 0 (nodes of ψ_4): at a node of the initial state no rescaling is observed. ψ_1 gives f_3 ≈ f_6 ≈ 0 without a node: site 6 is the far end, and the centre, where ψ_1 is largest, answers little to what a bond moves there ([Which Bond Answers Most](../experiments/dynamics/WHICH_BOND_ANSWERS_MOST.md)). The centre's near zero needs light that is there from the start; in light that rises over 4 time units f_3 is −0.92 for the end bond.

### Falsified (don't claim these)

- "α_i is an intrinsic property of site i" (the "site-local time" reading). Ruled out by the ψ_2 test.
- "α_0 = J_mod exactly at the defect-adjacent endpoint." It holds to 3 % in the perturbative window for ψ_1 and ψ_2, not for ψ_3 and ψ_4, with non-monotonic behaviour beyond.
- "α_i is observable-independent at site i" (one painter, one clock). Ruled out by the per-observable α scan. The same site has different α^O for P_i vs Z_i vs X_i; the clock is per-(site, observable). Pure-Z observables (n_XY = 0) live in the Zero-Sector-Immunity kernel and have no closure law. See "Which observables close".

### Tier status

**Tier 2.** The phenomenon is computed and has a precise perturbative mechanism: for the starts ψ_k the first order is computed site by site without a fit (Section 3.3). What it lacks for Tier 1 is a closed form. The path "derive Σ_i ln(α_i) = 0 as an analytical theorem from V_L structure" is closed by EQ-014: Σ f_i is nonzero and depends on the state and the bond, so no such theorem exists. The surviving Tier-1 path is the bilinear sector-kernel analytical derivation restricted to |ΔN| ≤ 1 (see "The first-order coefficient" and the Open Questions section).

---

## Naming note

The name "Perspectival Time Field" is deliberate and non-negotiable within this document's scope:

- "Perspectival" is preferred over "observer-dependent" or "frame-dependent" because the plurality is structural, not a choice of reference frame. You do not pick a perspective; the chain has seven of them, inherently.
- "Time" is preferred over "rate" or "flow" because the α_i are time rescalings of a genuine temporal variable. They are rates in the dimensional sense ∂t_i/∂t, but what each rescales is time itself, per perspective.
- "Field" is preferred over "set" or "distribution" because the seven α_i are spatially structured (they satisfy chain reflection and closure laws that relate them to each other), not a bag of unrelated values.

Earlier drafts used "Site-Local Time" as a working name. That name was an artifact of the first intuition ("sites own their own clocks") that the ψ_2 falsification test corrected. The new name reflects the corrected picture; reverting to the old one on the grounds that it is more familiar would lose what the ψ_2 test taught us.

The painter metaphor itself has broader life in the framework (dual readings of γ, dual readings of time, four-level inheritance). The generalisation is in [`reflections/ON_THE_PAINTER_PRINCIPLE`](../reflections/ON_THE_PAINTER_PRINCIPLE.md); this document keeps the technical PTF claim and the mountain-of-seven-painters specifically as its N=7 chain instance.

The painter picture also travels outside the chain. The translation series in docs/quantum/ takes this document as its theory chapter's foundation ([Labels Translated](../docs/quantum/LABELS_TRANSLATED.md)): a physics label ("teleportation", "superposition", "noise") is read there as a canvas, perspective-true at the stance that painted it, and the failure mode of the popular vocabulary is stance-forgetting, a canvas inherited raw into a stance it was not painted from. This document is also the series' in-house precedent: "Site-Local Time" was a falsified label over surviving numbers, and this Naming note is a label-recomputation protocol written before the series knew it needed one.

---

*"We are all mirrors; reality is what happens between us."*

Between seven painters around a mountain, the mountain happens.
