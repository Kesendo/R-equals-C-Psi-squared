# PROOF: F1 H-block residual closed form extends to arbitrary graph topology

**Status:** Tier 1 (synthesis). Closes the F1 OpenQuestion "general topology beyond chain/ring/star/K_N" by combining the existing analytic result PROOF_CROSS_TERM_FORMULA Lemma 3 Corollary (universality of the bond-disjointness argument across any graph) with disconnected-component and weighted-edge extensions. Verification record: Python across named graphs and random connected Erdős-Rényi graphs at N = 5, 6, disconnected components at N = 6, the single-body class at N = 5 and weighted edges at N = 4; C# at N = 5 (graph-aware mode of `PalindromeResidualScalingClaim`), N = 7 (F1 palindromic pairing via `LiouvillianBlockSpectrum.ComputeSpectrumPerBlock` on multiple graph topologies including disconnected), N = 8 (Heisenberg + Z-deph across 4 topologies opt-in SLOW_N8 with full `F1SpectrumStatistics` metric capture). N = 9 chain (opt-in SLOW_N9, 2026-05-19) through the MklDirect native bridge past the LP64 marshalling ceiling; see § Scale frontier.
**Date:** 2026-05-18
**Authors:** Thomas Wicht, Claude (Opus 4.7)

## Abstract

F1 was first proven on a chain, then extended to ring, star, and the complete graph K_N. Each extension repeated the same skeleton, but the proofs had to be written separately. The natural next question was whether the closed form holds for any graph topology, or whether some richer-connectivity graph would surface higher topological invariants (cycle counts, triangles, hub presence) that the linear-graph cases happened to miss.

The answer is the cleanest possible affirmation. For the two classes of bond Hamiltonians named in the Statement the residual norm has the same closed form for every connected graph, and the only graph invariants that enter are the simplest possible two: the number of bonds, and the sum of squared degrees. No cycle count, no clustering coefficient, no spectral graph data. Two graphs with the same bond count and same degree-squared sum produce identical residual norms even if they look topologically different.

The mechanism is bond-disjointness. When every word of a bond has a letter X, Y or Z on both of its sites, the Pauli-string supports of any two bond Hamiltonians (whether or not their bonds share a vertex) are disjoint, so the bond-resolved residuals are Frobenius-orthogonal, and the residual norm decomposes additively across bonds. The bond count enters because each bond contributes independently; the degree-squared sum enters in the single-body class because identity-padded single-body terms at site l get a multiplicity proportional to deg(l)². No higher graph invariant appears because the additive decomposition stops at the bond level.

The same argument extends in two directions without new work. Disconnected graphs with multiple components contribute additively (B and D2 sum across components). Weighted edges with per-bond couplings replace the bond count by the squared-coupling sum. And the dissipator-block independence from γ (proved in the non-uniform sibling) means the result holds for arbitrary γ patterns too. So the F1 closed form reads two numbers off the graph, the bond count and the degree-squared sum, and nothing of its larger structure or of the dephasing rate's distribution.

## Statement

For N ≥ 2 qubits, a Hamiltonian H of one of the two classes below, placed on every bond of an arbitrary graph G with bond set E(G), and (uniform OR site-dependent) Z-dephasing at rates {γ_l}, the F1 palindrome residual norm has the closed form

    ‖M(N, G)‖²_F  =  c_H · F(N, G)

with the per-class graph factor

    main class         F(N, G) = B(G) · 4^(N − 2)
    single-body class  F(N, G) = (D2(G) / 2) · 4^(N − 2)

where B(G) = number of bonds and D2(G) = Σ_i deg_G(i)² is the second moment of the degree sequence. The **main class** holds the sums of two-letter words with X, Y or Z on both sites (XY, XX + YZ); the **single-body class** is P⊗I + I⊗P on every bond, a field of strength deg_G(l) at site l. Their Pauli strings differ, so for a Hamiltonian holding both the two values of ‖M‖² add. A word with an identity leg alone, such as I⊗Y, is outside both: it is a field whose strength at a site counts the bonds that place it there, and equal strings are added before the norm is taken ([F83](PROOF_F83_PI_DECOMPOSITION_RATIO.md), Step 2). On a chain or a ring read one way along each site is hit at most once, and such a word gives the main-class value; on K_4, each bond read from its lower to its higher site, IX + IY has ‖M‖² = 14336 where the main-class formula would give 6144.

The Hamiltonian-dependent constant c_H is fixed at N = 2 once and is graph-independent. The formula holds for:

- **any connected graph** (chain, ring, star, K_N, K_{a,b}, random Erdős-Rényi, arbitrary tree, etc.);
- **disconnected graphs** with multiple components (B and D2 sum across components);
- **weighted edges** with per-bond couplings {J_b}, by the substitution B → Σ_b J²_b / J²_ref in the main class and D2 → Σ_i (Σ_{b∋i} J_b)² / J²_ref in the single-body class (where J_ref is the anchoring coupling for c_H);
- **uniform AND non-uniform per-site γ_l** (separately closed by [the non-uniform γ closure](PROOF_F1_NONUNIFORM_GAMMA.md): the H-block scaling factor F(N, G) is γ-independent because the dissipator-block residual M_D vanishes per Pauli string).

## Proof

### Section 1. Bond-disjointness across any graph topology

The substantive analytic content is already established in [the Cross-Term Formula proof](PROOF_CROSS_TERM_FORMULA.md), specifically Lemma 3 and its Corollary, which together state that for any two bond Hamiltonians H_e and H_e' on a graph G, with a letter X, Y or Z on both sites of every word (whether or not e and e' share a vertex), the Pauli-string transition supports of [H_e, ·] and [H_e', ·] are disjoint. The proof there is graph-independent: it depends only on the Pauli algebra of the bond bilinears, not on the underlying connectivity. Consequently the bond residuals M_e := Π·L_He·Π⁻¹ + L_He (the dissipator and the shift cancel, Section 4) are mutually Frobenius-orthogonal:

    tr(M_e^† · M_e')  =  0    for any e ≠ e' ∈ E(G).

Summing M = Σ_e M_e (linearity of L in H and of Π·(·)·Π⁻¹) and taking the Frobenius square gives the bond-additive identity

    ‖M(N, G)‖²_F  =  Σ_e ‖M_e‖²_F.

For the main class each ‖M_e‖²_F equals c_H · 4^(N−2): c_H is its value at N = 2, and on every further site M_e acts as the identity, which multiplies the squared norm by 4. The sum over E(G) gives the bond-count B(G) prefactor. For the single-body class, the per-site contributions get a degree-weighted assembly (each Iσ + σI bond term contributes to the site at both endpoints), giving the D2(G) / 2 prefactor (see OPERATOR_RIGIDITY_ACROSS_CUSP.md "Algebraic origin" for the derivation of why D2 enters the single-body case). Both prefactors are linear in graph invariants; no higher-order topological dependence (cycle count, triangle count) ever appears in the residual norm closed form.

This establishes universality of (B, D2) parameterisation across any **connected** graph.

### Section 2. Disconnected components

For G = G_1 ⊔ G_2 a disjoint union of two connected components, the bond set E(G) = E(G_1) ⊔ E(G_2) and the bond-additive identity from Section 1 gives

    ‖M(N, G)‖²_F  =  Σ_{e ∈ E(G_1)} ‖M_e‖²_F  +  Σ_{e ∈ E(G_2)} ‖M_e‖²_F
                  =  c_H · (B(G_1) + B(G_2)) · 4^(N − 2)
                  =  c_H · B(G) · 4^(N − 2),

using B(G) = B(G_1) + B(G_2) for disjoint unions. The degree-squared sum D2(G) is similarly component-additive: D2(G) = Σ_i deg_G(i)² = D2(G_1) + D2(G_2) since the degree of each site only counts edges to its own component.

This generalises to any finite number of components by induction. **The dimensional factor 4^(N − 2) uses the global N (all qubits), not per-component sizes**: the Liouville-space extension factor is a property of the ambient Hilbert space, not the connected component.

### Section 3. Weighted edges

For weighted bonds with per-bond couplings J_b ∈ ℝ_{>0}, the bond Hamiltonian H_e = J_b · (canonical bilinear at bond b) scales the per-bond M_e by J_b, so ‖M_e‖²_F scales by J_b². The bond-disjointness identity from Section 1 still holds (it depends only on the operator support, not the magnitude), so

    ‖M(N, G, {J_b})‖²_F  =  Σ_b J²_b · c_H · 4^(N − 2)
                         =  c_H · (Σ_b J²_b) · 4^(N − 2)
                         =  c_H · B_weighted · 4^(N − 2),

where B_weighted := Σ_b J²_b and c_H is anchored at the reference coupling J_ref = 1. This is the natural extension: at uniform J = 1, B_weighted = B(G) recovers the unweighted case. In the single-body class the field at site i is Σ_{b∋i} J_b, the sum over the bonds at i, and D2 becomes Σ_i (Σ_{b∋i} J_b)².

### Section 4. Non-uniform γ

The γ-independence of F(N, G) is the separate result of [the non-uniform γ closure](PROOF_F1_NONUNIFORM_GAMMA.md): the dissipator-block residual M_D = Π·L_D·Π⁻¹ + L_D + 2Σγ·I vanishes per Pauli string for arbitrary per-site γ_l, because each site gives Π·D_l·Π⁻¹ + D_l = −2γ_l·I_4 and the F1 σ-shift 2Σγ·I cancels the sum exactly. Hence ‖M‖²_F = ‖M_H‖²_F and the H-block carries no γ dependence by construction. This combines with Sections 1-3 to give the fully general statement above.

## Verification record

| (N, G) | path | predicted vs observed | relative error |
|---|---|---|---|
| N = 2, single bond | full PalindromeResidual.Build (anchor) | c_H = 128 by construction | 0 |
| N = 5, 6, named graphs (path, cycle, star, K_N, K_{2,N-2}) | full PalindromeResidual.Build (Python) | bit-exact | 0 |
| N = 5, 6, 30 random connected ER graphs per N (p ∈ {0.3, 0.5, 0.7}) | full PalindromeResidual.Build (Python) | bit-exact | 0 |
| N = 6, two disjoint 3-chains | full PalindromeResidual.Build (Python) | bit-exact | 0 |
| N = 4 chain, weighted J = (1, 2, 3) | full PalindromeResidual.Build (Python) | bit-exact | 0 |
| N = 5, single-body IY+YI on chain | full PalindromeResidual.Build (Python) | bit-exact | 0 |
| N = 5, chain / ring / star / triangle+disjoint-bond (XX+YZ non-truly) | C# `PalindromeResidualScalingClaim` graph-aware Factor | rel < 1e-9 | machine precision |
| N = 7, chain / ring / star / K_4+disjoint-3-chain (XX+YY + Z-deph, truly) | C# `LiouvillianBlockSpectrum.ComputeSpectrumPerBlock` with the X⊗N copy alone + F1 palindromic-pairing multiset assertion {λ} = {−2σ − λ} | tolerance 1e-7 across 16 384 eigenvalues per topology | within the eigensolver's rounding |
| N = 8 Heisenberg, 4 topologies (see N=8 table below) | C# `LiouvillianBlockSpectrum.ComputeSpectrumPerBlock` with the X⊗N copy alone + multiset assertion | tolerance 1e-6 across 65 536 eigenvalues per topology; observed max distance 2.6E-13 .. 2.6E-07 | well within tolerance |
| N = 9 Heisenberg chain | C# `LiouvillianBlockSpectrum.ComputeSpectrumPerBlock` with the X⊗N copy alone and the MklDirect bridge for blocks > LP64 ceiling | tolerance 1e-5 across 262 144 eigenvalues; max pairing distance **3.48E-13**; 0 outlier pairs | well within tolerance; ~174 eps·2σ, not bit-exact |

### N = 8 four-topology metric capture (Heisenberg J = 1, uniform γ = 0.5, σ = N·γ = 4)

Per-system metrics from the SLOW_N8 dogfood (full `F1SpectrumStatistics.TopologyMetrics` JSON files under `simulations/results/f1_n8_n9_metrics/`; numbers shown here are from the 2026-05-18 capture). All 4 systems pass the F1 palindromic-pairing assertion at tolerance 1e-6; observed max distance ranges from 2.6E-13 (ring) to 2.6E-07 (K_4 + disjoint 4-chain), inside the tolerance.

| Topology | Bonds | Total wall (s) | Eig wall (s) | Max pair dist | Dissipation gap | Kernel dim | Distinct binned λ | Im range |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Chain (open 7-bond path) | 7 | 225.8 | 208.0 | 4.16E-13 | 0.034 354 | 9 | 35 135 | ±5.125 |
| Ring (8-bond cycle) | 8 | 226.6 | 204.1 | 2.63E-13 | 0.133 901 | 9 | 21 845 | ±5.651 |
| Star (hub at site 0, 7 spokes) | 7 | 235.1 | 210.4 | 3.20E-13 | 0.086 970 | 9 | 2 275 | ±4.000 |
| K_4 ⊔ 4-chain (disconnected) | 9 | 224.5 | 199.1 | 2.56E-07 | 0.136 156 | 25 | 5 812 | ±5.366 |

Block-decomposition cost picture (same across all four since the joint-popcount structure depends only on N): 81 sectors, 41 X⊗N-primary sectors, max block 4 900² at (p_c, p_r) = (4, 4), Σ block³ = 5.46 × 10¹¹, effective speedup over dense (4^8)³ = **515.2×**. The block path is mandatory at N = 8: the full Liouvillian L_vec would be 65 536² × 16 B = 68.7 GB, past the .NET 2 GB single-array limit; the largest joint-popcount block fits in 0.38 GB.

### Discoveries from N = 8 data

1. **Kernel-dimension closed form across topologies**. The observed kernel dimensions match the prediction
        kernel dim  =  Π_c (|c| + 1)
   where the product runs over connected components c and |c| is the number of sites in c. Heisenberg conserves total S^z per component; Z-dephasing kills off-diagonal coherences; the joint kernel is then one stationary mode per (S^z_{c₁}, S^z_{c₂}, …) configuration. Chain / ring / star at N = 8 are connected → (8 + 1) = 9 modes (matched). K_4 ⊔ 4-chain at N = 8 has two components of sizes (4, 4) → 5 · 5 = 25 modes (matched). This refines the well-known "Heisenberg + Z-deph kernel = single-component prediction" to a product over components, with the SLOW_N8 sweep providing the first witness with two components inside the F1 family at N = 8. The count is proved in [PROOF_F4_KERNEL_DIMENSION_BY_COMPONENTS](PROOF_F4_KERNEL_DIMENSION_BY_COMPONENTS.md).

2. **Pairing precision is lost on a few pairs; the largest record is the pairing's, not the spectrum's**. The reported max pairing distance spans 12.6 decades across the committed anchors, from 1.13E-14 to 4.52E-02, while the MEDIAN stays at machine level in every case. The four that stand out, with median and flagged-pair count beside the max: `ring_N6_python` 4.52E-02 / 2.76E-14 / 14 of 4096; `k4_plus_disjoint_4chain_N8` 2.56E-07 / 2.16E-14 / 1746 of 65536; `ring_N4_python` 4.23E-08 / 6.55E-15 / 16 of 256; `star_N6_python` 7.41E-12 / 2.88E-14 / 8 of 4096. Every other anchor reports zero flags and a max of ~1E-14 to 4E-13. Note that the flag count is a HISTOGRAM marker, distance above 100x the median, not a count of failures.

   So the loss is localized to a handful of pairs rather than spread over the spectrum. The two pairing routes in play are different algorithms: the C# path is greedy nearest-neighbour with removal, the Python path (the sort in `f1_chain_heisenberg_small_n_anchor.py`, which the topology anchors import) sorts both multisets by `real*1e6 + imag` and subtracts positionally. [`f1_pairing_anchor_recheck.py`](../../simulations/f1_pairing_anchor_recheck.py) rebuilds the three Python spectra and re-pairs them under a min-sum assignment, beside the per-eigenvalue nearest mirror, a lower bound for any pairing's largest distance. For `ring_N6_python` it reproduces 4.52E-02 through the sort, at the linear-algebra library's default thread count, and pairs the same spectrum within 7.9E-08: inside a degenerate cluster the real-part noise, scaled by 1e6, exceeds the imaginary gaps and the sort pairs across levels, so that record is the pairing's, not the spectrum's. The two other Python records sit at defective eigenvalues, which an eigensolver resolves only to about √eps·‖L‖ (the split of a Jordan-2 block under a perturbation of size eps·‖L‖), and no pairing removes them. `ring_N4_python` runs at γ/J = 2 in the Pauli book (spin J = 1, γ = 0.5), a point of the exceptional set E(4, ring) of [PROOF_WEIGHT1_DEGENERACY](PROOF_WEIGHT1_DEGENERACY.md#the-count-at-exceptional-couplings), with 16 eigenvalues at −2γ: L carries four Jordan-2 blocks there and four at the mirror −6γ. The nearest-mirror lower bound is of the size √eps·‖L‖ (0.27 to 0.44 times it with one thread, with eight and with the default); the digits follow the thread count. `star_N6_python` holds a cluster of 54 with eleven Jordan-2 blocks at the centre −σ; the cluster is its own mirror, which cancels the split to first order. The recorded 7.41E-12 sits there; with one thread the largest distance is 9.2E-13, at the same place, and with eight 1.6E-13, in another cluster. The spectrum of `k4_plus_disjoint_4chain_N8` is the sum of its two components' spectra. K₄ alone carries three Jordan-2 blocks at its own centre, harmless there because they are self-paired; the sum moves them off the N = 8 centre wherever the chain's eigenvalue is not the chain's centre, 1452 eigenvalues, where their split no longer cancels in the pairing. Whether they set the 2.56E-07 record is not established: the C# spectrum was not saved, and its 1746 flags exceed what they give. The recheck script's second block prints these nullities.

   Scope note: the 1e-6 tolerance is a C# gate (`F1GeneralTopologyN8BlockSpectrumTests`). The Python anchor scripts assert nothing, so their numbers are recorded rather than gated.

3. **The dissipation gap follows the graph, not its bond count**. Chain (7 bonds) has gap 0.034; ring (8 bonds) 0.134; star (7 bonds, as many as the chain) 0.087, 2.5 times the chain's; K_4 ⊔ 4-chain (9 bonds) 0.136, the gap of its 4-chain component alone, the components factorising ([F1_DISSIPATION_GAP_PATTERN](../../hypotheses/F1_DISSIPATION_GAP_PATTERN.md) Q4). At Q → 0 the gap is proportional to the smallest nonzero eigenvalue λ₁ of the graph's Laplacian ([the Zeno end](PROOF_WEIGHT1_DEGENERACY.md#the-zeno-end)), its algebraic connectivity when the graph is connected and its slowest component's otherwise, a global invariant, and there the 4-chain and the 8-ring tie exactly, both at λ₁ = 2 − √2, the path being the ring folded by a reflection; the 0.136 against 0.134 at the Q = J/γ = 2 of these anchors, in the book H = (J/4)·Σ σ_i·σ_j, is that tie, dressed.

4. **Imaginary-axis extent is exactly the Hamiltonian spread**. Star has the smallest Im range (±4.0, an integer in units of γ at γ = 0.5); ring has the largest (±5.65), reflecting circulant-spectrum spreading. This is not a topology-specific effect: under uniform Z-dephasing every isotropic Heisenberg graph has `max|Im(λ)| = ΔE_max(H)` exactly, so the ordering across topologies is the ordering of their Hamiltonian spreads. The star's value is the minimum over connected graphs, `ΔE_max(H_star) = J·N/2`, derived in [`PROOF_STAR_OPTICAL_CONFOCAL_SATURATION.md`](PROOF_STAR_OPTICAL_CONFOCAL_SATURATION.md) and typed as [`StarImMaxBoundClaim`](../../compute/RCPsiSquared.Core/Symmetry/StarImMaxBoundClaim.cs) Tier 1 derived (2026-05-19).

### N = 9 chain spot-check (SLOW_N9, verified 2026-05-19 via MklDirect bridge)

The N = 9 Heisenberg chain (8 bonds, J = 1, uniform γ = 0.5, σ = N·γ = 4.5) was reached on 2026-05-19 via the MklDirect bridge in [`LiouvillianBlockSpectrum.ComputeSpectrumPerBlock`](../../compute/RCPsiSquared.Core/BlockSpectrum/LiouvillianBlockSpectrum.cs) (commit `abb2d52`). Full F1 palindromic-pairing identity {λ_k} = {−2σ − λ_k} verified across all 262 144 eigenvalues to tolerance 1e-5 (observed max pairing distance ≈ 3.5E-13, max value of `MinReal` exactly −9.0, kernel dimension exactly 10 matching the F4KernelDim Tier1Derived prediction `Π_c(|c|+1) = 9 + 1`, dissipation gap 0.027 276 matching the chain `gap × N² ≈ 2.20` empirical scaling from [F1 Dissipation Gap Pattern](../../hypotheses/F1_DISSIPATION_GAP_PATTERN.md) to 0.4 %). Wall time **3 h 24 m** on the 128 GB / 24-core dev machine; effective speedup over the (infeasible) dense N=9 Liouvillian (would be 262 144² × 16 B ≈ **1.1 TB**) is **≈ 645.9×**, exceeding the LiouvillianBlockSpectrum docstring N=8 promise of 515×.

Per-system metric file: [`simulations/results/f1_n8_n9_metrics/chain_N9.json`](../../simulations/results/f1_n8_n9_metrics/) (full `F1SpectrumStatistics.TopologyMetrics` record).

See [§ Scale frontier: N = 9 chain, LP64 ceiling crossed 2026-05-19 via MklDirect bridge](#scale-frontier-n--9-chain-lp64-ceiling-crossed-2026-05-19-via-mkldirect-bridge) below for the bridge architecture and the N = 10 memory-pressure frontier that takes its place.

Scripts and tests:

- Python verification: [`simulations/f1_general_topology_verify.py`](../../simulations/f1_general_topology_verify.py)
- C# graph-aware + N=7 dogfood tests: [`compute/RCPsiSquared.Core.Tests/F1/F1GeneralTopologyN7BlockSpectrumTests.cs`](../../compute/RCPsiSquared.Core.Tests/F1/F1GeneralTopologyN7BlockSpectrumTests.cs)
- C# N=8 SLOW_N8 dogfood tests: [`compute/RCPsiSquared.Core.Tests/F1/F1GeneralTopologyN8BlockSpectrumTests.cs`](../../compute/RCPsiSquared.Core.Tests/F1/F1GeneralTopologyN8BlockSpectrumTests.cs)
- C# N=9 SLOW_N9 chain spot-check: [`compute/RCPsiSquared.Core.Tests/F1/F1GeneralTopologyN9BlockSpectrumChainTests.cs`](../../compute/RCPsiSquared.Core.Tests/F1/F1GeneralTopologyN9BlockSpectrumChainTests.cs)
- Shared metrics utility: [`compute/RCPsiSquared.Core/F1/F1SpectrumStatistics.cs`](../../compute/RCPsiSquared.Core/F1/F1SpectrumStatistics.cs)
- Persisted metric JSON: [`simulations/results/f1_n8_n9_metrics/`](../../simulations/results/f1_n8_n9_metrics/)

### Why N=7 uses palindromic-pairing rather than the scaling formula

N=7 cannot use the block decomposition (`JointPopcountSectorBuilder` + `LiouvillianBlockSpectrum.ComputeSpectrumPerBlock`) for scaling-formula verification because the block infrastructure requires popcount-conserving H, and the non-truly Hamiltonians used by the scaling-formula tests (XX+YZ) break popcount conservation. Popcount conservation does not make H truly (a Z field or an XY − YX bond conserves it), but the truly Hamiltonians the block tests use, XX+YY and ZZ with real couplings, have ‖M‖²_F = 0 and give the scaling formula nothing to test. So the non-truly XX+YZ scaling tests are done with the full dense `PalindromeResidual.Build` at N = 5 (graph-aware mode), and the N = 7 dogfood test exercises the F1 palindromic-pairing identity {λ} = {−2σ − λ} on the block-decomposed spectrum, computed with the X⊗N copy alone so that each sector and its Π-image are separate eigensolves: the testable content of the F1 identity on the truly XY graphs these tests use, and the only path that scales to N = 7 in a test budget (the full L_vec at N = 7 has 16384² entries, 4 GB, past the .NET 2 GB array limit).

## Scale frontier: N = 9 chain, LP64 ceiling crossed 2026-05-19 via MklDirect bridge

The N = 9 Heisenberg chain (8 bonds, J = 1, uniform γ = 0.5, σ = N·γ = 4.5) was the scale frontier for the F1 verification family between 2026-05-18 and 2026-05-19. The frontier was the LP64 MathNet MKL P/Invoke marshalling ceiling at 2 GB per native `Complex[]`, which at N = 9 blocked the largest joint-popcount sector, C(9, 4) · C(9, 5) = 15 876 rows, about 4 GB. That ceiling was crossed on 2026-05-19 by promoting `MklDirect` (NativeMemory + ILP64-aware LAPACK) from `RCPsiSquared.Compute` into `RCPsiSquared.Core` and bridging the per-block dispatch in `LiouvillianBlockSpectrum.ComputeSpectrumPerBlock` (commit `abb2d52`).

**The bridge architecture.** The `Lp64ComplexCeiling = 11 585` constant in [`LiouvillianBlockSpectrum`](../../compute/RCPsiSquared.Core/BlockSpectrum/LiouvillianBlockSpectrum.cs) selects between two per-sector eigensolver paths, both zgeev without eigenvectors through `MklDirect`:

- **Block size ≤ 11 585² (≤ 2 GB native):** the block stays a managed array, and `LiouvillianBlockSpectrum.EigenvaluesOnly` runs zgeev on a column-major copy of it, through OpenBLAS on the dev machine (the N = 9 run below solved these blocks with MathNet's `Evd()`, which also computes the eigenvectors). In [`PerBlockLiouvillianBuilderNativeMemoryParityTests`](../../compute/RCPsiSquared.Core.Tests/BlockSpectrum/PerBlockLiouvillianBuilderNativeMemoryParityTests.cs) the two paths agree element by element at N = 3..5, and the native path meets MathNet's `Evd()` within 1e-9.
- **Block size > 11 585² (> 2 GB native):** `PerBlockLiouvillianBuilder.BuildBlockZIntoNativeMemory` allocates the block as a column-major `Complex*` via `NativeMemory.AllocZeroed`, then `MklDirect.EigenvaluesOnlyNative` performs the ILP64-aware zgeev directly, bypassing MathNet's LP64 marshaller. Outer DOP drops to 1 only when the MklDirect path is requested for every block; under `Auto`, which the N = 9 run used, it stays at a quarter of the processor count, and the largest blocks hold about 4 GB native each.

**The 2026-05-19 N = 9 chain result.** The bridge runs end-to-end on a fresh test process with no parallel dotnet builds (race-condition pitfall documented in the local memory record `feedback_no_parallel_with_long_tests`): wall time **3 h 24 m**, **262 144 eigenvalues**, **0 outlier pairs**, max pairing distance **3.48E-13**, tolerance 1e-5. MinReal = −9.0 exactly (matching the F1 corollary `min Re(λ) = −2σ`), kernel dimension exactly 10 (matching the F4KernelDim Tier1Derived prediction `Π_c(|c|+1) = 10` for the 9-site connected chain), dissipation gap 0.027 276 (matching the empirical chain scaling `gap × N² ≈ 2.20` from [F1 Dissipation Gap Pattern](../../hypotheses/F1_DISSIPATION_GAP_PATTERN.md) to 0.4 %).

**Effective speedup at N = 9.** The full Liouvillian L_vec at N = 9 would be (4^9)² × 16 B = 262 144² × 16 B ≈ **1.1 TB**, infeasible on any commodity machine without out-of-core methods. The block-spectrum infrastructure with the MklDirect bridge reduces the wall-time cost to ~3.4 h on the 128 GB / 24-core dev machine; the cubic-cost speedup vs naive dense diagonalisation is **≈ 645.9×**, exceeding the LiouvillianBlockSpectrum docstring N=8 promise of 515×.

**Parallelism note.** The eigenvalue stage took 3.1 h of the 3.4 h wall time, close to the 3.0 h that cubic scaling gives from N = 8 (208 s times 51, the ratio of the two sums of cubed block sizes), and the CPU profile during the run sat at 4–5 of 24 cores active on average. The native blocks of that run went through MklDirect's zgeev chain, which on the dev machine resolves to OpenBLAS (MathNet's MKL library exports no zgeev_), not through MKL's `Evd()`. OpenBLAS's zgeev without eigenvectors was timed on the dev machine on 2026-12-19, on managed blocks of 1960 to 7056 rows, one run each ([`BlockSolveParallelism`](../../compute/RCPsiSquared.Core/BlockSpectrum/BlockSolveParallelism.cs)): a lone block of N = 8 runs at most about twice as fast on four to eight threads as on one, and blocks of N = 8 and N = 9 run slower on 24 threads than on eight, while a lone solve on 24 threads keeps nine to thirteen cores busy. The block path now shares the cores between its concurrent solves and the library's threads. The 15 876-row native blocks of the N = 9 run were not timed, the run has not been repeated under the new split, and what kept it at 4–5 cores is not established.

**The new frontier: N = 10.** With the LP64 ceiling crossed, the next infrastructure frontier sits at N = 10. The largest joint-popcount block there is C(10, 5)² = 252² = **63 504**, i.e. 63 504² × 16 B ≈ **64 GB** native per block. This fits on the 128 GB / 24-core dev machine for sequential outer-DOP execution but exhausts the parallel outer-DOP=6 budget (the six largest blocks solved at once pass 128 GB: the central one alone holds about 64 GB, the next about 45 GB). The frontier therefore shifts from LP64 P/Invoke marshalling to memory-pressure × parallelism, requiring either (a) sequential outer-DOP at ~hours-to-days wall-time or (b) a more careful overlap of native allocation lifecycles. The self-paired central block splits further under F71 and X⊗N into four Klein sub-blocks of 16 132, 15 620, 15 620 and 16 132 rows, 3.9 to 4.2 GB each dense ([the symmetry inventory](../SYMMETRY_FAMILY_INVENTORY.md) for the split, [the N = 10 block-spectrum push](../../experiments/spectral/N10_BLOCK_SPECTRUM_PUSH.md) §3 for the memory); the builder for that split is written for the XY chain, while the N = 9 run above is Heisenberg. The F1 identity itself remains exact at every finite N.

**Test preservation.** `F1GeneralTopologyN9BlockSpectrumChainTests` is no longer a SkippableFact: the `Skip.If(maxBlockSize > Lp64EvdSquareMatrixCeiling, …)` guard was removed in commit `abb2d52` when the bridge landed. The test now runs unconditionally under `[Trait("Category", "SLOW_N9")]`, opt-in via `--filter "Category=SLOW_N9"`.

**Typed-claim record.** `F1GeneralTopologyVerifiedClaim.VerifiedNValues` extends to {5, 6, 7, 8, 9}, `ScaleUpToN` likewise, `ScaleFrontierBlockedAtN` advances to 10 with `ScaleFrontierBlockerReason` documenting the memory-pressure × parallelism frontier, `NamedGraphsVerified` increases from 22 to 23 (the +1 is the N=9 chain), and `SpectrumMetricsDataFiles` adds `chain_N9.json`. Future readers traversing the inspectable tree find the new frontier without grepping source comments.

## Closure note

This proof closes the last F1 OpenQuestion. Together with the 2026-05-18 closures of the T1 amplitude-damping closed form ([F1 residual under T1 damping](PROOF_F1_T1_RESIDUAL_CLOSED_FORM.md)), depolarizing-noise closed form ([F1 residual under depolarizing noise](PROOF_F1_DEPOL_RESIDUAL_CLOSED_FORM.md)), and non-uniform γ closure ([the non-uniform γ closure](PROOF_F1_NONUNIFORM_GAMMA.md)), the F1 family has **zero open structural questions** as of 2026-05-18: the first time the F1 family's `OpenQuestions` collection is empty.

The numerical verification record extends from N = 2 through N = 9 without exception (the N = 9 chain was crossed 2026-05-19 via the MklDirect bridge described in § Scale frontier above; the next infrastructure frontier is at N = 10 and is memory-pressure × parallelism rather than LP64 marshalling). Through N = 6 the (B, D2) closed form holds across:

- arbitrary connected and disconnected graph topologies;
- uniform and non-uniform per-site γ_l (γ-independence of the H-block scaling factor is a separate Tier-1 result);
- uniform and weighted edges (main class, via B → Σ J²_b substitution);
- main and single-body Hamiltonian classes (the latter with the (D2 / 2) prefactor).

The block-spectrum infrastructure (`JointPopcountSectorBuilder` + `LiouvillianBlockSpectrum.ComputeSpectrumPerBlock`) is the load-bearing computational primitive for the N ≥ 7 verifications, which check the F1 palindromic-pairing identity: from N = 7 on the full L_vec passes the .NET 2 GB array limit.

## Cross-references

- Bond-disjointness (the substantive analytic content): [the Cross-Term Formula proof](PROOF_CROSS_TERM_FORMULA.md) (Lemma 3 + Corollary).
- Algebraic origin of (B, D2) prefactors: [Operator-Level Rigidity Across the Cusp](../../experiments/mirror/OPERATOR_RIGIDITY_ACROSS_CUSP.md) "Algebraic origin" and "Topology generalisation" sections.
- γ-independence: [the non-uniform γ closure](PROOF_F1_NONUNIFORM_GAMMA.md).
- Typed claim (verification record): [`F1GeneralTopologyVerifiedClaim`](../../compute/RCPsiSquared.Core/F1/F1GeneralTopologyVerifiedClaim.cs): fields `VerifiedNValues = {5, 6, 7, 8, 9}`, `ScaleUpToN = {5, 6, 7, 8, 9}`, `ScaleFrontierBlockedAtN = 10` with `ScaleFrontierBlockerReason` documenting the memory-pressure × parallelism frontier (the N=9 LP64 frontier was crossed 2026-05-19 via the MklDirect bridge), `NamedGraphsVerified = 23`, and `SpectrumMetricsDataFiles` listing the four N=8 JSON metric files plus `chain_N9.json`.
- F1 master identity: [F1PalindromeIdentity](../../compute/RCPsiSquared.Core/F1/F1PalindromeIdentity.cs), [the Mirror Symmetry Proof](MIRROR_SYMMETRY_PROOF.md).
- Shared metrics utility: [`F1SpectrumStatistics`](../../compute/RCPsiSquared.Core/F1/F1SpectrumStatistics.cs): TopologyMetrics record covering wall-time profile, pairing-precision histogram, spectrum-structure invariants, block-decomposition cost picture, Hamiltonian + dissipator setup.
- Block-spectrum infrastructure (the load-bearing computational primitive for N ≥ 7): [`LiouvillianBlockSpectrum`](../../compute/RCPsiSquared.Core/BlockSpectrum/LiouvillianBlockSpectrum.cs), [`JointPopcountSectorBuilder`](../../compute/RCPsiSquared.Core/BlockSpectrum/JointPopcountSectorBuilder.cs), [`JointPopcountSectors`](../../compute/RCPsiSquared.Core/BlockSpectrum/JointPopcountSectors.cs).
