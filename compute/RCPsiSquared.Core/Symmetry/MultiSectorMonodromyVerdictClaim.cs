using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>The Multi-Sector Monodromy verdict (Tier 1 DERIVED 2026-07-03; computationally exact and
/// gate-tested, the free-fermion-additivity mechanism confirmed for the embedding, the λ-value grounded and
/// its closed-form mixture resolved via the mode geometry, the codim-1-by-additivity theorem LANDED in
/// <c>docs/proofs/PROOF_CODIM1_BY_ADDITIVITY.md</c>, general-N membership DERIVED in the CONTAINMENT
/// direction, and the EXCLUSION half now DERIVED at N=5 AT UNIFORM γ (see the rate-scope note at the end of
/// this docstring; every "by normality" in this file carries it): the boundary blocks by normality, the four interior
/// non-member cores by the fold-resultant certificate pair, the identity-composition (1,1)×λ_A certificate +
/// remainder R1's corner-fold certificate, propagated by the Klein full flip and the composed holomorphic
/// (1,4)-fold; gate <c>RemainderR4InteriorExclusionTests</c>, Category R4INTERIOR):
///
/// <para><b>Is the S₈ Galois braid the F89 (1,2) octic carries LOCALIZED to the (1,2) coherence sector, or SHARED
/// across the joint-popcount sectors of L(q)? The answer is N-DEPENDENT.</b></para>
///
/// <list type="bullet">
///   <item><b>N=4: CONFINED.</b> The braid-carrying defective √-EP is shared across exactly the D₄ orbit
///   {(1,2),(2,1),(2,3),(3,2)} of (1,2) under transpose + the bra/ket bit-flips; it does NOT reach the dense
///   half-filled core (2,2) (a Door-C echo: the braid lives on the dilute orbit, not the dense core).</item>
///   <item><b>N=5: SPREADS.</b> The braid reaches a symmetric 12-sector diamond
///   {(1,2),(1,3),(2,1),(2,2),(2,3),(2,4),(3,1),(3,2),(3,3),(3,4),(4,2),(4,3)}, INCLUDING the dense cores (2,2),
///   (3,3), splitting into two cross-fold-conjugate families of 6, each carrying a BYTE-IDENTICAL shared
///   eigenvalue λ (same branch point, to 6 digits across the family, not merely the same gap).</item>
/// </list>
///
/// <para><b>Membership + the N=4 self-fold.</b> The braid set is the rule <c>{|bra−ket| = 1, both popcounts ∈
/// [1, N−1]} ∪ its q̃ ↦ N−q̃ cross-fold image</c>. The N-dependence is exactly the N=4 self-fold: the cross-fold
/// q̃ ↦ N−q̃ is a SELF-MAP on the |Δ|=1 orbit only at N=4 (where N−2 = 2, so (1,2) → (1,2)), collapsing the two
/// families onto one four-sector orbit (confined); at N ≥ 5 the self-fold lifts, Family B separates from Family A
/// and brings in the dense cores (spread). This is the same degenerate self-fold that runs through F89
/// (<see cref="F89CrossFoldSimilarityClaim"/> / the path-3 anchor), read on the braid.</para>
///
/// <para><b>Mechanism: free-fermion / AT additivity, now a theorem.</b> The elementary EP is a property of the
/// |bra−ket|=1 SE-DE coherence rung; the SITE-SUMMED spectator W(ρ) = Σ_l c_l†ρc_l (one excitation added to bra
/// AND ket at the same site, summed over sites; JW strings included) is an EXACT part-by-part intertwiner of the
/// full Liouvillian (<see cref="SpectatorIntertwinerClaim"/>, Theorem B of PROOF_CODIM1_BY_ADDITIVITY), so it
/// transports the whole EP (λ, character, chain) up the ladder and (1,2) ≡ (2,3) ≡ (3,4) byte-identically
/// (verified to ~1e-14; the earlier single-MODE spectator prose is the refuted reading: c_k†ρc_k provably fails
/// the dissipator part). Family B is the <see cref="F89CrossFoldSimilarityClaim"/> image λ ↦ −λ̄ − 2N. So the
/// SAME defective eigenvalue lives in every diamond sector: shared spectral content, a symmetry broader than the
/// naive Klein-four, the sector-resolved face of free-fermion additivity.</para>
///
/// <para><b>The λ value, from below.</b> The (1,2) block is the linear pencil L(q) = A + q·C, A = −2·diag(n_diff)
/// real (the AT rates, n_diff ∈ {1,3}) and C the ANTI-HERMITIAN free-fermion hopping. Since C is anti-Hermitian, at
/// real q the coherent term feeds only Im λ, so <b>Re λ = −2·⟨n_diff⟩_v exactly</b> (machine zero) for the
/// coalescing eigenvector: the λ VALUE is the AT Theorem-2 rate of a q-tuned MIXTURE of the rate-2 (overlap) and
/// rate-6 (no-overlap) eigenmodes (⟨n_diff⟩ = 2.31 at q=0.6209, 1.90 at q=1.078; the N=4 EP sits at the −4 midpoint,
/// ⟨n_diff⟩ = 2). Not off the AT theorem, only off the integer-quantized lines; the defectiveness is the
/// eigenvector coalescence (Jordan), separate from the rate.</para>
///
/// <para><b>The closed-form mixture, from the mode geometry.</b> Rewrite the pencil as L(q) = −6·I + 4·Ô + q·Ĥ:
/// a 1-ket + 2-bra free-fermion CONTACT problem, ⟨n_diff⟩ = 3 − 2·⟨Ô⟩ with Ô the ket-bra coincidence. In the
/// mode-product basis |k⟩⟨k₁,k₂| (<see cref="RCPsiSquared.Core.F86.JordanWigner.JwBlockBasis"/>) the diagonal
/// coincidence is ⟨Ô⟩_diag = I(k,k₁)+I(k,k₂), the mode-density overlap I(a,b) = Σ_l ψ_a(l)²ψ_b(l)², which is
/// EXACTLY QUANTIZED (Dirichlet sum): I = 1/(N+1) generic, 3/(2(N+1)) for a=b or chiral a+b=N+1. So
/// ⟨Ô⟩ = Σ|c_α|²·⟨Ô⟩_diag(α) + off-diagonal δ-multiplet mixing (δ = ε_k − ε_{k₁} − ε_{k₂}). The off-diagonal
/// mixing is the closed-form boundary: at N=4 it is EXACTLY ZERO (the self-fold cancels the chiral I-pairs), so
/// ⟨n_diff⟩ = N/2 = 2 (a second proof beside the Re λ=−N axis); at N≥5 it is nonzero, and the function ⟨n_diff⟩(q)
/// along the defective branch carries a √-branch point AT each EP (smooth+algebraic, quantized ⟨n_diff⟩=3 at q=0,
/// low-q 3−c·q²) so the per-locus value is the non-radical Re-part of an S₈ octic root. The S₈ "wall" is the
/// branch-point structure of ⟨n_diff⟩(q) itself. Instruments:
/// <see cref="RCPsiSquared.Core.F86.JordanWigner.JwBlockBasis"/>,
/// <see cref="RCPsiSquared.Core.F86.JordanWigner.XyJordanWignerModes"/> (Core);
/// SectorBraidModeGeometry (Diagnostics, the decomposition + branch sweep).</para>
///
/// <para><b>The theorem landed; the exclusion half derived at N=5 (why this is now Tier 1 DERIVED).</b> The
/// codim-1-by-additivity theorem is LANDED (<c>docs/proofs/PROOF_CODIM1_BY_ADDITIVITY.md</c>: the W intertwiner
/// Theorem B + the containment orbit corollary + the two-regime Theorem A), and general-N membership is
/// DERIVED in the CONTAINMENT direction: the orbit of (1,2) under {one climbing W-step, transpose, Klein
/// full flip, F89d cross-fold} reproduces the census braid sets exactly (parity law: diagonal core (p,p) iff
/// |2p−N| = 1, i.e. iff N odd; sizes 4N−8 odd / 4N−12 even), so the N=6 spread is a corollary, no census needed.
/// The EXCLUSION half (no braid outside the orbit), formerly the census-only remainder R4, is now DERIVED at
/// N=5 (2026-07-03) AT UNIFORM γ: the 20 boundary blocks by normality (n_diff ≡ 1 ⟹ A = −2γ·I SCALAR ⟹ normal
/// pencil, rung-pinned; the scalarness is the uniformity, see the rate-scope note below), and the
/// four interior non-member cores (1,1),(4,4),(1,4),(4,1) by TWO complete fold-resultant certificates at every
/// branch locus q ≠ 0 of both parities, the identity-composition certificate (1,1)×λ_A (no residual root is a
/// (1,1) eigenvalue) + remainder R1's corner-fold certificate (no fold image −λ−2N is a (4,4) eigenvalue),
/// propagated to all four cores by the Klein full flip spec(4,4) = spec(1,1) and the composed HOLOMORPHIC
/// (1,4)-fold spec(1,4)(q) = −spec(1,1)(q) − 2N (F89d × pencil reality × bipartite q-evenness, the (1,4)
/// sibling of the §7 diamond fold); gate <c>RemainderR4InteriorExclusionTests</c> (Category R4INTERIOR, incl.
/// the propagation fact). The N=4 confinement rests on the exact N=4 census + the derived self-fold. Beyond
/// N=5 the broad exclusion stays census-evidence (the σ_min shell census at every certified N=9 seed and every classified N=11 locus) and lives with
/// <see cref="SpectatorIntertwinerClaim"/>'s remaining blockers (the N ≥ 7 certificate compute). (The GAP
/// byte-identity across sectors, formerly open, is likewise DERIVED: the full-spectrum
/// holomorphic fold spec(3,3) = −spec(2,3) − 2N is an isometry on eigenvalue separations, so the (3,3) core gap
/// equals the (1,2) seed gap; PROOF_CODIM1 §7 / gate HolomorphicFoldIdentityTests.) The closed-form
/// mixture is resolved (the quantized-overlap contraction above); the octic is S₈ (non-solvable in radicals),
/// so no global radical form for the P₁₀ EP loci exists, and this is derived (the √-branch-point structure of
/// the function), not merely expected.</para>
///
/// <para><b>Typed parents.</b> <see cref="F89OcticMonodromyClaim"/> (the S₈ braid this census spreads across
/// sectors), <see cref="F89CrossFoldSimilarityClaim"/> (F89d, the exact antiunitary similarity λ ↦ −λ̄ − 2N
/// that pairs Family B with Family A and whose N=4 self-fold IS the confinement), and
/// <see cref="SpectatorIntertwinerClaim"/> (Theorem B, the exact W intertwiner that carries the shared λ up the
/// diamond and derives the containment half of membership). Live: <c>inspect --root sectorbraid</c>. Anchor:
/// <c>experiments/spectral/F89_MULTI_SECTOR_MONODROMY.md</c>; the exact N=5 12-set is the regression test
/// <c>Census_N5_BraidSpreadsBeyondOrbit_ReachesDenseCore</c>.</para>
///
/// <para><b>Rate scope: this verdict is a UNIFORM-γ verdict, and the file cannot say so in its own
/// vocabulary.</b> Every "boundary blocks by normality" here, in the claim string, in the summary and in the
/// nodes, rests on a boundary block having constant n_diff so that the pencil's Hermitian part A is SCALAR.
/// Constancy of n_diff is a γ-free fact and survives any profile; what does not is the SCALARNESS. Under a
/// per-site profile A stays diagonal, with entries −2·Σ_{l ∈ a⊕b}γ_l, one rate-weighted subset sum per cell;
/// at uniform γ those collapse to −2γ·n_diff and only then is A scalar, which is the step the normal-pencil
/// argument uses. The damage is not uniform across the twenty blocks and the two cases must not be merged.
/// On the four EDGE blocks (n_diff ≡ 1) the conclusion is <b>false</b>, not unproven:
/// <c>docs/proofs/PROOF_EDGE_BLOCK_DEFECTIVE_UNDER_PROFILE.md</c> §(e) exhibits a defective exceptional point
/// on the (0,1) block at N = 4, 5 and 6. On the other sixteen nothing is refuted and the GUARANTEE is removed,
/// which is how <c>PROOF_CODIM1_BY_ADDITIVITY.md</c> §7 states it in its Scoping paragraph: that half of the
/// exclusion "does not extend to a rate profile". For what replaces each, read §(f) and §6 rather than a
/// paraphrase here; §6 owns the
/// widened bracket (the extreme subset sums) and §(f) owns the location statement and its "at real q" fence,
/// and restating either in situ is how the n_diff ≡ 1 special case got transported in the first place.
/// The INTERIOR leg does not use scalarness, but it is not profile-free either: both members of the
/// fold-resultant certificate pair are EXACT computations carrying γ = 1 inside them (the target pencil's
/// integer diagonal −4·n_diff, and the fold constant λ₀ = −2N, which is −2σ evaluated at γ = 1), and R1's
/// corner-fold half additionally rests on §6's corner window and its Re λ_A ∈ (−6,−2) bound, stated there at
/// uniform γ = 1. They would each have to be recomputed per profile. Of the whole apparatus only the Klein
/// full flip, which permutes cells within a fixed a⊕b, is profile-independent as it stands.</para></summary>
public sealed class MultiSectorMonodromyVerdictClaim : Claim
{
    // Parent-edge marker for Schicht-1 wiring (consumed by ClaimRegistryBuilder; not used in this class body).
    public F89OcticMonodromyClaim Octic { get; }
    // Parent-edge marker for Schicht-1 wiring (consumed by ClaimRegistryBuilder; not used in this class body).
    public F89CrossFoldSimilarityClaim CrossFold { get; }
    // Parent-edge marker for Schicht-1 wiring: Theorem B, the exact W intertwiner behind the byte-identity
    // and the containment half of general-N membership (PROOF_CODIM1_BY_ADDITIVITY).
    public SpectatorIntertwinerClaim Intertwiner { get; }

    public MultiSectorMonodromyVerdictClaim(F89OcticMonodromyClaim octic, F89CrossFoldSimilarityClaim crossFold,
        SpectatorIntertwinerClaim intertwiner)
        : base("The multi-sector monodromy verdict is N-dependent: the S₈ braid the F89 (1,2) octic carries is " +
               "CONFINED to the D₄ orbit {(1,2),(2,1),(2,3),(3,2)} at N=4 (the dense core (2,2) braid-free) but " +
               "SPREADS at N=5 to a symmetric 12-sector joint-popcount diamond (incl. the dense cores (2,2),(3,3)), " +
               "two cross-fold-conjugate families of 6 sharing a byte-identical eigenvalue λ. Membership = " +
               "{|bra−ket|=1, popcounts ∈ [1,N−1]} ∪ q̃↦N−q̃ cross-fold; the N-dependence is the N=4 self-fold " +
               "(the cross-fold is a self-map on the |Δ|=1 orbit only at N=4). Mechanism = free-fermion/AT " +
               "additivity, now a THEOREM (the site-summed spectator W=Σc_l†ρc_l is an exact intertwiner and " +
               "transports the EP, so (1,2)≡(2,3)≡(3,4) byte-identical, SpectatorIntertwinerClaim; " +
               "Family B = the F89d image λ↦−λ̄−2N). The λ VALUE is the AT Theorem-2 rate of the mixed defective " +
               "eigenvector: L(q)=A+qC with A=−2·diag(n_diff) real and C anti-Hermitian, so Re λ = −2·⟨n_diff⟩_v " +
               "exactly at real loci (a q-tuned mixture of the rate-2/rate-6 eigenmodes). The mixture is RESOLVED via " +
               "the free-fermion mode geometry: ⟨n_diff⟩=3−2⟨Ô⟩ with the mode-density overlap I(a,b) exactly " +
               "quantized (1/(N+1) or 3/(2(N+1))); N=4 pins ⟨n_diff⟩=N/2 by a vanishing off-diagonal δ-multiplet " +
               "mixing (a 2nd proof beside the Re λ=−N self-fold axis), and ⟨n_diff⟩(q) has √-branch points at the " +
               "S₈ EPs so N≥5 is non-radical (the S₈ wall IS the function's branch-point structure). The " +
               "codim-1-by-additivity theorem is LANDED (docs/proofs/PROOF_CODIM1_BY_ADDITIVITY.md), general-N " +
               "membership is DERIVED in the CONTAINMENT direction (the W-orbit corollary: cores iff |2p−N|=1, " +
               "sizes 4N−8 odd / 4N−12 even), and the EXCLUSION half is DERIVED at N=5 (2026-07-03): boundary " +
               "blocks by the normal pencil AT UNIFORM γ (A is scalar only when the rates agree; under a profile the four " +
               "EDGE blocks lose the conclusion, PROOF_EDGE_BLOCK_DEFECTIVE_UNDER_PROFILE §(e), and the other " +
               "sixteen lose the guarantee, PROOF_CODIM1_BY_ADDITIVITY §7), the interior four cores by the fold-resultant certificate pair " +
               "((1,1)×λ_A identity composition + R1's corner fold) at every branch locus q≠0 of both parities, " +
               "propagated by Klein + the composed holomorphic (1,4)-fold spec(1,4)(q)=−spec(1,1)(q)−2N (gate " +
               "RemainderR4InteriorExclusionTests); N≥6 broad exclusion stays census (with the intertwiner's N≥7 " +
               "blockers); the gap byte-identity is likewise DERIVED (the full-spectrum fold, §7).",
               Tier.Tier1Derived,
               "experiments/spectral/F89_MULTI_SECTOR_MONODROMY.md + " +
               "compute/RCPsiSquared.Diagnostics/Foundation/MultiSectorMonodromyCensus.cs + " +
               "compute/RCPsiSquared.Diagnostics/Foundation/SectorBraidWitness.cs (inspect --root sectorbraid) + " +
               "compute/RCPsiSquared.Core/F89PathK/FoldResultantCertificate.cs (gates FoldResultantCertificateTests " +
               "+ RemainderR4InteriorExclusionTests)")
    {
        Octic = octic ?? throw new ArgumentNullException(nameof(octic));
        CrossFold = crossFold ?? throw new ArgumentNullException(nameof(crossFold));
        Intertwiner = intertwiner ?? throw new ArgumentNullException(nameof(intertwiner));
    }

    public override string DisplayName =>
        "Multi-sector monodromy verdict: the S₈ braid is confined to the (1,2) orbit at N=4, spreads to a 12-sector diamond at N=5";

    public override string Summary =>
        $"N-dependent: N=4 CONFINED to the D₄ orbit (dense core braid-free), N=5 SPREADS to a 12-sector diamond " +
        $"(two cross-fold families sharing a byte-identical λ, incl. the dense core (2,2)); the N-dependence is the " +
        $"N=4 self-fold, the mechanism the W intertwiner theorem (PROOF_CODIM1_BY_ADDITIVITY), the mixture " +
        $"⟨n_diff⟩(q) resolved via the mode geometry (quantized overlap; N=4 ⟹ N/2, N≥5 √-branch/non-radical); " +
        $"general-N membership derived in the CONTAINMENT direction (W-orbit corollary), the exclusion half " +
        $"DERIVED at N=5 AT UNIFORM γ (boundary normality, uniform-γ only + the fold-resultant certificate pair on the interior four, " +
        $"propagated by Klein/the holomorphic (1,4)-fold; N≥6 census), the gap byte-identity derived via the " +
        $"full-spectrum fold ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("N=4 verdict",
                summary: "CONFINED to the D₄ orbit {(1,2),(2,1),(2,3),(3,2)}; the dense half-filled core (2,2) is " +
                         "braid-free (Door-C echo). This is the degenerate self-fold (N−2 = 2, the cross-fold maps " +
                         "(1,2) onto itself).");
            yield return new InspectableNode("N=5 verdict",
                summary: "SPREADS to the 12-sector diamond {(1,2),(1,3),(2,1),(2,2),(2,3),(2,4),(3,1),(3,2),(3,3)," +
                         "(3,4),(4,2),(4,3)}, incl. the dense cores (2,2),(3,3); two cross-fold-conjugate families of 6 " +
                         "sharing a byte-identical λ.");
            yield return new InspectableNode("membership rule",
                summary: "{|bra−ket| = 1, both popcounts ∈ [1, N−1]} ∪ its q̃↦N−q̃ cross-fold image; the N-dependence " +
                         "is the N=4 self-fold (the cross-fold is a self-map on the |Δ|=1 orbit only at N=4).");
            yield return new InspectableNode("mechanism (free-fermion / AT additivity, now Theorem B)",
                summary: "the site-summed spectator W(ρ)=Σ_l c_l†ρc_l (one excitation added to bra AND ket at the same " +
                         "site, summed over sites, JW strings included) is an EXACT intertwiner and transports the EP " +
                         "((1,2)≡(2,3)≡(3,4) to ~1e-14; SpectatorIntertwinerClaim / PROOF_CODIM1_BY_ADDITIVITY; the " +
                         "single-MODE spectator is the refuted reading: it fails the dissipator part); Family B is the " +
                         "F89d cross-fold image λ↦−λ̄−2N.");
            yield return new InspectableNode("the λ value (from below)",
                summary: "L(q)=A+qC with A=−2·diag(n_diff) real and C anti-Hermitian, so at real q Re λ = −2·⟨n_diff⟩_v " +
                         "exactly (machine zero): the AT Theorem-2 rate of the coalescing eigenvector, a q-tuned mixture " +
                         "of the rate-2/rate-6 eigenmodes (⟨n_diff⟩ = 2.31 at q=0.6209; the N=4 EP at the −4 midpoint). " +
                         "Not off the AT theorem, only off the integer-quantized lines; defectiveness = the Jordan " +
                         "coalescence, separate from the rate.");
            yield return new InspectableNode("the closed-form mixture (mode geometry)",
                summary: "⟨n_diff⟩ = 3 − 2⟨Ô⟩ (a 1-ket+2-bra free-fermion contact problem). The mode-density overlap " +
                         "I(a,b) = Σ_l ψ_a(l)²ψ_b(l)² is exactly quantized (1/(N+1) or 3/(2(N+1))); ⟨Ô⟩ = " +
                         "Σ|c_α|²·⟨Ô⟩_diag(α) + off-diagonal δ-multiplet mixing. N=4: mixing = 0 (self-fold) ⟹ " +
                         "⟨n_diff⟩ = N/2. N≥5: mixing ≠ 0, and ⟨n_diff⟩(q) has √-branch points at the S₈ EPs ⟹ " +
                         "non-radical. The S₈ wall IS the branch-point structure of the function.");
            yield return new InspectableNode("landed + open",
                summary: "LANDED: the codim-1-by-additivity theorem (docs/proofs/PROOF_CODIM1_BY_ADDITIVITY.md: W " +
                         "intertwiner + containment orbit corollary + two-regime Theorem A); general-N membership is " +
                         "DERIVED in the CONTAINMENT direction (cores iff |2p−N|=1, sizes 4N−8 odd / 4N−12 even; the " +
                         "N=6 spread is a corollary, no census needed). THE EXCLUSION HALF (R4) IS DERIVED AT N=5 " +
                         "(2026-07-03): boundary blocks by normality AT UNIFORM γ (A scalar only when the rates agree; a profile " +
                         "makes the pencil non-normal, and the consequence is graded: the four EDGE blocks lose " +
                         "the conclusion, PROOF_EDGE_BLOCK_DEFECTIVE_UNDER_PROFILE §(e), the other sixteen lose " +
                         "only the guarantee, PROOF_CODIM1_BY_ADDITIVITY §7, their bracket widening to the extreme " +
                         "subset sums); the interior four cores by the certificate pair " +
                         "(1,1)×λ_A + R1's corner fold at every branch locus q≠0, both parities, propagated by Klein + " +
                         "the composed holomorphic (1,4)-fold (gate RemainderR4InteriorExclusionTests, Category " +
                         "R4INTERIOR). R1 is CLOSED at N=5 (rate window real, moved window near-axis, fold-resultant " +
                         "certificate everywhere else; strictness N-uniform via the window-edge lemma); the gap " +
                         "byte-identity is DERIVED (the full-spectrum holomorphic fold spec(3,3)=−spec(2,3)−2N, an " +
                         "isometry on eigenvalue gaps, §7); Theorem A's D-half is CLOSED at N=5 (gate " +
                         "TwinScalarDHalfTests): twin-scalar at every genuinely-complex-q diabolic, the " +
                         "pure-imaginary-q ones semisimple by Hermiticity. The closed-form mixture is resolved (the " +
                         "quantized-overlap contraction). BROAD-EXCLUSION CENSUS EVIDENCE (2026-07-04..06, step 3): the " +
                         "σ_min shell census finds membership = the diamond at ALL 7 character-certified N=9 seeds and ALL 9 " +
                         "N=11 loci (PASS witness-assisted, classified defective and uncertified, members at the Jordan depth ~(gap/2)²; the six blocks the LP64 dense wall deferred resolved by " +
                         "the sparse σ_min path, Tasks 5-6: sparse-witness members + sparse-invit cores), " +
                         "shared-λ separation ×3.7e8..×4.6e11 (N=9+N=11 combined); the R-parity ALTERNATION law R·W = (−1)^{p+w}·W·R " +
                         "derived from its first light (SectorShellCensus, gates SHELLCENSUS/SLOW_SHELLCENSUS; " +
                         "the census experiment's shell-census section). STILL OPEN (lives with " +
                         "SpectatorIntertwinerClaim): the N≥7 certificate compute; N≥13 (the sparse σ_min path and " +
                         "the seed census both extend past N=11); the complex loci (step 4).");
        }
    }
}
