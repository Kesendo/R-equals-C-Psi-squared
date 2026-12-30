using System.Linq;
using RCPsiSquared.Core.F1;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Diagnostics.F87;
using RCPsiSquared.Diagnostics.Knowledge;
using RCPsiSquared.Runtime.ObjectManager;
using Xunit;

namespace RCPsiSquared.Diagnostics.Tests.F87;

/// <summary>Wiring audit for <see cref="GoldenRouterClaim"/>: it types the F116 golden/metallic
/// router (docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md, reviewed bit-exact 2026-06-22) as a standalone
/// Tier1Derived Claim, the "C# witness first" inverse gap (the live witness GoldenRouterWitness and the
/// reused helper <see cref="KBodyPalindromeRouting"/> already existed; only the tiered Claim wrapper was
/// missing). The Claim asserts ONLY the settled, bit-exact facts: the router existence + closed form
/// W L W⁻¹ = −L − 2σ on the open chain at every N ≥ 3 for arbitrary site-dependent γ, certified live by the window-summed
/// router; and the metallic-family check r(c) live = closed form. Its three typed parents are
/// <see cref="F1PalindromeIdentity"/> (the global palindrome the router realizes locally for the
/// Z-middle ceiling class), <see cref="WindowedConverseThresholdClaim"/> (the F87 two-reflection
/// chiral spine its two-sided form instantiates) and <see cref="RCPsiSquared.Core.Symmetry.PalindromeTwoEndCountClaim"/>
/// (F158, the weighted template's soft set). Each is Tier1Derived, so the strength-inheritance check
/// (5 ≥ 5 against each) is exercised in production.
///
/// <para>NOTE on the parent choice: the open-arc f116_golden_router_typed_claim originally SUGGESTED
/// parenting on PalindromeSoftCertifierClaim, but that is Tier1Candidate (4 &lt; 5) so it would violate
/// the parent ≥ child rule, AND it is backwards (the certifier USES this router as a helper, so this is
/// logically upstream of it). The certifier relationship is expressed as a see-cref, not a parent edge.</para></summary>
public class GoldenRouterClaimRegistrationTests
{
    [Fact]
    public void BuildDefault_ContainsGoldenRouterClaim()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        Assert.True(registry.Contains<GoldenRouterClaim>());
    }

    [Fact]
    public void GoldenRouterClaim_TypedParents_ArePresentInRegistry()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        Assert.True(registry.Contains<F1PalindromeIdentity>(),
            "typed parent F1PalindromeIdentity (the palindrome form the router realizes) must be registered");
        Assert.True(registry.Contains<WindowedConverseThresholdClaim>(),
            "typed parent WindowedConverseThresholdClaim (the F87 two-reflection chiral spine) must be registered");
        Assert.True(registry.Contains<RCPsiSquared.Core.Symmetry.PalindromeTwoEndCountClaim>(),
            "typed parent PalindromeTwoEndCountClaim (F158, the weighted template's soft set) must be registered");
    }

    [Fact]
    public void GoldenRouterClaim_Ancestors_ContainTheThreeTypedParents()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();

        var ancestors = registry.AncestorsOf<GoldenRouterClaim>()
            .Select(c => c.GetType()).ToHashSet();

        Assert.Contains(typeof(F1PalindromeIdentity), ancestors);
        Assert.Contains(typeof(WindowedConverseThresholdClaim), ancestors);
        Assert.Contains(typeof(RCPsiSquared.Core.Symmetry.PalindromeTwoEndCountClaim), ancestors);
    }

    [Fact]
    public void GoldenRouterClaim_TierIsTier1Derived()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        Assert.Equal(Tier.Tier1Derived, registry.Get<GoldenRouterClaim>().Tier);
    }

    [Fact]
    public void GoldenRouterClaim_StrengthInheritance_EveryParentAtLeastAsStrong()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        var child = registry.Get<GoldenRouterClaim>().Tier;
        Assert.True(TierStrength.IsAtLeastAsStrong(Tier.Tier1Derived, child),
            "F1PalindromeIdentity (Tier1Derived) must be at least as strong as the router claim");
        Assert.True(TierStrength.IsAtLeastAsStrong(
            registry.Get<WindowedConverseThresholdClaim>().Tier, child),
            "WindowedConverseThresholdClaim must be at least as strong as the router claim");
        Assert.True(TierStrength.IsAtLeastAsStrong(
            registry.Get<RCPsiSquared.Core.Symmetry.PalindromeTwoEndCountClaim>().Tier, child),
            "PalindromeTwoEndCountClaim must be at least as strong as the router claim");
    }

    [Fact]
    public void GoldenRouterClaim_GoldenCase_CertifiedByWindowSummedRouter_PerTermDeclines()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        var claim = registry.Get<GoldenRouterClaim>();

        // The window-summed golden router certifies XZX+XZY+YZX (the constructive existence side), while
        // the per-term lens correctly declines it (cross-template cancellation is invisible to it). That
        // split IS the F116 result: a local period-4 palindromizer exists for the Z-middle ceiling case.
        Assert.Equal(KBodyPalindromeRouting.GoldenDescription, claim.GoldenRoutes);
        Assert.True(claim.GoldenPerTermDeclines,
            "the per-term lens must decline the golden case (the documented coverage gap, not non-locality)");
    }

    [Fact]
    public void GoldenRouterClaim_SiblingCase_CertifiedByMirrorRouter()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        var claim = registry.Get<GoldenRouterClaim>();

        // The X↔Y sibling YZY+XZY+YZX is certified by the mirror period-4 router (the X↔Y conjugate maps).
        Assert.Equal(KBodyPalindromeRouting.GoldenMirrorDescription, claim.SiblingRoutes);
    }

    [Fact]
    public void GoldenRouterClaim_MetallicMean_LiveMatchesClosedForm_AtGoldenAndSilver()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        var claim = registry.Get<GoldenRouterClaim>();

        // The genuine check: the live router-derived frame ratio (root of ‖{W,S}‖_F = 0) equals the
        // closed-form metallic mean r(c) = (c+√(c²+4))/2. Golden c=1 → φ, silver c=2 → 1+√2.
        var golden = claim.MetallicReadings.Single(r => r.C == 1.0);
        Assert.True(golden.Matches, $"golden c=1: live r={golden.LiveRatio} vs closed φ={golden.ClosedForm}");

        var silver = claim.MetallicReadings.Single(r => r.C == 2.0);
        Assert.True(silver.Matches, $"silver c=2: live r={silver.LiveRatio} vs closed 1+√2={silver.ClosedForm}");
    }

    [Fact]
    public void GoldenRouterClaim_LetterTable_EigenEquationIsLocus_UniformChiralExactlyOnIt()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        var claim = registry.Get<GoldenRouterClaim>();

        // The golden direction is an eigenvector of the window's letter table M_c = [[c,1],[1,0]], and the
        // uniform product â^⊗N is chiral exactly there (integer polynomial arithmetic, no rounding).
        Assert.Equal(new long[] { 0, 1, 2, 3 }, claim.LetterTableReadings.Select(t => t.C));
        foreach (var t in claim.LetterTableReadings)
        {
            Assert.True(t.EigenEquationIsLocus, $"c={t.C}: det[v, M_c v] must equal r² − cr − 1");
            Assert.True(t.ChiralResidualIsLocusTimesK, $"c={t.C}: the chiral residual must be (r²−cr−1)·K(r)");
        }
        Assert.True(claim.ReflectedTableLeavesRemainder,
            "the hard reflected table [[1,1],[−1,0]] must leave a remainder: the divisibility test fires off the line");
    }

    [Fact]
    public void GoldenRouterClaim_Rhythm_IsTheOneZPerWindowPattern_FourShifts()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        var claim = registry.Get<GoldenRouterClaim>();

        // The [a,a,b,b] rhythm is a^⊗N times the Z pattern [I,I,Z,Z]; one Z per window end pair admits
        // exactly its four cyclic shifts, and no uniform or period-2 pattern.
        Assert.Equal(new[] { "IIZZ", "IZZI", "ZIIZ", "ZZII" }, claim.RhythmSolutions);
    }

    [Fact]
    public void GoldenRouterClaim_TwoSided_GoldenChiralOnOneSide_ZPatternOnTheOther()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        var claim = registry.Get<GoldenRouterClaim>();

        // The dephaser needs opposite Z-parity on the two sides at every site, the Hamiltonian needs both
        // sides chiral: ρ ↦ a^⊗N ρ S routes L exactly (either side, open chain, ring at 4 | N), and equal
        // parity, a one-sided identity column, and the ring at N = 5 do not. The two groups are one gate: a
        // dropped commutator keeps the four positives true and is caught only by the controls.
        Assert.Equal(
            new[] { true, true, true, true, false, false, false },
            claim.SplitRouterReadings.Select(r => r.Routes));

        // On a ring the alternation a ↔ b closes along the parity cycles exactly when 4 | N.
        Assert.Equal(new[] { 0, 4, 0, 0, 0, 4, 0 }, claim.RingRhythmCounts);
    }

    [Fact]
    public void GoldenRouterClaim_SoftSet_SmallChainsAlwaysSoft_ThreeSiteChainsOnlyOnLineAndPlane()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        var claim = registry.Get<GoldenRouterClaim>();

        // det K₃ = −t₁²(t₂−t₃)²(t₁²+(t₂+t₃)²)² as an identity on the grid {−4..4}³ (degree ≤ 8 per variable).
        Assert.True(claim.ChainDeterminantIdentityHolds);

        // The Pythagorean triple (3,4,5), off the line and the plane: an integer product element carries the
        // palindrome at N = 3, 4; the far kernel is empty at N = 5, 6; the line and the plane keep four.
        Assert.Equal(
            new[] { "carries", "carries", "fails", "0", "0", "4", "4" },
            claim.SoftSetReadings.Select(r => r.Actual));

        // The reduction itself, from below: the far kernel built from H equals the product of the two chain
        // kernels built from P, on every triple of {−2..2}³ at N = 5 and 6.
        Assert.Equal(0, claim.ReductionMismatches);
        Assert.All(claim.SoftSetReadings, r => Assert.Equal(r.Expected, r.Actual));
    }

    [Fact]
    public void GoldenRouterClaim_RingSoftSet_FourAlwaysSoft_ElsewhereTheCyclesMustClose()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        var claim = registry.Get<GoldenRouterClaim>();

        // N = 4: windows w and w + 2 share the end pair {w, w+2}, so they may cancel jointly; an invertible far
        // element exists at every real triple: G off t₁(t₂ + t₃) = 0, a constant element on t₃ = −t₂ (both asserted
        // here), and X^⊗4 on t₁ = 0 (§8's per-term argument; the battery reads X^⊗5 at N = 5).
        Assert.True(claim.RingFourElementHolds);
        Assert.True(claim.RingFourLineElementHolds);

        // Elsewhere the step w ↦ w+2 closes into cycles of length N or N/2, each holding a three-site chain:
        // the far end is empty off the union, and on the line the alternation a ↔ b closes only at 4 | N, where
        // the rhythm ⊗[a,a,b,b] and, at t₂ = t₃ = 0, XXYY carry it. A dropped wrap is caught by the zero rows,
        // the N = 4 reading and the N = 6 rhythm control; the four at N = 8 and X^⊗5 off the plane guard
        // against a kernel that always reads 0 and an element check that always carries.
        Assert.Equal(
            new[] { "0, 0, 0, 0", "0, 0, 0, 0", "4", "6", "carries", "carries", "fails", "carries", "fails" },
            claim.RingSoftSetReadings.Select(r => r.Actual));
        Assert.All(claim.RingSoftSetReadings, r => Assert.Equal(r.Expected, r.Actual));
    }

    [Fact]
    public void GoldenRouterClaim_AllRouters_128AtEveryLength_FourDirectionsOnlyAtTheStationZero()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        var claim = registry.Get<GoldenRouterClaim>();

        // PROOF §5: five signs per site; 512 products reverse [H, ·], 128 of them the dephasing, at every length.
        Assert.Equal(Enumerable.Repeat((512, 128), 5), claim.RouterCounts);
        Assert.Equal(new[] { ("aabbaabb", 32), ("abbaabba", 32), ("baabbaab", 32), ("bbaabbaa", 32) }, claim.RouterRhythms);

        // One-site operators commuting with [H, ·], every site map free: from N = 4 on the scales alone, four more at
        // c = 0. At N = 3 the middle site is an end of no window and keeps three directions of its own.
        Assert.Equal(
            new[] { ("c = 1", 3, 6), ("c = 1", 4, 4), ("c = 1", 5, 5), ("c = 2", 5, 5), ("c = 1/2", 5, 5),
                    ("c = 0", 4, 8), ("c = 0", 5, 9) },
            claim.OneSiteCommutants);
    }

    [Fact]
    public void GoldenRouterClaim_SelfCheck_Passes()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        var claim = registry.Get<GoldenRouterClaim>();
        Assert.True(claim.SelfCheckPasses,
            "the full live self-check (window-summed golden + sibling routing certified, per-term declines, " +
            "metallic mean live = closed form at golden + silver, residual vanishes at the mean) must pass");
        Assert.Equal(claim.Battery.Count, claim.PassCount);
    }
}
