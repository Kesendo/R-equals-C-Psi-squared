using System;
using System.Linq;
using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.F86;
using RCPsiSquared.Core.Knowledge;
using Xunit;

namespace RCPsiSquared.Core.Tests.F86;

/// <summary>F86 ↔ FRAGILE_BRIDGE meta-claim tests: the tier, the four rows of the Petermann sweep, what
/// the note says is known and what is open, the scope of the FRAGILE_BRIDGE threshold statement, and
/// KB integration. The heights of the sweep and the exceptional points they stand beside are recomputed in
/// simulations/f86_two_rates_are_not_two_levels_gate.py, section 7; the FRAGILE_BRIDGE threshold itself in
/// <see cref="FragileBridgeThresholdTests"/>.</summary>
public class LocalGlobalEpLinkTests
{
    [Fact]
    public void LocalGlobalEpLink_IsOpenQuestion()
    {
        var link = LocalGlobalEpLink.Build();
        Assert.Equal(Tier.OpenQuestion, link.Tier);
    }

    [Fact]
    public void LocalGlobalEpLink_HasFourSweepRows_C2N5To8()
    {
        var link = LocalGlobalEpLink.Build();
        Assert.Equal(new[] { 5, 6, 7, 8 }, link.Witnesses.Select(w => w.N));
        // the largest value is the larger of the two parts of the grid, and it stands in the part that holds it
        Assert.All(link.Witnesses, w => Assert.Equal(w.MaxKGlobal, Math.Max(w.MaxKBelowQ2, w.MaxKFromQ2)));
        Assert.All(link.Witnesses, w => Assert.Equal(w.ArgMaxQ < 2, w.MaxKBelowQ2 > w.MaxKFromQ2));
    }

    [Fact]
    public void LocalGlobalEpLink_PendingDerivationNote_SaysWhatIsKnownAndWhatIsOpen()
    {
        string note = LocalGlobalEpLink.Build().PendingDerivationNote;
        Assert.Contains("exceptional points of its own", note, StringComparison.Ordinal);
        Assert.Contains("beside the axis at N=6 and 8, where no real Q carries one", note, StringComparison.Ordinal);
        Assert.Contains("their heights belong to the grid", note, StringComparison.Ordinal);
        Assert.Contains("every larger odd N stays open", note, StringComparison.Ordinal);
        Assert.Contains("Open here: how these points are related to the genuine toy 2x2 EP", note, StringComparison.Ordinal);
    }

    [Fact]
    public void FragileBridgeSurface_CarriesTheCertifiedCouplingsAndTheChainLength()
    {
        // The threshold's character is certified at J_bridge = 1.0 and 1.9
        // (simulations/fragile_bridge_ep_signature.py, section 1) and recomputed from the C# builders in FragileBridgeThresholdTests, which also
        // checks the located γ* and λ* against the constants this claim carries. Here only the scope
        // the claim states it in: the chain length, and the couplings where the full-L Jordan count
        // was read.
        var link = LocalGlobalEpLink.Build();
        string surface = string.Join("\n", new[]
        {
            link.Name,
            link.DisplayName,
            link.Summary,
            link.PendingDerivationNote,
            link.GlobalInstanceAnchor
        }.Concat(link.Children.Select(child => $"{child.DisplayName}\n{child.Summary}")));

        Assert.Contains("two qubits per chain", link.GlobalInstanceAnchor, StringComparison.Ordinal);
        Assert.Contains("at J_bridge = 1.0 and 1.9", link.GlobalInstanceAnchor, StringComparison.Ordinal);
        Assert.Contains("two qubits per chain", link.PendingDerivationNote, StringComparison.Ordinal);
        Assert.Contains("toy 2x2 EP", surface, StringComparison.OrdinalIgnoreCase);
    }

    [Fact]
    public void F86KnowledgeBase_ExposesLocalGlobalEpLink_AsOpenQuestion()
    {
        // The link is a meta-claim (block-independent); should be exposed at the KB root
        // for any block, not just c=2.
        var block = new CoherenceBlock(N: 5, n: 1, gammaZero: 0.05);
        var kb = new F86KnowledgeBase(block);
        Assert.NotNull(kb.LocalGlobalEpLink);
        Assert.Equal(Tier.OpenQuestion, kb.LocalGlobalEpLink.Tier);

        // Also verify availability for a c=1 block (block-independent meta-claim).
        var c1Block = new CoherenceBlock(N: 3, n: 0, gammaZero: 0.05);
        var c1Kb = new F86KnowledgeBase(c1Block);
        Assert.NotNull(c1Kb.LocalGlobalEpLink);
    }
}
