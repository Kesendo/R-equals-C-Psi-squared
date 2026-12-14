using System.Linq;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The Ising coupling of the sodium chain (<c>experiments/nmr/THE_SODIUM_CHAIN_ISING.md</c>, "The Ising coupling: one
/// 2 × 2 for each bit"), live: in Souza et al.'s labelling the generator under Z strings on one or two bits is a constant
/// plus one 2 × 2 per bit in a population letter, on every cell, exactly, beside a control the drawn points tell apart, and the real part
/// of its trace over every block sits on the block's rung.</summary>
public class SodiumIsingChainWitnessTests
{
    private static readonly SodiumIsingChainWitness W = new();

    [Fact]
    public void Identity_OnEveryCell_AtOneTwoThreeNuclei_AndForThePhysicalHamiltonian()
    {
        Assert.Equal(5, W.Identity.Count);
        Assert.Equal(new[] { 16, 256, 4096, 4096, 4096 }, W.Identity.Select(r => r.Cells));
        foreach (var r in W.Identity)
        {
            Assert.Equal(0, r.EntriesThatDiffer);
            Assert.True(r.ControlEntriesThatDiffer > 0, r.Label);   // the second bit's dressing is read, not assumed
        }
        Assert.True(W.IdentityHolds);
    }

    [Fact]
    public void Ladder_TheTraceOverEveryBlockSitsOnItsRung_NotOnTheNeighbouringOne()
    {
        // 3^(2n) blocks of letters: 9, 81, 729, 729, 729
        Assert.Equal(new[] { 9, 81, 729, 729, 729 }, W.Identity.Select(r => r.Blocks));
        foreach (var r in W.Identity)
        {
            Assert.Equal(0, r.BlocksOffTheirRung);
            Assert.Equal(0, r.BlocksOnTheNeighbouringRung);
        }
        Assert.True(W.LadderHolds);
    }

    [Fact]
    public void ThreeBitString_BreaksTheSumOverTheBits_TwoBitStringsDoNot()
    {
        Assert.True(W.ThreeBitStringBreaksTheForm);
        Assert.True(W.TwoBitStringsKeepTheForm);
    }

    [Fact]
    public void WhereItEnds_FlipFlopsMoveTwoBitsOrMore_TheFullCouplingKeepsTheTotalOrder()
    {
        Assert.Equal(new[] { 1 }, W.IsingMoves);                      // the count can see a one-bit move
        Assert.True(W.CentralFlipFlopMoves.Count > 0 && W.CentralFlipFlopMoves.Min() >= 2);
        Assert.True(W.EqualTruncationMoves.Count > 0 && W.EqualTruncationMoves.Min() >= 2);
        Assert.True(W.FullFlipFlopMoves.Count > 0 && W.FullFlipFlopMoves.Min() >= 2);
        Assert.False(W.FullCouplingCrossesTotalOrders);
        Assert.True(W.FullCouplingMixesBitOrders);
    }

    [Fact]
    public void Summary_AndFirstChild_ShowTheGate()
    {
        Assert.True(W.Holds);
        Assert.DoesNotContain("NOT", W.Summary);
        Assert.DoesNotContain("NOT", string.Join(" ", W.Children.Select(c => c.Summary)));
        Assert.DoesNotContain("OFF", string.Join(" ", W.Children.Select(c => c.Summary)));
        Assert.Contains("gate", W.Children.First().DisplayName);
        Assert.Equal(4, W.Children.Count());
    }

    [Fact]
    public void UnequalRates_EachPopulationBitLeftAtItsPairsTwoRates_OnEveryCell_TheMeanEigenvalueOnItsRung()
    {
        Assert.Equal(new[] { 16, 256, 4096 }, W.UnequalRates.Select(r => r.Cells));
        foreach (var r in W.UnequalRates)
        {
            Assert.Equal(0, r.EntriesThatDiffer);
            Assert.True(r.ControlEntriesThatDiffer > 0, r.Label);
            Assert.True(r.ArrowControlEntriesThatDiffer > 0, r.Label);   // the arrow is read, not assumed
            Assert.Equal(0, r.BlocksOffTheirRung);
        }
        Assert.True(W.UnequalRatesHold);
    }
}
