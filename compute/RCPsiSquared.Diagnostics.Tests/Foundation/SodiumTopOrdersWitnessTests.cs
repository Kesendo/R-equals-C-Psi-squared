using System.Linq;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The top coherence orders of the sodium chain (<c>experiments/nmr/THE_SODIUM_CHAIN_TOP_ORDERS.md</c>, "The top coherence
/// orders: one hole"), live: the 2n holes under couplings with flip-flops on seven graphs, with one offset and J₀, J₁ the
/// same on every nucleus, exactly, against the page's form (beside a control the drawn points tell apart) and its 2 × 2 per vector of an
/// eigenbasis of K; the cell counts by enumeration.</summary>
public class SodiumTopOrdersWitnessTests
{
    private static readonly SodiumTopOrdersWitness W = new();

    [Fact]
    public void Cells_TheHolesAreTheWholeBlock_TheTopCellAlone_AndNTimes2NPlusOneOneOrderLower()
    {
        Assert.True(W.HoleCellsAreTheBlock);
        Assert.True(W.TopCellAlone);
        Assert.Equal(new[] { (2, 10), (3, 21), (4, 36) }, W.OrderBelowCounts.ToArray());
        Assert.True(W.OrderBelowCountsAsStated);
    }

    [Fact]
    public void SevenGraphs_TheBlockIsTheForm_AndEachReadingBesideItsControl()
    {
        Assert.Equal(7, W.Graphs.Count);
        Assert.Equal(new[] { 2, 3, 4, 4, 4, 5, 6 }, W.Graphs.Select(g => g.Nuclei));
        foreach (var g in W.Graphs)
        {
            Assert.True(g.OneGaugeFactor, g.Name);              // the gauged block is the physical one
            Assert.True(g.TopCellFactorDiffers, g.Name);        // ... and the gauge does separate cells
            Assert.Equal(0, g.Leak);
            Assert.Equal(0, g.EntriesThatDiffer);
            Assert.True(g.ControlEntriesThatDiffer > 0, g.Name);
            Assert.True(g.CommutesWithKTimesOne, g.Name);
            Assert.True(g.SquareIdentity, g.Name);              // (B − c)² = (9J₁² − K²) ⊗ 1
            Assert.True(g.SquareControlFails, g.Name);          // ... and not with the hop left out of K
            Assert.True(g.OnlySatelliteFlipFlops, g.Name);      // ladder squares 9, at least one on every hole
            Assert.True(g.TopCellEigenoperator, g.Name);
            Assert.True(g.HoleIsNoEigenoperator, g.Name);
            Assert.True(g.CentreIsTheRung, g.Name);             // Re tr B = 2n·(−s_B) for one bright nucleus, off TwiceCentre
            Assert.True(g.CentreMissesTheEmptyRung, g.Name);    // ... and not for none
            Assert.True(g.Holds);
        }
        Assert.True(W.SplittingsOfBothSigns);
        Assert.True(W.OffsetsDrawnNonZero);                 // "one offset" read on an input that can break it
        Assert.True(W.OneSiteGeneratorIsTheStringGenerator);
        Assert.True(W.GraphsHold);
    }

    [Fact]
    public void Controls_OffsetsJ0OrJ1PerNucleus_BreakTheSplitting_AndKeepTheTopCell()
    {
        Assert.Equal(new[] { "offsets per nucleus", "J₀ per nucleus", "J₁ per nucleus" }, W.Controls.Select(c => c.Label));
        foreach (var c in W.Controls)
        {
            Assert.True(c.ValuesDiffer, c.Label);
            Assert.Equal(0, c.Leak);
            Assert.True(c.EntriesThatDiffer > 0, c.Label);
            Assert.False(c.CommutesWithKTimesOne, c.Label);
            Assert.True(c.TopCellEigenoperator, c.Label);
        }
    }

    [Fact]
    public void Truncations_EqualSplittingsAsTheFullCoupling_DistinctAsTheFormWithoutTheHop()
    {
        Assert.True(W.EqualTruncationIsTheFullCoupling);
        Assert.True(W.UnequalTruncationIsTheIsingForm);
        Assert.True(W.UnequalTruncationDiffersFromTheFullCoupling);
    }

    [Fact]
    public void OrdersBelow_SqrtThreeStepsOneOrderLower_CentralFlipFlopOnlyTwoOrdersLower()
    {
        Assert.True(W.SqrtThreeStepsOneOrderLower > 0);
        Assert.Equal(0, W.CentralFlipFlopsOneOrderLower);
        Assert.True(W.CentralFlipFlopsTwoOrdersLower > 0);
    }

    [Fact]
    public void Rings_CirculantKappas_TheControlWithoutTheHop_AndTheDipolarBandEdges()
    {
        Assert.Equal(new[] { 3, 4, 6 }, W.Rings.Select(r => r.N));
        Assert.All(W.Rings, r => Assert.True(r.CharpolyMatches && r.ControlWithoutTheHopDiffers && r.UniformIsKappaZero));
        Assert.All(W.Bands, b => Assert.True(b.CharpolyMatches && b.TopIs9d && b.BottomAsStated));
    }

    [Fact]
    public void PagePoint_K12And6_Centre54_TheBlockIsTheForm()
    {
        Assert.Equal(new BigRational(12), W.PagePointK[0, 0]);
        Assert.Equal(new BigRational(6), W.PagePointK[0, 1]);
        Assert.Equal(new BigRational[] { 108, -24, 1 }, W.PagePointKCharpoly);
        Assert.Equal(new BigRational(-54), W.PagePointCentre);
        Assert.True(W.PagePointBlockIsTheForm);
        Assert.True(W.PagePointAsStated);
    }

    [Fact]
    public void ExceptionalPoint_OneJordanBlock_ReadByTheTwoByTwoLaw_AndOffItTheShiftIsInvertible()
    {
        Assert.Equal(new BigRational[] { 72, -18, 1 }, W.EpKCharpoly);
        Assert.True(W.EpBlockIsTheForm);
        Assert.Equal(3, W.EpRankA);
        Assert.Equal(2, W.EpRankASquared);
        Assert.Equal(2, W.EpRankACubed);
        Assert.Equal(4, W.OffEpRankA);
        Assert.True(W.EpPairsAreClosed);
        Assert.True(W.EpJordanAtThreeJ1);
        Assert.True(W.EpRegularAtTheOtherKappa);
        Assert.True(W.ExceptionalPointIsAJordanBlock);
    }

    [Fact]
    public void SpinsOneHalf_TheSameForm_AndUnequalXYLeaks()
    {
        Assert.Equal(new[] { "ring of three", "star of four", "ring of six" }, W.Qubits.Select(q => q.Name));
        Assert.All(W.Qubits, q => Assert.True(q.Holds, q.Name));
        Assert.True(W.UnequalXYLeak > 0);
        Assert.True(W.FieldsAndZRatesDrawnNonZero);
    }

    [Fact]
    public void Summary_AndFirstChild_ShowTheGate()
    {
        Assert.True(W.Holds);
        Assert.DoesNotContain("NOT", W.Summary);
        Assert.DoesNotContain("NOT", string.Join(" ", W.Children.Select(c => c.Summary)));
        Assert.Contains("gate", W.Children.First().DisplayName);
        Assert.Equal(8, W.Children.Count());
    }

    [Fact]
    public void UnequalRates_TheFormWithTheJ1PairsTwoRates_ItsControls_AndTheExceptionalPointGone()
    {
        Assert.Equal(new[] { "pair", "ring of three", "star of four" }, W.UnequalRates.Select(u => u.Name));
        foreach (var u in W.UnequalRates)
        {
            Assert.Equal(0, u.Leak);
            Assert.Equal(0, u.EntriesThatDiffer);
            Assert.True(u.CommutesWithKTimesOne, u.Name);
            Assert.True(u.TopCellEigenoperator, u.Name);
            Assert.True(u.RaisingControl > 0 && u.LoweringControl > 0 && u.J0Control > 0, u.Name);   // each condition read, not assumed
        }
        Assert.True(W.UnequalEpBlockIsTheForm);
        Assert.True(W.UnequalEpPairClosed);
        Assert.Equal(new GaussianRational(0, -72), W.UnequalEpD);   // 3·12·(3 − 5)·i, the real part on the old point
        Assert.True(W.UnequalEpIsNoJordanBlock);
        Assert.True(W.UnequalRatesHold);
    }
}
