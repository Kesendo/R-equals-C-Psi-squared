using System.Linq;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Quadrupolar;
using RCPsiSquared.Core.Symmetry;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The sodium chain's mirror at unequal up and down rates (<c>experiments/nmr/THE_SODIUM_CHAIN_UNEQUAL_RATES.md</c>, "Unequal up and
/// down rates"), live: S·L·S⁻¹ = −L + 2L_J₀ − {K, ·} with K the levels' escape rates, the same map as the chain at the
/// exchanged rates, −L_H − D(−J₀; r̃)† − c, F137's S_XY bringing the rates back with J₀ and the offsets reversed, and the
/// transpose after S_XY with J₀ reversed and H kept for Z strings of odd length, on every cell at one and two nuclei, each
/// beside controls that miss.</summary>
public class SodiumUnequalRatesWitnessTests
{
    private static readonly SodiumUnequalRatesWitness W = new();

    [Fact]
    public void ThePriceIsAnOperator_TheEscapeRates_OnEveryCell()
    {
        Assert.Equal(new[] { 16, 256 }, W.Readings.Select(r => r.Cells));
        foreach (var r in W.Readings)
        {
            Assert.Equal(0, r.PriceEntriesOff);
            Assert.True(r.NumberPriceEntriesOff > 0);   // a number price is not enough at unequal rates
        }
        Assert.True(W.PriceHolds);
    }

    [Fact]
    public void TheChainAtTheExchangedRates_ItsDissipatorInTheHeisenbergPicture_OnEveryCell()
    {
        foreach (var r in W.Readings)
        {
            Assert.Equal(0, r.ReversedEntriesOff);
            Assert.True(r.ExchangeAloneEntriesOff > 0);
            Assert.True(r.AdjointAloneEntriesOff > 0);
        }
        Assert.True(W.ReversedHolds);
    }

    [Fact]
    public void EscapeRates_ReadOffTheGenerator_AndTheGaugeIsPhysical()
    {
        Assert.True(W.EscapeRatesReadOffTheGenerator);
        Assert.True(W.EscapeRatesDiffer);
        Assert.True(W.GaugedIsPhysical);
        // at equal rates every level is left at 3(J₁ + J₂)
        var equal = SodiumChainMirrorLadderClaim.EscapeRates(new QuadrupolarRates(5, 3, 7));
        Assert.All(equal, x => Assert.Equal((BigRational)30, x));
    }

    [Fact]
    public void TheSpinFlip_BringsTheRatesBack_TheOffsetsReversed()
    {
        Assert.Equal(new[] { 16, 256 }, W.Flips.Select(r => r.Cells));
        foreach (var r in W.Flips)
        {
            Assert.Equal(0, r.EntriesOff);
            Assert.True(r.OffsetsKeptEntriesOff > 0);   // the offsets are read reversed, not assumed
        }
        Assert.True(W.FlipHolds);
    }

    [Fact]
    public void TheTransposeAfterSxy_ZStringsOfOddLength_TheRatesAndHKept()
    {
        Assert.Equal(new[] { 16, 256 }, W.TransposedFlips.Select(r => r.Cells));
        foreach (var r in W.TransposedFlips)
        {
            Assert.Equal(0, r.EntriesOff);
            Assert.True(r.EvenTermEntriesOff > 0);   // a splitting, even under the flip, is not in the class
            Assert.True(r.SxyTargetEntriesOff > 0);   // the transpose changes the image: H kept, not reversed
        }
        Assert.Null(W.TransposedFlips[0].ThreeBitReversedEntriesOff);
        Assert.True(W.TransposedFlips[1].ThreeBitReversedEntriesOff > 0);   // the strings on three bits are read, not idle
        Assert.True(W.TransposedFlipHolds);
    }

    [Fact]
    public void Summary_AndChildren_ShowTheGate()
    {
        Assert.True(W.Holds);
        Assert.DoesNotContain("NOT", W.Summary);
        Assert.DoesNotContain("NOT", string.Join(" ", W.Children.Select(c => c.Summary)));
        Assert.Equal(6, W.Children.Count());
        Assert.IsType<SodiumZTurnsWitness>(W.Children.ElementAt(4));
        Assert.IsType<SodiumSharpSubspacesWitness>(W.Children.ElementAt(5));
        Assert.True(W.Turns.Holds);
        Assert.True(W.SharpSubspaces.Holds);
    }
}
