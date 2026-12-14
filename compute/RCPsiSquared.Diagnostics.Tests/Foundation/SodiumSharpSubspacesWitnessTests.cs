using System.Linq;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;
using Xunit.Abstractions;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The sodium chain's sharp subspaces at unequal up and down rates (<c>experiments/nmr/THE_SODIUM_CHAIN_UNEQUAL_RATES.md</c>, "The
/// sharp subspaces"), live and exact over ℚ(i): the far edge F_M, the order ±4 differences, the dimensions of U_m, Û_m, K_m,
/// K̂_m at equal rates and at two points apart with the relation spec L|U_m = −spec L†|Û_m − 2s_m, its control with offsets
/// on, and K₀ at two temperatures.</summary>
public class SodiumSharpSubspacesWitnessTests
{
    private static readonly SodiumSharpSubspacesWitness W = new();
    private readonly ITestOutputHelper _out;

    public SodiumSharpSubspacesWitnessTests(ITestOutputHelper output) => _out = output;

    [Fact]
    public void TheCoupling_H3EvenAndOddUnderQ_TheRestEvenAndCommuting()
    {
        Assert.True(W.RootEvenAntiQ);
        Assert.True(W.RestEvenCommQ);
        Assert.True(W.GaugeTableMatches);
    }

    [Fact]
    public void TheFarEdge_SevenFm_AtMinusS0_UnderLAndItsAdjoint_AtAnOffsetTheConjugate()
    {
        _out.WriteLine($"L {string.Join(",", W.FmUnderL)} root {string.Join(",", W.FmRootAnnihilates)} adj {string.Join(",", W.FmUnderAdjoint)} offset {W.FmAtOffset}");
        Assert.True(W.FmPerNucleus);
        Assert.Equal(new[] { -3, -2, 0, 2, 3 }, W.FmInV.OrderBy(x => x));
        Assert.True(W.FmAtOffset);
    }

    [Fact]
    public void TheOrderFourDifferences_KeptByEveryPiece_TracesMinusSixPerUnitRate()
    {
        foreach (var (name, trace) in W.PieceTraces) _out.WriteLine($"{name}: {trace}");
        Assert.True(W.PiecesKeepDifferences);
        Assert.True(W.PieceTracesAsStated);
        Assert.Equal(new[] { false, true, true, false, false }, W.OneNucleusPieceKeeps);   // J₀, r₊₁, r₋₁, r₊₂, r₋₂ on one nucleus
        Assert.Equal(5, W.PieceTraces.Count(p => p.Trace == (GaussianRational)(-6)));
    }

    [Fact]
    public void TheDimensions_AtEqualRatesAndTwoPointsApart_AndTheRelationOnEveryU()
    {
        foreach (var p in W.Points)
            _out.WriteLine($"{p.Name}: U {string.Join(",", p.U)} Û {string.Join(",", p.UHat)} K {string.Join(",", p.K)} K̂ {string.Join(",", p.KHat)} " +
                           $"cross {string.Join(",", p.Cross)} five {p.FiveClosedInV} diffs {p.DifferencesInvariantInV} trace {p.DifferenceTrace} 2s1 {p.TwoS1} " +
                           $"1∈K0 {p.IdentityInK0} 1∈K̂0 {p.IdentityInKHat0} K0 scalar {p.K0Scalar} Fm {p.FmEigen} inv {p.HullsInvariant}");
        Assert.Equal(new[] { true, false, false }, W.Points.Select(p => p.EqualRates));
        Assert.True(W.PointsHold);
    }

    [Fact]
    public void TheOffsetControl_FailsOnU1AtUnequalRates_HoldsAtEqualOnes()
    {
        _out.WriteLine($"control U {string.Join(",", W.OffsetControl.U)} cross {string.Join(",", W.OffsetControl.Cross)}; " +
                       $"twin U {string.Join(",", W.OffsetTwin.U)} cross {string.Join(",", W.OffsetTwin.Cross)}");
        Assert.True(W.OffsetControlFires);
    }

    [Fact]
    public void AtATemperature_K0IsTheFarModesAndTheThermalState_NotPalindromic()
    {
        foreach (var t in W.Thermals)
            _out.WriteLine($"t = {t.T}: kernel {t.ThermalInKernel} Fm {t.FmEigen} K0 {t.K0} π∈K0 {t.ThermalInK0} palindromic {t.K0Palindromic}");
        Assert.True(W.ThermalsHold);
        Assert.True(W.Holds);
    }

    [Fact]
    public void ThePlainConjugateTransposeInTheGauge_IsNotTheAdjoint()
    {
        _out.WriteLine($"plain transpose on F_M: {string.Join(",", W.FmUnderPlainTranspose)}");
        Assert.True(W.FmUnderAdjoint.All(x => x));
        Assert.Equal(new[] { true, true, false, true, false, true, true }, W.FmUnderPlainTranspose);
        Assert.True(W.PlainTransposeMisses);
    }
}
