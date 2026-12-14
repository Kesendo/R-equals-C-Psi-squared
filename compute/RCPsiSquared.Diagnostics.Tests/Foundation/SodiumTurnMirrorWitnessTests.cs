using System.Linq;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;
using Xunit.Abstractions;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The readings of <see cref="SodiumTurnMirrorWitness"/> (<c>experiments/nmr/THE_SODIUM_CHAIN_SHARP_SUBSPACES.md</c>, the full secular dipolar
/// coupling): every identity reading as expected, and the moments of its two pairs and of the control.</summary>
public class SodiumTurnMirrorWitnessTests
{
    private static readonly SodiumTurnMirrorWitness W = new();
    private readonly ITestOutputHelper _out;

    public SodiumTurnMirrorWitnessTests(ITestOutputHelper output) => _out = output;

    [Fact]
    public void TheTurnAboutIz_ReflectsTheWholeGenerator_WhereOneRateIsOff_AndNowhereElse()
    {
        foreach (var r in W.Readings) _out.WriteLine($"{r.Label}, {r.Turn}: holds {r.Holds}, expected {r.Expected}, cells {r.Cells}");
        Assert.All(W.Readings, r => Assert.True(r.AsStated));
        Assert.Equal(10, W.Readings.Count(r => r.Holds));
        Assert.Contains(W.Readings, r => r.Holds && r.Cells == 4096 && r.Turn.StartsWith("per nucleus"));
        Assert.True(W.Holds);
    }

    [Fact]
    public void AFlipFlopJoiningTheTwoKinds_BreaksThePairing_AtTheSeventhMoment()
    {
        foreach (var x in new[] { W.Joined, W.BothOnJoined, W.Apart }) _out.WriteLine($"{x.Label}: p3 = {x.P3}, p5 = {x.P5}, p7 = {x.P7}");
        Assert.True(W.Joined.P3.IsZero && W.Joined.P5.IsZero);
        Assert.False(W.Joined.P7.IsZero);
        Assert.True(W.BothOnJoined.P3.IsZero && W.BothOnJoined.P5.IsZero);
        Assert.False(W.BothOnJoined.P7.IsZero);
        Assert.True(W.Apart.P3.IsZero && W.Apart.P5.IsZero && W.Apart.P7.IsZero);
    }
}
