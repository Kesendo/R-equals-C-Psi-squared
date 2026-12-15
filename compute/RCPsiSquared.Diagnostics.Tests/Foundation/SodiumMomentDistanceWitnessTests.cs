using System.Linq;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;
using Xunit.Abstractions;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The readings of <see cref="SodiumMomentDistanceWitness"/> (<c>experiments/nmr/THE_SODIUM_CHAIN.md</c>, the odd
/// moments, "More nuclei"): at three nuclei the first odd moment where the walks' bookkeeping puts it, modulo a prime on the
/// generator, and C₃ as a count of walks, exactly.</summary>
public class SodiumMomentDistanceWitnessTests
{
    private static readonly SodiumMomentDistanceWitness W = new();
    private readonly ITestOutputHelper _out;

    public SodiumMomentDistanceWitnessTests(ITestOutputHelper output) => _out = output;

    [Fact]
    public void TheGenerator_ReadsTheFirstOddMomentAtTheDistance()
    {
        _out.WriteLine($"p = {W.Prime}");
        foreach (var r in W.GeneratorReadings) _out.WriteLine($"{r.Label}: {r.Read} vs {(r.Expected?.ToString() ?? "not zero")}");
        Assert.All(W.GeneratorReadings, r => Assert.True(r.Holds, r.Label));
        // the gate can fail: the readings that are not zero are not zero
        Assert.Contains(W.GeneratorReadings, r => r.Read != 0);
        Assert.Contains(W.GeneratorReadings, r => r.Read == 0);
    }

    [Fact]
    public void TheConstant_IsACountOfWalks()
    {
        foreach (var r in W.CountReadings) _out.WriteLine($"{r.Label}: {r.Read} vs {r.Expected}");
        Assert.All(W.CountReadings, r => Assert.True(r.Holds, r.Label));
        Assert.True(W.Holds);
    }

    [Fact]
    public void TheSideWords_ReadFourNuclei()
    {
        foreach (var r in W.SideWordReadings) _out.WriteLine($"{r.Label}: {r.Read} vs {r.Expected}");
        Assert.All(W.SideWordReadings, r => Assert.True(r.Holds, r.Label));
    }

    [Fact]
    public void IsAChildOfTheMomentWords()
    {
        Assert.Equal(typeof(SodiumMomentDistanceWitness), typeof(SodiumMomentWordsWitness).GetProperty(nameof(SodiumMomentWordsWitness.Distance))!.PropertyType);
    }
}
