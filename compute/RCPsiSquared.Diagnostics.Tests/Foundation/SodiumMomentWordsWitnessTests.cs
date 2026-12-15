using System.Linq;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;
using Xunit.Abstractions;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The readings of <see cref="SodiumMomentWordsWitness"/> (<c>experiments/nmr/THE_SODIUM_CHAIN.md</c>, the odd
/// moments): the third moment for Pauli-string jumps against its closed form, and the sodium pair's p₃, p₅ and p₇ against
/// the closed walks, and C = 7838208 read on the words of seven terms.</summary>
public class SodiumMomentWordsWitnessTests
{
    private static readonly SodiumMomentWordsWitness W = new();
    private readonly ITestOutputHelper _out;

    public SodiumMomentWordsWitnessTests(ITestOutputHelper output) => _out = output;

    [Fact]
    public void TheThirdMoment_ForPauliStringJumps_IsTheClosedForm()
    {
        foreach (var r in W.StringReadings) _out.WriteLine($"{r.Label}: {r.Read} vs {r.Expected}");
        Assert.All(W.StringReadings, r => Assert.True(r.Holds, r.Label));
        Assert.Contains(W.StringReadings, r => r.Read.IsZero);
        Assert.Contains(W.StringReadings, r => !r.Read.IsZero);
    }

    [Fact]
    public void TheSodiumPair_ReadsAsTheWordsSay()
    {
        foreach (var r in W.ChainReadings) _out.WriteLine($"{r.Label}: {r.Read} vs {(r.Expected?.ToString() ?? "not zero")}");
        Assert.All(W.ChainReadings, r => Assert.True(r.Holds, r.Label));
        Assert.True(W.Holds);
    }

    [Fact]
    public void TheConstant_IsACountOfWalks()
    {
        foreach (var r in W.WordReadings) _out.WriteLine($"{r.Label}: {r.Read} vs {(r.Expected?.ToString() ?? "not zero")}");
        Assert.All(W.WordReadings, r => Assert.True(r.Holds, r.Label));
        Assert.Contains(W.WordReadings, r => r.Read.IsZero);
        Assert.Contains(W.WordReadings, r => !r.Read.IsZero);
    }
}
