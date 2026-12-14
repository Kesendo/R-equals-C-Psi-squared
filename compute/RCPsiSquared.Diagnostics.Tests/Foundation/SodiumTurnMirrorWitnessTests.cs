using System.Linq;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;
using Xunit.Abstractions;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The sodium chain at J₀ = 0 with J₁ = 0 on every nucleus or J₂ = 0 on every nucleus (<c>experiments/nmr/THE_SODIUM_CHAIN.md</c>, the full secular
/// dipolar coupling): the lemma's S with a turn about the total I_z in the place of Q carries L onto −L − 2s on every cell,
/// exactly over ℚ(i), with the other turn, both rates on, the two rates off on different nuclei, J₀ on and Q under the full coupling as controls.</summary>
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
        Assert.Equal(4, W.Readings.Count(r => r.Holds));
        Assert.Contains(W.Readings, r => r.Holds && r.Cells == 4096);
        Assert.True(W.Holds);
    }
}
